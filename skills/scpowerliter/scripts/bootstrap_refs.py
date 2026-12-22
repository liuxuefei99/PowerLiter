"""Prepare shared GRCh38-2020-A resources on the native Linux analysis host."""
import configparser
import gzip
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.parse
import urllib.request
import zipfile

from checks import nonempty, require
from numbat import safe_path
from sc import native

HERE = Path(__file__).resolve().parent
TX = "refdata-gex-GRCh38-2020-A"
VCF = "genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz"
BCFS = tuple(f"chr{i}.genotypes.bcf" for i in range(1, 23))
SHARED = (Path("/ref"), Path("/srv/refs"))
VCF_MIRRORS = tuple(f"https://{host}.dl.sourceforge.net/project/cellsnp/SNPlist/{VCF}"
                    for host in ("pilotfiber", "netix", "phoenixnap"))
# Numbat's published linux/amd64 image, tagged latest and v1.4.2. Pin the
# manifest so a later tag update cannot silently change the reference panel.
REPOSITORY = "pkharchenkolab/numbat-rbase"
MANIFEST = "sha256:27d1ab4fba1a81ebe2d0a7191828c95f0a6ea8e9ee819a4534dc7000c31bb4e8"
REGISTRY = "https://registry-1.docker.io/v2/" + REPOSITORY
SOURCES = {
    "GEX": (TX + ".tar.gz", f"https://cf.10xgenomics.com/supp/cell-exp/{TX}.tar.gz"),
    "RMSK": ("rmsk.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"),
    "VCF": (VCF, "https://downloads.sourceforge.net/project/cellsnp/SNPlist/" + VCF),
    "PANEL": ("1000G_hg38.zip", "https://pklab.med.harvard.edu/teng/data/1000G_hg38.zip"),
}
NEEDED = {
    "transcriptome": ["reference.json", "genes/genes.gtf", "fasta/genome.fa", "fasta/genome.fa.fai",
                      "star/Genome", "star/SA", "star/SAindex", "star/geneInfo.tab", "star/chrName.txt"],
    "bd_ref": ["reference_provenance.json", "BD_GRCh38-2020-A.tar.gz", "features.tsv.gz",
               "reference.chrnames.txt"],
    "singleron_ref": ["celescope_genome.config", "Genome", "SA", "SAindex", "geneInfo.tab",
                      "chrNameLength.txt", "genomeParameters.txt", "sjdbList.fromGTF.out.tab"],
    "paneldir": [bcf + suffix for bcf in BCFS for suffix in ("", ".csi")],
}


def _secure(url):
    p = urllib.parse.urlsplit(url)
    require(p.scheme == "https" and p.hostname and not p.username and not p.password,
            "Reference mirror must be an HTTPS URL without embedded credentials")
    return url


def _vcf_label(label):
    """Reject explicit conflicts without requiring mirrors to use the original name."""
    # The distributed hg38 list retains legacy build metadata in its header.
    versions = re.findall(r"(?<![a-z0-9])AF(\d+e-?\d+)(?!\d)", label, re.I)
    require(all(v.lower() in ("5e4", "5e-4") for v in versions),
            "Expected the AF5e4 SNP VCF")
    require(not re.search(r"(?<![a-z0-9])(?:hg1[89]|GRCh3[67]|b37|hs37d5)(?!\d)", label, re.I),
            "Expected the hg38 SNP VCF")


class _HTTPS(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, request, fp, code, msg, headers, newurl):
        return super().redirect_request(request, fp, code, msg, headers, _secure(newurl))


def _download(url, dest, mirrors=(), *, registry=False):
    """Resume only with a matching server validator. Never stream via system proxies."""
    native()
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}), _HTTPS())
    part = dest.with_name(dest.name + ".part")
    stamp = dest.with_name(dest.name + ".validator")
    require(not any(p.is_symlink() for p in (stamp, part, dest)), "Unsafe download cache entry")
    urls = (url, *mirrors) if mirrors else (url,) * 3
    for attempt, candidate in enumerate(urls):
        offset = part.stat().st_size if part.exists() else 0
        validator = stamp.read_text() if stamp.exists() else ""
        headers = {"User-Agent": "SCpowerLiter/1.1", "Accept-Encoding": "identity"}
        if offset and validator:
            headers.update({"Range": f"bytes={offset}-", "If-Range": validator})
        try:
            request = urllib.request.Request(_secure(candidate), headers=headers)
            if registry:
                _authorize(request, opener)
            with opener.open(request, timeout=30 if mirrors else 120) as src:
                if src.status == 206:
                    match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", src.headers.get("Content-Range", ""))
                    require("If-Range" in headers and match and int(match[1]) == offset
                            and int(match[2]) == int(match[3]) - 1, "Invalid download range")
                    size = int(match[3])
                else:
                    require(src.status == 200, "Unexpected HTTP response")
                    offset = 0
                    size = int(src.headers.get("Content-Length", 0))
                if "text/html" in src.headers.get("Content-Type", "").lower():
                    if dest.name == "1000G_hg38.zip":
                        raise zipfile.BadZipFile("Panel URL returned HTML")
                    raise OSError("Expected a reference archive, received an HTML page")
                if size and size - offset > shutil.disk_usage(dest.parent).free:
                    raise ValueError(f"Insufficient disk space for {dest.name} ({size} bytes)")
                print(f"Linux reference download {dest.name} ({size or 'streamed'} bytes)", flush=True)
                with part.open("ab" if offset else "wb") as out:
                    if not offset:
                        etag = src.headers.get("ETag", "")
                        stamp.write_text(etag if etag.startswith('"') else src.headers.get("Last-Modified", ""))
                    shutil.copyfileobj(src, out, 2**20)
            if not part.stat().st_size or (size and part.stat().st_size != size):
                raise OSError("Incomplete reference download")
            if dest.name == VCF:
                with gzip.open(part, "rb") as check:
                    if not check.readline(256).startswith(b"##fileformat=VCF"):
                        raise OSError("Expected a compressed SNP VCF")
            require(not dest.exists(), f"Cache entry already exists: {dest.name}")
            part.rename(dest)
            stamp.unlink(missing_ok=True)
            return
        except (OSError, HTTPException, EOFError) as exc:
            if getattr(exc, "code", None) == 416 or isinstance(exc, (gzip.BadGzipFile, EOFError)):
                stamp.unlink(missing_ok=True)
            if attempt == len(urls) - 1:
                raise RuntimeError(f"Could not download {dest.name} ({type(exc).__name__}). "
                                   "Configure a local archive or HTTPS mirror. See reference-downloads.md") from None
            print(f"Retrying {dest.name} after {type(exc).__name__}", flush=True)
            time.sleep(2 ** attempt)


def _authorize(request, opener):
    """Anonymous Docker Hub token limited to reading the public Numbat repository."""
    require(request.full_url.startswith(REGISTRY + "/"), "Unexpected registry")
    query = urllib.parse.urlencode({"service": "registry.docker.io", "scope": f"repository:{REPOSITORY}:pull"})
    with opener.open("https://auth.docker.io/token?" + query, timeout=30) as response:
        token = json.loads(response.read(65536))["token"]
    # The signed blob redirect may point to a different host. Do not send it the token.
    request.add_unredirected_header("Authorization", "Bearer " + token)


def _panel_layer():
    native()
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}), _HTTPS())
    request = urllib.request.Request(REGISTRY + "/manifests/" + MANIFEST, headers={
        "Accept": "application/vnd.docker.distribution.manifest.v2+json, application/vnd.oci.image.manifest.v1+json"})
    _authorize(request, opener)
    with opener.open(request, timeout=30) as response:
        manifest = response.read(2**20)
    # The OCI content address authenticates the manifest and binds the layer to it.
    require("sha256:" + hashlib.sha256(manifest).hexdigest() == MANIFEST, "Numbat image manifest mismatch")
    # In this immutable manifest the only large layer is the /data panel (17.92 GB).
    # In particular, never use the image's separate AF5e2 SNP resource.
    candidates = [d for d in json.loads(manifest)["layers"] if 15_000_000_000 <= d["size"] <= 22_000_000_000]
    require(len(candidates) == 1 and re.fullmatch("sha256:[0-9a-f]{64}", candidates[0]["digest"]),
            "Expected one Numbat hg38 reference layer")
    return candidates[0]


def _image_panel(cache, dest):
    """Read one OCI layer, not a container filesystem. No container is started."""
    native()
    descriptor = _panel_layer()
    size, digest = descriptor["size"], descriptor["digest"]
    cache.mkdir(parents=True, exist_ok=True)
    layer = cache / ("numbat-" + digest.split(":")[1] + ".tar.gz")
    if not layer.exists():
        _download(REGISTRY + "/blobs/" + digest, layer, registry=True)
    require(not layer.is_symlink() and layer.stat().st_size == size, "Truncated Numbat layer")
    # Verify the exact compressed bytes required by the OCI manifest before parsing the tar.
    with layer.open("rb") as src:
        check = hashlib.sha256()
        for block in iter(lambda: src.read(2**20), b""):
            check.update(block)
        require("sha256:" + check.hexdigest() == digest, "Numbat layer digest mismatch")
        src.seek(0)
        dest.mkdir()
        with tarfile.open(fileobj=src, mode="r|*", bufsize=2**20) as image:
            for entry in image:
                path = PurePosixPath(entry.name)
                if path.parent != PurePosixPath("data/1000G_hg38") or path.name not in NEEDED["paneldir"]:
                    continue
                require(entry.isreg(), "Unexpected non-regular panel member")
                with image.extractfile(entry) as data:
                    _copy_stream(data, dest / path.name)
    require(all(_exists(dest / bcf) for bcf in BCFS), "Incomplete Numbat image panel")


def _get_panel(cache, dest):
    try:
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".panel-") as tmp:
            staged = Path(tmp) / "panel"
            _panel(_source(cache, "PANEL"), staged)
            require(all(_exists(staged / bcf) for bcf in BCFS), "Incomplete Numbat archive")
            staged.rename(dest)
        return
    except (RuntimeError, zipfile.BadZipFile, EOFError, ValueError) as exc:
        if os.environ.get("SCPOWERLITER_PANEL_URL"):
            raise ValueError(f"Could not use SCPOWERLITER_PANEL_URL ({type(exc).__name__}). "
                             "Check the Linux hg38 panel archive or HTTPS mirror.") from None
    print("Panel ZIP unavailable. Trying the official Numbat reference layer on Docker Hub.", flush=True)
    try:
        _image_panel(cache, dest)
    except (OSError, RuntimeError, HTTPException, EOFError, KeyError, ValueError, tarfile.TarError) as exc:
        raise RuntimeError(
            f"Cannot prepare Numbat 1000G_hg38 ({type(exc).__name__}). Check Linux HTTPS access to "
            "pklab.med.harvard.edu, auth.docker.io and registry-1.docker.io. Set "
            "SCPOWERLITER_PANEL_URL=/srv/archives/1000G_hg38.zip or site.json references.paneldir "
            "to the existing Linux folder with chr1..22.genotypes.bcf.") from None


def _source(cache, key):
    filename, default = SOURCES[key]
    url = os.environ.get(f"SCPOWERLITER_{key}_URL", default)
    if key == "VCF":
        _vcf_label(Path(url).name if Path(url).is_absolute()
                   else urllib.parse.unquote(PurePosixPath(urllib.parse.urlsplit(url).path).name))
    if Path(url).is_absolute():
        return nonempty(Path(url))
    if url != default:
        # A prior, possibly invalid response from the default site must not mask
        # a subsequently configured archive on a different mirror.
        host = urllib.parse.urlsplit(_secure(url)).hostname
        require(host not in (".", "..") and re.fullmatch(r"[A-Za-z0-9.:_-]+", host),
                "Invalid mirror host")
        cache = cache / ("mirror-" + host)
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / filename
    if not path.exists():
        _download(url, path, VCF_MIRRORS if key == "VCF" and url == default else ())
    return nonempty(path)


def _copy_stream(src, dest):
    with dest.open("xb") as out:
        shutil.copyfileobj(src, out, 2**20)


def _unpack_tx(archive, dest):
    """Extract only regular files below the expected 10x reference directory."""
    dest.mkdir()
    with tarfile.open(archive, mode="r|gz", bufsize=2**20) as src:
        for entry in src:
            path = PurePosixPath(entry.name)
            require(not path.is_absolute() and ".." not in path.parts and "\\" not in entry.name,
                    "Unsafe 10x archive path")
            if not path.parts or path.parts[0] != TX or entry.isdir():
                continue
            require(entry.isreg() and len(path.parts) > 1, "Unexpected link or device in 10x archive")
            file = dest.joinpath(*path.parts[1:])
            file.parent.mkdir(parents=True, exist_ok=True)
            with src.extractfile(entry) as data:
                _copy_stream(data, file)
    gtf = dest / "genes/genes.gtf"
    if not gtf.exists() and gtf.with_suffix(".gtf.gz").exists():
        with gzip.open(gtf.with_suffix(".gtf.gz"), "rb") as src:
            _copy_stream(src, gtf)
    metadata = json.loads(nonempty(dest / "reference.json").read_text())
    require(metadata["genomes"] == ["GRCh38"] and metadata["version"] == "2020-A", "Wrong 10x reference")


def _make_mask(table, fai, output):
    """Convert UCSC rmsk's zero-based half-open intervals to one-based inclusive GTF."""
    with fai.open() as src:
        lengths = {k: int(n) for k, n, *_ in map(str.split, src)}
    seen = set()
    with gzip.open(table, "rt") as src, output.open("x") as out:
        for i, line in enumerate(src, 1):
            fields = line.rstrip("\n").split("\t")
            require(len(fields) == 17, f"Expected 17 UCSC rmsk fields on row {i}")
            chrom, left, right, _, strand = fields[5:10]
            if chrom not in lengths:
                continue
            start, end = int(left) + 1, int(right)
            if not (1 <= start <= end <= lengths[chrom] and strand in ("+", "-")):
                raise ValueError(f"Invalid hg38 RepeatMasker coordinate on row {i}")
            seen.add(chrom)
            out.write(f'{chrom}\trmsk\texon\t{start}\t{end}\t.\t{strand}\t.\t'
                      f'gene_id "rmsk{i}"; transcript_id "rmsk{i}";\n')
    require({f"chr{i}" for i in range(1, 23)} <= seen, "Incomplete hg38 repeat mask")


def _panel(archive, dest):
    """Select only the 22 autosomes. Ignore unrelated zip directories and metadata."""
    dest.mkdir()
    with zipfile.ZipFile(archive) as src:
        for entry in src.infolist():
            path = PurePosixPath(entry.filename)
            if path.name not in NEEDED["paneldir"] or entry.is_dir():
                continue
            require(not path.is_absolute() and ".." not in path.parts and
                    (entry.external_attr >> 16) & 0o170000 in (0, 0o100000), "Unsafe panel archive")
            with src.open(entry) as data:
                _copy_stream(data, dest / path.name)


def _index_panel(dest):
    for name in BCFS:
        bcf = nonempty(dest / name)
        if not (dest / (name + ".csi")).exists():
            if shutil.which("bcftools"):
                subprocess.run(["bcftools", "index", "--csi", bcf], check=True)
            else:
                from pysam import bcftools
                bcftools.index("--csi", str(bcf))


def _exists(path):
    return path.is_file() and path.stat().st_size > 0


def _complete(key, path, final=None):
    if key not in NEEDED:
        return _exists(path)
    if not all(_exists(path / name) for name in NEEDED[key]):
        return False
    if key == "singleron_ref":
        config = configparser.ConfigParser(interpolation=None)
        try:
            config.read(path / "celescope_genome.config")
            files = config["files"]
            for key in ("fasta", "gtf", "mt_gene_list"):
                if key == "mt_gene_list" and files.get(key) in (None, "", "None"):
                    continue
                name = Path(files[key])
                # A staged index may already record its final absolute paths.
                if final and name.is_relative_to(final):
                    name = name.relative_to(final)
                if not _exists(path / name):
                    return False
        except (KeyError, configparser.Error, UnicodeError, OSError):
            return False
    return True


def _index_source(key, paths):
    if key == "transcriptome":
        required = [n for n in NEEDED[key] if n != "fasta/genome.fa.fai"]
    elif key == "paneldir":
        required = BCFS
    else:
        return None
    return next((p for p in paths if all(_exists(p / n) for n in required)), None)


def _build(key, dest, cfg, cache, prior):
    refs = cfg["references"]
    if key == "transcriptome":
        fai = "fasta/genome.fa.fai"
        if prior:
            # Complete an existing read-only reference without writing to its source.
            dest.mkdir()
            for child in prior.iterdir():
                if child.name != "fasta":
                    (dest / child.name).symlink_to(child)
            (dest / "fasta").mkdir()
            (dest / "fasta/genome.fa").symlink_to(prior / "fasta/genome.fa")
        else:
            _unpack_tx(_source(cache, "GEX"), dest)
        if not (dest / fai).exists():
            subprocess.run(["samtools", "faidx", nonempty(dest / "fasta/genome.fa")], check=True)
    elif key == "mask_gtf":
        _make_mask(_source(cache, "RMSK"), Path(refs["transcriptome"]) / "fasta/genome.fa.fai", dest)
    elif key == "snpvcf":
        path = _source(cache, "VCF")
        with gzip.open(path, "rt") as src:
            require(src.readline().startswith("##fileformat=VCF"), "Expected a gzip-compressed SNP VCF")
        shutil.copyfile(path, dest)
    elif key == "paneldir":
        if prior:
            dest.mkdir()
            for name in NEEDED[key]:
                if _exists(prior / name):
                    (dest / name).symlink_to(prior / name)
        else:
            _get_panel(cache, dest)
        _index_panel(dest)
    elif key == "gex_features":
        from gex_template import build
        build(Path(refs["transcriptome"]), dest)
    elif key == "bd_ref":
        subprocess.run([sys.executable, HERE / "bd_reference.py", "--source", refs["transcriptome"],
                        "--target", dest, "--target-features", refs["gex_features"],
                        "--rhapsody", cfg["tools"]["rhapsody"], "--threads", str(cfg["threads"]),
                        "--memory-gib", str(cfg.get("memory_gb", 96))], check=True)
        # The build directory is renamed once complete. Record final archive and table paths.
        meta = dest / "reference_provenance.json"
        info = json.loads(meta.read_text())
        for record, field in ((info, "reference_archive"), (info["feature_table"], "path")):
            record[field] = str(Path(refs[key]) / Path(record[field]).name)
        meta.write_text(json.dumps(info, indent=2) + "\n")
    elif key == "singleron_ref":
        setup = dest.parent / "index.json"
        setup.write_text(json.dumps({"threads": min(cfg["threads"], 20), "tools": cfg["tools"],
                                     "references": dict(refs, singleron_ref=str(dest))}))
        subprocess.run([sys.executable, HERE / "singleron.py", "--config", setup, "--build-ref"], check=True)
        meta = dest / "celescope_genome.config"
        meta.write_text(meta.read_text().replace(str(dest) + "/", refs[key] + "/"))
    else:
        raise ValueError(f"Unknown reference {key}")


def _prepare(cfg, base, install):
    refs = cfg.setdefault("references", {})
    kind = cfg["samples"][0]["platform"]
    names = {"transcriptome": (TX,), "mask_gtf": ("hg38_rmsk.gtf", "hg38.rmsk.gtf"),
             "snpvcf": (VCF,), "paneldir": ("1000G_hg38",)}
    if kind in ("bd", "singleron"):
        names["gex_features"] = ("2020-A.gex.tsv.gz", "BD_GRCh38-2020-A/features.tsv.gz",
                                 "bd/features.tsv.gz")
        if kind == "bd":
            names["bd_ref"] = ("BD_GRCh38-2020-A", "bd")
        else:
            names["singleron_ref"] = ("celescope-GRCh38-2020-A", "celescope2_hg38")
    roots = [base, *SHARED]
    if os.environ.get("SCPOWERLITER_REFS"):
        roots.insert(0, safe_path(os.environ["SCPOWERLITER_REFS"]))
    for key, aliases in names.items():
        paths = [folder / name for folder in roots for name in aliases]
        if key == "gex_features" and refs.get("bd_ref"):
            paths.insert(0, safe_path(refs["bd_ref"]) / "features.tsv.gz")
        if refs.get(key):
            paths.insert(0, safe_path(refs[key]))
        dest = base / aliases[0]
        if dest.exists() and not _complete(key, dest):
            dest = base / ("rebuilt-" + key) / aliases[0]
        paths.append(dest)
        found = next((p for p in paths if _complete(key, p)), None)
        if found:
            refs[key] = str(found)
            continue
        if not install:
            raise FileNotFoundError(f"Missing {key}: {paths[0]}. See references/reference-downloads.md")
        require(not os.path.lexists(dest), f"Review incomplete resource before proceeding: {dest}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        prior = _index_source(key, paths)
        print(f"Preparing {key} in {dest}", flush=True)
        refs[key] = str(dest)
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".scbuild-") as tmp:
            staged = Path(tmp) / dest.name
            _build(key, staged, cfg, base / "downloads", prior)
            require(_complete(key, staged, dest), f"Incomplete {key}. See references/reference-downloads.md")
            require(not os.path.lexists(dest), f"Output appeared during preparation: {dest}")
            staged.rename(dest)


def prepare(cfg, prefix: Path, *, install=True):
    """Fill one sample's references in place, reusing existing resources where possible."""
    native()
    require(len(cfg["samples"]) == 1 and cfg["samples"][0]["platform"] in ("10x", "bd", "singleron"),
            "Expected one 10x, BD WTA or Singleron sample")
    base = safe_path(str(prefix)) / "refs"
    try:
        _prepare(cfg, base, False)
        return
    except FileNotFoundError:
        if not install:
            raise
    import fcntl
    base.mkdir(parents=True, exist_ok=True)
    require(not base.is_symlink() and not (base / ".prepare.lock").is_symlink(),
            "Use SCPOWERLITER_REFS for a separate shared reference location")
    with (base / ".prepare.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _prepare(cfg, base, True)
