"""Prepare one single-donor GEX library for the existing SCpowerLiter controller."""
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import warnings

from checks import CHEM, nonempty, require
from numbat import safe_path
from sc import native


def _key(text):
    return re.sub(r"[\s_'′.-]+", "", text.casefold())


def platform_name(platform):
    key = _key(platform).removesuffix("平台")
    if key in {"10x", "10×", "10xgenomics", "10xchromium", "chromium", "cellranger", "tenx"}:
        return "10x"
    if key in {"bd", "bdwta", "bdrhapsody", "bdrhapsodywta", "rhapsody", "碧迪"}:
        return "bd"
    if key in {"singleron", "新格元", "celescope", "gexscope", "gexscopev2", "新格元gexscope"}:
        return "singleron"
    raise ValueError("Choose 10x, BD Rhapsody WTA or Singleron (新格元) GEXSCOPE V2")


def _assay(kind, chemistry):
    key = "auto" if chemistry is None else _key(chemistry)
    if kind == "10x":
        # Cell Ranger detects the chemistry. Read lengths alone cannot identify the kit.
        choices = {_key(c): c for c in CHEM}
        choices.update({c[-2:]: c for c in CHEM})
        choices["auto"] = "auto"
        require(key in choices, "Use auto, SC3Pv2, SC3Pv3 or SC3Pv4 for 10x GEX")
        return {"chemistry": choices[key]}
    if kind == "bd":
        require(key in {"auto", "wta"}, "One-pair BD mode supports only unmultiplexed WTA")
        return {"assay": "WTA"}
    # The CeleScope detector must confirm the V2 profile before quantification.
    require(key in {"auto", "v2", "gexscopev2"}, "One-pair Singleron mode requires GEXSCOPE V2")
    return {"chemistry": "GEXSCOPE-V2"}


def _gzip(path):
    with path.open("rb") as stream:
        return stream.read(2) == b"\x1f\x8b"


def _header(path):
    opener = gzip.open if _gzip(path) else open
    with opener(path, "rb") as stream:
        line = stream.readline(16384)
    fields = line.split()
    require(line.startswith(b"@") and len(fields[0]) > 1 and line.endswith(b"\n"),
            "Expected a FASTQ record. Check the input type and compression")
    name = fields[0]
    mate = None
    if name.endswith((b"/1", b"/2")):
        mate = int(name[-1:])
        name = name[:-2]
    if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")):
        require(mate in (None, int(fields[1][:1])), "Conflicting FASTQ mate tags")
        mate = int(fields[1][:1])
    return name, mate


def _label(path):
    base = re.sub(r"(?:\.f(?:ast)?q)?(?:\.gz)?$", "", path.name, flags=re.I)
    match = re.search(r"(?:^|[._-])R?([12])(?:[._-]\d{3})?$", base, re.I)
    prefix = base[:match.start()] if match else base
    prefix = re.sub(r"(?:_S\d+)?_L\d{3}$", "", prefix, flags=re.I)
    return prefix, int(match[1]) if match else None


def sample_from_pair(r1, r2, platform, *, sample=None, donor=None, chemistry=None):
    """Check the first mate IDs before provisioning. sc.audit_inputs checks every read."""
    native()
    kind = platform_name(platform)
    assay = _assay(kind, chemistry)
    paths = [nonempty(Path(p).expanduser().absolute()) for p in (r1, r2)]
    require(not paths[0].samefile(paths[1]), "R1 and R2 refer to the same file")
    (a, first), (b, second) = map(_header, paths)
    require(a == b, "First read identifiers differ. Supply R1 and R2 of one library")
    (left, m1), (right, m2) = map(_label, paths)
    # Only complementary filename suffixes give orientation. A final number can be a sample ID.
    by_name = (m1, m2) if {m1, m2} == {1, 2} and left == right else None
    if first or second:
        require(first != second, "Both input headers identify the same mate")
        first = first or 3 - second
        require(not by_name or first == by_name[0], "Mate tags disagree with filenames. Check R1/R2")
    elif by_name:
        first = by_name[0]
    if first == 2:
        warnings.warn("R2 was supplied first. Using the detected R1, R2 order.", stacklevel=2)
        paths.reverse()
    if sample is None:
        label = re.sub(r"[^A-Za-z0-9_-]+", "_", left).strip("_-") if left == right else ""
        sample = label[:64] or "S01"
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", sample), "Invalid sample ID")
    if donor is None:
        donor = "D_" + sample.replace("-", "_")
    require(re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", donor), "Invalid donor ID")
    return dict(id=sample, donor=donor, platform=kind, pairs=[list(map(str, paths))], **assay)


def _usable(path, kind):
    try:
        safe_path(str(path))
    except ValueError:
        return False
    if kind == "bd":
        return bool(re.fullmatch(r"[A-Za-z0-9_-]+\.(?:fastq|fq)\.gz", path.name))
    return path.name.endswith((".fastq.gz", ".fq.gz"))


def _stamp(path):
    st = path.stat()
    return [str(path), st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns]


def _bd_records(stream, mate):
    """SRA can repeat the same description in both mates. Keep the original read ID."""
    while header := stream.readline():
        fields = header.split()
        require(header.startswith(b"@") and len(fields[0]) > 1, "Missing BD read name")
        key = fields[0]
        if key.endswith((b"/1", b"/2")):
            require(key.endswith(b"/%d" % mate), "BD mate suffix changed")
            key = key[:-2]
        if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")):
            require(fields[1].startswith(b"%d:" % mate), "BD mate tag changed")
        seq, plus, quality = stream.readline(), stream.readline(), stream.readline()
        require(plus.startswith(b"+") and seq.strip() and len(seq.rstrip()) == len(quality.rstrip()),
                "Malformed BD read or quality")
        label = plus[1:].split()
        require(not label or label[0] == fields[0][1:], "Conflicting BD plus-line identifier")
        yield key, seq, quality


def _stage_bd(sources, targets):
    from itertools import zip_longest
    a, b = sources
    distinct = False
    with (gzip.open if _gzip(a) else open)(a, "rb") as f1, \
            (gzip.open if _gzip(b) else open)(b, "rb") as f2, \
            gzip.open(targets[0], "xb", compresslevel=1) as r1, \
            gzip.open(targets[1], "xb", compresslevel=1) as r2:
        for i, (x, y) in enumerate(zip_longest(_bd_records(f1, 1), _bd_records(f2, 2)), 1):
            require(x and y and x[0] == y[0], f"BD mate ID/count mismatch at pair {i}")
            distinct = distinct or x[1] != y[1]
            r1.write(x[0] + b"/1\n" + x[1] + b"+\n" + x[2])
            r2.write(y[0] + b"/2\n" + y[1] + b"+\n" + y[2])
    require(distinct, "BD mates have identical sequences or are empty")


def stage_pair(sample, root):
    """Reuse gzipped inputs or stage safe aliases and gzip plain FASTQ on Linux only."""
    native()
    pair, = sample["pairs"]
    sources = [Path(p) for p in pair]
    compressed = list(map(_gzip, sources))
    mark_bd = sample["platform"] == "bd" and any(_header(p)[1] is None for p in sources)
    if not mark_bd and all(compressed) and all(_usable(p, sample["platform"]) for p in sources) and (
            sample["platform"] != "bd" or sources[0].name != sources[1].name):
        return sample
    root = safe_path(str(root))
    sid = sample["id"]
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", sid), "Invalid staging ID")
    base = root / "Program/inputs"
    require(root.resolve() != Path("/") and not root.resolve().is_relative_to("/home")
            and base.resolve().is_relative_to(root.resolve()), "Stage reads inside a data-disk project")
    base.mkdir(parents=True, exist_ok=True)
    dest = base / sid
    names = [f"{sid}_S1_L001_R{mate}_001.fastq.gz" for mate in (1, 2)]
    inputs = list(map(_stamp, sources))
    if not os.path.lexists(dest):
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            folder = Path(tmp)
            if mark_bd:
                print("BD WTA: validating pairs and adding mate suffixes in Program/inputs", flush=True)
                _stage_bd(sources, [folder / n for n in names])
            for src, name, gz in (() if mark_bd else zip(sources, names, compressed)):
                if gz:
                    (folder / name).symlink_to(src)
                else:
                    with src.open("rb") as raw, gzip.open(folder / name, "xb", compresslevel=1) as out:
                        shutil.copyfileobj(raw, out, length=1024 * 1024)
            require(inputs == list(map(_stamp, sources)), "Inputs changed while staging")
            info = dict(inputs=inputs, outputs=[_stamp(folder / n)[1:] for n in names])
            (folder / "sources.json").write_text(json.dumps(info))
            require(not os.path.lexists(dest), "Input directory appeared while staging")
            folder.rename(dest)
    require(dest.is_dir() and not dest.is_symlink(), "Review staged input directory")
    saved = json.loads((dest / "sources.json").read_text())
    require(saved["inputs"] == inputs and saved["outputs"] == [_stamp(dest / n)[1:] for n in names],
            "Staged files or original inputs changed. Use a fresh project directory")
    return dict(sample, pairs=[[str(dest / n) for n in names]])
