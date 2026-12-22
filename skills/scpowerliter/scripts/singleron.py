#!/usr/bin/env python3
"""Linux adapter for one demultiplexed Singleron GEXSCOPE RNA library."""
import argparse
import configparser
import csv
import errno
import filecmp
import gzip
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys

from bd_export import text_input
from singleron_export import export_matrices, load_template


FEATURES = 36601
SOLO = "GeneFull_Ex50pAS"
PILOT_VERSION = "2.2.2"
PILOT_CHEMISTRY = "scopeV3.0.1"
MIN_R1 = {"GEXSCOPE-V1": 69, "GEXSCOPE-V2": 72, "GEXSCOPE-V3": 52}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def file(path):
    check(path.is_file() and path.stat().st_size, f"Missing or empty file: {path}")
    return path


def stamp(path):
    stat = file(path).stat()
    return dict(path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def directory(value):
    # CeleScope writes shell commands internally, including the reference path.
    p = Path(value)
    check(p.is_absolute() and ".." not in p.parts and re.fullmatch(r"[/\w.+-]+", value),
          f"Use absolute paths without spaces or shell metacharacters: {value}")
    return p


def versions(chemistry):
    for tool in ("celescope", "STAR", "samtools", "bash", "gzip", "zcat"):
        check(shutil.which(tool), f"{tool} not found. See references/singleron.md")
    exe = Path(shutil.which("celescope")).resolve()
    py = file(exe.with_name("python"))
    version = subprocess.check_output(
        [py, "-c", "from importlib.metadata import version; print(version('celescope'))"],
        text=True).strip()
    star = subprocess.check_output(["STAR", "--version"], text=True).strip()
    if version == PILOT_VERSION:
        check(chemistry in (None, "GEXSCOPE-V2"), "This 2.2.2 workflow requires GEXSCOPE-V2")
        check(subprocess.check_output([exe, "--version"], text=True).strip() == version,
              "CeleScope executable and its Python package differ")
        help_text = subprocess.check_output([exe, "rna", "starsolo", "--help"], text=True,
                                            stderr=subprocess.STDOUT)
        for flag in ("--fq1", "--fq2", "--genomeDir", "--chemistry", "--thread", "--outdir",
                     "--soloFeatures", "--STAR_param"):
            check(flag in help_text, f"Check CeleScope RNA installation: missing {flag}")
    else:
        required = (2, 16) if chemistry == "GEXSCOPE-V3" else (2, 15)
        check(required <= tuple(map(int, version.split(".")[:2])) < (3, 0),
              f"CeleScope {version} unsupported. Use 2.2.2 for V2 or review the modern entry point")
        check(shutil.which("multi_rna") and exe.parent == Path(shutil.which("multi_rna")).resolve().parent,
              "celescope and multi_rna must belong to the same environment")
    return {"celescope": version, "STAR": star, "python": str(py)}


def source_files(source):
    meta = json.loads(file(source / "reference.json").read_text(encoding="utf-8"))
    check(meta["genomes"] == ["GRCh38"] and meta["version"] == "2020-A",
          "Expected a single-genome 10x GRCh38-2020-A reference")
    fasta = file(source / "fasta/genome.fa")
    gtf = file(source / "genes/genes.gtf")
    fai = file(source / "fasta/genome.fa.fai")
    with fai.open() as fh:
        contigs = [tuple(row.split()[:2]) for row in fh]
    check({("chr1", "248956422"), ("chrM", "16569"), ("chrX", "156040895"),
           ("chrY", "57227415")} <= set(contigs), "Expected GRCh38 with chr-prefixed names")
    genes, mt = {}, set()
    with gtf.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'\b(gene_id|gene_name) "([^"]+)"', fields[8]))
            check(attrs["gene_id"] not in genes, "Duplicate gene ID in reference")
            genes[attrs["gene_id"]] = attrs["gene_name"]
            if fields[0] == "chrM":
                mt.add(attrs["gene_id"])
    check(len(genes) == FEATURES and mt, "Expected GRCh38-2020-A with 36601 genes and chrM")
    return fasta, gtf, contigs, genes, mt


def match_template(genes, template):
    rows = load_template(template)
    check([(gene, symbol) for gene, symbol, _ in rows] == list(genes.items()),
          "10x template gene IDs, symbols or order differ from genes.gtf")


def reference(source, ref, threads, build, software, template):
    check(ref.resolve() != source.resolve() and source.resolve() not in ref.resolve().parents,
          "Keep the CeleScope index outside the 10x reference")
    if not build:
        check((ref / "celescope_genome.config").is_file(),
              "No CeleScope index. Run singleron.py --config /absolute/config.json --build-ref")
    fasta, gtf, contigs, genes, mt = source_files(source)
    match_template(genes, template)
    names = {genes[gene] for gene in mt}
    mt_file = ref / "mt_gene_list.txt"
    if build:
        ref.mkdir(parents=True, exist_ok=True)
        check(not any(ref.iterdir()), "Use an empty directory for --build-ref")
        (ref / "genome.fa").symlink_to(fasta)
        (ref / "genes.gtf").symlink_to(gtf)
        mt_file.write_text("".join(name + "\n" for name in sorted(names)))
        subprocess.run(["celescope", "rna", "mkref", "--genome_name", "GRCh38_2020_A",
                        "--fasta", "genome.fa", "--gtf", "genes.gtf",
                        "--mt_gene_list", mt_file.name, "--thread", str(threads)],
                       cwd=ref, check=True)

    config = configparser.ConfigParser(interpolation=None)
    config.read(file(ref / "celescope_genome.config"))
    check(config["meta"]["genome_type"] == "rna", "Expected a CeleScope RNA index")
    for key, path in (("fasta", fasta), ("gtf", gtf)):
        name = Path(config["files"][key])
        actual = file(ref / name)
        check(actual.samefile(path) or filecmp.cmp(actual, path, shallow=False),
              f"Wrong CeleScope source file for {key}. Rebuild with --build-ref")
    mt_name = config["files"].get("mt_gene_list")
    if mt_name not in ("None", "", None):
        check(set(file(ref / mt_name).read_text().splitlines()) == names, "chrM gene list mismatch")
    for name in ("Genome", "SA", "SAindex", "genomeParameters.txt", "sjdbList.fromGTF.out.tab"):
        file(ref / name)
    with file(ref / "chrNameLength.txt").open() as fh:
        check([tuple(row.split()) for row in fh] == contigs, "STAR contigs differ from FASTA")
    with file(ref / "geneInfo.tab").open() as fh:
        n = int(next(fh))
        entries = [tuple(row.rstrip("\n").split("\t")[:2]) for row in fh]
        check(n == len(entries) == FEATURES and dict(entries) == genes,
              "STAR gene IDs or symbols differ from the 10x template")
    software["mkref_celescope"] = config["meta"]["celescope_version"]
    return mt


def input_stamps(sample):
    return [dict(r1=stamp(Path(r1)), r2=stamp(Path(r2))) for r1, r2 in sample["pairs"]]


def inputs(sample, software):
    kit = sample["chemistry"]
    check(sample["platform"] == "singleron" and kit in MIN_R1, f"Expected one of {list(MIN_R1)}")
    check(type(sample["read_pairs"]) is int and sample["read_pairs"] > 0, "Invalid read_pairs")
    pairs = sample["pairs"]
    check(isinstance(pairs, list) and pairs, "Supply RNA read pairs")
    seen, stats = set(), []
    for pair in pairs:
        check(isinstance(pair, list) and len(pair) == 2, "Each lane requires [R1,R2]")
        for name, minimum in zip(pair, (MIN_R1[kit], 50)):
            check(Path(name).is_absolute() and name.endswith((".fq.gz", ".fastq.gz")),
                  "Use absolute paths to gzipped FASTQs")
            path = file(directory(name))
            stat = path.stat()
            key = stat.st_dev, stat.st_ino
            check(key not in seen, "A FASTQ occurs more than once")
            seen.add(key)
            if software["celescope"] == PILOT_VERSION:
                continue
            with gzip.open(path, "rb") as fq:
                check(fq.readline(16384).startswith(b"@") and len(fq.readline(16384).strip()) >= minimum,
                      f"Check {kit} and read orientation. Expected at least {minimum} bases in {name}")
    stamps = input_stamps(sample)
    if software["celescope"] == PILOT_VERSION:
        helper = Path(__file__).with_name("singleron_chemistry.py")
        for r1, r2 in pairs:
            result = json.loads(subprocess.check_output([software["python"], "-B", helper, r1, r2], text=True))
            check(result["label"] == PILOT_CHEMISTRY and result["checked_pairs"] == 10000,
                  f"Unexpected chemistry check: {result}")
            stats.append(result)
        check(stamps == input_stamps(sample), "FASTQ changed during chemistry detection")
    return dict(inputs=stamps, chemistry_checks=stats)


def quantify(work, sample, ref, threads, software, sort_gib):
    sid = sample["id"]
    work.mkdir(parents=True, exist_ok=False, mode=0o700)
    env = dict(os.environ, TMPDIR=str(work), TEMP=str(work), TMP=str(work), PYTHONDONTWRITEBYTECODE="1")
    if software["celescope"] == PILOT_VERSION:
        first, second = zip(*sample["pairs"])
        step = work / sid / "00.starsolo"
        command = ["celescope", "rna", "starsolo", "--sample", sid, "--genomeDir", str(ref),
                   "--fq1", ",".join(first), "--fq2", ",".join(second),
                   "--chemistry", PILOT_CHEMISTRY, "--thread", str(threads), "--outdir", str(step),
                   "--soloFeatures", SOLO, f"--STAR_param=--limitBAMsortRAM {sort_gib * 2**30}"]
        subprocess.run(command, cwd=work, env=env, check=True)
        return
    links = work / "lanes"
    links.mkdir()
    with (work / "rna.mapfile").open("x") as table:
        for lane, pair in enumerate(sample["pairs"], 1):
            prefix = f"lane{lane:06d}"
            for mate, src in enumerate(pair, 1):
                (links / f"{prefix}_{mate}.fq.gz").symlink_to(src)
            table.write(f"{prefix}\t{links}\t{sid}\n")
    subprocess.run(["multi_rna", "--mapfile", "./rna.mapfile", "--genomeDir", ref,
                    "--thread", str(threads), "--chemistry", sample["chemistry"],
                    "--soloCellFilter", "EmptyDrops_CR", "--report_soloFeature", SOLO,
                    "--outFilterMatchNmin", "50", "--mod", "shell", "--steps_run", "sample,starsolo"],
                   cwd=work, env=env, check=True)
    script = file(work / "shell" / f"{sid}.sh")
    subprocess.run(["bash", "-eo", "pipefail", script], cwd=work, env=env, check=True)


def preserve(src, dest):
    # Native outs may contain symlinks. The delivered file must survive moving the work tree.
    path = file(src).resolve(strict=True)
    try:
        os.link(path, dest)
    except OSError as exc:
        if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EOPNOTSUPP):
            raise
        shutil.copyfile(path, dest)


def mex_part(folder, name):
    options = [p for p in (folder / name, folder / (name + ".gz")) if p.is_file()]
    check(len(options) == 1, f"Expected exactly one {name} or {name}.gz in {folder}")
    return file(options[0])


def find_summary(native, sample, reuse):
    """Only associate the selected matrix with its own STARsolo report."""
    sid = sample["id"]
    if not reuse:
        matches = list(native.resolve().parent.glob(f"*.starsolo/{sid}_Solo.out/{SOLO}/Summary.csv"))
        check(len(matches) == 1, "Expected one STARsolo Summary.csv for the reported feature")
        return file(matches[0])
    if sample.get("summary_csv"):
        explicit = Path(sample["summary_csv"])
        check(explicit.is_absolute(), "summary_csv must be absolute")
        return file(explicit)
    if (native / "Summary.csv").exists():
        return file(native / "Summary.csv")
    # Several STARsolo features can coexist. Follow the actual matrix, not the newest CSV.
    matrix = mex_part(native / "filtered", "matrix.mtx")
    candidates = set()
    for root in {native.parent, native.resolve().parent}:
        candidates.update(path.resolve() for path in root.glob(f"*.starsolo/{sid}_Solo.out/*/Summary.csv"))
    matches = [p for p in candidates if any(m.is_file() and m.samefile(matrix)
               for m in (p.parent / "filtered").glob("matrix.mtx*"))]
    if len(matches) == 1:
        return file(matches[0])
    check(len(candidates) <= 1, "Several STARsolo reports found. Set this sample's summary_csv")
    return file(candidates.pop()) if candidates else None


def check_summary(summary, sample, cells):
    with summary.open(encoding="utf-8-sig") as fh:
        metrics = {row[0].strip(): row[1].strip() for row in csv.reader(fh) if len(row) >= 2}
    reads = int(metrics["Number of Reads"])
    check(reads >= cells > 0 and int(metrics["Estimated Number of Cells"]) == cells,
          "STARsolo counts disagree with the filtered matrix or read count")
    if sample.get("read_pairs") is not None:
        check(reads == sample["read_pairs"], f"STARsolo saw {reads} pairs, expected {sample['read_pairs']}")
    if sample.get("chemistry") and metrics.get("Chemistry"):
        actual = metrics["Chemistry"]
        check(("GEXSCOPE-V2" if actual == PILOT_CHEMISTRY else actual) == sample["chemistry"],
              "Chemistry disagrees with Summary.csv")
    return reads


def check_pilot(outs, s, template):
    """Check a completed single-lane 2.2.2 run without modifying its validation record."""
    sid = s["id"]
    record = json.loads(file(outs / "validation.json").read_text(encoding="utf-8"))
    expect = dict(status="COMPLETED", sample=sid, reference="GRCh38-2020-A", count_mode=SOLO,
                  chemistry=PILOT_CHEMISTRY, celescope=PILOT_VERSION)
    check(s["platform"] == "singleron" and s.get("chemistry") == "GEXSCOPE-V2"
          and all(record.get(k) == v for k, v in expect.items()), f"{sid}: pilot identity or parameters differ")
    check("pairs" in s and [record["inputs"]] == input_stamps(s),
          f"{sid}: expected the original pilot FASTQ pair")
    parts = ["possorted_genome_bam.bam", "possorted_genome_bam.bam.bai",
             "Summary.csv", "web_summary.html", "Log.final.out"]
    expected = load_template(template)
    for kind in ("raw", "filtered"):
        folder = kind + "_feature_bc_matrix"
        parts.extend(f"{folder}/{name}.gz" for name in ("features.tsv", "barcodes.tsv", "matrix.mtx"))
        check(record[kind]["features"] == FEATURES and load_template(outs / folder / "features.tsv.gz") == expected,
              f"{sid}: {kind} features differ from the configured template")
    for part in parts:
        current, saved = stamp(outs / part), record["artifacts"][part]
        check(all(current[k] == saved[k] for k in ("bytes", "mtime_ns")), f"Pilot artifact changed: {part}")
    cells = record["filtered"]["barcodes"]
    summary = outs / "Summary.csv"
    reads = check_summary(summary, s, cells)
    check(record["qc"]["estimated_cells"] == cells and record["qc"]["input_reads"] == reads
          and record["filtered"]["zero_umi_barcodes"] == 0 and record["filtered"]["detected_genes"] > 0,
          f"{sid}: pilot QC inconsistent")
    return dict(passed=True, sample=sid, platform="singleron", features=FEATURES, cells=cells,
                chemistry="GEXSCOPE-V2", read_pairs=reads, summary_csv=str(summary))


def inspect_native(native, sample, reuse):
    sid = sample["id"]
    pilot = native.parent.name == "native" and native.parent.parent.name.startswith(sid + ".")
    check(native.is_dir() and native.name == "outs" and (native.parent.name == sid or pilot),
          f"Expected {sid}/outs or {sid}.<run>/native/outs")
    report = native / f"{sid}_report.html"
    if not report.exists():
        report = native.resolve().parent / report.name
    if not report.exists():
        report = native.parent / report.name
    file(report)
    if reuse and sample.get("chemistry"):
        # Some legacy reports list the kit only in the HTML, not in STARsolo metrics.
        kits = set()
        with report.open("rb") as fh:
            tail = b""
            while chunk := fh.read(65536):
                data = tail + chunk
                kits.update(m.decode() for m in re.findall(rb"GEXSCOPE-V[123]\b", data))
                if PILOT_CHEMISTRY.encode() in data:
                    kits.add("GEXSCOPE-V2")
                tail = data[-32:]
        if len(kits) == 1:
            check(sample["chemistry"] in kits, "Chemistry disagrees with the CeleScope report")
    bam = file(native / f"{sid}_Aligned.sortedByCoord.out.bam")
    subprocess.run(["samtools", "quickcheck", "-v", bam], check=True)
    header = subprocess.check_output(["samtools", "view", "-H", bam], text=True)
    check(any(line.startswith("@HD\t") and "SO:coordinate" in line.split("\t") for line in header.splitlines()),
          "Expected a coordinate-sorted STARsolo BAM")
    summary = find_summary(native, sample, reuse)
    for kind in ("filtered", "raw"):
        for name in ("features.tsv", "matrix.mtx", "barcodes.tsv"):
            mex_part(native / kind, name)
    with text_input(mex_part(native / "filtered", "barcodes.tsv")) as fh:
        barcodes = [line.rstrip("\r\n") for line in fh]
    cells = len(barcodes)
    check(cells > 0 and cells == len(set(barcodes)) and all(re.fullmatch(r"\S+", b) for b in barcodes),
          "Filtered barcodes must be non-empty, unique and free of whitespace")
    reads = None
    if summary:
        reads = check_summary(summary, sample, cells)
    else:
        check(sample.get("read_pairs") is None,
              "Cannot verify read_pairs without Summary.csv. Set summary_csv or omit read_pairs")
        print(f"{sid}: no STARsolo Summary.csv. Original read count unavailable.", file=sys.stderr)
    return report, summary, bam, cells, reads


def deliver(native, destination, sample, template, mt, software=None, *, context=None, preflight=False):
    reuse = "native_outs" in sample
    report, summary, source_bam, cells, reads = inspect_native(native, sample, reuse)
    if preflight:
        print(f"{sample['id']}: existing CeleScope files found, {cells} filtered barcodes")
        return
    destination.mkdir(parents=True, exist_ok=False)
    stage = destination / ".singleron"
    stage.mkdir()
    matrices = export_matrices(native / "raw", native / "filtered", stage, template,
                               expected_features=FEATURES, mt_gene_ids=mt)
    check(matrices["filtered"]["barcodes"] == cells and matrices["filtered"]["detected_genes"] > 0,
          "Check filtered barcodes or empty expression")
    preserve(report, stage / report.name)
    preserve(stage / report.name, stage / "web_summary.html")
    if summary:
        preserve(summary, stage / "Summary.csv")
    if not reuse and software["celescope"] == PILOT_VERSION:
        log = native.resolve().parent / "00.starsolo" / f"{sample['id']}_Log.final.out"
        preserve(log, stage / "Log.final.out")
    bam = stage / "possorted_genome_bam.bam"
    preserve(source_bam, bam)
    subprocess.run(["samtools", "index", "-b", bam], check=True)
    file(Path(str(bam) + ".bai"))
    subprocess.run(["samtools", "idxstats", bam], check=True, stdout=subprocess.DEVNULL)
    if not reuse:
        check(context["inputs"] == input_stamps(sample), "FASTQ changed during quantification")
        check(context["feature_template"] == stamp(template), "Template changed during quantification")
    scope = "Existing CeleScope output adaptation only" if reuse else "CeleScope output adaptation"
    if not summary:
        scope += " (no STARsolo Summary.csv, read count unavailable)"
    record = dict(**matrices, **(context or {}), sample=sample["id"], platform="singleron",
                  chemistry=sample.get("chemistry"), reference="GRCh38-2020-A",
                  software=software, solo_feature=None if reuse else SOLO,
                  cell_filter=None if reuse else "EmptyDrops_CR",
                  read_pairs=reads, cells=cells, features=FEATURES, native=str(native),
                  declared_read_pairs=sample.get("read_pairs"),
                  summary_csv=str(summary) if summary else None, passed=True, scope=scope)
    (stage / "validation.json").write_text(json.dumps(record, indent=2) + "\n")
    stage.rename(destination / "outs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--sample")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--preflight", action="store_true")
    modes.add_argument("--build-ref", action="store_true")
    args = parser.parse_args()
    check(sys.platform == "linux" and "microsoft" not in platform.release().lower()
          and "WSL_DISTRO_NAME" not in os.environ, "Run on a native Linux server")
    check(args.config.is_absolute(), "Provide an absolute config path")
    cfg = json.loads(args.config.read_text(encoding="utf-8-sig"))
    from checks import output_root

    tools = cfg.get("tools", {}).get("singleron_bin")
    if tools:
        os.environ["PATH"] = str(directory(tools)) + os.pathsep + os.environ["PATH"]
    threads = cfg.get("threads")
    source = directory(cfg["references"]["transcriptome"])
    template = file(directory(cfg["references"]["gex_features"]))
    if args.build_ref:
        check(type(threads) is int and 1 <= threads <= 20, "Use 1–20 threads for CeleScope")
        ref = directory(cfg["references"]["singleron_ref"])
        reference(source, ref, threads, True, versions(None), template)
        print(f"Validated CeleScope reference: {ref}")
        return
    sid = args.sample
    check(sid and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", sid), "Specify a valid --sample")
    matches = [s for s in cfg["samples"] if s["id"] == sid]
    check(len(matches) == 1, f"Expected one sample matching {sid}")
    sample = matches[0]
    check(sample["platform"] == "singleron", "Expected a Singleron sample")
    root = directory(cfg["root"])
    work = root / "Program/work" / sid
    dest = output_root(cfg) / sid
    check(all(p.resolve().is_relative_to(root.resolve()) for p in (work, dest)),
          "Keep work and delivered output inside the project root")
    check(not os.path.lexists(dest), f"Inspect existing results before restarting: {dest}")
    if "native_outs" in sample:
        native = Path(sample["native_outs"])
        check(native.is_absolute(), "native_outs must be an absolute path to the existing outs directory")
        check(not any(k in sample for k in ("pairs", "adt", "multiplex", "vdj", "atac")),
              "Provide only native_outs for an existing single-library GEXSCOPE sample")
        check(not dest.resolve().is_relative_to(native.resolve().parent),
              "Choose an output root outside the original sample directory")
        check(shutil.which("samtools"), "samtools is required for existing BAM files")
        if sample.get("chemistry") is not None:
            check(sample["chemistry"] in MIN_R1, f"Expected one of {list(MIN_R1)}")
        if sample.get("read_pairs") is not None:
            check(type(sample["read_pairs"]) is int and sample["read_pairs"] > 0, "Invalid read_pairs")
        _, _, _, genes, mt = source_files(source)
        match_template(genes, template)
        deliver(native, dest, sample, template, mt, preflight=args.preflight)
        if not args.preflight:
            print(dest / "outs")
        return
    check(type(threads) is int and 1 <= threads <= 20, "Use 1–20 threads for CeleScope")
    sort_gib = cfg.get("star_sort_gib", 32)
    check(type(sort_gib) is int and sort_gib > 0, "star_sort_gib must be a positive integer")
    ref = directory(cfg["references"]["singleron_ref"])
    legacy = root / "out_Singleron" / sid
    check(legacy.resolve().is_relative_to(root.resolve()), "Keep out_Singleron under the project root")
    for path in (work, legacy):
        check(not os.path.lexists(path), f"Inspect existing analysis before restarting: {path}")
    software = versions(sample["chemistry"])
    context = inputs(sample, software)
    context.update(feature_template=stamp(template), reference_index=str(ref), threads=threads)
    if software["celescope"] == PILOT_VERSION:
        context.update(sort_memory_gib=sort_gib, detected_chemistry=PILOT_CHEMISTRY)
    mt = reference(source, ref, threads, False, software, template)
    if args.preflight:
        print(f"{sid} ready for CeleScope. {software}", json.dumps(context["chemistry_checks"]))
        return
    quantify(work, sample, ref, threads, software, sort_gib)
    native = work / sid / "outs"
    check(native.is_dir(), f"CeleScope did not create {native}")
    legacy.mkdir(parents=True, exist_ok=False)
    (legacy / "outs").symlink_to(os.path.relpath(native.resolve(), legacy.resolve()), target_is_directory=True)
    deliver(legacy / "outs", dest, sample, template, mt, software, context=context)
    print(dest / "outs")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, OSError, EOFError, subprocess.CalledProcessError,
            configparser.Error, StopIteration) as exc:
        sys.exit(f"Singleron: {exc}")
