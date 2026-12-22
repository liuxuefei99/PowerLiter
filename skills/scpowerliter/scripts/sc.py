"""Plan on any OS. Inspect data and execute only on a native Linux server."""
import argparse
import csv
import gzip
import io
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import traceback
from contextlib import contextmanager, redirect_stderr, redirect_stdout
from itertools import zip_longest
from pathlib import Path

import numbat
from checks import (AUTOSOMES, CHEM, check_count, check_template, nonempty, numbat_tags,
                    output_root, panel_ids, refgenes, require)
from velocity import velocity

HERE = Path(__file__).resolve().parent
STEPS = ("count", "velocyto", "numbat")
KINDS = {"10x": "Cell Ranger", "bd": "BD Rhapsody WTA", "singleron": "CeleScope RNA"}
GEX = {"GEXSCOPE-V1": 69, "GEXSCOPE-V2": 72, "GEXSCOPE-V3": 52}


def native():
    require(sys.platform == "linux" and "microsoft" not in platform.release().lower()
            and "WSL_DISTRO_NAME" not in os.environ, "Use a native Linux server, not Windows or WSL")


def positive(x, name):
    require(type(x) is int and x > 0, f"{name} must be a positive integer")


def groups(cfg, donor):
    sets = {}
    for s in cfg["samples"]:
        d = s["donor"]
        if not donor or d == donor:
            sets.setdefault(d, []).append(s)
    require(sets, f"Unknown donor: {donor}")
    return sets


def manifest(cfg, measure=False):
    output_root(cfg)
    require(isinstance(cfg["samples"], list) and cfg["samples"], "Expected sample manifest")
    numbat.group(cfg, cfg["samples"][0]["donor"])
    refs = cfg["references"]
    keys = {"transcriptome", "mask_gtf", "snpvcf", "eagle", "gmap", "paneldir", "pileup_script"}
    seen = set()
    for s in cfg["samples"]:
        kind = s["platform"]
        if kind == "singleron":
            keys.add("gex_features")
        numbat_tags(s)
        if "native_outs" in s:
            require(kind == "singleron" and not any(k in s for k in ("pairs", "adt", "multiplex", "vdj", "atac")),
                    "Use native_outs only for an existing single-library GEXSCOPE directory")
            native_path = numbat.safe_path(s["native_outs"])
            require(native_path.name == "outs" and native_path not in seen, "Duplicate or invalid native_outs")
            seen.add(native_path)
            if "summary_csv" in s:
                numbat.safe_path(s["summary_csv"])
            if "read_pairs" in s:
                positive(s["read_pairs"], "read_pairs")
            continue
        require(not any(s.get(k) for k in ("multiplex", "atac", "vdj", "sample_tags", "abseq")),
                "Split donors or use a separate assay-specific workflow")
        require(s.get("assay", "WTA" if kind == "bd" else "GEX") == ("WTA" if kind == "bd" else "GEX"),
                "Only supported gene expression assays may be submitted")
        if kind == "10x":
            positive(cfg["memory_gb"], "memory_gb")
            require(s["chemistry"] in CHEM or (s["chemistry"] == "auto" and "adt" not in s),
                    "Confirm a supported 10x 3' chemistry")
        elif kind == "bd":
            keys.add("bd_ref")
            numbat.safe_path(cfg["tools"]["rhapsody"])
        else:
            keys.add("singleron_ref")
            require(s["chemistry"] in GEX, "Specify GEXSCOPE-V1/V2/V3")
        libs = [s]
        if "adt" in s:
            require(kind == "10x", "Antibody capture only supported for matched 10x GEX")
            require(s["adt"].get("capture", "standard") in ("standard", "polyA") and
                    (s["adt"].get("capture") != "polyA" or s["chemistry"] != "SC3Pv2"),
                    "Confirm antibody capture chemistry")
            numbat.safe_path(s["adt"]["feature_ref"])
            libs.append(s["adt"])
        for lib in libs:
            if not measure or "read_pairs" in lib:
                positive(lib["read_pairs"], "read_pairs")
            require(isinstance(lib["pairs"], list) and 0 < len(lib["pairs"]) <= 999,
                    "List each R1/R2 pair once")
            for pair in lib["pairs"]:
                require(isinstance(pair, list) and len(pair) == 2, "Use [R1,R2] per lane")
                for fq in pair:
                    path = numbat.safe_path(fq)
                    require(path not in seen and fq.endswith((".fq.gz", ".fastq.gz")),
                            f"Duplicate FASTQ or invalid suffix: {fq}")
                    seen.add(path)
    for key in keys:
        numbat.safe_path(refs[key])
    for k in ("singleron_bin", "cellranger"):
        if k in cfg.get("tools", {}):
            numbat.safe_path(cfg["tools"][k])
    require(Path(cfg["root"]) != Path("/"), "Choose a project data directory")


def plan(cfg, sets):
    print("PLAN ONLY | GRCh38-2020-A / hg38 |", cfg["references"]["transcriptome"])
    for d, samples in sets.items():
        for s in samples:
            origin = "existing outs" if "native_outs" in s else f"{len(s['pairs'])} file pair(s)"
            msg = f"{s['id']}  {KINDS[s['platform']]}  {s.get('chemistry', '')}  {origin}"
            print("1.", msg + (" + ADT" if "adt" in s else ""), "-> outs/")
            print("2.", s["id"], "velocyto -> velocyto/*.loom | Numbat tags", "/".join(numbat_tags(s)))
        phase = d + "_Numbat_joint" if len(samples) > 1 else samples[0]["id"] + "/Numbat"
        print("3.", d, "->", phase, "->", ", ".join(s["id"] + "/Numbat_CNV" for s in samples))
    print("Output root:", output_root(cfg).as_posix())


def reads(path, mate, minimum):
    with gzip.open(path, "rb") as f:
        while header := f.readline():
            seq, plus, qual = f.readline().rstrip(), f.readline(), f.readline().rstrip()
            parts = header.split()
            if not (header.startswith(b"@") and len(parts[0]) > 1 and plus.startswith(b"+")
                    and len(seq) == len(qual) >= minimum):
                raise ValueError(f"Malformed or short mate {mate}: {path}")
            name = parts[0]
            if name.endswith((b"/1", b"/2")):
                require(int(name[-1:]) == mate, f"Mate order: {path}")
                name = name[:-2]
            if len(parts) > 1 and parts[1].startswith((b"1:", b"2:")):
                require(int(parts[1][:1]) == mate, f"Mate order: {path}")
            yield name


def audit_inputs(s, seen, measure=False):
    if "native_outs" in s:
        return
    floor = 1
    r2_floor = 1
    if s["platform"] == "10x":
        floor = 26 if s["chemistry"] == "auto" else 16 + CHEM[s["chemistry"]]
    elif s["platform"] == "singleron":
        floor = GEX[s["chemistry"]]
        r2_floor = 50
    if "adt" in s:
        panel_ids(s["adt"]["feature_ref"])
    for lib in ([s, s["adt"]] if "adt" in s else [s]):
        total = 0
        for r1, r2 in lib["pairs"]:
            for fq in (r1, r2):
                st = nonempty(fq).stat()
                key = (st.st_dev, st.st_ino)
                require(key not in seen, f"FASTQ reused through a link: {fq}")
                seen.add(key)
            n = 0
            for n, (a, b) in enumerate(zip_longest(reads(r1, 1, floor), reads(r2, 2, r2_floor)), 1):
                if a != b:
                    raise ValueError(f"Mate ID/count mismatch at record {n}: {r1}")
            require(n > 0, f"Empty FASTQ: {r1}")
            total += n
        if measure and "read_pairs" not in lib:
            lib["read_pairs"] = total
        require(total == lib["read_pairs"], f"{s['id']}: observed {total}, expected {lib['read_pairs']} read pairs")


def sample_table(cfg):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(["sample", "donor", "platform", "source_label", "tissue", "chemistry",
                     "library", "lane_order", "R1", "R2", "library_read_pairs", "native_outs", "numbat_tags"])
    for s in cfg["samples"]:
        for lib, kind in [(s, "GEX"), (s.get("adt"), "Antibody Capture")]:
            if lib:
                for n, (r1, r2) in enumerate(lib.get("pairs", [["", ""]]), 1):
                    writer.writerow([s["id"], s["donor"], s["platform"], s.get("source_label", ""),
                                     s.get("tissue", ""), s.get("chemistry", "WTA" if s["platform"] == "bd" else ""),
                                     kind, n if r1 else "", r1, r2, lib.get("read_pairs", ""),
                                     s.get("native_outs", ""), "/".join(numbat_tags(s))])
    return buf.getvalue()


def tenx(cfg, s, out):
    sid = s["id"]
    work = out.parent / "Program/work" / sid
    work.mkdir(parents=True, exist_ok=False)
    chemistry = s["chemistry"] + ("-polyA" if s.get("adt", {}).get("capture") == "polyA" else "")
    args = [cfg.get("tools", {}).get("cellranger", "cellranger"), "count", "--id=" + sid,
            "--transcriptome=" + cfg["references"]["transcriptome"], "--create-bam=true",
            "--include-introns=true", "--chemistry=" + chemistry,
            "--localcores=" + str(cfg["threads"]), "--localmem=" + str(cfg["memory_gb"])]
    libs = []
    for lib, prefix, kind in [(s, sid, "Gene Expression"), (s.get("adt"), sid + "_CSP", "Antibody Capture")]:
        if lib is None:
            continue
        dest = work / prefix
        dest.mkdir()
        for lane, pair in enumerate(lib["pairs"], 1):
            for mate, fq in enumerate(pair, 1):
                (dest / f"{prefix}_S1_L{lane:03d}_R{mate}_001.fastq.gz").symlink_to(fq)
        libs.append([dest, prefix, kind])
    if len(libs) == 1:
        return args + ["--fastqs=" + str(work / sid), "--sample=" + sid]
    csv_path = work / f"{sid}.csv"
    with csv_path.open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["fastqs", "sample", "library_type"])
        w.writerows(libs)
    return args + ["--libraries=" + str(csv_path), "--feature-ref=" + s["adt"]["feature_ref"]]


def adapter(path, s):
    return [sys.executable, str(HERE / (s["platform"] + ".py")), "--config", str(path), "--sample", s["id"]]


def inventory(cfg, sets):
    root = Path(cfg["root"])
    for donor, samples in sets.items():
        for s in samples:
            sid = s["id"]
            dest = output_root(cfg) / sid
            work = root / "Program/work" / sid
            state = []
            if (root / "Program/status" / f"count_{sid}.json").exists():
                state.append("count receipt: verify")
            elif (dest / "outs").is_dir():
                state.append("existing count: inspect before adopt")
            elif os.path.lexists(dest) or os.path.lexists(work):
                state.append("partial/existing work: inspect")
            elif "native_outs" in s:
                state.append("historical CeleScope input: check")
            elif s["platform"] == "singleron" and (root / "out_Singleron" / sid).exists():
                state.append("check out_Singleron before count")
            else:
                state.append("no count output")
            for name in ("velocyto", "Numbat", "Numbat_CNV"):
                if (dest / name).exists():
                    state.append(name + " present: verify")
            print(donor, sid, *state, sep="\t")


def pair_identity(sample):
    return [(str(p), st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
            for pair in sample["pairs"] for p in map(Path, pair) for st in [p.stat()]]


def preflight(cfg, sets, steps, path, measured=None):
    root = Path(cfg["root"])
    require(root.is_dir() and os.access(root, os.W_OK), f"Provide a writable project root: {root}")
    require(not root.resolve().is_relative_to("/home") and
            all((root / sub).resolve().is_relative_to(root.resolve()) for sub in ("Program", "out")),
            "Use an isolated project on a data disk outside /home")
    import pysam
    import h5py
    require(shutil.which("samtools"), "Add samtools to PATH")
    print(f"pysam {pysam.__version__}, h5py {h5py.__version__}, free space {shutil.disk_usage(root).free // 2**30} GiB")
    refs = cfg["references"]
    ref = Path(refs["transcriptome"])
    for name in ("fasta/genome.fa", "fasta/genome.fa.fai", "genes/genes.gtf", "reference.json"):
        nonempty(ref / name)
    meta = json.loads((ref / "reference.json").read_text())
    require("GRCh38" in meta["genomes"] and meta["version"] == "2020-A", "Require GRCh38 2020-A")
    genes = refgenes(ref)
    if any(s["platform"] == "singleron" for samples in sets.values() for s in samples):
        check_template(refs["gex_features"], genes)
    with (ref / "fasta/genome.fa.fai").open() as f:
        lengths = {k: int(n) for k, n, *_ in map(str.split, f)}
    require(AUTOSOMES <= lengths.keys() and lengths["chr1"] == 248956422, "Require hg38 FASTA index")
    if "velocyto" in steps:
        import velocyto
        from velocyto.commands.run10x import run10x
        require(velocyto.__version__ == "0.17.17", "Use velocyto 0.17.17")
        mask_chrom = set()
        with nonempty(refs["mask_gtf"]).open() as f:
            for row in f:
                if not row.strip() or row.startswith("#"):
                    continue
                fields = row.rstrip().split("\t")
                require(len(fields) == 9, "Invalid mask GTF layout")
                # UCSC distributes alt/decoy contigs absent from this primary assembly.
                if fields[0] not in lengths:
                    continue
                require(
                        1 <= int(fields[3]) <= int(fields[4]) <= lengths[fields[0]], "Invalid mask GTF")
                mask_chrom.add(fields[0])
        require(AUTOSOMES <= mask_chrom, "Incomplete RepeatMasker hg38 GTF")
    if "numbat" in steps:
        numbat.phase_resources(refs)
        subprocess.run(["Rscript", "--vanilla", "-e",
                        'p <- c("numbat","optparse","glue","stringr","data.table","dplyr","vcfR",'
                        '"Matrix","jsonlite","R.utils"); for (pkg in p) loadNamespace(pkg); '
                        'src <- system.file("bin", "pileup_and_phase.R", package="numbat", mustWork=TRUE); '
                        'stopifnot(packageVersion("numbat") == "1.5.2", '
                        'normalizePath(src) == normalizePath(commandArgs(TRUE)[1]))',
                        refs["pileup_script"]],
                       check=True)
        with gzip.open(refs["snpvcf"], "rt") as vcf:
            require(vcf.readline().startswith("##fileformat=VCF"), "Check SNP VCF compression and header")
        with gzip.open(refs["gmap"], "rt") as gmap:
            require(len(gmap.readline().split()) == 4, "Check Eagle genetic map")
        for chromosome in range(1, 23):
            panel = Path(refs["paneldir"]) / f"chr{chromosome}.genotypes.bcf"
            with pysam.VariantFile(str(panel)) as vcf:
                names = [x for x in vcf.header.contigs if x.removeprefix("chr") == str(chromosome)]
                require(len(names) == 1, f"Unexpected panel contigs: {panel}")
                record = next(vcf.fetch(names[0]), None)
                require(record and record.contig.removeprefix("chr") == str(chromosome),
                        f"Check reference panel index and chromosome: {panel}")
    seen = set()
    for samples in sets.values():
        for s in samples:
            sid = s["id"]
            dest = output_root(cfg) / sid
            if "velocyto" in steps:
                require(not os.path.lexists(dest / "velocyto"), f"{sid}: velocity exists, use verify")
            if "count" not in steps:
                check_binding(cfg, s)
                continue
            for existing in (root / "Program/status" / f"count_{sid}.json",
                             root / "Program/status" / f"count_{sid}.status"):
                require(not os.path.lexists(existing), f"Prior job: {existing}. Review before count.")
            for item in (dest, root / "Program/work" / sid):
                require(not os.path.lexists(item), f"{item} exists. Review before running.")
            if s["platform"] == "10x":
                csp = root / "SCP" / (sid + "_CSP")
                require("adt" in s or not (csp.is_dir() and any(csp.iterdir())),
                        f"Review matching CSP directory before GEX-only count: {csp}")
                for filename in ("Genome", "SA", "SAindex", "chrName.txt"):
                    nonempty(ref / "star" / filename)
                cmd = cfg.get("tools", {}).get("cellranger", "cellranger")
                version = subprocess.check_output([cmd, "--version"], text=True)
                require(re.search(r"\b9\.0\.0\b", version), f"Expected Cell Ranger 9.0.0, found {version}")
            else:
                subprocess.run(adapter(path, s) + ["--preflight"], check=True)
    if "count" in steps:
        for samples in sets.values():
            for s in samples:
                print("Checking input pairs:", s["id"], flush=True)
                if measured is None:
                    audit_inputs(s, seen)
                else:
                    require(len(cfg["samples"]) == 1 and "adt" not in s and measured == pair_identity(s),
                            "FASTQ changed since measurement")
    print("Preflight OK:", ", ".join(steps))


def binding(cfg, s):
    base = output_root(cfg) / s["id"] / "outs"
    files = [base / "possorted_genome_bam.bam", *(
        base / "filtered_feature_bc_matrix" / name for name in
        ("features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"))]
    return {"library": s, "reference": cfg["references"]["transcriptome"],
            "files": {p.name: [p.stat().st_size, p.stat().st_mtime_ns] for p in files}}


def check_binding(cfg, s):
    record = Path(cfg["root"]) / "Program/status" / ("count_" + s["id"] + ".json")
    saved = json.loads(nonempty(record).read_text())
    require(saved.get("passed") is True and saved.get("source") == binding(cfg, s),
            f"Review changed count input or sample identity: {s['id']}")


@contextmanager
def job(root, name):
    status = root / "Program/status" / (name + ".status")
    log = root / "Program/logs" / (name + ".log")
    if status.exists():
        require(status.read_text().strip() != "RUNNING", f"Inspect running job: {name}")
    print(name, "->", log, flush=True)
    status.write_text("RUNNING\n")
    try:
        with log.open("a", buffering=1) as handle, redirect_stdout(handle), redirect_stderr(handle):
            try:
                yield handle
            except BaseException:
                traceback.print_exc()
                raise
        status.write_text("COMPLETED\n")
    except BaseException:
        status.write_text("FAILED\n")
        raise


def outcomes(out, samples):
    reports = {}
    for s in samples:
        path = out / s["id"] / "Numbat_CNV/validation.json"
        r = json.loads(nonempty(path).read_text())
        require(r["passed"] is True and r["sample"] == s["id"] and r["donor"] == s["donor"],
                f"Review {path}")
        reports[s["id"]] = r["outcome"]
    return reports


def adopt(cfg, sets):
    """Bind existing, verified results to an explicit manifest without rerunning count."""
    root = Path(cfg["root"])
    status = root / "Program/status"
    todo = []
    for samples in sets.values():
        for s in samples:
            sid = s["id"]
            receipt = status / f"count_{sid}.json"
            if receipt.exists():
                check_binding(cfg, s)
                continue
            require(not (status / f"count_{sid}.status").exists(), f"{sid}: inspect prior count job")
            result = check_count(cfg, s)
            result.update(source=binding(cfg, s), reused=True)
            todo.append((receipt, result))
    status.mkdir(parents=True, exist_ok=True)
    for receipt, result in todo:
        with receipt.open("x") as f:
            json.dump(result, f, indent=2)
        print("Verified existing count", result["sample"], "cells", result["cells"])


def execute(cfg, path, sets, steps, verify):
    root = Path(cfg["root"])
    out = output_root(cfg)
    status = root / "Program/status"
    if not verify:
        for p in (out, status, root / "Program/logs"):
            p.mkdir(parents=True, exist_ok=True)
    for donor, samples in sets.items():
        for s in samples:
            sid = s["id"]
            if verify:
                check_binding(cfg, s)
                if "numbat" not in steps:
                    print(check_count(cfg, s))
                if "velocyto" in steps:
                    result = velocity(cfg, s, True)
                    saved = json.loads(nonempty(out / sid / "velocyto/validation.json").read_text())
                    require(all(saved[k] == v for k, v in result.items())
                            and saved["mask_gtf"] == cfg["references"]["mask_gtf"], "Velocity inputs/results changed")
                    print(result)
                continue
            if "count" in steps:
                name = "count_" + sid
                with job(root, name) as log:
                    cmd = tenx(cfg, s, out) if s["platform"] == "10x" else adapter(path, s)
                    print(cmd)
                    subprocess.run(cmd, check=True, cwd=out, stdout=log, stderr=log)
                    result = check_count(cfg, s)
                    result["source"] = binding(cfg, s)
                    with (status / (name + ".json")).open("x") as f:
                        json.dump(result, f, indent=2)
            if "velocyto" in steps:
                with job(root, "velocyto_" + sid):
                    check_binding(cfg, s)
                    if "count" not in steps:
                        result = check_count(cfg, s)
                    require(result["cells_with_tags"]["CB/UB"] == result["cells"],
                            "Insufficient corrected CB/UB for velocity. Review historical BAM tags.")
                    print(velocity(cfg, s))
                    check_binding(cfg, s)
        if "numbat" in steps:
            for s in samples:
                check_binding(cfg, s)
            cmd = [sys.executable, str(HERE / "numbat.py"), "--config", str(path), "--donor", donor]
            if verify:
                subprocess.run(cmd + ["--check-only"], check=True)
                report = outcomes(out, samples)
            else:
                with job(root, "numbat_" + donor) as log:
                    subprocess.run(cmd, check=True, stdout=log, stderr=log)
                    report = outcomes(out, samples)
            print(json.dumps(report))


def main(argv=None, *, measured=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "inventory", "measure", "preflight", "run", "adopt", "verify"))
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--donor", help="Include every library for this donor")
    parser.add_argument("--stage", choices=(*STEPS, "all"), default="all")
    args = parser.parse_args(argv)
    if args.action != "plan":
        native()
    path = args.config.resolve(strict=True)
    cfg = json.loads(path.read_text(encoding="utf-8"))
    manifest(cfg, measure=args.action == "measure")
    if args.action == "measure":
        require(not args.donor and args.stage == "all", "Measure includes every library")
        seen = set()
        for s in cfg["samples"]:
            audit_inputs(s, seen, measure=True)
        print(json.dumps(cfg, ensure_ascii=False, indent=2))
        return
    sets = groups(cfg, args.donor)
    steps = STEPS if args.stage == "all" else (args.stage,)
    if args.action == "plan":
        require(args.stage == "all", "plan describes the complete workflow")
        plan(cfg, sets)
        return
    if args.action == "inventory":
        inventory(cfg, sets)
        return
    os.environ.update(TENX_DISABLE_TELEMETRY="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                      OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    if args.action == "verify":
        execute(cfg, path, sets, steps, True)
    elif args.action == "preflight":
        preflight(cfg, sets, steps, path, measured)
    else:
        import fcntl
        root = Path(cfg["root"])
        require(not root.resolve().is_relative_to("/home") and root.is_dir()
                and (root / "Program").resolve().is_relative_to(root.resolve()),
                "Provide a project data directory outside /home")
        with (root / ".scpowerliter.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            tmp = root / "Program/tmp"
            tmp.mkdir(parents=True, exist_ok=True)
            os.environ.update(TMPDIR=str(tmp), TEMP=str(tmp), TMP=str(tmp),
                              NUMBA_CACHE_DIR=str(tmp / "numba"), MPLCONFIGDIR=str(tmp / "mpl"))
            if args.action == "adopt":
                require(args.stage == "count", "adopt requires --stage count")
                adopt(cfg, sets)
                return
            preflight(cfg, sets, steps, path, measured)
            require(cfg == json.loads(path.read_text()), "Config changed during preflight")
            sheet = Path(cfg["root"]) / "Program/samples.tsv"
            sheet.parent.mkdir(exist_ok=True)
            if sheet.exists():
                require(sheet.read_text() == sample_table(cfg), f"Manifest changed, review {sheet}")
            else:
                with sheet.open("x") as f:
                    f.write(sample_table(cfg))
            execute(cfg, path, sets, steps, False)


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["pair"]:
            import quick
            quick.main(sys.argv[2:])
        else:
            main()
    except (ValueError, KeyError, OSError, EOFError, TypeError, ImportError, subprocess.CalledProcessError) as e:
        sys.exit(f"SCpowerLiter {type(e).__name__}: {e}")
