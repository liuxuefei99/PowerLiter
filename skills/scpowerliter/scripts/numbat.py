#!/usr/bin/env python3
"""Phase one human donor, then infer CNV independently per library."""
import argparse
import csv
import gzip
import json
import math
import os
import platform
from pathlib import Path
import re
import shutil
import subprocess
import sys

from checks import check_count, lines, nonempty, numbat_tags, output_root, require

R = Path(__file__).with_name("infer.R").resolve()
CHROMS = tuple(map(str, range(1, 23)))
BAM = "possorted_genome_bam.bam"
MEX = "filtered_feature_bc_matrix"
REFS = ("pileup_script", "gmap", "snpvcf", "eagle", "paneldir")


def safe_path(value):
    # Upstream emits shell commands and splits paths on commas.
    require(isinstance(value, str) and re.fullmatch(r"/[A-Za-z0-9_./+-]+", value)
            and ".." not in Path(value).parts, f"Unsafe or relative path: {value}")
    return Path(value)


def group(cfg, donor):
    safe_path(cfg["root"])
    require(type(cfg["threads"]) is int and cfg["threads"] > 0, "Invalid threads")
    ids, donors, selected = set(), set(), []
    for s in cfg["samples"]:
        sid = s["id"]
        require(re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sid)
                and sid not in ids, f"Duplicate/invalid sample: {sid}")
        require(re.fullmatch("[A-Za-z][A-Za-z0-9_]*", s["donor"]), f"Invalid donor for {sid}")
        require(s["platform"] in ("10x", "bd", "singleron"), f"Unknown platform: {sid}")
        ids.add(sid)
        donors.add(s["donor"])
        if s["donor"] == donor:
            selected.append(s)
    require(not ids.intersection(d + "_Numbat_joint" for d in donors),
            "A sample ID collides with a joint directory")
    require(selected, f"No samples for donor {donor}")
    return selected


def phase_resources(refs):
    for tool in ("Rscript", "cellsnp-lite", "samtools", "sh", "gunzip", "bgzip", "tabix"):
        require(shutil.which(tool), f"Missing {tool} in PATH")
    for key in REFS:
        path = safe_path(refs[key])
        if key != "paneldir":
            nonempty(path)
    require(os.access(refs["eagle"], os.X_OK), "Eagle is not executable")
    require("hg19" not in refs["gmap"] and
            Path(refs["gmap"]).name == "genetic_map_hg38_withX.txt.gz",
            "Use the Eagle hg38 genetic map")
    require(Path(refs["snpvcf"]).name == "genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz",
            "Use the hg38 AF5e4 common SNP VCF")
    for chrom in CHROMS:
        for suffix in ("bcf", "bcf.csi"):
            nonempty(Path(refs["paneldir"]) / f"chr{chrom}.genotypes.{suffix}")


def target_vcf(path, chrom, donor):
    """Compare Numbat's pre-Eagle target and its tabix view, record for record."""
    import pysam

    index = nonempty(str(path) + ".tbi")
    with gzip.open(index, "rb") as handle:
        require(handle.read(4) == b"TBI\x01", f"Invalid tabix index: {index}")
    count = last = 0
    header = False
    with pysam.TabixFile(str(nonempty(path)), index=str(index)) as tabix:
        require(tabix.contigs == ["chr" + chrom], f"Wrong indexed contig: {index}")
        records = tabix.fetch("chr" + chrom)
        for line in lines(path):
            if line.startswith("##"):
                continue
            row = line.split("\t")
            if row[0] == "#CHROM":
                require(not header and row[9:] == [donor], f"Target donor mismatch: {path}")
                header = True
                continue
            require(header and len(row) == 10 and row[0] == "chr" + chrom
                    and int(row[1]) >= max(1, last) and row[8] == "GT"
                    and row[9] in ("0/0", "0/1", "1/1") and line == next(records, None),
                    f"Target VCF/index mismatch: {path}")
            count += 1
            last = int(row[1])
        require(count and next(records, None) is None, f"Empty or stale VCF/index: {path}")
    return count


def phase_vcf(path, chrom, donor):
    header, phased = False, 0
    for line in lines(path):
        if line.startswith("##"):
            continue
        fields = line.split("\t")
        if fields[0] == "#CHROM":
            require(not header and fields[9:] == [donor], f"VCF donor mismatch: {path}")
            header = True
            continue
        require(header and len(fields) == 10 and fields[0].removeprefix("chr") == chrom
                and int(fields[1]) > 0 and fields[8].split(":", 1)[0] == "GT",
                f"Malformed chromosome {chrom} VCF: {path}")
        gt = fields[9].split(":", 1)[0]
        if gt in ("0|1", "1|0", "0|0", "1|1"):
            phased += 1
        elif gt not in (".", ".|.", "./."):
            raise ValueError(f"Unphased or non-biallelic genotype: {path}")
    require(phased, f"No phased genotypes: {path}")
    return phased


def allele_stats(stage, sid, cells):
    allowed = set(cells)
    whitelist = nonempty(stage / "pileup" / sid / "cellSNP.samples.tsv")
    observed = whitelist.read_text(encoding="ascii").splitlines()
    require(len(observed) == len(allowed) and set(observed) == allowed,
            f"cellSNP whitelist differs from filtered MEX: {sid}")
    path = nonempty(stage / f"{sid}_allele_counts.tsv.gz")
    required = "cell snp_id CHROM POS cM REF ALT AD DP GT".split()
    covered, autosomes = set(), set()
    depth, n = 0, 0
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        require(set(required) <= set(header) and len(header) == len(set(header)),
                f"Invalid allele columns: {path}")
        indexes = [header.index(k) for k in required]
        for n, row in enumerate(reader, 1):
            if len(row) != len(header):
                raise ValueError(f"Wrong column count: {path} row {n + 1}")
            cb, snp, chrom, pos, cm, ref, alt, ad, dp, gt = (row[i] for i in indexes)
            chrom = chrom.removeprefix("chr")
            a, d = int(ad), int(dp)
            if (cb not in allowed or chrom not in CHROMS or not snp or int(pos) < 1
                    or not ref or not alt or ref == alt or gt not in ("0|1", "1|0")
                    or d <= 0 or not 0 <= a <= d):
                raise ValueError(f"Invalid phased observation: {path} row {n + 1}")
            if cm not in ("", "NA", "NaN") and math.isfinite(float(cm)):
                autosomes.add(chrom)
            covered.add(cb)
            depth += d
    require(n and autosomes == set(CHROMS), f"Insufficient mapped autosome coverage: {sid}")
    return dict(cells=len(allowed), covered_cells=len(covered),
                cells_without_alleles=len(allowed - covered), total_rows=n, total_depth=depth,
                allele_counts=path.name, allele_counts_bytes=path.stat().st_size)


def pileup_lines(outs, stage, snpvcf, threads, tags):
    """One canonical cellsnp-lite command per library, in --samples order."""
    return [
        f"cellsnp-lite -s {folder / BAM} -b {stage / (sid + '.barcodes.tsv')} "
        f"-O {stage}/pileup/{sid} -R {snpvcf} -p {threads} --minMAF 0 --minCOUNT 2 "
        f"--UMItag {tags[sid][1]} --cellTAG {tags[sid][0]}"
        for sid, folder in outs.items()
    ]


def phase_command(cfg, donor, stage, cells, outs):
    refs = cfg["references"]
    phase_resources(refs)
    cmd = ["Rscript", "--vanilla", R, "--label", donor, "--samples", ",".join(cells),
           "--bams", ",".join(str(outs[s] / BAM) for s in cells),
           "--barcodes", ",".join(str(stage / (s + ".barcodes.tsv")) for s in cells),
           "--cellTAG", "CB", "--UMItag", "UB",
           "--ncores", str(cfg["threads"]), "--outdir", stage]
    for key in REFS[1:]:
        cmd.extend(["--" + key, refs[key]])
    return cmd


def verify_phase(stage, donor, cells, inputs, planned):
    executed = nonempty(stage / "run_pileup.sh").read_text().splitlines()
    require(executed == planned, "Pileup library order, paths or barcode/UMI tags differ")
    counts, targets = {}, {}
    for chrom in CHROMS:
        prefix = stage / "phasing" / f"{donor}_chr{chrom}"
        targets[chrom] = target_vcf(prefix.with_suffix(".vcf.gz"), chrom, donor)
        counts[chrom] = phase_vcf(prefix.with_suffix(".phased.vcf.gz"), chrom, donor)
    stats = {}
    for sid, barcodes in cells.items():
        cell, umi = inputs["numbat_tags"][sid].split("/")
        stats[sid] = dict(allele_stats(stage, sid, barcodes), cell_tag=cell, umi_tag=umi)
    return dict(passed=True, stage="pileup_and_phase", label=donor, inputs=inputs,
                phased_chromosomes=list(map(int, CHROMS)), phased_records=counts,
                target_records=targets, tabix_indexes=len(targets),
                samples=stats, seed=1234, reference="hg38")


def link_library(stage, library, check_only):
    """Expose one library's joint results without copying allele counts."""
    folder = library / "Numbat"
    targets = {"joint_phase": stage, "validation.json": stage / "validation.json"}
    name = library.name + "_allele_counts.tsv.gz"
    targets[name] = stage / name
    create = not check_only and not folder.exists()
    if create:
        folder.mkdir()
    require(folder.is_dir() and not folder.is_symlink(), f"Invalid library folder: {folder}")
    for leaf, target in targets.items():
        link = folder / leaf
        relative = Path(os.path.relpath(target, folder))
        if create:
            link.symlink_to(relative, target_is_directory=target.is_dir())
        require(link.is_symlink() and link.readlink() == relative
                and link.resolve(strict=True) == target.resolve(strict=True),
                f"Missing or misdirected joint result: {link}")


def run(cfg, donor, check_only):
    samples = group(cfg, donor)
    out = output_root(cfg)
    outs = {s["id"]: out / s["id"] / "outs" for s in samples}
    stage = (out / f"{donor}_Numbat_joint" if len(samples) > 1
             else out / samples[0]["id"] / "Numbat")
    cnvs = {sid: out / sid / "Numbat_CNV" for sid in outs}
    receipt = stage / "validation.json"
    require(not stage.is_symlink(), f"Expected a real phase directory: {stage}")
    reuse = check_only or stage.exists()
    if reuse:
        prior = json.loads(nonempty(receipt).read_text())
    for sid, cnv in cnvs.items():
        if len(samples) > 1 and not reuse:
            require(not (cnv.parent / "Numbat").exists(), f"Existing library phase: {sid}")
        if check_only or cnv.exists():
            require(reuse, f"Existing CNV results without matching phase directory: {sid}")
            nonempty(cnv / "validation.json")

    tags = {s["id"]: numbat_tags(s) for s in samples}
    inputs = {"libraries": list(outs), "references": {k: cfg["references"][k] for k in REFS},
              "numbat_tags": {sid: "/".join(pair) for sid, pair in tags.items()},
              "threads": cfg["threads"]}
    planned = pileup_lines(outs, stage, cfg["references"]["snpvcf"], cfg["threads"], tags)
    cells, seen_bams = {}, set()
    for sample in samples:
        sid = sample["id"]
        check_count(cfg, sample)
        bam = outs[sid] / BAM
        key = (bam.stat().st_dev, bam.stat().st_ino)
        require(key not in seen_bams, "Duplicate BAM for different libraries")
        seen_bams.add(key)
        cells[sid] = list(lines(outs[sid] / MEX / "barcodes.tsv.gz"))
        # Detect a regenerated BAM/MEX before reusing an expensive run.
        files = [bam] + [outs[sid] / MEX / name for name in
                         ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")]
        inputs.setdefault("files", {})[sid] = {
            p.name: [p.stat().st_size, p.stat().st_mtime_ns] for p in files
        }

    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS=str(cfg["threads"]))
    if reuse:
        require(prior.get("inputs") == inputs, "Phase inputs or donor membership changed")
    else:
        cmd = phase_command(cfg, donor, stage, cells, outs)
        # Upstream accepts one cell tag per run and rejects UR. Require a known
        # CB/UB template before substituting the independently checked tags.
        default = pileup_lines(outs, stage, cfg["references"]["snpvcf"], cfg["threads"],
                               dict.fromkeys(outs, ("CB", "UB")))
        stage.mkdir()
        for sid, barcodes in cells.items():
            with (stage / (sid + ".barcodes.tsv")).open("x", encoding="ascii") as handle:
                handle.write("\n".join(barcodes) + "\n")
        subprocess.run(cmd, check=True, cwd=stage,
                       env=dict(env, SC_PHASE_DIR=str(stage),
                                SC_DEFAULT_CMDS=json.dumps(default), SC_PILEUP_CMDS=json.dumps(planned),
                                SC_PILEUP_SCRIPT=cfg["references"]["pileup_script"]))
    report = verify_phase(stage, donor, cells, inputs, planned)
    if reuse:
        require(prior == report, "Phase validation does not match output files")
    else:
        with receipt.open("x") as handle:
            json.dump(report, handle, indent=2)
            handle.write("\n")

    if len(samples) > 1:
        for cnv in cnvs.values():
            link_library(stage, cnv.parent, check_only)
    for sid, cnv in cnvs.items():
        mode = "check" if check_only or cnv.exists() else "infer"
        subprocess.run(["Rscript", "--vanilla", R, mode, sid, donor, outs[sid] / MEX,
                        stage / f"{sid}_allele_counts.tsv.gz", cnv, str(cfg["threads"])],
                       check=True, cwd=outs[sid].parent, env=env)
        result = json.loads(nonempty(cnv / "validation.json").read_text())
        require(result.get("passed") is True and result["sample"] == sid
                and result["donor"] == donor, f"Invalid CNV report for {sid}")
        print(f"{sid}\t{result['outcome']}", flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--config", required=True, type=Path)
    cli.add_argument("--donor", required=True)
    cli.add_argument("--check-only", action="store_true",
                     help="Revalidate all existing results without starting analyses")
    args = cli.parse_args()
    if (sys.platform != "linux" or "microsoft" in platform.release().lower()
            or "WSL_DISTRO_NAME" in os.environ or not args.config.is_absolute()):
        cli.error("Run on a Linux server with an absolute configuration path")
    try:
        run(json.loads(args.config.read_text(encoding="utf-8-sig")), args.donor, args.check_only)
    except (OSError, KeyError, ValueError, TypeError, EOFError, subprocess.CalledProcessError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
