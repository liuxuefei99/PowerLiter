"""Cross-platform contract for human GRCh38-2020-A gene expression output."""
import csv
import gzip
import json
import re
import subprocess
from pathlib import Path

N_GEX = 36601
CHEM = {"SC3Pv2": 10, "SC3Pv3": 12, "SC3Pv4": 12}
AUTOSOMES = {"chr" + str(i) for i in range(1, 23)}


def require(ok, message):
    if not ok:
        raise ValueError(str(message))


def nonempty(path):
    p = Path(path)
    require(p.is_file() and p.stat().st_size, f"Missing or empty file: {p}")
    return p


def lines(path):
    with gzip.open(nonempty(path), "rt") as f:
        for row in f:
            yield row.rstrip("\r\n")


def output_root(cfg):
    base = Path(cfg["root"]) / "out"
    if cfg.get("layout", "flat") == "flat":
        return base
    require(cfg["layout"] == "Singleron" and all(s["platform"] == "singleron" for s in cfg["samples"]),
            "layout must be flat, or Singleron for a dedicated CeleScope batch")
    return base / "Singleron"


def refgenes(ref):
    ids = {}
    chrom = set()
    with nonempty(Path(ref) / "genes/genes.gtf").open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) == 9 and fields[2] == "gene":
                gene = re.search(r'\bgene_id "([^"]+)"', fields[8])
                require(gene and gene[1] not in ids, "Missing/duplicate GTF gene ID")
                symbol = re.search(r'\bgene_name "([^"]+)"', fields[8])
                require(symbol, "Missing GTF gene name")
                ids[gene[1]] = symbol[1]
                chrom.add(fields[0])
    require(AUTOSOMES <= chrom and len(ids) == N_GEX, "Not the expected 36,601-gene 2020-A GTF")
    return ids


def check_template(path, genes):
    observed = [x.split("\t") for x in lines(path)]
    require(observed == [[g, name, "Gene Expression"] for g, name in genes.items()],
            "Template IDs, names or row order differ from the GRCh38-2020-A gene records")


def panel_ids(path):
    ids = set()
    with nonempty(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        keys = {"id", "name", "read", "pattern", "sequence", "feature_type"}
        require(keys <= set(reader.fieldnames or []), "Invalid feature reference header")
        for row in reader:
            require(all(row.get(k) for k in keys) and row["feature_type"] == "Antibody Capture"
                    and row["id"] not in ids, "Check antibody panel type, IDs and empty fields")
            ids.add(row["id"])
    require(ids, "Empty antibody panel")
    return ids


def read_matrix(path, genes, adt, whitelist=None):
    """Stream triplets. Retain filtered barcodes only, never a dense MEX."""
    features = [x.split("\t") for x in lines(path / "features.tsv.gz")]
    require(all(len(r) == 3 and all(r) for r in features), f"Malformed feature: {path}")
    observed = [(g, name) for g, name, kind in features if kind == "Gene Expression"]
    require(observed == list(genes.items()), f"GEX ID, symbol or order differs from 2020-A: {path}")
    ids = [r[0] for r in features]
    require(len(ids) == len(set(ids)) == len(genes) + len(adt), f"Feature counts/IDs: {path}")
    for kind, expected in (("Gene Expression", genes), ("Antibody Capture", adt)):
        require({r[0] for r in features if r[2] == kind} == set(expected), f"Wrong {kind} in {path}")
    filtered = whitelist is None
    keep = set()
    n = 0
    previous = None
    for n, bc in enumerate(lines(path / "barcodes.tsv.gz"), 1):
        require(bc and not re.search(r"\s", bc) and bc != previous, f"Bad barcode: {path}")
        if filtered or bc in whitelist:
            require(bc not in keep, f"Duplicate barcode: {path}")
            keep.add(bc)
        previous = bc
    require(n > 0 and (filtered or keep == whitelist), f"Raw/filtered barcode mismatch: {path}")
    rows = lines(path / "matrix.mtx.gz")
    require(next(rows, "").lower().split() == ["%%matrixmarket", "matrix", "coordinate", "integer", "general"],
            f"Expected integer coordinate MEX: {path}")
    dims = next((row for row in rows if not row.startswith("%")), "")
    a, b, nnz = map(int, dims.split())
    require((a, b) == (len(ids), n) and nnz > 0, f"MEX dimensions: {path}")
    count = 0
    for count, row in enumerate(rows, 1):
        i, j, value = map(int, row.split())
        if not (1 <= i <= a and 1 <= j <= n and value > 0):
            raise ValueError(f"Invalid UMI entry {count}: {path}")
    require(count == nnz, f"Truncated matrix: {path}")
    return keep, ids, (a, b, nnz)


def metrics_10x(outs, s, dims, barcodes, ids):
    import h5py
    nonempty(outs / "web_summary.html")
    with nonempty(outs / "metrics_summary.csv").open(encoding="utf-8-sig", newline="") as f:
        row, = csv.DictReader(f)

    def verify(names, expected):
        seen = [int(row[k].replace(",", "")) for k in names if k in row]
        require(seen == [expected], f"Check {names} against manifest: {seen} vs {expected}")

    verify(["Number of Reads", "Gene Expression Number of Reads"], s["read_pairs"])
    verify(["Estimated Number of Cells"], len(barcodes))
    if "adt" in s:
        verify(["Antibody Number of Reads", "Antibody Capture Number of Reads"], s["adt"]["read_pairs"])
    with h5py.File(nonempty(outs / "molecule_info.h5"), "r") as f:
        metrics = json.loads(f["metrics_json"][()])
        name = metrics["chemistry_name"]
        bc = metrics["chemistry_barcode"][0]["length"]
        umi = metrics["chemistry_umi"][0]["length"]
        actual = name.removesuffix("-polyA")
        require(actual in CHEM and s["chemistry"] in ("auto", actual) and
                (bc, umi) == (16, CHEM[actual]), f"Unexpected chemistry: {name}, CB={bc}, UMI={umi}")
    for kind, (a, b, nnz) in dims.items():
        with h5py.File(nonempty(outs / f"{kind}_feature_bc_matrix.h5"), "r") as f:
            m = f["matrix"]
            require(list(m["shape"][:]) == [a, b] and len(m["data"]) == len(m["indices"]) == nnz
                    and len(m["indptr"]) == b + 1 and m["indptr"][-1] == nnz
                    and len(m["barcodes"]) == b and list(m["features/id"].asstr()[:]) == ids,
                    f"H5 disagrees with {kind} MEX")
            if kind == "filtered":
                require(list(m["barcodes"].asstr()[:]) == list(lines(outs / "filtered_feature_bc_matrix/barcodes.tsv.gz")),
                        "Filtered H5/MEX column order differs")
    return {"chemistry": name, "CB_length": bc, "UMI_length": umi}


def numbat_tags(sample):
    allowed = {"10x": ("CB/UB", "CB/Auto"), "bd": ("CB/UB",), "singleron": ("CB/UB", "CR/UR")}
    tags = sample.get("numbat_tags", "CB/UB")
    require(tags in allowed[sample["platform"]], f"Unverified Numbat tag combination: {tags}")
    cell, umi = tags.split("/")
    return cell, umi


def bam_check(bam, whitelist, transcriptome, sample):
    import pysam
    subprocess.run(["samtools", "quickcheck", "-v", str(nonempty(bam))], check=True)
    nonempty(str(bam) + ".bai")
    with nonempty(Path(transcriptome) / "fasta/genome.fa.fai").open() as f:
        lengths = {r[0]: int(r[1]) for r in (line.split() for line in f)}
    cell, umi = numbat_tags(sample)
    selected = (cell, "UB" if umi == "Auto" else umi)
    wanted = {("CB", "UB"), selected}
    missing = {tag: set(whitelist) for tag in wanted}
    with pysam.AlignmentFile(str(bam), "rb", require_index=True) as af:
        chrom = dict(zip(af.references, af.lengths))
        require(af.header.to_dict()["HD"]["SO"] == "coordinate" and af.check_index(), "BAM sort/index")
        require(AUTOSOMES <= chrom.keys() and all(chrom[k] == lengths.get(k) for k in chrom),
                "BAM chromosome names/lengths disagree with genome")
        for read in af.fetch():
            if read.flag & 0x904:
                continue
            for (c, u), need in missing.items():
                if not need or not read.has_tag(c) or not read.has_tag(u):
                    continue
                cb, ub = read.get_tag(c), read.get_tag(u)
                if cb in need and isinstance(ub, str) and re.fullmatch("[ACGTN]+", ub):
                    need.remove(cb)
            if not any(missing.values()):
                break
    support = {"/".join(tag): len(whitelist) - len(left) for tag, left in missing.items()}
    require(not missing[selected], f"Not all {len(whitelist)} cells have configured tags: {support}")
    return {"bam_bytes": bam.stat().st_size, "cells_with_tags": support,
            "numbat_tags": cell + "/" + umi}


def check_count(cfg, sample):
    s = sample
    sid = s["id"]
    outs = output_root(cfg) / sid / "outs"
    ref = cfg["references"]["transcriptome"]
    genes = refgenes(ref)
    adt = panel_ids(s["adt"]["feature_ref"]) if "adt" in s else set()
    barcodes, ids, filtered = read_matrix(outs / "filtered_feature_bc_matrix", genes, adt)
    _, raw_ids, raw = read_matrix(outs / "raw_feature_bc_matrix", genes, adt, barcodes)
    require(ids == raw_ids, f"{sid} raw/filtered feature order differs")
    dims = {"raw": raw, "filtered": filtered}
    result = {"sample": sid, "platform": s["platform"], "features": len(genes),
              "antibodies": len(adt), "cells": len(barcodes), "mex": dims}
    if s["platform"] == "10x":
        require(all(re.fullmatch("[ACGT]{16}-1", bc) for bc in barcodes), "Expected single GEM group")
        result.update(metrics_10x(outs, s, dims, barcodes, ids))
    else:
        report = json.loads(nonempty(outs / "validation.json").read_text())
        pilot = s["platform"] == "singleron" and report.get("status") == "COMPLETED" and "passed" not in report
        if pilot:
            from singleron import check_pilot
            report = check_pilot(outs, s, Path(cfg["references"]["gex_features"]))
        if s["platform"] == "bd" and "sample" not in report:
            require(Path(report["candidate"]).name == sid and Path(report["native_bam"]).parent.parent.name == sid,
                    "Legacy BD report is for a different sample")
            report["sample"] = sid
        require(report.get("passed") is True and report.get("features") == N_GEX, "Native validation missing")
        require(report["sample"] == sid, "Wrong sample in validation.json")
        if s["platform"] == "bd":
            require(all(re.fullmatch("[1-9][0-9]*", bc) for bc in barcodes), "BD Cell Index mismatch")
            matrix = json.loads(nonempty(outs / "bd_matrix_validation.json").read_text())
            require(matrix == report["matrix"] and matrix["filtered"]["counts"]["cells"] == len(barcodes),
                    "BD matrix validation differs from delivered MEX")
            for pattern in ("*_Metrics_Summary.csv", "*_Pipeline_Report.html"):
                match, = outs.glob(pattern)
                nonempty(match)
            native = outs.parent / "bd_native"
            for pattern in ("*_Bioproduct.bam", "filtered_RSEC_MEX/*.zip", "raw_RSEC_MEX/*.zip"):
                match, = native.glob(pattern)
                nonempty(match)
            require(any(p.stat().st_size for p in native.iterdir() if p.suffix in (".bai", ".csi")),
                    "Missing BD native BAM index")
        else:
            nonempty(outs / ("web_summary.html" if pilot else f"{sid}_report.html"))
            if not pilot:
                from singleron import input_stamps, stamp
                require(report.get("platform") == "singleron" and report.get("reference") == "GRCh38-2020-A",
                        "Expected a Singleron GRCh38-2020-A report")
                if "native_outs" in s:
                    require("inputs" not in report and Path(report["native"]).resolve() == Path(s["native_outs"]).resolve(),
                            f"{sid}: native source differs from the original")
                else:
                    require(report.get("inputs") == input_stamps(s), f"{sid}: FASTQ identity changed")
                    require(report.get("feature_template") == stamp(Path(cfg["references"]["gex_features"])),
                            f"{sid}: GEX template changed")
            if "native_outs" not in s or report.get("summary_csv"):
                nonempty(outs / "Summary.csv")
            require(report["chemistry"] == s.get("chemistry")
                    and ("read_pairs" not in s or report["read_pairs"] == s["read_pairs"])
                    and report["cells"] == len(barcodes), "GEXSCOPE validation mismatch")
            result["read_pairs"] = report["read_pairs"]
            result["historical_input"] = "native_outs" in s or pilot
    result.update(bam_check(outs / "possorted_genome_bam.bam", barcodes, ref, s))
    return dict(result, passed=True)
