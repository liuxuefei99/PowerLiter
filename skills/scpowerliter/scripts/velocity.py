"""Isolated velocyto 0.17.17 counting and blockwise loom validation."""
import functools
import json
import os
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from checks import lines, nonempty, output_root, require


def velocity_barcode(s, bc):
    if s["platform"] == "10x":
        require(re.fullmatch("[ACGT]{16}-1", bc), "Require one 10x GEM group")
        return bc[:-2]
    if s["platform"] == "bd":
        require(re.fullmatch("[1-9][0-9]*", bc), "Expected a BD Cell Index")
        return bc
    # Never truncate a three-part GEXSCOPE barcode at base 16 or its first separator.
    value = bc.removesuffix("-1")
    require(re.fullmatch(r"[ACGTN]+(?:[-_][ACGTN]+[-_][ACGTN]+)?", value),
            "Check GEXSCOPE CB format and order of all three segments")
    return value.replace("-", "").replace("_", "")


def cell_map(s, barcodes):
    # velocyto strips the GEM suffix and appends x for multiple distinct cells.
    require(len(barcodes) >= 2, "Need at least two filtered cells")
    mapping = {}
    for bc in barcodes:
        key = s["id"] + ":" + velocity_barcode(s, bc) + "x"
        require(key not in mapping, "Non-bijective CellID conversion")
        mapping[key] = bc
    return mapping


def validate(folder, s, barcodes, feature_path):
    import h5py
    import numpy as np
    files = list(folder.glob("*.loom"))
    require(len(files) == 1, f"Expected exactly one loom under {folder}")
    allowed = cell_map(s, barcodes)
    genes = {line.split("\t")[0] for line in lines(feature_path) if line.endswith("\tGene Expression")}
    with h5py.File(nonempty(files[0]), "r") as f:
        m = f["matrix"]
        rows, cols = m.shape
        cells = list(f["col_attrs/CellID"].asstr()[:])
        acc = list(f["row_attrs/Accession"].asstr()[:])
        require(rows > 0 and cols > 0 and len(cells) == len(set(cells)) == cols
                and set(cells) <= allowed.keys(), "Invalid, duplicate or foreign CellIDs")
        if s["platform"] != "10x":
            require(cols == len(allowed), "Incomplete non-10x cell whitelist")
        require(len(acc) == len(set(acc)) == rows and set(acc) <= genes, "Loom gene IDs")
        layers = {name: f["layers/" + name] for name in ("spliced", "unspliced", "ambiguous")}
        require(all(v.shape == m.shape and v.dtype.kind == "u" for v in layers.values()), "Bad layer layout")
        totals = dict.fromkeys(layers, 0)
        per_cell = np.zeros(cols, dtype=np.uint64)
        step = max(1, min(256, 4000000 // cols))
        for start in range(0, rows, step):
            slab = slice(start, min(start + step, rows))
            combined = np.zeros((slab.stop - start, cols), dtype=np.uint64)
            for key, layer in layers.items():
                block = layer[slab, :]
                totals[key] += int(block.sum(dtype=np.uint64))
                combined += block
            require(np.array_equal(combined, m[slab, :]), "Loom matrix differs from layer sum")
            per_cell += combined.sum(axis=0)
        require(all(totals.values()), f"Empty velocity layer: {totals}")
    return {"passed": True, "sample": s["id"], "cells": cols, "genes": rows,
            "zero_count_cells": int(np.count_nonzero(per_cell == 0)), "filtered": len(allowed),
            "missing_cells": len(allowed) - cols, "layers": totals, "matrix_equals_layer_sum": True,
            "loom": files[0].name, "loom_bytes": files[0].stat().st_size}


def prepare_gexscope(s, barcodes, bam, chosen, wl):
    """Write a velocity-only projection, leaving raw and corrected source tags intact."""
    import pysam
    encoded = {b: velocity_barcode(s, b) for b in barcodes}
    wl.write_text("\n".join(encoded.values()) + "\n")
    missing = set(encoded)
    with pysam.AlignmentFile(str(bam), "rb", require_index=True) as src, \
            pysam.AlignmentFile(str(chosen), "wb", template=src) as dest:
        for r in src.fetch():
            if r.flag & 0x904 or not r.has_tag("CB") or not r.has_tag("UB"):
                continue
            cb = r.get_tag("CB")
            if cb not in encoded or not r.has_tag("NH") or r.get_tag("NH") != 1:
                continue
            if not re.fullmatch("[ACGTN]+", r.get_tag("UB")):
                continue
            if encoded[cb] != cb:
                r.set_tag("CB", encoded[cb], value_type="Z")
            dest.write(r)
            missing.discard(cb)
    require(not missing, f"{len(missing)} cells lack an eligible unique corrected alignment")


def count(cfg, s, sample, work, barcodes):
    import velocyto
    from velocyto.commands.run import run
    from velocyto.commands.run10x import run10x
    require(velocyto.__version__ == "0.17.17", "Install velocyto==0.17.17")
    refs = cfg["references"]
    gtf = nonempty(Path(refs["transcriptome"]) / "genes/genes.gtf")
    opts = ["-m", str(nonempty(refs["mask_gtf"])), "--samtools-threads", str(cfg["threads"]),
            "--samtools-memory", "2048", "--dtype", "uint32"]
    cell_map(s, barcodes)
    bam = sample / "outs/possorted_genome_bam.bam"
    if s["platform"] == "10x":
        staged = work / sample.name
        inputs = staged / "outs"
        inputs.mkdir(parents=True)
        for name in (bam.name, "filtered_feature_bc_matrix"):
            (inputs / name).symlink_to(sample / "outs" / name)
        (staged / "_log").symlink_to(nonempty(sample / "_log"))
        cmd, args = run10x, [*opts, str(staged), str(gtf)]
        output = staged / "velocyto"
    else:
        wl = work / "cells.tsv"
        chosen = work / "primary.bam"
        if s["platform"] == "singleron":
            prepare_gexscope(s, barcodes, bam, chosen, wl)
        else:
            wl.write_text("\n".join(barcodes) + "\n")
            subprocess.run(["samtools", "view", "-@", str(cfg["threads"] - 1), "-b", "-F", "0x904",
                            "-D", "CB:" + str(wl), "-e", "exists([UB]) && [NH] == 1",
                            "-o", str(chosen), str(bam)], check=True)
        subprocess.run(["samtools", "quickcheck", "-v", str(chosen)], check=True)
        output = work / "velocyto"
        output.mkdir()
        cmd, args = run, ["-b", str(wl), "-o", str(output), "-e", sample.name, *opts, str(chosen), str(gtf)]
    # 0.17.17 applies --dtype at export. Use uint32 during accumulation too.
    original = velocyto.ExInCounter
    try:
        velocyto.ExInCounter = functools.partial(original, loom_numeric_dtype="uint32")
        cmd.main(args=args, standalone_mode=False)
    finally:
        velocyto.ExInCounter = original
    return output


def velocity(cfg, s, check_only=False):
    root = Path(cfg["root"])
    sample = output_root(cfg) / s["id"]
    target = sample / "velocyto"
    matrix = sample / "outs/filtered_feature_bc_matrix"
    cells = list(lines(matrix / "barcodes.tsv.gz"))
    if check_only:
        if s["platform"] == "singleron":
            observed = nonempty(target / "cell_ids.tsv").read_text().splitlines()
            expected = ["CellID\tfiltered_barcode"] + [f"{k}\t{v}" for k,v in cell_map(s, cells).items()]
            require(observed == expected, "CellID mapping differs from filtered GEXSCOPE cells")
        return validate(target, s, cells, matrix / "features.tsv.gz")
    require(not os.path.lexists(target), f"Refuse to replace {target}")
    with TemporaryDirectory(dir=sample, prefix=".velocity-") as temp:
        output = count(cfg, s, sample, Path(temp), cells)
        report = validate(output, s, cells, matrix / "features.tsv.gz")
        if s["platform"] == "singleron":
            with (output / "cell_ids.tsv").open("x") as f:
                f.write("CellID\tfiltered_barcode\n")
                for key, original in cell_map(s, cells).items():
                    f.write(key + "\t" + original + "\n")
        report.update(velocyto="0.17.17", mask_gtf=cfg["references"]["mask_gtf"])
        (output / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
        require(not os.path.lexists(target), "Output appeared during velocity run")
        output.rename(target)
    return report
