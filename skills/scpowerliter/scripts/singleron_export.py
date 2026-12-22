"""Export two STARsolo MEX matrices in the order of a verified 10x GEX reference."""

from __future__ import annotations

from array import array
import gzip
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from typing import TextIO

from bd_export import (
    Feature, MexSource, ValidationError, data_lines, parse_count, read_barcodes,
    read_features, scan_matrix, text_input, validate_features,
)


def load_template(gex_features: Path, expected_features: int = 36_601) -> list[tuple[str, str, str]]:
    """Return exact ID, symbol and feature type. Repeated symbols are allowed."""
    rows = []
    with text_input(Path(gex_features)) as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 3 or any(value.strip() != value for value in fields):
                raise ValidationError(f"Expected three exact GEX fields on template row {number}")
            rows.append(tuple(fields))
    validate_features([Feature(*row) for row in rows], expected_features)
    return rows


def _write_counts(handle: TextIO, dest: Path, row_map: list[int], columns: int, n_genes: int):
    """Map rows in one pass, keeping only the reference and column totals in memory."""
    header = handle.readline().lower().split()
    if header not in (["%%matrixmarket", "matrix", "coordinate", kind, "general"]
                      for kind in ("integer", "real")):
        raise ValidationError("Expected a MatrixMarket coordinate integer or real general matrix")
    lines = data_lines(handle)
    try:
        _, shape = next(lines)
        rows, n, declared = map(int, shape.split())
    except (StopIteration, ValueError) as exc:
        raise ValidationError("Missing or malformed matrix dimensions") from exc
    if rows != len(row_map) or n != columns or declared < 1:
        raise ValidationError("Matrix dimensions disagree with features or barcodes, or matrix is empty")
    cell_totals = array("Q", [0]) * columns
    gene_totals = array("Q", [0]) * n_genes
    entries = written = 0
    with gzip.open(dest, "wt", encoding="ascii", compresslevel=4, newline="\n") as out:
        out.write("%%MatrixMarket matrix coordinate integer general\n")
        out.write(f"{n_genes} {columns} {declared}\n")
        for number, line in lines:
            try:
                r, c, value = line.split()
                row, col = int(r), int(c)
            except ValueError as exc:
                raise ValidationError(f"Malformed matrix entry at line {number}") from exc
            if not 1 <= row <= rows or not 1 <= col <= columns:
                raise ValidationError(f"Out-of-bounds matrix entry at line {number}")
            count = parse_count(value, number)
            entries += 1
            if not count:
                continue
            target = row_map[row - 1]
            cell_totals[col - 1] += count
            gene_totals[target] += count
            written += 1
            out.write(f"{target + 1} {col} {count}\n")
    if entries != declared or written == 0:
        raise ValidationError(f"Declared {declared} matrix entries, found {entries}, {written} positive")
    if written != declared:
        # A sparse file may contain explicit zeros. Correct its header without
        # retaining the triplets in memory or writing a second copy for normal inputs.
        fixed = dest.with_name("positive.mtx.gz")
        with gzip.open(dest, "rb") as source, gzip.open(fixed, "wb", compresslevel=4) as out:
            out.write(source.readline())
            source.readline()
            out.write(f"{n_genes} {columns} {written}\n".encode("ascii"))
            copyfileobj(source, out, length=1024 * 1024)
        fixed.replace(dest)
    return entries, written, cell_totals, gene_totals


def _write_mex(source_dir: Path, dest: Path, target: list[Feature], *,
               filtered: bool = False, mt_rows: set[int] | None = None):
    if not source_dir.is_dir():
        raise FileNotFoundError(f"Missing STARsolo MEX directory: {source_dir}")
    source = MexSource(source_dir)
    with source.open("features.tsv") as f:
        features = read_features(f)
    positions = {feature.gene_id: i for i, feature in enumerate(target)}
    mapping = []
    for item in features:
        index = positions.get(item.gene_id)
        if index is None or item != target[index]:
            raise ValidationError(f"STARsolo gene ID or symbol differs from reference: {item.gene_id}")
        mapping.append(index)
    with source.open("barcodes.tsv") as f:
        barcodes = read_barcodes(f)

    dest.mkdir()
    with gzip.open(dest / "features.tsv.gz", "wt", compresslevel=4, encoding="utf-8", newline="\n") as f:
        f.writelines(f"{g.gene_id}\t{g.gene_name}\t{g.feature_type}\n" for g in target)
    with gzip.open(dest / "barcodes.tsv.gz", "wt", compresslevel=4, encoding="utf-8", newline="\n") as f:
        f.writelines(bc + "\n" for bc in barcodes)
    with source.open("matrix.mtx") as f:
        entries, written, cells, genes = _write_counts(
            f, dest / "matrix.mtx.gz", mapping, len(barcodes), len(target))

    result = MexSource(dest)
    with result.open("features.tsv") as f:
        if read_features(f) != target:
            raise ValidationError("Export changed the reference gene IDs, symbols or row order")
    with result.open("barcodes.tsv") as f:
        if read_barcodes(f) != barcodes:
            raise ValidationError("Export changed barcode names or column order")
    with result.open("matrix.mtx") as f:
        after = scan_matrix(f, source_rows=len(target), columns=len(barcodes),
                            collect_qc=filtered, mitochondrial_rows=mt_rows)
    if (after.serialized_entries != written or after.positive_entries != written
            or after.total_umi != sum(cells)
            or any(a != b for a, b in zip(cells, after.cell_totals, strict=True))
            or any(a != b for a, b in zip(genes, after.gene_totals, strict=True))):
        raise ValidationError("Export changed positive entries or per-cell, per-gene or total UMI counts")

    report = dict(features=len(target), source_features=len(features),
                  added_zero_rows=len(target) - len(features), barcodes=len(barcodes),
                  nnz=written, serialized_entries=written, source_entries=entries,
                  umi_total=after.total_umi, detected_genes=sum(v > 0 for v in genes),
                  zero_umi_barcodes=cells.count(0))
    if filtered:
        report.update(median_genes=after.qc["median_genes_per_cell"],
                      median_umis=after.qc["median_umi_per_cell"])
        if mt_rows is not None:
            report["median_mito_percent"] = after.qc["median_percent_mt"]
    return report, barcodes, cells


def export_matrices(raw_dir: Path, filtered_dir: Path, out_dir: Path, feature_template: Path, *,
                    expected_features: int = 36_601, mt_gene_ids: set[str] | None = None) -> dict:
    """Validate both matrices before making either available to the parent sample stage."""
    raw_dir, filtered_dir, out_dir = Path(raw_dir), Path(filtered_dir), Path(out_dir)
    if raw_dir.resolve() == filtered_dir.resolve():
        raise ValidationError("Raw and filtered STARsolo directories must be distinct")
    genes = [Feature(*row) for row in load_template(feature_template, expected_features)]
    mt_rows = None
    if mt_gene_ids is not None:
        mt_rows = {i for i, gene in enumerate(genes) if gene.gene_id in mt_gene_ids}
        if not mt_rows or len(mt_rows) != len(mt_gene_ids):
            raise ValidationError("Expected a nonempty set of chrM IDs present in the GEX template")

    out_dir.mkdir(parents=True, exist_ok=True)
    raw_out = out_dir / "raw_feature_bc_matrix"
    filtered_out = out_dir / "filtered_feature_bc_matrix"
    for path in (raw_out, filtered_out):
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Refusing to overwrite existing MEX: {path}")
    with TemporaryDirectory(prefix=".singleron-mex-", dir=out_dir) as tmp:
        stage = Path(tmp)
        raw_path = stage / raw_out.name
        filtered_path = stage / filtered_out.name
        raw, raw_bc, raw_umi = _write_mex(raw_dir, raw_path, genes)
        filtered, called_bc, called_umi = _write_mex(
            filtered_dir, filtered_path, genes, filtered=True, mt_rows=mt_rows)
        if filtered["zero_umi_barcodes"]:
            raise ValidationError("Filtered matrix has an empty called cell")
        called = dict(zip(called_bc, called_umi, strict=True))
        for bc, total in zip(raw_bc, raw_umi, strict=True):
            if bc in called and called.pop(bc) != total:
                raise ValidationError("Filtered and raw matrix UMI totals disagree for a called cell")
        if called:
            raise ValidationError("Filtered barcodes absent from raw matrix")
        raw_path.rename(raw_out)
        try:
            filtered_path.rename(filtered_out)
        except OSError:
            raw_out.rename(raw_path)
            raise
    return dict(reference_features=len(genes), filtered_subset_of_raw=True,
                filtered_raw_cell_umi_match=True, raw=raw, filtered=filtered)
