"""Export BD Rhapsody 4.0 RSEC MEX counts in the GRCh38-2020-A feature space.

Input MEX may be an unpacked directory or an official ``*_MEX.zip``. The
original cell indexes are preserved as strings; this module does not alter BAM
tags or make a BD BAM equivalent to a Cell Ranger BAM. No gene ID version suffix
is stripped, and distinct gene IDs with the same symbol remain distinct.

BD's unfiltered table contains cell indexes with at least ten reads; it is not
an unthresholded list of all possible beads. See BD's output documentation:
https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_datatables.html
"""

from __future__ import annotations

from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import gzip
import io
import json
import os
from pathlib import Path, PurePosixPath
import shutil
from statistics import median
import tempfile
from typing import Iterator, TextIO
import zipfile


GENE_EXPRESSION = "Gene Expression"


class ValidationError(ValueError):
    """A source or exported matrix violates its declared data contract."""


@dataclass(frozen=True)
class Feature:
    gene_id: str
    gene_name: str
    feature_type: str = GENE_EXPRESSION


@dataclass
class MatrixStats:
    rows: int
    columns: int
    serialized_entries: int
    positive_entries: int
    total_umi: int
    gene_totals: list[int]
    cell_totals: list[int]
    qc: dict | None = None

    def public(self) -> dict:
        result = {
            "genes": self.rows,
            "cells": self.columns,
            "serialized_entries": self.serialized_entries,
            "positive_entries": self.positive_entries,
            "total_umi": self.total_umi,
            "detected_genes": sum(value > 0 for value in self.gene_totals),
        }
        if self.qc is not None:
            result["qc"] = dict(self.qc)
        return result


@contextmanager
def text_input(path: Path) -> Iterator[TextIO]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield handle


@contextmanager
def gzip_output(path: Path) -> Iterator[TextIO]:
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="\n") as handle:
                yield handle


class MexSource:
    """Read each of the three MEX members without extracting a ZIP archive."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        if not self.path.is_dir() and not (
            self.path.is_file() and self.path.suffix.lower() == ".zip"
        ):
            raise ValidationError(f"MEX source is neither directory nor ZIP: {self.path}")

    @contextmanager
    def open(self, basename: str) -> Iterator[TextIO]:
        with ExitStack() as stack:
            if self.path.is_dir():
                matches = [
                    self.path / name
                    for name in (basename, basename + ".gz")
                    if (self.path / name).is_file()
                ]
                if len(matches) != 1:
                    raise ValidationError(
                        f"Expected exactly one {basename}[.gz] in {self.path}; found {len(matches)}"
                    )
                yield stack.enter_context(text_input(matches[0]))
            else:
                archive = stack.enter_context(zipfile.ZipFile(self.path))
                matches = [
                    member
                    for member in archive.infolist()
                    if not member.is_dir()
                    and PurePosixPath(member.filename).name in (basename, basename + ".gz")
                ]
                if len(matches) != 1:
                    raise ValidationError(
                        f"Expected exactly one {basename}[.gz] in {self.path}; found {len(matches)}"
                    )
                member = matches[0]
                binary = stack.enter_context(archive.open(member))
                if member.filename.endswith(".gz"):
                    binary = stack.enter_context(gzip.GzipFile(fileobj=binary, mode="rb"))
                yield stack.enter_context(io.TextIOWrapper(binary, encoding="utf-8", newline=""))


def validate_features(features: list[Feature], expected_genes: int | None = None) -> None:
    if not features:
        raise ValidationError("Feature table is empty")
    seen: set[str] = set()
    for feature in features:
        if not feature.gene_id or not feature.gene_name:
            raise ValidationError("Feature gene_id and gene_name must be nonempty")
        if feature.feature_type != GENE_EXPRESSION:
            raise ValidationError(f"Unsupported feature type: {feature.feature_type!r}")
        if feature.gene_id in seen:
            raise ValidationError(f"Duplicate gene_id: {feature.gene_id}")
        seen.add(feature.gene_id)
    if expected_genes is not None and len(features) != expected_genes:
        raise ValidationError(f"Expected {expected_genes} reference genes; found {len(features)}")


def read_features(handle: TextIO) -> list[Feature]:
    result = []
    for number, line in enumerate(handle, 1):
        line = line.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) not in (2, 3):
            raise ValidationError(f"Feature line {number} must have two or three tab-separated columns")
        result.append(Feature(fields[0], fields[1], fields[2] if len(fields) == 3 else GENE_EXPRESSION))
    validate_features(result)
    return result


def load_target_features(*, target_features: str | Path) -> list[Feature]:
    """Require the trusted order from the exact Cell Ranger GEX feature table."""
    with text_input(Path(target_features)) as handle:
        features = read_features(handle)
    validate_features(features, expected_genes=36601)
    return features


def read_barcodes(handle: TextIO) -> list[str]:
    result = []
    seen = set()
    for number, line in enumerate(handle, 1):
        barcode = line.rstrip("\r\n")
        if not barcode or barcode.strip() != barcode or any(c.isspace() for c in barcode):
            raise ValidationError(f"Invalid barcode on line {number}")
        if barcode in seen:
            raise ValidationError(f"Duplicate barcode: {barcode}")
        seen.add(barcode)
        result.append(barcode)
    if not result:
        raise ValidationError("Barcode table is empty")
    return result


def data_lines(handle: TextIO) -> Iterator[tuple[int, str]]:
    for number, line in enumerate(handle, 2):
        line = line.strip()
        if line and not line.startswith("%"):
            yield number, line


def parse_count(value: str, line_number: int) -> int:
    if value.isascii() and value.isdecimal():
        return int(value)
    try:
        number = Decimal(value)
    except InvalidOperation as exc:
        raise ValidationError(f"Invalid count on matrix line {line_number}: {value!r}") from exc
    if not number.is_finite() or number < 0 or number != number.to_integral_value():
        raise ValidationError(f"Count must be a finite nonnegative integer on matrix line {line_number}")
    return int(number)


def scan_matrix(
    handle: TextIO, *, source_rows: int, columns: int, row_mapping: list[int] | None = None,
    target_rows: int | None = None, output: TextIO | None = None,
    collect_qc: bool = False, mitochondrial_rows: set[int] | None = None,
) -> MatrixStats:
    header = handle.readline().strip().lower().split()
    if header not in (
        ["%%matrixmarket", "matrix", "coordinate", "integer", "general"],
        ["%%matrixmarket", "matrix", "coordinate", "real", "general"],
    ):
        raise ValidationError("Expected a MatrixMarket coordinate integer/real general matrix")
    lines = data_lines(handle)
    try:
        number, dimensions = next(lines)
        row_count, column_count, declared_entries = map(int, dimensions.split())
    except (StopIteration, ValueError) as exc:
        raise ValidationError("Missing or invalid MatrixMarket dimensions") from exc
    if row_count != source_rows or column_count != columns or declared_entries < 0:
        raise ValidationError(
            f"Matrix dimensions {row_count}x{column_count} disagree with feature/barcode tables "
            f"{source_rows}x{columns}, or entry count is negative"
        )
    if row_mapping is None:
        row_mapping = list(range(source_rows))
    if target_rows is None:
        target_rows = source_rows
    if len(row_mapping) != source_rows or len(set(row_mapping)) != source_rows:
        raise ValidationError("Row mapping must be one-to-one for every source gene")
    if any(index < 0 or index >= target_rows for index in row_mapping):
        raise ValidationError("Row mapping lies outside target dimensions")
    if output is not None:
        output.write("%%MatrixMarket matrix coordinate integer general\n")
        output.write("% BD Rhapsody RSEC; fixed reference gene_id order; zero rows retained\n")
        output.write(f"{target_rows} {columns} {declared_entries}\n")
    stats = MatrixStats(target_rows, columns, 0, 0, 0, [0] * target_rows, [0] * columns)
    if collect_qc:
        # Only the filtered matrix requests this allocation. A bit per gene
        # and cell counts repeated coordinates as one detected gene without
        # allocating a Python set for every called cell.
        bytes_per_cell = (target_rows + 7) // 8
        detected = bytearray(bytes_per_cell * columns)
        genes_per_cell, mitochondrial_umi = [0] * columns, [0] * columns
        mito_rows = mitochondrial_rows if mitochondrial_rows is not None else set()
    for line_number, line in lines:
        fields = line.split()
        if len(fields) != 3:
            raise ValidationError(f"Matrix line {line_number} must have three columns")
        try:
            row, column = int(fields[0]), int(fields[1])
        except ValueError as exc:
            raise ValidationError(f"Invalid matrix index on line {line_number}") from exc
        if not 1 <= row <= source_rows or not 1 <= column <= columns:
            raise ValidationError(f"Matrix index out of range on line {line_number}")
        count = parse_count(fields[2], line_number)
        new_row = row_mapping[row - 1]
        stats.serialized_entries += 1
        stats.positive_entries += int(count > 0)
        stats.total_umi += count
        stats.gene_totals[new_row] += count
        stats.cell_totals[column - 1] += count
        if collect_qc and count:
            cell_index = column - 1
            byte_index = cell_index * bytes_per_cell + (new_row >> 3)
            bit = 1 << (new_row & 7)
            if not detected[byte_index] & bit:
                detected[byte_index] |= bit
                genes_per_cell[cell_index] += 1
            if new_row in mito_rows:
                mitochondrial_umi[cell_index] += count
        if output is not None:
            output.write(f"{new_row + 1} {column} {count}\n")
    if stats.serialized_entries != declared_entries:
        raise ValidationError(
            f"Matrix declares {declared_entries} entries but contains {stats.serialized_entries}"
        )
    if collect_qc:
        # Percent mitochondrial UMI is undefined for a cell with zero total
        # UMI. Exclude only those undefined ratios from the MT median; retain
        # every cell in the gene/UMI medians and report the zero-UMI count.
        percent_mt = [
            100.0 * mitochondrial_umi[index] / total
            for index, total in enumerate(stats.cell_totals) if total > 0
        ]
        stats.qc = {
            "median_genes_per_cell": median(genes_per_cell),
            "median_umi_per_cell": median(stats.cell_totals),
            "median_percent_mt": median(percent_mt) if percent_mt else None,
            "zero_umi_cells": sum(total == 0 for total in stats.cell_totals),
        }
    return stats


def inspect_mex(
    source: MexSource, target: list[Feature] | None = None, *, collect_qc: bool = False,
) -> tuple[list[Feature], list[str], MatrixStats]:
    with source.open("features.tsv") as handle:
        features = read_features(handle)
    if target is not None and features != target:
        raise ValidationError("Exported features do not exactly match the target ID/name/type/order")
    if collect_qc and target is None:
        raise ValidationError("Filtered QC requires the original target reference features")
    with source.open("barcodes.tsv") as handle:
        barcodes = read_barcodes(handle)
    with source.open("matrix.mtx") as handle:
        stats = scan_matrix(
            handle, source_rows=len(features), columns=len(barcodes), collect_qc=collect_qc,
            mitochondrial_rows={i for i, feature in enumerate(target or []) if feature.gene_name.upper().startswith("MT-")},
        )
    return features, barcodes, stats


def _export_mex(
    source_path: str | Path, destination: str | Path, target: list[Feature],
    *, collect_qc: bool = False,
) -> tuple[dict, list[str], MatrixStats]:
    validate_features(target)
    source = MexSource(source_path)
    with source.open("features.tsv") as handle:
        features = read_features(handle)
    target_positions = {feature.gene_id: i for i, feature in enumerate(target)}
    unknown = [feature.gene_id for feature in features if feature.gene_id not in target_positions]
    if unknown:
        raise ValidationError(f"Source contains {len(unknown)} gene IDs outside target: {unknown[:10]}")
    mapping = [target_positions[feature.gene_id] for feature in features]
    with source.open("barcodes.tsv") as handle:
        barcodes = read_barcodes(handle)
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{destination.name}.bdexport-", dir=destination.parent))
    try:
        with gzip_output(stage / "features.tsv.gz") as handle:
            for feature in target:
                handle.write(f"{feature.gene_id}\t{feature.gene_name}\t{feature.feature_type}\n")
        with gzip_output(stage / "barcodes.tsv.gz") as handle:
            handle.writelines(barcode + "\n" for barcode in barcodes)
        with source.open("matrix.mtx") as input_handle, gzip_output(stage / "matrix.mtx.gz") as output_handle:
            before = scan_matrix(
                input_handle, source_rows=len(features), columns=len(barcodes),
                row_mapping=mapping, target_rows=len(target), output=output_handle,
                collect_qc=collect_qc,
                mitochondrial_rows={i for i, feature in enumerate(target) if feature.gene_name.upper().startswith("MT-")},
            )
        _, exported_barcodes, after = inspect_mex(MexSource(stage), target, collect_qc=collect_qc)
        if exported_barcodes != barcodes or before != after:
            raise ValidationError("Export round-trip changed cells, dimensions, entries, or gene/cell UMI totals")
        os.rename(stage, destination)
    except BaseException:
        shutil.rmtree(stage)
        raise
    report = {
        "source": str(Path(source_path)), "output": str(destination),
        "source_genes": len(features), "reference_genes": len(target),
        "added_zero_rows": len(target) - len(features),
        "validated": True, "counts": after.public(),
        "barcodes_preserved": True,
    }
    return report, barcodes, after


def export_mex(source_path: str | Path, destination: str | Path, target: list[Feature]) -> dict:
    """Export one MEX; destination must not already exist, even if empty."""
    return _export_mex(source_path, destination, target)[0]


def export_bundle(
    raw_source: str | Path, filtered_source: str | Path, outs: str | Path,
    target: list[Feature], *, expected_genes: int = 36601,
) -> dict:
    """Publish both matrices together only after all acceptance checks pass."""
    validate_features(target, expected_genes)
    outs = Path(outs)
    if outs.exists():
        raise FileExistsError(f"Refusing to overwrite existing outs: {outs}")
    outs.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{outs.name}.bdexport-", dir=outs.parent))
    try:
        raw_path, filtered_path = stage / "raw_feature_bc_matrix", stage / "filtered_feature_bc_matrix"
        raw, raw_barcodes, raw_stats = _export_mex(raw_source, raw_path, target)
        filtered, filtered_barcodes, filtered_stats = _export_mex(filtered_source, filtered_path, target, collect_qc=True)
        # The per-cell totals must match the parent raw table, and called cells
        # must form a subset. No cell renaming or hidden cell filtering occurs.
        raw_totals = dict(zip(raw_barcodes, raw_stats.cell_totals))
        for barcode, total in zip(filtered_barcodes, filtered_stats.cell_totals):
            if barcode not in raw_totals:
                raise ValidationError(f"Filtered barcode absent from raw table: {barcode}")
            if raw_totals[barcode] != total:
                raise ValidationError(f"Filtered/raw per-cell UMI mismatch: {barcode}")
        raw["output"] = str(outs / raw_path.name)
        filtered["output"] = str(outs / filtered_path.name)
        report = {
            "status": "VALIDATED", "reference_genes": len(target),
            "raw": raw, "filtered": filtered,
            "raw_table_scope": "BD unfiltered cell indexes with at least 10 total reads",
            "filtered_subset_of_raw": True,
            "filtered_raw_cell_umi_match": True,
            "bam_adapted": False,
            "bam_note": "This exporter neither converts nor certifies BAM tags.",
        }
        (stage / "bd_matrix_validation.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        os.rename(stage, outs)
        return report
    except BaseException:
        shutil.rmtree(stage)
        raise
