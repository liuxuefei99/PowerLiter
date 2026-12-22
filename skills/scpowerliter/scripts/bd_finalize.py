"""Validate a BD 4.0 WTA result and atomically publish a sample directory.

The original R2-only BD BAM and native MEX files are preserved under bd_native.
The derived BAM preserves reads, alignments and native MR/MA/XF/CN tags; CB is
written as its original numeric cell-index string, UR=MR, UB=MA, and GX is set
for an exact target gene_id in XF, or after removing its single verified BD
``__introns_`` prefix. Verified antisense annotations and BD 4.0
non-gene annotations retain XF without acquiring GX. Confirmed multi-gene
ambiguous annotations also retain XF/read without selecting a gene. No 10x DNA
barcode or '-1' suffix is invented. This is a tag contract, not a claim that BD
and Cell Ranger count molecules with the same algorithm.
"""

from __future__ import annotations

from collections import Counter
import csv
import importlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from typing import Any

import bd_export as mex


MAX_CELL_INDEX = 384 ** 3
BAM_PROGRESS_INTERVAL = 1_000_000
DNA_BASES = frozenset("ACGTN")
INTRON_XF_PREFIX = "__introns_"
ANTISENSE_XF_PREFIXES = ("__antisense_exons_", "__antisense_introns_")
AMBIGUOUS_XF_PREFIXES = (
    "__ambiguous[", "__ambiguousintrons_[",
    "__ambiguousantisense_introns_[", "__ambiguousantisense_exons_[",
)
STRUCTURED_XF_PREFIXES = (INTRON_XF_PREFIX, *ANTISENSE_XF_PREFIXES, *AMBIGUOUS_XF_PREFIXES)
BD4_UNASSIGNED_XF: frozenset[str] = frozenset({
    "__ambiguous", "__alignment_not_unique", "__no_feature", "__not_aligned", "__intergenic",
})
BD4_UNASSIGNED_XF_EVIDENCE = (
    "BD Rhapsody 4.0 AlignmentAnalysis reserved non-gene literals. "
    "These annotations retain native XF/read and do not produce GX."
)
TAG_RULES = {
    "CB": "Original BD integer index converted to string (SAM Z); no sequence or suffix invented",
    "UR": "Exact native MR (raw molecular identifier)",
    "UB": "Exact native MA (RSEC-adjusted molecular identifier)",
    "GX": "Exact target gene_id from native XF or one verified BD __introns_ prefix; exact-target antisense, validated multi-gene ambiguous annotations, and BD4 reserved non-gene annotations receive no GX; native XF/read retained",
}


class UnknownFeatureError(mex.ValidationError):
    """A nonempty XF cannot safely be translated into GX."""


def effective_unassigned_xf(additional=None) -> frozenset[str]:
    """BD 4.0 defaults plus explicitly verified additional non-gene markers."""
    if not additional or additional is BD4_UNASSIGNED_XF:
        return BD4_UNASSIGNED_XF
    values = frozenset(additional)
    return values if BD4_UNASSIGNED_XF.issubset(values) else BD4_UNASSIGNED_XF | values


def require_numeric_barcode(value: str) -> None:
    if (
        not value.isascii() or not value.isdecimal() or not 1 <= int(value) <= MAX_CELL_INDEX
        or str(int(value)) != value
    ):
        raise mex.ValidationError("Matrix barcode must be an unmodified positive BD integer index")


def derive_tags(
    tags: list[tuple[str, Any]] | dict[str, Any], target_ids: set[str], unassigned_xf: set[str] | None = None,
) -> dict[str, str]:
    """Compute only proven compatible tags; unknown XF values fail explicitly.

    The five BD 4.0 non-gene markers are allowed by default.
    Additional markers need explicit verification. Missing/empty XF needs no GX.
    Structured annotation suffixes must still be exact target gene IDs; an
    extra allowlist cannot override this check. Existing UR/UB/GX must agree
    with the native BD source annotation.
    """
    native = tags if isinstance(tags, dict) else dict(tags)
    if len(native) != len(tags):
        raise mex.ValidationError("BAM record has duplicate auxiliary tag names")
    updates: dict[str, str] = {}
    allowed_unassigned = effective_unassigned_xf(unassigned_xf)
    if "CB" in native:
        value = native["CB"]
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            raise mex.ValidationError("Native CB must be an integer BD cell index")
        cell = str(value)
        if (
            not cell.isascii() or not cell.isdecimal() or not 0 <= int(cell) <= MAX_CELL_INDEX
            or str(int(cell)) != cell
        ):
            raise mex.ValidationError("Native CB must be a canonical BD cell index (0 denotes invalid)")
        updates["CB"] = cell
    for source, destination in (("MR", "UR"), ("MA", "UB")):
        if source in native and native[source] != "":
            value = native[source]
            if not isinstance(value, str) or not value or not DNA_BASES.issuperset(value):
                raise mex.ValidationError(f"Native {source} is not a nonempty DNA UMI string")
            updates[destination] = value
        if destination in native and native[destination] != updates.get(destination):
            raise mex.ValidationError(f"Existing {destination} disagrees with native {source}")
    xf = native.get("XF")
    if xf is not None and xf != "":
        if not isinstance(xf, str):
            raise UnknownFeatureError("Native XF must be a gene_id string")
        if xf == "__introns":
            raise UnknownFeatureError("Standalone __introns has no verified gene or unassigned-marker meaning")
        if xf.startswith(INTRON_XF_PREFIX):
            # Producing BD 4.0 AddtoBam.addR1toBAM removes this single prefix
            # before its RSEC gene lookup. Preserve XF and map only an exact
            # remaining reference ID; do not strip ID versions or other text.
            gene_id = xf[len(INTRON_XF_PREFIX):]
            if gene_id.startswith(STRUCTURED_XF_PREFIXES) or gene_id not in target_ids:
                raise UnknownFeatureError(f"Intronic XF does not resolve to an exact target gene_id: {xf!r}")
            updates["GX"] = gene_id
        elif xf.startswith(ANTISENSE_XF_PREFIXES):
            # Actual vendor demo output confirms these non-counted antisense
            # annotations. The suffix must name one exact reference gene;
            # preserve the source XF, with no inferred sense-gene assignment.
            prefix = next(value for value in ANTISENSE_XF_PREFIXES if xf.startswith(value))
            gene_id = xf[len(prefix):]
            if gene_id.startswith(STRUCTURED_XF_PREFIXES) or gene_id not in target_ids:
                raise UnknownFeatureError(f"Antisense XF lacks one exact target gene_id suffix: {xf!r}")
        elif xf.startswith("__ambiguous") and xf != "__ambiguous":
            # BD 4.0 annotations use these four bracketed
            # forms under Discard handling. Validate every member but never
            # select one, redistribute counts, or erase the native annotation.
            prefix = next((value for value in AMBIGUOUS_XF_PREFIXES if xf.startswith(value)), None)
            if prefix is None or not xf.endswith("]"):
                raise UnknownFeatureError(f"Unsupported ambiguous XF syntax: {xf!r}")
            body = xf[len(prefix):-1]
            members = body.split("+")
            if (
                "[" in body or "]" in body or len(members) < 2
                or len(set(members)) != len(members)
                or any(
                    not member or member.startswith(STRUCTURED_XF_PREFIXES)
                    or member in BD4_UNASSIGNED_XF or member == "__introns"
                    or member not in target_ids for member in members
                )
            ):
                raise UnknownFeatureError(f"Ambiguous XF requires at least two distinct exact target gene_ids without nested annotations: {xf!r}")
        elif xf in allowed_unassigned:
            pass
        elif xf in target_ids:
            updates["GX"] = xf
        else:
            raise UnknownFeatureError(
                f"Nonempty XF is outside the exact target gene_id set: {xf!r}; "
                "do not infer a gene ID from a symbol or ambiguous annotation"
            )
    if "GX" in native and native["GX"] != updates.get("GX"):
        raise mex.ValidationError("Existing GX disagrees with the verified native XF gene_id mapping")
    return updates


def coordinate_key(reference_id: int, start: int, reference_count: int, is_unmapped: bool) -> tuple[int, int]:
    if reference_id < -1 or reference_id >= reference_count:
        raise mex.ValidationError("BAM record references an invalid contig index")
    if not is_unmapped and (reference_id < 0 or start < 0):
        raise mex.ValidationError("Mapped BAM record has no valid reference position")
    if reference_id < 0:
        return reference_count, -1
    return reference_id, start


def called_cell_status(
    native: dict[str, Any], compatible: dict[str, str], filtered_cells: set[str],
) -> str | None:
    """Validate CN when present; missing tags on other alignments are legal.

    BD documents T for putative cells and x for invalid/noise cell labels.
    For NH>1 only the first HI=0/1 alignment receives MA and CN, so absence
    on another alignment must not be interpreted as a noise-cell call.
    https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_bam.html
    """
    if "CN" not in native:
        return None
    status = native["CN"]
    if status not in ("T", "x"):
        raise mex.ValidationError(f"Undocumented native CN value {status!r}; expected exactly T or x")
    cell = compatible.get("CB")
    if status == "T":
        # derive_tags already validated that any nonzero CB is canonical and
        # positive; a called alignment cannot have a missing/invalid label.
        if cell is None or cell == "0":
            raise mex.ValidationError("CN=T alignment lacks a canonical positive CB")
        if cell not in filtered_cells:
            raise mex.ValidationError("CN=T cell is outside the filtered matrix cell set")
    elif cell in filtered_cells:
        raise mex.ValidationError("Filtered matrix cell has a native CN=x noise/invalid alignment")
    return status


def check_reference_contigs(actual: list[str], allowed_file: str | Path | None) -> bool:
    if not actual or len(actual) != len(set(actual)):
        raise mex.ValidationError("BAM header has no contigs or duplicate contig names")
    if allowed_file is None:
        return False
    allowed = Path(allowed_file).read_text(encoding="utf-8").splitlines()
    if any(not name or name.strip() != name for name in allowed) or len(allowed) != len(set(allowed)):
        raise mex.ValidationError("Reference chrName list is empty, duplicated or malformed")
    if actual != allowed:
        missing, extra = set(allowed) - set(actual), set(actual) - set(allowed)
        raise mex.ValidationError(
            "BAM contigs/order differ from the original reference chrName list "
            f"(missing={len(missing)}, extra={len(extra)}, order_equal={actual == allowed})"
        )
    return True


def run_samtools(samtools: str | Path, arguments: list[str]) -> None:
    command = [str(samtools), *arguments]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if result.returncode:
        raise mex.ValidationError(f"samtools {' '.join(arguments[:2])} failed: {result.stderr[-2000:]}")


def _bam_progress(records_written: int, started: float, native_index_record_count: int | None) -> None:
    event = {
        "stage": "BAM_COMPATIBILITY", "records_written": records_written,
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }
    if native_index_record_count is not None:
        event["native_index_record_count"] = native_index_record_count
        event["phase_percent"] = (
            round(100.0 * records_written / native_index_record_count, 4)
            if native_index_record_count > 0 else None
        )
        event["progress_scope"] = "BAM_COMPATIBILITY phase only"
    print(json.dumps(event, allow_nan=False), flush=True)


def convert_bam(
    source: str | Path, destination: str | Path, target: list[mex.Feature],
    raw_barcodes: list[str], filtered_barcodes: list[str], *, samtools: str | Path,
    reference_chrnames: str | Path | None = None, unassigned_xf: set[str] | None = None,
    threads: int = 4,
) -> dict:
    """Convert once, checking every record; samtools subsequently validates/indexes."""
    pysam = importlib.import_module("pysam")
    source, destination = Path(source), Path(destination)
    if destination.exists():
        raise FileExistsError(f"Refusing to overwrite BAM: {destination}")
    if threads < 1:
        raise mex.ValidationError("BAM thread count must be positive")
    for barcode in raw_barcodes:
        require_numeric_barcode(barcode)
    for barcode in filtered_barcodes:
        require_numeric_barcode(barcode)
    if len(set(raw_barcodes)) != len(raw_barcodes) or len(set(filtered_barcodes)) != len(filtered_barcodes):
        raise mex.ValidationError("Duplicate matrix barcodes")
    raw_cells, filtered_cells = set(raw_barcodes), set(filtered_barcodes)
    if not filtered_cells or not filtered_cells <= raw_cells:
        raise mex.ValidationError("Filtered cells must be a nonempty subset of raw cells")
    target_ids = {feature.gene_id for feature in target}
    unassigned_xf = effective_unassigned_xf(unassigned_xf)
    if not target_ids or len(target_ids) != len(target):
        raise mex.ValidationError("Target gene IDs must be nonempty and unique")
    run_samtools(samtools, ["quickcheck", "-v", str(source)])
    counts: Counter = Counter()
    cb_types: Counter = Counter()
    cn_values: Counter = Counter()
    umi_lengths: Counter = Counter()
    seen_filtered, mapped_with_molecules, called_cn_cells = set(), set(), set()
    reference_verified = False
    native_index_record_count = None
    started = time.monotonic()
    with pysam.AlignmentFile(str(source), "rb", threads=threads) as reader:
        if not reader.has_index() or not reader.check_index():
            raise mex.ValidationError("Cannot read the native BD BAM index")
        native_index_record_count = reader.mapped + reader.unmapped
        if native_index_record_count < 0:
            raise mex.ValidationError("Native BAM index contains an invalid record count")
        header = reader.header.to_dict()
        if header.get("HD", {}).get("SO") != "coordinate":
            raise mex.ValidationError("Native BD BAM is not declared coordinate sorted")
        reference_names = list(reader.references)
        reference_verified = check_reference_contigs(reference_names, reference_chrnames)
        programs = header.setdefault("PG", [])
        existing = {entry["ID"] for entry in programs}
        program_id = "SCpowerLiter_BD_finalize"
        suffix = 2
        while program_id in existing:
            program_id = f"SCpowerLiter_BD_finalize_{suffix}"
            suffix += 1
        programs.append({"ID": program_id, "PN": "SCpowerLiter BD finalize", "VN": "1"})
        header.setdefault("CO", []).append(
            "BD Rhapsody WTA R2-only BAM; CB is original numeric index as Z; "
            "UR=MR; UB=MA; GX=exact 2020-A gene_id from XF or its single __introns_ prefix. "
            "Verified antisense, multi-gene ambiguous and BD4 reserved non-gene XF receive no GX. "
            "Native XF and original BAM retained."
        )
        previous = (-1, -1)
        with pysam.AlignmentFile(str(destination), "wb", header=header, threads=threads) as writer:
            for read in reader.fetch(until_eof=True):
                key = coordinate_key(read.reference_id, read.reference_start, len(reference_names), read.is_unmapped)
                if key < previous:
                    raise mex.ValidationError("Native BAM record order is not coordinate sorted")
                previous = key
                tags = read.get_tags()
                original = dict(tags)
                if len(original) != len(tags):
                    raise mex.ValidationError("BAM record has duplicate auxiliary tag names")
                updates = derive_tags(original, target_ids, unassigned_xf)
                cn_status = called_cell_status(original, updates, filtered_cells)
                if cn_status is None:
                    counts["records_without_native_CN"] += 1
                else:
                    cn_values[cn_status] += 1
                    if cn_status == "T":
                        called_cn_cells.add(updates["CB"])
                counts["records"] += 1
                counts["unmapped_records" if read.is_unmapped else "mapped_records"] += 1
                if "CB" in original:
                    cb_types[type(original["CB"]).__name__] += 1
                for source_tag in ("MR", "MA", "XF", "CN"):
                    counts[f"records_with_native_{source_tag}"] += int(source_tag in original)
                for tag, value in updates.items():
                    read.set_tag(tag, value, value_type="Z", replace=True)
                    counts[f"records_with_{tag}"] += 1
                if "UB" in updates:
                    umi_lengths[len(updates["UB"])] += 1
                cell = updates.get("CB")
                if cell == "0":
                    counts["invalid_cell_label_records"] += 1
                elif cell is not None and cell not in raw_cells:
                    # Native BAM includes low-read/noise beads below the raw
                    # MEX >=10-read threshold. Keep them, without inventing cells.
                    counts["records_with_CB_outside_raw_thresholded_table"] += 1
                if cell in filtered_cells:
                    seen_filtered.add(cell)
                    counts["filtered_cell_records"] += 1
                    if not read.is_unmapped and "UB" in updates and "GX" in updates:
                        mapped_with_molecules.add(cell)
                        counts["filtered_mapped_records_with_UB_GX"] += 1
                if original.get("XF") in unassigned_xf:
                    counts["unassigned_XF_records"] += 1
                    if original["XF"] in BD4_UNASSIGNED_XF:
                        counts["default_BD4_unassigned_XF_records"] += 1
                    else:
                        counts["explicit_unassigned_XF_records"] += 1
                if isinstance(original.get("XF"), str) and original["XF"].startswith(ANTISENSE_XF_PREFIXES):
                    counts["antisense_XF_records"] += 1
                if isinstance(original.get("XF"), str) and original["XF"].startswith(AMBIGUOUS_XF_PREFIXES):
                    counts["ambiguous_multigene_XF_records"] += 1
                writer.write(read)
                if counts["records"] % BAM_PROGRESS_INTERVAL == 0:
                    _bam_progress(counts["records"], started, native_index_record_count)
    if native_index_record_count is not None and native_index_record_count != counts["records"]:
        raise mex.ValidationError("Native BAM index record totals disagree with the complete conversion scan")
    if not cn_values:
        raise mex.ValidationError("BAM has no native CN tags; called-cell identity cannot be verified")
    if called_cn_cells != filtered_cells:
        raise mex.ValidationError(
            f"Native CN=T cell set differs from filtered matrix ({len(filtered_cells - called_cn_cells)} filtered cells lack CN=T)"
        )
    if not counts["mapped_records"]:
        raise mex.ValidationError("BAM contains no mapped records")
    if seen_filtered != filtered_cells:
        raise mex.ValidationError(f"{len(filtered_cells - seen_filtered)} filtered cells are absent from BAM")
    if mapped_with_molecules != filtered_cells:
        raise mex.ValidationError(
            f"{len(filtered_cells - mapped_with_molecules)} filtered cells lack mapped records with native MA and exact XF gene_id"
        )
    run_samtools(samtools, ["quickcheck", "-v", str(destination)])
    index = Path(str(destination) + ".bai")
    run_samtools(samtools, ["index", "-@", str(threads), str(destination), str(index)])
    if not index.is_file() or not index.stat().st_size:
        raise mex.ValidationError("samtools did not produce a nonempty BAM index")
    with pysam.AlignmentFile(str(destination), "rb", index_filename=str(index)) as reader:
        if not reader.has_index() or not reader.check_index():
            raise mex.ValidationError("Derived BAM index cannot be opened")
        indexed_records = reader.mapped + reader.unmapped
        if indexed_records != counts["records"]:
            raise mex.ValidationError("Index read totals disagree with records written during conversion")
    return {
        "passed": True, "origin": "BD Rhapsody WTA; R2 alignments only",
        "native_index_record_count": native_index_record_count,
        "native_index_full_read_count_match": True if native_index_record_count is not None else None,
        "native_source": str(source), "bam": str(destination), "index": str(index),
        "counts": dict(counts), "native_CB_python_types": dict(cb_types),
        "native_CN_values": dict(cn_values), "CN_called_cells": len(called_cn_cells),
        "CN_called_cells_match_filtered": True,
        "CN_contract": "T: putative cell; x: invalid cell label or noise; absent permitted on other alignments",
        "UB_lengths": dict(sorted(umi_lengths.items())),
        "filtered_cells_expected": len(filtered_cells), "filtered_cells_seen": len(seen_filtered),
        "filtered_cells_with_mapped_UB_GX": len(mapped_with_molecules),
        "reference_contigs_verified": reference_verified, "contigs": len(reference_names),
        "coordinate_order_checked": True, "quickcheck_passed": True, "index_verified": True,
        "tag_rules": TAG_RULES, "allowed_unassigned_XF": sorted(unassigned_xf),
        "default_BD4_unassigned_XF": sorted(BD4_UNASSIGNED_XF),
        "explicit_unassigned_XF": sorted(unassigned_xf - BD4_UNASSIGNED_XF),
        "unassigned_XF_evidence": BD4_UNASSIGNED_XF_EVIDENCE,
        "ambiguous_XF_contract": "BD 4.0 exon/intron and antisense annotations with at least two distinct target gene_ids keep XF and have no GX",
        "ambiguous_XF_prefixes": list(AMBIGUOUS_XF_PREFIXES),
        "native_alignment_and_read_records_preserved": True,
    }


def find_unique(root: Path, pattern: str) -> Path:
    matches = sorted(path for path in root.rglob(pattern) if path.is_file())
    if len(matches) != 1:
        raise mex.ValidationError(f"Expected one {pattern} below {root}; found {len(matches)}")
    return matches[0].resolve(strict=True)


def link_or_copy(source: str | Path, destination: str | Path) -> None:
    source, destination = Path(source).resolve(strict=True), Path(destination)
    if not source.is_file():
        raise mex.ValidationError(f"Expected a source file: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(f"Refusing to overwrite native file: {destination}")
    try:
        os.link(source, destination)
    except OSError as exc:
        if isinstance(exc, FileExistsError):
            raise
        shutil.copy2(source, destination)
    if not destination.is_file() or destination.is_symlink() or destination.stat().st_size != source.stat().st_size:
        raise mex.ValidationError(f"Native file preservation failed: {destination}")


def _quality_number(value: str, metric: str, *, percentage: bool = False) -> float:
    try:
        number = float(value.replace(",", ""))
    except (ValueError, OverflowError):
        raise mex.ValidationError(f"Native quality metric {metric} is not numeric") from None
    if not math.isfinite(number) or number < 0:
        raise mex.ValidationError(f"Native quality metric {metric} must be finite and nonnegative")
    if percentage and number > 100:
        raise mex.ValidationError(f"Native percentage quality metric {metric} must lie in 0..100")
    return number


def validate_native_reports(
    metrics: Path, report_html: Path, filtered_cells: int, expected_read_pairs: int | None = None,
    *, matrix_qc: dict | None = None,
) -> dict:
    """Check official CSV cell/read metrics and the complete HTML document.

    CSV section/header names follow the BD 4.0 documented
    Metrics_Summary contract. An unrecognized format fails for inspection;
    it is not silently treated as a valid metrics report.
    """
    if expected_read_pairs is not None and (
        isinstance(expected_read_pairs, bool) or not isinstance(expected_read_pairs, int)
        or expected_read_pairs < 1
    ):
        raise mex.ValidationError("expected_read_pairs must be a positive integer")
    if not metrics.is_file() or not metrics.stat().st_size:
        raise mex.ValidationError("Native Metrics_Summary.csv is absent or empty")
    if not report_html.is_file() or not report_html.stat().st_size:
        raise mex.ValidationError("Native Pipeline_Report.html is absent or empty")
    section_headers = {
        "Total_Reads_in_FASTQ", "Total_Filtered_Reads", "Total_CellLabel_UMI_Reads",
        "Aligned_Reads_By_Type", "Putative_Cell_Count", "Sample_Tag_Filtered_Reads",
    }
    header = None
    cell_counts, read_counts = [], []
    quality = {"libraries": [], "mrna_cells": []}
    library_columns = {
        "Pct_Q30_Bases_in_Filtered_R2": "pct_q30_bases_in_filtered_r2",
        "Pct_CellLabel_UMI": "pct_celllabel_umi",
        "Pct_CellLabel_UMI_Aligned_Uniquely": "pct_celllabel_umi_aligned_uniquely",
        "Pct_Reads_Useful": "pct_reads_useful",
    }
    cell_columns = {
        "Pct_Reads_from_Putative_Cells": "pct_reads_from_putative_cells",
        "Median_Molecules_per_Cell": "median_molecules_per_cell",
        "Median_Bioproducts_per_Cell": "median_bioproducts_per_cell",
    }
    with metrics.open("r", encoding="utf-8-sig", newline="") as handle:
        for number, row in enumerate(csv.reader(handle, strict=True), 1):
            fields = [field.strip() for field in row]
            if not fields or not any(fields) or fields[0].startswith("#"):
                header = None
                continue
            if section_headers.intersection(fields):
                if len(fields) != len(set(fields)):
                    raise mex.ValidationError(f"Duplicate metrics header on CSV line {number}")
                header = fields
                continue
            if header is None:
                continue
            if len(fields) != len(header):
                raise mex.ValidationError(f"Native metrics row length mismatch on CSV line {number}")
            values = dict(zip(header, fields))
            if "Total_Reads_in_FASTQ" in values:
                count = mex.parse_count(values["Total_Reads_in_FASTQ"].replace(",", ""), number)
                if count < 1:
                    raise mex.ValidationError("Native metrics report zero input read pairs")
                read_counts.append(count)
            if "Total_Filtered_Reads" in values:
                total_filtered = mex.parse_count(values["Total_Filtered_Reads"].replace(",", ""), number)
                parsed = {
                    output: _quality_number(values[column], column, percentage=True)
                    for column, output in library_columns.items() if column in values
                }
                if set(library_columns) <= values.keys():
                    if not values.get("Library"):
                        raise mex.ValidationError("Complete native Library Quality metrics lack a library name")
                    quality["libraries"].append({
                        "library": values["Library"], "total_filtered_reads": total_filtered, **parsed,
                    })
            if "Putative_Cell_Count" in values:
                if "Bioproduct_Type" not in values:
                    raise mex.ValidationError("Native Cells metrics lack Bioproduct_Type")
                if values["Bioproduct_Type"].lower() == "mrna":
                    cell_counts.append(mex.parse_count(values["Putative_Cell_Count"].replace(",", ""), number))
                    parsed = {
                        output: _quality_number(values[column], column, percentage=column.startswith("Pct_"))
                        for column, output in cell_columns.items() if column in values
                    }
                    if set(cell_columns) <= values.keys():
                        quality["mrna_cells"].append(parsed)
    if not read_counts:
        raise mex.ValidationError("No positive Total_Reads_in_FASTQ rows found in native metrics")
    # BD defines Total_Reads_in_FASTQ as the number of input read PAIRS,
    # reported by library. Sum the library rows exactly once; never convert
    # this metric into R1+R2 sequence count or silently pick a matching row.
    # https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_metrics_summary.html
    observed_read_pairs = sum(read_counts)
    if expected_read_pairs is not None and observed_read_pairs != expected_read_pairs:
        raise mex.ValidationError(
            f"Native Total_Reads_in_FASTQ sums to {observed_read_pairs} input read pairs; "
            f"expected exactly {expected_read_pairs}"
        )
    if not cell_counts or any(value != filtered_cells for value in cell_counts):
        raise mex.ValidationError(
            f"Native mRNA Putative_Cell_Count values {cell_counts} do not all match the {filtered_cells} filtered matrix cells"
        )
    median_consistency = {
        "checked": False, "absolute_tolerance": 0.0, "relative_tolerance": 0.0,
        "policy": "Exact numeric equality; no version-specific rounding allowance assumed",
    }
    if matrix_qc is not None and (not quality["mrna_cells"] or not quality["libraries"]):
        raise mex.ValidationError("Incomplete BD 4.0 mRNA cell or library quality metrics")
    if matrix_qc is not None:
        comparison = {
            "median_molecules_per_cell": "median_umi_per_cell",
            "median_bioproducts_per_cell": "median_genes_per_cell",
        }
        for native_name, matrix_name in comparison.items():
            expected = matrix_qc.get(matrix_name)
            if (
                isinstance(expected, bool) or not isinstance(expected, (int, float))
                or not math.isfinite(expected) or expected < 0
            ):
                raise mex.ValidationError(f"Filtered matrix QC lacks a finite nonnegative {matrix_name}")
            if any(row[native_name] != expected for row in quality["mrna_cells"]):
                raise mex.ValidationError(f"Native {native_name} does not exactly equal filtered matrix {matrix_name}")
        median_consistency.update(
            checked=True, median_umi_per_cell=matrix_qc["median_umi_per_cell"],
            median_genes_per_cell=matrix_qc["median_genes_per_cell"],
        )
    size = report_html.stat().st_size
    with report_html.open("rb") as handle:
        start = handle.read(65536).lower()
        handle.seek(max(0, size - 16384))
        end = handle.read().lower()
    if b"<html" not in start or b"</html>" not in end:
        raise mex.ValidationError("Native pipeline report is not a complete HTML document")
    return {
        "passed": True, "mRNA_putative_cell_counts": cell_counts,
        "filtered_matrix_cells": filtered_cells, "cell_counts_match_matrix": True,
        "positive_input_read_rows": len(read_counts), "input_read_counts": read_counts,
        "input_read_pairs": observed_read_pairs, "expected_read_pairs": expected_read_pairs,
        "input_read_pairs_verified": expected_read_pairs is not None,
        "input_read_metric_unit": "read pairs, as defined by BD Total_Reads_in_FASTQ",
        "quality": quality, "matrix_median_consistency": median_consistency,
        "metrics_bytes": metrics.stat().st_size, "report_html_bytes": size,
        "HTML_document_complete": True,
        "scope": "Native report structure and documented mRNA cell/input-read metrics; no undocumented QC threshold applied",
    }


def finalize(
    bd_output: str | Path, candidate: str | Path, target_features: str | Path, samtools: str | Path, *,
    reference_chrnames: str | Path, expected_read_pairs: int, threads: int = 4,
) -> dict:
    root, candidate = Path(bd_output).resolve(strict=True), Path(candidate)
    if not root.is_dir():
        raise mex.ValidationError("BD output must be a directory")
    if candidate.exists() or candidate.is_symlink():
        raise FileExistsError(f"Refusing to overwrite candidate directory: {candidate}")
    if not Path(samtools).is_file() or not os.access(samtools, os.X_OK):
        raise mex.ValidationError("Provide an explicit executable samtools path")
    target = mex.load_target_features(target_features=target_features)
    raw = find_unique(root, "*_RSEC_MolsPerCell_Unfiltered_MEX.zip")
    filtered = find_unique(root, "*_RSEC_MolsPerCell_MEX.zip")
    native_bam = find_unique(root, "*_Bioproduct.bam")
    if native_bam.name.startswith("Combined_"):
        raise mex.ValidationError("Combined BD samples require demultiplexing before per-sample export")
    metrics = find_unique(root, "*_Metrics_Summary.csv")
    report_html = find_unique(root, "*_Pipeline_Report.html")
    candidate.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{candidate.name}.bdfinalize-", dir=candidate.parent))
    try:
        matrices = mex.export_bundle(raw, filtered, stage / "outs", target)
        native_reports = validate_native_reports(
            metrics, report_html, matrices["filtered"]["counts"]["cells"], expected_read_pairs,
            matrix_qc=matrices["filtered"]["counts"].get("qc"),
        )
        native = stage / "bd_native"
        native.mkdir()
        link_or_copy(native_bam, native / native_bam.name)
        indexes = [p for suffix in (".bai", ".csi")
                   for p in (Path(str(native_bam) + suffix), native_bam.with_suffix(suffix))
                   if p.is_file() and p.stat().st_size]
        if len(indexes) != 1:
            raise mex.ValidationError("Expected one nonempty native BAM index (.bai or .csi)")
        link_or_copy(indexes[0], native / indexes[0].name)
        link_or_copy(raw, native / "raw_RSEC_MEX" / raw.name)
        link_or_copy(filtered, native / "filtered_RSEC_MEX" / filtered.name)
        link_or_copy(metrics, stage / "outs" / metrics.name)
        link_or_copy(report_html, stage / "outs" / report_html.name)
        # Reuse the already validated exported barcode files; do not rescan
        # large matrices while preparing the BAM conversion.
        with mex.text_input(stage / "outs/raw_feature_bc_matrix/barcodes.tsv.gz") as handle:
            raw_cells = mex.read_barcodes(handle)
        with mex.text_input(stage / "outs/filtered_feature_bc_matrix/barcodes.tsv.gz") as handle:
            called_cells = mex.read_barcodes(handle)
        converted = convert_bam(
            native_bam, stage / "outs/possorted_genome_bam.bam", target, raw_cells, called_cells,
            samtools=samtools, reference_chrnames=reference_chrnames,
            threads=threads,
        )
        # Replace temporary paths in the reports before the atomic publish.
        def final_path(path: str) -> str:
            try:
                return str(candidate / Path(path).relative_to(stage))
            except ValueError:
                return path
        for key in ("bam", "index"):
            converted[key] = final_path(converted[key])
        for key in ("raw", "filtered"):
            matrices[key]["output"] = final_path(matrices[key]["output"])
        matrix_report = stage / "outs/bd_matrix_validation.json"
        matrix_report.write_text(json.dumps(matrices, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        result = {
            "sample": candidate.name, "passed": True, "features": len(target),
            "matrix": matrices, "bam": converted,
            "candidate": str(candidate), "target_features": str(Path(target_features)),
            "native_bam": str(candidate / "bd_native" / native_bam.name),
            "native_RSEC_MEX_retained": True, "native_metrics_and_report_retained": True,
            "native_reports": native_reports,
            "platform": "BD Rhapsody WTA", "compatible_tagged_bam": True,
        }
        (stage / "outs/validation.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        os.rename(stage, candidate)
        return result
    except BaseException:
        shutil.rmtree(stage)
        raise
