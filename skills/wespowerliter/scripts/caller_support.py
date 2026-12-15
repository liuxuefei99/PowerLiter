"""Compare two normalized human WES call tables, one row per PASS allele.

Use the same reference FASTA and tumor/normal pairs for both callers. Split
multiallelic sites, left-align, trim and verify REF upstream. This script
checks the summary tables only. A missing row does not establish absence.
"""
import argparse
import csv
import os
from pathlib import Path
import re


KEY = ("sample_id", "assembly", "CHROM", "POS", "REF", "ALT")
CHROM = re.compile(r"(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)")
BASES = re.compile("[ACGT]+")


def read_calls(path):
    if path.suffix.lower() != ".tsv" or path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular .tsv file: {path}")
    calls = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(reader, []) != [*KEY, "FILTER"]:
            raise ValueError(f"{path.name}: expected columns {' '.join(KEY)} FILTER")
        for line, row in enumerate(reader, 2):
            where = f"{path.name}:{line}"
            if len(row) != 7:
                raise ValueError(f"{where}: expected seven tab-separated fields")
            sample, build, chrom, pos, ref, alt, status = row
            if not re.fullmatch(r"\w[\w.-]*", sample):
                raise ValueError(f"{where}: invalid sample_id")
            if build not in {"GRCh37", "GRCh38", "hg19", "hg38"}:
                raise ValueError(f"{where}: unsupported assembly")
            if not CHROM.fullmatch(chrom) or not re.fullmatch("[1-9][0-9]{0,8}", pos):
                raise ValueError(f"{where}: expected chromosome 1-22/X/Y and 1-based POS")
            if status != "PASS":
                raise ValueError(f"{where}: provide PASS calls only")
            if not BASES.fullmatch(ref) or not BASES.fullmatch(alt) or ref == alt:
                raise ValueError(f"{where}: expected distinct, biallelic A/C/G/T alleles")
            if min(len(ref), len(alt)) != 1 or (
                max(len(ref), len(alt)) > 1 and ref[0] != alt[0]
                and not (pos == "1" and ref[-1] == alt[-1])
            ):
                raise ValueError(f"{where}: expected a single SNV or trimmed, anchored indel")
            key = sample, build, chrom, int(pos), ref, alt
            if key in calls:
                raise ValueError(f"{where}: duplicate variant for the same sample")
            calls.add(key)
    if not calls:
        raise ValueError(f"{path.name}: no PASS records, check caller completion")
    return calls


def order(key):
    sample, _, chrom, pos, ref, alt = key
    name = chrom.removeprefix("chr")
    return sample, int(name) if name.isdigit() else {"X": 23, "Y": 24}[name], pos, ref, alt


def compare(mutect2, strelka, out):
    if mutect2.samefile(strelka):
        raise ValueError("provide separate Mutect2 and Strelka input files")
    left, right = read_calls(mutect2), read_calls(strelka)
    if {k[0] for k in left} != {k[0] for k in right}:
        raise ValueError("sample sets differ: check missing analyses or samples with zero PASS calls")
    union = left | right
    if len({k[1] for k in union}) != 1:
        raise ValueError("inconsistent assembly labels")
    if len({k[2].startswith("chr") for k in union}) != 1:
        raise ValueError("inconsistent chromosome prefixes")

    # Different indels at the same start can have REF strings of different lengths.
    references = {}
    for _, _, chrom, pos, ref, _ in union:
        other = references.get((chrom, pos), "")
        if not (other.startswith(ref) or ref.startswith(other)):
            raise ValueError(f"conflicting REF at {chrom}:{pos}, check the reference FASTA")
        if len(ref) > len(other):
            references[chrom, pos] = ref

    # Keep individual variant summaries private even with a shared server's default umask.
    with open(out, "x", encoding="utf-8", newline="",
              opener=lambda path, flags: os.open(path, flags, 0o600)) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([*KEY, "caller_support"])
        for key in sorted(union, key=order):
            callers = ["Mutect2"] if key in left else []
            if key in right:
                callers.append("Strelka")
            writer.writerow([*key, ";".join(callers)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutect2", required=True, type=Path, help="Mutect2 PASS TSV")
    parser.add_argument("--strelka", required=True, type=Path, help="Strelka PASS TSV")
    parser.add_argument("--out", required=True, type=Path, help="new output TSV")
    args = parser.parse_args()
    try:
        compare(args.mutect2, args.strelka, args.out)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
