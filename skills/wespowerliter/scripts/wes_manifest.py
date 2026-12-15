"""Check WES mate names and an explicit tumor/normal design, without reading sequences."""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import re
import stat
import sys


DESIGN = ("patient_id", "sample_id", "sample_role", "tumor_site")
READ = re.compile(r".+[_.-]R?([12])(?:_\d{3})?\.(?:fastq|fq)\.gz", re.I)
SUFFIX = re.compile(r"\.(?:fastq|fq)(?:\.gz)?$", re.I)


def rows(path, columns):
    if path.suffix.lower() != ".tsv" or path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular .tsv file: {path}")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if sorted(header) != sorted(columns):
            raise ValueError(f"{path}: expected columns {', '.join(columns)}")
        order = [header.index(c) for c in columns]
        for row in reader:
            if not row:
                continue
            if len(row) != len(columns) or any(v.strip() != v or not v.isprintable() for v in row):
                raise ValueError(f"{path}:{reader.line_num}: malformed row or extra whitespace")
            yield tuple(row[i] for i in order)


def check_id(value):
    if not re.fullmatch(r"\w[\w.-]*", value):
        raise ValueError(f"Invalid identifier: {value!r}")


def load_design(path):
    samples = {}
    for patient, sample, role, site in rows(path, DESIGN):
        check_id(patient)
        check_id(sample)
        if sample in samples:
            raise ValueError(f"Duplicate sample_id in design: {sample}")
        if role not in {"tumor", "normal"}:
            raise ValueError(f"{sample}: expected tumor or normal")
        if role == "tumor" and site.casefold() in {"", "-", ".", "na", "n/a", "unknown"}:
            raise ValueError(f"{sample}: missing tumor_site (use a distinct site/time label)")
        if site not in {"", "-"}:
            check_id(site)
        samples[sample] = (patient, role, site)
    if not samples:
        raise ValueError("Empty design")
    return samples


def load_paths(path):
    files = defaultdict(list)
    for (entry,) in rows(path, ("path",)):
        parts = entry.split("/")
        if (len(parts) != 3 or parts[0] != "raw" or "\\" in entry
                or not SUFFIX.search(parts[2]) or not parts[2][0].isalnum()):
            raise ValueError(f"Expected raw/<sample>/<FASTQ name>, got {entry!r}")
        check_id(parts[1])
        files[parts[1]].append((parts[2], ""))
    return files


def scan(raw):
    """Inspect only directory entries and file metadata, never follow raw data links."""
    if raw.is_symlink() or not raw.is_dir():
        raise ValueError(f"Expected a real directory: {raw}")
    files = {}
    for folder in sorted(raw.iterdir()):
        if folder.is_symlink():
            raise ValueError(f"Refusing link: {folder}")
        if not folder.is_dir():
            if SUFFIX.search(folder.name):
                raise ValueError(f"Missing sample directory for {folder}")
            continue
        check_id(folder.name)
        files[folder.name] = []
        for item in folder.iterdir():
            info = item.lstat()
            if stat.S_ISDIR(info.st_mode) or stat.S_ISLNK(info.st_mode):
                raise ValueError(f"Unexpected directory or link: {item}")
            if SUFFIX.search(item.name):
                if not stat.S_ISREG(info.st_mode) or not item.name.isprintable():
                    raise ValueError(f"Invalid file: {item!r}")
                files[folder.name].append((item.name, "" if info.st_size else "empty_file"))
    return files


def check_reads(sample, files, manifest, plan):
    # Mask only the mate digit. Lane, chunk, extension and every other character must agree.
    groups = defaultdict(list)
    counts = Counter()
    issues = set() if files else {"no_fastq"}
    for name, issue in sorted(files):
        match = READ.fullmatch(name)
        if not match:
            reason = issue or ("uncompressed" if not name.lower().endswith(".gz") else "unknown_read")
            issues.add(reason)
            manifest.append((sample, f"raw/{sample}/{name}", "", reason))
            continue
        key = (name[:match.start(1)], name[match.end(1):])
        read = "R" + match[1]
        counts[read] += 1
        groups[key].append((name, read, issue))

    for group in groups.values():
        mates = Counter(read for _, read, _ in group)
        errors = {f"missing_{r}" for r in ("R1", "R2") if not mates[r]}
        if any(n > 1 for n in mates.values()):
            errors.add("duplicate_read")
        for name, read, issue in group:
            reasons = errors | ({issue} if issue else set())
            issues.update(reasons)
            manifest.append((sample, f"raw/{sample}/{name}", read, ",".join(sorted(reasons))))

    complete = not issues
    # A many-to-one naming plan would overwrite lanes. Leave all such decisions to review.
    expected = {f"{sample}_{n}.fq.gz" for n in (1, 2)}
    standardize = any(name not in expected for name, _ in files)
    if complete and standardize and len(groups) == 1 and plan is not None:
        pair = next(iter(groups.values()))
        for name, read, _ in pair:
            target = f"clean_fastq_links/{sample}/{sample}_{read[1]}.fq.gz"
            plan.append((sample, f"raw/{sample}/{name}", target))
    return (len(files), counts["R1"], counts["R2"], complete, standardize), issues


def audit(design, files):
    manifest, plan, sheet, pairs, eligibility = [], [], [], [], []
    by_patient = defaultdict(list)
    complete, issues = {}, {}
    for sample in sorted(set(design) | set(files)):
        info, problems = check_reads(sample, files.get(sample, []), manifest,
                                     plan if sample in design else None)
        complete[sample] = info[3]
        issues[sample] = problems
        patient, role, site = design.get(sample, ("", "unknown", ""))
        if patient:
            by_patient[patient].append(sample)
        else:
            problems.add("unregistered_sample")
        sheet.append((patient, sample, role, site, f"raw/{sample}", *info, ",".join(sorted(problems))))

    for patient, samples in sorted(by_patient.items()):
        tumors = [s for s in samples if design[s][1] == "tumor"]
        normals = [s for s in samples if design[s][1] == "normal"]
        sites = Counter(design[s][2].casefold() for s in tumors)
        valid = [s for s in tumors if complete[s]]
        points = len({design[s][2].casefold() for s in valid})
        kind = "no_tumor" if not points else "single_point" if points == 1 else "multi_point"
        reasons = set().union(*(issues[s] for s in samples))
        if not tumors:
            reasons.add("no_tumor")
        if len(sites) != len(tumors):
            reasons.add("duplicate_tumor_site")
        if not normals:
            reasons.add("missing_normal")
        elif len(normals) > 1:
            reasons.add("multiple_normals")
        elif not complete[normals[0]]:
            reasons.add("incomplete_normal")
        else:
            pairs.extend((patient, s, normals[0]) for s in valid if sites[design[s][2].casefold()] == 1)
        eligibility.append((patient, kind, len(valid), sum(complete[s] for s in normals), len(sites), points,
                            points >= 2 and not reasons, ",".join(sorted(reasons))))

    tables = {
        "fastq_manifest": (("sample_id", "path", "read", "issues"), manifest),
        "fastq_rename_plan": (("sample_id", "source", "target"), plan),
        "sample_sheet": ((*DESIGN, "raw_dir", "fastq_count", "r1_count", "r2_count",
                          "has_complete_pair", "needs_fastq_standardization", "issues"), sheet),
        "tumor_normal_pairs": (("patient_id", "tumor_sample", "normal_sample"), pairs),
        "evolution_eligibility": (("patient_id", "sequencing_design", "tumor_sample_count",
                                   "normal_sample_count", "planned_tumor_points", "complete_tumor_points",
                                   "evolution_eligible", "issues"), eligibility),
    }
    return tables, any(issues.values()) or any(row[-1] for row in eligibility)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path, help="TSV with one path column: raw/<sample>/<filename>")
    source.add_argument("--root", type=Path, help="Linux project containing raw/<sample>/ directories")
    parser.add_argument("--design", required=True, type=Path, help="TSV: " + ", ".join(DESIGN))
    parser.add_argument("--out", required=True, type=Path, help="New output directory")
    args = parser.parse_args()
    try:
        design = load_design(args.design)
        if args.root:
            if sys.platform != "linux":
                parser.error("--root requires Linux. Use --manifest for an offline name check.")
            raw = args.root / "raw"
            if args.out.resolve().is_relative_to(raw.resolve()):
                parser.error("Choose a destination outside raw/")
            files = scan(raw)
        else:
            files = load_paths(args.manifest)
        tables, review = audit(design, files)
        args.out.mkdir(mode=0o700, parents=True, exist_ok=False)
        for label, (columns, records) in tables.items():
            with (args.out / f"WES_{label}.tsv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow(columns)
                for row in records:
                    writer.writerow(str(x).upper() if isinstance(x, bool) else x for x in row)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
    print(f"Reports: {args.out} | {'review issues before use' if review else 'name and design checks passed'}")
    return int(review)


if __name__ == "__main__":
    sys.exit(main())
