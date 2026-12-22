"""Read-only comparison of historical Singleron loom and filtered barcode sets."""
import argparse
import json
import re
import sys
from pathlib import Path

from checks import lines, nonempty, require
from sc import native


def triplet(value, widths, order):
    """Only perform the documented splitting and supplied reordering."""
    value = value.removesuffix("-1")
    if re.fullmatch("[ACGTN]+", value):
        a, b, c = widths
        require(len(value) == a + b + c, "Wrong total barcode length")
        parts = [value[:a], value[a:a + b], value[a + b:]]
    else:
        parts = re.split(r"[_-]", value)
        require(len(parts) == 3 and [len(p) for p in parts] == widths
                and all(re.fullmatch("[ACGTN]+", p) for p in parts), "Check three-part barcode format")
    return tuple(parts[int(i) - 1] for i in order)


def compare(filtered, cells, widths, order, prefix, suffix):
    require(len(widths) == 3 and min(widths) > 0 and sorted(order) == list("123"), "Bad segment layout")
    counts, velocity = {}, {}
    for i, key in enumerate(filtered):
        bc = triplet(key, widths, "123")
        require(bc not in counts, "Filtered barcode collision")
        counts[bc] = i
    for j, key in enumerate(cells):
        require(key.startswith(prefix) and key.endswith(suffix), "Unexpected loom prefix/suffix")
        bc = triplet(key.removeprefix(prefix).removesuffix(suffix), widths, order)
        require(bc not in velocity, "Loom barcode collision")
        velocity[bc] = j
    require(counts and velocity, "Empty input")
    pairs = [(i, velocity[bc]) for bc, i in counts.items() if bc in velocity]
    return {"count": len(counts), "loom": len(velocity), "matched": len(pairs),
            "count_only": len(counts) - len(pairs), "loom_only": len(velocity) - len(pairs),
            "order": order}, pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--barcodes", type=Path, required=True)
    parser.add_argument("--loom", type=Path, required=True)
    parser.add_argument("--widths", type=int, nargs=3, required=True)
    parser.add_argument("--order", required=True, help="Loom segments in filtered order, e.g. 123")
    parser.add_argument("--prefix", default="")
    parser.add_argument("--suffix", default="")
    parser.add_argument("--indices", type=Path, help="Write matched 1-based column indices to a new file")
    a = parser.parse_args()
    native()
    import h5py
    with h5py.File(nonempty(a.loom), "r") as f:
        cells = list(f["col_attrs/CellID"].asstr()[:])
        require(len(cells) == f["matrix"].shape[1], "Loom column count mismatch")
    summary, pairs = compare(lines(a.barcodes), cells, a.widths, a.order, a.prefix, a.suffix)
    print(json.dumps(summary))
    require(pairs, "No matched cells. Review the library and barcode mapping")
    if a.indices:
        with a.indices.open("x") as f:
            f.write("filtered_column\tloom_column\n")
            for i, j in pairs:
                f.write(f"{i + 1}\t{j + 1}\n")
    if summary["count_only"] or summary["loom_only"]:
        sys.exit(2)


if __name__ == "__main__":
    main()
