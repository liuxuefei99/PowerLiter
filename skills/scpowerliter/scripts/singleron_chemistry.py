"""Probe each lane with the CeleScope 2.2.2 interpreter, not the workflow Python."""
import json
import os
import platform
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import sys


KIT = "scopeV3.0.1"
N = 10000


def probe(r1, r2):
    import pysam
    from celescope.tools.barcode import Barcode, Chemistry, PATTERN_DICT

    detector = Chemistry(r1, assay="rna")
    calls = detector.check_chemistry()
    if calls != [KIT]:
        raise ValueError(f"Expected GEXSCOPE-V2 ({KIT}), detected {calls}")
    pattern = Barcode.parse_pattern(PATTERN_DICT[KIT])
    whitelists = []
    for part in Chemistry.get_whitelist(KIT):
        with Path(part).open(encoding="ascii") as fh:
            whitelists.append({line.split()[0] for line in fh if line.strip()})
    if len(whitelists) != 3 or any(not part for part in whitelists):
        raise ValueError("Expected three nonempty GEXSCOPE-V2 barcode lists")
    hits = Counter()
    exact = 0
    lengths = [Counter(), Counter()]
    with pysam.FastxFile(r1) as first, pysam.FastxFile(r2) as second:
        for i in range(N):
            a, b = next(first, None), next(second, None)
            if a is None or b is None:
                raise ValueError(f"Need {N} paired reads per lane for the stock detector")
            if a.name.removesuffix("/1") != b.name.removesuffix("/2"):
                raise ValueError(f"Mate mismatch at pair {i + 1}")
            for j, read in enumerate((a, b)):
                n = len(read.sequence)
                if n < (72, 50)[j] or not read.quality or len(read.quality) != n:
                    raise ValueError(f"Check R{j+1} read length and quality at pair {i + 1}")
                lengths[j][n] += 1
            hits[detector.seq_chemistry(a.sequence) or "uncalled"] += 1
            segments = Barcode.get_seq_list(a.sequence, pattern, "C")
            if len(segments) == 3 and all(v in ws for v, ws in zip(segments, whitelists)):
                exact += 1
    result = dict(label=KIT, checked_pairs=N, linker_hits=hits[KIT], calls=dict(hits),
                  exact_three_segment_hits=exact, r1_lengths=dict(lengths[0]), r2_lengths=dict(lengths[1]))
    # Official detection warns at <50% support. Stop to resolve uncertain kit evidence.
    if hits[KIT] <= N / 2 or not exact:
        raise ValueError("Review chemistry and whitelist support: " + json.dumps(result))
    return result


if __name__ == "__main__":
    if sys.platform != "linux" or "microsoft" in platform.release().lower() or "WSL_DISTRO_NAME" in os.environ:
        sys.exit("Run only on the Linux data server")
    if len(sys.argv) != 3:
        sys.exit("Expected R1 R2")
    with redirect_stdout(sys.stderr):
        try:
            stats = probe(sys.argv[1], sys.argv[2])
        except StopIteration:
            sys.exit("The stock detector requires 10,000 R1 records per lane")
    print(json.dumps(stats))
