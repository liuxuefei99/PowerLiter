"""Export the ordered GEX feature table from the original 10x human 2020-A reference."""
import argparse
import gzip
import json
from pathlib import Path

from checks import check_template, lines, nonempty, refgenes, require
from sc import native


def build(reference, output, features=None):
    meta = json.loads(nonempty(reference / "reference.json").read_text())
    require(meta["genomes"] == ["GRCh38"] and meta["version"] == "2020-A",
            "Expected a single-genome GRCh38-2020-A reference")
    genes = refgenes(reference)
    with nonempty(reference / "star/geneInfo.tab").open() as index:
        require(int(next(index)) == len(genes), "Wrong STAR gene count")
        require([line.split()[0] for line in index] == list(genes), "GTF and STAR row order differ")
    expected = [f"{gid}\t{symbol}\tGene Expression" for gid, symbol in genes.items()]
    if features:
        selected = [line for line in lines(features) if line.endswith("\tGene Expression")]
        require(selected == expected, "10x feature table disagrees with reference IDs, names or order")
    require(output.name.endswith(".tsv.gz"), "Provide a new .tsv.gz output path")
    with gzip.open(output, "xt", encoding="utf-8") as f:
        f.write("\n".join(expected) + "\n")
    check_template(output, genes)
    print(f"{len(genes)} ordered gene IDs and symbols verified: {output}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--reference", type=Path, required=True)
    cli.add_argument("--features", type=Path, help="Optional existing 10x features.tsv.gz for cross-check")
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    native()
    build(args.reference, args.output, args.features)
