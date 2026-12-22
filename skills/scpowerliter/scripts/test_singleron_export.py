"""Offline checks with generated labels and tiny count tables. No sample data."""
import gzip
from pathlib import Path
import tempfile
import unittest

from singleron_export import ValidationError, export_matrices, load_template


def table(folder, name, text, compress=True):
    folder.mkdir(parents=True, exist_ok=True)
    if compress:
        with gzip.open(folder / (name + ".gz"), "wt", encoding="utf-8") as f:
            f.write(text)
    else:
        (folder / name).write_text(text, encoding="utf-8")


def mex(folder, rows, cells, records, compress, declared=None):
    table(folder, "features.tsv",
          "".join(f"{k}\t{v}\tGene Expression\n" for k, v in rows), compress)
    table(folder, "barcodes.tsv", "\n".join(cells) + "\n", compress)
    table(folder, "matrix.mtx", "%%MatrixMarket matrix coordinate real general\n% fixture\n"
          + f"{len(rows)} {len(cells)} {len(records) if declared is None else declared}\n"
          + "".join(f"{i} {j} {n}\n" for i, j, n in records), compress)


class ExportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.ref = self.root / "features.tsv.gz"
        self.raw, self.called, self.out = (self.root / x for x in ("raw", "filtered", "stage"))
        self.template = "A\tshared\tGene Expression\nB\tshared\tGene Expression\nC\tchrM_gene\tGene Expression\n"
        self.features = [("C", "chrM_gene"), ("B", "shared"), ("A", "shared")]
        self.cells = ["left_mid_right", "first_second_third"]
        self.counts = [(1, 1, 3), (2, 1, 1), (3, 2, 5)]
        table(self.root, "features.tsv", self.template)
        mex(self.raw, self.features, self.cells[::-1] + ["uncalled"],
            [(1, 2, 3), (2, 2, 1), (3, 1, 5), (3, 3, 2), (2, 3, 0)], False)
        mex(self.called, self.features, self.cells, self.counts, True)

    def small(self):
        return export_matrices(self.raw, self.called, self.out, self.ref,
                               expected_features=3, mt_gene_ids={"C"})

    def test_full_template(self):
        # Preserve two gene IDs sharing a symbol, and pad unobserved features.
        more = "".join(f"X{i}\tname{i}\tGene Expression\n" for i in range(36_598))
        table(self.root, "features.tsv", self.template + more)
        result = export_matrices(self.raw, self.called, self.out, self.ref, mt_gene_ids={"C"})
        for kind in ("raw", "filtered"):
            path = self.out / f"{kind}_feature_bc_matrix"
            self.assertEqual(load_template(path / "features.tsv.gz"), load_template(self.ref))
            self.assertEqual(result[kind]["added_zero_rows"], 36_598)
        self.assertEqual(result["raw"]["umi_total"], 11)
        self.assertEqual(result["raw"]["serialized_entries"], 4)
        self.assertEqual(result["filtered"]["umi_total"], 9)
        self.assertEqual(result["filtered"]["median_umis"], 4.5)
        self.assertEqual(result["filtered"]["median_genes"], 1.5)
        self.assertEqual(result["filtered"]["median_mito_percent"], 37.5)
        self.assertEqual(result["filtered"]["zero_umi_barcodes"], 0)
        self.assertEqual(result["filtered"]["detected_genes"], 3)
        path = self.out / "filtered_feature_bc_matrix"
        with gzip.open(path / "barcodes.tsv.gz", "rt") as f:
            self.assertEqual(f.read().splitlines(), self.cells)
        with gzip.open(path / "matrix.mtx.gz", "rt") as f:
            self.assertEqual(f.read().splitlines()[1:], ["36601 2 3", "3 1 3", "2 1 1", "1 2 5"])
        with self.assertRaises(FileExistsError):
            export_matrices(self.raw, self.called, self.out, self.ref)

    def test_repeated_coordinate_counts_gene_once(self):
        mex(self.called, self.features, self.cells, [(1, 1, 1.0), (1, 1, 2), *self.counts[1:]], True)
        self.assertEqual(self.small()["filtered"]["median_genes"], 1.5)

    def test_failures_do_not_publish_half_a_pair(self):
        cases = {
            "unknown ID": ([("X", "chrM_gene"), *self.features[1:]], self.cells, self.counts),
            "changed symbol": ([("C", "other"), *self.features[1:]], self.cells, self.counts),
            "duplicate gene": ([self.features[0], *self.features[:2]], self.cells, self.counts),
            "duplicate barcode": (self.features, self.cells[:1] * 2, self.counts),
            "extra cell": (self.features, ["foreign", self.cells[1]], self.counts),
            "UMI shifted across cells": (self.features, self.cells, [(1, 1, 3), (2, 2, 1), (3, 2, 5)]),
            "zero called cell": (self.features, self.cells, self.counts[:2]),
            "fractional count": (self.features, self.cells, [(1, 1, 1.5), *self.counts[1:]]),
            "out of bounds": (self.features, self.cells, [(4, 1, 3), *self.counts[1:]]),
        }
        for problem, inputs in cases.items():
            with self.subTest(problem=problem):
                mex(self.called, *inputs, True)
                with self.assertRaises(ValidationError):
                    self.small()
                self.assertFalse(any(self.out.iterdir()))
        mex(self.called, self.features, self.cells, self.counts, True, declared=4)
        with self.assertRaises(ValidationError):
            self.small()

    def test_wrong_template_or_mitochondrial_ids(self):
        with self.assertRaises(ValidationError):
            load_template(self.ref)
        with self.assertRaises(ValidationError):
            export_matrices(self.raw, self.called, self.out, self.ref, expected_features=3,
                            mt_gene_ids={"unlisted"})
        table(self.root, "features.tsv", self.template.replace("Gene Expression", "Antibody Capture"))
        with self.assertRaises(ValidationError):
            self.small()


if __name__ == "__main__":
    unittest.main(verbosity=2)
