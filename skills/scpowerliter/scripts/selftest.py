"""Offline regression checks. No sequencing files, external programs or network."""
import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import checks
import compare_loom
import numbat
import sc
import singleron
import velocity


class Contract(unittest.TestCase):
    def setUp(self):
        self.cfg = json.loads((sc.HERE.parent / "examples/config.json").read_text())
        self.samples = self.cfg["samples"]

    def test_library_vs_lane(self):
        sc.manifest(self.cfg)
        self.assertEqual(len(sc.groups(self.cfg, None)), 3)
        libraries = numbat.group(self.cfg, "D01")
        self.assertEqual([s["id"] for s in libraries], ["T01", "T02"])
        self.assertEqual(sc.sample_table(self.cfg).count("T01\tD01\t10x"), 2)
        with self.assertRaises(ValueError):
            sc.groups(self.cfg, "unknown")

    def test_reject_wrong_manifest(self):
        for field, value in [("id", "T01"), ("id", "../B"), ("id", "D01_Numbat_joint"),
                             ("pairs", self.samples[0]["pairs"]), ("pairs", [["/no/mate.fq.gz"]]),
                             ("chemistry", "unknown"), ("numbat_tags", "CR/UR"), ("read_pairs", 0)]:
            with self.subTest(field=field, value=value):
                cfg = copy.deepcopy(self.cfg)
                cfg["samples"][1][field] = value
                with self.assertRaises(ValueError):
                    sc.manifest(cfg)

    def test_count_arguments(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(Path, "symlink_to") as link:
            out = Path(tmp) / "out"
            a, b = self.samples[:2]
            cmd = sc.tenx(self.cfg, a, out)
            self.assertIn("--create-bam=true", cmd)
            self.assertIn("--include-introns=true", cmd)
            self.assertIn("--sample=T01", cmd)
            self.assertEqual(link.call_count, 4)
            b["adt"] = dict(feature_ref="/ref/Tag1.csv", capture="polyA", read_pairs=1,
                            pairs=[["/a/1.fq.gz", "/a/2.fq.gz"]])
            cmd = sc.tenx(self.cfg, b, out)
            self.assertIn("--chemistry=SC3Pv3-polyA", cmd)
            self.assertIn("--feature-ref=/ref/Tag1.csv", cmd)
            self.assertFalse(any(x.startswith(("--sample=", "--fastqs=")) for x in cmd))
            csv = Path(next(x.split("=", 1)[1] for x in cmd if x.startswith("--libraries=")))
            self.assertEqual([row.split(",")[-1] for row in csv.read_text().splitlines()[1:]],
                             ["Gene Expression", "Antibody Capture"])

    def test_historical_tags(self):
        s = self.samples[-1]
        s.pop("pairs")
        s.pop("read_pairs")
        s.pop("chemistry")
        s.update(native_outs="/prior/out_Singleron/S01/outs", numbat_tags="CR/UR")
        self.samples[0]["numbat_tags"] = "CB/Auto"
        sc.manifest(self.cfg)
        self.assertIn("CR/UR", sc.sample_table(self.cfg))
        tags = {r["id"]: checks.numbat_tags(r) for r in [self.samples[0], s]}
        cmds = numbat.pileup_lines({sid: Path("/out") / sid / "outs" for sid in tags},
                                   Path("/stage"), "/ref/snp.vcf.gz", 10, tags)
        self.assertTrue(cmds[0].endswith("--UMItag Auto --cellTAG CB"))
        self.assertTrue(cmds[1].endswith("--UMItag UR --cellTAG CR"))
        s["pairs"] = [["/x/1.fq.gz", "/x/2.fq.gz"]]
        with self.assertRaises(ValueError):
            sc.manifest(self.cfg)

    def test_barcodes(self):
        s = self.samples[-1]
        self.assertEqual(len(velocity.cell_map(s, ["AAA-CCC-GGG", "AAA-CCC-TTT"])), 2)
        with self.assertRaises(ValueError):
            velocity.cell_map(s, ["AAA-CCC-GGG", "AAA_CCC_GGG"])
        self.assertEqual(velocity.cell_map(self.samples[2], ["123", "124"])["B01:123x"], "123")
        with self.assertRaises(ValueError):
            velocity.cell_map(self.samples[2], ["123-1", "124"])
        with self.assertRaises(ValueError):
            velocity.cell_map(self.samples[0], ["A"*16 + "-1", "A"*16 + "-2"])

    def test_legacy_intersection(self):
        count = ["AAA_CCC_GGG", "AAA_CCC_TTT", "CCC_GGG_TTT"]
        loom = ["S:CCCTTTAAAx", "S:CCCAAAAAAx", "S:CCCGGGAAAx"]
        report, pairs = compare_loom.compare(count, loom, [3, 3, 3], "312", "S:", "x")
        self.assertEqual(pairs, [(0, 2), (1, 0)])
        self.assertEqual((report["matched"], report["count_only"], report["loom_only"]), (2, 1, 1))
        with self.assertRaises(ValueError):
            compare_loom.compare(count, loom + loom, [3, 3, 3], "312", "S:", "x")

    def test_mex(self):
        rows = {"features.tsv.gz": ["A\tGA\tGene Expression", "B\tGB\tGene Expression",
                                    "C\tAC\tAntibody Capture"],
                "barcodes.tsv.gz": ["X", "Y"],
                "matrix.mtx.gz": ["%%MatrixMarket matrix coordinate integer general", "%", "3 2 2",
                                  "1 1 1", "3 2 4"]}
        with patch.object(checks, "lines", side_effect=lambda p: iter(rows[p.name])):
            genes = {"A": "GA", "B": "GB"}
            result = checks.read_matrix(Path("fixture"), genes, {"C"})
            self.assertEqual(result[2], (3, 2, 2))
            for bad in ({"B": "GB", "A": "GA"}, {"A": "GB", "B": "GA"}):
                with self.assertRaisesRegex(ValueError, "GEX ID, symbol or order"):
                    checks.read_matrix(Path("fixture"), bad, {"C"})
            rows["matrix.mtx.gz"].pop()
            with self.assertRaises(ValueError):
                checks.read_matrix(Path("fixture"), genes, {"C"})

    def test_singleron_layout(self):
        cfg = json.loads((sc.HERE.parent / "examples/singleron.json").read_text())
        sc.manifest(cfg)
        self.assertEqual(checks.output_root(cfg), Path(cfg["root"]) / "out/Singleron")
        self.assertEqual(checks.output_root(self.cfg), Path(self.cfg["root"]) / "out")
        for invalid in ("Singleron", "../other"):
            with self.assertRaises(ValueError):
                sc.manifest(dict(self.cfg, layout=invalid))

    def test_celescope_v2_lanes(self):
        sample = dict(self.samples[-1], pairs=[["/a/1.fq.gz", "/a/2.fq.gz"],
                                              ["/b/1.fq.gz", "/b/2.fq.gz"]])
        with tempfile.TemporaryDirectory() as tmp, patch.object(singleron.subprocess, "run") as run:
            work = Path(tmp) / "work"
            singleron.quantify(work, sample, Path("/ref/index"), 6, {"celescope": "2.2.2"}, 32)
            command, = run.call_args.args
            self.assertEqual(command[:3], ["celescope", "rna", "starsolo"])
            for flag, expected in (("--fq1", "/a/1.fq.gz,/b/1.fq.gz"),
                                   ("--fq2", "/a/2.fq.gz,/b/2.fq.gz"),
                                   ("--chemistry", "scopeV3.0.1"),
                                   ("--soloFeatures", "GeneFull_Ex50pAS"),
                                   ("--outdir", str(work / "S01/00.starsolo"))):
                self.assertEqual(command[command.index(flag) + 1], expected)

    def test_gexscope_wrong_input(self):
        s = self.samples[-1]
        with patch.object(sc, "nonempty") as exists, patch.object(sc, "reads") as reads:
            exists.side_effect = lambda p: Path(p)
            with patch.object(Path, "stat", side_effect=[MagicMock(st_ino=1), MagicMock(st_ino=2)]):
                reads.side_effect = [iter(["a", "b"]), iter(["a", "wrong"])]
                with self.assertRaisesRegex(ValueError, "record 2"):
                    sc.audit_inputs(s, set())
            self.assertEqual([call.args[2] for call in reads.call_args_list], [72, 50])

    def test_native_guard(self):
        for system, release in [("win32", "11"), ("linux", "6.1-microsoft-standard-WSL2")]:
            with patch.object(sys, "platform", system), patch.object(sc.platform, "release", return_value=release):
                with self.assertRaises(ValueError):
                    sc.native()

    def test_donor_dispatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.cfg["root"] = tmp
            steps = []
            def control(cmd, **kw):
                steps.append((cmd[-1], "numbat" if "--donor" in cmd else "count"))
            def count(cfg, sample):
                return {"passed": True, "cells": 2, "cells_with_tags": {"CB/UB": 2}}
            def velo(cfg, sample):
                steps.append((sample["id"], "velocyto"))
            with patch.object(sc, "tenx", side_effect=lambda c, s, p: ["count", s["id"]]), \
                    patch.object(sc, "binding", side_effect=lambda c, s: s["id"]), \
                    patch.object(sc, "check_count", side_effect=count), \
                    patch.object(sc, "velocity", side_effect=velo), \
                    patch.object(sc.subprocess, "run", side_effect=control), \
                    patch.object(sc, "outcomes", return_value={}), patch("builtins.print"):
                sc.execute(self.cfg, Path("stub.json"), sc.groups(self.cfg, "D01"), sc.STEPS, False)
            self.assertEqual(steps, [("T01", "count"), ("T01", "velocyto"),
                                     ("T02", "count"), ("T02", "velocyto"), ("D01", "numbat")])

    def test_velocity_layers(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("Optional in-memory layer check needs numpy")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            # Only a placeholder. HDF5 datasets are simulated in memory.
            (folder / "stub.loom").write_text("placeholder")
            h5 = MagicMock()
            ds = {"col_attrs/CellID": MagicMock(), "row_attrs/Accession": MagicMock()}
            ds["col_attrs/CellID"].asstr.return_value = np.array(["B01:100x", "B01:101x"])
            ds["row_attrs/Accession"].asstr.return_value = np.array(["A", "B"])
            for k in ("spliced", "unspliced", "ambiguous"):
                ds["layers/" + k] = np.eye(2, dtype=np.uint32)
            ds["matrix"] = 3 * np.eye(2, dtype=np.uint32)
            h5.File.return_value.__enter__.return_value = ds
            with patch.dict(sys.modules, h5py=h5), \
                    patch.object(velocity, "lines", return_value=["A\tGA\tGene Expression", "B\tGB\tGene Expression"]):
                args = (folder, self.samples[2], ["100", "101"], None)
                self.assertTrue(velocity.validate(*args)["matrix_equals_layer_sum"])
                ds["matrix"][0, 0] = 2
                with self.assertRaisesRegex(ValueError, "layer sum"):
                    velocity.validate(*args)

    def test_failure_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for d in ("status", "logs"):
                (root / "Program" / d).mkdir(parents=True)
            with self.assertRaisesRegex(ValueError, "bad sample"):
                with sc.job(root, "case"):
                    raise ValueError("bad sample")
            self.assertEqual((root / "Program/status/case.status").read_text().strip(), "FAILED")


if __name__ == "__main__":
    unittest.main(verbosity=2)
