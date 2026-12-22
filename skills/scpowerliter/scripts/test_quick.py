"""Single-command orchestration tests. No FASTQs or external applications."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import quick
import sc


class PairWorkflow(unittest.TestCase):
    def setUp(self):
        self.cfg = json.loads((sc.HERE.parent / "examples/config.json").read_text())
        self.cfg["samples"] = self.cfg["samples"][1:2]
        self.sample = self.cfg["samples"][0]
        self.sample.pop("read_pairs")
        self.sample["chemistry"] = "auto"

    def test_auto_10x_excludes_adt(self):
        sc.manifest(self.cfg, measure=True)
        self.sample["adt"] = {"feature_ref": "/ref/t.csv", "pairs": [["/in/a.fq.gz", "/in/b.fq.gz"]]}
        with self.assertRaisesRegex(ValueError, "chemistry"):
            sc.manifest(self.cfg, measure=True)

    def test_resume_after_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Program/status").mkdir(parents=True)
            self.cfg["root"] = tmp
            status = root / "Program/status/count_T02.json"
            dest = root / "out/T02"
            def save(p, **obj):
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(json.dumps(obj))
            cfg = copy.deepcopy(self.cfg)
            def controller(argv, *, measured):
                self.assertEqual(measured, [("input", 1)])
                if argv[0] == "run" and argv[2] == "all":
                    save(status, passed=True, cells=23, features=36601, source="bound")
                    raise RuntimeError("interruption after count")
                if argv[2] == "velocyto":
                    save(dest / "velocyto/validation.json", cells=23)
                if argv[2] == "numbat":
                    save(dest / "Numbat/validation.json", passed=True,
                         phased_chromosomes=list(range(1, 23)), samples={"T02": {"covered_cells": 22}})
                    save(dest / "Numbat_CNV/validation.json", passed=True,
                         outcome="NO_CNV_AFTER_CELL_FILTER")
            with patch.object(sc, "manifest"), patch.object(sc, "binding", return_value="bound"), \
                    patch.object(sc, "pair_identity", return_value=[("input", 1)]) as identity, \
                    patch.object(sc, "audit_inputs", side_effect=lambda s, *a, **k: s.update(read_pairs=42)) as count, \
                    patch.object(sc, "main", side_effect=controller) as run, patch("builtins.print"):
                with self.assertRaisesRegex(RuntimeError, "interruption"):
                    quick.analyze(copy.deepcopy(cfg), root, False)
                quick.analyze(copy.deepcopy(cfg), root, False)
                quick.analyze(copy.deepcopy(cfg), root, False)
                self.assertEqual(count.call_count, 1)
                self.assertEqual([(c.args[0][0], c.args[0][2]) for c in run.call_args_list],
                                 [("run", "all"), ("run", "velocyto"), ("run", "numbat"),
                                  ("verify", "velocyto"), ("verify", "numbat")])
                result = json.loads((root / "result.json").read_text())
                self.assertEqual((result["outcome"], result["allele_cells"]), ("NO_CNV_AFTER_CELL_FILTER", 22))
                identity.return_value = [("changed", 2)]
                with self.assertRaisesRegex(ValueError, "changed"):
                    quick.analyze(copy.deepcopy(cfg), root, False)


if __name__ == "__main__":
    unittest.main()
