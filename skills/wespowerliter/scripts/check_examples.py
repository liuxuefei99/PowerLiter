"""Offline regression checks using the bundled, fictional TSV examples."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
BASH = os.environ.get("WES_BASH") or shutil.which("bash")


class Examples(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.design = EXAMPLES / "design.tsv"
        self.paths = EXAMPLES / "paths.tsv"
        self.output = self.work / "pairs"
        self.calls = self.work / "support.tsv"

    def run_tool(self, name, *args, status=0):
        command = [sys.executable, ROOT / "scripts" / name, *args]
        result = subprocess.run(command, capture_output=True, cwd=self.work)
        self.assertEqual(result.returncode, status, result.stderr)

    def pairs(self, status=0):
        self.run_tool("wes_manifest.py", "--design", self.design, "--manifest",
                      self.paths, "--out", self.output, status=status)

    def compare(self, second=None, status=0):
        self.run_tool("caller_support.py", "--mutect2", EXAMPLES / "mutect2.tsv",
                      "--strelka", second or EXAMPLES / "strelka.tsv",
                      "--out", self.calls, status=status)

    def change(self, source, old, new):
        target = self.work / source.name
        text = source.read_text(encoding="utf-8")
        self.assertIn(old, text)
        target.write_text(text.replace(old, new), encoding="utf-8")
        return target

    @staticmethod
    def read(path):
        with path.open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_sampling_points_and_lanes(self):
        self.pairs()
        paired = self.read(self.output / "WES_tumor_normal_pairs.tsv")
        self.assertEqual({p["tumor_sample"]: p["normal_sample"] for p in paired}, {
            "DEMO_A_T1": "DEMO_A_N", "DEMO_A_T2": "DEMO_A_N", "DEMO_B_T": "DEMO_B_N"})
        a, b = self.read(self.output / "WES_evolution_eligibility.tsv")
        self.assertEqual((a["complete_tumor_points"], a["evolution_eligible"]), ("2", "TRUE"))
        self.assertEqual((b["complete_tumor_points"], b["evolution_eligible"]), ("1", "FALSE"))
        plan = self.read(self.output / "WES_fastq_rename_plan.tsv")
        self.assertFalse(any(row["sample_id"] == "DEMO_B_T" for row in plan))

    def test_lane_mismatch_despite_equal_mate_counts(self):
        self.paths = self.change(self.paths, "L002_R2", "L003_R2")
        self.pairs(1)
        b = self.read(self.output / "WES_evolution_eligibility.tsv")[1]
        self.assertIn("missing_R1", b["issues"])
        self.assertIn("missing_R2", b["issues"])

    def test_missing_point_blocks_evolution(self):
        self.paths = self.change(self.paths, "raw/DEMO_A_T2/DEMO_A_region_2_2.fq.gz", "")
        self.pairs(1)
        a = self.read(self.output / "WES_evolution_eligibility.tsv")[0]
        self.assertEqual((a["planned_tumor_points"], a["complete_tumor_points"],
                          a["evolution_eligible"]), ("2", "1", "FALSE"))

    def test_technical_replicate(self):
        self.design = self.change(self.design, "region_2", "region_1")
        self.pairs(1)
        a = self.read(self.output / "WES_evolution_eligibility.tsv")[0]
        self.assertIn("duplicate_tumor_site", a["issues"])
        self.assertEqual(a["evolution_eligible"], "FALSE")

    def test_missing_normal_blocks_pairing(self):
        self.paths = self.change(self.paths, "raw/DEMO_A_N/DEMO_A_N_1.fq.gz", "")
        self.pairs(1)
        pairs = self.read(self.output / "WES_tumor_normal_pairs.tsv")
        self.assertEqual([p["patient_id"] for p in pairs], ["DEMO_B"])

    def test_alleles_not_just_positions(self):
        self.compare()
        self.assertEqual([(r["POS"], r["ALT"], r["caller_support"]) for r in self.read(self.calls)],
                         [("101", "G", "Mutect2;Strelka"), ("202", "A", "Strelka"),
                          ("202", "T", "Mutect2")])

    def test_incompatible_tables(self):
        for old, new in [("GRCh38", "hg19"), ("DEMO_A_T2", "DEMO_A_T1"),
                         ("PASS", "FAIL"), ("chr1", "1")]:
            with self.subTest(old=old):
                self.compare(self.change(EXAMPLES / "strelka.tsv", old, new), 2)
                self.assertFalse(self.calls.exists())

    def test_existing_results_are_safe(self):
        self.output.mkdir()
        self.calls.write_text("keep", encoding="utf-8")
        self.pairs(2)
        self.compare(status=2)
        self.assertFalse(list(self.output.iterdir()))
        self.assertEqual(self.calls.read_text(encoding="utf-8"), "keep")

    def demo(self, paired):
        project = self.work / ("paired case" if paired else "single case")
        mode = ["--paired"] if paired else []
        self.run_tool("start_wes.py", "--demo", "--project", project, *mode)
        self.assertEqual({p.name for p in (project / "plan").iterdir()}, {"PLAN.md", "config.sh"})
        return project / "plan" / "config.sh"

    def preview(self, tool, config, *args, expect_failure=False):
        env = dict(os.environ, WES_PYTHON=Path(sys.executable).as_posix())
        cmd = [BASH, "scripts/" + tool + ".sh", config.as_posix(), *args]
        result = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, timeout=30)
        self.assertEqual(result.returncode != 0, expect_failure, result.stderr)
        return result.stdout.decode("utf-8", errors="replace")

    @unittest.skipUnless(BASH, "Bash not installed")
    def test_single_sample_modes(self):
        cfg = self.demo(False)
        single = self.preview("run_wes", cfg, "all", "--dry-run")
        self.assertIn("ApplyBQSR", single)
        self.assertNotIn("Mutect2", single)
        solo = self.preview("run_wes", cfg, "tumor-only", "--dry-run")
        self.assertIn("--panel-of-normals", solo)
        self.assertNotIn(" -normal ", solo)
        self.preview("run_wes", cfg, "call", "--dry-run", expect_failure=True)
        self.preview("run_strelka", cfg, "--dry-run", expect_failure=True)

    @unittest.skipUnless(BASH, "Bash not installed")
    def test_paired_resource_and_analysis_plan(self):
        cfg = self.demo(True)
        setup = self.preview("setup_wes", cfg, "all", "--dry-run")
        self.assertIn("gatk4", setup)
        self.assertIn("af-only-gnomad", setup)
        self.assertIn("Homo_sapiens_assembly38.fasta", setup)
        pair = self.preview("run_wes", cfg, "all", "--dry-run")
        self.assertEqual(pair.count("bwa mem"), 2)
        self.assertIn("-normal N01", pair)
        self.assertIn("FilterMutectCalls", pair)
        self.assertIn("configureStrelkaSomaticWorkflow.py", self.preview("run_strelka", cfg, "--dry-run"))
        self.preview("run_wes", cfg, "tumor-only", "--dry-run", expect_failure=True)

    @unittest.skipUnless(BASH, "Bash not installed")
    def test_demo_rejects_execution_and_unsafe_config(self):
        cfg = self.demo(True)
        self.preview("run_wes", cfg, "all", expect_failure=True)
        self.preview("setup_wes", cfg, "all", expect_failure=True)
        self.preview("run_strelka", cfg, expect_failure=True)
        with cfg.open("a", encoding="utf-8") as stream:
            stream.write("UNEXPECTED=1\n")
        self.preview("run_wes", cfg, "all", "--dry-run", expect_failure=True)


if __name__ == "__main__":
    unittest.main()
