"""Offline tests using header markers and mocked paths only."""
import io
from pathlib import Path, PurePosixPath
import unittest
from unittest.mock import patch

import pair_input as pair


class PairTests(unittest.TestCase):
    def test_platform_aliases_and_chemistries(self):
        for value, expected in (("10X Genomics", "10x"), ("cell ranger", "10x"),
                                ("BD Rhapsody WTA", "bd"), ("新格元平台", "singleron"),
                                ("GEXSCOPE-V2", "singleron")):
            self.assertEqual(pair.platform_name(value), expected)
        self.assertEqual(pair._assay("10x", None), {"chemistry": "auto"})
        self.assertEqual(pair._assay("10x", "SC3Pv2"), {"chemistry": "SC3Pv2"})
        self.assertEqual(pair._assay("bd", None), {"assay": "WTA"})
        self.assertEqual(pair._assay("singleron", None), {"chemistry": "GEXSCOPE-V2"})
        for kind, kit in (("bd", "Targeted"), ("10x", "SC5P-PE"), ("singleron", "V3")):
            with self.assertRaises(ValueError):
                pair._assay(kind, kit)
        with self.assertRaises(ValueError):
            pair.platform_name("unidentified")

    def test_header_styles(self):
        for header, mate in ((b"@stub/2\n", 2), (b"@stub 1:N:0:\n", 1), (b"@stub\n", None)):
            with patch.object(pair, "_gzip", return_value=False), \
                    patch("builtins.open", return_value=io.BytesIO(header)):
                self.assertEqual(pair._header(None), (b"@stub", mate))
        for bad in (b"", b"unknown\n", b"@stub/1 2:Y:0:\n"):
            with patch.object(pair, "_gzip", return_value=True), \
                    patch.object(pair.gzip, "open", return_value=io.BytesIO(bad)), \
                    self.assertRaises(ValueError):
                pair._header(None)

    def sample(self, *names, headers=((b"stub", None), (b"stub", None)), same=False, **kw):
        with patch.object(pair, "native"), patch.object(pair, "nonempty", side_effect=lambda p: p), \
                patch.object(Path, "samefile", return_value=same), \
                patch.object(pair, "_header", side_effect=headers):
            return pair.sample_from_pair(*names, "10x", **kw)

    def test_automatic_id_and_orientation(self):
        one, two = "X-01_S3_L001_R1_001.fastq.gz", "X-01_S3_L001_R2_001.fastq.gz"
        with self.assertWarns(UserWarning):
            s = self.sample(two, one)
        self.assertEqual((s["id"], s["donor"], s["chemistry"]), ("X-01", "D_X_01", "auto"))
        self.assertEqual([Path(p).name for p in s["pairs"][0]], [one, two])
        self.assertNotIn("read_pairs", s)
        with self.assertWarns(UserWarning):
            s = self.sample("a", "b", headers=((b"stub", 2), (b"stub", 1)))
        self.assertEqual(s["id"], "S01")
        self.assertEqual(Path(s["pairs"][0][0]).name, "b")
        self.assertEqual(self.sample("T.1_1.fq", "T.1_2.fq")["id"], "T_1")
        self.assertEqual(self.sample("a", "b", sample="Q1", donor="D04")["donor"], "D04")

    def test_refuse_ambiguous_or_unsafe_inputs(self):
        for options in (dict(same=True), dict(sample="../a"), dict(donor="X/Y"),
                        dict(headers=((b"a", 1), (b"b", 2))),
                        dict(headers=((b"a", 2), (b"a", 2))),
                        dict(headers=((b"a", 2), (b"a", 1)))):
            with self.assertRaises(ValueError):
                self.sample("T_R1.fastq.gz", "T_R2.fastq.gz", **options)

    def test_stage_only_when_needed(self):
        for name in ("S.001.fq.gz", "带 空格_R2.fastq.gz", "S_R2.fastq", "S_R2.gz"):
            self.assertFalse(pair._usable(PurePosixPath("/a", name), "bd"))
        s = dict(id="S01", platform="bd", pairs=[["/a/R1.fastq.gz", "/a/R2.fastq.gz"]])
        with patch.object(pair, "native"), patch.object(pair, "Path", PurePosixPath), \
                patch.object(pair, "_gzip", return_value=True), \
                patch.object(pair, "_header", side_effect=[(b"stub", 1), (b"stub", 2)]):
            self.assertIs(pair.stage_pair(s, "/project"), s)

    def test_bd_repeated_description(self):
        # In-memory placeholders only. No sequence files are used.
        class Buffer(io.BytesIO):
            def close(self):
                pass

        def stage(first, second):
            left, right = Buffer(), Buffer()
            with patch.object(pair, "_gzip", return_value=True), \
                    patch.object(pair.gzip, "open", side_effect=[Buffer(first), Buffer(second), left, right]):
                pair._stage_bd(["r1", "r2"], ["one", "two"])
            return left.getvalue(), right.getvalue()

        one = b"@stub 1 length=1\nx\n+stub 1 length=1\n?\n"
        two = one.replace(b"\nx\n", b"\ny\n")
        self.assertEqual(stage(one, two), (b"@stub/1\nx\n+\n?\n", b"@stub/2\ny\n+\n?\n"))
        for bad in (one, two + two, two.replace(b"stub", b"other"),
                    two.replace(b"+stub", b"+other"), two.replace(b"@stub ", b"@stub/1 ")):
            with self.assertRaises(ValueError):
                stage(one, bad)

    def test_non_linux_blocked_before_io(self):
        with patch("sc.sys.platform", "win32"), patch.object(pair, "nonempty") as seen:
            with self.assertRaises(ValueError):
                pair.sample_from_pair("one", "two", "10x")
            with self.assertRaises(ValueError):
                pair.stage_pair({}, "/work")
            seen.assert_not_called()


if __name__ == "__main__":
    unittest.main(verbosity=2)
