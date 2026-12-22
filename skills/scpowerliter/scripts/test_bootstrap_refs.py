"""Offline reference bootstrap tests. No genomics downloads or external binaries."""
import gzip
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

import bootstrap_refs as br


class Response(io.BytesIO):
    def __init__(self, body, code=200, **headers):
        super().__init__(body)
        self.status = code
        self.headers = headers


class References(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        patcher = patch.object(br, "SHARED", ())
        patcher.start()
        self.addCleanup(patcher.stop)
        self.root = Path(temp.name)
        self.cfg = {"threads": 4, "samples": [{"id": "S01", "platform": "10x"}], "tools": {}}

    def test_resume_requires_right_offset(self):
        dst = self.root / "archive"
        with patch.object(br, "native"), patch.object(br.time, "sleep"), \
                patch.object(br.urllib.request, "build_opener") as factory:
            responses = factory.return_value.open
            responses.side_effect = [
                Response(b"abc", ETag='"release"', **{"Content-Length": "6"}),
                Response(b"def", 206, **{"Content-Range": "bytes 3-5/6"}),
            ]
            br._download("https://example.org/archive", dst)
            self.assertEqual(dict((k.lower(), v) for k, v in
                                  responses.call_args.args[0].header_items())["if-range"], '"release"')
            self.assertEqual(dst.read_bytes(), b"abcdef")
            responses.side_effect = [Response(b"abc", 206, **{"Content-Range": "bytes 1-3/4"})]
            with self.assertRaisesRegex(ValueError, "range"):
                br._download("https://example.org/archive", self.root / "bad")
            self.assertFalse((self.root / "bad").exists())

    def test_sourceforge_failover(self):
        with patch.object(br, "native"), patch.object(br.time, "sleep"), \
                patch.object(br.urllib.request, "build_opener") as factory, \
                patch.dict(br.os.environ, SCPOWERLITER_VCF_URL=br.SOURCES["VCF"][1]):
            responses = factory.return_value.open
            responses.side_effect = [TimeoutError("offline"), Response(b"oops", **{"Content-Type": "text/html"}),
                                     Response(gzip.compress(b"##fileformat=VCFv4.2\n"))]
            archive = br._source(self.root, "VCF")
            self.assertEqual(archive.name, br.VCF)
            self.assertEqual([c.args[0].full_url for c in responses.call_args_list],
                             [br.SOURCES["VCF"][1], *br.VCF_MIRRORS[:2]])

    def test_redirect_rejected(self):
        for link in ("http://example.org/insecure", "file:///dev/null", "https://a@host/object"):
            with self.assertRaises(ValueError):
                br._secure(link)

    def test_vcf_override_checks_basename_and_accepts_legacy_header(self):
        cfg = dict(self.cfg, references={})
        dst = self.root / br.VCF
        for url in (str(self.root / br.VCF.replace("AF5e4", "AF5e2")),
                    "https://example.org/other.hg19.vcf.gz?text=hg38"):
            with patch.dict(br.os.environ, SCPOWERLITER_VCF_URL=url), patch.object(br, "_download") as get:
                with self.assertRaisesRegex(ValueError, "SNP VCF"):
                    br._build("snpvcf", dst, cfg, self.root, None)
                get.assert_not_called()
                self.assertFalse(dst.exists())
        local = self.root / "mirror.gz"
        local.write_bytes(gzip.compress(b"##fileformat=VCFv4.2\n##reference=GRCh37.fa\n"))
        with patch.dict(br.os.environ, SCPOWERLITER_VCF_URL=str(local)):
            br._build("snpvcf", dst, cfg, self.root, None)
            self.assertEqual(dst.read_bytes(), local.read_bytes())

    def test_registry_manifest_selection_and_token_scope(self):
        layer = {"size": 17_920_000_000, "digest": "sha256:" + "a" * 64}
        raw = json.dumps({"layers": [{"size": 83_000_000}, layer]}).encode()
        address = "sha256:" + hashlib.sha256(raw).hexdigest()
        with patch.object(br, "MANIFEST", address), patch.object(br, "native"), \
                patch.object(br.urllib.request, "build_opener") as factory:
            get = factory.return_value.open
            get.side_effect = [Response(json.dumps(dict(token=str(1))).encode()), Response(raw)]
            self.assertEqual(br._panel_layer(), layer)
            query = br.urllib.parse.parse_qs(br.urllib.parse.urlsplit(get.call_args_list[0].args[0]).query)
            self.assertEqual(query["scope"], [f"repository:{br.REPOSITORY}:pull"])
            req = get.call_args_list[1].args[0]
            self.assertIn("Authorization", req.unredirected_hdrs)
            redirected = br._HTTPS().redirect_request(req, None, 307, "", {}, "https://example.org/blob")
            self.assertNotIn("Authorization", redirected.headers)
            self.assertNotIn("Authorization", redirected.unredirected_hdrs)

    def test_registry_fallback_only_extracts_panel(self):
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w:gz") as tar:
            for name in [*br.NEEDED["paneldir"], "chrX.genotypes.bcf", "../../untrusted", "AF5e2.vcf.gz"]:
                header = tarfile.TarInfo("data/1000G_hg38/" + name)
                header.size = 1
                tar.addfile(header, io.BytesIO(b"x"))
        data = raw.getvalue()
        descriptor = {"size": len(data), "digest": "sha256:" + hashlib.sha256(data).hexdigest()}
        dest = self.root / "panel"
        with patch.object(br, "native"), patch.object(br, "_panel_layer", return_value=descriptor), \
                patch.object(br, "_source", side_effect=zipfile.BadZipFile("HTML")), \
                patch.dict(br.os.environ, SCPOWERLITER_PANEL_URL=""), \
                patch.object(br, "_download", side_effect=lambda url, path, **kw: path.write_bytes(data)) as fetch:
            br._get_panel(self.root, dest)
            self.assertEqual(fetch.call_args.args[0], br.REGISTRY + "/blobs/" + descriptor["digest"])
            self.assertEqual({p.name for p in dest.iterdir()}, set(br.NEEDED["paneldir"]))
            self.assertFalse((self.root / "untrusted").exists())
            fetch.call_args.args[1].write_bytes(b"x" * len(data))
            with self.assertRaisesRegex(ValueError, "digest"):
                br._image_panel(self.root, self.root / "tampered")
            self.assertFalse((self.root / "tampered").exists())

    def test_panel_override_never_contacts_registry(self):
        with patch.dict(br.os.environ, SCPOWERLITER_PANEL_URL="/srv/mirror/file.zip"), \
                patch.object(br, "_source", side_effect=zipfile.BadZipFile("invalid")), \
                patch.object(br, "_image_panel") as registry:
            with self.assertRaisesRegex(ValueError, "SCPOWERLITER_PANEL_URL"):
                br._get_panel(self.root, self.root / "panel")
            registry.assert_not_called()

    def test_unsafe_tar_members(self):
        archive = self.root / "test.tar.gz"
        for i, (leaf, kind) in enumerate((("../../escape", tarfile.REGTYPE), ("link", tarfile.SYMTYPE))):
            with tarfile.open(archive, "w:gz") as out:
                member = tarfile.TarInfo(f"{br.TX}/{leaf}")
                member.type = kind
                out.addfile(member)
            with self.assertRaises(ValueError):
                br._unpack_tx(archive, self.root / f"unpacked-{i}")

    def test_mask_conversion(self):
        fai, src, out = [self.root / k for k in ("genome.fai", "table.gz", "mask.gtf")]
        fai.write_text("".join(f"chr{i}\t100\n" for i in range(1, 23)))
        with gzip.open(src, "wt") as f:
            for i in range(1, 24):
                strand = "+" if i % 2 else "-"
                f.write("\t".join(["1"] * 5 + [f"chr{i}", "0", "100", "0", strand] + ["A"] * 7) + "\n")
        br._make_mask(src, fai, out)
        rows = out.read_text().splitlines()
        self.assertEqual(len(rows), 22)
        self.assertEqual(rows[1].split("\t")[3:7], ["1", "100", ".", "-"])

    @unittest.skipUnless(importlib.util.find_spec("velocyto"), "Requires Linux velocyto environment")
    def test_velocyto_mask_reader(self):
        import velocyto
        self.assertEqual(velocyto.__version__, "0.17.17")
        fai, src, out = [self.root / k for k in ("ref.fai", "rmsk.gz", "mask.gtf")]
        fai.write_text("".join(f"chr{i}\t100\n" for i in range(1, 23)))
        with gzip.open(src, "wt") as f:
            for i in range(1, 23):
                for start, end in (("0", "10"), ("40", "70")):
                    f.write("\t".join(["1"] * 5 + [f"chr{i}", start, end, "0", "+"] + ["A"] * 7) + "\n")
        br._make_mask(src, fai, out)
        masks = velocyto.ExInCounter.read_repeats(SimpleNamespace(mask_ivls_by_chromstrand={}), str(out))
        self.assertEqual((masks["1+"][0].start, masks["1+"][0].end), (1, 10))

    def test_only_autosomes_and_indexes(self):
        archive = self.root / "panel.zip"
        dest = self.root / "out"
        with zipfile.ZipFile(archive, "w") as out:
            for name in br.NEEDED["paneldir"]:
                out.writestr("panel/" + name, b"placeholder")
            out.writestr("panel/chrX.genotypes.bcf", b"unused")
        br._panel(archive, dest)
        self.assertEqual({p.name for p in dest.iterdir()}, set(br.NEEDED["paneldir"]))
        with zipfile.ZipFile(archive, "w") as out:
            out.writestr("../chr1.genotypes.bcf", b"placeholder")
        with self.assertRaises(ValueError):
            br._panel(archive, self.root / "bad-panel")

    def test_prior_skips_unusable_directories(self):
        empty = self.root / "empty"
        empty.mkdir()
        for key, needed in (("paneldir", br.BCFS),
                            ("transcriptome", [n for n in br.NEEDED["transcriptome"] if not n.endswith(".fai")])):
            shared = self.root / key
            for name in needed:
                file = shared / name
                file.parent.mkdir(parents=True, exist_ok=True)
                file.write_bytes(b"x")
            self.assertFalse(br._complete(key, shared))
            self.assertEqual(br._index_source(key, [empty, shared]), shared)
            (shared / needed[0]).write_bytes(b"")
            self.assertIsNone(br._index_source(key, [empty, shared]))

    def test_celescope_links_in_staging_and_after_move(self):
        staged, dest = self.root / "staged", self.root / "final"
        staged.mkdir()
        for name in br.NEEDED["singleron_ref"] + ["genome.fa", "genes.gtf", "mito.txt"]:
            (staged / name).write_bytes(b"x")
        config = staged / "celescope_genome.config"
        config.write_text(f"[files]\nfasta = {dest / 'genome.fa'}\ngtf = genes.gtf\nmt_gene_list = mito.txt\n")
        self.assertTrue(br._complete("singleron_ref", staged, dest))
        staged.rename(dest)
        self.assertTrue(br._complete("singleron_ref", dest))
        for name in ("genome.fa", "genes.gtf", "mito.txt"):
            (dest / name).unlink()
            self.assertFalse(br._complete("singleron_ref", dest))
            (dest / name).write_bytes(b"x")

    def test_build_and_reuse(self):
        def make(key, dest, *args):
            if key in br.NEEDED:
                for name in br.NEEDED[key]:
                    file = dest / name
                    file.parent.mkdir(parents=True, exist_ok=True)
                    file.write_bytes(b"placeholder")
                if key == "singleron_ref":
                    for name in ("genome.fa", "genes.gtf"):
                        (dest / name).write_bytes(b"x")
                    (dest / "celescope_genome.config").write_text(
                        "[files]\nfasta = genome.fa\ngtf = genes.gtf\nmt_gene_list = None\n")
            else:
                dest.write_bytes(b"placeholder")

        with patch.object(br, "_build", side_effect=make) as build, \
                patch.object(br, "safe_path", side_effect=Path), \
                patch.dict(br.os.environ, SCPOWERLITER_REFS=str(self.root)):
            for platform, additional in (("10x", {"transcriptome", "mask_gtf", "snpvcf", "paneldir"}),
                                         ("bd", {"gex_features", "bd_ref"}),
                                         ("singleron", {"singleron_ref"})):
                cfg = dict(self.cfg, samples=[{"platform": platform}])
                br._prepare(cfg, self.root, True)
                self.assertEqual({c.args[0] for c in build.call_args_list}, additional)
                build.reset_mock()
                br._prepare(cfg, self.root, False)
                build.assert_not_called()
            (Path(cfg["references"]["singleron_ref"]) / "genome.fa").unlink()
            br._prepare(cfg, self.root, True)
            self.assertEqual(build.call_count, 1)
            self.assertEqual(Path(cfg["references"]["singleron_ref"]).parent.name, "rebuilt-singleron_ref")

    def test_no_partial_publication(self):
        def fail(key, dest, *args):
            dest.mkdir()
            raise OSError("disk full")

        with patch.object(br, "_build", side_effect=fail), \
                patch.dict(br.os.environ, SCPOWERLITER_REFS=""):
            with self.assertRaises(OSError):
                br._prepare(self.cfg, self.root, True)
        self.assertFalse((self.root / br.TX).exists())

    def test_bd_final_paths(self):
        dest = self.root / "staging/bd"
        dest.mkdir(parents=True)
        metadata = dest / "reference_provenance.json"
        metadata.write_text(json.dumps({"reference_archive": str(dest / "archive.tar.gz"),
                                        "feature_table": {"path": str(dest / "features.tsv.gz")}}))
        cfg = dict(self.cfg, tools={"rhapsody": "/opt/rhapsody"},
                   references={"bd_ref": str(self.root / "bd"), "transcriptome": "/ref/tx",
                               "gex_features": "/ref/template.tsv.gz"})
        with patch.object(br.subprocess, "run"):
            br._build("bd_ref", dest, cfg, self.root, None)
        record = json.loads(metadata.read_text())
        self.assertEqual(record["reference_archive"], str(self.root / "bd/archive.tar.gz"))
        self.assertEqual(record["feature_table"]["path"], str(self.root / "bd/features.tsv.gz"))


if __name__ == "__main__":
    unittest.main()
