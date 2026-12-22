"""Offline bootstrap tests. Use tiny text archives, no network or external executables."""
import gzip
import io
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import types
import unittest
from unittest.mock import patch

import bootstrap_tools as boot


class Bootstrap(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)

    def test_native_only(self):
        for system, release in (("win32", "10"), ("linux", "6.1-microsoft-standard-WSL2")):
            with patch.object(sys, "platform", system), patch.object(boot.platform, "release", return_value=release):
                with self.assertRaises(OSError):
                    boot.prepare({}, self.base)
        self.assertFalse((self.base / "install").exists())

    def test_installed_tools_and_site_config(self):
        py = self.base / "python"
        pileup = self.base / "pileup_and_phase.R"
        eagle = self.base / "eagle"
        gmap = self.base / "tables" / boot.MAP
        gmap.parent.mkdir()
        with gzip.open(gmap, "wt") as f:
            f.write("chromosome position rate cM\n")
        for p in (py, eagle, pileup, self.base / "cellranger"):
            p.write_text("fixture")
        cfg = {"samples": [{"platform": "10x"}],
               "tools": {"python": str(py), "cellranger": str(self.base / "cellranger"),
                         "r_libs_user": "/site/library"},
               "references": {"eagle": str(eagle)}}
        def fake(cmd, env, **kw):
            if str(cmd[0]).endswith("cellranger"):
                return "cellranger 9.0.0"
            return str(pileup) if cmd[0] == "Rscript" else ""
        with patch.object(boot, "native"), patch.object(boot, "find", return_value="/bin/demo"), \
                patch.object(boot, "capture", side_effect=fake), patch.object(os, "access", return_value=True), \
                patch.dict(sys.modules, fcntl=types.SimpleNamespace()), \
                patch.dict(os.environ, SCPOWERLITER_CELLRANGER_PACKAGE="private"), \
                patch.object(boot, "download", side_effect=AssertionError("unexpected network access")):
            result = boot.prepare(cfg, self.base, install=False)
        self.assertEqual(result["python"], str(py))
        self.assertEqual(result["env"]["R_LIBS_USER"], "/site/library")
        self.assertNotIn("SCPOWERLITER_CELLRANGER_PACKAGE", result["env"])
        self.assertEqual(cfg["references"]["pileup_script"], str(pileup))
        self.assertEqual(cfg["references"]["gmap"], str(gmap))
        self.assertFalse((self.base / "install").exists())

    def test_tenx_requires_authorized_package(self):
        with patch.object(boot, "find", return_value=None), patch.object(boot, "download") as fetch:
            with self.assertRaisesRegex(ValueError, "SCPOWERLITER_CELLRANGER_PACKAGE"):
                boot.configure_vendor("10x", {}, self.base / "install", {}, True, None)
            fetch.assert_not_called()

    def test_managed_check_reports_import_failure(self):
        with patch.object(boot.subprocess, "run") as run:
            run.return_value = types.SimpleNamespace(returncode=1, stderr="import failed\nmissing library", stdout="")
            self.assertIsNone(boot.capture(["python"], {}))
            with self.assertRaisesRegex(ValueError, "missing library"):
                boot.capture(["python"], {}, required=True)

    def test_bd_version_independent_of_star(self):
        exe = self.base / "rhapsody"
        exe.write_text("fixture")
        pkg = self.base / "rhapsody_internal/pythonRhapsody/lib/python3.11/site-packages/mist-4.0.egg-info/PKG-INFO"
        pkg.parent.mkdir(parents=True)
        with patch("bd_reference.bundled_star"), patch.object(boot, "capture", return_value="help"), \
                patch.object(os, "access", return_value=True), patch.object(boot, "find", return_value=None):
            for version in ("4.0", "5.0"):
                pkg.write_text(f"Name: mist\nVersion: {version}\n")
                tools = dict(rhapsody=str(exe))
                if version == "4.0":
                    boot.configure_vendor("bd", tools, self.base, {}, False, None)
                else:
                    with self.assertRaises(ValueError):
                        boot.configure_vendor("bd", tools, self.base, {}, False, None)

    def test_bd_does_not_inherit_numbat_library(self):
        from bd import vendor_env
        with patch.dict(os.environ, R_LIBS_USER="/other/R", R_HOME="/other", R_LIBS_SITE="/other/site"):
            env = vendor_env(self.base)
            self.assertNotIn("R_HOME", env)
            self.assertNotIn("R_LIBS_SITE", env)
            self.assertFalse(Path(env["R_LIBS_USER"]).exists())
            self.assertEqual(env["R_PROFILE_USER"], os.devnull)
            self.assertEqual(os.environ["R_LIBS_USER"], "/other/R")

    def test_tenx_finds_local_archive(self):
        previous = self.base / "packages" / "cellranger-9.0.0.tar.xz"
        previous.parent.mkdir()
        previous.write_text("fixture")
        with patch.object(boot, "find", return_value=None), patch.object(boot, "bundle") as unpack:
            boot.configure_vendor("10x", {}, self.base / "install", {}, True, None)
            self.assertEqual(unpack.call_args.args[2], str(previous))

    def test_package_download_does_not_log_url_parameters(self):
        with patch.object(boot, "native"), patch.object(boot, "build_opener") as opener:
            opener.return_value.open.side_effect = OSError("network details")
            with self.assertRaises(OSError) as ctx:
                boot.download("https://example.invalid/current?parameter=private", self.base / "dummy")
            self.assertNotIn("private", str(ctx.exception))
            self.assertNotIn("network details", str(ctx.exception))

    def test_bd_assembly_uses_one_release(self):
        payload = b"A" * (4 * 1024 * 1024) + b"last"
        tag = '"stable"'
        def reply(req, **kwargs):
            if req.get_method() == "HEAD":
                response = io.BytesIO()
                response.headers = {"ETag": '"stable"', "Content-Length": str(len(payload)), "Accept-Ranges": "bytes"}
                return response
            self.assertEqual(req.get_header("If-match"), '"stable"')
            first, last = map(int, req.get_header("Range")[6:].split("-"))
            response = io.BytesIO(payload[first:last + 1])
            response.status = 206
            response.headers = {"ETag": tag, "Content-Range": f"bytes {first}-{last}/{len(payload)}"}
            return response
        with patch.object(boot, "build_opener") as opener:
            opener.return_value.open.side_effect = reply
            self.assertTrue(boot._bd_download(self.base / "assembled"))
            self.assertEqual((self.base / "assembled").read_bytes(), payload)
            tag = '"new-release"'
            with self.assertRaisesRegex(ValueError, "release"):
                boot._bd_download(self.base / "changed")

    @unittest.skipUnless(hasattr(tarfile, "data_filter"), "archive installation needs a patched Python")
    def test_archive_validation_before_install(self):
        def build(member):
            src = self.base / "demo.tar.gz"
            with tarfile.open(src, "w:gz") as f:
                info = tarfile.TarInfo(member)
                info.size, info.mode = 4, 0o755
                f.addfile(info, io.BytesIO(b"demo"))
            return str(src)

        path = build("../escape")
        with self.assertRaisesRegex(ValueError, "Invalid"):
            boot.bundle(self.base, "demo", path, "tool", lambda path: None)
        self.assertFalse((self.base / "escape").exists())
        self.assertFalse((self.base / "demo").exists())
        path = build("folder/tool")
        with patch.object(os, "access", return_value=True):
            def reject(p):
                raise ValueError("wrong version")
            with self.assertRaisesRegex(ValueError, "wrong version"):
                boot.bundle(self.base, "demo", path, "tool", reject)
            self.assertFalse((self.base / "demo").exists())
            tool = boot.bundle(self.base, "demo", path, "tool", lambda p: None)
            self.assertEqual(tool.read_text(), "demo")
            with self.assertRaisesRegex(ValueError, "existing installation"):
                boot.bundle(self.base, "demo", path, "tool", lambda p: None)

    def test_failed_environment_is_not_published(self):
        with patch.object(boot, "manager", return_value="micromamba"), \
                patch.object(boot.subprocess, "run") as run:
            with self.assertRaisesRegex(ValueError, "broken dependency"):
                with boot.new_env(self.base, "core", boot.CORE_PKGS, {}) as exe:
                    exe.mkdir(parents=True)
                    raise ValueError("broken dependency")
            self.assertFalse(any(self.base.iterdir()))
            self.assertIn("velocyto.py=0.17.17", run.call_args.args[0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
