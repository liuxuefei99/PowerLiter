"""Locate or provision SCpowerLiter software without modifying existing installations."""
from contextlib import contextmanager, nullcontext
import gzip
from http.client import IncompleteRead
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.parse import urlsplit
from urllib.request import build_opener, HTTPRedirectHandler, ProxyHandler, Request


MICRO = "https://micro.mamba.pm/api/micromamba/linux-64/latest"
EAGLE = "https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz"
BD = "https://bd-rhapsody-public.s3.amazonaws.com/Rhapsody-Install-Bundle/rhapsodyPipeline-latest.tar.gz"
CELE = "https://raw.githubusercontent.com/singleron-RD/CeleScope/v2.2.2/conda_pkgs.txt"
TENX = "https://www.10xgenomics.com/support/software/cell-ranger/downloads"
MAP = "genetic_map_hg38_withX.txt.gz"
CORE_PKGS = ("python=3.10", "numpy<2", "velocyto.py=0.17.17", "pysam", "h5py",
             "samtools>=1.17", "htslib", "bcftools", "cellsnp-lite", "gzip", "tar")
R_PKGS = ("r-base=4.4", "r-numbat=1.5.2", "r-jsonlite", "r-ggplot2=3.5.*")
PY_CHECK = """
import sys, h5py, pysam, velocyto, loompy
from velocyto.commands.run10x import run10x
if sys.version_info < (3,10) or velocyto.__version__ != '0.17.17':
    raise RuntimeError('Need Python >=3.10 and velocyto 0.17.17')
"""
R_CHECK = """
for (pkg in c("numbat","optparse","glue","stringr","data.table","dplyr","vcfR",
              "Matrix","jsonlite","R.utils")) loadNamespace(pkg)
stopifnot(packageVersion("numbat") == "1.5.2")
cat(system.file("bin","pileup_and_phase.R",package="numbat",mustWork=TRUE))
"""


def native():
    if (sys.platform != "linux" or "microsoft" in platform.release().lower()
            or "WSL_DISTRO_NAME" in os.environ or platform.machine() not in ("x86_64", "amd64")):
        raise OSError("SCpowerLiter installation requires a native Linux x86-64 server")


class HTTPSOnly(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urlsplit(newurl).scheme != "https":
            raise ValueError("Refusing an insecure download redirect")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _bd_download(target):
    """Keep the official S3 object fixed across range requests on slow links."""
    from concurrent.futures import ThreadPoolExecutor
    url = BD.replace(".s3.amazonaws.com", ".s3.us-east-1.amazonaws.com")

    def request(req):
        return build_opener(ProxyHandler({}), HTTPSOnly()).open(req, timeout=90)

    with request(Request(url, method="HEAD")) as info:
        tag = info.headers.get("ETag")
        size = int(info.headers.get("Content-Length", 0))
        if not tag or tag.startswith("W/") or size <= 0 or info.headers.get("Accept-Ranges") != "bytes":
            return False
    block = 4 * 1024 * 1024

    def receive(start):
        end = min(size, start + block) - 1
        headers = {"Range": f"bytes={start}-{end}", "If-Match": tag}
        for attempt in range(3):
            try:
                with request(Request(url, headers=headers)) as src:
                    if (src.status != 206 or src.headers.get("ETag") != tag or
                            src.headers.get("Content-Range") != f"bytes {start}-{end}/{size}"):
                        raise ValueError("BD release or download range changed")
                    data = src.read(end - start + 2)
                    if len(data) != end - start + 1:
                        raise OSError("Incomplete download")
                with target.open("r+b") as f:
                    f.seek(start)
                    f.write(data)
                return
            except (OSError, EOFError, IncompleteRead):
                if attempt == 2:
                    raise

    target.touch(exist_ok=False)
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(receive, range(0, size, block)))
    return target.stat().st_size == size


def download(url, target):
    native()
    parts = urlsplit(url)
    if parts.scheme != "https" or not parts.hostname or parts.username or parts.password:
        raise ValueError("Use a trusted HTTPS download link or an absolute Linux archive path")
    if url == BD:
        with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
            payload = Path(tmp) / "package"
            try:
                if _bd_download(payload):
                    os.link(payload, target)
                    return
            except (OSError, ValueError, EOFError, IncompleteRead):
                print("Retrying BD installation from the global S3 endpoint", flush=True)
    try:
        with build_opener(ProxyHandler({}), HTTPSOnly()).open(url, timeout=120) as source:
            with target.open("xb") as dest:
                shutil.copyfileobj(source, dest, length=1024 * 1024)
            size = source.headers.get("Content-Length")
            if not target.stat().st_size or (size and target.stat().st_size != int(size)):
                raise OSError("Incomplete download")
    except (OSError, EOFError, IncompleteRead, ValueError) as exc:
        # A signed URL can contain temporary credentials. Never report the query.
        raise OSError(f"{parts.hostname}: software download failed ({type(exc).__name__}). "
                      "Check Linux connectivity and the package link. See references/installation.md") from None


def prepend(env, directory):
    return dict(env, PATH=str(directory) + os.pathsep + env.get("PATH", os.defpath))


def find(env, name):
    return shutil.which(name, path=env.get("PATH", os.defpath))


def capture(command, env, *, required=False):
    name = Path(command[0]).name
    try:
        p = subprocess.run(command, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           text=True, errors="replace", timeout=600 if required else 120, env=env)
    except (OSError, subprocess.TimeoutExpired) as exc:
        if required:
            cause = "timed out after 600 seconds" if isinstance(exc, subprocess.TimeoutExpired) else exc.strerror
            raise ValueError(f"Environment check for {name} failed: {cause}") from None
        return None
    if required and p.returncode:
        message = (p.stderr.strip() or p.stdout.strip() or "no diagnostic").splitlines()[-1][:240]
        raise ValueError(f"Environment check for {name} exited {p.returncode}: {message}")
    return p.stdout.strip() if p.returncode == 0 else None


def require_install(install, what):
    if not install:
        raise ValueError(f"Missing or incompatible {what}. Enable installation or see references/installation.md")


def manager(base, env):
    for command in ("micromamba", "mamba", "conda"):
        existing = find(env, command)
        if existing:
            return existing
    exe = base / "micromamba"
    if not exe.exists():
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            archive = Path(tmp) / "micromamba.tar.bz2"
            download(MICRO, archive)
            with tarfile.open(archive) as source:
                member = source.getmember("bin/micromamba")
                if not member.isfile():
                    raise ValueError("Missing micromamba executable")
                staged = Path(tmp) / "micromamba"
                with source.extractfile(member) as stream, staged.open("xb") as target:
                    shutil.copyfileobj(stream, target)
                staged.chmod(0o755)
                os.link(staged, exe)
    return str(exe)


@contextmanager
def new_env(base, name, packages, env):
    """Keep conda prefixes stationary and publish the symlink only after verification."""
    target = base / name
    if os.path.lexists(target):
        raise ValueError(f"Incompatible existing environment at {target}. Check it or choose another prefix")
    package_env = dict(env, MAMBA_ROOT_PREFIX=str(base / "mamba"),
                       CONDA_PKGS_DIRS=str(base / "pkgs"), PYTHONNOUSERSITE="1")
    package_env.pop("PYTHONPATH", None)
    package_env.pop("PYTHONHOME", None)
    exe = manager(base, package_env)
    container = Path(tempfile.mkdtemp(prefix=name + "-", dir=base))
    prefix = container / "env"
    try:
        cmd = [exe, "create", "-y", "-p", str(prefix), "--override-channels",
               "-c", "conda-forge", "-c", "bioconda", *packages]
        subprocess.run(cmd, env=package_env, check=True, stdin=subprocess.DEVNULL)
        yield prefix / "bin"
        target.symlink_to(prefix.relative_to(base), target_is_directory=True)
    except BaseException:
        # This private directory contains only this attempted installation.
        shutil.rmtree(container)
        raise


def bundle(base, key, source, command, validate):
    """Extract an approved distribution into a private staging area on the same filesystem."""
    if not hasattr(tarfile, "data_filter"):
        raise ValueError("For archive installation use a patched Python with tarfile.data_filter (e.g. 3.12+)")
    target = base / key
    if os.path.lexists(target):
        raise ValueError(f"Inspect the existing installation at {target} or choose another prefix")
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        stage = Path(tmp) / "unpacked"
        stage.mkdir()
        if source.startswith("https://"):
            archive = Path(tmp) / "package.tar"
            download(source, archive)
        else:
            archive = Path(source)
            if not archive.is_absolute() or not archive.is_file():
                raise ValueError(f"Expected absolute path or HTTPS archive for {key}")
        try:
            with tarfile.open(archive) as data:
                data.extractall(stage, filter="data")
        except tarfile.TarError as exc:
            raise ValueError(f"Invalid {key} distribution ({type(exc).__name__})") from None
        candidates = [p for p in (stage / command, *stage.glob("*/" + command)) if p.is_file()]
        if len(candidates) != 1 or not os.access(candidates[0], os.X_OK):
            raise ValueError(f"Expected one executable {command} in {key}")
        binary = candidates[0]
        validate(binary)
        binary.parent.rename(target)
    return target / command


def configure_core(tools, base, env, install):
    def test(python, e, strict=False):
        required = ("samtools", "cellsnp-lite", "bgzip", "tabix", "gzip", "gunzip", "zcat", "tar", "sh", "bash")
        missing = [cmd for cmd in required if not find(e, cmd)]
        if missing and strict:
            raise ValueError("Missing executables on PATH: " + ", ".join(missing))
        return not missing and capture([python, "-c", PY_CHECK], e, required=strict) is not None

    for key in ("samtools", "cellsnp_lite"):
        if tools.get(key):
            env = prepend(env, Path(tools[key]).parent)
    candidates = [tools.get("python"), sys.executable, find(env, "python3"), find(env, "python")]
    for python in dict.fromkeys(filter(None, candidates)):
        python = Path(python).absolute()
        e = prepend(env, python.parent) if tools.get("python") == str(python) else env
        if test(python, e):
            return str(python), e

    def managed(directory):
        e = prepend(env, directory)
        e.pop("PYTHONPATH", None)
        e.pop("PYTHONHOME", None)
        e["PYTHONNOUSERSITE"] = "1"
        python = directory / "python"
        test(python, e, strict=True)
        return str(python), e

    directory = base / "core/bin"
    if directory.is_dir():
        return managed(directory.resolve())
    require_install(install, "Python/velocyto, samtools, htslib or cellsnp-lite")
    with new_env(base, "core", CORE_PKGS, env) as directory:
        return managed(directory)


def configure_r(tools, refs, base, env, install):
    def test(e, strict=False):
        path = capture(["Rscript", "--vanilla", "-e", R_CHECK], e, required=strict)
        if path and Path(path).is_file():
            refs["pileup_script"] = path
            return True
        return False

    e = prepend(env, Path(tools["rscript"]).parent) if tools.get("rscript") else env.copy()
    if tools.get("r_libs_user"):
        e["R_LIBS_USER"] = tools["r_libs_user"]
    if test(e):
        return e

    def managed(directory):
        e = prepend(env, directory)
        for key in ("R_HOME", "R_LIBS", "R_LIBS_SITE"):
            e.pop(key, None)
        e["R_LIBS_USER"] = str(directory.parent / "lib/R/library")
        if not test(e, strict=True):
            raise ValueError(f"Cannot load numbat 1.5.2 and pileup_and_phase.R in {directory}")
        return e

    directory = base / "numbat/bin"
    if directory.is_dir():
        return managed(directory.resolve())
    require_install(install, "Rscript, numbat 1.5.2 or R dependencies")
    with new_env(base, "numbat", R_PKGS, env) as directory:
        return managed(directory)


def configure_eagle(refs, base, env, install, package):
    def check(exe):
        if not exe.is_file() or not os.access(exe, os.X_OK):
            raise ValueError("Expected executable eagle")
        table = exe.parent / "tables" / MAP
        if refs.get("gmap") and Path(refs["gmap"]).is_file():
            table = Path(refs["gmap"])
        if table.name != MAP:
            raise ValueError("Use the Eagle hg38 genetic map")
        with gzip.open(table, "rt") as source:
            if len(source.readline().split()) != 4:
                raise ValueError("Invalid Eagle hg38 map")
        return table

    for name in (refs.get("eagle"), base / "eagle/eagle", find(env, "eagle")):
        if name:
            exe = Path(name).absolute()
            try:
                table = check(exe)
            except (OSError, ValueError, EOFError):
                continue
            break
    else:
        require_install(install, "Eagle 2.4.1 and hg38 genetic map")
        exe = bundle(base, "eagle", package or EAGLE, "eagle", check)
        table = check(exe)
    refs.update(eagle=str(exe), gmap=str(table))


def configure_vendor(kind, tools, base, env, install, package):
    cmd = "cellranger" if kind == "10x" else "rhapsody"

    def check(exe):
        if kind == "10x":
            version = capture([exe, "--version"], env) or ""
            if not re.search(r"\b9\.0\.0\b", version):
                raise ValueError("Expected Cell Ranger 9.0.0")
        else:
            from bd_reference import bundled_star
            bundled_star(exe)
            lib = exe.resolve().parent / "rhapsody_internal/pythonRhapsody/lib"
            versions = list(lib.glob("python*/site-packages/mist-*.egg-info/PKG-INFO"))
            versions += list(lib.glob("python*/site-packages/mist-*.dist-info/METADATA"))
            if len(versions) != 1 or not re.search(r"(?m)^Version: 4\.0(?:\.\d+)?$",
                                                  versions[0].read_text(errors="replace")):
                raise ValueError("Expected BD Rhapsody WTA 4.0. Set SCPOWERLITER_BD_PACKAGE to the 4.0 bundle")
            if capture([exe, "pipeline", "--help"], env) is None:
                raise ValueError("Expected BD Rhapsody 4.0 with bundled STAR and pipeline command")

    for name in (tools.get(cmd), base / cmd / cmd, find(env, cmd)):
        if name and os.access(name, os.X_OK):
            exe = Path(name).absolute()
            try:
                check(exe)
            except (OSError, ValueError, subprocess.CalledProcessError):
                continue
            break
    else:
        require_install(install, cmd)
        if kind == "10x" and not package:
            for suffix in ("gz", "xz"):
                archive = base.parent / "packages" / f"cellranger-9.0.0.tar.{suffix}"
                if archive.is_file():
                    package = str(archive)
                    break
        if kind == "10x" and not package:
            raise ValueError(f"Cell Ranger 9.0.0 requires an authorized archive from {TENX}. "
                             "Set SCPOWERLITER_CELLRANGER_PACKAGE to the local path or signed HTTPS URL")
        exe = bundle(base, cmd, package or BD, cmd, check)
    tools[cmd] = str(exe)


def configure_cele(tools, base, env, install):
    def test(directory):
        e = prepend(env, directory)
        return (capture([directory / "celescope", "--version"], e) == "2.2.2"
                and capture([directory / "STAR", "--version"], e) is not None
                and capture([directory / "celescope", "rna", "starsolo", "--help"], e) is not None
                and capture([directory / "celescope", "rna", "mkref", "--help"], e) is not None)

    path = find(env, "celescope")
    for name in (tools.get("singleron_bin"), base / "celescope/bin", path and Path(path).parent):
        if name and Path(name).is_dir() and test(Path(name)):
            tools["singleron_bin"] = str(Path(name).resolve())
            return
    require_install(install, "CeleScope 2.2.2 for GEXSCOPE V2")
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        deps = Path(tmp) / "conda_pkgs.txt"
        download(CELE, deps)
        with new_env(base, "celescope", ["--file", str(deps), "pip"], env) as directory:
            e = prepend(env, directory)
            e.pop("PYTHONPATH", None)
            e.pop("PYTHONHOME", None)
            e["PYTHONNOUSERSITE"] = "1"
            pip = [directory / "python", "-m", "pip", "--isolated", "--no-input"]
            subprocess.run([*pip, "install", "--no-cache-dir", "celescope==2.2.2"], env=e, check=True)
            subprocess.run([*pip, "check"], env=e, check=True)
            if not test(directory):
                raise ValueError("CeleScope 2.2.2 setup failed. See references/singleron.md")
            tools["singleron_bin"] = str(directory)


def prepare(cfg, prefix: Path, *, install=True):
    """Provision required tools only and return the environment to pass to the controller."""
    native()
    import fcntl
    tools = cfg.setdefault("tools", {})
    refs = cfg.setdefault("references", {})
    kinds = {s["platform"] for s in cfg["samples"] if "native_outs" not in s}
    if not kinds <= {"10x", "bd", "singleron"}:
        raise ValueError("Unsupported platform")
    if not prefix.is_absolute() or prefix.resolve() == Path("/") or ".." in prefix.parts:
        raise ValueError("Use an absolute Linux software directory on a data disk")
    base = prefix / "install"
    env = dict(os.environ, TENX_DISABLE_TELEMETRY="1", PYTHONDONTWRITEBYTECODE="1")
    packages = {name: env.pop(f"SCPOWERLITER_{name.upper()}_PACKAGE", None)
                for name in ("cellranger", "bd", "eagle")}
    if install:
        base.mkdir(parents=True, exist_ok=True)
    # Serialize installations sharing this cache. No shell activation or dotfile edits.
    with ((base / ".lock").open("a") if install else nullcontext()) as lock:
        if install:
            fcntl.flock(lock, fcntl.LOCK_EX)
        for kind in ("10x", "bd"):
            if kind in kinds:
                configure_vendor(kind, tools, base, env, install,
                                 packages["cellranger" if kind == "10x" else kind])
        python, env = configure_core(tools, base, env, install)
        env = configure_r(tools, refs, base, env, install)
        configure_eagle(refs, base, env, install, packages["eagle"])
        if "singleron" in kinds:
            configure_cele(tools, base, env, install)
        return {"python": python, "env": env}
