"""Run an isolated single-library analysis from a platform name and two FASTQs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import sc
from checks import output_root, require
from numbat import safe_path
from pair_input import sample_from_pair, stage_pair


def data_path(value):
    p = safe_path(str(Path(value).expanduser().resolve()))
    require(p != Path("/") and not p.is_relative_to("/home"), "Choose a project on a data disk outside /home")
    return p


def load_site(prefix):
    path = prefix / "site.json"
    cfg = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    allowed = {"threads", "memory_gb", "star_sort_gib", "tools", "references"}
    require(isinstance(cfg, dict) and not set(cfg) - allowed,
            "Use site.json only for tools, references and resource limits")
    for key in ("tools", "references"):
        require(isinstance(cfg.setdefault(key, {}), dict), f"Expected an object for {key}")
    for key, default in (("threads", min(8, len(os.sched_getaffinity(0)))), ("memory_gb", 64),
                         ("star_sort_gib", 24)):
        sc.positive(cfg.setdefault(key, default), key)
    return cfg


def save_once(path, data):
    if path.exists():
        require(not path.is_symlink() and json.loads(path.read_text()) == data,
                f"Inputs, environment or settings changed. Choose a new --out instead of reusing {path}")
        return
    with path.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def analyze(cfg, root, preflight):
    sample, = cfg["samples"]
    path = root / "config.json"
    sid = sample["id"]
    count = root / "Program/status" / f"count_{sid}.json"
    dest = output_root(cfg) / sid
    measured = sc.pair_identity(sample)
    marker = root / "Program/pair.json"
    inputs = json.loads(json.dumps(measured))
    save_once(marker, dict(inputs=inputs, library=sample))
    if path.exists():
        saved = json.loads(path.read_text())
        sample["read_pairs"] = saved["samples"][0]["read_pairs"]
        require(cfg == saved, "Configuration changed. Use a new --out")
    if not count.exists():
        require(not os.path.lexists(dest), f"Inspect existing partial output: {dest}")
        print("Checking read pairs and measuring library size", flush=True)
        sc.audit_inputs(sample, set(), measure=True)
        require(measured == sc.pair_identity(sample), "Input changed during measurement")
    else:
        require(path.is_file(), "Missing config for previous count")
        sc.check_binding(cfg, sample)
    sc.manifest(cfg)
    save_once(path, cfg)
    print(f"{sid}: {sample['read_pairs']:,} pairs | {sample['platform']} | {dest}", flush=True)

    def controller(action, stage="all"):
        sc.main([action, "--stage", stage, "--config", str(path)], measured=measured)

    if preflight:
        require(not count.exists(), "Already quantified. Run the same pair command to check or resume")
        controller("preflight")
        return
    if not count.exists():
        controller("run")
    else:
        if not (dest / "velocyto").exists():
            controller("run", "velocyto")
        else:
            controller("verify", "velocyto")
        if not (dest / "Numbat_CNV/validation.json").exists():
            controller("run", "numbat")
        else:
            controller("verify", "numbat")
    require(measured == sc.pair_identity(sample), "Input files changed during the run")
    c, v, ph, cnv = (json.loads(p.read_text()) for p in [
        count, dest / "velocyto/validation.json", dest / "Numbat/validation.json",
        dest / "Numbat_CNV/validation.json"])
    require(c["features"] == 36601 and cnv["passed"] and ph["passed"]
            and ph["phased_chromosomes"] == list(range(1, 23)), "Review incomplete output")
    result = dict(sample=sid, platform=sample["platform"], read_pairs=sample["read_pairs"],
                  genes=c["features"], filtered_cells=c["cells"], loom_cells=v["cells"],
                  phased_chromosomes=len(ph["phased_chromosomes"]),
                  allele_cells=ph["samples"][sid]["covered_cells"], outcome=cnv["outcome"],
                  output=str(dest))
    save_once(root / "result.json", result)
    print(json.dumps(result, indent=2), flush=True)


def prepared(job):
    import bootstrap_refs
    cfg = job["cfg"]
    root = Path(cfg["root"])
    bootstrap_refs.prepare(cfg, Path(job["prefix"]), install=job["install"])
    cfg["samples"][0] = stage_pair(cfg["samples"][0], root)
    analyze(cfg, root, job["preflight"])


def main(argv=None):
    cli = argparse.ArgumentParser(prog="sc.py pair", description=__doc__)
    cli.add_argument("--platform", required=True, help="10x, BD or Singleron (新格元)")
    cli.add_argument("r1", type=Path)
    cli.add_argument("r2", type=Path)
    cli.add_argument("--out", type=Path, help="One isolated analysis directory")
    cli.add_argument("--prefix", type=Path, help="Reusable software, site.json and reference root")
    cli.add_argument("--sample")
    cli.add_argument("--donor")
    cli.add_argument("--chemistry")
    cli.add_argument("--threads", type=int)
    cli.add_argument("--memory-gb", type=int)
    cli.add_argument("--no-install", action="store_true", help="Never install or obtain missing resources")
    cli.add_argument("--preflight-only", action="store_true", help="Provision and check without running count")
    args = cli.parse_args(argv)
    sc.native()
    import fcntl
    import bootstrap_tools
    sample = sample_from_pair(args.r1, args.r2, args.platform, sample=args.sample,
                              donor=args.donor, chemistry=args.chemistry)
    prefix = data_path(args.prefix or os.getenv("SCPOWERLITER_HOME") or Path.cwd() / "scpowerliter-resources")
    root = data_path(args.out or Path.cwd() / f"sc-{sample['platform']}-{sample['id']}")
    require(not root.is_relative_to(prefix) and not prefix.is_relative_to(root),
            "Keep the installation and analysis directories separate")
    cfg = load_site(prefix)
    for key in ("threads", "memory_gb"):
        value = getattr(args, key)
        if value is not None:
            sc.positive(value, key)
            cfg[key] = value
    cfg.update(root=str(root), samples=[sample])
    if sample["platform"] == "singleron":
        cfg["layout"] = "Singleron"
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    program = root / "Program"
    require(not program.is_symlink() and not (root / "out").is_symlink(), "Unexpected project links")
    program.mkdir(exist_ok=True)
    with (program / ".pair.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (root / "config.json").exists():
            require((program / "pair.json").is_file(), "Existing project. Select a new --out")
        cache = program / "tmp"
        cache.mkdir(exist_ok=True)
        os.environ.update(TMPDIR=str(cache), NUMBA_CACHE_DIR=str(cache / "numba"),
                          MPLCONFIGDIR=str(cache / "mpl"), OPENBLAS_NUM_THREADS="1",
                          MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        setup = bootstrap_tools.prepare(cfg, prefix, install=not args.no_install)
        job = dict(cfg=cfg, prefix=str(prefix), install=not args.no_install, preflight=args.preflight_only)
        proc = subprocess.run([setup["python"], "-u", str(Path(__file__).resolve())],
                              input=json.dumps(job), text=True, env=setup["env"], pass_fds=(lock.fileno(),))
        if proc.returncode:
            raise SystemExit(proc.returncode)


if __name__ == "__main__":
    sc.native()
    try:
        prepared(json.load(sys.stdin))
    except (ValueError, OSError, RuntimeError, KeyError, TypeError, EOFError, subprocess.CalledProcessError) as exc:
        sys.exit(f"SCpowerLiter {type(exc).__name__}: {exc}")
