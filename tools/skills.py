"""List, install or package skills from a local Git checkout. Python 3.10+."""
import argparse
import os
from pathlib import Path, PureWindowsPath
import re
import shutil
import subprocess
import zipfile


ROOT = Path(__file__).resolve().parents[1]
CLIENTS = {"codex": ".agents", "claude": ".claude"}
NAME = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")
PUBLIC = {"SKILL.md", "README.md", "LICENSE", "agents/openai.yaml"}
FOLDERS = {"references", "scripts", "assets", "examples"}
PRIVATE = re.compile(
    r"(?i)(?:^|[./_-])(?:credentials?|secrets?|passwords?|tokens?|api[_-]?key|cookies?|"
    r"id_rsa|id_ed25519|session|cache|temp|tmp|papers|demo-output|__pycache__)(?:[./_-]|$)"
    r"|\.(?:key|pem|pfx|p12|log|bak|pyc|swp|env|jsonl)$|(?:文献元数据|归档审计|README_来源与缺口)\."
)
SECRET = re.compile(
    rb"-----BEGIN [A-Z ]*PRIVATE KEY-----|(?:gh[pousr]_|github_pat_|sk-)[\w-]{20,}"
    rb"|(?i:[\"']?(?:password|api[_-]?key|access_token|secret|token)[\"']?\s*[:=]\s*[\"'][^\"'\n]+[\"'])"
)


def git(*args):
    env = dict(os.environ, GIT_NO_LAZY_FETCH="1", GIT_NO_REPLACE_OBJECTS="1")
    for key in ("GIT_DIR", "GIT_WORK_TREE", "GIT_OBJECT_DIRECTORY"):
        env.pop(key, None)
    return subprocess.check_output(["git", *args], cwd=ROOT, env=env)


def catalog():
    if not (ROOT / ".git").exists():
        raise ValueError("Use a Git checkout or install the individual release ZIP manually.")
    result = {}
    for entry in git("ls-tree", "-rz", "HEAD", "--", "skills/").split(b"\0"):
        if not entry:
            continue
        meta, path = entry.decode("utf-8").split("\t", 1)
        mode, _, oid = meta.split()
        parts = path.split("/", 2)
        if len(parts) == 3 and NAME.fullmatch(parts[1]) and len(parts[1]) <= 64:
            result.setdefault(parts[1], {})[parts[2]] = (mode, oid)
    return {k: v for k, v in result.items() if "SKILL.md" in v}


def read_skill(name, entries):
    files = {}
    for path, (mode, oid) in entries.items():
        parts = path.split("/")
        if mode not in {"100644", "100755"} or any(
            not part or part.startswith(".") or part.endswith((".", " ", "~"))
            or re.search(r'[\\:*?"<>|\x00-\x1f]', part) or PureWindowsPath(part).is_reserved()
            for part in [name, *parts]
        ):
            raise ValueError(f"Unsupported path or file type: {path!r}")
        if path not in PUBLIC and parts[0] not in FOLDERS:
            raise ValueError(f"Review file outside public skill layout: {path}")
        if PRIVATE.search(path):
            raise ValueError(f"Review potentially private file: {path}")
        data = git("cat-file", "blob", oid)
        if SECRET.search(data):
            raise ValueError(f"Review potential credential in: {path}")
        files[path] = data
    return files


def install(target, files):
    target.mkdir(parents=True, exist_ok=False)
    try:
        for relative, data in files.items():
            path = target / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(data)
    except BaseException:
        shutil.rmtree(target)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="Show skill names in HEAD")
    add = commands.add_parser("install", help="Install one skill without overwriting")
    add.add_argument("name")
    add.add_argument("--client", choices=CLIENTS, required=True)
    add.add_argument("--project", type=Path, help="Use an existing project instead of your home")
    pack = commands.add_parser("pack", help="Create a ZIP containing one skill folder")
    pack.add_argument("name")
    pack.add_argument("--output", type=Path, help="New ZIP file (default: dist/<name>.zip)")
    args = parser.parse_args()
    try:
        skills = catalog()
        if args.command == "list":
            for name in sorted(skills):
                print(name)
            return
        if args.name not in skills:
            raise ValueError("Unknown skill. Use 'list' to see available names.")
        files = read_skill(args.name, skills[args.name])
        if args.command == "install":
            base = (args.project or Path.home()).expanduser().resolve(strict=True)
            if not base.is_dir():
                raise ValueError("Project must be a directory.")
            target = base / CLIENTS[args.client] / "skills" / args.name
            if target.resolve() != target or target.is_symlink():
                raise ValueError(f"Refusing redirected install path: {target}")
            install(target, files)
        else:
            target = args.output or ROOT / "dist" / f"{args.name}.zip"
            target.parent.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as archive:
                for path, data in files.items():
                    archive.writestr(f"{args.name}/{path}", data)
        print(target)
    except FileExistsError:
        parser.error(f"Already exists: {target}. Choose a new destination.")
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
