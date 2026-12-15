"""Fetch a named set of public GRCh38 resources directly on Linux. No sample input."""
import argparse
import csv
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys
from tempfile import NamedTemporaryFile
from urllib.request import HTTPRedirectHandler, ProxyHandler, build_opener


MANIFEST = Path(__file__).resolve().parents[1] / "references" / "hg38.tsv"
URL = re.compile(
    r"https://storage\.googleapis\.com/(gcp-public-data--broad-references/hg38/v0/(?:somatic-hg38/)?"
    r"|gatk-best-practices/somatic-hg38/)([\w.-]+)\?generation=[0-9]+"
)


class DirectOnly(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError("Unexpected redirect. Check the resource manifest.")


def entries(stage):
    stages = {"map": {"map"}, "call": {"map", "call"}, "pon": {"pon"}}[stage]
    seen = set()
    with MANIFEST.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["stage"] not in stages:
                continue
            name, size, url = row["filename"], int(row["bytes"]), row["url"]
            match = URL.fullmatch(url)
            if (not match or size <= 0 or name in seen or name.startswith(".")
                    or name != match[2].replace(".fasta.64.", ".fasta.")):
                raise ValueError("Invalid hg38 manifest entry")
            seen.add(name)
            yield name, size, url
    if len(seen) != {"map": 13, "call": 15, "pon": 2}[stage]:
        raise ValueError("Incomplete hg38 file list")


def fetch(folder, stage, dry):
    rows = list(entries(stage))
    if dry:
        folder = PurePosixPath(folder)
        for name, size, url in rows:
            print(f"{size} bytes  {url} -> {folder / name}")
        print(f"Total if empty: {sum(r[1] for r in rows)} bytes")
        return
    if (sys.platform != "linux" or "microsoft" in os.uname().release.lower()
            or os.environ.get("WSL_INTEROP") or os.environ.get("WSL_DISTRO_NAME")):
        raise ValueError("Use an authorized Linux server, never Windows or WSL")
    if not folder.is_absolute() or folder == Path("/") or folder.is_symlink():
        raise ValueError("Choose a dedicated absolute reference directory")
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    missing = []
    for name, size, url in rows:
        path = folder / name
        if path.is_symlink() or (path.exists() and (not path.is_file() or path.stat().st_size != size)):
            raise ValueError(f"Existing resource differs: {path}. Use a fresh reference directory.")
        if path.exists():
            print(f"Keep {path} (size matches, verify its source)")
        else:
            missing.append((path, size, url))
    if shutil.disk_usage(folder).free < sum(row[1] for row in missing):
        raise ValueError("Insufficient free space for missing files")
    client = build_opener(ProxyHandler({}), DirectOnly())
    for path, size, url in missing:
        print(f"Fetching {path.name} ({size} bytes)", flush=True)
        with client.open(url, timeout=120) as response:
            if response.status != 200 or response.headers.get("Content-Length") != str(size):
                raise ValueError(f"Source size changed for {path.name}")
            # Publish only complete files. Never replace other data.
            with NamedTemporaryFile(dir=folder, prefix=".wes-", suffix=".partial") as temp:
                shutil.copyfileobj(response, temp, length=1024 * 1024)
                temp.flush()
                if temp.tell() != size:
                    raise ValueError(f"Incomplete transfer: {path.name}")
                os.link(temp.name, path)
    print(f"Ready: {len(rows)} reference files in {folder}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", required=True)
    parser.add_argument("--stage", choices=("map", "call", "pon"), required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        fetch(args.directory if args.dry_run else Path(args.directory), args.stage, args.dry_run)
    except (ValueError, OSError, KeyError, csv.Error) as exc:
        parser.error(str(exc))
