#!/usr/bin/env python3
"""Download the reference implementations the benchmark compares against.

Each file is fetched at a pinned commit and written under
``benchmark/originals/<tool>/``, which is not tracked by git: the upstream
projects carry their own licences (AGPL-3.0 for the Elofsson lab scripts,
for instance), so they are downloaded rather than vendored.

``benchmark/originals.lock.json`` records the sha256 of every file that was
downloaded, so a later run can tell whether upstream moved under a pin.

Usage::

    python benchmark/fetch_originals.py            # download what is missing
    python benchmark/fetch_originals.py --force    # download everything again
    python benchmark/fetch_originals.py --check    # verify against the lock
"""

import argparse
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

BENCHMARK_DIR = Path(__file__).resolve().parent
ORIGINALS_DIR = BENCHMARK_DIR / "originals"
LOCK_FILE = BENCHMARK_DIR / "originals.lock.json"

# tool -> (what it is, [(path under originals/<tool>/, url at a pinned commit)])
SOURCES = {
    "pdockq2": (
        "pDockQ2 (pmiDockQ), Zhu et al. 2023, AGPL-3.0",
        [
            (
                "pmidockq.py",
                "https://gitlab.com/ElofssonLab/afm-benchmark/-/raw/"
                "5866c6d45abc802217a618290f76390999a83461/src/pdockq2.py",
            )
        ],
    ),
    "ipsae": (
        "ipSAE, Dunbrack 2025",
        [
            (
                "ipsae.py",
                "https://raw.githubusercontent.com/DunbrackLab/IPSAE/"
                "6174cf9e71cb1bd660cc805856a18c4871a6dec3/ipsae.py",
            )
        ],
    ),
    "afm_lis": (
        "LIS and LIA, Kim et al. 2024",
        [
            (
                "lis_2024.ipynb",
                "https://raw.githubusercontent.com/flyark/AFM-LIS/"
                "4f6a83260303e8248c20b1d8d5f88d6cbda7963a/old/"
                "alphafold_interaction_scores_github_20240421.ipynb",
            )
        ],
    ),
    # Fetched as a package: core.py imports its siblings relatively.
    "reactifptm": (
        "reactifpTM, Simpkin et al. 2026, MIT",
        [
            (
                f"reactifptm/{name}",
                "https://raw.githubusercontent.com/hlasimpk/reactifptm/"
                "ad830611f03a56cb1becad226ffc257e79b4b1b8/src/reactifptm/" + name,
            )
            for name in ("__init__.py", "core.py", "file_handlers.py")
        ],
    ),
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def download(url, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url, timeout=120) as response:
        target.write_bytes(response.read())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--force", action="store_true", help="download again what is already there"
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="only check the files against the lock, download nothing",
    )
    args = parser.parse_args(argv)

    lock = json.loads(LOCK_FILE.read_text()) if LOCK_FILE.exists() else {}
    new_lock = {}
    changed, missing = [], []

    for tool, (what, files) in SOURCES.items():
        for name, url in files:
            key = f"{tool}/{name}"
            target = ORIGINALS_DIR / tool / name

            if args.check:
                if not target.exists():
                    missing.append(key)
                    continue
            elif args.force or not target.exists():
                print(f"downloading {key}  ({what})")
                download(url, target)
            else:
                print(f"keeping     {key}")

            if not target.exists():
                continue
            digest = sha256(target)
            new_lock[key] = {"url": url, "sha256": digest}
            if key in lock and lock[key]["sha256"] != digest:
                changed.append(key)

    if missing:
        print(f"\nMissing, run without --check: {', '.join(missing)}", file=sys.stderr)
        return 1
    if changed:
        print(
            f"\nDiffers from the lock: {', '.join(changed)}.\n"
            "Upstream moved under its pin, or the file was edited. Check the "
            "scores before updating originals.lock.json.",
            file=sys.stderr,
        )
        return 1

    if not args.check and new_lock != lock:
        LOCK_FILE.write_text(json.dumps(new_lock, indent=2, sort_keys=True) + "\n")
        print(f"\nwrote {LOCK_FILE.relative_to(BENCHMARK_DIR.parent)}")
    else:
        print("\neverything matches the lock")
    return 0


if __name__ == "__main__":
    sys.exit(main())
