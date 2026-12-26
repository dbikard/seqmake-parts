#!/usr/bin/env python3
"""Vendor the seqmake-annotate wheel that the annotation page runs in the browser.

The page (site/annotate/) loads the engine as a wheel served from this site.
The wheel is built from a named seqmake commit (the one seqmake gives for a
release of the engine), never from a working tree: the commit is exported with
``git archive``, built with ``uv build``, and copied into ``docs/assets/annotate/``
with the rules it follows (RULES.md, the page annotation-rules/) and a provenance sidecar (source, version, commit, built, sha256) that
tests/test_annotate_page.py checks against the committed file.

Usage:  python tools/vendor_annotate_wheel.py --seqmake ~/seqmake --commit <sha>
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEST = ROOT / "docs" / "assets" / "annotate"
SIDECAR = DEST / "seqmake-annotate.version.json"
PACKAGE = "packages/seqmake-annotate"


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True).stdout.strip()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seqmake", required=True, type=Path, help="a seqmake git checkout")
    ap.add_argument("--commit", required=True, help="the seqmake commit to build from")
    a = ap.parse_args()
    repo = a.seqmake.expanduser().resolve()
    commit = _git(repo, "rev-parse", "--verify", a.commit + "^{commit}")
    version = _git(repo, "describe", "--tags", "--always", commit)
    source = _git(repo, "remote", "get-url", "origin")

    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "src"
        src.mkdir()
        archive = subprocess.run(["git", "-C", str(repo), "archive", commit],
                                 check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(src)], input=archive, check=True)
        dist = Path(tmp) / "dist"
        subprocess.run(["uv", "build", "--wheel", "--out-dir", str(dist), str(src / PACKAGE)],
                       check=True, capture_output=True)
        wheels = sorted(dist.glob("seqmake_annotate-*.whl"))
        if len(wheels) != 1:
            raise SystemExit(f"expected one wheel, got {[w.name for w in wheels]}")
        DEST.mkdir(parents=True, exist_ok=True)
        for old in DEST.glob("seqmake_annotate-*.whl"):
            old.unlink()
        wheel = DEST / wheels[0].name
        shutil.copyfile(wheels[0], wheel)
        shutil.copyfile(src / PACKAGE / "RULES.md", DEST / "RULES.md")

    meta = {
        "source": source,
        "path": PACKAGE,
        "wheel": wheel.name,
        "version": version,
        "commit": commit,
        "built": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sha256": hashlib.sha256(wheel.read_bytes()).hexdigest(),
    }
    SIDECAR.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"{wheel.relative_to(ROOT)} from seqmake {version} ({meta['sha256'][:12]})")


if __name__ == "__main__":
    main()
