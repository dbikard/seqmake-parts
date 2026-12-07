#!/usr/bin/env python3
"""Put a pinned Pyodide, with the packages the annotation page needs, into the site.

The annotation page (site/annotate/) runs seqmake-annotate in the visitor's
browser with Pyodide. To keep every request on this site (no CDN sees a
visitor), the deploy copies Pyodide's core files and the package wheels the
engine needs into ``<site>/pyodide/``. They are fetched at deploy time, not
committed: about 21 MB of binaries that would otherwise churn the repository.

Integrity: the core tarball must match the sha256 pinned below (recorded when
the version was adopted), and every package wheel must match the sha256 that
the tarball's own ``pyodide-lock.json`` gives for it. Downloads are cached in
``~/.cache/seqmake-parts-pyodide`` (or $PYODIDE_CACHE) so local rebuilds are
offline.

Usage:  python tools/fetch_pyodide.py [--site site]
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import shutil
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERSION = "0.27.7"
CORE_URL = (f"https://github.com/pyodide/pyodide/releases/download/{VERSION}/"
            f"pyodide-core-{VERSION}.tar.bz2")
CORE_SHA256 = "9bc8f127db6c590b191b9aee754022cb41b1a36c7bac233776c11c5ecb541be8"
PACKAGE_BASE = f"https://cdn.jsdelivr.net/pyodide/v{VERSION}/full/"
# What the page loads (worker.js): biopython and pydantic, with their
# dependencies from the lock file. micropip is not needed: the engine wheel
# is loaded with loadPackage(url).
WANTED = ("biopython", "pydantic")
CORE_FILES = ("pyodide.js", "pyodide.asm.js", "pyodide.asm.wasm",
              "python_stdlib.zip", "pyodide-lock.json", "package.json")


def _cache() -> Path:
    p = Path(os.environ.get("PYODIDE_CACHE", Path.home() / ".cache" / "seqmake-parts-pyodide"))
    p.mkdir(parents=True, exist_ok=True)
    return p


def _fetch(url: str, sha256: str, name: str) -> bytes:
    """Bytes of url, from the cache when present; fails on a hash mismatch."""
    path = _cache() / name
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == sha256:
        return path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "seqmake-parts-site-build"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    got = hashlib.sha256(data).hexdigest()
    if got != sha256:
        raise SystemExit(f"{name}: sha256 {got} does not match the pinned {sha256}")
    path.write_bytes(data)
    return data


def closure(lock: dict, wanted=WANTED) -> list[str]:
    """The lock-file package names needed for ``wanted``, dependencies included."""
    pkgs = lock["packages"]
    key = {k.lower().replace("_", "-"): k for k in pkgs}
    seen: list[str] = []

    def walk(name: str) -> None:
        k = key[name.lower().replace("_", "-")]
        if k in seen:
            return
        seen.append(k)
        for d in pkgs[k].get("depends", []):
            walk(d)

    for w in wanted:
        walk(w)
    return sorted(seen)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--site", default="site", help="the built site directory")
    a = ap.parse_args()
    out = (ROOT / a.site / "pyodide") if not Path(a.site).is_absolute() else Path(a.site) / "pyodide"
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)

    core = _fetch(CORE_URL, CORE_SHA256, f"pyodide-core-{VERSION}.tar.bz2")
    with tarfile.open(fileobj=io.BytesIO(core), mode="r:bz2") as tf:
        for m in tf.getmembers():
            name = m.name.split("/", 1)[-1]
            if m.isfile() and name in CORE_FILES:
                (out / name).write_bytes(tf.extractfile(m).read())
    lock = json.loads((out / "pyodide-lock.json").read_text(encoding="utf-8"))
    total = sum((out / f).stat().st_size for f in CORE_FILES)
    names = closure(lock)
    for n in names:
        entry = lock["packages"][n]
        data = _fetch(PACKAGE_BASE + entry["file_name"], entry["sha256"], entry["file_name"])
        (out / entry["file_name"]).write_bytes(data)
        total += len(data)
    print(f"pyodide {VERSION} + {len(names)} packages ({', '.join(names)}) -> "
          f"{out.relative_to(ROOT) if out.is_relative_to(ROOT) else out} ({total / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
