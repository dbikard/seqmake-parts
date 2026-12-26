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
import importlib.util
import io
import json
import marshal
import os
import shutil
import sys
import tarfile
import urllib.request
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from env import http_headers  # noqa: E402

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
    req = urllib.request.Request(url, headers=http_headers())
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    got = hashlib.sha256(data).hexdigest()
    if got != sha256:
        raise SystemExit(f"{name}: sha256 {got} does not match the pinned {sha256}")
    path.write_bytes(data)
    return data


# Never imported by the page. Bio.SeqIO imports its other formats' modules, so
# only whole subpackages nothing reaches are listed; tests/test_annotate_page.py
# checks none of them is loaded by a real annotation.
UNUSED = (
    "Bio/Entrez/", "Bio/PDB/", "Bio/SearchIO/", "Bio/Phylo/", "Bio/Cluster/", "Bio/Graphics/",
    "Bio/Blast/", "Bio/KEGG/", "Bio/PopGen/", "Bio/motifs/", "Bio/phenotype/", "Bio/HMM/",
    "Bio/Pathway/", "Bio/SCOP/", "Bio/CAPS/", "Bio/ExPASy/", "Bio/Medline/", "Bio/UniGene/",
    "Bio/Emboss/", "Bio/Geo/", "Bio/Compass/", "Bio/Affy/", "Bio/SVDSuperimposer/", "BioSQL/",
    "numpy/random/", "numpy/f2py/", "numpy/fft/", "numpy/polynomial/", "numpy/testing/",
    "numpy/distutils/", "numpy/typing/", "numpy/doc/", "pydantic/v1/", "pydantic/mypy.py",
    # the standard library
    "idlelib/", "tkinter/", "turtledemo/", "turtle.py", "lib2to3/", "ensurepip/", "distutils/",
    "pydoc_data/", "pydoc.py", "unittest/", "doctest.py", "test/", "venv/", "wsgiref/", "xmlrpc/",
    "curses/", "dbm/", "imaplib.py", "smtplib.py", "poplib.py", "ftplib.py", "mailbox.py",
    "pdb.py", "cProfile.py", "profile.py", "pstats.py", "tabnanny.py", "webbrowser.py",
)
PYC_TAG = "cpython-312"         # the Python of this Pyodide


def _without_docstrings(body: bytes, name: str):
    """The module's syntax tree with every docstring emptied (not removed, so code
    that reads ``__doc__`` still finds a string). Asserts stay."""
    import ast
    tree = ast.parse(body, name)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) \
                and node.body and isinstance(node.body[0], ast.Expr) \
                and isinstance(node.body[0].value, ast.Constant) \
                and isinstance(node.body[0].value.value, str):
            node.body[0].value.value = ""
    return tree


def compile_archive(data: bytes, drop: tuple[str, ...] = UNUSED) -> bytes:
    """A wheel or the standard-library zip with every module compiled and the
    unused subpackages, tests and type stubs left out, so that the browser does
    not compile Python source at every visit. Deterministic: same input, same bytes."""
    if sys.implementation.cache_tag != PYC_TAG:
        raise SystemExit(f"compiling for the browser needs Python 3.12, not {sys.version.split()[0]}")
    src = zipfile.ZipFile(io.BytesIO(data))
    names = set(src.namelist())
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        def put(name: str, body: bytes) -> None:
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, body)
        for name in sorted(names):
            if name.endswith("/") or name.startswith(drop) or "/tests/" in name \
                    or name.endswith((".pyi", ".pyc", ".c", ".h", ".pyx", ".pxd")):
                continue
            body = src.read(name)
            if not name.endswith(".py"):
                put(name, body)
                continue
            try:
                code = compile(_without_docstrings(body, name), name, "exec", dont_inherit=True, optimize=0)
            except SyntaxError:         # a template, not a module
                put(name, body)
                continue
            # unchecked-hash .pyc in the module's own place (no source beside it)
            put(name + "c", importlib.util.MAGIC_NUMBER + (1).to_bytes(4, "little")
                + importlib.util.source_hash(body) + marshal.dumps(code))
    return out.getvalue()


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
                data = tf.extractfile(m).read()
                (out / name).write_bytes(compile_archive(data) if name.endswith(".zip") else data)
    lock = json.loads((out / "pyodide-lock.json").read_text(encoding="utf-8"))
    total = sum((out / f).stat().st_size for f in CORE_FILES)
    names = closure(lock)
    for n in names:
        entry = lock["packages"][n]
        data = _fetch(PACKAGE_BASE + entry["file_name"], entry["sha256"], entry["file_name"])
        data = compile_archive(data)
        # The lock file carries the hash Pyodide checks. The page's own cache is
        # renamed at every build (sw.js), so it never mixes files of two builds.
        digest = hashlib.sha256(data).hexdigest()
        (out / entry["file_name"]).write_bytes(data)
        entry["sha256"] = digest
        total += len(data)
    lock["packages"] = {k: v for k, v in lock["packages"].items() if k in names}
    (out / "pyodide-lock.json").write_text(json.dumps(lock, separators=(",", ":")), encoding="utf-8")
    config = out.parent / "annotate" / "config.json"
    if config.exists():                 # what the page downloads in all, for its progress bar
        cfg = json.loads(config.read_text(encoding="utf-8"))
        cfg["bytes"] = total + sum((config.parent / cfg[k]).stat().st_size for k in ("wheel", "catalog", "parts", "code"))
        config.write_text(json.dumps(cfg, indent=1) + "\n", encoding="utf-8")
    print(f"pyodide {VERSION} + {len(names)} packages ({', '.join(names)}) -> "
          f"{out.relative_to(ROOT) if out.is_relative_to(ROOT) else out} ({total / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
