#!/usr/bin/env python3
"""Put the protein files of the annotation page into the site: <site>/proteins/<version>/.

They are made by tools/build_proteins.py from a Swiss-Prot release, once for each release, and kept as one tar file on
their own branch of this repository, not in main: 50 MB that never change. The tar must match the sha256 below. Downloads
are cached in ``~/.cache/seqmake-parts-proteins`` (or $PROTEINS_CACHE).

Usage:  python tools/fetch_proteins.py [--site site]
"""
from __future__ import annotations

import argparse
import hashlib
import io
import os
import sys
import tarfile
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from env import http_headers  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
VERSION = "2026_04"          # the UniProt release
URL = f"https://raw.githubusercontent.com/dbikard/seqmake-parts/proteins/proteins-{VERSION}.tar"
SHA256 = "4e63887a20c9ad9fc774635e4c489df3dee1f7db9cdea3e6d63131d7c28e1944"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="site")
    out = ROOT / ap.parse_args().site / "proteins" / VERSION
    cache = Path(os.environ.get("PROTEINS_CACHE", Path.home() / ".cache" / "seqmake-parts-proteins"))
    cache.mkdir(parents=True, exist_ok=True)
    kept = cache / f"proteins-{VERSION}.tar"
    if not kept.exists() or hashlib.sha256(kept.read_bytes()).hexdigest() != SHA256:
        with urllib.request.urlopen(urllib.request.Request(URL, headers=http_headers()), timeout=120) as r:
            data = r.read()
        if hashlib.sha256(data).hexdigest() != SHA256:
            raise SystemExit(f"{URL}: not the file this version was made with")
        kept.write_bytes(data)
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(kept.read_bytes())) as t:
        t.extractall(out, filter="data")
    print(f"proteins: {len(list(out.iterdir()))} files, Swiss-Prot {VERSION} -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
