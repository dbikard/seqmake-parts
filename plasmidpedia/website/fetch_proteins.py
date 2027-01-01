"""Put the protein files of the annotation page into the site: <site>/proteins/<version>/.

They are made by plasmidpedia/website/swissprot.py from a Swiss-Prot release, once for each release, and kept as one tar file on
their own branch of this repository, not in main: 50 MB that never change. The tar must match the sha256 below. Downloads
are cached in ``~/.cache/seqmake-parts-proteins`` (or $PROTEINS_CACHE).

Usage:  plasmidpedia site [--site site]
"""
from __future__ import annotations

import hashlib
import io
import os
import tarfile
import urllib.request
from pathlib import Path


from plasmidpedia.sources.web import download, http_headers

VERSION = "2026_04"          # the UniProt release
URL = f"https://raw.githubusercontent.com/plasmidpedia/plasmidpedia.github.io/proteins/proteins-{VERSION}.tar"
SHA256 = "4e63887a20c9ad9fc774635e4c489df3dee1f7db9cdea3e6d63131d7c28e1944"


def fetch(site: Path) -> None:
    out = site / "proteins" / VERSION
    cache = Path(os.environ.get("PROTEINS_CACHE", Path.home() / ".cache" / "plasmidpedia"))
    cache.mkdir(parents=True, exist_ok=True)
    kept = cache / f"proteins-{VERSION}.tar"
    if not kept.exists() or hashlib.sha256(kept.read_bytes()).hexdigest() != SHA256:
        data = download(urllib.request.Request(URL, headers=http_headers()))
        if hashlib.sha256(data).hexdigest() != SHA256:
            raise SystemExit(f"{URL}: not the file this version was made with")
        kept.write_bytes(data)
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(kept.read_bytes())) as t:
        t.extractall(out, filter="data")
    print(f"proteins: {len(list(out.iterdir()))} files, Swiss-Prot {VERSION}")
