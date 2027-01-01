"""The parts as the annotation engine holds them, stored ready to use.

Reading 1,300 GenBank files takes the visitor's browser two seconds at every
visit, always with the same result. This writes that result once, when the
site is built, with the same engine wheel the page runs (annotate.py
calls it). The browser reads it back in a tenth of the time.

Usage:  PYTHONPATH=<the engine wheel> python plasmidpedia/website/prepare_catalog.py <folder of .gb files> <output.gz>
"""
from __future__ import annotations

import gzip
import pickle
import sys
from pathlib import Path


def prepare(folder: str, out: str) -> None:
    from seqmake.annotate import load_catalog
    parts = load_catalog(folder)
    Path(out).write_bytes(gzip.compress(pickle.dumps(parts, protocol=5), 9, mtime=0))


if __name__ == "__main__":
    prepare(*sys.argv[1:])
