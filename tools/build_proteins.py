#!/usr/bin/env python3
"""Write the protein files the annotation page uses to name cloned genes, from a Swiss-Prot release.

    python tools/build_proteins.py uniprot_sprot.fasta.gz <out> --release 2026_04 --diamond <diamond>

Kept: every protein of the organisms labs clone from most, then viruses and proteins seen as protein or RNA from all
others, one for each group at least 90% identical. ``fingerprints.gz`` has a few words of each protein; ``p<n>.gz`` the
proteins themselves, relatives together. Needs DIAMOND, so it is run by hand for a new release, not at each deploy."""
from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / "site_templates" / "annotate"))
from proteins import _NONE, KEEP, LEAST, _bytes, short, words  # noqa: E402

LAB = ("HUMAN", "MOUSE", "RAT", "ECOLI", "YEAST", "DROME", "CAEEL", "DANRE", "ARATH", "XENLA", "CHICK", "SCHPO", "BACSU", "BOVIN", "PIG", "RABIT")
BUNDLES = 200
HEAD = re.compile(r"sp\|(\S+)\|(\w+?)_(\w+) (.*?) OS=(.*?) OX=\d+(?: GN=(.*?))? PE=(\d)")


def read(path: Path) -> list[dict]:
    out = []
    for block in gzip.open(path, "rt").read()[1:].split("\n>"):
        head, _, seq = block.partition("\n")
        m = HEAD.match(head)
        if not m:
            raise SystemExit(f"cannot read this header: {head[:100]}")
        out.append({"accession": m[1], "entry": m[2], "code": m[3], "name": m[4], "organism": m[5], "gene": m[6] or "", "level": int(m[7]), "sequence": seq.replace("\n", "")})
    return out


def groups(path: Path, diamond: str, threads: int) -> dict[str, str]:
    """accession -> the accession that stands for its group (90% identical over 90% of the length)."""
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([diamond, "linclust", "-d", str(path), "-o", f"{d}/g", "--approx-id", "90", "--member-cover", "90", "--threads", str(threads), "-M", "10G", "--tmpdir", d],
                       check=True, capture_output=True)
        return {b.split("|")[1]: a.split("|")[1] for a, b in (line.split() for line in open(f"{d}/g"))}


def trim(proteins: list[dict], group: dict[str, str]) -> list[dict]:
    kept = [p for p in proteins if p["code"] in LAB]
    done = {group[p["accession"]] for p in kept}
    for p in proteins:
        a = p["accession"]
        if group[a] == a and a not in done and (p["level"] <= 2 or re.search("virus|phage", p["organism"], re.I)):
            kept.append(p)
    return kept


def fingerprint(sequence: str) -> np.ndarray:
    h = np.unique(words(_bytes(sequence)))
    h = h[h != _NONE]
    return short(h[:max(LEAST, int(np.searchsorted(h, np.uint64(2**64 // KEEP))))])


def write(proteins: list[dict], out: Path, release: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rank = {c: i for i, c in enumerate(LAB)}
    key = lambda p: (zlib.crc32(p["entry"].encode()) % BUNDLES, p["entry"], rank.get(p["code"], len(LAB)), p["accession"])
    proteins = sorted(proteins, key=key)
    where = np.array([key(p)[0] for p in proteins])
    prints = [fingerprint(p["sequence"]) for p in proteins]
    count = np.array([len(f) for f in prints])
    stored = np.concatenate(prints)
    info = {"release": release, "proteins": len(proteins), "words": int(len(stored)), "bundles": np.searchsorted(where, np.arange(BUNDLES)).tolist()}
    length = np.minimum([len(p["sequence"]) for p in proteins], 65535)
    data = json.dumps(info).encode() + b"\n" + count.astype("<u2").tobytes() + length.astype("<u2").tobytes() + b"".join(((stored >> (8 * i)) & 255).astype(np.uint8).tobytes() for i in range(3))
    (out / "fingerprints.gz").write_bytes(gzip.compress(data, 9, mtime=0))
    for b in range(BUNDLES):
        rows = [p for p, w in zip(proteins[info["bundles"][b]:], where[info["bundles"][b]:]) if w == b]
        text = "\n".join("\t".join(p[k] for k in ("accession", "entry", "gene", "name", "organism", "sequence")) for p in rows)
        (out / f"p{b}.gz").write_bytes(gzip.compress(text.encode(), 9, mtime=0))
    print(f"{len(proteins):,} proteins, fingerprints {(out / 'fingerprints.gz').stat().st_size / 1e6:.1f} MB, "
          f"{BUNDLES} bundles {sum(f.stat().st_size for f in out.glob('p*.gz')) / 1e6:.1f} MB")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("fasta", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--release", required=True)
    ap.add_argument("--diamond", default="diamond")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    write(trim(read(a.fasta), groups(a.fasta, a.diamond, a.threads)), a.out, a.release)
