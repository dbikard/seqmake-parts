"""Name the protein an open reading frame encodes, from Swiss-Prot, without sending the sequence anywhere.

Two steps, so that the download stays small. ``Fingerprints`` holds a few short words of every protein and finds the
likely ones (``leads``). Their full sequences lie in bundles of several hundred proteins; the caller loads the bundles
asked for and ``confirm`` aligns the frame with them. Knows nothing about the page: bytes in, plain data out.
plasmidpedia/website/swissprot.py writes the files; what both must agree on (``words``) lives here."""
from __future__ import annotations

import gzip
import json
import re

import numpy as np

K = 6                # residues in a word
VARIED = 4           # a word has at least this many different residues: no linkers, no runs
KEEP = 32            # one word in this many is kept
LEAST = 8            # but at least this many for each protein
HIT = 4              # shared words that make a lead; proteins written backwards never reach it
TOP = 8              # leads whose bundles are asked for
MIN_AA = 60          # shorter alignments are not reported
ALIKE = 0.7          # nor are proteins less alike than this
_NONE = np.uint64(2**64 - 1)


def words(residues: np.ndarray) -> np.ndarray:
    """A 64-bit number for the word that starts at each residue; ``_NONE`` where the word is too plain to count."""
    n = len(residues) - K + 1
    if n < 1:
        return np.zeros(0, np.uint64)
    h, kinds = np.zeros(n, np.uint64), np.ones(n, np.uint8)
    for i in range(K):
        h = (h << np.uint64(5)) | (residues[i:n + i] & 31).astype(np.uint64)
        if i:
            new = np.ones(n, bool)
            for j in range(i):
                new &= residues[i:n + i] != residues[j:n + j]
            kinds += new
    h *= np.uint64(0x9E3779B97F4A7C15)
    h ^= h >> np.uint64(29)
    h *= np.uint64(0xBF58476D1CE4E5B9)
    h ^= h >> np.uint64(32)
    h[kinds < VARIED] = _NONE
    return h


def short(h: np.ndarray) -> np.ndarray:
    """The 24 bits of each word that are stored."""
    return ((h * np.uint64(0xD6E8FEB86659FD93)) >> np.uint64(40)).astype(np.uint32)


def _bytes(s: str) -> np.ndarray:
    return np.frombuffer(s.encode("ascii"), np.uint8)


class Fingerprints:
    """The stored words of every protein. ``data`` is the file plasmidpedia/website/swissprot.py wrote: a line of JSON, then the arrays."""

    def __init__(self, data: bytes):
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        cut = data.index(b"\n")
        self.info = json.loads(data[:cut])
        n, w = self.info["proteins"], self.info["words"]
        at = cut + 1
        self.count = np.frombuffer(data, "<u2", n, at).astype(np.intp)
        self.length = np.frombuffer(data, "<u2", n, at + 2 * n).astype(np.intp)
        raw = np.frombuffer(data, np.uint8, 3 * w, at + 4 * n).reshape(3, w).astype(np.uint32)
        self.stored = raw[0] | raw[1] << np.uint32(8) | raw[2] << np.uint32(16)
        self.owner = np.repeat(np.arange(n, dtype=np.int32), self.count)
        self.first = np.asarray(self.info["bundles"])        # the first protein of each bundle

    def leads(self, protein: str, known=()) -> list[int]:
        """The proteins that share the most with ``protein`` outside the ``known`` spans (0-based, half-open), best first."""
        h = words(_bytes(protein))
        free = h != _NONE
        for s, e in known:
            free[max(0, s - K + 1):e] = False
        if not free.any():
            return []
        seen = np.zeros(1 << 24, bool)
        seen[short(h[free])] = True
        shared = np.bincount(self.owner[seen[self.stored]], minlength=len(self.count))
        i = np.flatnonzero(shared >= HIT)
        score = shared[i] * self.length[i] / self.count[i]    # about how many residues are alike
        return i[np.argsort(-score, kind="stable")][:TOP].tolist()

    def bundles(self, leads) -> list[int]:
        """The bundles that hold these proteins, in the order of the leads."""
        return list(dict.fromkeys((np.searchsorted(self.first, leads, "right") - 1).tolist())) if len(leads) else []


def read_bundle(data: bytes) -> list[dict]:
    """The proteins of one bundle: a line each, tab-separated."""
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    keys = ("accession", "entry", "gene", "name", "organism", "sequence")
    return [dict(zip(keys, line.split("\t"))) for line in data.decode().splitlines()]


def _aligner():
    from Bio.Align import PairwiseAligner, substitution_matrices
    a = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"))
    a.open_gap_score, a.extend_gap_score = -11, -1
    return a


def _plain(s: str) -> str:
    return re.sub("[^ACDEFGHIKLMNPQRSTVWYBZX]", "X", s)


def _alike(protein: str, other: dict, aligner) -> dict | None:
    """How ``protein`` and one known protein align: spans (1-based), identity and every change."""
    q, s = _plain(protein), _plain(other["sequence"])
    a, same, size, changes, last = next(iter(aligner.align(q, s)), None), 0, 0, [], None
    if a is None:
        return None
    for (qs, qe), (ss, se) in zip(*a.aligned):
        if last:
            (lq, ls) = last
            if qs > lq:
                changes.append({"kind": "extra", "at": int(ls), "frame_at": int(lq) + 1, "residues": protein[lq:qs]})
            if ss > ls:
                changes.append({"kind": "missing", "at": int(ls) + 1, "to": int(ss), "frame_at": int(lq)})
        for i in range(qe - qs):
            if q[qs + i] == "X":                              # a residue of a known part, or an unread one: says nothing
                size -= 1
            elif q[qs + i] == s[ss + i]:
                same += 1
            else:
                changes.append({"kind": "change", "at": int(ss + i) + 1, "frame_at": int(qs + i) + 1, "from": s[ss + i], "to": protein[qs + i]})
        size += int(qe - qs)
        last = (qe, se)
    return {**{k: other[k] for k in ("accession", "entry", "gene", "name", "organism")}, "score": float(a.score), "same": same, "aligned": size,
            "identity": same / max(size, 1), "start": int(a.aligned[0][0][0]) + 1, "end": int(a.aligned[0][-1][1]),
            "from": int(a.aligned[1][0][0]) + 1, "to": int(a.aligned[1][-1][1]), "length": len(s), "changes": changes}


def confirm(protein: str, known, proteins: list[dict], close: int = 6) -> dict | None:
    """The protein of ``proteins`` that is most like ``protein`` outside the ``known`` spans, or None. ``also`` lists the
    organisms whose protein fits exactly as well, so that nobody reads one species into a sequence that several share."""
    masked = list(protein)
    for s, e in known:
        masked[s:e] = "X" * (min(e, len(protein)) - s)
    masked = "".join(masked)
    mine = np.unique(words(_bytes(masked)))
    text = _bytes("\n".join(p["sequence"] for p in proteins))
    ends = text == 10
    here = np.isin(words(text), mine[mine != _NONE]) & (np.convolve(ends, np.ones(K, int), "valid") == 0)     # no word runs over two proteins
    shared = np.bincount(np.cumsum(ends)[:len(here)][here], minlength=len(proteins))
    ranked = np.argsort(-shared, kind="stable")[:close]
    aligner = _aligner()
    hits = [h for i in ranked if shared[i] >= HIT for h in [_alike(masked, proteins[i], aligner)] if h and h["same"] >= MIN_AA and h["identity"] >= ALIKE]
    if not hits:
        return None
    best = max(hits, key=lambda h: h["score"])                # ties: the first, and bundles list the lab organisms first
    best["also"] = [h["organism"] for h in hits if h is not best and h["score"] == best["score"] and h["organism"] != best["organism"]]
    return best
