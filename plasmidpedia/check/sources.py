"""Check that each part is what its source holds, at the positions it gives.

This fetches the record named in ``source``, cuts out the stretch from ``start`` to ``end`` (the other strand with
``strand`` -1), and compares it with the part, letter by letter; for a protein from a DNA record, its translation. The
records in ``other_records`` that are said to hold the same sequence are compared with ``--all``.

It needs the network, so GitHub does not run it: use it when you source a part, or review one.

Usage::

    plasmidpedia check sources                 # every sourced part
    plasmidpedia check sources --slug ColE1 --slug Pneo
    plasmidpedia check sources --all --quiet   # the other records too; only what is wrong
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor

from plasmidpedia.model.genbank import is_sourced
from plasmidpedia.model.part_format import is_protein
from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.model.source import is_protein_record
from plasmidpedia.parts import read_parts
from plasmidpedia.sources.records import FETCHED, stretch
from plasmidpedia.sources.web import load_env

OK, LOOSE, SKIPPED, WRONG = "ok", "no positions", "NOT COMPARED", "WRONG"


def _reads(dna: str) -> list[str]:
    """What a stretch of DNA can encode, in the three frames of its strand."""
    from Bio.Seq import Seq
    return [str(Seq(dna[f:f + 3 * ((len(dna) - f) // 3)]).translate()) for f in range(3)]


def compare(part: dict, r: dict) -> tuple[str, str]:
    """(verdict, detail) for one record of a part."""
    seq, name = part["sequence"].upper().replace("U", "T" if not is_protein(part) else "U"), r["record"]
    if name.split(":")[0] not in FETCHED:
        return SKIPPED, f"{name}: no program reads this; compare it yourself"
    if r.get("differs"):
        return SKIPPED, f"{name}: the part differs from it, as it says: {r['differs']}"
    if is_protein(part) and r.get("protein") and not r.get("start"):
        r = {"record": f"NCBI:{r['protein']}"}      # the record names the protein it encodes
    if "start" not in r and name.startswith("NCBI:NC_0000"):
        return SKIPPED, f"{name}: a whole chromosome; say where (start, end)"
    got = stretch(r)
    if not got:
        return SKIPPED, f"{name}: could not be fetched"
    placed = bool(r.get("start"))
    from_dna = is_protein(part) and set(got) <= set("ACGTUN") and not is_protein_record(r["record"])
    if from_dna:
        reads = [t for s in ((got,) if placed else (got, reverse_complement(got))) for t in _reads(s)]
        # a start codon such as GTG is read as M
        if any(t.rstrip("*")[1:] == seq[1:] for t in reads[:1]) or not placed and any(seq[1:] in t for t in reads):
            return OK if placed else LOOSE, name
        inside = any(seq[1:] in t for t in reads)
        return WRONG, f"{name}: encodes {'more than ' if inside else 'something else than '}the part there"
    got = got if is_protein(part) else got.replace("U", "T")
    if got == seq:
        return OK, name
    if not placed and (seq in got + got[:len(seq)] or not is_protein(part) and reverse_complement(seq) in got + got[:len(seq)]):
        return LOOSE, f"{name}: holds the part; say where (start, end)"
    return WRONG, (f"{name}: {len(got)} letters there, {len(seq)} in the part" if len(got) != len(seq) else
                   f"{name}: the other strand" if not is_protein(part) and got == reverse_complement(seq) else
                   f"{name}: {sum(a != b for a, b in zip(got, seq))} of {len(seq)} letters differ there")


def verify(part: dict, also_others: bool = False) -> list[tuple[str, str]]:
    others = [r for r in part.get("other_records", []) if not r.get("differs")] if also_others else []
    return [compare(part, r) for r in (part["source"], *others)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--slug", action="append", default=[])
    ap.add_argument("--all", action="store_true", help="compare the other records that hold the same sequence too")
    ap.add_argument("--quiet", action="store_true", help="print only what is wrong")
    a = ap.parse_args()
    load_env()   # ADDGENE_TOKEN / NCBI_API_KEY from .env, so Addgene sources are checked
    parts = [p for p in read_parts() if is_sourced(p) and (not a.slug or p["slug"] in a.slug)]
    n = {OK: 0, LOOSE: 0, SKIPPED: 0, WRONG: 0}
    with ThreadPoolExecutor(3) as pool:
        for part, found in zip(parts, pool.map(lambda p: verify(p, a.all), parts)):
            for verdict, detail in found:
                n[verdict] += 1
                if verdict == WRONG or not a.quiet:
                    print(f"{verdict:13} {part['slug']}: {detail}", flush=True)
    print(f"\n{len(parts)} parts: {n[OK]} records hold the part at the place given, {n[LOOSE]} hold it with no place given, "
          f"{n[SKIPPED]} not compared, {n[WRONG]} wrong")
    return bool(n[WRONG])
