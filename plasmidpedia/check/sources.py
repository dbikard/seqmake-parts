"""Check that each part's cited record really contains the part's sequence.

``sequence_source`` makes a part *sourced*: its bases were taken from the deposit named there. This fetches every record
named there, or in ``records``, and looks for the sequence in it: on either strand for DNA, in the protein or in the six
reading frames of the DNA for a protein. A related record named for context (the natural protein a designed tag comes from)
belongs in ``derived_from``, and one that almost matches in ``closest_deposit``; neither makes a part sourced.

It needs the network, so GitHub does not run it: use it when you source a part, or review one.

Usage::

    plasmidpedia check sources                 # every sourced part
    plasmidpedia check sources --slug ColE1 --slug Pneo
    plasmidpedia check sources --quiet         # only the failures
"""
from __future__ import annotations

import argparse
import re

from plasmidpedia.model.genbank import is_sourced
from plasmidpedia.model.part_format import is_protein
from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.parts import read_parts
from plasmidpedia.sources.records import accessions, fetch, stated_strand
from plasmidpedia.sources.web import load_env


def _frames(dna: str):
    from Bio.Seq import Seq
    for s in (dna, reverse_complement(dna)):
        for fr in range(3):
            chunk = s[fr:fr + 3 * ((len(s) - fr) // 3)]
            yield str(Seq(chunk).translate())


def verify(data: dict) -> tuple[str, str]:
    """(verdict, detail) for one part: ok / FAIL / skipped."""
    seq = data["sequence"].upper()
    protein = is_protein(data)
    accs = accessions(data)
    if not accs:
        return "skipped", "NOT COMPARED: this program cannot fetch its source (it reads GenBank, NCBI, UniProt, UniParc, Addgene and iGEM). Compare it yourself"
    tried = []
    for kind, acc in accs:
        rec = fetch(kind, acc)
        if not rec:
            tried.append(f"{acc} (not fetched)")
            continue
        if protein:
            if seq in rec:
                return "ok", f"{acc} contains the {len(seq)} aa"
            if set(rec) <= set("ACGTUN") and any(seq in t for t in _frames(rec)):
                return "ok", f"{acc} encodes the {len(seq)} aa"
            # a gene over base 1 of a circular record, which the source text gives as a join
            said = data.get("sequence_source", "")
            if set(rec) <= set("ACGTUN") and re.search(re.escape(acc) + r"[^;]*join\(", said) \
                    and any(seq in t for t in _frames(rec + rec[:3 * len(seq)])):
                return "ok", f"{acc} encodes the {len(seq)} aa, over base 1 of the circular record"
        else:
            circ = rec + rec[:len(seq)]
            fwd, rev = seq in circ, reverse_complement(seq) in circ
            if fwd or rev:
                found = "forward" if fwd and not rev else "reverse" if rev and not fwd else None
                said = stated_strand(data.get("sequence_source", ""), acc)
                where = f"{acc} contains the {len(seq)} bp" + (f" ({found} strand)" if found else "")
                if found and said and found != said:
                    return "FAIL", f"{where}, but the source text says {said} strand"
                if found == "reverse" and not said:
                    return "warn", f"{where}; the source text doesn't say so"
                return "ok", where
        tried.append(acc)
    return "FAIL", "not contained in " + ", ".join(tried)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slug", action="append", default=[])
    ap.add_argument("--quiet", action="store_true", help="print only failures")
    a = ap.parse_args()
    load_env()   # ADDGENE_TOKEN / NCBI_API_KEY from .env, so Addgene sources are checked
    n = fails = warns = skipped = 0
    for data in read_parts():
        if a.slug and data["slug"] not in a.slug:
            continue
        if not is_sourced(data):
            continue
        n += 1
        verdict, detail = verify(data)
        fails += verdict == "FAIL"
        warns += verdict == "warn"
        skipped += verdict == "skipped"
        if verdict != "ok" or not a.quiet:
            print(f"{verdict:8} {data['slug']}: {detail}")
    print(f"\n{n - skipped} part(s) compared with their source, {fails} failure(s), {warns} warning(s); {skipped} not compared")
    return 1 if fails else 0
