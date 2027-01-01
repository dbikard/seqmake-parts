"""Check that each part's cited record really contains the part's sequence.

``provenance.sequence_source`` is what makes a part *sourced* — the claim that
its bases were taken from a named deposit. This re-fetches every accession named
there (or in the main feature's ``db_xref``) and checks the part's sequence is
in it: as a substring on either strand for a DNA part, as a substring of the
protein for a protein part, and, for a protein part cited to a nucleotide
record, as a substring of that record's six-frame translation.

It needs the network, so it is **not** part of ``check/library.py`` / CI: run it
when sourcing a part, and when reviewing a change to sourcing. Only
``sequence_source`` and the main feature's ``db_xref`` are read: a related record
named for context (the natural protein a designed tag comes from) belongs in
``provenance.derived_from``, and a near-but-not-exact deposit in
``provenance.closest_deposit``; neither makes a part sourced.

Usage::

    plasmidpedia check sources                 # every sourced part
    plasmidpedia check sources --slug ColE1 --slug Pneo
    plasmidpedia check sources --quiet         # only the failures
"""
from __future__ import annotations

import argparse
import json
import re

from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.parts import part_files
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
    protein = data["molecule_type"] == "protein"
    accs = accessions(data)
    if not accs:
        return "skipped", "no accession in provenance.sequence_source"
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
            said = str((data.get("provenance") or {}).get("sequence_source") or "")
            if set(rec) <= set("ACGTUN") and re.search(re.escape(acc) + r"[^;]*join\(", said) \
                    and any(seq in t for t in _frames(rec + rec[:3 * len(seq)])):
                return "ok", f"{acc} encodes the {len(seq)} aa, over base 1 of the circular record"
        else:
            circ = rec + rec[:len(seq)]
            fwd, rev = seq in circ, reverse_complement(seq) in circ
            if fwd or rev:
                found = "forward" if fwd and not rev else "reverse" if rev and not fwd else None
                src = str((data.get("provenance") or {}).get("sequence_source") or "")
                said = stated_strand(src, acc)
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
    from plasmidpedia.model.genbank import is_sourced

    n = fails = warns = 0
    for jf in part_files():
        data = json.loads(jf.read_text(encoding="utf-8"))
        if a.slug and data["slug"] not in a.slug:
            continue
        if not is_sourced(data):
            continue
        n += 1
        verdict, detail = verify(data)
        fails += verdict == "FAIL"
        warns += verdict == "warn"
        if verdict != "ok" or not a.quiet:
            print(f"{verdict:8} {data['slug']}: {detail}")
    print(f"\n{n} sourced part(s) checked, {fails} failure(s), {warns} warning(s)")
    return 1 if fails else 0
