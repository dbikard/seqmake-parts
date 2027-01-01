"""Datasheet-completeness audit — which parts lack statements their peers have.

Correctness (does a statement hold?) is the cross-check engine's job; this is the orthogonal
question of COMPLETENESS (is an important one absent?). Rather than hardcode a fuzzy
"expected slots per part class" table, it is **peer-derived**: parts are grouped by their
type, and a datasheet slot counts as *expected* for that group when most peers
carry it. A part missing an expected slot is flagged. Self-tuning from the corpus; no LLM.

Only ``datasheet_slot`` types of statements (from schema/statement_types.json) are considered — the
operational parameters a designer selects/operates by — so identity/origin chatter is ignored.
Types are canonicalised (aliases resolved) before counting.

This is a triage worklist: a flagged part is a candidate to send through ``/add-part`` (the only
engine that can SOURCE the missing statement). Use ``--json`` for tooling.

Usage:
    plasmidpedia gaps
    plasmidpedia gaps --threshold 0.5 --min-peers 3
    plasmidpedia gaps --type promoter # one type
    plasmidpedia gaps --json
"""
from __future__ import annotations

import argparse
import json
import re
from collections import Counter, defaultdict

from plasmidpedia.model.part_format import as_list, current, pubmed_number
from plasmidpedia.parts import read_parts
from plasmidpedia.paths import SCHEMA
from plasmidpedia.sources.local_store import store_dir

STATEMENT_TYPES = SCHEMA / "statement_types.json"


def _vocab() -> dict:
    return json.loads(STATEMENT_TYPES.read_text(encoding="utf-8"))


def audit(threshold: float, min_peers: int,
          only_type: str | None) -> dict:
    voc = _vocab()
    canon = set(voc["types"])
    alias = voc.get("aliases", {})
    slot = {t: voc["types"][t].get("datasheet_slot") for t in canon}
    section = {t: voc["types"][t].get("section") for t in canon}

    def canonical(t: str) -> str:
        return alias.get(t, t)

    parts = list(read_parts())

    # Completeness is judged at the datasheet-SECTION level (so a promoter with an
    # `inducer` statement isn't flagged for "missing regulation" — same need, different slot);
    # the specific missing SLOT is named only as an actionable suggestion.
    psec: dict[str, set[str]] = {}     # sections a part has >=1 datasheet statement in
    pslot: dict[str, set[str]] = {}    # the datasheet slots a part has
    by_type: dict[str, list[str]] = defaultdict(list)
    meta: dict[str, dict] = {}
    for p in parts:
        slug = p.get("slug")
        ft = p["type"]
        if only_type and ft != only_type:
            continue
        slots = {canonical(s["type"]) for s in current(p)}
        slots = {t for t in slots if slot.get(t)}
        pslot[slug] = slots
        psec[slug] = {section[t] for t in slots if section.get(t)}
        by_type[ft].append(slug)
        meta[slug] = {"type": ft, "n_statements": len(current(p))}

    groups = []
    flagged: dict[str, list[dict]] = {}
    for ft, slugs in sorted(by_type.items()):
        n = len(slugs)
        if n < min_peers:
            groups.append({"type": ft, "n_parts": n, "skipped": "too few peers",
                           "expected": [], "parts_with_gaps": []})
            continue
        sec_freq, slot_freq = Counter(), Counter()
        for s in slugs:
            sec_freq.update(psec[s])
            slot_freq.update(pslot[s])
        need = max(2, int(round(threshold * n)))
        expected = {sec: sec_freq[sec] for sec in sec_freq if sec_freq[sec] >= need}
        # within each section, rank the peer-common slots to suggest
        sec_slots: dict[str, list[str]] = defaultdict(list)
        for t, c in slot_freq.most_common():
            if section.get(t) in expected:
                sec_slots[section[t]].append(t)
        gaps_here = []
        for s in slugs:
            miss = []
            for sec in sorted(expected, key=lambda x: -expected[x]):
                if sec not in psec[s]:
                    miss.append({"section": sec, "coverage": f"{expected[sec]}/{n}",
                                 "suggest": sec_slots.get(sec, [])})
            if miss:
                flagged[s] = miss
                gaps_here.append({"part": s, "missing": miss})
        groups.append({
            "type": ft, "n_parts": n, "peer_threshold": need,
            "expected_sections": [{"section": sec, "coverage": f"{expected[sec]}/{n}",
                                   "slots": sec_slots.get(sec, [])}
                                  for sec in sorted(expected, key=lambda x: -expected[x])],
            "parts_with_gaps": gaps_here,
        })

    return {"threshold": threshold, "min_peers": min_peers,
            "n_parts_audited": len(psec), "n_flagged": len(flagged),
            "groups": groups, "flagged": flagged, "meta": meta}


# Phrases a curator writes when a detail rests on less than the primary source.
PROVISIONAL = re.compile(r"not verified|unverified|provisional|not read|was not accessible|"
                         r"not accessible|could not (?:be )?(?:read|verified|confirm)|no primary source read|"
                         r"rests on (?:the|a) (?:genbank|record)|full text (?:was )?not", re.I)
REQUESTS = store_dir("REQUESTS.md")


def requested_pmids(text: str | None = None) -> set[str]:
    """PMIDs with an open request in the list of wanted papers."""
    if text is None:
        text = REQUESTS.read_text(encoding="utf-8") if REQUESTS.exists() else ""
    return set(re.findall(r"\*\*PMID (\d+)", text))


def _part_text(part: dict) -> str:
    notes = [n for x in (part, *part.get("features", [])) for n in as_list(x.get("note"))]
    return " ".join([part["description"], part.get("sequence_source", ""), *notes])


def follow_ups(requested: set[str] | None = None) -> dict:
    """Two worklists the peer audit cannot see: parts without any statement, and
    parts whose notes say a detail is provisional while none of their cited
    papers is requested (so nobody will fetch the source that would settle it)."""
    req = requested_pmids() if requested is None else requested
    silent, provisional = [], []
    for part in read_parts():
        if not part.get("statements"):
            silent.append(part["slug"])
        m = PROVISIONAL.search(_part_text(part))
        if m:
            pmids = {n for r in part.get("references", []) if isinstance(r, str) and (n := pubmed_number(r))}
            if not pmids & req:
                provisional.append({"part": part["slug"], "phrase": m.group(0), "cited": sorted(pmids)})
    return {"no_statements": sorted(silent), "provisional_without_request": provisional}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threshold", type=float, default=0.6,
                    help="fraction of peers that must carry a slot for it to be 'expected' (default 0.6)")
    ap.add_argument("--min-peers", type=int, default=4,
                    help="min parts in a type to audit it (default 4)")
    ap.add_argument("--type", dest="only_type", help="only parts of this type")
    ap.add_argument("--json", action="store_true", help="print the full report as JSON")
    args = ap.parse_args()

    rep = audit(args.threshold, args.min_peers, args.only_type)
    if args.json:
        print(json.dumps(rep, indent=2))
        return 0

    print(f"Datasheet completeness — {rep['n_parts_audited']} part(s) audited, "
          f"{rep['n_flagged']} with gaps (by datasheet section; peer threshold "
          f"{int(args.threshold*100)}%).\n")
    for g in rep["groups"]:
        if g.get("skipped"):
            continue
        exp = ", ".join(f"{e['section']} ({e['coverage']})" for e in g["expected_sections"]) or "—"
        print(f"■ {g['type']}  ({g['n_parts']} parts) — peers cover: {exp}")
        for pg in g["parts_with_gaps"]:
            for m in pg["missing"]:
                sug = f" → try: {', '.join(m['suggest'][:3])}" if m["suggest"] else ""
                print(f"    {pg['part']:26s} no «{m['section']}» statement  ({m['coverage']} peers have one){sug}")
        if not g["parts_with_gaps"]:
            print("    (all peers complete)")
        print()
    if rep["n_flagged"]:
        print("→ send flagged parts through /add-part to source the missing statements.")
    fu = follow_ups()
    print(f"\nParts without a statement: {len(fu['no_statements'])}")
    if fu["no_statements"]:
        print("    " + ", ".join(fu["no_statements"][:60]) + (" ..." if len(fu["no_statements"]) > 60 else ""))
    print(f"\nProvisional details with no paper requested: {len(fu['provisional_without_request'])}")
    for x in fu["provisional_without_request"]:
        print(f"    {x['part']:26s} '{x['phrase']}'  cited: {', '.join(x['cited']) or 'none'}"
              "  → request the paper that settles it (plasmidpedia papers request)")
    return 0
