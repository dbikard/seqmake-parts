#!/usr/bin/env python3
"""``papers.json``: the papers cited for the compatibility and the copy numbers of origins, each described once.

A statement cites a paper by its PubMed number. The authors, title, journal and year are PubMed's own:

    python tools/cited.py            # is every cited paper there, and no other? (no network)
    python tools/cited.py --write    # fetch the missing ones from PubMed, drop the ones no longer cited
"""
from __future__ import annotations

import argparse
import html
import json
import re
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FILE = ROOT / "papers.json"
FIELDS = {"authors": list, "title": str, "journal": str, "year": int}
SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="


def load() -> dict[str, dict]:
    return json.loads(FILE.read_text(encoding="utf-8")) if FILE.exists() else {}


def needed() -> set[str]:
    data = json.loads((ROOT / "replicons.json").read_text(encoding="utf-8"))
    out = {s.get("pmid") for x in [*data["pairs"], *data["replicons"].values()] for s in [*x.get("sources", []), x.get("group_source", {})]}
    for f in (ROOT / "parts").glob("*/*.json"):
        text = f.read_text(encoding="utf-8")
        if '"copy_number"' in text:
            out |= {(c.get("source") or {}).get("pmid") for c in json.loads(text).get("functional_claims", []) if c.get("type") == "copy_number"}
    return out - {None, ""}


def problems() -> list[str]:
    have, want = load(), needed()
    out = [f"papers.json: PMID {i} is cited but not there: run python tools/cited.py --write" for i in sorted(want - set(have))]
    out += [f"papers.json: PMID {i} is not cited any more: run python tools/cited.py --write" for i in sorted(set(have) - want)]
    return out + [f"papers.json: PMID {i}: {k} is missing or of the wrong kind" for i, p in have.items()
                  for k, kind in FIELDS.items() if not isinstance(p.get(k), kind) or not p[k]]


def fetch(ids: list[str]) -> dict[str, dict]:
    out = {}
    for n in range(0, len(ids), 100):
        with urllib.request.urlopen(SUMMARY + ",".join(ids[n:n + 100]), timeout=30) as r:
            found = json.load(r)["result"]
        for i in ids[n:n + 100]:
            a = found[i]
            out[i] = {"authors": [x["name"] for x in a["authors"]], "title": re.sub("<[^>]+>", "", html.unescape(a["title"])).strip("[]").rstrip("."),
                      "journal": a["source"], "year": int(a["pubdate"][:4])}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="fetch what is missing from PubMed")
    if ap.parse_args().write:
        have, want = load(), needed()
        new = fetch(sorted(want - set(have), key=int))
        kept = {i: (have | new)[i] for i in sorted(want, key=int)}
        FILE.write_text(json.dumps(kept, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"papers.json: {len(new)} added, {len(set(have) - want)} removed, {len(kept)} papers")
    if bad := problems():
        print("\n".join(bad))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
