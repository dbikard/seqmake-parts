#!/usr/bin/env python3
"""Regenerate named_proteins.json: published fluorescent proteins that differ from a catalog
part by a few residues, so that the annotate page can call Citrine by its name instead of
"YFP with 1 residue change". Names and sequences come from FPbase (https://www.fpbase.org);
only the changes against the catalog's part are kept.

    python tools/named_proteins.py [--from fpbase.json]      # needs the network without --from
"""
import argparse
import json
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

API = "https://www.fpbase.org/api/proteins/?format=json"
MOST_CHANGES = 14
# a name that is only a mutation of another name, or no name at all, says nothing to a reader
PLAIN = re.compile(r"(?!.*[-_/ ][A-Z]?\d+[A-Z]?$)[A-Za-z0-9.\-]{4,}|GFP \(S65T\)")


def changes(ours: str, theirs: str) -> list[str] | None:
    """What turns our protein into theirs, without gaps. The first three residues do not
    count: they vary with the cloning, not with the protein."""
    best = None
    for o in range(-12, 5):         # their protein may have ends added to it, as TagRFP-T has
        a, b = max(o, 0), max(-o, 0)
        x, y = ours[a:], theirs[b:]
        if min(len(x), len(y)) < len(ours) - 4:
            continue
        diff = [f"{p}{i}{q}" for i, (p, q) in enumerate(zip(x, y), a + 1) if p != q and i > 3]
        if best is None or len(diff) < len(best):
            best = diff
    return best


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--from", dest="src")
    args = ap.parse_args()
    raw = Path(args.src).read_text() if args.src else urllib.request.urlopen(API, timeout=120).read().decode()
    known = [p for p in json.loads(raw) if len(p.get("seq") or "") >= 180 and PLAIN.fullmatch(p["name"])]
    ours, named = proteins(), part_names()
    out = {}
    for p in sorted(known, key=lambda p: p["name"].lower()):
        if p["name"].lower() in named:       # a part of its own
            continue
        near = [(len(d), slug, d) for slug, q in ours.items()
                if abs(len(q) - len(p["seq"])) < 16 and (d := changes(q, p["seq"].upper())) is not None]
        near.sort()
        if near and 0 < near[0][0] <= MOST_CHANGES:
            out[p["name"]] = {"part": near[0][1], "changes": near[0][2], "url": f"https://www.fpbase.org/protein/{p['slug']}/"}
    path = ROOT / "named_proteins.json"
    path.write_text(json.dumps({"source": "FPbase", "proteins": out}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"named_proteins.json: {len(out)} proteins")
    return 0


def part_names() -> set[str]:
    """Every name and synonym of a part, in small letters."""
    out = set()
    for f in (ROOT / "parts").glob("*/*.json"):
        q = json.loads(f.read_text(encoding="utf-8"))["features"][0]["qualifiers"]
        out |= {str(n).lower() for n in (*q.get("label", []), *q.get("synonym", []))}
    return out


def proteins() -> dict[str, str]:
    """slug -> residues of every coding part of about the size of a fluorescent protein."""
    from Bio.Seq import Seq
    out = {}
    for f in sorted((ROOT / "parts").glob("*/*.json")):
        part = json.loads(f.read_text(encoding="utf-8"))
        q = "".join(part["sequence"].split()).upper()
        if part["molecule_type"] != "protein":
            if part["features"][0]["type"] != "CDS" or len(q) % 3:
                continue
            q = str(Seq(q).translate())
        q = q.rstrip("*")
        if 180 <= len(q) <= 520 and "*" not in q:
            out[part["slug"]] = q
    return out


if __name__ == "__main__":
    sys.exit(main())
