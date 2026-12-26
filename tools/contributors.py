#!/usr/bin/env python3
"""Who contributed what, so that the site can say so.

``contributors.json`` lists the people whose work is in the catalog, each with
what they did:

    {"people": [{"id": "jdoe", "name": "Jane Doe", "orcid": "0000-0002-1825-0097", "url": "https://...",
                 "work": [{"part": "ColE1", "did": "corrected", "what": "the copy number",
                           "date": "2026-12-26", "link": "https://github.com/.../pull/1"}]}]}

``did`` is one of DID below. A person is listed only if they asked for it, under
the name they gave; ``orcid`` and ``url`` are optional. ``link`` leads to the
public suggestion or pull request, so that every credit can be checked.

  python tools/contributors.py check
  python tools/contributors.py add --id jdoe --name "Jane Doe" [--orcid ...] --part ColE1 --did corrected --what "the copy number" --link URL
  python tools/contributors.py cite       # the authors for CITATION.cff, by number of contributions
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FILE = ROOT / "contributors.json"
DID = {"added": "Added the part", "corrected": "Corrected", "completed": "Completed", "checked": "Checked", "reported": "Reported a mistake in"}


def orcid_ok(orcid: str) -> bool:
    """Whether the ORCID is well formed: its last character is a check digit (ISO 7064 11,2)."""
    if not re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]", orcid):
        return False
    total = 0
    for c in orcid.replace("-", "")[:-1]:
        total = (total + int(c)) * 2
    return "0123456789X"[(12 - total % 11) % 11] == orcid[-1]


def load(file: Path = FILE) -> list[dict]:
    return json.loads(file.read_text(encoding="utf-8"))["people"]


def problems(people: list[dict], slugs: set[str]) -> list[str]:
    out, ids = [], [p["id"] for p in people]
    out += [f"{i}: listed twice" for i in sorted({i for i in ids if ids.count(i) > 1})]
    for p in people:
        who = p["id"]
        if not re.fullmatch(r"[A-Za-z0-9-]+", who):
            out.append(f"{who}: an id has letters, digits and hyphens")
        if not p.get("name", "").strip():
            out.append(f"{who}: no name")
        if p.get("orcid") and not orcid_ok(p["orcid"]):
            out.append(f"{who}: {p['orcid']} is not an ORCID")
        if p.get("url") and not p["url"].startswith("https://"):
            out.append(f"{who}: the url must start with https://")
        if not p.get("work"):
            out.append(f"{who}: no contribution")
        for w in p.get("work", []):
            if w.get("part") not in slugs:
                out.append(f"{who}: no part {w.get('part')}")
            if w.get("did") not in DID:
                out.append(f"{who}: did is one of {', '.join(DID)}, not {w.get('did')}")
            if not str(w.get("link", "")).startswith("https://"):
                out.append(f"{who}: {w.get('part')} has no link to the public record of it")
    return out


def by_part(people: list[dict]) -> dict[str, list[tuple[dict, dict]]]:
    """slug -> (person, what they did), oldest first."""
    out: dict[str, list] = {}
    for p in people:
        for w in p["work"]:
            out.setdefault(w["part"], []).append((p, w))
    return {s: sorted(rows, key=lambda r: r[1].get("date", "")) for s, rows in out.items()}


def cite(people: list[dict]) -> str:
    rows = []
    for p in sorted(people, key=lambda p: (-len(p["work"]), p["name"])):
        given, _, family = p["name"].rpartition(" ")
        rows.append(f"  - family-names: {family}" + (f"\n    given-names: {given}" if given else "")
                    + (f"\n    orcid: https://orcid.org/{p['orcid']}" if p.get("orcid") else ""))
    return "\n".join(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check")
    sub.add_parser("cite")
    a = sub.add_parser("add")
    for x in ("id", "part", "did", "link"):
        a.add_argument(f"--{x}", required=True)
    for x in ("name", "orcid", "url", "what"):
        a.add_argument(f"--{x}", default="")
    a.add_argument("--date", default=datetime.date.today().isoformat())
    a = ap.parse_args()
    people = load()
    if a.cmd == "cite":
        return print(cite(people))
    if a.cmd == "add":
        p = next((p for p in people if p["id"] == a.id), None)
        if p is None:
            p = {"id": a.id, "name": a.name, "work": []}
            people.append(p)
        p.update({k: getattr(a, k) for k in ("name", "orcid", "url") if getattr(a, k)})
        p["work"].append({k: getattr(a, k) for k in ("part", "did", "what", "date", "link") if getattr(a, k)})
    bad = problems(people, {f.stem for f in (ROOT / "parts").glob("*/*.json")})
    if bad:
        raise SystemExit("\n".join(bad))
    if a.cmd == "add":
        FILE.write_text(json.dumps({"people": people}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"contributors: {len(people)} people, {sum(len(p['work']) for p in people)} contributions")


if __name__ == "__main__":
    main()
