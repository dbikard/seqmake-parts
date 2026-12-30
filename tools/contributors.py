#!/usr/bin/env python3
"""Who contributed what, so that the site can say so.

``contributors/<id>.json`` holds one person whose work is in the catalog, with what
they did. Each has a file of their own, so two people never edit the same one:

    {"id": "jdoe", "name": "Jane Doe", "orcid": "0000-0002-1825-0097", "url": "https://...",
     "work": [{"parts": ["ColE1"], "said": "Pointed out that the copy number was measured at 42 °C.",
               "role": "idea", "agent": "Claude",
               "date": "2026-12-26", "link": "https://github.com/.../pull/1"}]}

``said`` is one plain sentence on what the person did, drafted with the change
and approved by them with it. ``role`` is their part in it, one of ROLES: they
did it themselves, they had the idea and an agent made the change, or an agent
worked on its own under their responsibility. Somebody always answers for what an
agent does, so an agent is named beside a person, never alone. ``parts`` may name
many parts for one piece of work; work on the catalog as a whole has none.
Contributors describe their own part, and we take their word for it: a merge checks
the change against its source, not whose idea it was. The site says so (TRUST).
A person is listed only if they asked for it, under the name they gave; ``orcid``
and ``url`` are optional. ``link`` leads to the public suggestion or pull request,
so that every credit can be checked.

  python tools/contributors.py check
  python tools/contributors.py add --id jdoe --name "Jane Doe" [--orcid ...] --part ColE1 \
      --said "Corrected the copy number, from the 1988 paper." --role did [--agent Claude] --link URL
  python tools/contributors.py cite       # the authors for CITATION.cff, by family name
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOLDER = ROOT / "contributors"
ROLES = {"did": "did it themselves", "idea": "had the idea or spotted the mistake; an agent made the change",
         "responsible": "answers for an agent that worked on its own"}
TRUST = "Contributors describe their own part in the work, and how much an AI agent did. We check each change against its source, but we cannot check who did what."
LONGEST = 140                              # a sentence, not a report: the link has the rest


def orcid_ok(orcid: str) -> bool:
    """Whether the ORCID is well formed: its last character is a check digit (ISO 7064 11,2)."""
    if not re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]", orcid):
        return False
    total = 0
    for c in orcid.replace("-", "")[:-1]:
        total = (total + int(c)) * 2
    return "0123456789X"[(12 - total % 11) % 11] == orcid[-1]


def load(folder: Path = FOLDER) -> list[dict]:
    people = []
    for f in sorted(folder.glob("*.json")):
        people.append(json.loads(f.read_text(encoding="utf-8")))
        if people[-1]["id"] != f.stem:
            raise SystemExit(f"{f.name}: the file is named after the id in it, {people[-1]['id']}")
    return people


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
            said, role = w.get("said", ""), w.get("role")
            out += [f"{who}: no part {s}" for s in w.get("parts", []) if s not in slugs]
            if not re.fullmatch(r"[A-Z].*[A-Za-z0-9)]\.", said) or len(said) > LONGEST or re.search(r"[.!?] [A-Z]", re.sub(r"\b[A-Z]\. ", "", said)):
                out.append(f"{who}: said is one sentence of at most {LONGEST} characters, not {said!r}")
            if role not in ROLES:
                out.append(f"{who}: role is one of {', '.join(ROLES)}, not {role}")
            elif bool(w.get("agent")) != (role != "did"):
                out.append(f"{who}: {said!r} " + ("names an agent, so its role is idea or responsible" if role == "did" else "does not name the agent"))
            if w.get("about") and w.get("parts"):
                out.append(f"{who}: {said!r} is about parts or about the website, not both")
            if not str(w.get("link", "")).startswith("https://"):
                out.append(f"{who}: {said!r} has no link to the public record of it")
    return out


def share(person: dict, work: dict) -> str:
    """What the agent did and who answers for it, always in the same words. Empty for work done by hand."""
    if work["role"] == "idea":
        return f"Change made by {work['agent']}."
    if work["role"] == "responsible":
        return f"Work done by {work['agent']}, under {person['name']}'s responsibility."
    return ""


def by_part(people: list[dict]) -> dict[str, list[tuple[dict, dict]]]:
    """slug -> (person, what they did), oldest first."""
    out: dict[str, list] = {}
    for p in people:
        for w in p["work"]:
            for slug in w.get("parts", []):
                out.setdefault(slug, []).append((p, w))
    return {s: sorted(rows, key=lambda r: r[1].get("date", "")) for s, rows in out.items()}


def alphabetical(people: list[dict]) -> list[dict]:
    """By family name. Not by number of contributions: that would reward many small ones."""
    return sorted(people, key=lambda p: (p["name"].rpartition(" ")[2].casefold(), p["name"].casefold()))


def cite(people: list[dict]) -> str:
    rows = []
    for p in alphabetical(people):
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
    for x in ("id", "said", "link"):
        a.add_argument(f"--{x}", required=True)
    a.add_argument("--part", action="append", default=[], help="repeat for several parts")
    a.add_argument("--about", default="", help="for work on the website and not on a part: what of it, such as 'search'")
    a.add_argument("--role", required=True, choices=ROLES, help="; ".join(f"{k}: they {v}" if k != "responsible" else f"{k}: the person {v}" for k, v in ROLES.items()))
    for x in ("name", "orcid", "url", "agent"):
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
        p["work"].append({k: v for k, v in (("parts", a.part), ("about", a.about), ("said", a.said), ("role", a.role), ("agent", a.agent), ("date", a.date), ("link", a.link)) if v})
    bad = problems(people, {f.stem for f in (ROOT / "parts").glob("*/*.json")})
    if bad:
        raise SystemExit("\n".join(bad))
    if a.cmd == "add":
        FOLDER.mkdir(exist_ok=True)
        (FOLDER / f"{p['id']}.json").write_text(json.dumps(p, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"contributors: {len(people)} people, {sum(len(p['work']) for p in people)} contributions")


if __name__ == "__main__":
    main()
