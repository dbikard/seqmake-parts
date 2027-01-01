"""Credit a contribution: write, check and cite the files in ``contributors/``.

    plasmidpedia credit add --help    # one contribution of one person
    plasmidpedia credit check         # every file is complete
    plasmidpedia credit cite          # the contributors, as CITATION.cff lists them
"""
from __future__ import annotations

import argparse
import datetime
import json

from plasmidpedia.model.contributors import FOLDER, ROLES, cite, load, problems
from plasmidpedia.parts import part_files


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
    bad = problems(people, {f.stem for f in part_files()})
    if bad:
        raise SystemExit("\n".join(bad))
    if a.cmd == "add":
        FOLDER.mkdir(exist_ok=True)
        (FOLDER / f"{p['id']}.json").write_text(json.dumps(p, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"contributors: {len(people)} people, {sum(len(p['work']) for p in people)} contributions")
