#!/usr/bin/env python3
"""Retire a part the way AUTHORING.md says ("Retire a part; never just delete it").

In one step it:

* adds the ``retired.json`` entry (name, today's date, ``replaced_by``, reason);
* folds the retired part's name and synonyms into the replacement's synonyms
  (unless ``--no-fold``; names another active part already uses are skipped);
* deletes the part's ``.json``, ``.gb`` and ``.md``;
* records the retirement in ``changes.json``;
* lists what still points at the retired part (links in other parts' qualifiers,
  sub-feature labels, ``.md`` links, ``collections.json``) for you to repoint.

Then regenerate and gate (``python tools/check_all.py``).

Usage::

    python tools/retire_part.py PA1_O4_O3 --replaced-by PA1lacO-1 \\
        --reason "A second record of PA1lacO-1; its name is a synonym there."
    python tools/retire_part.py RBS_23400 --reason "No published or deposited source defines it."
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import changes  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LINKS = ("variant_of", "component", "sub_region_of", "cognate", "related", "regulated_by", "parent")


def _find(slug: str, root: Path) -> Path:
    hits = list(root.glob(f"parts/*/{slug}.json"))
    if not hits:
        sys.exit(f"no active part with slug {slug!r}")
    return hits[0]


def _names(d: dict) -> list[str]:
    q = d["features"][0]["qualifiers"]
    return [*(q.get("label") or [d["slug"]])[:1], *(q.get("synonym") or [])]


def dangling(slug: str, names: list[str], root: Path) -> list[str]:
    """Places that still name the retired part."""
    low = {n.lower() for n in names} | {slug.lower()}
    out = []
    for f in sorted(root.glob("parts/*/*.json")):
        d = json.loads(f.read_text(encoding="utf-8"))
        for feat in d["features"]:
            q = feat["qualifiers"]
            for k in LINKS:
                if k != "parent" and {v.lower() for v in q.get(k, [])} & low:
                    out.append(f"{f.relative_to(root)}: {k} names it")
            lab = (q.get("label") or [""])[0]
            if "parent" in q and re.sub(r"\s*\([^()]*\)\s*$", "", lab).lower() in low:
                out.append(f"{f.relative_to(root)}: sub-feature {lab!r} is named after it")
    for f in sorted(root.glob("parts/*/*.md")):
        if f"({slug}.md)" in f.read_text(encoding="utf-8"):
            out.append(f"{f.relative_to(root)}: links {slug}.md")
    col = root / "collections.json"
    if col.exists() and re.search(rf'"{re.escape(slug)}"', col.read_text(encoding="utf-8")):
        out.append("collections.json names it")
    rep = root / "replicons.json"
    if rep.exists() and re.search(rf'"{re.escape(slug)}"', rep.read_text(encoding="utf-8")):
        out.append("replicons.json names it")
    return out


def retire(slug: str, reason: str, replaced_by: str | None = None, fold: bool = True,
           root: Path = ROOT, today: str | None = None) -> list[str]:
    """Retire ``slug``; returns the dangling references left to repoint."""
    jf = _find(slug, root)
    d = json.loads(jf.read_text(encoding="utf-8"))
    names = _names(d)
    rfile = root / "retired.json"
    retired = json.loads(rfile.read_text(encoding="utf-8")) if rfile.exists() else {}
    if slug in retired:
        sys.exit(f"{slug} is already retired")
    if not reason.strip():
        sys.exit("a retirement needs a reason")
    if replaced_by:
        rf = _find(replaced_by, root)
        if replaced_by == slug:
            sys.exit("a part cannot replace itself")
        if fold:
            taken = {n.lower() for f in root.glob("parts/*/*.json") if f not in (jf, rf)
                     for n in _names(json.loads(f.read_text(encoding="utf-8")))}
            r = json.loads(rf.read_text(encoding="utf-8"))
            q = r["features"][0]["qualifiers"]
            have = {n.lower() for n in _names(r)}
            add = [n for n in names if n.lower() not in have and n.lower() not in taken]
            if add:
                q["synonym"] = [*(q.get("synonym") or []), *add]
                rf.write_text(json.dumps(r, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
                print(f"{replaced_by}: added synonyms {add}")
    day = today or dt.date.today().isoformat()
    retired[slug] = {"name": names[0], "retired": day, "replaced_by": replaced_by, "reason": reason.strip()}
    rfile.write_text(json.dumps(retired, indent=2, ensure_ascii=False) + "\n",
                     encoding="utf-8")
    for ext in (".json", ".gb", ".md"):
        p = jf.with_suffix(ext)
        if p.exists():
            p.unlink()
    if root == ROOT:
        changes.append([{"date": day, "commit": None, "change": "retired", "slug": slug,
                         "name": names[0], "replaced_by": replaced_by}])
    return dangling(slug, names, root)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("slug")
    ap.add_argument("--reason", required=True)
    ap.add_argument("--replaced-by")
    ap.add_argument("--no-fold", action="store_true", help="do not add its names to the replacement")
    a = ap.parse_args()
    left = retire(a.slug, a.reason, a.replaced_by, fold=not a.no_fold)
    print(f"retired {a.slug}")
    for line in left:
        print(f"  still points at it: {line}")
    print("next: repoint those, then python tools/check_all.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
