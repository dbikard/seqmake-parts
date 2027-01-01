"""Merge what somebody proposes for a part into its file, without losing what was checked.

``/add-part`` (AUTHORING.md) researches a part and proposes a file; this is the only thing that writes such a proposal
into a part that exists. What a second reader confirmed is never changed (guides/STATEMENTS.md):

* a statement with a new ``id`` is added, unless the part says the same thing already (type, sentence, value and source);
* one that nobody confirmed yet is replaced by the proposed one;
* a ``verified`` one stays as it is: a proposal that differs is added beside it as ``<id>__v2``, for a person to decide;
* references are joined, and so is what is said of the sequence; another ``sequence_source`` is reported, not written;
* the features stay unless ``--replace-features`` is given;
* another sequence is an error: a merge does not change the bases.

    plasmidpedia merge-part --into parts/<slug>.json --proposed <file>            # what it would do
    plasmidpedia merge-part --into parts/<slug>.json --proposed <file> --write
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

from plasmidpedia.model.part_format import ABOUT_THE_SEQUENCE, LOCATORS
from plasmidpedia.parts import read_file, write_part


class MergeError(ValueError):
    """A merge that must not proceed silently (e.g. a sequence mismatch)."""


def _content(statement: dict) -> str:
    """What a statement says and where it comes from, without its name, its status and who wrote it."""
    return json.dumps({k: statement.get(k) for k in ("type", "says", "value", "paper", *LOCATORS)}, sort_keys=True)


def fresh_id(base: str, taken: set[str]) -> str:
    """``base``, or ``base__v2``, ``base__v3``... when it is taken."""
    if base not in taken:
        return base
    n = 2
    while f"{base}__v{n}" in taken:
        n += 1
    return f"{base}__v{n}"


def merge(existing: dict, proposed: dict, *, replace_features: bool = False) -> tuple[dict, dict]:
    """The part with the proposal merged in, and a report of what was done. Neither input is changed."""
    old, new = ((x.get("sequence") or "").upper() for x in (existing, proposed))
    if old and new and old != new:
        raise MergeError(f"the proposed sequence of {existing.get('slug')!r} is not the one of the part ({len(new)} and {len(old)} letters): "
                         "a merge does not change a sequence")
    merged, flags = copy.deepcopy(existing), []
    report: dict = {"slug": existing.get("slug"), "statements": {"added": [], "replaced": [], "kept": [], "beside": [], "said_already": []},
                    "references_added": [], "flags": flags}
    merged["statements"] = _statements(existing, proposed, report)
    merged["references"] = copy.deepcopy(existing.get("references", []))
    for r in proposed.get("references", []):
        if r not in merged["references"]:
            merged["references"].append(copy.deepcopy(r))
            report["references_added"].append(r if isinstance(r, str) else r.get("title"))
    for key in ABOUT_THE_SEQUENCE:
        if proposed.get(key) and not existing.get(key):
            merged[key] = proposed[key]
    if (theirs := proposed.get("sequence_source")) and (ours := existing.get("sequence_source")) and theirs != ours:
        flags.append(f"sequence_source differs (kept {ours!r}, proposed {theirs!r})")
    if proposed.get("features") and proposed["features"] != existing.get("features"):
        if replace_features:
            merged["features"] = copy.deepcopy(proposed["features"])
            report["features"] = "replaced"
        else:
            report["features"] = "kept (the proposed ones differ: --replace-features to take them)"
            flags.append("the proposed features differ from those of the part; kept the part's")
    return merged, report


def _statements(existing: dict, proposed: dict, report: dict) -> list[dict]:
    out = copy.deepcopy(existing.get("statements", []))
    place = {s["id"]: i for i, s in enumerate(out)}
    said = {_content(s): s["id"] for s in out}
    taken, told = set(place), report["statements"]
    for p in ({"status": "pending", **copy.deepcopy(s)} for s in proposed.get("statements", [])):
        name = p["id"]
        if name not in place:
            if same := said.get(_content(p)):
                told["said_already"].append({"id": name, "as": same})
                continue
            out.append(p)
            taken.add(name)
            told["added"].append(name)
        elif out[place[name]]["status"] != "verified":
            out[place[name]] = p
            told["replaced"].append(name)
        elif _content(p) == _content(out[place[name]]):
            told["kept"].append(name)
        else:
            p["id"] = fresh_id(name, taken)
            out.append(p)
            taken.add(p["id"])
            told["beside"].append({"id": p["id"], "verified": name})
            report["flags"].append(f"statement {p['id']!r} says something else than the verified {name!r}: a person decides")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--into", required=True,
                    help="the existing parts/<slug>.json to merge into")
    ap.add_argument("--proposed", required=True,
                    help="the proposed part, in the form of a part file")
    ap.add_argument("--replace-features", action="store_true",
                    help="apply the proposed features (default: keep existing)")
    ap.add_argument("--write", action="store_true",
                    help="write the merge back to --into (default: print to stdout)")
    args = ap.parse_args()

    into = Path(args.into)
    existing = read_file(into)
    proposed = json.loads(Path(args.proposed).read_text(encoding="utf-8"))
    try:
        merged, report = merge(existing, proposed, replace_features=args.replace_features)
    except MergeError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, indent=2))
        sys.exit(1)

    if args.write:
        write_part(merged, into)
        report["written"] = str(into)
    else:
        report["dry_run"] = True
    print(json.dumps(report, indent=2, ensure_ascii=False))
