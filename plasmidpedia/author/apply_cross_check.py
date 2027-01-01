"""Write the verdicts of a second reading into the parts.

``.claude/workflows/cross-check.js`` lets a second reader open the source of each statement and say whether it supports it
(``VERDICT_SCHEMA`` there; guides/STATEMENTS.md). Its ``action`` says what happens to the statement:

* ``keep``        it is right. With a passage copied from the paper it becomes ``verified``;
* ``fix_source``  it is right, but the paper, section or quote is another one, which is corrected;
* ``replace``     the source says something else: a new statement ``<id>__v2`` says that, and the old one stays in the
                  file, flagged and with ``replaced_by``;
* ``comment``     it is doubtful and nobody knows better: it is flagged, with the doubt as its ``comment``.

When the paper could not be read, the statement is ``sources-pending`` and the paper goes on the list of wanted papers.

    plasmidpedia apply-cross-check --verdicts <file>            # what it would do
    plasmidpedia apply-cross-check --verdicts <file> --write
"""
from __future__ import annotations

import argparse
import copy
import datetime
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

from plasmidpedia.author.merge_part import fresh_id
from plasmidpedia.model.part_format import LOCATORS
from plasmidpedia.parts import part_file, read_file, write_part
from plasmidpedia.paths import ROOT

SOURCE = ("paper", *LOCATORS)


def load_verdicts(path: Path) -> list[dict]:
    """The verdicts alone, or the whole output of the workflow."""
    data = json.loads(path.read_text(encoding="utf-8"))
    for key in ("result", "verdicts"):
        data = data[key] if isinstance(data, dict) and key in data else data
    return data if isinstance(data, list) else sys.exit(f"no verdicts in {path}")


def _correct_source(statement: dict, verdict: dict) -> str:
    """Write the source the verdict names, and the passage copied from it. Nothing of another paper stays: not its
    section or figure, and no passage quoted from it. Returns what changed, in words."""
    new = {k: v for k, v in verdict.get("change", {}).items() if k in SOURCE and v}
    if new.get("paper", statement.get("paper")) != statement.get("paper"):
        for k in SOURCE:
            statement.pop(k, None)
    statement.update(new)
    if verdict.get("quote"):
        statement["quote"] = verdict["quote"]
        statement.pop("quote_source", None)
    return ", ".join(f"{k} {v}" for k, v in new.items() if k != "quote")


def _settle_quote(statement: dict, verdict: dict) -> None:
    """A passage that the reader did not find word for word is not shown as the paper's own: the one they copied replaces
    it, or it is marked as our words."""
    if verdict.get("quote_check") == "verbatim" or not statement.get("quote"):
        return
    if verdict.get("quote"):
        statement["quote"] = verdict["quote"]
        statement.pop("quote_source", None)
    elif verdict["read"] == "full_text":
        statement["quote_source"] = "catalog-doc"


def _give_status(statement: dict, verdict: dict, wanted: list[dict]) -> bool:
    """``verified`` needs a reader who confirmed the statement in the paper itself and copied the passage. Returns whether it is."""
    if verdict.get("verified") and verdict.get("quote"):
        statement |= {"status": "verified", "quote": verdict["quote"]}
        statement.pop("quote_source", None)
    elif verdict["read"] != "full_text":
        statement["status"] = "sources-pending"
        if statement.get("paper"):
            wanted.append({"paper": statement["paper"], "for": f"{verdict['part']}/{verdict['statement']}", "read": verdict["read"]})
    elif verdict["verdict"] == "confirmed":
        statement |= {"status": "sources-pending", "comment": "Confirmed by the cited review; the primary paper has not been read."}
    else:
        statement["status"] = "flagged"
    return statement["status"] == "verified"


def apply_verdict(part: dict, verdict: dict, date: str, wanted: list[dict]) -> tuple[str, str]:
    """Apply one verdict to its part, which is changed. Returns what became of the statement (its status, ``replaced``, or
    ``not found``) and a line about it. Papers to fetch are added to ``wanted``."""
    name, change, note = verdict["statement"], verdict.get("change", {}), verdict.get("note")
    statement = next((s for s in part.get("statements", []) if s["id"] == name), None)
    if statement is None:
        return "not found", f"{name}: no such statement"
    statement |= {"type": verdict["type"], "confidence": verdict["confidence"], "checked": date, "read": verdict["read"]}
    action = verdict["action"]
    if action == "replace" and (change.get("says") or change.get("value") is not None):
        new = copy.deepcopy(statement) | {k: change[k] for k in ("says", "value") if change.get(k) is not None}
        new["id"] = fresh_id(f"{name}__v2", {s["id"] for s in part["statements"]})
        if new.get("quote_source") == "catalog-doc":            # our old wording says what was wrong
            new = {k: v for k, v in new.items() if k not in ("quote", "quote_source")}
        fixed = _correct_source(new, verdict)
        _give_status(new, verdict, wanted)
        statement |= {"status": "flagged", "replaced_by": new["id"], "comment": f"replaced by {new['id']}: {note or 'corrected'}"}
        part["statements"].append(new)
        return "replaced", f"{name}: replaced by {new['id']} ({new['status']})" + f"; {fixed}" * bool(fixed)
    fixed = _correct_source(statement, verdict) if action == "fix_source" else ""
    if action in ("comment", "replace"):                        # a replacement that says nothing is a doubt
        verdict = {**verdict, "verified": False}
    if not _give_status(statement, verdict, wanted):
        if not fixed and action != "keep":
            _settle_quote(statement, verdict)
        if note and (action != "keep" or statement["status"] == "flagged"):
            statement["comment"] = note
    return statement["status"], f"{name}: {statement['status']}" + f"; {fixed}" * bool(fixed)


def _ask_for(wanted: dict) -> None:
    kind, _, number = wanted["paper"].partition(":")
    subprocess.run([sys.executable, "-m", "plasmidpedia", "papers", "request", "--unblocks", wanted["for"], "--barrier", wanted["read"],
                    f"--{kind}", number], cwd=ROOT, check=True, capture_output=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--verdicts", required=True, type=Path, help="the output of the workflow, or the list of verdicts in it")
    ap.add_argument("--write", action="store_true", help="change the files (default: only say what would change)")
    ap.add_argument("--date", default=datetime.date.today().isoformat(), help="the day of the check (default: today)")
    ap.add_argument("--no-requests", action="store_true", help="do not put unread papers on the list of wanted papers")
    args = ap.parse_args()
    by_part: dict[str, list[dict]] = {}
    for v in load_verdicts(args.verdicts):
        by_part.setdefault(v["part"], []).append(v)
    tally, wanted = Counter(), []
    for slug, verdicts in sorted(by_part.items()):
        print(slug)
        if not (file := part_file(slug)):
            print("  no such part")
            tally["not found"] += len(verdicts)
            continue
        part = read_file(file)
        for v in verdicts:
            outcome, line = apply_verdict(part, v, args.date, wanted)
            tally[outcome] += 1
            print(f"  {line}")
        if args.write:
            write_part(part, file)
    for w in wanted:
        print(f"wanted: {w['paper']} for {w['for']}")
        if args.write and not args.no_requests:
            _ask_for(w)
    print(("written" if args.write else "nothing written (--write changes the files)") + ": " + ", ".join(f"{n} {k}" for k, n in tally.items()))
    return 0
