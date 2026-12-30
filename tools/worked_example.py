"""The worked example of the Contribute page: how one part of the catalog was made, step by step.

Everything shown of the part (its commands, bases, features, statement) is read from the part's own file, so
the example is always a part as the catalog holds it today. The words around it are in
``site_templates/example.html``.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SLUG, FEATURE, CLAIM = "PphlF", "-10", "inducer"
REVIEW = ("usefulness", "usefulness_rationale", "supersedes", "last_checked", "source_read")   # for whoever checks the statement


def part(slug: str = SLUG) -> dict:
    return json.loads(next((ROOT / "parts").glob(f"*/{slug}.json")).read_text(encoding="utf-8"))


def command(p: dict) -> str:
    """The command that takes the part's bases from its deposit."""
    acc, start, end = re.match(r"(\w+) .*?(\d+)\.\.(\d+), identical", p["provenance"]["sequence_source"]).groups()
    words = [f"--name {p['slug']} --part-type {p['part_type']} --type {p['features'][0]['type']}",
             f"--from {acc}:{start}..{end} --host {p['hosts'][0]}", f"--pmid {p['references'][0]['pubmed_id']}"]
    return "python tools/new_part.py " + " \\\n  ".join(words)


def ruler(p: dict) -> str:
    """The bases, and under them each sub-feature where it lies."""
    seq = p["sequence"]
    lines = [seq] + [" " * f["start"] + seq[f["start"]:f["end"]] + " " * (len(seq) - f["end"] + 2) + f["qualifiers"]["label"][0]
                     for f in p["features"][1:]]
    return "\n".join(lines)


def feature(p: dict) -> dict:
    return next(f for f in p["features"] if f["qualifiers"]["label"] == [FEATURE])


def claim(p: dict) -> dict:
    """The statement as its author sends it: not checked yet."""
    c = next(c for c in p["functional_claims"] if c["id"] == CLAIM)
    kept = {k: v for k, v in c.items() if k not in REVIEW and not (k == "ontology" and not any(v.values()))}
    return {**kept, "analysis_status": "pending", "cross_checked": False,
            "provenance": {"method": "literature", "agent": "your name, or your AI agent's"}}


def listing(x: dict) -> str:
    """JSON as short as it reads well: a list of one text stays on its line."""
    return re.sub(r'\[\s+("(?:[^"\\]|\\.)*")\s+\]', r"[\1]", json.dumps(x, indent=2, ensure_ascii=False))


def page_body(template: str) -> str:
    p = part()
    show = {"COMMAND": command(p), "RULER": ruler(p), "FEATURE": listing(feature(p)),
            "CLAIM": listing(claim(p)), "DESCRIPTION": p["description"],
            "LENGTH": str(len(p["sequence"])), "NAME": p["slug"]}
    for key, text in show.items():
        template = template.replace("{{" + key + "}}", html.escape(text, quote=False))
    return template
