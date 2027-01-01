"""The worked example of the Contribute page: how one part of the catalog was made, step by step.

Everything shown of the part (its commands, bases, features, statement) is read from the part's own file, so
the example is always a part as the catalog holds it today. The words around it are in
``website/pages/example.html``.
"""
from __future__ import annotations

import html
import json
import re

from plasmidpedia.model.part_format import as_text
from plasmidpedia.parts import part_file

SLUG, FEATURE, STATEMENT = "PphlF", "-10", "inducer"
REVIEW = ("checked", "read")   # for whoever checks the statement


def part(slug: str = SLUG) -> dict:
    """The part's file, as somebody wrote it."""
    return json.loads(part_file(slug).read_text(encoding="utf-8"))


def command(p: dict) -> str:
    """The command that takes the part's bases from its deposit."""
    acc, start, end = re.match(r"(\w+) .*?(\d+)\.\.(\d+), identical", p["sequence_source"]).groups()
    words = [f"--name {p['slug']} --part-type {p['type']} --type {p['genbank_type']}",
             f"--from {acc}:{start}..{end} --host {p['hosts'][0]}", f"--pmid {p['references'][0].removeprefix('pmid:')}"]
    return "plasmidpedia new " + " \\\n  ".join(words)


def ruler(p: dict) -> str:
    """The bases, and under them each sub-feature where it lies."""
    seq = p["sequence"]
    lines = [seq] + [" " * f["start"] + seq[f["start"]:f["end"]] + " " * (len(seq) - f["end"] + 2) + f["name"] for f in p["features"]]
    return "\n".join(lines)


def feature(p: dict) -> dict:
    return next(f for f in p["features"] if f["name"] == FEATURE)


def statement(p: dict) -> dict:
    """The statement as its author sends it: not checked yet."""
    s = next(s for s in p["statements"] if s["id"] == STATEMENT)
    return {**{k: v for k, v in s.items() if k not in REVIEW}, "status": "pending", "by": "your name, or your AI agent's"}


def page_body(template: str) -> str:
    p = part()
    show = {"COMMAND": command(p), "RULER": ruler(p), "FEATURE": as_text(feature(p)).strip(),
            "STATEMENT": as_text(statement(p)).strip(), "DESCRIPTION": p["description"],
            "LENGTH": str(len(p["sequence"])), "NAME": p["slug"]}
    for key, text in show.items():
        template = template.replace("{{" + key + "}}", html.escape(text, quote=False))
    return template
