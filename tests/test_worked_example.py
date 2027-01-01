"""The worked example of the Contribute page must work: what it shows passes the checks a contributor runs."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from jsonschema import Draft202012Validator  # noqa: E402

from plasmidpedia.author import new_part
from plasmidpedia.check import schema as validate_parts
from plasmidpedia.website import worked_example


def test_the_pieces_shown_make_a_valid_part():
    p = worked_example.part()
    shown, box = worked_example.statement(p), worked_example.feature(p)
    assert box in p["features"] and shown["quote"] == next(s for s in p["statements"] if s["id"] == shown["id"])["quote"]
    part = {**p, "features": [box], "statements": [shown]}
    schema = json.loads(validate_parts.PART_SCHEMA.read_text(encoding="utf-8"))
    assert not list(Draft202012Validator(schema).iter_errors(part))
    for check in (validate_parts._place_problems, validate_parts._statement_problems, validate_parts._type_problems, validate_parts._role_problems):
        assert not check("example.json", part)


def test_the_command_takes_the_bases_of_the_part():
    p = worked_example.part()
    words = worked_example.command(p).replace("\\\n", " ").split()
    r = new_part.parse_from(words[words.index("--from") + 1])
    acc, start, end = r["record"].removeprefix("GenBank:"), r["start"], r["end"]
    assert p["source"]["record"] == f"GenBank:{acc}" and end - start + 1 == len(p["sequence"]) and "strand" not in r
    helped = (ROOT / "plasmidpedia" / "author" / "new_part.py").read_text(encoding="utf-8")
    assert all(f'"{w}"' in helped for w in words if w.startswith("--"))


def test_what_the_text_says_of_the_record_is_in_the_file():
    p = worked_example.part()
    source, note = p["source"], p["source_note"]
    text = " ".join((ROOT / "website" / "pages" / "example.html").read_text(encoding="utf-8").split())
    acc, start, end, first = re.search(r"GenBank record (\w+),.*?bases (\d+) to (\d+)\..*?base (\d+),", text).groups()
    assert acc in source["record"] and (int(first), int(end)) == (source["start"], source["end"]) and f"{start}..{end}" in note and int(first) - int(start) == 16
    body = worked_example.page_body((ROOT / "website" / "pages" / "example.html").read_text(encoding="utf-8"))
    assert "{{" not in body
