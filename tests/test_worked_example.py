"""The worked example of the Contribute page must work: what it shows passes the checks a contributor runs."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from jsonschema import Draft202012Validator  # noqa: E402

from plasmidpedia.author import new_part
from plasmidpedia.check import schema as validate_parts
from plasmidpedia.model import cited_papers, part_format
from plasmidpedia.website import worked_example


def test_the_pieces_shown_make_a_valid_part():
    p = worked_example.part()
    shown, box = worked_example.statement(p), worked_example.feature(p)
    assert box in p["features"] and shown["quote"] == next(s for s in p["statements"] if s["id"] == shown["id"])["quote"]
    part = {**p, "features": [box], "statements": [shown]}
    schema = json.loads(validate_parts.PART_SCHEMA.read_text(encoding="utf-8"))
    assert not list(Draft202012Validator(schema).iter_errors(part))
    record = part_format.expand(part, lambda slug: slug, cited_papers.load())
    for check in (validate_parts._coordinate_problems, validate_parts._claim_verification_problems,
                  validate_parts._claim_type_problems, validate_parts._so_coverage_problems):
        assert not check("example.json", record)


def test_the_command_takes_the_bases_of_the_part():
    p = worked_example.part()
    words = worked_example.command(p).replace("\\\n", " ").split()
    _, acc, start, end, strand = new_part.parse_from(words[words.index("--from") + 1])
    assert acc in p["sequence_source"] and end - start + 1 == len(p["sequence"]) and strand == 1
    helped = (ROOT / "plasmidpedia" / "author" / "new_part.py").read_text(encoding="utf-8")
    assert all(f'"{w}"' in helped for w in words if w.startswith("--"))


def test_what_the_text_says_of_the_record_is_in_the_file():
    source = worked_example.part()["sequence_source"]
    text = " ".join((ROOT / "website" / "pages" / "example.html").read_text(encoding="utf-8").split())
    acc, start, end, first = re.search(r"GenBank record (\w+),.*?bases (\d+) to (\d+)\..*?base (\d+),", text).groups()
    assert acc in source and f"{start}..{end}" in source and f"{first}..{end}" in source and int(first) - int(start) == 16
    body = worked_example.page_body((ROOT / "website" / "pages" / "example.html").read_text(encoding="utf-8"))
    assert "{{" not in body
