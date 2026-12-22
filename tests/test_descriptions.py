"""tools/check_descriptions.py: what a machine can see of a readable description."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import check_descriptions as c

GOOD = json.loads((Path(__file__).resolve().parent.parent / "schema" / "review_criteria.json").read_text(encoding="utf-8"))


def test_the_agreed_examples_pass_and_fail():
    rule = next(x for x in GOOD["criteria"] if x["id"] == "description-for-a-reader")
    assert all(c.problems("p15A", x) == [] for x in rule["pass_examples"])
    assert all(c.problems("p15A", x) for x in rule["fail_examples"])


@pytest.mark.parametrize("text, what", [
    ("p15A: an origin of replication for E. coli that is used in many low-copy plasmids.", "starts with the name"),
    ("Origin of replication for E. coli, identical to the sequence of V00309 over its length.", "accession"),
    ("Origin of replication for E. coli; the promoter lies at bases 12 to 40 of the element.", "range"),
    ("Origin of replication for E. coli (546 bp), used in the pACYC plasmids of the lab.", "size"),
    ("Origin of replication for E. coli that was first described by Selzer et al. in a paper.", "citation"),
    ("Origin of replication for E. coli; the retired version of it had another base there.", "database"),
    ("Origin for E. coli.", "characters"),
])
def test_each_rule(text, what):
    assert any(what in p for p in c.problems("p15A", text)), c.problems("p15A", text)


def test_ordinary_names_are_not_taken_for_accessions():
    assert c.problems("J23119", "Strong synthetic promoter for E. coli, about ten times stronger than J23105 in one set of tests.") == []
