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


@pytest.mark.parametrize("text", [
    "UniProt:P0C2P0 (canonical sequence; match, identity 1.0), verified by tools/import_uniprot_features.py",
    "UniProt:P13249 (canonical sequence; normalized_to_canonical, identity 0.9)",
    "AAK73773.1 residues 22-36, independently fetched and confirmed by Python string search",
    "The -35 box (seq[18:24]=TTGCTT)",
    "Source-verified to PDB 8RMO chain F",
])
def test_the_page_names_the_record_not_our_scripts(text):
    note = {"features": [{"qualifiers": {"label": ["x"], "note": [text]}}]}
    assert c.workshop_talk({"provenance": {"sequence_source": text}}) and c.workshop_talk(note)


@pytest.mark.parametrize("text", [
    "UniProt:P0C2P0, identical over 130 aa.",
    "Engineered site; canonical sequence per Hartley, Temple & Brasch 2000.",
    "Tol1 works independently of Tol2.",
    "M21778, 10 differences over 2,239 bp (99.55% the same), no gaps",
])
def test_a_plain_source_passes(text):
    assert c.workshop_talk({"provenance": {"sequence_source": text}}) == []


def test_no_part_talks_of_our_scripts():
    parts = Path(__file__).resolve().parent.parent / "parts"
    assert [x for f in parts.glob("*/*.json") for x in c.workshop_talk(json.loads(f.read_text(encoding="utf-8")))] == []
