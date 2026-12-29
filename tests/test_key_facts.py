"""The facts with one fixed form (tools/key_facts.py), the substance list and the organism numbers."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import key_facts  # noqa: E402

LIST = json.loads((ROOT / "schema" / "substances.json").read_text(encoding="utf-8"))
HOSTS = json.loads((ROOT / "schema" / "hosts.json").read_text(encoding="utf-8"))["hosts"]
PARTS = [json.loads(f.read_text(encoding="utf-8")) for f in sorted((ROOT / "parts").glob("*/*.json"))]
CLAIMS = {f"{p['slug']}/{c['id']}": c for p in PARTS for c in p.get("functional_claims") or []}


@pytest.mark.parametrize("text, numbers", [
    ("21 ± 2", (21, 21)), ("about 20", (20, 20)), ("40 to 300", (40, 300)), ("15-20", (15, 20)), ("1.2", (1.2, 1.2)),
    ("100 to 1,000", (100, 1000)), ("15 or 250", None), ("8.6 ± 1.9 (repeat experiment: 11.6 ± 3.0)", None), ("low", None)])
def test_copy_numbers_are_read_from_the_words_of_the_source(text, numbers):
    assert key_facts.copies(text) == numbers


def test_a_wrong_form_is_refused():
    part = {"functional_claims": [{"id": "a", "type": "copy_number", "value": {"copies": "20"}}]}
    assert "does not have the form" in key_facts.problems("x.json", part)[0]
    part["functional_claims"][0]["value"] = {"copies": "20", "unit": "per cell", "plasmid": "p", "host": "E. coli"}
    assert key_facts.problems("x.json", part) == []


def test_an_inducer_has_one_name():
    wrong = lambda v: key_facts.misfits({"type": "inducer", "value": v})  # noqa: E731
    assert wrong({"inducer": ["IPTG", "heat"]}) == []
    assert "is called 'cumate' here" in wrong({"inducer": "p-cumate"})[0]
    assert "not in schema/substances.json" in wrong({"inducer": "moonlight"})[0]


def test_each_name_belongs_to_one_substance():
    names = [n.casefold() for label, s in LIST["substances"].items() for n in (label, *s["names"])]
    assert len(names) == len(set(names))
    numbers = [s["chebi"] for s in LIST["substances"].values() if s["chebi"]]
    assert len(numbers) == len(set(numbers)) and all(re.fullmatch(r"CHEBI:\d+", n) for n in numbers)


def test_the_markers_in_the_list_are_markers_of_parts():
    used = {p["marker"] for p in PARTS if p.get("marker")}
    assert {m for s in LIST["substances"].values() for m in s.get("marker", [])} <= used


def test_every_organism_has_its_number():
    for name, h in HOSTS.items():
        assert bool(h["taxon"]) == (name not in ("in_vitro", "any")), name


def test_every_measured_copy_number_reaches_the_queries_or_is_ambiguous():
    unread = {c["value"]["copies"] for c in CLAIMS.values()
              if c["type"] == "copy_number" and c["value"].get("copies") and not key_facts.copies(c["value"]["copies"])}
    assert all(" or " in t or "(" in t for t in unread), unread


def test_a_comparison_of_strength_has_a_number_or_a_word():
    wrong = lambda v: key_facts.misfits({"type": "strength", "value": v})  # noqa: E731
    assert wrong({"compared_with": [{"name": "proD", "times": "0.03"}, {"name": "J23101", "is": "weaker"}]}) == []
    assert wrong({"level": "strong", "host": "Arabidopsis"}) == []
    assert wrong({"level": "strong"}) and wrong({"compared_with": [{"name": "proD"}]})
