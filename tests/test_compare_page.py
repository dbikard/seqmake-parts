"""tools/compare_page.py tells where two results of the annotation page differ."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from compare_page import differences  # noqa: E402


def test_the_same_twice_is_no_difference():
    said = {"name": "p", "parts": [{"label": "cat", "start": 1}]}
    assert differences(said, {**said}) == []


def test_every_kind_of_change_is_told_with_its_place():
    a = {"length": 10, "parts": [{"label": "cat"}, {"label": "bla"}], "notes": ["x"]}
    b = {"length": 11, "parts": [{"label": "cat"}, {"label": "tet"}], "notes": ["x", "y"], "error": "no"}
    assert differences(a, b) == ['error: null -> "no"', "length: 10 -> 11", 'notes: new "y"', 'parts[1].label: "bla" -> "tet"']
    assert differences({"n": ["x"]}, {"n": ["x", "x"]}) == ["n: 1 entries, now 2"]
