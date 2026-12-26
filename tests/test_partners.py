"""Parts that only work together name each other, and both pages say so."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from build_catalog import _crosslink_parts  # noqa: E402


def _part(slug, name, works_with=()):
    return {"slug": slug, "name": name, "synonyms": [], "documented": False,
            "regulated_by": [], "regulates": [], "works_with": list(works_with)}


def test_a_partner_named_on_one_side_shows_on_both():
    end, enzyme, other = _part("end_L", "left end", ["Transposase X"]), _part("tnpX", "transposase X"), _part("o", "other")
    _crosslink_parts([end, enzyme, other])
    assert end["works_with"] == [{"name": "transposase X", "slug": "tnpX"}]
    assert enzyme["works_with"] == [{"name": "left end", "slug": "end_L"}]
    assert other["works_with"] == []


def test_naming_each_other_by_slug_and_by_name_gives_one_link():
    a, b = _part("att_B", "att B", ["att_P"]), _part("att_P", "att P", ["att B"])
    _crosslink_parts([a, b])
    assert [x["slug"] for x in a["works_with"]] == ["att_P"] and [x["slug"] for x in b["works_with"]] == ["att_B"]


def test_every_partner_named_is_in_the_catalog():
    parts = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    assert [(p["slug"], w["name"]) for p in parts for w in p["works_with"] if not w["slug"]] == []
