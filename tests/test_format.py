"""FORMAT.md is written from the schema, and a change of the format gets a version."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import build_format as F  # noqa: E402

FMT = json.loads((ROOT / "schema" / "format.json").read_text(encoding="utf-8"))


def test_the_page_is_up_to_date():
    assert (ROOT / "FORMAT.md").read_text(encoding="utf-8") == F.render(), "run python tools/build_format.py"


def test_a_changed_format_has_a_new_version():
    assert FMT["fingerprint"] == F.fingerprint(), 'run python tools/build_format.py --bump minor "what changed"'
    assert FMT["changes"][0]["version"] == FMT["version"]
    order = [tuple(map(int, c["version"].split("."))) for c in FMT["changes"]]
    assert order == sorted(set(order), reverse=True)


def test_rewording_is_no_change_of_format():
    a = {"properties": {"description": {"type": "string", "description": "one"}}}
    b = {"properties": {"description": {"type": "string", "description": "two"}}}
    assert F._shape(a) == F._shape(b) and "description" in F._shape(a)["properties"]
    assert F._shape(a) != F._shape({"properties": {"description": {"type": "number"}}})


def test_every_field_says_what_it_holds():
    text = F.render().split("## Types of parts")[0]
    rows = re.findall(r"^\| `(\w+)` \|.*\| (.*) \|$", text, re.M)
    assert len(rows) > 60 and not [name for name, meaning in rows if not meaning.strip()]


def test_the_catalog_names_the_version():
    for name in ("catalog.json", "index.json"):
        assert json.loads((ROOT / name).read_text(encoding="utf-8"))["format_version"] == FMT["version"]
