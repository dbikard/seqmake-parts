"""The guides name what is there: every script in tools/ has its line in DEVELOPING.md."""
import json
import re
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parent.parent


def test_every_script_is_listed_once():
    text = (ROOT / "DEVELOPING.md").read_text(encoding="utf-8")
    listed = re.findall(r"^\| `(\w+\.py)` \|", text.split("## The scripts in `tools/`")[1], re.M)
    assert len(listed) == len(set(listed)), "a script is listed twice"
    assert set(listed) == {p.name for p in (ROOT / "tools").glob("*.py")}


def test_the_sample_statement_of_the_guide_is_valid():
    """CONTRIBUTING.md shows a whole statement to copy: it has to pass the check it is written for."""
    text = (ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
    claim = json.loads(re.search(r"```json\n(.*?)```", text, re.S).group(1))
    schema = json.loads((ROOT / "schema" / "part.schema.json").read_text(encoding="utf-8"))["properties"]["functional_claims"]["items"]
    assert not list(Draft202012Validator(schema).iter_errors(claim))
    fixed = json.loads((ROOT / "schema" / "claim_types.json").read_text(encoding="utf-8"))["claim_types"][claim["type"]]["value"]
    assert not list(Draft202012Validator(fixed).iter_errors(claim["value"]))
