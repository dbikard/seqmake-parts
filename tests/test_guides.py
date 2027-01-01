"""What a guide shows to copy is valid."""
import json
import re
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parent.parent


def test_the_sample_statement_of_the_guide_is_valid():
    """CONTRIBUTING.md shows a whole statement to copy: it has to pass the check it is written for."""
    text = (ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
    claim = json.loads(re.search(r"```json\n(.*?)```", text, re.S).group(1))
    schema = json.loads((ROOT / "schema" / "part.schema.json").read_text(encoding="utf-8"))["properties"]["functional_claims"]["items"]
    assert not list(Draft202012Validator(schema).iter_errors(claim))
    fixed = json.loads((ROOT / "schema" / "claim_types.json").read_text(encoding="utf-8"))["claim_types"][claim["type"]]["value"]
    assert not list(Draft202012Validator(fixed).iter_errors(claim["value"]))
