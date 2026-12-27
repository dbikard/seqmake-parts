"""The part-level 'part_type' field: vocabulary (schema/part_types.json), schema and
its agreement with the Sequence Ontology term of the main feature."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

from part_types import chip_label  # noqa: E402
from validate_parts import _part_type_problems, part_types  # noqa: E402

VOCAB = part_types()
PARTS = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((ROOT / "parts").glob("*/*.json"))]


def _record(key, part_type, **qualifiers):
    return {"part_type": part_type,
            "features": [{"type": key, "qualifiers": {"label": ["x"], **qualifiers}}]}


def test_schema_enum_matches_the_vocabulary():
    schema = json.loads((ROOT / "schema" / "part.schema.json").read_text(encoding="utf-8"))
    assert schema["properties"]["part_type"]["enum"] == list(VOCAB)


def test_every_type_is_defined_and_used():
    used = {d["part_type"] for d in PARTS}
    for tid, t in VOCAB.items():
        assert t["label"] and t["one"] and t["definition"], tid
        assert t["level"] in ("dna", "protein") and bool(t.get("so")) == (t["level"] == "dna"), tid
        assert tid in used, tid


def test_every_part_has_a_type_that_agrees_with_its_so_term():
    assert [p for d in PARTS for p in _part_type_problems(d["slug"], d, VOCAB)] == []


def test_a_wrong_type_is_refused():
    assert _part_type_problems("x", _record("promoter", "promoter"), VOCAB) == []
    assert _part_type_problems("x", _record("promoter", "terminator"), VOCAB)
    assert _part_type_problems("x", _record("promoter", "tag"), VOCAB)
    assert _part_type_problems("x", _record("CDS", "promoter"), VOCAB)
    assert _part_type_problems("x", _record("CDS", "resistance"), VOCAB) == []
    assert _part_type_problems("x", _record("CDS", "nonsense"), VOCAB)
    assert _part_type_problems("x", {"features": []}, VOCAB)


def test_what_moves_or_shares_out_a_plasmid_is_no_origin_of_replication():
    filed = {d["slug"]: d["part_type"] for d in PARTS}
    assert {filed[x] for x in ("RP4_oriT", "RSF1010_oriT", "bom")} == {"transfer"}
    assert {filed[x] for x in ("sopC", "pSC101_par", "CEN4")} == {"partition"}
    assert not {d["slug"] for d in PARTS if d["part_type"] == "origin" and d["features"][0]["type"] in ("oriT", "centromere")}
    assert chip_label("SO:0000724", "transfer") == "Origin of transfer"


def test_only_a_repeat_of_the_t_dna_is_called_its_border():
    assert chip_label("SO:0000314", "transposon") == "T-DNA border"
    assert chip_label("SO:0000314", "partition") == "Centromere or partition site"
    assert chip_label("SO:0000314", "origin") == "Origin"
