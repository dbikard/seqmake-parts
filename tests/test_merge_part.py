"""plasmidpedia/author/merge_part.py: a proposal never changes what a second reader confirmed, nor the sequence."""
import copy
import json

import pytest
from jsonschema import Draft202012Validator

from plasmidpedia.author.merge_part import MergeError, merge
from plasmidpedia.model.part_format import VERSION
from plasmidpedia.paths import SCHEMA

VALIDATOR = Draft202012Validator(json.loads((SCHEMA / "part.schema.json").read_text(encoding="utf-8")))


def _said(name="inducer", says="L", *, verified=False, **more):
    return {"id": name, "type": "inducer", "says": says, "paper": "pmid:1", "confidence": "medium", "by": "an agent",
            "status": "verified" if verified else "pending", **({"quote": "q"} if verified else {}), **more}


def _part(*statements, **said):
    return {"format": VERSION, "slug": "T", "name": "T", "description": "d", "type": "promoter", "genbank_type": "promoter", "molecule": "DNA",
            "sequence": "ACGTACGTAC", "statements": list(statements), **said}


def _merged(old, new, **how):
    merged, report = merge(old, new, **how)
    return merged["statements"], report["statements"], merged, report


def test_a_new_statement_is_added_and_is_pending():
    bare = {k: v for k, v in _said("strength", says="strong").items() if k != "status"}
    out, told, *_ = _merged(_part(_said()), _part(_said(), bare))
    assert told["added"] == ["strength"] and [s["id"] for s in out] == ["inducer", "strength"] and out[1]["status"] == "pending"


def test_the_status_of_a_proposal_is_kept():
    out, *_ = _merged(_part(), _part(_said(status="sources-pending")))
    assert out[0]["status"] == "sources-pending"


def test_what_nobody_confirmed_is_replaced():
    out, told, *_ = _merged(_part(_said(says="OLD")), _part(_said(says="NEW")))
    assert told["replaced"] == ["inducer"] and [s["says"] for s in out] == ["NEW"]


def test_a_verified_statement_stays_and_the_other_opinion_goes_beside_it():
    confirmed = _said(says="CONFIRMED", verified=True)
    out, told, _, report = _merged(_part(confirmed), _part(_said(says="CONTRADICTS")))
    assert out[0] == confirmed and (out[1]["id"], out[1]["says"]) == ("inducer__v2", "CONTRADICTS")
    assert told["beside"] == [{"id": "inducer__v2", "verified": "inducer"}] and "a person decides" in report["flags"][0]


def test_the_same_fact_is_not_said_twice():
    confirmed = _said(verified=True)
    out, told, *_ = _merged(_part(confirmed), _part(_said(quote="q")))
    assert out == [confirmed] and told["kept"] == ["inducer"]
    out, told, *_ = _merged(_part(_said()), _part(_said("another_name")))
    assert out == [_said()] and told["said_already"] == [{"id": "another_name", "as": "inducer"}]


def test_another_sequence_is_an_error():
    with pytest.raises(MergeError):
        merge(_part(), _part(sequence="TTTTTTTTTT"))


def test_references_are_joined():
    _, _, merged, report = _merged(_part(references=["pmid:111"]), _part(references=["pmid:111", "pmid:222"]))
    assert merged["references"] == ["pmid:111", "pmid:222"] and report["references_added"] == ["pmid:222"]


def test_another_source_of_the_sequence_is_told_not_written():
    _, _, merged, report = _merged(_part(source={"record": "GenBank:J01830"}), _part(source={"record": "GenBank:J01749"}))
    assert merged["source"]["record"] == "GenBank:J01830" and "J01749" in report["flags"][0]


def test_the_features_stay_unless_asked():
    old = _part(features=[{"name": "-10", "type": "misc_feature", "start": 0, "end": 6}])
    new = _part(features=[{"name": "-10", "type": "misc_feature", "start": 1, "end": 7}])
    *_, merged, report = _merged(old, new)
    assert merged["features"] == old["features"] and "kept" in report["features"]
    assert merge(old, new, replace_features=True)[0]["features"] == new["features"]


def test_neither_input_is_changed_and_the_result_is_a_valid_part():
    old, new = _part(_said(verified=True)), _part(_said(says="CONTRADICTS"), _said("strength", says="strong"), references=["pmid:1"])
    before = copy.deepcopy((old, new))
    merged, _ = merge(old, new)
    assert (old, new) == before
    VALIDATOR.validate(merged)
