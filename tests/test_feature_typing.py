"""Feature typing: GenBank type + what says more of it (regulatory_class, rpt_type, mobile_element_type) -> Sequence Ontology term.

The schema accepts the vocabularies of INSDC on the types that take them, and ``role`` derives the matching term."""
import json
import re

import pytest
from jsonschema import Draft202012Validator

from plasmidpedia.author.new_part import skeleton
from plasmidpedia.model import genbank
from plasmidpedia.model.ontology import INSDC_REGULATORY_CLASSES, SO_BY_MOBILE, SO_BY_REG, SO_BY_RPT, SO_NAMES, role
from plasmidpedia.model.part_format import VERSION
from plasmidpedia.parts import read_parts
from plasmidpedia.paths import SCHEMA

PART_SCHEMA = json.loads((SCHEMA / "part.schema.json").read_text(encoding="utf-8"))
VALIDATOR = Draft202012Validator(PART_SCHEMA)
TYPING = PART_SCHEMA["properties"]["features"]["items"]["properties"]


def _part(*features):
    return {"format": VERSION, "slug": "Tx", "name": "Tx", "description": "t", "type": "promoter", "genbank_type": "misc_feature", "molecule": "DNA",
            "sequence": "ACGT" * 30, **({"features": list(features)} if features else {})}


def _sub(kind, **typing):
    return {"name": "sub", "type": kind, "start": 0, "end": 20, **typing}


def _valid(*features):
    return VALIDATOR.is_valid(_part(*features))


# --- the schema and the ontology module carry the same vocabularies --------------------

def test_schema_regulatory_classes_are_insdc_and_all_mapped():
    schema_classes = TYPING["regulatory_class"]["enum"]
    assert set(schema_classes) == set(INSDC_REGULATORY_CLASSES)
    for cls in (
        "attenuator", "CAAT_signal", "DNase_I_hypersensitive_site", "enhancer",
        "enhancer_blocking_element", "GC_signal", "imprinting_control_region",
        "insulator", "locus_control_region", "matrix_attachment_region",
        "minus_35_signal", "minus_10_signal", "polyA_signal_sequence", "promoter",
        "recoding_stimulatory_region", "replication_regulatory_region",
        "response_element", "ribosome_binding_site", "riboswitch", "silencer",
        "TATA_box", "terminator", "other",
    ):
        assert cls in schema_classes, cls
        assert role("regulatory", {"regulatory_class": cls}) == SO_BY_REG[cls]


def test_schema_rpt_types_are_all_mapped():
    assert set(TYPING["rpt_type"]["items"]["enum"]) == set(SO_BY_RPT)


def test_schema_mobile_element_types_are_all_mapped():
    pat = re.compile(TYPING["mobile_element_type"]["pattern"])
    for t in SO_BY_MOBILE:
        assert pat.match(f"{t}:X"), t


def test_every_mapped_term_has_a_name():
    for acc, name in SO_NAMES.items():
        assert acc.startswith("SO:") and len(acc) == 10 and name, acc


# --- SO accessions (checked on EBI OLS4, 2026-12-03) ------------------------

@pytest.mark.parametrize("cls,acc", [
    ("minus_35_signal", "SO:0000176"),   # was swapped with -10 before 2026-12-03
    ("minus_10_signal", "SO:0000175"),
    ("enhancer", "SO:0000165"),
    ("insulator", "SO:0000627"),
    ("polyA_signal_sequence", "SO:0000551"),
    ("response_element", "SO:0002205"),
    ("TATA_box", "SO:0000174"),
    ("ribosome_binding_site", "SO:0000139"),  # catalog choice: ribosome_entry_site
    ("other", "SO:0005836"),
])
def test_regulatory_class_so(cls, acc):
    assert role("regulatory", {"regulatory_class": cls})[0] == acc


@pytest.mark.parametrize("rpt,acc", [
    (["inverted"], "SO:0000294"),
    (["direct"], "SO:0000314"),
    (["long_terminal_repeat"], "SO:0000286"),
    (["inverted", "terminal"], "SO:0000481"),     # an ITR / TIR
    (["terminal", "inverted"], "SO:0000481"),
    (["INVERTED"], "SO:0000294"),                 # INSDC values are case-insensitive
    (["terminal"], "SO:0002201"),
    (["tandem"], "SO:0000705"),
    ([], "SO:0000657"),                           # bare repeat_region
])
def test_repeat_region_so(rpt, acc):
    assert role("repeat_region", {"rpt_type": rpt} if rpt else {})[0] == acc


@pytest.mark.parametrize("met,acc", [
    ("transposon:Tn7", "SO:0000101"),
    ("transposon", "SO:0000101"),
    ("insertion sequence:IS1", "SO:0000973"),
    ("integron", "SO:0000365"),
    ("retrotransposon", "SO:0000180"),
    ("other:phage-inducible chromosomal island", "SO:0001037"),
])
def test_mobile_element_so(met, acc):
    assert role("mobile_element", {"mobile_element_type": met})[0] == acc


def test_intron_exon_so():
    assert role("intron") == ("SO:0000188", "intron")
    assert role("exon") == ("SO:0000147", "exon")


def test_the_start_of_transcription_goes_by_its_name_and_a_written_term_wins():
    assert role("misc_feature", {"name": "+1"}) == ("SO:0000315", "TSS")
    assert role("promoter", {"role": "SO:0000165"}) == ("SO:0000165", "enhancer")


# --- the schema accepts / rejects ------------------------------------------

def test_schema_accepts_insdc_typed_features():
    assert _valid(_sub("regulatory", regulatory_class="enhancer"))
    assert _valid(_sub("regulatory", regulatory_class="insulator"))
    assert _valid(_sub("repeat_region", rpt_type=["inverted", "terminal"]))
    assert _valid(_sub("repeat_region", rpt_type=["long_terminal_repeat"]))
    assert _valid(_sub("repeat_region"))
    assert _valid(_sub("mobile_element", mobile_element_type="transposon:Tn7",
                       rpt_type=["terminal"]))
    assert _valid(_sub("mobile_element", mobile_element_type="insertion sequence:IS10"))
    assert _valid(_sub("intron"), _sub("exon"))


def test_schema_rejects_bent_typing():
    assert not _valid(_sub("regulatory"))                                  # class is mandatory
    assert not _valid(_sub("regulatory", regulatory_class="operator"))     # not INSDC
    assert not _valid(_sub("regulatory", regulatory_class="Enhancer"))
    assert not _valid(_sub("misc_feature", regulatory_class="enhancer"))   # wrong key
    assert not _valid(_sub("repeat_region", rpt_type=["ITR"]))
    assert not _valid(_sub("misc_feature", rpt_type=["inverted"]))           # wrong key
    assert not _valid(_sub("mobile_element"))                              # type mandatory
    assert not _valid(_sub("mobile_element", mobile_element_type="other"))  # needs a name
    assert not _valid(_sub("mobile_element", mobile_element_type="plasmid"))
    assert not _valid(_sub("repeat_region", mobile_element_type="transposon"))
    assert not _valid(_sub("LTR"))                                         # INSDC-deprecated key


# --- the GenBank file, a new part and the catalog ---------------------------

def test_the_genbank_file_has_the_derived_term():
    gb = genbank.text(_part(_sub("repeat_region", rpt_type=["inverted", "terminal"]), _sub("regulatory", regulatory_class="insulator"),
                            _sub("mobile_element", mobile_element_type="insertion sequence:IS1")))
    for said in ("SO:0000481", "SO:0000627", "SO:0000973"):
        assert f'/db_xref="{said}"' in gb
    assert "/rpt_type=inverted" in gb and "/rpt_type=terminal" in gb  # unquoted, as INSDC writes it


@pytest.mark.parametrize("filed,term", [
    ({"type": "viral_element", "genbank_type": "repeat_region", "rpt_type": ["inverted", "terminal"]}, "SO:0000481"),
    ({"type": "enhancer_insulator", "genbank_type": "regulatory", "regulatory_class": "enhancer"}, "SO:0000165"),
])
def test_a_new_part_can_be_typed(filed, term):
    part = skeleton("A new one", "ACGT" * 10, source={"record": "GenBank:J01749"}, **filed)
    assert VALIDATOR.is_valid(part) and role(part["genbank_type"], part)[0] == term


def test_a_written_term_agrees_with_the_regulatory_class():
    wrong = [(p["slug"], f["name"], f["role"]) for p in read_parts() for kind, f in ((p["genbank_type"], p), *((f["type"], f) for f in p.get("features", [])))
             if kind == "regulatory" and f.get("role") and f["regulatory_class"] != "other" and f["role"] != SO_BY_REG[f["regulatory_class"]][0]]
    assert not wrong
