"""The filters of the parts list read stored facts only, and say how many parts have none."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.model.part_types import PART_TYPES
from plasmidpedia.paths import BUILT
from plasmidpedia.website import filters as part_filters

PARTS = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]
HAVE = part_filters.facts(PARTS)


def test_every_filter_belongs_to_a_type_and_has_values():
    page = part_filters.for_page(PARTS)
    assert set(part_filters.FILTERS) <= set(PART_TYPES)
    for t, filters in part_filters.FILTERS.items():
        assert [f["id"] for f in page["types"][t]] == [f[0] for f in filters]


def test_known_parts_state_what_their_sources_say():
    assert HAVE["pSC101_ori"]["copies"] == ["1 to 10"]
    assert HAVE["pUC_ori"]["copies"] == ["50 to 200", "Over 200"]          # two plasmids, two measurements
    assert HAVE["loxP"]["enzyme"] == ["Cre"] and HAVE["PtetA"]["regulator"] == ["tetR"]
    assert "copies" not in HAVE.get("oriC_E_coli", {})


def test_a_range_counts_wherever_it_reaches():
    part = {"statements": [{"type": "copy_number", "value": {"copies": "40 to 300"}}]}
    assert part_filters.copy_number(part, None) == ["10 to 50", "50 to 200", "Over 200"]


def test_a_temperature_sensitive_protein_is_told_at_its_origin():
    """The protein makes the plasmid so, not the DNA of the origin: the origin names the protein."""
    assert HAVE["repA101ts"]["temperature"] == ["Temperature sensitive"]
    assert "temperature" not in HAVE.get("rep_pSC101", {}) and "temperature" not in HAVE.get("repA", {})
    assert "repA101ts" in HAVE["pSC101_ori"]["ts"] and "ts" not in HAVE["pUC_ori"]


def test_the_kind_of_a_tag_a_linker_or_a_site():
    assert HAVE["MBP"]["for"] == ["Purification", "Solubility"] and HAVE["HaloTag"]["for"] == ["Labeling with a dye or biotin"]
    assert HAVE["P2A"]["kind"] == ["2A peptide"] and HAVE["Gateway_attB1"]["kind"] == ["Gateway site"]
    assert HAVE["loxP"]["kind"] == ["Site for Cre, FLP and similar"] and HAVE["amyE_front_homology_arm"]["kind"] == ["Homology arm"]


def test_a_kind_belongs_to_the_type_of_the_part():
    from plasmidpedia.check import schema as validate_parts
    assert not validate_parts._type_problems("x", {"type": "tag", "genbank_type": "CDS", "subtypes": ["purification"]})
    assert validate_parts._type_problems("x", {"type": "tag", "genbank_type": "CDS", "subtypes": ["gateway"]})
    assert validate_parts._type_problems("x", {"type": "promoter", "genbank_type": "promoter", "subtypes": ["linker"]})
    known = [s["id"] for t in PART_TYPES.values() for s in t.get("subtypes", ())]
    schema = json.loads((ROOT / "schema" / "part.schema.json").read_text(encoding="utf-8"))
    assert sorted(schema["properties"]["subtypes"]["items"]["enum"]) == sorted(known)


def test_the_address_of_an_old_collection_leads_to_a_filter_that_exists():
    from plasmidpedia.website import browse, part_page
    shown = part_filters.for_page(PARTS)["types"]
    for t, filter_id, kind in browse.NOW_A_FILTER.values():
        label = next(s["label"] for s in PART_TYPES[t]["subtypes"] if s["id"] == kind)
        assert label in next(f["values"] for f in shown[t] if f["id"] == filter_id)
    assert not set(browse.NOW_A_FILTER) & set(part_page.COLLECTIONS)
