"""The filters of the parts list read stored facts only, and say how many parts have none."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import part_filters  # noqa: E402
from part_types import PART_TYPES  # noqa: E402

PARTS = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]
HAVE = part_filters.facts(PARTS)


def test_every_filter_belongs_to_a_type_and_has_values():
    page = part_filters.for_page(PARTS)
    assert set(part_filters.FILTERS) <= set(PART_TYPES)
    for t, filters in part_filters.FILTERS.items():
        assert [f["id"] for f in page["types"][t]] == [f[0] for f in filters]


def test_known_parts_state_what_their_sources_say():
    assert HAVE["pSC101_ori"]["copies"] == ["1 to 10"]
    assert HAVE["pUC_ori"]["copies"] == ["50 to 200", "Over 200"]          # two plasmids, two measurements
    assert HAVE["loxP"]["enzyme"] == ["Cre"] and HAVE["PtetA"]["regulator"] == ["TetR"]
    assert "copies" not in HAVE.get("oriC_E_coli", {})


def test_a_range_counts_wherever_it_reaches():
    part = {"functional_claims": [{"type": "copy_number", "value": {"copies": "40 to 300"}}]}
    assert part_filters.copy_number(part, None) == ["10 to 50", "50 to 200", "Over 200"]


def test_a_temperature_sensitive_protein_is_told_at_its_origin():
    """The protein makes the plasmid so, not the DNA of the origin: the origin names the protein."""
    assert HAVE["repA101ts"]["temperature"] == ["Temperature sensitive"]
    assert "temperature" not in HAVE.get("rep_pSC101", {}) and "temperature" not in HAVE.get("repA", {})
    assert "repA101ts" in HAVE["pSC101_ori"]["ts"] and "ts" not in HAVE["pUC_ori"]
