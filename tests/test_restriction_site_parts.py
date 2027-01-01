"""Parts made of restriction sites have the role SO:0001954 (restriction_enzyme_region).

The seqmake annotation engine reads this term and never reads such a part across an
indel: polylinkers built from the same sites by chance would otherwise be named as the
part (seqmake !320, issue #278). Losing the term would bring those false hits back.
"""
import re

from plasmidpedia.model.part_format import is_protein
from plasmidpedia.parts import read_parts

SITE_PART = re.compile(r"^(MCS\b|BioBrick (prefix|suffix)$)", re.I)


def test_mcs_and_biobrick_parts_carry_restriction_site_term():
    missing = [p["name"] for p in read_parts() if SITE_PART.search(p["name"]) and not is_protein(p) and p.get("role") != "SO:0001954"]
    assert not missing, f"restriction-site parts without SO:0001954: {missing}"


def test_the_guarded_parts_exist():
    names = {p["name"] for p in read_parts()}
    assert {"BioBrick prefix", "BioBrick suffix"} <= names
    assert any(n.startswith("MCS") for n in names)
