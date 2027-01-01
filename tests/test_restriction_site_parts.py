"""Parts made of restriction sites carry SO:0001954 (restriction_enzyme_region).

The seqmake annotation engine reads this db_xref and never reads such a part across an
indel: polylinkers built from the same sites by chance would otherwise be named as the
part (seqmake !320, issue #278). Losing the term would bring those false hits back.
"""
import json
import re
from pathlib import Path

from plasmidpedia.parts import part_files

ROOT = Path(__file__).resolve().parent.parent
SITE_PART = re.compile(r"^(MCS\b|BioBrick (prefix|suffix)$)", re.I)


def _main(path):
    d = json.loads(path.read_text(encoding="utf-8"))
    return d, d["features"][0]["qualifiers"]


def test_mcs_and_biobrick_parts_carry_restriction_site_term():
    missing = []
    for p in part_files():
        d, q = _main(p)
        if d.get("molecule_type") == "protein":
            continue
        if SITE_PART.search(q["label"][0]) and "SO:0001954" not in q.get("db_xref", []):
            missing.append(q["label"][0])
    assert not missing, f"restriction-site parts without SO:0001954: {missing}"


def test_the_guarded_parts_exist():
    labels = {_main(p)[1]["label"][0] for p in part_files()}
    assert {"BioBrick prefix", "BioBrick suffix"} <= labels
    assert any(l.startswith("MCS") for l in labels)
