"""Browse categories (tools/part_categories.py): every part lands on a named
shelf, and none is typed as the bare sequence_feature."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from part_categories import (CATEGORIES, KEY_CATEGORY, SO_CATEGORY, SO_CHIP,  # noqa: E402
                             category_for, category_label, chip_label)
from so_terms import SO_NAMES  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))


def test_every_part_has_a_listed_category():
    missing = [p["slug"] for p in MANIFEST["parts"] if p.get("category") not in CATEGORIES]
    assert not missing, f"add their SO term to part_categories.SO_CATEGORY: {missing}"


def test_manifest_category_is_derived_from_the_so_term():
    for p in MANIFEST["parts"]:
        assert p["category"] == category_for(p["so_term"], p["feature_type"]), p["slug"]


def test_no_part_is_typed_as_a_bare_sequence_feature():
    vague = [p["slug"] for p in MANIFEST["parts"]
             if p["so_term"] in (None, "SO:0000110") or p["feature_type"] == "misc_feature"
             and p["so_term"] == "SO:0000110"]
    assert not vague


def test_mapped_terms_are_named_and_categories_exist():
    for so, cat in SO_CATEGORY.items():
        assert so in SO_NAMES, so
        assert cat in CATEGORIES, cat
    assert set(KEY_CATEGORY.values()) <= set(CATEGORIES)
    assert set(SO_CHIP) <= set(SO_CATEGORY)


def test_labels():
    assert category_label("protein_tag_domain") == "Protein tags and domains"
    assert category_label(None, "enhancer") == "Enhancer"       # never a bare "Feature"
    assert chip_label("SO:0000243", "translation") == "IRES"
    assert chip_label("SO:0000167", "promoter") == "Promoter"
    assert all("Feature" != plural and "Feature" != single
               for plural, single in CATEGORIES.values())


def test_retyped_parts_land_where_expected():
    by = {p["slug"]: p for p in MANIFEST["parts"]}
    want = {"EMCV_IRES": "translation", "HBA2_pause_site": "terminator",
            "HIV-1_psi": "viral", "WPRE": "viral", "HIV-1_RRE": "viral",
            "Tn7L": "mobile_end", "T-DNA_right_border": "mobile_end",
            "MCS_pUC18_19": "cloning", "bom": "origin", "CEN6-ARS209": "origin",
            "lambda_cos": "viral"}
    for slug, cat in want.items():
        assert by[slug]["category"] == cat, slug
