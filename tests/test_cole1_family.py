"""The six ColE1-type origin parts share one sub-feature template per length.

Three families (canonical ColE1, pUC ori = ColE1 + c148t, vector form = ColE1 +
t393a/a394t) at two lengths (771 bp with the DnaA box and pas; the 589 bp
minimal origin). Every part carries its length's biological sub-features with
the same coordinates, labels, types, strands, SO terms, notes and cited papers,
plus one feature marking its family's difference from ColE1.
"""
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

FAMILY = {
    # slug: (status dir, length, template slug, (variant label, start, end) or None)
    "ColE1": ("validated", 771, None, None),
    "pUC_ori": ("candidate", 771, "ColE1", ("c148t", 147, 148)),
    "ColE1_AT": ("validated", 771, "ColE1", ("t393a, a394t", 392, 394)),
    "ColE1_589": ("validated", 589, None, None),
    "pUC_ori_589": ("candidate", 589, "ColE1_589", ("c148t", 147, 148)),
    "ColE1_AT_589": ("validated", 589, "ColE1_589", ("t393a, a394t", 392, 394)),
}
VARIANT_LABELS = {"c148t", "t393a, a394t"}
LENGTH_ONLY = {"replication start", "DnaA box", "pas (L strand)"}


def load(slug):
    return json.loads((ROOT / "parts" / FAMILY[slug][0] / f"{slug}.json").read_text(encoding="utf-8"))


def subfeatures(d):
    """Normalized sub-features: cited papers by PMID, parent dropped."""
    refs = d["references"]
    out = []
    for f in d["features"]:
        q = f["qualifiers"]
        if "parent" not in q:
            continue
        cites = frozenset(refs[int(c.strip("[]")) - 1].get("pubmed_id") for c in q.get("citation", []))
        out.append((q["label"][0], f["type"], f["start"], f["end"], f["strand"],
                    tuple(q.get("db_xref", [])), tuple(q.get("regulatory_class", [])),
                    tuple(q.get("note", [])), cites))
    return sorted(out)


def biological(d):
    return [f for f in subfeatures(d) if f[0] not in VARIANT_LABELS]


def variant(d):
    return [f for f in subfeatures(d) if f[0] in VARIANT_LABELS]


@pytest.mark.parametrize("slug", FAMILY)
def test_length_and_template(slug):
    d = load(slug)
    _, length, tmpl, _ = FAMILY[slug]
    assert len(d["sequence"]) == length
    if tmpl:
        assert biological(d) == biological(load(tmpl))
    labels = {f[0] for f in biological(d)}
    assert labels & LENGTH_ONLY == (LENGTH_ONLY if length == 771 else set())


@pytest.mark.parametrize("slug", FAMILY)
def test_variant_feature_marks_every_difference_from_cole1(slug):
    d = load(slug)
    length, var = FAMILY[slug][1], FAMILY[slug][3]
    ref = load("ColE1")["sequence"].upper()[:length]
    seq = d["sequence"].upper()
    diffs = [i for i in range(length) if seq[i] != ref[i]]
    if var is None:
        assert diffs == [] and variant(d) == []
        return
    label, start, end = var
    assert diffs == list(range(start, end))
    (v,) = variant(d)
    assert (v[0], v[1], v[2], v[3], v[4]) == (label, "misc_feature", start, end, 1)


@pytest.mark.parametrize("pair", [("pUC_ori", "pUC_ori_589"), ("ColE1_AT", "ColE1_AT_589")])
def test_variant_feature_same_on_both_lengths(pair):
    a, b = (load(s) for s in pair)
    assert variant(a) == variant(b)
    assert b["sequence"] == a["sequence"][:589]


@pytest.mark.parametrize("slug", FAMILY)
def test_promoter_box_so_terms(slug):
    for f in subfeatures(load(slug)):
        if f[0].endswith("-35"):
            assert f[5] == ("SO:0000176",) and f[6] == ("minus_35_signal",)
        if f[0].endswith("-10"):
            assert f[5] == ("SO:0000175",) and f[6] == ("minus_10_signal",)


def test_variant_and_sub_region_links():
    """A 589 bp form is a sub-region of its family's 771 bp part (same bases);
    the pUC and vector-form parts are variants of their canonical counterpart."""
    def links(slug, key):
        return set(load(slug)["features"][0]["qualifiers"].get(key, []))
    assert links("ColE1", "variant_of") == set()
    assert links("pUC_ori", "variant_of") == {"ColE1"} and links("ColE1_AT", "variant_of") == {"ColE1"}
    assert links("ColE1_589", "sub_region_of") == {"ColE1"} and links("ColE1_589", "variant_of") == set()
    assert links("pUC_ori_589", "sub_region_of") == {"pUC ori"}
    assert links("pUC_ori_589", "variant_of") == {"ColE1 (589 bp form)"}
    assert links("ColE1_AT_589", "sub_region_of") == {"ColE1 (vector form)"}
    assert links("ColE1_AT_589", "variant_of") == {"ColE1 (589 bp form)"}
