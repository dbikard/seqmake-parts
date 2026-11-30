"""tools/check_library.py -- each check of the library quality gate can fail."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from check_library import change_token, findings, longest_orf  # noqa: E402

PROMOTER = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGG"  # 46 bp, no long ORF
OPERATOR = "AATTGTGAGCGGATAACAATT"                             # 21 bp


def _part(slug, seq, ftype="promoter", status="candidate", synonyms=(), children=(),
          protein=False, refs=False, **links):
    q = {"label": [slug], "synonym": list(synonyms), **{k: [v] for k, v in links.items()}}
    feats = [{"type": ftype, "start": 0, "end": len(seq), "strand": 1, "qualifiers": q}]
    feats += [{"type": (c[4] if len(c) > 4 else "protein_bind"), "start": c[1], "end": c[2], "strand": 1,
               "qualifiers": {"label": [c[0]], "parent": [c[3] or slug]}}
              for c in children]
    return status, {"slug": slug, "molecule_type": "protein" if protein else "DNA",
                    "sequence": seq, "features": feats,
                    "references": [{"title": "t"}] if refs else []}


def _catalog(tmp_path, *parts, manifest=True, shared=None):
    if shared is not None:
        tmp_path.mkdir(parents=True, exist_ok=True)
        (tmp_path / "shared_synonyms.json").write_text(json.dumps({"synonyms": shared}))
    for status, d in parts:
        (tmp_path / "parts" / status).mkdir(parents=True, exist_ok=True)
        (tmp_path / "parts" / status / f"{d['slug']}.json").write_text(json.dumps(d))
    rows = [{"slug": d["slug"], "name": d["slug"], "status": st,
             "synonyms": d["features"][0]["qualifiers"]["synonym"],
             "sourced": bool(d["references"])} for st, d in parts]
    for f in ("catalog.json", "index.json"):
        (tmp_path / f).write_text(json.dumps({"parts": rows if manifest else rows[1:]}))
    return findings(tmp_path)


def _kinds(out):
    return sorted({line.split("]")[0] + "]" for line in out})


def test_clean_catalog_passes(tmp_path):
    assert _catalog(tmp_path, _part("Pa", PROMOTER), _part("Pb", OPERATOR + "GGCC")) == []


SHARED = {"tet promoter": {"parts": ["Pa", "Pb"], "why": "one word for two variants"}}


def test_a_declared_synonym_may_be_shared(tmp_path):
    assert _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["tet promoter"]),
                    _part("Pb", OPERATOR + "GGCC", synonyms=["TET promoter"]),
                    shared=SHARED) == []


def test_an_undeclared_shared_synonym_fails(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["tet promoter"]),
                   _part("Pb", OPERATOR + "GGCC", synonyms=["TET promoter"]))
    assert _kinds(out) == ["[shared-synonyms]"]
    assert "not declared" in out[0]


def test_the_declaration_lists_exactly_the_carriers(tmp_path):
    three = {"tet promoter": {"parts": ["Pa", "Pb", "Pc"], "why": "w"}}
    out = _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["tet promoter"]),
                   _part("Pb", OPERATOR + "GGCC", synonyms=["tet promoter"]),
                   _part("Pc", "ACGT" * 6), shared=three)
    assert _kinds(out) == ["[shared-synonyms]"]
    assert "carried by ['Pa', 'Pb']" in out[0]


def test_a_shared_synonym_names_parts_of_one_kind(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["tet promoter"]),
                   _part("Pb", OPERATOR + "GGCC", ftype="protein_bind", synonyms=["tet promoter"]),
                   shared=SHARED)
    assert any("different kinds" in line for line in out)


def test_a_declaration_needs_a_reason(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["tet promoter"]),
                   _part("Pb", OPERATOR + "GGCC", synonyms=["tet promoter"]),
                   shared={"tet promoter": {"parts": ["Pa", "Pb"], "why": ""}})
    assert any("say why" in line for line in out)


def test_a_name_belongs_to_one_part(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER),
                   _part("Pb", OPERATOR + "GGCC", synonyms=["PA"]))
    assert _kinds(out) == ["[names]"]


def test_a_link_cannot_use_a_shared_synonym(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER, synonyms=["ptet"]),
                   _part("Pb", OPERATOR + "GGCC", synonyms=["ptet"]),
                   _part("Pc", "ACGT" * 6, variant_of="ptet"),
                   shared={"ptet": {"parts": ["Pa", "Pb"], "why": "w"}})
    assert _kinds(out) == ["[names]"]
    assert any("link by name" in line for line in out)


def test_near_duplicate_fails_unless_linked(tmp_path):
    variant = PROMOTER[:20] + "G" + PROMOTER[21:]                 # 1 of 46 bp = 97.8%
    assert _catalog(tmp_path, _part("Pa", PROMOTER), _part("Pb", variant)) == []
    long_a, long_b = PROMOTER * 2, PROMOTER * 2
    long_b = long_b[:30] + "A" + long_b[31:]                      # 1 of 92 bp = 98.9%
    out = _catalog(tmp_path / "x", _part("Pa", long_a), _part("Pb", long_b))
    assert _kinds(out) == ["[duplicate]"]
    out = _catalog(tmp_path / "y", _part("Pa", long_a), _part("Pb", long_b, variant_of="Pa"))
    assert out == []


def test_containment_needs_a_child_or_link(tmp_path):
    outer = PROMOTER + OPERATOR
    out = _catalog(tmp_path, _part("Pa", outer), _part("lacO", OPERATOR, ftype="protein_bind"))
    assert _kinds(out) == ["[contains]"]
    # a child under another name does not declare it; one under its name does
    out = _catalog(tmp_path / "x", _part("Pa", outer, children=[("operator", 46, 67, None)]),
                   _part("lacO", OPERATOR, ftype="protein_bind"))
    assert _kinds(out) == ["[contains]"]
    out = _catalog(tmp_path / "y", _part("Pa", outer, children=[("lacO", 46, 67, None)]),
                   _part("lacO", OPERATOR, ftype="protein_bind"))
    assert out == []
    # every copy must be declared, on either strand
    rc = OPERATOR.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    out = _catalog(tmp_path / "z", _part("Pa", outer + "CC" + rc, children=[("lacO", 46, 67, None)]),
                   _part("lacO", OPERATOR, ftype="protein_bind"))
    assert _kinds(out) == ["[contains]"]


def test_near_containment_fails_unless_declared(tmp_path):
    """The ts_ori101 shape: a part almost inside a longer one, under the
    duplicate threshold and not an exact containment."""
    inner = PROMOTER * 3                                   # 138 bp
    flank = "GGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAAGG"
    mutated = inner[:40] + "A" + inner[41:60] + "T" + inner[61:]   # 2 of 138 = 98.6%
    out = _catalog(tmp_path, _part("ori", flank + mutated + flank, ftype="rep_origin"),
                   _part("core", inner, ftype="rep_origin"))
    assert _kinds(out) == ["[near]"]
    # a link, or a child carrying the part's name, declares it
    out = _catalog(tmp_path / "x", _part("ori", flank + mutated + flank, ftype="rep_origin",
                                         variant_of="core"),
                   _part("core", inner, ftype="rep_origin"))
    assert out == []
    out = _catalog(tmp_path / "y",
                   _part("ori", flank + mutated + flank, ftype="rep_origin",
                         children=[("core (modified)", len(flank), len(flank) + len(inner), None, "rep_origin")]),
                   _part("core", inner, ftype="rep_origin"))
    assert out == []
    # half of the part inside the longer one is neither a near-containment nor a duplicate
    out = _catalog(tmp_path / "z", _part("ori", flank + inner[:69] + flank, ftype="rep_origin"),
                   _part("core", inner, ftype="rep_origin"))
    assert out == []


def test_names_ignore_case_spaces_and_punctuation(tmp_path):
    out = _catalog(tmp_path, _part("Pcat", PROMOTER), _part("Pb", OPERATOR + "GGCC",
                                                            synonyms=["P-cat"]))
    assert _kinds(out) == ["[names]"]
    assert "'P-cat'" in out[0] and "'Pcat'" in out[0]
    # letters still count: a Greek suffix is a different name
    assert _catalog(tmp_path / "x", _part("lacZ", PROMOTER),
                    _part("lacZ\u03b1", OPERATOR + "GGCC")) == []


def test_orf_short_and_subfeature_fail(tmp_path):
    gene = "ATG" + "GCT" * 110 + "TAA"                           # 336 bp, one ORF
    assert longest_orf(gene) == len(gene)
    out = _catalog(tmp_path, _part("ori", gene, ftype="rep_origin"),
                   _part("site", "ACGTACGTAC", ftype="protein_bind"),
                   _part("Pa", PROMOTER, children=[("-10", 40, 50, None), ("x", 0, 5, "Pz")]))
    assert _kinds(out) == ["[orf]", "[short]", "[subfeature]"]
    assert _catalog(tmp_path / "x", _part("cds", gene, ftype="CDS")) == []


def test_manifest_and_status_fail(tmp_path):
    out = _catalog(tmp_path, _part("Pa", PROMOTER, status="validated"),
                   _part("Pb", OPERATOR + "GGCC"), manifest=False)
    assert _kinds(out) == ["[manifest]", "[status]"]


def test_predicted_boxes_must_be_what_the_criteria_give(tmp_path):
    """A predicted -35/-10 is re-derived from the sequence; a shifted or
    weak one, an unlabelled one, or an uncited experimental one fails."""
    seq = "GGATCCAAATAAAAAACTAGTTTGACAAATAACTCTATCAATGATATAATGTCAAC"   # 56 bp

    def promoter(boxes, label_suffix=" (predicted)", ev="predicted"):
        status, d = _part("Ptest", seq)
        for lab, start, kind in boxes:
            d["features"].append({"type": "regulatory", "start": start, "end": start + 6,
                                  "strand": 1, "qualifiers": {
                                      "label": [lab + label_suffix], "parent": ["Ptest"],
                                      "regulatory_class": [kind], "evidence": [ev]}})
        return status, d

    good = [("-35", 21, "minus_35_signal"), ("-10", 44, "minus_10_signal")]
    assert _catalog(tmp_path, promoter(good)) == []
    shifted = [("-35", 20, "minus_35_signal"), ("-10", 44, "minus_10_signal")]
    assert _kinds(_catalog(tmp_path / "a", promoter(shifted))) == ["[evidence]"]
    assert _kinds(_catalog(tmp_path / "b", promoter(good, label_suffix=""))) == ["[evidence]"]
    assert _kinds(_catalog(tmp_path / "c", promoter(good, ev="experimental"))) == ["[evidence]"]
    weak = "A" * 21 + "TTGTCC" + seq[27:44] + "TAGAGT" + seq[50:]          # 3/6 and 4/6
    status, d = promoter(good)
    d["sequence"] = weak
    assert _kinds(_catalog(tmp_path / "d", (status, d))) == ["[evidence]"]


def _retired(tmp_path, entries):
    (tmp_path / "retired.json").write_text(json.dumps(entries))


def test_retired_entry_with_an_active_successor_passes(tmp_path):
    _retired(tmp_path, {"Pold": {"name": "Pold", "retired": "2026-11-30",
                                 "replaced_by": "Pa", "reason": "merged into Pa"}})
    assert _catalog(tmp_path, _part("Pa", PROMOTER)) == []


def test_retired_slug_reused_by_an_active_part_fails(tmp_path):
    _retired(tmp_path, {"Pa": {"name": "Pa", "retired": "2026-11-30",
                               "replaced_by": None, "reason": "gone"}})
    assert _kinds(_catalog(tmp_path, _part("Pa", PROMOTER))) == ["[retired]"]


def test_retired_successor_must_be_active(tmp_path):
    _retired(tmp_path, {"Pold": {"name": "Pold", "retired": "2026-11-30",
                                 "replaced_by": "Pmissing", "reason": "merged"}})
    out = _catalog(tmp_path, _part("Pa", PROMOTER))
    assert _kinds(out) == ["[retired]"] and "Pmissing" in out[0]


def test_retired_entry_needs_a_reason_and_an_iso_date(tmp_path):
    _retired(tmp_path, {"Pold": {"name": "Pold", "retired": "30/11/2026",
                                 "replaced_by": None, "reason": " "}})
    out = _catalog(tmp_path, _part("Pa", PROMOTER))
    assert len(out) == 2 and _kinds(out) == ["[retired]"]


def test_a_vendor_map_is_not_a_sequence_source(tmp_path):
    status, d = _part("Pa", PROMOTER, refs=True)  # refs: the fixture manifest says sourced
    d["provenance"] = {"sequence_source": "pDONR221 (SnapGene map), positions 1-46"}
    assert _kinds(_catalog(tmp_path, (status, d))) == ["[source]"]
    d["provenance"] = {"sequence_source": "J01830 1546..1591"}
    assert _catalog(tmp_path, (status, d)) == []


def test_a_name_must_not_read_as_a_change_token():
    for bad in ("Pxyl/tet core (t24c)", "dCas9 (1-280)", "lacI (modified)", "X [V82I]",
                "rep (ts) [ts]", "gfp (64% len)", "tag +12aa"):
        assert change_token(bad), bad
    for ok in ("Ptet (pBR322)", "kanR (Tn903)", "Pxyl/tet-CATAAT core", "cat (Gram+)",
               "pSC101 ori (SmaI/BglII vector form)", "ANT(3'')(9)"):
        assert change_token(ok) is None, ok


LAMBDA_T0 = ("GACTCCTGTTGATAGATCCAGTAATGACCTCAGAACTCCATCTGGATTTGTTCAGAACGCTCGG"
             "TTGCCGCCGGGCGTTTTTTATTGGTGAGAAT")      # transcribed strand: stem-loop, then TTTTTT
HIS_ATT = "ACGCATGAGAAAGCCCCCGGAAGATCACCTTCCGGGGGCTTTTTTATTGCGC"
_RC = str.maketrans("ACGT", "TGCA")


def test_u_tract_terminator_reads_the_strand():
    from check_library import u_tract_terminator
    for seq in (LAMBDA_T0, HIS_ATT):
        assert u_tract_terminator(seq)
        assert not u_tract_terminator(seq.translate(_RC)[::-1])
    assert not u_tract_terminator(PROMOTER)


def test_a_terminator_stored_on_its_template_strand_fails(tmp_path):
    flipped = HIS_ATT.translate(_RC)[::-1]
    found = _catalog(tmp_path / "a", _part("tFlip", flipped, ftype="terminator"))
    assert any(f.startswith("[strand] tFlip") for f in found)
    found = _catalog(tmp_path / "b", _part("tOk", HIS_ATT, ftype="terminator"))
    assert not any(f.startswith("[strand]") for f in found)


O1 = "ACTCTATCATTGATAGAGT"


def _operator_part(slug="tetO1", seq=O1):
    status, d = _part(slug, seq, ftype="protein_bind")
    d["features"][0]["qualifiers"]["db_xref"] = ["SO:0000057"]
    return status, d


def _promoter_with(label, start, seq, component=True, strand=1, ftype="protein_bind"):
    status, d = _part("Pop", seq)
    d["features"].append({"type": ftype, "start": start, "end": start + 19, "strand": strand,
                          "qualifiers": {"label": [label], "parent": ["Pop"]}})
    if component:
        d["features"][0]["qualifiers"]["component"] = ["tetO1"]
    return status, d


def test_an_operator_subfeature_must_copy_its_canonical_part(tmp_path):
    good = "TTGACA" + O1 + "TATAATGG"
    assert not [f for f in _catalog(tmp_path / "a", _operator_part(), _promoter_with("tetO1", 6, good))
                if f.startswith("[child]")]
    shifted = _catalog(tmp_path / "b", _operator_part(), _promoter_with("tetO1", 5, good))
    assert any("not a copy" in f for f in shifted)
    named_child = _catalog(tmp_path / "c", _operator_part(), _promoter_with("tetO1", 6, good, component=False))
    assert not [f for f in named_child if f.startswith("[child]")]   # the named child declares it
    retyped = _catalog(tmp_path / "d", _operator_part(), _promoter_with("tetO1", 6, good, ftype="misc_feature"))
    assert any("is typed misc_feature" in f for f in retyped)


def test_an_operator_variant_is_named_with_its_changes(tmp_path):
    var = "TTGACA" + O1[:18] + "C" + "TATAATGG"
    plain = _catalog(tmp_path / "a", _operator_part(), _promoter_with("tetO1", 6, var))
    assert any("not a copy" in f for f in plain)
    named = _catalog(tmp_path / "b", _operator_part(), _promoter_with("tetO1 (t19c)", 6, var))
    assert not [f for f in named if f.startswith("[child]")]


def test_variant_links_are_followed_transitively(tmp_path):
    base = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGG"
    v1 = base[:20] + ("A" if base[20] != "A" else "C") + base[21:]
    v2 = v1[:30] + ("A" if v1[30] != "A" else "C") + v1[31:]
    s1, d1 = _part("P0", base)
    s2, d2 = _part("P1", v1, variant_of="P0")
    s3, d3 = _part("P2", v2, variant_of="P1")
    found = _catalog(tmp_path, (s1, d1), (s2, d2), (s3, d3))
    assert not [f for f in found if f.startswith("[duplicate]")]


def test_sub_region_links_are_followed_like_variants(tmp_path):
    """The ColE1 shape: the short form of a variant is a sub-region of that
    variant, which is a variant of the long canonical part."""
    flank = "GGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAAGG"
    core = PROMOTER * 3
    mut = core[:40] + ("A" if core[40] != "A" else "C") + core[41:]
    out = _catalog(tmp_path, _part("Long", core + flank, ftype="rep_origin"),
                   _part("LongV", mut + flank, ftype="rep_origin", variant_of="Long"),
                   _part("ShortV", mut, ftype="rep_origin", sub_region_of="LongV"))
    assert not [f for f in out if f.startswith(("[near]", "[duplicate]", "[contains]"))], out
