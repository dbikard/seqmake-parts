"""What `plasmidpedia check schema` asks of a part beyond the schema: positions, ontology terms, the state of a statement,
and what a part with a written page has to have."""
import json

from plasmidpedia.check.schema import (
    _claim_verification_problems, _coordinate_problems,
    _page_problems, _so_coverage_problems)


def test_out_of_range_coordinates_are_flagged():
    assert _coordinate_problems("X.json",
        {"sequence": "ACGTACGTAC", "features": [{"type": "x", "start": 0, "end": 5}]}) == []
    # start == end (empty/inverted)
    assert _coordinate_problems("X.json",
        {"sequence": "ACGT", "features": [{"type": "x", "start": 2, "end": 2}]})
    # end past the sequence
    assert _coordinate_problems("X.json",
        {"sequence": "ACGT", "features": [{"type": "x", "start": 0, "end": 99}]})
    # uniprot_features are bounded too (residue space)
    assert _coordinate_problems("X.json",
        {"sequence": "MKV", "uniprot_features": [{"type": "d", "start": 0, "end": 9}]})


def _complete():
    return {
        "slug": "X",
        "features": [{"type": "promoter", "start": 0, "end": 10, "strand": 1,
                      "qualifiers": {"label": ["X"], "db_xref": ["SO:0000167"]}}],
        "references": [{"pubmed_id": "1"}],
        "functional_claims": [{"id": "inducer", "type": "inducer", "label": "L",
                               "source": {"pmid": "1"}, "provenance": {},
                               "confidence": "low", "analysis_status": "pending",
                               "cross_checked": False}],
        "provenance": {"sequence_source": "Doe 2020 (PMID 1)"},
    }


def _said(tmp_path, page="What it is (PMID 1).", **changed):
    """The problems of a complete part with a page, after these changes."""
    f = tmp_path / "X.json"
    f.write_text(json.dumps(_complete() | changed))
    f.with_suffix(".md").write_text(page)
    return _page_problems(f, _complete() | changed)


def test_a_part_with_a_page_names_its_source_a_reference_and_a_paper(tmp_path):
    assert _said(tmp_path) == []
    assert _said(tmp_path, page="What it is.") == []                       # a statement cites the paper
    assert _said(tmp_path, functional_claims=[]) == []                     # the page does
    cites_none = {**_complete()["functional_claims"][0], "source": {}}
    assert any("cites no paper" in p for p in _said(tmp_path, page="What it is.", functional_claims=[cites_none]))
    assert any("a reference" in p for p in _said(tmp_path, references=[{}]))
    assert any("sequence_source" in p for p in _said(tmp_path, provenance={}))
    assert any("sequence_source" in p for p in _said(tmp_path, provenance={"sequence_source": "FILL IN: ..."}))
    assert any("empty" in p for p in _said(tmp_path, page=" \n"))


def test_a_part_without_a_page_may_be_bare(tmp_path):
    (tmp_path / "Y.json").write_text("{}")
    assert _page_problems(tmp_path / "Y.json", {}) == []


def test_so_coverage_gate():
    # A derivable type with no stored SO db_xref still passes -- part_json
    # injects the SO term at .gb-build time.
    d = _complete(); d["features"][0]["qualifiers"]["db_xref"] = []
    assert _so_coverage_problems("X.json", d) == []
    # An unmappable type with no explicit SO db_xref is flagged.
    d = _complete()
    d["features"][0]["type"] = "totally_made_up"
    d["features"][0]["qualifiers"]["db_xref"] = []
    assert any("no SO mapping" in p for p in _so_coverage_problems("X.json", d))
    # ...unless the author pins an explicit SO db_xref (the override path).
    d["features"][0]["qualifiers"]["db_xref"] = ["SO:0000110"]
    assert _so_coverage_problems("X.json", d) == []
    # uniprot_features are covered too: a mapped type passes, unmapped is flagged.
    d = _complete()
    d["uniprot_features"] = [{"type": "binding", "start": 0, "end": 3,
                             "label": "site"}]
    assert _so_coverage_problems("X.json", d) == []
    d["uniprot_features"] = [{"type": "made_up", "start": 0, "end": 3,
                             "label": "site"}]
    assert any("uniprot_feature" in p for p in _so_coverage_problems("X.json", d))


def test_verified_status_must_be_earned():
    # a pending claim needs nothing extra.
    assert _claim_verification_problems("X.json", _complete()) == []
    # verified with a catalog-doc quote is rejected.
    d = _complete()
    c = d["functional_claims"][0]
    c["analysis_status"] = "verified"
    c["cross_checked"] = True
    c["usefulness"] = "high"
    c["source"] = {"pmid": "1", "quote": "q", "quote_source": "catalog-doc"}
    assert any("primary source" in p for p in _claim_verification_problems("X.json", d))
    # ...but a primary-sourced, quoted, cited, useful claim is accepted as verified.
    c["source"] = {"pmid": "1", "quote": "q", "quote_source": "primary"}
    assert _claim_verification_problems("X.json", d) == []
    # cross_checked must agree with analysis_status (verified iff cross_checked).
    c["cross_checked"] = False
    assert any("cross_checked" in p for p in _claim_verification_problems("X.json", d))


def test_analysed_claim_needs_usefulness_and_sources_pending_needs_a_source():
    # an analysed (non-pending) claim must carry a usefulness score.
    d = _complete()
    c = d["functional_claims"][0]
    c["analysis_status"] = "flagged"  # cross_checked stays False -> agrees
    assert any("usefulness" in p for p in _claim_verification_problems("X.json", d))
    # sources-pending must cite a source to fetch.
    d2 = _complete()
    c2 = d2["functional_claims"][0]
    c2["analysis_status"] = "sources-pending"
    c2["usefulness"] = "high"
    c2["source"] = {}
    assert any("sources-pending" in p for p in _claim_verification_problems("X.json", d2))
