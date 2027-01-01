"""The two worklists of `plasmidpedia gaps`."""


from plasmidpedia.author import completeness


def test_requested_pmids_reads_open_entries():
    text = "- [ ] **PMID 123 / doi:x** — t\n- [ ] **PMID 456** — u\n"
    assert completeness.requested_pmids(text) == {"123", "456"}


def test_follow_ups_flags_no_claims_and_unrequested_provisional(monkeypatch):
    parts = [
        {"slug": "a", "functional_claims": [], "references": [{"pubmed_id": "1"}],
         "features": [{"qualifiers": {"note": ["Its ends are provisional."]}}]},
        {"slug": "b", "functional_claims": [{"id": "x"}], "references": [{"pubmed_id": "2"}],
         "features": [{"qualifiers": {"note": ["Boundary unverified."]}}]},
        {"slug": "c", "functional_claims": [{"id": "y"}], "references": [],
         "features": [{"qualifiers": {"note": ["Fine."]}}]},
    ]
    monkeypatch.setattr(completeness, "read_parts", lambda: parts)
    fu = completeness.follow_ups(requested={"2"})
    assert fu["no_claims"] == ["a"]
    assert [x["part"] for x in fu["provisional_without_request"]] == ["a"]
