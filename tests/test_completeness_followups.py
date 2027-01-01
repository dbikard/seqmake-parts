"""The two worklists of `plasmidpedia gaps`."""


from plasmidpedia.author import completeness


def test_requested_pmids_reads_open_entries():
    text = "- [ ] **PMID 123 / doi:x** — t\n- [ ] **PMID 456** — u\n"
    assert completeness.requested_pmids(text) == {"123", "456"}


def test_follow_ups_flags_no_statements_and_unrequested_provisional(monkeypatch):
    parts = [
        {"slug": "a", "description": "", "references": ["pmid:1"], "note": "Its ends are provisional."},
        {"slug": "b", "description": "", "statements": [{"id": "x"}], "references": ["pmid:2"], "features": [{"note": "Boundary unverified."}]},
        {"slug": "c", "description": "", "statements": [{"id": "y"}], "note": "Fine."},
    ]
    monkeypatch.setattr(completeness, "read_parts", lambda: parts)
    fu = completeness.follow_ups(requested={"2"})
    assert fu["no_statements"] == ["a"]
    assert [x["part"] for x in fu["provisional_without_request"]] == ["a"]
