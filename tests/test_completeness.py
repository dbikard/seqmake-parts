from plasmidpedia.author.completeness import audit


def test_the_audit_runs_on_the_catalog():
    found = audit(threshold=0.6, min_peers=4, only_type=None)
    assert found
