"""What `plasmidpedia check schema` asks of a part beyond the schema: places, ontology terms, the state of a statement,
and what a part with a written page has to have."""
import json

from plasmidpedia.check.schema import _page_problems, _place_problems, _role_problems, _statement_problems


def _part(**changed):
    return {"slug": "X", "name": "X", "genbank_type": "promoter", "sequence": "ACGTACGTAC", "source": {"record": "GenBank:J01830", "start": 1, "end": 10}, "references": ["pmid:1"],
            "statements": [_said()]} | changed


def _said(**changed):
    return {"id": "a", "type": "inducer", "says": "L", "paper": "pmid:1", "confidence": "low", "status": "pending"} | changed


def _feature(start, end, **said):
    return {"name": "x", "type": "misc_feature", "start": start, "end": end} | said


def test_a_feature_lies_in_the_sequence():
    assert _place_problems("X", _part(features=[_feature(0, 10)])) == []
    for start, end in ((2, 2), (5, 3), (0, 11), (-1, 4)):
        assert _place_problems("X", _part(features=[_feature(start, end)])), (start, end)
        assert _place_problems("X", _part(uniprot_features=[_feature(start, end)])), (start, end)


def _with_page(tmp_path, page="What it is (PMID 1).", **changed):
    """The problems of a part with a page, after these changes."""
    f = tmp_path / "X.json"
    f.write_text(json.dumps(_part(**changed)))
    f.with_suffix(".md").write_text(page)
    return " ".join(_page_problems(f, _part(**changed)))


def test_a_part_with_a_page_names_its_source_a_reference_and_a_paper(tmp_path):
    assert not _with_page(tmp_path)
    assert not _with_page(tmp_path, page="What it is.")                    # a statement cites the paper
    assert not _with_page(tmp_path, statements=[])                         # the page does
    assert "cites no paper" in _with_page(tmp_path, page="What it is.", statements=[_said(paper=None)])
    assert "a reference" in _with_page(tmp_path, references=[])
    assert "needs a source" in _with_page(tmp_path, source=None)
    assert "empty" in _with_page(tmp_path, page=" \n")


def test_a_part_without_a_page_may_be_bare(tmp_path):
    assert _page_problems(tmp_path / "Y.json", {}) == []


def test_every_feature_has_an_ontology_term():
    assert _role_problems("X", _part(features=[_feature(0, 3)])) == []
    assert "no Sequence Ontology term" in _role_problems("X", _part(genbank_type="made_up"))[0]
    assert _role_problems("X", _part(genbank_type="made_up", role="SO:0000110")) == []
    for kind in ("features", "uniprot_features"):
        assert _role_problems("X", _part(**{kind: [_feature(0, 3, type="made_up")]})), kind
        assert _role_problems("X", _part(**{kind: [_feature(0, 3, type="made_up", role="SO:0000110")]})) == [], kind


def test_verified_is_earned():
    wrong = lambda **k: " ".join(_statement_problems("X", _part(statements=[_said(**k)])))  # noqa: E731
    assert not wrong()
    assert not wrong(status="verified", quote="q")
    assert "quotes nothing" in wrong(status="verified")
    assert "not from the paper itself" in wrong(status="verified", quote="q", quote_source="catalog-doc")
    assert "cites no source" in wrong(status="verified", quote="q", paper=None)
    assert "cites no source" in wrong(status="sources-pending", paper=None)


def test_a_statement_has_a_known_type_and_a_replacement_that_exists():
    wrong = lambda *said: " ".join(_statement_problems("X", _part(statements=list(said))))  # noqa: E731
    assert "unknown type" in wrong(_said(type="invented"))
    assert "is not there" in wrong(_said(replaced_by="b"))
    assert not wrong(_said(replaced_by="b", status="flagged"), _said(id="b"))
