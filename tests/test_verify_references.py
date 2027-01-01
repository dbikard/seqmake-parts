"""tools/verify_references.py: a reference is compared with the paper it points at."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from verify_references import differences, uncited  # noqa: E402

REAL = {"title": "Complete sequence of pSC101.", "year": "1984", "authors": ["Bernardi", "Müller"], "doi": "10.1093/nar/12.24.9415"}
REF = {"title": "Complete sequence of pSC101", "authors": "Bernardi A, Mueller B", "journal": "Nucleic Acids Res. (1984)", "comment": "doi:10.1093/nar/12.24.9415"}


def test_a_correct_reference_passes():
    assert differences(REF, REAL) == []


def test_a_wrong_title_author_year_or_doi_is_told():
    assert "title" in differences({**REF, "title": "Random mutagenesis of the Pm promoter as a strategy"}, REAL)[0]
    assert "authors" in differences({**REF, "authors": "Bernardi A, Smith B"}, REAL)[0]
    assert "year" in differences({**REF, "journal": "Nucleic Acids Res. (1991)"}, REAL)[0]
    assert differences({**REF, "comment": "doi:10.1234/wrong"}, REAL) == ["DOI 10.1234/wrong is 10.1093/nar/12.24.9415"]


def test_a_paper_that_only_a_claim_cites_is_told():
    part = {"references": [{"pubmed_id": "1"}], "functional_claims": [{"id": "a", "source": {"pmid": "1"}}, {"id": "b", "source": {"pmid": "3"}}]}
    assert uncited(part) == ["claim 'b' cites PMID 3, not among the references"]
