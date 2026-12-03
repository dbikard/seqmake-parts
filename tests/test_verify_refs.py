"""tools/verify_refs.py -- references checked against PubMed summaries."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from verify_refs import check_part, titles_match  # noqa: E402


def test_titles_match_across_punctuation_greek_and_shortening():
    assert titles_match("The lambda Integrase Site-specific Recombination Pathway",
                        "The λ Integrase Site-specific Recombination Pathway.")
    assert titles_match("Heat treatment of thioredoxin fusions increases the purity of alpha-helical proteins",
                        "Heat treatment of thioredoxin fusions increases the purity of α-helical proteins.")
    assert not titles_match("Random mutagenesis of the Pm promoter as a powerful strategy",
                            "Quantitative measurement of varicella-zoster virus infection")


def test_wrong_paper_wrong_doi_and_uncited_claim_are_reported():
    pub = {"1": {"title": "Quantitative measurement of varicella-zoster virus infection", "doi": "10.1/a"},
           "2": {"title": "Right title here for the paper", "doi": "10.1/right"}}
    d = {"references": [{"pubmed_id": "1", "title": "Random mutagenesis of the Pm promoter"},
                        {"pubmed_id": "2", "title": "Right title here for the paper", "comment": "doi:10.1/wrong"}],
         "functional_claims": [{"id": "c", "source": {"pmid": "3"}}]}
    found = check_part(d, pub)
    kinds = [(v, "title" in m, "DOI" in m, "claim" in m) for v, m in found]
    assert ("FAIL", True, False, False) in kinds
    assert ("FAIL", False, True, False) in kinds
    assert ("warn", False, False, True) in kinds


def test_a_correct_reference_passes():
    pub = {"9": {"title": "Complete sequence of pSC101.", "doi": "10.1093/nar/12.24.9415"}}
    d = {"references": [{"pubmed_id": "9", "title": "Complete sequence of pSC101",
                         "comment": "doi:10.1093/nar/12.24.9415"}]}
    assert check_part(d, pub) == []
