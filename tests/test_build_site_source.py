"""tools/build_site.py: part pages show where the sequence came from, and how to report a problem."""
import sys
from pathlib import Path
from urllib.parse import parse_qs, urlparse

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from build_site import linkify_source, part_page, report_url  # noqa: E402


def test_linkify_routes_each_identifier_to_its_record():
    html = linkify_source(
        "X00594 (Miki et al. 1984), protein CAA25244.1, identical over 101 aa. "
        "UniProt:P62554; PMID 8179197; BBa_J23119; fpbase.org/protein/egfp; "
        "NC_000913.3; WP_010891056.1; PDB 3KZY; US20170137467A1")
    assert 'href="https://www.ncbi.nlm.nih.gov/nuccore/X00594"' in html
    assert 'href="https://www.ncbi.nlm.nih.gov/protein/CAA25244.1"' in html
    assert 'href="https://www.uniprot.org/uniprotkb/P62554"' in html
    assert 'href="https://pubmed.ncbi.nlm.nih.gov/8179197/"' in html
    assert 'href="https://parts.igem.org/Part:BBa_J23119"' in html
    assert 'href="https://www.fpbase.org/protein/egfp"' in html
    assert 'href="https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3"' in html
    assert 'href="https://www.ncbi.nlm.nih.gov/protein/WP_010891056.1"' in html
    assert 'href="https://www.rcsb.org/structure/3KZY"' in html
    assert 'href="https://patents.google.com/patent/US20170137467A1"' in html


def test_uniprot_prefix_wins_over_the_genbank_shape():
    # P16455 is also a valid one-letter-five-digit GenBank accession.
    assert "uniprotkb/P16455" in linkify_source("UniProt P16455 Met1")
    assert "nuccore/J01830" in linkify_source("J01830 1546..1575")


def test_linkify_escapes_the_prose():
    assert "&lt;b&gt;" in linkify_source("<b> J01830")


def test_report_url_prefills_the_part_problem_form():
    q = parse_qs(urlparse(report_url({"slug": "J23119"})).query)
    assert q["template"] == ["part-problem.yml"] and q["part"] == ["J23119"]
    assert q["title"] == ["[J23119] "]


PART = {"slug": "Px", "name": "Px", "feature_type": "promoter", "status": "candidate",
        "kind": "dna", "length": 30}


def test_sourced_part_page_shows_its_source_and_a_report_link():
    page = part_page({**PART, "sourced": True, "sequence_source": "J01830 1546..1575"},
                     None, "x.css", "a")
    assert "Traced to a deposit" in page and "nuccore/J01830" in page
    assert "template=part-problem.yml" in page and "part=Px" in page


def test_unsourced_part_page_says_so_and_shows_the_closest_deposit():
    page = part_page({**PART, "sourced": False, "closest_deposit": "E5BBQ0 differs at 1 aa"},
                     None, "x.css", "a")
    assert "Not yet traced to a deposit" in page and "Unsourced" in page
    assert "Closest deposit" in page and "E5BBQ0 differs" in page
