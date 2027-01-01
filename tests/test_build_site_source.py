"""part pages show where the sequence came from, and how to report a problem."""
import re
from urllib.parse import parse_qs, urlparse

from plasmidpedia.build.catalog import entry
from plasmidpedia.website.part_page import part_page, report_url
from plasmidpedia.website.statements import linkify_source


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


def test_report_url_names_the_part():
    q = parse_qs(urlparse(report_url({"slug": "J23119"})).query)
    assert "J23119" in q["body"][0] and "template" not in q
    assert q["title"] == ["[J23119] "]


PART = entry({"slug": "Px", "name": "Px", "description": "A promoter.", "type": "promoter", "genbank_type": "promoter",
              "molecule": "DNA", "sequence": "ACGT"}, False, {})


def test_sourced_part_page_shows_its_source_and_a_report_link():
    page = part_page({**PART, "sourced": True, "source": {"record": "GenBank:J01830", "title": "Tn10", "start": 1546, "end": 1575, "strand": -1},
                      "other_records": [{"record": "UniProt:P16455", "differs": "one residue"}], "source_note": "See X00594."},
                     None)
    said = re.sub(r"<[^>]+>", "", page)
    assert "From GenBank J01830 (Tn10), bases 1546 to 1575, reverse strand." in said and "nuccore/J01830" in page
    assert "uniprotkb/P16455" in page and "One residue" in said and "nuccore/X00594" in page
    assert "issues/new?title=%5BPx%5D" in page


def test_unsourced_part_page_says_so_and_shows_the_closest_deposit():
    page = part_page({**PART, "sourced": False, "closest_deposit": "E5BBQ0 differs at 1 aa"},
                     None)
    assert "Not yet traced to a source" in page
    assert "Closest record" in page and "E5BBQ0 differs" in page


def test_a_plasmid_keeps_its_name_at_the_start_of_a_line():
    from plasmidpedia.website.part_page import _capital
    assert [_capital(x) for x in ("pMON93914", "mTurquoise2 gene", "pea rbcS-E9 gene", "a vector")] == ["pMON93914", "mTurquoise2 gene", "Pea rbcS-E9 gene", "A vector"]
