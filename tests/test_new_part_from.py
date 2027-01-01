
import pytest

from plasmidpedia.author.new_part import build_skeleton, filed_like, parse_from, slice_record, slugify, source_text
from plasmidpedia.check.schema import _unfinished
from plasmidpedia.parts import read_part
from plasmidpedia.sources.pubmed import reference_from_summary


def test_parse_from():
    assert parse_from("J01749:2352..2447:-") == ("nuccore", "J01749", 2352, 2447, -1)
    assert parse_from("L09137.2:10..20") == ("nuccore", "L09137.2", 10, 20, 1)
    assert parse_from("UniProt:P0A9F3") == ("uniprot", "P0A9F3", None, None, 1)
    assert parse_from("NCBI:AIQ82691.1") == ("protein", "AIQ82691.1", None, None, 1)
    with pytest.raises(ValueError):
        parse_from("J01749 2352-2447")


def test_slice_record_strand_and_wrap():
    rec = "AACCGGTTAC"
    assert slice_record(rec, 3, 6, 1) == "CCGG"
    assert slice_record(rec, 1, 3, -1) == "GTT"
    assert slice_record(rec, 9, 2, 1) == "ACAA"          # wraps a circular record
    with pytest.raises(ValueError):
        slice_record(rec, 5, 11, 1)


def test_reference_from_summary_house_style():
    rec = {"title": "Maximal limits.", "source": "J Biol Chem", "pubdate": "1982 May 25",
           "volume": "257", "issue": "10", "pages": "5656-62",
           "authors": [{"name": "Marians KJ", "authtype": "Author"}, {"name": "Soeller W", "authtype": "Author"}],
           "articleids": [{"idtype": "doi", "value": "10.1016/S0021-9258(19)83828-0"}]}
    assert reference_from_summary("6279609", rec) == {
        "authors": "Marians KJ, Soeller W", "title": "Maximal limits.",
        "journal": "J Biol Chem. 1982;257(10):5656-62", "pubmed_id": "6279609",
        "comment": "doi:10.1016/S0021-9258(19)83828-0"}


def test_a_part_is_filed_like_a_similar_one():
    like = filed_like(read_part("cer"))
    d = build_skeleton("dif (E. coli)", like["type"], "GGTGCGCATAATGTATATTATGTTAAAT", part_type=like["part_type"], subtypes=like["subtypes"],
                       typing=like["typing"], so_term=like["so"], source_accession="GenBank:U00096.3")
    made, cer = d["features"][0], read_part("cer")
    assert d["slug"] == "dif_E_coli" and d["subtypes"] == cer["subtypes"] and made["type"] == cer["features"][0]["type"]
    assert made["qualifiers"]["db_xref"] == [like["so"][0], "GenBank:U00096.3"]


def test_what_is_left_to_fill_in_stops_the_check():
    said = source_text("U00096.3", 1590750, 1590777, -1, 28)
    assert "U00096.3 (" in said and "complement(1590750..1590777), identical over 28 bp." in said
    assert len(_unfinished("x", {"provenance": {"sequence_source": said}})) == 2
    assert slugify("Cas13X.1") == "Cas13X.1"
