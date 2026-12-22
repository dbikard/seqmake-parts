import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from new_part import parse_from, reference_from_summary, slice_record  # noqa: E402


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
