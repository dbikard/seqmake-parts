"""tools/source_batch.py: the pure parts of the batch sourcing report."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from source_batch import (  # noqa: E402
    classify,
    first_author_surname,
    mismatches,
    parse_coded_by,
    parse_gb_references,
    rank_references,
    source_string,
)

HEAD = """LOCUS       X1   100 bp    DNA     linear   SYN 01-JAN-2000
DEFINITION  Cloning vector pX, complete sequence.
REFERENCE   1  (bases 1 to 100)
  AUTHORS   Doe,J. and Roe,R.
  TITLE     A useful vector
  JOURNAL   Gene 1 (1), 1-2 (2000)
   PUBMED   12345
REFERENCE   2  (bases 1 to 100)
  AUTHORS   Doe,J.
  TITLE     Direct Submission
  JOURNAL   Submitted (01-JAN-2000) Somewhere
"""


def test_parse_gb_references_keeps_published_drops_submissions():
    refs = parse_gb_references(HEAD)
    assert refs == [{"pmid": "12345", "authors": "Doe,J. and Roe,R.",
                     "title": "A useful vector", "journal": "Gene 1 (1), 1-2 (2000)",
                     "ranges": [(1, 100)]}]


def test_mismatches_in_part_coordinates_with_gaps():
    assert mismatches("ACGT", "ACCT", 1) == ["3G>C"]
    assert mismatches("AC-GT", "ACAGT", 10) == ["12->A"]
    assert mismatches("ACGT", "ACGT", 1) == []
    assert mismatches("acgT", "ACGT", 1) == []        # case is not a difference


def test_classify_flags_single_and_vector_only_deposits():
    assert classify(1, ["Cloning vector pX"], []) == ("exact", ["single-deposit", "vectors-only"])
    assert classify(5, ["E. coli genome", "Cloning vector pX"], []) == ("exact", [])
    assert classify(0, [], [{"acc": "X"}]) == ("near", [])
    assert classify(0, [], []) == ("none", [])


def test_source_string_shape():
    ref = {"authors": "Doe J, Roe R", "journal": "Gene. 2000;1(1):1-2"}
    s = source_string("X1", "Cloning vector pX", "10..45", 36, "bp", 3, ref)
    assert s == ("X1 (Cloning vector pX; Doe et al. 2000) 10..45, identical over 36 bp; "
                 "the oldest of 3 exact deposits.")
    assert "oldest" not in source_string("X1", "pX", "1..2", 2, "bp", 1, None)


def test_rank_references_prefers_the_narrowest_range_covering_the_part():
    refs = [{"pmid": "1", "ranges": []},                 # (sites)
            {"pmid": "2", "ranges": [(1, 48502)]},        # the whole genome
            {"pmid": "3", "ranges": [(27724, 29525)]},    # the int-xis region
            {"pmid": "4", "ranges": [(100, 200)]}]        # elsewhere
    assert [r["pmid"] for r in rank_references(refs, 27812, 28882)] == ["3", "2", "4", "1"]
    assert [r["pmid"] for r in rank_references(refs, None, None)] == ["2", "3", "4", "1"]


def test_first_author_surname_keeps_particles():
    assert first_author_surname("van Wezenbeek PM, Hulsebos TJ") == "van Wezenbeek"
    assert first_author_surname("Pédelacq JD, Cabantous S") == "Pédelacq"


def test_parse_coded_by():
    assert parse_coded_by('/coded_by="complement(J02459.1:27812..28882)"') == ("J02459", 27812, 28882)
    assert parse_coded_by('/coded_by="U55761.1:97..816"') == ("U55761", 97, 816)
    assert parse_coded_by("no location") is None


def test_rank_references_falls_back_to_the_largest_overlap():
    # lacZ CDS 1284..4358; the lacZ paper sequenced 1287..4364 (not quite covering)
    refs = [{"pmid": "op", "ranges": [(1243, 1266)]}, {"pmid": "lacZ", "ranges": [(1287, 4364)]}]
    assert rank_references(refs, 1284, 4358)[0]["pmid"] == "lacZ"
