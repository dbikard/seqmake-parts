"""plasmidpedia/author/new_part.py: the file a new part starts from."""
import json

import pytest
from jsonschema import Draft202012Validator

from plasmidpedia.author.new_part import filed_like, main, parse_from, skeleton, slice_record, slugify, source_text
from plasmidpedia.check.schema import _unfinished
from plasmidpedia.model import genbank
from plasmidpedia.model.part_format import tidy
from plasmidpedia.parts import read_part
from plasmidpedia.paths import SCHEMA
from plasmidpedia.sources import pubmed

VALIDATOR = Draft202012Validator(json.loads((SCHEMA / "part.schema.json").read_text(encoding="utf-8")))


def test_the_file_is_valid_and_says_what_is_left_to_fill_in():
    part = skeleton("Pxyz", "TTGACAGGGGGGGGGGGGTATAAT", type="promoter", genbank_type="promoter", synonyms=["Pxyz alt"], note="a test promoter",
                    links={"regulated_by": ["SomeTF"]})
    assert not list(VALIDATOR.iter_errors(part)) and part["molecule"] == "DNA"
    assert len(_unfinished("x", part)) == 2                     # its description and its source
    assert genbank.text(part).startswith("LOCUS")


def test_a_protein_is_told_from_dna():
    assert skeleton("Enz", "MKVLATREDGSIPYNQ", type="other_protein", genbank_type="CDS")["molecule"] == "protein"


def test_a_type_without_an_ontology_term_is_refused():
    with pytest.raises(ValueError, match="Sequence Ontology"):
        skeleton("x", "ACGT", type="promoter", genbank_type="nonsense")


def test_a_part_is_filed_like_a_similar_one():
    cer = read_part("cer")
    dif = skeleton("dif (E. coli)", "GGTGCGCATAATGTATATTATGTTAAAT", **filed_like(cer), records=["GenBank:U00096.3"])
    assert dif["slug"] == "dif_E_coli" and filed_like(dif) == filed_like(cer) and dif["records"] == ["GenBank:U00096.3"]


def test_what_from_understands():
    assert parse_from("J01749:2352..2447:-") == ("nuccore", "J01749", 2352, 2447, -1)
    assert parse_from("L09137.2:10..20") == ("nuccore", "L09137.2", 10, 20, 1)
    assert parse_from("UniProt:P0A9F3") == ("uniprot", "P0A9F3", None, None, 1)
    assert parse_from("NCBI:AIQ82691.1") == ("protein", "AIQ82691.1", None, None, 1)
    with pytest.raises(ValueError):
        parse_from("J01749 2352-2447")


def test_bases_of_a_record_on_either_strand_and_around_a_circle():
    record = "AACCGGTTAC"
    assert slice_record(record, 3, 6, 1) == "CCGG"
    assert slice_record(record, 1, 3, -1) == "GTT"
    assert slice_record(record, 9, 2, 1) == "ACAA"
    with pytest.raises(ValueError):
        slice_record(record, 5, 11, 1)


def test_the_source_gives_the_span_and_leaves_the_why_to_the_author():
    said = source_text("U00096.3", 1590750, 1590777, -1, 28)
    assert "U00096.3 (" in said and "complement(1590750..1590777), identical over 28 bp." in said
    assert len(_unfinished("x", {"sequence_source": said})) == 2


def test_slugs():
    assert slugify("Cas13X.1") == "Cas13X.1" and slugify("dif (E. coli)") == "dif_E_coli"


def test_a_paper_as_pubmed_describes_it():
    summary = {"title": "Maximal limits.", "source": "J Biol Chem", "pubdate": "1982 May 25", "volume": "257", "issue": "10", "pages": "5656-62",
               "authors": [{"name": "Marians KJ", "authtype": "Author"}, {"name": "Soeller W", "authtype": "Author"}],
               "articleids": [{"idtype": "doi", "value": "10.1016/S0021-9258(19)83828-0"}]}
    assert pubmed.describe(summary) == {"authors": "Marians KJ, Soeller W", "title": "Maximal limits.", "journal": "J Biol Chem. 1982;257(10):5656-62",
                                        "doi": "10.1016/S0021-9258(19)83828-0"}


def test_a_variant_starts_with_its_differences_marked(tmp_path, monkeypatch, capsys):
    """One parent is written as a text, which is what the format asks for."""
    written = {}
    monkeypatch.setattr("plasmidpedia.author.new_part.write_part", lambda part: written.update(tidy(part)))
    parent = read_part("mScarlet-I")
    monkeypatch.setattr("sys.argv", ["new", "--name", "mTest", "--like", "mScarlet-I", "--variant-of", "mScarlet-I", "--sequence",
                                     parent["sequence"][:11] + "Y" + parent["sequence"][12:]])
    main()
    assert written["links"] == {"variant_of": ["mScarlet-I"]} and not list(VALIDATOR.iter_errors(written))
    assert [f["name"] for f in written["features"]] == ["Y12 (F in mScarlet-I)"]
    assert "where it is used (hosts, in mScarlet-I: any)" in capsys.readouterr().out
