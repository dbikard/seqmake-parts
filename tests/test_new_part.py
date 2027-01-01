"""plasmidpedia/author/new_part.py: the file a new part starts from."""
import json

import pytest
from jsonschema import Draft202012Validator

from plasmidpedia.author.new_part import filed_like, main, parse_from, skeleton, slugify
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
    assert [e.json_path for e in VALIDATOR.iter_errors(part)] == ["$.source.record"] and part["molecule"] == "DNA"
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
    told = {"title": "FILL IN: what the record is"}
    assert parse_from("J01749:2352..2447:-") == {"record": "GenBank:J01749", **told, "start": 2352, "end": 2447, "strand": -1}
    assert parse_from("NC_000913.3:10..20") == {"record": "NCBI:NC_000913.3", **told, "start": 10, "end": 20}
    assert parse_from("UniProt:P0A9F3") == {"record": "UniProt:P0A9F3", **told}
    assert parse_from("NCBI:AIQ82691.1") == {"record": "NCBI:AIQ82691.1", **told}
    assert parse_from("PDB:6I2G_B:2..14") == {"record": "PDB:6I2G_B", **told, "start": 2, "end": 14}
    for bad in ("J01749 2352-2447", "J01749"):              # a DNA record without its positions
        with pytest.raises(ValueError):
            parse_from(bad)


def test_slugs():
    assert slugify("Cas13X.1") == "Cas13X.1" and slugify("dif (E. coli)") == "dif_E_coli"


def test_a_paper_as_pubmed_describes_it():
    summary = {"title": "Maximal limits.", "source": "J Biol Chem", "pubdate": "1982 May 25", "volume": "257", "issue": "10", "pages": "5656-62",
               "authors": [{"name": "Marians KJ", "authtype": "Author"}, {"name": "Soeller W", "authtype": "Author"}],
               "articleids": [{"idtype": "doi", "value": "10.1016/S0021-9258(19)83828-0"}]}
    assert pubmed.describe(summary) == {"authors": "Marians KJ, Soeller W", "title": "Maximal limits.", "journal": "J Biol Chem. 1982;257(10):5656-62",
                                        "doi": "10.1016/S0021-9258(19)83828-0"}


def test_a_variant_starts_with_its_differences_marked(monkeypatch):
    """One parent is written as a text, which is what the format asks for."""
    written = {}
    monkeypatch.setattr("plasmidpedia.author.new_part.write_part", lambda part: written.update(tidy(part)))
    parent = read_part("mScarlet-I")
    monkeypatch.setattr("sys.argv", ["new", "--name", "mTest", "--like", "mScarlet-I", "--variant-of", "mScarlet-I", "--sequence",
                                     parent["sequence"][:11] + "Y" + parent["sequence"][12:]])
    main()
    assert written["links"] == {"variant_of": ["mScarlet-I"]} and written["hosts"] == ["FILL IN: where it is used, from schema/hosts.json (mScarlet-I has any)"]
    assert [f["name"] for f in written["features"]] == ["Y12 (F in mScarlet-I)"]
