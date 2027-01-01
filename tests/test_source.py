"""plasmidpedia/model/source.py: where a sequence comes from, in words and as links."""
import pytest

from plasmidpedia.model import source


@pytest.mark.parametrize("record, name, url", [
    ("GenBank:J01749", "GenBank J01749", "https://www.ncbi.nlm.nih.gov/nuccore/J01749"),
    ("NCBI:NC_000913.3", "NCBI NC_000913.3", "https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3"),
    ("NCBI:AAA24053.1", "NCBI AAA24053.1", "https://www.ncbi.nlm.nih.gov/protein/AAA24053.1"),
    ("UniProt:P0A9F3", "UniProt P0A9F3", "https://www.uniprot.org/uniprotkb/P0A9F3"),
    ("PDB:6I2G_B", "PDB 6I2G, chain B", "https://www.rcsb.org/structure/6I2G"),
    ("FPbase:Superfolder GFP", "FPbase Superfolder GFP", "https://www.fpbase.org/protein/superfolder-gfp/"),
    ("pmid:23727987", "PMID 23727987", "https://pubmed.ncbi.nlm.nih.gov/23727987"),
])
def test_a_record_has_a_name_and_a_page(record, name, url):
    assert source.name(record) == name and source.url(record) == url


def test_the_sentence_says_what_the_fields_say():
    gene = {"record": "GenBank:M28829", "title": "plasmid RSF1010", "start": 4408, "end": 5379, "strand": -1, "protein": "AAA26447.1"}
    assert source.sentence(gene, True) == "From GenBank M28829 (plasmid RSF1010), bases 4408 to 5379, reverse strand, protein AAA26447.1."
    own = {"record": "UniProt:P72065", "start": 66, "end": 263, "differs": "has N198A"}
    assert source.sentence(own, True) == "From UniProt P72065, residues 66 to 263; the part has N198A."


def test_every_text_and_record_is_found():
    part = {"source": {"record": "GenBank:A1", "title": "t"}, "other_records": [{"record": "GenBank:B2", "differs": "lacks a base"}], "source_note": "n"}
    assert source.texts(part) == [("source.title", "t"), ("other_records[0].differs", "lacks a base"), ("source_note", "n")]
    assert source.records(part) == ["GenBank:A1", "GenBank:B2"] and source.records({}) == []
