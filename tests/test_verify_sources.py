"""plasmidpedia/check/sources.py: a part is compared with its record at the place it gives."""
import pytest

from plasmidpedia.check import sources
from plasmidpedia.sources import records

HELD = {"GenBank:X1": "AACCGGTTAC", "GenBank:X2": "GGATGAAACTGTAAGG", "NCBI:AAA11111.1": "MKL", "PDB:1ABC_B": "AUGGCA"}


@pytest.fixture(autouse=True)
def _records(monkeypatch):
    monkeypatch.setattr(records, "fetch", lambda record, start=None, end=None: HELD.get(record, "")[(start or 1) - 1:end])


def verdict(sequence, molecule="DNA", **r):
    return sources.compare({"sequence": sequence, "molecule": molecule}, r)[0]


def test_dna_on_either_strand_and_over_base_1():
    assert verdict("CCGG", record="GenBank:X1", start=3, end=6) == sources.OK
    assert verdict("GTT", record="GenBank:X1", start=1, end=3, strand=-1) == sources.OK
    assert verdict("ACAA", record="GenBank:X1", start=9, end=2) == sources.OK
    assert verdict("ATGGCA", record="PDB:1ABC_B", start=1, end=6) == sources.OK          # RNA, written as DNA


def test_what_is_wrong_is_told():
    part = {"sequence": "GTT", "molecule": "DNA"}
    assert "other strand" in sources.compare(part, {"record": "GenBank:X1", "start": 1, "end": 3})[1]
    assert "4 letters there, 3 in the part" in sources.compare(part, {"record": "GenBank:X1", "start": 1, "end": 4})[1]
    assert verdict("GTA", record="GenBank:X1", start=1, end=3, strand=-1) == sources.WRONG


def test_a_protein_from_its_gene_or_from_its_own_record():
    assert verdict("MKL", "protein", record="GenBank:X2", start=3, end=14) == sources.OK
    assert verdict("MKL", "protein", record="GenBank:X2", protein="AAA11111.1") == sources.OK
    assert verdict("KL", "protein", record="NCBI:AAA11111.1", start=2, end=3) == sources.OK
    assert verdict("MKV", "protein", record="GenBank:X2", start=3, end=14) == sources.WRONG


def test_what_cannot_be_told():
    assert verdict("CCGG", record="GenBank:X1") == sources.LOOSE                         # it is there, but where?
    assert verdict("CCGG", record="pmid:1") == verdict("CCGG", record="GenBank:GONE", start=1, end=4) == sources.SKIPPED
    assert verdict("CCGA", record="GenBank:X1", start=3, end=6, differs="has A for G") == sources.SKIPPED
