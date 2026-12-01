"""tools/verify_sources.py: which records a part's sequence_source names."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from verify_sources import accessions  # noqa: E402


def _part(src, xrefs=()):
    return {"provenance": {"sequence_source": src},
            "features": [{"qualifiers": {"db_xref": list(xrefs)}}]}


def test_an_addgene_id_is_tried_first():
    accs = accessions(_part("Addgene 124769 (pFD116) 4644..4672; also Addgene 125546"))
    assert accs[:2] == [("addgene", "124769"), ("addgene", "125546")]


def test_genbank_uniprot_and_igem_are_read():
    accs = accessions(_part("X00594 protein CAA25244.1. UniProt:P62554; BBa_J23119"))
    assert ("nuc", "X00594") in accs and ("protein", "CAA25244.1") in accs
    assert ("uniprot", "P62554") in accs and ("igem", "BBa_J23119") in accs


def test_stated_strand_reads_each_accessions_own_text():
    from verify_sources import stated_strand
    assert stated_strand("J02459 (lambda) complement(38588..38682), identical", "J02459") == "reverse"
    assert stated_strand("U00096 (E. coli) 2090099..2090150, forward strand", "U00096") == "forward"
    src = "JN635500 complement(4010..4059); also KX353595 2805..2839"
    assert stated_strand(src, "JN635500") == "reverse"
    assert stated_strand(src, "KX353595") is None
