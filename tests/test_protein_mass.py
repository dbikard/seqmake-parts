"""The mass of a protein part: calculated once, and given to people and programs."""
from plasmidpedia.build.catalog import entry
from plasmidpedia.model.sequence import protein_mass_kda
from plasmidpedia.parts import read_part


def test_mass_from_the_residues():
    assert protein_mass_kda("HHHHHH") == 0.8
    assert protein_mass_kda(read_part("EGFP")["sequence"]) == 26.9
    assert protein_mass_kda("MXK") is None


def test_only_proteins_have_a_mass():
    protein = entry(read_part("EGFP"), False, {})
    dna = entry(read_part("PphlF"), False, {})
    assert protein["mass_kda"] == 26.9 and "mass_kda" not in dna
