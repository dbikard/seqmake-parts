"""Each part's GenBank file, written from its JSON."""
import io

from Bio import SeqIO

from plasmidpedia.build import genbank_files
from plasmidpedia.model import genbank
from plasmidpedia.parts import genbank_file, part_files, read_file, write_part


def _sample(slug="Ptest", **said):
    return {"slug": slug, "name": slug, "description": "synthetic test promoter", "type": "promoter", "genbank_type": "promoter", "molecule": "DNA",
            "sequence": "tctgatttaatctgtatcaggctgaaaatcttctctcatccgccaaaaca",
            "features": [{"name": "-35", "type": "regulatory", "regulatory_class": "minus_35_signal", "start": 16, "end": 22}], **said}


def test_the_file_is_genbank_and_holds_the_part():
    part = _sample()
    rec = SeqIO.read(io.StringIO(genbank.text(part)), "genbank")
    assert str(rec.seq).lower() == part["sequence"]
    assert [f.qualifiers["label"][0] for f in rec.features] == ["Ptest", "-35"]
    assert rec.features[1].qualifiers["parent"] == ["Ptest"]


def test_every_part_gets_its_genbank_file_and_no_other_stays(tmp_path, capsys):
    for slug in ("Pone", "Ptwo"):
        write_part(_sample(slug), root=tmp_path)
    folder = tmp_path / "built" / "parts"
    folder.mkdir(parents=True)
    (folder / "gone.gb").write_text("of a part that was withdrawn")
    genbank_files.main(tmp_path)
    assert "2 GenBank files" in capsys.readouterr().out
    assert sorted(f.stem for f in folder.iterdir()) == ["Pone", "Ptwo"]


def test_the_ontology_term_comes_from_the_type_unless_the_part_names_one():
    """The engine reads the term from the file."""
    text = genbank.text(_sample())
    assert '/db_xref="SO:0000167"' in text and '/db_xref="SO:0000176"' in text
    text = genbank.text(_sample(genbank_type="misc_feature", role="SO:0000313"))
    assert '/db_xref="SO:0000313"' in text and "SO:0000110" not in text


def test_the_marks_of_uniprot_name_their_entry():
    text = genbank.text({"slug": "Tp", "name": "Tp", "description": "t", "type": "other_protein", "genbank_type": "CDS", "molecule": "protein",
                         "sequence": "MKVLATREDGSIPYNQ", "uniprot_import": {"accession": "UniProt:P00001"},
                         "uniprot_features": [{"type": "protein_domain", "start": 1, "end": 10, "name": "Test domain", "role": "SO:0000417"}]})
    assert "protein_domain" in text and '/parent="Tp"' in text and "source: UniProt:P00001" in text


def test_a_resistance_is_told_in_the_file():
    """The engine is given the GenBank files only, and reads a plasmid's resistances from them."""
    for f in part_files():
        part = read_file(f)
        assert (f'/marker="{part["marker"]}"' if part.get("marker") else "") in genbank_file(f.stem).read_text(encoding="utf-8"), f.stem
        if part["type"] == "resistance" and not part.get("marker"):
            # no use as a marker alone: tellurite takes klaA, klaB and klaC together, and fabI is a target made in excess
            assert f.stem in {"klaA", "klaB", "klaC", "fabI"}, f"{f.stem} has no marker"
