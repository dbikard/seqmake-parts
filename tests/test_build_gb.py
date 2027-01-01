"""Each part's GenBank file, written from its JSON."""
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent

from plasmidpedia.build import genbank_files
from plasmidpedia.model.genbank import gb_text_from_json
from plasmidpedia.parts import write_part


def _sample(slug="Ptest"):
    return {
        "slug": slug, "locus": slug, "id": slug,
        "description": "synthetic test promoter",
        "molecule_type": "DNA",
        "locus_annotations": {"topology": "linear"},
        "sequence": "tctgatttaatctgtatcaggctgaaaatcttctctcatccgccaaaaca",
        "references": [],
        "features": [
            {"type": "promoter", "start": 0, "end": 50, "strand": 1,
             "qualifiers": {"label": [slug], "db_xref": ["SO:0000167"]}},
            {"type": "regulatory", "start": 16, "end": 22, "strand": 1,
             "qualifiers": {"label": ["-35"], "parent": [slug],
                            "regulatory_class": ["minus_35_signal"],
                            "db_xref": ["SO:0000176"]}},
        ],
    }


def test_generated_gb_is_parseable_and_faithful(tmp_path):
    """A freshly written .gb parses as GenBank and preserves seq + main label."""
    data = _sample()
    out = tmp_path / "Ptest.gb"
    out.write_text(gb_text_from_json(data), encoding="utf-8")
    rec = SeqIO.read(out, "genbank")
    assert str(rec.seq).lower() == data["sequence"].lower()
    labels = [f.qualifiers.get("label", [None])[0] for f in rec.features]
    assert "Ptest" in labels and "-35" in labels


def test_every_part_gets_its_genbank_file_and_no_other_stays(tmp_path, capsys):
    for slug in ("Pone", "Ptwo"):
        write_part(_sample(slug), root=tmp_path)
    folder = tmp_path / "built" / "parts"
    folder.mkdir(parents=True)
    (folder / "gone.gb").write_text("of a part that was withdrawn")
    genbank_files.main(tmp_path)
    assert "2 GenBank files" in capsys.readouterr().out
    assert sorted(f.stem for f in folder.iterdir()) == ["Pone", "Ptwo"]
    for f in folder.iterdir():
        assert str(SeqIO.read(f, "genbank").seq).lower() == _sample(f.stem)["sequence"].lower()
