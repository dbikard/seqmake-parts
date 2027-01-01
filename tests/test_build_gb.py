"""Each part's GenBank file, written from its JSON."""
import json
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent

from plasmidpedia.build import genbank_files
from plasmidpedia.model.genbank import gb_text_from_json, record_to_json, write_gb_from_json


def _sample(slug="Ptest"):
    return {
        "schema_version": "1.0",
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


def test_write_gb_matches_text(tmp_path):
    """write_gb_from_json writes exactly what gb_text_from_json renders."""
    data = _sample()
    out = tmp_path / "Ptest.gb"
    write_gb_from_json(data, out)
    assert out.read_text(encoding="utf-8") == gb_text_from_json(data, documented=False)


def test_generated_gb_is_parseable_and_faithful(tmp_path):
    """A freshly written .gb parses as GenBank and preserves seq + main label."""
    data = _sample()
    out = tmp_path / "Ptest.gb"
    write_gb_from_json(data, out)
    rec = SeqIO.read(out, "genbank")
    assert str(rec.seq).lower() == data["sequence"].lower()
    labels = [f.qualifiers.get("label", [None])[0] for f in rec.features]
    assert "Ptest" in labels and "-35" in labels


def test_json_gb_json_is_a_fixed_point(tmp_path):
    """JSON -> .gb -> parse -> JSON -> .gb does not drift (re-build is stable)."""
    data = _sample()
    out = tmp_path / "Ptest.gb"
    write_gb_from_json(data, out)
    reparsed = record_to_json(SeqIO.read(out, "genbank"), "Ptest")
    assert gb_text_from_json(reparsed) == gb_text_from_json(data)


def test_every_json_gets_its_genbank_file(tmp_path, monkeypatch, capsys):
    files = [tmp_path / f"{slug}.json" for slug in ("Pone", "Ptwo")]
    for f in files:
        f.write_text(json.dumps(_sample(f.stem)), encoding="utf-8")
    monkeypatch.setattr(genbank_files, "part_files", lambda: files)
    genbank_files.main()
    assert "2 GenBank files" in capsys.readouterr().out
    for f in files:
        assert str(SeqIO.read(f.with_suffix(".gb"), "genbank").seq).lower() == _sample(f.stem)["sequence"].lower()
