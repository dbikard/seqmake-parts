"""The canonical part-JSON spine: lossless round-trip to .gb + schema validity."""
import glob
import io
import json
from pathlib import Path

from Bio import SeqIO

from plasmidpedia.check.schema import problems
from plasmidpedia.model.genbank import gb_text_from_json, record_to_json
from plasmidpedia.parts import as_written, part_files, read_part

ROOT = Path(__file__).resolve().parent.parent
GB_FILES = sorted(glob.glob(str(ROOT / "parts" / "*.gb")))


def test_every_part_has_canonical_json():
    assert len(part_files()) == len(GB_FILES) > 0


def test_every_part_file_is_written_alike():
    """So that a change to a part shows as that change only."""
    assert [f.name for f in part_files() if f.read_text(encoding="utf-8") != as_written(read_part(f.stem))] == []


def test_json_round_trips_to_committed_gb():
    """JSON -> .gb reproduces the committed .gb byte-for-byte (the .gb is a
    generated projection of the JSON spine)."""
    import json
    mismatched = []
    for gb in GB_FILES:
        data = json.loads(Path(gb).with_suffix(".json").read_text(encoding="utf-8"))
        if gb_text_from_json(data, Path(gb).with_suffix(".md").exists()) != Path(gb).read_text(encoding="utf-8"):
            mismatched.append(gb)
    assert not mismatched, f"JSON->.gb drift: {mismatched[:5]}"


def test_record_json_record_is_faithful():
    """A GenBank record survives record_to_json -> json_to_record -> write."""
    for gb in GB_FILES[:20]:
        rec = SeqIO.read(gb, "genbank")
        data = record_to_json(rec, Path(gb).stem)
        # provenance is not in the .gb; the status line reads it from the JSON
        data["provenance"] = json.loads(Path(gb).with_suffix(".json").read_text(
            encoding="utf-8")).get("provenance", {})
        buf = io.StringIO(); SeqIO.write([rec], buf, "genbank")
        # the regenerated text matches a plain SeqIO write (modulo SOURCE dot)
        assert gb_text_from_json(data, Path(gb).with_suffix(".md").exists()) == buf.getvalue().replace(
            "SOURCE      \n", "SOURCE      .\n")


def test_uniprot_features_bake_into_gb():
    """Cached uniprot_features are emitted as source-tagged .gb sub-features."""
    data = {
        "schema_version": "1.0", "slug": "Tp", "locus": "Tp", "id": "Tp",
        "description": "t", "molecule_type": "protein",
        "locus_annotations": {"topology": "linear"},
        "sequence": "MKVLATREDGSIPYNQ",
        "references": [],
        "features": [{"type": "CDS", "start": 0, "end": 16, "strand": 1,
                      "qualifiers": {"label": ["Tp"],
                                     "db_xref": ["SO:0000316", "UniProt:P00001"]}}],
        "uniprot_import": {"accession": "UniProt:P00001"},
        "uniprot_features": [{"type": "protein_domain", "start": 1, "end": 10,
                              "label": "Test domain", "so_term": "SO:0000417"}],
    }
    gb = gb_text_from_json(data)
    assert "protein_domain" in gb
    assert '/parent="Tp"' in gb
    assert "source: UniProt:P00001" in gb


def _dna_part(feature):
    return {
        "schema_version": "1.0", "slug": "Tp", "locus": "Tp", "id": "Tp",
        "description": "t", "molecule_type": "DNA",
        "locus_annotations": {"topology": "linear"},
        "sequence": "ACGTACGTACGTACGTACGT", "references": [],
        "features": [feature],
    }


def test_so_dbxref_injected_from_feature_type():
    """A feature with no SO db_xref gets one derived from its GenBank type at
    .gb-build time (so the .gb is uniformly SO-typed for seqmake)."""
    gb = gb_text_from_json(_dna_part(
        {"type": "promoter", "start": 0, "end": 10, "strand": 1,
         "qualifiers": {"label": ["P"]}}))
    assert '/db_xref="SO:0000167"' in gb


def test_explicit_so_dbxref_is_preserved_as_override():
    """An author-set SO db_xref wins over the type-derived default."""
    gb = gb_text_from_json(_dna_part(
        {"type": "misc_feature", "start": 0, "end": 10, "strand": 1,
         "qualifiers": {"label": ["x"], "db_xref": ["SO:0000313"]}}))
    assert '/db_xref="SO:0000313"' in gb          # the override
    assert '/db_xref="SO:0000110"' not in gb      # not the misc_feature default


def test_regulatory_class_drives_so_term():
    """regulatory + /regulatory_class resolves to the specific signal SO term."""
    gb = gb_text_from_json(_dna_part(
        {"type": "regulatory", "start": 0, "end": 6, "strand": 1,
         "qualifiers": {"label": ["-35"], "regulatory_class": ["minus_35_signal"]}}))
    assert '/db_xref="SO:0000176"' in gb


def test_all_json_valid_against_schema():
    assert problems() == []


def test_camv_polya_parts_read_towards_the_polyadenylation_signal():
    """pCAMBIA carries the element on the bottom strand, beside a leftward hygromycin gene."""
    for slug in ("CaMV_polyA_signal", "CaMV_polyA_signal_177"):
        seq = read_part(slug)["sequence"].upper()
        assert "AATAAA" in seq


def test_a_resistance_is_told_in_the_gb():
    """seqmake bundles the .gb files only, and reads a plasmid's resistances from them."""
    import json
    for f in part_files():
        d = json.loads(f.read_text(encoding="utf-8"))
        assert (f'/marker="{d["marker"]}"' if d.get("marker") else "") in f.with_suffix(".gb").read_text(encoding="utf-8"), f.stem
        if d.get("part_type") == "resistance" and not d.get("marker"):
            # no use as a marker alone: tellurite takes klaA, klaB and klaC together, and fabI is a target made in excess
            assert f.stem in {"klaA", "klaB", "klaC", "fabI"}, f"{f.stem} has no marker"
