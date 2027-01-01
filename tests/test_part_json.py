"""The part files as they are in the catalog."""
from plasmidpedia.check.schema import problems
from plasmidpedia.model.part_format import as_text, tidy
from plasmidpedia.parts import part_files, read_file, read_part


def test_every_part_file_is_written_alike():
    """So that a change to a part shows as that change only."""
    assert [f.name for f in part_files() if f.read_text(encoding="utf-8") != as_text(tidy(read_file(f)))] == []


def test_every_part_is_sound():
    assert problems() == []


def test_camv_polya_parts_read_towards_the_polyadenylation_signal():
    """pCAMBIA carries the element on the bottom strand, beside a leftward hygromycin gene."""
    for slug in ("CaMV_polyA_signal", "CaMV_polyA_signal_177"):
        assert "AATAAA" in read_part(slug)["sequence"].upper()
