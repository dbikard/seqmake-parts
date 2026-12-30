"""Comparing the visitor file annotation beside the catalog."""

from pathlib import Path
import io
import json
import re
import sys

import pytest

import build_site
from helpers import EXAMPLE, PUC19, ROOT, _amp, _annotate, _changed, _coded, _file, _filler, _open, _part, _protein, engine


@engine
def test_the_files_own_features_are_compared_and_kept(page):
    from Bio import SeqIO
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    import io
    a, b = _amp(page)
    rec = SeqRecord(Seq(PUC19), id="mine", name="mine",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [
        SeqFeature(SimpleLocation(a, b, -1), type="CDS", qualifiers={"label": ["my amp gene"]}),
        SeqFeature(SimpleLocation(1480, 1540, 1), type="misc_feature", qualifiers={"label": ["my region"]}),
        SeqFeature(SimpleLocation(a, a + 90, -1), type="CDS", qualifiers={"label": ["blaTEM-116"]}),
        SeqFeature(SimpleLocation(a + 200, a + 300, -1), type="CDS", qualifiers={"label": ["an epitope"]}),
        SeqFeature(SimpleLocation(10, 30, 1), type="primer_bind", qualifiers={"label": ["my primer"]})]
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    r = _annotate(page, buf.getvalue(), "mine.gb")
    c = r["insights"]["map_check"]
    # A short piece under our part's own name is our part; under another name it stays theirs.
    assert [m["slug"] for m in c["matched"]] == ["blaTEM-116"] * 2
    assert {m["yours"] for m in c["only_yours"]} == {"my region", "an epitope"}
    assert "pUC_ori" in {m["slug"] for m in c["new"]}
    out = SeqIO.read(io.StringIO(r["genbank"]), "genbank")
    labels = {f.qualifiers["label"][0] for f in out.features if f.qualifiers.get("label")}
    # the file fills the gaps: a name where no part is, not one inside a known gene, and no primer; the download is the map
    drawn = {f["label"] for f in r["molecule"]["features"]}
    for names in (labels, drawn):
        assert "my region" in names and not {"my amp gene", "an epitope", "my primer"} & names
    assert {m["yours"]: m["drawn"] for m in c["only_yours"]} == {"my region": True, "an epitope": False} and r["n_primers"] == 1


@engine
@pytest.mark.parametrize("back", [False, True])
def test_a_frame_shows_when_the_file_names_only_a_piece_of_it(page, back):
    """The file draws a gene without the start it has here: the whole frame is listed, with the file's gene in it.
    A file that draws the whole gene, with or without its stop, gets no second arrow over it."""
    lead, gene = "ATG" + "GCTGAACTG" * 9, _open(560, 5)[3:] + "TAA"
    whole = _filler(500, 61) + lead + gene + _filler(400, 62)
    a, b, c = 500, 500 + len(lead), 500 + len(lead) + len(gene)

    def run(*drawn):
        n, seq = len(whole), whole
        if back:
            seq, drawn = whole.translate(str.maketrans("ACGT", "TGCA"))[::-1], [(n - e, n - s) for s, e in drawn]
        r = _annotate(page, _file(seq, *[("CDS", s, e, -1 if back else 1, {"label": [f"gene {k}"]}) for k, (s, e) in enumerate(drawn)]), "x.gb")
        return [x for x in r["orfs"] if x["codons"] > 400], r["molecule"]["features"]
    for drawn in ([(b, c - 3)], [(b, c)], [(b, b + 900), (b + 960, c)]):
        rows, features = run(*drawn)
        assert len(rows) == 1 and sorted(rows[0]["yours"]) == [f"gene {k}" for k in range(len(drawn))]
        assert {f["label"]: f.get("parent") for f in features if f["label"].startswith("gene")} == {f"gene {k}": rows[0]["label"] for k in range(len(drawn))}
        assert json.loads(page.frames('{"shown": false}'))["orfs"] == []          # turned off: the file's gene alone, on its own
        assert all(not f.get("parent") for f in json.loads(page.frames('{"shown": false}'))["molecule"]["features"] if f["label"].startswith("gene"))
    for drawn in ([(a, c)], [(a, c - 3)]):
        rows, features = run(*drawn)
        assert not rows and sum(f["label"] == "gene 0" and not f.get("parent") for f in features) == 1


@engine
def test_the_proteins_of_the_files_genes_are_at_hand(page):
    """Read from the gene's own first base; a tag in it is left out of the search; none where a stop lies inside."""
    gene = _open(300, 8) + _coded(_part("3xFLAG"))[:66]
    seq = _filler(400, 71) + gene + "TAA" + _filler(400, 72)
    own = lambda **at: _file(seq, ("CDS", at.get("a", 400), at.get("b", 400 + len(gene) + 3), 1, {"label": ["mine"]}))
    (g,), = [_annotate(page, own(), "x.gb")["genes"]]
    assert g["label"] == "mine" and len(g["protein"]) == 322 and g["known"] and all(a >= 300 for a, _ in g["known"])
    assert json.loads(page.frames('{"file": false}'))["genes"] == [] and "mine" not in {f["label"] for f in json.loads(page.frames('{"file": false}'))["molecule"]["features"]}
    assert _annotate(page, own(a=401), "x.gb")["genes"] == []


@engine
def test_the_files_own_start_codon_is_trusted_unless_a_tag_stands_before_it(page):
    gene = _open(560, 6) + "TAA"

    def rows(lead):
        seq = _filler(500, 63) + lead + gene + _filler(400, 64)
        a = 500 + len(lead)
        return [x for x in _annotate(page, _file(seq, ("CDS", a, a + len(gene), 1, {"label": ["my gene"]})), "x.gb")["orfs"] if x["codons"] > 400]
    assert not rows("ATG" + "GCTGAACTG" * 3)                # an ATG that happens to stand upstream
    assert len(rows("ATG" + _coded(_part("3xFLAG"))[:66] + "GCTGAACTG")) == 1


@engine
def test_a_gene_of_the_file_is_not_a_domain_on_the_other_strand(page):
    """A frame the file marks across REC2 of Cas9, read the other way, is no other name for REC2."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from Bio.Data.CodonTable import standard_dna_table
    codon = {aa: c for c, aa in sorted(standard_dna_table.forward_table.items())}
    protein = json.loads(next(ROOT.glob("parts/*/cas9.json")).read_text(encoding="utf-8"))["sequence"]
    a = 200 + 3 * 179
    rec = SeqRecord(Seq(PUC19[:200] + "".join(codon[x] for x in protein) + "TAA" + PUC19[200:]), id="mine", name="mine",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [SeqFeature(SimpleLocation(a, a + 384, s), type="CDS", qualifiers={"label": [n]}) for s, n in ((-1, "ORF 3"), (1, "recognition"))]
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    c = _annotate(page, buf.getvalue(), "mine.gb")["insights"]["map_check"]
    assert [(m["yours"], m["ours"]) for m in c["matched"]] == [("recognition", "REC2")]
    assert "ORF 3" in {m["yours"] for m in c["only_yours"]}


@engine
def test_the_file_names_a_gene_no_part_matches_even_when_it_is_fused_to_one(page):
    gene, tag = _open(400, 71), _coded(_part("mCherry").rstrip("*"))
    whole = _filler(200, 72) + gene + tag + _filler(200, 73)
    r = _annotate(page, _file(whole, ("CDS", 200, 200 + len(gene) + len(tag), 1, {"label": "abcX-mCherry"}),
                              ("misc_feature", 200 + len(gene) + 30, 200 + len(gene) + 120, 1, {"label": "my note in mCherry"}),
                              ("misc_feature", 20, 60, 1, {"label": "misc_feature"})), "x.gb")
    drawn = {f["label"] for f in r["molecule"]["features"]}
    assert "abcX-mCherry" in drawn and "my note in mCherry" not in drawn


@engine
def test_a_longer_feature_of_the_file_around_a_known_part_is_left_out(page):
    part = _part("tL3")
    whole = _filler(300, 81) + part + _filler(300, 82)
    a, b = 300, 300 + len(part)
    r = _annotate(page, _file(whole, ("terminator", a - 110, b + 40, 1, {"label": "my long terminator"}),
                              ("misc_feature", b - 3, b + 60, 1, {"label": "my neighbour"})), "x.gb")
    drawn = {f["label"] for f in r["molecule"]["features"]}
    assert "my long terminator" not in drawn and "my neighbour" in drawn
    assert {m["yours"]: m["drawn"] for m in r["insights"]["map_check"]["only_yours"]} == {"my long terminator": False, "my neighbour": True}


@engine
def test_the_same_element_named_twice_in_the_file_is_drawn_once(page):
    whole = _filler(1500, 83)
    r = _annotate(page, _file(whole, ("terminator", 100, 372, -1, {"label": "my terminator"}),
                              ("terminator", 114, 361, 1, {"label": "my terminator again"}),
                              ("terminator", 120, 200, 1, {"label": "a piece in it"}),
                              ("terminator", 340, 600, 1, {"label": "the next one"})), "x.gb")
    drawn = {f["label"] for f in r["molecule"]["features"]}
    assert {"my terminator", "a piece in it", "the next one"} <= drawn and "my terminator again" not in drawn


@engine
@pytest.mark.parametrize("kind,name,size,primer", [
    ("primer_bind", "M13 rev", 20, True), ("misc_feature", "Primer-geneX-11F", 21, True), ("misc_feature", "seq primer 2", 18, True),
    ("primer_bind", "primer binding site", 18, False), ("misc_feature", "PBS", 18, False),
    ("misc_feature", "primer-dimer free region", 900, False), ("CDS", "primerase", 60, False)])
def test_what_counts_as_a_primer_of_the_file(page, kind, name, size, primer):
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    assert page.is_primer(SeqFeature(SimpleLocation(0, size, 1), type=kind, qualifiers={"label": [name]})) is primer


@engine
def test_the_visitors_primer_does_not_hide_a_part_of_the_same_name(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    n = len(puc)
    minor = lambda r: {f["label"] for f in r["molecule"]["features"] if "tier" in f["qualifiers"] and f.get("parent")}
    gb = (f"LOCUS       x {n} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
          f"     primer_bind     100..120\n                     /label=\"Plac\"\nORIGIN\n        1 {puc}\n//\n")
    assert minor(json.loads(page.annotate(gb.encode(), "x.gb", True))) == minor(_annotate(page, puc))


@engine
def test_a_tag_or_a_gene_of_the_file_before_the_protein_makes_a_fusion(page):
    s = _filler(300, 941) + "ATG" + "GATTACAAGGATGACGACGATAAG" + _coded(_protein(400, 7) + _changed("EGFP")) + _filler(900, 942)
    r = _annotate(page, s)
    assert not any(f["kind"] == "open_before" for f in r["insights"]["findings"])


@engine
def test_a_gene_the_file_writes_in_exons_is_the_whole_gene(page):
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import io
    from Bio import SeqIO
    gene, intron = _coded(_changed("SAT1")), "GTATGT" + _filler(500, 985) + "TTTTTTAG"
    seq = _filler(300, 986) + gene[:10] + intron + gene[10:] + _filler(900, 987)
    rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
    a, b = 300, 300 + 10 + len(intron)
    rec.features = [SeqFeature(CompoundLocation([SimpleLocation(a, a + 10, 1), SimpleLocation(b, b + len(gene) - 10, 1)]), type="CDS", qualifiers={"product": ["SAT1"]})]
    out = io.StringIO()
    SeqIO.write(rec, out, "genbank")
    r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
    assert any(f["title"].endswith("with 1 intron") for f in r["insights"]["findings"]), r["insights"]["findings"]
    assert not any(re.search("without its first|except for its first", f["title"]) for f in r["insights"]["findings"])


@engine
def test_six_histidines_in_a_promoter_of_the_file_are_no_tag(page):
    s = _filler(300, 988) + "TAA" + "ACC" * 3 + "CACCACCACCACCACCAC" + "ACC" * 4 + _filler(900, 989)
    assert "6xHis" not in {p["slug"] for p in _annotate(page, s)["parts"]}


@engine
def test_a_gene_of_the_file_in_the_frame_makes_a_fusion(page):
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import io
    from Bio import SeqIO
    ahead = "M" + _protein(500, 994)
    seq = _filler(300, 995) + _coded(ahead + _changed("EGFP")) + _filler(900, 996)
    for marked, title in ((True, False), (False, True)):
        rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        rec.features = [SeqFeature(SimpleLocation(300, 300 + 3 * len(ahead), 1), type="gene", qualifiers={"gene": ["mCD8"]})] if marked else []
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        assert any(f["title"].startswith("The reading frame is open") for f in r["insights"]["findings"]) is title


@engine
def test_a_gene_of_the_file_names_its_stretch_of_a_fusion(page):
    """EGFP-[678 aa], in a file that draws ATF6 there."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    egfp, rest = _part("EGFP").rstrip("*"), _protein(300, 1501)
    seq = _filler(300, 1502) + _coded(egfp + "SGLRS" + rest) + _filler(900, 1503)
    start = 300 + 3 * (len(egfp) + 5)
    # the gene that fills the stretch; one in another frame; one that is only a small piece of it
    for at, size, name in ((start, 903, "EGFP-ATF6"), (start + 1, 900, "EGFP-[305 aa]"), (start, 300, "EGFP-[305 aa]")):
        rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        rec.features = [SeqFeature(SimpleLocation(at, at + size, 1), type="CDS", qualifiers={"label": ["ATF6_1"]})]
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        fusion, = (f["label"] for f in r["molecule"]["features"] if f["label"].startswith("EGFP-"))
        assert fusion == name, (at, size)
        assert any(f["label"] == "EGFP" and f["parent"] == name for f in r["molecule"]["features"])


def test_changes_are_counted_over_what_is_there():
    sys.path.insert(0, str(Path(build_site.__file__).parent / "site_templates" / "annotate"))
    from record import count_changes
    q = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTL"
    assert count_changes(q, q) == 0
    assert count_changes(q, "V" + q[1:]) == 0                       # GTG as a start codon
    assert count_changes(q, "V" + q[1:], start=False) == 1
    assert count_changes(q, q[:20] + "W" + q[21:40] + q[46:]) == 2  # a residue, and a stretch left out


@engine
def test_a_variant_that_the_file_names_and_the_copy_is_not(page):
    title = lambda r: [f["title"] for f in r["insights"]["findings"] if "normal form" in f["title"]]
    for slug, name in (("cI", "cI857"), ("cas9", "Cas9 nickase")):
        gene, before = _coded(_changed(slug)) + "TAA", _filler(400, 2561)
        r = _annotate(page, _file(before + gene + _filler(400, 2562), ("CDS", 400, 400 + len(gene), 1, {"gene": [name]})))
        assert title(r), slug
    gene = _coded(_changed("cI857")) + "TAA"
    assert not title(_annotate(page, _file(before + gene + _filler(400, 2563), ("CDS", 400, 400 + len(gene), 1, {"gene": ["cI857"]}))))


def test_a_feature_named_by_its_gene_says_what_it_is():
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from record import own_label
    f = SeqFeature(SimpleLocation(0, 9, 1), type="regulatory", qualifiers={"gene": ["EF1a"], "regulatory_class": ["terminator"]})
    assert own_label(f) == "EF1a terminator"


@engine
def test_the_note_names_a_promoter_that_the_gene_name_misnames(page):
    s = _part("pUC_ori") + _filler(1800, 2764)
    a = len(_part("pUC_ori"))
    r = _annotate(page, _file(s, ("regulatory", a + 100, a + 1500, 1, {"regulatory_class": "promoter", "gene": "Nos", "note": "derived from rice, ubi1 gene promoter with first intron"})))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any("ubi1" in x for x in labels) and not any(x.startswith("Nos") for x in labels), labels


@engine
def test_a_shorter_feature_of_the_file_is_not_missing_from_it(page):
    before = _filler(300, 2701)
    seq = before + _part("rrnBT2") + _filler(300, 2702)
    a = len(before) + 6
    news = lambda *own: [x["slug"] for x in json.loads(page.annotate(_file(seq, *own).encode(), "x.gb", True))["insights"]["map_check"]["new"]]
    assert not any(x.startswith("rrnBT2") for x in news(("terminator", a, a + 55, 1, {"label": ["rrnB T2 terminator"]})))
    assert any(x.startswith("rrnBT2") for x in news(("misc_feature", 10, 60, 1, {"label": ["spacer"]})))


def test_the_t7_note_promises_no_protein():
    """Behind a T7 promoter may stand an aptamer, or a gene with a promoter of its own."""
    assert "make the protein" not in (ROOT / "page_notes.json").read_text(encoding="utf-8")


@engine
def test_a_nickase_with_another_change_is_not_called_the_normal_form(page):
    q = _changed("cas9")
    q = q[:862] + "A" + q[863:]
    gene, before = _coded(q) + "TAA", _filler(400, 6231)
    r = _annotate(page, _file(before + gene + _filler(400, 6232), ("CDS", 400, 400 + len(gene), 1, {"gene": ["Cas9 nickase"]})))
    assert not any("normal form" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_gene_written_twice_in_the_file_is_kept_once(page):
    gene = "ATG" + _coded(_protein(200, 6801))
    at = 400
    s = _filler(at, 6802) + gene + _filler(1500, 6803)
    r = _annotate(page, _file(s, ("gene", at, at + len(gene), 1, {"gene": ["abcX"]}), ("CDS", at, at + len(gene), 1, {"gene": ["abcX"], "label": ["abcX"]}),
                              ("misc_feature", 100, 101, 1, {"label": ["+1"]})))
    mine = [f for f in r["molecule"]["features"] if f["label"].startswith("abcX")]
    assert len(mine) == 1 and mine[0]["type"] == "CDS", mine
    assert [x["yours"] for x in r["insights"]["map_check"]["only_yours"]] == ["abcX"]
    assert not [f for f in r["molecule"]["features"] if f["label"] == "+1" and "minor" not in (f["qualifiers"].get("tier") or [])]


@engine
def test_a_gene_the_file_writes_only_as_gene_is_compared_like_the_others(page):
    """MP6 names dam, seqA and others as "gene" only: dam was drawn twice, and seqA had no row in the list."""
    dam, mine = _coded(_part("Dam")), _coded("M" + _protein(200, 6811))
    s = _filler(400, 6812) + dam + _filler(300, 6813) + mine + _filler(400, 6814)
    b = 700 + len(dam)
    r = _annotate(page, _file(s, ("gene", 400, 400 + len(dam), 1, {"label": ["dam"]}), ("gene", b, b + len(mine), 1, {"label": ["abcX"]})))
    assert [f["label"].lower() for f in r["molecule"]["features"] if not f.get("parent") and "minor" not in (f["qualifiers"].get("tier") or [])] == ["dam", "abcx"]
    c = r["insights"]["map_check"]
    assert [m["slug"] for m in c["matched"]] == ["Dam"] and [x["yours"] for x in c["only_yours"]] == ["abcX"]
    assert not [g for g in r["beside"] if g["start"] < b + len(mine) and g["end"] > b], r["beside"]      # in the list, so not told again
    # one that lies over known parts as well does not hide what is unexplained
    wide = _annotate(page, _file(s, ("misc_feature", 100, len(s) - 100, 1, {"label": ["backbone"]})))
    assert wide["insights"]["map_check"]["only_yours"] and wide["beside"]
