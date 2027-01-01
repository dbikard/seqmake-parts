"""Tags, repeats, motifs, and what is excluded from the map."""

import json

import pytest

from helpers import EXAMPLE, _annotate, _changed, _coded, _file, _filler, _open, _orfs, _part, engine


@engine
def test_a_feature_over_the_whole_circle_is_drawn_whole(page):
    whole = _filler(2600, 74)           # no part on it: the file's own name is drawn
    n = len(whole)
    for where in (f"join(1001..{n},1..1000)", f"complement(join(1001..{n},1..1000))", f"1..{n}"):
        gb = (f"LOCUS       x {n} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
              f"     misc_feature    {where}\n                     /label=\"all of it\"\nORIGIN\n        1 {whole}\n//\n")
        r = json.loads(page.annotate(gb.encode(), "x.gb", True))
        assert "error" not in r
        f = next(f for f in r["molecule"]["features"] if f["label"] == "all of it")
        assert (f["start"], f["end"]) == (0, n)
    ori = _part("pUC_ori")
    r = _annotate(page, ori[200:] + ori[:200])      # a part that is the whole circle
    assert [(p["slug"], p["start"], p["end"]) for p in r["parts"] if not p["minor"]][0] == ("pUC_ori", 1, len(ori))


@engine
@pytest.mark.parametrize("turn", [0, 300, 700, 2600, 4300])
def test_a_repeat_has_its_true_length(page, turn):
    unit = _filler(1000, 31)
    seq = "A" + unit + "C" + _filler(1400, 32) + "G" + unit + "T" + _filler(1900, 33)
    r = _annotate(page, seq[turn:] + seq[:turn])
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "repeat"] == ["The same 1,000 bp appear twice"]


@engine
def test_a_dimer_repeats_its_own_length(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    r = _annotate(page, puc * 2)
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "repeat"] == [f"The same {len(puc):,} bp appear twice"]


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("turn", [0, 309])
def test_a_tag_waiting_for_its_gene_is_drawn(page, flip, turn):
    from Bio.Seq import Seq
    seq = _filler(300, 71) + "TAA" + "CATCATCACCACCATCAC" + "TAG" + _filler(200, 72) + "TACCCATACGATGTTCCAGATTACGCT" + "TGA" + _filler(300, 73)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq[turn:] + seq[:turn])
    got = {p["slug"]: (p["end"] - p["start"] + 1) % len(seq) for p in r["parts"] if not p["minor"]}
    assert got.get("6xHis") == 18 and got.get("HA") == 27


def test_a_tandem_repeat_is_named_and_is_no_protein():
    from stretches import repeat_unit
    assert repeat_unit("CCCTAA" * 90) == ("CCCTAA", 90)
    assert repeat_unit(_filler(600, 403)) is None and repeat_unit("A" * 300) is None


@engine
def test_a_second_his_tag_behind_the_stop_is_told_by_its_place(page):
    h = "CATCATCATCATCATCAC"
    s = _filler(300, 951) + "ATG" + h + _coded(_changed("EGFP")) + "TAAGCTTGCA" + h + "TGA" + _filler(900, 952)
    told = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "unfused"]
    a = s.rindex(h) + 1
    assert [f["title"] for f in told] == [f"The His tag (6xHis) at {a:,}\u2013{a + 17:,} is not on EGFP"]
    assert "before this copy of the tag" in told[0]["text"] and told[0]["minor"]


@engine
def test_a_piece_of_another_form_is_not_drawn_under_a_whole_one(page):
    r = _annotate(page, _filler(300, 1001) + _part("CaMV_35S_promoter_enhanced") + _filler(900, 1002))
    drawn = [f["label"] for f in r["molecule"]["features"] if "35S" in f["label"]]
    assert not any("0.8 kb" in x for x in drawn), drawn


@engine
@pytest.mark.parametrize("k", [6, 7, 8, 9, 10, 12])
@pytest.mark.parametrize("codon", ["CAC", "CAT"])
def test_a_long_histidine_tag_is_drawn(page, k, codon):
    r = _annotate(page, "ATG" + "GCTAAAGGTGAA" * 20 + codon * k + "TAA" + _filler(600, 2201))
    assert f"{k}xHis" in [p["label"] for p in r["parts"]]


@engine
def test_no_kozak_inside_a_protein(page):
    g = _coded(_part("EGFP"))
    s = _part("pUC_ori") + _filler(300, 2211) + g[:300] + "GCCGCCATGG" + g[310:] + _filler(300, 2212)
    assert not any("Kozak" in p["label"] for p in _annotate(page, s)["parts"])


@engine
def test_overlapping_repeats_are_one_unit_repeated(page):
    unit = _filler(150, 2231)
    s = _part("pUC_ori") + _filler(400, 2232) + unit * 8 + _filler(400, 2233)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "repeat")
    assert f["title"] == "A unit of 150 bp repeats 8 times in a row"


@engine
def test_the_tag_at_the_other_end_of_a_protein_is_told_by_its_place(page):
    gene = "ATG" + "CATCATCACCATCACCAC" + _coded(_changed("mNeonGreen"))[3:] + "TAA"
    r = _annotate(page, _filler(400, 2521) + _part("PT7") + "AGAAGGAGATATACC" + gene + "GGATCCGAATTCGAGCTCC" + "CACCACCACCACCACCAC" + "TGA" + _filler(400, 2522))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "unfused"]
    assert len(told) == 1 and " at " in told[0]["title"] and "this copy of the tag" in told[0]["text"]


@engine
def test_a_run_of_tatata_is_no_piece_of_a_terminator(page):
    d = _part("GAL7_terminator")
    r = _annotate(page, _filler(400, 6821) + d[96:116] + _filler(400, 6822))
    assert not any("GAL7" in f["label"] for f in r["molecule"]["features"])


@engine
def test_a_kozak_sequence_against_a_long_gene_is_chance(page):
    import random

    from Bio.Data.CodonTable import standard_dna_table
    from Bio.Seq import Seq
    codons = sorted(c for c in standard_dna_table.forward_table)
    rnd = random.Random(3811)
    gene = "ATG" + "".join(rnd.choices(codons, k=900)) + "TAA"
    at = 3 * 500
    back = str(Seq("GCCACCATGG").reverse_complement())
    # no stop in the frame it opens on the other strand: 100 codons of it
    lead = str(Seq(back + "").reverse_complement())
    gene = gene[:at - 1] + back + gene[at + 9:]
    if "*" in str(Seq(gene).translate())[:-1]:
        import pytest
        pytest.skip("the made-up gene was broken")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3812) + gene + _filler(300, 3813))
    assert not any("ozak" in p["label"] and p["strand"] == "-" for p in r["parts"]), lead


@engine
def test_a_tag_nothing_translates_has_no_story(page):
    his = "CATCATCACCACCATCAC"
    names = lambda s: [x["common_name"] for x in _annotate(page, s)["insights"]["stories"]]
    shut = names(_part("pUC_ori") + _filler(300, 5071) + "TAATAATAA" + "GCA" * 3 + his + "TAA" + _filler(300, 5072))
    assert not any("His" in x for x in shut), shut


@engine
def test_tags_behind_a_signal_peptide_are_an_insert(page):
    q = _part("dLNGFR")
    r = _annotate(page, _filler(300, 6373) + _coded(q[:32] + "SAWSHPQFEKGSGDTYRYIGSGGKPIPNPLLGLDST" + q[32:]) + _filler(300, 6374))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "dLNGFR"]
    assert told and not any("another beginning" in f["title"] for f in told), told


@engine
def test_repeats_of_a_promoter_are_not_said_to_be_made_on_purpose(page):
    promoter = _part("SCMV_IE94_promoter")
    r = _annotate(page, _filler(500, 9103) + promoter[:148] + promoter[338:] + _filler(500, 9104))
    assert not [f for f in r["insights"]["findings"] if "bases stand here" in f["title"]]


@engine
def test_a_repeat_goes_on_into_the_tag_beside_it(page):
    unit = "GAATTCTGCAGATATCATGGGTAAGCCTATCCC"
    told = [f for f in _annotate(page, _filler(400, 6331) + unit * 3 + "TAACCCTCTCCTCGGTCTCGATTCTACG" + _filler(400, 6332))["insights"]["findings"] if "bases stand here" in f["title"]]
    assert [f["title"] for f in told] == ["The same 33 bases stand here 3 times"], told


@engine
def test_a_gene_of_the_file_is_not_drawn_twice(page):
    before = _filler(300, 7021) + "TAACTAACTAA"
    s = before + _open(300, 7022) + "TAA" + _part("pUC_ori") + _filler(300, 7023)
    a = len(before)
    assert any(o["codons"] == 300 for o in _orfs(page, s)[1])
    r, orfs, drawn = _orfs(page, _file(s, ("CDS", a, a + 903, 1, {"label": ["my gene"]})), "x.gb")
    assert not any(o["codons"] == 300 for o in orfs) and sum(f["label"] == "my gene" for f in r["molecule"]["features"]) == 1
    # and a downloaded file given back keeps one of each
    again, orfs, _ = _orfs(page, _annotate(page, s)["genbank"], "x.gb")
    assert sum(f["label"] == "ORF (300 codons)" for f in again["molecule"]["features"]) == 1 and not orfs


@engine
def test_a_motif_whose_residues_are_changed_is_not_drawn(page):
    labels = lambda *c: [f["label"] for f in _annotate(page, _part("pUC_ori") + _filler(400, 2481) + _coded(_changed("blaTEM-116", *c)) + _filler(400, 2482))["molecule"]["features"]]
    site = [x for x in labels() if x.startswith("Active site") and "(E166)" in x]
    assert site and not set(site) & set(labels("E164A"))


@engine
def test_a_base_that_sets_a_part_apart_is_marked_only_where_the_copy_has_it(page):
    ori = _part("pUC_ori")
    marks = lambda s: [f["label"] for f in _annotate(page, _filler(300, 71) + s + _filler(300, 72))["molecule"]["features"] if "148" in f["label"]]
    assert marks(ori) == ["pUC high-copy base T148 (C in pBR322)"]
    other = marks(ori[:147] + "G" + ori[148:])
    assert not any("T148" in x for x in other) and {"c148g", "t148g"} & set(other), other     # a change of this copy, told as one
