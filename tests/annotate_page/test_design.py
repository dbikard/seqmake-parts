"""Guides, cloning sites, operators, ITRs, att sites, and structural designs."""

import json
import re

import pytest

from helpers import PUC19, ROOT, _annotate, _changed, _coded, _filler, _part, _protein, _say, _turned, engine


@engine
def test_a_guide_or_its_empty_cloning_site_is_shown(page):
    front, back = _filler(300, 1) + _part("hU6"), _part("sgRNA_scaffold") + _filler(300, 2)
    guide = "GACCTGAAGTTCATCTGCAC"
    r = _annotate(page, front + "G" + guide + back)
    assert f"guide: {guide}" in {f["label"] for f in r["molecule"]["features"]}
    r = _annotate(page, front + "GGGTCTTCGAGAAGACCT" + back)
    assert "guide cloning site (BbsI)" in {f["label"] for f in r["molecule"]["features"]}


@engine
def test_a_far_promoter_makes_no_cloning_site(page):
    """Type IIS sites inside a gene upstream of a cloned guide are not where a guide goes."""
    gene = _filler(900, 41) + "GAAGAC" + _filler(500, 42) + "GTCTTC" + _filler(700, 43)
    seq = _part("hU6") + gene + "GACCTGAAGTTCATCTGCAC" + _part("sgRNA_scaffold") + _filler(800, 44)
    assert "cloning site (" not in json.dumps(_annotate(page, seq)["molecule"]["features"])


@engine
def test_the_core_says_which_gateway_site_it_is(page):
    l1, l2 = _part("Gateway_attL1"), _part("Gateway_attL2")
    r = _annotate(page, _filler(300, 261) + l1 + _filler(500, 262) + l2 + _filler(300, 263))
    assert sorted(p["slug"] for p in r["parts"] if "attL" in p["slug"]) == ["Gateway_attL1", "Gateway_attL2"]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_cas12a_guide_lies_behind_its_repeat(page, flip):
    from Bio.Seq import Seq
    seq = _filler(300, 271) + _part("hU6") + "T" + _part("AsCas12a_direct_repeat") + "GACCTTGACGATTGCAAGCTGAC" + "TTTTTTT" + _filler(300, 272)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    assert "guide: GACCTTGACGATTGCAAGCTGAC" in {f["label"] for f in r["molecule"]["features"]}


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_short_hairpin_is_read_behind_its_promoter(page, flip):
    from Bio.Seq import Seq
    stem = "GCAAGCTGACCCTGAAGTTCA"
    seq = _filler(300, 283) + _part("hU6") + "CCGG" + stem + "CTCGAG" + str(Seq(stem).reverse_complement()) + "TTTTTGAATTC" + _filler(300, 284)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    assert f"shRNA: {stem}" in {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}


@engine
def test_a_guide_with_more_around_it_is_not_cut_to_twenty(page):
    s = "GGCCCGAGGCACCGAGCGAGAATGGGAA"
    seq = _filler(300, 327) + _part("mU6") + s + _part("SaCas9_sgRNA_scaffold") + "TTTTTT" + _filler(300, 328)
    assert f"guide within: {s}" in {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}


@engine
def test_a_row_of_tet_operators_is_counted(page):
    row = "".join(_part("tetO2") + "GTTTACCACTCCCTATCA"[:17] for _ in range(7))
    told = lambda s: [f for f in _annotate(page, _filler(300, 801) + s + _filler(300, 802))["insights"]["findings"] if "Tet operators" in f["title"]]
    f, = told(row)
    assert f["title"] == "A row of 7 Tet operators" and "promoter" not in f["text"]
    assert not told(_part("CMV") + _part("tetO2") + "GA" + _part("tetO2"))


@engine
def test_a_changed_scrap_of_a_recombination_site_is_not_shown_unasked(page):
    site = _part("HK022_attP")[171:245]
    for i in (5, 14, 25, 36, 47, 58):
        site = site[:i] + ("A" if site[i] != "A" else "C") + site[i + 1:]
    r = _annotate(page, _filler(300, 811) + site + _filler(300, 812))
    # it may be named behind "Show minor", as what it is: a piece of HK022 attP with its changes counted
    assert all(f["qualifiers"].get("tier") == ["minor"] for f in r["molecule"]["features"])
    assert not any("Gateway" in f["label"] for f in r["molecule"]["features"])
    assert all(f["minor"] for f in r["insights"]["findings"])


@engine
def test_the_linker_before_a_fused_protein_is_no_mutation(page):
    egfp = _changed("EGFP")
    r = _annotate(page, _filler(300, 881) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 9 + "NYEYYV" + egfp[5:]) + "TAA" + _filler(300, 882))
    assert not any("change" in f["title"] for f in r["insights"]["findings"] if f.get("slug") == "EGFP")


@engine
def test_the_last_third_of_a_fluorescent_protein_behind_a_linker_is_bifc(page):
    venus = _changed("Venus")
    r = _annotate(page, _filler(300, 891) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 9 + "GGGGSGGGGS" + venus[155:]) + "TAA" + _filler(300, 892))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "piece"]
    assert len(told) == 1 and told[0]["title"].startswith("The last part of") and "carries" not in told[0]["text"], told


@pytest.mark.xfail(strict=False, reason="the engine takes trc with a base missing for a tac promoter cut before its operator; reported to seqmake")
@engine
def test_tac_without_its_operator_is_not_trc(page):
    r = _annotate(page, _filler(300, 911) + "GAGCTGTTGACAATTAATCATCGGCTCGTATAATGTGTGG" + _filler(300, 912))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("Ptac") for x in labels) and not any("trc" in x for x in labels), labels


@engine
def test_two_arms_around_an_intron_are_a_hairpin(page):
    from Bio.Seq import Seq
    arm = _filler(300, 1101)
    s = _filler(700, 1102) + arm + _part("pdk_intron") + str(Seq(arm).reverse_complement()) + _filler(1800, 1103)
    found = [f for f in _annotate(page, s)["insights"]["findings"] if "hairpin" in f["title"]]
    assert len(found) == 1 and found[0]["start"] == 701 and "same 300 bp" in found[0]["text"], found
    s = _filler(700, 1102) + arm + _part("pdk_intron") + arm + _filler(1800, 1103)
    assert not [f for f in _annotate(page, s)["insights"]["findings"] if "hairpin" in f["title"]]


@engine
def test_a_cloning_site_inside_a_gene(page):
    gene = _coded(_part("sfGFP").rstrip("*"))
    s = gene[:3 * 140] + "AGAGACCGATCGGTCTCAA" + gene[3 * 159:]
    r = _annotate(page, _filler(400, 1401) + s + _filler(1200, 1402))
    told = [f for f in r["insights"]["findings"] if "without residues" in f["title"]]
    assert len(told) == 1 and "141–159" in told[0]["title"] and "BsaI" in told[0]["text"], r["insights"]["findings"]


@engine
def test_a_guide_site_and_a_poly_a(page):
    s = _part("AtU6-26_promoter") + "TCCCTTCGTTGTCTTCGAGAAGACCT" + _part("sgRNA_scaffold")
    r = _annotate(page, _filler(300, 1015) + s + _filler(900, 1016) + "GAAGAC" + _filler(300, 1601) + "A" * 60 + _filler(200, 1602))
    assert "guide cloning site (BbsI)" in {f["label"] for f in r["molecule"]["features"]}
    assert any(p["label"].startswith("poly(A) stretch (60 A)") for p in r["parts"]) or "poly(A) stretch (60 A)" in json.dumps(r["molecule"]["features"], ensure_ascii=False)


@engine
def test_a_phic31_site_with_other_crossover_bases(page):
    b = _part("phiC31_attB_70bp")
    f = next(
        x for x in _annotate(page, _part("pUC_ori") + _filler(300, 1801) + b[:34] + "C" + b[35:] + _filler(300, 1802))["insights"]["findings"] if "phiC31" in x["title"])
    assert "which sites join" in f["text"] and not f["minor"]


@engine
def test_a_cassette_before_the_scaffold_is_no_guide(page):
    r = _annotate(page, _part("pUC_ori") + _part("AtU6-26_promoter") + _filler(60, 2101) + _coded(_part("ccdB")) + _filler(60, 2102) + _part("sgRNA_scaffold") + _filler(200, 2103))
    assert not any(f["label"].startswith("guide:") for f in r["parts"]) and "guide: " not in json.dumps(r["molecule"]["features"])


@engine
def test_a_change_beside_the_operators_does_not_touch_them(page):
    p = _part("PA1lacO-1")
    s = _part("pUC_ori") + _filler(300, 2241) + p[:2] + "TT" + p[4:] + _filler(300, 2242)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if f["title"].startswith("PA1lacO"))
    assert "lacO." not in f["text"], f


@engine
def test_lacza_behind_a_cloning_site_is_not_said_to_lack_its_start(page):
    z = _coded(_part("lacZalpha"))
    s = _part("pUC_ori") + _filler(300, 2271) + "TAAGCACACATGACCATGGCTGAATTCGAGCTCGGTACCCGGGGATCC" + z[27:] + _filler(300, 2272)
    texts = [f for f in _annotate(page, s)["insights"]["findings"] if "lacZ" in f["title"]]
    assert not any(re.search("without its first|except for its first", f["title"]) for f in texts)


@engine
def test_the_itrs_of_an_aav_plasmid_are_no_rna_hairpin(page):
    itr, intron = _part("AAV2_ITR"), _part("SV40_16S_mini-intron")
    from Bio.Seq import Seq
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2441) + itr + _filler(100, 2442) + intron + _filler(500, 2443) + str(Seq(itr).reverse_complement()) + _filler(400, 2444))
    assert not any("hairpin" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_guide_is_counted_once_and_read_behind_a_trna(page):
    guide, scaffold = "GCTTACCGATCTAGGCATCA", _part("sgRNA_scaffold")
    one = _annotate(page, _filler(400, 2501) + _part("mU6") + "TG" + guide + scaffold + "TTTTTT" + _filler(400, 2502))
    assert sum(f["label"].startswith("guide") for f in one["molecule"]["features"]) == 1
    r = _annotate(page, _filler(400, 2503) + _part("tRNA-Gly_rice") + guide + scaffold + "TTTTTT" + _filler(400, 2504))
    assert any(f["label"] == "guide: " + guide for f in r["molecule"]["features"])


@engine
def test_the_rbs_of_a_t7_vector_is_drawn_without_the_first_bases_of_its_leader(page):
    s = _filler(400, 2641) + _part("T7_g10_leader_NcoI")[6:] + "ATG" + _coded(_protein(150, 2642)) + _filler(400, 2643)
    assert any(f["label"].startswith("T7 g10 leader") for f in _annotate(page, s)["molecule"]["features"])


@engine
def test_gfp_joined_behind_a_linker_has_no_start_codon_of_its_own(page):
    gfp = _part("mTurquoise2")
    s = _filler(300, 2651) + "TAA" + "ATG" + _coded(_protein(90, 2652) + "GGGS" + gfp[1:] + _protein(150, 2653)) + _filler(300, 2654)
    r = _annotate(page, s)["insights"]
    assert not any("own start codon" in f["text"] for f in r["findings"])


@engine
def test_a_cloning_site_that_is_an_exact_piece_of_another_one(page):
    r = _annotate(page, _filler(300, 2681) + _part("MCS_pUC18_19")[6:] + _filler(300, 2682))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("MCS (pUC18/19)") for x in labels), labels


@engine
def test_a_site_right_in_front_of_the_scaffold_is_a_place_for_a_guide(page):
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2801) + "GAGACC" + _filler(300, 2802) + "GGTCTCA" + _part("sgRNA_scaffold") + _filler(300, 2803))
    assert any(f["label"] == "guide cloning site (BsaI)" for f in r["molecule"]["features"]), [f["label"] for f in r["molecule"]["features"]]


@engine
def test_the_start_behind_a_ribosome_binding_site_is_the_start(page):
    q = _part("mKate2")
    front = _part("pUC_ori") + _filler(300, 3401) + "TAA" + _part("T7_g10_leader")
    s = front + "ATG" + _coded("VSKGEENNMALI" + q[6:]) + "TAA" + _filler(300, 3402)
    at = len(front)         # the map counts from 0
    r = _annotate(page, s)
    assert [f["start"] for f in r["molecule"]["features"] if f["label"].startswith("mKate2")] == [at]
    assert not any("begins M-A-L-I" in f["text"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_repeats_with_unlike_spacers_look_like_a_crispr_array(page):
    unit = "GTCTAGTGCCATGTAGCAAGCTGACTAC"          # of no part: a repeat the catalog knows goes by its name
    row = "".join(unit + _filler(32, 4100 + i) for i in range(6)) + unit
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4031) + row + _filler(300, 4032))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "repeat"]
    assert told and "CRISPR array: 7 repeats of 28 bases" in told[0]["title"] and "32 bases" in told[0]["text"], told


@engine
def test_the_gene_of_a_gateway_clone_reads_from_site_1_to_site_2(page):
    from Bio.Seq import Seq
    gene = _coded("M" + _protein(400, 4061).lstrip("M"))
    body = _part("Gateway_attL1") + gene + str(Seq(_part("Gateway_attL2")).reverse_complement()) + _filler(16, 4063) + str(Seq(_part("PT7")).reverse_complement())
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4062) + body + _filler(300, 4064))
    rows = [g for g in r["insights"]["unexplained"] if g["orf_aa"] >= 300]
    assert rows and rows[0]["orf"][0] < rows[0]["orf"][1], rows


@engine
def test_gal4_sites_with_other_inner_bases_are_named(page):
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4081) + "CGGAGCACTGTCCTCCGAACGT" * 5 + _filler(300, 4082))
    assert any("5 GAL4 binding sites" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_ms2_hairpins_are_found_by_their_shape(page):
    import random
    rnd, pair, row = random.Random(5021), {"A": "T", "T": "A", "G": "C", "C": "G"}, ""
    for i in range(8):
        a, b = "".join(rnd.choice("ACGT") for _ in range(5)), "".join(rnd.choice("ACGT") for _ in range(2))
        back = lambda x: "".join(pair[y] for y in reversed(x))
        row += a + "A" + b + "ATCA" + back(b) + back(a) + _filler(30, 5030 + i)
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5022) + row + _filler(300, 5023))
    assert any("8 hairpins" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]
    r = _annotate(page, _part("pUC_ori") + _filler(6000, 5024))
    assert not any("hairpins" in f["title"] for f in r["insights"]["findings"])


@pytest.mark.parametrize("turn", [0, 60, 4000])
def test_a_cut_itr_is_not_joined_to_the_whole_one(page, turn):
    """Wherever the numbering starts, also inside the whole copy: its bases are not the rest of the cut one."""
    itr = json.loads((ROOT / "parts" / "candidate" / "AAV2_vector_ITR.json").read_text(encoding="utf-8"))["sequence"].upper()
    seq = itr + PUC19[:2600] + itr[:58] + PUC19[500:2600]
    seq = seq[turn:] + seq[:turn]
    assert not [f for f in _annotate(page, seq)["insights"]["findings"] if "in two stretches" in f["title"]]


@engine
def test_a_start_codon_of_a_cloning_site_is_not_the_beginning(page):
    q = _changed("EGFP")
    front = lambda x: [f["title"] for f in _annotate(page, _filler(300, 6111) + "TAA" + x + _coded(q[1:]) + _filler(300, 6112) + "GTCTTC" + _filler(300, 6113))["insights"]["findings"] if "beginning" in f["title"]]
    assert not front("ATGAAGACAGGATCC") and front("ATGAAAACAGGATCC")


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_hairpin_in_the_mir30_backbone_is_told_with_its_arm(page, flip):
    from Bio.Seq import Seq
    arm = "CTGGTAGCTGTCAAGATCTTA"
    made = lambda other: _filler(300, 6151) + "TGCTGTTGACAGTGAGCGA" + arm + "TAGTGAAGCCACAGATGTA" + other + "GTGCCTACTGCC" + _filler(300, 6152)
    told = lambda s: [f["text"] for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if "miR-30a" in f["title"]]
    assert len(got := told(made(str(Seq(arm).reverse_complement())))) == 1 and arm in got[0]
    assert not told(made(_filler(21, 6153)))


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_two_bseri_sites_in_front_of_a_scaffold_are_an_empty_place(page, flip):
    s = _filler(300, 6241) + _part("hU6") + "GCTAGCACTCCTCAGTGACGAGGAGTCAGTAGC" + _part("sgRNA_scaffold") + "TTTTTT" + _filler(300, 6242)
    r = _annotate(page, _turned(s, flip))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert "guide cloning site (BseRI)" in labels and not any(x.startswith("guide within") for x in labels)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_last_guide_of_a_cas13_array_counts(page, flip):
    dr = _part("RfxCas13d_direct_repeat")
    guides = ("GTGACAGCCCTCCGACGGAAGAC", "CAGAACTGAGCATTGCTAACGCA", "CAGACGAAGAAAGTCAGCGGACA")
    s = _filler(300, 6301) + _part("hU6") + "".join(dr + g for g in guides[1:]) + "TTTTTTT" + _filler(300, 6302)
    labels = [f["label"] for f in _annotate(page, _turned(s, flip))["molecule"]["features"]]
    assert {f"spacer: {g}" for g in guides[1:]} <= set(labels), labels


@engine
def test_a_changed_operator_inside_a_gene_is_named_with_its_change(page):
    """tetO with two bases put in, in the middle of an open frame: the page works, and the name tells the change."""
    site = _part("tetO")
    q = "MDKKPLDVLISATGLWMSRTGTLHKIKHHEVSRSKIYIEMACGDHLVVNNSRSCRTARAFRHHKYRKTCKRCRVSDEDINNFLTRSTESKNSVKVRVVSAPKVKKAMPKSVSRAPKPLENSVSAKASTNTSRSVPSPAKSTPNSSVPA"
    one = _coded(q)[:-3]
    for k in range(3):
        mid = "GCC"[:k] + site[:12] + "GT" + site[12:]
        mid += "GCC"[:(3 - len(mid)) % 3]
        r = _annotate(page, _filler(300, 6351) + one + mid + one + "TAA" + _filler(300, 6352))
        assert "genbank" in r and all("ins" in p["label"] for p in r["parts"] if p["slug"].startswith("tetO")), r["parts"]


@engine
def test_nothing_behind_the_last_cas12a_repeat(page):
    rep, one = _part("LbCas12a_direct_repeat"), "ATTTCCCAGCATGCCCTGCGAGG"
    r = _annotate(page, _filler(300, 6375) + _part("hU6") + rep + one + rep + "CGAGTTTTCTTTTTGTTTCTCGAG" + _part("SV40_PA_terminator") + _filler(300, 6376))
    guides = [f["label"] for f in r["parts"] + r.get("edits", []) if str(f.get("label", "")).startswith("guide: ")]
    assert "CGAGTTTTC" not in r["genbank"].replace(" ", "").split("ORIGIN")[0] and one in r["genbank"], guides


@engine
def test_a_t7_promoter_with_only_genes_read_away_from_it(page):
    away = (_part("CAG_promoter") + _coded(_part("sfGFP")))[::-1].translate(str.maketrans("ACGT", "TGCA"))
    r = _annotate(page, _filler(300, 6377) + _part("PT7") + _part("lacO") + _part("T7_g10_leader_NcoI") + _filler(200, 6378) + away + _filler(200, 6379) + _part("T7_terminator") + _filler(300, 6380))
    assert not any("T7 RNA polymerase" in f["title"] for f in r["insights"]["findings"])


@engine
def test_the_last_guide_of_a_cas12a_array(page):
    rep, trna = _part("LbCas12a_direct_repeat"), "GGCTCGTTGGTCTAGGGGTATGATTCTCGCTTAGGGTGCGAGAGGTCCCGGGTTCAAATCCCGGACGAGCCC"
    s = _filler(300, 6431) + _part("hU6") + rep + "CTGACTGCTCACTAGATGTTGAA" + rep + "CTAGGACCAGCCTGAGAGAGTTG" + trna + "TTTTTTT" + _filler(300, 6432)
    assert sum(f["label"].startswith("guide: ") for f in _annotate(page, s)["molecule"]["features"]) == 2


@engine
def test_the_two_parts_of_a_sensor_are_no_split_protein(page):
    gene, q = _coded(_part("mApple").rstrip("*")), _part("mApple").rstrip("*")
    codon = dict(A="GCG", R="CGT", N="AAT", D="GAT", C="TGT", Q="CAA", E="GAA", G="GGA", H="CAT", I="ATA", L="TTA", K="AAA",
                 M="ATG", F="TTT", P="CCA", S="TCA", T="ACA", W="TGG", Y="TAT", V="GTA")
    first = "".join(codon[x] for i, x in enumerate(q[:150]) if i % 23 != 22)          # as sensors have it: other codons, a few changes
    r = _annotate(page, _filler(3000, 9109) + "ATG" + gene[3 * 171:].removesuffix("TAA") + "GGTGGCACCGGCGGCAGC" + first + "TAA" + _filler(3000, 9110))
    assert not [f for f in r["insights"]["findings"] if "BiFC" in f["text"]]


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_attl5_is_not_attl4_with_a_change(page):
    site = _part("Gateway_attL5")
    r = _annotate(page, _filler(3000, 9111) + site[:54] + "a".upper() + site[55:] + _filler(1000, 9112))
    names = [p["label"] for p in r["parts"] if "attL" in p["label"]]
    assert names and all("attL5" in x for x in names), " | ".join(names)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_half_of_attp_and_half_of_attb_are_one_joined_site(page, flip):
    p, b = _part("Bxb1_attP"), _part("Bxb1_attB")
    core = max((p[i:i + n] for n in range(4, 13) for i in range(len(p) - n) if p[i:i + n] in b), key=len)
    s = p[:p.index(core)] + b[b.index(core):]
    titles = [f["title"] for f in _annotate(page, _turned(_filler(500, 6321) + s + _filler(500, 6322), flip))["insights"]["findings"]]
    assert "A Bxb1 attL or attR site" in titles, titles
    titles = [f["title"] for f in _annotate(page, _filler(500, 6321) + p + _filler(500, 6322) + b + _filler(300, 6323))["insights"]["findings"]]
    assert not any("attL or attR" in t for t in titles), titles


@engine
def test_a_lacz_alpha_with_another_cloning_site_lacks_nothing(page):
    q = _part("lacZ_alpha").rstrip("*")
    r = _annotate(page, _part("Plac") + _filler(30, 6361) + "ATGACC" + _coded("YD" + q[2:18] + q[27:]) + "GGCGCCTGA" + _filler(300, 6362))
    assert any("lacZ" in p["label"] for p in r["parts"]) and not any("without residues" in f["title"] for f in r["insights"]["findings"]), [p["label"] for p in r["parts"]]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_row_of_ggggs_is_a_linker(page, flip):
    unit, gap = "GGTGGCGGAGGTAGC", ("GGAGGAGGTTCA", "GGCGGTGGATCT", "GGAGGTGGCTCT")
    link = unit + "".join(g + unit for g in gap)
    told, _ = _say(page, _turned(_filler(300, 6441) + _coded(_changed("EGFP")) + link + _coded(_changed("mCherry")) + "TAA" + _filler(300, 6444), flip))
    assert "A linker of glycines and serines" in told, told
    assert not any("bases stand here" in t for t in told), told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_guide_rna_of_tnpb_is_no_piece_of_its_gene(page, flip):
    gene, rna = _part("TnpB_ISDra2"), _part("reRNA_scaffold_ISDra2")
    s = _filler(300, 6521) + _coded(gene[335:373])[:-1] + rna + _filler(300, 6523)       # the RNA starts in codon 373 of the gene
    _, labels = _say(page, _turned(s, flip))
    assert any("reRNA" in x for x in labels) and not any("TnpB" in x for x in labels), labels


@engine
def test_tet_operators_a_little_apart_are_one_row(page):
    op = _part("tetO2")
    s = _filler(300, 6611) + (op + "A" * 3 + _filler(14, 6612)) * 2 + _filler(55, 6613) + (op + "C" + _filler(27, 6614)) * 4 + _filler(300, 6615)
    told = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if "Tet operators" in f["title"]]
    assert told and told[0].startswith("A row of 6 "), told


@engine
def test_the_heat_shock_promoter_is_named_for_the_gene_it_drives(page):
    s = _filler(400, 2721) + _part("hsp-16_41_promoter") + "ATG" + _coded(_protein(150, 2722)) + _filler(500, 2723)
    labels = [p["label"] for p in _annotate(page, s)["parts"]]
    assert any(x.startswith("hsp-16.41 promoter") for x in labels) and not any(x.startswith("hsp-16.2 ") for x in labels)


@engine
def test_the_other_form_of_a_gateway_site_keeps_its_number(page):
    """The ORFeome form of attL2 is as far from attL2 as from the ORFeome form of attL1."""
    r = _annotate(page, _filler(300, 2311) + _part("Gateway_attL2_ORFeome") + _filler(300, 2312))
    assert [f["label"] for f in r["molecule"]["features"] if "att" in f["label"] and not f.get("parent")] == ["Gateway attL2 (ORFeome)"]
