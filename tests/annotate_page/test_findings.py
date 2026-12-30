"""Differences, pieces, repeats, origins, copy numbers, and page insights."""

import json
import re

import pytest

from helpers import EXAMPLE, PUC19, ROOT, _amp, _annotate, _behind_stops, _changed, _coded, _filler, _part, _protein, _say, _titles, _turned, engine


@engine
def test_an_intact_plasmid_gets_no_warning(page):
    x = _annotate(page, PUC19)["insights"]
    assert x["profile"]["markers"] == ["AmpR"] and len(x["profile"]["origins"]) == 1
    assert not [f for f in x["findings"] if f["tone"] == "check"]


@engine
def test_a_base_change_in_a_gene_is_reported_with_its_residue(page):
    from Bio.Seq import Seq
    a, b = _amp(page)
    cds = str(Seq(PUC19[a:b]).reverse_complement())
    i = 100 * 3
    assert cds[i:i + 3] != "TGG"
    changed = cds[:i] + "TGG" + cds[i + 3:]
    x = _annotate(page, PUC19[:a] + str(Seq(changed).reverse_complement()) + PUC19[b:])["insights"]
    f = next(f for f in x["findings"] if f["kind"] == "difference")
    assert "V103W" in f["text"] and "it is residue 101" in f["text"] and not f["minor"] and f["slug"] == "blaTEM-116"


@engine
def test_a_piece_shared_by_relatives_says_so(page):
    from findings import also_in
    assert any("ori" in n for n in also_in("pUC_ori", 1, 400, page._cards, page._seqs))
    fake = {"A": ("", "MKLVINGTLLKLVINGTLLKL"), "B": ("", "XXVINGTLLKLVINGTLLKLXX")}
    assert also_in("A", 10, 63, {}, fake) == ["B"]
    assert also_in("A", 1, 63, {}, fake) == []


@engine
@pytest.mark.parametrize("strand", [1, -1])
def test_an_exact_protein_is_not_named_as_a_piece_of_its_relative(page, strand):
    s = _filler(300, 2741) + _coded(_part("EGFP")) + "TAA" + _filler(300, 2742)
    s = s if strand == 1 else s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    slugs = {p["slug"] for p in _annotate(page, s)["parts"]}
    assert "EGFP" in slugs and not any("sfGFP" in x or "cpEGFP" in x for x in slugs)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_an_exact_dna_part_is_not_named_as_a_piece_of_a_longer_form(page, flip):
    """The pcDNA3 f1 origin is a part of its own, not "f1 ori (1-429)"."""
    ori = json.loads(next(ROOT.glob("parts/*/f1_ori_pcDNA3.json")).read_text(encoding="utf-8"))["sequence"]
    rec, _, _ = page.read_input(("TTGACCTAGGCATCAGTACC" * 3 + ori + "GGATCTTACGCATTGCACTA" * 3).encode(), "")
    rec.annotations["topology"] = "linear"
    if flip:
        rec = rec.reverse_complement(annotations=True, id=True, name=True, description=True)
    page.annotate_from_library(rec, page._catalog)
    slugs = {page._part_slug(f) for f in rec.features}
    assert "f1_ori_pcDNA3" in slugs and "f1_ori" not in slugs


def test_a_copy_number_is_shown_only_where_it_was_measured_for_such_a_plasmid(monkeypatch):
    import facts
    from facts import profile
    from types import SimpleNamespace as NS
    m = {"copies": "15-20", "unit": "per cell", "plasmid": "pA", "host": "E. coli", "condition": "", "without": [], "url": "u"}
    cards = {"o": {"name": "o", "feature_type": "rep_origin", "hosts": ["e_coli"],
                   "copies": [{**m, "with": ["rop"]}, {**m, "copies": "60", "with": [], "without": ["rop"]}]},
             "rop": {"name": "rop", "feature_type": "CDS"}}
    monkeypatch.setattr(facts, "top_parts", lambda rec: rec)
    monkeypatch.setattr(facts, "is_piece_of_part", lambda f, cards: False)
    monkeypatch.setattr(facts, "slug_of", lambda f: f.slug)
    monkeypatch.setattr(facts, "is_minor", lambda f: False)
    monkeypatch.setattr(facts, "_label", lambda f: f.slug)
    got = lambda *slugs: [c["copies"] for c in profile([NS(slug=s) for s in slugs], cards)["copies"]]
    assert got("o", "rop") == ["15-20"] and got("o") == ["60"]


@engine
def test_an_undetermined_base_is_not_a_mutation(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:]).upper()
    f = next(p for p in _annotate(page, puc)["parts"] if p["slug"].startswith("bla"))
    at = f["start"] + 400
    for n in (1, 30):
        r = _annotate(page, puc[:at] + "N" * n + puc[at + n:])
        assert not re.search(r"\d+X", json.dumps(r["insights"]["findings"])), n


@engine
def test_an_unpublished_change_is_still_called_a_change(page):
    r = _annotate(page, _part("CMV") + _filler(40, 95) + _coded(_changed("YFP", "K167W")) + _filler(300, 96))
    assert any(f["title"] == "YFP with 1 residue change" for f in r["insights"]["findings"])


@engine
@pytest.mark.parametrize("turned", (False, True))
def test_a_protein_in_front_of_a_gene_with_its_own_start_is_told(page, turned):
    """A signal peptide ahead of EGFP, or a cloned protein, starts at the ATG somebody put a Kozak sequence before."""
    from Bio.Seq import Seq
    front = _coded("MRCALALSALLLLLSTPPLLPS")[:-3]
    for kozak, told in (("GCCACC", True), ("GTTGTT", False)):
        dna = _filler(400, 6411) + "TAA" + kozak + front + _coded(_part("EGFP")) + _filler(400, 6412)
        r = _annotate(page, str(Seq(dna).reverse_complement()) if turned else dna)
        hits = [f for f in r["insights"]["findings"] if f["kind"] == "kozak_start"]
        assert bool(hits) == told, r["insights"]["findings"]
        if told:
            at = len(dna) + 1 - 410 if turned else 410
            assert hits[0]["title"] == "22 more residues in front of EGFP" and f"at {at:,}," in hits[0]["text"] and not hits[0]["minor"], hits


@engine
def test_a_distant_origin_does_not_get_the_name_and_copy_number_of_another(page):
    import random
    rng, s = random.Random(5), list(_part("p15A"))
    for i in rng.sample(range(len(s)), len(s) // 14):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    r = _annotate(page, _filler(300, 223) + "".join(s) + _filler(300, 224))
    p = r["insights"]["profile"]
    assert not p["copies"] and all(o.startswith("an origin related to") for o in p["origins"])


@engine
def test_the_last_residue_of_a_fused_protein_is_no_mutation(page):
    q = _changed("HygR")
    fused = _filler(300, 264) + "ATG" + _coded(q[1:-1] + "D" + "GSGSGS" + _changed("EGFP")) + _filler(300, 265)
    assert not any(f["slug"] == "HygR" and f["kind"] == "difference" for f in _annotate(page, fused)["insights"]["findings"])


@engine
def test_two_copies_of_one_piece_count_once(page):
    dna = _part("WPRE")
    r = _annotate(page, _filler(300, 266) + dna[:250] + _filler(400, 267) + dna[:240] + _filler(300, 268))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "piece" and "the same part of" in f["title"])
    assert "42%" in f["text"]


@engine
def test_a_long_piece_is_named_for_the_part_that_has_its_residues(page):
    q = _changed("mEGFP").rstrip("*")
    r = _annotate(page, _filler(300, 361) + "ATG" + _coded(q[1:225])[:-3] + "GGTGGTTCTGGTGGTTCTGGTTAA" + _filler(300, 362))
    assert {p["slug"] for p in r["parts"] if "GFP" in p["slug"] or "Emerald" in p["slug"]} <= {"mEGFP", "EGFP"}


@engine
def test_a_modified_cas9_is_still_told_to_be_a_nickase(page):
    q = _changed("cas9", "D10A").rstrip("*")
    q = q[:1100] + "GSGSGSWWNPQRSTVHIKLACDEGS" + q[1130:]
    labels = [f["label"] for f in _annotate(page, _filler(300, 481) + _coded(q) + _filler(300, 482))["molecule"]["features"]]
    assert any(x.startswith("nCas9") for x in labels), labels


@engine
def test_a_piece_of_a_protein_is_told_in_residues(page):
    prot = _changed("lacZalpha")
    r = _annotate(page, _filler(300, 785) + _coded(prot)[18:177] + _filler(300, 786))
    assert any("encode residues 7–59 of the 60 of" in f["text"] or "residues in a row" in f["text"] for f in r["insights"]["findings"])


@engine
def test_a_piece_of_a_gene_says_which_residues_differ(page):
    head = _changed("lacI", "Y17G", "Q18K", "Q54A")[:61]
    texts = [f["text"] for f in _annotate(page, _filler(300, 871) + _coded(head)[:183] + _filler(300, 872))["insights"]["findings"] if f["slug"] == "lacI"]
    assert texts and "Y17G, Q18K and Q54A" in texts[0], texts


@engine
def test_a_circle_without_an_origin_says_so(page):
    told = lambda s: any(f["kind"] == "no_origin" for f in _annotate(page, s)["insights"]["findings"])
    assert told(_filler(2500, 971)) and not told(_filler(1500, 972) + _part("p15A"))


@engine
def test_every_change_of_a_gene_is_counted_the_last_one_too(page):
    q = _changed("HygR")
    r = _annotate(page, _filler(300, 981) + _coded(_changed("HygR", "A95T")[:-1] + ("K" if q[-1] != "K" else "E")) + _filler(900, 982))
    assert any(f["title"].endswith("with 2 residue changes") for f in r["insights"]["findings"])


@engine
def test_ends_missing_from_a_part_with_changes_are_told(page):
    s = _part("CaMV_polyA_signal")
    s = s[:60] + ("A" if s[60] != "A" else "C") + s[61:-15]
    r = _annotate(page, _filler(300, 992) + s + _filler(900, 993))
    assert any("without its last" in f["title"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_an_origin_whose_core_is_whole_is_an_origin(page):
    r = _annotate(page, _filler(300, 997) + _part("R6Kgamma_ori")[4:317] + _filler(1800, 998))
    assert r["insights"]["profile"]["origins"]
    r = _annotate(page, _filler(300, 997) + _part("R6Kgamma_ori")[100:317] + _filler(1800, 998))
    assert not r["insights"]["profile"]["origins"]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_piece_of_a_gene_goes_as_far_as_its_match(page, flip):
    q = _part("TurboID")
    s = _part("pUC_ori") + _filler(300, 2111) + "ATG" + _coded(q[:140]) + "TGA" + _filler(300, 2112)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "piece" and "Turbo" in f["title"]]
    assert f and "These 420 bp encode residues 1\u2013140 of the 319" in f[0]["text"], f


@engine
def test_a_recoded_relative_of_a_protein_is_one_gene_and_not_a_piece(page):
    # one residue in ten changed, evenly, and codons of its own
    gfp = _part("GFP")
    from Bio.Seq import Seq
    prot = str(Seq(gfp).translate()).rstrip("*") if set(gfp) <= set("ACGT") else gfp
    other = "".join("K" if i % 11 == 5 and x not in "MKGPC" and i < 215 else x for i, x in enumerate(prot))
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2451) + _coded(other) + _filler(400, 2452))
    assert not any(f["kind"] == "piece" and "GFP" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_protein_whose_changes_stand_together_near_its_end_is_named(page, flip):
    lov = _part("AsLOV2")
    other = lov[:124] + "A" + lov[125:128] + "A" + lov[129:134] + "E" + lov[135:140] + "M" + lov[141:]
    from Bio.Seq import Seq
    s = _part("pUC_ori") + _filler(400, 2461) + _coded(_part("mCherry"))[:-3] + _coded("GSGSGS")[-21:-3] + _coded(other) + _filler(400, 2462)
    r = _annotate(page, str(Seq(s).reverse_complement()) if flip else s)
    assert "AsLOV2" in {x["slug"] for x in r["parts"]}, r["parts"]


def test_changes_packed_at_the_end_of_a_match_are_no_changes():
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from findings import _changes_of_piece
    q = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"
    here = q[:40] + "WWWWWW"
    codon = {"M": "ATG", "K": "AAA", "T": "ACC", "A": "GCG", "Y": "TAT", "I": "ATT", "Q": "CAG", "R": "CGT", "S": "AGC", "F": "TTT", "V": "GTG", "H": "CAT",
             "L": "CTG", "E": "GAA", "G": "GGC", "P": "CCG", "D": "GAT", "N": "AAC", "W": "TGG"}
    seq = "".join(codon[x] for x in here)
    f = SeqFeature(SimpleLocation(0, len(seq), 1), type="misc_feature")
    assert _changes_of_piece(f, 1, len(seq), ("", q), SeqRecord(Seq(seq))) == "other residues from 41 on"


def test_the_share_of_equal_residues_counts_past_a_gap():
    from record import same_share
    a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"
    assert abs(same_share(a, a[:30] + a[33:]) - 57 / 60) < 1e-9


@engine
def test_a_few_bases_gone_at_the_other_end_are_told_too(page):
    whole = _part("maize_Ubi-1_promoter")       # one filler base in front happens to fit
    r = _annotate(page, _filler(400, 2551) + whole[5:-21] + _filler(400, 2552))
    assert any("without its first 4 bases and its last 21 bases" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_single_change_near_the_end_is_named(page):
    ch1 = _part("IgG1_CH1_human")
    assert ch1[96] == "K"
    s = _filler(400, 2594) + "ATG" + _coded(ch1[:96] + "R" + ch1[97:] + "EPKSCDKTHTCPPCPAPELLGG") + _filler(400, 2595)
    found = _annotate(page, s)["insights"]["findings"]
    assert not any("ends in another way" in f["title"] for f in found)


@engine
def test_the_end_of_an_origin_that_stands_beside_it_is_not_lacking(page):
    d = list(_part("pRE8424_ori"))
    for i in range(20, len(d), 40):
        d[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}[d[i]]
    d = "".join(d)
    s = _filler(300, 2696) + d[:-84] + d[-430:] + _filler(300, 2697)
    assert not any("lacks its last" in f["text"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_the_far_end_of_a_promoter_with_its_middle_missing_is_told(page):
    d = _part("maize_Ubi-1_promoter")
    s = _filler(300, 2701) + d[:1232] + d[1722:] + _filler(300, 2702)
    r = _annotate(page, s)["insights"]["findings"]
    assert any("Ubi-1" in f["title"] and re.search("48[0-9] bp between them are missing", f["text"]) for f in r), [(f["title"], f["text"]) for f in r]


@engine
def test_an_end_behind_an_insertion_is_not_lacking(page):
    d = _part("maize_Ubi-1_promoter")
    told = lambda s: [f["title"] for f in _annotate(page, s)["insights"]["findings"] if "Ubi-1" in f["title"]]
    assert not any("without its last" in t for t in told(_filler(300, 2721) + d[:-80] + _filler(150, 2722) + d[-80:] + _filler(300, 2723)))
    assert any("without its last" in t for t in told(_filler(300, 2721) + d[:-80] + _filler(600, 2724)))


@engine
def test_the_lower_copy_number_is_not_told_beside_a_stronger_origin(page):
    both = _annotate(page, _part("pUC_ori") + _filler(500, 2811) + _part("pBBR1_oriV") + _filler(200, 2812) + _coded(_part("pBBR1_Rep")) + "TAA" + _filler(300, 2813))["insights"]["profile"]
    assert len(both["origins"]) == 2 and [c["slug"] for c in both["copies"]] == ["pUC_ori"], both


@engine
def test_a_piece_of_a_protein_reaches_as_far_as_its_residues_match(page):
    from record import top_parts  # noqa: F401  (the page's modules are importable here)
    r = _annotate(page, _part("pUC_ori") + _filler(500, 2921) + "TAA" + _coded(_part("TetA")[200:]) + "TAA" + _filler(500, 2922))
    f = next(f for f in r["insights"]["findings"] if f["slug"] == "TetA")
    assert "601–" in f["text"] and "other codons" not in f["text"], f


@engine
def test_undetermined_bases_are_no_change(page):
    p = _part("pUC_ori")
    r = _annotate(page, p[:300] + "N" + p[300:] + _filler(900, 2931))
    assert not any("ins" in f["text"] for f in r["insights"]["findings"] if f["slug"] == "pUC_ori")


@engine
def test_a_row_of_short_sites_is_told(page):
    site = _filler(20, 3001)
    row = "".join(site + _filler(4, 3010 + i) for i in range(4))
    finds = lambda s: [f for f in _annotate(page, _part("pUC_ori") + _filler(80, 3002) + s + _filler(70, 3003))["insights"]["findings"] if f["kind"] == "repeat"]
    told = finds(row)
    assert len(told) == 1 and "stand here 4 times" in told[0]["title"] and site in told[0]["text"], told
    assert not finds(_filler(96, 3004))


@engine
def test_the_last_site_of_a_row_is_counted(page):
    """Two sites in each longer repeat, and the last one beside it: found through the longer repeat, counted by the site."""
    site, x, y = "AGAGTGAGGAC", "TACCTATAGAAGTAAC", "ATTCGTATGCATGCAAT"      # unlike at both ends
    row = "".join(site + x + site + y for _ in range(4))[:-17] + "G" + _filler(16, 3007)
    text = _part("pUC_ori") + _filler(80, 3002) + row + _filler(70, 3003)
    told = [f for f in _annotate(page, text)["insights"]["findings"] if f["kind"] == "repeat"]
    assert len(told) == 1 and "stand here 8 times" in told[0]["title"], told
    assert text[told[0]["start"] - 1:told[0]["end"]].count(site) == 8


@engine
def test_a_base_that_differs_at_the_end_of_a_site_is_counted(page):
    q = _part("Gateway_attR2")
    swap = {"A": "G", "G": "A", "C": "T", "T": "C"}
    copy = swap[q[0]] + q[1:36] + swap[q[36]] + q[37:]
    found = [f for f in _annotate(page, _part("pUC_ori") + _filler(300, 3411) + copy + _filler(300, 3412))["insights"]["findings"] if f["slug"] == "Gateway_attR2"]
    assert found and "with 2 base changes" in found[0]["title"], found


@engine
def test_the_same_protein_behind_other_residues_is_no_relative(page):
    q = _part("lacZalpha").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3951) + _coded("MVLRESLA" + q[8:]) + _filler(300, 3952))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "lacZalpha" and f["kind"] == "difference"]
    assert not any("relative" in f["title"] for f in told), told
    assert not any("a relative" in p["label"] for p in r["parts"]), r["parts"]


@engine
def test_an_origin_in_two_pieces_keeps_its_ranges(page):
    r = _annotate(page, _filler(300, 3961) + _part("CloDF13_ori")[:83] + _filler(300, 3963) + _part("CloDF13_ori")[42:] + _filler(300, 3962) + _coded(_part("aadA")))
    label = max((p for p in r["parts"] if p["slug"] == "CloDF13_ori"), key=lambda p: p["end"] - p["start"])["label"]
    assert re.search(r"4[23]-630", label), label


@engine
def test_an_intact_relative_is_not_in_pieces(page):
    import random
    rnd, q = random.Random(4041), list(_part("AAV-PHP_eB_cap").rstrip("*"))
    for i in range(130, len(q)):
        if not 280 <= i < 310 and rnd.random() < 0.5:
            q[i] = rnd.choice("ADEGKLNQSTV")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4042) + _coded("".join(q)) + _filler(300, 4043))
    titles = [f["title"] for f in r["insights"]["findings"] if "cap" in f["title"]]
    assert titles and not any("in two stretches" in t for t in titles), titles


@engine
def test_the_table_says_what_is_not_the_same_to_the_base(page):
    end, rre = _part("Tn5_inside_end"), _part("HIV-1_RRE_env_fragment")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4091) + end[:-1] + "C" + _filler(300, 4092) + rre[:784] + _filler(300, 4093))
    said = {p["slug"]: p["unlike"] for p in r["parts"]}
    assert said["pUC_ori"] == "" and said["Tn5_inside_end"] == "t19c" and said["HIV-1_RRE_env_fragment"] == "its bases 1–784 of 858", said


@engine
def test_a_difference_is_counted_once(page):
    d = _part("HSV_TK_polyA_region")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5061) + d[:85] + "G" + d[85:-1] + ("A" if d[-1] != "A" else "C") + _filler(300, 5062))
    told = [f for f in r["insights"]["findings"] if f.get("slug") == "HSV_TK_polyA_region"]
    assert told and all("1 difference" not in f["title"] or "more base" not in f["text"] for f in told), told


@engine
def test_a_piece_goes_on_past_one_other_residue(page):
    q = _part("SYFP2").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5081) + _coded(q[:224] + "L" + q[225:229] + _protein(30, 5082)) + _filler(300, 5083))
    assert not any("last 45 bases" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_piece_of_a_gene_across_the_numbering_start_is_one(page, flip):
    piece = _coded(_changed("TetA"))[3 * 97:3 * 190]
    before = _filler(300, 2721)
    whole = _part("pUC_ori") + before + piece + _filler(600, 2722)
    pieces = lambda s: [x for x in _annotate(page, s)["parts"] if x["slug"] == "TetA"]
    plain = pieces(_turned(whole, flip))
    cut = pieces(_turned(whole, flip, whole.index(piece) + 100))
    assert len(plain) == len(cut) == 1 and plain[0]["label"] == cut[0]["label"] and cut[0]["start"] > cut[0]["end"]


@pytest.mark.xfail(reason="seqmake's engine: changes in the last residues are not listed", strict=False)
@engine
@pytest.mark.parametrize("slug,at,new,name", [("CRY2PHR", 490, "G", "CRY2olig"), ("ChR2", 132, "C", "CatCh"), ("rep_pSC101", 93, "R", "240 per cell")])
def test_a_change_with_a_name_is_told_with_it(page, slug, at, new, name):
    q = _part(slug)
    r = _annotate(page, _filler(300, 6261) + _coded(q[:at - 1] + new + q[at:]) + "TAA" + _filler(300, 6262))
    assert any(name in f["text"] and f.get("source") for f in r["insights"]["findings"] if f["slug"] == slug)


@engine
def test_the_smallest_unit_of_a_row_is_counted(page):
    s = _filler(400, 6271) + "AATTAGAGTGAGGACGATCGGAGTGAGGAAAATTAGAGTGAGGACGATCGGAGTGAGGATAATTAGAGTGAGGACGATC" + _filler(400, 6272)
    assert "The same 9 bases stand here 5 times" in _titles(_annotate(page, s))


@engine
@pytest.mark.parametrize("slug,changes,name", [("IgG1_Fc_human", ((45, "A"), (109, "A")), "DAPA"), ("MS2_coat_protein", ((76, "E"), (82, "G")), "A81G"),
                                               ("luc_plus", ((188, "Q"), (261, "Q")), "FlucDM")])
def test_two_changes_with_one_name(page, slug, changes, name):
    q = list(_part(slug))
    for at, new in changes:
        q[at - 1] = new
    r = _annotate(page, _filler(300, 6341) + _coded("".join(q)) + _filler(300, 6342))
    assert any(name in f["text"] and f.get("source") for f in r["insights"]["findings"] if f["slug"] == slug)


@engine
def test_a_protein_with_changes_near_its_ends_is_whole(page):
    q = list(_part("TagBFP"))
    for at, new in ((6, "R"), (11, "I"), (41, "I"), (86, "Q")):
        q[at - 1] = new
    r = _annotate(page, _filler(300, 6371) + _coded("".join(q)) + _filler(300, 6372))
    assert any(p["slug"] == "TagBFP" and all(t in p["label"] for t in ("K6R", "M11I", "M41I", "E86Q")) for p in r["parts"]), r["parts"]


@engine
def test_undetermined_residues_are_no_differences(page):
    gene = _coded(_part("EBNA1").rstrip("*"))
    for i in range(300, 1800, 45):
        gene = gene[:i] + "NNN" + gene[i + 3:]
    r = _annotate(page, _filler(1500, 9120) + gene + _filler(1500, 9121))
    assert not [f for f in r["insights"]["findings"] if "nother form" in f["title"]]


@engine
def test_unclear_letters_are_told(page):
    gene, orip = _coded(_part("EBNA1").rstrip("*")), _part("oriP")
    r = lambda g: _annotate(page, _filler(1500, 9130) + orip + _filler(300, 9131) + g + _filler(1500, 9132))["insights"]["findings"]
    stop = gene[:798] + "TGA" + gene[801:]
    cut = r(stop)
    assert not any("unclear" in f["text"] for f in cut)
    unread = r(stop[:900] + "N" + stop[901:930] + "N" + stop[931:])
    assert any("2 unclear letters" in f["text"] and not f["minor"] for f in unread if f["slug"] == "EBNA1"), unread


@engine
def test_a_gene_with_its_own_promoter_behind_a_stop_does_not_wait_for_cre(page):
    titles = [f["title"] for f in _annotate(page, _behind_stops("", "loxP", _part("PSV40") + _filler(20, 6211)))["insights"]["findings"]]
    assert not any("stop in front of" in t or "switches" in t for t in titles), titles


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_with_one_codon_changed_is_one_piece(page, flip):
    q = _changed("CmR")
    s = _filler(400, 6411) + "ATG" + _coded(q[4:131] + "W" + q[132:214]) + "TAA" + _filler(400, 6412)
    _, labels = _say(page, _turned(s, flip))
    assert len([x for x in labels if "catA1" in x]) == 1, labels


@engine
def test_bases_missing_inside_a_promoter_are_counted(page):
    q = _part("mPGK_promoter")
    told, _ = _say(page, _filler(300, 6431) + q[82:339] + q[386:] + _filler(300, 6432))
    text = " ".join(told.values())
    assert "missing inside" in text and "One base differs" not in text, told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_repressor_with_a_domain_in_the_middle_is_not_in_two_parts(page, flip):
    q = _changed("araC")
    told, labels = _say(page, _turned(_filler(300, 6511) + "ATG" + _coded(q[1:145] + _protein(140, 6512) + q[169:]) + "TAA" + _filler(300, 6513), flip))
    assert not any("two parts" in t for t in told) and any("araC" in x for x in labels), told


@engine
def test_a_named_change_is_marked_only_where_the_copy_has_it(page):
    prot = _part("mCerulean")
    k = next(i for i in range(147, 150) if prot[i] == "D")
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(400, 2615) + _coded(p) + _filler(400, 2616))["molecule"]["features"]]
    own = "D148 (H in CFP)"
    assert own in labels(prot), labels(prot)
    assert own not in labels(prot[:k] + "G" + prot[k + 1:])


@engine
def test_a_shortened_promoter_is_told_though_an_origin_lies_in_it(page):
    q = _part("PSV40")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 2321) + q[61:136] + "G" + q[137:] + _filler(300, 2322))
    assert any("without its first 61 bases" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_base_put_in_or_left_out_is_told_in_words(page):
    ires = _part("EMCV_IRES")
    def told(s):
        r = _annotate(page, _filler(300, 81) + s + _filler(300, 82))
        return " ".join(f["text"] for f in r["insights"]["findings"] if f["slug"] == "EMCV_IRES")
    assert "Your copy has an extra A after base 32." in told(ires[:32] + "A" + ires[32:])
    assert "Your copy lacks base " in told(ires[:100] + ires[101:])
    assert "Your copy carries " in told(ires[:100] + {"A": "C", "C": "A", "G": "T", "T": "G"}[ires[100]] + ires[101:])


@engine
def test_what_is_left_of_a_shortened_part(page):
    def left(s, slug):
        return [p["left"] for p in _annotate(page, _filler(300, 91) + s + _filler(300, 92))["parts"] if p["slug"] == slug]
    ires, egfp = _part("EMCV_IRES"), _coded(_part("EGFP").rstrip("*"))
    n = len(ires)
    assert left(ires, "EMCV_IRES") == [None]
    assert left(ires[100:], "EMCV_IRES") == [{"percent": 100 * (n - 100) // n, "from": 101, "to": n, "of": n, "unit": "bases"}]
    got = left(egfp[300:600], "EGFP")
    assert len(got) == 1 and got[0]["unit"] == "residues" and got[0]["from"] >= 101 and got[0]["to"] <= 200 and got[0]["of"] == 239, got


@engine
def test_residues_put_in_or_left_out_are_not_called_bases(page):
    q = _part("EGFP").rstrip("*")
    def told(p):
        return " ".join(f["text"] for f in _annotate(page, _filler(300, 95) + _coded(p) + _filler(300, 96))["insights"]["findings"] if f["slug"] == "EGFP")
    # numbered as papers do, without the valine behind the first Met
    assert "Your copy has the extra residues GA after residue 99." in told(q[:100] + "GA" + q[100:])
    assert "Your copy lacks residues 100\u2013102." in told(q[:100] + q[103:])
    assert f"Your copy lacks residue {q[100]}100." in told(q[:100] + q[101:])
