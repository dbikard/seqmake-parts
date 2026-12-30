"""Naming relatives, defined variants, chromophores, fusions, and promoters."""

import json
import re

import pytest

import build_site
from helpers import EXAMPLE, ROOT, WAITS, _amp, _annotate, _changed, _coded, _filler, _part, _protein, _turned, engine


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_a_known_form_is_named_and_not_called_a_finding(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    # lac with the two changes of lacUV5, operator and all, is drawn as lacUV5
    lac, uv5 = _part("Plac"), _part("PlacUV5")
    assert lac[30:] and uv5 != lac[:30]
    r = _annotate(page, _filler(300, 51) + uv5 + lac[30:] + _filler(300, 52))
    drawn = {f["label"]: f for f in r["molecule"]["features"]}
    assert "PlacUV5" in drawn and not any(k.startswith("Plac (") for k in drawn)
    assert "lacO" in drawn and any(p["slug"] == "PlacUV5" for p in r["parts"])
    assert not r["insights"]["findings"]
    # a protein form with a sourced note keeps its plain name; the note stays behind the toggle
    from Bio.Seq import Seq
    a = _amp(page)
    dna = str(Seq(puc[slice(*a)]).reverse_complement())      # TEM-116: V82I and A182V of TEM-1
    tem181 = dna[:243] + "GTT" + dna[246:]
    assert str(Seq(tem181).translate())[81] == "V"
    r = _annotate(page, _filler(300, 53) + tem181 + _filler(300, 54))
    assert "blaTEM-181" in {f["label"] for f in r["molecule"]["features"]} and not r["insights"]["findings"]
    only82 = dna[:543] + "GCT" + dna[546:]
    r = _annotate(page, _filler(300, 53) + only82 + _filler(300, 54))
    assert "blaTEM-1" in {f["label"] for f in r["molecule"]["features"]}
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "difference")
    assert f["minor"] and "TEM-116" in f["text"] and f["url"].startswith("https://")


@engine
@pytest.mark.parametrize("prot, name", [
    (lambda: _changed("YFP", "A207K"), "mEYFP"),
    (lambda: _changed("YFP", "L69V", "K80R", "Q81R"), "Topaz"),
])
def test_a_published_relative_gets_its_own_name(page, prot, name):
    r = _annotate(page, _part("CMV") + _filler(40, 91) + _coded(prot()) + _filler(300, 92))
    assert name in {f["label"] for f in r["molecule"]["features"]}
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert f["title"].startswith(name + ",") and f["url"].startswith("https://www.fpbase.org/") and f["minor"]
    assert not any("residue change" in f["title"] for f in r["insights"]["findings"])


def test_named_proteins_fit_the_parts_they_are_written_against():
    for name, p in json.loads((ROOT / "named_proteins.json").read_text())["proteins"].items():
        _changed(p["part"], *p["changes"])
        assert p["url"].startswith("https://www.fpbase.org/protein/"), name


@engine
def test_yeast_markers_are_named(page):
    p = _annotate(page, _part("pUC_ori") + _part("Pbla") + _coded(_changed("bla")) + _filler(200, 97) + _part("PURA3") + _coded(_changed("URA3")) + _filler(200, 98))["insights"]["profile"]
    assert p["markers"] == ["AmpR", "URA3"]


@engine
def test_half_a_fluorescent_protein_is_called_that(page):
    half = _changed("YFP")[:155]
    r = _annotate(page, _part("CMV") + _filler(40, 102) + _coded(half + "GGGSGGGS") + _filler(300, 103))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "piece")
    assert f["title"].startswith("The first part of ") and "BiFC" in f["text"] and f["url"]


@engine
def test_a_relative_that_lost_its_first_codons_still_gets_its_name(page):
    gene = _coded(_changed("GFP", "A65G", "L68V"))
    r = _annotate(page, _filler(300, 141) + "ATGCGTATGCGT" + gene[6:] + _filler(300, 142))
    assert any(f["label"].startswith("GFPmut3") for f in r["molecule"]["features"])
    assert not any("GFP with introns" in f["label"] or f["label"].startswith("YFP") for f in r["molecule"]["features"])


@engine
def test_the_name_of_a_fusion_shows_what_differs_in_its_parts(page):
    """TadA-8e with N46L no longer edits adenine: a fusion called "TadA-8e-nCas9 D10A" would hide it."""
    q = list(_part("TadA-8e"))
    q[45] = "L"
    r = _annotate(page, _filler(300, 6401) + _coded("".join(q) + _part("EGFP")) + _filler(300, 6402))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert "TadA-8e [N46L]-EGFP" in labels, labels
    inside = [f for f in r["molecule"]["features"] if f["label"].startswith(("TadA-8e [N46L]", "EGFP")) and f["label"] != "TadA-8e [N46L]-EGFP"]
    assert inside and all(f["qualifiers"]["parent"] == ["TadA-8e [N46L]-EGFP"] for f in inside), inside


@engine
def test_a_fusion_keeps_the_full_names_of_its_parts(page):
    r = _annotate(page, _filler(300, 143) + _coded(_changed("ChR2_H134R"))[:-3] + _coded(_changed("YFP")) + _filler(300, 144))
    assert any(f["label"].startswith("ChR2(H134R)-") for f in r["molecule"]["features"])


@engine
def test_eight_histidines_are_called_that(page):
    r = _annotate(page, _filler(300, 163) + "ATG" + "CATCAC" * 4 + _coded(_changed("EGFP")) + _filler(300, 164))
    assert [p["label"] for p in r["parts"] if p["slug"] == "6xHis"] == ["8xHis"]


@engine
def test_cas9_dead_by_its_other_mutation_is_dcas9(page):
    r = _annotate(page, _filler(300, 171) + _coded(_changed("nCas9_D10A", "N863A")) + _filler(300, 172))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert f["title"].startswith("dCas9 (D10A, N863A),") and f["source"] == "Addgene 61425"


@engine
def test_a_long_fusion_name_keeps_the_tag_in_front(page):
    nls, cas = _changed("NLS_nucleoplasmin"), _changed("dCas9")
    r = _annotate(page, _filler(300, 211) + "ATG" + _coded(nls + cas + _changed("VP64")) + _filler(300, 212))
    top = [f for f in r["molecule"]["features"] if f["type"] == "CDS" and "VP64" in f["label"]]
    assert [f["label"] for f in top] == ["NLS (nucleoplasmin)-dCas9-VP64"]
    assert any(f["label"].startswith("NLS (nucleoplasmin)") for f in r["molecule"]["features"])
    r = _annotate(page, _filler(300, 213) + "ATG" + "CATCAC" * 3 + _coded(_changed("MBP") + _changed("EGFP")) + _filler(300, 214))
    assert any(f["label"].startswith("6xHis-") for f in r["molecule"]["features"])


@engine
def test_the_nearest_relative_gives_the_name(page):
    q = _changed("EGFP", "Q81K", "V164A", "I168V")
    r = _annotate(page, _filler(300, 281) + "ATG" + _coded(q[1:]) + _filler(300, 282))
    assert "EGFP" in {p["slug"] for p in r["parts"]} and not {"YFP", "Citrine", "GFP", "mCitrine"} & {p["slug"] for p in r["parts"]}


@engine
def test_a_renamed_protein_keeps_the_marks_of_its_changes_in_a_fusion(page):
    nls, cas = _part("NLS_nucleoplasmin").rstrip("*"), _changed("dCas9", "N863A")
    r = _annotate(page, _filler(300, 61) + _coded("M" + nls + cas) + _filler(300, 62))
    marks = {f["label"]: f["parent"] for f in r["molecule"]["features"] if f["label"] in ("A10 (D in SpCas9)", "N863A")}
    assert len(marks) == 2 and all("Cas9" in x and "NLS" not in x for x in marks.values()), marks


@engine
def test_the_marks_of_a_protein_with_a_published_name_are_numbered_like_its_name(page):
    emerald = _changed("EGFP", "L65F", "S73A", "N150K", "M154T", "I168T")
    r = _annotate(page, _filler(300, 63) + _coded(emerald) + _filler(300, 64))
    top = next(f["label"] for f in r["molecule"]["features"] if "Emerald" in f["label"])
    marks = {f["label"] for f in r["molecule"]["features"] if f.get("parent") == top}
    assert top == "Emerald L64F" and marks >= {"L64F", "A72 (S in EGFP)", "K149 (N in EGFP)", "T153 (M in EGFP)", "T167 (I in EGFP)"}, (top, marks)
    assert not any(re.match("L65|[AS]71|[KN]148|[TM]152|[TI]166", x) for x in marks), marks  # neither counted from the start nor lowered twice
    assert not marks & {"S72A", "N149K", "M153T", "I167T"}, marks                         # Emerald has these: only L64F is a change


@engine
@pytest.mark.parametrize("base,name", [("cas9", "SpG"), ("nCas9_D10A", "SpG [D10A]"), ("dCas9", "SpG [D10A, H840A]")])
def test_a_published_cas9_variant_is_named(page, base, name):
    q = _changed(base, "D1135L", "S1136W", "G1218K", "E1219Q", "R1335Q", "T1337R")
    r = _annotate(page, _filler(300, 301) + "ATG" + _coded(q[1:]) + _filler(300, 302))
    assert name in [f["label"] for f in r["molecule"]["features"]]


@engine
def test_the_chromophore_decides_between_gfp_and_cfp(page):
    labels = [f["label"] for f in _annotate(page, _filler(300, 461) + _coded(_changed("CFP", "W67Y", "Q81R", "F100S", "I147N", "L232H")) + _filler(300, 462))["molecule"]["features"]]
    assert not any(x.startswith("CFP") for x in labels) and any("GFP" in x for x in labels), labels


@engine
def test_the_partner_of_a_fusion_is_no_change_of_the_protein(page):
    q = _changed("mScarlet-I", "K163H").rstrip("*")
    r = _annotate(page, _filler(300, 471) + _coded(q[:-6] + "ACLPDQLTEEQIAEFKEAFS" + "GSDTWWNPQRSTVHIKLACDE" * 6) + _filler(300, 472))
    assert not any("M227A" in f["text"] for f in r["insights"]["findings"])


@engine
def test_the_calmodulin_of_gcamp_is_not_drawn_on_its_own(page):
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(300, 501) + _coded(_changed(p)) + _filler(300, 502))["molecule"]["features"]]
    assert not any(x.startswith("Calmodulin (human)") for x in labels("GCaMP6s"))
    assert any(x.startswith("Calmodulin (human)") for x in labels("Calmodulin_human"))


@engine
def test_a_changed_protein_in_a_fusion_is_named_there(page):
    cas = list(_changed("nCas9_D10A"))
    for i in range(300, 330, 2):
        cas[i] = "A" if cas[i] != "A" else "S"
    prot = _changed("TadA-8e") + "SGGSSGGSSGSETPGTSESATPESSGGSSGGS" + "".join(cas)[1:] + "GGSG" + "PKKKRKV"
    r = _annotate(page, _filler(300, 721) + _coded(prot) + _filler(300, 722))
    names = [f["label"] for f in r["molecule"]["features"] if "TadA-8e" in f["label"]]
    assert any("nCas9 D10A" in x for x in names) and not any(re.search(r"\[1\d{3} aa\]", x) for x in names), " | ".join(names)


@engine
def test_a_whole_sv40_origin_inside_the_promoter_has_a_plain_name(page):
    r = _annotate(page, _filler(300, 771) + _part("PSV40_T270") + _filler(300, 772))
    names = [f["label"] for f in r["molecule"]["features"] if "SV40 ori" in f["label"]]
    assert names == ["SV40 ori (pcDNA3)"]


@engine
def test_a_protein_is_named_after_its_nearest_published_relative(page):
    """GFPmut3 with five changes is Sapphire with one: the name says how it is excited."""
    def named(prot):
        r = _annotate(page, _filler(300, 783) + _coded(prot) + _filler(300, 784))
        return [f["title"] for f in r["insights"]["findings"] if f["kind"] in ("named", "difference")]
    prot = _changed("GFPmut3", "G65S", "Y145F", "T203I", "H231L", "M233I")
    assert named(prot) == ["Closest to Sapphire, with M233I"]


@engine
def test_the_fc_is_numbered_as_antibody_papers_do(page):
    from record import paper_numbers
    card = {"numbering": [[1, 227, -220]]}
    assert paper_numbers(["K106W", "E113S"], card) == ["K326W", "E333S"]
    assert paper_numbers(["Δ106-107", "100ins5aa", "fs@113"], card) == ["Δ326-327", "320ins5aa", "fs@333"]


@engine
def test_the_map_and_the_card_use_the_numbers_papers_do(page):
    """E166K of TEM-116 is residue 164: its name, its mark and the sentence say 166, as the active site beside it does."""
    r = _annotate(page, _filler(300, 851) + _coded(_changed("blaTEM-116", "E164K")) + _filler(300, 852))
    names = [f["label"] for f in r["molecule"]["features"]]
    assert "blaTEM-116 [E166K]" in names and "E166K" in names, names
    told = next(f["text"] for f in r["insights"]["findings"] if f["slug"] == "blaTEM-116" and f["kind"] == "difference")
    assert told.startswith("Your copy carries E166K.") and "Ambler numbering" in told and "it is residue 164." in told


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_trc_is_not_a_changed_tac(page):
    from Bio.Seq import Seq
    trc = _part("Ptrc") + "TGTGG" + _part("lacO")
    for s in (trc, str(Seq(trc).reverse_complement())):
        labels = [f["label"] for f in _annotate(page, _filler(300, 821) + s + _filler(300, 822))["molecule"]["features"]]
        assert "Ptrc" in labels and "lacO" in labels and not any("Ptac" in x or "ins" in x for x in labels), labels
    assert "Ptac" in [f["label"] for f in _annotate(page, _filler(300, 821) + _part("Ptac") + _filler(300, 822))["molecule"]["features"]]


@engine
def test_the_back_of_a_gene_is_no_fusion_partner(page):
    from Bio.Seq import Seq
    a, b = _changed("SYFP2")[1:], _changed("mScarlet-I3")[1:]
    s = _filler(300, 841) + str(Seq(_coded(a)).reverse_complement()) + _coded(b) + _filler(300, 842)
    labels = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert not any(x.startswith("[") for x in labels), labels


@engine
def test_a_protein_that_is_exactly_another_part_takes_its_name(page):
    for slug in ("ubiquitin", "yeast_ubiquitin", "plant_ubiquitin"):
        r = _annotate(page, _filler(300, 861) + _coded(_changed(slug)) + _filler(300, 862))
        told = [(f["label"], f["qualifiers"]["db_xref"][0].rsplit("/", 1)[1]) for f in r["molecule"]["features"] if "ubiquitin" in f["label"]]
        assert [s for _, s in told] == [slug] and "[" not in told[0][0], told
        assert not any("ubiquitin" in f["slug"] for f in r["insights"]["findings"])


@engine
def test_a_blue_egfp_is_egfp_with_one_change(page):
    gene = _changed("EGFP")
    r = _annotate(page, _filler(300, 861) + "ATG" + _coded(gene[1:66] + "H" + gene[67:]) + "TAA" + _filler(300, 862))
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "difference"] == ["EGFP with 1 residue change"]


@engine
def test_lacuv5_without_its_minus_10_is_not_lacuv5(page):
    uv5, lac = _part("PlacUV5"), _part("Plac")
    i = next(k for k in range(len(uv5) - 1, 0, -1) if uv5[:k] in lac)
    r = _annotate(page, _filler(300, 983) + lac[lac.index(uv5[:i]):] + _filler(900, 984))
    assert not any("UV5" in f["label"] for f in r["molecule"]["features"])


@engine
def test_names_are_compared_word_by_word(page):
    from compare import same_name
    assert not same_name("cI857", ["cI", "lambda cI repressor"], True)
    assert not same_name("NES-DEVD-mCardinal-NLS", ["mCardinal"], True)
    assert not same_name("mVenus", ["Venus"], True)
    for yours, ours in (("CMV promoter", ["CMV"]), ("pCMV", ["CMV"]), ("ampicillin resistance protein", ["blaTEM-1", "AmpR"]),
                        ("lac operator", ["lacO"]), ("EGFP", ["EGFP"]), ("SV40 poly(A) signal", ["SV40 polyA"]), ("AmpR (bla)", ["blaTEM-1", "AmpR"])):
        assert same_name(yours, ours, True), yours


def test_the_protein_of_the_worm_gfp_has_its_name():
    named = json.loads((ROOT / "page_notes.json").read_text())["named"]["GFP S65C (worm vectors)"]
    part = json.loads(next(ROOT.glob("parts/*/GFP_Fire_introns.json")).read_text())
    exons = "".join(part["sequence"][f["start"]:f["end"]] for f in part["features"] if f["type"] == "exon")
    from Bio.Seq import Seq
    assert str(Seq(exons).translate()).rstrip("*") == _changed(named["part"], *named["changes"]).rstrip("*")


@engine
def test_the_name_says_how_much_differs_and_hides_no_tag(page):
    """A gene with many changes says so; a fusion keeps the tags in front of its protein in its name."""
    q = _part("mRFP1")
    put = {i: ("A" if q[i] != "A" else "G") for i in range(8, len(q) - 8, 12)}
    other = "".join(put.get(i, x) for i, x in enumerate(q))
    s = _part("pUC_ori") + _filler(300, 2131) + "ATG" + _coded(_part("DsbA_signal_peptide").removeprefix("M") + _part("mScarlet-I")) + "TGA" + _filler(300, 2132) + _coded(other) + "TGA" + _filler(300, 2133)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert "relative of mRFP1 (92%)" in names, names          # under 95% the engine names a relative
    assert "DsbA signal peptide-mScarlet-I" in names, " | ".join(names)
    assert not any("another form" in x or "a relative" in x for x in names), " | ".join(names)


@engine
def test_a_relative_is_told_as_one(page):
    """"relative of TadA (93%)" is no single change named 93%, and a fusion that holds it does not read as holding TadA."""
    q = _part("TadA").rstrip("*")
    other = "".join(("A" if x != "A" else "G") if i % 15 == 8 else x for i, x in enumerate(q))
    r = _annotate(page, _filler(300, 861) + _coded(other + "GGGGSGGGGS" + _part("mScarlet-I")[1:]) + _filler(300, 862))
    told = next(f for f in r["insights"]["findings"] if f["title"].startswith("A relative of "))
    assert "of its residues are those of the catalog's part." in told["text"] and "carries 9" not in told["text"], told
    names = [f["label"] for f in r["molecule"]["features"]]
    assert any(re.search(r"\[9\d% identical\]-", x) for x in names), names


@engine
def test_a_gene_of_the_same_family_is_a_relative(page):
    q = _part("IgG1_heavy_constant_region_human")
    s = _part("pUC_ori") + _filler(300, 2121) + "ATG" + _coded(q[:110] + "ELKTPLGDTTHTCPRCPEPKSCDTPPPCPRCPEPKSCDTPPPCPRCP" + q[110:]) + "TGA" + _filler(300, 2122)
    f = [f for f in _annotate(page, s)["insights"]["findings"] if "IgG1" in f["title"]]
    assert not any(f_["title"].startswith("Another form") for f_ in f), f


@engine
def test_a_natural_histone_is_not_a_changed_one(page):
    named = json.loads((ROOT / "page_notes.json").read_text())["named"]["histone H2B type 1-K"]
    s = _part("pUC_ori") + _filler(300, 2221) + _coded(_changed("H2B", *named["changes"])) + "TAA" + _filler(300, 2222)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if "H2B" in f["title"])
    assert f["kind"] == "named" and f["source"].startswith("UniProt")


@engine
def test_a_whole_gcamp_behind_a_leader_is_named(page):
    s = _part("pUC_ori") + _filler(300, 2291) + "TAA" + _coded("MLCCMRRTKQVEKNDEDQK" + _part("GCaMP6s")[1:]) + _filler(300, 2292)
    r = _annotate(page, s)
    assert "GCaMP6s" in [p["label"] for p in r["parts"]], [p["label"] for p in r["parts"]]
    assert not any("Calmodulin" in f["title"] for f in r["insights"]["findings"])


@engine
def test_the_right_half_of_tn5_has_no_neo_promoter(page):
    neo = _part("Pneo")
    other = neo[:29] + "G" + neo[30:]
    labels = lambda s: [f["label"] for f in _annotate(page, _filler(400, 2401) + s + _filler(400, 2402))["molecule"]["features"]]
    assert any("Pneo" in x for x in labels(neo))
    assert not any("Pneo" in x for x in labels(other))


@engine
def test_the_core_of_a_centromere_under_its_own_name_is_matched(page):
    seq = _filler(300, 2421) + _part("CEN4") + _filler(300, 2422)
    gb = (f"LOCUS       x {len(seq)} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
          f"     misc_feature    337..447\n                     /note=\"CEN4 of chromosome IV\"\nORIGIN\n        1 {seq}\n//\n")
    r = json.loads(page.annotate(gb.encode(), "x.gb", True))["insights"]["map_check"]
    assert not any(x["slug"] == "CEN4" for x in r["new"]), r


@pytest.mark.parametrize("kind,want", [("misc_feature", "SV40 NLS"), ("CDS", "dCas9")])
def test_a_part_of_a_gene_keeps_its_own_name(page, kind, want):
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from record import own_label
    f = SeqFeature(SimpleLocation(0, 21, 1), type=kind, qualifiers={"gene": ["dCas9"], "note": ["SV40 NLS"]})
    assert own_label(f) == want


@engine
def test_the_actin_promoter_is_not_a_piece_of_a_longer_promoter(page):
    cba = _part("CBA_promoter")
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2471) + cba[:266] + _part("CBh_promoter")[553:566] + _filler(400, 2472))
    assert not any("CBh" in f["label"] for f in r["molecule"]["features"]), [f["label"] for f in r["molecule"]["features"]]


@engine
def test_gfp_without_its_chromophore_is_one_protein(page):
    q = _part("msfGFP")
    k = q.index("YGVQCFS")
    s = _filler(300, 2671) + "TAA" + _coded(q[:47] + "S" + q[48:k] + q[k + 13:]) + _filler(300, 2672)
    r = _annotate(page, s)["insights"]["findings"]
    assert not any("two parts" in f["title"] for f in r) and any("without residues" in f["title"] for f in r), [f["title"] for f in r]


@engine
def test_a_changed_last_base_shows_in_the_name(page):
    p = _part("PT7")
    other = lambda x: "A" if x != "A" else "C"
    names = lambda s: [f["label"] for f in _annotate(page, _part("pUC_ori") + _filler(500, 2901) + s + _filler(600, 2902))["molecule"]["features"] if "T7 promoter" in f["label"] or f["label"].startswith("PT7")]
    assert names(p[:-1] + other(p[-1])) == [f"PT7 ({p[-1].lower()}{len(p)}{other(p[-1]).lower()})"]
    assert names(p[:9] + other(p[9]) + p[10:]) != names(p)


@engine
def test_a_shortened_rtta_is_no_changed_tta(page):
    q = _part("rtTA3")
    s = _part("pUC_ori") + _filler(400, 3201) + _coded(q[:234]) + "GGATCCGGA" + _coded(_part("P2A")) + _coded(_part("PuroR")[1:]) + "TAA" + _filler(400, 3202)
    r = _annotate(page, s)
    names = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("rtTA3") for x in names) and not any("tTA-Advanced" in x or x.startswith("tetR") for x in names), " | ".join(names)


def test_a_markers_promoter_is_not_called_the_marker():
    import build_site
    assert build_site.common_name({"slug": "PURA3", "feature_type": "promoter", "marker": "URA3"}) == ""
    assert build_site.common_name({"slug": "URA3", "feature_type": "CDS", "marker": "URA3"}) == "URA3"


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_a_lac_promoter_is_not_called_lacuv5(page):
    lac = _part("Plac")[:30]
    slugs = lambda s: {p["slug"] for p in _annotate(page, _part("pUC_ori") + _filler(300, 3501) + s + _filler(400, 3502))["parts"]}
    assert "PlacUV5" not in slugs(lac)
    assert "PlacUV5" in slugs(_part("PlacUV5"))


@engine
def test_a_fusion_does_not_start_inside_an_ires(page):
    ires = _part("EMCV_IRES")
    front = _part("pUC_ori") + _filler(300, 3621)
    s = front + ires + "GAATTC" + "ATG" + _coded("GS" + _part("SBP_tag") + "GGS" + _part("EGFP")[1:]) + "TAA" + _filler(300, 3622)
    at = len(front) + len(ires)
    for f in _annotate(page, s)["molecule"]["features"]:
        if "EGFP" in f["label"] and "-" in f["label"]:
            assert f["start"] >= at - 12, f


@engine
def test_a_part_named_after_a_mutation_does_not_name_a_copy_without_it(page):
    q = _part("TEV_protease_S219V").rstrip("*")
    i = q.index("GHKVFM") + 3
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3981) + _coded("M" + q[:i] + "S" + q[i + 1:]) + _filler(300, 3982))
    assert not any("S219V" in p["label"] for p in r["parts"]), r["parts"]
    told = [f["title"] for f in r["insights"]["findings"] if f["slug"] == "TEV_protease_S219V"]
    assert told == ["TEV protease without the change S219V"], told


@engine
def test_a_relative_is_named_after_the_closest_part(page):
    import random
    rnd, q = random.Random(3991), list(_part("mNeptune2_5").rstrip("*"))
    for i in rnd.sample([i for i in range(100, len(q) - 5) if i > 110], 26):
        q[i] = rnd.choice("AEKLSTV".replace(q[i], ""))
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3992) + _coded("".join(q)) + _filler(300, 3993))
    names = [p["slug"] for p in r["parts"] if p["end"] - p["start"] > 600 and p["slug"] != "pUC_ori"]
    assert not names or names[0].startswith("mNeptune"), names


@engine
def test_a_tta_with_the_changes_of_rtta_is_told_as_one(page):
    q = list(_part("tTA").rstrip("*"))
    for i, x in {19: "G", 56: "P", 148: "E", 179: "R"}.items():
        q[i - 1] = x
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4071) + _coded("".join(q)) + _filler(300, 4072))
    titles = [f["title"] for f in r["insights"]["findings"]]
    labels = [p["label"] for p in r["parts"]]
    assert any(x.startswith("rtTA") for x in labels) and not any(x.startswith("tTA") for x in labels), labels
    assert not any(t.startswith("tTA") for t in titles), titles


@engine
def test_the_stable_fkbp12_is_not_called_the_unstable_one(page):
    q = list(_part("FKBP12_F36V").rstrip("*"))
    q[23], q[79], q[94] = "E", "C", "T"
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5031) + _coded("M" + "".join(q)) + _filler(300, 5032))
    labels = [p["label"] for p in r["parts"]]
    assert any("F36V" in x for x in labels) and not any("DD" in x for x in labels), labels


@engine
def test_the_protein_that_shares_the_most_gives_the_name(page):
    q = _part("mCherry").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5051) + _coded("M" + _protein(20, 5052) + q[8:]) + _filler(300, 5053))
    labels = [p["label"] for p in r["parts"]]
    assert any(x.startswith("mCherry") for x in labels) and not any(x.startswith("mRFP1") for x in labels), labels


@engine
def test_an_insertion_does_not_rename_a_t7_promoter(page):
    p = _part("PT7")
    r = _annotate(page, _filler(400, 2741) + p[:14] + "G" + p[14:18] + "A" + p[19:] + _filler(400, 2742))
    assert not any(x["slug"] == "PT7_AGG" for x in r["parts"])
    r = _annotate(page, _filler(400, 2741) + _part("PT7_AGG") + _filler(400, 2742))
    assert any(x["slug"] == "PT7_AGG" for x in r["parts"])


@engine
def test_a_long_histidine_tag_keeps_its_length_in_the_fusion_name(page):
    r = _annotate(page, _filler(300, 6131) + "ATG" + "CATCAC" * 5 + "GGATCC" + _coded(_changed("EGFP")) + _filler(300, 6132))
    names = [f["label"] for f in r["molecule"]["features"] if f["type"] == "CDS"]
    assert any(x.startswith("10xHis") for x in names) and not any(x.startswith("6xHis") for x in names), " | ".join(names)


@engine
def test_repc_starts_where_the_plasmid_s_record_says(page):
    q = _part("RepC_RSF1010")
    r = _annotate(page, _filler(300, 6181) + "ATGGCACATCGCTCGCTGATCGGC" + "GTG" + _coded(q[1:]) + _filler(300, 6182))
    f = next(p for p in r["parts"] if p["slug"] == "RepC_RSF1010")
    assert f["start"] == 325 and not any("RepC" in x["title"] for x in r["insights"]["findings"])


@engine
def test_a_gene_with_a_residue_after_its_start_is_no_fusion(page):
    """MSVFTL...: NanoLuc with a serine after the first Met starts there, whatever is open before it."""
    q = _part("Nluc")
    gene = "ATG" + _coded("S" + q[1:]) + "TAA"
    r = _annotate(page, _part("pUC_ori") + "TAATTAATTAA" + "ATG" + _coded("IWGNFRCFDVQPPPTPTTTSSKQQRAHPPSFFCRHHLHPLPTFTHAHTHETDK" * 2)[:-3] + gene + _filler(300, 6212))
    assert not any("read as one protein" in (g.get("frame") or "") for g in r["insights"]["unexplained"])


@engine
def test_the_natural_receptor_is_no_dreadd(page):
    q = _part("hM3D_Gq")
    plain = q[:148] + "Y" + q[149:238] + "A" + q[239:]
    r = _annotate(page, _filler(300, 6221) + _coded(plain[:259] + _part("mCherry") + plain[490:]) + "TAA" + _filler(300, 6222))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "hM3D_Gq"]
    assert not any(f["title"].startswith("A relative of") for f in told), told


@engine
@pytest.mark.parametrize("slug", ["ratiometric_pHluorin", "superecliptic_pHluorin", "H2B_mouse", "amilCP", "TATAlox", "RLuc8"])
def test_near_relatives_are_named_themselves(page, slug):
    q = _part(slug)
    s = _filler(300, 6331) + (q if set(q) <= set("ACGT") else _coded(q)) + _filler(300, 6332)
    assert [p["slug"] for p in _annotate(page, s)["parts"]][:1] == [slug]


@WAITS
@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_vp16_domain_fused_to_another_repressor_is_no_piece_of_rtta(page, flip):
    q = _changed("rtTA")
    s = _filler(400, 6311) + "ATG" + _coded(_protein(200, 6312) + q[206:]) + "TAA" + _filler(400, 6313)
    labels = [p["label"] for p in _annotate(page, _turned(s, flip))["parts"]]
    assert "VP16 activation domain" in labels and not any("TA (" in x for x in labels), labels


@engine
def test_tadcbed_is_said_to_favour_cytosine(page):
    text = " ".join(f["text"] for f in _annotate(page, _filler(300, 6341) + _coded(_changed("TadA-8e", "E27K", "V28A")) + "TAA" + _filler(300, 6342))["insights"]["findings"])
    assert "TadCBEd" in text, text


@engine
def test_a_relative_of_clover_without_its_chromophore_is_told(page):
    gfp = _part("Clover")
    i = gfp.index("VTTFGYG") + 4
    dark = _coded(gfp[:i] + "GGG" + gfp[i + 3:173])
    s = _filler(400, 2701) + dark + _coded(_protein(60, 2702)) + _filler(500, 2703)
    r = _annotate(page, s)
    assert any("another chromophore" in f["title"] for f in r["insights"]["findings"]), [(f["title"], f["text"]) for f in r["insights"]["findings"]]


@engine
@pytest.mark.parametrize("clip_first", [True, False])
def test_a_fusion_of_two_forms_names_each_at_its_place(page, clip_first):
    """CLIPf and SNAPf take different substrates: the fusion's name must not swap or repeat them."""
    snap = _changed("SNAPf")
    kin = {r[0]: r[1].split() for r in build_site._NAMED["SNAPf"]}
    clip = _changed("SNAPf", *kin["CLIPf"])
    a, b = (clip, snap) if clip_first else (snap, clip)
    prot = _changed("T7_tag") + _protein(33, 2333) + a + _protein(85, 2334) + b + _changed("Twin_Strep_tag")
    r = _annotate(page, _filler(300, 2331) + _coded(prot) + _filler(300, 2332))
    order = ["CLIPf", "SNAPf"] if clip_first else ["SNAPf", "CLIPf"]
    drawn = sorted((x["start"], x["label"]) for x in r["molecule"]["features"] if x["label"] in order)
    assert [x[1] for x in drawn] == order
    fusion, = (x["label"] for x in r["molecule"]["features"] if x["label"].endswith("-Twin Strep tag"))
    # the first copy is counted in residues, or named; the one before the Twin Strep tag is the second
    assert re.findall("SNAPf|CLIPf", fusion) in (order, order[1:]), fusion


@engine
def test_a_changed_base_stays_in_the_name(page):
    """A copy that differs from the part says so on the map, also when no gene reads the base."""
    ori = _part("pUC_ori")
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}[ori[300].upper()]
    named = lambda s: [p["label"] for p in _annotate(page, _filler(400, 9601) + s + _filler(400, 9602))["parts"] if p["slug"] == "pUC_ori"]
    assert named(ori) == ["pUC ori"]
    assert named(ori[:300] + other + ori[301:]) == [f"pUC ori ({ori[300].lower()}301{other.lower()})"]
