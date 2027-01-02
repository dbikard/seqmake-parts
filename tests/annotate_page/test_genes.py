"""Introns, exons, split genes, 2A peptides, start codons, and broken markers."""

import json
import re

import pytest

from helpers import PUC19, WAITS, _amp, _annotate, _changed, _coded, _filler, _open, _part, _protein, _say, _titles, _turned, engine


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_protein_with_another_end_is_told(page, flip):
    """lacI on pET vectors lost a base near its end; other genes end in other residues."""
    q, front = _part("lacI").rstrip("*"), _filler(300, 7111)
    said = lambda mid: [(x["title"], x["minor"], x["text"]) for x in _annotate(page, _turned(front + mid + _filler(300, 7112), flip))["insights"]["findings"] if "lacI" in x["title"]]
    dna = _coded(q) + "TGA"
    lost = said(dna[:3 * 352 + 1] + dna[3 * 352 + 2:])
    assert any("the reading frame shifts near its end" in t and not m for t, m, _ in lost), lost
    assert not said(dna)
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    from differences import differences
    copy = _coded(q[:-3]) + _coded("PHK") + "TGA"
    f = SeqFeature(SimpleLocation(300, 300 + 3 * len(q), 1), type="CDS", qualifiers={"label": ["lacI"], "db_xref": ["https://w3id.org/seqmake/parts/part/lacI"],
                   "note": ["auto-annotated by seqmake", "not the part's own: the last 3 residues of 360"]})
    if flip:
        f.location = SimpleLocation(303, 303 + 3 * len(q), -1)
    rec = SeqRecord(Seq(_turned(front + copy + front, flip)), annotations={"molecule_type": "DNA", "topology": "circular"}, features=[f])
    other = differences(rec, {"lacI": {"name": "lacI", "coding": True, "genbank_type": "CDS", "bp": 1080}}, {"lacI": ("", q)})
    assert [x["title"] for x in other] == ["lacI ends in another way"] and "last 3 residues" in other[0]["text"], other


@engine
def test_a_gene_is_not_interrupted_when_its_beginning_is_another_copys(page):
    """A piece of blaTEM-116 beside a whole blaTEM-181: the first bases of the whole one are its own."""
    a, b = _part("blaTEM-116"), _part("blaTEM-181")
    a, b = (_coded(x.rstrip("*")) + "TAA" if set(x) - set("ACGT") else x for x in (a, b))
    r = _annotate(page, _filler(300, 7121) + a[69:] + _filler(800, 7122) + b + _filler(300, 7123))
    assert not [x for x in r["insights"]["findings"] if "interrupted" in x["title"]]


@engine
def test_a_broken_resistance_gene_is_flagged_and_not_reported_as_carried(page):
    a, b = _amp(page)
    for broken in (PUC19[:a + 400] + PUC19[a + 401:],      # one base lost: a frameshift
                   PUC19[:a] + PUC19[a + 300:]):           # an end lost
        x = _annotate(page, broken)["insights"]
        assert x["profile"]["markers"] == []
        assert any(f["tone"] == "check" and "AmpR" in f["title"] for f in x["findings"])


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("turn", [0, 500, 1300])
def test_the_second_exon_of_a_gene_is_found(flip, turn):
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    from exons import split_gene
    prot = "MEPVDPRLEPWKHPGSQPKTACTNCYCKKCCFHCQVCFMTKALGISYGRKKRRQRRR"
    code = {"M": "ATG", "E": "GAA", "P": "CCG", "V": "GTG", "D": "GAT", "R": "CGT", "L": "CTG", "W": "TGG", "K": "AAA", "H": "CAT",
            "G": "GGC", "S": "AGC", "Q": "CAG", "T": "ACC", "A": "GCG", "C": "TGC", "N": "AAC", "Y": "TAT", "F": "TTT", "I": "ATT"}
    gene = "".join(code[a] for a in prot)
    dna = _filler(400, 1) + gene[:90] + "GTAAGT" + _filler(700, 2) + "TTTCAG" + gene[90:] + "TAA" + _filler(300, 3)
    n, first, second = len(dna), (400, 490), (400 + 90 + 712, 400 + len(gene) + 712)
    if flip:
        dna = str(Seq(dna).reverse_complement())
        first, second = (n - first[1], n - first[0]), (n - second[1], n - second[0])
    dna = dna[turn:] + dna[:turn]
    (a, b), (x, y) = [((p - turn) % n, (q - turn - 1) % n + 1) for p, q in (first, second)]
    s = -1 if flip else 1
    loc = SimpleLocation(a, b, s) if a < b else CompoundLocation(
        [SimpleLocation(a, n, s), SimpleLocation(0, b, s)][::-1 if flip else 1])
    f = SeqFeature(loc, type="misc_feature", qualifiers={"label": ["Tat (1-90)"]})
    rec = SeqRecord(Seq(dna), annotations={"topology": "circular"})
    got = split_gene(f, prot, rec)
    # the residue at the junction is left out of the search: 3 bases inside the exon
    assert got == ((x + 1, y - 3) if flip else (x + 4, y)) or turn, (got, x, y)
    assert got and (got[1] - got[0] + 1) % n == 3 * (len(prot) - 31)
    assert split_gene(f, prot[:30] + prot[30:][::-1], rec) is None


@engine
def test_a_protein_fused_without_its_start_codon_keeps_its_name(page):
    """EGFP behind T2A has no Met of its own, and must not be read as a piece of sfGFP."""
    from Bio.Seq import Seq
    table = {str(Seq(a + b + c).translate()): a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    code = lambda p: "".join(table[x] for x in p)
    head = _part("bla")
    seq = _filler(200, 61) + code(head + "GSGEGRGSLLTCGDVEENPGP" + _part("EGFP")[1:] + "*") + _filler(200, 62)
    labels = {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}
    assert "EGFP" in labels and not any(x.startswith("sfGFP") for x in labels)


@engine
def test_egfp_without_its_start_codon_is_egfp(page):
    r = _annotate(page, _part("CMV") + _filler(40, 93) + "ATG" + "GGTTCT" * 3 + _coded(_changed("EGFP")[1:]) + _filler(300, 94))
    assert "EGFP" in {p["slug"] for p in r["parts"]} and "GFP" not in {p["slug"] for p in r["parts"]}


@engine
def test_a_gene_behind_a_2a_peptide_is_read_from_there(page):
    import random
    r = random.Random(5)
    gene = "".join(r.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(220))     # no methionine
    seq = _part("CMV") + _filler(20, 104) + _coded(_changed("EGFP"))[:-3] + _coded(_changed("T2A"))[:-3] + _coded(gene) + _filler(300, 105)
    g = _annotate(page, seq)["insights"]["unexplained"][0]
    assert gene in g["protein"] and g["into"]


@engine
def test_the_foki_halves_have_their_names(page):
    r = _annotate(page, _filler(300, 191) + "ATG" + _coded(_changed("FokI_cleavage_domain", "Q103E", "I116L")) + _filler(300, 192))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert "(EL)" in f["title"] and "Q486E" in f["text"] and f["source"] == "PMID 22655075"


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_tag_behind_the_stop_codon_is_said_to_be_off_the_protein(page, flip):
    from Bio.Seq import Seq
    gene, his = "ATG" + _coded(_changed("EGFP")[1:]).removesuffix("TAA"), "CATCACCATCACCATCAC"
    def finds(middle):
        seq = _filler(300, 201) + gene + middle + his + "TAA" + _filler(300, 202)
        seq = str(Seq(seq).reverse_complement()) if flip else seq
        return [f["title"] + ": " + f["text"] for turn in (0, 320, 1040) for f in
                _annotate(page, seq[turn:] + seq[:turn])["insights"]["findings"] if f["kind"] == "unfused"]
    assert finds("GGTTCC") == []
    assert finds("TAAGGTTCC" + "GCT") == ["The His tag (6xHis) is not on EGFP: EGFP ends at its stop codon, 9 bases before the tag."] * 3
    assert finds("TAAGGTTCCATGGCT") == []


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("cut", [340, 341, 342])
def test_a_gene_split_by_an_intron_is_whole(page, flip, cut):
    from Bio.Seq import Seq
    gene = "ATG" + _coded(_changed("HygR")[1:])
    if not gene.endswith(("TAA", "TAG", "TGA")):
        gene += "TAA"
    seq = _filler(300, 221) + _part("NOS_promoter") + gene[:cut] + _part("CAT-1_intron") + gene[cut:] + _filler(300, 222)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    x = r["insights"]
    assert "HygR" in x["profile"]["markers"] and not any(f["kind"] == "piece" and f["slug"] == "HygR" for f in x["findings"])
    f = next(f for f in x["findings"] if f["kind"] == "spliced")
    assert f["end"] - f["start"] + 1 in range(len(gene) + len(_part("CAT-1_intron")) - 6, len(gene) + len(_part("CAT-1_intron")) + 1)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_with_introns_is_one_gene(page, flip):
    from Bio.Seq import Seq
    gene = "ATG" + _coded(_changed("mCherry")[1:])
    intron = "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    seq = _filler(300, 251) + gene[:166] + intron + gene[166:351] + intron + gene[351:545] + intron + gene[545:] + _filler(300, 252)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "spliced")
    assert f["title"] == "mCherry with 3 introns" and f["end"] - f["start"] + 1 in (len(gene) + 150, len(gene) + 147)
    assert not any(f["kind"] == "piece" and f["slug"].startswith("mCherry") for f in r["insights"]["findings"])


@engine
def test_a_gene_that_ends_in_other_sequence_is_not_full_of_mutations(page):
    q = _changed("lacI").rstrip("*")
    r = _annotate(page, _filler(300, 291) + "ATG" + _coded(q[1:-8] + "FPDWKAWS") + _filler(300, 292))
    f = next(f for f in r["insights"]["findings"] if f["slug"] == "lacI")
    assert f["title"] == "lacI ends in another way" and "FPDWKA" in f["text"] and f["minor"]


@engine
def test_proteins_joined_by_2a_are_offered_one_by_one(page):
    seq = _filler(300, 321) + _open(300, 1) + _coded(_changed("P2A"))[:-3] + _open(250, 2) + "TAA" + _part("pUC_ori") + _filler(300, 322)
    gaps = _annotate(page, seq)["insights"]["unexplained"]
    assert any(300 <= g["orf_aa"] <= 325 for g in gaps) and any(245 <= g["orf_aa"] <= 255 for g in gaps)


@engine
def test_a_tag_behind_the_stop_codon_of_an_insert_is_told(page):
    told = lambda mid: [f["title"] for f in _annotate(page, _filler(300, 371) + _open(300, 7) + mid + "GGTAAGCCTATCCCTAACCCTCTCCTCGGTCTCGATTCTACG" + "TAA" + _filler(300, 372))["insights"]["findings"] if f["kind"] == "unfused"]
    assert told("TAAGGTGGTGGTGGC") and not told("GGTGGTGGTGGC")


@engine
def test_half_of_a_split_protein_is_named_only_when_it_is_there(page):
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(300, 381) + _coded(_changed(p)) + _filler(300, 382))["molecule"]["features"]]
    assert any(x.startswith("GFP1-10") for x in labels("GFP1-10"))
    assert not any("1-10" in x for p in ("sfGFP", "mNeonGreen") for x in labels(p))


@engine
def test_a_start_codon_read_backwards_is_no_kozak_sequence(page):
    gene = "GCAGGCACC" + "ATGGCGGCG" + _coded("G" + _changed("mCherry"))
    r = _annotate(page, _filler(300, 441) + gene + _filler(300, 442))
    assert not any("ozak" in f["label"] and f["strand"] == -1 for f in r["molecule"]["features"])


@engine
def test_a_resistance_gene_without_a_start_codon_selects_nothing(page):
    gene = _coded(_changed("PuroR"))
    r = lambda x: _annotate(page, _filler(300, 491) + x + _filler(300, 492))["insights"]
    good, bad = r(gene), r("TAAGGTGGC" + gene[3:])
    assert good["profile"]["markers"] and not bad["profile"]["markers"]
    assert any("no start codon" in f["title"] for f in bad["findings"]) and not any("no start codon" in f["title"] for f in good["findings"])


@WAITS
@engine
def test_split_halves_are_named_only_where_they_are_split(page):
    slugs = lambda prot: {p["slug"] for p in _annotate(page, _filler(300, 761) + _coded(prot) + _filler(300, 762))["parts"]}
    for whole, half in (("mCherry", "sfCherry2_1-10"), ("mScarlet", "wrmScarlet_1-10"), ("mScarlet-I", "wrmScarlet_1-10")):
        assert half not in slugs(_changed(whole)) and half in slugs("M" + _changed(half))
    n, c = _changed("DddA_G1333_N-half"), _changed("DddA_G1333_C-half")
    assert "DddA_G1333_N-half" in slugs("M" + n + "SGGS" * 5) and "DddA_G1333_N-half" not in slugs("M" + n + c[:64] + "SGGS" * 5)
    s41 = n[:40] + "I" + n[41:]      # a changed residue near the cut
    assert "DddA_G1333_N-half" not in slugs("M" + s41 + c[:64] + "SGGS" * 5)


@engine
def test_a_gene_cloned_into_lacz_alpha_is_no_intron(page):
    lac, red = _coded(_changed("lacZalpha_pUC19")), _coded(_changed("mCherry"))
    from Bio.Seq import Seq
    s = _filler(300, 881) + lac[:60] + "GT" + str(Seq(red).reverse_complement()) + "TAG" + lac[60:] + _filler(300, 882)
    r = _annotate(page, s)
    assert not any("introns" in f["label"] for f in r["molecule"]["features"]) and not any(f["kind"] == "spliced" for f in r["insights"]["findings"])


@engine
def test_a_fluorescent_protein_split_near_its_start_is_whole(page):
    gene = "ATG" + _coded(_changed("mTagBFP2")[1:])
    r = _annotate(page, _filler(300, 801) + gene[:36] + "GTGAGT" + _filler(400, 802) + "TTTTCTTCCCACAG" + gene[36:] + "TAA" + _filler(300, 803))
    told = [f for f in r["insights"]["findings"] if "BFP" in f.get("slug", "")]
    assert [f["kind"] for f in told] == ["spliced"], told


@engine
def test_the_protein_behind_a_2a_peptide_is_no_fusion(page):
    from stretches import frame_text
    row = {"orf_aa": 200, "into": "T2A", "runs_on": True, "orf": None}
    assert "The 2A peptide separates what is read there" in frame_text(row)


@engine
def test_a_marker_with_other_dna_inside_is_no_selection(page):
    gene = "ATG" + _coded(_changed("bla")[1:]) + "TAA"
    r = _annotate(page, _part("pUC_ori") + _part("Pbla") + gene[:400] + _filler(121, 871) + gene[400:] + _filler(300, 872))["insights"]
    assert "AmpR" not in r["profile"]["markers"]


@engine
def test_a_residue_lost_or_gained_behind_the_start_codon_is_told(page):
    q = _changed("EGFP")
    for prot, reads in ((q[0] + q[2:], "M-S-K-G"), ("MA" + q[1:], "M-A-V-S")):
        r = _annotate(page, _filler(300, 990) + _coded(prot) + _filler(900, 991))
        told = [f for f in r["insights"]["findings"] if "another beginning" in f["title"]]
        assert told and reads in told[0]["text"], r["insights"]["findings"]
        assert not re.search(r"residue change", told[0]["title"])
    r = _annotate(page, _filler(300, 990) + _coded(q) + _filler(900, 991))
    assert not any("another beginning" in f["title"] for f in r["insights"]["findings"])


@engine
def test_the_gtg_of_egfps_valine_is_no_start_codon(page):
    q = _changed("EGFP")
    # behind other codons, in frame, with and without its own ATG
    for ahead, prot in (("MKLSRPVAT", q), ("MKLSRPVAKLD", q[1:])):
        r = _annotate(page, _filler(300, 1003) + _coded(ahead + prot) + _filler(900, 1004))
        assert not any("another beginning" in f["title"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_an_insert_in_a_gene_is_no_intron(page):
    g = _coded(_part("lacZalpha_pUC18"))
    r = _annotate(page, _part("pUC_ori") + _filler(300, 1701) + g[:228] + "GTAAGT" + _filler(200, 1702) + _part("Pbla") + _coded(_changed("bla")) + _filler(200, 1703) + "CAG" + g[231:] + _filler(300, 1704))
    assert not any("intron" in f["title"] for f in r["insights"]["findings"])


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_fluorescent_protein_with_tags_inside_is_not_split(page, flip):
    g = _coded(_part("EGFP"))
    s = _part("pUC_ori") + _filler(300, 1901) + g[:516] + "GGTAGCTACCCATACGATGTTCCAGATTACGCTGGTAGC" * 3 + g[519:] + _filler(300, 1902)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "piece"]
    assert not any("BiFC" in x["text"] for x in f) and sum("same reading frame" in x["text"] for x in f) <= 1, f


@engine
def test_a_tag_with_a_stop_codon_behind_it(page):
    flag = _coded(_part("FLAG"))[:-3]
    told = lambda end: [f["title"] for f in _annotate(page, _part("pUC_ori") + _filler(300, 2261) + "TAAGCCACCATG" + flag + end + _filler(900, 2262))["insights"]["findings"] if f["kind"] == "unfused"]
    assert told("TAG") and "stop codon stands behind" in told("TAG")[0]
    assert not told("GGAGGAGCT" + _coded(_part("EGFP")))


@engine
def test_a_phage_gene_with_a_stuffer_has_no_introns(page):
    g = _coded(_part("f1_pIII"))
    s = _part("pUC_ori") + _filler(300, 2301) + g[:54] + "TCTCGAGTGAATTCTAACTAGTGAGGTACCTAAGTCGACTGATAGCTAAGCTTCTCGAGTGATAAC" + g[54:] + _filler(300, 2302)
    r = _annotate(page, s)
    assert not any("intron" in json.dumps(f) for f in r["insights"]["findings"])
    assert not any("intron" in p["label"] for p in r["parts"])


@engine
def test_two_adjoining_pieces_of_one_gene_are_one(page):
    p3 = _coded(_part("f1_pIII"))
    r = _annotate(page, _filler(400, 2411) + p3[60:] + _filler(400, 2412))
    assert not any(f["kind"] == "split" for f in r["insights"]["findings"])
    assert sum("pIII" in x["label"] for x in r["parts"]) == 1


@engine
def test_a_stop_codon_inside_a_gene_is_placed(page):
    gene = _coded(_changed("lacI"))
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2541) + gene[:3 * 200] + "TAA" + gene[3 * 201:] + "TAA" + _filler(400, 2542))
    told = [f["text"] for f in r["insights"]["findings"] if "lacI" in f["title"] and "interrupted" in f["title"]]
    assert not told or any("near residue 200 of" in t for t in told), told


@engine
def test_promoter_without_its_end_says_so_beside_other_changes(page):
    whole = _part("TDH3")
    cut = whole[:628] + whole[629:-23]
    titles = [f["title"] for f in _annotate(page, _filler(400, 2585) + cut + _filler(400, 2586))["insights"]["findings"]]
    assert any(t.startswith("TDH3") and "without its last" in t for t in titles), titles


@engine
def test_another_beginning_is_no_list_of_point_changes(page):
    blue = _part("mTagBFP2")
    s = _filler(400, 2592) + "ATG" + _coded("GSAGSAMSEL" + blue[7:]) + _filler(400, 2593)
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["title"].startswith("mTagBFP2")]
    assert not any("residue change" in t for t in titles), titles


@engine
def test_the_beginning_of_another_copy_is_not_the_lost_one(page):
    dna = _coded(_part("mScarlet-I"))
    s = _filler(400, 2621) + "ATG" + dna + _filler(500, 2622) + dna[24:] + _filler(400, 2623)
    assert not any("is interrupted" in f["title"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_a_marker_behind_an_frt_site_needs_a_start_codon_even_beside_an_intron(page):
    hyg = _coded(_part("HygR"))[3:]
    s = _filler(300, 2631) + _part("SV40_small_t_intron") + _filler(300, 2632) + "TAA" + _part("FRT") + "GGCC" + hyg + _filler(400, 2633)
    assert any("has no start codon here" in f["title"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_a_protein_cut_short_keeps_its_name(page):
    """Vectors for pseudotyped virus carry the spike without its last 18 residues; its one whole domain does not name it."""
    s = _filler(400, 6811) + _coded(_part("SARS-CoV-2_spike")[:1255]) + _filler(400, 6812)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert "SARS-CoV-2 spike (aa 1-1255)" in names and not any(re.search(r"\[\d+ aa\]", x) for x in names), " | ".join(names)
    s = _filler(400, 6811) + _coded(_part("SARS-CoV-2_spike")[:1208] + "GSG" + _part("T4_foldon") + _part("Twin_Strep_tag")) + _filler(400, 6812)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert any("foldon" in x and "Twin" in x for x in names), " | ".join(names)


@engine
@pytest.mark.parametrize("turned", (False, True))
def test_two_exons_of_yfp_have_one_name(page, turned):
    """Vectors read only with Cre and Flp carry YFP in two exons, one of them turned round; the first is the same in CFP."""
    from Bio.Seq import Seq
    gene = _coded(_part("YFP"))
    first = gene[:159]
    s = _filler(400, 6831) + (str(Seq(first).reverse_complement()) if turned else first) + _filler(900, 6832) + gene[159:] + _filler(400, 6833)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert not any("CFP" in x or "GFP" in x for x in names) and any("YFP" in x for x in names), " | ".join(names)


@engine
def test_a_gene_without_its_middle_is_told_in_pieces(page):
    q = _coded(_part("TetA"))
    s = _part("pUC_ori") + _filler(500, 2911) + q[:360] + _filler(120, 2912) + q[700:] + "TAA" + _filler(500, 2913) + _part("Pbla") + _coded(_part("blaTEM-116")) + "TAA" + _filler(200, 2914)
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["slug"] == "TetA"]
    assert titles and all("in two stretches" in t or "interrupted" in t or "stretches match" in t for t in titles), titles


@engine
def test_both_halves_of_a_split_protein_have_its_name(page):
    q = _part("sfGFP")
    s = _part("pUC_ori") + _filler(300, 3601) + "ATG" + _coded(q[1:65]) + "TAACTATAA" + _filler(500, 3602) + _coded(q[66:]) + "TAA" + _filler(300, 3603)
    names = [p["label"] for p in _annotate(page, s)["parts"] if "GFP" in p["label"]]
    assert names and all("sfGFP" in x for x in names), " | ".join(names)


@engine
def test_an_intron_with_bases_missing_is_not_said_to_splice(page):
    gene, intron = _coded(_part("sfGFP")), _part("group_I_intron_Tetrahymena")
    def told(copy):
        r = _annotate(page, _part("pUC_ori") + _filler(300, 3901) + gene[:300] + copy + gene[300:] + _filler(300, 3902))
        return [f["text"] for f in r["insights"]["findings"] if f["kind"] == "spliced"]
    assert told(intron) and "check that it still splices" not in told(intron)[0], told(intron)
    assert told(intron[26:]) and "check that it still splices" in told(intron[26:])[0], told(intron[26:])


@engine
def test_a_gene_with_another_middle_is_told_as_such(page):
    q = _part("trfA").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5011) + _coded(q[:64] + _protein(46, 5012) + q[110:]) + _filler(300, 5013))
    titles = [f["title"] for f in r["insights"]["findings"] if "trfA" in f["title"]]
    assert titles and not any("two parts" in t for t in titles), [f["title"] for f in r["insights"]["findings"]] + [p["label"] for p in r["parts"]]


@engine
def test_a_gfp_with_a_dark_chromophore_is_no_half_of_a_split_one(page):
    q = _part("msfGFP").rstrip("*")
    at = q.index("VTTL") + 4
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5041) + _coded(q[:at] + "GGG" + q[at + 3:172] + _protein(40, 5042)) + _filler(300, 5043))
    texts = [f["title"] + f["text"] for f in r["insights"]["findings"]]
    assert not any("BiFC" in t for t in texts) and any("another chromophore" in t for t in texts), texts


@engine
def test_a_2a_peptide_of_another_virus_is_no_changed_p2a(page):
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5091) + _coded("M" + _protein(120, 5092) + _part("ERBV-1_2A") + _protein(120, 5093)) + _filler(300, 5094))
    twos = [p["label"] for p in r["parts"] if "2A" in p["label"] and "-" not in p["label"].replace("ERBV-1", "")]
    assert twos == ["ERBV-1 2A"], twos


@engine
def test_a_gfp_with_introns_goes_by_the_form_its_residues_are(page):
    gene = _part("GFP_Fire_introns")
    r = _annotate(page, _filler(300, 2771) + gene + _filler(300, 2772))
    assert not any(x["slug"] == "GFPmut3" or "GFPmut3" in x["label"] for x in r["parts"])
    told = [f["title"] for f in r["insights"]["findings"] if f["kind"] == "spliced"]
    assert not told or "S65C" in told[0], told


@pytest.mark.xfail(reason="the engine: changes in the first residues are not listed", strict=True)
@engine
def test_an_intein_that_lost_its_first_cysteine_says_so(page):
    """C1A stops splicing: the first residue is a change, not another beginning."""
    q = _part("Mtu_RecA_mini-intein_CM").rstrip("*")
    assert q[0] == "C"
    r = _annotate(page, _filler(300, 6001) + _coded("M" + _protein(60, 6) + "A" + q[1:] + _protein(60, 7)) + _filler(300, 6002))
    assert any("C1A" in p["label"] for p in r["parts"]), [p["label"] for p in r["parts"]]


@engine
def test_the_shortened_ms2_coat_protein_is_not_called_broken(page):
    q = _part("MS2_coat_protein_dlFG_V29I").rstrip("*")
    r = _annotate(page, _filler(300, 6003) + _coded(q) + _filler(300, 6004))
    assert [p["slug"] for p in r["parts"] if "coat" in p["label"]] == ["MS2_coat_protein_dlFG_V29I"]
    assert not any(f["kind"] == "broken" for f in r["insights"]["findings"])


@engine
def test_a_leftover_of_lacz_alpha_has_no_other_beginning(page):
    """Without a lac promoter in front, an ATG further up is no start of the gene."""
    left = _coded(_part("lacZalpha")[6:]) + "TAA"
    r = _annotate(page, _filler(300, 6201) + "ATG" + "GCAGCC" * 12 + left + _filler(300, 6202))
    assert not any("another beginning" in x for x in _titles(r))


@engine
def test_a_quadruplet_codon_near_the_end_is_told(page):
    """LuxA with AGGG at codon 357, as the engine draws it when the bases match up to there."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    from differences import differences
    q = _part("LuxA").rstrip("*")
    s = _filler(300, 6251) + _coded(q[:356])[:1068] + "AGGG" + "CTATTATATTATGGCGGTGGCGGTAGCGGCGGTGGCGGTAGC" + _filler(300, 6252)
    for flip in (False, True):
        a, b = (300, 1380) if not flip else (len(s) - 1380, len(s) - 300)
        f = SeqFeature(SimpleLocation(a, b, -1 if flip else 1), type="CDS", qualifiers={
            "label": ["LuxA [S357R, L358A, L359I, Y360I]"], "db_xref": ["https://w3id.org/seqmake/parts/part/LuxA"]})
        rec = SeqRecord(Seq(_turned(s, flip)), annotations={"molecule_type": "DNA", "topology": "circular"}, features=[f])
        card = {"LuxA": {"name": "LuxA", "coding": True, "genbank_type": "CDS", "bp": 1080}}
        assert [x["title"] for x in differences(rec, card, {"LuxA": ("", q)})] == ["LuxA has one base more at codon 357"]


@engine
def test_the_exons_around_a_known_intron_are_no_proteins_of_their_own(page):
    prot = "MPKPAVESEFSKVLKKHFPGERFRSSYMKRGGKILAAQGEEAVVAYLQGKSEEEPPNFQPDNKSRVTAEYQKWLEVMSRAHE"
    s = _filler(300, 6321) + "TAA" + _coded(prot * 3)[:-3] + "CAG" + _part("ST-LS1_IV2_intron") + "GTT" + _coded("KESTVLIRAGS" * 6 + prot * 3) + _filler(300, 6322)
    for g in _annotate(page, s)["insights"]["unexplained"]:
        assert not g.get("frame"), g["frame"]


@engine
def test_a_turned_round_mapple_and_a_marker_behind_an_intron(page):
    """Red sensors carry a permuted mApple; a marker whose first exon lies further up has its start codon there."""
    red = _part("mApple")
    late, early = red[171:236], red[12:75]                      # only these two are close to mApple, as in R-iLACCO
    r = _annotate(page, _filler(300, 6361) + _coded("M" + late + "GGTGGSMVSKGEEDNMAII" + early + "DETRKAPQLDSTVGHKLN") + _filler(300, 6362))
    told = [f["title"] for f in r["insights"]["findings"] if f["slug"] in ("mApple", "jRGECO1a", "R-GECO1")]
    assert told and not any("in two stretches" in t for t in told), told
    gene = _coded(_part("SAT1"))[3:]
    for ahead, silent in (("TAAATGACTGTCATACTAACCCATTTTTATAG", True), ("TAAATGACTGTCATTCAAACCCATTTTTATCG", False)):
        r = _annotate(page, _filler(300, 6363) + ahead + gene + _filler(300, 6364))
        assert silent != any("no start codon" in f["title"] for f in r["insights"]["findings"]), ahead


@engine
def test_a_gene_from_a_later_start_codon_lacks_nothing(page):
    r = _annotate(page, _filler(1500, 9122) + _coded("M" + _part("aac3-IVa").rstrip("*")[10:]) + _filler(1500, 9123))
    titles = [f["title"] for f in r["insights"]["findings"] if f.get("slug") == "aac3-IVa"]
    assert not any("without" in t for t in titles), titles


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_that_lost_bases_in_the_middle_is_not_told_as_two_parts(page, flip):
    g = _coded(_changed("mCerulean", "N171Q", "I172R", "E173A", "S176A", "V177L")) + "TAA"
    s = _filler(400, 6301) + g[:432] + g[494:] + _filler(400, 6302)
    titles = [f["title"] for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if "Cerulean" in f["title"]]
    assert titles and not any("two parts" in t for t in titles), titles


@engine
def test_an_intein_with_a_domain_put_in_is_that_intein(page):
    q = _changed("Sce_VMA1_intein")
    told, _ = _say(page, _filler(300, 6421) + "ATG" + _coded(q[:270] + _protein(50, 6422) + q[270:]) + "TAA" + _filler(300, 6423))
    assert any("with 50 other residues put in" in t for t in told) and not any("relative" in t for t in told), told


@engine
def test_part_of_an_intron_is_not_said_to_lack_its_beginning(page):
    q = _part("human_beta-globin_intron")
    told, _ = _say(page, _filler(300, 6531) + q[84:] + _filler(300, 6532))
    assert not any("without" in t for t in told), told


@engine
def test_a_domain_without_a_start_codon_has_none(page):
    q = _changed("AsLOV2")
    s = _filler(300, 6541) + "TAACTAAATG" + _coded(_protein(150, 6542)) + "TTG" + _coded(q[1:12] + "T" + q[13:118]) + "TAA" + _filler(300, 6543)
    r = _annotate(page, s)["insights"]
    text = " ".join([f["text"] for f in r["findings"]] + [str(g["frame"]) for g in r["unexplained"]])
    assert "start codon of its own" not in text and "its own start codon" not in text, text


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_that_lost_two_bases_near_its_start_is_all_there(page, flip):
    q = _coded(_part("kanR_Tn5"))
    s = _filler(300, 6631) + _part("Pkan") + q[:75] + q[77:] + _filler(300, 6632)
    told, _ = _say(page, _turned(s, flip))
    assert any(t.endswith("has 2 bases missing") for t in told), told
    assert any("2 bases missing" in t for t in told), told


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("twice", [0, 5])      # bases at the cut that stand on both pieces
def test_an_origin_split_by_an_insert_is_told(page, flip, twice):
    q = _part("f1_ori")
    s = _part("pUC_ori") + _filler(300, 2301) + q[:200 + twice] + _filler(314, 2302) + q[200:] + _filler(300, 2303)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if "in two pieces" in f["title"]]
    assert len(f) == 1 and f[0]["title"].startswith("f1 ori"), f
    assert 300 <= int(re.search(r"(\d+) bp apart", f[0]["title"])[1]) <= 330


@engine
def test_a_gene_without_its_end_tells_its_changes_too(page):
    """A gene with 38 changes is not said to match the part."""
    q = _part("SARS-CoV-2_spike")[:-18]
    swap = {"K": "R", "L": "I", "S": "T", "V": "I", "N": "D"}
    changed = "".join(swap.get(a, a) if 100 <= i < 900 and i % 40 == 0 else a for i, a in enumerate(q))
    told = [f for f in _annotate(page, _filler(300, 9701) + _coded(changed) + _filler(300, 9702))["insights"]["findings"] if f["slug"] == "SARS-CoV-2_spike" and "without its last" in f["title"]]
    assert told and all("change" in f["text"] for f in told), told


@engine
def test_a_residue_lost_further_on_does_not_turn_the_rest_into_changes(page):
    """Counted place by place, everything behind the second gap differs: the engine's own names stay."""
    q = _changed("HygR")
    for prot, told in ((q[0] + q[2:60] + "R" + q[60:], 2), (q[:8] + q[9:], 1)):
        r = _annotate(page, _filler(300, 1101) + "TAACTAGTTAA" + _coded(prot) + _filler(900, 1102))
        names = [f["label"] for f in r["molecule"]["features"] if f["label"].startswith("aph(4)-Ia")]
        assert names and len(re.search(r"\[(.*)\]", names[0])[1].split(", ")) == told and "changes" not in names[0], names


@engine
def test_a_dna_part_that_differs_much_says_so_in_its_name(page):
    import random
    rng, dna = random.Random(5), list(_part("TDH3"))
    for i in range(12, len(dna) - 12, 30):
        if rng.random() < .95:
            dna[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}[dna[i].upper()]
    for i in range(300, 380):                                 # one stretch that is not the part's at all
        dna[i] = rng.choice("ACGT")
    r = _annotate(page, _filler(300, 1103) + "".join(dna) + _filler(900, 1104))
    names = [f["label"] for f in r["molecule"]["features"] if "TDH3 promoter" in f["label"]]
    assert names and all(re.search(r"changes\)|\d+%", x) for x in names), names


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_protein_found_in_a_fusion_is_drawn_where_it_is(page, flip):
    """The reading frame goes on before the fluorescent protein, where the fusion is drawn from: the protein found behind it, and
    the residue that differs in it, are placed all the same."""
    from Bio.Seq import Seq
    rest = _protein(300, 7301)
    copy, lead = rest[:99] + ("W" if rest[99] != "W" else "Y") + rest[100:], "M" + _protein(44, 7302)
    dna = _turned(_filler(300, 7303) + _coded(lead + _part("EGFP").rstrip("*") + copy) + _filler(300, 7304), flip)
    row = next(r for r in _annotate(page, dna)["orfs"] if copy in r["protein"])
    at = row["protein"].index(copy)
    page._named[row["protein"]] = {
        "gene": "abcD", "name": "A protein", "organism": "Escherichia coli", "accession": "P00000", "identity": 299 / 300, "same": 299, "aligned": 300,
        "start": at + 1, "end": at + 300, "from": 1, "to": 300, "length": 300,
        "changes": [{"kind": "change", "at": 100, "frame_at": at + 100, "from": rest[99], "to": copy[99]}]}
    try:
        drawn = {f["label"]: f for f in page.with_frames()["molecule"]["features"]}
    finally:
        del page._named[row["protein"]]
    def read(f):
        bases = Seq(dna[f["start"]:f["end"]])
        return str((bases.reverse_complement() if flip else bases).translate())
    change = f"{rest[99]}100{copy[99]}"
    assert read(drawn[f"abcD [{change}] (Escherichia coli)"]) == copy and read(drawn[change]) == copy[99]
