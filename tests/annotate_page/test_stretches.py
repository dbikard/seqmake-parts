"""Unexplained stretches, reading frames, and open reading frames."""

import json
import re

import pytest

from helpers import ROOT, _annotate, _changed, _coded, _filler, _open, _orfs, _part, _protein, _turned, engine


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_stop_codon_in_a_gene_is_no_frame_shift(page, flip):
    """The Tn5 transposase left on many vectors has a stop codon near its end, in the gene's own frame."""
    q = _part("Tn5_transposase").rstrip("*")
    told = lambda mid, k: " ".join(x["text"] for x in _annotate(page, _turned(_filler(300, 7101) + _coded(q[386:450]) + mid + _coded(q[450 + k:470]) + _filler(300, 7102), flip))["insights"]["findings"])
    stop = told("TAA", 1)
    assert f"A stop codon stands where the part has {q[450]}451" in stop and "another frame" not in stop, stop
    assert "goes on in another frame" in told("G", 0)


@pytest.mark.xfail(reason="seqmake's engine: a fusion must not start inside a promoter", strict=False)
@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_frame_does_not_start_inside_a_promoter(page, flip):
    from Bio.Seq import Seq
    cag = _part("CAG_promoter")
    k = len(cag) - 60                       # an ATG in the promoter's intron, open into the gene behind it
    cag = cag[:k] + "ATG" + cag[k + 3:]
    tail = cag[k:].replace("TAG", "TCG").replace("TGA", "TCA").replace("TAA", "TCA")
    gap = "GCC" * 4 + "G" * (-len(tail) % 3) + "GCCACC"
    seq = _filler(300, 161) + cag[:k] + tail + gap + _coded("M" + "PKKKRKVGS" * 5 + _changed("iRFP713")) + _filler(300, 162)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    for turn in (0, 900, 2500):
        s = seq[turn:] + seq[:turn]
        r = _annotate(page, s)
        for f in r["molecule"]["features"]:
            if f["type"] == "CDS" and "iRFP713" in f["label"]:
                x = Seq((s + s)[f["start"]:f["end"] if f["end"] > f["start"] else f["end"] + len(s)])
                x = x if f["strand"] > 0 else x.reverse_complement()
                assert str(x.translate()).startswith(("MPKKKRKV", "PKKKRKV", _changed("iRFP713")[:8])), (turn, f["label"])


@engine
def test_short_stretches_are_not_hidden(page):
    r = _annotate(page, _part("pUC_ori") + _filler(200, 165) + _part("CMV") + _coded(_changed("EGFP")) + _filler(150, 166))
    assert [round(g["length"], -1) for g in r["insights"]["short_gaps"]] == [200, 150]


@engine
def test_a_frame_through_a_recombination_site_is_one_protein(page):
    attb = _part("Gateway_attB2")

    mid = next(x + attb + y for x in ("", "G", "GG") for y in ("", "C", "CC") if (len(x + attb + y)) % 3 == 0
               and not {(x + attb + y)[i:i + 3] for i in range(0, len(x + attb + y) - 2, 3)} & {"TAA", "TAG", "TGA"})
    gaps = _annotate(page, _filler(300, 323) + _open(300, 3) + mid + _open(280, 4)[3:] + "TAA" + _part("pUC_ori") + _filler(300, 324))["insights"]["unexplained"]
    assert sum(g["orf_aa"] > 560 for g in gaps) >= 2


@engine
def test_a_gene_and_its_mirror_frame_are_both_reported(page):
    import random
    r = random.Random(9)
    body = "".join(r.choice(["GCC", "GAC", "GTC", "GGC", "ACC"]) for _ in range(298))     # open on both strands
    g = _annotate(page, _filler(300, 351) + "ATG" + body + "CAT" + "TAA" + _part("pUC_ori") + _filler(300, 352))["insights"]["unexplained"][0]
    assert g["orf_aa"] >= 290 and g["rival_aa"] >= 290


@engine
def test_a_broken_gene_is_not_called_another_form_in_one_frame(page):
    gene = _coded(_changed("pC194_RepH"))
    for at in (645, 300):
        r = _annotate(page, _filler(300, 391) + gene[:at] + gene[at + 1:] + _filler(300, 392))
        told = [f for f in r["insights"]["findings"] if f["slug"] == "pC194_RepH"]
        assert [f["kind"] for f in told] == ["broken"], told


@engine
def test_a_frame_does_not_start_inside_its_promoter(page):
    cmv = json.loads(next((ROOT / "parts").glob("*/CMV_pcDNA3_form.json")).read_text())["sequence"].upper()
    for gap in ("GCTAGCCACC", "GCTAGCCACCG", "GCTAGCCACCGC"):
        r = _annotate(page, _filler(300, 411) + cmv + gap + _open(300, 9) + "TAA" + _filler(300, 412))
        assert max(g["orf_aa"] for g in r["insights"]["unexplained"]) <= 301


@engine
def test_a_his_tag_behind_an_open_leader_stays(page):
    s = _filler(300, 901) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 3)[:-3] + "ATGCATCATCATCATCATCAC" + _coded("GSTM" + "ADEKLVQWNTRSGIPF" * 20) + "TAA" + _filler(300, 902)
    assert any(f["label"].startswith("6xHis") for f in _annotate(page, s)["molecule"]["features"])


@engine
def test_an_open_frame_before_a_gene_is_no_fusion(page):
    s = _filler(300, 941) + "ATG" + _coded(_protein(400, 7) + _changed("EGFP")) + _filler(900, 942)
    r = _annotate(page, s)
    gap = next(g for g in r["insights"]["unexplained"] if g["into"])
    assert gap["opens"] and any(f["kind"] == "open_before" and f["slug"] == "EGFP" for f in r["insights"]["findings"])
    r = _annotate(page, s.replace(_coded(_changed("EGFP")), _coded(_changed("EGFP")[1:])))        # no start codon of its own
    assert not any(f["kind"] == "open_before" for f in r["insights"]["findings"])


@engine
def test_what_is_said_of_a_reading_frame_is_where_it_starts_and_stops(page):
    # wholly in the stretch, over the origin of numbering, and the tail of large T antigen
    gene = _coded("M" + _protein(200, 1030))
    # serine and leucine codons that are stops on the other strand, so that only one frame is open
    gene = "TAACTAGCTAA" + "".join({"S": "TCA", "L": "TTA"}.get(a, gene[3 * i:3 * i + 3]) for i, a in enumerate("M" + _protein(200, 1030))) + gene[603:]
    r = _annotate(page, _filler(289, 1011) + gene + _filler(400, 1012))
    g = r["insights"]["unexplained"][0]
    gene = gene[11:]
    assert g["orf"] == [301, 300 + len(gene)] and "in it, from 301 to" in g["frame"], g["frame"]
    s = gene[200:] + _filler(689, 1012) + "TAACTAGCTAA" + gene[:200]
    g = _annotate(page, s)["insights"]["unexplained"][0]
    assert g["orf"] == [len(s) - 199, len(gene) - 200], g["frame"]
    tail = "EDPKDFPSELLSFLSHAVFSNRTLACFAIYTTKEKAALLYKKIMEKYSVTFISRHNSYNHNILFFLTPHRHRVSAINNYAQKLCTFSFLICKGVNKEYLMYSALTRDPFSVIEESLPGGLKEHDFNPE"
    r = _annotate(page, _filler(300, 1013) + _coded("MPSSDDEATADSQHSTPPKKKRKV" + tail) + _filler(900, 1014))
    assert not any("read as one protein" in g["frame"] for g in r["insights"]["unexplained"])


@engine
def test_six_histidines_in_another_frame_of_a_gene_are_no_tag(page):
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    # ...S TTT TTT E...: read one base on, the threonines are histidines
    gene = _coded("M" + _protein(120, 1508)) [:-3] + "TCATCACCACCACCACCACCACTGA" + "AG" + _coded(_protein(80, 1509))
    s = _filler(400, 1510) + gene + _filler(900, 1511)
    at = s.index("CACCACCACCACCACCAC")
    for shift, tags in ((1, 0), (0, 1)):
        rec = SeqRecord(Seq(s), id="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        start = 400 + (at - 400) % 3 + shift
        rec.features = [SeqFeature(SimpleLocation(start, start + 600, 1), type="CDS", qualifiers={"gene": ["lacA"]})]
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        assert sum(p["slug"] == "6xHis" for p in r["parts"]) == tags, (shift, r["parts"])


@engine
def test_a_cat_repeat_deep_in_a_short_frame_is_no_tag(page):
    frame = lambda n: "TAA" + "ATG" + _coded(_protein(n, 2611))[:-3] + "CATCATCATCATCATCAT" + _coded(_protein(19, 2612))
    tags = lambda s: [f["label"] for f in _annotate(page, _filler(500, 2613) + s + _filler(500, 2614))["molecule"]["features"] if "His" in f["label"]]
    assert not tags(frame(15))
    assert tags(frame(4))


@engine
def test_residues_between_a_piece_and_its_rest_are_told_in_the_same_frame(page):
    q = _part("Protein_A_tag")
    s = _filler(300, 2751) + "ATG" + _coded(q[:123] + "TR" + q[123:181] + _protein(90, 2752)) + "TAA" + _filler(300, 2753)
    t = [f["text"] for f in _annotate(page, s)["insights"]["findings"] if "Protein A" in f["title"]]
    assert not any("another frame" in x for x in t), t


@engine
def test_a_long_reading_frame_goes_on_into_the_stretch(page):
    long = _protein(2300, 2821)
    s = _part("pUC_ori") + _filler(400, 2822) + _coded(_part("mTurquoise2") + long) + "TAA" + _filler(500, 2823)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "goes on into this stretch" in told and "stop codon after" not in told, told


@engine
def test_frames_that_are_seldom_genes_are_not_told(page):
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2831) + _coded(_protein(130, 2832)) + "TAA" + _filler(500, 2833))
    assert not any("open reading frame" in g["frame"] for g in r["insights"]["unexplained"])


@engine
def test_a_frame_that_stops_near_the_end_of_the_stretch_is_not_called_open(page):
    s = _part("pUC_ori") + _filler(400, 3021) + _coded(_part("mTurquoise2") + _protein(180, 3022)) + "TAA" + _part("T7_terminator") + _filler(300, 3023)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "goes on into this stretch" in told and "stop codon after" not in told, told


@engine
def test_a_frame_over_the_origin_starts_behind_the_promoter(page):
    gene = "ATG" + _coded(_protein(400, 3211)) + "TAA"
    whole = _part("mPGK_promoter") + _filler(20, 3212) + gene + _filler(500, 3213) + _part("pUC_ori") + _filler(300, 3214)
    cut = len(_part("mPGK_promoter")) + 200
    told = " ".join(g["frame"] for g in _annotate(page, whole[cut:] + whole[:cut])["insights"]["unexplained"])
    assert "401 codons" in told or "401 amino acids" in told, told


@engine
def test_every_long_frame_of_a_stretch_is_told(page):
    # codons drawn at random, as in real genes: the other frames are closed
    import random
    from Bio.Data.CodonTable import standard_dna_table
    codons = sorted(standard_dna_table.forward_table)
    gene = lambda size, seed: "ATG" + "".join(random.Random(seed).choices(codons, k=size)) + "TAA"
    genes = _filler(60, 3300) + gene(300, 3310) + _filler(60, 3303) + gene(340, 3311)
    told = [g["frame"] for g in _annotate(page, _part("pUC_ori") + _filler(200, 3301) + genes + _filler(200, 3302))["insights"]["unexplained"]]
    assert any("Another long frame" in t and "301 amino acids" in t for t in told), told


@engine
def test_a_frame_that_starts_in_the_last_base_of_a_site_is_whole(page):
    import random
    from Bio.Data.CodonTable import standard_dna_table
    gene = "TG" + "".join(random.Random(3421).choices(sorted(standard_dna_table.forward_table), k=300)) + "TAA"
    s = _part("Gateway_attL1").rstrip("A") + "A" + gene + _filler(500, 3422) + _part("pUC_ori") + _filler(200, 3423)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "301" in told, told


@engine
def test_the_frame_of_a_named_relative_goes_by_its_name(page):
    q = _part("mTurquoise2")
    s = _part("pUC_ori") + _filler(300, 3631) + "ATG" + _coded(q[1:146] + "I" + q[147:] + _protein(250, 3632)) + "TAA" + _filler(300, 3633)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "mTurquoise2" not in told, told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_tag_behind_the_stop_of_an_unnamed_frame_says_so(page, flip):
    tag, orf = "CATCATCACCATCACCAC", _open(300, 5)
    told = lambda s: [f for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if f["kind"] == "unfused"]
    s = _filler(300, 2731) + orf + "TAAGGATCCGAATTCGAGCTAA" + tag + "TGA" + _filler(300, 2732)
    assert [f["title"] for f in told(s)] == ["A stop codon lies before the His tag (6xHis)"]
    assert not told(_filler(300, 2731) + orf + "GGATCCGAATTC" + tag + "TGA" + _filler(300, 2732))        # on the protein


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_resistance_gene_with_a_stretch_left_out_is_no_marker(page, flip):
    gene = _coded(_changed("kanR_Tn903"))
    s = _part("p15A") + _filler(300, 2761) + gene[:3 * 103] + gene[3 * 185:] + _filler(400, 2762)
    x = _annotate(page, _turned(s, flip))["insights"]
    told = [f for f in x["findings"] if f["kind"] == "broken"]
    assert [f["title"] for f in told] == ["KanR (aph(3')-Ia) without residues 104\u2013185"] and told[0]["end"] - told[0]["start"] + 1 in (len(gene) - 246, len(gene) - 249)
    assert not any("Kan" in m for m in x["profile"]["markers"])


@engine
def test_a_frame_through_worm_introns_is_not_read(page):
    intron = "GTAAGTTTAAACAGTTCGGTACTAACTAACCATACATATTTAAATTTTCAG"
    r = _annotate(page, _filler(300, 6121) + _open(150, 9) + intron + _open(150, 10)[3:] + _filler(300, 6122))
    assert "C. elegans vectors" in json.dumps(r) and "open reading frame of" not in " ".join(g.get("frame", "") for g in r["insights"]["unexplained"])


@engine
def test_an_intron_that_is_open_in_the_frame_is_no_other_form(page):
    gene, intron = _coded(_part("CRY2PHR").rstrip("*")), "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    at = 3 * 250
    r = _annotate(page, _filler(400, 9101) + gene[:at] + intron + gene[at:] + _filler(400, 9102))
    told = [f for f in r["insights"]["findings"] if f.get("slug") == "CRY2PHR"]
    assert not any("nother form" in f["title"] for f in told), told


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("by", [0, 700])
def test_an_open_reading_frame_without_a_part_is_a_feature(page, flip, by):
    """On both strands, and over the first base of a circle: on the map, in the list and in the GenBank file."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    gene = _open(300, 7001)
    s = _turned("TAA" + _filler(297, 7002) + "TAACTAACTAA" + gene + "TAA" + _part("pUC_ori") + _filler(300, 7003), flip, by)
    r, orfs, drawn = _orfs(page, s)
    o = next(o for o in orfs if o["codons"] == 300)
    assert o["protein"] == str(Seq(gene).translate()) and o["strand"] == "-+"[not flip] and o["label"] == "ORF (300 codons)"
    assert (o["start"] > o["end"]) == (by == 700)
    assert (o["start"] - 1, o["end"], -1 if flip else 1) in drawn
    f = next(f for f in SeqIO.read(io.StringIO(r["genbank"]), "genbank").features if f.qualifiers.get("label") == [o["label"]])
    assert f.type == "CDS" and "open reading frame" in f.qualifiers["note"][0]
    assert str(f.extract(Seq(s)).translate()) == o["protein"] + "*" and f.qualifiers["translation"] == [o["protein"]]
    # the panel of unexplained stretches does not tell it again
    inside = lambda g: (o["start"] - g["start"]) % len(s) < g["length"] or (g["start"] - o["start"]) % len(s) < 903
    assert r["insights"]["unexplained"] and not any(inside(g) or "300 codons" in g["frame"] for g in r["beside"]), r["beside"]


@engine
def test_a_frame_inside_a_known_part_is_not_drawn(page):
    r, orfs, drawn = _orfs(page, _filler(300, 7011) + _part("pUC_ori") + _coded(_part("mCherry").rstrip("*")) + _filler(300, 7012))
    assert any(p["slug"] == "mCherry" for p in r["parts"]) and not r["orfs"] and not drawn, r["orfs"]


@engine
def test_the_visitor_chooses_which_frames_to_show(page):
    """Shorter ones, other start codons or none: map, list and download follow, without another annotation."""
    s = (_filler(300, 7031) + "TAACTAACTAA" + _open(120, 7032) + "TAACTAACTAA" + "GTG" + _open(200, 7034)[3:].replace("ATG", "GCG")
         + "TAA" + _part("pUC_ori") + _filler(300, 7033))
    ask = lambda **k: {**json.loads(page.frames(json.dumps({"shown": True, "least": 150, "alt": False, **k}))), **json.loads(page.rest())}
    def shown(r):
        rows = {o["label"] for o in r["orfs"]}
        assert rows == {f["label"] for f in r["molecule"]["features"] if f["label"].startswith("ORF (")}
        assert all(x in r["genbank"] for x in rows) and r["genbank"].count("open reading frame found") == len(rows)
        return rows
    first = shown(_annotate(page, s))
    assert "ORF (120 codons)" not in first and first == shown(ask())
    assert shown(ask(least=100)) >= first | {"ORF (120 codons)"}
    alt = ask(alt=True)
    assert "ORF (200 codons)" in shown(alt) and "ORF (200 codons)" not in shown(ask(least=100))
    assert next(o for o in alt["orfs"] if o["codons"] == 200)["protein"][0] == "M" and "/transl_table=11" in alt["genbank"]
    assert not shown(ask(shown=False)) and shown(ask()) == first
    # given with the plasmid, the same choice holds
    assert shown({**json.loads(page.annotate(s.encode(), "", True, '{"least": 100}')), **json.loads(page.rest())}) == shown(ask(least=100))


@engine
def test_a_frame_fused_to_a_known_protein_is_listed_once(page):
    s = _filler(300, 7041) + "TAACTAACTAA" + _open(300, 7042) + _coded(_part("mCherry").rstrip("*")) + _part("pUC_ori") + _filler(300, 7043)
    r, orfs, _ = _orfs(page, s)
    o, = [o for o in orfs if o["codons"] > 500 and o["strand"] == "+"]      # the made-up gene is open on the other strand too
    assert any("mCherry" in x for x in o["holds"]), o["holds"]
    whole = [f for f in r["molecule"]["features"] if f["type"] == "CDS" and f["strand"] == 1 and f["end"] - f["start"] > 1500]
    assert len(whole) == 1 and (whole[0]["start"] + 1, whole[0]["end"]) == (o["start"], o["end"]), whole


@engine
def test_a_stretch_left_out_or_put_in_is_no_residue_change(page):
    gene, put = _coded(_changed("kanR_Tn903")), _coded("ADEKLVQWNTRSGIPF" * 2)
    say = lambda g: _annotate(page, _part("p15A") + _filler(300, 2761) + g + _filler(400, 2762))["insights"]
    x = say(gene[:309] + gene[555:])
    assert "KanR (aph(3')-Ia) without residues 104\u2013185" in [f["title"] for f in x["findings"]] and not x["profile"]["markers"]
    x = say(gene[:309] + put[:96] + gene[309:])
    assert not any("residue change" in f["title"] for f in x["findings"]), [f["title"] for f in x["findings"]]


@engine
def test_a_marker_behind_a_2a_whose_frame_is_closed_is_worth_checking(page):
    s = _filler(400, 2711) + "TAA" + _coded(_part("P2A")) + _coded(_part("PuroR"))[3:] + _filler(500, 2712)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if "has no start codon here" in f["title"])
    assert f["tone"] == "check" and "stop codon comes before it" in f["text"]


@engine
@pytest.mark.parametrize("flip, cut", [(False, 0), (True, 0), (False, 900), (True, 900)])
def test_a_protein_found_in_a_part_of_a_frame_is_drawn_where_it_lies(page, flip, cut):
    """Swiss-Prot names 200 of 300 residues: the name must not stand over the whole frame, also across the origin."""
    prot = "M" + _protein(299, 2341)
    dna = _coded(prot)
    s = _part("pUC_ori") + _filler(300, 2342) + dna + _filler(300, 2343)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    s = s[cut + 600:] + s[:cut + 600]
    r = _annotate(page, s)
    row, = (x for x in r["orfs"] if prot[40:260] in x["protein"])
    k = row["protein"].index(prot[50:60])
    hit = {"accession": "P00000", "entry": "X", "gene": "abcD", "name": "Test protein", "organism": "Escherichia coli", "same": 200, "aligned": 200,
           "identity": 1.0, "changes": [], "start": k + 1, "end": k + 200, "from": 1, "to": 200, "length": 200, "also": []}
    page._named[row["protein"]] = hit
    try:
        got = json.loads(page.frames("{}"))
    finally:
        del page._named[row["protein"]]
    f, = (x for x in got["molecule"]["features"] if x["label"] == "abcD (Escherichia coli)")
    ring = s + s
    end = f["end"] if f["end"] > f["start"] else f["end"] + len(s)
    bases = ring[f["start"]:end]
    if f["strand"] == -1:
        from Bio.Seq import Seq
        bases = str(Seq(bases).reverse_complement())
    from Bio.Seq import Seq
    assert str(Seq(bases).translate()) == prot[50:250]
    whole, = (x for x in got["molecule"]["features"] if x["label"] == f.get("parent"))
    assert re.fullmatch(r"\[\d+ aa\]-abcD \(Escherichia coli\)-\[\d+ aa\]", whole["label"])
