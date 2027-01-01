"""plasmidpedia/website/source_text.py: what a part page says first about where its sequence comes from."""
import html
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

from plasmidpedia.parts import read_parts
from plasmidpedia.website import source_text
from plasmidpedia.website.part_page import sourced_html

TEF = ("S78175 (kanMX module of Wach et al. 1994, deposited 1995, the oldest exact record) 43..386, identical over 344 bp: "
       "the TEF upstream region; pFA6a-kanMX4 AJ002680 115..458, pUG6 AF298793 141..484 and the other MX template vectors "
       "carry it identically. The A. gossypii genome (AE016817 complement(58674..59017); Dietrich et al. 2004) differs at "
       "4 positions: C at 215, G at 224 and AA at 343-344, where this form has G, C and CC.")


def _say(text, n, protein=False):
    s = source_text.read(text, n, protein)
    return s and source_text.sentence(s, n, protein)


def test_the_short_sentence_and_the_other_records():
    assert _say(TEF, 344) == "From GenBank S78175 (kanMX module of Wach et al. 1994), bases 43 to 386. All 344 bases match."
    a, b, c = source_text.read(TEF, 344, False).others
    assert (a.acc, a.about, a.start, a.end, a.differs) == ("AJ002680", "pFA6a-kanMX4", 115, 458, "")
    assert (b.acc, b.about) == ("AF298793", "pUG6")
    assert c.reverse and c.about == "A. gossypii genome" and c.differs.startswith("differs at 4 positions: C at 215")


@pytest.mark.parametrize("text,n,protein,said", [
    ("GenBank M28829 (Escherichia coli plasmid RSF1010) 866..1702, protein AAA26443.1, identical over 278 aa.", 278, True,
     "Translated from GenBank M28829 (Escherichia coli plasmid RSF1010), bases 866 to 1702, protein AAA26443.1. All 278 residues match."),
    ("UniProt P48431 (SOX2_HUMAN), the whole 317 aa.", 317, True, "From UniProt P48431 (SOX2_HUMAN), the whole 317-residue sequence."),
    ("Addgene 46107 4855..4864 (reverse strand), identical over 10 bp.", 10, False,
     "From Addgene 46107, bases 4855 to 4864, reverse strand. All 10 bases match."),
    ("GenBank NC_001140 (yeast chromosome VIII), reverse complement of 11..20.", 10, False,
     "From NCBI NC_001140 (yeast chromosome VIII), bases 11 to 20, reverse strand."),
])
def test_common_shapes(text, n, protein, said):
    assert _say(text, n, protein) == said


def test_the_strand_of_another_record_is_not_taken_for_the_main_one():
    s = source_text.read("Y11303 (pyrG gene) 1..9, identical over 9 bp. Same bases in the A. fumigatus genome "
                         "(NC_007195) 11..19, complement strand.", 9, False)
    assert not s.main.reverse and s.others[0].reverse


@pytest.mark.parametrize("text,n,protein", [
    ("UniProt P01868 (secreted mouse IGHG1), the whole 324 aa, with P74T.", 324, True),        # a change left unsaid
    ("J01830 (Tn10) 1546..1575, all but the last base.", 30, False),
    ("J01830 (Tn10) 1546..1580, identical over 30 bp.", 30, False),                            # 35 bases, not 30
    ("J01830 (Tn10), the tetA region, positions 1546..1575.", 30, False),                      # a span it did not read
    ("Kozak 1987 (PMID 3313277), abstract.", 10, False),
])
def test_no_short_sentence_when_something_would_be_lost(text, n, protein):
    assert source_text.read(text, n, protein) is None


@pytest.mark.parametrize("clause", [
    "Same bases in EF212294 (pSITE-2CA) 3889..4240",             # not as long as the part
    "M90093 is the oldest deposit behind that entry",
    "The older vector deposit X03174 may be the same",
])
def test_a_record_is_listed_only_when_the_text_is_plain(clause):
    assert source_text.read(f"J01830 (Tn10) 1..360, identical over 360 bp. {clause}.", 360, False).others == []


def _parts():
    for d in read_parts():
        if text := d.get("sequence_source"):
            yield d, text


def test_every_page_says_only_what_its_text_says_and_keeps_the_text():
    token = re.compile(r"\w*\d\w*(?:\.\w+)*")          # accessions, positions, lengths, years
    wrong = []
    for d, text in _parts():
        page = sourced_html({"sequence_source": text, "molecule": d["molecule"], "length": len(d["sequence"])})
        shown, _, full = page.partition("<details")
        plain = html.unescape(re.sub(r"<[^>]+>", " ", shown))
        written = set(token.findall(text))
        wrong += [(d["slug"], t) for t in token.findall(plain) if t not in written]
        if full and text not in html.unescape(re.sub(r"<[^>]+>", "", full)):
            wrong.append((d["slug"], "the full text is not under Details"))
        if not full:                       # nothing folded away: every accession and position is in view
            wrong += [(d["slug"], t) for t in written - {"100", str(len(d["sequence"]))} if t not in plain]
    assert not wrong, "\n".join(map(str, wrong))


def test_most_texts_have_a_short_sentence():
    read = [source_text.read(t, len(d["sequence"]), d["molecule"] == "protein") is not None for d, t in _parts()]
    assert sum(read) > 0.9 * len(read)


def test_an_entry_of_fpbase_is_read_by_its_name():
    s = source_text.read("FPbase 'ECFP' (fpbase.org/protein/ecfp; Heim et al. 1996), identical over 239 aa: an engineered fluorescent protein.", 239, True)
    assert source_text.sentence(s, 239, True) == "From FPbase ECFP (Heim et al. 1996). All 239 residues match."
