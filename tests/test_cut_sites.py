"""The page of a cloning site shows the enzymes that cut it, where, and the ends they leave."""
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.website import part_page


@pytest.fixture(scope="module")
def rows():
    seq = json.loads((next((ROOT / "parts").glob("*/MCS_pUC18_19.json"))).read_text(encoding="utf-8"))["sequence"]
    html = part_page.cut_table(seq, part_page.cut_sites_of_parts()["MCS_pUC18_19"])
    return {r[0]: r[1:] for r in (re.sub(r"</?(code|span)[^>]*>", "", x).replace("</td><td>", "|").strip("|").split("|")
                                  for x in re.findall(r"<tr><td>(.*?)</td></tr>", html))}


@pytest.mark.parametrize("enzyme,cut,end", [
    ("EcoRI", "G^AATTC", "5′ AATT"), ("KpnI", "GGTAC^C", "3′ GTAC"), ("Acc65I", "G^GTACC", "5′ GTAC"),
    ("SmaI", "CCC^GGG", "blunt"), ("PstI", "CTGCA^G", "3′ TGCA"), ("HindIII", "A^AGCTT", "5′ AGCT")])
def test_the_cut_and_the_overhang_are_the_enzymes_own(rows, enzyme, cut, end):
    assert rows[enzyme][1:] == [cut, end]


def test_only_enzymes_one_clones_with_are_listed(rows):
    assert "AbaSI" not in rows and "MspI" not in rows and 10 <= len(rows) <= 25


def test_a_long_stuffer_and_other_types_get_none():
    sites = part_page.cut_sites_of_parts()
    assert "stuffer_1_9_kb_pLKO" not in sites and "PT7" not in sites
