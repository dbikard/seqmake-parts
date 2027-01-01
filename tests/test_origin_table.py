"""The page of origins side by side says what data/replicons.json says, and nothing for an unknown pair."""
import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.build import catalog
from plasmidpedia.paths import BUILT
from plasmidpedia.website import origin_table
from plasmidpedia.website.statements import copy_numbers

DATA = origin_table.load()
PARTS = {p["slug"]: p for p in json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
PAGE = origin_table.body(DATA, PARTS, catalog.load_hosts(), copy_numbers)
FIRST, REST = origin_table.split(DATA)


def test_every_known_pair_is_on_the_page():
    assert all({p["a"], p["b"]} <= set(FIRST) or p in REST for p in DATA["pairs"])
    table = PAGE.split("</table>")[0]
    known = {frozenset((p["a"], p["b"])) for p in DATA["pairs"]} & {frozenset((a, b)) for a in FIRST for b in FIRST}
    # a pair stands in two cells, a pair of an origin with itself in one
    assert table.count("<td><button ") == sum(2 if len(k) == 2 else 1 for k in known)
    assert table.count(": not known</span>") == len(FIRST) ** 2 - table.count("<td><button ")


def test_a_mark_says_what_the_record_says():
    say = lambda a, b: origin_table.best(origin_table.between(DATA, a, b))  # noqa: E731
    assert not say("ColE1", "ColE1")["compatible"] and say("ColE1", "p15A")["compatible"] and say("CloDF13", "pSC101") is None
    assert "Two plasmids with ColE1 / pMB1 / pUC: incompatible, shown by experiment" in PAGE


def test_no_origin_of_the_table_is_left_open_with_itself():
    assert all(origin_table.between(DATA, r, r) for r in FIRST)
    assert "Two plasmids with CloDF13: incompatible, according to the cited source" in PAGE


def test_copy_numbers_run_from_the_lowest_to_the_highest_measured():
    text = lambda r: origin_table.copies(DATA["replicons"][r], PARTS, copy_numbers)  # noqa: E731
    assert text("R6K") == [("15 to 250", "")]                # two strains, two numbers: never only one of them
    assert text("ColE1")[0] == ("7.3 to 55", "ColE1") and "pUC" in text("ColE1")[1][1]
    assert text("ColA") == []


def test_every_mark_and_number_opens_its_references():
    boxes = dict(re.findall(r'<div popover id="([^"]+)"(.*?)</div>', PAGE, re.S))
    opened = set(re.findall(r'popovertarget="([^"]+)"', PAGE))
    assert opened == set(boxes) and len(boxes) > len(DATA["pairs"])
    for p in DATA["pairs"]:
        shown = next(boxes[k] for k in (f'{p["a"]}--{p["b"]}', f'{p["b"]}--{p["a"]}') if k in boxes)
        for s in p["sources"]:
            assert html.escape(s["quote"]) in shown and html.escape(origin_table.replicons.source(s)["url"]) in shown
    assert "Lin-Chao et al. 1992" in PAGE and ">PMID " not in PAGE          # a paper goes by its authors


def test_a_new_pair_shows_by_itself():
    """The page is written from the data: nothing else has to be edited."""
    new = {"a": "CloDF13", "b": "pSC101", "compatible": True, "host": "e_coli", "tested": True,
           "sources": [{**DATA["pairs"][0]["sources"][0], "quote": "a passage of a new paper", "tested": True}]}
    page = origin_table.body({**DATA, "pairs": [*DATA["pairs"], new]}, PARTS, catalog.load_hosts(), copy_numbers)
    assert page.count('popovertarget="CloDF13--pSC101" title="') == 2 and "a passage of a new paper" in page


def test_every_link_leads_to_a_part():
    assert {m for m in re.findall(r'href="\.\./parts/([^/?"]+)/#compatibility"', PAGE)} <= set(PARTS)
