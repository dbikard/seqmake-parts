"""The page of origins side by side says what replicons.json says, and nothing for an unknown pair."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import build_site  # noqa: E402
import origin_table  # noqa: E402

DATA = origin_table.load()
PARTS = {p["slug"]: p for p in json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
PAGE = origin_table.body(DATA, PARTS, build_site.load_hosts(), build_site.copy_numbers)
FIRST, REST = origin_table.split(DATA)


def test_every_known_pair_is_on_the_page():
    assert all({p["a"], p["b"]} <= set(FIRST) or p in REST for p in DATA["pairs"])
    table = PAGE.split("</table>")[0]
    known = {frozenset((p["a"], p["b"])) for p in DATA["pairs"]} & {frozenset((a, b)) for a in FIRST for b in FIRST}
    # a pair stands in two cells, a pair of an origin with itself in one
    assert table.count("<td><a class=") == sum(2 if len(k) == 2 else 1 for k in known)
    assert table.count(": not known</span>") == len(FIRST) ** 2 - table.count("<td><a class=")


def test_a_mark_says_what_the_record_says():
    say = lambda a, b: origin_table.best(origin_table.between(DATA, a, b))  # noqa: E731
    assert not say("ColE1", "ColE1")["compatible"] and say("ColE1", "p15A")["compatible"] and say("CloDF13", "pSC101") is None
    assert "Two plasmids with ColE1 / pMB1 / pUC: incompatible, shown by experiment" in PAGE


def test_no_origin_of_the_table_is_left_open_with_itself():
    assert all(origin_table.between(DATA, r, r) for r in FIRST)
    assert "Two plasmids with CloDF13: incompatible, according to the cited source" in PAGE


def test_copy_numbers_run_from_the_lowest_to_the_highest_measured():
    text = lambda r: re.sub("<[^>]+>", " ", origin_table.copies(DATA["replicons"][r], PARTS, build_site.copy_numbers)).split()  # noqa: E731
    assert text("R6K") == ["15", "to", "250"]                # two strains, two numbers: never only one of them
    assert text("ColE1")[:4] == ["7.3", "to", "55", "ColE1"] and "pUC" in text("ColE1")
    assert text("ColA") == []


def test_every_link_leads_to_a_part():
    assert {m for m in re.findall(r'href="\.\./parts/([^/?"]+)/#compatibility"', PAGE)} <= set(PARTS)
