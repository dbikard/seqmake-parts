"""The search box takes a sequence as well as a name: it says which part it is, which parts hold it, or annotates it."""
import json
import random
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
FLIP = str.maketrans("ACGT", "TGCA")


def seq(slug):
    return json.loads(next((ROOT / "parts").glob(f"*/{slug}.json")).read_text(encoding="utf-8"))["sequence"]


def pad(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def page(address, browser):
    page = browser.new_page()
    page.base = address
    yield page
    page.close()


def paste(page, text, leaves=False):
    """What a visitor does: Ctrl+V in the box. Gives the lines offered, once the lookup has answered."""
    page.goto(page.base)
    page.evaluate("""(t) => { const d = new DataTransfer(); d.setData("text", t);
        const q = document.getElementById("q"); q.focus(); q.dispatchEvent(new ClipboardEvent("paste", {clipboardData: d, bubbles: true, cancelable: true})); }""", text)
    if leaves:
        return page.wait_for_url("**/annotate/**", wait_until="commit")
    page.wait_for_load_state("networkidle")
    page.wait_for_timeout(500)
    return [x.strip() for x in page.locator("#qlist li").all_inner_texts()]


def test_a_part_is_named_on_either_strand_and_enter_opens_it(page):
    s = seq("J23119")
    for text in (s, s.translate(FLIP)[::-1], ">my promoter\n" + s[:20] + "\n" + s[20:].lower()):
        rows = paste(page, text)
        assert rows[0].startswith("J23119") and "same sequence" in rows[0]
        assert rows[-1].startswith("Annotate this sequence")
    page.press("#q", "Enter")
    page.wait_for_url("**/parts/J23119/")


def test_a_change_is_counted(page):
    s = seq("J23119")
    row = next(r for r in paste(page, s[:17] + {"A": "C"}.get(s[17], "A") + s[18:]) if r.startswith("J23119"))
    assert "1 base differs" in row


def test_a_piece_finds_the_parts_that_hold_it(page):
    rows = paste(page, seq("ColE1")[200:240])
    assert any("contains your sequence" in r for r in rows) and "Annotate" in rows[-1]


def test_a_protein_part_is_found_from_its_dna_and_from_its_residues(page):
    codon = dict(zip("ARNDCQEGHILKMFPSTWYV", "GCG CGT AAC GAC TGC CAG GAA GGT CAC ATC CTG AAA ATG TTT CCG AGC ACC TGG TAC GTT".split()))
    rows = paste(page, "".join(codon[a] for a in seq("mScarlet")) + "TAA")
    assert "mScarlet" in rows[0] and "same protein" in rows[0]
    page.goto(page.base)
    page.fill("#q", "DYKDDDDK")
    page.wait_for_selector("#qlist li:has-text('same protein')")
    assert page.locator("#qlist li").first.inner_text().startswith("FLAG")


def test_a_fragment_with_a_part_and_more_is_for_the_annotation(page):
    rows = paste(page, pad(300) + seq("J23119") + pad(300, 2))
    assert rows[0].startswith("Annotate this sequence")
    assert any(r.startswith("J23119") and "inside your sequence" in r for r in rows)
    assert not any(r.startswith("J23108") for r in rows)        # one base away, at the place of the exact one


def test_a_sequence_nobody_knows_can_still_be_annotated(page):
    assert paste(page, pad(200, 7)) == ["Annotate this sequence 200 letters"]


def test_a_plasmid_goes_straight_to_the_annotation(site, page):
    fasta = (site / "annotate" / "example-pUC19.fasta").read_text()
    paste(page, fasta, leaves=True)


def test_a_name_is_still_a_name(page):
    page.goto(page.base)
    page.fill("#q", "GFP")
    page.wait_for_selector("#qlist li")
    assert "Annotate" not in " ".join(page.locator("#qlist li").all_inner_texts())


def test_the_lookup_sends_nothing(page):
    asked = []
    page.on("request", lambda r: asked.append((r.method, r.url, r.post_data)))
    secret = pad(120, 9)
    paste(page, secret)
    assert all(m == "GET" and d is None and u.startswith(page.base) and secret[:12] not in u.upper() for m, u, d in asked)


def test_the_page_filters_and_says_what_is_not_stated(page):
    def choose(fid, value, typed=""):
        page.click(f"[data-open={fid}]")
        if typed:
            page.fill("#fmenu input", typed)
        page.locator("#fmenu [role=option]").filter(has=page.get_by_text(value, exact=True)).click()

    def shown():
        return page.locator("section li:not([hidden])").count()

    page.goto(page.base + "parts/?t=origin&copies=1+to+10")
    page.wait_for_selector("#filters:not([hidden])")
    few = shown()
    assert 3 < few < 60 and page.inner_text("#fcount").startswith(f"{few} of ")
    assert "is not stated for" in page.inner_text("#nofact")
    choose("copies", "Not stated")
    assert not page.inner_text("#nofact") and shown() > 10 and "copies=not+stated" in page.url
    # the number beside a value is what choosing it leaves
    page.click("[data-open=host]")
    told = int(page.locator("#fmenu [role=option]").first.locator("small").inner_text())
    assert page.locator("#fmenu [role=listbox]").evaluate("e => e.scrollTop") == 0
    page.keyboard.press("ArrowDown")
    page.keyboard.press("Enter")
    assert shown() == told and not page.locator("#fmenu").is_visible()
    # another type drops the facts of the last one; many values are searched, in either case
    choose("t", "Recombination sites", "recombination s")
    assert "copies" not in page.url
    page.click("[data-drop=host]")
    choose("enzyme", "Cre", "cre")
    assert "loxP" in page.locator("section li:not([hidden]) a").all_text_contents() and shown() < 40
    page.click("#fclear")
    assert "enzyme" not in page.url and "t=recombination_site" in page.url
    page.click("[data-drop=t]")
    assert page.locator("[data-open]").count() == 2 and page.inner_text("#ptitle") == "All parts"
    page.click("[data-open=t]")
    page.keyboard.press("Escape")
    assert not page.locator("#fmenu").is_visible()


def test_a_few_bases_find_the_short_parts_that_hold_them(page):
    def typed(text):
        page.goto(page.base)
        page.fill("#q", text)
        page.wait_for_load_state("networkidle")
        page.wait_for_timeout(400)
        return page.locator("#qlist li").all_inner_texts()
    assert "contains your sequence" in typed("TAAGGAGG")[0] and typed("aggagg")[0].startswith("Shine-Dalgarno")
    assert "same sequence" in typed("taaggaggt")[0]
    none = typed("gattaca")                        # inside many longer parts by chance: that is not an answer
    assert len(none) == 1 and "at least 12 bases" in none[0]
    assert typed("gfp")[0].startswith(("GFP", "EGFP"))


def test_the_list_of_origins_leads_to_the_table_of_them(page):
    page.goto(page.base + "parts/?t=origin")
    page.click("#pabout a")
    assert page.inner_text("h1") == "Compatibility of plasmid origins"
    page.locator(".otable .yes").first.click()
    box = page.locator(".obox:popover-open")
    assert box.locator("q").count() >= 1 and "pubmed" in box.locator("li a").first.get_attribute("href")
    box.get_by_label("Close").click()
    assert box.count() == 0
    page.locator(".otable th a").first.click()
    assert page.url.endswith("#compatibility") and page.locator("#compatibility").count() == 1
