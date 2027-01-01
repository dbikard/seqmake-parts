"""The search box takes a sequence as well as a name: it says which part it is, which parts hold it, or annotates it."""
import functools
import http.server
import json
import random
import threading
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
FLIP = str.maketrans("ACGT", "TGCA")

pytestmark = pytest.mark.skipif(not (SITE / "assets" / "sequences.json").exists(), reason="site not built (plasmidpedia/website/build.py)")


def seq(slug):
    return json.loads(next((ROOT / "parts").glob(f"*/{slug}.json")).read_text(encoding="utf-8"))["sequence"]


def pad(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def site():
    sync_api = pytest.importorskip("playwright.sync_api")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(SITE)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        page = browser.new_page()
        page.base = f"http://127.0.0.1:{server.server_port}/"
        yield page
        browser.close()
    server.shutdown()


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


def test_a_part_is_named_on_either_strand_and_enter_opens_it(site):
    s = seq("J23119")
    for text in (s, s.translate(FLIP)[::-1], ">my promoter\n" + s[:20] + "\n" + s[20:].lower()):
        rows = paste(site, text)
        assert rows[0].startswith("J23119") and "same sequence" in rows[0]
        assert rows[-1].startswith("Annotate this sequence")
    site.press("#q", "Enter")
    site.wait_for_url("**/parts/J23119/")


def test_a_change_is_counted(site):
    s = seq("J23119")
    row = next(r for r in paste(site, s[:17] + {"A": "C"}.get(s[17], "A") + s[18:]) if r.startswith("J23119"))
    assert "1 base differs" in row


def test_a_piece_finds_the_parts_that_hold_it(site):
    rows = paste(site, seq("ColE1")[200:240])
    assert any("contains your sequence" in r for r in rows) and "Annotate" in rows[-1]


def test_a_protein_part_is_found_from_its_dna_and_from_its_residues(site):
    codon = dict(zip("ARNDCQEGHILKMFPSTWYV", "GCG CGT AAC GAC TGC CAG GAA GGT CAC ATC CTG AAA ATG TTT CCG AGC ACC TGG TAC GTT".split()))
    rows = paste(site, "".join(codon[a] for a in seq("mScarlet")) + "TAA")
    assert "mScarlet" in rows[0] and "same protein" in rows[0]
    site.goto(site.base)
    site.fill("#q", "DYKDDDDK")
    site.wait_for_selector("#qlist li:has-text('same protein')")
    assert site.locator("#qlist li").first.inner_text().startswith("FLAG")


def test_a_fragment_with_a_part_and_more_is_for_the_annotation(site):
    rows = paste(site, pad(300) + seq("J23119") + pad(300, 2))
    assert rows[0].startswith("Annotate this sequence")
    assert any(r.startswith("J23119") and "inside your sequence" in r for r in rows)
    assert not any(r.startswith("J23108") for r in rows)        # one base away, at the place of the exact one


def test_a_sequence_nobody_knows_can_still_be_annotated(site):
    assert paste(site, pad(200, 7)) == ["Annotate this sequence 200 letters"]


def test_a_plasmid_goes_straight_to_the_annotation(site):
    fasta = (SITE / "annotate" / "example-pUC19.fasta").read_text()
    paste(site, fasta, leaves=True)


def test_a_name_is_still_a_name(site):
    site.goto(site.base)
    site.fill("#q", "GFP")
    site.wait_for_selector("#qlist li")
    assert "Annotate" not in " ".join(site.locator("#qlist li").all_inner_texts())


def test_the_lookup_sends_nothing(site):
    asked = []
    site.on("request", lambda r: asked.append((r.method, r.url, r.post_data)))
    secret = pad(120, 9)
    paste(site, secret)
    assert all(m == "GET" and d is None and u.startswith(site.base) and secret[:12] not in u.upper() for m, u, d in asked)


def test_the_page_filters_and_says_what_is_not_stated(site):
    def choose(fid, value, typed=""):
        site.click(f"[data-open={fid}]")
        if typed:
            site.fill("#fmenu input", typed)
        site.locator("#fmenu [role=option]").filter(has=site.get_by_text(value, exact=True)).click()

    def shown():
        return site.locator("section li:not([hidden])").count()

    site.goto(site.base + "parts/?t=origin&copies=1+to+10")
    site.wait_for_selector("#filters:not([hidden])")
    few = shown()
    assert 3 < few < 60 and site.inner_text("#fcount").startswith(f"{few} of ")
    assert "is not stated for" in site.inner_text("#nofact")
    choose("copies", "Not stated")
    assert not site.inner_text("#nofact") and shown() > 10 and "copies=not+stated" in site.url
    # the number beside a value is what choosing it leaves
    site.click("[data-open=host]")
    told = int(site.locator("#fmenu [role=option]").first.locator("small").inner_text())
    assert site.locator("#fmenu [role=listbox]").evaluate("e => e.scrollTop") == 0
    site.keyboard.press("ArrowDown")
    site.keyboard.press("Enter")
    assert shown() == told and not site.locator("#fmenu").is_visible()
    # another type drops the facts of the last one; many values are searched, in either case
    choose("t", "Recombination sites", "recombination s")
    assert "copies" not in site.url
    site.click("[data-drop=host]")
    choose("enzyme", "Cre", "cre")
    assert "loxP" in site.locator("section li:not([hidden]) a").all_text_contents() and shown() < 40
    site.click("#fclear")
    assert "enzyme" not in site.url and "t=recombination_site" in site.url
    site.click("[data-drop=t]")
    assert site.locator("[data-open]").count() == 2 and site.inner_text("#ptitle") == "All parts"
    site.click("[data-open=t]")
    site.keyboard.press("Escape")
    assert not site.locator("#fmenu").is_visible()


def test_a_few_bases_find_the_short_parts_that_hold_them(site):
    def typed(text):
        site.goto(site.base)
        site.fill("#q", text)
        site.wait_for_load_state("networkidle")
        site.wait_for_timeout(400)
        return site.locator("#qlist li").all_inner_texts()
    assert "contains your sequence" in typed("TAAGGAGG")[0] and typed("aggagg")[0].startswith("Shine-Dalgarno")
    assert "same sequence" in typed("taaggaggt")[0]
    none = typed("gattaca")                        # inside many longer parts by chance: that is not an answer
    assert len(none) == 1 and "at least 12 bases" in none[0]
    assert typed("gfp")[0].startswith(("GFP", "EGFP"))


def test_the_list_of_origins_leads_to_the_table_of_them(site):
    site.goto(site.base + "parts/?t=origin")
    site.click("#pabout a")
    assert site.inner_text("h1") == "Compatibility of plasmid origins"
    site.locator(".otable .yes").first.click()
    box = site.locator(".obox:popover-open")
    assert box.locator("q").count() >= 1 and "pubmed" in box.locator("li a").first.get_attribute("href")
    box.get_by_label("Close").click()
    assert box.count() == 0
    site.locator(".otable th a").first.click()
    assert site.url.endswith("#compatibility") and site.locator("#compatibility").count() == 1
