"""The suggestion form, used as a visitor does: what it sends, and what it keeps back."""
import functools
import http.server
import json
import re
import threading
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pytest

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"


def test_the_guide_the_agents_are_sent_to_exists():
    js = (ROOT / "tools" / "site_templates" / "contribute.html").read_text(encoding="utf-8")
    guide = (ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
    assert "CONTRIBUTING.md" in js and "## Add a missing part" in guide
    for tool in re.findall(r"tools/\w+\.py", guide):
        assert (ROOT / tool).exists(), tool


@pytest.fixture(scope="module")
def page():
    if not (SITE / "pyodide").exists() or not (SITE / "assets" / "suggest.js").exists():
        pytest.skip("site not built (tools/build_site.py, then tools/fetch_pyodide.py)")
    sync_api = pytest.importorskip("playwright.sync_api")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(SITE)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        ctx = browser.new_context(permissions=["clipboard-read", "clipboard-write"])
        ctx.route("https://github.com/**", lambda r: r.fulfill(body="ok"))
        pg = ctx.new_page()
        pg.base = f"http://127.0.0.1:{srv.server_port}/"
        yield pg
        browser.close()
    srv.shutdown()


def sent(page):
    with page.context.expect_page() as new:
        page.click("#sg-gh")
    new.value.wait_for_load_state()
    url = new.value.url
    new.value.close()
    return url, {k: v[0] for k, v in parse_qs(urlparse(url).query).items()}


def test_a_story_suggestion_names_the_part_the_text_and_the_file(page):
    page.goto(page.base + "parts/lacZ_alpha/")
    page.locator(".story .sugbtn, .sugbtn[data-field=story]").first.click()
    page.fill("#sg-new", "Say which strain.")
    page.fill("#sg-src", "PMID 1093175")
    _, q = sent(page)
    now = page.inner_text("#sg-now")
    assert set(q) == {"title", "body"} and "lacZ_alpha" in q["title"] and len(now) > 50
    for text in ("lacZ_alpha", "story", now.split("\n")[0], "Say which strain.", "PMID 1093175"):
        assert text in q["body"], text                      # every box reaches GitHub
    file = re.search(r"stories/\S+?\.json", q["body"])[0]
    assert (ROOT / file).exists()
    page.keyboard.press("Escape")
    assert not page.locator("dialog[open]").count()


def test_nobody_is_named_unless_they_give_a_name(page):
    page.goto(page.base + "parts/lacZ_alpha/")
    page.locator(".story .sugbtn, .sugbtn[data-field=story]").first.click()
    assert "optional" in page.inner_text("#sg-whol") and page.input_value("#sg-who") == ""
    page.fill("#sg-new", "Say which strain.")
    url, q = sent(page)
    assert "Credit" not in q["body"]
    page.fill("#sg-who", "Jane Doe")
    assert "Jane Doe" in sent(page)[1]["body"]


def test_the_visitors_sequence_is_sent_only_if_they_tick_it(page):
    page.goto(page.base + "annotate/")
    insert = "GATTACACCTGAGTCA" * 60                       # nothing the catalog knows
    page.fill("#q", insert)
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.locator("#gaps .sugbtn").first.click()
    page.fill("#sg-name", "my insert")
    url, q = sent(page)
    assert set(q) == {"title", "body"} and "my insert" in q["title"] and "my insert" in q["body"]
    assert insert[:20] not in url
    page.check("#sg-priv")
    assert insert[:20] in page.inner_text("#sg-privt")      # shown before it is sent
    assert insert[:20] in sent(page)[1]["body"]


def test_a_feature_of_the_file_without_a_part_can_be_added_from_the_list(page):
    page.goto(page.base + "annotate/")
    gene = "ATG" + "GCTGAACGTTCTAAA" * 20 + "TAA"
    whole = "GATTACACCTGAGTCA" * 20 + gene + "CCTGATTACAGAGTCA" * 20
    rows = "".join(f"{i + 1:>9} {' '.join(whole[i:i + 60][k:k + 10] for k in range(0, 60, 10)).lower()}\n" for i in range(0, len(whole), 60))
    gb = (f"LOCUS       x {len(whole)} bp DNA circular SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n"
          f"     gene            321..{320 + len(gene)}\n                     /label=\"abcX\"\nORIGIN\n{rows}//\n")
    page.set_input_files("input[type=file]", {"name": "x.gb", "mimeType": "text/plain", "buffer": gb.encode()})
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    row = page.locator("#feats > li", has_text="abcX")
    row.locator("[data-suggest=missing]").click()
    assert page.input_value("#sg-name") == "abcX" and gene not in page.inner_text("dialog[open]")
    page.fill("#sg-ref", "PMID 26443021")
    page.fill("#sg-in", "Addgene 69669")
    _, q = sent(page)
    assert "PMID 26443021" in q["body"] and "Addgene 69669" in q["body"] and gene not in q["body"]
    page.check("#sg-priv")
    page.fill("#sg-ref", "")
    assert gene in sent(page)[1]["body"]
    page.keyboard.press("Escape")


def test_a_new_part_is_compared_with_the_catalog_before_it_is_sent(page):
    page.goto(page.base + "contribute/")
    page.click("main [data-suggest=missing]")
    assert page.evaluate("document.activeElement.id") == "sg-seq"
    origin = json.loads((ROOT / "parts/candidate/pUC_ori.json").read_text(encoding="utf-8"))["sequence"]
    other = origin[:300] + ("A" if origin[300] != "A" else "C") + origin[301:]
    for text, said in ((origin, "We have this one already: pUC ori."), (other, "Nearly the same as pUC ori: 1 base differs."),
                       ("GATTACACCTGAGTCA" * 10, "We found no part with this sequence.")):
        page.fill("#sg-seq", text)
        page.wait_for_function("t => document.getElementById('sg-same').textContent.startsWith(t)", arg=said)
    page.fill("#sg-name", "EGFP")
    page.wait_for_function("document.getElementById('sg-called').textContent.includes('EGFP')")
    page.fill("#sg-name", "my part")
    page.fill("#sg-new", "A test.")
    _, q = sent(page)
    assert "my part" in q["title"] and "GATTACACCTGAGTCA" in q["body"]
    page.fill("#sg-seq", "GenBank L09137")                  # an accession is a source, not a sequence
    page.wait_for_function("!document.getElementById('sg-same').textContent")
    _, q = sent(page)
    assert "GenBank L09137" in q["body"] and "GATTACACCTGAGTCA" not in q["body"]
    assert page.locator("dialog[open] .sg-act button").count() == 1
    page.keyboard.press("Escape")


def test_a_picked_sub_feature_says_what_it_is(page):
    page.goto(page.base + "annotate/?example=pUC19")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.locator("#feats button", has_text="pUC ori").first.click()
    page.locator("[data-kid]", has_text="pUC high-copy base T148").click()
    page.wait_for_selector(".plist li > p")
    seen = page.locator("[data-kid][aria-current]").bounding_box()          # the list has moved to it
    assert 0 <= seen["y"] < page.viewport_size["height"] - seen["height"]
    assert page.locator(".plist li > p").count() == 1 and "Every plasmid with the pUC origin has this base" in page.inner_text(".plist li > p")


def test_a_difference_of_the_copy_is_marked_as_one(page):
    """Not "EMCV IRES (32insA)", which may be the name of the part: the title gives the part, a tag the difference."""
    ires = json.loads(next((ROOT / "parts").glob("*/EMCV_IRES.json")).read_text(encoding="utf-8"))["sequence"]
    puc = "".join((SITE / "annotate" / "example-pUC19.fasta").read_text(encoding="utf-8").splitlines()[1:])
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}[ires[300]]
    seq = f"{puc}{ires[:32]}A{ires[32:]}{puc[600:680]}{ires[:300]}{other}{ires[301:]}"
    page.goto(page.base + "annotate/")
    page.set_input_files("input[type=file]", {"name": "t.fasta", "mimeType": "text/plain", "buffer": f">t\n{seq}\n".encode()})
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    titles = [x.strip() for x in page.locator("#feats button > b").all_inner_texts() if "EMCV" in x]
    change = f"{ires[300].lower()}301{other.lower()}"
    assert titles == ["EMCV IRES differs: 32insA", f"EMCV IRES differs: {change}"], titles
    page.locator("#feats button", has_text="32insA").first.click()
    card = page.inner_text("#feats .open .in")
    assert change not in card                                                                  # not the other copy's
    assert page.locator("[data-kid]", has_text="32insA").count() == 1                           # listed once, and not as a sub-feature
    assert card.index("Your copy") < card.index("32insA") < card.index("an extra A") < card.index("The usual vector copy")
    assert "Sub-features" not in card or "32insA" not in card.split("Sub-features")[1]
    if page.locator("#feats .open .story").count():
        assert "Your copy differs from it." in page.inner_text("#feats .open .story")            # the story is about the usual form
    page.locator("[data-kid]", has_text="32insA").click()
    told = page.inner_text(".mine .told")
    assert re.fullmatch(r"Your copy has an extra A here, after base 32 of the reference sequence\. At [\d,]+ of your plasmid\.", told), told


def test_a_shortened_part_says_how_much_of_it_is_left(page):
    """"bom (1-100)" says nothing to who does not know that bom has 141 bases."""
    seq = lambda slug: json.loads(next((ROOT / "parts").glob(f"*/{slug}.json")).read_text(encoding="utf-8"))["sequence"]
    puc = "".join((SITE / "annotate" / "example-pUC19.fasta").read_text(encoding="utf-8").splitlines()[1:])
    ires = seq("EMCV_IRES")
    text = f"{puc[:2400]}{ires[:32]}A{ires[32:400]}{puc[2400:]}"               # it cuts the resistance gene in two
    page.goto(page.base + "annotate/")
    page.set_input_files("input[type=file]", {"name": "t.fasta", "mimeType": "text/plain", "buffer": f">t\n{text}\n".encode()})
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    titles = [x.strip() for x in page.locator("#feats button > b").all_inner_texts()]
    page.locator("#feats button", has_text="EMCV").first.click()
    card = page.inner_text("#feats .open .in")
    kept = int(re.search(r"bases 1–(\d+) of 553;", card)[1])            # a few bases behind the cut may fit by chance
    assert 400 <= kept < 410 and f"the last {553 - kept} are missing" in card and "One base differs" not in card, card
    share = 100 * kept // 553
    assert f"EMCV IRES {share}% of the part differs: 32insA" in titles, titles
    assert page.frame_locator(".map iframe").locator("svg text", has_text=f"{share}% of EMCV IRES").count() == 1
    # in two pieces, neither says that the bases of the other are missing
    assert sum(x.startswith("blaTEM-116") and "% of the part" in x for x in titles) == 2, titles
    page.locator("#feats button", has_text="blaTEM-116").first.click()
    card = page.inner_text("#feats .open .in")
    assert re.search(r"this piece: residues \d+–\d+ of 286", card) and "missing" not in card, card
    # the file to download has the positions; it comes a moment after the map
    page.wait_for_function("document.getElementById('dlgb').hasAttribute('href')", timeout=30000)
    with page.expect_download() as got:
        page.click("#dlgb")
    assert f"EMCV IRES (1-{kept}" in Path(got.value.path()).read_text(encoding="utf-8")


def test_every_page_has_a_link_to_report_a_mistake(page):
    pages = [p for p in SITE.rglob("index.html") if "pyodide" not in p.parts]
    without = [str(p.relative_to(SITE)) for p in pages if 'data-suggest="mistake"' not in p.read_text(encoding="utf-8")
               and "http-equiv" not in p.read_text(encoding="utf-8")]
    assert len(pages) > 1000 and not without, without[:5]
    page.goto(page.base + "parts/EGFP/")
    page.locator("footer [data-suggest=mistake]").click()
    assert page.inner_text("#sg-t") == "Report a mistake"
    page.fill("#sg-new", "The excitation peak is wrong.")
    url, q = sent(page)
    assert "EGFP" in q["title"] and "The excitation peak is wrong." in q["body"]
    # an annotated plasmid fills the window and has no footer: the link is under its feature list
    page.goto(page.base + "annotate/")
    assert page.locator(".acts [data-suggest=mistake]").count() == 1


def test_the_copied_prompt_is_the_one_shown(page):
    page.goto(page.base + "contribute/")
    assert not page.locator("#agent-prompt").is_visible()
    page.click("[data-copyfrom=agent-prompt]")
    page.wait_for_function("document.querySelector('.toast.on')?.textContent.startsWith('Copied the prompt')")
    copied = page.evaluate("navigator.clipboard.readText()")
    page.click(".prompt summary")
    assert page.locator("#agent-prompt").is_visible() and copied.split() == page.inner_text("#agent-prompt").split()
    assert "main/CONTRIBUTING.md" in copied and "GitHub issue" in copied
