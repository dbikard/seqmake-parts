"""What the annotation page promises: the sequence stays in the browser, it works
offline once loaded, and nothing on the site depends on a lab's own registry."""
import re
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PAGE = ROOT / "website" / "annotate"


def test_the_only_way_out_is_the_ncbi_button():
    """The page's own code posts nothing: no fetch of anything but its own files, and
    one form, submitted by the visitor, that names what it sends."""
    files = [PAGE / "../pages/site.js", *sorted(f for f in PAGE.rglob("*") if f.suffix in (".js", ".py"))]
    assert PAGE / "page" / "main.js" in files
    code = "".join(f.read_text(encoding="utf-8") for f in files)
    assert not re.search(r"XMLHttpRequest|sendBeacon|WebSocket|EventSource|pyfetch|import (urllib|requests)", code)
    hosts = set(re.findall(r"https?://([a-z0-9.-]+)", code))
    # w3id: part identifiers, never fetched; pubmed: a source behind a finding, a link the visitor may follow, as is uniprot
    assert hosts <= {"blast.ncbi.nlm.nih.gov", "w3id.org", "pubmed.ncbi.nlm.nih.gov", "www.uniprot.org"}
    assert code.count("<form") == 1 and "Search at NCBI (sends this" in code


def test_the_counter_reads_nothing_a_visitor_gives():
    """count.js is the one file that sends on its own: it sees no input, no title, no message of a page."""
    code = re.sub(r"^\s*//.*$|\s// .*$", "", (PAGE / "../pages/count.js").read_text(encoding="utf-8"), flags=re.M)
    assert set(re.findall(r"https?://([a-z0-9.-]+)", code)) == {"plasmidpedia.goatcounter.com"}
    assert not re.search(r"title|\.value|textContent|innerText|innerHTML|detail|indexedDB|localStorage|querySelector|getElementById|location\.(search|hash)|\bSite\b", code)
    assert "new Event(what)" in (PAGE / "page" / "main.js").read_text(encoding="utf-8")      # an event that carries nothing


@pytest.mark.parametrize("asks_not_to_be_tracked", [False, True])
def test_the_public_site_counts_that_a_plasmid_was_annotated_and_nothing_of_it(site, browser, asks_not_to_be_tracked):
    import mimetypes
    from urllib.parse import parse_qs, urlsplit
    seq = "".join((site / "annotate" / "example-pUC19.fasta").read_text().splitlines()[1:])
    counted, elsewhere = [], []

    def answer(route):
        r, u = route.request, urlsplit(route.request.url)
        if u.hostname == "plasmidpedia.goatcounter.com":
            counted.append((r.url, r.post_data or "", r.headers.get("referer", "")))
            return route.fulfill(status=200, body="")
        if u.hostname != "plasmidpedia.github.io":
            elsewhere.append(r.url)
            return route.abort()
        f = site / u.path.lstrip("/")
        f = f / "index.html" if f.is_dir() else f
        return route.fulfill(status=200, body=f.read_bytes(), content_type=mimetypes.guess_type(f.name)[0] or "application/octet-stream") if f.exists() else route.fulfill(status=404)
    ctx = browser.new_context(service_workers="block")
    ctx.add_init_script("Object.defineProperty(Navigator.prototype, 'webdriver', {get: () => false});"
                        f"Object.defineProperty(Navigator.prototype, 'globalPrivacyControl', {{get: () => {str(asks_not_to_be_tracked).lower()}}});")
    ctx.route("**/*", answer)
    page = ctx.new_page()
    page.goto("https://plasmidpedia.github.io/annotate/?example-of=a-secret")
    page.set_input_files("#file", {"name": "secretfile.fasta", "mimeType": "text/plain", "buffer": f">secretplasmid\n{seq}\n".encode()})
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.goto("https://plasmidpedia.github.io/downloads/")
    with page.expect_download():
        page.click("a[href='plasmidpedia-ape.txt']")
    page.wait_for_timeout(300)
    ctx.close()
    assert not elsewhere
    if asks_not_to_be_tracked:
        assert not counted
        return
    asked = [{k: v[0] for k, v in parse_qs(urlsplit(u).query).items() if k != "rnd"} for u, _, _ in counted]
    assert asked == [{"p": "/annotate/"}, {"p": "annotated-a-plasmid", "e": "true"}, {"p": "/downloads/"},
                     {"p": "download/downloads/plasmidpedia-ape.txt", "e": "true"}]
    said = " ".join(" ".join(x) for x in counted)
    assert "secret" not in said and seq[:20] not in said


def test_nothing_shipped_refers_to_a_lab_registry():
    shipped = [*PAGE.iterdir(), *(f for f in (ROOT / "website" / "pages").iterdir() if f.is_file()), *(ROOT / "stories").glob("*.json"),
               *(ROOT / "plasmidpedia" / "website").glob("*.py"), ROOT / "plasmidpedia" / "build" / "catalog.py"]
    for f in shipped:
        text = f.read_text(encoding="utf-8") if f.is_file() else ""
        assert not re.search(r"seqmake-registry|seqmake\.toml|SEQMAKE_CONFIG|/mnt/|/home/(?!pyodide)", text), f.name


def test_offline_and_no_request_carries_the_sequence(site, address, browser):
    seq = "".join((site / "annotate" / "example-pUC19.fasta").read_text().splitlines()[1:])
    sent, errors = [], []
    ctx = browser.new_context()
    ctx.on("request", lambda r: sent.append((r.method, r.url, r.post_data or "")))
    page = ctx.new_page()
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(address + "annotate/")
    page.wait_for_function("/^Ready/.test(document.getElementById('status').textContent)", timeout=90000)
    ctx.set_offline(True)
    page.fill("#q", seq)
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=60000)
    page.wait_for_timeout(500)
    assert "AmpR" in page.inner_text("#feats") and page.locator("#feats li > button > span").count()
    # the viewer loads its own file a second time, inside its frame: offline too
    page.wait_for_function("""() => /Cut sites/.test(
        document.querySelector('.map iframe')?.contentDocument?.body?.innerText)""", timeout=15000)
    # an empty file gets an answer, and leaves what is shown
    page.set_input_files("input[type=file]", {"name": "nothing.gb", "mimeType": "text/plain", "buffer": b""})
    page.wait_for_function("/nothing.gb is empty/.test(document.querySelector('.toast.on')?.textContent)", timeout=5000)
    assert page.locator("#result").is_visible()
    ctx.close()
    assert not errors
    outside = [r for r in sent if not r[1].startswith((address, "blob:", "data:", "about:"))]
    assert not outside
    assert all(m == "GET" and seq[:40] not in u and not body for m, u, body in sent)


@pytest.fixture(scope="module")
def site_copy(tmp_path_factory, site, serve, browser):
    """The built site served from a copy, so that a test can publish a new version of it."""
    root = tmp_path_factory.mktemp("site")
    for d in ("annotate", "assets", "pyodide", "contribute"):
        shutil.copytree(site / d, root / d)
    shutil.copy(site / "index.html", root / "index.html")
    for f in root.rglob("*"):
        f.touch()           # as just published: the browser keeps an old file on its own, which hid what the page does not keep
    return root, browser, serve(root)


READY = "/^Ready/.test(document.getElementById('status').textContent)"


def test_it_still_works_offline_after_a_new_version_is_published(site_copy):
    root, browser, url = site_copy
    ctx = browser.new_context()
    page = ctx.new_page()
    page.goto(url + "annotate/")
    page.wait_for_function(READY, timeout=90000)
    sw = root / "annotate" / "sw.js"
    sw.write_text(re.sub(r'"annotate-[0-9a-f]+"', '"annotate-000000000000"', sw.read_text()))
    page.reload()
    page.wait_for_function(READY, timeout=90000)
    # the new version has taken over. (A last request of the old one may leave its small store behind; the next version removes it.)
    taken_over = """async () => { const r = await navigator.serviceWorker.getRegistration();
      return await caches.has("annotate-000000000000") && !r.installing && !r.waiting && r.active?.state === "activated"; }"""
    for _ in range(150):
        if page.evaluate(taken_over):
            break
        page.wait_for_timeout(200)
    assert page.evaluate(taken_over)
    ctx.set_offline(True)
    page.reload()
    page.wait_for_function(READY, timeout=90000)
    page.click("#example")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=60000)
    ctx.close()


def test_a_file_dropped_while_another_is_read_is_the_one_shown(site_copy):
    _, browser, url = site_copy
    page = browser.new_page()
    page.goto(url + "annotate/")
    drop = """(files) => files.forEach(([name, text], i) => setTimeout(() => {
      const d = new DataTransfer(); d.items.add(new File([text], name));
      document.dispatchEvent(new DragEvent("drop", {dataTransfer: d, bubbles: true, cancelable: true})); }, 80 * i))"""
    page.evaluate(drop, [["first.fasta", ">a\n" + "ACGTTGCA" * 200], ["second.fasta", ">b\n" + "ACGGTTCA" * 100]])
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    assert "800 bp" in page.inner_text("#result") and page.inner_text("#rname") == "second"


def test_a_plasmid_given_on_the_home_page_is_annotated_and_not_kept(site_copy):
    _, browser, url = site_copy
    ctx = browser.new_context()
    page = ctx.new_page()
    page.goto(url)
    page.set_input_files("#file", {"name": "mine.fasta", "mimeType": "text/plain", "buffer": b">mine\n" + b"ACGGTTCA" * 100})
    page.wait_for_function("document.getElementById('result') && !document.getElementById('result').hidden", timeout=90000)
    assert page.inner_text("#rname") == "mine" and page.url.endswith("/annotate/")
    assert page.evaluate("Site.taken()") is None            # read once, then gone
    ctx.close()


def test_the_menu_leads_to_contribute_and_the_old_address_still_works(site_copy):
    _, browser, url = site_copy
    page = browser.new_page()
    page.goto(url + "annotate/")
    assert page.locator(".top nav a").all_inner_texts() == ["Annotate", "Browse parts", "Download", "Contribute", "About"]
    page.click(".top nav >> text=Contribute")
    page.wait_for_url("**/contribute/")
    assert page.locator(".top nav [aria-current=page]").inner_text() == "Contribute"
    page.goto(url + "#contribute")                          # links given out before the page existed
    page.wait_for_timeout(500)
    top = page.evaluate("document.getElementById('contribute').getBoundingClientRect().top")
    assert -10 < top < 900
    page.close()


def test_one_dropped_download_does_not_end_the_visit(site_copy):
    """The engine is some 20 files: when one is cut off, the page tries again by itself."""
    _, browser, url = site_copy
    ctx = browser.new_context(service_workers="block")
    cut = []
    ctx.route("**/annotate/catalog-*.json", lambda r: (cut.append(1), r.abort()) if not cut else r.continue_())
    page = ctx.new_page()
    page.goto(url + "annotate/?example=pUC19")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    assert cut and "pUC19" in page.inner_text("#rname")
    ctx.close()


@pytest.mark.parametrize("height", [560, 900])
def test_the_end_of_the_sequence_can_be_reached_in_a_low_window(site_copy, height):
    _, browser, url = site_copy
    page = browser.new_page(viewport={"width": 1280, "height": height})
    page.goto(url + "annotate/?example=pUC19")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.wait_for_selector(".map iframe")
    page.mouse.move(380, 300)               # over the map
    for _ in range(4):
        page.mouse.wheel(0, 400)
        page.wait_for_timeout(100)
    box = page.locator(".map iframe").bounding_box()
    assert box["height"] >= 240 and box["y"] + box["height"] <= height + 1
    page.close()


def test_a_plasmid_given_on_the_homepage_is_annotated_there(site_copy):
    """The homepage loads nothing of the engine until somebody goes to open a file. The engine then starts there, the
    annotation page opens with the result, and its own engine answers for the open reading frames. Nothing of the
    sequence is left in the browser's storage."""
    root, browser, url = site_copy
    page, errors, asked = browser.new_page(), [], []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.context.on("request", lambda r: asked.append(r.url) if re.search("/pyodide/|/annotate/", r.url) else None)
    page.goto(url, wait_until="networkidle")
    page.click("#q")
    page.keyboard.type("GFP")
    page.wait_for_selector("#qlist li")
    assert not asked and not page.workers
    with page.expect_worker(timeout=60000), page.expect_file_chooser() as chooser:
        page.click("#open")
    chooser.value.set_files(root / "annotate" / "example-pUC19.fasta")
    page.wait_for_url("**/annotate/**", timeout=90000)
    page.wait_for_function("!document.getElementById('result').hidden", timeout=8000)      # sooner than an engine can start
    assert "AmpR" in page.inner_text("#feats") and "What this can miss" in page.inner_text("#panel")
    left = page.evaluate("""() => new Promise((ok) => { const o = indexedDB.open("seqmake-parts-handover", 1);
        o.onsuccess = () => { const r = o.result.transaction("plasmid").objectStore("plasmid").count(); r.onsuccess = () => ok(r.result); }; })""")
    page.close()
    assert left == 0 and not errors


def test_a_reading_frame_is_named_only_when_asked(site, site_copy):
    """Nothing of the protein files is loaded before the click, and then no request holds the protein or says which it is."""
    root, browser, url = site_copy
    import sys
    sys.path.insert(0, str(PAGE))
    import proteins
    files = site / "proteins"
    if not (root / "proteins").exists():
        (root / "proteins").symlink_to(files)
    human = next(p for p in proteins.read_bundle(next(files.glob("*/p7.gz")).read_bytes()) if p["organism"] == "Homo sapiens" and 200 < len(p["sequence"]) < 400)
    codon = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT".split()))
    residues, was = human["sequence"], human["sequence"][99]
    now = "W" if was != "W" else "Y"
    dna = "TAACTAGCTAATTAG" * 20 + "".join(codon[a] for a in residues[:99] + now + residues[100:]) + "TAA" + "TAACTAGCTAATTAG" * 20
    page, asked, errors = browser.new_page(), [], []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.context.on("request", lambda r: asked.append(r.url) if "/proteins/" in r.url else None)
    page.goto(url + "annotate/")
    page.fill("#q", dna)
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.locator("#feats li", has_text="ORF (").locator("button").first.click()
    page.wait_for_selector("[data-find]")
    assert not asked
    # the note belongs to the button above it: it stands closer to that one than to the next
    top = lambda s: page.locator(s).first.bounding_box()
    note, own, following = top("#findnote"), top("[data-find]"), top("#feats form button")
    assert 0 <= note["y"] - own["y"] - own["height"] < 10 and following["y"] - note["y"] - note["height"] >= 20
    page.click("[data-find]")
    page.wait_for_function("/Closest protein in Swiss-Prot/.test(document.getElementById('feats').innerText)", timeout=60000)
    said, change = page.inner_text("#feats"), f"{was}100{now}"
    # the residue that differs is a mark of the map, and a button of the card that says more
    page.locator(".mine button", has_text=change).click()
    page.wait_for_selector(".mine .told")
    page.frame_locator(".map iframe").locator("svg text", has_text=change).first.wait_for()
    page.close()
    assert human["name"] in said and (human["gene"] or human["name"]) in said and change in said
    assert asked and all(re.search(r"/(fingerprints|p\d+)\.gz$", u) for u in asked) and not errors


def test_names_from_the_file_can_be_switched_off_and_their_proteins_looked_up_here(site, site_copy):
    """Off, the map, the list and the download are those of the bases alone. A gene the file names can be compared with Swiss-Prot on
    the visitor's computer, as an open reading frame can, and keeps its name."""
    root, browser, url = site_copy
    import sys
    sys.path.insert(0, str(PAGE))
    import proteins
    files = site / "proteins"
    if not (root / "proteins").exists():
        (root / "proteins").symlink_to(files)
    human = next(p for p in proteins.read_bundle(next(files.glob("*/p7.gz")).read_bytes()) if p["organism"] == "Homo sapiens" and 200 < len(p["sequence"]) < 400)
    codon = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT".split()))
    pad = "TAACTAGCTAATTAG" * 20
    dna = pad + "".join(codon[a] for a in human["sequence"]) + "TAA" + pad
    bases = "\n".join(f"{i + 1:>9} {dna[i:i + 60].lower()}" for i in range(0, len(dna), 60))
    gb = (f"LOCUS       x {len(dna)} bp    DNA     circular SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n"
          f"     CDS             301..{len(dna) - 300}\n                     /label=\"my gene\"\nORIGIN\n{bases}\n//\n")
    page, errors = browser.new_page(), []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(url + "annotate/")
    page.set_input_files("#file", {"name": "x.gb", "mimeType": "text/plain", "buffer": gb.encode()})
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    names = lambda: page.locator("#feats li b").all_inner_texts()
    download = lambda: page.evaluate("async () => (await fetch(document.getElementById('dlgb').href)).text()")
    ready = "document.getElementById('dlgb').hasAttribute('href')"
    switch = page.locator("#filenames")
    assert page.inner_text("#theirs") == "Show 1 only in your file" and "my gene" in names()
    page.frame_locator(".map iframe").locator("svg text", has_text="my gene").first.wait_for()
    switch.click()
    page.wait_for_function("/ORF \\(/.test(document.getElementById('feats').innerText)")
    page.wait_for_function(ready)
    assert "my gene" not in names() and page.frame_locator(".map iframe").locator("svg text", has_text="my gene").count() == 0 and "my gene" not in download() and not switch.is_checked()
    switch.click()
    page.wait_for_function("/my gene/.test(document.getElementById('feats').innerText)")
    page.wait_for_function(ready)
    assert not any(n.startswith("ORF") for n in names()) and "my gene" in download()
    page.locator("#feats li", has_text="my gene").locator("button").first.click()
    page.click("[data-find]")
    page.wait_for_function("/Closest protein in Swiss-Prot/.test(document.getElementById('feats').innerText)", timeout=60000)
    assert human["name"] in page.inner_text("#feats") and "my gene" in names()
    page.set_input_files("#file", {"name": "y.fasta", "mimeType": "text/plain", "buffer": f">y\n{dna}\n".encode()})
    page.wait_for_function("document.getElementById('theirs').hidden && !document.getElementById('result').hidden", timeout=90000)
    page.close()
    assert not errors


def test_a_file_given_on_the_homepage_that_cannot_be_read_gets_an_answer(address, browser):
    """The page says "Ready" a moment after the engine has started: that must not wipe the answer away."""
    page = browser.new_page()
    page.goto(address)
    page.set_input_files("#file", {"name": "protein.fasta", "mimeType": "text/plain", "buffer": b">p\n" + b"MVSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGK" * 5})
    page.wait_for_function("/looks like a protein/.test(document.getElementById('status')?.textContent)", timeout=90000)
    page.wait_for_timeout(9000)          # the word "Ready" waits up to 8 s for the files to be kept
    assert "looks like a protein" in page.inner_text("#status")
    page.close()


def test_the_page_for_a_wrong_address_works_at_any_depth(site, browser):
    page = browser.new_page()
    text = (site / "404.html").read_text(encoding="utf-8")
    page.route("**/*", lambda r: r.fulfill(status=404, body=text, content_type="text/html") if "no-such" in r.request.url
               else r.fulfill(path=site / r.request.url.split("/", 3)[3]))
    page.goto("http://plasmidpedia.test/parts/no-such/part/")
    page.fill("#q", "EGFP")
    page.wait_for_selector("#qlist [role=option], #qlist li", timeout=15000)
    assert page.locator("main a").first.get_attribute("href") == "/parts/"
    page.close()
