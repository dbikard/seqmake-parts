"""Credit to contributors: the records (contributors/) and the pages made from them."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.model import contributors as C
from plasmidpedia.parts import part_files

JANE = {"id": "example", "name": "Example Contributor", "orcid": "0000-0002-1825-0097",
        "work": [{"parts": ["ColE1"], "said": "Corrected the copy number.", "role": "did", "date": "2026-12-26", "link": "https://example.org/1"},
                 {"parts": ["PT7"], "said": "Pointed out that the first base was missing.", "role": "idea", "agent": "Claude", "date": "2026-12-20", "link": "https://example.org/2"},
                 {"said": "Read the descriptions of all the parts.", "role": "responsible", "agent": "Claude", "link": "https://example.org/3"}]}


def test_the_records_are_sound():
    assert C.problems(C.load(), {f.stem for f in part_files()}) == []


def test_what_is_wrong_is_told():
    assert C.orcid_ok("0000-0002-1825-0097") and not C.orcid_ok("0000-0002-1825-0098")
    assert C.problems([JANE], {"ColE1", "PT7"}) == []
    bad = C.problems([{**JANE, "orcid": "123", "work": [{"parts": ["nope"], "said": "made it", "role": "x", "link": ""}]}], {"ColE1"})
    assert len(bad) == 5


def test_an_agent_is_named_beside_a_person_with_the_right_part():
    def wrong(**work):
        return C.problems([{**JANE, "work": [{**JANE["work"][0], **work}]}], {"ColE1"})
    assert wrong(agent="Claude") and wrong(role="idea") and not wrong(role="idea", agent="Claude")
    assert wrong(said="Two sentences. Not one.") and wrong(said="A" + "a" * 200 + ".") and not wrong(said="Found it in E. Coli and B. subtilis.")
    assert [C.share(JANE, w) for w in JANE["work"]] == ["", "Change made by Claude.", "Work done by Claude, under Example Contributor's responsibility."]


def test_authors_for_the_citation():
    assert C.cite([JANE]).splitlines() == ["  - family-names: Contributor", "    given-names: Example", "    orcid: https://orcid.org/0000-0002-1825-0097"]


def test_a_release_names_the_contributors_after_the_first_author():
    from plasmidpedia.maintain.release import with_authors
    cff = (ROOT / "CITATION.cff").read_text()
    david = {"id": "d", "name": "David Bikard", "work": [{}]}
    once = with_authors(cff, [JANE, david])
    assert with_authors(cff, []) == cff and once.count("family-names") == 2 and once.index("Bikard") < once.index("Contributor") < once.index("repository-code:")
    assert with_authors(once, [JANE, david]) == once and with_authors(once, []) == with_authors(cff, [])


def _pages(tmp_path, people):
    (tmp_path / "people").mkdir()
    for p in people:
        (tmp_path / "people" / f"{p['id']}.json").write_text(json.dumps(p))
    code = ("import sys; from plasmidpedia.website import people as B; from pathlib import Path; o = Path(sys.argv[1]); o.mkdir();"
            "print(B.contributor_pages(o, {'PT7': 'T7 promoter'})); print(B.credit_html('ColE1'))")
    return subprocess.run([sys.executable, "-c", code, str(tmp_path / "out")], cwd=ROOT, text=True, capture_output=True, check=True,
                          env={**os.environ, "CONTRIBUTORS": str(tmp_path / "people")}).stdout


def test_pages_name_the_people(tmp_path):
    shown = _pages(tmp_path, [JANE])
    assert "Example Contributor" in shown and "Corrected the copy number. 26 Dec 2026." in shown and "https://example.org/1" in shown
    own = (tmp_path / "out" / "contributors" / "example" / "index.html").read_text()
    assert "T7 promoter" in own and "orcid.org/0000-0002-1825-0097" in own and "3 contributions" in own
    assert "Change made by Claude." in own and "The whole catalog" in own and "under Example Contributor&#x27;s responsibility" in own
    assert "https://w3id.org/seqmake/parts/part/PT7" in own and "https://w3id.org/seqmake/parts/contributors/example/" in own


def test_work_on_the_website_is_not_told_as_work_on_the_whole_catalog(tmp_path):
    work = {"about": "search", "said": "Asked for a search by sequence.", "role": "idea", "agent": "Claude", "link": "https://example.org/2"}
    _pages(tmp_path, [{**JANE, "work": [work]}])
    own = (tmp_path / "out" / "contributors" / "example" / "index.html").read_text()
    assert "The website: search" in own and "The whole catalog" not in own
    assert C.problems([{**JANE, "work": [{**work, "parts": ["PT7"]}]}], {"PT7"})


def test_the_site_says_what_rests_on_trust(tmp_path):
    many = {**JANE, "id": "zoe", "name": "Zoe Adams", "work": JANE["work"][:1]}
    _pages(tmp_path, [JANE, many])
    listed = (tmp_path / "out" / "contributors" / "index.html").read_text()
    assert listed.index("Zoe Adams") < listed.index("Example Contributor")          # by family name, not by number
    for page in (listed, (tmp_path / "out" / "contributors" / "zoe" / "index.html").read_text()):
        assert "we cannot check who did what" in page


def test_with_nobody_listed_the_page_invites(tmp_path):
    assert "contributors/" in _pages(tmp_path, [])
    assert "Nobody is listed yet" in (tmp_path / "out" / "contributors" / "index.html").read_text()


def test_a_citation_names_a_release_only_if_it_holds_this_sequence(monkeypatch):
    from plasmidpedia.maintain import release
    from plasmidpedia.website import part_page
    part = {"slug": "x", "name": "X", "sequence": "acgt"}
    monkeypatch.setattr(part_page, "_released", lambda: ("2026.12.26", {"x": release.fingerprint({"sequence": "ACGT"})}))
    assert part_page.citation(part) == "X. Plasmidpedia, release 2026.12.26. https://w3id.org/seqmake/parts/part/x"
    for other in ({**part, "sequence": "ACGA"}, {**part, "slug": "new"}):
        assert "release" not in part_page.citation(other) and "Plasmidpedia, " in part_page.citation(other)


def test_the_contributors_are_one_click_from_every_page():
    from plasmidpedia.website import layout
    assert 'href="../../contributors/">Contributors</a>' in layout.page("x", "A page.", "", "../../")
    home = (ROOT / "website" / "pages" / "index.html").read_text()
    assert 'href="contributors/"' in home and "without giving your name" in home


def test_what_is_counted_is_on_the_privacy_page_linked_from_every_page():
    from plasmidpedia.website import layout
    T = ROOT / "website" / "pages"
    assert 'href="../privacy/">Privacy</a>' in layout.page("x", "A page.", "", "../")
    assert 'id="counted"' in (T / "privacy.html").read_text() and "../privacy/#counted" in (ROOT / "website" / "annotate" / "index.html").read_text()
    assert "GoatCounter" not in (T / "about.html").read_text()
