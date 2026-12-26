"""Credit to contributors: the records (contributors.json) and the pages made from them."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import contributors as C  # noqa: E402

JANE = {"id": "example", "name": "Example Contributor", "orcid": "0000-0002-1825-0097",
        "work": [{"part": "ColE1", "did": "corrected", "what": "the copy number", "date": "2026-12-26", "link": "https://example.org/1"},
                 {"part": "PT7", "did": "added", "date": "2026-12-20", "link": "https://example.org/2"}]}


def test_the_records_are_sound():
    assert C.problems(C.load(), {f.stem for f in (ROOT / "parts").glob("*/*.json")}) == []


def test_what_is_wrong_is_told():
    assert C.orcid_ok("0000-0002-1825-0097") and not C.orcid_ok("0000-0002-1825-0098")
    assert C.problems([JANE], {"ColE1", "PT7"}) == []
    bad = C.problems([{**JANE, "orcid": "123", "work": [{"part": "nope", "did": "made", "link": ""}]}], {"ColE1"})
    assert len(bad) == 4


def test_authors_for_the_citation():
    assert C.cite([JANE]).splitlines() == ["  - family-names: Contributor", "    given-names: Example", "    orcid: https://orcid.org/0000-0002-1825-0097"]


def test_a_release_names_the_contributors_after_the_first_author():
    from release import with_authors
    cff = (ROOT / "CITATION.cff").read_text()
    david = {"id": "d", "name": "David Bikard", "work": [{}]}
    once = with_authors(cff, [JANE, david])
    assert with_authors(cff, []) == cff and once.count("family-names") == 2 and once.index("Bikard") < once.index("Contributor") < once.index("repository-code:")
    assert with_authors(once, [JANE, david]) == once and with_authors(once, []) == with_authors(cff, [])


def _pages(tmp_path, people):
    (tmp_path / "people.json").write_text(json.dumps({"people": people}))
    code = ("import sys; sys.path.insert(0, 'tools'); import build_site as B; from pathlib import Path; o = Path(sys.argv[1]); o.mkdir();"
            "print(B.contributor_pages(o, {'PT7': 'T7 promoter'})); print(B.credit_html('ColE1'))")
    return subprocess.run([sys.executable, "-c", code, str(tmp_path / "out")], cwd=ROOT, text=True, capture_output=True, check=True,
                          env={**os.environ, "CONTRIBUTORS": str(tmp_path / "people.json")}).stdout


def test_pages_name_the_people(tmp_path):
    shown = _pages(tmp_path, [JANE])
    assert "Example Contributor" in shown and "Corrected the copy number, 26 Dec 2026" in shown
    own = (tmp_path / "out" / "contributors" / "example" / "index.html").read_text()
    assert "T7 promoter" in own and "orcid.org/0000-0002-1825-0097" in own and "2 contributions to 2 parts" in own
    assert "https://w3id.org/seqmake/parts/part/PT7" in own and "https://w3id.org/seqmake/parts/contributors/example/" in own


def test_with_nobody_listed_the_page_invites(tmp_path):
    assert "contributors/" in _pages(tmp_path, [])
    assert "Nobody is listed yet" in (tmp_path / "out" / "contributors" / "index.html").read_text()


def test_a_citation_names_a_release_only_if_it_holds_this_sequence(monkeypatch):
    import build_site as B
    part = {"slug": "x", "name": "X", "sequence": "acgt"}
    monkeypatch.setattr(B, "_released", lambda: ("2026.12.26", {"x": B.release.fingerprint({"sequence": "ACGT"})}))
    assert B.citation(part) == "X. Plasmidpedia, release 2026.12.26. https://w3id.org/seqmake/parts/part/x"
    for other in ({**part, "sequence": "ACGA"}, {**part, "slug": "new"}):
        assert "release" not in B.citation(other) and "Plasmidpedia, " in B.citation(other)
