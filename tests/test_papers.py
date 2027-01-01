"""The local library of papers and supplements: nothing filed is lost, hidden or silently replaced."""
import json
import sys
from pathlib import Path

import pytest

from plasmidpedia.sources import local_store, papers


@pytest.fixture
def lib(tmp_path, monkeypatch):
    monkeypatch.setattr(papers, "STORE", tmp_path / "papers")
    monkeypatch.setattr(papers, "COVERAGE", tmp_path / "papers" / "coverage.json")
    monkeypatch.setattr(papers, "REQUESTS", tmp_path / "REQUESTS.md")

    def run(*argv):
        monkeypatch.setattr(sys, "argv", ["sources/papers.py", *map(str, argv)])
        return papers.main()
    return tmp_path, run


def write(path, text="x"):
    path.write_text(text)
    return path


def resolved(run, capsys, *argv):
    capsys.readouterr()
    code = run("resolve", "--json", *argv)
    return code, json.loads(capsys.readouterr().out)


def test_supplements_are_found_with_their_paper(lib, capsys):
    tmp, run = lib
    assert run("add", write(tmp / "a.pdf"), "--pmid", "1", "--doi", "10.1/X", "--move") == 0
    assert not (tmp / "a.pdf").exists()
    assert run("add", write(tmp / "Table S2 (1).csv", "SrpR,ATG"), "--supplement", "--doi", "10.1/x") == 0
    code, hit = resolved(run, capsys, "--pmid", "1")
    assert code == 0 and hit["found"]
    assert [Path(s["file"]).name for s in hit["supplements"]] == ["Table_S2.csv"]
    assert run("search", "srpr") == 0
    assert "pmid-1/supplements/Table_S2.csv" in capsys.readouterr().out
    assert run("verify") == 0


def test_a_supplement_alone_is_not_the_paper(lib, capsys):
    tmp, run = lib
    run("add", write(tmp / "s.csv"), "--supplement", "--pmid", "1")
    code, hit = resolved(run, capsys, "--pmid", "1")
    assert code == 1 and not hit["found"] and len(hit["supplements"]) == 1


def test_nothing_held_is_silently_replaced(lib):
    tmp, run = lib
    run("add", write(tmp / "a.pdf", "one"), "--pmid", "1")
    assert run("add", write(tmp / "b.pdf", "two"), "--pmid", "1", "--move") == 1
    assert (tmp / "b.pdf").exists() and (papers.STORE / "pmid-1/main.pdf").read_text() == "one"
    run("add", write(tmp / "s.csv", "one"), "--supplement", "--pmid", "1")
    assert run("add", write(tmp / "s.csv", "two"), "--supplement", "--pmid", "1", "--move") == 1
    assert (tmp / "s.csv").exists()


def test_the_same_file_twice_is_kept_once(lib, capsys):
    tmp, run = lib
    for name in ("s.csv", "s(1).csv"):
        assert run("add", write(tmp / name, "same"), "--supplement", "--pmid", "1", "--move") == 0
    assert "already held" in capsys.readouterr().out
    assert len(papers.cards()[0]["supplements"]) == 1 and not (tmp / "s(1).csv").exists()


def test_verify_sees_a_changed_and_an_unfiled_file(lib, capsys):
    tmp, run = lib
    run("add", write(tmp / "a.pdf"), "--pmid", "1")
    (papers.STORE / "pmid-1/main.pdf").write_text("changed")
    write(papers.STORE / "loose.xlsx")
    assert run("verify") == 1
    out = capsys.readouterr().out
    assert "changed:" in out and "not filed:" in out


def test_a_supplement_request_stays_until_the_supplement_comes(lib, capsys):
    tmp, run = lib
    run("request", "--pmid", "1", "--doi", "10.1/x")
    run("request", "--pmid", "1", "--doi", "10.1/x", "--supplement", "Table S2")
    run("request", "--pmid", "1", "--supplement", "Table S2")
    assert papers.REQUESTS.read_text().count("- [ ]") == 2
    run("add", write(tmp / "a.pdf"), "--pmid", "1", "--doi", "10.1/x")
    assert "supplement: Table S2" in papers.REQUESTS.read_text()
    assert papers.REQUESTS.read_text().count("- [ ]") == 1
    capsys.readouterr()
    run("requests", "--urls")
    assert capsys.readouterr().out.strip() == "https://doi.org/10.1/x"
    run("add", write(tmp / "s.csv"), "--supplement", "--pmid", "1")
    assert "- [ ]" not in papers.REQUESTS.read_text()


def test_a_doi_with_parentheses_keeps_them(lib, capsys):
    _, run = lib
    run("request", "--pmid", "1", "--doi", "10.1016/0378-1119(84)90040-9")
    capsys.readouterr()
    run("requests", "--urls")
    assert capsys.readouterr().out.strip() == "https://doi.org/10.1016/0378-1119(84)90040-9"


def test_spreadsheet_text(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    book = openpyxl.Workbook()
    book.active.title = "DNA"
    book.active.append(["SrpR", "ATGGCA", None, 3])
    book.save(tmp_path / "s.xlsx")
    assert papers.extract_sheets(tmp_path / "s.xlsx") == "## sheet: DNA\nSrpR\tATGGCA\t\t3"


def test_the_store_can_be_kept_elsewhere(tmp_path, monkeypatch):
    monkeypatch.setenv("DNA_PARTS_SOURCES", str(tmp_path))
    assert local_store.store_dir("papers") == tmp_path / "papers"


def test_filing_a_file_nobody_asked_for_leaves_the_requests_alone(lib):
    tmp, run = lib
    run("request", "--pmid", "2")
    before = papers.REQUESTS.read_text()
    assert run("add", write(tmp / "a.pdf"), "--pmid", "1") == 0
    assert papers.REQUESTS.read_text() == before
