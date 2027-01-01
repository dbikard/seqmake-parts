"""plasmidpedia/sources/web.py -- .env loading and NCBI parameters."""
import os
from pathlib import Path

from plasmidpedia.sources import web
from plasmidpedia.sources.web import client_name, http_headers, load_env, ncbi_params


def test_load_env_sets_missing_keys_only(tmp_path, monkeypatch):
    f = tmp_path / ".env"
    f.write_text('# comment\nexport A_TOKEN="abc"\nB_KEY=xyz\n\nC=1\n')
    monkeypatch.delenv("A_TOKEN", raising=False)
    monkeypatch.setenv("B_KEY", "keep")
    monkeypatch.delenv("C", raising=False)
    done = load_env(f)
    assert os.environ["A_TOKEN"] == "abc" and os.environ["B_KEY"] == "keep"
    assert done == {"A_TOKEN": "abc", "C": "1"}


def test_ncbi_params_adds_tool_and_key(monkeypatch, tmp_path):
    monkeypatch.setattr(web, "ROOT", tmp_path)               # not the .env of whoever runs the tests
    monkeypatch.delenv("CATALOG_CLIENT", raising=False)
    monkeypatch.setenv("NCBI_API_KEY", "k")
    assert ncbi_params({"db": "nuccore"}) == {"db": "nuccore", "tool": "sequence-record-client", "api_key": "k"}
    monkeypatch.delenv("NCBI_API_KEY")
    assert "api_key" not in ncbi_params()


def test_requests_name_neither_the_project_nor_its_owner(monkeypatch):
    monkeypatch.delenv("CATALOG_CLIENT", raising=False)
    assert http_headers() == {"User-Agent": client_name()}
    files = list((Path(__file__).resolve().parent.parent / "plasmidpedia").rglob("*.py"))
    assert len(files) > 50
    for f in files:
        for line in f.read_text(encoding="utf-8").splitlines():
            if "User-Agent" in line or line.startswith("TOOL ="):
                assert "seqmake" not in line and "github.com" not in line, f"{f.name}: {line}"
    monkeypatch.setenv("CATALOG_CLIENT", "my-lab/2")
    assert ncbi_params()["tool"] == "my-lab"
