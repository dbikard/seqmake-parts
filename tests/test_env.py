"""tools/env.py -- .env loading and NCBI parameters."""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from env import load_env, ncbi_params  # noqa: E402


def test_load_env_sets_missing_keys_only(tmp_path, monkeypatch):
    f = tmp_path / ".env"
    f.write_text('# comment\nexport A_TOKEN="abc"\nB_KEY=xyz\n\nC=1\n')
    monkeypatch.delenv("A_TOKEN", raising=False)
    monkeypatch.setenv("B_KEY", "keep")
    monkeypatch.delenv("C", raising=False)
    done = load_env(f)
    assert os.environ["A_TOKEN"] == "abc" and os.environ["B_KEY"] == "keep"
    assert done == {"A_TOKEN": "abc", "C": "1"}


def test_ncbi_params_adds_tool_and_key(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "k")
    assert ncbi_params({"db": "nuccore"}) == {"db": "nuccore", "tool": "seqmake-parts", "api_key": "k"}
    monkeypatch.delenv("NCBI_API_KEY")
    assert "api_key" not in ncbi_params()
