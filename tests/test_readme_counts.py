"""tools/readme_counts.py -- README counts regenerated from the parts."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from readme_counts import README, counts, rewrite  # noqa: E402

N = {"parts": 10, "sourced": 9, "deposit": 7, "claims": 5, "quoted": 4, "verified": 2, "flagged": 1, "retired": 3}


def test_rewrite_updates_every_count():
    old = ("**8 parts** for molecular\n- **7 of 8 sequences are traced to a source**: for 6 a database deposit "
           "(a GenBank or\n  UniProt record, an Addgene plasmid, an iGEM part, an FPbase entry), others.\n"
           "- **4 functional claims** (x), 3 of them with the supporting passage quoted; 2 have been cross-checked so\n"
           "  far (1 confirmed, 1 flagged).\n- 2 retired parts keep a page")
    new = rewrite(old, N)
    for s in ("**10 parts**", "**9 of 10 sequences are traced", "for 7 a database deposit", "FPbase or PDB entry",
              "**5 functional claims**", "4 of them with the supporting passage quoted",
              "3 have been cross-checked so\n  far (2 confirmed, 1 flagged)", "3 retired parts keep a page"):
        assert s in new, s


def test_rewrite_is_idempotent():
    once = rewrite("**8 parts** for molecular", N)
    assert rewrite(once, N) == once


def test_the_readme_counts_are_current():
    text, n = README.read_text(encoding="utf-8"), counts()
    assert rewrite(text, n) == text, "run python tools/readme_counts.py"
    assert f"**{n['parts']} parts**" in text and f"**{n['claims']} functional claims**" in text      # the sentences are there to be kept current
