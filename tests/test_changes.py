import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from changes import diff  # noqa: E402


def _s(name, seq, syn=()):
    return {"name": name, "synonyms": list(syn), "length": len(seq),
            "seq_sha256": hashlib.sha256(seq.encode()).hexdigest()}


def test_rename_sequence_slug_retire():
    old = {"a": _s("a_x", "ACGT"), "b": _s("b", "GGGG"), "c": _s("c", "TTTT"), "d": _s("d", "CCCA")}
    new = {"a": _s("a x", "ACGT", ["a_x"]), "b": _s("b", "GGGA"), "c2": _s("c", "TTTT")}
    got = {(e["change"], e["slug"]): e for e in diff(old, new, {"d": {"replaced_by": "b"}})}
    assert got[("renamed", "a")]["from_kept_as_synonym"] is True
    assert got[("sequence", "b")]["to_length"] == 4
    assert got[("slug", "c2")]["from"] == "c"
    assert got[("retired", "d")]["replaced_by"] == "b"
    assert len(got) == 4


def test_unchanged_parts_give_nothing():
    parts = {"a": _s("a", "ACGT")}
    assert diff(parts, dict(parts), {}) == []
