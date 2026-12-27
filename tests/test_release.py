import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from release import next_version, stamp  # noqa: E402


def test_next_version_is_calendar_with_same_day_suffix():
    assert next_version("2026-12-03", []) == "2026.12.03"
    assert next_version("2026-12-03", ["2026.12.03"]) == "2026.12.03.1"
    assert next_version("2026-12-03", ["2026.12.03", "2026.12.03.1"]) == "2026.12.03.2"


def test_stamp_only_unreleased_changes():
    log = [{"slug": "a", "release": "2026.11.30"}, {"slug": "b"}, {"slug": "c", "release": None}]
    assert stamp(log, "2026.12.03") == 2
    assert [e["release"] for e in log] == ["2026.11.30", "2026.12.03", "2026.12.03"]


def test_vkey_orders_calendar_versions():
    from release import _vkey
    vs = ["2026.12.03.1", "2026.12.02", "2026.12.03"]
    assert sorted(vs, key=_vkey) == ["2026.12.02", "2026.12.03", "2026.12.03.1"]


def test_a_release_carries_a_checksum_of_its_part_files(tmp_path):
    """Written out by hand here: tools that download a release compute it on their own."""
    import hashlib
    import subprocess

    from release import digest_at, digest_here
    files = {"validated/b.gb": b"LOCUS b\n", "candidate/z.gb": b"LOCUS z\n", "candidate/B.gb": "LOCUS é\n".encode()}
    for name, data in {**files, "candidate/z.json": b"{}", "retired/old.gb": b"x"}.items():
        (tmp_path / "parts" / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / "parts" / name).write_bytes(data)
    text = "".join(f"{hashlib.sha256(files[n]).hexdigest()}  {n}\n" for n in ("candidate/B.gb", "candidate/z.gb", "validated/b.gb"))
    want = hashlib.sha256(text.encode()).hexdigest()
    assert digest_here(tmp_path) == want
    git = lambda *a: subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *a], cwd=tmp_path, check=True, capture_output=True)
    git("init", "-q"), git("add", "."), git("commit", "-qm", "x")
    assert digest_at("HEAD", tmp_path) == want
    (tmp_path / "parts/candidate/z.gb").write_bytes(b"LOCUS z changed\n")
    assert digest_here(tmp_path) != want == digest_at("HEAD", tmp_path)


def test_every_listed_release_has_its_checksum():
    import re

    from release import load
    assert all(re.fullmatch(r"[0-9a-f]{64}", r.get("parts_sha256", "")) for r in load())
