import hashlib
import re
import subprocess

from plasmidpedia.maintain.release import commit_folder, digest_here, load, next_version, stamp


def test_next_version_is_calendar_with_same_day_suffix():
    assert next_version("2026-12-03", []) == "2026.12.03"
    assert next_version("2026-12-03", ["2026.12.03"]) == "2026.12.03.1"
    assert next_version("2026-12-03", ["2026.12.03", "2026.12.03.1"]) == "2026.12.03.2"


def test_stamp_only_unreleased_changes():
    log = [{"slug": "a", "release": "2026.11.30"}, {"slug": "b"}, {"slug": "c", "release": None}]
    assert stamp(log, "2026.12.03") == 2
    assert [e["release"] for e in log] == ["2026.11.30", "2026.12.03", "2026.12.03"]


def test_a_release_carries_a_checksum_of_its_part_files(tmp_path):
    """Written out by hand here: tools that download a release compute it on their own."""
    files = {"b.gb": b"LOCUS b\n", "z.gb": b"LOCUS z\n", "B.gb": "LOCUS é\n".encode()}
    folder = tmp_path / "built" / "parts"
    folder.mkdir(parents=True)
    for name, data in {**files, "z.json": b"{}"}.items():
        (folder / name).write_bytes(data)
    text = "".join(f"{hashlib.sha256(files[n]).hexdigest()}  {n}\n" for n in ("B.gb", "b.gb", "z.gb"))
    assert digest_here(tmp_path) == hashlib.sha256(text.encode()).hexdigest()


def test_a_release_is_the_next_commit_of_its_branch(tmp_path):
    """Made beside the working tree: nothing there changes, and the branch keeps one commit for each release."""
    repo, folder = tmp_path / "repo", tmp_path / "built"
    repo.mkdir(), folder.mkdir()
    git = lambda *a: subprocess.run(["git", *a], cwd=repo, check=True, capture_output=True, text=True).stdout.strip()  # noqa: E731
    git("init", "-q"), git("config", "user.name", "t"), git("config", "user.email", "t@example.org")
    (repo / "written.txt").write_text("mine")
    commits = []
    for text in ("one", "two"):
        (folder / "catalog.json").write_text(text)
        commits.append(commit_folder(folder, "releases", text, repo))
        git("update-ref", "refs/heads/releases", commits[-1])
    assert git("log", "--format=%H", "releases").split() == commits[::-1]
    assert git("ls-tree", "--name-only", "releases") == "catalog.json" and git("show", "releases:catalog.json") == "two"
    assert git("status", "--porcelain") == "?? written.txt"


def test_every_listed_release_has_its_checksum():
    assert all(re.fullmatch(r"[0-9a-f]{64}", r.get("parts_sha256", "")) for r in load())
