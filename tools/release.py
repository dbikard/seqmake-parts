#!/usr/bin/env python3
"""Catalog releases: a named, tagged snapshot downstream tools can pin.

A release is a calendar version (``2026.12.03``; a second one the same day is
``2026.12.03.1``) listed in ``releases.json`` and tagged ``v<version>`` on the
commit of main that carries it. Tools that annotate with the catalog (seqmake)
pin a tag, e.g.
``https://github.com/plasmidpedia/plasmidpedia.github.io/archive/refs/tags/v2026.12.03.tar.gz``,
and read what changed between two releases from ``changes.json``, where every
entry names the release it first shipped in.

Steps::

    python tools/release.py prepare            # on a branch: stamp changes, add the releases.json entry,
                                               # bump CITATION.cff; then check_all, commit, PR, merge
    python tools/release.py tag                # on main after the merge: annotated tag v<version>
    python tools/release.py tag --push         # ... and push it (a public action: owner's approval)
    python tools/release.py record VERSION COMMIT   # list a release made before this tool existed

Each entry carries ``parts_sha256``, so that a tool that downloads a release can check what it got: for
every ``parts/validated/*.gb`` and ``parts/candidate/*.gb``, one line ``<sha256 of the file>  <tier>/<name>.gb``
(two spaces), sorted by that path; ``parts_sha256`` is the sha256 of these lines, each ended by a line
feed. It is over the files, not the archive, which GitHub makes on request. ``tag`` refuses a commit
whose files give another value than the entry.

Tags only: no GitHub Release is created, because a GitHub Release is what the
Zenodo integration archives and mints a DOI for, and that is the owner's call.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import json
import re
import subprocess
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import changes  # noqa: E402
import contributors  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RELEASES = ROOT / "releases.json"
CITATION = ROOT / "CITATION.cff"
PARTS = ROOT / "release_parts.json"      # the parts of the last release and their sequences, for the citation on each part page


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True,
                          text=True).stdout.strip()


def load(root: Path = ROOT) -> list[dict]:
    f = root / "releases.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else []


def save(rel: list[dict]) -> None:
    RELEASES.write_text(json.dumps(rel, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def latest(root: Path = ROOT) -> dict | None:
    rel = load(root)
    return rel[-1] if rel else None


def next_version(today: str, existing: list[str]) -> str:
    base = today.replace("-", ".")
    if base not in existing:
        return base
    n = 1
    while f"{base}.{n}" in existing:
        n += 1
    return f"{base}.{n}"


def stamp(entries: list[dict], version: str) -> int:
    """Give every change not yet in a release this version; returns how many."""
    n = 0
    for e in entries:
        if not e.get("release"):
            e["release"] = version
            n += 1
    return n


def parts_digest(files: dict[str, bytes]) -> str:
    """``parts_sha256`` of {"<tier>/<name>.gb": bytes}, as the head of this file defines it."""
    lines = "".join(f"{hashlib.sha256(files[p]).hexdigest()}  {p}\n" for p in sorted(files))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


def _is_part(path: str) -> bool:
    return bool(re.fullmatch(r"parts/(?:validated|candidate)/[^/]+\.gb", path))


def digest_here(root: Path = ROOT) -> str:
    return parts_digest({f.relative_to(root / "parts").as_posix(): f.read_bytes()
                         for f in root.glob("parts/*/*.gb") if _is_part(f.relative_to(root).as_posix())})


def digest_at(commit: str, root: Path = ROOT) -> str:
    """The same of the files committed at ``commit``."""
    tar = subprocess.run(["git", "archive", "--format=tar", commit, "parts"], cwd=root, check=True, capture_output=True).stdout
    with tarfile.open(fileobj=io.BytesIO(tar)) as t:
        return parts_digest({m.name.removeprefix("parts/"): t.extractfile(m).read() for m in t if m.isfile() and _is_part(m.name)})


def fingerprint(part: dict) -> str:
    return hashlib.sha256((part.get("sequence") or "").upper().encode()).hexdigest()[:12]


def released_parts() -> dict[str, str]:
    return json.loads(PARTS.read_text(encoding="utf-8")) if PARTS.exists() else {}


def with_authors(cff: str, people: list[dict]) -> str:
    """CITATION.cff with the contributors after the first author, who started the project."""
    head, block, tail = re.fullmatch(r"(.*?^authors:\n)((?: [^\n]*\n)+)(.*)", cff, flags=re.M | re.S).groups()
    first = re.match(r"  - .*\n(?:    .*\n)*", block).group()
    family, given = (re.search(rf"{k}: (.*)", first).group(1) for k in ("family-names", "given-names"))
    more = contributors.cite([p for p in people if p["name"] != f"{given} {family}"])
    return head + first + (more + "\n" if more else "") + tail


def _cite(version: str, date: str) -> None:
    t = with_authors(CITATION.read_text(encoding="utf-8"), contributors.load())
    t = re.sub(r'^date-released: .*$', f'date-released: "{date}"', t, flags=re.M)
    if re.search(r"^version: ", t, flags=re.M):
        t = re.sub(r"^version: .*$", f'version: "{version}"', t, flags=re.M)
    else:
        t = t.replace("\ndate-released:", f'\nversion: "{version}"\ndate-released:', 1)
    CITATION.write_text(t, encoding="utf-8")


def prepare(version: str | None = None, today: str | None = None) -> str:
    day = today or dt.date.today().isoformat()
    rel = load()
    v = version or next_version(day, [r["version"] for r in rel])
    if v in {r["version"] for r in rel}:
        sys.exit(f"release {v} already exists")
    log = changes.load()
    n = stamp(log, v)
    changes.save(log)
    parts = [json.loads(f.read_text(encoding="utf-8")) for f in ROOT.glob("parts/*/*.json")]
    n_parts = len(parts)
    PARTS.write_text(json.dumps({p["slug"]: fingerprint(p) for p in sorted(parts, key=lambda p: p["slug"])}, indent=0) + "\n", encoding="utf-8")
    rel.append({"version": v, "date": day, "previous": rel[-1]["version"] if rel else None,
                "n_parts": n_parts, "n_changes": n, "parts_sha256": digest_here()})
    save(rel)
    _cite(v, day)
    return v


def _vkey(v: str) -> tuple[int, ...]:
    return tuple(int(x) for x in v.split("."))


def record(version: str, commit: str, date: str | None = None) -> None:
    """List a release cut at an earlier commit (one made before releases.json
    existed, or a snapshot a downstream tool pinned). Releases stay in version
    order, and every change merged at or before that commit is stamped as
    shipping in it, even if a later release had claimed it."""
    rel = load()
    if version in {r["version"] for r in rel}:
        sys.exit(f"release {version} already listed")
    sha = _git("rev-parse", commit)
    day = date or _git("log", "-1", "--format=%as", sha)
    n_parts = len([p for p in _git("ls-tree", "-r", "--name-only", sha, "--", "parts").splitlines()
                   if p.endswith(".json") and p.count("/") == 2])
    log = changes.load()
    n = 0
    for e in log:   # changes merged at or before that commit shipped in it
        if not e.get("commit") or (e.get("release") and _vkey(e["release"]) < _vkey(version)):
            continue
        if subprocess.run(["git", "merge-base", "--is-ancestor", e["commit"], sha],
                          cwd=ROOT).returncode == 0:
            e["release"] = version
            n += 1
    changes.save(log)
    rel.append({"version": version, "date": day, "previous": None,
                "n_parts": n_parts, "n_changes": n, "commit": sha[:10], "parts_sha256": digest_at(sha)})
    rel.sort(key=lambda r: _vkey(r["version"]))
    counts: dict[str, int] = {}
    for e in log:
        if e.get("release"):
            counts[e["release"]] = counts.get(e["release"], 0) + 1
    for i, r in enumerate(rel):
        r["previous"] = rel[i - 1]["version"] if i else None
        r["n_changes"] = counts.get(r["version"], 0)
    save(rel)


def tag(version: str | None, commit: str, push: bool) -> str:
    rel = load()
    if not rel:
        sys.exit("no release in releases.json")
    r = next((x for x in rel if x["version"] == version), None) if version else rel[-1]
    if r is None:
        sys.exit(f"release {version} not in releases.json")
    sha = _git("rev-parse", r.get("commit") or commit)
    if not r.get("commit"):
        listed = json.loads(_git("show", f"{sha}:releases.json") or "[]")
        if r["version"] not in {x["version"] for x in listed}:
            sys.exit(f"{sha[:10]} does not list release {r['version']}; merge the release first")
    if r.get("parts_sha256") != digest_at(sha):
        sys.exit(f"the part files at {sha[:10]} are not those release {r['version']} was prepared with (parts_sha256 differs): "
                 "they changed after `release.py prepare`; put the new value in releases.json and merge again")
    name = f"v{r['version']}"
    _git("tag", "-a", name, sha, "-m", f"Plasmidpedia {r['version']} ({r['n_parts']} parts)")
    if push:
        _git("push", "origin", name)
    return name


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--version")
    t = sub.add_parser("tag")
    t.add_argument("version", nargs="?")
    t.add_argument("--commit", default="HEAD")
    t.add_argument("--push", action="store_true")
    r = sub.add_parser("record")
    r.add_argument("version")
    r.add_argument("commit")
    a = ap.parse_args()
    if a.cmd == "prepare":
        v = prepare(a.version)
        print(f"prepared release {v}: run python tools/check_all.py, commit, open the PR; "
              f"after the merge, python tools/release.py tag")
    elif a.cmd == "record":
        record(a.version, a.commit)
        print(f"listed release {a.version}; tag it with python tools/release.py tag {a.version}")
    else:
        print(f"tagged {tag(a.version, a.commit, a.push)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
