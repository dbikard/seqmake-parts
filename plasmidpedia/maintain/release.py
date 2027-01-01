"""Catalog releases: a named, tagged copy of the built catalog that downstream tools can pin.

A release is a calendar version (``2026.12.03``; a second one the same day is ``2026.12.03.1``) listed in
``releases.json`` on main. Its files are one commit on the branch ``releases``, tagged ``v<version>``: what
``plasmidpedia build`` makes, and each part's JSON with its papers written in. So main holds only what people write,
and the difference between two releases is the difference between two commits. (Until 2026.12.31 a tag is a commit of main.)

Tools that annotate with the catalog (seqmake) read ``releases.json`` and fetch
``https://github.com/plasmidpedia/plasmidpedia.github.io/archive/refs/tags/v2026.12.03.tar.gz``. What changed between two
releases is in ``changes.json``, where every entry names the release it first shipped in.

    plasmidpedia release prepare       # on a branch: stamp the changes, list the release, update CITATION.cff; then a pull request
    plasmidpedia release tag           # on main, after the merge: the commit on ``releases`` and its tag
    plasmidpedia release tag --push    # ... and push both (public: the owner's decision)

Each entry of ``releases.json`` carries ``parts_sha256``, so that a tool can check what it got: for every ``parts/*.gb``, one
line ``<sha256 of the file>  <name>.gb`` (two spaces), sorted by that name (until 2026.12.31 the parts stood in two folders, and
the name began with ``candidate/`` or ``validated/``); ``parts_sha256`` is the sha256 of these lines, each ended by a line feed. It
is over the files, not the archive, which GitHub makes on request. ``tag`` refuses files that give another value.

Tags only: a GitHub Release would make Zenodo archive it and mint a DOI, and that is the owner's call.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from plasmidpedia.author import changes
from plasmidpedia.build import everything, genbank_files
from plasmidpedia.model import contributors
from plasmidpedia.model.part_format import as_text
from plasmidpedia.model.releases import PARTS, RELEASES, fingerprint, load
from plasmidpedia.parts import genbank_file, in_full, part_files, read_file
from plasmidpedia.paths import BUILT, DATA, ROOT

CITATION = ROOT / "CITATION.cff"
ABOUT = """# Plasmidpedia, as released

The built catalog: each commit of this branch is one release, with its tag. Nobody edits these files; they are made from
what people write on the branch `main`, by `plasmidpedia release`.

| File | What it is |
|---|---|
| `parts/<slug>.gb`, `parts/<slug>.json` | each part, as GenBank and with everything we know of it (`FORMAT.md`) |
| `parts/<slug>.md` | a longer text, for some parts |
| `catalog.json`, `index.json` | all parts in one file, and a short entry for each |
| `catalog.ttl`, `catalog.jsonld`, `vocabulary.ttl` | the same as RDF |
| `changes.json` | parts renamed, changed or withdrawn, and in which release |

Website: https://plasmidpedia.github.io. Licence: CC BY 4.0.
"""


def _git(*args: str, cwd: Path = ROOT, env: dict[str, str] | None = None) -> str:
    return subprocess.run(["git", *args], cwd=cwd, env=env, check=True, capture_output=True, text=True).stdout.strip()


def save(rel: list[dict]) -> None:
    RELEASES.write_text(json.dumps(rel, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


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
    """``parts_sha256`` of {"<name>.gb": bytes}, as the head of this file defines it."""
    lines = "".join(f"{hashlib.sha256(files[p]).hexdigest()}  {p}\n" for p in sorted(files))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


def digest_here(root: Path = ROOT) -> str:
    """The checksum of the GenBank files as built here."""
    return parts_digest({f.name: f.read_bytes() for f in genbank_file("", root).parent.glob("*.gb")})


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
    parts = [read_file(f) for f in part_files()]
    n_parts = len(parts)
    genbank_files.main()            # the checksum is over these files
    PARTS.write_text(json.dumps({p["slug"]: fingerprint(p) for p in sorted(parts, key=lambda p: p["slug"])}, indent=0) + "\n", encoding="utf-8")
    rel.append({"version": v, "date": day, "previous": rel[-1]["version"] if rel else None,
                "n_parts": n_parts, "n_changes": n, "parts_sha256": digest_here()})
    save(rel)
    _cite(v, day)
    return v


def files_of_a_release(out: Path) -> None:
    """Everything a release holds, in the empty folder ``out``."""
    shutil.copytree(BUILT, out, dirs_exist_ok=True)
    for f in part_files():
        (out / "parts" / f.name).write_text(as_text(in_full(f.stem)), encoding="utf-8")
        if (text := f.with_suffix(".md")).exists():
            shutil.copyfile(text, out / "parts" / text.name)
    for f in (ROOT / "LICENSE", ROOT / "CITATION.cff", ROOT / "FORMAT.md", DATA / "changes.json"):
        shutil.copyfile(f, out / f.name)
    (out / "README.md").write_text(ABOUT, encoding="utf-8")


def commit_folder(folder: Path, branch: str, message: str, root: Path = ROOT) -> str:
    """The folder as the next commit of a branch, without touching the working tree."""
    with tempfile.TemporaryDirectory() as tmp:
        env = {**os.environ, "GIT_INDEX_FILE": str(Path(tmp, "index")), "GIT_WORK_TREE": str(folder), "GIT_DIR": _git("rev-parse", "--absolute-git-dir", cwd=root)}
        _git("add", "-Af", ".", cwd=folder, env=env)
        tree = _git("write-tree", cwd=folder, env=env)
    before = next((c for ref in (f"origin/{branch}", branch) if (c := _commit(ref, root))), None)
    return _git("commit-tree", tree, *(("-p", before) if before else ()), "-m", message, cwd=root)


def _commit(ref: str, root: Path) -> str:
    return subprocess.run(["git", "rev-parse", "-q", "--verify", f"{ref}^{{commit}}"], cwd=root, capture_output=True, text=True).stdout.strip()


def tag(push: bool) -> str:
    """Commit the files of the last release listed to the branch ``releases``, and tag that commit."""
    r = load()[-1]
    name, main = f"v{r['version']}", _git("rev-parse", "--short=10", "HEAD")
    if _git("status", "--porcelain"):
        sys.exit("commit or put aside your changes first: a release is made from a commit of main")
    if r["version"] not in _git("show", "origin/main:releases.json"):
        sys.exit(f"main does not list release {r['version']}: merge the release first")
    if _commit(name, ROOT):
        sys.exit(f"{name} exists, and a tag is never moved")
    everything.main()
    if r["parts_sha256"] != digest_here():
        sys.exit(f"the parts are not those release {r['version']} was prepared with (parts_sha256 differs): they changed after "
                 "plasmidpedia release prepare; prepare it again on a branch and merge that")
    _git("fetch", "-q", "origin", "+refs/heads/releases*:refs/remotes/origin/releases*")
    with tempfile.TemporaryDirectory() as tmp:
        files_of_a_release(Path(tmp))
        commit = commit_folder(Path(tmp), "releases", f"Plasmidpedia {r['version']} ({r['n_parts']} parts)\n\nBuilt from {main} of main.")
    _git("update-ref", "refs/heads/releases", commit)
    _git("tag", "-a", name, commit, "-m", f"Plasmidpedia {r['version']} ({r['n_parts']} parts)")
    if push:
        _git("push", "--atomic", "origin", "releases", name)
    return name


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--version")
    t = sub.add_parser("tag")
    t.add_argument("--push", action="store_true")
    a = ap.parse_args()
    if a.cmd == "prepare":
        v = prepare(a.version)
        print(f"prepared release {v}: run plasmidpedia check, commit, open the PR; "
              f"after the merge, plasmidpedia release tag")
    else:
        print(f"tagged {tag(a.push)}")
    return 0
