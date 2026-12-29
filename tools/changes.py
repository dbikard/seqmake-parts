#!/usr/bin/env python3
"""The catalog's machine-readable changelog: ``changes.json``.

Annotation tools (seqmake first) store part names and sequences on plasmids. A
rename, a sequence change or a retirement makes those stored copies stale, and
a consumer that last synced months ago needs to know what changed since. This
lists every such change, oldest first, one entry each:

* ``renamed``   a part's name changed: ``from``, ``to``, and whether the old name
  is kept as a synonym (``from_kept_as_synonym``) so old labels still resolve;
* ``slug``      a part's slug (file name, IRI) changed: ``from``, ``to``;
* ``sequence``  a part's bases changed: lengths and SHA-256 of the upper-case
  sequence before and after (match stored copies by hash);
* ``retired``   a part left the catalog: ``name``, ``replaced_by`` (a slug or null);
* ``removed``   a part file went away without a ``retired.json`` entry (history only).

Each entry has ``date``, ``commit`` (the merge commit on main; null until merged)
and ``release`` (the catalog release it first shipped in, stamped by
``tools/release.py``; absent until then).

Usage::

    python tools/changes.py backfill            # rebuild from main's first-parent history
    python tools/changes.py record [BASE]       # append this branch's changes (BASE: merge-base with main)
    python tools/changes.py check [BASE]        # exit 1 if a change since BASE is not recorded
    python tools/changes.py diff BASE [HEAD]    # print the changes between two refs as JSON
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CHANGES = ROOT / "changes.json"


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True,
                          text=True).stdout


def _main_name(d: dict) -> tuple[str, list[str]]:
    q = d["features"][0]["qualifiers"]
    return (q.get("label") or [d["slug"]])[0], list(q.get("synonym") or [])


def _summary(d: dict) -> dict:
    name, syn = _main_name(d)
    seq = d.get("sequence", "").upper()
    return {"name": name, "synonyms": syn, "seq_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            "length": len(seq)}


def parts_at(ref: str | None) -> tuple[dict[str, dict], dict]:
    """slug -> summary for every part at a git ref (None: the working tree), and
    that tree's retired.json."""
    if ref is None:
        parts = {}
        for f in sorted(ROOT.glob("parts/*/*.json")):
            d = json.loads(f.read_text(encoding="utf-8"))
            parts[d["slug"]] = _summary(d)
        rf = ROOT / "retired.json"
        return parts, (json.loads(rf.read_text(encoding="utf-8")) if rf.exists() else {})
    paths = [p for p in _git("ls-tree", "-r", "--name-only", ref, "--", "parts").splitlines()
             if p.endswith(".json") and p.count("/") == 2]
    want = paths + (["retired.json"] if "retired.json" in _git("ls-tree", "--name-only", ref).split() else [])
    blobs = _cat(ref, want)
    parts = {}
    for p in paths:
        d = json.loads(blobs[p])
        parts[d.get("slug") or Path(p).stem] = _summary(d)
    return parts, (json.loads(blobs["retired.json"]) if "retired.json" in blobs else {})


def _cat(ref: str, paths: list[str]) -> dict[str, str]:
    """Contents of several files at a ref, with one ``git cat-file --batch``."""
    if not paths:
        return {}
    inp = "".join(f"{ref}:{p}\n" for p in paths).encode()
    raw = subprocess.run(["git", "cat-file", "--batch"], cwd=ROOT, input=inp, check=True,
                         capture_output=True).stdout
    out, i = {}, 0
    for p in paths:
        nl = raw.index(b"\n", i)
        size = int(raw[i:nl].split()[2])
        out[p] = raw[nl + 1:nl + 1 + size].decode("utf-8")
        i = nl + 1 + size + 1
    return out


def diff(old: dict[str, dict], new: dict[str, dict], retired: dict) -> list[dict]:
    """Change entries (without date/commit) from one part set to the next."""
    out: list[dict] = []
    gone = sorted(set(old) - set(new))
    came = sorted(set(new) - set(old))
    # a slug change keeps the bases: pair a vanished slug with a new one of the same sequence
    moved = {}
    for s in gone:
        if s in retired:
            continue
        same = [c for c in came if c not in moved.values() and new[c]["seq_sha256"] == old[s]["seq_sha256"]]
        if len(same) == 1:
            moved[s] = same[0]
    for s, t in moved.items():
        out.append({"change": "slug", "slug": t, "from": s, "to": t})
    pairs = [(s, s) for s in sorted(set(old) & set(new))] + sorted(moved.items())
    for s, t in pairs:
        a, b = old[s], new[t]
        if a["name"] != b["name"]:
            out.append({"change": "renamed", "slug": t, "from": a["name"], "to": b["name"],
                        "from_kept_as_synonym": a["name"].lower() in {x.lower() for x in b["synonyms"]}})
        if a["seq_sha256"] != b["seq_sha256"]:
            out.append({"change": "sequence", "slug": t,
                        "from_length": a["length"], "to_length": b["length"],
                        "from_sha256": a["seq_sha256"], "to_sha256": b["seq_sha256"]})
    for s in gone:
        if s in moved:
            continue
        if s in retired:
            out.append({"change": "retired", "slug": s, "name": old[s]["name"],
                        "replaced_by": retired[s].get("replaced_by")})
        else:
            out.append({"change": "removed", "slug": s, "name": old[s]["name"]})
    return out


def _key(e: dict) -> tuple:
    return (e["change"], e["slug"], e.get("to") or e.get("to_sha256") or e.get("name"))


def load() -> list[dict]:
    return json.loads(CHANGES.read_text(encoding="utf-8")) if CHANGES.exists() else []


def save(entries: list[dict]) -> None:
    CHANGES.write_text(json.dumps(entries, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def append(entries: list[dict]) -> int:
    """Add entries not yet recorded; returns how many were added."""
    have = load()
    seen = {_key(e) for e in have}
    new = [e for e in entries if _key(e) not in seen]
    if new:
        save(have + new)
    return len(new)


def backfill(ref: str = "main") -> list[dict]:
    """Entries for every merge on ``ref``'s first-parent history that touched parts."""
    log = _git("log", "--first-parent", "--reverse", "--format=%H %ad", "--date=short", ref,
               "--", "parts", "retired.json").split("\n")
    out: list[dict] = []
    final = parts_at(ref)[1]   # parts dropped before retired.json existed are retired in it now
    for line in filter(None, log):
        sha, date = line.split()
        parent = _git("rev-list", "--parents", "-n", "1", sha).split()[1:2]
        old = parts_at(parent[0])[0] if parent else {}
        new, retired = parts_at(sha)
        for e in diff(old, new, {**final, **retired}):
            out.append({"date": date, "commit": sha[:10], **e})
    return out


def _base(arg: str | None) -> str:
    if arg:
        return arg
    have = _git("for-each-ref", "--format=%(refname:short)", "refs/heads/main", "refs/remotes/upstream/main",
                "refs/remotes/origin/main").split()      # a clone of one branch has no local main
    if not have:
        sys.exit("no main branch here: git fetch origin main:main, or name the base (record <commit>)")
    return _git("merge-base", have[0], "HEAD").strip()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("backfill")
    for c in ("record", "check"):
        sub.add_parser(c).add_argument("base", nargs="?")
    d = sub.add_parser("diff")
    d.add_argument("base")
    d.add_argument("head", nargs="?")
    a = ap.parse_args()
    if a.cmd == "backfill":
        entries = backfill()
        save(entries)
        print(f"changes.json: {len(entries)} entries from main's history")
        return 0
    base = _base(getattr(a, "base", None))
    old = parts_at(base)[0]
    new, retired = parts_at(getattr(a, "head", None))
    found = diff(old, new, retired)
    if a.cmd == "diff":
        print(json.dumps(found, indent=1, ensure_ascii=False))
        return 0
    if a.cmd == "record":
        today = dt.date.today().isoformat()
        n = append([{"date": today, "commit": None, **e} for e in found])
        print(f"changes.json: {n} new entr{'y' if n == 1 else 'ies'} since {base[:10]}")
        return 0
    seen = {_key(e) for e in load()}
    missing = [e for e in found if _key(e) not in seen]
    for e in missing:
        print(f"[changes] {e['change']} {e['slug']} is not in changes.json")
    if missing:
        print("run: python tools/changes.py record")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
