"""Compare what the annotation page says about a folder of plasmids before and after your change.

    plasmidpedia check annotations <folder of .gb, .gbk, .fasta or .fa files>
    plasmidpedia check annotations <folder> --against v2026.12.31 -j 4

Annotates every file with this checkout, uncommitted changes included, and with the commit given by
``--against`` (origin/main), checked out in a temporary folder. Prints where the two differ and exits 1 if
they do. It needs the engine (see DEVELOPING.md, "Set up and run"); both sides run with the installed one.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]       # no import: this file also runs on its own, against another version of the package

KINDS = {".gb", ".gbk", ".fasta", ".fa"}
_page = None


def _start(root: str, scratch: str) -> None:
    global _page
    sys.path[:0] = [root, f"{root}/website/annotate"]
    import annotate_page
    from plasmidpedia.website.annotate import catalog_bundle
    catalog = next(f for f in (Path(root, "built", "catalog.json"), Path(root, "catalog.json")) if f.exists())      # until 2026.12.31, in git
    bundle = catalog_bundle(json.loads(catalog.read_text(encoding="utf-8")))
    folder = Path(tempfile.mkdtemp(dir=scratch))
    for name, text in bundle["files"].items():
        (folder / name).write_text(text, encoding="utf-8")
    annotate_page.init(str(folder), json.dumps(bundle["parts"]), json.dumps(bundle["stories"]))
    _page = annotate_page


def _one(path: str) -> tuple[str, dict]:
    try:
        said = json.loads(_page.annotate(Path(path).read_bytes(), Path(path).name, True))
        if "error" not in said:
            said["rest"] = json.loads(_page.rest())
            said["rest"]["restriction_sites"].sort(key=json.dumps)      # their order differs from run to run
        return Path(path).name, said
    except Exception as exc:      # a crash on one plasmid is a result to compare, not the end of the run
        return Path(path).name, {"error": repr(exc)}


def differences(a, b, at: str = "") -> list[str]:
    """Where two results differ, one line for each place."""
    if isinstance(a, dict) and isinstance(b, dict):
        return [d for k in sorted(a.keys() | b.keys()) for d in differences(a.get(k), b.get(k), f"{at}.{k}" if at else k)]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, f"{at}[{i}]")]
    if isinstance(a, list) and isinstance(b, list):
        gone, new = [x for x in a if x not in b], [y for y in b if y not in a]
        return [f"{at}: no longer {json.dumps(x, ensure_ascii=False)[:200]}" for x in gone] \
            + [f"{at}: new {json.dumps(y, ensure_ascii=False)[:200]}" for y in new] or [f"{at}: {len(a)} entries, now {len(b)}"]
    return [] if a == b else [f"{at}: {json.dumps(a, ensure_ascii=False)[:120]} -> {json.dumps(b, ensure_ascii=False)[:120]}"]


def _results(root: Path, files: list[str], jobs: int, scratch: str) -> dict:
    """Build and run one checkout in processes of its own: two versions of a module cannot share one."""
    if (root / "plasmidpedia/build/everything.py").exists():
        subprocess.run([sys.executable, "-m", "plasmidpedia", "build"], cwd=root, check=True, stdout=subprocess.DEVNULL, env={**os.environ, "PYTHONPATH": str(root)})
    out = Path(scratch, f"{root.name}-said.json")
    listed = Path(scratch, "files.json")
    listed.write_text(json.dumps(files), encoding="utf-8")
    subprocess.run([sys.executable, "-P", __file__, "--one-side", str(root), str(listed), str(out), str(jobs)], check=True,
                   env={**os.environ, "PYTHONHASHSEED": "0", "PYTHONWARNINGS": "ignore", "OMP_NUM_THREADS": "1"})
    return json.loads(out.read_text(encoding="utf-8"))


def _one_side(root: str, listed: str, out: str, jobs: str) -> int:
    with tempfile.TemporaryDirectory() as scratch, Pool(int(jobs), _start, (root, scratch)) as pool:
        said = dict(pool.imap_unordered(_one, json.loads(Path(listed).read_text(encoding="utf-8"))))
    Path(out).write_text(json.dumps(said), encoding="utf-8")
    return 0


def main() -> int:
    if sys.argv[1:2] == ["--one-side"]:
        return _one_side(*sys.argv[2:])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--against", default="origin/main", metavar="COMMIT")
    ap.add_argument("-j", "--jobs", type=int, default=2)
    args = ap.parse_args()
    files = sorted(str(p.resolve()) for p in args.folder.iterdir() if p.suffix.lower() in KINDS)
    if not files:
        ap.error(f"no .gb, .gbk, .fasta or .fa file in {args.folder}")
    git = ["git", "-C", str(ROOT), "worktree"]
    with tempfile.TemporaryDirectory() as scratch:
        old = Path(scratch, "before")
        subprocess.run([*git, "add", "--quiet", "--detach", str(old), args.against], check=True)
        try:
            before, after = _results(old, files, args.jobs, scratch), _results(ROOT, files, args.jobs, scratch)
        finally:
            subprocess.run([*git, "remove", "--force", str(old)], check=True)
    changed = {n: d for n in before if (d := differences(before[n], after[n]))}
    for name, places in changed.items():
        print(name, *places[:20], *([f"... and {len(places) - 20} more"] if len(places) > 20 else []), sep="\n  ")
    failed = sorted(n for n in after if "error" in after[n])
    if failed:
        print(f"not annotated: {', '.join(failed)}")
    print(f"{len(files)} plasmids, {len(changed)} differ")
    return bool(changed)


if __name__ == "__main__":
    raise SystemExit(main())
