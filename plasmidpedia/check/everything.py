"""Rebuild what is generated, then run every check and test: the same command here and on GitHub.

    plasmidpedia check            before you propose a change; commit the files it rebuilt
    plasmidpedia check -j 3       three things at a time (the default is half the processors)
    plasmidpedia check --fast     without the tests: enough after a change to parts or stories

On GitHub ``--committed`` also refuses a generated file that was not committed. Tests that need a browser are
skipped without playwright and a built site (``plasmidpedia site``); GitHub runs them too.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from plasmidpedia.paths import ROOT

GENERATED = ["parts", "FORMAT.md", "README.md", "catalog.json", "index.json", "llms.txt"]
Task = tuple[str, list[str]]


def command(name: str, *options: str) -> Task:
    return name, [sys.executable, "-m", "plasmidpedia", *name.split(), *options]


# Each stage reads what the one before it wrote; the tasks of one stage do not depend on each other.
CHECK_SOURCES = [command(f"check {x}") for x in ("schema", "content", "links", "wanted-papers")]
BUILD = [
    [command("build genbank"), command("build format")],
    [command("build catalog")],
    [command("build rdf"), command("build readme")],
]


def last_checks(fast: bool, base: str | None) -> list[Task]:
    tasks = [
        command("check library"),
        command("check descriptions"),
        ("ruff", [sys.executable, "-m", "ruff", "check", "-q"]),
    ]
    if base:
        tasks.append(command("changes", "check", base))
    if not fast:
        files = sorted((ROOT / "tests").rglob("test_*.py"), key=lambda f: f.name != "test_rdf_shapes.py")     # the longest first
        tasks += [(f"tests/{f.relative_to(ROOT / 'tests')}",
                   [sys.executable, "-m", "pytest", str(f), "-q", "-p", "no:cacheprovider"]) for f in files]
    return tasks


def run(tasks: list[Task], workers: int) -> list[str]:
    """Run tasks side by side and print what fails; the names of those that failed."""
    def one(task: Task) -> tuple[int, str, float]:
        start = time.monotonic()
        p = subprocess.run(task[1], cwd=ROOT, text=True, encoding="utf-8", errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return p.returncode, p.stdout.strip(), time.monotonic() - start

    failed = []
    with ThreadPoolExecutor(workers) as pool:
        running = {pool.submit(one, t): t[0] for t in tasks}
        for done in as_completed(running):
            name, (code, out, took) = running[done], done.result()
            if code:
                failed.append(name)
                print(f"\nFAILED  {name} ({took:.0f} s)\n{out}\n", flush=True)
            else:
                print(f"ok      {name} ({took:.0f} s)  {out.splitlines()[-1] if out else ''}", flush=True)
    return failed


def rebuilt() -> list[str]:
    """Generated files that differ from the last commit."""
    lines = subprocess.run(["git", "status", "--porcelain", "-uall", "--", *GENERATED, ":!parts/**/*.json", ":!parts/**/*.md"],
                           cwd=ROOT, text=True, capture_output=True, check=True).stdout.splitlines()
    return [line[3:] for line in lines]


def has(ref: str) -> bool:
    return subprocess.run(["git", "rev-parse", "--verify", "-q", ref], cwd=ROOT, capture_output=True).returncode == 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-j", "--jobs", type=int, default=max(2, (os.cpu_count() or 4) // 2), help="how many things at a time (half of the processors)")
    ap.add_argument("--fast", action="store_true", help="leave out the tests")
    ap.add_argument("--committed", action="store_true", help="fail when a generated file was not committed")
    ap.add_argument("--base", help="the commit your change starts from (main)")
    args = ap.parse_args()
    base = args.base or next((ref for ref in ("upstream/main", "origin/main", "main") if has(ref)), None)

    failed = run(CHECK_SOURCES, args.jobs)
    for stage in BUILD if not failed else []:
        failed += run(stage, args.jobs)
    stale = rebuilt() if not failed else []
    if stale and args.committed:
        failed.append("generated files not committed: " + ", ".join(stale[:10]))
    if not failed or args.committed:
        failed += run(last_checks(args.fast, base), args.jobs)

    if failed:
        print("\nFAILED: " + "; ".join(failed))
        return 1
    print("\nEverything passes." + (f" Commit the {len(stale)} rebuilt files with your change." if stale else ""))
    return 0
