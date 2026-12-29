#!/usr/bin/env python3
"""Run the whole consistency gate suite in one command — the checks CI runs.

`passes locally` should mean `passes CI`. Run before committing:
    python tools/check_all.py [-j WORKERS]

Mirrors ``.github/workflows/validate.yml``: the content / requests / link guards,
JSON-schema validation, regeneration of every generated artifact (``.gb``,
``catalog.json``, the RDF) with a staleness check, the library quality gate, the
SHACL shapes, and the test suite. This is the single definition of "the gates" — keep CI in step with it.

Gates that do not depend on each other run concurrently, each test file in its own
pytest process. A stage starts only when the previous one is done, because the
regeneration stages rewrite files the other gates read. A gate that passes prints
one line; one that fails prints its whole output, and is named again at the end.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PY = sys.executable
GENERATED = ["parts", "catalog.json", "index.json", "llms.txt",
             "catalog.ttl", "catalog.jsonld", "vocabulary.ttl", "tools/catalog_context.jsonld", "README.md"]
Gate = tuple[str, list[str]]


def tool(label: str, script: str, *args: str) -> Gate:
    return label, [PY, f"tools/{script}", *args]


def test_gates() -> list[Gate]:
    """One gate per test file, by pytest's own file patterns."""
    files = sorted({*(ROOT / "tests").rglob("test_*.py"), *(ROOT / "tests").rglob("*_test.py")})
    # The RDF tests take the longest: start them first.
    files.sort(key=lambda f: f.name != "test_build_rdf.py")
    # no:cacheprovider — concurrent runs would write the same .pytest_cache.
    return [(f"tests: {f.name}", [PY, "-m", "pytest", str(f.relative_to(ROOT)), "-q",
                                  "-p", "no:cacheprovider"]) for f in files]


def run_stage(gates: list[Gate], workers: int) -> list[str]:
    """Run independent gates concurrently; the labels of those that failed."""
    def run(gate: Gate) -> tuple[int, str, float]:
        start = time.monotonic()
        p = subprocess.run(gate[1], cwd=ROOT, text=True, encoding="utf-8", errors="replace",
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return p.returncode, p.stdout.strip(), time.monotonic() - start

    failed = []
    with ThreadPoolExecutor(workers) as pool:
        futures = {pool.submit(run, g): g[0] for g in gates}
        for fut in as_completed(futures):
            label = futures[fut]
            code, out, secs = fut.result()
            if code == 0:
                last = out.splitlines()[-1] if out else ""
                print(f"ok    {label} ({secs:.1f}s)  {last}", flush=True)
            else:
                failed.append(label)
                print(f"\nFAIL  {label} (exit {code}, {secs:.1f}s)\n{out}\n", flush=True)
    return failed


def main() -> int:
    ap = argparse.ArgumentParser(description="Run every gate CI runs.")
    ap.add_argument("-j", "--workers", type=int, default=6, help="concurrent processes (default 6)")
    workers = ap.parse_args().workers

    failed = run_stage([
        tool("content guard", "check_content.py"),
        tool("requests guard", "check_requests.py"),
        tool("link guard", "check_links.py"),
        tool("schema validation", "validate_parts.py"),
    ], workers)

    # regenerate every generated artifact, then assert nothing drifted; the
    # catalog and the RDF are built from the .gb files, so those come first
    failed += run_stage([tool("regenerate .gb", "build_gb.py")], workers)
    failed += run_stage([
        tool("write FORMAT.md from the schema", "build_format.py"),
        tool("rebuild catalog.json + downloads", "build_catalog.py"),
        tool("rebuild RDF", "build_rdf.py"),
        tool("README counts", "readme_counts.py"),
    ], workers)
    failed += run_stage([("generated artifacts up to date (if not, commit the regenerated files)",
                          ["git", "diff", "--stat", "--exit-code", "--", *GENERATED])], workers)

    final = [
        ("SHACL shapes", ["pyshacl", "-s", "tools/shapes.ttl", "-i", "rdfs", "catalog.ttl"]),
        *test_gates(),
        tool("library quality gate", "check_library.py"),
        tool("descriptions a person can read", "check_descriptions.py"),
    ]
    if subprocess.run(["git", "rev-parse", "--verify", "-q", "main"], cwd=ROOT,
                      capture_output=True).returncode == 0:
        final.append(tool("changelog records this branch's changes", "changes.py", "check"))
    failed += run_stage(final, workers)

    if failed:
        print("\nSOME GATES FAILED: " + ", ".join(failed))
        return 1
    print("\nALL GATES PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
