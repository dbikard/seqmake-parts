#!/usr/bin/env python3
"""Rewrite the catalog counts in README.md from the part files.

The README opens with numbers (parts, sourced sequences, database deposits,
claims, quoted claims, cross-checks, retired parts). Edited by hand they drift;
this recomputes them, and ``check_all.py`` runs it with the other generators, so
a stale README fails the "generated artifacts up to date" gate.

Usage::

    python tools/readme_counts.py          # rewrite README.md in place
    python tools/readme_counts.py --check  # exit 1 if README.md is out of date
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_json import is_sourced  # noqa: E402
from verify_sources import accessions  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
README = ROOT / "README.md"
# A database deposit: an accession, or a named registry/database entry.
DATABASE = re.compile(r"iGEM|BBa_|Addgene|FPbase|UniProt|\bPDB\b", re.I)


def counts(root: Path = ROOT) -> dict[str, int]:
    parts = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(root.glob("parts/*/*.json"))]
    sourced = [d for d in parts if is_sourced(d)]
    deposit = [d for d in sourced if accessions(d)
               or DATABASE.search(str((d.get("provenance") or {}).get("sequence_source") or ""))]
    claims = [c for d in parts for c in d.get("functional_claims", []) if not c.get("superseded_by")]
    status = [c.get("analysis_status") for c in claims]
    retired = json.loads((root / "retired.json").read_text(encoding="utf-8"))
    return {"parts": len(parts), "sourced": len(sourced), "deposit": len(deposit),
            "claims": len(claims),
            "quoted": sum(1 for c in claims if (c.get("source") or {}).get("quote")
                          and c["source"].get("quote_source") != "catalog-doc"),   # those are our words
            "verified": status.count("verified"), "flagged": status.count("flagged"),
            "retired": len(retired)}


# (pattern, replacement) pairs over the README's count sentences.
def rewrite(text: str, n: dict[str, int]) -> str:
    subs = [
        (r"\*\*\d+ parts\*\* for molecular", f"**{n['parts']} parts** for molecular"),
        (r"\*\*\d+ of \d+ sequences are traced", f"**{n['sourced']} of {n['parts']} sequences are traced"),
        (r"for \d+ a database deposit \(a GenBank or\s+UniProt record, an Addgene plasmid, an iGEM part, an FPbase entry\)",
         f"for {n['deposit']} a database deposit (a GenBank or\n  UniProt record, an Addgene plasmid, an iGEM part, an FPbase or PDB entry)"),
        (r"for \d+ a database deposit \(a GenBank or\s+UniProt record, an Addgene plasmid, an iGEM part, an FPbase or PDB entry\)",
         f"for {n['deposit']} a database deposit (a GenBank or\n  UniProt record, an Addgene plasmid, an iGEM part, an FPbase or PDB entry)"),
        (r"\*\*\d+ functional claims\*\*", f"**{n['claims']} functional claims**"),
        (r"\d+ of them with the supporting passage quoted", f"{n['quoted']} of them with the supporting passage quoted"),
        (r"\d+ have been cross-checked so\s+far \(\d+ confirmed, \d+ flagged\)",
         f"{n['verified'] + n['flagged']} have been cross-checked so\n  far ({n['verified']} confirmed, {n['flagged']} flagged)"),
        (r"\d+ retired parts keep a page", f"{n['retired']} retired parts keep a page"),
    ]
    for pat, rep in subs:
        text = re.sub(pat, rep, text)
    return text


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="only report whether README.md is current")
    a = ap.parse_args()
    old = README.read_text(encoding="utf-8")
    new = rewrite(old, counts())
    if a.check:
        if new != old:
            print("README.md counts are out of date: run python tools/readme_counts.py")
            return 1
        return 0
    if new != old:
        README.write_text(new, encoding="utf-8")
    print("README counts:", counts())
    return 0


if __name__ == "__main__":
    sys.exit(main())
