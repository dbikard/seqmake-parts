#!/usr/bin/env python3
"""Check every part's references against PubMed.

A reference is hand-written (authors, title, journal, PMID, DOI); a wrong PMID
under a right title is easy to miss and sends readers to the wrong paper
(Pm cited PMID 20382764, a B. subtilis paper, under the title of the XylS
paper it meant). This fetches each cited PMID's PubMed summary (cached in
``.source-cache/``) and reports, per part:

* ``FAIL`` the PMID does not exist, or its PubMed title does not match the
  title written in the reference;
* ``FAIL`` the DOI written in the reference (``comment: doi:...``) differs from
  PubMed's DOI for that PMID;
* ``warn`` a functional claim cites a PMID that is not among the part's references.

Needs the network, so it is not part of CI; run it when you add or edit references.

Usage::

    python tools/verify_refs.py               # all parts
    python tools/verify_refs.py --slug Pm     # some parts
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import unicodedata
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from env import http_headers, load_env, ncbi_params  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / ".source-cache"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "Δ": "delta", "ε": "epsilon",
         "κ": "kappa", "λ": "lambda", "μ": "mu", "π": "pi", "σ": "sigma", "φ": "phi", "Φ": "phi",
         "ψ": "psi", "Ψ": "psi", "ω": "omega", "Ω": "omega", "θ": "theta"}


def norm_title(t: str) -> str:
    """Lower-case letters and digits only, accents folded and Greek letters
    spelled out: titles compare equal across punctuation, italics markup,
    'λ' versus 'lambda' and trailing periods."""
    t = "".join(GREEK.get(c, c) for c in (t or ""))
    t = unicodedata.normalize("NFKD", t)
    t = "".join(c for c in t if not unicodedata.combining(c))
    t = re.sub(r"<[^>]+>", "", t)
    return re.sub(r"[^a-z0-9]+", "", t.lower())


def titles_match(written: str, pubmed: str) -> bool:
    """Equal after normalisation, or one a prefix of the other (references
    sometimes shorten long titles)."""
    a, b = norm_title(written), norm_title(pubmed)
    if not a or not b:
        return False
    return a == b or (len(a) >= 30 and (b.startswith(a) or a.startswith(b)))


def title_similarity(a: str, b: str) -> float:
    """Similarity of two normalised titles (0-1); close titles differ by a word or
    a PubMed typo, a wrong paper scores far lower."""
    from difflib import SequenceMatcher
    return SequenceMatcher(None, norm_title(a), norm_title(b)).ratio()


def doi_of(ref: dict) -> str | None:
    m = re.search(r"doi:\s*(\S+)", str(ref.get("comment") or ""), re.I)
    return m.group(1).rstrip(".").lower() if m else None


def summaries(pmids: list[str]) -> dict[str, dict]:
    """PubMed summaries for PMIDs (cached one file per PMID)."""
    import requests
    CACHE.mkdir(exist_ok=True)
    out, need = {}, []
    for p in pmids:
        f = CACHE / f"pubmed-{p}.json"
        if f.exists():
            out[p] = json.loads(f.read_text(encoding="utf-8"))
        else:
            need.append(p)
    for i in range(0, len(need), 150):
        batch = need[i:i + 150]
        for attempt in range(4):
            r = requests.get(ESUMMARY, params=ncbi_params({"db": "pubmed", "retmode": "json",
                                                           "id": ",".join(batch)}), headers=http_headers(), timeout=120)
            if r.status_code == 200:
                break
            time.sleep(2 ** attempt)
        res = r.json().get("result", {})
        for p in batch:
            rec = res.get(p) or {}
            if rec.get("error"):
                rec = {}
            doi = [a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "doi"]
            out[p] = {"title": rec.get("title", ""), "doi": doi[0].lower() if doi else None}
            if rec:
                (CACHE / f"pubmed-{p}.json").write_text(json.dumps(out[p]), encoding="utf-8")
        time.sleep(0.4)
    return out


def check_part(d: dict, pub: dict[str, dict]) -> list[tuple[str, str]]:
    """(verdict, detail) findings for one part."""
    out = []
    cited = set()
    for ref in d.get("references", []):
        p = str(ref.get("pubmed_id") or "").strip()
        if not p:
            continue
        cited.add(p)
        s = pub.get(p) or {}
        if not s.get("title"):
            out.append(("FAIL", f"PMID {p} not found in PubMed"))
            continue
        if not ref.get("title"):
            out.append(("warn", f"PMID {p}: reference has no title (PubMed: {s['title'][:60]!r})"))
        elif not titles_match(ref.get("title", ""), s["title"]):
            sim = title_similarity(ref["title"], s["title"])
            verdict = "warn" if sim >= 0.9 else "FAIL"
            out.append((verdict, f"PMID {p}: reference title {ref['title'][:60]!r} but PubMed has "
                                 f"{s['title'][:60]!r} ({sim:.0%} similar)"))
        d_written = doi_of(ref)
        if d_written and s.get("doi") and d_written != s["doi"]:
            out.append(("FAIL", f"PMID {p}: reference DOI {d_written} but PubMed has {s['doi']}"))
    for c in d.get("functional_claims", []):
        p = str((c.get("source") or {}).get("pmid") or "").strip()
        if p and p not in cited:
            out.append(("warn", f"claim {c.get('id')!r} cites PMID {p}, not among the references"))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slug", action="append", default=[])
    a = ap.parse_args()
    load_env()
    parts = []
    for jf in sorted(ROOT.glob("parts/*/*.json")):
        d = json.loads(jf.read_text(encoding="utf-8"))
        if not a.slug or d["slug"] in a.slug:
            parts.append(d)
    pmids = sorted({str(r.get("pubmed_id")).strip() for d in parts for r in d.get("references", [])
                    if str(r.get("pubmed_id") or "").strip()})
    pub = summaries(pmids)
    fails = warns = 0
    for d in parts:
        for verdict, detail in check_part(d, pub):
            fails += verdict == "FAIL"
            warns += verdict == "warn"
            print(f"{verdict:5} {d['slug']}: {detail}")
    print(f"\n{len(parts)} part(s), {len(pmids)} PMID(s) checked: {fails} failure(s), {warns} warning(s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
