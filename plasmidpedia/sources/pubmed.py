"""Papers as ``data/papers.json`` describes them, from PubMed's own records."""
from __future__ import annotations

from plasmidpedia.sources.web import http_headers, ncbi_params


def describe(rec: dict) -> dict:
    """Authors, title, journal and DOI from a PubMed summary, in one style: "Marians KJ, Soeller W, Zipursky SL",
    "J Biol Chem. 1982;257(10):5656-62"."""
    journal = f"{rec.get('source', '')}. {(rec.get('pubdate') or '').split(' ')[0]}"
    if rec.get("volume"):
        journal += f";{rec['volume']}" + (f"({rec['issue']})" if rec.get("issue") else "")
    if rec.get("pages"):
        journal += f":{rec['pages']}"
    paper = {"authors": ", ".join(a["name"] for a in rec.get("authors", []) if a.get("authtype", "Author") == "Author"),
             "title": rec.get("title", ""), "journal": journal}
    doi = next((a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "doi"), None)
    return paper | ({"doi": doi} if doi else {})


def papers(numbers: list[str]) -> dict[str, dict]:
    """``pmid:123`` -> the paper, for every PubMed number."""
    import requests
    r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                     params=ncbi_params({"db": "pubmed", "retmode": "json", "id": ",".join(numbers)}),
                     headers=http_headers(), timeout=60)
    r.raise_for_status()
    found = r.json().get("result", {})
    for n in numbers:
        if not found.get(n, {}).get("title") or found[n].get("error"):
            raise ValueError(f"PMID {n} not found in PubMed")
    return {f"pmid:{n}": describe(found[n]) for n in numbers}
