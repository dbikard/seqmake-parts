"""References as the catalog writes them, from PubMed's own records."""
from __future__ import annotations

from plasmidpedia.sources.web import http_headers, ncbi_params


def reference_from_summary(pmid: str, rec: dict) -> dict:
    """A catalog reference from a PubMed esummary record, in the house style
    ("Marians KJ, Soeller W, Zipursky SL" / "J Biol Chem. 1982;257(10):5656-62")."""
    authors = ", ".join(a["name"] for a in rec.get("authors", []) if a.get("authtype", "Author") == "Author")
    year = (rec.get("pubdate") or "").split(" ")[0]
    journal = f"{rec.get('source', '')}. {year}"
    if rec.get("volume"):
        journal += f";{rec['volume']}" + (f"({rec['issue']})" if rec.get("issue") else "")
    if rec.get("pages"):
        journal += f":{rec['pages']}"
    ref = {"authors": authors, "title": rec.get("title", ""), "journal": journal, "pubmed_id": str(pmid)}
    doi = [a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "doi"]
    if doi:
        ref["comment"] = f"doi:{doi[0]}"
    return ref


def fetch_references(pmids: list[str]) -> list[dict]:
    import requests
    r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                     params=ncbi_params({"db": "pubmed", "retmode": "json", "id": ",".join(pmids)}),
                     headers=http_headers(), timeout=60)
    r.raise_for_status()
    res = r.json().get("result", {})
    out = []
    for p in pmids:
        rec = res.get(p) or {}
        if not rec.get("title") or rec.get("error"):
            raise ValueError(f"PMID {p} not found in PubMed")
        out.append(reference_from_summary(p, rec))
    return out
