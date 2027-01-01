"""Papers by DOI, from Crossref: for those PubMed does not have."""
from __future__ import annotations

from plasmidpedia.sources.web import http_headers


def work(doi: str) -> dict | None:
    """Crossref's own record of a DOI."""
    import requests
    r = requests.get(f"https://api.crossref.org/works/{doi}", headers=http_headers(), timeout=30)
    return r.json()["message"] if r.status_code == 200 else None


def paper(doi: str) -> dict:
    """The paper as ``data/papers.json`` describes it, in the style of ``sources/pubmed.py``."""
    if not (m := work(doi)):
        raise ValueError(f"DOI {doi} not found in Crossref")
    authors = ", ".join(f"{a['family']} {''.join(x[0] for x in a.get('given', '').replace('-', ' ').split())}".strip()
                        for a in m.get("author") or [] if a.get("family"))
    server = (m.get("institution") or [{}])[0].get("name") if m.get("type") == "posted-content" else None      # bioRxiv
    journal = f"{server or (m.get('container-title') or [m.get('publisher', '')])[0]}. {m['issued']['date-parts'][0][0]}"
    journal += " (preprint)" if server else ""
    journal += f";{m['volume']}" if m.get("volume") else ""
    journal += f"({m['issue']})" if m.get("issue") and m.get("volume") else ""
    journal += f":{m['page']}" if m.get("page") else ""
    return {"authors": authors, "title": (m.get("title") or [""])[0], "journal": journal, "doi": doi}
