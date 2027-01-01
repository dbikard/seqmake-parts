"""Where parts come from: the stories in ``stories/``, as pages and as ``stories.json``."""
from __future__ import annotations

import functools
import json

from plasmidpedia.paths import STORIES
from plasmidpedia.website.claims import record_name
from plasmidpedia.website.layout import E, link, suggest_button



def story_html(slug: str) -> str:
    """The part's history, for a part that has one (stories/*.json)."""
    out = []
    for s in map(public_story, load_stories()):
        if slug in s["applies_to"]:
            src = ", ".join(link(x["url"], E(x["label"])) for x in s["sources"])
            orig = f'Original paper: {E(s["original"]["citation"])}. ' if s["original"] else ""
            out.append(f'<div class="story"><h2>{E(s["hook"])}</h2><p>{E(s["text"])}</p><p class="src">{orig}Sources: {src}</p>'
                       + suggest_button("Suggest an edit", suggest="text", part=slug, field="story",
                                        file=f"stories/{s['key']}.json", now=f"{s['hook']} {s['text']}") + "</div>")
    return "".join(out)


@functools.lru_cache(maxsize=1)
def load_stories() -> list[dict]:
    """The sourced part stories (stories/*.json), as the site shows them."""
    return [json.loads(f.read_text(encoding="utf-8")) for f in sorted((STORIES).glob("*.json"))]


def public_story(s: dict) -> dict:
    """A story as readers get it: the text and its sources, without the quotes."""
    sources, seen = [], set()
    for f in s["facts"]:
        src = f["source"]
        url = (f"https://pubmed.ncbi.nlm.nih.gov/{src['pmid']}/" if src.get("pmid")
               else f"https://doi.org/{src['doi']}" if src.get("doi") else src.get("url", ""))
        if url and url not in seen:
            seen.add(url)
            sources.append({"url": url, "label": f"PMID {src['pmid']}" if src.get("pmid") else
                            src.get("doi") or record_name(url)})
    return {"key": s["key"], "applies_to": s["applies_to"], "common_name": s["common_name"], "names": s["names"],
            "hook": s["hook"], "text": " ".join(s["story"]), "sources": sources,
            "original": s.get("original_reference")}


def stories_file() -> dict:
    """stories.json, for programs: every story once, with the parts it is about. The catalog does not
    repeat them, so that who wants sequences only does not load them."""
    return {"about": "Where parts of Plasmidpedia came from. applies_to: slugs of the parts a story is about.", "license": "CC-BY-4.0",
            "stories": [{k: s[k] for k in ("key", "applies_to", "hook", "text", "sources")} for s in map(public_story, load_stories())]}


_COMMON: dict[str, str] = {}


def common_name(p: dict) -> str:
    """What a bench biologist calls the part: its story's name for it, else the
    resistance its marker gives (AmpR), else nothing (the part's own name serves)."""
    if not _COMMON:
        _COMMON.update({"": ""}, **{slug: s["common_name"] for s in load_stories()
                                      for slug in s["names"] if " and " not in s["common_name"]})
    marker = p.get("marker") or ""
    # a marker's promoter carries the marker's name in the part, and is not the marker
    gene = p.get("feature_type") in ("CDS", "gene", "protein_domain")
    common = _COMMON.get(p["slug"]) or (marker if gene and "/" not in marker else "")
    # the story of a gene may cover its promoter, which is not to be called the gene
    return "" if p.get("feature_type") == "promoter" and "promoter" not in common.lower() else common
