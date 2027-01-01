"""The pages of the contributors, and who is named on a part's page."""
from __future__ import annotations

import datetime
import functools
import os
from pathlib import Path

from plasmidpedia.model import contributors
from plasmidpedia.model.addresses import BASE_IRI
from plasmidpedia.website.layout import NAME, E, page, suggest_button


@functools.lru_cache(maxsize=1)
def people() -> list[dict]:
    return contributors.load(Path(os.environ.get("CONTRIBUTORS") or contributors.FOLDER))


@functools.lru_cache(maxsize=1)
def _credits() -> dict:
    return contributors.by_part(people())


def credit_html(slug: str) -> str:
    rows = _credits().get(slug)
    if not rows:
        return ""
    li = "".join(f'<li><a href="../../contributors/{E(p["id"])}/">{E(p["name"])}</a><br><span class="src">{told(p, w)}</span></li>' for p, w in rows)
    return f'<h2>Contributors</h2><ul class="tlist">{li}</ul>'


def told(p: dict, w: dict) -> str:
    """One contribution: the sentence, what an agent did in it, the day and the public record."""
    day = datetime.date.fromisoformat(w["date"]) if w.get("date") else None
    return " ".join(x for x in (E(w["said"]), E(contributors.share(p, w)), f"{day.day} {day:%b %Y}." if day else "", f'<a href="{E(w["link"])}">See the {"change" if w.get("parts") else "work"}</a>') if x)


def contributor_pages(out: Path, names: dict[str, str]) -> list[str]:
    """contributors/ and a page for each person, to link from a CV. Returns their addresses."""
    def orcid(p):
        return f'<a href="https://orcid.org/{E(p["orcid"])}" rel="me">ORCID {E(p["orcid"])}</a>' if p.get("orcid") else ""
    def count(p):
        return f"{len(p['work'])} contribution{'s' * (len(p['work']) > 1)}"

    def row(p, w):
        """The parts it is about, then what was done. A long list stays folded."""
        links = [f'<a href="../../parts/{E(x)}/">{E(names.get(x, x))}</a>' for x in w.get("parts", [])]
        head = ", ".join(links[:3]) or (f'<a href="../../">The website: {E(w["about"])}</a>' if w.get("about") else '<a href="../../parts/">The whole catalog</a>')
        more = f'<details><summary>{len(links) - 3} more parts</summary>{", ".join(links[3:])}</details>' if len(links) > 3 else ""
        iri = f"<br>{BASE_IRI}/part/{E(w['parts'][0])}" if len(links) == 1 else ""
        return f'<li>{head}<br><span class="src">{told(p, w)}{iri}</span>{more}</li>'
    order, urls = contributors.alphabetical(people()), ["contributors/"]
    (out / "contributors").mkdir()
    li = "".join(f'<li><a href="{E(p["id"])}/">{E(p["name"])}</a><br><span class="src">{count(p)}</span></li>' for p in order)
    (out / "contributors" / "index.html").write_text(page("Contributors", "The people whose work is in Plasmidpedia.",
        f'<div class="w page"><h1>Contributors</h1><p>The people whose work is in {NAME}. <a href="../about/#credit">How your name gets here</a></p><p class="src">{E(contributors.TRUST)}</p>'
        + (f'<ul class="tlist">{li}</ul>' if li else '<p>Nobody is listed yet. Correct or add a part, leave your name in the form, and yours can be the first.</p>'
           f'<p class="acts">{suggest_button("Add a part", cls="btn", suggest="missing")}<a class="btn" href="../parts/">Find a part you know well</a></p>')
        + '</div>', "../"), encoding="utf-8")
    for p in order:
        d = out / "contributors" / p["id"]
        d.mkdir()
        rows = "".join(row(p, w) for w in sorted(p["work"], key=lambda w: w.get("date", ""), reverse=True))
        site = f'<a href="{E(p["url"])}" rel="me">Website</a>' if p.get("url") else ""
        who = " ".join(x for x in (orcid(p), site) if x)
        (d / "index.html").write_text(page(p["name"], f"What {p['name']} contributed to {NAME}.",
            f'<div class="w page"><h1>{E(p["name"])}</h1><p>{count(p)} in {NAME}, a free catalog of the parts found on plasmids.</p>'
            f'{f"<p>{who}</p>" if who else ""}<h2>Contributions</h2><p class="src">{E(contributors.TRUST)}</p><ul class="tlist">{rows}</ul>'
            f'<h2>For a CV</h2><p>Contributor to {NAME}, a free catalog of plasmid parts: {count(p)}. {BASE_IRI}/contributors/{E(p["id"])}/</p></div>', "../../"), encoding="utf-8")
        urls.append(f"contributors/{p['id']}/")
    return urls
