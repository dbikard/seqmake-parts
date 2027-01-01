"""The page that sets the origins side by side: which are compatible (``data/replicons.json``).

The origins used in E. coli make one table, each against each. The others are listed by the
host the pair is known in. A pair nobody has reported is left empty: it is unknown.
"""
from __future__ import annotations

import html
import json
import re

from plasmidpedia.paths import DATA

from plasmidpedia.build import cited_papers
from plasmidpedia.model import replicons

HOST = "e_coli"
E = lambda x: html.escape(str(x), quote=True)  # noqa: E731
SAID = {(True, True): "compatible, shown by experiment", (True, False): "compatible, according to the cited source",
        (False, True): "incompatible, shown by experiment", (False, False): "incompatible, according to the cited source"}
MARK = {True: '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="m3 8.5 3.3 3.3L13 5"/></svg>',
        False: '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="m4 4 8 8M12 4l-8 8"/></svg>'}


def load() -> dict:
    return json.loads((DATA / "replicons.json").read_text(encoding="utf-8"))


def best(pairs: list[dict]) -> dict | None:
    """Of the reports on one pair, the one to show: tested before stated, E. coli before another host."""
    return min(pairs, key=lambda p: (not p["tested"], p["host"] != HOST), default=None)


def between(data: dict, a: str, b: str) -> list[dict]:
    return [p for p in data["pairs"] if {p["a"], p["b"]} == {a, b}]


def split(data: dict) -> tuple[list[str], list[dict]]:
    """The replicons with a pair known in E. coli, and the pairs that table does not hold."""
    own = {x for p in data["pairs"] if p["host"] == HOST for x in (p["a"], p["b"])}
    first = [r for r in data["replicons"] if r in own]
    return first, [p for p in data["pairs"] if not {p["a"], p["b"]} <= own]


def short(authors: list[str], year) -> str:
    """Lin-Chao et al. 1992. PubMed writes a name as "Lin-Chao S"."""
    names = [a.rpartition(" ")[0] or a for a in authors]
    return f"{names[0] if len(names) == 1 else ' and '.join(names) if len(names) == 2 else names[0] + ' et al.'} {year}"


def reference(s: dict, papers: dict) -> str:
    """The name of a source, linked: the authors and the year of a paper."""
    where, p = replicons.source(s), papers.get(s.get("pmid"))
    name = short(p["authors"], p["year"]) if p else where["name"][0].upper() + where["name"][1:]
    return f'<a href="{E(where["url"])}" target="_blank" rel="noopener">{E(name)}</a>'


def sources(rows: list[dict], papers: dict, says: bool = False) -> str:
    """Each source in full, with the passage the statement rests on."""
    out = []
    for s in rows:
        p = papers.get(s.get("pmid"))
        about = f'{E(p["title"])}. <i>{E(p["journal"])}</i>' if p else ""
        kind = f'<span class="src">{"Shows an experiment" if s.get("tested") else "Says so, without an experiment"}</span>' if says else ""
        out.append(f'<li>{reference(s, papers)}. {about}{kind}<q>{E(s["quote"])}</q></li>')
    return f'<ul>{"".join(out)}</ul>'


def box(key: str, title: str, inner: str) -> str:
    """What opens at a press on a mark or a number (the browser's own popover, no script)."""
    return (f'<div popover id="{E(key)}" class="obox" role="dialog" aria-label="{E(title)}"><button type="button" class="x" popovertarget="{E(key)}" popovertargetaction="hide" aria-label="Close">×</button>'
            f'<h3>{E(title)}</h3>{inner}</div>')


def copies(replicon: dict, parts: dict, measured) -> list[tuple[str, str]]:
    """The lowest and the highest copy number measured with its origins, each with the name of the origin
    where there are several. An origin measured outside the range of the ones before it stands apart: pUC beside ColE1."""
    out = []
    for s in replicon["parts"]:
        if s not in parts or parts[s]["part_type"] != "origin" or not (m := measured(parts[s])):
            continue
        seen = [float(n) for x in m for n in re.findall(r"\d+(?:\.\d+)?", re.sub(r"± *[\d.]+", "", x["copies"].replace(",", "")))]
        low, high = min(seen), max(seen)
        if any(lo <= low and high <= hi for _, lo, hi, _ in out):
            continue
        out.append((parts[s].get("display_name") or parts[s]["name"], low, high, f"{low:g}" if low == high else f"{low:g} to {high:g}"))
    return [(text, name if len(out) > 1 else "") for name, _, _, text in out]


def measurements(replicon: dict, parts: dict, measured, papers: dict) -> str:
    """Every copy number measured with the origins of a replicon: the plasmid, the host and the paper."""
    out = []
    for s in replicon["parts"]:
        if s not in parts or parts[s]["part_type"] != "origin":
            continue
        for x in measured(parts[s]):
            p = papers.get(x["source"].removeprefix("PMID "))
            name = short(p["authors"], p["year"]) if p else x["source"]
            where = ", ".join(y for y in (x["plasmid"] + (f' in {x["host"]}' if x["host"] else ""), x["condition"]) if y)
            row = (f'<li><b>{E(x["copies"])}</b> {E(x["unit"])}, {E(where)}: <a href="{E(x["url"])}" target="_blank" rel="noopener">{E(name)}</a></li>')
            if row not in out:
                out.append(row)
    return f'<ul>{"".join(out)}</ul>'


def body(data: dict, parts: dict, hosts: dict, measured) -> str:
    R, papers = data["replicons"], cited_papers.load()

    def link(r: str) -> str:
        first = next((s for s in R[r]["parts"] if s in parts), None)
        return f'<a href="../parts/{E(first)}/#compatibility">{E(R[r]["name"])}</a>' if first else E(R[r]["name"])

    boxes: dict[str, str] = {}

    def says(p: dict) -> str:
        where = "" if p["host"] in (HOST, "bacteria") else f' in {hosts.get(p["host"], {}).get("label", p["host"])}'
        return SAID[p["compatible"], p["tested"]] + where

    def pair(a: str, b: str) -> str:
        return f'two plasmids with {R[a]["name"]}' if a == b else f'{R[a]["name"]} and {R[b]["name"]}'

    def opens(a: str, b: str) -> str:
        """The box with every report on a pair; one box serves both cells of the pair."""
        a, b = sorted((a, b), key=list(R).index)
        key, both = f"{a}--{b}", pair(a, b)
        if key not in boxes:
            told = "".join(f'<p>{E(says(p)[0].upper() + says(p)[1:])}.{" " + E(p["note"]) if p.get("note") else ""}</p>{sources(p["sources"], papers, True)}'
                           for p in sorted(between(data, a, b), key=lambda p: (not p["tested"], p["host"] != HOST)))
            boxes[key] = box(key, both[0].upper() + both[1:] if a == b else both, told)
        return key

    def mark(p: dict, text: str, key: str) -> str:
        kind = ("yes" if p["compatible"] else "no") + ("" if p["tested"] else " said")
        return f'<button type="button" class="{kind}" popovertarget="{E(key)}" title="{E(text)}">{MARK[p["compatible"]]}<span class="vh">{E(text)}</span></button>'

    def cell(a: str, b: str) -> str:
        p = best(between(data, a, b))
        if not p:
            return f'<td><span class="vh">{E(R[a]["name"])} and {E(R[b]["name"])}: not known</span></td>'
        both = pair(a, b)
        return f'<td>{mark(p, f"{both[0].upper() + both[1:] if a == b else both}: {says(p)}", opens(a, b))}</td>'

    def number(r: str) -> str:
        seen = copies(R[r], parts, measured)
        if not seen:
            return "not known"
        key = f"{r}--copies"
        boxes[key] = box(key, f'Copy numbers of {R[r]["name"]}', measurements(R[r], parts, measured, papers))
        return "<ul>" + "".join(f'<li><button type="button" class="ref" popovertarget="{E(key)}">{E(text)}</button>{f""" <span class="src">{E(name)}</span>""" if name else ""}</li>'
                                for text, name in seen) + "</ul>"

    def group(r: str) -> str:
        if not R[r].get("group"):
            return ""
        key = f"{r}--group"
        boxes[key] = box(key, f'{R[r]["name"]}: incompatibility group {R[r]["group"]}', (f'<p>{E(R[r]["note"])}</p>' if R[r].get("note") else "") + sources([R[r]["group_source"]], papers))
        return f'<button type="button" class="ref" popovertarget="{E(key)}">{E(R[r]["group"])}</button>'
    first, rest = split(data)
    head = "".join(f'<th scope="col">{E(R[r]["name"].split(" / ")[0])}</th>' for r in first)
    rows = "".join(f'<tr><th scope="row">{link(a)}</th><td class="t">{number(a)}</td><td class="t">{group(a)}</td>'
                   + "".join(cell(a, b) for b in first) + "</tr>" for a in first)
    by_host: dict[str, list[dict]] = {}
    for p in rest:
        by_host.setdefault(p["host"], []).append(p)

    def line(p: dict) -> str:
        who = f'Two plasmids with {link(p["a"])}' if p["a"] == p["b"] else f'{link(p["a"])} and {link(p["b"])}'
        note = f' <span class="src">{E(p["note"])}</span>' if p.get("note") else ""
        cited_papers = ", ".join(dict.fromkeys(reference(x, papers) for x in p["sources"]))
        return f'<li>{mark(p, "Show the sources", opens(p["a"], p["b"]))}<span>{who}: {E(SAID[p["compatible"], p["tested"]])} ({cited_papers}).{note}</span></li>'
    label = lambda h: "Other bacteria" if h == "bacteria" else hosts.get(h, {}).get("label", h)  # noqa: E731
    others = "".join(f'<section><h3>{E(label(h))}</h3><ul>{"".join(map(line, by_host[h]))}</ul></section>'
                     for h in sorted(by_host, key=lambda h: (h == "bacteria", label(h))))
    return f"""<div class="w page"><h1>Compatibility of plasmid origins</h1>
<p>Two plasmids with compatible origins of replication can be maintained in the same cell. With incompatible origins, one of the two tends to be lost as the cells divide. Each plasmid also needs its own resistance gene.</p>
<ul class="okey"><li><span class="yes">{MARK[True]}</span>Compatible</li><li><span class="no">{MARK[False]}</span>Incompatible</li>
<li><span class="yes said">{MARK[True]}</span><span class="no said">{MARK[False]}</span>Outlined: the cited source says so, but does not show an experiment</li><li>Empty: not known</li></ul>
<p>Press a mark, a number or a group to see its references.</p>
<div class="oscroll" tabindex="0" role="region" aria-label="Origins used in E. coli"><table class="otable"><caption>Origins used in E. coli</caption>
<thead><tr><th scope="col">Origin</th><th scope="col" class="t">Copies measured</th><th scope="col" class="t">Incompatibility group</th>{head}</tr></thead><tbody>{rows}</tbody></table></div>
<p class="src">Copies are per cell or per chromosome, the lowest to the highest measured on different plasmids: press a number to see each measurement.</p>
<h2>Other origins, by host</h2><div class="ohosts">{others}</div>
<p><a href="../parts/?t=origin">All origins of replication</a></p>{"".join(boxes.values())}</div>"""
