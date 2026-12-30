"""The page that sets the origins side by side: which are compatible (``replicons.json``).

The origins used in E. coli make one table, each against each. The others are listed by the
host the pair is known in. A pair nobody has reported is left empty: it is unknown.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HOST = "e_coli"
E = lambda x: html.escape(str(x), quote=True)  # noqa: E731
SAID = {(True, True): "compatible, shown by experiment", (True, False): "compatible, according to the cited source",
        (False, True): "incompatible, shown by experiment", (False, False): "incompatible, according to the cited source"}
MARK = {True: '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="m3 8.5 3.3 3.3L13 5"/></svg>',
        False: '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="m4 4 8 8M12 4l-8 8"/></svg>'}


def load() -> dict:
    return json.loads((ROOT / "replicons.json").read_text(encoding="utf-8"))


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


def copies(replicon: dict, parts: dict, measured) -> str:
    """The lowest and the highest copy number measured with its origins. An origin measured outside the
    range of the ones before it stands apart, with its name: pUC beside ColE1."""
    out = []
    for s in replicon["parts"]:
        if s not in parts or parts[s]["part_type"] != "origin" or not (m := measured(parts[s])):
            continue
        seen = [float(n) for x in m for n in re.findall(r"\d+(?:\.\d+)?", re.sub(r"± *[\d.]+", "", x["copies"].replace(",", "")))]
        low, high = min(seen), max(seen)
        if any(lo <= low and high <= hi for _, lo, hi, _ in out):
            continue
        text = f"{low:g}" if low == high else f"{low:g} to {high:g}"
        out.append((parts[s].get("display_name") or parts[s]["name"], low, high, text))
    named = lambda name: f' <span class="src">{E(name)}</span>' if len(out) > 1 else ""  # noqa: E731
    return "".join(f"<li>{E(text)}{named(name)}</li>" for name, _, _, text in out)


def body(data: dict, parts: dict, hosts: dict, measured) -> str:
    R = data["replicons"]

    def link(r: str) -> str:
        first = next((s for s in R[r]["parts"] if s in parts), None)
        return f'<a href="../parts/{E(first)}/#compatibility">{E(R[r]["name"])}</a>' if first else E(R[r]["name"])

    def cell(a: str, b: str) -> str:
        p = best(between(data, a, b))
        if not p:
            return f'<td><span class="vh">{E(R[a]["name"])} and {E(R[b]["name"])}: not known</span></td>'
        where = "" if p["host"] in (HOST, "bacteria") else f' in {hosts.get(p["host"], {}).get("label", p["host"])}'
        both = f'two plasmids with {R[a]["name"]}' if a == b else f'{R[a]["name"]} and {R[b]["name"]}'
        text = f'{both[0].upper() + both[1:] if a == b else both}: {SAID[p["compatible"], p["tested"]]}{where}'
        kind = ("yes" if p["compatible"] else "no") + ("" if p["tested"] else " said")
        first = next(s for s in R[a]["parts"] if s in parts)
        return f'<td><a class="{kind}" href="../parts/{E(first)}/#compatibility" title="{E(text)}">{MARK[p["compatible"]]}<span class="vh">{E(text)}</span></a></td>'
    first, rest = split(data)
    short = lambda r: R[r]["name"].split(" / ")[0]  # noqa: E731
    head = "".join(f'<th scope="col">{E(short(r))}</th>' for r in first)
    rows = "".join(f'<tr><th scope="row">{link(a)}</th><td class="t"><ul>{copies(R[a], parts, measured) or "<li>not known</li>"}</ul></td><td class="t">{E(R[a].get("group") or "")}</td>'
                   + "".join(cell(a, b) for b in first) + "</tr>" for a in first)
    by_host: dict[str, list[dict]] = {}
    for p in rest:
        by_host.setdefault(p["host"], []).append(p)

    def line(p: dict) -> str:
        who = f'Two plasmids with {link(p["a"])}' if p["a"] == p["b"] else f'{link(p["a"])} and {link(p["b"])}'
        kind = ("yes" if p["compatible"] else "no") + ("" if p["tested"] else " said")
        note = f' <span class="src">{E(p["note"])}</span>' if p.get("note") else ""
        return f'<li><span class="{kind}">{MARK[p["compatible"]]}</span><span>{who}: {E(SAID[p["compatible"], p["tested"]])}.{note}</span></li>'
    label = lambda h: "Other bacteria" if h == "bacteria" else hosts.get(h, {}).get("label", h)  # noqa: E731
    others = "".join(f'<section><h3>{E(label(h))}</h3><ul>{"".join(map(line, by_host[h]))}</ul></section>'
                     for h in sorted(by_host, key=lambda h: (h == "bacteria", label(h))))
    return f"""<div class="w page"><h1>Compatibility of plasmid origins</h1>
<p>Two plasmids with compatible origins of replication can be maintained in the same cell. With incompatible origins, one of the two tends to be lost as the cells divide. Each plasmid also needs its own resistance gene.</p>
<ul class="okey"><li><span class="yes">{MARK[True]}</span>Compatible</li><li><span class="no">{MARK[False]}</span>Incompatible</li>
<li><span class="yes said">{MARK[True]}</span><span class="no said">{MARK[False]}</span>Outlined: the cited source says so, but does not show an experiment</li><li>Empty: not known</li></ul>
<div class="oscroll" tabindex="0" role="region" aria-label="Origins used in E. coli"><table class="otable"><caption>Origins used in E. coli</caption>
<thead><tr><th scope="col">Origin</th><th scope="col" class="t">Copies measured</th><th scope="col" class="t">Incompatibility group</th>{head}</tr></thead><tbody>{rows}</tbody></table></div>
<p class="src">Copies are per cell or per chromosome, the lowest to the highest measured on different plasmids: the page of each origin names them. Follow a mark to its sources.</p>
<h2>Other origins, by host</h2><div class="ohosts">{others}</div>
<p><a href="../parts/?t=origin">All origins of replication</a></p></div>"""
