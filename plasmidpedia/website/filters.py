"""The filters of the parts list: for each type of part, the facts one chooses it by.

A filter reads only facts that are stored in a fixed form: a statement whose value has one
(``key_facts``), a resistance marker, the incompatibility group in ``data/replicons.json``, or
the link to the part it works with. It never reads sentences. A part without the fact is
counted as "not stated".

    plasmidpedia facts                    # how many parts of each type state each fact
    plasmidpedia facts --missing          # the names of the facts
    plasmidpedia facts --missing color    # the parts that do not state one
    plasmidpedia facts --fewest           # the parts with the fewest statements of any kind
"""
from __future__ import annotations

import argparse
import functools
import json

from plasmidpedia.model import key_facts
from plasmidpedia.model.part_format import as_list, current
from plasmidpedia.model.part_types import PART_TYPES
from plasmidpedia.paths import BUILT, DATA

COPIES = (("1 to 10", 0, 10), ("10 to 50", 10, 50), ("50 to 200", 50, 200), ("Over 200", 200, float("inf")))
COLORS = (("blue", 0, 490), ("green", 490, 520), ("yellow", 520, 550), ("orange", 550, 580), ("red", 580, 640), ("far red", 640, 680), ("near infrared", 680, 2000))


def _values(part: dict, kind: str) -> list[dict]:
    """The values of the part's statements of one type."""
    return [s.get("value", {}) for s in current(part) if s["type"] == kind]


def copy_number(part: dict, _) -> list[str]:
    """Every range one of its measurements falls in: a copy number depends on the plasmid and the host."""
    seen = [key_facts.copies(v.get("copies", "")) for v in _values(part, "copy_number")]
    return [name for name, low, high in COPIES for c in seen if c and c[0] < high and c[1] >= low]


def color(part: dict, _) -> list[str]:
    return [name for name, low, high in COLORS for v in _values(part, "fluorescence") if low <= v.get("emission_nm", -1) < high]


def inducer(part: dict, _) -> list[str]:
    return [x for v in _values(part, "inducer") for x in as_list(v.get("inducer"))]


def regulation(part: dict, _) -> list[str]:
    """Always on, or switched by something: only as a source says it."""
    return [name for name, kind in (("Constitutive", "constitutive"), ("Inducible", "inducer")) if _values(part, kind)]


def temperature(part: dict, _) -> list[str]:
    return ["Temperature sensitive"] if _values(part, "temperature_sensitivity") else []


def sensitive_form(part: dict, by_slug: dict) -> list[str]:
    """The temperature-sensitive replication proteins of the origin's replicon: the protein makes a plasmid so, not the origin."""
    return [by_slug[s]["name"] for r in _replicons() if part["slug"] in r["parts"] for s in r["parts"]
            if s in by_slug and _values(by_slug[s], "temperature_sensitivity")]


def subtype(part: dict, _) -> list[str]:
    return [s["label"] for s in PART_TYPES[part["type"]].get("subtypes", ()) if s["id"] in part.get("subtypes", ())]


def drug(part: dict, _) -> list[str]:
    return [x for m in as_list(part.get("marker")) for x in key_facts.selected_with(m)]


@functools.lru_cache(maxsize=1)
def _replicons() -> list[dict]:
    return list(json.loads((DATA / "replicons.json").read_text(encoding="utf-8"))["replicons"].values())


def _groups() -> dict[str, str]:
    return {slug: r["group"] for r in _replicons() if r.get("group") for slug in r["parts"]}


def group(part: dict, _) -> list[str]:
    return [_groups()[part["slug"]]] if part["slug"] in _groups() else []


def partner(*types: str):
    """The parts of these types it works with or is regulated by (resolved in catalog.json, both ways)."""
    def read(part: dict, by_slug: dict) -> list[str]:
        return [r["name"] for k in ("works_with", "regulated_by", "regulates") for r in part.get(k) or []
                if isinstance(r, dict) and by_slug.get(r["slug"], {}).get("type") in types]
    return read


# part type -> (id in the address, the words shown, how it is read)
FILTERS = {
    "origin": (("copies", "Copies per cell", copy_number), ("group", "Incompatibility group", group),
               ("rep", "Replication protein", partner("replication")), ("ts", "Temperature-sensitive form", sensitive_form)),
    "replication": (("temperature", "Temperature", temperature),),
    "resistance": (("drug", "Selected with", drug),),
    "promoter": (("regulation", "Regulation", regulation), ("inducer", "Induced by", inducer), ("regulator", "Controlled by", partner("regulator", "switch"))),
    "operator": (("regulator", "Bound by", partner("regulator", "switch")),),
    "fluorescent": (("color", "Color", color),),
    "tag": (("for", "Used for", subtype),),
    "linker_cleavage": (("kind", "Kind", subtype),),
    "recombination_site": (("kind", "Kind", subtype), ("enzyme", "Recombinase", partner("recombinase")),),
    "recombinase": (("site", "Its sites", partner("recombination_site")),),
    "rna": (("protein", "Works with", partner("editing", "regulator")),),
}


def facts(parts: list[dict]) -> dict[str, dict[str, list[str]]]:
    """Slug -> filter id -> the values the part states. A part without any is left out."""
    by_slug, out = {p["slug"]: p for p in parts}, {}
    for p in parts:
        got = {fid: list(dict.fromkeys(v)) for fid, _, read in FILTERS.get(p["type"], ()) if (v := read(p, by_slug))}
        if got:
            out[p["slug"]] = got
    return out


def order(fid: str, values) -> list[str]:
    """Ranges and colors in their own order, everything else by name."""
    own = [n for n, *_ in (*COPIES, *COLORS)]
    values = {v.casefold(): v for v in sorted(values, reverse=True)}.values()     # AraC the protein, araC the gene: one value
    return sorted(values, key=lambda v: (own.index(v) if fid in ("copies", "color") else 0, v.casefold()))


def for_page(parts: list[dict]) -> dict:
    """What the parts list needs: per type its filters with their values, and per part what it states."""
    have = facts(parts)
    shown = {}
    for t, filters in FILTERS.items():
        mine = [p["slug"] for p in parts if p["type"] == t]
        rows = [{"id": fid, "label": label, "values": order(fid, {v for s in mine for v in have.get(s, {}).get(fid, ())})} for fid, label, _ in filters]
        shown[t] = [r for r in rows if r["values"]]
    return {"types": shown, "parts": have}


def main() -> int:
    parts = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--missing", nargs="?", const="", metavar="FACT", help="list the parts that do not state this fact")
    ap.add_argument("--fewest", action="store_true", help="list the parts with the fewest statements of any kind")
    args = ap.parse_args()
    if args.fewest:
        said = sorted((len(p.get("statements", [])), p["slug"]) for p in parts)
        print("\n".join(f"{n:3}  {slug}" for n, slug in said[:60]))
        return 0
    wanted, have = args.missing, facts(parts)
    known = {fid: label for filters in FILTERS.values() for fid, label, _ in filters}
    if wanted is not None and wanted not in known:
        print("facts: " + ", ".join(f"{fid} ({label})" for fid, label in known.items()))
        return bool(wanted)
    if wanted:
        print("\n".join(p["slug"] for p in parts if wanted in {f[0] for f in FILTERS.get(p["type"], ())} and wanted not in have.get(p["slug"], {})))
        return 0
    for t, filters in FILTERS.items():
        mine = [p["slug"] for p in parts if p["type"] == t]
        for fid, label, _ in filters:
            vals = {v for s in mine for v in have.get(s, {}).get(fid, ())}
            print(f"{t:20}{label:24}{sum(fid in have.get(s, {}) for s in mine):4} of {len(mine):4}  {len(vals):3} values  {', '.join(order(fid, vals)[:7])}")
    return 0
