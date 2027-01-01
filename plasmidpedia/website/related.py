"""How parts are related, from the links each part declares: a variant, a longer form, a piece of another part."""
from __future__ import annotations

import functools

from plasmidpedia.model.part_format import links
from plasmidpedia.parts import read_parts
from plasmidpedia.website.layout import E

_KIND = {"parent": "The original form", "variant": "A variant of this part", "sibling": "Another variant of the same part",
         "longer": "A longer form", "shorter": "A shorter form", "whole": "Contains this part", "piece": "Is part of it",
         "relative": "A close natural relative"}


@functools.lru_cache(maxsize=1)
def relations() -> dict[str, dict[str, str]]:
    """slug -> {related slug: how}, both ways round, from what each record declares."""
    recs = {d["slug"]: d for d in read_parts()}
    rel: dict[str, dict[str, str]] = {s: {} for s in recs}

    def add(a, b, how):
        if a != b and a in rel and b in rel:
            rel[a].setdefault(b, how)
    for slug, part in sorted(recs.items()):
        for kind, there, here in (("variant_of", "parent", "variant"), ("sub_region_of", "longer", "shorter"), ("component", "piece", "whole"), ("related", "relative", "relative")):
            for o in links(part, kind):
                # a region inside something of another kind is a piece of it, not a shorter form
                other = kind == "sub_region_of" and o in recs and recs[o]["type"] != part["type"]
                add(slug, o, "whole" if other else there)
                add(o, slug, "piece" if other else here)
    for slug in rel:
        for parent in [o for o, how in rel[slug].items() if how == "parent"]:
            for o in [o for o, how in rel[parent].items() if how == "variant"]:
                add(slug, o, "sibling")
    return rel


def related_html(slug: str, names: dict[str, str]) -> str:
    order = list(_KIND)
    rows = sorted(((order.index(how), names[o].lower(), o) for o, how in relations().get(slug, {}).items() if o in names))
    li = [f'<li><a href="../{E(o)}/">{E(names[o])}</a><br><span class="src">{_KIND[order[k]]}</span></li>' for k, _, o in rows]
    if not li:
        return ""
    more = f'<details><summary>{len(li) - 8} more</summary><ul class="tlist">{"".join(li[8:])}</ul></details>' if len(li) > 9 else "".join(li[8:])
    return f'<h2>Variants and related parts</h2><ul class="tlist">{"".join(li[:8])}{"" if len(li) > 9 else more}</ul>{more if len(li) > 9 else ""}'
