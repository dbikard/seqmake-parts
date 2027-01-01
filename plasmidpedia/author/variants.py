"""Write the features that show how a variant differs from its original (see ``plasmidpedia/model/variants.py``).

    plasmidpedia variants            # report
    plasmidpedia variants --write    # add the missing features
"""
from __future__ import annotations

import argparse
import json
import re

from plasmidpedia.model.variants import changes, is_change, load, originals, problem

_AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", "Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr".split()))


def features_for(part: dict, original: dict) -> list[dict]:
    """One feature per change from ``original``, changes on neighbouring bases of DNA together."""
    found = changes(original["sequence"].upper(), part["sequence"].upper())
    if not found:
        return []
    protein = part["molecule_type"] == "protein"
    name = original["features"][0]["qualifiers"]["label"][0]
    short = re.sub(r" \([^()]*\)$", "", name) if len(name) > 20 else name
    say = (lambda s: "-".join(_AA.get(x, x) for x in s)) if protein else str
    groups: list[list] = []
    for c in found[0]:
        sub = len(c[2]) == len(c[3])
        if groups and sub and not protein and len(groups[-1][-1][2]) == len(groups[-1][-1][3]) and groups[-1][-1][1] == c[0]:
            groups[-1].append(c)
        else:
            groups.append([c])
    out = []
    for g in groups:
        s, e, old, new = g[0][0], g[-1][1], "".join(c[2] for c in g), "".join(c[3] for c in g)
        if len(old) == len(new):
            at = f"{new}{e}" if len(g) == 1 else f"{new} {s + 1}-{e}"
            label = ("" if protein else "base " if len(g) == 1 else "bases ") + f"{at} ({old} in {short})"
            note = f"{say(new)} here, {say(old)} in {name}."
        elif not old:
            label, note = f"extra {new} (not in {short})", f"{say(new)} is not in {name}."
        elif not new:
            label, note, s, e = f"lacks {old} (present in {short})", f"{say(old)}, between these two in {name}, is missing here.", s - 1, s + 1
        else:
            continue
        out.append({"type": "misc_feature", "start": s, "end": e, "strand": 1, "qualifiers": {
            "label": [label], "parent": [part["features"][0]["qualifiers"]["label"][0]], "note": [note]}})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    parts = load()
    for p in parts.values():
        olds = originals(p, parts)
        if not olds:
            continue
        if not problem(p, parts):
            if all(changes(o["sequence"].upper(), p["sequence"].upper()) is None for o in olds):
                print(f"{p['slug']}: too different from {olds[-1]['slug']} to annotate")
            continue
        new = features_for(p, olds[-1])
        print(f"{p['slug']} <- {olds[-1]['slug']}: {'; '.join(f['qualifiers']['label'][0] for f in new)}")
        if a.write:
            data = {k: v for k, v in p.items() if k != "_file"}
            keep = [f for f in data["features"][1:] if not is_change((f["qualifiers"].get("label") or [""])[0])]
            data["features"] = [data["features"][0], *keep, *new]
            p["_file"].write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
