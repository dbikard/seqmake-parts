"""Annotate, and prove, the changes that make a part a variant of another.

A part that declares ``variant_of`` carries one ``misc_feature`` per change. Its name says what is there,
then what the original has: ``V184 (A in blaTEM-1)`` in a protein, ``base T148 (C in ColE1)`` in DNA,
``extra GCC (not in X)`` and ``lacks TATA (present in X)`` for letters gained or lost. It never reads like a
mutation (``A184V``): on a plasmid, that is how a difference between the copy and the part is written, and a
reader could not tell the two apart (``reads_as_mutation``). The proof is in the sequences: undo the annotated
changes and the original comes back, base for base (``unexplained``). ``tools/check_library.py`` holds every
variant to it.

A name may use the numbering of the literature (V184 at residue 182 of TEM-116); the position of the
feature, and the letters of the name, are what is checked.

Not annotated: a form that is only longer or shorter, and a variant too different to align without doubt
(a gap of more than 12, under 75% identity, or under a quarter of the longer form shared).

    python tools/variant_features.py            # report
    python tools/variant_features.py --write    # add the missing features
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MAX_GAP, MIN_IDENTITY, MIN_SHARED = 12, 0.75, 0.25
_AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", "Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr".split()))
_SUB = re.compile(r"(?:.* )?(?:([A-Z*])\d+|base ([ACGT])\d+|bases ([ACGT]+) \d+-\d+) \(([A-Z*]+) in .+\)$")
_GAIN, _LOSS = re.compile(r"extra ([A-Z]+) \(not in .+\)$"), re.compile(r"lacks ([A-Z]+) \(present in .+\)$")
_MUTATION = re.compile(r"(?<![\w-])(?:[A-Z]-?\d+[A-Z*]|[acgtu]-?\d+[acgtu]|[A-Z][a-z]{2}\d+[A-Z][a-z]{2})(?![\w'-])|^(?:ins|del)[A-Z]+$")


def change(label: str) -> tuple[str, str] | None:
    """What a name says the original has and what is here, ``V184 (A in blaTEM-1)`` -> ("A", "V"); None for a
    name that is no change."""
    if m := _GAIN.match(label):
        return "", m[1]
    if m := _LOSS.match(label):
        return m[1], ""
    m = _SUB.match(label)
    return (m[4], m[1] or m[2] or m[3]) if m else None


def is_change(label: str) -> bool:
    return change(label) is not None


def reads_as_mutation(label: str) -> str | None:
    """The piece of a sub-feature's name a reader would take for a mutation of their own plasmid."""
    m = _MUTATION.search(label)
    return m[0] if m else None


def _align(original: str, variant: str):
    from Bio.Align import PairwiseAligner
    a = PairwiseAligner()
    a.mode, a.match_score, a.mismatch_score = "global", 2, -3
    a.open_gap_score, a.extend_gap_score, a.end_gap_score = -8, -0.5, 0
    return [tuple(int(x) for x in (*p, *q)) for p, q in zip(*a.align(original, variant)[0].aligned)]


def changes(original: str, variant: str) -> tuple[list[tuple[int, int, str, str]], tuple[int, int, int, int]] | None:
    """The changes from ``original`` to ``variant`` and the span they share, or None when the two do not
    align beyond doubt. A change is (start, end, old, new) in the variant, 0-based; a deletion has no
    letters of its own (start == end). The span is (start, end) in the original, then in the variant."""
    blocks = _align(original, variant)
    # a few letters aligned beyond a gap, at an end where the forms differ in length, are a different end
    while len(blocks) > 1 and blocks[0][1] - blocks[0][0] < 8 and blocks[0][0] + blocks[0][2]:
        del blocks[0]
    while len(blocks) > 1 and blocks[-1][1] - blocks[-1][0] < 8 and \
            (blocks[-1][1] < len(original) or blocks[-1][3] < len(variant)):
        del blocks[-1]
    out: list[tuple[int, int, str, str]] = []
    same = 0
    for i, (a0, a1, b0, b1) in enumerate(blocks):
        if i:
            old, new = original[blocks[i - 1][1]:a0], variant[blocks[i - 1][3]:b0]
            if max(len(old), len(new)) > MAX_GAP:
                return None
            out.append((b0 - len(new), b0, old, new))
        for k in range(a1 - a0):
            if original[a0 + k] == variant[b0 + k]:
                same += 1
            else:
                out.append((b0 + k, b0 + k + 1, original[a0 + k], variant[b0 + k]))
    a0, a1, b0, b1 = blocks[0][0], blocks[-1][1], blocks[0][2], blocks[-1][3]
    if same < MIN_IDENTITY * (b1 - b0) or b1 - b0 < MIN_SHARED * max(len(original), len(variant)):
        return None
    # where one form is longer, a mismatch at its very edge belongs to the different end, not to the element
    if a0 or b0:
        while out and out[0][0] == b0 and len(out[0][2]) == len(out[0][3]):
            a0, b0 = a0 + 1, b0 + 1
            del out[0]
    if a1 < len(original) or b1 < len(variant):
        while out and out[-1][1] == b1 and len(out[-1][2]) == len(out[-1][3]):
            a1, b1 = a1 - 1, b1 - 1
            del out[-1]
    return sorted(out), (a0, a1, b0, b1)


def undo(variant: str, features: list[dict]) -> str | None:
    """``variant`` with every annotated change undone; None when a name contradicts the sequence."""
    edits = []
    for f in features:
        found = change((f["qualifiers"].get("label") or [""])[0])
        if not found:
            continue
        (old, new), s, e = found, f["start"], f["end"]
        if not new:                                   # drawn on the two letters it lies between
            edits.append((s + 1, s + 1, old))
            continue
        if variant[s:e] != new or old and len(old) != len(new):
            return None
        edits.append((s, e, old))
    for s, e, old in sorted(edits, reverse=True):
        variant = variant[:s] + old + variant[e:]
    return variant


def unexplained(original: str, variant: str, features: list[dict]) -> str | None:
    """What is wrong with the annotated changes of a variant; None when they give the original back."""
    found = changes(original, variant)
    if found is None:
        return None
    back = undo(variant, features)
    if back is None:
        return "a change's label does not match the sequence under it"
    (_, (a0, a1, b0, b1)) = found
    tail = len(variant) - b1
    return None if back[b0:len(back) - tail] == original[a0:a1] else \
        "undoing the annotated changes does not give the original back"


def load(root: Path = ROOT) -> dict[str, dict]:
    parts = {}
    for f in sorted((root / "parts").glob("*/*.json")):
        parts[f.stem] = {**json.loads(f.read_text(encoding="utf-8")), "_file": f}
    return parts


def originals(part: dict, parts: dict[str, dict]) -> list[dict]:
    """The parts it descends from through ``variant_of``, the furthest first."""
    names = {}
    for p in parts.values():
        q = p["features"][0]["qualifiers"]
        for n in (p["slug"], *q.get("label", [])):
            names.setdefault(n.lower(), p)
    out, todo = [], [part]
    while todo:
        for n in todo.pop(0)["features"][0]["qualifiers"].get("variant_of", []):
            p = names.get(n.lower())
            if p and p is not part and p not in out and p["molecule_type"] == part["molecule_type"]:
                out.append(p)
                todo.append(p)
    return out[::-1]


def problem(part: dict, parts: dict[str, dict]) -> str | None:
    """None when the part's annotated changes lead back to a part it is a variant of."""
    wrong = [unexplained(o["sequence"].upper(), part["sequence"].upper(), part["features"])
             for o in originals(part, parts)]
    return wrong[-1] if wrong and all(wrong) else None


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


if __name__ == "__main__":
    main()
