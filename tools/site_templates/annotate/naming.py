"""Which part gives a protein or an element its name when several are alike: the nearest one,
a published relative, a defined variant; and what a fusion is called."""
from __future__ import annotations

import re


from record import _names, _overlap, _size, _translate, bounds, is_piece_of_part, slug_of, top_parts


def known_form(f, rec, c: dict) -> dict | None:
    """The form of a protein that is known by its start (page_notes.json, "start:MGKEK...")."""
    starts = {k[6:]: v for k, v in (c.get("forms") or {}).items() if k.startswith("start:")}
    if not starts:
        return None
    lo, hi = bounds(f, len(rec.seq))
    around = "".join(str(rec.seq[i % len(rec.seq)]) for i in range(lo - 31, (hi if hi >= lo else hi + len(rec.seq)) + 30))
    read = rec.seq[:0] + around
    read = str(read.reverse_complement() if f.location.strand == -1 else read)
    return next((v for s, v in starts.items() for k in range(3) if s in _translate(rec, read[k:])), None)


def colour(q: str) -> str:
    """The aromatic residue of the chromophore of an Aequorea GFP: with Tyr it is no CFP,
    with Trp no GFP, however few residues differ."""
    m = re.search(r"T[LF].([YWHF])G[VILA][QM]C", q)       # Met in Citrine and the Venus made from it
    return m[1] if m else ""


def plain_children(rec, cards: dict, seqs: dict) -> None:
    """A sub-feature that is a catalog part to the last base needs no list of changes behind its name."""
    by_name = {c.get("name"): s for s, c in cards.items()}
    for f in rec.features:
        raw = str(f.qualifiers.get("label", [""])[0])
        m = re.fullmatch(r"(.+) \(((?:[acgt]\d+[acgt](?:, )?)+)\)", raw)
        slug = by_name.get(m[1]) if m and f.qualifiers.get("parent") else None
        if slug and str(f.extract(rec.seq)).upper() == (seqs.get(slug) or ("",))[0].partition("|")[0].upper():
            f.qualifiers["label"] = [m[1]]


def lead_with_the_protein(rec, cards: dict) -> None:
    """The map cuts long names: "NLS (nucleoplasmin)-dCas9-VP64" would read "NLS (nucleopl...".
    A long fusion is called by its proteins; its small tags are drawn on their own, and the
    note keeps the whole order."""
    small = {c.get("name") for c in cards.values() if c.get("feature_type") == "protein_domain" and 0 < (c.get("bp") or 0) <= 100}
    small |= {f"{k}xHis" for k in range(6, 20)}
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or len(raw) <= 20 or not any(raw.startswith(f"{x}-") for x in small if x):
            continue
        rest = raw
        while hit := next((x for x in sorted(filter(None, small), key=len, reverse=True) if rest.startswith(f"{x}-")), None) \
                or (m := re.match(r"(\[[1-5]?\d aa\]|…)-", rest)) and m[1]:
            rest = rest[len(hit) + 1:]
        if rest in small or rest.startswith("[") or len(raw) - len(rest) <= 10:      # short enough to leave the protein in sight
            continue
        labels = {str(g.qualifiers["label"][0]) for g in rec.features if g.qualifiers.get("label")}
        if rest in labels:                          # the protein alone has that name on this map
            rest += " fusion"
        if rest in labels:
            continue
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [rest]
        f.qualifiers["label"] = [rest]
        f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"In order: {raw}"]


def _front(rec, f, cards: dict) -> str:
    """What a fusion starts with when its name does not say: a piece of a known protein that fills most of the front."""
    if str(f.qualifiers["label"][0]).startswith(("[", "\u2026")) or f.location.strand not in (1, -1):
        return ""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    begin = lambda g: (bounds(g, n)[0] - s) % n if f.location.strand == 1 else (e - bounds(g, n)[1]) % n
    inner = [g for g in rec.features if g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and g.location.strand == f.location.strand
             and _overlap(f, g) == _size(g) and begin(g) % 3 == 0]
    whole = [begin(g) for g in inner if not is_piece_of_part(g, cards)]
    room = min(whole, default=0)
    for g in inner:
        if is_piece_of_part(g, cards) and begin(g) <= 30 and begin(g) + _size(g) <= room + 3 and _size(g) >= max(150, 0.6 * room):
            return f"{cards[slug_of(g)].get('name', slug_of(g))} fragment-"
    return ""


def full_names(rec, cards: dict) -> None:
    """The name of a fusion leaves out what stands in brackets right behind a part's name:
    ChR2(H134R) fused to YFP is not ChR2-YFP."""
    names = [(slug_of(g), g) for g in rec.features if slug_of(g)]
    spaces = sorted({c["name"] for c in cards.values() if " " in (c.get("name") or "")}, key=len, reverse=True)
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or "-" not in raw:
            continue
        new = raw                       # the engine writes the spaces of a name as underscores
        for spaced in spaces if "_" in raw else ():
            new = re.sub(rf"(?<![^-]){re.escape(spaced.replace(' ', '_'))}(?![^-_])", lambda m: spaced, new)
        for s, g in names:
            m = re.fullmatch(r"([^\s()]+)(\([^\s()]+\))", cards.get(s, {}).get("name", ""))
            if m and _overlap(f, g) >= 0.9 * _size(g):
                new = re.sub(rf"(?<![\w]){re.escape(m[1])}(?![\w(])", m[0], new)
        new = _front(rec, f, cards) + new
        if new != raw:
            for g in rec.features:
                if raw in map(str, g.qualifiers.get("parent", [])):
                    g.qualifiers["parent"] = [new]
            f.qualifiers["label"] = [new]


def _free_children(rec, raw: str) -> None:
    """Sub-features that are parts themselves stay on the map without their parent; the rest go with it."""
    kids = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
    rec.features = [g for g in rec.features if not any(g is k for k in kids) or slug_of(g)]
    for g in kids:
        g.qualifiers.pop("parent", None)


def lox_inside(rec, cards: dict, finds: list[dict]) -> None:
    """A lox site put into a promoter (the mouse U6 promoter of pSico) explains most of the changes there."""
    n = len(rec.seq)
    for x in finds:
        if x["kind"] != "difference" or cards.get(x["slug"], {}).get("feature_type") != "promoter":
            continue
        for g in top_parts(rec):
            s, e = bounds(g, n)
            if re.match("(TATA)?lox", slug_of(g)) and x["start"] < s and e < x["end"]:
                x["title"] = f"{_names(cards[x['slug']], x['slug'])} with a {cards[slug_of(g)].get('name', 'lox')} site inside"
                x["text"] = f"The site stands at {s:,}\u2013{e:,}, within the promoter, and explains most of what differs from the catalog's copy."
                break

