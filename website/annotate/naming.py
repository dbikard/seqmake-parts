"""Which part gives a protein or an element its name when several are alike: the nearest one,
a published relative, a defined variant; and what a fusion is called."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import MAX_INLINE_CHANGES, WORN, canonical_library_name, change_tokens, piece_range

from record import (
    _drop_changes, _is_whole, _join, _label, _names, _overlap, _rename_in_fusion, _size, _translate, bounds, is_piece_of_part, own_label, paper_numbers, rename, set_label, slug_of,
    count_changes, open_intron, top_parts)


def known_form(f, rec, c: dict) -> dict | None:
    """The form of a protein that is known by its start (data/page_notes.json, "start:MGKEK...")."""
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
    """A sub-feature that is a catalog part to the last base is not called the form of another part."""
    by_name = {c.get("name"): s for s, c in cards.items()}
    for f in rec.features:
        raw = str(f.qualifiers.get("label", [""])[0])
        m = re.fullmatch(r"(.+) \(.+ form\)", raw)
        slug = by_name.get(m[1]) if m and f.qualifiers.get("parent") else None
        if slug and str(f.extract(rec.seq)).upper() == (seqs.get(slug) or ("",))[0].partition("|")[0].upper():
            f.qualifiers["label"] = [m[1]]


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
            set_label(rec, f, new)


def link_to_named_part(rec, cards: dict, seqs: dict) -> None:
    """A piece that the engine names after the part it is, but links to a longer one that holds it."""
    named = {c.get("name"): s for s, c in cards.items()}
    for f in top_parts(rec):
        base, span, slug = re.sub(r" \(\d+-\d+\).*$", "", _label(f)), piece_range(_label(f)), slug_of(f)
        to = named.get(base)
        if span and to and to != slug and str(f.extract(rec.seq)).upper() == (seqs.get(to) or ("",))[0].partition("|")[0].upper()[span[0] - 1:span[1]]:
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + to if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]


def short_fusion_names(rec) -> None:
    """"...(4 dropped)..." in the name of a long fusion reads as if something were lost."""
    for f in rec.features:
        for k in ("label", "parent"):
            if f.qualifiers.get(k):
                f.qualifiers[k] = [re.sub(r"-?\.{3}\(\d+ dropped\)\.{3}-?", "-…-", re.sub(r"( \([^()]+\))\1$", r"\1", str(x))) for x in f.qualifiers[k]]


def counted_changes(rec, seqs: dict) -> None:
    """A gene that was recognised whole although much of it differs says how many changes it has. A stretch
    left out or put in is one change. Under 95% it is a relative of the part, as the engine names one."""
    vague = re.compile(r" \[(another form|a relative)\]")
    for f in [f for f in rec.features if vague.search(str((f.qualifiers.get("label") or [""])[0]))]:
        raw = re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]))
        dna, there = str(f.extract(rec.seq)).upper(), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        if span := piece_range(vague.sub("", raw)):            # only the residues the piece holds
            skip = (1 - span[0]) % 3
            dna, there = dna[skip:], there[(span[0] - 1 + skip) // 3:span[1] // 3]
        here = _translate(rec, dna).partition("*")[0]
        if raw.startswith("relative of "):
            put = ""
        elif "(with introns)" in raw:             # ``whole_genes`` marks it when three residues or more are not the part's
            put = " [at least 3 changes]"
        elif not span and open_intron(dna, there):
            put = " (with an intron)"
        elif re.search(r"\[[^]]+\]", vague.sub("", raw)) or not there or not here:
            put = ""                            # its changes are in the name already
        else:
            k = count_changes(there, here, span[0] <= 1 if span else True)
            put = f" [{k} change{'s' if k != 1 else ''}]" if k else ""
            if k > MAX_INLINE_CHANGES and (same := 1 - k / len(there)) < WORN:
                name, where = canonical_library_name(vague.sub("", raw)), f" ({span[0]}-{span[1]})" if span else ""
                rename(rec, f, f"relative of {name} ({int(100 * same)}%){where}")
                continue
        rename(rec, f, vague.sub(put, raw))


def changes_in_fusions(rec) -> None:
    """The name of a fusion shows what differs in its parts, as the parts' own names do: "TadA-8e" with N46L no longer
    edits adenine, and "TadA-8e-nCas9" would hide it."""
    n = len(rec.seq)
    for f in [f for f in rec.features if "fusion" in f.qualifiers.get("source", []) and f.location.strand in (1, -1)]:
        raw = told = str(f.qualifiers["label"][0])
        s, e = bounds(f, n)
        inside = [g for g in rec.features if g is not f and raw in map(str, g.qualifiers.get("parent", [])) and slug_of(g)
                  and g.location.strand == f.location.strand]
        at = 0
        for g in sorted(inside, key=lambda g: ((bounds(g, n)[0] - s) if f.location.strand == 1 else (e - bounds(g, n)[1])) % n):
            whole = re.sub(r"_\d+$", "", _label(g))
            if away := re.fullmatch(r"relative of (.+) (\(\d+%\))(?: \([\d,]+-[\d,]+\))?", whole):
                whole = f"{away[1]} [{away[2][1:-1]} identical]"
            m = re.fullmatch(r"(.+?)(?: \([\d,]+-[\d,]+\))?((?: \[[^\]]+\])+|(?: [A-Z]\d+[A-Z],?)+)", whole)
            base, change = (m[1], m[2].strip()) if m else (whole, "")
            hit = re.compile(rf"(?:^|(?<=-)){re.escape(base)}(?=-|$)").search(told, at)
            if not hit:
                continue
            put = f"{base} {change if change.startswith('[') else '[' + ', '.join(change.replace(',', '').split()) + ']'}" if change else base
            told, at = told[:hit.start()] + put + told[hit.end():], hit.start() + len(put)
        if told != raw:
            set_label(rec, f, told)


def name_by_what_fills_it(rec, cards: dict) -> None:
    """A viral spike without its last 18 residues, whose one whole domain is known, is that spike, not
    "[318 aa]-RBD-[714 aa]"."""
    for f in [f for f in rec.features if "fusion" in f.qualifiers.get("source", [])]:
        raw = re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]))
        if not re.fullmatch(r"(?:\[[\d,]+ aa\]-)?[^\[\]]+(?:-\[[\d,]+ aa\])?", raw) or "[" not in raw:
            continue
        for g in rec.features:
            c, span = cards.get(slug_of(g), {}), piece_range(str((g.qualifiers.get("label") or [""])[0]))
            if g is f or not span or not c.get("coding") or g.location.strand != f.location.strand or _overlap(f, g) < _size(g) \
                    or any(slug_of(h) and h.location.strand == f.location.strand and _overlap(f, h) == _size(h) and not _overlap(g, h) for h in rec.features) \
                    or _size(g) < 0.85 * _size(f) or span[1] - span[0] + 1 < 0.85 * c.get("bp", 0) or span[0] % 3 != 1:
                continue
            change = re.search(r" \[[^\]]+\]", _label(g))
            rename(rec, f, f"{c['name']} (aa {span[0] // 3 + 1}-{span[1] // 3}){change[0] if change else ''}")
            break


def name_stretches(rec, own: list, cards: dict) -> None:
    """The engine writes a stretch of a fusion that no part explains as its length: "EGFP-[678 aa]". It knows neither
    the names in the visitor's file nor the genes the page recognised after it: one that fills the stretch names it."""
    n = len(rec.seq)
    for f in [f for f in rec.features if "fusion" in f.qualifiers.get("source", []) and f.location.strand in (1, -1)]:
        raw = str(f.qualifiers["label"][0])
        s, e = bounds(f, n)
        aa = _size(f) // 3 - 1          # without the stop codon

        def codons(g) -> tuple[int, int]:
            a, b = bounds(g, n)
            at = (a - s if f.location.strand == 1 else e - b) % n
            return at // 3, min(aa, (at + _size(g) + 2) // 3)

        inside = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))
                  and cards.get(slug_of(g), {}).get("coding") and g.location.strand == f.location.strand]
        free = bytearray(b"-" * aa)
        for g in inside:
            if re.search(rf"(?<![\w]){re.escape(re.sub(r' [(\[].*$', '', _label(g)))}(?![\w])", raw):
                a, b = codons(g)
                free[a:b] = b"x" * (b - a)
        empty = [m.span() for m in re.finditer(r"-{50,}", free.decode())]
        theirs = [g for g in own if g.type in ("CDS", "gene", "mat_peptide", "misc_feature") and g.location is not None and g.location.strand == f.location.strand
                  and own_label(g) != g.type and len(own_label(g)) <= 40 and _overlap(f, g) == _size(g) and codons(g)[0] * 3 == ((bounds(g, n)[0] - s if f.location.strand == 1 else e - bounds(g, n)[1]) % n)]
        new = raw
        for a, b in empty:
            token = f"[{b - a} aa]"
            if raw.count(token) != 1 or [y - x for x, y in empty].count(b - a) != 1:
                continue
            fills = {name for g, name in [(g, canonical_library_name(_label(g)) if _label(g).startswith("relative of ") else re.sub(r" \[[^]]*\]$", "", _label(g))) for g in inside if not is_piece_of_part(g, cards) and "[a relative]" not in _label(g)]
                     + [(g, re.sub(r"_\d$", "", own_label(g))) for g in theirs]        # the number of a copy is no name
                     for x, y in [codons(g)] if min(b, y) - max(a, x) >= 0.8 * max(b - a, y - x)}
            if len(fills) == 1:
                new = new.replace(token, fills.pop())
        if new != raw:
            set_label(rec, f, new)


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


def _nearest_relative(core: str, own: str, table: dict) -> tuple[str, list] | None:
    """The published relative with one or two other residues, when the part itself has more. ``core`` is
    the protein without its first three residues. (its sequence, [(index, residue here)])"""
    def off(q):
        return [(i, x) for i, (x, y) in enumerate(zip(core, q[3:]), 3) if x != y] if len(q) == len(core) + 3 else None
    mine = off(own)
    if not mine or len(mine) < 2:
        return None
    found = sorted(((len(d), min(x[0].lower() for x in table[q]), q, d) for q in table if (d := off(q)) and len(d) <= 2), key=lambda x: x[:2])
    return (found[0][2], found[0][3]) if found and found[0][0] < len(mine) else None


def _keep_marks(rec, f, raw: str, c: dict, same_part: bool, its_own: list) -> None:
    """The marks of the changes of ``f``, about to get its published name. What differs in this copy counts from the start.
    They count from the part it was drawn as, so they go when the name belongs to another part.
    ``its_own``: what makes it the published relative, which is no difference of this copy, is not named like one, and is
    numbered as the papers on it do, like the marks of a part."""
    if not same_part:
        _drop_changes(rec, raw)
    size, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    for g in rec.features:
        if g.type == "misc_feature" and raw in map(str, g.qualifiers.get("parent", [])):
            t, n = re.fullmatch(r"(.*?)((?:_\d+)?)", str(g.qualifiers["label"][0])).groups()
            a, b = bounds(g, size)
            residue = ((e - b if f.location.strand == -1 else a - s) % size) // 3 + 1
            if t[1:-1] == str(residue):
                if t in its_own:
                    said = (paper_numbers([t], c) or [t])[0]
                    g.qualifiers["label"] = [f"{said[-1]}{said[1:-1]} ({said[0]} in {c['name']})" + n]


def published_names(rec, cards: dict, seqs: dict) -> list[dict]:
    """A protein drawn as a changed copy of a part, whose residues behind the first three are those of a
    published relative (mEYFP, SpG, dCas9 by D839A): it goes by the name it was published under."""
    finds, table = [], {}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, span = cards.get(slug, {}), piece_range(raw)
        plain, _, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        nearly = bool(span) and span[0] <= 12 and span[1] >= c.get("bp", 0) - 12
        if not c.get("coding") or not (nearly or residues and not span):
            continue
        core = _translate(rec, str(f.extract(rec.seq))[(1 - span[0]) % 3 if span else 0:]).rstrip("*")[3:]
        if len(core) < 80 or "*" in core:
            continue
        for s, card in cards.items() if not table else ():
            for name, diff, url, *what in card.get("relatives") or []:
                q = list((seqs.get(s) or ("", ""))[1].rstrip("*"))
                for t in diff.split() if q else ():
                    q[int(t[1:-1]) - 1] = t[-1]
                table.setdefault("".join(q), []).append((name, url, s, diff.split(), "".join(what)))
        fits = [x for q, them in table.items() if 0 <= (j := q.find(core)) <= 8 and len(q) - j - len(core) <= 3 for x in them]
        if not fits and not span and (near := _nearest_relative(core, (seqs.get(slug) or ("", ""))[1].rstrip("*"), table)):
            q, off = near
            name, url, base, diff, _ = min(table[q], key=lambda x: x[0].lower())
            c = cards[base]
            changed = [f"{q[i]}{i + 1}{x}" for i, x in off]
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
            _is_whole(f)
            _keep_marks(rec, f, raw, c, base == slug, diff)
            s, e = bounds(f, len(rec.seq))
            finds.append({"kind": "named", "tone": "found", "slug": base, "start": s, "end": e, "minor": False, "score": 48,
                          "title": f"Closest to {name}, with {_join(changed)}",
                          "text": f"{name} is a published relative of {_names(c, base)}. Of all the forms compared, it has the fewest residues that differ from your copy.",
                          "source": "FPbase" if "fpbase" in url else "", "url": url})
            _rename_in_fusion(rec, f, plain, name)
            rename(rec, f, f"{name} {' '.join(changed)}")
            continue
        if not fits:
            continue
        name, url, base, diff, what = min(fits, key=lambda x: x[0].lower())
        c = cards[base]
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
        _is_whole(f)
        _keep_marks(rec, f, raw, c, base == slug, diff)
        others = sorted({x[0] for x in fits if x[0] != name})
        told = f" It differs from {_names(c, base)} by {_join(paper_numbers(diff, c) or diff)}." if len(diff) <= 6 and not what else ""
        s, e = bounds(f, len(rec.seq))
        site = "FPbase" if "fpbase" in url else ("PMID " if "pubmed" in url else "UniProt " if "uniprot" in url else "GenBank " if "nuccore" in url else "Addgene ") + url.rstrip("/").rpartition("/")[2]
        finds.append({"kind": "named", "tone": "found", "slug": base, "start": s, "end": e, "minor": not what, "score": 60 if what else 40,
                      "title": f"{_names(c, base)} here is {name}" if what else f"{name}, a relative of {_names(c, base)}",
                      "text": f"Its residues are those of {name}{', also called ' + _join(others) if others else ''}.{told}{' ' + what if what else ''}",
                      "source": site, "url": url})
        _rename_in_fusion(rec, f, plain, name)
        rename(rec, f, name)
    return finds


def without_its_change(rec, cards: dict) -> list[dict]:
    """A part named after a mutation does not lend its name to a copy that lacks it: TEV protease
    with Ser219 is not "TEV protease S219V with 1 residue change"."""
    out = []
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        name, raw = c.get("name") or "", str(f.qualifiers.get("label", [""])[0])
        named = re.findall(r"\b([A-Z])(\d+)([A-Z])\b", name)
        _, _, residues = change_tokens(raw)
        if not c.get("coding") or len(named) != 1 or len(residues) != 1 or piece_range(raw):
            continue
        old, at, new = named[0]
        if not re.fullmatch(new + r"\d+" + old, residues[0]):
            continue
        plain = re.sub(r"\s+", " ", re.sub(r"\s*\(?\b" + old + at + new + r"\b\)?", "", name)).strip()
        s, e = bounds(f, len(rec.seq))
        _rename_in_fusion(rec, f, raw, plain)
        rename(rec, f, plain)
        out.append({"kind": "difference", "tone": "found", "minor": False, "slug": slug_of(f), "start": s, "end": e, "score": 60,
                    "title": f"{plain} without the change {old}{at}{new}",
                    "text": f"The catalog's part carries {old}{at}{new}. Your copy has {old} there, and is otherwise the same."})
    return out


REVERSE_TET = ({19: "G", 56: "P", 148: "E", 179: "R"}, {71: "K", 95: "N", 101: "S", 102: "D"})


def reverse_tet(rec, cards: dict, finds: list) -> None:
    """A tTA, or a TetR, that carries the changes of rtTA binds with doxycycline, not without it."""
    for f in top_parts(rec):
        slug = slug_of(f)
        if slug not in ("tTA", "tTA-Advanced", "tetR") or f.location.strand not in (1, -1):
            continue
        q = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate())
        hit = next((s for s in REVERSE_TET if sum(q[i - 1:i] == x for i, x in s.items()) >= 3), None)
        if not q.startswith("M") or not hit:
            continue
        name, new = cards[slug].get("name", slug), "reverse TetR" if slug == "tetR" else "rtTA"
        old = str(f.qualifiers["label"][0])
        _rename_in_fusion(rec, f, name, new)
        rename(rec, f, old.replace(name, new, 1))
        s, e = bounds(f, len(rec.seq))
        for x in finds:
            if x["kind"] == "difference" and x["slug"] == slug and x["start"] == s:
                x |= {"title": f"This is a reverse activator (rtTA), built on {name}" if new == "rtTA" else "This is a reverse TetR",
                      "text": x["text"] + " Changes among them turn the tet repressor round: it binds tet operators with doxycycline, not without it."}
            elif x["kind"] == "difference" and x["slug"] == "tetR" and s <= x["start"] <= e:
                x["title"] = "Its TetR domain is a reverse TetR"
            if x["kind"] == "design" and f": {name}, the activator" in x["title"]:
                x["title"] = x["title"].replace(f": {name}, the", f": {new}, the")
