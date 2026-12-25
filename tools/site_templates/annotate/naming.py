"""Which part gives a protein or an element its name when several are alike: the nearest one,
a published relative, a defined variant; and what a fusion is called."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import change_tokens, piece_range

from record import (
    glows,
    PART_IRI, _drop_changes, _is_whole, _join, _names, _overlap, _overlap_span, _rename_in_fusion, _set_span, _size, _translate,
    bounds, is_piece_of_part, paper_numbers, rename, slug_of, top_parts)


def drop_outmatched(rec, cards: dict) -> None:
    """Related elements (the LTRs of mouse retroviruses) match each other poorly. A
    non-coding part that differs at more than 5% of its bases goes when a longer part, with
    fewer changes, covers the same bases."""
    def rate(f):
        raw = str(f.qualifiers["label"][0])
        m = re.search(r"[(\[](\d+) changes[)\]]", raw)
        return (int(m[1]) if m else len(change_tokens(re.sub(r"_\d+$", "", raw))[1])) / max(1, _size(f))
    parts = top_parts(rec)
    gone = [f for f in parts if not cards.get(slug_of(f), {}).get("coding") and rate(f) > 0.05
            and any(g is not f and _size(g) > _size(f) and rate(g) < rate(f)
                    and _overlap(f, g) >= 0.8 * _size(f) for g in parts)]
    # a scrap that is not even exact (the TATA box of any CMV promoter, as the end of TRE3G)
    gone += [f for f in parts if is_piece_of_part(f, cards) and not cards.get(slug_of(f), {}).get("coding")
             and _size(f) < min(100, 0.25 * cards.get(slug_of(f), {}).get("bp", 0)) and rate(f) > 0]
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone)
                    and not names & set(map(str, f.qualifiers.get("parent", [])))]


def defined_variants(rec, cards: dict, seqs: dict) -> None:
    """A longer relative with exactly the changes that make a shorter catalog part is that
    part: lac with its two -10 changes, drawn 57 bp long with its operator, is lacUV5."""
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        at = [int(t[1:-1]) for t in dna if re.fullmatch(r"[acgt]\d+[acgt]", t)]
        if residues or not dna or len(at) != len(dna) or c.get("coding") or _size(f) != c.get("bp"):
            continue
        here = str(f.extract(rec.seq)).upper()
        fits = []
        for s, (q, _) in seqs.items():
            q = q.partition("|")[0]
            j = here.find(q) if s != slug and 25 <= len(q) < len(here) else -1
            if j >= 0 and all(j < p <= j + len(q) for p in at) and cards.get(s, {}).get("feature_type") == c.get("feature_type"):
                fits.append((len(q), s))
        if not fits:
            continue
        new = max(fits)[1]
        label = cards[new]["name"]
        kids = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
        for g in kids:
            g.qualifiers["parent"] = [label]
            g.qualifiers["label"] = [change_tokens(str(g.qualifiers["label"][0]))[0] or str(g.qualifiers["label"][0])]
        rec.features = [g for g in rec.features if not (any(g is k for k in kids) and g.type == "misc_feature"
                                                        and str(g.qualifiers["label"][0]) in dna)]
        f.qualifiers["label"] = [label]
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                   for x in f.qualifiers.get("db_xref", [])]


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


def name_changes(rec, cards: dict, seqs: dict) -> None:
    """A coding part inside a fusion is drawn under its plain name even when residues of it
    are changed (the D10A of a Cas9 nickase in a base editor): read it again and say so."""
    for f in top_parts(rec):
        slug = slug_of(f)
        c, prot = cards.get(slug, {}), seqs.get(slug, ("", ""))[1]
        raw = str(f.qualifiers["label"][0])
        # "YFP (4-717)": whole but for a codon or two, which the engine draws without its changes
        span = piece_range(raw)
        nearly = bool(span) and span[0] % 3 == 1 and span[0] <= 12 and span[1] >= c.get("bp", 0) - 12 and not change_tokens(raw)[2]
        if not prot or re.sub(r"_\d+$", "", raw) != c.get("name") and not nearly:
            continue
        dna = f.extract(rec.seq)
        if len(dna) % 3:
            continue
        got = str(dna.translate()).rstrip("*")
        if nearly:
            got = prot[:span[0] // 3] + got
            got += prot[len(got):]
        if len(got) != len(prot):
            continue
        # the first codon of a fused gene is often gone or changed: that is no mutation of it
        diff = [f"{a}{i}{b}" for i, (a, b) in enumerate(zip(prot, got), 1) if a != b and i > 1 and b != "X"]
        if not diff:
            continue
        plain = c["name"] if nearly else raw
        label = f"{plain} [{', '.join(diff)}]" if len(diff) <= 5 else f"{plain} [{len(diff)} changes]"
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [label]
        f.qualifiers["label"] = [label]


def colour(q: str) -> str:
    """The aromatic residue of the chromophore of an Aequorea GFP: with Tyr it is no CFP,
    with Trp no GFP, however few residues differ."""
    m = re.search(r"T[LF].([YWHF])G[VILA][QM]C", q)       # Met in Citrine and the Venus made from it
    return m[1] if m else ""


def _spread(rec, f, q: str, at: int, size: int, c: dict) -> None:
    """A piece named by another part may go on to both of its ends: then all of that part is
    here (GCaMP6s, found by its likeness to jGCaMP8f), and what it is made of needs no names."""
    n, st = len(rec.seq), f.location.strand
    s, e = bounds(f, n)
    if s > e:
        return
    ring = rec.seq + rec.seq + rec.seq
    first = (n + s - 1 if st == 1 else n + e)       # where the piece starts to be read
    k = next((k for k in range(9) if q[at:at + 12] == str((ring[first + k:first + k + 36] if st == 1 else ring[first - k - 36:first - k].reverse_complement()).translate())), None)
    if k is None:
        return
    lo = first + k - 3 * at if st == 1 else first - k + 3 * at
    whole = ring[lo:lo + 3 * len(q)] if st == 1 else ring[lo - 3 * len(q):lo].reverse_complement()
    if lo < 0 or str(whole.translate())[1:] != q[1:]:
        return
    a = lo - n if st == 1 else lo - n - 3 * len(q)
    if a < 0 or a + 3 * len(q) > n:
        return
    _is_whole(f)
    _set_span(f, a, a + 3 * len(q), n)
    rename(rec, f, c["name"])
    inner = [g for g in rec.features if g is not f and slug_of(g) and g.location.strand == st and _size(g) < 0.9 * _size(f) and _overlap(f, g) == _size(g)]
    names = [str(g.qualifiers["label"][0]) for g in inner]
    for g in [g for g in rec.features if not slug_of(g) and _size(g) > _size(f) and _overlap(f, g) == _size(f)]:
        raw = str(g.qualifiers["label"][0])
        bare = [re.sub(r"_\d+$| \[[^\]]*\]$", "", x) for x in names]
        spots = [(raw.index(x), raw.index(x) + len(x)) for x in bare if x in raw]
        if len(spots) >= 2:
            new = raw[:min(spots)[0]] + c["name"] + raw[max(y for _, y in spots):]
            for h in rec.features:
                if raw in map(str, h.qualifiers.get("parent", [])):
                    h.qualifiers["parent"] = [new]
            g.qualifiers["label"] = [new]
    rec.features = [g for g in rec.features if not any(g is x for x in inner) and not set(names) & set(map(str, g.qualifiers.get("parent", [])))]


def nearest_part(rec, cards: dict, seqs: dict) -> list[str]:
    """The engine may draw a protein as one relative with eleven changes when another is
    nearer (EGFP found as Citrine): the part with the fewest changed residues gives the name.
    Returns the names no longer used."""
    gone = []
    names = {s: q.rstrip("*") for s, (_, q) in seqs.items() if q and len(q) > 100 and cards.get(s, {}).get("coding")}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        plain, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        span = piece_range(raw)
        nearly = bool(span) and span[0] <= 12 and span[1] >= c.get("bp", 0) - 16
        if raw.endswith(" [another form]"):
            plain, dna, nearly = raw.removesuffix(" [another form]"), [], True
        # a long piece whose residues are not its part's, but another's: that one names it (mEGFP drawn as mEmerald)
        if slug in names and span and not nearly and _size(f) >= 300:
            dna_ = f.extract(rec.seq)
            k = (1 - span[0]) % 3
            got = str(dna_[k:len(dna_) - (len(dna_) - k) % 3].translate())[1:-1]
            fits = [s for s, q in names.items() if got in q]
            if "*" not in got and got not in names[slug] and fits:
                new = min(fits, key=lambda s: (s not in ("EGFP", "mEGFP"), len(names[s]), s))
                at = 3 * (names[new].index(got) - 1)
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                _rename_in_fusion(rec, f, plain, cards[new]["name"])
                rename(rec, f, f"{cards[new]['name']} ({max(1, at + 1)}-{at + 3 * (len(got) + 2)})")
                _spread(rec, f, names[new], at // 3 + 1, len(got), cards[new])
                continue
        if slug not in names or dna or not (nearly or residues and not is_piece_of_part(f, cards)):
            continue
        dna_ = f.extract(rec.seq)
        k = (1 - span[0]) % 3 if span else 0
        got = str(dna_[k:len(dna_) - (len(dna_) - k) % 3].translate()).rstrip("*")
        # cut where its last residues differ: they may be those of a sibling
        short = 3 * len(names[slug]) - span[1] if nearly and span else 0
        if 0 < short <= 15:
            lo, hi = bounds(f, len(rec.seq))
            ring, m = rec.seq + rec.seq + rec.seq, len(rec.seq)
            more = str((ring[m + hi:m + hi + short] if f.location.strand == 1 else ring[m + lo - 1 - short:m + lo - 1].reverse_complement()).translate())
            got, short = (got + more, short) if "*" not in more and len(more) * 3 == short else (got, 0)
        else:
            short = 0
        if len(got) < 100 or "*" in got:
            continue

        def apart(q):
            """Fewest changed residues between the two, a few at either end aside, and the shift."""
            other = 20 if colour(q) and colour(got) and colour(q) != colour(got) else 0
            return min(((other if (m := sum(x != y for x, y in zip(got[max(0, -d) + 3:-3], q[max(0, d) + 3:]))) > 3 else 0) + m + abs(len(q) - d - len(got)) // 4, abs(d), d) for d in range(-3, 6))
        here = apart(names[slug])
        # of two as near, the one with the same end (FKBP12 F36V, not the unstable form with a changed end)
        tail = lambda q: sum(x != y for x, y in zip(q[-3:], got[-3:]))
        best = min(((apart(q), tail(q), s) for s, q in names.items() if abs(len(q) - len(got)) <= 6), default=None)
        if not best or best[0][0] > 0.05 * len(got) or (
                (best[0][0], best[1]) >= (here[0], tail(names[slug])) if short else best[0][0] >= here[0]):
            continue
        if short:
            lo, hi = bounds(f, len(rec.seq))
            _set_span(f, lo - 1 - (short if f.location.strand == -1 else 0), hi + (short if f.location.strand == 1 else 0), len(rec.seq))
        (_, _, d), _, new = best
        q = names[new]
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[max(0, d):], got[max(0, -d):]), max(0, d) + 1) if x != y and 3 < i <= len(q) - 3]
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                   for x in f.qualifiers.get("db_xref", [])]
        if d < 0 and not span and _size(f) == 3 * (len(q) - d):       # the residue before the first is not its own
            lo, hi = bounds(f, len(rec.seq))
            _set_span(f, lo - 1 - (3 * d if f.location.strand == 1 else 0), hi + (0 if f.location.strand == 1 else 3 * d), len(rec.seq))
        _drop_changes(rec, raw)
        _is_whole(f)
        _rename_in_fusion(rec, f, plain, cards[new]["name"])
        rename(rec, f, cards[new]["name"] + (f" [{', '.join(diff)}]" if 0 < len(diff) <= 5 else f" [{len(diff)} changes]" if diff else ""))
        gone.append(slug)
    return gone


def most_alike(rec, cards: dict, seqs: dict) -> set:
    """A protein drawn with several changes, or as a piece with some, when another part of the catalog shares clearly more
    of it (an mCherry without its first residues drawn as mRFP1): that one names it. Returns the names no longer used,
    and what is said of a copy that lacks a few residues inside."""
    k, gone, finds = 8, set(), []
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*")
        if not c.get("coding") or not q or _size(f) < 300 or f.location.strand not in (1, -1) or len(f.location.parts) > 1 or "intron" in raw:
            continue
        # one that has the name of a published relative keeps it
        if re.sub(r"(?: \[[^\]]*\]| \(\d+-\d+\))*(?:_\d+)?$", "", raw) != c.get("name", slug):
            continue
        span = piece_range(raw)
        cut = (1 - span[0]) % 3 if span else 0
        dna = f.extract(rec.seq)
        got = str(dna[cut:len(dna) - (len(dna) - cut) % 3].translate()).rstrip("*")
        mine = {q[i:i + k] for i in range(len(q) - k + 1)}
        here = [got[i:i + k] for i in range(len(got) - k + 1)]
        own = sum(w in mine for w in here)
        if "*" in got or own >= 0.9 * len(here):
            continue
        spots = {w: i for i, w in enumerate(here)}
        tally: dict = {}
        for s, v in seqs.items():
            p = ((v or ("", ""))[1] or "").rstrip("*")
            if len(p) >= 100 and cards.get(s, {}).get("coding"):
                # every fourth word first: most proteins have none of them
                if any(p[j:j + k] in spots for j in range(0, len(p) - k + 1, 4)):
                    tally[s] = [j - spots[p[j:j + k]] for j in range(len(p) - k + 1) if p[j:j + k] in spots]
        # of two that share as much, the one of this length
        rank = sorted(((len(v), -abs(len((seqs[s][1] or "").rstrip("*")) - len(got)), s) for s, v in tally.items()), reverse=True)
        if not rank or rank[0][2] == slug or rank[0][0] <= own + 12:
            continue
        best = rank[0][2]
        p, d = seqs[best][1].rstrip("*"), max(set(tally[best]), key=tally[best].count)
        lo, hi = max(0, -d), min(len(got), len(p) - d)          # the residues of the copy that the part has too
        diff = [f"{p[i + d]}{i + d + 1}{got[i]}" for i in range(lo, hi) if p[i + d] != got[i]]
        if hi - lo >= 0.9 * len(got) and len(diff) > 0.1 * (hi - lo) and not span:
            # one to three residues lost inside (a BioID one Ala short): the same to both sides of the gap
            lost = next(((x, d2 - d1) for d1 in range(4) for d2 in range(d1 + 1, d1 + 4) if len(p) - d2 - len(got) in (0, 1)
                         for x in [next((i for i in range(1, len(got)) if got[i] != p[i + d1]), 0)] if x >= 20 and got[x:] == p[x + d2:x + d2 + len(got) - x]), None)
            if lost:
                x, size = lost
                at = x + next(d1 for d1 in range(4) if got[1:x] == p[1 + d1:x + d1]) + 1
                where = f"{at}" if size == 1 else f"{at}-{at + size - 1}"
                _drop_changes(rec, raw)
                f.qualifiers["db_xref"] = [str(r).rpartition("/")[0] + "/" + best if str(r).endswith("/" + slug) else r for r in f.qualifiers.get("db_xref", [])]
                _rename_in_fusion(rec, f, c.get("name", slug), cards[best].get("name", best))
                rename(rec, f, f"{cards[best].get('name', best)} [without {where}]")
                s0, e0 = bounds(f, len(rec.seq))
                finds.append({"kind": "difference", "tone": "found", "minor": True, "score": 40, "slug": best, "start": s0, "end": e0,
                              "title": f"{_names(cards[best], best)} without {'one residue' if size == 1 else f'{size} residues'} inside",
                              "text": f"Your copy lacks residue{'' if size == 1 else 's'} {where.replace('-', chr(0x2013))} of the catalog's part. The residues to both sides are the same."})
                gone.add(slug)
            continue
        if hi - lo < 0.9 * len(got) or len(diff) > 0.1 * (hi - lo):
            continue
        while lo < hi and got[lo] != p[lo + d]:
            lo += 1
        while hi > lo and got[hi - 1] != p[hi - 1 + d]:
            hi -= 1
        s0, e0 = bounds(f, len(rec.seq))
        if s0 > e0:
            continue
        head, tail = cut + 3 * lo, _size(f) - cut - 3 * hi
        whole = lo + d <= 1 and hi + d >= len(p) - 1
        # it starts at a start codon a few residues further up, in the same frame: whole, with another beginning
        other = 0
        if 1 < lo + d <= 12 and hi + d >= len(p) - 1:
            ring, m, far = rec.seq + rec.seq + rec.seq, len(rec.seq), 45
            x = s0 - 1 + head if f.location.strand == 1 else e0 - head      # where the residues they share begin
            up = str((ring[m + x - far:m + x] if f.location.strand == 1 else ring[m + x:m + x + far].reverse_complement()).translate()).rpartition("*")[2]
            other = len(up) - at if (at := up.rfind("M")) >= 0 else 0
        if other:
            whole, head = True, head - 3 * other
            rec.annotations.setdefault("starts", {})[(best, e0 - tail if f.location.strand == 1 else s0 + tail)] = (list(up[-other:]), list(p[:lo + d]))
        diff = [x for x in diff if lo + d < int(x[1:-1]) <= hi + d]
        _drop_changes(rec, raw)
        plus = f.location.strand == 1
        if not (whole and (other or lo + d == 0)):
            _set_span(f, s0 - 1 + (head if plus else tail), e0 - (tail if plus else head), len(rec.seq))
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + best if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
        name = cards[best].get("name", best)
        _rename_in_fusion(rec, f, c.get("name", slug), name)
        if whole:
            _is_whole(f)
            f.type = cards[best].get("feature_type") or f.type
            rename(rec, f, name + (f" [{', '.join(diff)}]" if 0 < len(diff) <= 5 else f" [{len(diff)} changes]" if diff else ""))
        else:
            f.type = "misc_feature"
            f.qualifiers["truncated"] = ["yes"]
            rename(rec, f, f"{name} ({3 * (lo + d) + 1}-{3 * (hi + d)})")
        gone.add(slug)
    return gone, finds


def true_names(rec, cards: dict, seqs: dict) -> list[dict]:
    """A protein found as a changed copy of one part may be another protein, by every residue
    behind the first three: another catalog part (EGFP without its start codon, found as GFP),
    or a published relative of one (Citrine, found as YFP with Q69M). It gets that name."""
    ours, theirs = None, None
    finds = []
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        plain, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        # one that lost its first codons in a fusion is drawn as a piece; it is as whole as they are
        span = piece_range(raw) if is_piece_of_part(f, cards) else None
        nearly = bool(span) and span[0] <= 12 and span[1] >= c.get("bp", 0) - 12
        if not c.get("coding") or not (nearly or residues and not span):
            continue
        read = f.extract(rec.seq)
        read = read[-span[0] % 3 + 1 if span and span[0] % 3 != 1 else 0:]
        core = _translate(rec, str(read)).rstrip("*")[3:]
        if len(core) < 80 or "*" in core:
            continue

        def same(q, core=core):
            j = q.find(core)
            return 0 <= j <= 8 and len(q) - j - len(core) <= 3
        ours = ours or {s: q.rstrip("*") for s, (_, q) in seqs.items() if q and len(q) > 100}
        fits = [s for s, q in ours.items() if same(q) and s != slug and cards.get(s, {}).get("coding")]
        if len(fits) == 1:
            new = fits[0]
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                       for x in f.qualifiers.get("db_xref", [])]
            _drop_changes(rec, raw)
            _is_whole(f)
            _rename_in_fusion(rec, f, plain, cards[new]["name"])
            rename(rec, f, cards[new]["name"])
            continue
        if theirs is None:
            theirs = {}
            for s, card in cards.items():
                for name, diff, url, *what in card.get("relatives", []) if s in ours else []:
                    q = list(ours[s])
                    for t in diff.split():
                        q[int(t[1:-1]) - 1] = t[-1]
                    theirs[name, s] = ("".join(q), url, s, diff.split(), "".join(what))
        fits = [(name, *rest) for (name, _), (q, *rest) in theirs.items() if same(q)]
        if not fits:                    # without its last few residues, when only one can be meant
            fits = [(name, *rest) for (name, _), (q, *rest) in theirs.items() if 0 <= q.find(core) <= 8 and len(q) - q.find(core) - len(core) <= 12]
            fits = fits if len(fits) == 1 else []
        but = ""
        if not fits:                    # two changes that came along with many copies of GFP
            fits = [(name, *rest) for (name, _), (q, *rest) in theirs.items() if same(_usual_gfp(q), _usual_gfp(core))]
            if fits:
                q = theirs[min(fits, key=lambda x: x[0].lower())[0::2][:2]][0]
                but = _join([f"{x}{at}{y}" for at, x, y, text in (
                    (80, "Q", "R", "HMKRHDFF"), (80, "R", "Q", "HMKQHDFF"), (231, "H", "L", "ITLGMDEL"), (231, "L", "H", "ITHGMDEL"))
                    if text in core and text not in q])
        if not fits and glows(c) and core and slug in seqs and slug != "cpEGFP":
            # no published protein is the same: one that is much closer than the catalog's part gives the name (YPet with A206K)
            off = lambda q: [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[-len(core):], core), len(q) - len(core) + 1) if x != y] if len(core) <= len(q) <= len(core) + 8 else ["?"] * 99
            mine = off(seqs[slug][1].rstrip("*"))
            near = min(((len(off(q)), name.lower(), name, off(q), url, base) for (name, _), (q, url, base, *_) in theirs.items() if "fpbase" in url), default=None)
            if near and near[0] <= 2 and 2 * near[0] <= len(mine) and len(mine) >= 4:
                _, _, name, extra, url, base = near
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                size, ends = len(seqs[base][1].rstrip("*")), ""
                if extra and all(int(re.search(r"\d+", t)[0]) >= size - 2 for t in extra):
                    extra, ends = [], " Its last residues are others, where it is joined to what follows."
                told = _join(paper_numbers(extra, cards[base]) or extra) if extra else ""
                if nearly:
                    _is_whole(f)
                _drop_changes(rec, raw)
                s, e = bounds(f, n := len(rec.seq))
                # its own start codon, where the first residues are others
                if read[:3].upper() != "ATG" and s <= e and 30 < s and e < n - 30:
                    up = str(rec.seq[s - 25:s - 1] if f.location.strand == 1 else rec.seq[e:e + 24].reverse_complement()).upper()
                    codons = [up[i:i + 3] for i in range(0, 24, 3)][::-1]
                    k = codons.index("ATG") + 1 if "ATG" in codons else 0
                    if k and not {"TAA", "TAG", "TGA"} & set(codons[:k]):
                        _set_span(f, s - 1 - (3 * k if f.location.strand == 1 else 0), e + (0 if f.location.strand == 1 else 3 * k), n)
                        s, e = bounds(f, n)
                finds.append({"kind": "named", "tone": "found", "slug": base, "start": s, "end": e, "minor": False, "score": 60,
                              "title": f"{name} with {told}" if told else f"{name}, a relative of {_names(cards[base], base)}",
                              "text": f"Of the published fluorescent proteins, this one is closest to {name}, a relative of {_names(cards[base], base)}." + (f" Behind its first residues, it differs from {name} by {told}." if told else ends),
                              "source": "FPbase", "url": url})
                _rename_in_fusion(rec, f, plain, name)
                rename(rec, f, f"{name} {' '.join(paper_numbers(extra, cards[base]) or extra)}".strip())
                continue
        if not fits:
            continue
        name, url, base, diff, what = min(fits, key=lambda x: x[0].lower())
        if nearly or base != slug:      # told against the part it was made from, not the one it happened to match
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x
                                       for x in f.qualifiers.get("db_xref", [])]
            slug, c, residues = base, cards[base], diff
        _is_whole(f)
        s, e = bounds(f, len(rec.seq))
        others = sorted({x[0] for x in fits if x[0] != name})
        also = f", also called {_join(others)}" if others else ""
        listed = paper_numbers(residues, c) or residues
        told = f" It differs from {'GFPmut2, the GFP of the catalog,' if slug == 'GFP' else _names(c, slug)} by {_join(listed)}." if len(residues) <= 6 and not re.match(r"\d+ ", residues[0]) else ""
        finds.append({"kind": "named", "tone": "found", "slug": slug, "start": s, "end": e, "minor": not what, "score": 60 if what else 40,
                      "title": f"{_names(c, slug)} here is {name}" if what else f"{name}, a relative of {_names(c, slug)}", "text": f"Its residues are those of {name}{also}{f' as FPbase lists it, but for {but}' if but else ''}.{'' if but else told}{' ' + what if what else ''}",
                      "source": "FPbase" if "fpbase" in url else ("PMID " if "pubmed" in url else "UniProt " if "uniprot" in url else "GenBank " if "nuccore" in url else "Addgene ") + url.rstrip("/").rpartition("/")[2], "url": url})
        # the marks inside are the changes of the part it was made from, not its own
        old = str(f.qualifiers["label"][0])
        rec.features = [g for g in rec.features if not ("fpbase" in url and old in map(str, g.qualifiers.get("parent", [])) and re.fullmatch(r"[A-Z]\d+[A-Z]", str(g.qualifiers.get("label", [""])[0])))]
        _rename_in_fusion(rec, f, plain, name)
        rename(rec, f, name)
    return finds


def _usual_gfp(q: str) -> str:
    return q.replace("HMKRHDFF", "HMKQHDFF").replace("ITHGMDEL", "ITLGMDEL")


def plain_children(rec, cards: dict, seqs: dict) -> None:
    """A sub-feature that is a catalog part to the last base needs no list of changes behind its name."""
    by_name = {c.get("name"): s for s, c in cards.items()}
    for f in rec.features:
        raw = str(f.qualifiers.get("label", [""])[0])
        m = re.fullmatch(r"(.+) \(((?:[acgt]\d+[acgt](?:, )?)+)\)", raw)
        slug = by_name.get(m[1]) if m and f.qualifiers.get("parent") else None
        if slug and str(f.extract(rec.seq)).upper() == (seqs.get(slug) or ("",))[0].partition("|")[0].upper():
            f.qualifiers["label"] = [m[1]]


def fill_fusions(rec, cards: dict) -> None:
    """A fusion's name leaves a protein that is here in another form as a number of residues
    ("[1374 aa]"): when one protein drawn inside fills that place, its name goes there."""
    for f in [f for f in rec.features if f.qualifiers.get("label") and re.search(r"\[\d+ aa\]", str(f.qualifiers["label"][0]))]:
        raw = str(f.qualifiers["label"][0])
        room = [m for m in re.finditer(r"(?<![^-])\[(\d+) aa\](?![^-])", raw) if int(m[1]) >= 100]
        inside = [g for g in rec.features if g is not f and _size(g) < _size(f) and g.location.strand == f.location.strand
                  and _overlap(f, g) == _size(g) and cards.get(slug_of(g), {}).get("coding")]
        fits = []
        for m in room:
            for g in inside:
                name = re.sub(r" (\[[^\]]*\]|\(\d+-\d+\))$", "", re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])))
                if 0.9 * int(m[1]) <= _size(g) / 3 <= int(m[1]) and re.sub(r" [A-Z]\d+[A-Z]$", "", name) not in raw:
                    fits.append((m, name))
        if len(fits) != 1:
            continue
        m, name = fits[0]
        new = raw[:m.start()] + name + raw[m.end():]
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new if x == raw else x for x in map(str, g.qualifiers["parent"])]
        f.qualifiers["label"] = [new]


def leading_piece(rec, cards: dict) -> None:
    """A fusion starts with the protein in front of it, though that one lacks its last residues (pmCDA1 before nCas9)."""
    n = len(rec.seq)
    for f in [f for f in rec.features if f.type == "CDS" and not slug_of(f) and f.qualifiers.get("label") and f.location is not None and f.location.strand in (1, -1)]:
        raw, (s, e) = str(f.qualifiers["label"][0]), bounds(f, n)
        if "-" not in raw or not any(raw in map(str, g.qualifiers.get("parent", [])) and slug_of(g) for g in rec.features):
            continue                    # a gene of the file, or a frame, and no fusion of parts
        for g in top_parts(rec):
            c, span, (x, y) = cards.get(slug_of(g), {}), piece_range(str(g.qualifiers["label"][0])), bounds(g, n)
            if not c.get("coding") or not span or span[0] > 7 or g.location.strand != f.location.strand or _size(g) < 0.8 * (c.get("bp") or 0) or _size(g) < 300 or x > y or s > e:
                continue
            gap = s - y - 1 if f.location.strand == 1 else x - e - 1
            if not 0 <= gap <= 120 or gap % 3 or (_size(g) + span[0] - 1) % 3:
                continue
            lo, hi = (x, e) if f.location.strand == 1 else (s, y)
            text = rec.seq[lo - 1:hi] if f.location.strand == 1 else rec.seq[lo - 1:hi].reverse_complement()
            text = text[(-(span[0] - 1)) % 3:]
            if "*" in str(text[:_size(g) + gap + 30][:(_size(g) + gap + 30) // 3 * 3].translate()):
                continue
            rename(rec, f, f"{c.get('name', slug_of(g))}-{raw}")
            _set_span(f, lo - 1, hi, n)
            break


# the changes that turn the tet repressor round (Gossen 1995, Urlinger 2000)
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


def _other_core(rec, cards: dict, seqs: dict) -> None:
    """The arms of attL3, attL4 and attL5 are much alike: the seven bases that recombine say which one it is."""
    cores = {"3": "TGTATAATAAA", "4": "TGTATAGAAAA", "5": "TGTATACAAAA"}
    for f in top_parts(rec):
        m = re.fullmatch(r"Gateway_att([LRBP])([345])", slug_of(f))
        if not m or is_piece_of_part(f, cards):
            continue
        s = str(f.extract(rec.seq)).upper()
        s += "|" + s[::-1].translate(str.maketrans("ACGT", "TGCA"))
        found = [k for k, v in cores.items() if v in s]
        slug = f"Gateway_att{m[1]}{found[0]}" if len(found) == 1 else ""
        q = (seqs.get(slug) or ("",))[0].partition("|")[0].upper()
        if not q or found[0] == m[2] or slug not in cards:
            continue
        (lo, hi), n, old, best = (bounds(f, len(rec.seq))[0] - 1, bounds(f, len(rec.seq))[1]), len(rec.seq), f.location, None
        for x in range(lo - 12, hi + 12 - len(q) + 1) if lo < hi else ():
            if x < 0 or x + len(q) > n:
                continue
            _set_span(f, x, x + len(q), n)
            diff = [f"{a.lower()}{i}{b.lower()}" for i, (a, b) in enumerate(zip(q, str(f.extract(rec.seq)).upper()), 1) if a != b]
            if best is None or len(diff) < len(best[1]):
                best = (x, diff)
        f.location = old
        if best is None or len(best[1]) > 0.1 * len(q):
            continue
        _set_span(f, best[0], best[0] + len(q), n)
        raw = str(f.qualifiers["label"][0])             # the marks inside were those of the other site
        rec.features = [g for g in rec.features if raw not in map(str, g.qualifiers.get("parent", []))]
        f.qualifiers["db_xref"] = [PART_IRI + slug]
        for k in ("note", "synonym", "citation", "truncated", "partial_match", "tier"):
            f.qualifiers.pop(k, None)
        rename(rec, f, cards[slug]["name"] + ("" if not best[1] else f" ({', '.join(best[1])})" if len(best[1]) <= 5 else f" ({len(best[1])} changes)"))


def exact_parent(rec, cards: dict, seqs: dict) -> None:
    """A piece that matches one part with changes, or beside a longer match to another, when that other part has the
    very same stretch without a change: it names the piece."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, span = cards.get(slug, {}), piece_range(raw)
        if not span or not c or _size(f) < 100 or f.location.strand not in (1, -1) or "intron" in raw:
            continue
        dna = str(f.extract(rec.seq)).upper()
        lead = (1 - span[0]) % 3 if c.get("coding") else 0
        got = str(f.extract(rec.seq)[lead:len(dna) - (len(dna) - lead) % 3].translate()) if c.get("coding") else ""
        hold = lambda o: (at := seqs[o][1].find(got)) * 3 + 1 - lead if got and seqs[o][1] and got in seqs[o][1] else \
            0 if got or cards.get(o, {}).get("coding") else seqs[o][0].partition("|")[0].upper().find(dna) + 1
        if not c.get("coding") and not dna or got and ("*" in got or "X" in got or len(got) < 40):
            continue
        whole = (seqs.get(slug) or ("", ""))
        mine = got in (whole[1] or "") if got else dna in whole[0].partition("|")[0].upper()
        cut = (0, 0)
        if not got and not mine:        # a base or two at an end may match the other part by chance
            holds = lambda t: any(t in seqs[o][0].partition("|")[0].upper() for o in seqs if o != slug and o in cards and not cards[o].get("coding"))
            cut = next(((x, y) for x, y in sorted(((x, y) for x in range(4) for y in range(4)), key=sum) if holds(dna[x:len(dna) - y])), (0, 0))
            dna = dna[cut[0]:len(dna) - cut[1]]
        # those drawn close by on the same strand come first
        beside = {}
        for g in top_parts(rec):
            if g is not f and slug_of(g) != slug and g.location.strand == f.location.strand and piece_range(str(g.qualifiers["label"][0])) \
                    and min((bounds(g, n)[0] - bounds(f, n)[1]) % n, (bounds(f, n)[0] - bounds(g, n)[1]) % n) <= 3000:
                beside[slug_of(g)] = max(beside.get(slug_of(g), 0), _size(g))
        others = [o for o in seqs if o != slug and o in cards and (o in beside or not mine) and bool(cards[o].get("coding")) == bool(got) and hold(o) > 0]
        others = [o for o in others if not mine or beside[o] > _size(f)]
        if not others:
            continue
        new = max(others, key=lambda o: (beside.get(o, 0), -len(seqs[o][0]), o))
        a = hold(new)
        if any(cut):
            (s, e), (x, y) = bounds(f, n), cut if f.location.strand == 1 else cut[::-1]
            _set_span(f, s - 1 + x, e - y + (n if e < s else 0), n)
        _drop_changes(rec, raw)
        _free_children(rec, raw)
        f.qualifiers["db_xref"] = [PART_IRI + new]
        for k in ("note", "synonym", "citation"):
            f.qualifiers.pop(k, None)
        rename(rec, f, f"{cards[new].get('name', new)} ({a}-{a + _size(f) - 1})")


def same_ten_box(rec, cards: dict, seqs: dict) -> None:
    """The Anderson promoters differ in a few bases: a changed copy is the one whose end, with the -10 box, it has."""
    kin = {o: v[0].partition("|")[0].upper() for o, v in (seqs or {}).items() if re.fullmatch(r"J23\d{3}", o) and o in cards}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        dna = str(f.extract(rec.seq)).upper()
        if slug not in kin or dna[-20:] == kin[slug][-20:]:
            continue
        new = sorted(o for o, q in kin.items() if q[-20:] == dna[-20:])
        if not new:
            continue
        new = min(new, key=lambda o: (sum(x != y for x, y in zip(kin[o][::-1], dna[::-1])), o != "J23119", o))
        _drop_changes(rec, raw)
        _free_children(rec, raw)
        f.qualifiers["db_xref"] = [PART_IRI + new]
        for k in ("note", "synonym", "citation"):
            f.qualifiers.pop(k, None)
        q, row = kin[new], list(range(len(dna) + 1))            # how many bases differ, lost or put in ones too
        for i, x in enumerate(q, 1):
            row, last = [i], row
            for j, y in enumerate(dna, 1):
                row.append(min(row[-1] + 1, last[j] + 1, last[j - 1] + (x != y)))
        same = len(q) == len(dna) and row[-1] == sum(x != y for x, y in zip(q, dna))
        rename(rec, f, cards[new].get("name", new) + ("" if not row[-1] else "".join(f" ({x.lower()}{i}{y.lower()})" for i, (x, y) in enumerate(zip(q, dna), 1) if x != y) if same and row[-1] < 4 else f" ({row[-1]} changes)"))


def right_gateway_sites(rec, cards: dict, seqs: dict | None = None) -> None:
    """attL1 and attL2 share most of their length: the bases of the core say which one it is."""
    _other_core(rec, cards, seqs or {})
    for f in top_parts(rec):
        m = re.fullmatch(r"Gateway_att([LRBP])([12])", slug_of(f))
        if not m:
            continue
        s = str(f.extract(rec.seq)).upper()
        s += "|" + s[::-1].translate(str.maketrans("ACGT", "TGCA"))
        one, two = "TTTTGTACAAA" in s, "CTTGTACAAAG" in s
        if one == two or (one and m[2] == "1") or (two and m[2] == "2"):
            # an arm that ends in other bases is there, with changes: the site does not lack its end
            q, span, n = ((seqs or {}).get(slug_of(f)) or ("",))[0].partition("|")[0].upper(), piece_range(str(f.qualifiers["label"][0])), len(rec.seq)
            (lo, hi), old, name = (bounds(f, n)[0] - 1, bounds(f, n)[1]), f.location, cards[slug_of(f)].get("name", slug_of(f))
            if not q or not span or lo >= hi or f.location.strand not in (1, -1) or not 0 < len(q) - (span[1] - span[0] + 1) <= 10 or _size(f) != span[1] - span[0] + 1:
                continue
            a, b = span[0] - 1, len(q) - span[1]
            x, y = (lo - a, hi + b) if f.location.strand == 1 else (lo - b, hi + a)
            if x < 0 or y > n:
                continue
            _set_span(f, x, y, n)
            diff = [f"{u.lower()}{i}{v.lower()}" for i, (u, v) in enumerate(zip(q, str(f.extract(rec.seq)).upper()), 1) if u != v]
            if 0 < len(diff) <= 5 and sum(int(t[1:-1]) <= a or int(t[1:-1]) > len(q) - b for t in diff) <= 0.6 * (a + b):
                rename(rec, f, f"{name} ({', '.join(diff)})")
                for key in ("truncated", "partial_match", "tier"):
                    f.qualifiers.pop(key, None)
            else:
                f.location = old
            continue
        slug = f"Gateway_att{m[1]}{'2' if two else '1'}"
        if slug in cards and not is_piece_of_part(f, cards):
            f.qualifiers["db_xref"] = [PART_IRI + slug if str(x).endswith("/" + slug_of(f)) else x for x in f.qualifiers.get("db_xref", [])]
            # drawn where the other site matched: it may reach further, with changes of its own
            q, n, name = ((seqs or {}).get(slug) or ("",))[0].partition("|")[0].upper(), len(rec.seq), cards[slug]["name"]
            (lo, hi), old, best = (bounds(f, n)[0] - 1, bounds(f, n)[1]), f.location, None
            if q and lo < hi:
                for x in range(hi - len(q), lo + 1) if len(q) >= hi - lo else ():
                    if x < 0 or x + len(q) > n:
                        continue
                    _set_span(f, x, x + len(q), n)
                    diff = [f"{a.lower()}{i}{b.lower()}" for i, (a, b) in enumerate(zip(q, str(f.extract(rec.seq)).upper()), 1) if a != b]
                    if best is None or len(diff) < len(best[1]):
                        best = (x, diff)
                f.location = old
                if best and len(best[1]) <= 0.1 * len(q):
                    _set_span(f, best[0], best[0] + len(q), n)
                    name += "" if not best[1] else f" ({', '.join(best[1])})" if len(best[1]) <= 5 else f" ({len(best[1])} changes)"
            rename(rec, f, name)


def near_elements(rec, cards: dict, seqs: dict) -> None:
    """Short elements the exact search misses: a 2A peptide with up to three changed residues
    and its end intact, a lac operator with the 17 bases of its core. And one it draws too
    many: a Kozak sequence opposite the start of a long frame, which is that start read backwards."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    fwd = str(rec.seq).upper()
    texts = {1: fwd, -1: str(Seq(fwd).reverse_complement())}
    twos = {s: seqs[s][1].rstrip("*") for s in seqs if (s in ("P2A", "T2A", "E2A", "F2A") or s.endswith("_2A")) and s in cards and seqs[s][1]}

    def draw(slug, label, a, b, strand, kind):
        lo, hi = (a, b) if strand == 1 else (n - b, n - a)
        g = SeqFeature(SimpleLocation(lo, hi, strand), type=kind)
        if any(slug_of(f) == slug and _overlap(f, g) for f in rec.features):
            return
        g.qualifiers = {"label": [label], "db_xref": [PART_IRI + slug]}
        rec.features.append(g)

    for strand, text in texts.items():
        for k in range(3):
            read = str(Seq(text[k:n - (n - k) % 3]).translate())
            for m in re.finditer("NPGP", read) if twos else ():
                end, best = m.end(), None
                for slug, q in twos.items():
                    got = read[max(0, end - len(q)):end]
                    diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y] if len(got) == len(q) else None
                    if diff is not None and len(diff) <= 3 and (best is None or len(diff) < len(best[1])):
                        best = (slug, diff, len(q))
                if best and best[1]:
                    slug, diff, size = best
                    a, b = k + 3 * (end - size), k + 3 * end
                    lo, hi = (a, b) if strand == 1 else (n - b, n - a)
                    if not any(slug_of(f) in twos and _overlap(f, SeqFeature(SimpleLocation(lo, hi, strand))) for f in rec.features):
                        draw(slug, f"{cards[slug].get('name', slug)} [{', '.join(diff)}]", a, b, strand, "protein_domain")
    # the Myc epitope right behind a start codon of its own, which takes the place of its first residue
    for strand, text in texts.items():
        for k in range(3) if "Myc" in cards else ():
            read = str(Seq(text[k:n - (n - k) % 3]).translate())
            for m in re.finditer("MQKLISEEDL", read):
                a = k + 3 * m.start()
                draw("Myc", f"{cards['Myc'].get('name', 'Myc')} [E1M]", a, a + 30, strand, "protein_domain")
    core = "TTGTGAGCGGATAACAA"
    if "lacO" in cards and core in seqs.get("lacO", ("",))[0].partition("|")[0].upper():
        for strand, text in texts.items():
            for m in re.finditer(core, text):
                a, b = (m.start(), m.end()) if strand == 1 else (n - m.end(), n - m.start())
                if not any(re.match(r"lacO|lac[ _]?operator|symmetric lac", slug_of(f) or str(f.qualifiers.get("label", [""])[0]), re.I) and _overlap(f, SeqFeature(SimpleLocation(a, b, 1))) >= 15 for f in rec.features):
                    draw("lacO", f"{cards['lacO'].get('name', 'lacO')} (3-19)", m.start(), m.end(), strand, "protein_bind")
        for strand, text in texts.items():
            for m in re.finditer("CCCTATCAGTGATAGA", text) if "tetO2" in cards else ():
                a, b = (m.start(), m.end()) if strand == 1 else (n - m.end(), n - m.start())
                spot = SeqFeature(SimpleLocation(a, b, 1))
                if not any(re.search("tet|TRE|/TO|CuO", slug_of(f) + str(f.qualifiers.get("label", [""])[0])) and _overlap(f, spot) >= 12
                           and not is_piece_of_part(f, cards) for f in rec.features):
                    draw("tetO2", f"{cards['tetO2'].get('name', 'tetO2')} (2-17)", m.start(), m.end(), strand, "protein_bind")
    # a T-DNA border with one or two changes; every border has GGATATAT in its middle
    borders = {k: seqs[k][0].partition("|")[0].upper() for k in seqs if k.startswith("T-DNA_") and "_border" in k and k in cards}
    for strand, text in texts.items():
        for m in re.finditer("GGATATAT", text) if borders else ():
            found = []
            for slug, q in borders.items():
                a = m.start() - q.find("GGATATAT")
                got = text[max(0, a):a + len(q)]
                if "GGATATAT" in q and len(got) == len(q):
                    found.append(([f"{x}{i}{y}".lower() for i, (x, y) in enumerate(zip(q, got), 1) if x != y], slug, a, a + len(q)))
            found.sort(key=lambda x: len(x[0]))
            if not found or not 1 <= len(found[0][0]) <= 2 or len(found) > 1 and len(found[1][0]) == len(found[0][0]):
                continue
            diff, slug, a, b = found[0]
            spot = SeqFeature(SimpleLocation(a, b, 1) if strand == 1 else SimpleLocation(n - b, n - a, 1))
            over = [f for f in rec.features if "_border" in slug_of(f) and _overlap(f, spot)]
            if all(piece_range(str(f.qualifiers["label"][0])) and len(change_tokens(str(f.qualifiers["label"][0]))[1]) >= 1 for f in over):
                old = {str(g.qualifiers["label"][0]) for g in over}
                rec.features = [f for f in rec.features if not any(f is g for g in over) and not old & set(map(str, f.qualifiers.get("parent", [])))]
                draw(slug, f"{cards[slug].get('name', slug)} ({', '.join(diff)})", a, b, strand, "repeat_region")
    # a scrap of a promoter with changes is an operator or a spacer that others have too
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") == "promoter" and piece_range(str(f.qualifiers["label"][0])) \
                and _size(f) < min(60, 0.9 * cards[slug_of(f)].get("bp", 0)) \
                and any(change_tokens(str(f.qualifiers["label"][0]))[1:]):
            raw = str(f.qualifiers["label"][0])
            rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]
    # the engine does not count a change of the very last residue
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        m = re.fullmatch(r"(.+) \[([A-Z]\d+[A-Z](?:, [A-Z]\d+[A-Z])*)\]", raw)
        if not m or len(q) < 60 or _size(f) not in (3 * len(q), 3 * len(q) + 3):
            continue
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        if len(got) == len(q) and got[-1] != q[-1] and f"{q[-1]}{len(q)}{got[-1]}" not in m[2]:
            new = f"{m[1]} [{m[2]}, {q[-1]}{len(q)}{got[-1]}]"
            for g in rec.features:
                if raw in map(str, g.qualifiers.get("parent", [])):
                    g.qualifiers["parent"] = [new]
            f.qualifiers["label"] = [new]

    def codons(strand, at):
        text = texts[strand] + (texts[strand] if circular else "")
        return next((i // 3 for i in range(0, len(text) - at - 2, 3) if text[at + i:at + i + 3] in ("TAA", "TAG", "TGA")), (len(text) - at) // 3)
    for f in [f for f in rec.features if "kozak" in slug_of(f).lower()]:
        s, e = bounds(f, n)
        if s > e:
            continue
        st = f.location.strand
        a = s - 1 if st == 1 else n - e                 # its first base, read along its strand
        mine = [a + i for i in range(0, e - s + 6) if texts[st][a + i:a + i + 3] == "ATG"]
        o = n - e if st == 1 else s - 1                 # the same place on the other strand
        other = [max(0, o - 6) + i for i in range(0, e - s + 12) if texts[-st][max(0, o - 6) + i:max(0, o - 6) + i + 3] == "ATG"]
        if other and max(codons(-st, x) for x in other) >= 100 and max((codons(st, x) for x in mine), default=0) < 30:
            rec.features.remove(f)


def halves_of_b0015(rec, cards: dict, seqs: dict) -> None:
    """B0015 is made of two older terminators, rrnB T1 and T7Te. A piece that is mostly one of
    them is that terminator: most vectors have it from elsewhere."""
    whole = (seqs.get("B0015_terminator") or ("",))[0].partition("|")[0].upper()
    n = len(rec.seq)
    for f in top_parts(rec) if whole else ():
        raw = str(f.qualifiers["label"][0])
        span = piece_range(raw)
        if slug_of(f) != "B0015_terminator" or not span or _size(f) != span[1] - span[0] + 1 or len(f.location.parts) > 1:
            continue
        for slug in ("rrnBT1", "T7Te"):
            s = (seqs.get(slug) or ("",))[0].partition("|")[0].upper()
            at = whole.find(s) if s and slug in cards else -1
            lo, hi = max(span[0], at + 1), min(span[1], at + len(s))
            if at < 0 or hi - lo + 1 < 0.8 * _size(f) or hi - lo + 1 < 20:
                continue
            a, b = lo - span[0], span[1] - hi
            start = bounds(f, n)[0] - 1 + (a if f.location.strand == 1 else b)
            _set_span(f, start, start + hi - lo + 1, n)
            x, y = lo - at, hi - at
            name = cards[slug].get("name", slug)
            f.qualifiers["db_xref"] = [PART_IRI + slug]
            rename(rec, f, name if (x, y) == (1, len(s)) else f"{name} ({x}-{y})")
            break


def longest_run_names(rec, cards: dict, seqs: dict) -> None:
    """A promoter drawn as another with one base in twenty or more changed, when a third part shares a long stretch of it
    base for base (the operators of TRE3G in front of another minimal promoter, drawn as TRE-Tight): that stretch gets its name."""
    def run(here: str, q: str) -> tuple[int, int, int]:
        """The longest stretch the two share base for base: its length, and where it starts in each."""
        best, k = (0, 0, 0), 20
        words: dict[str, list[int]] = {}
        for j in range(len(q) - k + 1):
            words.setdefault(q[j:j + k], []).append(j)
        for i in range(len(here) - k + 1):
            for j in words.get(here[i:i + k], ()):
                if i and j and here[i - 1] == q[j - 1]:
                    continue
                e = k
                while i + e < len(here) and j + e < len(q) and here[i + e] == q[j + e]:
                    e += 1
                best = max(best, (e, i, j))
        return best
    n = len(rec.seq)
    others = {s: v[0].partition("|")[0].upper() for s, v in seqs.items() if v[0] and cards.get(s, {}).get("feature_type") == "promoter"}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        m = re.search(r"\((\d+) changes\)|\[(\d+) changes\]", raw)
        if not m or f.type != "promoter" or slug not in others or int(m[1] or m[2]) < 0.05 * _size(f) or f.location.strand not in (1, -1) or len(f.location.parts) > 1:
            continue
        here = str(f.extract(rec.seq)).upper()
        near = [s for s, q in others.items() if s != slug and len(q) >= 150 and any(q[i:i + 40] in here for i in range(0, len(q) - 39, 20))]
        best = max(((run(here, others[s]), s) for s in near), default=None)
        if not best or best[0][0] < max(150, 3 * run(here, others[slug])[0]):
            continue
        (size, at, start), new = best
        lo, hi = bounds(f, n)
        _set_span(f, lo - 1 + at if f.location.strand == 1 else hi - at - size, lo - 1 + at + size if f.location.strand == 1 else hi - at, n)
        # the operators inside stay with it, the marks of changes against the other promoter go
        rec.features = [g for g in rec.features if raw not in map(str, g.qualifiers.get("parent", [])) or slug_of(g) and _overlap(f, g) == _size(g)]
        f.qualifiers["db_xref"] = [PART_IRI + new]
        for k in ("note", "synonym"):
            f.qualifiers.pop(k, None)
        whole = size == len(others[new])
        if not whole:
            f.qualifiers["truncated"] = ["yes"]
        rename(rec, f, cards[new].get("name", new) + ("" if whole else f" ({start + 1}-{start + size})"))


def trc_not_tac(rec, cards: dict, seqs: dict) -> None:
    """trc is tac with one more base between its two boxes. Read as tac with an insertion it
    would have the wrong name: it is trc, and the operator behind it stands on its own."""
    trc = (seqs.get("Ptrc") or ("",))[0].partition("|")[0].upper()
    n = len(rec.seq)
    for f in top_parts(rec) if trc else ():
        # and the other way round: trc without one base of its spacer is tac
        seq = str(f.extract(rec.seq)).upper()
        if slug_of(f) == "Ptrc" and "TTGACAATTAATCATCGGCTCGTATAATG" in seq and (tac := (seqs.get("Ptac") or ("",))[0].partition("|")[0].upper()):
            raw = str(f.qualifiers["label"][0])
            a = tac.find("TTGACAATTAATCATCGGCTCGTATAATG")
            b = a + 29
            while a >= 0 and b < len(tac) and tac[a:b + 1] in seq:
                b += 1
            if a >= 0:
                _free_children(rec, raw)
                f.qualifiers["db_xref"] = [PART_IRI + "Ptac"]
                f.qualifiers.pop("note", None)
                f.qualifiers.pop("synonym", None)
                rename(rec, f, f"{cards['Ptac'].get('name', 'Ptac')} ({a + 1}-{b})" if b - a < len(tac) else cards["Ptac"].get("name", "Ptac"))
            continue
        if slug_of(f) != "Ptac" or not str(f.extract(rec.seq)).upper().startswith(trc):
            continue
        raw = str(f.qualifiers["label"][0])
        if any(slug_of(g) == "Ptrc" and _overlap(f, g) >= 0.9 * len(trc) for g in top_parts(rec)):
            _free_children(rec, raw)
            rec.features = [g for g in rec.features if g is not f]
            continue
        _free_children(rec, raw)
        s, e = bounds(f, n)
        start = s - 1 if f.location.strand == 1 else (e - len(trc)) % n
        _set_span(f, start, start + len(trc), n)
        f.qualifiers["db_xref"] = [PART_IRI + "Ptrc"]
        f.qualifiers.pop("note", None)
        f.qualifiers["synonym"] = ["trc promoter"]
        rename(rec, f, cards["Ptrc"].get("name", "Ptrc"))


def one_name_per_gene(rec, cards: dict, seqs: dict) -> None:
    """Of two proteins drawn on the same bases, the one with fewer changed residues stays."""
    parts = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("coding") and _size(f) >= 300 and len((seqs.get(slug_of(f)) or ("", ""))[1]) >= 100]

    def off(f):
        q, got = seqs[slug_of(f)][1].rstrip("*"), str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
        return min(sum(x != y for x, y in zip(got[max(0, -d):], q[max(0, d):])) + abs(len(q) - d - len(got)) for d in range(-3, 6))
    gone = []
    for i, f in enumerate(parts):
        for g in parts[i + 1:]:
            if f.location.strand == g.location.strand and not any(x is f or x is g for x in gone) and _overlap(f, g) >= 0.9 * max(_size(f), _size(g)):
                gone.append(f if off(f) > off(g) else g)
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone) and not names & set(map(str, f.qualifiers.get("parent", [])))]


def whole_relatives(rec, cards: dict, seqs: dict) -> None:
    """A piece of a part that has published relatives may be the end of one of them (CLIP-tag,
    found as the end of SNAP-tag): read over the part's whole length it is that protein."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q, span = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*"), piece_range(raw)
        if not span or not c.get("relatives") or len(q) < 100 or span[0] % 3 != 1:
            continue
        s, e = bounds(f, n)
        before, after = span[0] - 1, 3 * len(q) - span[1]
        lo, hi = (s - 1 - before, e + after) if f.location.strand == 1 else (s - 1 - after, e + before)
        if s > e or lo < 0 or hi > n or after < 0:
            continue
        read = rec.seq[lo:hi]
        got = str((read if f.location.strand == 1 else read.reverse_complement()).translate())
        for _, diff, *_ in c["relatives"]:
            want = list(q)
            for t in diff.split():
                want[int(t[1:-1]) - 1] = t[-1]
            if got[3:] == "".join(want)[3:]:
                _set_span(f, lo, hi, n)
                _is_whole(f)
                rename(rec, f, f"{c.get('name', slug)} [{len(diff.split())} changes]")
                break


def clean_joints(rec, cards: dict, seqs: dict) -> None:
    """Where a protein is joined to another, its first or last residues are often the partner's or
    a linker's. They are no changes of it: it is drawn as far as it is that protein."""
    n = len(rec.seq)
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        if len(q) < 60 or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\](_\d+)?$", raw) or len(f.location.parts) > 1 or f.location.strand not in (1, -1) or _size(f) % 3:
            continue
        got = str(f.extract(rec.seq).translate())
        if "*" in got or not 0 <= len(q) - len(got) <= 4:
            continue
        d = max(range(len(q) - len(got) + 1), key=lambda d: sum(x == y for x, y in zip(got, q[d:])))
        part = q[d:d + len(got)]                # drawn from residue d + 1 on
        s, e = bounds(f, n)
        plus = f.location.strand == 1
        ring = rec.seq + rec.seq + rec.seq
        before = ring[n + s - 1 - 9:n + s - 1] if plus else ring[n + e:n + e + 9].reverse_complement()
        after = ring[n + e:n + e + 9] if plus else ring[n + s - 1 - 9:n + s - 1].reverse_complement()
        size, a, b = len(got), 0, len(got)
        if got[0] != "M" and "*" not in str(before.translate()):
            k = next((k for k in range(0, 9) if got[k:k + 6] == part[k:k + 6]), 0)
            a = k if sum(x != y for x, y in zip(got[1:k], part[1:k])) >= 2 or d and k else 0
        if "*" not in str(after.translate()):
            k = next((k for k in range(size, size - 14, -1) if got[k - 6:k] == part[k - 6:k]), size)
            b = k if sum(x != y for x, y in zip(got[k:], part[k:])) >= 3 else size
        if not a and b == size:
            continue
        rest = [f"{part[i]}{i + d + 1}{got[i]}" for i in range(max(a, 1), b) if part[i] != got[i]]
        x, y = (s - 1 + 3 * a, s - 1 + 3 * b) if plus else (e - 3 * b, e - 3 * a)
        _set_span(f, x % n, x % n + 3 * (b - a), n)
        plain = re.sub(r"_\d+$", "", raw).rpartition(" [")[0]
        _drop_changes(rec, raw)
        rename(rec, f, plain + (f" [{', '.join(rest)}]" if 0 < len(rest) <= 5 else f" [{len(rest)} changes]" if rest else ""))


def exact_sibling(rec, cards: dict, seqs: dict) -> None:
    """A protein drawn as one part with changes that is another part to the last residue is
    that other part: human ubiquitin is not a yeast one with three changes."""
    n = len(rec.seq)
    exact = {}
    for s, (_, q) in seqs.items():
        q = (q or "").rstrip("*")
        if len(q) >= 60 and cards.get(s, {}).get("coding"):
            exact.setdefault(q, s)
            exact.setdefault(q.removeprefix("M"), s)
    for f in list(rec.features):
        c, slug = cards.get(slug_of(f), {}), slug_of(f)
        raw = str((f.qualifiers.get("label") or [""])[0])
        if not c.get("coding") or not re.search(r" \[[^\]]+\](_\d+)?$", raw) or f.location is None or f.location.strand not in (1, -1) or _size(f) % 3 or is_piece_of_part(f, cards):
            continue
        read = str(f.extract(rec.seq).translate()).rstrip("*")
        other = exact.get(read) or exact.get(read[1:])      # inside a fusion the first Met is often another residue
        if not other or other == slug:
            continue
        rec.features = [g for g in rec.features if g is f or slug_of(g) or raw not in map(str, g.qualifiers.get("parent", []))]
        name = cards[other].get("name", other)
        f.qualifiers["db_xref"] = [PART_IRI + other]
        for k in ("note", "synonym", "citation"):
            f.qualifiers.pop(k, None)
        _is_whole(f)
        _rename_in_fusion(rec, f, raw, name)
        _rename_in_fusion(rec, f, c.get("name", slug), name)
        rename(rec, f, name)


def nearest_sibling(rec, cards: dict, seqs: dict) -> None:
    """A protein drawn as one part with several changes, when another part of the same length is closer by two
    residues or more: SpyCatcher003 with one change is no SpyCatcher002 with six."""
    prot = {s: q for s, v in seqs.items() if len(q := (v[1] or "").rstrip("*")) >= 60 and cards.get(s, {}).get("coding")}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), prot.get(slug_of(f))
        m = re.fullmatch(r"(.+) \[([^\]]+)\](?:_\d+)?", raw)
        if not q or not m or m[1] != c.get("name", slug) or is_piece_of_part(f, cards) or f.location.strand not in (1, -1) or _size(f) % 3:
            continue
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        if len(got) != len(q) or "*" in got:
            continue
        off = lambda p: sum(x != y for x, y in zip(p[1:], got[1:]))
        mine = off(q)
        best = min(((off(p), s) for s, p in prot.items() if s != slug and len(p) == len(q)), default=None)
        if mine < 3 or best is None or best[0] > mine - 2 or best[0] > 0.1 * len(q):
            continue
        k, other = best
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(prot[other], got), 1) if x != y and i > 1]
        name = cards[other].get("name", other) + ("" if not diff else f" [{', '.join(diff)}]" if len(diff) <= 5 else f" [{len(diff)} changes]")
        rec.features = [g for g in rec.features if g is f or slug_of(g) or raw not in map(str, g.qualifiers.get("parent", []))]
        f.qualifiers["db_xref"] = [PART_IRI + other]
        for key in ("note", "synonym", "citation"):
            f.qualifiers.pop(key, None)
        _rename_in_fusion(rec, f, raw, name)
        _rename_in_fusion(rec, f, c.get("name", slug), name)
        rename(rec, f, name)


def lox_arms(rec, cards: dict, seqs: dict) -> None:
    """A lox, FRT or rox site with one arm changed on purpose is a whole site with changes, not a piece."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        span, q = piece_range(raw), (seqs.get(slug) or ("",))[0].partition("|")[0].upper()
        if not span or not re.match("(TATA)?lox|FRT|rox", slug) or not 32 <= len(q) <= 34 or span[1] - span[0] < 20 or f.location.strand not in (1, -1) or len(f.location.parts) > 1:
            continue
        lo, hi = bounds(f, n)
        x, y = (span[0] - 1, len(q) - span[1]) if f.location.strand == 1 else (len(q) - span[1], span[0] - 1)
        if lo - 1 - x < 0 or hi + y > n or _size(f) != span[1] - span[0] + 1:
            continue
        got = rec.seq[lo - 1 - x:hi + y]
        got = str(got if f.location.strand == 1 else got.reverse_complement()).upper()
        diff = [f"{p.lower()}{i}{r.lower()}" for i, (p, r) in enumerate(zip(q, got), 1) if p != r]
        # two thirds of the arm are still those of the site: more changes may be chance
        if not 0 < 3 * len(diff) <= x + y:
            continue
        _drop_changes(rec, raw)
        _free_children(rec, raw)
        _set_span(f, lo - 1 - x, hi + y, n)
        for k in ("truncated", "note"):
            f.qualifiers.pop(k, None)
        rename(rec, f, f"{cards.get(slug, {}).get('name', slug)} " + (f"({', '.join(diff)})" if len(diff) <= 5 else f"({len(diff)} changes)"))


def join_pieces(rec, cards: dict, seqs: dict) -> None:
    """Two pieces of one gene parted by a changed codon or a few, as many bases here as in the part: one piece."""
    n = len(rec.seq)
    for f in top_parts(rec):
        for g in top_parts(rec):
            if f is g or slug_of(f) != slug_of(g) or not cards.get(slug_of(f), {}).get("coding") or f.location.strand != g.location.strand \
                    or f.location.strand not in (1, -1) or not all(any(h is x for h in rec.features) for x in (f, g)):
                continue
            u, v = (piece_range(str(h.qualifiers["label"][0])) for h in (f, g))
            (s, e), (x, y) = bounds(f, n), bounds(g, n)
            if not u or not v or not u[1] < v[0] or s > e or x > y:
                continue
            gap = x - e - 1 if f.location.strand == 1 else s - y - 1
            if gap != v[0] - u[1] - 1 or not 0 <= gap <= 30 or _size(f) != u[1] - u[0] + 1 or _size(g) != v[1] - v[0] + 1:
                continue
            for h in (f, g):
                _drop_changes(rec, str(h.qualifiers["label"][0]))
                _free_children(rec, str(h.qualifiers["label"][0]))
            rec.features = [h for h in rec.features if h is not g]
            _set_span(f, min(s, x) - 1, max(e, y), n)
            c = cards[slug_of(f)]
            rename(rec, f, f"{c.get('name', slug_of(f))} ({u[0]}-{v[1]})")


def whole_inside_piece(rec, cards: dict, seqs: dict) -> None:
    """A piece of one protein that holds the whole of another part, over half of its length: the whole part names it.
    TetR in rtTA gives way to another protein, and its VP16 domain stays."""
    n = len(rec.seq)
    prots = [(s, q) for s, v in seqs.items() if len(q := (v[1] or "").rstrip("*")) >= 40 and cards.get(s, {}).get("coding")]
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        span = piece_range(raw)
        if not span or not cards.get(slug, {}).get("coding") or f.location.strand not in (1, -1) or f.location.parts[1:]:
            continue
        lead = (1 - span[0]) % 3
        dna = f.extract(rec.seq)[lead:]
        got = str(dna[:len(dna) // 3 * 3].translate())
        inside = [(len(q), s) for s, q in prots if s != slug and len(q) < len(got) <= 2 * len(q) and q in got]
        if not inside:
            continue
        size, new = max(inside)
        at = lead + 3 * got.index(dict(prots)[new])
        lo, hi = bounds(f, n)
        lo, hi = (lo - 1 + at, lo - 1 + at + 3 * size) if f.location.strand == 1 else (hi - at - 3 * size, hi - at)
        _drop_changes(rec, raw)
        _free_children(rec, raw)
        rec.features = [g for g in rec.features if g is f or slug_of(g) != new or not _overlap(f, g)]
        _set_span(f, lo, hi, n)
        f.qualifiers["db_xref"] = [PART_IRI + new]
        for k in ("note", "synonym", "citation", "truncated", "split"):
            f.qualifiers.pop(k, None)
        f.type = "CDS"
        rename(rec, f, cards[new].get("name", new))


def _free_children(rec, raw: str) -> None:
    """Sub-features that are parts themselves stay on the map without their parent; the rest go with it."""
    kids = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
    rec.features = [g for g in rec.features if not any(g is k for k in kids) or slug_of(g)]
    for g in kids:
        g.qualifiers.pop("parent", None)


def drop_inner_relatives(rec, cards: dict) -> None:
    """A protein with changes inside a larger catalog protein that is here unchanged is that
    protein's own domain: the calmodulin of GCaMP is told by GCaMP."""
    parts = top_parts(rec)
    for f in parts:
        raw = str(f.qualifiers["label"][0])
        if not cards.get(slug_of(f), {}).get("coding") or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\]", raw) or _size(f) < 150:
            continue
        if any(g is not f and g.location.strand == f.location.strand and slug_of(g) != slug_of(f) and cards.get(slug_of(g), {}).get("coding")
               and str(g.qualifiers["label"][0]) == cards[slug_of(g)].get("name") and _size(g) > 1.2 * _size(f) and _overlap(f, g) >= 0.98 * _size(f) for g in parts):
            rec.features = [x for x in rec.features if x is not f and raw not in map(str, x.qualifiers.get("parent", []))]


def not_split(rec, cards: dict) -> None:
    """Half of a split TEV protease, when the protease itself is here and goes on behind it: nothing is split."""
    for f in [f for f in rec.features if slug_of(f) in ("split_TEV_N", "split_TEV_C")]:
        whole = next((g for g in rec.features if slug_of(g).startswith("TEV_protease") and g.location.strand == f.location.strand
                      and _overlap(f, g) >= 0.98 * _size(f) and _size(g) >= _size(f) + 60), None)
        if whole is None:
            continue
        half, name = cards[slug_of(f)].get("name", ""), cards[slug_of(whole)].get("name", "")
        for g in rec.features:
            for k in ("label", "parent"):
                g.qualifiers[k] = [re.sub(rf"(?<![^-])(\[\d+ aa\]-)?{re.escape(half)}(-\[\d+ aa\])?(?![^-])", name, str(x)) if g is not f and "-" + half in "-" + str(x) and str(x) != half else x
                                   for x in g.qualifiers.get(k, [])]
                if not g.qualifiers[k]:
                    del g.qualifiers[k]
        raw = str(f.qualifiers["label"][0])
        rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]


def chance_sites(rec, cards: dict) -> None:
    """A binding site of 30 bases or less with three or more changed, or some missing or extra, inside an open reading frame of 300 codons and with no
    promoter or other site within 100 bases, is chance."""
    n, ring = len(rec.seq), rec.seq + rec.seq
    tops = top_parts(rec)
    for f in tops:
        raw = str(f.qualifiers["label"][0])
        m = re.search(r"[(\[](\d+) changes[)\]]", raw)
        if f.type != "protein_bind" or _size(f) > 30 or n < 1200 or not (m and int(m[1]) >= 3 or re.search(r"\dins[ACGT]|Δ\d", raw)):
            continue
        s, e = bounds(f, n)
        if any(g is not f and (g.type in ("protein_bind", "promoter") or cards.get(slug_of(g), {}).get("feature_type") == "promoter") and _overlap_span(g, s - 100, e + 100, n) for g in tops):
            continue
        around = ring[(s - 460) % n:(s - 460) % n + 919]
        if any("*" not in _translate(rec, str(x)[k:]) for x in (around, around.reverse_complement()) for k in range(3)):
            rec.features = [g for g in rec.features if g is not f]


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


def natural_kin(rec, cards: dict, seqs: dict, finds: list[dict]) -> None:
    """A relative of an engineered protein that has none of its changes is a form of the natural protein
    (a sensor built on the M3 receptor is no DREADD): what is said of it says so."""
    text = None
    for x in finds:
        c, q = cards.get(x.get("slug"), {}), (seqs.get(x.get("slug")) or ("", ""))[1].rstrip("*")
        if not c.get("marks") or not q or not x["title"].startswith(("A relative of", "Matches part of")):
            continue
        if x["title"].startswith("Matches part of"):       # only in the piece itself: a whole copy may be here too
            own = rec.seq[x["start"] - 1:x["end"]] if x["start"] <= x["end"] else rec.seq[x["start"] - 1:] + rec.seq[:x["end"]]
            here = " ".join(_translate(rec, str(s[k:])) for s in (own, own.reverse_complement()) for k in range(3))
        elif text is None:
            ring = rec.seq + rec.seq[:3000]
            text = " ".join(_translate(rec, str(s[k:])) for s in (ring, ring.reverse_complement()) for k in range(3))
        around = lambda at, r: q[max(0, at - 6):at - 1] + r + q[at:at + 5]
        if not x["title"].startswith("Matches part of"):
            here = text
        if all(around(at, old) in here and around(at, new) not in here for at, old, new in c["marks"]):
            made = _join([f"{old}{at}{new}" for at, old, new in c["marks"]][:6])
            x["text"] += f" The changes that make the engineered protein ({made}) are not here: at those places it has the natural residues."
            if x["title"].startswith("A relative of"):
                x["title"] = f"Related to {_names(c, x['slug'])}, without its changes"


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
