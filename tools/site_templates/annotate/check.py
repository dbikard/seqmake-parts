"""The last look before the page speaks: what the labels say is read again from the
sequence, and the label follows the sequence.

The engine finds a part by its likeness; this module compares the bases or residues one
by one, once the parts have their places and names. It draws what the visitor's own file
proves (a gene in exons whose joined sequence is a catalog protein), counts the changes,
and takes the name off a stretch that fits another part better.
"""
from __future__ import annotations

import re

from seqmake.annotate.label_format import change_tokens, piece_range

from record import (
    PART_IRI, _drop_changes, _is_whole, _overlap, _set_span, _size, followed, bounds, is_piece_of_part, own_label, rename,
    slug_of, top_parts)
from findings import missing_ends
from record import edits


def _dna(seqs: dict, slug: str) -> str:
    return (seqs.get(slug) or ("",))[0].partition("|")[0].upper()


def _protein(seqs: dict, slug: str) -> str:
    return (seqs.get(slug) or ("", ""))[1].rstrip("*")


def _plain(raw: str) -> str:
    """The label without its number and without the changes it lists."""
    raw = re.sub(r"_\d+$", "", raw)
    m = re.fullmatch(r"(.+?) [\[(](?:\d+ changes|[^()\[\]]*\d[^()\[\]]*)[\])]", raw)
    return m[1] if m and any(change_tokens(raw)[1:]) else raw


def genes_of_the_file(rec, own: list, cards: dict, seqs: dict) -> list[dict]:
    """A coding sequence that the visitor's file writes in exons, and that joined is a catalog protein."""
    n, out = len(rec.seq), []
    by_protein = {_protein(seqs, s): s for s in seqs if len(_protein(seqs, s)) >= 60 and cards.get(s, {}).get("coding")}
    for f in own:
        if f.type != "CDS" or f.location is None or len(f.location.parts) < 2 or f.location.strand not in (1, -1):
            continue
        starts = [int(p.start) for p in f.location.parts]
        if starts != sorted(starts, reverse=f.location.strand == -1):
            continue                    # over the origin of a circular file
        parts = sorted((int(p.start), int(p.end)) for p in f.location.parts)
        if any(b[0] - a[1] < 30 for a, b in zip(parts, parts[1:])) or _size(f) % 3:
            continue                    # over the origin of the file, or a frameshift written as a join
        slug = by_protein.get(str(f.extract(rec.seq).translate()).rstrip("*"))
        if not slug:
            continue
        lo, hi, c = parts[0][0], parts[-1][1], cards[slug]
        mine = [g for g in top_parts(rec) if g.location.strand == f.location.strand and cards.get(slug_of(g), {}).get("coding")
                and bounds(g, n)[0] > lo - 3 and bounds(g, n)[1] <= hi + 3 and bounds(g, n)[0] <= bounds(g, n)[1]]
        if not mine or any("with introns" in str(g.qualifiers["label"][0]) for g in mine):
            continue
        g = max(mine, key=_size)
        gone = {str(x.qualifiers["label"][0]) for x in mine if x is not g}
        rec.features = [x for x in rec.features if not any(x is y for y in mine if y is not g) and not gone & set(map(str, x.qualifiers.get("parent", [])))]
        _drop_changes(rec, str(g.qualifiers["label"][0]))
        _is_whole(g)
        _set_span(g, lo, hi, n)
        g.type = "gene"
        g.qualifiers["db_xref"] = [PART_IRI + slug]
        rename(rec, g, f"{c.get('name', slug)} (with introns)")
        k = len(parts) - 1
        common = c.get("common") or c.get("name", slug)
        out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": slug, "start": lo + 1, "end": hi, "score": 50,
                    "title": f"{common} with {k} intron{'s' if k > 1 else ''}",
                    "text": f"Your file writes it in {k + 1} exons. Joined, they encode the catalog's protein exactly."})
    return out


def long_stretches(rec, cards: dict, seqs: dict) -> None:
    """An origin with repeats inside may be found as crumbs. Its longest exact stretches are looked for."""
    n = len(rec.seq)
    ring = str(rec.seq).upper()
    ring += ring[:1500] if rec.annotations.get("topology") == "circular" else ""
    slugs = {slug_of(f) for f in top_parts(rec) if f.type != "CDS" and is_piece_of_part(f, cards)
             and cards.get(slug_of(f), {}).get("feature_type") == "rep_origin"}
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    for slug in slugs:
        q = _dna(seqs, slug)
        crumbs = [f for f in top_parts(rec) if slug_of(f) == slug]
        if not 100 <= len(q) <= 1500 or any(not is_piece_of_part(f, cards) for f in crumbs):
            continue
        found = []
        for st, part in ((1, q), (-1, str(Seq(q).reverse_complement()))):
            for i in range(0, len(part) - 40, 40):
                at = ring.find(part[i:i + 40])
                while 0 <= at < n:
                    a, b, x, y = at, at + 40, i, i + 40
                    while a > 0 and x > 0 and ring[a - 1] == part[x - 1]:
                        a, x = a - 1, x - 1
                    while b < len(ring) and y < len(part) and ring[b] == part[y]:
                        b, y = b + 1, y + 1
                    lo, hi = (x + 1, y) if st == 1 else (len(q) - y + 1, len(q) - x)
                    found.append((b - a, a, b, st, lo, hi))
                    at = ring.find(part[i:i + 40], at + 1)
        kept = []
        for r in sorted(set(found), reverse=True):
            if r[0] >= 0.5 * len(q) and all(r[2] <= k[1] or r[1] >= k[2] for k in kept):
                kept.append(r)
        if not kept or kept[0][0] < 1.5 * max(map(_size, crumbs)):
            continue
        gone = {str(f.qualifiers["label"][0]) for f in crumbs}
        rec.features = [f for f in rec.features if not any(f is c for c in crumbs) and not gone & set(map(str, f.qualifiers.get("parent", [])))]
        name = cards[slug].get("name", slug)
        for i, (_, a, b, st, lo, hi) in enumerate(sorted(kept, key=lambda r: r[1]), 1):
            g = SeqFeature(SimpleLocation(0, 1, st), type="misc_feature")
            _set_span(g, a, b, n)
            g.qualifiers = {"label": [f"{name} ({lo}-{hi})" + (f"_{i}" if len(kept) > 1 else "")], "db_xref": [PART_IRI + slug], "truncated": ["yes"]}
            rec.features.append(g)


def fits_better(rec, cards: dict, seqs: dict) -> None:
    """A part drawn without its end may lack just the bases that set it apart: lacUV5 without its -10 is
    the lac promoter. The part that goes on fitting on both sides gives the name."""
    n = len(rec.seq)
    ring = rec.seq + rec.seq + rec.seq
    for f in top_parts(rec):
        slug, c = slug_of(f), cards.get(slug_of(f), {})
        q, st = _dna(seqs, slug), f.location.strand
        if c.get("coding") or is_piece_of_part(f, cards) or not q or st not in (1, -1) or not 18 <= _size(f) < len(q) or _size(f) > 400:
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        here = str(f.extract(rec.seq)).upper()
        wide = ring[n + s - 1 - 60:n + e + 60]
        wide = str(wide if st == 1 else wide.reverse_complement()).upper()

        def reach(p):
            i = p.find(here)
            if i < 0:
                return None
            a, b = 0, 0
            while a < min(60, i) and p[i - 1 - a] == wide[59 - a]:
                a += 1
            while b < min(60, len(p) - i - len(here)) and p[i + len(here) + b] == wide[60 + len(here) + b]:
                b += 1
            return a + b, a, b, i
        mine = reach(q)
        if mine is None:
            continue
        others = [(r, o) for o in seqs if o != slug and cards.get(o, {}).get("feature_type") == c.get("feature_type")
                  and (r := reach(_dna(seqs, o)))]
        if not others:
            continue
        (gain, a, b, i), new = max(others, key=lambda x: (x[0][0], -len(_dna(seqs, x[1]))))
        if gain <= mine[0]:
            continue
        if any(g is not f and slug_of(g) == new and _overlap(f, g) >= 0.5 * _size(f) for g in rec.features if g.location is not None):
            continue                    # drawn there already
        name, size = cards[new].get("name", new), len(_dna(seqs, new))
        lo, hi = i - a + 1, i + len(here) + b
        if hi - lo + 1 < 0.6 * size and _size(f) >= 0.9 * len(q):
            continue                    # one element of a longer part (the beta-actin promoter in CBh) keeps its own name
        _set_span(f, s - 1 - (a if st == 1 else b), e + (b if st == 1 else a), n)
        f.qualifiers["db_xref"] = [PART_IRI + new]
        whole = hi - lo + 1 == size
        f.type = cards[new].get("feature_type") or f.type if whole else "misc_feature"
        if whole:
            for k in ("truncated", "partial_match", "truncated_original_type"):
                f.qualifiers.pop(k, None)
        rename(rec, f, name if whole else f"{name} ({lo}-{hi})")


def _all_of_it(rec, f, q: str, span, n: int) -> bool:
    """Stretch a piece that lacks only a tenth of the protein to all of it, when all of it is read there."""
    s, e = bounds(f, n)
    if s > e or span[0] % 3 != 1 or span[1] - span[0] + 1 < 2.7 * len(q):
        return False
    left, right = span[0] - 1, 3 * len(q) - span[1]
    lo, hi = (s - 1 - left, e + right) if f.location.strand == 1 else (s - 1 - right, e + left)
    if right < 0 or lo < 0 or hi > n:
        return False
    bit = rec.seq[lo:hi]
    got = str((bit if f.location.strand == 1 else bit.reverse_complement()).translate())
    ends = range(0, left // 3), range(len(q) - right // 3, len(q))
    if "*" in got or any(len(r) > 1 and sum(got[i] == q[i] for i in r) < 0.5 * len(r) for r in ends):
        return False
    _set_span(f, lo, hi, n)
    return True


def _goes_on(rec, f, n: int) -> bool:
    """No stop codon right behind the feature, in its frame."""
    if _size(f) % 3 or str(f.extract(rec.seq)[-3:]).upper() in ("TAA", "TAG", "TGA"):
        return False
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq
    after = ring[e:e + 3] if f.location.strand == 1 else ring[(s - 4) % n:(s - 4) % n + 3].reverse_complement()
    return str(after).upper() not in ("TAA", "TAG", "TGA")


def _cut_tail(rec, f, got: str, q: str, n: int, cards: dict) -> bool:
    """The end of the gene is replaced by other sequence: it is drawn as far as it is that gene."""
    off = [i for i in range(len(got)) if got[i] != q[i]]
    best = None
    for i in off:
        rest = [j for j in off if j >= i]
        if len(got) - i <= 40 and len(rest) >= 5 and len(rest) >= 0.7 * (len(got) - i):
            best = i
            break
    if best is None or len(q) - best <= 14 or best < 30 or len([j for j in off if j < best]) > 0.05 * best:
        return False
    raw, slug = str(f.qualifiers["label"][0]), slug_of(f)
    s, e = bounds(f, n)
    lo, hi = (s - 1, s - 1 + 3 * best) if f.location.strand == 1 else (e - 3 * best, e)
    if s > e:
        return False
    _set_span(f, lo, hi, n)
    _drop_changes(rec, raw)
    f.type = "misc_feature"
    f.qualifiers["truncated"] = ["yes"]
    rename(rec, f, f"{cards[slug].get('name', slug)} (1-{3 * best})")
    return True


def closest_form(rec, cards: dict, seqs: dict) -> None:
    """A promoter drawn with changes may be a changed copy of a relative: the lacUV5 of pJET has two
    changes in its operator, and is no lac promoter with four."""
    for f in list(top_parts(rec)):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), _dna(seqs, slug)
        if c.get("feature_type") != "promoter" or not q or len(q) > 400 or piece_range(raw) or not re.search(r"\(.+\)$", raw) \
                or f.location.strand not in (1, -1) or _size(f) != len(q):
            continue
        here = str(f.extract(rec.seq)).upper()
        off = lambda p: sum(x != y for x, y in zip(here, p))
        mine = min(off(q), edits(here, q))      # one base put in moves all the others, and is one change
        # a shorter relative that is here to the letter, over two or more of the changes
        core = next((o for o in seqs if o != slug and cards.get(o, {}).get("feature_type") == "promoter" and 25 <= len(p := _dna(seqs, o)) < len(q)
                     and (at := here.find(p)) >= 0 and sum(x != y for x, y in zip(p, q[at:at + len(p)])) >= 2), "")
        if core and mine > 2:
            at, size = here.find(_dna(seqs, core)), len(_dna(seqs, core))
            s, e = bounds(f, len(rec.seq))
            if s <= e:
                _drop_changes(rec, raw)
                _set_span(f, *((s - 1 + at, s - 1 + at + size) if f.location.strand == 1 else (e - at - size, e - at)), len(rec.seq))
                f.qualifiers["db_xref"] = [PART_IRI + core]
                rename(rec, f, cards[core].get("name", core))
                continue
        rest = sorted((off(p), o) for o in seqs if o != slug and cards.get(o, {}).get("feature_type") == "promoter" and len(p := _dna(seqs, o)) == len(q))
        if mine < 2 or not rest or rest[0][0] >= mine or rest[0][0] > 0.1 * len(q):
            continue
        new, name = rest[0][1], cards[rest[0][1]].get("name", rest[0][1])
        true = [f"{x.lower()}{i}{y.lower()}" for i, (x, y) in enumerate(zip(_dna(seqs, new), here), 1) if x != y]
        _drop_changes(rec, raw)
        f.qualifiers["db_xref"] = [PART_IRI + new]
        rename(rec, f, name + ("" if not true else f" ({', '.join(true)})" if len(true) <= 5 else f" ({len(true)} changes)"))


def recount(rec, cards: dict, seqs: dict) -> None:
    """The changes in a label are those a comparison finds, all of them."""
    n = len(rec.seq)
    for f in list(top_parts(rec)):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        if f.location.strand not in (1, -1) or re.search(r"intron|interrupted|broken|codon|another form|split|\dx", raw) or c.get("mcs"):
            continue
        span, q = piece_range(raw), _protein(seqs, slug)
        if c.get("coding") and q:
            if span and len(q) >= 40 and _all_of_it(rec, f, q, span, n):
                f.type = c.get("feature_type") or f.type
                for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
                    f.qualifiers.pop(k, None)
                raw = rename(rec, f, c.get("name", slug))
            elif span:
                continue
            got = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
            if "*" not in got and not span and 0 <= len(q) - len(got) <= 15 and _plain(raw) == c.get("name", slug) and _cut_tail(rec, f, got, q, n, cards):
                continue
            if "*" not in got and not span and len(got) >= 50 and 0.05 * len(q) <= len(q) - len(got) <= 0.2 * len(q) and _plain(raw) == c.get("name", slug):
                off, d = min((sum(x != y for x, y in zip(got[1:], q[d + 1:])), d) for d in range(len(q) - len(got) + 1))
                if off <= 0.05 * len(got):          # drawn as the whole protein, though an end is missing
                    f.type = "misc_feature"
                    f.qualifiers["truncated"] = ["yes"]
                    _drop_changes(rec, raw)
                    rename(rec, f, f"{c.get('name', slug)} ({3 * d + 1}-{3 * (d + len(got))})")
                    continue
            if len(got) != len(q) or "*" in got or not span and _plain(raw) != c.get("name", slug):
                continue                # a relative with a name of its own is compared where it gets it
            # without a start codon, and unlike the part from the second residue on: the beginning is not here
            lead = next((i for i in range(1, len(q)) if q[i] == got[i]), len(q))
            if lead >= 4 and len(q) >= 40 and q[0] == "M" and str(f.extract(rec.seq)[:3]).upper() != "ATG" and not span:
                # one chance match in a foreign stretch is not the beginning
                lead = next((i for i in range(lead, min(len(q) - 8, lead + 40)) if q[i] == got[i] and sum(x == y for x, y in zip(q[i:i + 8], got[i:i + 8])) >= 7), lead)
                _drop_changes(rec, raw)
                minus, (s, e) = f.location.strand == -1, bounds(f, n)
                if s <= e:
                    _set_span(f, s - 1 + (0 if minus else 3 * lead), e - (3 * lead if minus else 0), n)
                f.type = "misc_feature"
                f.qualifiers["truncated"] = ["yes"]
                rename(rec, f, f"{c.get('name', slug)} ({3 * lead + 1}-{3 * len(q)})")
                continue
            starts = str(f.extract(rec.seq)[:3]).upper() in ("ATG", "GTG", "TTG", "CTG")
            true = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y and (i > 1 or len(q) >= 40 and q[0] != "M") and y != "X"]
            # without a start codon its first residues belong to the joint too
            while true and not starts and q[0] == "M" and int(true[0][1:-1]) <= 4 and all(got[k] != q[k] for k in range(1, int(true[0][1:-1]))):
                true.pop(0)
            # the last residue before another protein or a linker belongs to the joint
            if true and int(true[-1][1:-1]) == len(q) and _goes_on(rec, f, n) and (followed(rec, f, cards) or len(true) < 2 or int(true[-2][1:-1]) != len(q) - 1):
                last = len(q)
                while true and int(true[-1][1:-1]) == last and last > (len(q) - 6 if followed(rec, f, cards) else len(q) - 1):
                    true.pop()
                    last -= 1
            said = change_tokens(re.sub(r"_\d+$", "", raw))
            count = re.search(r"\[(\d+) (?:changes|mutations)\]", raw)
            if (int(count[1]) if count else sorted(said[2])) == (len(true) if count else sorted(true)) or any("start" in t for t in said[2]):
                continue
            _drop_changes(rec, raw)
            rename(rec, f, _plain(raw) + (f" [{', '.join(true)}]" if 0 < len(true) <= 5 else f" [{len(true)} changes]" if true else ""))
            continue
        d = _dna(seqs, slug)
        # an alignment carried past a gap for a few chance bases: the copy ends at the gap
        toks = change_tokens(re.sub(r"_\d+$", "", raw))[1]
        if d and toks and not c.get("coding") and f.location.strand in (1, -1) and (m := re.fullmatch(r"Δ(\d+)(?:-(\d+))?", toks[-1])):
            left = len(d) - int(m[2] or m[1])       # of the part, behind the gap
            moved = sum(int(x[2] or x[1]) - int(x[1]) + 1 for t in toks[:-1] if (x := re.fullmatch(r"Δ(\d+)(?:-(\d+))?", t)))
            first = span[0] if span else 1
            cut = _size(f) - (int(m[1]) - first - moved)    # of the copy, behind it
            s, e = bounds(f, n)
            if left >= 12 and 0 < cut < 8 and not any("ins" in t for t in toks) and s <= e:
                _drop_changes(rec, raw)
                _set_span(f, *((s - 1, e - cut) if f.location.strand == 1 else (s - 1 + cut, e)), n)
                raw = rename(rec, f, f"{c.get('name', slug)}" + (f" ({first}-{int(m[1]) - 1})" if span else "") + (f" ({', '.join(toks[:-1])})" if toks[:-1] else ""))
        count = re.search(r"\((\d+) changes\)", raw)
        if span or c.get("coding") or not d or not count or len(d) > 3000:
            continue
        here = str(f.extract(rec.seq)).upper()
        gone = dict(missing_ends(here, d))          # told on their own, not counted
        k = edits(here, d[gone.get("first", 0):len(d) - gone.get("last", 0)])
        # an alignment that stops before a change next to the end leaves out bases that are here
        s, e = bounds(f, n)
        size, short = len(here), len(d) - len(here)
        if 0 < short <= 10 and not gone:
            for x in range(short + 1):
                lo, hi = (s - 1 - x, s - 1 + size + short - x) if f.location.strand == 1 else (s - 1 - short + x, s - 1 + size + x)
                if rec.annotations.get("topology") != "circular" and (lo < 0 or hi > n):
                    continue
                old = f.location
                _set_span(f, lo, hi, n)
                j = edits(str(f.extract(rec.seq)).upper(), d)
                if j < k:
                    k = j
                else:
                    f.location = old
        if k != int(count[1]) and k > 5:
            rename(rec, f, f"{_plain(raw)} ({k} changes)")


def open_fronts(rec, cards: dict, seqs: dict) -> None:
    """The engine draws a protein without its first residues as a piece. One that is read from a start
    codon further up in the same frame is no piece: it is drawn whole, and its beginning is told."""
    n, ring = len(rec.seq), rec.seq + rec.seq + rec.seq
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q, span = cards.get(slug, {}), _protein(seqs, slug), piece_range(raw)
        if not span or not c.get("coding") or len(q) < 60 or f.location.strand not in (1, -1) or span[0] % 3 != 1 or len(f.location.parts) > 1:
            continue
        lost = span[0] // 3
        if not 1 <= lost <= min(40, len(q) // 10) or span[1] < 3 * len(q) - 2 or _size(f) != span[1] - span[0] + 1:
            continue
        s, e = bounds(f, n)
        plus, reach = f.location.strand == 1, min(6000, n - _size(f)) // 3 * 3
        far = ring[n + s - 1 - reach:n + s - 1] if plus else ring[n + e:n + e + reach].reverse_complement()
        lead = str(far.translate()).rpartition("*")[2]
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        if "*" in got or got[0] == "M" or "M" not in lead:
            continue
        if q[0] != "M" and lost == 1:   # one changed first residue is a change (the C1A of an intein)
            continue
        behind = ring[n + e:n + e + reach] if plus else ring[n + s - 1 - reach:n + s - 1].reverse_complement()
        if lost >= 6 and any(q[1:lost] in str(x[k:len(x) - (len(x) - k) % 3].translate()) for x in (behind, far) for k in range(3)):
            continue                    # its first residues are here, elsewhere: in pieces, or circularly permuted
        _is_whole(f)
        if lead[-1] == "M":             # the start codon stands right in front
            _set_span(f, s - 1 - 3 * plus, e + 3 * (not plus), n)
            s, e = bounds(f, n)
            rec.annotations.setdefault("starts", {})[slug, e if plus else s] = ("M" + got[:3], q[:lost + 3])
        rename(rec, f, re.sub(r" \(\d+-\d+\)", "", raw, count=1))


def begins_later(rec, cards: dict, seqs: dict) -> None:
    """A protein that has another start codon in the place of its first few residues is whole, not a piece
    (TagBFP begins MSELIKEN where mTagBFP2 has MVSKGEELIKEN)."""
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q, span = cards.get(slug, {}), _protein(seqs, slug), piece_range(raw)
        if not span or not c.get("coding") or len(q) < 100 or not 1 < span[0] <= 25 or span[0] % 3 != 1 or span[1] < 3 * len(q) - 2 or len(f.location.parts) > 1 or _size(f) != span[1] - span[0] + 1:
            continue
        dna, p = str(f.extract(rec.seq)).upper(), span[0] // 3
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[p:], got), p + 1) if x != y]
        if dna[:3] != "ATG" or "*" in got or len(diff) > 6 or q[0] != "M":
            continue
        # the residues next to the new start are its beginning, the others are changes
        late = max([int(t[1:-1]) for t in diff if int(t[1:-1]) <= p + 6], default=p + 1)
        diff = [t for t in diff if int(t[1:-1]) > late]
        _is_whole(f)
        _drop_changes(rec, raw)
        rename(rec, f, c.get("name", slug) + (f" [{', '.join(diff)}]" if diff else ""))
        s, e = bounds(f, len(rec.seq))
        rec.annotations["starts"][slug, e if f.location.strand == 1 else s] = (got[:late - p + 3], q[:late + 3])


def own_starts(rec, cards: dict, seqs: dict) -> None:
    """A protein read here whose start codon is a few codons off: a residue lost or gained
    behind the first one. The feature is drawn from its real start, and how it starts is told."""
    n = len(rec.seq)
    ring = rec.seq + rec.seq + rec.seq
    told = rec.annotations.setdefault("starts", {})
    begins_later(rec, cards, seqs)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), _protein(seqs, slug)
        if not c.get("coding") or len(q) < 60 or q[0] != "M" or piece_range(raw) or _plain(raw) != c.get("name", slug) or len(f.location.parts) > 1:
            continue
        got = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate())
        s, e = bounds(f, n)
        plus = f.location.strand == 1
        far = ring[n + s - 1 - 180:n + s - 1] if plus else ring[n + e:n + e + 180].reverse_complement()
        lead = str(far.translate()).rpartition("*")[2]
        # every ATG in front that opens the same frame; one right behind a ribosome binding site is the start
        fronts = [len(lead) - i for i, x in enumerate(lead) if x == "M"]
        ribo = [((s - 1 - bounds(g, n)[1]) if plus else (bounds(g, n)[0] - 1 - e)) % n for g in top_parts(rec)
                if g.location.strand == f.location.strand and cards.get(slug_of(g), {}).get("feature_type") == "RBS"]
        real = next((k for k in sorted(fronts, reverse=True) if k > 6 and any(-3 <= r - 3 * k <= 15 for r in ribo)), 0)
        # a tag in between: that is a tagged protein, not one with another beginning
        if real and any(g is not f and g.location.strand == f.location.strand and cards.get(slug_of(g), {}).get("coding")
                        and 0 <= (((s - 1 - bounds(g, n)[1]) if plus else (bounds(g, n)[0] - 1 - e)) % n) < 3 * real for g in top_parts(rec)):
            real = 0
        room = real or 6
        up = ring[n + s - 1 - 3 * room:n + s - 1] if plus else ring[n + e:n + e + 3 * room].reverse_complement()
        long = str(up.translate()) + got[:60]
        # its own start codon: the ATG the feature has, else one within six codons, the one that
        # makes it most like the part first. EGFP's second codon is GTG: that is no start
        options = [0] if real else [6] if str(f.extract(rec.seq)[:3]).upper() == "ATG" else [i for i in range(13) if long[i] == "M" and "*" not in long[i:]]
        best = None
        for at in options:
            read = "M" + long[at + 1:]
            off, shift = min((sum(x != y for x, y in zip(q[10:30], read[10 + d:30 + d])), abs(d), d) for d in range(-7, 8 if not real else real + 8))[::2]
            if off <= 3 and (best is None or (abs(shift), abs(at - room)) < best[0]):
                best = (abs(shift), abs(at - room)), at, read, shift
        if best is None or not best[3]:
            continue
        if not real and any(k > 6 - best[1] for k in fronts):
            continue                    # another ATG opens the same frame further ahead: which one is used is not known
        # joined to a protein in front: its first residues are that joint
        if any(g is not f and g.location.strand == f.location.strand and cards.get(slug_of(g), {}).get("coding") and _size(g) >= 60
               and 0 <= (gap := ((s - 1 - bounds(g, n)[1]) if plus else (bounds(g, n)[0] - 1 - e)) % n) <= 60 and gap % 3 == 0 for g in top_parts(rec)):
            continue
        ahead = ring[n + s - 1 - 240:n + s - 1] if plus else ring[n + e:n + e + 240].reverse_complement()
        if "*" not in str(ahead.translate()):
            continue
        _, at, read, shift = best
        here, there = read[:6 + max(shift, 0)], q[:6 + max(-shift, 0)]
        while len(here) > 4 and len(there) > 4 and here[-2:] == there[-2:]:
            here, there = here[:-1], there[:-1]
        down = max(-shift, 0)
        move = 3 * (at - room)
        # a chance ATG in a type IIS cloning site that is cut away when the gene is cloned
        head = str(up[3 * at:] + f.extract(rec.seq)[:6]).upper()
        if any((x in head or y in head) and sum(str(ring[:n + 5]).upper().count(z) for z in (x, y)) >= 2
               for x, y in (("GAAGAC", "GTCTTC"), ("GGTCTC", "GAGACC"), ("CGTCTC", "GAGACG"), ("GCTCTTC", "GAAGAGC"))):
            continue
        x, y = (s - 1 + move, e) if plus else (s - 1, e - move)
        if s > e or x < 0 or y > n:
            continue
        if any(change_tokens(re.sub(r"_\d+$", "", raw))[1:]):       # the start is told as such, the rest as changes
            full = "M" + (str(up.translate()) + got.rstrip("*"))[at + 1:]
            keep = [f"{q[i]}{i + 1}{full[i + shift]}" for i in range(len(there), min(len(q), len(full) - shift)) if full[i + shift] not in (q[i], "X")]
            _drop_changes(rec, raw)
            rename(rec, f, _plain(raw) + ("" if not keep else f" [{', '.join(keep)}]" if len(keep) <= 5 else f" [{len(keep)} changes]"))
        _set_span(f, x, y, n)
        told[(slug, y if plus else x + 1)] = (here, there)


def short_tails(rec, cards: dict, seqs: dict) -> None:
    """How many residues of a protein's end are not here, three or more, though it is drawn whole."""
    n = len(rec.seq)
    told = rec.annotations.setdefault("tails", {})
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), _protein(seqs, slug)
        other = re.sub(r"_\d+$", "", raw) == f"{c.get('name', slug)} [another form]"
        if not c.get("coding") or len(q) < 60 or piece_range(raw) or not other and _plain(raw) != c.get("name", slug) or re.search("intron|interrupted|broken", raw):
            continue
        got = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
        stop = got.find("*")
        if other and stop >= 0.8 * len(q) and got[1:stop] == q[1:stop]:      # drawn on behind its stop codon
            s, e = bounds(f, n)
            if s < e:
                cut = _size(f) - 3 * (stop + 1)
                _set_span(f, *((s - 1, e - cut) if f.location.strand == 1 else (s - 1 + cut, e)), n)
                got = got[:stop]
        if "*" in got or len(got) < 40:
            continue
        off, k = min((sum(x != y for x, y in zip(got[-20:], q[len(q) - k - 20:len(q) - k])), k) for k in range(0, min(40, len(q) - 40)))
        if other:                       # the same protein, only shorter, has its plain name
            if k < 3 or len(got) != len(q) - k or got[1:] != q[1:len(q) - k]:
                continue
            raw = rename(rec, f, c.get("name", slug))
        if off <= 4 and k >= 3:
            s, e = bounds(f, n)
            told[(slug, s, e)] = k


def drop_other_forms(rec, cards: dict) -> None:
    """A piece of one form of an element, on the bases of another form that is here whole
    (the long 35S promoter under the enhanced one), says nothing more."""
    base = lambda f: str(cards.get(slug_of(f), {}).get("name", "")).partition(" (")[0]
    parts = top_parts(rec)
    whole = [g for g in parts if not is_piece_of_part(g, cards)]
    for f in parts:
        if cards.get(slug_of(f), {}).get("coding") or not is_piece_of_part(f, cards) or not base(f):
            continue
        if any(slug_of(g) != slug_of(f) and (base(g) == base(f) or slug_of(f).startswith("lambda_att") and slug_of(g).startswith("Gateway_att")) and g.location.strand == f.location.strand and _overlap(f, g) >= 0.6 * _size(f) for g in whole):
            raw = str(f.qualifiers["label"][0])
            rec.features = [x for x in rec.features if x is not f and raw not in map(str, x.qualifiers.get("parent", []))]


def chance_histidines(rec, own: list, cards: dict) -> None:
    """Six histidines outside every gene: a tag has a start codon shortly before it or a stop codon
    shortly behind, and does not lie in a promoter of the file or in a long run of ACC repeats."""
    n = len(rec.seq)
    ring = rec.seq + rec.seq + rec.seq
    stops = ("TAA", "TAG", "TGA")
    genes = [g for g in rec.features if g.location is not None and g.location.strand and g.type in ("CDS", "gene") and _size(g) >= 90]
    for f in top_parts(rec) if n >= 300 else ():
        if slug_of(f) != "6xHis" or any(_overlap(f, g) == _size(f) and g.location.strand == f.location.strand for g in genes):
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        st = f.location.strand
        far = 3 * min(1200, (n - 100) // 3)
        text = ring[n + s - 1 - far:n + e + 60] if st == 1 else ring[n + s - 1 - 60:n + e + far].reverse_complement()
        text = str(text).upper()
        size = _size(f)
        before = [text[far - 3 * i:far + 3 - 3 * i] for i in range(1, far // 3)]
        head = next((i for i, x in enumerate(before) if x in stops), len(before))
        behind = [text[far + size + 3 * i:far + 3 + size + 3 * i] for i in range(20)]
        starts = "ATG" in before[:head]
        ends = any(x in stops for x in behind[:4])
        # deep inside a short frame that holds nothing known, six histidines are a repeat of CAT, no tag
        first = max((i for i, x in enumerate(before[:head]) if x == "ATG"), default=0)
        rest = min(300, n - size)
        rest = str(ring[n + e:n + e + rest] if st == 1 else ring[n + s - 1 - rest:n + s - 1].reverse_complement()).upper()
        on = next((i for i in range(len(rest) // 3) if rest[3 * i:3 * i + 3] in stops), 400)
        if starts and first + on < 90 and first > 10 and not any(
                g is not f and cards.get(slug_of(g), {}).get("coding") and g.location.strand == st and (bounds(g, n)[0] - s) % 3 == 0
                and abs(bounds(g, n)[0] - s) <= 3 * 90 for g in top_parts(rec)):
            starts = False
        in_file = any(g.location is not None and _overlap(f, g) == _size(f) and (
            g.type in ("promoter", "regulatory", "intron", "terminator", "polyA_signal", "rep_origin") or re.search(r"promoter|intron|terminator", own_label(g), re.I)) for g in own)
        x, y = far, far + size          # the whole run of histidines is the tag
        while text[x - 3:x] in ("CAT", "CAC"):
            x -= 3
        while text[y:y + 3] in ("CAT", "CAC"):
            y += 3
        behind = [text[y + 3 * i:y + 3 + 3 * i] for i in range(20)]
        ends = any(z in stops for z in behind[:4])
        around = text[x - 6:x] + text[y:y + 6]
        repeat = sum(around[i:i + 3] in ("CAC", "ACC", "CCA", "CAT", "ATC", "TCA") for i in range(0, 12, 3)) >= 2
        named = any(re.search(r"his", own_label(g), re.I) and _overlap(f, g) >= 0.5 * _size(f) for g in own if g.location is not None)
        # inside a gene of the file, in another frame or on the other strand: LacA is not His-tagged
        inside = [g for g in own if g.type == "CDS" and g.location is not None and len(g.location.parts) == 1 and _size(g) >= 150 and _overlap(f, g) == _size(f)]
        if not named and any(g.location.strand != st or ((bounds(g, n)[0] - s) if st == 1 else (bounds(g, n)[1] - bounds(f, n)[1])) % 3 for g in inside if bounds(g, n)[0] <= bounds(g, n)[1]):
            rec.features.remove(f)
            continue
        if named or not in_file and (starts or ends) and (not repeat or "ATG" in before[:min(head, 12)]):
            continue
        rec.features.remove(f)


def before_naming(rec, own: list, cards: dict, seqs: dict) -> list[dict]:
    long_stretches(rec, cards, seqs)
    fits_better(rec, cards, seqs)
    return genes_of_the_file(rec, own, cards, seqs)


def after_naming(rec, own: list, cards: dict, seqs: dict) -> None:
    closest_form(rec, cards, seqs)
    recount(rec, cards, seqs)
    own_starts(rec, cards, seqs)
    short_tails(rec, cards, seqs)
    drop_other_forms(rec, cards)
    chance_histidines(rec, own, cards)
