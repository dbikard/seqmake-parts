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

from record import PART_IRI, _drop_changes, _is_whole, _overlap, _set_span, _size, bounds, is_piece_of_part, own_label, rename, slug_of, top_parts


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


def _goes_on(rec, f, n: int) -> bool:
    """No stop codon right behind the feature, in its frame."""
    if _size(f) % 3 or str(f.extract(rec.seq)[-3:]).upper() in ("TAA", "TAG", "TGA"):
        return False
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq
    after = ring[e:e + 3] if f.location.strand == 1 else ring[(s - 4) % n:(s - 4) % n + 3].reverse_complement()
    return str(after).upper() not in ("TAA", "TAG", "TGA")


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
    return genes_of_the_file(rec, own, cards, seqs)


def after_naming(rec, own: list, cards: dict, seqs: dict) -> None:
    own_starts(rec, cards, seqs)
    drop_other_forms(rec, cards)
    chance_histidines(rec, own, cards)
