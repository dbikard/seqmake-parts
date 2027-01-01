"""Genes that are not one plain copy: with introns, in two parts, circularly permuted, cut short
or starting elsewhere. The map is corrected and, where it helps, a finding says so."""
from __future__ import annotations

import re

from Bio.Seq import Seq
from seqmake.annotate.label_format import piece_range
from seqmake.annotate.qualifiers import is_minor

from record import (
    PHAGE_GENE, glows, _called, MAX_INTRON_BP, MIN_GAP_BP, PART_IRI, _cells, _join, _names, _overlap, _set_span, _size, _translate, bounds, coverage_mask, is_piece_of_part, rename, slug_of, top_parts)
from naming import colour


def gaps(rec, own=(), least: int = MIN_GAP_BP) -> list[tuple[int, int]]:
    """Stretches of at least MIN_GAP_BP that no catalog feature covers, 0-based
    half-open; on a circular record a gap over the origin has end > n."""
    n = len(rec.seq)
    mask = coverage_mask([f for f in [*rec.features, *own]
                          if f.location is not None and f.type not in ("source", "CDS_unknown")
                          and "fusion" not in f.qualifiers.get("source", [])], n)
    runs, i = [], 0
    while i < n:
        if mask[i]:
            i += 1
            continue
        j = i
        while j < n and not mask[j]:
            j += 1
        runs.append([i, j])
        i = j
    if rec.annotations.get("topology") == "circular" and len(runs) > 1 \
            and runs[0][0] == 0 and runs[-1][1] == n:
        first = runs.pop(0)
        runs[-1][1] = n + first[1]
    return [(a, b) for a, b in runs if b - a >= least]


def split_gene(f, prot: str, rec) -> tuple[int, int] | None:
    """The second exon of a gene whose first exon is ``f``: the rest of the protein, coded
    downstream on the same strand behind an intron that runs GT...AG. (start, end), 1-based."""
    span = piece_range(str(f.qualifiers["label"][0]))
    if not prot or not span or span[0] > 3:
        return None
    n, minus = len(rec.seq), f.location.strand == -1
    lo, hi = bounds(f, n)
    down = "".join(str(rec.seq[i % n]) for i in (range(hi, hi + MAX_INTRON_BP) if not minus else range(lo - 1 - MAX_INTRON_BP, lo - 1)))
    if rec.annotations.get("topology") != "circular":
        down = str(rec.seq[hi:hi + MAX_INTRON_BP]) if not minus else str(rec.seq[max(0, lo - 1 - MAX_INTRON_BP):lo - 1])
    down = (str(rec.seq[:0] + down) if not minus else str((rec.seq[:0] + down).reverse_complement())).upper()
    rest = prot[span[1] // 3 + 1:]      # past the residue the intron may split
    if len(rest) < 10 or "GT" not in down[:12]:
        return None
    for k in range(3):
        read = _translate(rec, down[k:])
        for j in range(len(read) - len(rest) + 1):
            at = k + 3 * j
            if at > 60 and "AG" in down[at - 6:at] \
                    and sum(x != y for x, y in zip(rest, read[j:])) <= len(rest) // 8:
                size = 3 * len(rest)
                a = (hi + at) % n + 1 if not minus else (lo - 1 - at - size) % n + 1
                return a, (a + size - 2) % n + 1
    return None


def first_exon(f, prot: str, rec) -> tuple[int, int, int, int, int] | None:
    """Both exons of a gene whose second one is the piece ``f``: (start and end of the first, start and end
    of the second, residues that are those of ``prot``), 1-based. The first is read upstream on the same strand from
    its start codon, the intron runs GT...AG, and the two joined are one frame as long as the protein's."""
    span, n, st = piece_range(str(f.qualifiers["label"][0])), len(rec.seq), f.location.strand
    q = (prot or "").rstrip("*")
    if not span or len(q) < 60 or not 36 < span[0] < 3 * len(q) * 0.7 or 3 * len(q) - span[1] > 45 or st not in (1, -1) or _size(f) != span[1] - span[0] + 1:
        return None
    s, e = bounds(f, n)
    if s > e:
        return None
    # the strand it is read on, cut so that the piece starts at ``at``
    circular = rec.annotations.get("topology") == "circular"
    ring = rec.seq if st == 1 else rec.seq.reverse_complement()
    at = s - 1 if st == 1 else n - e
    ring, at = (ring + ring, at + n) if circular else (ring, at)
    from_ = max(0, at - MAX_INTRON_BP)
    ring = str(ring[from_:at + 3 * len(q)]).upper()
    at = at - from_ + -(span[0] - 1) % 3
    r = (span[0] + 1) // 3              # residues before the first whole one of the piece
    read = lambda a, b: _translate(rec, ring[a:b])
    while r > 0 and at >= 3:            # the exon goes on before the piece, with a residue changed here and there
        five = read(max(at - 15, at % 3), at)
        if five[-1] != q[r - 1] and sum(x == y for x, y in zip(five[::-1], q[:r][::-1])) < 4 or five[-1] == "*":
            break
        at, r = at - 3, r - 1
    end = at + 3 * (len(q) - r)
    if r < 12 or "*" in read(at, end) or ring[end:end + 3] not in ("TAA", "TAG", "TGA"):
        return None
    for back in range(-6, 10):          # where the second exon starts: right behind an AG
        x = at - back
        if x < 60 or ring[x - 2:x] != "AG":
            continue
        head = 3 * r - back             # bases of the protein in the first exon
        for i in range(max(0, x - MAX_INTRON_BP), x - head - 40):
            if ring[i:i + 3] != "ATG" or ring[i + head:i + head + 2] != "GT":
                continue
            whole = _translate(rec, ring[i:i + head] + ring[x:end])
            one = sum(u == v for u, v in zip(whole[:head // 3], q))
            if "*" in whole or len(whole) != len(q) or one < 0.75 * (head // 3) or whole[1:6] != q[1:6]:
                continue
            shift = from_ - (n if circular else 0)
            place = lambda a, b: ((a + shift) % n + 1, (b + shift - 1) % n + 1) if st == 1 else (n - (b + shift - 1) % n, n - (a + shift) % n)
            return (*place(i, i + head), *place(x, end), sum(u == v for u, v in zip(whole, q)))
    return None


def spliced_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene split by an intron the catalog knows (HygR of plant vectors): the piece drawn
    is one exon. When the rest of the protein is read on the other side of the intron, the
    gene is whole and is drawn from its start to its end."""
    from Bio.SeqFeature import SimpleLocation
    n, out = len(rec.seq), []
    introns = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") == "intron"]
    for f in list(top_parts(rec)):
        slug = slug_of(f)
        c, q = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1]
        if not introns or not q or c.get("feature_type") != "CDS" or not is_piece_of_part(f, cards) or f not in rec.features:
            continue
        q = q.rstrip("*")
        st, (s, e) = f.location.strand, bounds(f, n)
        for g in introns:
            a, b = bounds(g, n)
            if g.location.strand != st or min(b, e) - max(a, s) > 30 or min(abs(a - e), abs(s - b)) > 60:
                continue
            ahead = (a < s) == (st == 1)                    # the intron lies before this exon
            lo, hi = (s, min(n, b + 3 * len(q) + 30)) if b > e else (max(1, a - 3 * len(q) - 30), e)
            if b > e:
                other = (b + 1 - 60, hi)
            else:
                other = (lo, a - 1 + 60)
            piece = rec.seq[max(0, other[0] - 1):other[1]]
            piece = piece if st == 1 else piece.reverse_complement()
            mine = rec.seq[s - 1:e] if st == 1 else rec.seq[s - 1:e].reverse_complement()
            here = max((str(mine[k:len(mine) - (len(mine) - k) % 3].translate()) for k in range(3)),
                       key=lambda x: sum(x[i:i + 8] in q for i in range(0, len(x) - 8, 8)))
            # the drawn piece may run a few residues into the intron
            known = [i for i in range(len(here) - 7) if here[i:i + 8] in q]
            core = here[known[0]:known[-1] + 8] if known else ""
            at = q.find(core)
            if len(core) < 20 or at < 0:
                continue
            rest = q[:at] if ahead else q[at + len(core):]
            # the last codons before the splice site may be split by it
            want = rest[:-8] if ahead else rest[8:]
            if len(want) < 12:
                continue
            for k in range(3):
                read = str(piece[k:len(piece) - (len(piece) - k) % 3].translate())
                j = read.find(want)
                if j < 0:
                    continue
                x = k + 3 * j                                # where it starts in ``piece``, along the strand
                y = x + 3 * len(want) + (0 if ahead else 3)
                p0, p1 = max(0, other[0] - 1), min(n, other[1])
                u, v = (p0 + x, p0 + y) if st == 1 else (p1 - y, p1 - x)
                left, right = min(u, s - 1), max(v, e)
                raw = str(f.qualifiers["label"][0])
                f.location = SimpleLocation(left, right, st)
                f.qualifiers["label"] = [f"{c.get('name', slug)} (split by an intron)"]
                f.qualifiers.pop("truncated", None)
                f.type = "gene"
                names = {raw}
                rec.features = [h for h in rec.features if h is f or not names & set(map(str, h.qualifiers.get("parent", [])))]
                out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": slug, "start": left + 1, "end": right, "score": 50,
                            "title": f"{_names(c, slug)} is split by an intron",
                            "text": f"The {_called(g, cards)} lies inside the gene. Joined, the two exons encode the whole protein."
                                    + (" This copy of the intron is not the same as the catalog's, so check that it still splices."
                                       if str(g.qualifiers["label"][0]) != cards[slug_of(g)].get("name", slug_of(g)) else "")})
                break
            else:
                continue
            break
    return out


def _joined(ring: str, exons: list, q: str) -> str:
    """The protein read from exons cut exactly at GT and AG; empty when no such cut keeps its length."""
    text, at = "", 0                       # ``ring`` starts at the start codon
    for (_, y), (x, _), r in zip(exons, exons[1:], range(len(exons))):
        done = len(text) + y - at                       # bases of the protein up to here
        # the next exon starts at residue: the lengths of all exons and the gaps in residues between them
        want = next((3 * i for i in range(max(0, done // 3 - 2), done // 3 + 5) if q[i:i + 6] and str(Seq(ring[x:x + 18]).translate())[:len(q[i:i + 6])] == q[i:i + 6]), None)
        if want is None:
            return ""
        cut = next(((y + a, x - b) for a in sorted(range(-6, 10), key=abs) if (b := want - done - a) is not None and -9 <= b <= 9
                    and ring[y + a:y + a + 2] == "GT" and ring[x - b - 2:x - b] == "AG"), None)
        if cut is None:
            return ""
        text += ring[at:cut[0]]
        at = cut[1]
    text += ring[at:exons[-1][1]]
    read = str(Seq(text[:len(text) // 3 * 3]).translate())
    return read + q[len(read):] if "*" not in read and 0 <= len(q) - len(read) <= 2 else ""


def same_colour_in_exons(rec, cards: dict, seqs: dict) -> None:
    """The first residues of GFP, CFP and YFP are the same. Where the rest of YFP stands on the map, on
    either strand (Cre and Flp turn such exons round), the first exon is YFP's too, not that of a relative."""
    pieces = [(f, slug_of(f), piece_range(str(f.qualifiers["label"][0]))) for f in top_parts(rec) if glows(cards.get(slug_of(f), {}))]
    pieces = [(f, slug, span, (seqs.get(slug) or ("", ""))[1]) for f, slug, span in pieces if span]
    for f, slug, (a, b), own in pieces:
        if a > 9:
            continue
        for g, other, (x, y), theirs in pieces:
            part = own[(a + 1) // 3:b // 3]
            if other != slug and (y <= a + 6 or b <= x + 6) and len(part) >= 30 \
                    and len(own) == len(theirs) and part == theirs[(a + 1) // 3:b // 3] \
                    and own[(x + 1) // 3:y // 3] != theirs[(x + 1) // 3:y // 3]:
                f.qualifiers["db_xref"] = [PART_IRI + other] + [r for r in f.qualifiers.get("db_xref", []) if str(r).startswith("SO:")]
                rename(rec, f, f"{cards[other]['name']} ({a}-{b})")
                break


def exon_chains(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene written with several introns, as worm vectors have it: exon after exon of one
    protein, from its start to its end, on one strand. The pieces become the gene."""
    n, out = len(rec.seq), []
    text = {1: str(rec.seq).upper(), -1: str(rec.seq.reverse_complement()).upper()}
    if rec.annotations.get("topology") == "circular":
        text = {k: v + v[:6000] for k, v in text.items()}
    for f in list(top_parts(rec)):
        slug, st = slug_of(f), f.location.strand
        c, own = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*")
        span = piece_range(str(f.qualifiers["label"][0]))
        if span is None and c.get("feature_type") == "CDS" and len(own) >= 100 and not is_minor(f):
            head = str(f.extract(rec.seq)[:42].translate())         # called whole, though it starts in other sequence
            if sum(x != y for x, y in zip(head[1:14], own[1:14])) >= 5:
                span = (43, 3 * len(own))
        if c.get("feature_type") != "CDS" or len(own) < 100 or not span or not any(f is g for g in rec.features):
            continue
        s, e = bounds(f, n)
        start = (s - 1 if st == 1 else n - e) - (span[0] - 1)
        if span[0] > 9:                 # the start lies upstream, before an intron
            at = s - 1 if st == 1 else n - e
            reach = text[st][max(0, at - 1500):at + 30]
            heads = {q[:8] for _, q in seqs.values() if q and own[14:34] in q[:60]}
            hits = [k + 3 * i for k in range(3) for t in [str(Seq(reach[k:len(reach) - (len(reach) - k) % 3]).translate())] for h in heads if (i := t.rfind(h)) >= 0]
            if not hits:
                continue
            start = max(0, at - 1500) + max(hits)
        if start < 0:
            continue
        ring = text[st][start:start + 3 * len(own) + 3000]
        reads = [str(Seq(ring[k:len(ring) - (len(ring) - k) % 3]).translate()) for k in range(3)]
        family = [slug] + [k for k, (_, q) in seqs.items() if k != slug and q and (q[4:24] == own[4:24] or own[14:34] in q[:60]) and abs(len(q.rstrip("*")) - len(own)) < 12]
        best = None
        for name in family:
            q = seqs[name][1].rstrip("*")
            done, at, exons, same = 1, 0, [], 0
            while done < len(q) - 2:
                hit = None
                for skip in range(0, 3):                    # up to two residues lie across the splice sites
                    word = q[done + skip:done + skip + 7]
                    if len(word) < min(7, len(q) - done - skip) or len(word) < 3:
                        break
                    for k in range(3):
                        i = reads[k].find(word, max(0, (at - k) // 3))
                        if i >= 0 and k + 3 * i - at <= 1100 and (hit is None or k + 3 * i < hit[0]):
                            hit = (k + 3 * i, k, i, skip)
                    if hit:
                        break
                if hit is None:
                    break
                x, k, i, skip = hit
                r, j = done + skip, 0
                miss = 0
                while r + j < len(q) and i + j < len(reads[k]):
                    if reads[k][i + j] != q[r + j]:
                        if reads[k][i + j + 1:i + j + 5] != q[r + j + 1:r + j + 5] or r + j + 5 > len(q):
                            break
                        miss += 1                           # a changed residue inside an exon
                    j += 1
                exons.append((x, x + 3 * j))
                same += j - miss
                done, at = r + j, x + 3 * j
            def spliced(x, y):          # GT...AG, and no reading frame through it
                gap = ring[x:y]
                return y - x >= 40 and "GT" in ring[max(0, x - 6):x + 8] and "AG" in ring[y - 8:y + 6] \
                    and (len(gap) % 3 or "*" in str(Seq(gap).translate()) or bool(re.search("TTT[CT]AG", ring[y - 12:y + 6])))
            if not all(spliced(u[1], v[0]) for u, v in zip(exons, exons[1:])):
                continue
            if len(exons) > 1 and done >= len(q) - 2 and (best is None or same > best[0]):
                if read := _joined(ring, exons, q):
                    best = (same, name, exons, len(q), read)
        if not best or best[0] < 0.95 * best[3]:
            continue
        same, name, exons, size, read = best
        # the residues at the joints count as well: they may hold the chromophore
        near = [(sum(x != y for x, y in zip(read[1:], v[1].rstrip("*")[1:])) + (20 if colour(v[1]) and colour(v[1]) != colour(read) else 0), o != name, o)
                for o, v in seqs.items() if v[1] and len(v[1].rstrip("*")) == len(read) and cards.get(o, {}).get("feature_type") == "CDS"]
        miss, _, name = min(near, default=(99, 0, name))
        if miss > 0.05 * len(read) or _cells(cards[name]) == ["bacteria"] and cards[name].get("marker") or re.match(PHAGE_GENE, name):
            continue
        q = seqs[name][1].rstrip("*")
        changed = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, read), 1) if x != y and i > 1]
        lo, hi = start, start + exons[-1][1]
        # a gap that holds another gene is an insert, not an intron (mCherry cloned into lacZα)
        gaps = [(start + u[1], start + v[0]) for u, v in zip(exons, exons[1:])]
        if any(cards.get(slug_of(g), {}).get("feature_type") != "intron" and _size(g) >= 90 and slug_of(g) != name and any(
                sum(min(y, q + k) - max(x, p + k) for k in (0, n) if min(y, q + k) > max(x, p + k)) >= 0.9 * _size(g)
                for x, y in gaps for p, q in [(bounds(g, n)[0] - 1, bounds(g, n)[0] - 1 + _size(g)) if st == 1 else (n - bounds(g, n)[1], n - bounds(g, n)[1] + _size(g))])
               for g in top_parts(rec) if not is_piece_of_part(g, cards)):
            continue
        lo, hi = (lo, hi) if st == 1 else (n - hi, n - lo)
        # the same protein as another part but for its first residues (mTagBFP2, which starts in another way than TagBFP)
        twin = next((o for o, v in seqs.items() if changed and v[1] and o != name and abs(len(v[1].rstrip("*")) - len(read)) <= 12
                     and cards.get(o, {}).get("feature_type") == "CDS" and v[1].rstrip("*")[-len(read) + 14:] == read[14:]), None)
        if twin:
            name, changed = twin, []
        card = cards[name]
        others = [g for g in top_parts(rec) if g is not f and cards.get(slug_of(g), {}).get("coding") and is_piece_of_part(g, cards)]
        f.qualifiers = {"label": [f"{card.get('name', name)} (with introns)"], "db_xref": [PART_IRI + name]}
        f.type = "gene"
        _set_span(f, lo, hi, n)
        # a published relative of the part, to the residue, goes by its own name
        kin = next(((r[0], r[2], " ".join(r[3:])) for r in card.get("relatives") or [] if changed and sorted(r[1].split()) == sorted(changed)), None)
        if kin:
            f.qualifiers["label"] = [f"{kin[0]} (with introns)"]
        gone = [g for g in others if _overlap(f, g) >= 0.9 * _size(g)]
        names = {str(g.qualifiers["label"][0]) for g in gone}
        rec.features = [g for g in rec.features if not any(g is x for x in gone) and not names & set(map(str, g.qualifiers.get("parent", [])))]
        a, b = bounds(f, n)
        out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": name, "start": a, "end": b, "score": 50,
                    "title": f"{kin[0] if kin else _names(card, name)} with {len(exons) - 1} intron{'s' if len(exons) > 2 else ''}",
                    "text": f"Its {len(exons)} exons, joined, encode the {'' if twin else 'whole '}protein" + (" but for its first residues" if twin else "") + (
                        f". {kin[2]}".rstrip() if kin else "." if not changed else f", with {_join(changed)}." if len(changed) <= 8 else f", with {len(changed)} changed residues.")})
    return out


def _open_between(rec, f, g) -> bool:
    """One reading frame runs through both pieces."""
    n = len(rec.seq)
    (a, b), (c, d) = sorted((bounds(f, n), bounds(g, n)))
    if a > b or c > d or (d - a + 1) % 3:
        return False
    dna = rec.seq[a - 1:d] if f.location.strand == 1 else rec.seq[a - 1:d].reverse_complement()
    return "*" not in str(dna.translate())[:-1]

