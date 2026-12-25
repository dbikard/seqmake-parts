"""Genes that are not one plain copy: with introns, in two parts, circularly permuted, cut short
or starting elsewhere. The map is corrected and, where it helps, a finding says so."""
from __future__ import annotations

import os
import re

from Bio.Seq import Seq
from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.qualifiers import is_minor

from record import (
    glows,
    _called, _is_whole, MAX_INTRON_BP, same_share, MIN_GAP_BP, PART_IRI, _cells, _covered_by, _drop_changes, _join, _label, _names, _overlap, _overlap_span,
    _pct, _set_span, _size, _translate, bounds, coverage_mask, is_piece_of_part, own_label, paper_numbers, rename,
    slug_of, top_parts)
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


_WORDS: dict[int, dict] = {}         # the 7-residue words of the catalog's proteins, made once per catalog


def missed_proteins(rec, cards: dict, seqs: dict) -> None:
    """A protein of the catalog that the engine passed over because several of its changes stand
    close together (AsLOV2 with another end): four fifths of it in unchanged runs, without a
    gap or a stop codon, where no other protein of the catalog is drawn."""
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    n = len(rec.seq)
    words = _WORDS.get(id(seqs))
    if words is None:
        words = {}
        for slug, (_, prot) in seqs.items():
            q = prot.rstrip("*")
            if len(q) >= 70 and cards.get(slug, {}).get("coding"):
                for i in range(len(q) - 6):
                    words.setdefault(q[i:i + 7], []).append((slug, i))
        _WORDS.clear()
        _WORDS[id(seqs)] = words
    circular = rec.annotations.get("topology") == "circular"
    ring = rec.seq + rec.seq[:min(n, 6000)] if circular else rec.seq
    found = []
    for strand, text in ((1, ring), (-1, ring.reverse_complement())):
        for frame in range(3):
            read = str(text[frame:len(text) - (len(text) - frame) % 3].translate())
            runs: dict[tuple, set] = {}
            for j in range(len(read) - 6):
                for slug, i in words.get(read[j:j + 7], ()):
                    runs.setdefault((slug, j - i), set()).update(range(i, i + 7))
            for (slug, at), hit in runs.items():
                q = seqs[slug][1].rstrip("*")
                got = read[at:at + len(q)] if at >= 0 else ""
                if len(hit) < 0.8 * len(q) or len(got) < len(q) or "*" in got:
                    continue
                a = frame + 3 * at
                lo = a if strand == 1 else len(text) - a - 3 * len(q)
                if lo < n:
                    found.append((len(hit) / len(q), len(q), slug, lo, strand, got))
    for _, size, slug, lo, strand, got in sorted(found, key=lambda x: (-x[0] * x[1], x[2])):
        hi, q, c = lo + 3 * size, seqs[slug][1].rstrip("*"), cards[slug]
        spot = SimpleLocation(lo, hi, strand) if hi <= n else CompoundLocation([SimpleLocation(lo, n, strand), SimpleLocation(0, hi - n, strand)][::strand])
        g = SeqFeature(spot, type="protein_domain")
        if any(slug_of(f) and _overlap(f, g) >= 0.3 * min(_size(f), _size(g)) and _size(f) >= 60
               and (cards.get(slug_of(f), {}).get("coding") or f.type == "CDS") for f in rec.features):
            continue
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y and i > 1]
        label = c.get("name", slug) + ("" if not diff else f" [{', '.join(diff)}]" if len(diff) <= 5 else f" [{len(diff)} mutations]")
        g.qualifiers = {"label": [label], "db_xref": [PART_IRI + slug]}
        rec.features.append(g)


def _open_intron(dna: str, prot: str) -> tuple[int, int] | None:
    """The bases (from, to) of an intron that happens to be open in the frame of the gene: with GT...AG taken out,
    the gene reads as the protein again."""
    more = len(dna) - len(dna) % 3 - 3 * len(prot) - (3 if dna[-3:] in ("TAA", "TAG", "TGA") else 0)
    if more < 36:
        return None
    got = str(Seq(dna[:len(dna) - len(dna) % 3]).translate())
    same = 3 * len(os.path.commonprefix([got[1:], prot[1:]])) + 3
    for i in range(max(0, same - 12), same + 6):
        if dna[i:i + 2] == "GT" and dna[i + more - 2:i + more] == "AG" \
                and str(Seq(dna[:i] + dna[i + more:]).translate()).rstrip("*")[1:] == prot[1:]:
            return i, i + more
    return None


def whole_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene the engine drew as a piece although all of it is here: another form of the
    protein, or a frame broken by one base more or less. The feature is stretched to the
    whole gene and the finding says what it is."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    out, done = [], []
    for f in top_parts(rec):
        slug = slug_of(f)
        prot = seqs.get(slug, ("", ""))[1]
        c = cards.get(slug, {})
        related, small = False, _size(f) < 0.15 * 3 * len(prot)       # of a small piece only an open frame makes a gene
        if len(prot) < 60 or not is_piece_of_part(f, cards) or _size(f) < 60:
            continue
        a, b = piece_range(str(f.qualifiers["label"][0]))
        minus = f.location.strand == -1
        lo, hi = bounds(f, n)
        lo -= 1
        hi += n if hi <= lo else 0
        slack = min(300, max(90, (n - 3 * len(prot)) // 2 - 1))
        before, after = a - 1 + slack, max(0, 3 * len(prot) - b) + slack
        w0, w1 = (lo - after, hi + before) if minus else (lo - before, hi + after)
        if not circular:
            w0, w1 = max(0, w0), min(n, w1)
        if w1 - w0 > n:
            continue
        window = rec.seq[:0] + "".join(str(rec.seq[i % n]) for i in range(w0, w1))
        if minus:
            window = window.reverse_complement()
        reads = [_covered_by(prot, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3)]
        single = max(range(3), key=lambda i: len(reads[i]))
        # a relative that differs all along (AAV6 Rep read as AAV2's): shorter runs, in one open frame
        # (not when the protein itself is here, spread over the frames)
        if 0.3 * len(prot) <= len(reads[single]) < 0.85 * len(prot) and len(set().union(*reads)) < 0.9 * len(prot):
            read = str(window[single:len(window) - (len(window) - single) % 3].translate())
            loose = _covered_by(prot, read, 4)
            j = sorted(loose.values())
            k0, k1 = (j[len(j) // 50], j[-1 - len(j) // 50]) if j else (0, 0)
            if len(loose) >= 0.7 * len(prot) and k1 - k0 >= 0.85 * len(prot) and "*" not in read[k0:k1]:
                reads[single], related = loose, True
        union = set().union(*reads)
        name = _names(c, slug)
        read = str(window[single:len(window) - (len(window) - single) % 3].translate())
        j = sorted(reads[single].values())
        open_ = bool(j) and "*" not in read[j[0]:j[-1]]
        if len(reads[single]) >= 0.85 * len(prot) and not open_ and len(union) < 0.9 * len(prot):
            continue                    # introns or a broken gene: not one reading frame
        if (len(reads[single]) >= 0.85 * len(prot) and open_) or related:
            pairs = {single: reads[single]}
            # a base lost near the start leaves the first residues in another frame: a piece, not one frame
            edge = max(0, j[0] - min(reads[single]))
            if "*" in read[edge:j[0]]:
                continue
        elif len(union) >= 0.9 * len(prot) and not small:
            pairs = reads_of = dict(enumerate(reads))
        else:
            continue
        # a gene that lost its start or its end is a piece, however little is gone
        if min(union) > 12 or max(union) < len(prot) - 13:
            continue
        # where the first and the last recognised residue lie, stretched to the protein's ends
        spots = sorted((r, 3 * j + i) for i, m in pairs.items() for r, j in m.items())
        x = max(0, spots[0][1] - 3 * spots[0][0])
        y = min(len(window), spots[-1][1] + 3 * (len(prot) - spots[-1][0]))
        if len(pairs) == 1 and (stop := read.find("*", j[-1])) >= 0:
            y = min(y, 3 * stop + single)
        if y - x < 0.85 * 3 * len(prot):
            continue                    # the end comes before the start: circularly permuted, as in GCaMP
        if len(pairs) == 1 and y - x > 3 * len(prot) + max(60, 0.15 * 3 * len(prot)):
            continue                    # another protein is inserted in it: ``trim_pieces`` tells
        s, e = (w1 - y, w1 - x) if minus else (w0 + x, w0 + y)
        s, e = s % n, (e - 1) % n + 1
        if any(slug == d and abs(s - q) < 30 for d, q in done):      # its other piece, already joined
            f.qualifiers["tier"] = ["minor"]
            continue
        # a gene without a start codon, in no larger reading frame, is the rest of one
        if min(union) > 3 and str(window[x:x + 3]).upper() not in ("ATG", "GTG", "TTG"):
            continue
        if min(union) > 1 and str(window[x:x + 3]).upper() not in ("GTG", "TTG") and "M" not in _translate(rec, str(window)[x % 3:x + 45]).rpartition("*")[2]:
            continue
        if small and any(g is not f and cards.get(slug_of(g), {}).get("coding") and _overlap_span(g, s, e if e > s else e + n, n) >= 30 for g in top_parts(rec)):
            continue                    # pieces of several relatives: which one it is, ``nearest_part`` tells
        done.append((slug, s))
        strand = f.location.strand
        f.location = SimpleLocation(s, e, strand) if s < e else CompoundLocation(
            [SimpleLocation(s, n, strand), SimpleLocation(0, e, strand)][::-1 if minus else 1])
        raw = str(f.qualifiers["label"][0])
        f.type = "CDS"
        for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
            f.qualifiers.pop(k, None)
        row = {"slug": slug, "start": s + 1, "end": e}
        if len(pairs) == 1:
            # read whole, it may be the catalog's own protein: one that starts without Met
            got = str(rec.seq[:0] + f.extract(rec.seq).translate()).rstrip("*")
            if "X" in got and len(got) == len(prot):        # residues the file leaves open are no differences
                got = "".join(p if q == "X" else q for p, q in zip(prot, got))
            diff = [f"{p}{i}{q}" for i, (p, q) in enumerate(zip(prot, got), 1) if p != q and i > 1] if len(got) == len(prot) else None
            label = f"{c.get('name', slug)} [another form]"
            if diff is not None and len(diff) <= 5:
                label = c.get("name", slug) + (f" [{', '.join(diff)}]" if diff else "")
            same = len(reads[single])
            # which of its two active sites a modified Cas9 has kept
            dead = [t for t, rx in (("D10A", "YSIGLAIG"), ("H840A", "DV?[VI]?DAIVPQ")) if re.search(rx, got)] if slug == "cas9" else []
            to = {("D10A",): "nCas9_D10A", ("H840A",): "nCas9_H840A", ("D10A", "H840A"): "dCas9"}.get(tuple(dead))
            if to in cards and label.endswith("form]"):
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + to if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                slug, c = to, cards[to]
                name, label, row = _names(c, slug), f"{c.get('name', slug)} [another form]", {**row, "slug": slug}
            m = reads[single]
            keys = sorted(m)
            lost = max(((q - p - 1 - (m[q] - m[p] - 1), p + 2, q) for p, q in zip(keys, keys[1:]) if q - p > 8), default=(0, 0, 0))
            # the cloning site in lacZ alpha differs from one vector to the next: nothing is missing
            if label.endswith("form]") and lost[0] >= 8 and re.match("lacZ_?alpha", slug) and lost[2] < 50:
                label = f"{c.get('name', slug)} [another cloning site]"
            elif label.endswith("form]") and lost[0] >= 8 and not related and len(m) >= 0.97 * (len(prot) - (lost[2] - lost[1] + 1)):
                label = f"{c.get('name', slug)} [without {lost[1]}-{lost[2]}]"
                put = lost[2] - lost[1] + 1 - lost[0]
                out.append({**row, "kind": "broken", "tone": "check", "minor": False, "score": 88,
                            "title": f"{name} without residues {lost[1]}–{lost[2]}",
                            "text": f"The reading frame is open, but residues {lost[1]}–{lost[2]} of the catalog's part are not here"
                                    + (f"; {put} other{' stands' if put == 1 else 's stand'} in their place" if put > 0 else "") + ". The rest is the same or nearly so."})
            elif not label.endswith("form]"):
                pass                    # ``differences`` tells of its changes
            elif (put := max(((m[q] - m[p] - 1 - (q - p - 1), p + 1) for p, q in zip(keys, keys[1:]) if q - p <= 4), default=(0, 0)))[0] >= 10 \
                    and abs(len(got) - put[0] - len(prot)) <= 5 and len(m) >= 0.97 * len(prot) and not _open_intron(str(f.extract(rec.seq)).upper(), prot):
                label = f"{c.get('name', slug)} [{put[0]} residues put in]"
                out.append({**row, "kind": "difference", "tone": "found", "minor": False, "score": 60,
                            "title": f"{name} with {put[0]} other residues put in",
                            "text": f"They stand behind residue {put[1]} of the catalog's part, in the same reading frame. The rest is the same or nearly so."})
            else:
                share = same_share(prot, got)
                like, related = share < 0.9, False
                tail = len(os.path.commonprefix([prot[::-1], got[::-1]]))
                again = tail >= 0.8 * len(prot) and len(got) > tail     # the same protein, behind another start
                like = like and not again
                goes_on = "*" not in str(f.extract(rec.seq).translate()) and not _stops_after(f, rec)
                if like and not label.endswith("form]"):
                    pass
                elif like:              # the part it is closest to gives the name, not the one a piece of it matched
                    words = {got[i:i + 4] for i in range(len(got) - 3)}
                    near = sorted(((len(words & {q[i:i + 4] for i in range(len(q) - 3)}), o) for o, (_, q) in seqs.items()
                                   if q and o != slug and cards.get(o, {}).get("coding") and 0.9 * len(got) <= len(q.rstrip("*")) <= 1.1 * len(got)), reverse=True)[:6]
                    best, new = max(((same_share(seqs[o][1].rstrip("*"), got), o) for k, o in near if k), default=(0, ""))
                    if best > share + 0.02:
                        f.qualifiers["db_xref"] = [str(r).rpartition("/")[0] + "/" + new if str(r).endswith("/" + slug) else r for r in f.qualifiers.get("db_xref", [])]
                        slug, c, prot, share = new, cards[new], seqs[new][1].rstrip("*"), best
                        name, label, like = _names(c, slug), f"{c.get('name', slug)} [another form]", share < 0.9
                        row = {**row, "slug": slug}
                if like:                # another gene of the family (IgG3 beside IgG1): not that part
                    f.qualifiers["like"] = ["yes"]
                out.append({**row, "kind": "difference", "tone": "found", "minor": True, "score": 40,
                            "title": f"{'A relative' if like or related else 'Another form'} of {name}",
                            "text": ("It is read in one frame, which goes on behind it. " if goes_on else
                                     "It is read in one frame, about as long as the catalog's. " if abs(len(got) - len(prot)) <= 0.03 * len(prot) else
                                     f"It is read in one frame, {len(got):,} residues against {len(prot):,} in the catalog's part. ")
                                    + ("All but a few of its residues are those of the catalog's." if share > 0.985 else
                                       f"About {_pct(share)} of the protein is the same as the catalog's."
                                       + (" It may be another gene of the same family, or an engineered form." if like else ""))})
                if f.location.strand in (1, -1) and (cut := _open_intron(str(f.extract(rec.seq)).upper(), prot)):
                    u, v = (s + cut[0] + 1, s + cut[1]) if f.location.strand == 1 else (e - cut[1] + 1, e - cut[0])
                    out[-1] |= {"title": f"{name} with an intron",
                                "text": f"Bases {u:,}\u2013{v:,} begin with GT and end with AG, as introns do. Without them the gene codes for exactly the catalog's protein."}
                if again:
                    out[-1] |= {"title": f"{name} with another beginning",
                                "text": f"The last {tail} of its {len(prot)} residues are here, all the same. Other residues stand in front of them."}
                    far, (s, e), n = 3 * (len(prot) - tail + 150), bounds(f, len(rec.seq)), len(rec.seq)
                    inner, ring = 3 * (len(got) - tail), rec.seq + rec.seq + rec.seq        # what the feature already holds in front of the run
                    front = str((ring[n + s - 1 - far:n + s - 1 + inner] if f.location.strand == 1 else ring[n + e - inner:n + e + far].reverse_complement()).translate())
                    head = prot[:len(prot) - tail]
                    at = front.rfind(head) if len(head) >= 8 else -1
                    if at >= 0 and "*" not in front[at:]:
                        put = len(front) - at - len(head)
                        out[-1] |= {"title": f"{name} with an insert",
                                    "text": f"All of its {len(prot)} residues are here, with {put} others between residues {len(head)} and {len(head) + 1}."}
        elif y - x >= 3 * len(prot) + 40:
            if glows(c) and len(union) < len(prot):     # another relative may fit better, whole (mNeptune2.5 beside mCardinal)
                frames = [str(window[i:len(window) - (len(window) - i) % 3].translate()) for i in range(3)]
                held = lambda o: set().union(*(_covered_by(seqs[o][1].rstrip("*"), t) for t in frames))
                near = [o for o, v in seqs.items() if v[1] and glows(cards.get(o, {})) and abs(len(v[1].rstrip("*")) - len(prot)) <= 6]
                to = max(near, key=lambda o: (len(held(o)), o == slug), default=slug)
                if to != slug and len(held(to)) > len(union):
                    f.qualifiers["db_xref"] = [str(r).rpartition("/")[0] + "/" + to if str(r).endswith("/" + slug) else r for r in f.qualifiers.get("db_xref", [])]
                    slug, c, prot, union = to, cards[to], seqs[to][1].rstrip("*"), held(to)
                    name, row = _names(c, slug), {**row, "slug": slug}
            broken = c.get("marker") and "bacteria" in _cells(c) and not any(cards.get(slug_of(g), {}).get("feature_type") == "intron" for g in top_parts(rec))
            if broken:
                f.qualifiers["unread"] = ["yes"]
            # a protein of a phage or a bacterium has no introns: something was put into its gene
            plain = _cells(c) and set(_cells(c)) <= {"bacteria", "E. coli"} or re.match(_PHAGE_GENE, slug)
            label = f"{c.get('name', slug)} [{'interrupted' if broken or plain else 'with introns'}]".replace("[with introns]", "(with introns)")
            other = max(union) + 1 - len(union) >= 3        # a tail that is not here is told as such
            if other:
                f.qualifiers["like"] = ["yes"]
            out.append({**row, "kind": "broken" if broken else "spliced", "tone": "check" if broken else "found", "minor": not broken, "score": 92 if broken else 50,
                        "title": f"{name}{' or a relative' if other else ''}, interrupted",
                        "text": (f"The parts that encode the protein are here, in order, but for its last {gone} residues," if (gone := len(prot) - 1 - max(union)) >= 8 else
                                 "The parts that encode the protein are here, in order," if other else "The parts that encode the protein are all here, in order,") + " with extra bases between them"
                                + (". Read as it is, it gives no resistance in bacteria: worth checking." if broken else "." if plain else ", as in a gene with introns.")
                                + (" At least three of its residues are not those of the catalog's." if other else "")})
        elif len(set().union(*(m for i, m in reads_of.items() if i != single)) - set(reads[single])) < 10:
            label = f"{c.get('name', slug)} [stop codon]"
            out.append({**row, "kind": "broken", "tone": "check" if c.get("marker") else "found", "minor": not c.get("marker"), "score": 96 if c.get("marker") else 45,
                        "title": f"The reading frame of {name} is interrupted",
                        "text": f"A stop codon inside it ends the protein near residue {stop_at} of the catalog's {len(prot)}." if (
                            stop_at := next((read.find("*", max(0, j - r)) - (j - r) for r, j in sorted(reads[single].items()) if "*" in read[max(0, j - r):j]), 0)) else "A stop codon inside it would cut the protein short."})
            if stop_at and not c.get("marker") and stop_at >= 0.88 * len(prot):       # often made so: LacI without its tetramer end
                out[-1] |= {"title": f"{name} ends early",
                            "text": f"A stop codon ends the protein near residue {stop_at} of the catalog's {len(prot)}."}
        else:
            # the relative that all frames together fit best gives the name (superfolder or its monomeric form)
            def fit(o):
                q = seqs[o][1]
                return len(set().union(*(_covered_by(q, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3))))
            kin = [o for o, (_, q) in seqs.items() if o != slug and len(q.rstrip("*")) == len(prot.rstrip("*")) and cards.get(o, {}).get("coding")
                   and sum(p != r for p, r in zip(q, prot)) <= 12]
            if kin and fit(new := max(kin, key=fit)) > len(union):
                f.qualifiers["db_xref"] = [str(r).rpartition("/")[0] + "/" + new if str(r).endswith("/" + slug) else r for r in f.qualifiers.get("db_xref", [])]
                slug, c, prot = new, cards[new], seqs[new][1]
                name, row = _names(c, slug), {**row, "slug": new}
                if (new, s) in done:        # its other piece, already joined
                    rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]
                    continue
                done.append((new, s))
                reads_of = {i: _covered_by(prot, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3)}
                union = set().union(*reads_of.values())
            label = f"{c.get('name', slug)} [frame broken]"
            # a stretch of residues that no frame has: they are gone, not shifted
            here = sorted(union)
            lost = max(((q - p - 1, p + 1, q - 1) for p, q in zip(here, here[1:])), default=(0, 0, 0))
            if lost[0] >= 10:
                left = max(3 * j + i for i, m in reads_of.items() for r, j in m.items() if r == lost[1] - 1) + 3
                right = min(3 * j + i for i, m in reads_of.items() for r, j in m.items() if r == lost[2] + 1)
                stuff = str(window[left - 6:right + 6]).upper()
                from design import _TYPE_IIS, _rc
                opens = [z for z, site in _TYPE_IIS.items() if site in stuff and _rc(site) in stuff]
                label = f"{c.get('name', slug)} [without {lost[1] + 1}-{lost[2] + 1}]"
                out.append({**row, "kind": "broken", "tone": "found" if opens else "check", "minor": False, "score": 90,
                            "title": f"{name} without residues {lost[1] + 1}–{lost[2] + 1}",
                            "text": f"The gene stands here in two parts, with {right - left} other bases in the place of residues {lost[1] + 1}–{lost[2] + 1}. "
                                    + (f"These hold {opens[0]} sites in both directions: a cloning site inside the gene." if opens else "Read as it is, the frame does not go on behind them.")})
                f.qualifiers["label"] = [label]
                continue
            known = (c.get("forms") or {}).get("frame")
            out.append({**row, "kind": "broken", "tone": "found" if known else "check", "minor": bool(known), "score": 96,
                        "title": f"The reading frame of {name} is interrupted",
                        **({"source": known["source"], "url": known["url"]} if known else {}),
                        "text": "All of the gene is here, but bases added or lost inside it split it over more than one reading frame. "
                                + (known["text"] if known else "It was knocked out on purpose, or it carries a mutation or an error in the sequence: worth checking.")})
        f.qualifiers["label"] = [label]
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [label]
    return out


def _stops_after(f, rec) -> bool:
    """A stop codon within three codons behind a piece, in its frame."""
    n, minus = len(rec.seq), f.location.strand == -1
    s, e = bounds(f, n)
    size = _size(f) - _size(f) % 3
    ring = rec.seq + rec.seq
    a = s - 1
    dna = (ring[a:a + _size(f) + 12] if not minus else ring[(s - 13) % n:(s - 13) % n + _size(f) + 12].reverse_complement())
    return "*" in str(dna[size:size + 12].translate())


def _frame_before(f, rec) -> int:
    """Codons from the first ATG of the frame that runs into this piece to the piece."""
    n = len(rec.seq)
    s, e = bounds(f, n)
    text = str(rec.seq if f.location.strand != -1 else rec.seq.reverse_complement()).upper() * 2
    at = n + (s - 1 if f.location.strand != -1 else n - e)
    at -= n if at + 3 > len(text) else 0
    first, i = 0, 1
    while at - 3 * i >= max(0, at - n) and text[at - 3 * i:at - 3 * i + 3] not in ("TAA", "TAG", "TGA"):
        first = i if text[at - 3 * i:at - 3 * i + 3] == "ATG" else first
        i += 1
    return first


def _runs_in(f, rec) -> bool:
    """The frame of a piece is open for 60 bases before it: a gene fused behind another one."""
    n = len(rec.seq)
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq
    dna = ring[(s - 61) % n:(s - 61) % n + 60] if f.location.strand != -1 else ring[e:e + 60].reverse_complement()
    return "*" not in str(dna.translate())


_PHAGE_GENE = r"f1_p|M13_|T7_lys|phiX"      # genes that no splicing reads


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


def permuted_core(rec, cards: dict, q: str) -> None:
    """cpEGFP, the fluorescent core of many sensors: drawn where the end of EGFP runs through the linker into its
    start, in place of the pieces of other GFPs there. A GCaMP names itself."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n, c, at = len(rec.seq), cards.get("cpEGFP", {}), q.find("GGTGGSM")
    if at < 0:
        return
    fwd = str(rec.seq).upper()
    for strand, text in ((1, fwd), (-1, str(Seq(fwd).reverse_complement()))):
        for k in range(3):
            read = str(Seq(text[k:n - (n - k) % 3]).translate())
            for m in re.finditer("(?<=[YK]K).{6}[MG](?=.{0,3}KGE)", read):
                a = m.start() - at
                got = read[a:a + len(q)] if a >= 0 else ""
                diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y]
                if len(got) != len(q) or "*" in got or len(diff) > 0.1 * len(q):
                    continue
                lo, hi = (k + 3 * a, k + 3 * (a + len(q))) if strand == 1 else (n - k - 3 * (a + len(q)), n - k - 3 * a)
                g = SeqFeature(SimpleLocation(lo, hi, strand), type=c.get("feature_type") or "CDS")
                over = [f for f in top_parts(rec) if _overlap(f, g) >= 0.8 * min(_size(f), _size(g)) and f.location.strand == strand]
                if any(_size(f) > 1.25 * _size(g) for f in over):
                    continue                    # all of a sensor that is a part of its own, or most of it
                gone = [f for f in over if is_piece_of_part(f, cards)]
                raws = {str(f.qualifiers["label"][0]) for f in gone}
                rec.features = [f for f in rec.features if f not in gone and (slug_of(f) or not raws & set(map(str, f.qualifiers.get("parent", []))))]
                name = c.get("name", "cpEGFP")
                g.qualifiers = {"label": [name + ("" if not diff else f" [{', '.join(diff)}]" if len(diff) <= 5 else f" [{len(diff)} changes]")], "db_xref": [PART_IRI + "cpEGFP"]}
                rec.features.append(g)


def _yellow(q: str) -> bool:
    return bool(re.search("T[LF]GYG[VILA][QM]C", q))       # Gly before the chromophore's Tyr, as in YFP


def permuted(rec, cards: dict, seqs: dict) -> list[dict]:
    """A GFP whose second half is read before its first: circularly permuted, as in sensors."""
    out, n = [], len(rec.seq)
    ring = rec.seq + rec.seq + rec.seq
    # those of corals and anemones (mEos, mApple) have a chromophore of their own
    red = lambda slug, q: "YG" in q[58:72] and glows(cards.get(slug, {}))
    for f in top_parts(rec):
        slug, span = slug_of(f), piece_range(str(f.qualifiers["label"][0]))
        q, st = (seqs.get(slug) or ("", ""))[1].rstrip("*"), f.location.strand
        if not span or not 220 <= len(q) <= 260 or not (colour(q) or red(slug, q)) or st not in (1, -1) or _size(f) % 3:
            continue
        p, r = span[0] // 3, span[1] // 3
        if p <= 12 and 130 <= r <= 180:
            rest, first = q[r:], False
        elif p >= 130 and r >= len(q) - 15:
            rest, first = q[:p], True
        else:
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        far = 3 * (len(rest) + 40)
        ahead = first == (st == 1)                  # to the right on the map
        lo, hi = (s - 1, e + far) if ahead else (s - 1 - far, e)
        if hi - lo > n:
            continue
        bit = ring[n + lo:n + hi]
        read = str((bit if st == 1 else bit.reverse_complement()).translate())
        own = _size(f) // 3
        side = read[own:] if first else read[:-own]
        hits = sorted(_covered_by(rest, side, 4).values())
        if len(set(hits)) < 0.6 * len(rest) or hits[-1] - hits[0] > len(rest) + 25:
            continue
        gap = side[:hits[0]] if first else side[hits[-1] + 1:]
        found = _covered_by(rest, side, 4)
        away = len(rest) - 1 - max(found) if first else min(found)        # residues between the two parts that are nowhere
        if "*" in side[hits[0]:hits[-1] + 1] or "*" in gap or len(gap) > 40:
            continue
        x, y = (0, own + hits[-1] + 1) if first else (hits[0], len(read))
        a, b = (lo + 3 * x, lo + 3 * y) if st == 1 else (hi - 3 * y, hi - 3 * x)
        a, b = a % n + 1, (b - 1) % n + 1
        # both halves together say which GFP it is, not the half that was found first
        whole = read[x:y]
        fit = lambda o: len(_covered_by(seqs[o][1].rstrip("*"), whole, 5))
        slug = slug if not colour(q) else max((o for o, v in seqs.items() if v and 220 <= len((v[1] or "").rstrip("*")) <= 260 and colour(v[1])), key=lambda o: (colour(seqs[o][1]) == colour(whole), _yellow(seqs[o][1]) == _yellow(whole), fit(o), o == slug, o == "sfGFP"))
        # the colour is in its chromophore, the name in nearly all of its residues
        true = colour(seqs[slug][1]) == colour(whole) and fit(slug) >= 0.95 * len(seqs[slug][1].rstrip("*"))
        for g in top_parts(rec):
            if g.location.strand == st and piece_range(str(g.qualifiers["label"][0])) and (slug_of(g) == slug or colour((seqs.get(slug_of(g)) or ("", ""))[1])) and (
                    g is f or a <= bounds(g, n)[0] + 6 and bounds(g, n)[1] <= b + 6):
                g.qualifiers["split"] = ["yes"]
                if slug_of(g) != slug and len(seqs[slug_of(g)][1].rstrip("*")) == len(seqs[slug][1].rstrip("*")):
                    old, (u, v) = str(g.qualifiers["label"][0]), piece_range(str(g.qualifiers["label"][0]))
                    new = f"{cards[slug].get('name', slug)} ({u}-{v})"
                    rec.features = [h for h in rec.features if old not in map(str, h.qualifiers.get("parent", []))]
                    g.qualifiers["label"], g.qualifiers["db_xref"] = [new], [PART_IRI + slug]
        drawn = slug if any(slug_of(g) == slug and _overlap_span(g, a, b, n) for g in top_parts(rec)) else slug_of(f)     # a finding needs its part on the map
        out.append({"kind": "split", "tone": "found", "minor": False, "slug": drawn, "start": a, "end": b, "score": 72,
                    "title": f"A circularly permuted {_names(cards[slug], slug) if true else 'GFP' if colour(whole) else 'relative of ' + _names(cards[slug], slug)}",
                    "text": "The second part of the protein comes before the first, joined by a short linker. " + (
                        f"About {away} residues of the protein are not in it, so it is only a part of one." if away >= 10 else
                        "A fluorescent protein rebuilt this way can still become fluorescent, and many sensors are made with one."),
                    "source": "PMID 10500161", "url": "https://pubmed.ncbi.nlm.nih.gov/10500161/"})
    return out


def whole_after_all(rec, cards: dict, seqs: dict) -> None:
    """A protein drawn from its longest unchanged run, or without its first residues, whose frame goes on as nearly the
    same protein up to both of its ends: it is all here, with changes."""
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n, circular = len(rec.seq), rec.annotations.get("topology") == "circular"
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q, st = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*"), f.location.strand
        if not c.get("coding") or len(q) < 60 or st not in (1, -1) or "split" in f.qualifiers or f.qualifiers.get("recoded") or _size(f) >= 3 * len(q) or len(f.location.parts) > 1:
            continue
        span, got = piece_range(raw), str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate())
        if span and (span[0] - 1) % 3:
            continue
        k = (span[0] - 1) // 3 if span else next((k for k in range(3, 41) if got[:12] == q[k:k + 12]), 0)
        if not span and (not k or got[:12] == q[:12]):
            continue
        s, e = bounds(f, n)
        ahead, behind = 3 * k, 3 * (len(q) - k) - _size(f)
        lo, hi = (s - 1 - ahead, e + behind) if st == 1 else (s - 1 - behind, e + ahead)
        if behind < 0 or hi - lo >= n or not circular and (lo < 0 or hi > n):
            continue
        bit = (rec.seq + rec.seq + rec.seq)[n + lo:n + hi]
        here = str((bit if st == 1 else bit.reverse_complement()).translate())
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, here), 1) if x != y and i > 1]
        ends = [(q[:k], here[:k]), (q[-(behind // 3):], here[-(behind // 3):])] if behind >= 3 else [(q[:k], here[:k])]
        if "*" in here or len(diff) > 0.12 * len(q) or any(sum(x == y for x, y in zip(a, b)) < 0.6 * len(a) for a, b in ends):
            continue
        new = SeqFeature(SimpleLocation(0, 1, st), type="CDS")
        _set_span(new, lo, hi, n)
        rest = [g for g in top_parts(rec) if g is not f and slug_of(g) == slug and g.location.strand == st and is_piece_of_part(g, cards) and _overlap(g, new) >= 0.95 * _size(g)]
        if any(g is not f and g not in rest and cards.get(slug_of(g), {}).get("coding") and _overlap(g, new) > 0.2 * min(_size(g), _size(new)) for g in top_parts(rec)):
            continue
        for g in rest:
            old = str(g.qualifiers["label"][0])
            rec.features = [h for h in rec.features if h is not g and old not in map(str, h.qualifiers.get("parent", []))]
        kin = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
        _drop_changes(rec, raw)
        f.location = new.location
        _is_whole(f)
        label = c.get("name", slug) + (f" [{', '.join(diff)}]" if 0 < len(diff) <= 5 else f" [{len(diff)} changes]" if diff else "")
        label = rename(rec, f, label)
        for g in kin:
            if g in rec.features:
                g.qualifiers["parent"] = [label if str(x) == raw else x for x in g.qualifiers["parent"]]
        for t in diff if len(diff) <= 5 else []:
            at = 3 * (int(t[1:-1]) - 1)
            g = SeqFeature(SimpleLocation(0, 1, st), type="misc_feature", qualifiers={"label": [t], "parent": [label]})
            _set_span(g, *((lo + at, lo + at + 3) if st == 1 else (hi - at - 3, hi - at)), n)
            rec.features.append(g)


def true_starts(rec, cards: dict, own=()) -> None:
    """A reading frame that opens inside a promoter or its intron starts at its first ATG
    behind that part: what lies before is not translated."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    n = len(rec.seq)
    whole = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") in ("promoter", "intron") and not is_piece_of_part(g, cards)]
    ires = [g for g in top_parts(rec) if "IRES" in slug_of(g) and _size(g) >= 300]
    whole += ires
    whole += [g for g in own if g.location is not None and g.location.strand in (1, -1) and _size(g) >= 60
              and (g.type == "promoter" or g.type == "regulatory" and "promoter" in str(g.qualifiers.get("regulatory_class", "")) + own_label(g))]
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or f.location is None or "source" in f.type or f.location.strand not in (1, -1):
            continue
        plus, (s, e) = f.location.strand == 1, bounds(f, n)
        size = _size(f)
        first = s if plus else e
        cut = 0
        for g in whole:
            a, b = bounds(g, n)
            if g.location.strand == f.location.strand and (first - a) % n < _size(g):
                # the start codon an IRES brings along stands in its last bases
                cut = max(cut, ((b - s) % n if plus else (e - a) % n) + 1 - (12 if g in ires else 0))
        inside = [g for g in rec.features if g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding")
                  and g.location.strand == f.location.strand and _overlap(f, g) >= 0.9 * _size(g)]
        room = min(((bounds(g, n)[0] - s) % n if plus else (e - bounds(g, n)[1]) % n for g in inside), default=size - 90)
        # what lies before the first protein is the back of a gene read the other way: no protein
        before = SimpleLocation(s - 1, s - 1 + room) if plus else SimpleLocation(e - room, e)
        back = inside and room >= 60 and 0 <= before.start and before.end <= n and any(
            g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and g.location.strand == -f.location.strand
            and max(0, min(bounds(g, n)[1], before.end) - max(bounds(g, n)[0] - 1, before.start)) >= 0.6 * room for g in rec.features)
        if not back and (not cut or cut > 1500 or cut >= size):
            continue
        read = str(f.extract(rec.seq)).upper()
        at = room if back else next((k for k in range(cut + (-cut % 3), room + 1, 3) if read[k:k + 3] == "ATG"), None)
        if at is None:
            continue
        x, y = (s - 1 + at, s - 1 + size) if plus else (s - 1, s - 1 + size - at)
        x, y = (x - n, y - n) if x >= n else (x, y)
        st = f.location.strand
        f.location = SimpleLocation(x, y, st) if y <= n else CompoundLocation(
            [SimpleLocation(x, n, st), SimpleLocation(0, y - n, st)][::1 if plus else -1])
        # the unnamed stretch in front may run past the first part drawn inside
        was = re.match(r"\[(\d+) aa\]-", raw)
        aa = max((room - at) // 3, int(was[1]) - at // 3 if was else 0)
        new = re.sub(r"^\[\d+ aa\]-", f"[{aa} aa]-" if aa >= 10 else "", raw)
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]


def spliced_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene split by an intron the catalog knows (HygR of plant vectors): the piece drawn
    is one exon. When the rest of the protein is read on the other side of the intron, the
    gene is whole and is drawn from its start to its end."""
    from Bio.Seq import Seq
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
    from Bio.Seq import Seq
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


def exon_chains(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene written with several introns, as worm vectors have it: exon after exon of one
    protein, from its start to its end, on one strand. The pieces become the gene."""
    from Bio.Seq import Seq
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
        if miss > 0.05 * len(read) or _cells(cards[name]) == ["bacteria"] and cards[name].get("marker") or re.match(_PHAGE_GENE, name):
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
                        f". {kin[2]}".rstrip() if kin else "." if not changed else f", with {_join(paper_numbers(changed, card) or changed)}." if len(changed) <= 8 else f", with {len(changed)} changed residues.")})
    return out


def trim_pieces(rec, cards: dict, seqs: dict, halves: bool = True) -> list[dict]:
    """A piece of a gene found by its protein may run on into its neighbours, and the rest of
    the protein may lie elsewhere on the plasmid (a protein with another one inserted in it):
    cut the first to what matches, look for the second, and say what is there."""
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n, out = len(rec.seq), []
    parts = top_parts(rec)
    for f in list(parts):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*")
        span = piece_range(raw)
        if not span or len(q) < 55 or c.get("feature_type") != "CDS" or _size(f) < 90:
            continue
        dna = f.extract(rec.seq)
        best = None
        for k in range(3):
            t = str(dna[k:len(dna) - (len(dna) - k) % 3].translate())
            hits = [(i, p) for i in range(len(t) - 7) if (p := q.find(t[i:i + 8])) >= 0]
            if hits and (best is None or len(hits) > len(best[2])):
                best = (k, t, hits)
        if not best:
            continue
        k, t, hits = best
        (i, p), (j, r) = hits[0], hits[-1]
        while i > 0 and p > 0 and t[i - 1] == q[p - 1]:
            i, p = i - 1, p - 1
        j, r = j + 8, r + 8
        while j < len(t) and r < len(q) and t[j] == q[r]:
            j, r = j + 1, r + 1
        # changed residues near an end are no reason to cut it: only a stretch that is another protein's
        def foreign(a, b, least=5):
            m = min(len(a), len(b))
            return len(a) >= least and sum(x == y for x, y in zip(a[-m:] if m else "", b[-m:] if m else "")) < 0.4 * len(a)
        cut5 = i if foreign(t[:i], q[:p], 1 if p > 12 or c.get("name", "").startswith("lacZ") else 5) else 0
        tail = t[j:].rstrip("*")
        few = 1 if r < len(q) - 12 else 5
        cut3 = len(tail) if foreign(tail[::-1], q[r:][::-1][-len(tail) or None:], few) and foreign(tail, (q[r:] + " " * len(tail))[:len(tail)], few) else 0
        # the match may go on past the piece's edge
        s, e = bounds(f, n)
        wide = (rec.seq + rec.seq)[e:e + 90] if f.location.strand == 1 else (rec.seq + rec.seq)[(s - 91) % n:(s - 91) % n + 90].reverse_complement()
        more = 0
        if j == len(t) and (len(dna) - k) % 3 == 0 and s <= e and e + 90 <= n and s > 90:
            for x, y in zip(str(wide.translate()), q[r:]):
                if x != y:
                    break
                more += 1
        if more and 3 * r >= span[1] - 2:
            f.location = SimpleLocation(s - 1 - (3 * more if f.location.strand == -1 else 0), e + (3 * more if f.location.strand == 1 else 0), f.location.strand)
            j, r, cut3 = j + more, r + more, 0
            span = (span[0], 3 * r)
        if p == 0 and i == 1 and t[0] == "M":     # a start codon put before the part's first residue
            cut5 = 1
        if cut5 or cut3 or more:
            a = k + 3 * i if cut5 else 0
            b = _size(f) - (k + 3 * j) if cut3 else 0
            s, e = bounds(f, n)
            lo = s - 1 + (a if f.location.strand == 1 else b)
            _set_span(f, lo, lo + _size(f) - a - b, n)
            span = (3 * p + 1 if cut5 else span[0], 3 * r if cut3 else span[1])
            old = raw
            raw = re.sub(r"\(\d+-\d+\)", f"({span[0]}-{span[1]})", raw, count=1)
            s, e = bounds(f, n)
            keep = []
            for g in rec.features:
                if old in map(str, g.qualifiers.get("parent", [])):
                    if _overlap(f, g) < _size(g):
                        continue
                    g.qualifiers["parent"] = [raw]
                keep.append(g)
            rec.features = keep
            f.qualifiers["label"] = [raw]
            f.qualifiers["truncated"] = ["yes"]
        # the rest of the protein, exact, somewhere else
        if not halves or any(g is not f and slug_of(g) == slug for g in parts):
            continue
        head, end = q[:max(0, span[0] // 3)], q[(span[1] + 2) // 3:]
        rest, first = (head, 0) if len(head) >= len(end) else (end, len(q) - len(end))
        if len(rest) < 20:
            continue
        found = _read_elsewhere(rec, rest)
        if not found or found[3] < 0.6 * len(rest):
            continue
        # relatives of one length differ by a few residues: the one that fits what is read here gives the name
        if j - i == r - p and t[i:j] != q[p:r]:
            off = lambda s: sum(x != y for x, y in zip(t[i:j], s[p:r]))
            kin = [(off(s), o, s) for o, v in seqs.items() if o != slug and cards.get(o, {}).get("feature_type") == "CDS"
                   and len(s := (v or ("", ""))[1].rstrip("*")) == len(q) and s[first:first + len(rest)] == rest]
            if kin and min(kin)[0] < off(q):
                _, slug, q = min(kin)
                c, old = cards[slug], raw
                raw = f"{c.get('name', slug)} ({span[0]}-{span[1]})"
                for g in rec.features:
                    if old in map(str, g.qualifiers.get("parent", [])):
                        g.qualifiers["parent"] = [raw]
                f.qualifiers["label"], f.qualifiers["db_xref"] = [raw], [PART_IRI + slug]
        lo, hi, at, size = found
        st = f.location.strand
        a, b = 3 * (first + at) + 1, 3 * (first + at + size)
        name = _names(c, slug)
        way = _strand_of(rec, lo, hi, rest[at:at + size])
        g = SeqFeature(SimpleLocation(lo, hi, way), type="misc_feature")
        g.qualifiers = {"label": [f"{c.get('name', slug)} ({a}-{b})"], "db_xref": [PART_IRI + slug], "truncated": ["yes"], "split": ["yes"]}
        # the two follow each other without a base between them: one piece
        s, e = bounds(f, n)
        x, y = ((s, e, *span), (lo + 1, hi, a, b)) if a > span[0] else ((lo + 1, hi, a, b), (s, e, *span))
        if g.location.strand == st and s <= e and lo + 1 <= hi and y[2] == x[3] + 1 and (y[0] == x[1] + 1 if st == 1 else x[0] == y[1] + 1):
            old, joined = str(f.qualifiers["label"][0]), f"{c.get('name', slug)} ({x[2]}-{y[3]})"
            gone = [h for h in parts if h is not f and slug_of(h) == slug and piece_range(_label(h)) and _overlap(g, h) >= 0.5 * _size(h)]
            rec.features = [h for h in rec.features if not any(h is z for z in gone)]
            _set_span(f, min(s - 1, lo), max(e, hi), n)
            for h in rec.features:
                if old in map(str, h.qualifiers.get("parent", [])):
                    h.qualifiers["parent"] = [joined]
            f.qualifiers["label"], f.qualifiers["truncated"] = [joined], ["yes"]
            continue
        over = [h for h in parts if any(h is x for x in rec.features) and _overlap(g, h) >= 0.5 * _size(g)]
        # a short piece that several relatives share was named for one of them: this protein has it too
        if any(not piece_range(str(h.qualifiers["label"][0])) or cards.get(slug_of(h), {}).get("feature_type") != "CDS"
               or _overlap(g, h) < 0.9 * _size(h) for h in over):
            continue
        gone = {str(h.qualifiers["label"][0]) for h in over}
        rec.features = [x for x in rec.features if not any(x is h for h in over) and not gone & set(map(str, x.qualifiers.get("parent", [])))]
        rec.features.append(g)
        f.qualifiers["split"] = ["yes"]
        s, e = bounds(f, n)
        # from the end of the first part to the start of the second, as the gene is read
        front, back = ((s, e), (lo + 1, hi)) if a > span[0] else ((lo + 1, hi), (s, e))
        gap = (back[0] - 1 - front[1]) % n if st == 1 else (front[0] - 1 - back[1]) % n
        near = g.location.strand == st and gap <= 3000
        changed = [f"{q[p + x]}{p + x + 1}{t[i + x]}" for x in range(min(j - i, r - p)) if t[i + x] != q[p + x]] if j - i == r - p else []
        for u, v, p0, p1 in ((s, e, span[0] - 1, span[1]),):         # and those in the part that was drawn first
            own = rec.seq[u - 1:v] if u <= v else rec.seq[u - 1:] + rec.seq[:v]
            own = str(own if st == 1 else own.reverse_complement())
            if len(own) == p1 - p0 and p0 % 3 == 0:
                changed = sorted({*changed, *(f"{y0}{p0 // 3 + k + 1}{x0}" for k, (x0, y0) in enumerate(zip(_translate(rec, own), q[p0 // 3:p1 // 3])) if x0 != y0 and p0 // 3 + k)},
                                 key=lambda t: int(t[1:-1]))
        told = ""
        if 0 < len(changed) <= 5:
            told = f" It carries {_join(paper_numbers(changed, c) or changed)}."
        x, y = sorted([(lo + 1, hi, a, b), (s, e, span[0], span[1])], key=lambda v: v[2])
        # what lies between them may be the protein itself, with some residues left out or changed
        left, right = min(x[0], y[0]), max(x[1], y[1])
        if near and gap <= 180 and gap % 3 == 0 and left < right and right - left < 3 * len(q) + 60:
            whole = rec.seq[left - 1:right]
            whole = str((whole if st == 1 else whole.reverse_complement()).translate())
            p0, p1 = x[2] // 3, y[3] // 3
            want = q[p0:p1]
            cut = len(want) - len(whole)
            if "*" not in whole and cut >= 0:
                same = lambda k: sum(u == v for u, v in zip(whole[:k], want[:k])) + sum(u == v for u, v in zip(whole[k:], want[k + cut:]))
                k = max(range(len(whole) + 1), key=same)
                if same(k) >= 0.95 * len(whole):
                    raw, other = str(f.qualifiers["label"][0]), str(g.qualifiers["label"][0])
                    rec.features = [h for h in rec.features if h is not g and not {raw, other} & set(map(str, h.qualifiers.get("parent", [])))]
                    _set_span(f, left - 1, right, n)
                    d1, d2 = p0 + k + 1, p0 + k + cut
                    diff = [f"{want[i if i < k else i + cut]}{p0 + 1 + (i if i < k else i + cut)}{v}" for i, v in enumerate(whole) if want[i if i < k else i + cut] != v]
                    f.qualifiers["label"] = [f"{c.get('name', slug)}" + (f" [without {d1}-{d2}]" if cut else f" [{', '.join(diff)}]" if diff else "")]
                    f.type = "CDS"
                    for key in ("truncated", "split"):
                        f.qualifiers.pop(key, None)
                    if cut:
                        out.append({"kind": "broken", "tone": "check", "minor": False, "slug": slug, "start": left, "end": right, "score": 88,
                                    "title": f"{name} without residues {d1}\u2013{d2}",
                                    "text": f"The reading frame is open, but residues {d1}\u2013{d2} of the catalog's part are not here."
                                            + (f" It also carries {_join(diff)}." if 0 < len(diff) <= 6 else " The rest is the same." if not diff else "")})
                    continue
        if near and any(f", {gap:,} bp apart" in o["title"] and any(abs(o[k] - z) < 100 for k in ("start", "end") for z in (s, e, lo + 1, hi)) for o in out):
            continue                    # another form of the gene, told already
        lost = y[2] - 1 - x[3] - gap     # bases of the gene that are not here, where the two parts nearly meet
        if near and gap <= 60 and lost > 0 and lost % 3 and st == way:
            out.append({"kind": "broken", "tone": "check", "minor": False, "slug": slug, "start": min(x[0], y[0]), "end": max(x[1], y[1]), "score": 88,
                        "title": f"{name} with {lost} base{'s' * (lost > 1)} missing inside",
                        "text": f"They are missing behind residue {x[3] // 3} of {len(q)}, and the reading frame shifts there: the whole protein is not made."})
            continue
        # as many residues between them as the part has there, and other ones
        other = near and gap > 0 and gap % 3 == 0 and gap // 3 == y[2] // 3 - x[3] // 3 and _open_between(rec, f, g)
        out.append({"kind": "split", "tone": "found", "minor": False, "slug": slug, "start": s, "end": e, "score": 70,
                    "title": f"{name} with {gap // 3} other residues inside" if other else f"{name} with something put in" if near and _open_between(rec, f, g) else f"{name} is here in two parts" + (f", {gap:,} bp apart" if near else ""),
                    "text": f"Its residues {x[2] // 3 + 1}\u2013{x[3] // 3} are at {x[0]:,}\u2013{x[1]:,}, its residues "
                            f"{y[2] // 3 + 1}\u2013{y[3] // 3} at {y[0]:,}\u2013{y[1]:,}."
                            + (" One reading frame runs through both and through what lies between them." if near and not other and _open_between(rec, f, g) else f" As many residues stand between them as in the catalog's part, but they are not the same." if other else "") + told})
    return out


def _left_out(q: str, read: str):
    """The long stretches of protein ``q`` that ``read`` lacks, and the residues of ``q`` where the two differ
    besides, both from 1; None when ``read`` is not ``q`` from its first to its last residue."""
    from Bio.Align import PairwiseAligner, substitution_matrices
    if read[:1] != "M" or not 0.3 * len(q) <= len(read) <= len(q) - 10 or set(read + q) - set("ACDEFGHIKLMNPQRSTVWY") \
            or sum(x == y for x, y in zip(read[:9], q)) < 7 or read[-9:] != q[-9:]:
        return None
    al = PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    blocks = list(zip(*al.align(q, read)[0].aligned))
    gone, other = [], set()
    for (a, b), (x, _) in blocks:
        other |= {a + i + 1 for i in range(b - a) if q[a + i] != read[x + i]}
    for ((_, a), (_, x)), ((b, _), (y, _)) in zip(blocks, blocks[1:]):
        if b - a >= 10 and x == y:
            gone.append((int(a) + 1, int(b)))
        elif b - a >= 10 or y - x >= 10:
            return None
        else:
            other |= set(range(a + 1, max(a + 1, b) + 1))
    return (gone, sorted(map(int, other))) if 1 <= len(gone) <= 2 and len(other) <= 0.05 * len(read) else None


def shortened_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene from its start codon to its stop, with a stretch of it left out and the reading frame kept: the
    piece behind the gap is drawn by the engine, and what stands before it is the same protein."""
    n, out = len(rec.seq), []
    for f in top_parts(rec):
        slug, raw, st = slug_of(f), str(f.qualifiers["label"][0]), f.location.strand
        c, q, span = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*"), piece_range(raw)
        if not span or c.get("feature_type") != "CDS" or len(q) < 100 or span[0] <= 60 or span[0] % 3 != 1 or st not in (1, -1) \
                or slug.startswith("lacZ") or len(f.location.parts) > 1 or f not in rec.features:
            continue
        ahead, (s, e) = 3 * _frame_before(f, rec), bounds(f, n)
        lo, hi = (s - 1 - ahead, e) if st == 1 else (s - 1, e + ahead)
        if not ahead or lo < 0 or hi > n:
            continue
        # from the start codon to the stop, which may stand right behind the piece
        a, b = (lo, min(n, hi + 45)) if st == 1 else (max(0, lo - 45), hi)
        text = rec.seq[a:b] if st == 1 else rec.seq[a:b].reverse_complement()
        read, stop, _ = str(text[:len(text) // 3 * 3].translate()).partition("*")
        twins = [q, *((seqs.get(slug_of(g)) or ("", ""))[1] for g in top_parts(rec) if g is not f and g.location.strand == st)]
        # the gene's own start codon, which need not be the first ATG of the frame
        head = next((i for i, x in enumerate(read) if x == "M" and any(p and sum(u == v for u, v in zip(read[i:i + 9], p)) >= 7 for p in twins)), 0)
        read = read[head:]
        lo, hi = (lo + 3 * head, lo + 3 * (head + len(read))) if st == 1 else (hi - 3 * (head + len(read)), hi - 3 * head)
        # what stands before the gap may be drawn as a piece too, of this part or of its twin
        others = [g for g in top_parts(rec) if g is not f and piece_range(str(g.qualifiers["label"][0])) and g.location.strand == st
                  and cards.get(slug_of(g), {}).get("feature_type") == "CDS" and lo <= bounds(g, n)[0] - 1 < bounds(g, n)[1] <= hi + 3]
        if any(g is not f and g not in others and slug_of(g) == slug for g in top_parts(rec)):
            continue
        fits = []
        for one in dict.fromkeys([slug, *map(slug_of, others)]) if stop else ():
            p = (seqs.get(one) or ("", ""))[1].rstrip("*")
            if len(p) >= 100 and (found := _left_out(p, read)):
                fits.append((len(found[1]), one, found))
        if not fits:
            continue
        _, one, found = min(fits, key=lambda x: x[0])
        if one != slug:                     # the twin is the closer of the two
            f.qualifiers["db_xref"] = next(g for g in others if slug_of(g) == one).qualifiers["db_xref"]
            slug, c = one, cards.get(one, {})
        gone, other = found
        dropped = {raw, *(str(g.qualifiers["label"][0]) for g in others)}
        rec.features = [g for g in rec.features if g not in others and not dropped & set(map(str, g.qualifiers.get("parent", [])))]
        _set_span(f, lo, hi, n)
        f.type = "CDS"
        for key in ("truncated", "partial_match", "truncated_original_type", "tier"):
            f.qualifiers.pop(key, None)
        rename(rec, f, f"{c.get('name', slug)} [without {', '.join(f'{x}-{y}' for x, y in gone)}]")
        stretch = _join([f"{x}\u2013{y}" for x, y in gone])
        near = "" if not other else f" Residue {other[0]} differs as well." if len(other) == 1 else \
            f" Residues {other[0]}\u2013{other[-1]} differ as well." if other[-1] - other[0] < 10 else f" {len(other)} other residues differ as well."
        out.append({"kind": "broken", "tone": "check", "minor": False, "slug": slug, "start": lo + 1, "end": hi, "score": 88,
                    "title": f"{_names(c, slug)} without residues {stretch}",
                    "text": f"The reading frame is open from its start codon to its stop codon, but residues {stretch} of the catalog's part are not here.{near}"})
    return out


def _read_elsewhere(rec, prot: str):
    """The longest exact run (12 residues or more) of ``prot`` in the six frames: (lo, hi, where in ``prot``, residues)."""
    n, best = len(rec.seq), None
    for st, s in ((1, rec.seq), (-1, rec.seq.reverse_complement())):
        for k in range(3):
            t = str(s[k:n - (n - k) % 3].translate())
            for p in range(0, len(prot) - 11, 4):
                i = t.find(prot[p:p + 12])
                if i < 0:
                    continue
                a, b, u = p, p + 12, i
                while a > 0 and u > 0 and t[u - 1] == prot[a - 1]:
                    a, u = a - 1, u - 1
                while b < len(prot) and u + b - a < len(t) and t[u + b - a] == prot[b]:
                    b += 1
                x, y = k + 3 * u, k + 3 * (u + b - a)
                if best is None or b - a > best[3]:
                    best = (x, y, a, b - a) if st == 1 else (n - y, n - x, a, b - a)
    return best


def _strand_of(rec, lo: int, hi: int, prot: str) -> int:
    return 1 if str(rec.seq[lo:hi].translate()) == prot else -1


def _open_between(rec, f, g) -> bool:
    """One reading frame runs through both pieces."""
    n = len(rec.seq)
    (a, b), (c, d) = sorted((bounds(f, n), bounds(g, n)))
    if a > b or c > d or (d - a + 1) % 3:
        return False
    dna = rec.seq[a - 1:d] if f.location.strand == 1 else rec.seq[a - 1:d].reverse_complement()
    return "*" not in str(dna.translate())[:-1]


def without_introns(rec, cards: dict) -> None:
    """A gene with introns is found by its protein too, on a copy that has none: that copy
    is the plain gene, which is drawn beside it."""
    parts = top_parts(rec)
    gone = [f for f in parts if cards.get(slug_of(f), {}).get("feature_type") == "gene" and _size(f) < 0.9 * cards[slug_of(f)].get("bp", 0)
            and any(g is not f and cards.get(slug_of(g), {}).get("coding") and _overlap(f, g) >= 0.8 * _size(f) for g in parts)]
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone)
                    and not names & set(map(str, f.qualifiers.get("parent", [])))]


def only_ends(rec, cards: dict, seqs: dict) -> None:
    """Changes that belong to the joint, not to the part: the last residue of a protein that
    is fused to another one, and the first residues of a tag right behind an intron."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    ring = str(rec.seq).upper()
    back = ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    for f in top_parts(rec):
        c, prot = cards.get(slug_of(f), {}), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        raw = str(f.qualifiers["label"][0])
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        if not prot or dna or not residues or is_piece_of_part(f, cards):
            continue
        s, e = bounds(f, n)
        text, at = (ring, s - 1) if f.location.strand == 1 else (back, n - e)
        text += text if circular else ""
        after = text[at + _size(f):at + _size(f) + 3]
        keep = []
        gone = {int(m[1]) for t in residues if (m := re.fullmatch(r"[A-Z](\d+)[A-Z]", t))}
        last = len(prot)                # changes that run up to the joint without a break belong to it
        while last in gone and last > len(prot) - 5:
            last -= 1
        if last < len(prot) and last - 1 in gone:       # one residue that is the same by chance
            last -= 2
        for t in residues:
            m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", t)
            i = int(m[2]) if m else 0
            if m and i > last and after not in ("TAA", "TAG", "TGA", ""):
                continue
            # the first two residues of a tag are often those of the linker or the exon before it
            if m and i <= 2 and len(prot) <= 45 and c.get("feature_type") != "CDS":
                continue
            here = at + 3 * (i - 1) - max(0, 3 * len(prot) - _size(f))      # the first residues may lie in the exon before
            if m and i <= 3 and text[here:here + 3] in ("CAG", "TAG") and text[max(0, here - 4):here].count("T") >= 3 \
                    and any("GT" in text[max(0, here - k):max(0, here - k) + 2] for k in range(40, 200)):
                continue
            keep.append(t)
        if len(keep) < len(residues):
            f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"At the joint with what lies beside it: {', '.join(t for t in residues if t not in keep)}."]
            rename(rec, f, c["name"] + (f" [{', '.join(keep)}]" if keep else ""))


def complete_domains(rec, cards: dict, seqs: dict) -> None:
    """A tag drawn as a piece although every residue of it is here."""
    n = len(rec.seq)
    ring = rec.seq + rec.seq
    for f in top_parts(rec):
        c, q = cards.get(slug_of(f), {}), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        span = piece_range(str(f.qualifiers["label"][0]))
        if not span or not 8 <= len(q) <= 80 or c.get("feature_type") == "CDS" or (span[0] - 1) % 3:
            continue
        s, e = bounds(f, n)
        size = 3 * len(q)
        lo = s - 1 - (span[0] - 1) if f.location.strand == 1 else e + span[0] - 1 - size
        if (lo < 0 or lo + size > n) and rec.annotations.get("topology") != "circular":
            continue
        dna = ring[lo % n:lo % n + size]
        got = str((dna if f.location.strand == 1 else dna.reverse_complement()).translate())
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y]
        ends = sum(x != y for x, y in [*zip(q[:3], got[:3]), *zip(q[-3:], got[-3:])])
        if len(got) == len(q) and len(diff) <= 0.15 * len(q) and "*" not in got and ends < 2:
            _set_span(f, lo, lo + size, n)
            for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
                f.qualifiers.pop(k, None)
            rename(rec, f, c["name"] + (f" [{', '.join(diff)}]" if diff else ""))


def cut_tails(rec, seqs: dict) -> None:
    """A changed protein is drawn as far as it is that protein."""
    from Bio.SeqFeature import SimpleLocation
    n = len(rec.seq)
    # a protein that lost its last residues in a fusion: what follows is the partner, no change
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        if len(q) < 100 or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\]$", raw) or _size(f) != 3 * len(q) or len(f.location.parts) > 1:
            continue
        got = str(f.extract(rec.seq).translate())
        diff = [i for i, (x, y) in enumerate(zip(q, got)) if x != y]
        tail = [i for i in diff if i >= len(q) - 8]
        if len(got) != len(q) or len(tail) < 4 or "*" in got:
            continue
        cut = tail[0]
        rest = [f"{q[i]}{i + 1}{got[i]}" for i in diff if 0 < i < cut]
        if not rest:                    # ``differences`` tells how it ends
            continue
        s, e = bounds(f, n)
        gone = 3 * (len(q) - cut)
        f.location = SimpleLocation(s - 1, e - gone, 1) if f.location.strand == 1 else SimpleLocation(s - 1 + gone, e, -1)
        plain = raw.rpartition(" [")[0]
        _drop_changes(rec, raw)
        rename(rec, f, plain + (f" [{', '.join(rest)}]" if 0 < len(rest) <= 5 else f" [{len(rest)} changes]" if rest else ""))
