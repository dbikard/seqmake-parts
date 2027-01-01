"""Tags that are not in the reading frame of any protein."""
from __future__ import annotations

import re

from record import _called, _label, _names, _overlap_span, _size, bounds, is_piece_of_part, slug_of, top_parts


def _behind_stop(x, g, text: str, n: int, st: int, circular: bool) -> bool:
    """A stop codon in the frame of gene ``g`` lies between it and the tag ``x`` behind it."""
    first = lambda f: bounds(f, n)[0] - 1 if st == 1 else n - bounds(f, n)[1]
    a, t = first(g), first(x)
    if (a - t) % n <= 150:              # in front of the gene
        return False
    t += n if t < a else 0
    ring = text + text if circular else text
    return any(ring[i:i + 3] in ("TAA", "TAG", "TGA") for i in range(a, t - 2, 3))


def _frame_in_front(text: str, at: int, parts: list, n: int) -> tuple[int, int] | None:
    """The longest reading frame of 100 residues or more, from an ATG, whose stop codon lies in the 300 bases before
    a tag at ``at``: (its stop, its start). None unless the tag's own frame is closed there as well, with
    no start codon between that stop and the tag, and nothing between that starts or ends a transcript."""
    stops = ("TAA", "TAG", "TGA")
    inside = lambda i, kinds: any(c.get("feature_type") in kinds and (i % n - a) % n < size for (a, size), c in parts)
    own = next((i for i in range(at - 3, max(-1, at - 304), -3) if text[i:i + 3] in stops), None)
    if own is None or any(text[k:k + 3] == "ATG" for k in range(own, at, 3)):
        return None
    # GTG and TTG start a protein only behind a ribosome binding site
    if any(text[k:k + 3] in ("GTG", "TTG") and any(inside(k - d, ("RBS",)) for d in range(4, 16)) for k in range(own, at, 3)):
        return None
    best = None
    for i in range(at - 3, max(2, at - 304), -1):
        if text[i:i + 3] not in stops:
            continue
        k, met = i - 3, None
        while k >= max(0, i - 9000) and text[k:k + 3] not in stops:
            # an ATG inside a promoter is not where the protein starts
            if text[k:k + 3] == "ATG" and not inside(k, ("promoter",)):
                met = k
            k -= 3
        # in the frame of the tag 100 residues are enough, in another one a chance frame is longer
        if met is not None and (i - met) // 3 >= (100 if (at - i) % 3 == 0 else 150) and (best is None or i - met > best[0] - best[1]):
            best = i, met
    if best is None or any(inside(j, ("promoter", "terminator", "polyA_signal")) for j in range(best[0] + 3, at)):
        return None
    return best


def unfused_tags(rec, cards: dict) -> list[dict]:
    """A short tag behind the stop codon of the gene in front of it, in no frame that starts
    in between: it is on the plasmid, but not on that protein."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    introns = [g for g in rec.features if g.location is not None and (cards.get(slug_of(g), {}).get("feature_type") == "intron" or "intron" in _label(g))]
    ring = str(rec.seq).upper()
    back = ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    stops = ("TAA", "TAG", "TGA")
    genes = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") == "CDS" and _size(f) >= 300
             and not is_piece_of_part(f, cards) and not re.match("ccdB|sacB|lacZ|cat", slug_of(f))]     # those a cloning takes out
    out = []
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if c.get("feature_type") != "protein_domain" or _size(f) > 135 or is_piece_of_part(f, cards) \
                or re.search("gp41|linker|signal", slug_of(f), re.I):       # gp41's is a rest of HIV's env gene in lentiviral vectors, no tag
            continue
        st, what = f.location.strand, "site" if re.search("site", _names(c, slug_of(f))) else "tag"
        s, e = bounds(f, n)
        first = lambda g: bounds(g, n)[0] - 1 if st == 1 else n - bounds(g, n)[1]      # 0-based start, read along its strand
        tag, text = first(f), ring if st == 1 else back
        near = [(d, g) for g in genes if g.location.strand == st
                and 0 <= (d := (tag - first(g) - _size(g)) % n) <= 300 and (circular or tag >= first(g) + _size(g))]
        # a tag in front of an insert, with a stop codon right behind it
        ring3, at = (text * 3, tag + n) if circular else (text, tag)
        i = at
        while i >= max(0, at - 180) and ring3[i:i + 3] not in stops:
            i -= 3
        met = next((k for k in range(i, at + 1, 3) if ring3[k:k + 3] == "ATG"), None) if i >= 0 and ring3[i:i + 3] in stops else None
        shut = next((k for k in range(at + _size(f), at + _size(f) + 10, 3) if ring3[k:k + 3] in stops), None)
        inside = met is not None and any(g.location.strand == st and g is not f and cards.get(slug_of(g), {}).get("coding") and _size(g) >= 150
                                         and (met % n - first(g)) % n < _size(g) and (met % n - first(g)) % 3 for g in top_parts(rec))
        # or inside a long frame of another reading: that is the gene there
        inside = inside or met is not None and met >= 303 and any(not {ring3[k:k + 3] for k in range(met + d - 300, met + d, 3)} & set(stops) for d in (1, 2))
        # behind a place for an insert, the stop codon is where it belongs
        if not near and met is not None and at - met <= 60 and not inside and shut is not None and not introns and not re.search("2A$|linker|signal|intein|NLS|NES", slug_of(f), re.I) and not any(
                g is not f and _size(g) >= 90 and g.type not in ("misc_feature",) and (first(g) - shut % n) % n <= 300 and cards.get(slug_of(g), {}).get("feature_type") in ("terminator", "promoter", "rep_origin")
                for g in top_parts(rec)):
            f.qualifiers["unfused"] = ["yes"]
            out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 46,
                        "title": f"A stop codon stands behind the {_names(c, slug_of(f))}",
                        "text": f"The reading frame that holds it starts with an ATG and ends after {(shut - met) // 3} residues, so what follows is not fused to the tag."})
            continue
        if not near:
            # behind an insert no part explains: a frame of 100 residues or more ends shortly before the tag
            splice = [x for x in introns if (tag - first(x)) % n < 9000 and _size(x) < 9000 and not re.search(r"^CAG|^CBh|^chimeric|_5UTR", slug_of(x))]
            if splice or re.search("2A$|linker|signal|intein|NLS|NES", slug_of(f), re.I):
                continue
            ring2, at = (text * 3, tag + n) if circular else (text, tag)
            found = _frame_in_front(ring2, at, [((first(x), _size(x)), cards.get(slug_of(x), {})) for x in top_parts(rec) if x.location.strand == st and x is not f], n)
            if not found:
                continue
            i, first_met = found
            size = i - first_met
            lo = first_met % n if st == 1 else (-first_met - size) % n
            if any(g.location.strand == -st and cards.get(slug_of(g), {}).get("coding") and _overlap_span(g, lo, lo + size, n) >= 90 for g in top_parts(rec)):
                continue                # that frame is the back of a gene
            if any(slug_of(g) == "ccdB" and g.location.strand == st and _overlap_span(g, lo, lo + size, n) >= 30 for g in top_parts(rec)):
                continue                # the insert takes the place of ccdB and of its stop codon
            again = any((slug_of(x) == slug_of(f) or slug_of(x).endswith("xHis") and slug_of(f).endswith("xHis")) and x is not f and x.location is not None and x.location.strand == st
                        and 0 <= (first(x) - first_met) % n < size for x in rec.features)     # another copy of the tag is on it
            away = at - i - 3
            f.qualifiers["unfused"] = ["yes"]
            out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 44,
                        "title": f"A stop codon lies before the {_names(c, slug_of(f))}" + (f" at {s:,}\u2013{e:,}" if again else ""),
                        "text": "The open reading frame in front of it ends "
                                + (f"{away:,} base{'s' * (away > 1)} before {'this copy of ' if again else ''}the {what}." if away else f"right before {'this copy of ' if again else ''}the {what}.")})
            continue
        if re.search("2A$|linker|signal|intein|NLS|NES", slug_of(f), re.I):
            continue                    # no tag: it serves the protein it is read with
        d, g = min(near, key=lambda x: x[0])
        # the protein may carry another copy of the same tag
        again = any((slug_of(x) == slug_of(f) or slug_of(x).endswith("xHis") and slug_of(f).endswith("xHis")) and bounds(x, n) != (s, e) and x.location.strand == st
                    and min((first(x) - first(g)) % n, (first(g) - first(x)) % n) <= _size(g) + 150 and not _behind_stop(x, g, text, n, st, circular) for x in rec.features if x.location is not None)
        text = text + text if circular else text
        a = first(g)
        if any(0 <= (first(x) - a) % n < _size(g) + d for x in introns):
            continue                    # a splice may skip the stop codon
        end = next((i for i in range(a, a + _size(g) + d + 3, 3) if text[i:i + 3] in stops), None)
        if end is None or end < a + _size(g) - 6:       # reads through to the tag, or a broken gene
            continue
        at = a + _size(g) + d                           # the tag's first base
        if end + 3 > at:
            continue
        # from the tag back to the gene's stop: a start codon of its own makes it another protein's tag
        own = False
        for i in range(at, end, -3):
            if text[i:i + 3] in stops:
                break
            own = own or text[i:i + 3] in ("ATG", "GTG", "TTG")
        if own:
            continue
        tag_name, gene = _names(c, slug_of(f)), _called(g, cards)
        f.qualifiers["unfused"] = ["yes"]
        if end > a + _size(g):
            gene, short = f"The reading frame of {gene}", gene
        else:
            short = gene
        out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 45,
                    "title": f"The {tag_name}{f' at {s:,}\u2013{e:,}' if again else ''} is not on {short}",
                    "text": f"{gene} ends at its stop codon, " + (f"{gap:,} base{'s' * (gap > 1)}" if (gap := at - end - 3) else "right") + f" before {'this copy of ' if again else ''}the {what}."})
    # copies of one tag in a row (3xFLAG) are told once
    return [x for k, x in enumerate(out) if not any(y["title"] == x["title"] and y["kind"] == "unfused" and abs(y["start"] - x["start"]) < 200 for y in out[:k])]
