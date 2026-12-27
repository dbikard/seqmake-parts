"""What is said about a plasmid's parts: pieces, differences, broken markers, tags left out, repeats."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.qualifiers import is_minor

from record import (
    glows, edits, _called, K, MIN_PIECE_BP, MIN_REPEAT_BP, _covered, _covered_by, _join, _label, _names, _overlap, _overlap_span, _pct,
    _size, _set_span, _translate, followed, bounds, coverage_mask, is_piece_of_part, own_label, paper_numbers, rename, slug_of, top_parts)
from facts import profile, replicates
from naming import known_form
from genes import _frame_before, _runs_in, _stops_after, first_exon, split_gene


def also_in(slug: str, a: int, b: int, cards: dict, seqs: dict) -> list[str]:
    """Names of the other parts that hold bases a-b (from 1) of this one: compared as
    protein when the part is kept as one, else as DNA on either strand."""
    dna, prot = seqs.get(slug, ("", ""))
    key, i = (prot[(a - 1) // 3:b // 3], 1) if prot else (dna.split("|")[0][a - 1:b], 0)
    if len(key) < 15:
        return []
    return sorted({_names(cards.get(k, {}), k) for k, v in seqs.items() if k != slug and key in v[i]})


def _changes_of_piece(f, a: int, b: int, seq: tuple | None, rec) -> str:
    """The residues in which a piece of a gene differs from the catalog's, when the two line up."""
    prot = (seq[1] or "").rstrip("*") if seq else ""
    if not prot or b > 3 * len(prot) + 3 or _size(f) != b - a + 1:
        return ""
    skip = -(a - 1) % 3
    first = (a - 1 + skip) // 3
    read = str(f.extract(rec.seq))[skip:]
    got = str(type(rec.seq)(read[:len(read) // 3 * 3]).translate())
    diff = [f"{x}{first + i + 1}{y}" for i, (x, y) in enumerate(zip(prot[first:], got)) if x != y and not (first + i == 0) and not (first + i == 1 and x + y == "VM")]      # M-S-K where the part has M-V-S-K
    # changes packed at an end: the match was carried past a gap, they are no changes of these residues
    near = lambda run: len(run) >= 4 and abs(int(run[-1][1:-1]) - int(run[0][1:-1])) <= 2 * len(run)
    last, other = first + len(got), ""
    for k in range(len(diff), 3, -1):
        if near(diff[-k:]) and last - int(diff[-1][1:-1]) <= 3:
            other = f"other residues from {diff[-k][1:-1]} on" if k >= 6 else ""
            diff = diff[:-k]
            break
        if near(diff[:k]) and int(diff[0][1:-1]) - first <= 3:
            other = f"other residues up to {diff[k - 1][1:-1]}" if k >= 6 else ""
            diff = diff[k:]
            break
    if len(diff) > max(3, len(got) // 10):
        return ""
    return _join((diff if len(diff) <= 6 else [f"{len(diff)} changed residues"]) + [other] * bool(other)) if diff or other else ""


def _one_intron(rec, f, a: int, b: int, rest: tuple) -> bool:
    """Between two stretches of a protein, in their order, stands an intron of 40 to 150 bases: a cut from GT to AG
    leaves a reading frame of the right length."""
    n, st, (s, e), (x, y, u, v) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq)), rest
    if s > e or u > v:
        return False
    (p, q, lo, _), (p2, _, lo2, _) = sorted([(a, b, s, e), (x, y, u, v)])
    first, second = ((s, e), (u, v)) if (p, q) == (a, b) else ((u, v), (s, e))
    if st == 1 and first[1] >= second[0] or st == -1 and second[1] >= first[0] or (p - 1) % 3:
        return False
    text = rec.seq[first[0] - 1:second[1]] if st == 1 else rec.seq[second[0] - 1:first[1]].reverse_complement()
    text, want = str(text).upper(), p2 - p              # from the start of one to the start of the other, in the protein
    at = (second[0] - first[0]) if st == 1 else (first[1] - second[1])
    extra = at - want
    if not 38 <= extra <= 160 or "*" not in _translate(rec, text):
        return False
    inner = text[first[1] - first[0] - 8:at + 8]
    shift = first[1] - first[0] - 8
    for m in re.finditer("(?=GT[AG])", inner):
        for size in range(max(38, extra - 6), extra + 7):
            cut = inner[m.start():m.start() + size]
            if len(cut) == size and cut.endswith("AG") and (extra - size) % 3 == 0 \
                    and "*" not in _translate(rec, text[:shift + m.start()] + text[shift + m.start() + size:]).rstrip("*"):
                return True
    return False


def _turned_round(rec, f, a: int, b: int, rest: tuple) -> bool:
    """The end of a protein is read before its beginning, close by and in one open frame."""
    n, (s, e), st = len(rec.seq), bounds(f, len(rec.seq)), f.location.strand
    x, y, u, v = rest
    late, early = ((a, b, s, e), (x, y, u, v)) if a > x else ((x, y, u, v), (a, b, s, e))
    if late[0] <= early[1] or st not in (1, -1):
        return False
    lo, hi = (late[2], early[3]) if st == 1 else (early[2], late[3])
    size, apart = (hi - lo) % n + 1, ((early[2] - late[3]) if st == 1 else (late[2] - early[3])) % n
    if apart > 400 or size > 1200:
        return False
    read = (rec.seq + rec.seq)[lo - 1:lo - 1 + size]
    read = str(read if st == 1 else read.reverse_complement())[(1 - late[0]) % 3:]
    first = ((early[2] - late[2]) if st == 1 else (late[3] - early[3])) % n
    return (first - early[0] + late[0]) % 3 == 0 and "*" not in _translate(rec, read)


def _open_between(rec, f, a: int, b: int, rest) -> bool:
    """One open frame joins the piece and the other stretch of the protein, about as far apart as in the
    protein itself: it is not broken, but another protein that shares both."""
    x, y, u, v = rest
    n, st, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    if s > e or u > v:
        return False
    lo, hi = min(s, u), max(e, v)
    text = rec.seq[lo - 1:hi] if st == 1 else rec.seq[lo - 1:hi].reverse_complement()
    here = (u - s) if st == 1 else (e - v)          # from the start of one to the start of the other
    first = a if here > 0 else x
    if (here - (x - a)) % 3 or abs(here - (x - a)) > 0.15 * max(abs(x - a), 300):
        return False
    return "*" not in _translate(rec, str(text)[-(first - 1) % 3:])


def _dark(f, a: int, part, rec) -> str:
    """The three residues of the chromophore, when residue 66 or 67 of GFP is one that makes none."""
    q = (part or ("", ""))[1] or ""
    m = re.search(r"(?:VTT[LF]|LS[PH].F).[YWHF]G", q)
    i = m.end() - 3 - (a - 1) // 3 if m else -1
    here = _translate(rec, str(f.extract(rec.seq))[-(a - 1) % 3:])[i:i + 3] if i >= 0 and (a - 1) % 3 == 0 else ""
    return here if len(here) == 3 and (here[1] not in "YWHF" or here[2] != "G") else ""


def _begins(f, rec) -> bool:
    """A start codon stands at the first bases of the feature or just before them, in its frame."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq + rec.seq + rec.seq
    text = str(ring[n + s - 1 - 30:n + s + 5] if f.location.strand != -1 else ring[n + e - 6:n + e + 30].reverse_complement()).upper()
    return any(text[i:i + 3] == "ATG" for i in range(0, 36, 3))


def turned_glows(rec, cards: dict, finds: list[dict]) -> None:
    """A fluorescent protein whose second half comes first, in one reading frame: a circularly permuted one, no scraps."""
    n, ring = len(rec.seq), rec.seq + rec.seq
    shining = [f for f in top_parts(rec) if glows(cards.get(slug_of(f), {})) and slug_of(f) != "cpEGFP" and piece_range(str(f.qualifiers["label"][0]))]
    for f in shining:
        for g in shining:
            a, b = (piece_range(str(x.qualifiers["label"][0])) for x in (f, g))
            if f is g or slug_of(f) != slug_of(g) or f.location.strand != g.location.strand or a[0] < 380 or b[1] > 560 or b[0] > 200:
                continue
            (s, e), (x, y) = bounds(f, n), bounds(g, n)
            lo, hi = (s, y) if f.location.strand == 1 else (x, e)
            size, apart = (hi - lo) % n + 1, ((x - e) if f.location.strand == 1 else (s - y)) % n
            if apart > 360 or size % 3 or any("ermuted" in z["title"] and z["start"] <= hi and lo <= z["end"] for z in finds):
                continue                    # told already, by its name
            read = ring[lo - 1:lo - 1 + size]
            lead = (1 - a[0]) % 3
            if "*" in _translate(rec, str(read if f.location.strand == 1 else read.reverse_complement())[lead:]):
                continue
            name = _names(cards[slug_of(f)], slug_of(f))
            inner = [h for h in top_parts(rec) if h not in (f, g) and is_piece_of_part(h, cards) and cards.get(slug_of(h), {}).get("coding") and _overlap_span(h, lo, hi, n) >= 0.9 * _size(h)]
            gone = {(bounds(h, n), slug_of(h)) for h in inner}
            finds[:] = [z for z in finds if not (z["kind"] == "piece" and (z["slug"] == slug_of(f) and z["start"] in (s, x) or ((z["start"], z["end"]), z["slug"]) in gone))]
            rec.features = [h for h in rec.features if h not in inner]
            finds.append({"kind": "piece", "tone": "found", "minor": False, "score": 64, "slug": slug_of(f), "start": lo, "end": hi,
                          "title": "A circularly permuted fluorescent protein",
                          "text": f"Its second half comes first: what matches {name} from residue {(a[0] + 2) // 3} on is at {s:,}\u2013{e:,}, "
                                  f"and what matches its first half at {x:,}\u2013{y:,}, in one reading frame. Many fluorescent sensors are built this way. "
                                  "Relatives of this protein have the same stretches, so the colour is not certain."})
            return


def pieces(rec, cards: dict, seqs: dict) -> list[dict]:
    """A piece of a part, where nothing whole explains the same bases."""
    n = len(rec.seq)
    parts = top_parts(rec)
    whole = [f for f in parts if not is_piece_of_part(f, cards)]
    mask = coverage_mask(whole, n)
    whole_slugs = {slug_of(f) for f in whole if _size(f) >= 0.97 * (cards.get(slug_of(f), {}).get("bp") or 1)}
    by_slug: dict[str, list] = {}
    out = []
    for f in parts:
        c = cards.get(slug_of(f), {})
        if c.get("feature_type") == "CDS" and is_piece_of_part(f, cards) and not f.qualifiers.get("split") and slug_of(f) not in whole_slugs \
                and not c.get("marker") and not slug_of(f).startswith("lacZ") and (two := first_exon(f, (seqs.get(slug_of(f)) or ("", ""))[1], rec)):
            a, b, x, y, same = two
            size = len(seqs[slug_of(f)][1].rstrip("*"))
            f.qualifiers["split"] = ["yes"]
            _set_span(f, x - 1, x + (y - x) % n, n)     # drawn as far as the exon goes
            rename(rec, f, f"{c.get('name', slug_of(f))} ({3 * size - _size(f) + 1}-{3 * size})")
            out.append({"kind": "piece", "tone": "found", "minor": True, "slug": slug_of(f), "start": min(a, x), "end": max(b, y), "score": 40,
                        "title": f"{_names(c, slug_of(f))} is split by an intron",
                        "text": f"Its first exon is at {a:,}\u2013{b:,}, its second at {x:,}\u2013{y:,}. Joined, they encode {size} residues, "
                                + ("all of them those of the catalog's part." if same == size else f"{same} of them the same as in the catalog's part.")})
            continue
        if not is_piece_of_part(f, cards) or c.get("mcs") or _covered(f, mask) > (0.3 if c.get("coding") else 0.6) or f.qualifiers.get("split") or slug_of(f) == "bom":
            continue
        s, e = bounds(f, n)
        # the spacer between two lox sites of a Cre switch comes from an intron
        lox = [bounds(g, n) for g in parts if re.match("(TATA)?lox", slug_of(g))]
        if _size(f) <= 60 and any((s - y) % n <= 15 for _, y in lox) and any((x - e) % n <= 15 for x, _ in lox):
            continue
        # told with the larger piece it lies in
        if not c.get("coding") and any(g is not f and is_piece_of_part(g, cards) and slug_of(g) != slug_of(f) and _size(g) > _size(f) and _overlap(f, g) >= 0.95 * _size(f)
                                       and g.location.strand == f.location.strand for g in parts):
            continue
        by_slug.setdefault((slug_of(f), f.location.strand), []).append(f)      # those read the other way are another copy
    for (slug, _), fs in by_slug.items():
        c = cards.get(slug, {})
        big = [f for f in fs if _size(f) >= MIN_PIECE_BP]
        if not big or not c.get("bp"):
            continue
        big.sort(key=_size, reverse=True)
        f = big[0]
        held = set()                    # two copies of the same stretch count once
        for g in big:
            u, v = piece_range(str(g.qualifiers["label"][0])) or (0, 0)
            held.update(range(u, v + 1))
        total = min(1.0, len(held) / c["bp"])
        a, b = piece_range(str(f.qualifiers["label"][0]))
        name = _names(c, slug)
        s, e = bounds(f, n)
        if total >= 0.9:            # nearly whole: a gene that lost an end is worth a line
            lost = [f"first {a - 1:,}" if a - 1 >= 15 else "", f"last {c['bp'] - b:,}" if c["bp"] - b >= 15 else ""]
            lost = [x for x in lost if x]
            ring3 = str(rec.seq + rec.seq + rec.seq).upper()
            head, tail = (a - 1, c["bp"] - b) if f.location.strand != -1 else (c["bp"] - b, a - 1)
            if re.search("[^ACGT]", ring3[n + s - 1 - head:n + s - 1] + ring3[n + e:n + e + tail]):
                continue                # bases the file leaves open (N, R, Y...): nothing shows that the end is missing
            if len(big) == 2 and not c.get("coding") and slug not in whole_slugs:      # all of it is here, in two pieces
                one, two = sorted(big, key=lambda g: piece_range(str(g.qualifiers["label"][0])))
                (p, q), (u, v) = (piece_range(str(g.qualifiers["label"][0])) for g in (one, two))
                (x, y), (w, z) = bounds(one, n), bounds(two, n)
                gap = (w - y - 1) % n if f.location.strand != -1 else (x - z - 1) % n
                if v > q and 0 < gap <= 3000:
                    out.append({"kind": "piece", "tone": "found", "minor": False, "slug": slug, "start": s, "end": e, "score": 50,
                                "title": f"{name} is in two pieces, {gap:,} bp apart",
                                "text": f"Positions {p:,}\u2013{q:,} of it are at {x:,}\u2013{y:,} and positions {u:,}\u2013{v:,} at {w:,}\u2013{z:,}."})
            if c.get("coding") and c.get("feature_type") == "CDS" and len(big) == 1 and lost and slug not in whole_slugs:
                out.append({"kind": "piece", "tone": "found", "slug": slug, "start": s, "end": e,
                            "minor": max(a - 1, c["bp"] - b) < 30 or (a > 1 and b == c["bp"] and a <= 151 and _runs_in(f, rec)),
                            "score": 66, "title": f"Matches {name}, except for its {_join(lost)} bases",
                            "text": f"The rest of the gene, positions {a:,}\u2013{b:,} of {c['bp']:,}, is here."})
                if moved := _moved_end(rec, f, a, b, c, seqs.get(slug)):
                    out[-1] |= {"minor": False, "title": f"{name} with {moved[0]}", "text": moved[1]}
                # a start codon stands right where the match begins: complete, from a later start
                first = ring3[n + s - 4:n + s + 2] if f.location.strand != -1 else ring3[n + e - 3:n + e + 3][::-1].translate(str.maketrans("ACGT", "TGCA"))
                if 30 > a - 1 - 30 and (a - 1) % 3 == 0 and c["bp"] - b < 3 and "ATG" in (first[:3], first[3:]):
                    out[-1] |= {"minor": True, "title": f"{name} from a later start codon",
                                "text": f"Its reading frame starts with ATG at residue {(a - 1) // 3 + (0 if first[:3] == 'ATG' else 1)} of the catalog's part; from there on it is the same."}
                # the lost beginning may stand further up: something was put into the gene
                q = seqs.get(slug, ("", ""))[1]
                if a - 1 >= 30 and (a - 1) % 3 == 0 and len(q) >= 40:
                    ring = rec.seq.upper() + rec.seq.upper()
                    st, far = f.location.strand, min(n - _size(f), 12000)
                    up = str(ring[(s - 1 - far) % n:(s - 1 - far) % n + far]) if st != -1 else str(ring[e:e + far].reverse_complement())
                    frames = [_translate(rec, up[k:]).rfind(q[:(a - 1) // 3]) * 3 + k for k in range(3)]
                    if (at := max(frames)) >= 0:
                        gap = far - at - (a - 1)
                        x = (s - 1 - far + at) % n + 1 if st != -1 else (e + far - at - (a - 1)) % n + 1
                        # the beginning of another copy, or of a relative that is whole, is not the lost one
                        if not any(g is not f and slug_of(g) and bounds(g, n)[0] <= x + 3 and x + a - 5 <= bounds(g, n)[1] and _size(g) > 1.5 * (a - 1) for g in parts):
                            out[-1] |= {"title": f"{name} is interrupted", "minor": out[-1]["minor"] or slug.startswith("lacZalpha"),
                                        "text": f"Its first {a - 1} bases are at {x:,}\u2013{(x + a - 3) % n + 1:,} and the rest at {s:,}\u2013{e:,}, with {gap:,} bp in between."}
                if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                    out[-1]["text"] += f" It carries {changed}."
                    if papers := paper_numbers(re.findall(r"\b[A-Z]\d+[A-Z*]\b", changed), c):
                        out[-1]["text"] += f" Papers number {'it' if len(papers) == 1 else 'them'} {_join(papers)}."
                # a cloning site between the start codon and the rest: the gene is read all the same
                if slug.startswith("lacZalpha") and "interrupted" not in out[-1]["title"] and a > 1 and (a - 1) % 3 == 0:
                    ring = str(rec.seq + rec.seq).upper()
                    up = ring[(s - 1 - 600) % n:(s - 1 - 600) % n + 600] if f.location.strand != -1 else str((rec.seq + rec.seq)[e:e + 600].reverse_complement()).upper()
                    read = _translate(rec, up).rpartition("*")[2]
                    # only behind a lac promoter: elsewhere it is a remnant, or an insert stands between it and its start
                    behind_lac = any(g.location.strand == f.location.strand and re.match(r"lac_operator|lacO|PlacZ|Plac|lac_promoter|lacUV5", slug_of(g))
                                     and ((s - 1 - bounds(g, n)[1]) if f.location.strand != -1 else (bounds(g, n)[0] - 1 - e)) % n <= 400 for g in top_parts(rec))
                    if behind_lac and (m := read.find("M")) >= 0:
                        out[-1] |= {"minor": True, "title": f"{name} with another beginning",
                                    "text": f"Its reading frame is open from a start codon {3 * (len(read) - m):,} bases before the stretch that matches (positions {a:,}\u2013{b:,} of {c['bp']:,})."
                                            + (f" The rest carries {changed}." if changed else "")}
            continue
        exon = split_gene(f, seqs.get(slug, ("", ""))[1], rec) if len(big) == 1 and not slug.startswith("lacZalpha") else None
        if exon:                        # an intron holds no origin and no resistance gene
            x, y = (e, exon[0]) if f.location.strand != -1 else (exon[1], s)
            y += n if y < x else 0
            if any(_overlap_span(g, x, y, n) >= 0.5 * _size(g) and (g.type == "rep_origin" or cards.get(slug_of(g), {}).get("marker") or "oriT" in slug_of(g)) for g in parts):
                exon = None
        if exon:
            out.append({"kind": "piece", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 40,
                        "title": f"{name} is split by an intron",
                        "text": f"This is its first exon. The rest of the protein is coded at {exon[0]:,}–{exon[1]:,}."})
            continue
        cite = {}
        if len(big) == 1:
            title = f"Matches part of {name}"
            text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}, "
                    f"{_pct(total)} of it.")
            whole, in_bases = (seqs.get(slug) or ("", ""))[1].rstrip("*"), text
            in_frame = whole and a % 3 == 1 and _size(f) % 3 == 0 and str(f.extract(rec.seq).translate()).rstrip("*") == whole[a // 3:b // 3]
            if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                text += f" It is not the same all along: it carries {changed}."
                forms = c.get("forms") or {}
                text += "".join(f" {forms[t]['text']}" for t in re.findall(r"[A-Z]\d+[A-Z*]", changed) if t in forms)
                m = re.match(r"(\d+) ", changed)
                k = int(m[1]) if m else len(re.findall(r"\b[A-Z]\d+[A-Z*]\b", changed))
                if k >= 4 and k > 0.04 * _size(f) / 3:
                    title = f"Matches part of {name}, or of a relative"
            elif (m := re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))):
                gone = re.findall(r"Δ(\d+)(?:-(\d+))?", m[2] or "")
                k = int(m[1]) if m[1] else m[2].count(",") + 1 - len(gone)
                text += "" if not k else f" {'One base differs' if k == 1 else f'It differs in {k} places'}."
                text += "".join(f" Bases {x}\u2013{y} of the part are missing inside." if y else f" Base {x} of the part is missing inside." for x, y in gone[:3])
            told = f.qualifiers.get("recoded")
            if told:
                whole_length = len((seqs.get(slug) or ("", ""))[1].rstrip("*"))
                text = f"{_size(f) // 3} residues in a row are those of {name}: {(a + 2) // 3}–{b // 3} of {whole_length}."
            if told:
                pass
            elif slug in whole_slugs:
                title = f"Another match to part of {name}"
                text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}. "
                        "A complete copy is also on this plasmid.")
            else:
                more = beyond_piece(f, a, b, rec, seqs.get(slug), cards)
                rest = None if more else rest_nearby(f, a, b, rec, seqs.get(slug), cards)
                if rest:
                    x, y, u, v = rest
                    if c.get("coding") and _one_intron(rec, f, a, b, rest):
                        out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": slug, "start": min(s, u), "end": max(e, v), "score": 50,
                                    "title": f"Matches {name} in two stretches",
                                    "text": f"Positions {min(a, x):,}\u2013{min(b, y):,} and {max(a, x):,}\u2013{max(b, y):,} of it are here in one gene."})
                        continue
                    title = f"Matches {name} in two stretches"
                    if slug.startswith("GCaMP") and a > 850 and not any(glows(cards.get(slug_of(g), {})) and _overlap_span(g, max(0, s - 1500), e + 1500, n) for g in parts):
                        out.append({"kind": "piece", "title": f"The calmodulin of {name}", "text": text.replace(f", {_pct(total)} of it.", ".", 1), "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 40})
                        continue
                    text = text.replace(f", {_pct(total)} of it.", ".", 1) + f" Positions {x:,}\u2013{y:,} of it are at {u:,}\u2013{v:,}, on the same strand."
                    if glows(c) and slug != "cpEGFP" and _turned_round(rec, f, a, b, rest):
                        title = f"A circularly permuted relative of {name}"
                        text = (f"Its second part comes first: positions {max((a, b), (x, y))[0]:,}\u2013{max((a, b), (x, y))[1]:,} of {name} are read before positions {min((a, b), (x, y))[0]:,}\u2013{min((a, b), (x, y))[1]:,}, "
                                "in one reading frame. Many fluorescent sensors are built this way.")
                    elif c.get("coding") and _open_between(rec, f, a, b, rest):
                        title = f"Like {name}, with a stretch that differs"
                        text = (f"One reading frame runs through both stretches that match {name}: positions {a:,}\u2013{b:,} of it are at {s:,}\u2013{e:,}, and {x:,}\u2013{y:,} at {u:,}\u2013{v:,}. "
                                "Nothing interrupts it, but what stands between them is not the same as in the catalog's part.")
                        for g in big:
                            g.qualifiers["like"] = ["yes"]
                elif c.get("feature_type") == "promoter" and b == c["bp"] and total >= 0.5:
                    title = f"{name} without its first {a - 1:,} bases"
                    # the part may be the shortened form of an intron whose other half stands further up
                    if "intron" in slug and not slug.startswith(("CAG", "PCAG")):
                        title = f"Matches part of {name}"
                if in_frame and not more and not rest:       # a piece of a protein is told in its residues
                    text = text.replace(in_bases, f"These {_size(f):,} bp encode residues {a // 3 + 1:,}–{min(b // 3, len(whole)):,} of the {len(whole):,} of {name}.", 1)
                text += more
            # a fluorescent protein cut in two at one of its loops is made so (BiFC): the halves
            # end or start at residue 155 to 173, and the match may run a few residues into a linker
            shared = False
            fluorescent = glows(c)
            dark = fluorescent and _dark(f, a, seqs.get(slug), rec)
            if dark:
                title = f"Matches part of {name}, with another chromophore"
                text = (f"These {_size(f):,} bp match positions {a:,}\u2013{b:,} of {name}. The chromophore is made of residues 65 to 67, "
                        f"which are {dark} here: this copy is not expected to glow.")
            # the barrel of GFP and its like, not the infrared ones made from phytochromes
            if fluorescent and slug != "cpEGFP" and 650 <= c["bp"] <= 760 and not dark and (a <= 9 and 450 <= b <= 525 or b >= c["bp"] - 12 and 460 <= a <= 525) \
                    and (_other_half(f, a <= 9, parts, cards, rec) or not _rest_beside(f, a, b, rec, seqs.get(slug))):
                title = f"{'The first' if a <= 9 else 'The last'} part of {name}, about {'two thirds' if a <= 9 else 'one third'}"
                text = ("On its own it does not glow. Fluorescent proteins are often split near here for complementation assays (BiFC), "
                        "where two halves light up when the proteins they are fused to meet.")
                cite = {"source": "PMID 11983170", "url": "https://pubmed.ncbi.nlm.nih.gov/11983170/"}
                if mate := _other_half(f, a <= 9, parts, cards, rec):
                    if a > 9:
                        continue        # told with the first part
                    x, y = bounds(mate, n)
                    title = "A fluorescent protein with an insert" + (f": {name}" if slug_of(mate) == slug and not changed and not _changes_of_piece(
                        mate, *piece_range(str(mate.qualifiers["label"][0])), seqs.get(slug), rec) else "")
                    text = (f"Its {'last' if a <= 9 else 'first'} part is at {x:,}\u2013{y:,}, in the same reading frame: "
                            "one protein, with other residues put into it.")
                    cite = {}
                if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                    text += f" This part carries {changed}."
            ring = str(rec.seq + rec.seq).upper()
            behind = ring[e - 6:e + 40] if f.location.strand != -1 else str((rec.seq + rec.seq)[(s - 41) % n:(s - 41) % n + 46].reverse_complement()).upper()
            intron = c.get("coding") and b < c["bp"] - 30 and re.search("GTAAGTTTAAA|GTAAGTTTGAT", behind)
            if intron:                  # the synthetic introns of worm vectors
                title = f"An exon of {name}"
                text = f"These {_size(f):,} bp are positions {a:,}–{b:,} of {name}. A synthetic intron of the kind used in worm vectors follows, so the gene goes on behind it."
            if c.get("feature_type") == "CDS" and a <= 3 and b < c["bp"] - 30 and _stops_after(f, rec) and not cite and not _runs_in(f, rec):
                text += " It starts at the start codon and a stop codon follows."
            if c.get("coding") and a > 60 and b >= c["bp"] - 3 and _stops_after(f, rec) and (whole_frame := _frame_before(f, rec)) >= 60:
                text += f" It is the end of a reading frame of {whole_frame + _size(f) // 3:,} residues."
                ring3, far = rec.seq + rec.seq + rec.seq, 3 * whole_frame
                ahead = _translate(rec, str(ring3[n + s - 1 - far:n + s - 1] if f.location.strand == 1 else ring3[n + e:n + e + far].reverse_complement())) if far < n else ""
                if ahead and len(_covered_by(ahead, (seqs.get(slug) or ("", ""))[1], 6)) >= 0.7 * len(ahead):      # the same protein, with parts of it left out
                    text = text.rpartition(" It is the end")[0] + f" What is read before it, {whole_frame:,} residues, is {name} too, with stretches of the protein left out."
            others = also_in(slug, a, b, cards, seqs)
            if others:
                text += (f" {_join(others)} {'has' if len(others) == 1 else 'have'} the same stretch."
                         if len(others) <= 3 else f" {len(others)} other parts have the same stretch." if fluorescent else "")
                if fluorescent and len(others) > 3 and _size(f) < 0.5 * c["bp"]:     # which colour it is from cannot be told
                    title = f"Matches part of {name} and of others"
                    shared = True
                    for g in big:
                        g.qualifiers["like"] = ["yes"]
        else:
            where = _join([f"{x:,}–{y:,}" for x, y in (bounds(g, n) for g in big[:6])] + [f"{len(big) - 6} more places"] * (len(big) > 6))
            twice = len(held) < 0.75 * sum(map(_size, big))         # mostly the same stretch each time
            title = f"{len(big)} stretches match {'the same part' if twice else 'parts'} of {name}"
            text = (f"They sit at {where} and " + (f"match much the same stretch of the part, {_pct(total)} of it." if twice else
                                                   f"together make up {_pct(total)} of the part.")
                    + (" A complete copy is also on this plasmid." if slug in whole_slugs else ""))
            spots = sorted(bounds(g, n) for g in big)
            if len(big) == 2 and not twice and big[0].location.strand == big[1].location.strand:
                (_, q), (r, _) = sorted(piece_range(str(g.qualifiers["label"][0])) or (0, 0) for g in big)
                if q and r - q > 20 and spots[1][0] - spots[0][1] <= 10:        # side by side here, apart in the part
                    text += f" In the part they are apart: the {r - q - 1:,} bp between them are missing here."
            if c.get("coding") and not twice and all(u <= v for u, v in spots) and spots[-1][1] - spots[0][0] < 1.3 * c["bp"]:
                lo, hi = spots[0][0], spots[-1][1]
                end = min(big, key=lambda g: bounds(g, n)[0] if f.location.strand != -1 else -bounds(g, n)[1])      # the one read first
                lead = (1 - (piece_range(str(end.qualifiers["label"][0])) or (1, 0))[0]) % 3
                read = rec.seq[lo - 1:hi] if f.location.strand != -1 else rec.seq[lo - 1:hi].reverse_complement()
                if "*" not in _translate(rec, str(read)[lead:]):
                    title = f"Like {name}, with stretches that differ"
                    text = f"One reading frame runs through all {len(big)} stretches that match it, at {where}. What stands between them is not the same as in the catalog's part."
        if slug in whole_slugs and "LTR" in slug and len(big) == 1 and any(
                slug_of(g) == slug and not is_piece_of_part(g, cards) and _size(g) >= 0.97 * c.get("bp", 0) for g in top_parts(rec)):
            title = f"A shorter copy of the {name}"
            text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of it. The whole one is also on this plasmid.")
        q = seqs.get(slug, ("", ""))[0].partition("|")[0].upper()
        if len(big) == 1 and not f.qualifiers.get("recoded") and "differ" not in text and "It is not the same" not in text and "carries" not in text and len(q) == c["bp"] and _size(f) == b - a + 1 \
                and (k := sum(x != y for x, y in zip(str(f.extract(rec.seq)).upper(), q[a - 1:b]))):
            text += f" {'One base differs' if k == 1 else f'It differs in {k} places'}."
        score = 40 + min(30, _size(f) / 20) + (12 if c.get("coding") else 0) \
            - (15 if slug in whole_slugs else 0) - (14 if is_minor(f) else 0)
        # a second LTR cut short is how many retroviral vectors are built, no leftover
        minor = "without its first" in title or all(map(is_minor, big)) or (slug in whole_slugs and "LTR" in slug) or (not c.get("coding") and _size(f) < 150) \
            or slug.startswith("lacZalpha")            # left over beside the cloning site of many vectors
        if not c.get("coding") and title == f"Matches part of {name}" and (m := re.search(r"It differs in (\d+) places", text)) and int(m[1]) >= 4 and int(m[1]) > 0.03 * _size(f):
            title += ", or of a relative"
        minor = minor or len(big) == 1 and shared
        # of a protein that does not start here, a remnant is mostly what an earlier plasmid left behind
        minor = minor or any(g.qualifiers.get("recoded") for g in big) and not (a <= 7 and _begins(f, rec))
        out.append({"kind": "piece", "tone": "found", "minor": minor, "title": title, "text": text,
                    "start": s, "end": e, "slug": slug, "score": score, **cite})
    return out


def another_code(rec, f) -> bool:
    """A gene of the file that is open only when TGA is read as a residue, as Mycoplasma does."""
    if f.type != "CDS" or f.location is None or _size(f) < 300 or _size(f) % 3:
        return False
    dna = str(f.extract(rec.seq)).upper()
    inside = [dna[i:i + 3] for i in range(0, len(dna) - 3, 3)]
    return inside.count("TGA") >= 2 and not {"TAA", "TAG"} & set(inside)


# what a file's name promises of a gene, and the residues that make it so
_PROMISED = ((r"\bcI ?857\b", r"cI$|cI_ind1$", "The changed residue that makes the repressor sensitive to heat (A67T) is not in this copy, so warming the cells is not expected to switch it off."),
             (r"nickase|\bnCas9|\bcas9n\b|\bD10A\b|\bH840A\b", r"cas9$", "Both active sites are those of the normal enzyme here (D10 and H840), so it is expected to cut both strands."),
             (r"\bdCas9|\bdead Cas9", r"cas9$", "Both active sites are those of the normal enzyme here (D10 and H840), so it is expected to cut."))


def broken_promises(rec, own: list, cards: dict, seqs: dict) -> list[dict]:
    """The file names a variant, and the copy is the normal form."""
    out, n = [], len(rec.seq)
    for f in own:
        if f.location is None or f.type not in ("CDS", "gene", "misc_feature"):
            continue
        for said, slugs, text in _PROMISED:
            if not re.search(said, own_label(f), re.I):
                continue
            for g in top_parts(rec):
                q = (seqs.get(slug_of(g)) or ("", ""))[1].rstrip("*")
                if not re.match(slugs, slug_of(g)) or not q or is_piece_of_part(g, cards) or _overlap(f, g) < 0.8 * _size(g):
                    continue
                got = str(g.extract(rec.seq)[:_size(g) // 3 * 3].translate()).rstrip("*")
                spots = (67,) if "A67T" in text else (10, 840)
                if len(got) != len(q) or any(got[i - 1] != q[i - 1] for i in spots) or "A67T" not in text and got[1:] != q[1:]:
                    continue
                s, e = bounds(g, n)
                if not any(x["slug"] == slug_of(g) for x in out):
                    out.append({"kind": "design", "tone": "check", "minor": False, "slug": slug_of(g), "start": s, "end": e, "score": 85,
                                "title": f"Your file calls this {own_label(f)}, but it is the normal form", "text": text})
    return out


def said_ts(rec, own: list, cards: dict, told: list) -> list[dict]:
    """The file calls the replicon temperature-sensitive, and the catalog's part says nothing of it."""
    n = len(rec.seq)
    if any("emperature" in x["title"] for x in told):
        return []
    for f in own:
        if f.location is None or not re.search(r"(?<=[0-9a-z])ts\b|\bts\b|temperature.sensitive", own_label(f)) or not re.search(r"\b(?:rep|ori|p[A-Z0-9])", own_label(f), re.I):
            continue
        for g in top_parts(rec):
            if g.type == "rep_origin" and replicates(g, cards) and _overlap(f, g) >= 0.5 * _size(g) and any(x["kind"] == "difference" and x["slug"] == slug_of(g) for x in told):
                s, e = bounds(g, n)
                return [{"kind": "design", "tone": "check", "minor": False, "slug": slug_of(g), "start": s, "end": e, "score": 75,
                         "title": "Your file calls this replicon temperature-sensitive",
                         "text": f"It names it \u201c{own_label(f)}\u201d, and the copy here differs from {_names(cards[slug_of(g)], slug_of(g))}. "
                                 "Such a plasmid is lost when the cells grow at the higher temperature, so check at which one yours is kept."}]
    return []


def other_replicon(rec, own: list, cards: dict) -> list[dict]:
    """An origin or replication protein that the visitor's file names and no catalog part covers, next to a
    known origin: the plasmid may replicate somewhere this page cannot name."""
    n, parts = len(rec.seq), top_parts(rec)
    known = [f for f in parts if cards.get(slug_of(f), {}).get("feature_type") == "rep_origin"]
    if not known:
        return []
    mask = coverage_mask([f for f in parts if slug_of(f)], n)
    ring = str(rec.seq).upper() * 3
    ring += "|" + ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    mine = []
    for f in own:
        # an origin drawn over half the plasmid is a slip in the file (its two ends swapped)
        if f.location is None or _covered(f, mask) > 0.3 or f.type == "rep_origin" and _size(f) > max(6000, 0.5 * n):
            continue
        name = f"{own_label(f)} {' '.join(map(str, f.qualifiers.get('product', [])))}"
        if f.type != "gene" and _size(f) >= 100 and re.search(r"autonomous(?:ly)? replicati", name, re.I) or f.type == "rep_origin" and _size(f) >= 60 and not re.search(r"\bf1\b|\bsso\b|M13|phage|SV40|ssDNA|single.strand|transfer", name, re.I) \
                or f.type in ("CDS", "gene") and _size(f) >= 300 and re.search(r"\bRep[A-Z]?\b|replication (?:initiat|protein|associated|factor)|plasmid replication|\b[Dd]naA\b", name) \
                and not re.search(r"repressor|reporter|repeat|AAV|gemini|\b[AL]?C[1-4]\b", name, re.I) and (re.search(r"\b[Dd]naA\b", name) or "TAATATTAC" not in str(f.extract(rec.seq)).upper() + ring[bounds(f, n)[0] - 1 + n - 400:bounds(f, n)[1] + n + 400]):
            mine.append(f)
    if not mine:
        said = rec.annotations.get("said", "")
        hosts = profile(rec, cards)["replicates_in"]
        # AAV and lentiviral transfer plasmids are called shuttles too: they have no second origin
        yeast = any(re.match(r"ARS|CEN\d|2u|2mu|AMA1", slug_of(f), re.I) for f in parts)
        if hosts == ["E. coli"] and not yeast and re.search(r"\bshuttle (?:vector|plasmid)", said, re.I) and not re.search(r"baculo|bacmid", said, re.I) \
                and not any(re.search(r"ITR|LTR|lox|FRT|att[PB]|integrase|homology|baculo|AcMNPV|lef2|ORF1629|ORF603|polyhedrin", slug_of(f), re.I) for f in parts):
            f = known[0]
            s, e = bounds(f, n)
            return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 61,
                     "title": "Your file speaks of a shuttle vector",
                     "text": "This page recognises only its origin for E. coli. If the plasmid also replicates in another host, the catalog has no part for that origin yet."}]
        return []
    f = min(mine, key=lambda f: (f.type != "rep_origin", bounds(f, n)[0]))
    # the origin of a replication protein that is known here
    if any(cards.get(slug_of(g), {}).get("coding") and re.search(r"(?:^|_)[Rr]ep(?:[A-Z]?\d*(?:_|ts|$))|^trfA|^EBNA", slug_of(g)) and replicates(g, cards) and min((bounds(g, n)[0] - bounds(f, n)[1]) % n, (bounds(f, n)[0] - bounds(g, n)[1]) % n) <= 300 for g in parts):
        return []
    s, e = bounds(f, n)
    label = own_label(f)
    if len(label) > 60 and f.type == "rep_origin":      # a whole note, not a name
        label = "origin"
    # only a piece of an origin beside it: the one the file names is the first that works
    if not any(replicates(g, cards) for g in known):
        return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 62,
                 "title": "Your file names a replicon the catalog does not have",
                 "text": f"{'It marks an origin' if label in ('rep_origin', 'origin', 'ori') else 'It calls it ' + chr(8220) + label + chr(8221)}, at {s:,}\u2013{e:,}. This page cannot say in which hosts it works."}]
    return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 62,
             "title": "Your file names a replicon the catalog does not have",
             "text": f"{'It marks an origin' if label in ('rep_origin', 'origin', 'ori') else 'It calls it ' + chr(8220) + label + chr(8221)}, at {s:,}\u2013{e:,}. The hosts listed on this page may be incomplete."}]


def unread_markers(rec, cards: dict) -> list[dict]:
    """A resistance gene without a start codon, with a stop codon before it in its frame, selects
    nothing as it stands. Behind an FRT site that is the design (pcDNA5/FRT)."""
    import design as D
    n, out = len(rec.seq), []
    parts = top_parts(rec)
    # a start codon may stand in an exon further up, unless a site for recombination is right before the gene
    intron = any(cards.get(slug_of(g), {}).get("feature_type") == "intron" for g in parts)
    for f in parts:
        c = cards.get(slug_of(f), {})
        s, e = bounds(f, n)
        if not c.get("marker") or not c.get("coding") or is_piece_of_part(f, cards) or s > e or "[" in str(f.qualifiers["label"][0]) or D._is_read(f, rec):
            continue
        name, st = _names(c, slug_of(f)), f.location.strand
        # what stands right before it by design: a recombination site, a splice acceptor
        door = next((g for g in parts if re.search(r"^FRT|^(?:TATA)?lox|att[BP]|splice_acceptor", slug_of(g))
                     and ((s - bounds(g, n)[1] if st == 1 else bounds(g, n)[0] - e) - 1) % n <= 60), None)
        frt = door is not None
        if intron and not (frt and re.match("FRT|(TATA)?lox|att", slug_of(door))):
            continue
        ring = rec.seq + rec.seq + rec.seq
        ahead = str(ring[n + s - 91:n + s + 11] if st == 1 else ring[n + e - 12:n + e + 90].reverse_complement()).upper()
        if re.search("TACTAAC[ACGT]{2,60}[CT]AG[ACGT]{0,25}$", ahead):
            continue                    # the end of a yeast intron stands right before it: the start codon is in the exon before
        f.qualifiers["unread"] = ["yes"]
        out.append({"kind": "broken", "tone": "found" if frt else "check", "minor": False, "slug": slug_of(f), "start": s, "end": e, "score": 90,
                    "title": f"{name} has no start codon here",
                    "text": f"It begins right behind the {_names(cards.get(slug_of(door), {}), slug_of(door))}." if frt else
                            "In its reading frame a stop codon comes before it, with no start codon in between. Unless it is made to be joined to one in the genome, it gives no resistance: worth checking."})
    return out


_RESISTS = re.compile(r"\b(?:Cm|Cam|Chl|Km|Kan|Amp|Ap|Cb|Erm?|Sm|Str|Spc|Spec|Sp|Tmp?|Gm|Gen|Hyg|Zeo|Neo|Nat|Bsd|Puro|Nm|Rif|Su|Apr|Apra|Tsr|Thio)[Rr]\b|resistan(?:ce|t)|"
                      r"chloramphenicol (?:O-)?acetyltransferase|beta-lactamase|(?:aminoglycoside|streptomycin|kanamycin|neomycin|spectinomycin|gentamicin|hygromycin)\S*(?: \S+)? ?\S*transferase|"
                      r"\b(?:cat[A-Z]?|aad[A-Z]\d*|aph[A-Z]?|aac[A-Z]?|erm[A-Z]?|dfr[A-Z]\d*|bla[A-Z]*|sul\d)\b")


def named_markers(rec, own: list, cards: dict) -> list:
    """The resistance genes the file names, where the catalog has nothing of that kind."""
    n, out = len(rec.seq), []
    mask = coverage_mask([f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("coding") or cards.get(slug_of(f), {}).get("marker")], n)
    for f in own:
        if f.location is None or f.type not in ("CDS", "gene") or not 270 <= _size(f) <= 2400 or _covered(f, mask) > 0.3 or "pseudo" in f.qualifiers:
            continue
        words = " ".join([own_label(f)] + [str(x) for k in ("gene", "product", "note", "standard_name") for x in f.qualifiers.get(k, [])])
        read = _translate(rec, str(f.extract(rec.seq))).rstrip("*")
        if _RESISTS.search(words) and not re.search(r"repress|regulat|putative|partial|truncat|leader|fusion|metal|mercur|arsen|copper|toxin|phage", words, re.I) and "*" not in read \
                and not any(_overlap(f, g) > 0.5 * _size(f) for g in out):
            out.append(f)
    return out


def _is_cargo(f, rec, cards: dict) -> bool:
    """A resistance gene behind a promoter for making protein, on a plasmid with a marker of its own: it is what the plasmid expresses."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    made = any(re.match("PT7|T7lac|T7_promoter|ParaBAD|PrhaBAD|Ptac|Ptrc|PT5", slug_of(p)) and p.location.strand == f.location.strand
               and ((s - bounds(p, n)[1] if f.location.strand == 1 else bounds(p, n)[0] - e) - 1) % n <= 350 for p in top_parts(rec))
    return made and any(cards.get(slug_of(g), {}).get("marker") and not is_piece_of_part(g, cards) for g in top_parts(rec))


def other_markers(rec, own: list, cards: dict, seqs: dict | None = None) -> list[dict]:
    out = []
    known = [v[1] for o, v in (seqs or {}).items() if cards.get(o, {}).get("marker") and v and v[1]]
    for f in named_markers(rec, own, cards)[:2]:
        # an inner stretch of a marker the catalog does have is no other gene
        read = _translate(rec, str(f.extract(rec.seq))).rstrip("*")[1:-1]
        if any(read in q for q in known) or _is_cargo(f, rec, cards):
            continue
        s, e = bounds(f, len(rec.seq))
        out.append({"kind": "marker", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 63,
                    "title": "Your file names a resistance gene the catalog does not have",
                    "text": f"It calls it \u201c{own_label(f)}\u201d, at {s:,}\u2013{e:,}. The markers listed on this page may be incomplete."})
    return out


def _moved_end(rec, f, a: int, b: int, c: dict, held) -> tuple[str, str] | None:
    """The end of a gene that a piece lacks stands right beside it, a few bases nearer or further than it should:
    the gene is all there but for the bases lost or put in where the piece begins. (what to call it, what to say)"""
    prot, n = ((held or ("", ""))[1] or "").rstrip("*"), len(rec.seq)
    if not c.get("coding") or len(prot) < 30 or f.location.strand not in (1, -1) or a == 1 and c["bp"] - b < 24:
        return None
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq + rec.seq
    g0, g1 = (n + s - 1, n + e + (n if e < s else 0))
    if f.location.strand == -1:
        ring, g0, g1 = ring.reverse_complement(), 3 * n - g1, 3 * n - g0
    for at, lo, look, off in ((a, g0 - a - 11, prot[1:(a - 1) // 3 - 1], 3), (b, g1 - 12, prot[b // 3 + 2:], 3 * (b // 3 + 2) - b)):
        if len(look) < 8 or lo < 0:
            continue
        window = ring[lo:lo + (g0 - lo if at == a else 3 * len(look) + 40)]
        for k in range(3):
            i = str(window[k:len(window) - (len(window) - k) % 3].translate()).find(look)
            if i < 0:
                continue
            start = lo + k + 3 * i
            more = (g0 - start) - (a - 1 - off) if at == a else (start - g1) - off
            if not more or abs(more) > 12:
                continue
            much = f"{abs(more)} {'base' if abs(more) == 1 else 'bases'}"
            return (f"{much} {'too many' if more > 0 else 'missing'}",
                    f"All of the gene is here, but {much} {'is' if abs(more) == 1 else 'are'} {'put in' if more > 0 else 'missing'} near position {at:,}"
                    + (", which breaks its reading frame." if more % 3 else "."))
    return None


def broken_markers(rec, cards: dict, own=(), seqs: dict | None = None) -> list[dict]:
    """The only resistance gene in sight is incomplete. Published plasmids carry
    many cut-down markers next to a whole one (a site used for cloning, a
    knock-out cassette): those are pieces, not something to check."""
    n = len(rec.seq)
    parts = top_parts(rec)
    if any(cards.get(slug_of(f), {}).get("marker") for f in parts if not is_piece_of_part(f, cards)):
        return []
    out = []
    for f in parts:
        c = cards.get(slug_of(f), {})
        frac = _size(f) / max(1, c.get("bp") or 1)
        if not c.get("marker") or not is_piece_of_part(f, cards) or frac < 0.3:
            continue
        s, e = bounds(f, n)
        a, b = piece_range(str(f.qualifiers["label"][0]))
        if own and named_markers(rec, own, cards):      # the plasmid is selected with another one
            continue
        if frac >= 0.9 and a == 1:      # a few codons short at its end: vectors carry such forms
            continue
        out.append({"kind": "marker", "tone": "check", "slug": slug_of(f), "start": s, "end": e,
                    "score": 95, "minor": False, "title": f"The only resistance gene found, {c['marker']}, is incomplete",
                    "text": f"Positions {a:,}–{b:,} of {c['bp']:,} were matched ({_pct(frac)}). "
                            "Worth checking if you select with it."})
        if moved := _moved_end(rec, f, a, b, c, (seqs or {}).get(slug_of(f))):
            out[-1] |= {"title": f"The only resistance gene found, {c['marker']}, has {moved[0]}", "text": moved[1] + " Worth checking if you select with it."}
    return out


def _inside_unchanged(f, rec, cards: dict) -> bool:
    """The feature lies in a larger catalog part that is here whole and unchanged: its
    differences belong to that part (the two dTomato halves of a tdTomato)."""
    return any(g is not f and _size(g) > _size(f) and slug_of(g) and slug_of(g) != slug_of(f)
               and (re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])) == cards.get(slug_of(g), {}).get("name")
                    or not cards.get(slug_of(f), {}).get("coding") and not is_piece_of_part(g, cards))
               and _overlap(f, g) == _size(f) for g in rec.features)


def _all_changes(f, rec, part, most: int = 12) -> list[str]:
    """Every changed residue of a whole protein, where the map only gives their number."""
    q = ((part or ("", ""))[1] or "").rstrip("*")
    dna = f.extract(rec.seq)
    if not q or len(dna) % 3:
        return []
    got = str(dna.translate()).rstrip("*")
    d = next((d for d in range(0, 4) if len(got) == len(q) - d or d == 0 and len(got) == len(q)), None)
    if d is None:
        return []
    diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[d:], got), d + 1) if x != y and i > 1]
    return diff if 0 < len(diff) <= most else []


def missing_ends(here: str, q: str) -> list[tuple[str, int]]:
    """Which ends of a part are not in this copy, eight bases or more, though the rest may have changes."""
    out, few = [], []
    if len(q) - len(here) < 5 or len(here) < 40:
        return out
    room = min(len(q) - 24, len(q) * 2 // 5)
    for which, a, b in (("first", here[:24], q), ("last", here[::-1][:24], q[::-1])):
        off, at = min((sum(x != y for x, y in zip(a, b[k:k + 24])), k) for k in range(room + 1))
        if off <= 3 and at >= 5:
            out.append((which, at))
        elif off == 0 and at:
            few = [(which, at)]
        elif off > 3 and (k := b[:room + 14].find(a[:14])) >= 8:       # a base lost or added close to the end
            out.append((which, k))
    # a few bases gone at the other end are told as well, where the numbers add up
    if len(out) == 1 and few and few[0][0] != out[0][0] and out[0][1] + few[0][1] == len(q) - len(here):
        out = sorted(out + few)
    return out if sum(k for _, k in out) <= len(q) - len(here) + 40 else []      # what the copy has more of elsewhere


def _rest_beside(f, a: int, b: int, rec, part) -> bool:
    """Whether residues of the missing part of a protein stand within 1.5 kb on the same strand, whatever their codons:
    then it is no half of a split protein (a sensor holds the two parts in the other order)."""
    q, n, st = ((part or ("", ""))[1] or "").rstrip("*"), len(rec.seq), f.location.strand
    gone = q[b // 3:] if a <= 9 else q[:a // 3]
    if st not in (1, -1) or len(gone) < 30:
        return False
    (s, _), size = bounds(f, n), _size(f)
    far = min(1500, (n - size) // 2)
    ring = rec.seq.upper() * 3 if rec.annotations.get("topology") == "circular" else "N" * n + rec.seq.upper() + "N" * n
    for side in (ring[n + s - 1 - far:n + s - 1], ring[n + s - 1 + size:n + s - 1 + size + far]):
        text = str(side if st == 1 else side.reverse_complement())
        if any(len(_covered_by(gone, _translate(rec, text[k:]), 6)) >= 0.4 * len(gone) for k in range(3)):
            return True
    return False


def rest_nearby(f, a: int, b: int, rec, part, cards: dict):
    """Another stretch of the same part within 4 kb on the same strand: (its positions in the part, its place here).
    A gene with something put into it, or without its middle, is no lone piece."""
    n, st, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    dna, q = (part or ("", ""))[0].partition("|")[0].upper(), ((part or ("", ""))[1] or "").rstrip("*")
    if st not in (1, -1) or s > e or n < 2 * _size(f):
        return None
    ring = rec.seq.upper() * 3 if rec.annotations.get("topology") == "circular" else None
    far = min(4000, (n - _size(f)) // 2)
    sides = [(n + s - 1 - far, n + s - 1), (n + e, n + e + far)] if ring is not None else [(max(0, s - 1 - far), s - 1), (e, min(n, e + far))]
    best, src = None, ring if ring is not None else rec.seq.upper()
    for lo, hi in sides:
        text = str(src[lo:hi] if st == 1 else src[lo:hi].reverse_complement())
        views = [(text, 1, 0)] if dna else [(_translate(rec, text[k:]), 3, k) for k in range(3)] if q else []
        want, k, unit = (dna, 25, 1) if dna else (q, 15, 3)
        first, last = (a - 1) // unit, -(-b // unit)         # what the piece holds already
        for view, step, shift in views:
            words = {want[i:i + k]: i for i in [*range(0, first - k + 1), *range(last, len(want) - k + 1)]}
            i = 0
            while i <= len(view) - k:
                j = words.get(view[i:i + k])
                if j is None:
                    i += 1
                    continue
                run = k
                while i + run < len(view) and j + run < len(want) and view[i + run] == want[j + run]:
                    run += 1
                if best is None or run * step > best[4]:
                    u, v = i * step + shift, (i + run) * step + shift
                    x, y = (lo + u, lo + v) if st == 1 else (hi - v, hi - u)
                    best = (j * step + 1, (j + run) * step, x % n + 1, (y - 1) % n + 1, run * step)
                i += run
    if not best:
        return None
    x, y = best[2], best[3]
    # not where it belongs to another part that is here whole
    if any(g is not f and not is_piece_of_part(g, cards) and _size(g) + 3 >= best[4] and _overlap_span(g, x - 1, x - 1 + best[4], n) >= best[4] - 6 for g in top_parts(rec)):
        return None
    return best[:4]


def beyond_piece(f, a: int, b: int, rec, part, cards: dict) -> str:
    """What the match of a piece leaves out: the same protein written with other codons, the rest of the
    protein read in the other order, or the same bases behind a small insertion."""
    n, st, size = len(rec.seq), f.location.strand, _size(f)
    dna, q = (part or ("", ""))[0].partition("|")[0].upper(), ((part or ("", ""))[1] or "").rstrip("*")
    if st not in (1, -1) or size >= n or not (dna or q):
        return ""
    s, e = bounds(f, n)
    ring = rec.seq.upper() + rec.seq.upper() + rec.seq.upper()
    far = min(2400, n - size)
    left, right = ring[n + s - 1 - far:n + s - 1], ring[n + s - 1 + size:n + s - 1 + size + far]
    if st == -1:
        left, right = right.reverse_complement(), left.reverse_complement()
    left, right = str(left), str(right)
    if len(q) >= 40:
        k = (3 - (a - 1) % 3) % 3
        here = str(f.extract(rec.seq)).upper()
        p, r = (a - 1 + k) // 3, (a - 1 + k) // 3 + (size - k) // 3       # whole residues in the piece
        up = _translate(rec, (left + here[:k])[(len(left) + k) % 3:]).rpartition("*")[2]
        cut = (size - k) % 3
        down = _translate(rec, (here[size - cut:] if cut else "") + right).partition("*")[0]
        if "*" in _translate(rec, here[k:]).rstrip("*"):
            return ""
        x = next((i for i in range(min(p, len(up))) if up[-1 - i] != q[p - 1 - i]), min(p, len(up)))
        y = next((i for i in range(min(len(q) - r, len(down))) if down[i] != q[r + i]), min(len(q) - r, len(down)))
        for rest, side, first in ((q[:p], down, True), (q[r:], up, False)):
            if len(rest) >= 25 and len(_covered_by(rest, side)) >= 0.9 * len(rest):
                return (f" The rest of the protein, residues {1 if first else r + 1:,}\u2013{p if first else len(q):,}, is read in the same frame {'behind' if first else 'before'} it: "
                        "all of the protein is here, with its two parts in the other order (circularly permuted).")
        # behind a few residues more, the rest of it in the same frame
        for i in range(1, 13):
            run = 0
            while r + run < len(q) and i + run < len(down) and q[r + run] == down[i + run]:
                run += 1
            if run >= 12:
                return f" Behind {i} residue{'s' * (i > 1)} that the part does not have, it goes on to residue {r + run:,} of {len(q):,}."
        # behind a base lost or added the gene goes on in another frame
        same = (3 - cut) % 3
        for shift in (same, (same + 1) % 3, (same + 2) % 3):
            ahead = _covered_by(q[r:], _translate(rec, right[shift:shift + 3 * (len(q) - r) + 12]), 12)
            if not ahead or min(ahead) > 6:
                continue
            last = min(ahead)
            while last + 1 in ahead:
                last += 1
            to = f"to residue {r + last + 1:,} of {len(q):,}"
            if shift != same:
                return f" Behind a few bases more or less than in the part, the gene goes on in another frame, {to}."
            if down == "":                      # read in the part's own frame, the next codon is a stop
                return f" A stop codon stands where the part has {q[r]}{r + 1}. The residues behind it are the part's again, {to}."
            return ""
        return ""
    for side, want, back in ((right, dna[b:], False), (left[::-1], dna[:a - 1][::-1], True)):
        for i, j in ((1, 0), (0, 1), (2, 0), (0, 2), (3, 0), (0, 3), (1, 1)):
            run = 0
            while i + run < len(side) and j + run < len(want) and side[i + run] == want[j + run]:
                run += 1
            if run >= 40:
                to = a - 1 - j - run + 1 if back else b + j + run
                return f" Beyond a small change the match goes on, to position {to:,}."
    # the other end of the part follows, without the stretch in between
    for side, want, back in ((right, dna[b:], False), (left[::-1], dna[:a - 1][::-1], True)):
        if len(want) >= 120 and (i := side[:1500].find(want[-60:])) >= 0:
            run = 60
            while run < len(want) and i + 59 - run >= 0 and side[i + 59 - run] == want[-run - 1]:
                run += 1
            # not where it belongs to another whole part (the beginning of CAG in a CMV promoter)
            spot = (i + 60 - run, i + 60)
            if back:
                lo, hi = (s - 1 - spot[1], s - 1 - spot[0]) if st == 1 else (e + spot[0], e + spot[1])
            else:
                lo, hi = (e + spot[0], e + spot[1]) if st == 1 else (s - 1 - spot[1], s - 1 - spot[0])
            if any(g is not f and _size(g) > run and _overlap_span(g, lo % n + 1, lo % n + run, n) >= run - 6 for g in top_parts(rec)):
                continue
            if run < len(want) - 20:
                x, y = (1, run) if back else (len(dna) - run + 1, len(dna))
                return f" The {'beginning' if back else 'end'} of the part, positions {x:,}\u2013{y:,}, is here too: a stretch between them is missing."
    return ""


def _other_half(f, first: bool, parts: list, cards: dict, rec):
    """The other end of a fluorescent protein, further on in the same open frame."""
    n, st = len(rec.seq), f.location.strand
    s, e = bounds(f, n)
    for g in parts:
        c, span = cards.get(slug_of(g), {}), piece_range(str(g.qualifiers["label"][0]))
        if g is f or not span or g.location.strand != st or not glows(c):
            continue
        if not (span[1] >= c["bp"] - 12 and span[0] >= 380 if first else span[0] <= 9 and span[1] <= 560):
            continue
        x, y = bounds(g, n)
        lo, hi = (e, x - 1) if first == (st == 1) else (y, s - 1)       # what lies between, 0-based
        gap = (hi - lo) % n
        if gap > 900:
            continue
        mid = (rec.seq + rec.seq)[lo % n:lo % n + gap]
        mid = mid if st == 1 else mid.reverse_complement()
        lead = (-(piece_range(str((f if first else g).qualifiers["label"][0]))[1])) % 3      # bases that finish the last codon
        if (gap - lead) % 3 == (1 - (span[0] if first else piece_range(str(f.qualifiers["label"][0]))[0])) % 3 \
                and "*" not in str(mid[lead:lead + (gap - lead) // 3 * 3].translate()):
            return g
    return None


def count_label(tokens: list) -> bool:
    return bool(tokens) and re.match(r"\d+ (?:changes|mutations)", tokens[0]) is not None


def _goes_on(f, rec) -> bool:
    """No stop codon at the end of a gene, nor right behind it."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq + rec.seq
    behind = ring[e:e + 3] if f.location.strand != -1 else ring[(s - 4) % n:(s - 4) % n + 3].reverse_complement()
    return "*" not in str((f.extract(rec.seq) + behind).translate())


def _lost_head(f, rec, prot: str) -> int:
    """How many residues of a protein's beginning are not here, three or more, though it is drawn as the whole
    protein: the one in a fusion may start at its sixth. None when what stands in front is like them."""
    q, n, (s, e) = prot.rstrip("*"), len(rec.seq), bounds(f, len(rec.seq))
    if len(q) < 60 or _size(f) % 3 or f.location.strand not in (1, -1):
        return 0
    got = str(f.extract(rec.seq).translate())
    lost = next((k for k in range(3, 41) if got[:12] == q[k:k + 12]), 0)
    if not lost or got[:12] == q[:12]:
        return 0
    ring, far = rec.seq + rec.seq + rec.seq, 3 * lost + 18
    if rec.annotations.get("topology") != "circular" and (s - 1 if f.location.strand == 1 else n - e) < 3 * lost:
        return 0                        # the sequence starts here: what came before is not known
    front = str((ring[n + s - 1 - far:n + s - 1] if f.location.strand == 1 else ring[n + e:n + e + far].reverse_complement()).translate())
    alike = sum(x == y for x, y in zip(front[-lost:], q[:lost]))
    return 0 if 2 * alike >= lost or any(q[i:i + 3] in front for i in range(lost - 2)) else lost


def _same_end(f, rec, prot: str) -> bool:
    """Whether a gene's last twenty residues are those of the catalog's protein."""
    got = str(f.extract(rec.seq)[-3 * (_size(f) // 3):].translate()).rstrip("*")
    return not prot or not _goes_on(f, rec) and got[-20:] == prot.rstrip("*")[-20:]


def _ends_text(gone) -> str:
    return " and ".join(f"its {w} {k} bases" for w, k in gone)


def _joined(changes: list, size: int, f, rec, cards: dict) -> list:
    """The changes without those of the very last residues, where the frame goes on: that is the joint."""
    last, kept = size, list(changes or [])
    while followed(rec, f, cards) and _goes_on(f, rec) and kept and int(kept[-1][1:-1]) == last and last > size - 6:
        kept.pop()
        last -= 1
    return kept if len(kept) >= 3 else changes


def _shift_told(name: str, slug: str, s: int, e: int, at: int, size: int) -> dict:
    return {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": False, "score": 48,
            "title": f"{name}: the reading frame shifts near its end",
            "text": f"A base is missing or added near codon {at} of {size}. From there on, the bases are those of the catalog's part, "
                    "but they are read in another frame, so the protein ends in other residues."}


def differences(rec, cards: dict, seqs: dict | None = None) -> list[dict]:
    """Whole parts whose sequence differs from the catalog's, and which annotated
    element the changes fall in."""
    n = len(rec.seq)
    seen: dict[tuple, dict] = {}
    for f in top_parts(rec):
        raw = str(f.qualifiers["label"][0])
        if is_piece_of_part(f, cards) or is_minor(f) or _inside_unchanged(f, rec, cards):
            continue
        slug = slug_of(f)
        c = cards.get(slug, {})
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        # a residue read as X comes from an undetermined base: it is not known to differ
        tokens = [t for t in [*dna, *residues] if not re.fullmatch(r"\d+-\d+|[A-Z]\d+X|[acgt]\d+[^acgt]", t) and not (t in dna and re.fullmatch(r"\d+ins[A-Z]*[^ACGTa-z\d][A-Z]*", t))]
        both = (seqs or {}).get(slug) or ("", "")
        # the very first or last base alone belongs to the neighbour
        if len(tokens) == 1 and dna and not c.get("coding") and re.fullmatch(r"[acgt]\d+[acgt]", tokens[0]) and int(tokens[0][1:-1]) in (1, len(both[0].partition("|")[0])) and len(both[0].partition("|")[0]) > 60:
            continue
        short = [] if c.get("coding") else missing_ends(str(f.extract(rec.seq)).upper(), both[0].partition("|")[0].upper())
        s, e = bounds(f, n)
        beside = False
        if short:           # an end that stands right beside it, as a piece of the same part, is not lacking
            near = [r for g in rec.features if g is not f and slug_of(g) == slug and g.location.strand == f.location.strand and (r := piece_range(str(g.qualifiers["label"][0])))
                    and min((bounds(g, n)[0] - e) % n, (s - bounds(g, n)[1]) % n) <= 200]
            whole = len(both[0].partition("|")[0])
            before = len(short)
            short = [(w, k) for w, k in short if not any(r[0] <= (whole - k + 9 if w == "last" else 9) and r[1] >= (whole - 9 if w == "last" else k - 9) for r in near)]
            # nor one that follows a little further on, behind bases the part does not have
            ring = str(rec.seq).upper() * 3
            back, on = (ring[max(n + s - 1 - 400, 0):n + s - 1], ring[n + e:n + e + 400]) if s <= e else ("", "")
            if f.location.strand == -1:
                back, on = (x[::-1].translate(str.maketrans("ACGT", "TGCA")) for x in (on, back))
            q = both[0].partition("|")[0].upper()
            def follows(w, k):
                lost, side = (q[-k:], on) if w == "last" else (q[:k], back)
                words = [lost[i:i + 14] for i in range(0, len(lost) - 13, 7)]
                return k >= 20 and sum(x in side for x in words) >= 0.6 * len(words)
            short = [(w, k) for w, k in short if not follows(w, k)]
            beside = len(short) < before
        start = rec.annotations.get("starts", {}).get((slug, e if f.location.strand == 1 else s))
        if start:
            start = f"The copy here begins {'-'.join(start[0])}, where the catalog's part has {'-'.join(start[1])}."
        # nor its first residues, which a fusion often leaves out
        head = 0 if start or not c.get("coding") or re.search("intron|interrupted|broken|codon", raw) else _lost_head(f, rec, both[1])
        if head:
            start = f"The first {head} residues of the catalog's part{f', {both[1][:head]},' if head <= 12 else ''} are not here."
        # the engine notes when the residues at an end are not the part's own
        ends = [m for x in f.qualifiers.get("note", []) if (m := re.match(r"not the part's own: the (first|last) (\d+) residues of (\d+)", str(x)))] if not head else []
        if ends and not tokens:
            if at := _shifted_end(rec, f, both[1]):
                seen[(slug, s, "end")] = _shift_told(_names(c, slug), slug, s, e, at, len(both[1].rstrip("*")))
                continue
            seen[(slug, s, "end")] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 30,
                                      "title": f"{_names(c, slug)} {' and '.join('begins' if m[1] == 'first' else 'ends' for m in ends)} in another way",
                                      "text": f"Its {' and its '.join(f'{m[1]} {m[2]} residues' for m in ends)} are not those of the catalog's part. The rest is the same."}
            continue
        if head and not tokens:
            rest = str(f.extract(rec.seq).translate()).rstrip("*") == both[1].rstrip("*")[head:]
            seen[(slug, s, "head")] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 30,
                                       "title": f"{_names(c, slug)} without its first {head} residues", "text": start + (" The rest is the same." if rest else "")}
            continue
        if not tokens and start:
            seen[(slug, s, "start")] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 30,
                                        "title": f"{_names(c, slug)} with another beginning", "text": start + (" The rest is the same." if _same_end(f, rec, both[1]) else "")}
            continue
        if not tokens and short:
            seen[(slug, s)] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 28,
                               "title": f"{_names(c, slug)} without {_ends_text(short)}", "text": f"The other {_size(f):,} bases of the part are here."}
            if "intron" in slug:        # the part may be the shortened form of an intron that is whole here
                seen[(slug, s)] |= {"title": f"Matches part of {_names(c, slug)}", "text": f"These {_size(f):,} bp are the same as in the catalog's part. The rest differs or is not here."}
            continue
        if not tokens or raw == c.get("name") or re.sub(r"_\d+$", "", raw) == c.get("name"):
            continue
        name = _names(c, slug)
        key = (slug, tuple(tokens))
        if key in seen:
            continue
        hit = []
        inside = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", [])) and not slug_of(g)]
        spots = [g for g in inside if str(g.qualifiers["label"][0]) in tokens]
        for child in inside:
            # a sub-feature may have changes in its own name (the operators of PA1lacO-1): that is the part as it is
            if not spots or any(_overlap(child, g) for g in spots):
                lab = str(child.qualifiers["label"][0])
                base, cd, cr = change_tokens(lab)
                if (cd or cr) and base and base not in hit:
                    hit.append(base)
        # a stretch of ten residues or more left out or put in is no "residue change"
        lost = [(int(a), int(b)) for t in residues for a, b in re.findall(r"^Δ(\d+)-(\d+)$", t) if int(b) - int(a) >= 9]
        more = [(int(a), int(k)) for t in residues for a, k in re.findall(r"^(\d+)ins(\d+)aa$", t) if int(k) >= 10]
        if (lost or more) and not count_label(tokens):
            s, e = bounds(f, n)
            stretch = _join([f"{a}\u2013{b}" for a, b in lost]) if lost else ""
            told = [f"Residues {stretch} of the catalog's part are not here."] * bool(lost) + [f"{k} residues that the catalog's part does not have follow its residue {a}." for a, k in more]
            other = [t for t in residues if not re.match(r"Δ\d+-|\d+ins\d+aa", t)]
            seen[key] = {"kind": "broken" if lost else "difference", "tone": "check" if lost and c.get("marker") else "found", "slug": slug, "start": s, "end": e, "minor": False, "score": 88 if lost and c.get("marker") else 55,
                         "title": f"{name} without residues {stretch}" if lost else f"{name} with {_join([str(k) for _, k in more])} residues put in",
                         "text": " ".join(told) + (f" It also carries {_join(other)}." if other else "") + " The reading frame stays open to the end."}
            continue
        broken = any(re.search(r"^[A-Z]\d+\*$|^fs@|start lost", t) for t in residues)
        forms = dict(c.get("forms") or {})
        for pair in [k for k in forms if "+" in k]:
            if set(pair.split("+")) <= set(tokens):
                forms |= dict.fromkeys(pair.split("+"), forms[pair])
        known = [forms[t]["text"] for t in tokens if t in forms and forms[t]["text"]]
        if form := known_form(f, rec, c):
            known = [form["text"]]
        cite = form or next((forms[t] for t in tokens if t in forms), {})
        # the residue behind the start codon is changed by many cloning sites and Kozak sequences
        at_start = bool(residues) and not dna and all(re.fullmatch(r"[A-Z][23][A-Z]", t) for t in residues)
        # and the very last one by what a gene was joined to
        at_start = at_start or len(residues) == 1 and not dna and re.fullmatch(rf"[A-Z]{len((seqs or {}).get(slug, ('', ''))[1].rstrip('*'))}[A-Z]", residues[0]) is not None
        # changed residues side by side right behind the start: the gene got another beginning, not point mutations
        at = [int(re.sub(r"\D", "", t) or 0) for t in residues]
        if len(at) >= 2 and not dna and not count_label(tokens) and not start and not known and not broken and max(at) <= 10 and max(at) - min(at) < 2 * len(at) and len(both[1]) >= 100:
            s, e = bounds(f, n)
            seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": True, "score": 30,
                         "title": f"{name} starts in another way", "text": f"Its first {max(at)} residues are not those of the catalog's part, which begins {both[1][:max(at)]}. The rest is the same."}
            continue
        usual = not broken and (bool(form) or all(forms.get(t, {}).get("usual") for t in tokens))
        s, e = bounds(f, n)
        size = len(both[1].rstrip("*"))
        if residues and not dna and not count_label(tokens) and size >= 60 and all(int(re.sub(r"\D", "", t) or 0) >= size - 5 for t in residues) \
                and _size(f) == 3 * size and _goes_on(f, rec) and (len(residues) > 1 or residues[0][1:-1] == str(size) or str(f.extract(rec.seq)[-3:].translate()) != both[1].rstrip("*")[-1]):
            first = min(int(re.sub(r"\D", "", t)) for t in residues)
            ring, far = rec.seq + rec.seq, 3 * (first - 1)
            tail = str(ring[s - 1 + far:s - 1 + far + 60] if f.location.strand == 1 else ring[e + n - far - 60:e + n - far].reverse_complement())
            # with one or two bases left out, the last residues are the part's own again
            own_end = both[1].rstrip("*")[first:]
            if len(own_end) >= 3 and (more := next((k for k in (1, 2) if _translate(rec, tail[3 + k:]).startswith(own_end)), 0)):
                seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": False, "score": 60,
                             "title": f"{name} has {'one base' if more == 1 else 'two bases'} more at codon {first}",
                             "text": f"The gene reads {tail[:3 + more]} at codon {first} of {size}, and its last residues follow in the frame behind it. "
                                     "Read three by three, the frame is lost there. Some plasmids carry this on purpose, to test a tRNA that reads four bases."}
                continue
            seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": True, "score": 30,
                         "title": f"{name} ends in another way", "text": f"Its last residues differ, from {residues[0]} on, and the reading frame goes on behind them."}
            continue
        what, mixed = "residue" if residues else "base", False
        if "(split by an intron)" in raw or "(with introns)" in raw:
            continue
        count = re.match(r"(\d+) (?:changes|mutations)", tokens[0])
        k = int(count.group(1)) if count else len(tokens)
        text = (f"Your copy carries {_join(tokens)}." if not count
                else f"Your copy differs from the catalog's {name} at {k} positions." if c.get("coding")
                else f"Your copy differs from the catalog's {name} in at least {k} bases, missing and extra ones counted." if len(both[0].partition("|")[0]) <= 3000
                else f"Your copy differs from the catalog's {name} at {k} places.")
        if short:
            text += f" It also lacks {_ends_text(short)}."
        elif c.get("coding") and (span := piece_range(raw)):
            for side, lost in (("first", (span[0] - 1) // 3), ("last", (int(c.get("bp") or 0) - span[1]) // 3)):
                if lost >= 5:
                    text += f" The {side} {lost} residues of {name} are not here."
        elif count and not residues and not beside and abs(gap := _size(f) - int(c.get("bp") or _size(f))) >= 5:
            text = text.rstrip(".") + (f", {abs(gap)} of them because it is {'longer' if gap > 0 else 'shorter'}." if k > abs(gap) and "at least" in text
                                        else f". It is {abs(gap)} bp {'longer' if gap > 0 else 'shorter'}.")
        # the count of an alignment of the whole: the engine's stops at an end that matches badly
        d, here = both[0].partition("|")[0].upper(), str(f.extract(rec.seq)).upper()
        if not c.get("coding") and not beside and not c.get("mcs") and 15 <= len(d) <= 3000:
            gone = dict(short)
            true = edits(here, d[gone.get("first", 0):len(d) - gone.get("last", 0)]) - len(re.findall("[^ACGT]", here))
            if count and (true > k or re.search("[^ACGT]", here)):
                text, k = text.replace(f"at least {k} bases", f"at least {true} bases"), true
            elif not count:
                extra = 0
                for t in tokens:
                    at = [int(x) for x in re.findall(r"\d+", t)]
                    ins = re.search(r"ins([ACGT]+)$", t)
                    extra += at[-1] - at[0] + 1 if t[0] == "Δ" else len(ins[1]) if ins else at[-1] if "ins" in t else 1
                more = true - extra
                if more > 0 and not any("dup" in t for t in tokens):
                    text += f" {more} more {'base does' if more == 1 else 'bases do'} not match."
                    k, mixed = true, True        # the title counts them all, whatever they are
        if count and c.get("coding") and (told := _joined(_all_changes(f, rec, (seqs or {}).get(slug)), len(both[1].rstrip("*")), f, rec, cards)):
            text, k = f"Your copy carries {_join(told)}.", len(told)
            if k != int(count[1]) and (label := str(f.qualifiers["label"][0])).count(f"[{count[1]} "):      # one count on the map and in the text
                rename(rec, f, label.replace(f"[{count[1]} ", f"[{k} "))
            if papers := paper_numbers(told, c):
                text += f" Papers number {'it' if k == 1 else 'them'} {_join(papers)}."
            # all of them side by side at one end: a gene that ends, or starts, in other sequence
            at, size = [int(t[1:-1]) for t in told], len(seqs[slug][1].rstrip("*"))
            at_end, at_front = at[-1] >= size - 1 and at[0] > size - 15, at[0] <= 3 and at[-1] < 15
            if (at_end or at_front) and len(at) >= 0.7 * (at[-1] - at[0] + 1) and not known and not broken:
                got = str(f.extract(rec.seq).translate()).rstrip("*")
                shift = size - len(got)
                part_of = slice(at[0] - 1, size) if at_end else slice(0, at[-1])
                more = ""
                if at_end:                # the frame may go on past the part's own end
                    ring = str(rec.seq + rec.seq + rec.seq)
                    x, y = bounds(f, n)
                    y += n if y < x else 0
                    on = ring[y:y + 300] if f.location.strand != -1 else str((rec.seq + rec.seq)[(x - 301) % n:(x - 301) % n + 300].reverse_complement())
                    from Bio.Seq import Seq
                    more = str(Seq(on[:len(on) // 3 * 3]).translate()).partition("*")[0]
                    if "*" in str(f.extract(rec.seq).translate()):
                        more = ""
                seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": True, "score": 30,
                             "title": f"{name} {'ends' if at_end else 'starts'} in another way",
                             "text": f"Its {'last' if at_end else 'first'} residues read {got[max(0, part_of.start - shift):part_of.stop - shift]}{more if len(more) <= 30 else ', and the frame goes on'}, "
                                     f"where the catalog's part has {seqs[slug][1].rstrip('*')[part_of]}. The rest is the same."}
                continue
        if not count and (papers := paper_numbers(residues, c)):
            text += f" Papers number {'it' if len(residues) == 1 else 'them'} {_join(papers)}."
        if start:
            text += " " + start
        if blank := len(re.findall("[^ACGT]", str(f.extract(rec.seq)).upper())):
            text += f" {blank} of its bases {'is' if blank == 1 else 'are'} undetermined in your file."
        if known:
            text += " " + " ".join(dict.fromkeys(known))
        elif hit:
            text += f" {'The change is in' if k == 1 else 'At least one of them is in'} its {_join([h for h in hit if "crossover" in h] or hit[:3])}.".replace(" / 7 bp overlap", "")
        if slug == "loxP" and any("spacer" in x for x in hit):
            text += " Cre joins two sites whose spacers match, so this one may not recombine with a loxP (PMID 9714735)."
        if c.get("coding") and both[1] and _size(f) - 3 * len(both[1].rstrip("*")) in (0, 3) and not re.search("Δ|ins", raw):
            # other residues at the very end belong to what follows, but the protein's own are gone
            want = both[1].rstrip("*")
            read = _translate(rec, str(f.extract(rec.seq)))[:len(want)]
            j = next((x for x in range(6) if read[-1 - x:-1 - x + 1 or None] == want[-1 - x:-1 - x + 1 or None]), 6)
            if 2 <= j < 6 and not any(int(re.sub(r"\D", "", t) or 0) > len(want) - j for t in residues):
                text += f" Its last {j} residues, {want[-j:]} in the catalog's part, are {read[-j:]} here."
            elif ends:
                text += f" Its {' and its '.join(f'{m[1]} {m[2]} residues' for m in ends)} are not those of the catalog's part."
        crossover = slug.startswith("phiC31_att") and any("crossover" in x for x in hit)
        if crossover:
            text += (" The two bases where the strands are exchanged decide which sites join, and in which direction (PMID 15009897). "
                     "Sites with other bases there are used in pairs, to join several fragments in order (PMID 24225316).")
        if broken:
            start_only = not any(re.search(r"^[A-Z]\d+\*$|^fs@", t) for t in residues)
            title, why = ((f"The start codon of {name} is changed", " Worth checking.") if start_only else
                          (f"The reading frame of {name} is interrupted",
                           " The protein would stop early or change after that point. Worth checking."))
            seen[key] = {"kind": "broken", "tone": "check", "score": 98, "slug": slug, "start": s, "end": e,
                         "title": title, "minor": False, "text": text + why}
            continue
        # the end of a longer promoter that is here too: its changes are told of that one
        if not c.get("coding") and c.get("feature_type") == "promoter" and any(g is not f and cards.get(slug_of(g), {}).get("feature_type") == "promoter" and g.location.strand == f.location.strand
                                                                               and _size(g) > 2 * _size(f) and _overlap(f, g) >= 0.6 * _size(f) for g in top_parts(rec)):
            continue
        # a component's changes are those of the whole it belongs to, which is told on its own
        within = any(g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and not is_piece_of_part(g, cards)
                     and _size(g) > 1.1 * _size(f) and _overlap(f, g) >= 0.95 * _size(f) for g in top_parts(rec))
        if not c.get("coding") and count and _size(f) >= 150 and k > 0.1 * _size(f):
            f.qualifiers["like"] = ["yes"]          # the map does not call it the part itself
        # several changes nobody has described: it may be a natural relative and not our part, changed
        kin = "Closest to " if not known and not usual and not broken and (k >= 3 if c.get("coding") else k >= 3 and (_size(f) < 300 or k > 0.05 * _size(f))) else ""
        seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e,
                     "title": f"{kin}{name}{',' if kin else ''} with {k} {'difference' if not residues and (count or mixed or any(re.search("ins|del|Δ|dup", t) for t in tokens)) else what + ' change'}{'s' if k != 1 else ''}{', without ' + _ends_text(short) if short else f', without its first {head} residues' if head else ', and another beginning' if start else ''}", "text": text,
                     "minor": not crossover and (usual or at_start or within or slug.startswith("lacZalpha") or not (residues or {"-35", "-10"} & {h[-3:] for h in hit})),
                     "score": 34 + (16 if hit else 0) + (14 if residues else 0) - (6 if k > 5 else 0) + (14 if known and not usual else 0)}    # what a change does comes first
        if cite.get("url"):
            seen[key] |= {"source": cite["source"], "url": cite["url"]}
    # changes that all stand at the end of a protein may be one lost base
    for key, x in seen.items():
        f = next((f for f in top_parts(rec) if slug_of(f) == key[0] and bounds(f, len(rec.seq))[0] == x["start"]), None)
        prot = (seqs.get(key[0]) or ("", ""))[1] if f is not None and cards.get(key[0], {}).get("coding") and x["kind"] == "difference" else ""
        if at := prot and _shifted_end(rec, f, prot):
            x |= _shift_told(_names(cards[key[0]], key[0]), key[0], x["start"], x["end"], at, len(prot.rstrip("*")))
            if m := re.fullmatch(r"(.+?) \[[^\]]*\](_\d+)?", str(f.qualifiers["label"][0])):
                rename(rec, f, f"{m[1]} [end in another frame]")
    return list(seen.values())


def _shifted_end(rec, f, prot: str) -> int:
    """The residue from which a protein is read in another frame up to its end, or 0: changes that
    all stand at its end are one lost base rather than substitutions."""
    prot, n = prot.rstrip("*"), len(rec.seq)
    if len(prot) < 60 or f.location.strand not in (1, -1):
        return 0
    s, e = bounds(f, n)
    ring, e = rec.seq + rec.seq + rec.seq, e + (n if e < s else 0)
    text = ring[n + s - 1:n + e + 30] if f.location.strand == 1 else ring[n + s - 31:n + e].reverse_complement()
    mine = _translate(rec, str(text))
    off = [i for i, (x, y) in enumerate(zip(prot, mine), 1) if x != y and i > 1]
    if len(off) < 4 or len(off) > 0.25 * len(prot) or len(off) < 0.6 * (len(prot) - off[0] + 1):
        return 0
    tail = prot[max(off[0], len(prot) - 8):]
    return off[0] if len(tail) >= 5 and any(tail in _translate(rec, str(text)[k:]) for k in (1, 2)) else 0


def hairpin(rec, cards: dict) -> list[dict]:
    """The same 100 bases or more on both sides of an intron, in opposite directions: the
    insert of a hairpin RNA vector."""
    n = len(rec.seq)
    ring = str(rec.seq).upper() * 2
    out = []
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") != "intron" or is_piece_of_part(f, cards):
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        left, right = ring[max(0, s - 1 + n - 1500):s - 1 + n], (ring + ring)[e:e + 1500]
        back = right[::-1].translate(str.maketrans("ACGT", "TGCA"))
        words = {left[i:i + 40]: i for i in range(len(left) - 39)}
        best = (0, 0, 0)
        for j in range(len(back) - 39):
            i = words.get(back[j:j + 40])
            if i is None or j and i and back[j - 1] == left[i - 1]:
                continue
            k = 40
            while i + k < len(left) and j + k < len(back) and left[i + k] == back[j + k]:
                k += 1
            best = max(best, (k, i, j))
        size, i, j = best
        if size < 100 or len(left) + len(right) > n:
            continue
        a = (s - 1 - len(left) + i) % n
        b = (e + len(right) - j - size) % n
        # the ITRs of an AAV plasmid, or two copies of one part, are no insert of an RNA hairpin
        if any(_overlap_span(g, x, x + size, n) >= 0.5 * size and cards.get(slug_of(g), {}).get("feature_type") != "CDS"
               and re.search("ITR|LTR|TIR|IRS|repeat|lox|FRT|att|promoter|terminator|polyA", slug_of(g) + g.type) for g in top_parts(rec) for x in (a, b)):
            continue
        name = _called(f, cards)
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": slug_of(f), "start": a + 1, "end": (b + size - 1) % n + 1, "score": 75,
                    "title": f"The two arms of a hairpin around the {name}",
                    "text": f"The same {size:,} bp start at {a + 1:,} and at {b + 1:,}, in opposite directions, with the intron between them. "
                            "RNA read through both folds back on itself, the layout used to silence a gene by RNA interference."})
    return out[:1]


def repeats(rec, cards: dict) -> list[dict]:
    """Two exact copies of a long stretch. Terminal repeats (LTR, ITR) come in
    pairs by design and are left out."""
    n = len(rec.seq)
    seq = str(rec.seq).upper()
    circ = rec.annotations.get("topology") == "circular"
    text = seq + (seq[:K - 1] if circ else "")
    comp = str(rec.seq.reverse_complement()).upper()
    ctext = comp + (comp[:K - 1] if circ else "")
    by_design = coverage_mask([f for f in top_parts(rec)
                               if re.search(r"LTR|ITR|R-U5|repeat|end\b", str(f.qualifiers["label"][0]))], n)
    index: dict[str, int] = {}
    more: dict[str, list[int]] = {}         # further places of a word that is already repeated (a promoter with its enhancer twice)
    direct: dict[int, list[int]] = {}       # distance between the copies -> where the first one matches
    for i in range(len(text) - K + 1):
        k = text[i:i + K]
        if k in index:
            j, d = index[k], i - index[k]
            if circ and d > n - d:          # shorter the other way round
                j, d = i, n - d
            direct.setdefault(d, []).append(j)
            for h in more.get(k, ()):
                j, d = h, i - h
                if circ and d > n - d:
                    j, d = i, n - d
                direct.setdefault(d, []).append(j)
            if len(more.setdefault(k, [])) < 4:
                more[k].append(i)
        else:
            index[k] = i
    inverted: dict[int, list[int]] = {}
    for i in range(len(ctext) - K + 1):
        j = index.get(ctext[i:i + K])
        if j is not None:
            inverted.setdefault((i - j) % n if circ else i - j, []).append(i)
    found = []
    for kind, diag in (("direct", direct), ("inverted", inverted)):
        for off, pos in diag.items():
            pos = sorted(set(pos))
            if circ and pos[0] == 0 and pos[-1] == n - 1 and len(pos) < n:      # a run over the origin is one run
                k = next(k for k in range(1, len(pos)) if pos[k] > pos[k - 1] + 1)
                pos = pos[k:] + [p + n for p in pos[:k]]
            start = prev = pos[0]
            for p in [*pos[1:], None]:
                if p is not None and p == prev + 1:
                    prev = p
                    continue
                length = prev - start + K
                if length >= MIN_REPEAT_BP:
                    if kind == "direct":
                        a, b = sorted((start % n, (start + off) % n))
                        length = min(length, off, n - off if circ else n)       # copies never overlap
                    else:
                        a, b = (start - off) % n, (n - start - length) % n
                    if length >= MIN_REPEAT_BP:
                        found.append((min(length, n), kind, a, b))
                if p is not None:
                    start = prev = p
    out, used = [], set()
    for length, kind, a, b in sorted(found, reverse=True):
        key = frozenset((a // 50, b // 50))
        if a == b or key in used or sum((by_design + by_design)[a:a + length]) > 0.3 * length:
            continue
        used.add(key)
        names = []
        for f in top_parts(rec):
            s = (bounds(f, n)[0] - 1 - a + 5) % n if circ else bounds(f, n)[0] - 1 - a + 5
            if s >= 0 and s + _size(f) <= length + 10 and _size(f) >= 0.3 * length:
                nm = _called(f, cards)
                if nm not in names:
                    names.append(nm)
        around = [_called(f, cards) for f in top_parts(rec)
                  if _size(f) > 1.2 * length and (a - bounds(f, n)[0] + 1) % n + length <= _size(f)]
        what = f" It is a part of {around[0]}." if around else f" It includes {_join(names[:3])}." if names else ""
        if not around and any(_overlap_span(f, a, a + length, n) < 0.9 * _size(f) for f in top_parts(rec) if _called(f, cards) in names[:3]):
            what = ""
        how = "in the same direction" if kind == "direct" else "in opposite directions"
        ring = seq + (seq[:length - 1] if circ else "")
        one = (seq + seq)[a:a + length]
        other = one[::-1].translate(str.maketrans("ACGT", "TGCA"))
        places = sorted({m.start() for x in (one, other) for m in re.finditer(f"(?={x})", ring)})
        if len(places) > 2:
            text = f"Positions {_join([f'{x + 1:,}' for x in places[:6]])} start identical stretches{', some of them in the other direction' if len({one, other}) == 2 and one in ring and other in ring else ''}.{what}"
        else:
            text = f"Positions {a + 1:,} and {b + 1:,} start identical stretches, {how}.{what}"
        times = "twice" if len(places) <= 2 else f"{len(places)} times"
        # copies that overlap are one short unit, repeated
        unit = min((y - x for x, y in zip(places, places[1:])), default=length)
        if len(places) > 2 and unit < length and all((y - x) % unit == 0 for x, y in zip(places, places[1:]) if y - x < length):
            lo, hi = places[0], places[0] + length
            while lo > 0 and seq[lo - 1] == seq[lo - 1 + unit]:
                lo -= 1
            while hi < n and seq[hi] == seq[hi - unit]:
                hi += 1
            out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": lo + 1, "end": hi, "score": 60 + min(20, length / 100),
                        "title": f"A unit of {unit:,} bp repeats {(hi - lo) // unit} times in a row",
                        "text": f"From {lo + 1:,} to {hi:,} the sequence repeats itself every {unit:,} bp."})
            continue
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": a + 1,
                    "end": (a + length - 1) % n + 1, "score": 60 + min(20, length / 100),
                    "title": f"The same {length:,} bp appear {times}",
                    "text": text})
    return out[:1]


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
        promoters = [x for x in top_parts(rec) if cards.get(slug_of(x), {}).get("feature_type") == "promoter" and x.location.strand == f.location.strand]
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


def held_in_the_er(rec, cards: dict) -> list[dict]:
    """A protein of the catalog whose reading frame ends in KDEL: the signal is four residues, too short for a part, and changes where the protein goes."""
    n, out, seen = len(rec.seq), [], set()
    ring = {1: str(rec.seq).upper() * 2, -1: str(rec.seq.reverse_complement()).upper() * 2}
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if not c.get("coding") or c.get("marker") or f.location.strand not in (1, -1) or _size(f) < 60 or _size(f) % 3:
            continue
        if is_piece_of_part(f, cards) and ((piece_range(str(f.qualifiers["label"][0])) or (0, 0))[0] - 1) % 3:
            continue                    # a piece whose reading frame is not known
        s, e = bounds(f, n)
        strand = f.location.strand
        at, text = (s - 1 if strand == 1 else (n - e) % n), ring[strand]
        k = at + _size(f)
        if text[k - 3:k] in ("TAA", "TAG", "TGA"):
            k -= 3
        while k + 3 <= at + n and text[k:k + 3] not in ("TAA", "TAG", "TGA"):
            k += 3
        if k + 3 > at + n or k - at - _size(f) > 6000:
            continue
        tail = str(type(rec.seq)(text[k - 12:k]).translate())
        if tail != "KDEL":
            continue
        lo = (k - 12) % n if strand == 1 else (n - k) % n
        if lo in seen:
            continue
        seen.add(lo)
        out.append({"kind": "design", "tone": "found", "minor": False, "slug": slug_of(f), "score": 60, "start": lo + 1, "end": (lo + 11) % n + 1,
                    "title": "This protein ends in KDEL, a signal that keeps proteins in the ER",
                    "text": f"The reading frame of {_names(c, slug_of(f))} ends in these four residues. They hold a protein in the endoplasmic reticulum once it has entered it, for which it needs a signal peptide at its start.",
                    "source": "PMID 3545499", "url": "https://pubmed.ncbi.nlm.nih.gov/3545499/"})
    return out
