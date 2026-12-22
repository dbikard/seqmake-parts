"""What the annotation page tells a visitor about their plasmid beyond the map:
pieces of known parts, differences from the catalog's sequence, which DNA is
still unexplained, what is worth checking, and how the file's own annotation
compares. Pure functions over an annotated SeqRecord: no network, no catalog
access beyond the ``cards`` passed in (slug -> the facts of build_site.part_card).

Every statement here is computed from the sequence and the annotation. What a
part *is* or who made it comes from the sourced stories, never from this module.
A finding is a dict: kind, tone ("found" | "check"), title, text, start, end
(1-based inclusive; start > end wraps the origin), slug, score.
"""
from __future__ import annotations

import re

from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.orf_detect import detect_orfs
from seqmake.annotate.qualifiers import is_minor

PART_IRI = "https://w3id.org/seqmake/parts/part/"
MAX_FINDINGS = 5
MIN_PIECE_BP = 40           # shorter pieces are listed in the table, never a finding
MIN_GAP_BP = 300            # an unexplained stretch worth naming
MIN_ORF_AA = 100
MIN_REPEAT_BP = 400         # the shortest exact repeat reported
K = 40                      # seed length of the repeat search

# Origins that keep a plasmid in a cell. Phage f1 (single-stranded packaging) and
# the SV40 origin and oriP (which need T antigen or EBNA1 from the host cell) are not
# here: carrying one does not by itself say where the plasmid replicates.
_NOT_A_REPLICON = re.compile(r"^(f1_ori|SV40_ori|oriP|SV40)")
_CENTRAL = {"rep_origin"}


def slug_of(f) -> str:
    for x in f.qualifiers.get("db_xref", []):
        if str(x).startswith(PART_IRI):
            return str(x)[len(PART_IRI):]
    return ""


def _label(f) -> str:
    label = str((f.qualifiers.get("label") or [f.type])[0])
    for note in f.qualifiers.get("note", []):
        m = re.search(r"original_label: (.+)$", str(note))
        if m:
            return m.group(1).strip()
    return label


def spans(f) -> list[tuple[int, int]]:
    return [(int(p.start), int(p.end)) for p in f.location.parts]


def _size(f) -> int:
    return sum(e - s for s, e in spans(f))


def bounds(f, n: int) -> tuple[int, int]:
    """1-based inclusive start and end, clockwise; start > end over the origin."""
    ps = sorted(spans(f))
    if len(ps) > 1 and ps[0][0] == 0 and ps[-1][1] == n:
        # the piece that touches the end of the record comes first
        i = next(k for k in range(1, len(ps)) if ps[k][0] > ps[k - 1][1])
        return ps[i][0] + 1, ps[i - 1][1]
    return ps[0][0] + 1, ps[-1][1]


def coverage_mask(feats, n: int) -> bytearray:
    mask = bytearray(n)
    for f in feats:
        for s, e in spans(f):
            mask[s:e] = b"\x01" * (e - s)
    return mask


def _covered(f, mask) -> float:
    return sum(sum(mask[s:e]) for s, e in spans(f)) / max(1, _size(f))


def top_parts(rec) -> list:
    """Features that are catalog parts (they carry a part IRI)."""
    return [f for f in rec.features if f.location is not None and slug_of(f)]


def is_piece_of_part(f, cards: dict) -> bool:
    """Only part of the part is here. The engine calls a match whole from 90% of the
    length; a gene that lost 15 bases or more at either end is a piece whatever its
    length, since it may have lost its start or its frame's end."""
    span = piece_range(str(f.qualifiers["label"][0]))
    if span is None:
        return False
    c = cards.get(slug_of(f), {})
    lost = max(span[0] - 1, (c.get("bp") or span[1]) - span[1])
    return bool(f.qualifiers.get("truncated")) or (c.get("feature_type") == "CDS" and lost >= 15)


def _pct(x: float) -> str:
    p = 100 * x
    return "less than 1%" if p < 1 else f"{p:.0f}%"


def _names(card: dict, fallback: str) -> str:
    """What a biologist calls it first, the catalog's precise name after it."""
    name = card.get("name") or fallback
    common = re.sub(r" \([^()]*\)$", "", card.get("common") or "")     # one bracket is enough
    return f"{common} ({name})" if common and _key(common) != _key(name) else name


def _join(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


# ------------------------------------------------------------------ findings

def also_in(slug: str, a: int, b: int, cards: dict, seqs: dict) -> list[str]:
    """Names of the other parts that hold bases a-b (from 1) of this one: compared as
    protein when the part is kept as one, else as DNA on either strand."""
    dna, prot = seqs.get(slug, ("", ""))
    key, i = (prot[(a - 1) // 3:b // 3], 1) if prot else (dna.split("|")[0][a - 1:b], 0)
    if len(key) < 15:
        return []
    return sorted({_names(cards.get(k, {}), k) for k, v in seqs.items() if k != slug and key in v[i]})


def pieces(rec, cards: dict, seqs: dict) -> list[dict]:
    """A piece of a part, where nothing whole explains the same bases."""
    n = len(rec.seq)
    parts = top_parts(rec)
    whole = [f for f in parts if not is_piece_of_part(f, cards)]
    mask = coverage_mask(whole, n)
    whole_slugs = {slug_of(f) for f in whole}
    by_slug: dict[str, list] = {}
    for f in parts:
        c = cards.get(slug_of(f), {})
        if not is_piece_of_part(f, cards) or c.get("mcs") or _covered(f, mask) > 0.3:
            continue
        by_slug.setdefault(slug_of(f), []).append(f)
    out = []
    for slug, fs in by_slug.items():
        c = cards.get(slug, {})
        big = [f for f in fs if _size(f) >= MIN_PIECE_BP]
        if not big or not c.get("bp"):
            continue
        big.sort(key=_size, reverse=True)
        f = big[0]
        total = min(1.0, sum(map(_size, big)) / c["bp"])
        a, b = piece_range(str(f.qualifiers["label"][0]))
        name = _names(c, slug)
        s, e = bounds(f, n)
        if total >= 0.9:            # nearly whole: a gene that lost an end is worth a line
            lost = [f"first {a - 1:,}" if a - 1 >= 15 else "", f"last {c['bp'] - b:,}" if c["bp"] - b >= 15 else ""]
            lost = [x for x in lost if x]
            if c.get("coding") and c.get("feature_type") == "CDS" and len(big) == 1 and lost and slug not in whole_slugs:
                out.append({"kind": "piece", "tone": "found", "slug": slug, "start": s, "end": e,
                            "minor": max(a - 1, c["bp"] - b) < 30,
                            "score": 66, "title": f"{name} without its {_join(lost)} bases",
                            "text": f"The rest of the gene, positions {a:,}\u2013{b:,} of {c['bp']:,}, is here."})
            continue
        if len(big) == 1:
            title = f"A piece of {name}"
            text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}, "
                    f"{_pct(total)} of the whole part. The rest of it was not found.")
            if slug in whole_slugs:
                title = f"An extra piece of {name}"
                text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}. "
                        "A complete copy is also on this plasmid.")
            others = also_in(slug, a, b, cards, seqs)
            if others:
                text += (f" {_join(others)} {'has' if len(others) == 1 else 'have'} the same stretch."
                         if len(others) <= 3 else
                         f" {len(others)} other parts have the same stretch, among them {_join(others[:2])}.")
        else:
            where = _join([f"{x:,}–{y:,}" for x, y in (bounds(g, n) for g in big[:4])])
            title = f"{len(big)} separate pieces of {name}"
            text = (f"They sit at {where} and together make up {_pct(total)} of the part."
                    + (" A complete copy is also on this plasmid." if slug in whole_slugs else ""))
        score = 40 + min(30, _size(f) / 20) + (12 if c.get("coding") else 0) \
            - (15 if slug in whole_slugs else 0) - (14 if is_minor(f) else 0)
        minor = all(map(is_minor, big)) or (not c.get("coding") and _size(f) < 150)
        out.append({"kind": "piece", "tone": "found", "minor": minor, "title": title, "text": text,
                    "start": s, "end": e, "slug": slug, "score": score})
    return out


def broken_markers(rec, cards: dict) -> list[dict]:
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
        if frac >= 0.9 and a == 1:      # a few codons short at its end: vectors carry such forms
            continue
        out.append({"kind": "marker", "tone": "check", "slug": slug_of(f), "start": s, "end": e,
                    "score": 95, "minor": False, "title": f"The only resistance gene found, {c['marker']}, is incomplete",
                    "text": f"Positions {a:,}–{b:,} of {c['bp']:,} were matched ({_pct(frac)}). "
                            "Worth checking if you select with it."})
    return out


def differences(rec, cards: dict) -> list[dict]:
    """Whole parts whose sequence differs from the catalog's, and which annotated
    element the changes fall in."""
    n = len(rec.seq)
    seen: dict[tuple, dict] = {}
    for f in top_parts(rec):
        raw = str(f.qualifiers["label"][0])
        if is_piece_of_part(f, cards) or is_minor(f):
            continue
        slug = slug_of(f)
        c = cards.get(slug, {})
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        tokens = [t for t in [*dna, *residues] if not re.fullmatch(r"\d+-\d+", t)]
        if not tokens or raw == c.get("name") or re.sub(r"_\d+$", "", raw) == c.get("name"):
            continue
        name = _names(c, slug)
        key = (slug, tuple(tokens))
        if key in seen:
            continue
        hit = []
        for child in rec.features:
            if raw in map(str, child.qualifiers.get("parent", [])) and not slug_of(child):
                lab = str(child.qualifiers["label"][0])
                base, cd, cr = change_tokens(lab)
                if (cd or cr) and base and base not in hit:
                    hit.append(base)
        broken = any(re.search(r"^[A-Z]\d+\*$|^fs@|start lost", t) for t in residues)
        s, e = bounds(f, n)
        what = "residue" if residues else "base"
        count = re.match(r"(\d+) (?:changes|mutations)", tokens[0])
        k = int(count.group(1)) if count else len(tokens)
        text = (f"Your copy carries {_join(tokens)}." if not count
                else f"Your copy differs from the catalog's {name} at {k} positions.")
        if hit:
            text += f" {'The change is in' if k == 1 else 'The changes touch'} its {_join(hit[:3])}."
        if broken:
            start_only = not any(re.search(r"^[A-Z]\d+\*$|^fs@", t) for t in residues)
            title, why = ((f"The start codon of {name} is changed", " Worth checking.") if start_only else
                          (f"The reading frame of {name} is interrupted",
                           " The protein would stop early or change after that point. Worth checking."))
            seen[key] = {"kind": "broken", "tone": "check", "score": 98, "slug": slug, "start": s, "end": e,
                         "title": title, "minor": False, "text": text + why}
            continue
        seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e,
                     "title": f"{name} with {k} {what} change{'s' if k != 1 else ''}", "text": text,
                     "minor": not (residues or hit),
                     "score": 34 + (16 if hit else 0) + (14 if residues else 0) - (6 if k > 5 else 0)}
    return list(seen.values())


def gaps(rec, own=()) -> list[tuple[int, int]]:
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
    return [(a, b) for a, b in runs if b - a >= MIN_GAP_BP]


def unexplained(rec, own=()) -> list[dict]:
    """The stretches the catalog does not explain, each with its longest open
    reading frame when it has one, so the visitor can look it up."""
    n = len(rec.seq)
    seq = str(rec.seq).upper()
    orfs = detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs
    out = []
    for a, b in gaps(rec):
        best = None
        for o in orfs:
            segs = o.segments or [(o.start, o.end)]
            inside = 0
            for s, e in segs:
                for shift in (0, n):
                    inside += max(0, min(e + shift, b) - max(s + shift, a))
            if inside >= 0.8 * o.length_bp and (best is None or o.length_aa > best.length_aa):
                best = o
        said = []                   # what the visitor's file calls it, if anything
        for f in own:
            inside = sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in spans(f) for d in (0, n))
            if f.type not in _SKIP_OWN and inside >= 0.5 * _size(f) and inside >= 0.3 * (b - a):
                said.append(own_label(f))
        out.append({"start": a + 1, "end": b if b <= n else b - n, "length": b - a, "yours": said[:2],
                    "seq": (seq + seq)[a:b],
                    "orf_aa": best.length_aa if best else 0,
                    "protein": best.protein_seq if best else ""})
    return sorted(out, key=lambda g: (-g["orf_aa"], -g["length"]))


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
    direct: dict[int, list[int]] = {}
    for i in range(len(text) - K + 1):
        k = text[i:i + K]
        if k in index:
            direct.setdefault(i - index[k], []).append(i)
        else:
            index[k] = i
    inverted: dict[int, list[int]] = {}
    for i in range(len(ctext) - K + 1):
        j = index.get(ctext[i:i + K])
        if j is not None:
            inverted.setdefault(i - j, []).append(i)
    found = []
    for kind, diag in (("direct", direct), ("inverted", inverted)):
        for off, pos in diag.items():
            pos.sort()
            start = prev = pos[0]
            for p in [*pos[1:], None]:
                if p is not None and p == prev + 1:
                    prev = p
                    continue
                length = prev - start + K
                if length >= MIN_REPEAT_BP:
                    a = (start - off) % n
                    b = start % n if kind == "direct" else (n - start - length) % n
                    found.append((min(length, n), kind, a, b))
                if p is not None:
                    start = prev = p
    out, used = [], set()
    for length, kind, a, b in sorted(found, reverse=True):
        key = frozenset((a // 50, b // 50))
        if a == b or key in used or sum(by_design[a:a + length]) > 0.3 * length:
            continue
        used.add(key)
        names = []
        for f in top_parts(rec):
            s, e = min(spans(f))[0], max(spans(f))[1]
            if s >= a - 5 and e <= a + length + 5 and _size(f) >= 0.3 * length:
                nm = _names(cards.get(slug_of(f), {}), slug_of(f))
                if nm not in names:
                    names.append(nm)
        what = f" It includes {_join(names[:3])}." if names else ""
        how = "in the same direction" if kind == "direct" else "in opposite directions"
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": a + 1,
                    "end": (a + length - 1) % n + 1, "score": 60 + min(20, length / 100),
                    "title": f"The same {length:,} bp appear twice",
                    "text": f"Positions {a + 1:,} and {b + 1:,} start identical stretches, {how}.{what}"})
    return out[:1]


# ------------------------------------------------------------------ profile

_HOST = {"e_coli": "E. coli", "bacteria": "other bacteria", "s_cerevisiae": "S. cerevisiae",
         "yeast": "yeast", "mammalian": "mammalian cells", "plants": "plants", "insect": "insect cells"}


def profile(rec, cards: dict) -> dict:
    """Where it replicates and what selects for it, from whole parts only."""
    hosts, origins, markers, copies = [], [], [], []
    present = {slug_of(f) for f in top_parts(rec) if not is_piece_of_part(f, cards)}
    for f in top_parts(rec):
        if is_piece_of_part(f, cards):
            continue
        slug = slug_of(f)
        c = cards.get(slug, {})
        name = _names(c, slug)
        if (c.get("feature_type") == "rep_origin" or slug.startswith("CEN")) \
                and not _NOT_A_REPLICON.match(slug):
            if name not in origins:
                origins.append(name)
                # a value measured with rop is not one for a plasmid that lost it
                fits = [m for m in c.get("copies") or [] if present.issuperset(m["with"]) and present.isdisjoint(m["without"])]
                copies += [{**m, "origin": name} for m in fits[:1]]
            for h in c.get("hosts", []):
                if _HOST.get(h) and _HOST[h] not in hosts:
                    hosts.append(_HOST[h])
        if c.get("marker") and c["marker"] not in markers:
            markers.append(c["marker"])
    return {"replicates_in": hosts, "origins": origins, "copies": copies, "markers": markers,
            "shuttle": "E. coli" in hosts and any(h not in ("E. coli", "other bacteria") for h in hosts)}


# ------------------------------------------------------------------ the file's own map

_SKIP_OWN = {"source", "primer_bind", "primer", "gene", "misc_difference", "variation", "conflict",
             "old_sequence", "exon"}


def _overlap(a, b) -> int:
    return sum(max(0, min(e, y) - max(s, x)) for s, e in spans(a) for x, y in spans(b))


def own_label(f) -> str:
    for k in ("label", "gene", "product", "standard_name", "note"):
        if f.qualifiers.get(k):
            return " ".join(str(f.qualifiers[k][0]).split())[:80]
    return f.type


def _key(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


def map_check(rec, own: list, cards: dict) -> tuple[dict | None, list]:
    """The file's own features against ours: the ones we also place (with our name
    when it differs), and the ones we do not. None when the file had none. Second,
    the file's features to keep on the map: everything of theirs we do not place."""
    n = len(rec.seq)
    everything = own
    own = [f for f in own if f.type not in _SKIP_OWN and f.location is not None
           and _size(f) >= 10 and _size(f) < 0.95 * n]
    if not own:
        return None, everything
    keep = [f for f in everything if not any(f is g for g in own)]
    ours = [f for f in rec.features if f.location is not None and f.type != "source" and _size(f) >= 10]
    matched, only_yours, ours_hit = [], [], set()
    for f in own:
        best, score = None, 0.0
        for g in ours:
            ov = _overlap(f, g)
            if ov >= 0.5 * _size(f) and ov >= 0.5 * _size(g):
                s = ov / max(_size(f), _size(g)) + (0.2 if slug_of(g) else 0)
                if s > score:
                    best, score = g, s
        s, e = bounds(f, n)
        row = {"yours": own_label(f), "type": f.type, "start": s, "end": e}
        if best is None:
            inside = next((g for g in ours if _overlap(f, g) >= 0.8 * _size(f)), None)
            c = cards.get(slug_of(inside), {}) if inside is not None else {}
            names = {_key(x) for x in [_label(inside), c.get("name", ""), c.get("common", ""),
                                       *c.get("all_names", [])] if x} if inside is not None else set()
            mine = _key(row["yours"])
            if c and mine in names | {k + _key(f.type) for k in names}:
                # The same element, drawn shorter in the file ("CMV promoter" without its enhancer).
                ours_hit.add(id(inside))
                matched.append({**row, "ours": _label(inside), "common": _names(c, "") or _label(inside),
                                "slug": slug_of(inside), "same_name": True})
                continue
            row["inside"] = _label(inside) if inside is not None else ""
            only_yours.append(row)
            keep.append(f)
            continue
        ours_hit.add(id(best))
        c = cards.get(slug_of(best), {})
        known = {_key(x) for x in [_label(best), c.get("name", ""), c.get("common", ""),
                                   c.get("marker", ""), *c.get("all_names", [])] if x}
        mine, theirs = _key(row["yours"]), _names(c, "") or _label(best)
        same = any(k and (k in mine or mine in k) for k in known if len(k) > 1)
        matched.append({**row, "ours": _label(best), "common": theirs, "slug": slug_of(best), "same_name": same})
    own_mask = coverage_mask(own, n)
    new = []
    for g in top_parts(rec):
        if id(g) in ours_hit or is_minor(g) or _covered(g, own_mask) > 0.5:
            continue
        s, e = bounds(g, n)
        new.append({"label": _label(g), "slug": slug_of(g), "start": s, "end": e,
                    "common": _names(cards.get(slug_of(g), {}), slug_of(g))})
    return {"n_own": len(own), "matched": matched, "only_yours": only_yours, "new": new}, keep


# ------------------------------------------------------------------ all of it

def stories_for(rec, stories: dict, cards: dict) -> list[dict]:
    """The sourced stories of the whole parts on this plasmid, once each: genes and
    origins first, then promoters and the rest, small sites last."""
    def rank(f):
        c = cards.get(slug_of(f), {})
        kind = c.get("category", "")
        first = 0 if c.get("marker") or f.type == "rep_origin" else 1 if c.get("feature_type") == "CDS" else 2
        return (3 if kind == "operator" or _size(f) < 25 else first, min(spans(f)))
    out, seen = [], set()
    for f in sorted(top_parts(rec), key=rank):
        slug = slug_of(f)
        st = stories.get(slug)
        if not st or is_piece_of_part(f, cards) or st["key"] in seen:
            continue
        seen.add(st["key"])
        out.append({**st, "slug": slug})
    return out


def insights(rec, own: list, cards: dict, stories: dict, seqs: dict | None = None) -> dict:
    check, unmatched = map_check(rec, own, cards)
    left = unexplained(rec, own)
    broken = broken_markers(rec, cards)
    taken = {f["slug"] for f in broken}
    finds = broken + repeats(rec, cards) + differences(rec, cards) \
        + [p for p in pieces(rec, cards, seqs or {}) if p["slug"] not in taken]
    finds.sort(key=lambda f: -f["score"])
    # main: warnings, then at most two of one kind, so the list stays varied.
    # Everything else is kept as minor, behind the page's "Show minor" switch.
    main, minor, counts = [], [], {}
    for f in finds:
        counts[f["kind"]] = counts.get(f["kind"], 0) + (not f["minor"])
        room = f["tone"] == "check" or (len(main) < MAX_FINDINGS and counts[f["kind"]] <= 2)
        (main if room and not f["minor"] else minor).append({**f, "minor": not (room and not f["minor"])})
    return {"findings": main + minor, "unexplained": left[:6],
            "profile": profile(rec, cards), "map_check": check, "unmatched": unmatched,
            "stories": stories_for(rec, stories, cards)}
