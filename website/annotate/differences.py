"""Differences: how a whole part on the plasmid differs from the catalog's sequence, and in which of its elements."""
from __future__ import annotations

import re
from dataclasses import dataclass

from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.qualifiers import is_minor

from naming import known_form
from record import (
    _join,
    _names,
    _overlap,
    _size,
    _translate,
    as_read,
    bounds,
    complement,
    edits,
    finding,
    followed,
    is_piece_of_part,
    place_in_part,
    rename,
    sequences_of,
    slug_of,
    top_parts,
)


def _inside_unchanged(f, rec, cards: dict) -> bool:
    """The feature lies in a larger catalog part that is here whole and unchanged: its
    differences belong to that part (the two dTomato halves of a tdTomato)."""
    coding = cards.get(slug_of(f), {}).get("coding")

    def unchanged(g) -> bool:
        return re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])) == cards.get(slug_of(g), {}).get("name")
    return any(slug_of(g) != slug_of(f) and _size(g) > _size(f) and _overlap(f, g) == _size(f)
               and (unchanged(g) or not coding and not is_piece_of_part(g, cards)) for g in top_parts(rec))


def _all_changes(f, rec, q: str, most: int = 12) -> list[str]:
    """Every changed residue of a whole protein, where the map only gives their number."""
    dna = f.extract(rec.seq)
    if not q or len(dna) % 3:
        return []
    got = str(dna.translate()).rstrip("*")
    skipped = len(q) - len(got)             # a copy may lack its first residues, up to three
    if not 0 <= skipped <= 3:
        return []
    diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[skipped:], got), skipped + 1) if x != y and i > 1]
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


def count_label(tokens: list) -> bool:
    return bool(tokens) and re.match(r"\d+ (?:changes|mutations)", tokens[0]) is not None


def _goes_on(f, rec) -> bool:
    """No stop codon at the end of a gene, nor right behind it."""
    n, strand, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    at = e if strand != -1 else (s - 4) % n
    behind = as_read((rec.seq * 2)[at:at + 3], strand)
    return "*" not in str((f.extract(rec.seq) + behind).translate())


def _lost_head(f, rec, prot: str) -> int:
    """How many residues of a protein's beginning are not here, three or more, though it is drawn as the whole
    protein: the one in a fusion may start at its sixth. None when what stands in front is like them."""
    q, n, strand, (s, e) = prot.rstrip("*"), len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    if len(q) < 60 or _size(f) % 3 or strand not in (1, -1):
        return 0
    got = str(f.extract(rec.seq).translate())
    lost = next((k for k in range(3, 41) if got[:12] == q[k:k + 12]), 0)
    if not lost or got[:12] == q[:12]:
        return 0
    ring, far = rec.seq * 3, 3 * lost + 18
    if rec.annotations.get("topology") != "circular" and (s - 1 if strand == 1 else n - e) < 3 * lost:
        return 0                        # the sequence starts here: what came before is not known
    front = str(as_read(ring[n + s - 1 - far:n + s - 1] if strand == 1 else ring[n + e:n + e + far], strand).translate())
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


def _shift_told(c: Copy, at: int) -> dict:
    return c.told(f"{c.name}: the reading frame shifts near its end",
                  f"A base is missing or added near codon {at} of {len(c.protein)}. From there on, "
                  "the bases are those of the catalog's part, but they are read in another frame, so the protein ends in other residues.", 48, minor=False)


def _in_words(tokens: list[str], protein: bool) -> str:
    """The changes of a copy as a sentence. Bases or residues put in or left out are said in words: next to the
    name of a part, "32insA" does not tell whose A it is. ``protein``: the changes are of residues."""
    unit = "residue" if protein else "base"
    subs, more, lost = [], [], []
    for t in tokens:
        if m := re.fullmatch(r"(\d+)ins(?:(\d+)(?:bp|aa)|([A-Z]+))", t):
            what = f"{m[2]} extra {unit}s" if m[2] else f"an extra {m[3]}" if len(m[3]) == 1 else f"the extra {unit}s {m[3]}"
            more.append(f"{what} after {unit} {int(m[1]):,}")
        elif m := re.fullmatch(r"Δ([A-Z*]?)(\d+)(?:-(\d+))?", t):
            lost.append(f"{m[1]}{int(m[2]):,}" + (f"\u2013{int(m[3]):,}" if m[3] else ""))
        else:
            subs.append(t)
    if any(re.search("ins|Δ|fs@|dup", t) for t in subs):
        return f"Your copy carries {_join(tokens)}."
    one = len(lost) == 1 and "\u2013" not in lost[0]
    lacks = f"lacks {unit}" if one else f"lacks {unit}s"
    said = [f"{verb} {_join(them)}" for verb, them in (("carries", subs), ("has", more), (lacks, lost)) if them]
    return f"Your copy {_join(said)}."


def blanks(f, rec) -> str:
    blank = len(re.findall("[^ACGT]", str(f.extract(rec.seq)).upper()))
    return f" {blank} of its bases {'is' if blank == 1 else 'are'} undetermined in your file." if blank else ""


@dataclass
class Copy:
    """A whole part on the plasmid, beside the catalog's."""
    rec: object
    cards: dict
    seqs: dict
    f: object

    def __post_init__(self):
        f, self.n, self.slug = self.f, len(self.rec.seq), slug_of(self.f)
        self.card = self.cards.get(self.slug, {})
        self.coding, self.name = bool(self.card.get("coding")), _names(self.card, self.slug)
        self.dna, self.protein = sequences_of(self.seqs.get(self.slug))
        self.start, self.end, self.size, self.forward = *bounds(f, self.n), _size(f), f.location.strand != -1
        self.label = str(f.qualifiers["label"][0])
        _, self.bases, self.residues = change_tokens(re.sub(r"_\d+$", "", self.label))
        self.changes = list(filter(self._is_known_to_differ, [*self.bases, *self.residues]))
        self.counted = count_label(self.changes)                # the label gives their number, and not each of them
        self.lacks, self.beside = ([], False) if self.coding else _lacking_ends(self)
        self.lost_head, self.beginning = _beginning(self)
        # the engine notes when the residues at an end are not the part's own
        noted = (re.match(r"not the part's own: the (first|last) (\d+) residues of (\d+)", str(x)) for x in f.qualifiers.get("note", []))
        self.foreign_ends = [] if self.lost_head else list(filter(None, noted))

    def _is_known_to_differ(self, token: str) -> bool:
        """Not the positions of a piece, and nothing that an undetermined base makes: a residue read as X, a base as N."""
        if re.fullmatch(r"\d+-\d+|[A-Z]\d+X|[acgt]\d+[^acgt]", token):
            return False
        return not (token in self.bases and re.fullmatch(r"\d+ins[A-Z]*[^ACGTa-z\d][A-Z]*", token))

    def told(self, title: str, text: str, score: float = 30, *, kind: str = "difference", minor: bool = True, **more) -> dict:
        return finding(kind, self.slug, self.start, self.end, title, text, score, minor=minor, **more)

    def read(self) -> str:
        """It, as protein."""
        return str(self.f.extract(self.rec.seq).translate())

    def places(self) -> list[int]:
        """The residues that changed."""
        return [int(re.sub(r"\D", "", t) or 0) for t in self.residues]


def _lacking_ends(c: Copy) -> tuple[list[tuple[str, int]], bool]:
    """Which ends of a DNA part are not here, and whether one that seemed to be lacking stands close by instead."""
    q, n, whole = c.dna, c.n, len(c.dna)
    short = missing_ends(str(c.f.extract(c.rec.seq)).upper(), q)
    if not short:
        return short, False

    def close_by(g) -> bool:
        x, y = bounds(g, n)
        return min((x - c.end) % n, (c.start - y) % n) <= 200
    copies = [g for g in top_parts(c.rec) if g is not c.f and slug_of(g) == c.slug and g.location.strand == c.f.location.strand]
    near = [r for g in copies if (r := place_in_part(g)) and close_by(g)]
    back = on = ""                      # the 400 bases in front of it and behind it
    if c.start <= c.end:
        ring = str(c.rec.seq).upper() * 3
        back, on = ring[max(n + c.start - 401, 0):n + c.start - 1], ring[n + c.end:n + c.end + 400]
        if not c.forward:
            back, on = complement(on), complement(back)

    def a_piece_beside(which: str, k: int) -> bool:
        first, last = (whole - k, whole) if which == "last" else (0, k)
        return any(a <= first + 9 and b >= last - 9 for a, b in near)

    def follows(which: str, k: int) -> bool:
        """It comes a little further on, behind bases the part does not have."""
        lost, side = (q[-k:], on) if which == "last" else (q[:k], back)
        words = [lost[i:i + 14] for i in range(0, len(lost) - 13, 7)]
        return k >= 20 and sum(x in side for x in words) >= 0.6 * len(words)
    left = [(w, k) for w, k in short if not a_piece_beside(w, k) and not follows(w, k)]
    return left, len(left) < len(short)


def _beginning(c: Copy) -> tuple[int, str]:
    """How many of its first residues are not here, as a fusion often leaves them out, and what to say
    when it begins otherwise."""
    if start := c.rec.annotations.get("starts", {}).get((c.slug, c.end if c.f.location.strand == 1 else c.start)):
        return 0, f"The copy here begins {'-'.join(start[0])}, where the catalog's part has {'-'.join(start[1])}."
    if not c.coding or re.search("intron|interrupted|broken|codon", c.label) or not (head := _lost_head(c.f, c.rec, c.protein)):
        return 0, ""
    which = f", {c.protein[:head]}," if head <= 12 else ""
    return head, f"The first {head} residues of the catalog's part{which} are not here."


def differences(rec, cards: dict, seqs: dict | None = None) -> list[dict]:
    """Whole parts whose sequence differs from the catalog's, and which annotated
    element the changes fall in."""
    seen: dict[tuple, tuple[Copy, dict]] = {}
    for f in top_parts(rec):
        if is_piece_of_part(f, cards) or is_minor(f) or _inside_unchanged(f, rec, cards):
            continue
        c = Copy(rec, cards, seqs or {}, f)
        key = (c.slug, tuple(c.changes) or c.start)             # two copies with the same changes are told once
        if share := next((t for t in c.residues if re.fullmatch(r"\d+%", t)), None):     # "relative of EBNA1 (94%)"
            key, told = (c.slug, c.start), _relative(c, share)
        elif not c.changes:
            told = _same_but_for_an_end(c)
        elif key in seen or _only_an_end_base(c) or c.card.get("name") in (c.label, re.sub(r"_\d+$", "", c.label)):
            continue
        else:
            told = _stretch_more_or_less(c) or _another_beginning(c) or _another_end(c) or _changed(c)
        if told:
            seen[key] = c, told
    for c, told in seen.values():       # changes that all stand at the end of a protein may be one lost base
        if c.coding and told["kind"] == "difference" and (at := _shifted_end(rec, c.f, c.protein)):
            told |= _shift_told(c, at)
            if m := re.fullmatch(r"(.+?) \[[^\]]*\](_\d+)?", str(c.f.qualifiers["label"][0])):
                rename(rec, c.f, f"{m[1]} [end in another frame]")
    return [told for _, told in seen.values()]


def _relative(c: Copy, share: str) -> dict:
    told = _joined(_all_changes(c.f, c.rec, c.protein), len(c.protein), c.f, c.rec, c.cards) or []
    return c.told(f"A relative of {c.name}", f"{share} of its residues are those of the catalog's part."
                  + (f" Your copy carries {_join(told)}." if told else "") + blanks(c.f, c.rec), 40)


def _only_an_end_base(c: Copy) -> bool:
    """The very first or last base alone belongs to the neighbour."""
    return len(c.changes) == 1 and bool(c.bases) and not c.coding and len(c.dna) > 60 \
        and re.fullmatch(r"[acgt]\d+[acgt]", c.changes[0]) is not None and int(c.changes[0][1:-1]) in (1, len(c.dna))


def _same_but_for_an_end(c: Copy) -> dict | None:
    """No change in the part itself: it may begin or end in another way, or lack an end."""
    if c.foreign_ends:
        if at := _shifted_end(c.rec, c.f, c.protein):
            return _shift_told(c, at)
        return c.told(f"{c.name} {' and '.join('begins' if m[1] == 'first' else 'ends' for m in c.foreign_ends)} in another way",
                      f"{_foreign(c)} The rest is the same.")
    if c.lost_head:
        return c.told(f"{c.name} without its first {c.lost_head} residues",
                      c.beginning + (" The rest is the same." if c.read().rstrip("*") == c.protein[c.lost_head:] else ""))
    if c.beginning:
        return c.told(f"{c.name} with another beginning", c.beginning + (" The rest is the same." if _same_end(c.f, c.rec, c.protein) else ""))
    if c.lacks and "intron" in c.slug:          # the part may be the shortened form of an intron that is whole here
        return c.told(f"Matches part of {c.name}",
                      f"These {c.size:,} bp are the same as in the catalog's part. The rest differs or is not here.", 28)
    if c.lacks:
        return c.told(f"{c.name} without {_ends_text(c.lacks)}", f"The other {c.size:,} bases of the part are here.", 28)
    return None


def _foreign(c: Copy) -> str:
    return f"Its {' and its '.join(f'{m[1]} {m[2]} residues' for m in c.foreign_ends)} are not those of the catalog's part."


def _stretch_more_or_less(c: Copy) -> dict | None:
    """A stretch of ten residues or more left out or put in is no "residue change"."""
    lost = [(int(a), int(b)) for t in c.residues for a, b in re.findall(r"^Δ(\d+)-(\d+)$", t) if int(b) - int(a) >= 9]
    more = [(int(a), int(k)) for t in c.residues for a, k in re.findall(r"^(\d+)ins(\d+)aa$", t) if int(k) >= 10]
    if c.counted or not (lost or more):
        return None
    stretch = _join([f"{a}\u2013{b}" for a, b in lost]) if lost else ""
    said = [f"Residues {stretch} of the catalog's part are not here."] if lost else []
    said += [f"{k} residues that the catalog's part does not have follow its residue {a}." for a, k in more]
    if other := [t for t in c.residues if not re.match(r"Δ\d+-|\d+ins\d+aa", t)]:
        said.append(f"It also carries {_join(other)}.")
    text = " ".join([*said, "The reading frame stays open to the end."])
    if not lost:
        return c.told(f"{c.name} with {_join([str(k) for _, k in more])} residues put in", text, 55, minor=False)
    score, tone = (88, "check") if c.card.get("marker") else (55, "found")
    return c.told(f"{c.name} without residues {stretch}", text, score, kind="broken", minor=False, tone=tone)


def _is_broken(c: Copy) -> bool:
    return any(re.search(r"^[A-Z]\d+\*$|^fs@|start lost", t) for t in c.residues)


def _described(c: Copy) -> tuple[list[str], dict, bool]:
    """What is known of its changes: in words, with the source, and whether many plasmids carry them."""
    forms = dict(c.card.get("forms") or {})
    for pair in [k for k in forms if "+" in k]:
        if set(pair.split("+")) <= set(c.changes):
            forms |= dict.fromkeys(pair.split("+"), forms[pair])
    if form := known_form(c.f, c.rec, c.card):
        return [form["text"]], form, True
    described = [forms[t] for t in c.changes if t in forms]
    usual = all(forms.get(t, {}).get("usual") for t in c.changes)
    return [form["text"] for form in described if form["text"]], next(iter(described), {}), usual


def _another_beginning(c: Copy) -> dict | None:
    """Changed residues side by side right behind the start: the gene got another beginning, not point mutations."""
    at = c.places()
    if c.bases or c.counted or c.beginning or len(c.protein) < 100 or len(at) < 2:
        return None
    first, last = min(at), max(at)
    if last > 10 or last - first >= 2 * len(at) or _is_broken(c) or _described(c)[0]:
        return None
    return c.told(f"{c.name} starts in another way",
                  f"Its first {last} residues are not those of the catalog's part, which begins {c.protein[:last]}. The rest is the same.")


def _another_end(c: Copy) -> dict | None:
    """Only its last residues differ, and the reading frame goes on behind them."""
    size, at = len(c.protein), c.places()
    if not at or c.bases or c.counted or size < 60 or min(at) < size - 5 or c.size != 3 * size or not _goes_on(c.f, c.rec):
        return None
    if len(at) == 1 and c.residues[0][1:-1] != str(size) and c.read()[-1] == c.protein[-1]:
        return None                     # one residue close to the end: a change like any other
    first = min(at)
    far = 3 * (first - 1)
    lo = c.start - 1 + far if c.forward else c.end + c.n - far - 60
    tail = str(as_read((c.rec.seq * 2)[lo:lo + 60], c.f.location.strand))
    # with one or two bases left out, the last residues are the part's own again
    own_end = c.protein[first:]
    if len(own_end) >= 3 and (more := next((k for k in (1, 2) if _translate(c.rec, tail[3 + k:]).startswith(own_end)), 0)):
        return c.told(f"{c.name} has {'one base' if more == 1 else 'two bases'} more at codon {first}",
                      f"The gene reads {tail[:3 + more]} at codon {first} of {size}, "
                      "and its last residues follow in the frame behind it. Read three by three, the frame is lost there.", 60, minor=False)
    return c.told(f"{c.name} ends in another way",
                  f"Its last residues differ, from {c.residues[0]} on, and the reading frame goes on behind them.")


def _changed(c: Copy) -> dict | None:
    """Changes inside the part: how many, which, and where they fall."""
    if "(split by an intron)" in c.label or "(with introns)" in c.label:
        return None
    (known, cite, usual), broken, given = _described(c), _is_broken(c), _number_given(c)
    hit = _elements_hit(c)
    k, text, differs = _how_many(c)
    if c.coding and given and (named := _joined(_all_changes(c.f, c.rec, c.protein), len(c.protein), c.f, c.rec, c.cards)):
        k, text = len(named), f"Your copy carries {_join(named)}."
        if k != given and f"[{given} " in c.label:      # one count on the map and in the text
            rename(c.rec, c.f, c.label.replace(f"[{given} ", f"[{k} "))
        if not known and not broken and (instead := _all_at_one_end(c, [int(t[1:-1]) for t in named])):
            return instead
    if c.beginning:
        text += f" {c.beginning}"
    text += blanks(c.f, c.rec)
    if known:
        text += " " + " ".join(dict.fromkeys(known))
    elif hit:
        text += _where_they_fall(hit, k)
    if c.slug == "loxP" and any("spacer" in x for x in hit):
        text += " Cre joins two sites whose spacers match, so this one may not recombine with a loxP (PMID 9714735)."
    text += _last_residues(c)
    crossover = c.slug.startswith("phiC31_att") and any("crossover" in x for x in hit)
    if crossover:
        text += (" The two bases where the strands are exchanged decide which sites join, and in which direction (PMID 15009897). "
                 "Sites with other bases there are used in pairs, to join several fragments in order (PMID 24225316).")
    if broken:
        return _broken(c, text)
    if _end_of_a_longer_promoter(c):
        return None
    # several changes nobody has described: it may be a natural relative and not our part, changed
    relative = not known and not usual and k >= 3 and (c.coding or c.size < 300 or k > 0.05 * c.size)
    what = "difference" if differs else "residue change" if c.residues else "base change"
    title = (f"Closest to {c.name}, with " if relative else f"{c.name} with ") + f"{k} {what}{'s' * (k != 1)}" + _and_at_an_end(c)
    matters = c.residues or any(h.endswith(("-35", "-10")) for h in hit)
    minor = not crossover and (usual or not matters or _at_an_end_cloning_changes(c) or _part_of_a_whole(c) or c.slug.startswith("lacZalpha"))
    # what a change does comes first
    score = 34 + 16 * bool(hit) + 14 * bool(c.residues) - 6 * (k > 5) + 14 * bool(known and not usual)
    source = {"source": cite["source"], "url": cite["url"]} if cite.get("url") else {}
    return c.told(title, text, score, minor=bool(minor), **source)


def _where_they_fall(hit: list[str], k: int) -> str:
    """The elements that ``k`` changes fall in: of a recombination site, where the strands cross over."""
    which = [h for h in hit if "crossover" in h] or hit[:3]
    opening = "The change is in" if k == 1 else "At least one of them is in"
    return f" {opening} its {_join(which)}.".replace(" / 7 bp overlap", "")


def _broken(c: Copy, text: str) -> dict:
    """A gene that is not read to its end, or not from its start."""
    title = f"The start codon of {c.name} is changed"
    if any(re.search(r"^[A-Z]\d+\*$|^fs@", t) for t in c.residues):
        title = f"The reading frame of {c.name} is interrupted"
        text += " The frame stops or shifts at that point."
    return c.told(title, text, 98, kind="broken", minor=False, tone="check")


def _and_at_an_end(c: Copy) -> str:
    """What the title adds on the ends of a changed copy."""
    if c.lacks:
        return f", without {_ends_text(c.lacks)}"
    if c.lost_head:
        return f", without its first {c.lost_head} residues"
    return ", and another beginning" if c.beginning else ""


def _number_given(c: Copy) -> int:
    """The number in a label that counts changes instead of naming them all: "7 changes", or "D10A, 6 other changes"; else 0."""
    others = (re.fullmatch(r"(\d+) other changes?", t) for t in c.changes)
    found = re.match(r"(\d+) (?:changes|mutations)", c.changes[0]) or next(filter(None, others), None)
    return int(found[1]) if found else 0


def _how_many(c: Copy) -> tuple[int, str, bool]:
    """(the number of changes, the changes in words, whether they are of several kinds)"""
    given, size = _number_given(c), len(c.dna)
    k = given if c.counted else len(c.changes) + given - bool(given)        # "D10A, H840A, 6 other changes" are eight
    if not given:
        text = _in_words(c.changes, bool(c.residues))
    else:
        where = (f"at {k} positions" if c.coding else f"at {k} places" if size > 3000
                 else f"in at least {k} bases, missing and extra ones counted")
        text = f"Your copy differs from the catalog's {c.name} {where}."
    bp = int(c.card.get("bp") or 0)
    if c.lacks:
        text += f" It also lacks {_ends_text(c.lacks)}."
    elif c.coding and (span := piece_range(c.label)):
        for side, lost in (("first", (span[0] - 1) // 3), ("last", (bp - span[1]) // 3)):
            if lost >= 5:
                text += f" The {side} {lost} residues of {c.name} are not here."
    elif given and not c.residues and not c.beside and abs(gap := c.size - (bp or c.size)) >= 5:
        bases, longer = abs(gap), "longer" if gap > 0 else "shorter"
        among_them = k > bases and "at least" in text
        text = text.rstrip(".") + (f", {bases} of them because it is {longer}." if among_them else f". It is {bases} bp {longer}.")
    differs = not c.residues and (bool(given) or any(re.search("ins|del|Δ|dup", t) for t in c.changes))
    if c.coding or c.beside or c.card.get("mcs") or not 15 <= size <= 3000:
        return k, text, differs
    # the count of an alignment of the whole: the engine's stops at an end that matches badly
    here, gone = str(c.f.extract(c.rec.seq)).upper(), dict(c.lacks)
    open_bases = len(re.findall("[^ACGT]", here))
    true = edits(here, c.dna[gone.get("first", 0):size - gone.get("last", 0)]) - open_bases
    if given and (true > k or open_bases):
        return true, text.replace(f"at least {k} bases", f"at least {true} bases"), differs
    if given:
        return k, text, differs
    more = true - sum(map(_bases_changed, c.changes))
    if more <= 0 or any("dup" in t for t in c.changes):
        return k, text, differs
    return true, text + f" {more} more {'base does' if more == 1 else 'bases do'} not match.", not c.residues


def _bases_changed(token: str) -> int:
    """How many bases one change of a label stands for: Δ8-10, 100insGA, 100ins12bp or A8G."""
    numbers = [int(x) for x in re.findall(r"\d+", token)]
    if token[0] == "Δ":
        return numbers[-1] - numbers[0] + 1
    if put_in := re.search(r"ins([ACGT]+)$", token):
        return len(put_in[1])
    return numbers[-1] if "ins" in token else 1


def _all_at_one_end(c: Copy, at: list[int]) -> dict | None:
    """The changes stand side by side at one end: a gene that ends, or starts, in other sequence."""
    size = len(c.protein)
    at_end = at[-1] >= size - 1 and at[0] > size - 15
    if not (at_end or at[0] <= 3 and at[-1] < 15) or len(at) < 0.7 * (at[-1] - at[0] + 1):
        return None
    read = c.read()
    lo, hi = (at[0] - 1, size) if at_end else (0, at[-1])
    got = read.rstrip("*")
    shift = size - len(got)
    here = got[max(0, lo - shift):hi - shift]
    if at_end and "*" not in read:                # the frame may go on past the part's own end
        start = c.end + (c.n if c.end < c.start else 0) if c.forward else (c.start - 301) % c.n
        behind = str(as_read((c.rec.seq * 3)[start:start + 300], c.f.location.strand))
        more = _translate(c.rec, behind).partition("*")[0]
        here += more if len(more) <= 30 else ", and the frame goes on"
    return c.told(f"{c.name} {'ends' if at_end else 'starts'} in another way",
                  f"Its {'last' if at_end else 'first'} residues read {here}, where the catalog's part has {c.protein[lo:hi]}. The rest is the same.")


def _elements_hit(c: Copy) -> list[str]:
    """The sub-features the changes fall in. One may have changes in its own name (the operators of PA1lacO-1):
    that is the part as it is."""
    inside = [g for g in c.rec.features if c.label in map(str, g.qualifiers.get("parent", [])) and not slug_of(g)]
    spots = [g for g in inside if str(g.qualifiers["label"][0]) in c.changes]
    hit = []
    for child in inside:
        if not spots or any(_overlap(child, g) for g in spots):
            base, dna, residues = change_tokens(str(child.qualifiers["label"][0]))
            if (dna or residues) and base and base not in hit:
                hit.append(base)
    return hit


def _last_residues(c: Copy) -> str:
    """Other residues at the very end belong to what follows, but the protein's own are gone."""
    want = c.protein
    if not c.coding or not want or c.size - 3 * len(want) not in (0, 3) or re.search("Δ|ins", c.label):
        return ""
    read = c.read()[:len(want)]
    j = next((x for x in range(min(6, len(want))) if read[-1 - x] == want[-1 - x]), min(6, len(want)))
    if 2 <= j < 6 and not any(x > len(want) - j for x in c.places()):
        return f" Its last {j} residues, {want[-j:]} in the catalog's part, are {read[-j:]} here."
    return f" {_foreign(c)}" if c.foreign_ends else ""


def _end_of_a_longer_promoter(c: Copy) -> bool:
    """A longer promoter that holds it is here too: the changes are told of that one."""
    def is_promoter(f) -> bool:
        return c.cards.get(slug_of(f), {}).get("genbank_type") == "promoter"
    return not c.coding and is_promoter(c.f) and any(
        g is not c.f and is_promoter(g) and g.location.strand == c.f.location.strand
        and _size(g) > 2 * c.size and _overlap(c.f, g) >= 0.6 * c.size for g in top_parts(c.rec))


def _part_of_a_whole(c: Copy) -> bool:
    """A component's changes are those of the whole it belongs to, which is told on its own."""
    return any(g is not c.f and slug_of(g) and c.cards.get(slug_of(g), {}).get("coding") and not is_piece_of_part(g, c.cards)
               and _size(g) > 1.1 * c.size and _overlap(c.f, g) >= 0.95 * c.size for g in top_parts(c.rec))


def _at_an_end_cloning_changes(c: Copy) -> bool:
    """The residue behind the start codon is changed by many cloning sites and Kozak sequences,
    the very last one by what a gene was joined to."""
    if not c.residues or c.bases:
        return False
    behind_the_start = all(re.fullmatch(r"[A-Z][23][A-Z]", t) for t in c.residues)
    the_last = len(c.residues) == 1 and re.fullmatch(rf"[A-Z]{len(c.protein)}[A-Z]", c.residues[0]) is not None
    return behind_the_start or the_last


def _shifted_end(rec, f, prot: str) -> int:
    """The residue from which a protein is read in another frame up to its end, or 0: changes that
    all stand at its end are one lost base rather than substitutions."""
    prot, n = prot.rstrip("*"), len(rec.seq)
    if len(prot) < 60 or f.location.strand not in (1, -1):
        return 0
    strand, (s, e) = f.location.strand, bounds(f, n)
    lo, hi = n + s - 1, n + e + (n if e < s else 0)
    text = str(as_read((rec.seq * 3)[lo:hi + 30] if strand == 1 else (rec.seq * 3)[lo - 30:hi], strand))
    mine = _translate(rec, text)
    off = [i for i, (x, y) in enumerate(zip(prot, mine), 1) if x != y and i > 1]
    if len(off) < 4 or len(off) > 0.25 * len(prot) or len(off) < 0.6 * (len(prot) - off[0] + 1):
        return 0
    tail = prot[max(off[0], len(prot) - 8):]
    return off[0] if len(tail) >= 5 and any(tail in _translate(rec, text[k:]) for k in (1, 2)) else 0
