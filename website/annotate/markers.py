"""Resistance genes and named variants that are not what one would expect: cut short, unread, or the normal form."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import piece_range

from design import is_read
from pieces import _moved_end
from record import (
    _covered, _names, _overlap, _pct, _size, _translate, bounds, coverage_mask, is_piece_of_part, own_label, slug_of, top_parts)


def another_code(rec, f) -> bool:
    """A gene of the file that is open only when TGA is read as a residue, as Mycoplasma does."""
    if f.type != "CDS" or f.location is None or _size(f) < 300 or _size(f) % 3:
        return False
    dna = str(f.extract(rec.seq)).upper()
    inside = [dna[i:i + 3] for i in range(0, len(dna) - 3, 3)]
    return inside.count("TGA") >= 2 and not {"TAA", "TAG"} & set(inside)


# what a file's name promises of a gene, and the residues that make it so
_PROMISED = ((r"\bcI ?857\b", r"cI$|cI_ind1$", "The changed residue that makes the repressor sensitive to heat (A67T) is not in this copy."),
             (r"nickase|\bnCas9|\bcas9n\b|\bD10A\b|\bH840A\b", r"cas9$", "Both active sites are those of the normal enzyme here (D10 and H840)."),
             (r"\bdCas9|\bdead Cas9", r"cas9$", "Both active sites are those of the normal enzyme here (D10 and H840)."))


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


def unread_markers(rec, cards: dict) -> list[dict]:
    """A resistance gene without a start codon, with a stop codon before it in its frame, is told
    as such. Behind an FRT site that is the design (pcDNA5/FRT)."""
    n, out = len(rec.seq), []
    parts = top_parts(rec)
    # a start codon may stand in an exon further up, unless a site for recombination is right before the gene
    intron = any(cards.get(slug_of(g), {}).get("feature_type") == "intron" for g in parts)
    for f in parts:
        c = cards.get(slug_of(f), {})
        s, e = bounds(f, n)
        if not c.get("marker") or not c.get("coding") or is_piece_of_part(f, cards) or s > e or "[" in str(f.qualifiers["label"][0]) or is_read(f, rec):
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
                            "In its reading frame a stop codon comes before it, with no start codon in between."})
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
                    "text": f"Positions {a:,}–{b:,} of {c['bp']:,} were matched ({_pct(frac)})."})
        if moved := _moved_end(rec, f, a, b, c, (seqs or {}).get(slug_of(f))):
            out[-1] |= {"title": f"The only resistance gene found, {c['marker']}, has {moved[0]}", "text": moved[1]}
    return out
