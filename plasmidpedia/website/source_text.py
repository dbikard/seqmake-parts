"""Read a part's ``sequence_source`` into what its page shows first.

The field is written for checking: accessions, spans, strands, differences. The
part page opens with one plain sentence (the record the sequence comes from) and a
table of the other records the text names, and keeps the text itself under
"Details". Both are read from the text, so there is nothing else to fill in or to
keep in step. AUTHORING.md ("Write the source so the page can read it") gives the
shape.

Nothing is guessed. A clause is used only when all of it is understood, and a
record is called the same only when the length of its span agrees with the length
of the part. Whatever is not used is still in the text under "Details".

Usage::

    plasmidpedia source-text                 # counts, and the texts with no short sentence
    plasmidpedia source-text --slug ColE1    # what the page of one part shows
"""
from __future__ import annotations

import argparse
import re
from dataclasses import dataclass

from plasmidpedia.check.descriptions import sentences
from plasmidpedia.model.part_format import is_protein
from plasmidpedia.parts import read_parts
from plasmidpedia.sources.records import IGEM, NUC, PROT, UNIPARC, UNIPROT, stated_strand

_DB = re.compile(r"(?:GenBank|NCBI(?: RefSeq)?(?: protein)?|UniProt(?:KB)?|UniParc|Addgene(?: plasmid)?|"
                 r"iGEM Registry(?: of Standard Biological Parts)?|protein)(?:[ :]|, )#?")
_FPBASE = re.compile(r"FPbase '(?P<name>[^']+)'")
_SPAN = re.compile(r",? ?(?:(?:bases|positions?|residues|nt|CDS) )?(?P<p>\()?(?P<c>complement\(|reverse complement of )?"
                   r"(?P<a>\d+)(?:\.\.|-|–)(?P<b>\d+)(?(p)\))(?!\.?\d)")
_REVERSE = re.compile(r",? (?:\((?:reverse|complement|minus) strand\)|(?:on the )?(?:reverse|complement|minus) strand)"
                      r"(?: \(reverse complement\))?")
_WHOLE = re.compile(r",? the whole (?:(?P<n>\d+) aa(?: sequence)?|record)\b")
_CODES = re.compile(r",? protein (?P<p>" + PROT.pattern + r")")
_MATCH = re.compile(r"(?:identical|100%(?: identical)?) over (?:all |the )?(?P<n>\d+) (?:bp|aa|nt|bases|residues)\b")
# Words that may announce a difference. If the first clause holds one that the short
# sentence would leave out, there is no short sentence.
_A_DIFFERENCE = re.compile(r"\b(?:with|without|except|but|apart|once|differs?|lacks?|instead|minus|changed)\b", re.I)
_BUT = re.compile(r",? (?:with|without|except|but|apart|once|after|save)\b")

# A clause that says other records hold the same sequence: one of these before the
# records, or one of those after them, and nothing else.
_SAME = r"(?:the )?(?:same|identical) (?:\d+ )?(?:bases|bp|aa|protein|residues|sequence)"
_SAME_BEFORE = re.compile(
    rf"(?:also(?: identical)?|identical(?:ly)?|encoded identically|{_SAME}(?: (?:is|are))?(?: also)?)(?: (?:carried|encoded|coded))?"
    r"(?: (?:in|by|to))?(?: the (?:[a-z-]+ ){0,3}(?:vectors?|plasmids?|deposits?))? ", re.I)
_SAME_AFTER = re.compile(
    rf" (?:(?:both )?(?:also )?(?:carry|carries|encodes?|has|have|hold|holds|is|are|reads?) (?:{_SAME}|this sequence|it identically)"
    r"|(?:is|are) identical)$")
_AND_OTHERS = re.compile(r",? and (?:the )?other [\w -]+$")
_DIFFERS = re.compile(r" ((?:differs? (?:at|by|in|from)|(?:has|have|reads?|lacks?) (?!the same|the identical|it\b|this\b))\b.*)$", re.S)
_NAME = re.compile(r"(?:the )?(?P<name>[^,;()]*[^,;() ]) (?P<b>\()?(?=(?:GenBank |NCBI |UniProt )?[A-Z]{1,4}_?\d{5}|Addgene )", re.I)
_NOT_A_NAME = re.compile(r"\b(?:as|in|is|are|and|such|their|that|which|occur|lie|twice|protein|entry|vectors|plasmids|records|clones|copies)\b", re.I)
_SEPARATOR = re.compile(r"(?:, and |, | and )(?:also )?(?:in )?(?:the (?:[a-z-]+ ){0,3}(?:vectors?|plasmids?) )?")

# Parts of a record's description that date or grade the deposit rather than say what it is.
_ABOUT_THE_DEPOSIT = re.compile(
    r"deposit|submitted|\b(?:oldest|earliest)\b|^complete |^partial |^(?:19|20)\d\d$|^[\d.]+ (?:aa|bp)$|reviewed|Swiss-Prot|"
    r"sequence version|determined by|^fpbase\.org/|^created|^annotated|authors'|\.\.|\bUPI|\bPMID|\bdoi|\bresidues \d|\bcds$|^parts\.igem\.org", re.I)
_CITATION = re.compile(r"^[A-Z][\w'’. -]+(?: et al\.| & [A-Z][\w'’-]+)? (?:19|20)\d\d[a-z]?$")


@dataclass
class Record:
    db: str                    # GenBank, NCBI, NCBI protein, UniProt, UniParc, Addgene, iGEM, FPbase
    acc: str
    about: str = ""            # what the record is, in the text's own words
    start: int | None = None
    end: int | None = None
    reverse: bool = False
    whole: bool = False
    codes: str = ""            # the protein record a nucleotide record encodes
    differs: str = ""          # how it differs, in the text's own words; empty = the same

    @property
    def nucleotide(self) -> bool:
        return self.db in ("GenBank", "NCBI", "Addgene", "iGEM")

    @property
    def span(self) -> int | None:
        return None if self.start is None or self.end is None else abs(self.end - self.start) + 1

    def fits(self, length: int, protein: bool) -> bool:
        """Whether the span, if one is given, is as long as the part."""
        if self.span is None:
            return True
        if protein and self.nucleotide:
            return self.span in (3 * length, 3 * length + 3)
        return self.span == length


@dataclass
class Source:
    main: Record
    all_match: bool            # the text says every base or residue is identical
    others: list[Record]
    complete: bool             # nothing in the text is left unsaid


def _closing(text: str, i: int) -> int:
    """The index just past the bracket that closes the one at ``i``, or -1."""
    depth = 0
    for j in range(i, len(text)):
        depth += (text[j] == "(") - (text[j] == ")")
        if depth == 0:
            return j + 1
    return -1


def _split(text: str, seps: str) -> list[str]:
    """``text`` cut at any of ``seps`` followed by a space, outside brackets."""
    out, depth, start = [], 0, 0
    for i, c in enumerate(text):
        depth += (c == "(") - (c == ")")
        if depth == 0 and c in seps and text[i + 1:i + 2] == " ":
            out.append(text[start:i])
            start = i + 2
    return out + [text[start:]]


def _sentences(text: str) -> list[str]:
    """The sentences of ``text``. A full stop inside brackets or after "et al" ends nothing;
    one after a base does ("one extra C. No paper ...")."""
    out: list[str] = []
    for s in (x for y in sentences(text) for x in re.split(r"(?<= [ACGT]\.) (?=[A-Z][a-z]+ )", y)):
        if out and (out[-1].count("(") > out[-1].count(")") or re.search(r"\b(?:et al|Figs?)\.$", out[-1])):
            out[-1] += " " + s
        else:
            out.append(s)
    return out


def _clauses(text: str) -> list[str]:
    return [c.strip().rstrip(".") for s in _sentences(text) for c in _split(s, ";")]


def lead(text: str) -> str:
    """The first sentence of a long text as written, or all of a short one."""
    return text if len(text) <= 200 else _sentences(text)[0]


def _about(inside: str) -> tuple[str, bool]:
    """(what the record is, whether that is all the brackets say)."""
    pieces = [p.strip() for chunk in _split(inside, ";") for p in _split(chunk, ",")]
    drop = [bool(_ABOUT_THE_DEPOSIT.search(p) or NUC.search(p) or PROT.search(p)) for p in pieces]
    first = drop.index(False) if False in drop else len(pieces)
    stop = drop.index(True, first) if True in drop[first:] else len(pieces)
    kept = pieces[first:stop] + [p for p, d in zip(pieces[stop:], drop[stop:]) if not d and _CITATION.match(p)]
    while len(kept) > 1 and len(", ".join(kept)) > 120:
        kept.pop(-2 if _CITATION.match(kept[-1]) else -1)
    return ", ".join(kept), kept == pieces


def _accession(text: str, i: int, addgene: bool = False) -> tuple[str, str, int] | None:
    """(database, accession, end) of the accession at ``i``. FPbase has no accessions: the name of the protein stands for it."""
    if m := _FPBASE.match(text, i):
        return "FPbase", m["name"], m.end()
    m = _DB.match(text, i)
    named = m[0].strip(" :#,") if m else ""
    j = m.end() if m else i
    if named.startswith("Addgene") or (addgene and not named):
        n = re.compile(r"\d{4,6}\b(?!\.\.)").match(text, j)
        if n:
            return "Addgene", n[0], n.end()
    if named.startswith("UniProt"):
        u = UNIPROT.match(text, j)
        return ("UniProt", u[1], u.end()) if u else None
    for db, rx in (("UniParc", UNIPARC), ("iGEM", IGEM), ("NCBI protein", PROT), ("NCBI", NUC)):
        if n := rx.match(text, j):
            return ("GenBank" if db == "NCBI" and "_" not in n[0] else db), n[0], n.end()
    return None


def _where(text: str, i: int, r: Record, length: int = 0) -> int:
    """Read the span, strand and encoded protein at ``i`` into ``r``."""
    if (m := _WHOLE.match(text, i)) and m["n"] in (None, str(length)):
        r.whole, i = True, m.end()
    elif m := _SPAN.match(text, i):
        r.start, r.end = int(m["a"]), int(m["b"])
        r.reverse, i = bool(m["c"]), m.end() + (m["c"] == "complement(")
        if s := _REVERSE.match(text, i):
            r.reverse, i = True, s.end()
    if m := _CODES.match(text, i):
        r.codes, i = m["p"], m.end()
    return i


def _record(text: str, i: int, addgene: bool = False, length: int = 0) -> tuple[Record, int, bool] | None:
    """(record, end, whether all of it is kept) for ``ACC (what it is) span``."""
    a = _accession(text, i, addgene)
    if not a:
        return None
    r, i, full = Record(a[0], a[1]), a[2], True
    if r.db == "iGEM" and (m := re.compile(r" '([^']+)'").match(text, i)):
        r.about, i = m[1], m.end()
    if text[i:i + 2] == " (" and not _REVERSE.match(text, i) and not _SPAN.match(text, i):
        end = _closing(text, i + 1)
        if end < 0:
            return None
        about, full = _about(text[i + 2:end - 1])
        r.about = ", ".join(x for x in (r.about, about) if x)
        i = end
    return r, _where(text, i, r, length), full


def _named_record(text: str, i: int, addgene: bool = False) -> tuple[Record, int, bool] | None:
    """A record in a list: as above, or after its name: ``pUG6 ACC span``, ``pUG6 (ACC) span``."""
    if got := _record(text, i, addgene):
        return got
    m = _NAME.match(text, i)
    if not m:
        return None
    if _NOT_A_NAME.search(m["name"]) or NUC.search(m["name"]) or PROT.search(m["name"]):
        return None
    if not m["b"]:                                 # a bare name must look like a plasmid's: pUG6
        if " " in m["name"] or not re.search(r"\d|[a-z][A-Z]", m["name"]):
            return None
        got = _record(text, m.end())
        if got and not got[0].about:
            got[0].about = m["name"]
            return got
        return None
    end = _closing(text, m.end() - 1)
    a = _accession(text, m.end())
    if end < 0 or not a:
        return None
    r = Record(a[0], a[1], about=m["name"])
    j = _where(text[:end - 1], a[2], r)
    return r, (end if r.start is not None or r.codes else _where(text, end, r)), j == end - 1


def _list(text: str) -> tuple[list[Record], bool] | None:
    """The records of ``A, B and C``, if the text is that and nothing else."""
    out: list[Record] = []
    i, full = 0, True
    while True:
        got = _named_record(text, i, bool(out) and out[-1].db == "Addgene")
        if not got:
            return None
        out.append(got[0])
        i, full = got[1], full and got[2]
        if i == len(text):
            return out, full
        m = _SEPARATOR.match(text, i)
        if not m:
            return None
        i = m.end()


def _others(clause: str, length: int, protein: bool) -> tuple[list[Record], bool]:
    """(records a clause names, whether that is all it says)."""
    if m := _DIFFERS.search(clause):
        got = _list(clause[:m.start()])
        if got and len(got[0]) == 1:
            got[0][0].differs = m[1]
            return got
        return [], False
    before = _SAME_BEFORE.match(clause)
    after = _SAME_AFTER.search(clause)
    if not before and not after:
        return [], False
    said = (before or after)[0]
    if not protein and "protein" in said or any(int(n) != length for n in re.findall(r"\d+", said)):
        return [], False
    body = clause[before.end() if before else 0:after.start() if after else None]
    named = _AND_OTHERS.sub("", body)
    got = _list(named)
    if not got or not all(r.fits(length, protein) for r in got[0]):
        return [], False
    return got[0], got[1] and named == body


def read(text: str, length: int, protein: bool) -> Source | None:
    """What the page can say of a source text, or None if its first record is not plain."""
    first, *rest = _clauses(text) or [""]
    got = _record(first, 0, length=length)
    if not got:
        return None
    r, i, full = got
    left = first[i:]
    m = _MATCH.search(left)
    identical = bool(m and int(m["n"]) == length and not _BUT.match(left, m.end()))
    unread = left[:m.start()] if identical else left
    if _A_DIFFERENCE.search(unread) or not r.fits(length, protein) or r.span is None and _SPAN.search(unread):
        return None
    all_match = identical and not left.startswith(" to ", m.end())     # identical to another record
    if not (r.about or r.start is not None or r.whole or r.codes or all_match):
        return None
    r.reverse = r.reverse or r.start is not None and r.nucleotide and stated_strand(first, r.acc) == "reverse"
    complete = full and re.sub(r"[\s,]|whose translation is", "", left.replace(m[0], "") if all_match else left) == ""
    others: list[Record] = []
    for c in rest:
        found, said = _others(c, length, protein)
        others += [o for o in found if o.acc not in {x.acc for x in (r, *others)}]
        complete = complete and said
    return Source(r, all_match, others, complete)


def where(r: Record, length: int, protein: bool) -> str:
    """Where in the record the sequence is: "bases 5 to 90, reverse strand, protein AAA1"."""
    out = []
    if r.whole:
        out.append(f"the whole {length}-{'residue' if protein else 'base'} sequence")
    elif r.start is not None:
        out.append(f"{'bases' if r.nucleotide else 'residues'} {r.start} to {r.end}" + (", reverse strand" if r.reverse else ""))
    if r.codes:
        out.append(f"protein {r.codes}")
    return ", ".join(out)


def name(r: Record) -> str:
    return f"{r.db} {r.acc}"


def sentence(s: Source, length: int, protein: bool) -> str:
    """The short sentence a part page opens with."""
    r = s.main
    out = ("Translated from " if protein and r.nucleotide else "From ") + name(r)
    out += f" ({r.about})" if r.about else ""
    at = where(r, length, protein)
    out += f", {at}" if at else ""
    out += "."
    if s.all_match:
        out += f" All {length} {'residues' if protein else 'bases'} match."
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slug", action="append", default=[])
    a = ap.parse_args()
    n = short = complete = rows = 0
    for d in read_parts():
        text = d.get("sequence_source")
        if not text or (a.slug and d["slug"] not in a.slug):
            continue
        protein, length = is_protein(d), len(d["sequence"])
        s = read(text, length, protein)
        n, short = n + 1, short + bool(s)
        if s:
            complete, rows = complete + s.complete, rows + bool(s.others)
        if a.slug and s:
            print(f"{d['slug']}: {sentence(s, length, protein)}")
            for r in s.others:
                print(f"    {name(r)} | {r.about} | {where(r, length, protein)} | {r.differs or 'the same'}")
        elif not s:
            print(f"{d['slug']}: shown as written: {text[:140]}" + ("\n    That is fine for a short text. AUTHORING.md, section 2, has the form that "
                  "the page can read and shorten." if a.slug else ""))
    if a.slug:
        return 0
    print(f"\n{n} source text(s): {short} with a short sentence ({complete} of them say all the text says, "
          f"{rows} list other records), {n - short} shown as written")
    return 0
