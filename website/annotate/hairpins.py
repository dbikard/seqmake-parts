"""Hairpins of a known shape, which no single sequence finds: the shRNA in a miR-30a backbone, and the arrays that
the coat protein of a phage binds."""
from __future__ import annotations

import re
from dataclasses import dataclass

from record import bounds, complement, finding, slug_of

# a target between the flanks and the loop of miR-30a, as in the shRNA libraries built on it
_MIR30 = re.compile(r"TGTTGACAGTGAGCG[ACGT]([ACGT]{21})TAGTGAAGCCACAGATGTA([ACGT]{21})[ACGT]TGCC")
_MIR30_BP = 120             # a little more than the whole pattern: how far to read past the origin of a circle

_PAIRS = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


@dataclass(frozen=True)
class CoatSite:
    """The hairpin that a coat protein binds: five pairs, an unpaired A, a few more pairs, and the loop."""
    protein: str            # its parts' names start with it
    upper: int              # pairs above the unpaired A
    loop: str               # the loop, as a pattern
    loop_bp: int
    in_words: str

    @property
    def length(self) -> int:
        return 2 * 5 + 1 + 2 * self.upper + self.loop_bp

    def places(self, strand: str) -> list[int]:
        """Where such a hairpin begins on a strand."""
        shape = rf"(?=[ACGT]{{5}}A[ACGT]{{{self.upper}}}{self.loop}[ACGT]{{{self.upper + 5}}})"
        return [m.start() for m in re.finditer(shape, strand) if self._pairs_at(strand, m.start())]

    def _pairs_at(self, strand: str, at: int) -> bool:
        last = at + self.length - 1
        lower = all((strand[at + i], strand[last - i]) in _PAIRS for i in range(5))
        return lower and all((strand[at + 6 + i], strand[last - 5 - i]) in _PAIRS for i in range(self.upper))


_COAT_SITES = [CoatSite("MS2", 2, "A[ACGT][CT]A", 4, "a loop of four bases, ANYA"),
               CoatSite("PP7", 4, "ATATGG", 6, "the loop ATATGG")]


def silencing_hairpin(rec) -> list[dict]:
    """The short hairpin cloned in a miR-30a backbone, with the sequence it is aimed at."""
    n, plus = len(rec.seq), str(rec.seq).upper()
    circular = rec.annotations.get("topology") == "circular"
    found = {}              # first base (from 0) -> (the first arm, last base)
    for strand, text in ((1, plus), (-1, complement(plus))):
        for m in _MIR30.finditer(text + (text[:_MIR30_BP] if circular else "")):
            a, b = m.start(1), m.end(2)
            paired = sum(x == y for x, y in zip(m[1], complement(m[2])))
            if paired < 17 or a >= n:
                continue
            first, last = (a, b - 1) if strand == 1 else (n - b, n - a - 1)
            found[first % n] = m[1], last % n + 1
    return [finding("design", "", first + 1, last, "A hairpin in the backbone of miR-30a",
                    "Between the flanks of the microRNA miR-30a stand two arms of 21 bases that pair, with its loop between them. "
                    f"One arm reads {arm}.", 80)
            for first, (arm, last) in sorted(found.items())][:2]


def coat_hairpins(rec) -> list[dict]:
    """Rows of the hairpin that the coat protein of MS2 or PP7 binds. Arrays are often made of copies with other bases
    in the stems, which no single sequence finds."""
    n, out = len(rec.seq), []
    strands = (1, str(rec.seq).upper()), (-1, str(rec.seq.reverse_complement()).upper())
    for site in _COAT_SITES:
        known = [bounds(f, n) for f in rec.features if slug_of(f).startswith(site.protein) and "coat" not in slug_of(f)]
        for strand, text in strands:
            for row in _rows(site.places(text), site.length):
                start, end = row[0], row[-1] + site.length
                if strand == -1:
                    start, end = n - end, n - start
                if sum(start < e and s <= end for s, e in known) < 0.5 * len(row):       # else the map shows them already
                    out.append(finding(
                        "repeat", f"{site.protein}_stem_loop", start + 1, end,
                        f"A row of {len(row)} hairpins that the {site.protein} coat protein can bind",
                        f"Each has the shape it binds: a stem with an unpaired A, and {site.in_words}. The other bases of the stems "
                        "vary from copy to copy. In an RNA, such a row lets you follow or capture it with a fusion of the coat protein.", 72))
    return out


def _rows(places: list[int], length: int) -> list[list[int]]:
    """The places in rows of four or more, each at most 120 bases behind the one before."""
    rows: list[list[int]] = [[]]
    for at in places:
        row = rows[-1]
        if row and at - row[-1] < length:           # it overlaps the one before
            continue
        if row and at - row[-1] > 120:
            rows.append([at])
        else:
            row.append(at)
    return [row for row in rows if len(row) >= 4]
