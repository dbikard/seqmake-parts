#!/usr/bin/env python3
"""Library quality gate: what makes a part safe to annotate a plasmid with.

The catalog is a *matching library*: a tool that annotates plasmids names every
span that matches a part. A defect in the library therefore becomes a wrong
name on many plasmids. This gate checks, over the canonical ``parts/*/*.json``:

  names       every name and synonym belongs to one part (case-insensitive);
  duplicate   no two parts are identical or >= 98% identical over the shorter
              one, unless one names the other in a link qualifier on its main
              feature (``variant_of``, ``component``, ``sub_region_of``, or
              ``cognate`` for a pair of recombination sites);
  contains    a part holding another part's whole sequence declares it: a
              link as above, or a sub-feature labelled with that part's name
              or synonym over at least 80% of the contained copy;
  near        a part that is *almost* inside a longer one -- at least 90% of
              its bases aligned at >= 95% identity, the longer part keeping
              bases of its own -- declares it the same way. This is the
              ``ts ori101`` shape: the 223 bp origin sat inside it at 97.8%
              identity, under the duplicate threshold and not an exact
              containment, and it outranked the origin on 224 plasmids;
  orf         a non-coding DNA part is not mostly one gene: no ATG open reading
              frame of >= 300 bp covers 80% of it;
  short       a DNA part is at least 20 bp;
  subfeature  every sub-feature names an existing parent and lies inside it
              (that every feature lies inside the part's own sequence is checked
              by ``validate_parts.py``, which CI runs just before this);
  manifest    ``catalog.json`` and ``index.json`` list exactly the part files,
              with the same name, synonyms, status and ``sourced`` flag;
  evidence    a sub-feature's ``evidence`` is ``experimental`` (and cites a
              source) or ``predicted``; a predicted -35/-10 pair is exactly the
              one ``promoter_boxes.py`` derives from the part's sequence, and
              its labels end in ``(predicted)``;
  variant     a part that is a variant of another annotates every change, and
              undoing the annotated changes gives the original back;
  status      a validated part is sourced: its record names the deposit the
              sequence came from (``provenance.sequence_source``). Whether that
              deposit really contains the sequence is checked by
              ``tools/verify_sources.py``, which re-fetches it (network, so not
              part of this gate).

A part deliberately kept despite a finding goes in an allow-list below, with
the reason. Never lower a threshold to make a finding go away.

Run::

    python tools/check_library.py      # exit 1 on any finding
"""
from __future__ import annotations

import json
import re
import sys
from itertools import combinations
from pathlib import Path

from Bio.Seq import Seq
from Bio.Align import PairwiseAligner, substitution_matrices

sys.path.insert(0, str(Path(__file__).resolve().parent))
from catalog_overlap import _rc  # noqa: E402
from part_json import is_sourced  # noqa: E402
from promoter_boxes import predict  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LINK_KEYS = ("variant_of", "component", "sub_region_of", "cognate", "related")
CODING = {"CDS", "gene", "protein_domain", "sig_peptide", "mat_peptide"}
NEAR_IDENTITY = 0.98
NEAR_IN_IDENTITY = 0.95   # a shorter part essentially inside a longer one
NEAR_IN_COVERAGE = 0.90
NEAR_IN_HOST_MAX = 0.90   # ... with bases of its own outside the alignment
ORF_FRACTION = 0.80
MIN_ORF_BP = 300  # a shorter ORF occurs by chance in non-coding DNA
MIN_DNA_BP = 20

# Real elements shorter than MIN_DNA_BP: an operator or an RBS is this short.
ALLOW_SHORT = {
    "AsCas12a direct repeat": "19 nt Cas12a repeat as it stays in the processed guide RNA",
    "FnCas12a direct repeat": "19 nt Cas12a repeat as it stays in the processed guide RNA",
    "B0034 RBS": "12 bp iGEM RBS (BBa_B0034); an RBS is this short",
    "B0030 RBS": "15 bp iGEM RBS (BBa_B0030); an RBS is this short",
    "I-SceI site": "18 bp homing-endonuclease recognition site",
    "Tn5 outside end": "19 bp Tn5/IS50 outside end (U15573 1-19); a transposase end is this short",
    "Tn5 inside end": "19 bp Tn5/IS50 inside end (U15573 1516-1534); a transposase end is this short",
    "Tn5 mosaic end": "19 bp Tn5 mosaic end (Zhou et al. 1998); a transposase end is this short",
    "tetO (pRAB)": "19 bp tet operator of the pRAB vectors (JN635500); an operator is this short",
    "tetO1": "19 bp Tn10 tet operator O1 (J01830 1551-1569); an operator is this short",
    "tetO1(C)": "19 bp tet operator O1 of pSC101/pBR322 (J01749 15-33); an operator is this short",
    "tetO2": "19 bp Tn10 tet operator O2 (J01830 1581-1599); an operator is this short",
    "XylS distal site": "15 bp XylS binding site (TGCA-N6-GGNTA, Pm -70/-56); a regulator site is this short",
    "XylS proximal site": "15 bp XylS binding site (TGCA-N6-GGNTA, Pm -49/-35); a regulator site is this short",
    "araI1": "17 bp AraC half-site I1 (Niland et al. 1996); a half-site is this short",
    "araI2": "17 bp AraC half-site I2 (Dhiman & Schleif 2000); a half-site is this short",
    "araO2": "17 bp AraC operator O2, a single half-site (Schleif 2010); a half-site is this short",
    "lambda OL1": "17 bp lambda repressor operator (J02459 35591-35607, as annotated); an operator is this short",
    "lambda OL2": "17 bp lambda repressor operator (J02459 35615-35631, as annotated); an operator is this short",
    "lambda OL3": "17 bp lambda repressor operator (J02459 35635-35651, as annotated); an operator is this short",
    "lambda OR1": "17 bp lambda repressor operator (J02459 37998-38014, as annotated); an operator is this short",
    "lambda OR2": "17 bp lambda repressor operator (J02459 37974-37990, as annotated); an operator is this short",
    "lambda OR3": "17 bp lambda repressor operator (J02459 37951-37967, as annotated); an operator is this short",
    "GAL4 UAS": "17 bp GAL4 binding site (CGG-N11-CCG; Giniger et al. 1985); a regulator site is this short",
    "SP6 promoter": "19 bp SP6 RNA polymerase promoter (Brown et al. 1986); a phage promoter is this short",
    "Kozak sequence": "10 bp Kozak context, -6 to +4 around the start codon (Kozak 1987); anchored to a start codon",
    "Kozak sequence (GCCGCC)": "10 bp Kozak context, -6 to +4 around the start codon (Kozak 1987); anchored to a start codon",
    "Shine-Dalgarno sequence": "9 bp Shine-Dalgarno consensus (Chen et al. 1994); anchored to a start codon",
    "miR-30a loop": "15 nt terminal loop of pre-miR-30a (AL035467); a hairpin loop is this short",
    "boxB (phage lambda)": "19 nt boxB hairpin bound by the lambda N peptide (Baron-Benhamou et al. 2004); an RNA operator is this short",
    "MS2 stem loop": "19 nt MS2 coat-protein binding hairpin (Lowary & Uhlenbeck 1987); an RNA operator is this short",
}
# Non-coding parts that overlap a coding sequence by nature.
ALLOW_ORF = {
    "p10 3' UTR (AcMNPV)": "the baculovirus genes p10 and p74 end tail to tail; the frame is the end of p74 (UniProt P15963), on the other strand",
    "ie1 promoter (AcMNPV)": "its other strand holds most of the neighbouring viral gene Ac146",
    "ie1 promoter (AcMNPV, vector form)": "its other strand holds most of the neighbouring viral gene Ac146",
    "NS2 right homology arm (S. elongatus)": "homology arm: a piece of the genome it recombines with, not expressed",
    "slr0168 right homology arm (Synechocystis)": "homology arm: the end of the slr0168 gene it recombines with, not expressed",
    "amyE front homology arm (Bacillus subtilis)": "homology arm: the start of the amyE gene it recombines with, not expressed",
    "pNG2 ori (Corynebacterium)": "replicon: the origin with the gene of the Rep protein it needs, which fills most of it",
    "pBL1 ori (Corynebacterium)": "replicon: the origin with the gene of the Rep protein it needs, which fills most of it",
    "pCG1 ori (Corynebacterium)": "replicon: the origin with the gene of the Rep protein it needs, which fills most of it",
    "pANS ori (Synechococcus)": "replicon: the origin with the gene of the Rep protein it needs, which fills most of it",
    "CaMV 35S promoter (0.8 kb)": "long 35S promoter of pBI121; its first 734 bases are the 3' end of the cauliflower "
                                  "mosaic virus gene VI reading frame (V00141 5776..7338), which the vectors do not express",
    "IS5": "insertion sequence: its transposase gene fills most of the element, and the part is the whole "
           "mobile element, not the gene",
    "IS10L": "insertion sequence, as IS10R",
    "IS10R": "insertion sequence: its transposase gene fills most of the element, and the part is the whole "
             "mobile element, not the gene",
    "hSyn promoter": "G+C-rich human synapsin I promoter fragment (M55301); its long ORF is chance, it is not a gene",
    "WPRE": "post-transcriptional RNA element whose sequence spans part of the "
            "woodchuck hepatitis virus X gene; used and typed as an RNA element",
    "secY antisense (S. aureus)": "antisense RNA to secY: its other strand is the secY reading frame",
    "HIV-1 RRE env fragment": "piece of the HIV-1 env reading frame that holds the RRE; used as an RNA export "
                              "element, no protein is expressed from it",
    "WPRE (WHV8)": "post-transcriptional RNA element whose sequence spans part of the woodchuck hepatitis "
                   "virus X gene; used and typed as an RNA element",
    "MoMLV gag 5' region": "5' end of the MoMLV gag reading frame kept as part of the extended packaging "
                           "signal; vectors remove or mutate the start codon and do not express it",
    "MoMLV env splice acceptor region": "3' end of the MoMLV pol reading frame carrying the env splice "
                                        "acceptor; used as a splice acceptor, pol is not expressed from it",
    "MtnA promoter": "Drosophila MtnA upstream region (AC008316); the stop-free frame on its "
                     "minus strand is chance, not a coding sequence",
    "gypsy insulator": "Su(Hw) binding region of the gypsy 5' untranslated region (M12927); the "
                       "stop-free frame on its minus strand runs through the TGCATA repeats, not a gene",
    "MET17 promoter": "yeast MET17 upstream region; on its minus strand lies YLR302C, an uncharacterised "
                      "reading frame that yeast annotation places over the promoter",
    "OsU3 promoter": "rice U3 snRNA gene promoter; the stop-free frame on its minus strand is chance, not a gene",
    "AOX1 3' fragment": "homology downstream of AOX1 that targets the cassette; its minus strand holds the end "
                       "of the neighbouring gene, which the vector does not express",
}
# Validated parts awaiting a deposit. Each was validated before a sourced record
# was required: it cites the literature for its element but names no deposit that
# contains its bases. Each entry says what it needs; source it and delete the line.
GRANDFATHERED_UNSOURCED = {
    "PLtetO-1": "a deposit containing its 74 bp (a pZ vector record from Lutz & Bujard 1997)",
    "PT5/lacO": "a deposit containing its 81 bp (a pQE / T5 promoter vector record)",
    "PchnB": "a deposit containing its 396 bp (the Acinetobacter chn cluster record of Iwaki et al.)",
    "PlacUV5": "a deposit containing its 30 bp lacUV5 core (a lacUV5 vector or strain record)",
    "Ptrc": "a deposit containing its 30 bp (a pTrc99A vector record)",
    "SNAP tag": "a record of the M-start 179 aa form: UniProt E5BBQ0 / PDB 3KZY hold residues 2-179 only",
}
# Pairs found by `duplicate`/`contains` that are deliberately left undeclared,
# each until the question in its reason is settled from the literature.
ALLOW_PAIRS: dict[frozenset, str] = {
    frozenset(("mCardinal", "mNeptune2.5")):
        "two far-red proteins made in parallel from mNeptune2; neither is made from the other",
    frozenset(("CMV/human beta-globin chimeric intron", "beta-globin intron (human)")):
        "a chimera: its last 347 bp are the end of the human intron, its splice donor is CMV "
        "intron A's, so it is not a variant of the human intron",
    frozenset(("MeCP2 repression domain", "6xHis")):
        "seven histidines in a row are part of natural MeCP2 (UniProt Q00566), not a tag",
    frozenset(("Pxyl/tet", "PtetA")):
        "the 58 bp synthetic pRAB promoter (Helle et al. 2011) carries a one-base variant of "
        "the 29 bp PtetA at its 5' end; both are attested promoters and neither is composed "
        "of the other, so there is no true component/variant link to declare",
    frozenset(("PtetR (pIMAY)", "PtetA")):
        "divergent promoters on the two strands of the Tn10 control region: PtetR (pIMAY) "
        "reads the tetR strand, where the other strand carries a one-base variant of PtetA; "
        "neither is composed of the other (as for Pxyl/tet and PtetA)",
    frozenset(("tetR/tetA promoters", "tetO (pRAB)")):
        "two operator forms, neither composed of the other: tetO is the pRAB vectors' "
        "operator (JN635500 4135-4153); base for base it differs from J01830 1551-1569 "
        "(around Tn10 tetO1) at one position and from 1581-1599 (tetO2) at three",
    frozenset(("GFP", "YFP")):
        "two distinct published Aequorea GFP variants (GFP here is gfpmut2; YFP is "
        "EYFP, a variant_of EGFP): 98.3% identical, neither derived from the other",
    frozenset(("GFP", "GFPmut3")):
        "two mutants from the same screen of wild-type Aequorea GFP (GFP here is gfpmut2; Cormack et al. "
        "1996): 99.2% identical, neither derived from the other",
    frozenset(("GFPmut3", "YFP")):
        "two published variants of Aequorea GFP (YFP is EYFP, a variant_of EGFP): 98.3% identical, "
        "neither derived from the other",
}

ALLOW_PAIRS[frozenset(("SOX2 (human)", "Sox2 (mouse)"))] = (
    "the same protein of two species, 98% identical; neither is made from the other")
ALLOW_PAIRS[frozenset(("VEEV nsP1-4", "Shine-Dalgarno sequence"))] = (
    "nine bases inside a viral gene of 7,482 match by chance; the virus has no Shine-Dalgarno site")
ALLOW_PAIRS[frozenset(("neurod1 promoter (zebrafish)", "Shine-Dalgarno sequence"))] = (
    "nine bases inside 5 kb of zebrafish genome match by chance")
ALLOW_PAIRS[frozenset(("mCerulean", "mTurquoise2"))] = (
    "two cyan proteins that descend from ECFP by separate routes; neither is made from the other")
for _other in ("IgG2 heavy constant region (human)", "IgG4 S228P heavy constant region (human)"):
    ALLOW_PAIRS[frozenset(("IgG1 Fc (human)", _other))] = (
        "constant regions of two human IgG subclasses, alike but coded by separate genes")
for _sensor in ("GCaMP6s", "jGCaMP7f"):
    ALLOW_PAIRS[frozenset(("Calmodulin (human)", _sensor))] = (
        "the calcium sensor holds an engineered calmodulin with several changes, not a copy of the natural protein")
ALLOW_PAIRS[frozenset(("MoMSV R-U5", "MSCV 5' LTR"))] = (
    "the same LTR region of two related mouse retroviruses; neither is made from the other")
ALLOW_PAIRS[frozenset(("Gateway attR3", "Gateway attR4"))] = (
    "two Gateway specificities that do not recombine with each other: the few core bases that "
    "differ are what tells them apart, and neither derives from the other")
for _pair in (("Gateway attR3", "Gateway attR5"), ("Gateway attR4", "Gateway attR5")):
    ALLOW_PAIRS[frozenset(_pair)] = ALLOW_PAIRS[frozenset(("Gateway attR3", "Gateway attR4"))]
# Gateway attL and attR sites are the products of BP recombination (attB x attP):
# each keeps one attP arm and the common core, about 90% of its length, and takes
# the rest from attB. That arm is shared by every lambda-derived attP, so an attL
# or attR sits almost inside attP1, attP2 and lambda attP alike. It is neither a
# variant nor a component of them: it recombines with its own partner (attL with
# attR), and its link to that partner is the `cognate` qualifier.
_ATT_PRODUCT = ("a Gateway attL/attR is a BP recombination product (attB x attP): it keeps one "
                "attP arm and the common core and takes the rest from attB, so it lies almost "
                "inside every lambda-derived attP without being a variant or component of one")
ALLOW_PAIRS.update({
    frozenset((site, attp)): _ATT_PRODUCT
    for site in ("Gateway attL1", "Gateway attL1 (ORFeome)", "Gateway attL2", "Gateway attL2 (ORFeome)",
                 "Gateway attL2 (pENTR223)",
                 "Gateway attR1", "Gateway attR2", "Gateway attL3", "Gateway attL4",
                 "Gateway attR3", "Gateway attR4", "Gateway attL5", "Gateway attR5")
    for attp in ("Gateway attP1", "Gateway attP2", "lambda attP")
})


def load_parts(root: Path = ROOT) -> list[dict]:
    """One dict per canonical part file: name, names (lower-cased name and
    synonyms), type, sequence, features, links, status and sourced."""
    out = []
    for status in ("validated", "candidate"):
        for jf in sorted((root / "parts" / status).glob("*.json")):
            d = json.loads(jf.read_text(encoding="utf-8"))
            feats = d["features"]
            main = next(f for f in feats if "parent" not in f["qualifiers"])
            q = main["qualifiers"]
            name = (q.get("label") or [d["slug"]])[0]
            out.append({
                "slug": d["slug"], "name": name, "status": status,
                "variant_of": {x.strip().lower() for x in q.get("variant_of", [])},
                "sub_region_of": {x.strip().lower() for x in q.get("sub_region_of", [])},
                "names": {n.strip().lower() for n in [name, *q.get("synonym", [])]},
                "names_raw": [n.strip() for n in [name, *q.get("synonym", [])]],
                "synonyms": list(q.get("synonym", [])),
                "type": main["type"], "protein": d["molecule_type"] == "protein",
                "seq": d["sequence"].upper(), "main": main, "features": feats,
                "links": {x.strip().lower() for k in LINK_KEYS for x in q.get(k, [])},
                "sourced": is_sourced(d),
                "source": str((d.get("provenance") or {}).get("sequence_source") or ""),
            })
    return out


# ---------------------------------------------------------------- checks
def _name_key(name: str) -> str:
    """A name as a reader would match it: case, spaces and punctuation ignored,
    letters kept (so ``P cat``, ``P-cat`` and ``Pcat`` are one name, while
    ``lacZ`` and ``lacZ-alpha`` stay two)."""
    return "".join(c for c in name.lower() if c.isalnum())


def check_names(parts: list[dict]) -> list[str]:
    owners: dict[str, dict[str, list[str]]] = {}
    for p in parts:
        for n in p["names_raw"]:
            owners.setdefault(_name_key(n), {}).setdefault(p["name"], []).append(n)
    out = []
    for _key, by_part in sorted(owners.items()):
        if len(by_part) < 2:
            continue
        spellings = sorted({n for ns in by_part.values() for n in ns})
        out.append(f"[names] {' / '.join(repr(x) for x in spellings)} is a name or synonym "
                   f"of {len(by_part)} parts: {', '.join(sorted(by_part))}")
    return out


def _declared(a: dict, b: dict) -> bool:
    """Either part's main feature links the other by name, synonym or slug,
    both are declared variants of the same part, or one links the part the
    other is a declared variant of (a promoter declaring tetO1 accounts for
    tetO, a variant of tetO1). Variant links are followed transitively: a
    variant of a variant of X is declared against X."""
    aa, ab = a.get("anc", a["variant_of"]), b.get("anc", b["variant_of"])
    return bool(a["links"] & (b["names"] | {b["slug"].lower()})) \
        or bool(b["links"] & (a["names"] | {a["slug"].lower()})) \
        or bool(aa & ab) or bool(aa & b["names"]) or bool(ab & a["names"]) \
        or bool(a["links"] & ab) or bool(b["links"] & aa)


def _copies(outer: dict, inner: dict) -> list[int]:
    """Start of every copy of ``inner`` in ``outer`` (both strands for DNA)."""
    so, si = outer["seq"], inner["seq"]
    pats = {si} if inner["protein"] else {si, _rc(si)}
    out = set()
    for pat in pats:
        i = so.find(pat)
        while i >= 0:
            out.add(i)
            i = so.find(pat, i + 1)
    return sorted(out)


def _child_declares(outer: dict, inner: dict, at: int) -> bool:
    """``outer`` has a sub-feature labelled with ``inner``'s name or synonym
    (change tokens such as "(t24c)" allowed after it) over at least 80% of the copy of ``inner`` that starts at ``at``."""
    n = len(inner["seq"])
    return any("parent" in f["qualifiers"]
               and _label_names((f["qualifiers"].get("label") or [""])[0]) & inner["names"]
               and min(f["end"], at + n) - max(f["start"], at) >= 0.8 * n
               for f in outer["features"])


def _aligner(protein: bool) -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "local"
    if protein:
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
    else:
        al.match_score, al.mismatch_score = 1, -3
        al.open_gap_score, al.extend_gap_score = -5, -2
    return al


def _kmers(s: str, k: int) -> set[str]:
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def identity_over_shorter(a: str, b: str, protein: bool) -> float:
    """Identities of the best local alignment (both strands for DNA) divided by
    the length of the shorter sequence."""
    short, long_ = sorted((a, b), key=len)
    al = _aligner(protein)
    best = 0
    for s in ([short] if protein else [short, _rc(short)]):
        try:
            aln = al.align(s, long_)[0]
        except (IndexError, OverflowError):
            continue
        best = max(best, aln.counts().identities)
    return best / len(short)


def _best_local(short: str, long_: str, protein: bool) -> tuple[float, float, float]:
    """Best local alignment of ``short`` against ``long_`` (both strands for DNA).

    Returns (fraction of the shorter part aligned, fraction of the longer part
    aligned, identity within the alignment)."""
    al = _aligner(protein)
    best = (0.0, 0.0, 0.0)
    for s in ([short] if protein else [short, _rc(short)]):
        try:
            x = al.align(s, long_)[0]
        except (IndexError, OverflowError):
            continue
        c = x.counts()
        n = c.identities + c.mismatches + c.gaps
        if not n:
            continue
        span_s = int(x.aligned[0][-1][1]) - int(x.aligned[0][0][0])
        span_l = int(x.aligned[1][-1][1]) - int(x.aligned[1][0][0])
        cand = (span_s / len(short), span_l / len(long_), c.identities / n)
        if cand[0] * cand[2] > best[0] * best[2]:
            best = cand
    return best


def variant_ancestry(parts: list[dict]) -> None:
    """Give each part ``anc``: every name reachable through variant_of and
    sub_region_of chains (a sub-region of a variant of X is declared against X)."""
    by_name = {n: p for p in parts for n in p["names"]}
    for p in parts:
        seen, todo = set(), list(p["variant_of"] | p.get("sub_region_of", set()))
        while todo:
            n = todo.pop()
            if n in seen:
                continue
            seen.add(n)
            q = by_name.get(n)
            if q is not None:
                seen |= q["names"]
                todo += [m for m in q["variant_of"] | q.get("sub_region_of", set()) if m not in seen]
        p["anc"] = seen


def check_overlaps(parts: list[dict]) -> list[str]:
    """`duplicate` (identical or >= 98% over the shorter) and `contains`
    (a part's whole sequence inside another) without a declaration."""
    variant_ancestry(parts)
    out = []
    k = {False: 12, True: 5}
    kms = {id(p): _kmers(p["seq"], k[p["protein"]]) | (set() if p["protein"]
           else _kmers(_rc(p["seq"]), 12)) for p in parts}
    own = {id(p): _kmers(p["seq"], k[p["protein"]]) for p in parts}
    for a, b in combinations(parts, 2):
        if a["protein"] != b["protein"]:
            continue
        if frozenset((a["name"], b["name"])) in ALLOW_PAIRS:
            continue
        inner, outer = sorted((a, b), key=lambda p: len(p["seq"]))
        si, so = inner["seq"], outer["seq"]
        copies = _copies(outer, inner)
        inside = bool(copies)
        if inside and len(si) < len(so):
            if not (_declared(a, b) or all(_child_declares(outer, inner, at) for at in copies)):
                out.append(f"[contains] {outer['name']} ({len(so)}) holds the whole of "
                           f"{inner['name']} ({len(si)}) and does not declare it")
            continue
        if inside:
            ident = 1.0
        else:
            ki = own[id(inner)]
            if not ki or len(ki & kms[id(outer)]) < 0.5 * len(ki):
                continue
            ident = identity_over_shorter(si, so, inner["protein"])
            if not _declared(a, b) and len(si) < len(so):
                # ... or nearly inside it: the shorter part aligned over nearly
                # all of itself, the longer one keeping bases of its own.
                cov, host, nid = _best_local(si, so, inner["protein"])
                if (nid >= NEAR_IN_IDENTITY and cov >= NEAR_IN_COVERAGE
                        and host <= NEAR_IN_HOST_MAX):
                    if any(_child_declares(outer, inner, at)
                           for at in range(len(so) - len(si) + 1)):
                        continue        # declared by a sub-feature, as `contains` allows
                    out.append(f"[near] {outer['name']} ({len(so)}) holds {cov:.0%} of "
                               f"{inner['name']} ({len(si)}) at {nid:.1%} identity and does "
                               f"not declare it")
                    continue
        if ident >= NEAR_IDENTITY and not _declared(a, b):
            out.append(f"[duplicate] {a['name']} ({len(a['seq'])}) ~ {b['name']} "
                       f"({len(b['seq'])}): {ident:.1%} identical over the shorter, "
                       f"and neither links the other")
    return out


def longest_orf(seq: str) -> int:
    """Length in bp of the longest ATG-initiated open reading frame on either
    strand, stop codon included (or running off the end of the sequence)."""
    stops = {"TAA", "TAG", "TGA"}
    best = 0
    for s in (seq, _rc(seq)):
        for frame in range(3):
            i = frame
            while i + 3 <= len(s):
                if s[i:i + 3] == "ATG":
                    j = i
                    while j + 3 <= len(s) and s[j:j + 3] not in stops:
                        j += 3
                    best = max(best, min(j + 3, len(s)) - i)
                    i = j
                i += 3
    return best


def check_dna_shape(parts: list[dict]) -> list[str]:
    out = []
    for p in parts:
        if p["protein"]:
            continue
        n = len(p["seq"])
        if n < MIN_DNA_BP and p["name"] not in ALLOW_SHORT:
            out.append(f"[short] {p['name']} [{p['type']}] is {n} bp (< {MIN_DNA_BP})")
        if p["type"] not in CODING and p["name"] not in ALLOW_ORF:
            orf = longest_orf(p["seq"])
            if orf >= MIN_ORF_BP and orf >= ORF_FRACTION * n:
                out.append(f"[orf] {p['name']} [{p['type']}, {n} bp] is non-coding but one "
                           f"ORF covers {orf / n:.0%} of it")
    return out


_PAIRS = {("G", "C"), ("C", "G"), ("A", "T"), ("T", "A"), ("G", "T"), ("T", "G")}
_COMP = str.maketrans("ACGT", "TGCA")

# Terminators exempt from the U-tract orientation check, with why.
ALLOW_STRAND: dict[str, str] = {
    "OCS terminator": "a plant poly(A) terminator, not an intrinsic bacterial one: stored on "
                      "the ocs coding strand, which is the transcribed strand (ocs ends 14 bp "
                      "upstream on the same strand of CP007228)",
}


def u_tract_terminator(seq: str) -> bool:
    """True when ``seq`` reads like an intrinsic terminator on this strand: a
    stem-loop (stem 5-13 bp, at most one unpaired position, at least 3 G-C
    pairs, loop 3-9 nt) ending at most 3 nt before a run of 4 or more T."""
    for m in re.finditer(r"T{4,}", seq):
        for end in range(max(0, m.start() - 3), m.start() + 1):
            for loop in range(3, 10):
                for stem in range(5, 14):
                    i5 = end - 2 * stem - loop
                    if i5 < 0:
                        break
                    s5, s3 = seq[i5:i5 + stem], seq[end - stem:end][::-1]
                    paired = sum((a, b) in _PAIRS for a, b in zip(s5, s3))
                    gc = sum({a, b} == {"G", "C"} for a, b in zip(s5, s3))
                    if paired >= stem - 1 and gc >= 3:
                        return True
    return False


def check_terminator_strand(parts: list[dict]) -> list[str]:
    """A terminator part is stored on its transcribed strand: when only the
    reverse complement has the stem-loop and U-tract, the part is flipped."""
    out = []
    for p in parts:
        if p["protein"] or p["type"] != "terminator" or p["name"] in ALLOW_STRAND:
            continue
        seq = p["seq"]
        if not u_tract_terminator(seq) and u_tract_terminator(seq.translate(_COMP)[::-1]):
            out.append(f"[strand] {p['name']} [terminator]: only its reverse complement has a "
                       "stem-loop followed by a T-run; store the transcribed strand")
    return out


# Operator sub-features not yet derived from their canonical part, with why.
ALLOW_OPERATOR: dict[tuple[str, str], str] = {}
_TOKENS = re.compile(r"\s*\(([^()]*)\)\s*$")


def _label_names(label: str) -> set[str]:
    """The names a feature label can mean: as written, and without change tokens
    ("pSH71 ori (core)" is itself a part name; "lacO (g5a)" means lacO)."""
    return {label.strip().lower(), _label_base(label).lower()}


def _label_base(label: str) -> str:
    """A feature label without its trailing change-token group: "lacO (g5a)" -> "lacO"."""
    label = label.strip()
    m = _TOKENS.search(label)
    return label[:m.start()] if m else label


def check_operators(parts: list[dict]) -> list[str]:
    """A sub-feature named after a catalog part is derived from that part
    (operators first, David 2026-12-02; every named child since): it has the
    part's feature type and bases (either strand), or, when its name carries
    change tokens, its length. A child under the part's name is itself a
    declaration (as for [contains]); a component link is welcome but optional."""
    ops = {n: p for p in parts for n in p["names"]}
    out = []
    for p in parts:
        for f in p["features"]:
            q = f["qualifiers"]
            if "parent" not in q:
                continue
            label = (q.get("label") or [""])[0].strip()
            m = _TOKENS.search(label)
            if label.lower() in ops:          # the label is a part name as written
                m = None
            base = label[:m.start()] if m else label
            op = ops.get(base.lower())
            if op is None or op is p or (p["name"], label) in ALLOW_OPERATOR:
                continue
            got = p["seq"][f["start"]:f["end"]]
            if f.get("strand") == -1:
                got = got.translate(_COMP)[::-1]
            if op["protein"] and not p["protein"]:      # a gene in a DNA part: compare what it encodes
                got = str(Seq(got[:len(got) // 3 * 3]).translate(table=11)).rstrip("*")
                if op["seq"].startswith("M"):           # any start codon reads as Met
                    got = "M" + got[1:]
            where = f"[child] {p['name']}: '{label}' [{f['start']},{f['end']})"
            if f["type"] != op["type"]:
                out.append(f"{where} is typed {f['type']}, its part {op['name']} {op['type']}")
            if m is None and got != op["seq"]:
                out.append(f"{where} is not a copy of the part {op['name']} ({op['seq']}) on its strand")
            if m is not None and (len(got) != len(op["seq"]) or got == op["seq"]):
                out.append(f"{where} names changes but is not a same-length variant of {op['name']}")
    return out


def check_subfeatures(parts: list[dict]) -> list[str]:
    out = []
    for p in parts:
        spans: dict[str, tuple[int, int]] = {}
        for f in p["features"]:
            spans.setdefault((f["qualifiers"].get("label") or [""])[0], (f["start"], f["end"]))
        for f in p["features"]:
            par = (f["qualifiers"].get("parent") or [None])[0]
            if par is None:
                continue
            label = (f["qualifiers"].get("label") or ["?"])[0]
            if par not in spans:
                out.append(f"[subfeature] {p['name']}: {label!r} names parent {par!r}, "
                           f"which is no feature of the part")
            elif not (spans[par][0] <= f["start"] < f["end"] <= spans[par][1]):
                out.append(f"[subfeature] {p['name']}: {label!r} {f['start']}..{f['end']} "
                           f"lies outside its parent {par!r} {spans[par][0]}..{spans[par][1]}")
    return out


def check_manifest(parts: list[dict], root: Path = ROOT) -> list[str]:
    out = []
    want = {p["slug"]: p for p in parts}
    for fname in ("catalog.json", "index.json"):
        listed = {e["slug"]: e for e in json.loads((root / fname).read_text(encoding="utf-8"))["parts"]}
        for slug in sorted(set(want) ^ set(listed)):
            where = "has no part file" if slug in listed else "is missing"
            out.append(f"[manifest] {fname}: {slug} {where}")
        for slug in sorted(set(want) & set(listed)):
            p, e = want[slug], listed[slug]
            for key, val in (("name", p["name"]), ("synonyms", p["synonyms"]),
                             ("status", p["status"]), ("sourced", p["sourced"])):
                if e.get(key, [] if key == "synonyms" else None) != val:
                    out.append(f"[manifest] {fname}: {slug} {key} {e.get(key)!r} != part file {val!r}")
    return out


def check_evidence(parts: list[dict]) -> list[str]:
    """Sub-feature evidence levels, and predicted boxes re-derived mechanically."""
    out = []
    for p in parts:
        n = len(p["seq"])
        boxes: dict[int, dict[str, tuple[int, int]]] = {}
        tss: dict[int, int] = {}
        for f in p["features"][1:]:
            q = f["qualifiers"]
            label = (q.get("label") or ["?"])[0]
            ev = (q.get("evidence") or [None])[0]
            if label.strip() == "+1" or label.endswith(" +1"):
                if ev == "experimental":
                    tss[f["strand"]] = f["start"] if f["strand"] == 1 else n - f["end"]
            if ev is None:
                continue
            if ev not in ("experimental", "predicted"):
                out.append(f"[evidence] {p['name']}: {label!r} has evidence {ev!r} "
                           f"(experimental or predicted)")
            elif ev == "experimental" and not q.get("citation"):
                out.append(f"[evidence] {p['name']}: {label!r} is experimental but cites nothing")
            elif ev == "predicted":
                kind = (q.get("regulatory_class") or [""])[0]
                if kind not in ("minus_35_signal", "minus_10_signal"):
                    out.append(f"[evidence] {p['name']}: {label!r} is predicted but is not a "
                               f"-35 or -10 box")
                    continue
                if not label.endswith("(predicted)"):
                    out.append(f"[evidence] {p['name']}: predicted {label!r} must say so in its "
                               f"label")
                s0 = f["start"] if f["strand"] == 1 else n - f["end"]
                boxes.setdefault(f["strand"], {})[kind] = (s0, f["end"] - f["start"])
        for strand, got in boxes.items():
            seq = p["seq"] if strand == 1 else _rc(p["seq"])
            r, why = predict(seq, tss.get(strand))
            want = {} if r is None else {"minus_35_signal": (r.start35, 6),
                                         "minus_10_signal": (r.start10, 6)}
            if got != want:
                out.append(f"[evidence] {p['name']}: predicted boxes {got} are not what the "
                           f"criteria give ({why})")
    return out


def check_status(parts: list[dict]) -> list[str]:
    return [f"[status] {p['name']} is validated but unsourced"
            for p in parts if p["status"] == "validated" and not p["sourced"]
            and p["name"] not in GRANDFATHERED_UNSOURCED]


# A sequence_source must name a public record anyone can re-fetch. A vendor or
# lab map (a SnapGene or Benchling file, a local store) has no accession or
# version, is often redrawn rather than sequenced, and verify_sources cannot check it.
UNACCEPTABLE_SOURCE = re.compile(
    r"snapgene|benchling|\.dna\b|local (?:sequence|file|plasmid) store|in-house|lab stock",
    re.I)


def check_sources(parts: list[dict]) -> list[str]:
    return [f"[source] {p['name']}: sequence_source cites a vendor or local map "
            f"({m.group(0)!r}), not a public record; source it to a deposit or leave it "
            "unsourced with a closest_deposit"
            for p in parts if (m := UNACCEPTABLE_SOURCE.search(p["source"]))]


# seqmake reads a trailing bracketed group in a feature label as a change to the
# part (seqmake analysis/label_format.py: label_name). A part's name is written
# as a label, so a name ending in such a group would claim, on every plasmid
# carrying the part, a change the bases do not have: "(t24c)" a substitution,
# "(1-280)" a range, "(modified)", "(Δ...)", any "[...]".
_TRAILING_GROUP = re.compile(r"\s*(?:\(([^()]*)\)|(\[[^\[\]]*\]))\s*$")
_CHANGE_SHAPE = re.compile(r"^(?:\d+-\d+|[acgt]-?\d+[acgt]|modified|fusion|Δ.*|\d+ins .*)$")
_CHANGE_ANYWHERE = re.compile(r"%\s*len|\+\d+aa\b")


def change_token(name: str) -> str | None:
    """The part of ``name`` seqmake would read as a change token, if any."""
    if m := _CHANGE_ANYWHERE.search(name):
        return m.group(0)
    while m := _TRAILING_GROUP.search(name):
        if m.group(2) is not None or _CHANGE_SHAPE.match(m.group(1).strip()):
            return m.group(0).strip()
        name = name[:m.start()]
    return None


def check_name_tokens(parts: list[dict]) -> list[str]:
    return [f"[names] {p['name']!r}: {tok!r} reads as a change token in a feature label; "
            "rename so no bracketed group looks like a change"
            for p in parts if (tok := change_token(p["name"]))]


def check_retired(root: Path = ROOT) -> list[str]:
    """``retired.json`` keeps a retired part's IRI resolvable. A retired slug is
    never reused by an active part, ``replaced_by`` names an active part, and
    each entry says when and why."""
    path = root / "retired.json"
    if not path.exists():
        return []
    active = {jf.stem for jf in (root / "parts").glob("*/*.json")}
    out = []
    for slug, m in json.loads(path.read_text(encoding="utf-8")).items():
        if slug in active:
            out.append(f"[retired] {slug} is retired but is also an active part: "
                       "a retired slug is never reused")
        new = m.get("replaced_by")
        if new and new not in active:
            out.append(f"[retired] {slug}: replaced_by {new!r} is not an active part")
        if not (m.get("name") or "").strip() or not (m.get("reason") or "").strip():
            out.append(f"[retired] {slug}: needs a name and a reason")
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(m.get("retired", ""))):
            out.append(f"[retired] {slug}: 'retired' must be an ISO date (YYYY-MM-DD)")
    return out


def check_variants(root: Path = ROOT) -> list[str]:
    """Every change that makes a part a variant is annotated: undoing the annotated changes gives the
    original back (tools/variant_features.py), and so does each difference recorded from UniProt."""
    from variant_features import is_change, load, problem, reads_as_mutation
    out, parts = [], load(root)
    names = {str(n) for p in parts.values() for k in ("label", "synonym") for n in p["features"][0]["qualifiers"].get(k, [])}
    for slug, p in parts.items():
        for f in p["features"][1:]:
            label = (f["qualifiers"].get("label") or [""])[0]
            if label not in names and (said := reads_as_mutation(label)):
                out.append(f"[variant] {slug}: {label!r} holds {said!r}, which reads like a mutation of the reader's plasmid; "
                           "name what is there, as in 'V184 (A in blaTEM-1)'")
        if why := problem(p, parts):
            out.append(f"[variant] {slug}: {why} (tools/variant_features.py --write adds what is missing)")
        marked = {i for f in p["features"] if is_change((f["qualifiers"].get("label") or [""])[0])
                  for i in range(f["start"], f["end"])}
        for v in (p.get("uniprot_import") or {}).get("variants") or []:
            if v["pos"] - 1 not in marked:
                out.append(f"[variant] {slug}: {v['uniprot']}{v['pos']}{v['part']} against UniProt is not annotated")
    return out


def findings(root: Path = ROOT) -> list[str]:
    parts = load_parts(root)
    return (check_names(parts) + check_overlaps(parts) + check_dna_shape(parts)
            + check_subfeatures(parts) + check_evidence(parts) + check_manifest(parts, root)
            + check_status(parts) + check_sources(parts) + check_name_tokens(parts)
            + check_terminator_strand(parts) + check_operators(parts) + check_variants(root)
            + check_retired(root))


def main() -> int:
    out = findings()
    for line in out:
        print(line)
    n = sum(1 for _ in (ROOT / "parts").glob("*/*.json"))
    print(f"library quality gate: {len(out)} finding(s) over {n} parts")
    return 1 if out else 0


if __name__ == "__main__":
    sys.exit(main())
