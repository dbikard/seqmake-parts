"""Small facts about sequences that the whole program shares: the other strand, k-mers, how alike two sequences are."""
from __future__ import annotations

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import molecular_weight

_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def protein_mass_kda(seq: str) -> float | None:
    """The average mass of a protein in kDa, calculated from its residues alone: no modification, no cut signal peptide.
    None when a letter stands for no single amino acid, such as X."""
    try:
        return round(molecular_weight(seq.upper(), "protein") / 1000, 1)
    except ValueError:
        return None


def kmers(seq: str, k: int) -> set[str]:
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def local_aligner(protein: bool) -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "local"
    if protein:
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
    else:
        al.match_score, al.mismatch_score = 1, -3
        al.open_gap_score, al.extend_gap_score = -5, -2
    return al


def identity_over_shorter(a: str, b: str, protein: bool) -> float:
    """Identities of the best local alignment (both strands for DNA) divided by
    the length of the shorter sequence."""
    short, long_ = sorted((a, b), key=len)
    al = local_aligner(protein)
    best = 0
    for s in ([short] if protein else [short, reverse_complement(short)]):
        try:
            aln = al.align(s, long_)[0]
        except (IndexError, OverflowError):
            continue
        best = max(best, aln.counts().identities)
    return best / len(short)
