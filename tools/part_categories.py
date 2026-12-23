"""Display categories: how the site and the manifest group parts for browsing.

A part's category is derived from its main feature's Sequence Ontology term
(``so_term`` in catalog.json), falling back on its GenBank feature key when the
term is not listed here. The SO term is the specific typing (an IRES is
SO:0000243 internal_ribosome_entry_site, a packaging signal SO:0000715
RNA_motif); the category is the short, readable shelf a person browses
("Translation initiation sites", "Viral vector elements"). Some SO terms here
are generic (RNA_motif, direct_repeat, nuclease_sensitive_site): they are
placed by what the catalog uses them for, and a part that needs a different
shelf takes a more specific SO term. Every part in the catalog must land in a
listed category (``tests/test_part_categories.py``): a new SO term is added to
``SO_CATEGORY`` together with the part that brings it.

Shared by ``build_catalog.py`` (the ``category`` of each manifest entry) and
``build_site.py`` (the browse facet and the type chip). Pure Python.
"""
from __future__ import annotations

# id -> (plural label: the facet / group heading, singular label: the chip on a
# part). Listed in display order.
CATEGORIES: dict[str, tuple[str, str]] = {
    "promoter": ("Promoters", "Promoter"),
    "operator": ("Operators", "Operator"),
    "translation": ("Translation initiation sites", "RBS"),
    "cds": ("Coding sequences", "CDS"),
    "protein_tag_domain": ("Protein tags and domains", "Protein tag or domain"),
    "terminator": ("Terminators and polyA signals", "Terminator"),
    "origin": ("Origins of replication and transfer", "Origin"),
    "recombination": ("Recombination sites", "Recombination site"),
    "binding": ("Binding sites", "Binding site"),
    "viral": ("Viral vector elements", "Viral element"),
    "mobile_end": ("Transposon and T-DNA ends", "Transposon / T-DNA end"),
    "cloning": ("Cloning sites", "Cloning site"),
    "rna": ("RNA elements", "ncRNA"),
    "intron": ("Introns", "Intron"),
}

# SO accession of the main feature -> category id.
SO_CATEGORY: dict[str, str] = {
    "SO:0000167": "promoter",            # promoter
    "SO:0002205": "promoter",            # response_element (arrays of binding sites in front of a minimal promoter)
    "SO:0000165": "promoter",            # enhancer (transcription control, shelved with promoters)
    "SO:0000627": "promoter",            # insulator (transcription control, shelved with promoters)
    "SO:0000036": "promoter",            # scaffold or matrix attachment region, shelved with the insulators
    "SO:0000057": "operator",            # operator
    "SO:0000139": "translation",         # ribosome_entry_site (RBS, SD, Kozak)
    "SO:0000552": "translation",         # Shine_Dalgarno_sequence
    "SO:0000243": "translation",         # internal_ribosome_entry_site
    "SO:0000204": "translation",         # five_prime_UTR (translational leaders)
    "SO:0000205": "translation",         # three_prime_UTR (mRNA 3' UTRs)
    "SO:0000316": "cds",                 # CDS
    "SO:0000704": "cds",                 # gene (a whole gene with its introns, e.g. mini-white)
    "SO:0000417": "protein_tag_domain",  # polypeptide_domain
    "SO:0000141": "terminator",          # terminator
    "SO:0000551": "terminator",          # polyA_signal_sequence
    "SO:0002047": "terminator",          # transcription_pause_site
    "SO:0000296": "origin",              # origin_of_replication
    "SO:0000436": "origin",              # ARS
    "SO:0000577": "origin",              # centromere (keeps a yeast plasmid, with an ARS)
    "SO:0000724": "origin",              # oriT
    "SO:0000942": "recombination",       # attP_site
    "SO:0000943": "recombination",       # attB_site
    "SO:0000944": "recombination",       # attL_site
    "SO:0000945": "recombination",       # attR_site
    "SO:0000346": "recombination",       # loxP_site
    "SO:0000350": "recombination",       # FRT_site
    "SO:0000342": "recombination",       # site_specific_recombination_target_region
    "SO:0000410": "binding",             # protein_binding_site
    "SO:0000286": "viral",               # long_terminal_repeat
    "SO:0000425": "viral",               # five_prime_LTR
    "SO:0000426": "viral",               # three_prime_LTR
    "SO:0000848": "viral",               # LTR_component (R-U5)
    "SO:0000715": "viral",               # RNA_motif (retroviral packaging signals)
    "SO:0000388": "viral",               # RRE_RNA
    "SO:0000435": "viral",               # RR_tract (cPPT/CTS)
    "SO:0001979": "viral",               # RNA_stability_element (WPRE)
    "SO:0000481": "viral",               # terminal_inverted_repeat (AAV ITRs)
    "SO:0000684": "viral",               # nuclease_sensitive_site (lambda cos)
    "SO:0000420": "mobile_end",          # five_prime_terminal_inverted_repeat
    "SO:0000421": "mobile_end",          # three_prime_terminal_inverted_repeat
    "SO:0000101": "mobile_end",          # transposable_element (transposon ends)
    "SO:0000314": "mobile_end",          # direct_repeat (T-DNA borders)
    "SO:0000805": "cloning",             # engineered_foreign_region (cloning stuffer)
    "SO:0001041": "viral",               # viral_sequence
    "SO:0001954": "cloning",             # restriction_enzyme_region (MCS)
    "SO:0000655": "rna",                 # ncRNA
    "SO:0005836": "rna",                 # regulatory_region without a class of its own (the SL2 trans-splicing region)
    "SO:0000188": "intron",              # intron
    "SO:0000973": "mobile_end",          # insertion_sequence (IS1)
    "SO:0000164": "intron",              # three_prime_cis_splice_site (splice acceptor regions)
    "SO:0001246": "rna",                 # miRNA_loop
    "SO:0000380": "rna",                 # hammerhead_ribozyme
    "SO:0000313": "rna",                 # stem_loop (RNA hairpins bound by a protein)
}

# GenBank feature key -> category id, for a term SO_CATEGORY does not list.
KEY_CATEGORY: dict[str, str] = {
    "promoter": "promoter", "CDS": "cds", "protein_domain": "protein_tag_domain",
    "terminator": "terminator", "rep_origin": "origin", "oriT": "origin",
    "RBS": "translation", "protein_bind": "binding", "misc_recomb": "recombination",
    "misc_RNA": "rna", "intron": "intron", "mobile_element": "mobile_end",
}

# A chip more specific than the category's singular label, by SO term.
SO_CHIP: dict[str, str] = {
    "SO:0000165": "Enhancer",
    "SO:0002205": "Response element",
    "SO:0000627": "Insulator",
    "SO:0000036": "S/MAR",
    "SO:0000204": "5' UTR",
    "SO:0000205": "3' UTR",
    "SO:0000243": "IRES",
    "SO:0000551": "polyA signal",
    "SO:0002047": "Pause site",
    "SO:0000436": "ARS",
    "SO:0000577": "Centromere",
    "SO:0000724": "oriT",
    "SO:0000286": "LTR", "SO:0000425": "LTR", "SO:0000426": "LTR", "SO:0000848": "LTR part",
    "SO:0000715": "Packaging signal",
    "SO:0000388": "RRE",
    "SO:0000435": "Polypurine tract",
    "SO:0001979": "RNA stability element",
    "SO:0000481": "ITR",
    "SO:0000684": "cos site",
    "SO:0000420": "Transposon end", "SO:0000421": "Transposon end",
    "SO:0000101": "Transposon end",
    "SO:0000314": "T-DNA border",
    "SO:0000973": "Insertion sequence",
    "SO:0000164": "Splice acceptor",
    "SO:0001246": "miRNA loop",
    "SO:0000380": "Ribozyme",
    "SO:0000313": "Stem-loop",
}


def category_for(so_term: str | None, feature_type: str | None = None) -> str | None:
    """The category id of a part from its main feature's SO term, else its key."""
    return SO_CATEGORY.get(so_term or "") or KEY_CATEGORY.get(feature_type or "")


def category_label(cat: str | None, so_name: str | None = None) -> str:
    """The plural display label of a category; an unlisted part shows its SO
    name (never a bare 'Feature')."""
    if cat in CATEGORIES:
        return CATEGORIES[cat][0]
    return (so_name or "Unclassified").replace("_", " ").capitalize()


def chip_label(so_term: str | None, cat: str | None, so_name: str | None = None) -> str:
    """The short singular label shown on a part (card chip, part page)."""
    if so_term in SO_CHIP:
        return SO_CHIP[so_term]
    if cat in CATEGORIES:
        return CATEGORIES[cat][1]
    return (so_name or "Unclassified").replace("_", " ")
