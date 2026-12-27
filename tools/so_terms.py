"""Map GenBank/INSDC feature types to Sequence Ontology accessions.

The Sequence Ontology (SO, https://www.ebi.ac.uk/ols4/ontologies/so) is the
INSDC-aligned controlled vocabulary for sequence features. Parts and their
sub-features carry a SO accession so a part's functional class is unambiguous
and portable - written as a GenBank ``/db_xref="SO:..."`` and surfaced as the
catalog manifest's ``so_term``. This typing is what keeps functionally distinct
parts distinct (e.g. a promoter SO:0000167 is not a ribosome entry site
SO:0000139).

The GenBank key is canonical; the SO term is derived from the key and its
typing qualifier: ``/regulatory_class`` on ``regulatory``, ``/rpt_type`` on
``repeat_region`` (and ``mobile_element``), ``/mobile_element_type`` on
``mobile_element``. The qualifier vocabularies are INSDC's (Feature Table
Definition v11.4 and the INSDC controlled-vocabulary pages for
/regulatory_class and /rpt_type, read 2026-12-03); ``schema/part.schema.json``
enforces the same lists.

Shared by ``build_catalog.py`` (read: derive a feature's so_term),
``part_json.py`` (stamp /db_xref into the .gb), ``validate_parts.py`` (coverage
gate), ``new_part.py`` and ``publish_part.py`` (write), so the sides cannot
drift. Pure-Python (no BioPython) so any of them can import it cheaply.

Every accession and name below was checked against EBI OLS4 (SO) on
2026-12-03.
"""
from __future__ import annotations

from collections.abc import Mapping

# /regulatory_class -> (SO accession, SO name). INSDC's list (the "Value format"
# list plus the terms the vocabulary page defines below it). The vocabulary page
# gives SO ids for most classes; two of them are wrong there and here (until
# 2026-12-03) in the same way, swapped: SO:0000175 is minus_10_signal and
# SO:0000176 is minus_35_signal (OLS4). Deliberate catalog choice:
# ribosome_binding_site maps to ribosome_entry_site SO:0000139 (the functional
# class), not to Shine_Dalgarno_sequence SO:0000552 as INSDC's page suggests.
SO_BY_REG: dict[str, tuple[str, str]] = {
    "attenuator": ("SO:0000140", "attenuator"),
    "CAAT_signal": ("SO:0000172", "CAAT_signal"),
    "DNase_I_hypersensitive_site": ("SO:0000685", "DNaseI_hypersensitive_site"),
    "enhancer": ("SO:0000165", "enhancer"),
    "enhancer_blocking_element": ("SO:0002190", "enhancer_blocking_element"),
    "GC_signal": ("SO:0000173", "GC_rich_promoter_region"),
    "imprinting_control_region": ("SO:0002191", "imprinting_control_region"),
    "insulator": ("SO:0000627", "insulator"),
    "locus_control_region": ("SO:0000037", "locus_control_region"),
    "matrix_attachment_region": ("SO:0000036", "matrix_attachment_site"),
    "minus_35_signal": ("SO:0000176", "minus_35_signal"),
    "minus_10_signal": ("SO:0000175", "minus_10_signal"),
    "polyA_signal_sequence": ("SO:0000551", "polyA_signal_sequence"),
    "promoter": ("SO:0000167", "promoter"),
    "recoding_stimulatory_region": ("SO:1001268", "recoding_stimulatory_region"),
    "recombination_enhancer": ("SO:0002059", "recombination_enhancer"),
    "replication_regulatory_region": ("SO:0001682", "replication_regulatory_region"),
    "response_element": ("SO:0002205", "response_element"),
    "ribosome_binding_site": ("SO:0000139", "ribosome_entry_site"),
    "riboswitch": ("SO:0000035", "riboswitch"),
    "silencer": ("SO:0000625", "silencer"),
    "TATA_box": ("SO:0000174", "TATA_box"),
    "terminator": ("SO:0000141", "terminator"),
    "transcriptional_cis_regulatory_region": ("SO:0001055",
                                              "transcriptional_cis_regulatory_region"),
    "uORF": ("SO:0002027", "uORF"),
    "other": ("SO:0005836", "regulatory_region"),
    # Not an INSDC class (the schema rejects it on a regulatory feature: an
    # operator is a protein_bind); kept so an old call still maps.
    "operator": ("SO:0000057", "operator"),
}

# The INSDC /regulatory_class vocabulary (what the schema accepts).
INSDC_REGULATORY_CLASSES: tuple[str, ...] = tuple(k for k in SO_BY_REG if k != "operator")

# /rpt_type on a repeat_region (case-insensitive in INSDC; the catalog writes it
# lower case) -> (SO accession, SO name). A repeat with both "inverted" and
# "terminal" is a terminal_inverted_repeat (e.g. an AAV ITR, a transposon TIR);
# "long_terminal_repeat" wins over any other value: see _so_for_repeat. (On a
# mobile_element, /mobile_element_type types the feature, not /rpt_type.)
SO_BY_RPT: dict[str, tuple[str, str]] = {
    "tandem": ("SO:0000705", "tandem_repeat"),
    "inverted": ("SO:0000294", "inverted_repeat"),
    "flanking": ("SO:0002192", "flanking_repeat"),
    "terminal": ("SO:0002201", "terminal_repeat"),
    "direct": ("SO:0000314", "direct_repeat"),
    "dispersed": ("SO:0000658", "dispersed_repeat"),
    "nested": ("SO:0001649", "nested_repeat"),
    "long_terminal_repeat": ("SO:0000286", "long_terminal_repeat"),
    "non_ltr_retrotransposon_polymeric_tract": ("SO:0000433",
                                                "non_LTR_retrotransposon_polymeric_tract"),
    "x_element_combinatorial_repeat": ("SO:0001484", "X_element_combinatorial_repeat"),
    "y_prime_element": ("SO:0001485", "Y_prime_element"),
    "telomeric_repeat": ("SO:0001496", "telomeric_repeat"),
    "centromeric_repeat": ("SO:0001797", "centromeric_repeat"),
    "other": ("SO:0000657", "repeat_region"),
}
TERMINAL_INVERTED_REPEAT = ("SO:0000481", "terminal_inverted_repeat")

# /mobile_element_type "<type>[:<name>]" -> (SO accession, SO name), keyed by
# the type before the colon.
SO_BY_MOBILE: dict[str, tuple[str, str]] = {
    "transposon": ("SO:0000101", "transposable_element"),
    "retrotransposon": ("SO:0000180", "retrotransposon"),
    "integron": ("SO:0000365", "integron"),
    "insertion sequence": ("SO:0000973", "insertion_sequence"),
    "non-LTR retrotransposon": ("SO:0000189", "non_LTR_retrotransposon"),
    "SINE": ("SO:0000206", "SINE_element"),
    "MITE": ("SO:0000338", "MITE"),
    "LINE": ("SO:0000194", "LINE_element"),
    "other": ("SO:0001037", "mobile_genetic_element"),
}

# feature type -> (SO accession, SO name)
SO_BY_TYPE: dict[str, tuple[str, str]] = {
    "promoter": ("SO:0000167", "promoter"),
    "CDS": ("SO:0000316", "CDS"),
    "terminator": ("SO:0000141", "terminator"),
    "RBS": ("SO:0000139", "ribosome_entry_site"),
    "rep_origin": ("SO:0000296", "origin_of_replication"),
    "oriT": ("SO:0000724", "oriT"),
    "protein_bind": ("SO:0000410", "protein_binding_site"),
    "protein_domain": ("SO:0000417", "polypeptide_domain"),
    "misc_RNA": ("SO:0000655", "ncRNA"),
    "regulatory": ("SO:0005836", "regulatory_region"),
    "repeat_region": ("SO:0000657", "repeat_region"),
    "mobile_element": ("SO:0001037", "mobile_genetic_element"),
    "intron": ("SO:0000188", "intron"),
    "exon": ("SO:0000147", "exon"),
    "minus_35_signal": ("SO:0000176", "minus_35_signal"),
    "minus_10_signal": ("SO:0000175", "minus_10_signal"),
    "sig_peptide": ("SO:0000418", "signal_peptide"),
    "transit_peptide": ("SO:0000725", "transit_peptide"),
    "propeptide": ("SO:0001062", "propeptide"),
    "mat_peptide": ("SO:0000419", "mature_protein_region"),
    "gene": ("SO:0000704", "gene"),
    "stem_loop": ("SO:0000313", "stem_loop"),
    "binding": ("SO:0000409", "binding_site"),
    "misc_binding": ("SO:0000409", "binding_site"),
    "primer_bind": ("SO:0005850", "primer_binding_site"),
    "misc_recomb": ("SO:0000298", "recombination_feature"),
    # SO:0001088 is obsolete in SO (no replacement term); kept for the cached
    # UniProt features that carry it.
    "disulfide_bond": ("SO:0001088", "disulfide_bond"),
    "modified_residue": ("SO:0001089", "post_translationally_modified_region"),
    "misc_feature": ("SO:0000110", "sequence_feature"),
}

# Terms used only as an explicit /db_xref (never derived), named here so a
# reader of the catalog sees their SO name.
SO_EXPLICIT: dict[str, str] = {
    "SO:0000014": "INR_motif",
    "SO:0000015": "DPE_motif",
    "SO:0000315": "TSS",
    "SO:0001162": "MTE",
    "SO:0000552": "Shine_Dalgarno_sequence",
    "SO:0000942": "attP_site",
    "SO:0000943": "attB_site",
    "SO:0000944": "attL_site",
    "SO:0000945": "attR_site",
    "SO:0000346": "loxP_site",
    "SO:0000350": "FRT_site",
    "SO:0000342": "site_specific_recombination_target_region",
    "SO:0000425": "five_prime_LTR",
    "SO:0000426": "three_prime_LTR",
    # Checked on EBI OLS4 on 2026-12-09: the specific terms of the parts whose
    # GenBank key alone (misc_feature, regulatory/other, repeat_region) would
    # say too little.
    "SO:0000243": "internal_ribosome_entry_site",
    "SO:0002047": "transcription_pause_site",
    "SO:0000436": "ARS",
    "SO:0000577": "centromere",           # OLS4, 2026-12-22
    "SO:0000848": "LTR_component",
    "SO:0000422": "U5_LTR_region",
    "SO:0000423": "R_LTR_region",
    "SO:0000424": "U3_LTR_region",
    "SO:0000388": "RRE_RNA",
    "SO:0000435": "RR_tract",
    "SO:0000715": "RNA_motif",
    "SO:0001954": "restriction_enzyme_region",
    "SO:0000420": "five_prime_terminal_inverted_repeat",
    "SO:0000421": "three_prime_terminal_inverted_repeat",
    "SO:0001979": "RNA_stability_element",
    "SO:0000684": "nuclease_sensitive_site",
    # Checked on EBI OLS4 on 2026-12-10.
    "SO:0000164": "three_prime_cis_splice_site",
    "SO:0001246": "miRNA_loop",
    "SO:0000380": "hammerhead_ribozyme",
    "SO:0001210": "translational_frameshift",
    # Checked on EBI OLS4 on 2026-12-10: a 5' UTR part (the schema has no
    # 5'UTR key, so it is a misc_feature carrying this term).
    "SO:0000204": "five_prime_UTR",
    # Checked on EBI OLS4 on 2026-12-10: a 3' UTR part (misc_feature, as for 5' UTRs).
    "SO:0000205": "three_prime_UTR",
    # Checked on EBI OLS4 on 2026-12-22.
    "SO:0000805": "engineered_foreign_region",   # a cloning stuffer
    "SO:0001041": "viral_sequence",
    # Checked on EBI OLS4 on 2026-12-26.
    "SO:0002004": "ARS_consensus_sequence",
    "SO:0000236": "ORF",
}

# The qualifiers that type a feature beyond its key (so_for reads them).
TYPING_QUALIFIERS: tuple[str, ...] = ("regulatory_class", "rpt_type", "mobile_element_type")

# SO accession -> SO name, for every term this module knows.
SO_NAMES: dict[str, str] = {
    acc: name
    for d in (SO_BY_REG, SO_BY_RPT, SO_BY_MOBILE, SO_BY_TYPE)
    for acc, name in d.values()
}
SO_NAMES[TERMINAL_INVERTED_REPEAT[0]] = TERMINAL_INVERTED_REPEAT[1]
SO_NAMES.update(SO_EXPLICIT)


def _first(quals: Mapping | None, key: str) -> str | None:
    v = (quals or {}).get(key)
    if isinstance(v, str):
        return v
    return v[0] if v else None


def _so_for_repeat(rpt_types) -> tuple[str, str] | None:
    vals = [str(v).strip().lower() for v in rpt_types or []]
    if "long_terminal_repeat" in vals:
        return SO_BY_RPT["long_terminal_repeat"]
    if "inverted" in vals and "terminal" in vals:
        return TERMINAL_INVERTED_REPEAT
    for v in vals:
        if v in SO_BY_RPT:
            return SO_BY_RPT[v]
    return None


def so_for(feature_type: str, regulatory_class: str | None = None,
           label: str | None = None, *,
           qualifiers: Mapping | None = None) -> tuple[str, str] | None:
    """Return ``(SO_accession, SO_name)`` for a feature, or ``None`` if unmapped.

    The typing qualifier is the most specific signal: ``regulatory_class``
    (an argument, or read from ``qualifiers``), then ``rpt_type`` on a
    repeat_region and ``mobile_element_type`` on a mobile_element (both read
    from ``qualifiers``); otherwise the feature type, with a few label-based
    refinements (the +1/TSS, operators). ``label`` is also read from
    ``qualifiers`` when not given.

    Example:
        >>> so_for("regulatory", regulatory_class="minus_35_signal")
        ('SO:0000176', 'minus_35_signal')
        >>> so_for("RBS")
        ('SO:0000139', 'ribosome_entry_site')
        >>> so_for("repeat_region", qualifiers={"rpt_type": ["inverted", "terminal"]})
        ('SO:0000481', 'terminal_inverted_repeat')
        >>> so_for("mobile_element", qualifiers={"mobile_element_type": ["transposon:Tn7"]})
        ('SO:0000101', 'transposable_element')
    """
    regulatory_class = regulatory_class or _first(qualifiers, "regulatory_class")
    if label is None:
        label = _first(qualifiers, "label")
    if regulatory_class and regulatory_class in SO_BY_REG:
        return SO_BY_REG[regulatory_class]
    if feature_type == "mobile_element":
        mtype = (_first(qualifiers, "mobile_element_type") or "").split(":", 1)[0].strip()
        if mtype in SO_BY_MOBILE:
            return SO_BY_MOBILE[mtype]
    if feature_type == "repeat_region":
        rep = _so_for_repeat((qualifiers or {}).get("rpt_type"))
        if rep:
            return rep
    lab = (label or "").lower()
    if lab.startswith("+1") or "transcription start" in lab or lab.strip() == "tss":
        return ("SO:0000315", "TSS")
    if feature_type == "protein_bind" and (
        "operator" in lab or any(t in lab for t in ("teto", "laco", "arao", "pho"))
    ):
        return ("SO:0000057", "operator")
    # Type at the functional-class level: an RBS is ribosome_entry_site
    # (SO:0000139), matching how a promoter is SO:0000167 rather than the more
    # specific bacterial_RNApol_promoter. Shine_Dalgarno_sequence (SO:0000552) is
    # a sub-element - use it only on an explicit /db_xref or a dedicated
    # sub-feature, never derived from an RBS feature's label.
    return SO_BY_TYPE.get(feature_type)
