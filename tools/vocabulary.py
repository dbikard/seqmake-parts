#!/usr/bin/env python3
"""The terms of our own that the RDF uses (``cat:``), each with a definition.

Standard vocabularies come first: SBOL 3 for parts, features and interactions, the
Sequence Ontology for what they are, PROV-O, Dublin Core, SKOS. A term is here only
when none of them says it. ``tools/build_rdf.py`` puts the definitions in the graph and in
``vocabulary.ttl``, and a test fails when the graph uses a term that is not defined.
"""
from __future__ import annotations

# class, link (to another resource) or value (a text, number, date)
TERMS: dict[str, tuple[str, str, str]] = {
    "FunctionalClaim": ("class", "Statement", "One statement about what a part does, with its source and how it was checked."),
    "Replicon": ("class", "Replicon", "A plasmid origin with what it needs to replicate. Several parts can belong to one replicon."),
    "RepliconPair": ("class", "Pair of replicons", "Two replicons and whether both can be kept in one cell of a given host."),
    # parts
    "slug": ("value", "slug", "The part's name in links and file names."),
    "partType": ("value", "part type", "The one plain word a part is filed under, from schema/part_types.json."),
    "subtype": ("value", "subtype", "A narrower kind the part belongs to, from the list of its part type in schema/part_types.json."),
    "curationStatus": ("value", "curation status", "'validated' when the part has a page written at length, 'candidate' otherwise."),
    "documented": ("value", "documented", "Whether the part has a page written at length."),
    "retired": ("value", "retired on", "The day a part was withdrawn."),
    "sourceAccession": ("value", "source accession", "The public record a sequence comes from, as database:accession."),
    "host": ("value", "host", "An organism or group of organisms, from schema/hosts.json: where a part is meant to work, or where a pair of replicons was tested."),
    "hostTaxon": ("link", "host taxon", "The same organism in the NCBI Taxonomy."),
    "selectedWith": ("link", "selected with", "For a resistance gene, the substance it is selected with, in ChEBI."),
    "worksWith": ("link", "works with", "A part this one needs or acts with, such as an origin and its replication protein."),
    "regulates": ("link", "regulates", "From a regulator to a part it controls."),
    "regulatedBy": ("link", "regulated by", "From a part to the regulator that controls it."),
    "regulatedByName": ("value", "regulated by (name)", "The name of a regulator that is not a part of the catalog."),
    "hasFunctionalClaim": ("link", "has statement", "From a part to a statement about it."),
    # statements
    "claimType": ("value", "statement type", "What kind of statement it is, from schema/claim_types.json."),
    "claimValue": ("value", "statement value", "The whole value of the statement as JSON; the numbers and names below are taken from it."),
    "confidence": ("value", "confidence", "How well the source supports the statement: low, medium or high."),
    "usefulness": ("value", "usefulness", "How much the statement helps somebody choose or use the part: low, medium or high."),
    "usefulnessRationale": ("value", "reason for the usefulness", "Why the usefulness was set so."),
    "analysisStatus": ("value", "check status", "'verified', 'pending', 'sources-pending' or 'flagged'."),
    "crossChecked": ("value", "cross-checked", "Whether a second reader confirmed the statement in its source."),
    "lastChecked": ("value", "last checked", "The day of the last check."),
    "sourceQuote": ("value", "quote", "The passage of the source, word for word."),
    "sourceQuoteFrom": ("value", "quote taken from", "'primary' when the quote was read in the paper itself, 'review' in a review."),
    "sourceFigure": ("value", "figure", "Figure of the source."),
    "sourceTable": ("value", "table", "Table of the source."),
    "sourcePage": ("value", "page", "Page of the source."),
    "sourceSection": ("value", "section", "Section of the source."),
    "method": ("value", "method", "How the statement was taken from its source."),
    "agent": ("value", "agent", "Who or what wrote the statement."),
    "fromDoc": ("value", "read from", "What was read to write the statement."),
    "shownIn": ("value", "shown in", "An organism or kind of cell in which the source shows the part working, by name."),
    "shownNotIn": ("value", "shown not to work in", "An organism or kind of cell in which the source shows that the part does not work, by name."),
    "inducer": ("value", "inducer", "The substance or signal that switches the part on, by name."),
    "inducerSubstance": ("link", "inducer (substance)", "The same substance in ChEBI."),
    "regulation": ("value", "regulation", "How the part is controlled, such as inducible."),
    "foldChange": ("value", "fold change", "Ratio between the on and off states."),
    "copiesMin": ("value", "lowest copy number", "In the unit of cat:copyUnit; the same as the highest when the source gives one number."),
    "copiesMax": ("value", "highest copy number", "In the unit of cat:copyUnit."),
    "copyUnit": ("value", "copy number unit", "The source's own: per cell, per chromosome, per genome, or copies when it names none. Never converted."),
    "measuredOn": ("value", "measured on", "The plasmid the copy number was measured on."),
    "measuredIn": ("value", "measured in", "The organism the copy number was measured in."),
    "condition": ("value", "condition", "Medium, temperature and growth phase of a measurement."),
    "withPart": ("link", "with part", "The measurement holds when the plasmid carries this part."),
    "withoutPart": ("link", "without part", "The measurement holds when the plasmid does not carry this part."),
    "excitationPeak": ("value", "excitation peak", "In nanometers."),
    "emissionPeak": ("value", "emission peak", "In nanometers."),
    # compatibility of origins
    "replicon": ("link", "replicon", "The replicon a part belongs to, or one of the two of a pair."),
    "incompatibilityGroup": ("value", "incompatibility group", "As the source names it, such as IncP."),
    "compatible": ("value", "compatible", "Whether both replicons of a pair can be kept in one cell."),
    "tested": ("value", "tested", "Whether an experiment of a cited source shows it."),
    "compatibleWith": ("link", "compatible with", "Between two replicons; the pair says in which host and after which source."),
    "incompatibleWith": ("link", "incompatible with", "Between two replicons; the pair says in which host and after which source."),
}
