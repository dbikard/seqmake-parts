"""The RDF projection: structural SBOL3/SO/SBO graph generated from the parts."""
import functools
import json
from pathlib import Path

import rdflib

from plasmidpedia.build import rdf
from plasmidpedia.build.rdf import effect
from plasmidpedia.parts import read_part

load_graph = functools.cache(rdf.load_graph)        # one graph for all the tests

ROOT = Path(__file__).resolve().parent.parent
SBOL = rdflib.Namespace("http://sbols.org/v3#")
CAT = rdflib.Namespace("https://w3id.org/seqmake/parts/ns#")
PROV = rdflib.Namespace("http://www.w3.org/ns/prov#")
PART = rdflib.Namespace("https://w3id.org/seqmake/parts/part/")


def test_graph_builds_and_is_nonempty():
    g, parts = load_graph()
    assert len(parts) > 0
    assert len(g) > 0
    # Every part is a Component with a role and a sequence.
    comps = set(g.subjects(rdflib.RDF.type, SBOL.Component))
    assert len(comps) == len(parts)
    for c in comps:
        assert (c, SBOL.role, None) in g
        assert (c, SBOL.hasSequence, None) in g


def test_a_sequence_points_to_the_record_it_was_taken_from():
    g, _ = load_graph()
    def origin(slug):
        return str(g.value(PART[slug + "_sequence"], PROV.wasDerivedFrom))
    assert origin("f1_ori").startswith("https://www.ncbi.nlm.nih.gov/nuccore/")
    assert origin("SUMO") == "http://purl.uniprot.org/uniprot/Q12306"         # the IRI of UniProt's own graph
    assert origin("HK022_attB").endswith("/nuccore/NC_000913.3") and origin("SBP_tag").endswith("/structure/4JO6")


def test_regulation_is_modeled_both_ways():
    g, _ = load_graph()
    # Denormalized shortcut.
    assert (PART.phO, CAT.regulatedBy, PART.PhlF) in g
    # Full SBOL3 Interaction: phO has an inhibition interaction naming PhlF.
    q = """
    PREFIX sbol: <http://sbols.org/v3#>
    PREFIX sbo: <https://identifiers.org/SBO:>
    PREFIX part: <https://w3id.org/seqmake/parts/part/>
    ASK {
      part:phO sbol:hasInteraction ?i .
      ?i sbol:type sbo:0000169 ;
         sbol:hasParticipation ?p .
      ?p sbol:participant ?sub .
      ?sub sbol:instanceOf part:PhlF .
    }
    """
    assert bool(g.query(q))


def test_no_direction_is_guessed():
    """An activator is never said to repress: without a statement that gives the direction, the interaction is a control."""
    assert effect(read_part("TRE_promoter"), {"rtTA"}) == "activator"
    assert effect(read_part("PLtetO-1"), {"tetR"}) == "repressor"
    assert effect(read_part("PtetR_pIMAY"), {"TetR"}) is None


def test_statements_are_projected_with_their_source():
    g, _ = load_graph()
    PROV = rdflib.Namespace("http://www.w3.org/ns/prov#")
    # the inducer of PphlF is DAPG
    claim = PART["PphlF_statement_inducer"]
    assert (PART.PphlF, CAT.hasStatement, claim) in g
    assert (claim, CAT.statementType, rdflib.Literal("inducer")) in g
    assert (claim, CAT.confidence, rdflib.Literal("high")) in g
    # Verified: a second agent found it in the cited paper (see plasmidpedia/check/shapes.ttl).
    assert (claim, CAT.status, rdflib.Literal("verified")) in g
    src = rdflib.URIRef("https://identifiers.org/pubmed:28005347")
    assert (claim, PROV.wasDerivedFrom, src) in g
    # granular source: a verbatim quote travels with the citation
    assert any(g.objects(claim, CAT.sourceQuote)), "it should carry a source quote"
    # the dynamic-range claim exposes a typed numeric fold-change
    fold = PART["PphlF_statement_repression_dynamic_range"]
    assert (fold, CAT.foldChange, rdflib.Literal(85, datatype=rdflib.XSD.decimal)) in g


def test_replaced_statements_are_not_projected():
    part = read_part("PphlF")
    kept = part["statements"][0]
    part["statements"] = [kept, {**kept, "id": "old_wording", "replaced_by": kept["id"]}]
    g = rdflib.Graph()
    rdf.add_statements(g, part)
    assert (None, CAT.hasStatement, PART[f"PphlF_statement_{kept['id']}"]) in g
    assert (None, CAT.hasStatement, PART["PphlF_statement_old_wording"]) not in g


def test_serialization_is_deterministic():
    assert load_graph()[0].serialize(format="turtle") == rdf.load_graph()[0].serialize(format="turtle")


def test_retired_parts_stay_as_deprecated_resources():
    # a retired part's permanent IRI keeps resolving in the graph: deprecated,
    # with its reason, and pointing at what replaced it; never an sbol:Component
    retired = json.loads((ROOT / "data" / "retired.json").read_text())
    g, parts = load_graph()
    active = {p["slug"] for p in parts}
    for slug, m in retired.items():
        r = PART[slug]
        assert slug not in active
        assert (r, rdflib.OWL.deprecated, rdflib.Literal(True)) in g
        assert (r, rdflib.RDF.type, SBOL.Component) not in g
        assert (r, rdflib.namespace.SKOS.historyNote, None) in g
        if m["replaced_by"]:
            assert (r, rdflib.namespace.DCTERMS.isReplacedBy, PART[m["replaced_by"]]) in g


def test_every_term_of_our_own_is_defined_and_used_right():
    """A term without a definition means nothing to a reader; a link is a resource, a value a literal."""
    from plasmidpedia.model import vocabulary
    g, _ = load_graph()
    ns, uses = str(CAT), {}
    for _, p, o in g:
        if str(p).startswith(ns):
            uses.setdefault(str(p)[len(ns):], set()).add("value" if isinstance(o, rdflib.Literal) else "link")
    classes = {str(o)[len(ns):] for o in g.objects(None, rdflib.RDF.type) if str(o).startswith(ns)}
    assert not (set(uses) | classes) - set(vocabulary.TERMS)
    assert not {t: kinds for t, kinds in uses.items() if kinds != {vocabulary.TERMS[t][0]}}
    assert all(vocabulary.TERMS[t][0] == "class" for t in classes)
    # nothing left behind: every defined term is still written by the code
    code = (ROOT / "plasmidpedia" / "build" / "rdf.py").read_text(encoding="utf-8")
    assert not [t for t in vocabulary.TERMS if f"CAT.{t}" not in code]


def test_the_dataset_says_what_it_is_and_under_which_licence():
    g, _ = load_graph()
    d = rdflib.URIRef("https://w3id.org/seqmake/parts/")
    assert (d, rdflib.RDF.type, rdflib.URIRef("http://www.w3.org/ns/dcat#Dataset")) in g
    assert str(g.value(d, rdflib.URIRef("http://purl.org/dc/terms/license"))) == "https://creativecommons.org/licenses/by/4.0/"
