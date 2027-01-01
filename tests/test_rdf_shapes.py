"""The RDF has the shapes that plasmidpedia/check/shapes.ttl asks for (SHACL); a file of its own because it takes two minutes."""
import rdflib
from pyshacl import validate

from plasmidpedia.build.rdf import load_graph
from plasmidpedia.paths import ROOT


def test_the_graph_has_the_shapes_asked_for():
    shapes = rdflib.Graph().parse(str(ROOT / "plasmidpedia" / "check" / "shapes.ttl"), format="turtle")
    conforms, _, text = validate(load_graph()[0], shacl_graph=shapes)
    assert conforms, text
