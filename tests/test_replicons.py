"""replicons.json: the compatibility of origins. Written once per pair, told the same way everywhere."""
import copy
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

from plasmidpedia.model import replicons
from plasmidpedia.parts import part_files
from plasmidpedia.paths import BUILT

DATA = replicons.load()
SCHEMA = json.loads((ROOT / "schema" / "replicons.schema.json").read_text(encoding="utf-8"))
SLUGS = {f.stem for f in part_files()}
HOSTS = {h["id"] if isinstance(h, dict) else h for h in json.loads((ROOT / "schema" / "hosts.json").read_text(encoding="utf-8"))["hosts"]}


def wrong(change):
    data = copy.deepcopy(DATA)
    change(data)
    return " ".join(replicons.problems(data, SLUGS, HOSTS, SCHEMA))


def test_the_file_is_sound():
    assert replicons.problems(DATA, SLUGS, HOSTS, SCHEMA) == []


def test_both_pages_of_a_pair_say_the_same():
    for p in DATA["pairs"]:
        key = "compatible_with" if p["compatible"] else "incompatible_with"
        for me, other in ((p["a"], p["b"]), (p["b"], p["a"])):
            for slug in DATA["replicons"][me]["parts"]:
                assert other in {r["replicon"] for r in replicons.for_part(slug, DATA)[key]}, (slug, other)


def test_known_pairs():
    can = {r["replicon"] for r in replicons.for_part("p15A", DATA)["compatible_with"]}
    assert {"ColE1", "pSC101"} <= can
    pUC = replicons.for_part("pUC_ori", DATA)
    assert "ColE1" in {r["replicon"] for r in pUC["incompatible_with"]}     # pUC and pBR322 are one replicon
    assert replicons.for_part("Plac", DATA) is None


def test_faults_are_refused():
    assert "opposite answers" in wrong(lambda d: d["pairs"].append({**d["pairs"][1], "a": d["pairs"][1]["b"], "b": d["pairs"][1]["a"], "compatible": not d["pairs"][1]["compatible"]}))
    assert "does not have" in wrong(lambda d: d["replicons"]["p15A"]["parts"].append("no_such_part"))
    assert "is in both" in wrong(lambda d: d["replicons"]["p15A"]["parts"].append("ColE1"))
    assert "no replicon is called" in wrong(lambda d: d["pairs"][1].update(b="nothing"))
    assert "not in schema/hosts.json" in wrong(lambda d: d["pairs"][1].update(host="moon"))
    assert "sources" in wrong(lambda d: d["pairs"][1].update(sources=[]))
    assert "must say whether" in wrong(lambda d: d["pairs"][1].update(tested=not d["pairs"][1]["tested"]))


def test_the_exports_carry_it():
    index = {p["slug"]: p for p in json.loads((BUILT / "index.json").read_text(encoding="utf-8"))["parts"]}
    assert "pSC101_ori" in index["p15A"]["compatible_with"]
    assert "pUC_ori" not in index["ColE1"].get("compatible_with", [])
    cat = {p["slug"]: p for p in json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
    assert cat["RK2_oriV"]["compatibility"]["group"] == "IncP"


def test_the_graph_answers_the_question_both_ways():
    ttl = (BUILT / "catalog.ttl").read_text(encoding="utf-8")
    pairs = {frozenset((p["a"], p["b"])) for p in DATA["pairs"] if p["compatible"]}
    assert ttl.count("a cat:RepliconPair") == len(DATA["pairs"])
    assert pairs and "cat:compatibleWith" in ttl


def test_a_pair_is_not_written_on_a_part():
    claim = {"id": "x", "type": "incompatibility_group", "value": {"compatible_with": ["pIJ101"]}}
    assert "replicons.json" in replicons.misplaced("a.json", {"functional_claims": [claim]})[0]
    assert not replicons.misplaced("a.json", {"functional_claims": [{**claim, "value": {"group": "Inc3"}}]})
