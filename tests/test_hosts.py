"""The optional part-level 'hosts' field: vocabulary (schema/hosts.json), schema,
validation, and its projection into the manifest, the agent index and the site."""
import json
from pathlib import Path

from jsonschema import Draft202012Validator

from plasmidpedia.build.catalog import build_agent_index
from plasmidpedia.check.schema import _host_problems, host_vocab
from plasmidpedia.parts import as_written, read_parts
from plasmidpedia.paths import BUILT
from plasmidpedia.website.annotate import annotate_hosts
from plasmidpedia.website.browse import hosts_list

ROOT = Path(__file__).resolve().parent.parent
SCHEMA = json.loads((ROOT / "schema" / "part.schema.json").read_text(encoding="utf-8"))
VOCAB = host_vocab()
MANIFEST = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))


def test_schema_enum_matches_the_vocabulary():
    assert set(SCHEMA["properties"]["hosts"]["items"]["enum"]) == set(VOCAB)
    assert "hosts" not in SCHEMA["required"]           # optional: old records stay valid


def test_broader_groups_exist_and_do_not_loop():
    for hid, h in VOCAB.items():
        assert h["label"] and h["definition"], hid
        seen, x = set(), hid
        while x:
            assert x in VOCAB and x not in seen, hid
            seen.add(x)
            x = VOCAB[x].get("broader")


def _record(**extra):
    return {"slug": "x", "locus": "x", "id": "x", "description": "An x.", "part_type": "promoter",
            "molecule_type": "DNA", "sequence": "ACGT",
            "features": [{"type": "promoter", "start": 0, "end": 4, "strand": 1,
                          "qualifiers": {"label": ["x"]}}], **extra}


def test_schema_accepts_a_record_with_or_without_hosts_and_rejects_unknown_values():
    v = Draft202012Validator(SCHEMA)
    file = lambda **extra: json.loads(as_written(_record(**extra)))  # noqa: E731
    assert not list(v.iter_errors(file()))
    assert not list(v.iter_errors(file(hosts=["e_coli", "bacteria"])))
    assert list(v.iter_errors(file(hosts=["martian"])))
    assert list(v.iter_errors({**file(), "hosts": []}))
    assert list(v.iter_errors(file(hosts=["e_coli", "e_coli"])))


def test_validation_problems():
    assert _host_problems("x", _record(), VOCAB) == []
    assert _host_problems("x", _record(hosts=["mammalian"]), VOCAB) == []
    assert _host_problems("x", _record(hosts=["fungi"]), VOCAB)
    assert _host_problems("x", _record(hosts=["any", "e_coli"]), VOCAB)


def test_a_bacterial_group_needs_a_claim_naming_the_organism():
    def rec(label, quote=""):
        return _record(hosts=["bacillus"], functional_claims=[
            {"label": label, "source": {"quote": quote}}])
    assert _host_problems("x", _record(hosts=["bacillus"]), VOCAB)
    assert _host_problems("x", rec("Replicates in Lactobacillus plantarum."), VOCAB)
    assert _host_problems("x", rec("Replicates in Bacillus subtilis."), VOCAB) == []
    assert _host_problems("x", rec("Stable.", "stably inherited in B. subtilis"), VOCAB) == []
    for hid, h in VOCAB.items():
        assert bool(h.get("names")) == (h.get("broader") == "bacteria" and hid != "e_coli"), hid


def test_the_annotation_page_reads_a_bacterial_group_as_bacteria():
    assert annotate_hosts(["e_coli", "pseudomonas", "agrobacterium", "bacteria"]) == ["e_coli", "bacteria"]
    assert annotate_hosts(["mammalian", "bacillus"]) == ["mammalian", "bacteria"]
    assert annotate_hosts(["e_coli"]) == ["e_coli"]
    assert annotate_hosts(["s_cerevisiae"]) == ["s_cerevisiae"]


def test_manifest_and_index_carry_hosts():
    parts = {p["slug"]: p for p in MANIFEST["parts"]}
    for d in read_parts():
        assert parts[d["slug"]]["hosts"] == d.get("hosts", []), d["slug"]
    assert [h["id"] for h in MANIFEST["hosts"]] == list(VOCAB)
    index = build_agent_index(MANIFEST)
    for e in index["parts"]:
        assert e.get("hosts", []) == parts[e["slug"]]["hosts"], e["slug"]
    assert index["hosts"] == MANIFEST["hosts"]


def test_key_assignments():
    hosts = {p["slug"]: set(p["hosts"]) for p in MANIFEST["parts"]}
    assert hosts["CMV"] == {"mammalian"}
    assert {"e_coli", "in_vitro"} <= hosts["PT7"]
    assert hosts["CaMV_35S_promoter"] == {"plants"}
    assert hosts["TEF1"] == {"s_cerevisiae"}
    assert hosts["ColE1"] == {"e_coli"}
    assert hosts["pVS1_oriV"] == {"pseudomonas", "agrobacterium", "bacteria"}
    assert hosts["pBS72_ori"] == {"bacillus"}
    assert "any" in hosts["SaCas9"]                     # where a gene comes from is not a host
    assert hosts["Kozak_sequence"] == {"mammalian"}
    assert "bacteria" in hosts["Shine-Dalgarno_sequence"]
    assert hosts["FLAG"] == {"any"}


def test_site_facet_counts_include_narrower_values():
    facet = {h["id"]: h["total"] for h in hosts_list(MANIFEST)}
    bacterial = {h for h, v in VOCAB.items() if h == "bacteria" or v["broader"] == "bacteria"}
    in_bacteria = sum(bool(bacterial & set(p["hosts"])) for p in MANIFEST["parts"])
    assert facet["bacteria"] == in_bacteria
    assert facet["e_coli"] == sum("e_coli" in p["hosts"] for p in MANIFEST["parts"])
