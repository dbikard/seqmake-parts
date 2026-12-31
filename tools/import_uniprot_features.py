#!/usr/bin/env python3
"""Import protein features (domains, active/binding sites, signal peptides) from
UniProt into the canonical part JSON as a cached ``uniprot_features`` layer.

Protein parts defer their biology to UniProt (see AUTHORING.md): instead of
hand-authoring residue annotations, we cache a *projection* of UniProt's curated
features, with provenance, and bake them into the generated ``.gb`` so GenBank
consumers (e.g. seqmake plasmid annotation) get authoritative, attributed
features. Re-run this when UniProt updates; the result is a reviewable git diff.

Network: needs egress to ``rest.uniprot.org``. Run it where that is allowed;
the catalog build itself stays offline (it reads the committed cache).

Usage:
    python tools/import_uniprot_features.py            # all protein parts
    python tools/import_uniprot_features.py bla CmR    # specific slugs
    python tools/import_uniprot_features.py --allow-normalize CmR
        # also let a close variant with no exact UniProt match be replaced by the
        # entry's canonical residues (never done without this flag)
    python tools/import_uniprot_features.py --refresh
        # read the marks of every linked part again; no sequence or accession changes
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import re
import sys
import urllib.request
from pathlib import Path

from Bio.Align import PairwiseAligner
from Bio.SeqUtils.CheckSum import crc64

sys.path.insert(0, str(Path(__file__).resolve().parent))
from env import http_headers  # noqa: E402
from residue_numbering import published  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent

# UniProt feature type -> (GenBank feature type, SO accession or None). Only the
# types useful for annotation are imported; the rest (e.g. Chain, Region) are
# skipped to keep the part focused.
_TYPE_MAP: dict[str, tuple[str, str | None]] = {
    "Domain": ("protein_domain", "SO:0000417"),
    "Active site": ("misc_feature", "SO:0000110"),
    "Binding site": ("binding", "SO:0000409"),
    "Metal binding": ("binding", "SO:0000409"),
    "Signal": ("sig_peptide", "SO:0000418"),
    "Transit peptide": ("transit_peptide", "SO:0000725"),
    "Propeptide": ("propeptide", "SO:0001062"),
    "Site": ("misc_feature", "SO:0000110"),
    "Modified residue": ("modified_residue", "SO:0001089"),
    "Disulfide bond": ("disulfide_bond", "SO:0001088"),
    "Motif": ("protein_domain", "SO:0000417"),
    "Zinc finger": ("protein_domain", "SO:0000417"),
    "DNA binding": ("protein_domain", "SO:0000417"),
    "Region": ("protein_domain", "SO:0000417"),
}

# UniProt's "Region" holds the named domains of a protein (RuvC-I, Hinge) and also what a stretch was seen to do
# or is made of ("Interaction with host USP7", "Disordered"). Only the first is a thing to mark.
_NAMED_REGION = re.compile(
    r"\b(domain|lobe|helix|hinge|wedge region|RuvC-I+|WED-I+|REC\d|PI|ARM|repeat|CH\d|CPD|[NC]\d|heptad|fusion peptide|linker|maturase)\b", re.I)
_NOT_A_NAME = re.compile(
    r"^(disordered|binds|binding (of|to)|interacti|important|required|necessary|essential|sufficient|not |might|putative|immunodominant"
    r"|acidic|mediates)|interacts with", re.I)

# Limits taken from the paper that describes them, for proteins whose entry has none, or a mixture that overlaps.
_CURATED = json.loads((ROOT / "schema" / "protein_domains.json").read_text(encoding="utf-8"))
# What "substrate" is, for the enzymes whose entry leaves one answer.
_SUBSTRATES = json.loads((ROOT / "schema" / "protein_substrates.json").read_text(encoding="utf-8"))


def _get_json(url: str) -> dict:
    req = urllib.request.Request(url, headers=http_headers())
    with urllib.request.urlopen(req, timeout=60) as r:  # noqa: S310
        return json.loads(r.read().decode("utf-8"))


def _fetch(accession: str) -> dict:
    return _get_json(f"https://rest.uniprot.org/uniprotkb/{accession}.json")


def parse_uniparc(data: dict, seq: str) -> list[str]:
    """From a UniParc search response, the UniParc ids (UPI...) whose sequence is
    EXACTLY ``seq``. Pure / testable.

    The search response no longer carries each entry's cross-references; they
    are served per entry by ``/uniparc/<UPI>/databases`` (see
    ``parse_uniparc_databases``). A hit without a ``uniParcId`` is a response
    shape this code does not know, so it raises rather than silently finding
    nothing -- an empty answer here makes the importer fall back to normalizing
    the part to the assigned entry's residues."""
    out: list[str] = []
    for r in data.get("results", []):
        if (r.get("sequence") or {}).get("value") != seq:   # guard checksum collisions
            continue
        upi = r.get("uniParcId")
        if not upi:
            raise ValueError("UniParc search hit without a uniParcId: "
                             "the response shape changed")
        if upi not in out:
            out.append(upi)
    return out


def parse_uniparc_databases(data: dict) -> list[tuple[str, bool, str]]:
    """From a ``/uniparc/<UPI>/databases`` response, the active UniProtKB
    accessions as ``(accession, reviewed, created)``. Pure / testable."""
    out: list[tuple[str, bool, str]] = []
    seen: set[str] = set()
    for x in data.get("results", []):
        db, acc = x.get("database", ""), x.get("id", "")
        if x.get("active") and db.startswith("UniProtKB") and acc and acc not in seen:
            seen.add(acc)
            out.append((acc, "Swiss-Prot" in db, x.get("created") or ""))
    out.sort(key=_accession_order)
    return out


def _accession_order(hit: tuple[str, bool, str]) -> tuple:
    """Reviewed first, then the oldest entry (the one most likely made from the
    primary deposit), then by accession; an entry with no date sorts last."""
    acc, reviewed, created = hit
    return (not reviewed, created or "9999", acc)


def _next_link(link_header: str | None) -> str | None:
    """The rel="next" URL of a UniProt REST ``Link`` header, if any."""
    for part in (link_header or "").split(","):
        if 'rel="next"' in part:
            return part[part.index("<") + 1:part.index(">")]
    return None


def _get_json_pages(url: str) -> list[dict]:
    pages = []
    while url:
        req = urllib.request.Request(url, headers=http_headers())
        with urllib.request.urlopen(req, timeout=60) as r:  # noqa: S310
            pages.append(json.loads(r.read().decode("utf-8")))
            url = _next_link(r.headers.get("Link"))
    return pages


def uniparc_exact_accessions(seq: str) -> list[tuple[str, bool]]:
    """Active UniProtKB accessions whose sequence is exactly ``seq`` (via UniParc,
    keyed on the CRC64 checksum). Empty if none -- network step."""
    checksum = crc64(seq).removeprefix("CRC-")
    url = ("https://rest.uniprot.org/uniparc/search?"
           f"query=checksum:{checksum}&format=json&size=50")
    out: list[tuple[str, bool]] = []
    for upi in parse_uniparc(_get_json(url), seq):
        dbs = ("https://rest.uniprot.org/uniparc/" + upi + "/databases?format=json"
               "&dbTypes=UniProtKB/Swiss-Prot,UniProtKB/TrEMBL&active=true&size=500")
        for page in _get_json_pages(dbs):
            out.extend(h for h in parse_uniparc_databases(page) if h not in out)
    out.sort(key=_accession_order)
    return [(acc, reviewed) for acc, reviewed, _ in out]


def _set_accession(data: dict, new_acc: str) -> None:
    """Replace the part's UniProt db_xref on the main feature with ``new_acc``."""
    main = next(f for f in data["features"] if "parent" not in f["qualifiers"])
    xrefs = main["qualifiers"].get("db_xref", [])
    main["qualifiers"]["db_xref"] = [x for x in xrefs if not x.startswith("UniProt:")] + \
        [f"UniProt:{new_acc}"]


# Features that mark residues, not regions: a protein has many of each, so the name says which residue.
_RESIDUE_TYPES = {"Active site", "Binding site", "Site", "Modified residue", "Disulfide bond"}


def residue_label(label: str, uniprot_type: str, start: int, end: int, seq: str, number=lambda residue: residue) -> str:
    """``label`` with the residue of the part it marks: 'Binding site (N195)', 'Binding site (195-198)',
    'Disulfide bond (C33-C36)'. ``start``/``end`` are 0-based, end-exclusive; ``number`` turns a position in the part
    into the number its family uses."""
    if uniprot_type not in _RESIDUE_TYPES or not 0 <= start < end <= len(seq):
        return label
    first, last = f"{seq[start]}{number(start + 1)}", f"{seq[end - 1]}{number(end)}"
    if end - start == 1:
        where = first
    else:
        where = f"{first}-{last}" if uniprot_type == "Disulfide bond" else f"{number(start + 1)}-{number(end)}"
    return label if label.endswith(f"({where})") else f"{label} ({where})"


def lost_residue(feature: dict, variants: list | None) -> bool:
    """True when the part replaced a residue this feature marks: dCas9 has no active site at A10, whatever
    UniProt says of D10 in Cas9."""
    if feature["uniprot_type"] not in _RESIDUE_TYPES | {"Motif"}:
        return False
    marked = (feature["start"], feature["end"] - 1) if feature["uniprot_type"] == "Disulfide bond" \
        else range(feature["start"], feature["end"])
    return any(v["pos"] - 1 in marked for v in variants or [])


def _ligand(uf: dict) -> str:
    """What a binding site binds, as a bench scientist writes it: "Mg2+", "ATP"; "" when the entry does not say."""
    name = str((uf.get("ligand") or {}).get("name") or "").strip()
    return re.sub(r"\((\d?[+-])\)", r"\1", name)


def _label(uf: dict) -> str:
    t = uf.get("type", "feature")
    desc = (uf.get("description") or "").strip()
    if uf.get("type") in ("Domain", "Region") and desc:
        return desc
    if uf.get("type") == "DNA binding" and desc:
        if m := re.fullmatch(r"(?:(PAM)-binding on )?target DNA", desc, re.I):
            return "Binds PAM on target DNA" if m[1] else "Binds target DNA"
        return "Helix-turn-helix DNA-binding motif" if desc == "H-T-H motif" else f"{desc} DNA-binding domain"
    if uf.get("type") == "Binding site" and (name := _ligand(uf)):
        return f"Binds {name}"
    return f"{t}: {desc}" if desc else t


def _only_substrate(uf: dict) -> bool:
    """True when the entry says that a residue binds the substrate, and not what that is."""
    return (uf.get("type") == "Binding site" and _ligand(uf).lower() == "substrate") or (
        uf.get("type") == "Site" and (uf.get("description") or "").strip().lower() == "substrate binding")


def features_from_uniprot(entry: dict) -> list[dict]:
    """The entry's features worth marking. A domain that is nearly the whole protein is left out: it marks
    nothing within it, and on a map it would stand beside the part's own name."""
    out = []
    substrate = (_SUBSTRATES.get(entry.get("primaryAccession") or "") or {}).get("name")
    whole = 0.85 * len((entry.get("sequence") or {}).get("value", ""))
    for uf in entry.get("features", []):
        mapped = _TYPE_MAP.get(uf.get("type"))
        if not mapped:
            continue
        loc = uf.get("location", {})
        b = (loc.get("start") or {}).get("value")
        e = (loc.get("end") or {}).get("value")
        if b is None or e is None:
            continue
        if uf.get("type") == "Domain" and 0 < whole <= int(e) - int(b) + 1:
            continue
        what = str(uf.get("description") or "")
        if uf.get("type") == "Region" and (_NOT_A_NAME.search(what) or not _NAMED_REGION.search(what)):
            continue
        gb_type, so = mapped
        label = _label(uf)
        if _only_substrate(uf):
            if not substrate:
                continue
            label = f"Binds {substrate}"
        # a residue that holds two ions of a kind is one mark
        if any((x["start"], x["end"], x["label"]) == (int(b) - 1, int(e), label) for x in out):
            continue
        out.append({
            "type": gb_type,
            "start": int(b) - 1,          # UniProt 1-based inclusive -> 0-based
            "end": int(e),                # -> end-exclusive
            "label": label,
            "so_term": so,
            "description": (uf.get("description") or "").strip(),
            "uniprot_type": uf.get("type"),
        })
    return curated(entry.get("primaryAccession"), out)


def curated(accession: str | None, feats: list[dict]) -> list[dict]:
    """``feats`` with the domains and catalytic residues of ``schema/protein_domains.json`` in place of the entry's
    own, for a protein listed there."""
    c = _CURATED.get(accession or "")
    if not c:
        return feats
    group = {name: g for g, names in c.get("groups", {}).items() for name in names}
    if "domains" not in c:
        named = [{**f, "label": c.get("rename", {}).get(f["label"], f["label"])} for f in feats]
        return [{**f, "domain_group": group[f["label"]]} if f["label"] in group else f for f in named]
    replaced = {"Domain", "Region", "Active site", "Binding site", "Motif", "Site"}
    out = [f for f in feats if f["uniprot_type"] not in replaced or f["description"] in c["keep"]]
    for name, first, last in c["domains"]:
        out.append({"type": "protein_domain", "start": first - 1, "end": last, "label": name, "so_term": "SO:0000417",
                    "description": name, "uniprot_type": "Domain", "source": c["source"],
                    **({"domain_group": group[name]} if name in group else {})})
    for name, at in c["sites"]:
        out.append({"type": "misc_feature", "start": at - 1, "end": at, "label": name, "so_term": "SO:0000110",
                    "description": name, "uniprot_type": "Active site", "source": c["source"]})
    return sorted(out, key=lambda f: (f["start"], -f["end"]))


def refresh_part(path: Path, entry: dict) -> str:
    """The marks read again from ``entry``, for a part already linked to it. Nothing else of the part changes: an entry
    whose sequence is no longer the one the part was compared with is reported and left alone."""
    data = json.loads(path.read_text(encoding="utf-8"))
    link, seq, up = data["uniprot_import"], data["sequence"], (entry.get("sequence") or {}).get("value", "")
    diffs = {i + 1 for i, (a, b) in enumerate(zip(seq, up)) if a != b}
    if link.get("status") == "fragment":
        same = fragment_offset(seq, up) == link["offset"]
    else:
        same = len(seq) == len(up) and diffs == {v["pos"] for v in link.get("variants") or []}
    if not same:
        return "LEFT ALONE: the entry's sequence is not the one this part was compared with"
    feats = _marks(data, entry, link)
    if feats == data.get("uniprot_features"):
        return "unchanged"
    data["uniprot_features"] = feats
    link["fetched"] = _dt.date.today().isoformat()
    link["uniprot_entry_version"] = entry.get("entryAudit", {}).get("entryVersion")
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return f"{len(feats)} marks"


def _marks(data: dict, entry: dict, link: dict) -> list[dict]:
    """The entry's marks that hold for this part, each naming its residue."""
    feats = [f for f in features_from_uniprot(entry) if not lost_residue(f, link.get("variants"))]
    number = lambda residue: published(data, residue) or residue  # noqa: E731 - as papers count, where the part says how
    if link.get("status") == "fragment":
        # a piece of the protein: keep the marks that lie whole inside it, named by the residues of the full protein
        cut = int(link["offset"])
        feats = [{**f, "start": f["start"] - cut, "end": f["end"] - cut} for f in feats
                 if f["start"] >= cut and f["end"] <= cut + len(data["sequence"])
                 and f["end"] - f["start"] < 0.85 * len(data["sequence"])]   # as above: not the whole part again
        number = lambda residue: published(data, residue) or residue + cut  # noqa: E731
    for f in feats:
        f["label"] = residue_label(f["label"], f["uniprot_type"], f["start"], f["end"], data["sequence"], number)
    return feats


def _accession(data: dict) -> str | None:
    main = next((f for f in data["features"] if "parent" not in f["qualifiers"]), None)
    if not main:
        return None
    for x in main["qualifiers"].get("db_xref", []):
        if x.startswith("UniProt:"):
            return x.split(":", 1)[1]
    return None


_ALIGNER = None


def _aligned_identity(a: str, b: str) -> float:
    """Global-alignment percent identity over aligned (ungapped) columns -- the
    signal that tells a real protein (variant/isoform, high identity) from a wrong
    accession (a different protein, low identity)."""
    global _ALIGNER
    if _ALIGNER is None:
        al = PairwiseAligner()
        al.mode = "global"
        al.match_score, al.mismatch_score = 1, 0
        al.open_gap_score, al.extend_gap_score = -1, -0.5
        _ALIGNER = al
    aln = _ALIGNER.align(a, b)[0]
    matches = cols = 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for x, y in zip(a[a0:a1], b[b0:b1]):
            cols += 1
            matches += (x == y)
    return matches / cols if cols else 0.0


# Identity bands used to classify a part sequence against its UniProt accession.
_VARIANT_ID = 0.90   # >= this and same length -> SNP variant (coords valid -> import)
_SAME_PROTEIN_ID = 0.90  # >= this with a length change -> same protein, different form
_WRONG_ACC_ID = 0.60     # < this -> almost certainly the WRONG accession


def fragment_offset(part: str, up: str) -> int | None:
    """How many residues of the entry come before the part, when the part is an exact piece of it and fits in one
    place only. None otherwise: positions of any other piece could be wrong."""
    at = up.find(part) if 0 < len(part) < len(up) else -1
    return at if at >= 0 and up.find(part, at + 1) < 0 else None


def classify_sequences(part: str, up: str) -> dict:
    """Classify a part sequence against UniProt's canonical and, crucially,
    distinguish a few-SNP *variant* from a *wrong accession*. Pure / testable.

    Statuses:
      match          identical.
      variant        same length, high identity -> a handful of SNPs; coordinates
                     stay valid, so features are imported and the SNPs recorded.
      length_variant high identity but a length change (isoform/fragment): the
                     same protein, but coordinates shift -> not imported.
      divergent      moderate identity: a distant allele/homolog -> review.
      wrong_accession low identity: a different protein -> the accession is wrong.
    """
    if not up:
        return {"status": "wrong_accession", "identity": 0.0,
                "note": "UniProt returned no sequence"}
    if part == up:
        return {"status": "match", "identity": 1.0}
    same_len = len(part) == len(up)
    if same_len:
        diffs = [{"pos": i + 1, "part": part[i], "uniprot": up[i]}
                 for i in range(len(part)) if part[i] != up[i]]
        ident = 1 - len(diffs) / len(part)
        tol = max(3, math.ceil(0.02 * len(part)))   # a handful of SNPs
        if len(diffs) <= tol or ident >= _VARIANT_ID:
            return {"status": "variant", "identity": round(ident, 4),
                    "variants": diffs}
        if ident >= _WRONG_ACC_ID:
            return {"status": "divergent", "identity": round(ident, 4),
                    "n_substitutions": len(diffs)}
        return {"status": "wrong_accession", "identity": round(ident, 4),
                "n_substitutions": len(diffs)}
    # Length differs -> align to measure identity (tells isoform from wrong ID).
    ident = _aligned_identity(part, up)
    base = {"identity": round(ident, 4),
            "part_len": len(part), "uniprot_len": len(up)}
    if ident >= _SAME_PROTEIN_ID:
        return {"status": "length_variant", **base}
    if ident >= _WRONG_ACC_ID:
        return {"status": "divergent", **base}
    return {"status": "wrong_accession", **base}


def variant_disposition(data: dict, allow_normalize: bool = False) -> str:
    """For a close-variant part with no exact UniProt match: 'keep' it when it
    declares a variant_rationale (an intentional/functional variant like dCas9);
    'normalize' it to the UniProt canonical sequence only when the caller passed
    ``allow_normalize``; else 'report' -- keep the sequence, import the features
    (same length, so coordinates hold) and flag the substitutions for review.
    A part's sequence is an annotation decision: the importer never changes it
    unless asked."""
    if (data.get("variant_rationale") or "").strip():
        return "keep"
    return "normalize" if allow_normalize else "report"


def import_part(path: Path, allow_normalize: bool = False) -> str:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["molecule_type"] != "protein":
        return "skip (not protein)"
    acc = _accession(data)
    if not acc and (key := f"part:{data['slug']}") in _CURATED:     # no entry (any more): the limits of the paper alone
        data["uniprot_features"] = _marks(data, {"primaryAccession": key}, {})
        path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return f"imported {len(data['uniprot_features'])} features [from the paper alone]"
    if not acc:
        return "skip (no UniProt accession)"
    entry = _fetch(acc)
    up_seq = (entry.get("sequence") or {}).get("value", "")
    seq = data["sequence"]
    cmp = classify_sequences(seq, up_seq)
    today = _dt.date.today().isoformat()

    def do_import(entry2: dict, prov: dict, result: str) -> str:
        feats = data["uniprot_features"] = _marks(data, entry2, prov)
        data["uniprot_import"] = {"fetched": today, **prov}
        path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return f"imported {len(feats)} features [{result}]"

    # 1) Exact match to the assigned accession.
    if cmp["status"] == "match":
        return do_import(entry, {"accession": f"UniProt:{acc}", "status": "match",
                                 "identity": 1.0, "sequence_match": True,
                                 "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion")},
                         "match")

    # 1b) An exact piece of the assigned protein: its marks, moved to where the piece starts.
    offset = fragment_offset(seq, up_seq)
    if offset is not None:
        return do_import(entry, {"accession": f"UniProt:{acc}", "status": "fragment", "identity": 1.0,
                                 "sequence_match": False, "offset": offset, "part_len": len(seq),
                                 "uniprot_len": len(up_seq),
                                 "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion")},
                         f"residues {offset + 1}-{offset + len(seq)} of {len(up_seq)}")

    # 2) Intentional variant (declared) -> keep, import the reference's features.
    rationale = (data.get("variant_rationale") or "").strip()
    if cmp["status"] == "variant" and rationale:
        return do_import(entry, {"accession": f"UniProt:{acc}", "status": "variant",
                                 "identity": cmp["identity"], "sequence_match": False,
                                 "variants": cmp["variants"], "variant_rationale": rationale,
                                 "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion")},
                         f"variant KEPT ({len(cmp['variants'])} SNP(s), "
                         f"{cmp['identity']*100:.1f}% id) -- {rationale[:50]}")

    # 3) Not exact & not intentional: is the sequence an EXACT match to a DIFFERENT
    #    UniProt accession? If so the part is a real protein under that ID -> re-point
    #    to it (don't overwrite the sequence).
    hits = [h for h in uniparc_exact_accessions(seq) if h[0] != acc]
    if hits:
        new_acc, reviewed = hits[0]
        entry2 = _fetch(new_acc)
        _set_accession(data, new_acc)
        tag = "" if reviewed else ", TrEMBL"
        return do_import(entry2, {"accession": f"UniProt:{new_acc}", "status": "reaccessioned",
                                  "identity": 1.0, "sequence_match": True,
                                  "previous_accession": f"UniProt:{acc}", "reviewed": reviewed,
                                  "uniprot_entry_version": entry2.get("entryAudit", {}).get("entryVersion")},
                         f"RE-ACCESSIONED {acc} -> {new_acc} (exact UniProt match{tag})")

    # 4a) No exact match anywhere, but a close same-length variant: keep the
    #     sequence and flag it, unless the caller asked to normalize.
    if cmp["status"] == "variant" and variant_disposition(data, allow_normalize) == "report":
        return do_import(entry, {"accession": f"UniProt:{acc}", "status": "variant_unreviewed",
                                 "identity": cmp["identity"], "sequence_match": False,
                                 "variants": cmp["variants"],
                                 "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion")},
                         f"VARIANT (not normalized) vs {acc}: {len(cmp['variants'])} "
                         f"substitution(s), {cmp['identity']*100:.1f}% id, sequence kept; "
                         "set variant_rationale to keep it as intentional, or rerun with "
                         "--allow-normalize to replace it")
    if cmp["status"] == "variant":
        data["sequence"] = up_seq
        return do_import(entry, {"accession": f"UniProt:{acc}", "status": "normalized_to_canonical",
                                 "identity": cmp["identity"], "sequence_match": True,
                                 "normalized_substitutions": cmp["variants"],
                                 "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion")},
                         f"normalized to canonical (no exact match; replaced "
                         f"{len(cmp['variants'])} residue(s))")

    # 4b) No exact match and not a close variant -> record the finding, don't import.
    data.pop("uniprot_features", None)
    prov = {"accession": f"UniProt:{acc}", "fetched": today,
            "uniprot_entry_version": entry.get("entryAudit", {}).get("entryVersion"), **cmp}
    data["uniprot_import"] = prov
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    idpct = f"{cmp['identity']*100:.1f}% id"
    if cmp["status"] == "wrong_accession":
        return (f"WRONG-ACCESSION {acc}: only {idpct}, no exact match anywhere in "
                "UniProt -- likely the wrong ID; recorded, not imported")
    if cmp["status"] == "length_variant":
        return (f"LENGTH-VARIANT vs {acc}: same protein, different length "
                f"({cmp['part_len']} vs {cmp['uniprot_len']} aa, {idpct}) "
                "-- recorded, not imported")
    return (f"DIVERGENT from {acc}: {idpct}, no exact match "
            "-- review; recorded, not imported")


def main() -> None:
    args = sys.argv[1:]
    if "-h" in args or "--help" in args:
        print(__doc__)
        return
    unknown = [a for a in args if a.startswith("-") and a not in ("--allow-normalize", "--refresh")]
    if unknown:
        sys.exit(f"unknown option(s): {' '.join(unknown)} (see --help)")
    allow_normalize = "--allow-normalize" in args
    slugs = {a for a in args if not a.startswith("-")}
    paths = []
    for d in (ROOT / "parts" / "validated", ROOT / "parts" / "candidate"):
        for jf in sorted(d.glob("*.json")):
            if not slugs or jf.stem in slugs:
                paths.append(jf)
    missing = slugs - {p.stem for p in paths}
    if missing:
        sys.exit(f"no such part(s): {', '.join(sorted(missing))}")
    if "--refresh" in args:
        linked = {}
        for jf in paths:
            d = json.loads(jf.read_text(encoding="utf-8"))
            if d.get("uniprot_features") is not None and d.get("uniprot_import"):
                linked.setdefault(d["uniprot_import"]["accession"].split(":", 1)[1], []).append(jf)
        accs = sorted(linked)
        for i in range(0, len(accs), 50):
            for entry in _get_json("https://rest.uniprot.org/uniprotkb/accessions?format=json&size=100&accessions="
                                   + ",".join(accs[i:i + 50]))["results"]:
                for jf in linked.pop(entry["primaryAccession"], []):
                    print(f"{jf.stem:18s} {refresh_part(jf, entry)}")
        for acc, them in linked.items():
            print(f"{acc}: no such entry any more ({', '.join(p.stem for p in them)})")
        return
    counts = {"imported": 0, "normalized": 0, "variant_kept": 0, "variant_unreviewed": 0,
              "reaccessioned": 0,
              "length_variant": 0, "divergent": 0, "wrong_accession": 0, "error": 0}
    wrong: list[str] = []
    for jf in paths:
        try:
            msg = import_part(jf, allow_normalize=allow_normalize)
        except Exception as exc:  # noqa: BLE001 - report and continue
            msg = f"ERROR: {exc}"
        if msg.startswith("imported"):
            counts["imported"] += 1
            if "normalized to canonical" in msg:
                counts["normalized"] += 1
            elif "variant KEPT" in msg:
                counts["variant_kept"] += 1
            elif "RE-ACCESSIONED" in msg:
                counts["reaccessioned"] += 1
            elif "VARIANT (not normalized)" in msg:
                counts["variant_unreviewed"] += 1
        elif msg.startswith("WRONG-ACCESSION"):
            counts["wrong_accession"] += 1
            wrong.append(jf.stem)
        elif msg.startswith("LENGTH-VARIANT"):
            counts["length_variant"] += 1
        elif msg.startswith("DIVERGENT"):
            counts["divergent"] += 1
        elif msg.startswith("ERROR"):
            counts["error"] += 1
        if not msg.startswith("skip"):
            print(f"{jf.stem:18s} {msg}")
    print(f"\ndone -- imported {counts['imported']} "
          f"(normalized {counts['normalized']}, variant-kept {counts['variant_kept']}, "
          f"variant-unreviewed {counts['variant_unreviewed']}, "
          f"re-accessioned {counts['reaccessioned']}), "
          f"length-variant {counts['length_variant']}, divergent {counts['divergent']}, "
          f"WRONG-ACCESSION {counts['wrong_accession']}, errors {counts['error']}.")
    if wrong:
        print("::warning::Likely WRONG UniProt accession (different protein) for: "
              + ", ".join(wrong))
    # Fail only on fetch/HTTP errors with nothing imported (e.g. no network), so a
    # refresh doesn't commit an empty/broken result. Variants, length-variants,
    # divergent and wrong-accession are recorded findings, surfaced not fatal.
    if counts["imported"] == 0 and counts["error"] > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
