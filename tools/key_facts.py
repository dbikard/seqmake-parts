#!/usr/bin/env python3
"""The facts a part is chosen by, in one fixed form each.

Most claims are a sentence with its source. For the few facts people compare between
parts (copy number, inducer, excitation and emission), ``value`` has a fixed form,
written as a small JSON Schema under ``value`` in ``schema/claim_types.json``.
Inducers are named as in ``schema/substances.json``, which holds their ChEBI numbers.

Claims written before a form was set are listed in ``schema/claims_to_convert.json``.
The list may only get shorter: a claim that fits must leave it, and no new one may join.

    python tools/key_facts.py        # what is still to convert
"""
from __future__ import annotations

import functools
import json
import re
import sys
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parent.parent
TYPES = ROOT / "schema" / "claim_types.json"
SUBSTANCES = ROOT / "schema" / "substances.json"
WAITING = ROOT / "schema" / "claims_to_convert.json"
OBO = "http://purl.obolibrary.org/obo/"
_N = r"(\d[\d,]*(?:\.\d+)?)"


@functools.lru_cache(maxsize=None)
def forms() -> dict[str, Draft202012Validator]:
    """Claim type -> validator of its ``value``, for the types that have a fixed form."""
    types = json.loads(TYPES.read_text(encoding="utf-8"))["claim_types"]
    return {t: Draft202012Validator(d["value"]) for t, d in types.items() if d.get("value")}


@functools.lru_cache(maxsize=None)
def _vocabulary() -> dict:
    return json.loads(SUBSTANCES.read_text(encoding="utf-8"))


@functools.lru_cache(maxsize=None)
def _by_name() -> dict[str, str]:
    out = {}
    for label, s in _vocabulary()["substances"].items():
        for n in (label, *s["names"]):
            out[n.casefold()] = label
    return out


def as_list(x) -> list:
    return x if isinstance(x, list) else [x] if x else []


def substance(name: str) -> str | None:
    """The one name we use for a substance, from any name it is known by."""
    return _by_name().get(str(name).casefold())


def substance_iri(name: str) -> str | None:
    """The ChEBI address of a substance, None when it is unknown or ChEBI has no entry."""
    label = substance(name)
    chebi = _vocabulary()["substances"][label]["chebi"] if label else None
    return OBO + chebi.replace(":", "_") if chebi else None


def selected_with(marker: str) -> list[str]:
    """The substances a resistance (a part's ``marker``) is selected with."""
    return [label for label, s in _vocabulary()["substances"].items() if marker in s.get("marker", [])]


def copies(text: str) -> tuple[float, float] | None:
    """The lowest and highest copy number in a source's own words: '21 ± 2' -> (21, 21),
    '40 to 300' -> (40, 300). None when the text gives several measurements ('15 or 250')."""
    num = lambda x: float(x.replace(",", ""))  # noqa: E731
    text = re.sub(r"^about ", "", str(text).strip())
    if m := re.fullmatch(_N + r"(?: ± " + _N + ")?", text):
        return num(m[1]), num(m[1])
    if m := re.fullmatch(_N + r"(?:-|–| to )" + _N, text):
        return num(m[1]), num(m[2])
    return None


def misfits(claim: dict) -> list[str]:
    """What keeps a claim's value from the fixed form of its type."""
    form = forms().get(claim.get("type"))
    if not form:
        return []
    value = claim.get("value") or {}
    out = [e.message for e in form.iter_errors(value)]
    if claim["type"] == "inducer":
        for name in as_list(value.get("inducer")):
            if name not in _vocabulary()["substances"] and name not in _vocabulary()["signals"]:
                known = substance(name)
                out.append(f"inducer {name!r} " + (f"is called {known!r} here" if known else "is not in schema/substances.json"))
    return out


def waiting() -> set[str]:
    return set(json.loads(WAITING.read_text(encoding="utf-8"))["claims"])


def problems(name: str, part: dict, old: set[str]) -> list[str]:
    out = []
    for c in part.get("functional_claims") or []:
        key, wrong = f"{part.get('slug')}/{c.get('id')}", misfits(c)
        if wrong and key not in old:
            out.append(f"{name}: the value of claim {c.get('id')!r} does not have the form of {c['type']!r} "
                       f"(schema/claim_types.json): {'; '.join(wrong)}")
        elif key in old and not wrong:
            out.append(f"{name}: claim {c.get('id')!r} now has the right form; take it out of schema/claims_to_convert.json")
    return out


def main() -> int:
    old, seen = waiting(), set()
    for f in sorted((ROOT / "parts").glob("*/*.json")):
        part = json.loads(f.read_text(encoding="utf-8"))
        for c in part.get("functional_claims") or []:
            if wrong := misfits(c):
                key = f"{part['slug']}/{c['id']}"
                seen.add(key)
                print(f"{'waiting' if key in old else 'WRONG  '} {key} ({c['type']}): {'; '.join(wrong)}")
    print(f"{len(seen)} to convert")
    return 1 if seen - old else 0


if __name__ == "__main__":
    sys.exit(main())
