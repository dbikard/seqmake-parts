#!/usr/bin/env python3
"""Find the deposits that hold parts' exact sequences, in batch -- proposal-only.

The single-part tools (``source_finder.py``, ``blast.py``) date-bracket their
BLAST with an Entrez filter, which can sit in NCBI's queue for hours. This runs
the loop that worked in practice on many parts at once and writes a report a
curator decides from:

* **DNA parts** -- one multi-query megablast vs ``nt`` (no Entrez filter; parts
  under 28 bp go in a separate short-query blastn), full-length 100% hits ranked
  by deposit date; for a part named like an iGEM part (``BBa_*``, ``J231nn``),
  the registry record too.
* **Protein parts** -- the exact UniProt entries (UniParc), then the oldest
  nucleotide deposit behind them (their EMBL cross-references), and, for a
  fluorescent protein, the FPbase entry of the same name.
* For the deposit it proposes, the record's own references, each PMID checked
  live against PubMed, become the part's reference.

Each part comes out classified: ``exact`` (a deposit holds it), ``near`` (the
closest record differs, with the positions), or ``none``. ``exact`` with a
single deposit, or only in cloning vectors, is flagged: a part a lab carries but
nobody published is a curation question, not a source.

It never writes a part. ``apply`` copies chosen proposals into the part files
(``sequence_source``, ``db_xref``, ``references``); run
``tools/import_uniprot_features.py`` on protein parts and
``tools/verify_sources.py`` afterwards.

Usage::

    python tools/source_batch.py scan --unsourced --out report.json
    python tools/source_batch.py scan --slug J23100 --slug PlacUV5 --out report.json
    python tools/source_batch.py apply report.json --slug J23100 --slug PlacUV5
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
IGEM_NAME = re.compile(r"^(?:BBa_)?(J23\d{3}|[A-Z]\d{4,6})$")
FP_WORDS = re.compile(r"fluorescent|GFP|RFP|YFP|CFP|Cherry|Turquoise|DsRed|FbFP|UnaG", re.I)
VECTOR_WORDS = re.compile(r"vector|plasmid p|synthetic|construct|clone", re.I)


# ---- pure helpers (unit-tested) ---------------------------------------------
def parse_gb_references(gb_head: str) -> list[dict]:
    """The REFERENCE blocks of a GenBank header that carry a PUBMED id, as
    ``{"pmid", "authors", "title", "journal"}``; direct submissions dropped."""
    out = []
    for blk in re.split(r"\nREFERENCE", gb_head)[1:]:
        pm = re.search(r"PUBMED\s+(\d+)", blk)
        title = re.search(r"TITLE\s+(.*?)\n  JOURNAL", blk, re.S)
        if not pm or (title and "Direct Submission" in title.group(1)):
            continue
        auth = re.search(r"AUTHORS\s+(.*?)\n  TITLE", blk, re.S)
        jour = re.search(r"JOURNAL\s+(.*?)(?:\n   PUBMED|\n  \S|\Z)", blk, re.S)
        head = blk.split("\n", 1)[0]
        ranges = [(int(a), int(b)) for a, b in re.findall(r"(\d+) to (\d+)", head)]
        out.append({"pmid": pm.group(1),
                    "authors": " ".join(auth.group(1).split()) if auth else "",
                    "title": " ".join(title.group(1).split()) if title else "",
                    "journal": " ".join(jour.group(1).split()) if jour else "",
                    "ranges": ranges})
    return out


def rank_references(refs: list[dict], start: int | None, end: int | None) -> list[dict]:
    """The record's references, best first: one whose sequenced range covers
    the part's span (the narrowest first, i.e. the paper that sequenced that
    region); else the one whose range overlaps the span most; then the others
    in record order; a "(sites)" reference, which sequenced nothing, last."""
    def key(item):
        i, r = item
        if start is not None and end is not None and r["ranges"]:
            cover = [b - a for a, b in r["ranges"] if a <= start and end <= b]
            if cover:
                return (0, min(cover), i)
            overlap = max(min(b, end) - max(a, start) for a, b in r["ranges"])
            if overlap > 0:
                return (1, -overlap, i)
        return (2 if r["ranges"] else 3, 0, i)
    return [r for _, r in sorted(enumerate(refs), key=key)]


def first_author_surname(authors: str) -> str:
    """'van Wezenbeek PM, Hulsebos TJ' -> 'van Wezenbeek' (PubMed style)."""
    first = authors.split(",")[0].strip()
    parts = first.split()
    return " ".join(parts[:-1]) if len(parts) > 1 else first


def parse_coded_by(gp: str) -> tuple[str, int, int] | None:
    """``(accession, start, end)`` of a GenPept record's /coded_by location."""
    m = re.search(r'/coded_by="(?:complement\()?(?:join\()?([A-Z0-9_.]+):<?(\d+)\.\.>?(\d+)', gp)
    return (m.group(1).split(".")[0], int(m.group(2)), int(m.group(3))) if m else None


def mismatches(qseq: str, hseq: str, qfrom: int) -> list[str]:
    """Differences in a BLAST HSP as ``"<pos><part>><record>"`` in part
    coordinates (1-based); gaps read ``-``."""
    out, pos = [], qfrom
    for q, h in zip(qseq.upper(), hseq.upper()):   # a part may carry lowercase bases
        if q != h:
            out.append(f"{pos}{q}>{h}")
        if q != "-":
            pos += 1
    return out


def classify(n_exact: int, exact_titles: list[str], near: list[dict]) -> tuple[str, list[str]]:
    """``(status, flags)`` for a part: exact / near / none, with the flags a
    curator should see (a single deposit; only cloning vectors)."""
    flags = []
    if n_exact:
        if n_exact == 1:
            flags.append("single-deposit")
        if exact_titles and all(VECTOR_WORDS.search(t) for t in exact_titles):
            flags.append("vectors-only")
        return "exact", flags
    return ("near" if near else "none"), flags


def source_string(acc: str, title: str, loc: str, n: int, unit: str, n_exact: int,
                  ref: dict | None, extra: str = "") -> str:
    """A ``provenance.sequence_source`` sentence in the catalog's shape."""
    who = ""
    if ref:
        first = first_author_surname(ref["authors"]) if ref["authors"] else ""
        year = re.search(r"\b(19|20)\d{2}\b", ref["journal"])
        who = f"; {first} et al. {year.group(0) if year else ''}".rstrip()
    rank = f"; the oldest of {n_exact} exact deposits" if n_exact > 1 else ""
    return f"{acc} ({title}{who}) {loc}, identical over {n} {unit}{rank}.{extra}"


# ---- network ----------------------------------------------------------------
def _get(url: str, params: dict | None = None, *, json_out: bool = False):
    import blast
    r = blast._request("GET", url, params=params, timeout=120, fatal=False)
    time.sleep(blast.NCBI_DELAY)
    if r is None:
        return None
    return r.json() if json_out else r.text


def _eutils(path: str, **params):
    import blast
    return _get(f"{EUTILS}/{path}", blast._ncbi(params), json_out=params.get("retmode") == "json")


def pubmed_reference(pmid: str) -> dict | None:
    """A catalog reference for a PMID, read from PubMed (the check that the
    PMID is real and says what the record claims)."""
    res = _eutils("esummary.fcgi", db="pubmed", id=pmid, retmode="json")
    x = (res or {}).get("result", {}).get(pmid)
    if not x or x.get("error"):
        return None
    doi = next((a["value"] for a in x.get("articleids", []) if a["idtype"] == "doi"), "")
    issue = f"({x['issue']})" if x.get("issue") else ""
    return {"authors": ", ".join(a["name"] for a in x.get("authors", [])),
            "title": x.get("title", ""),
            "journal": f"{x.get('source', '')}. {x.get('pubdate', '')[:4]};"
                       f"{x.get('volume', '')}{issue}:{x.get('pages', '')}",
            "pubmed_id": pmid, "comment": f"doi:{doi}" if doi else ""}


def _gb_header(acc: str) -> str:
    """A nucleotide record's GenBank header, read up to FEATURES (streamed, so a
    genome is not downloaded whole; a sub-range fetch would rewrite every
    reference's base range)."""
    import blast
    import requests
    try:
        with requests.get(f"{EUTILS}/efetch.fcgi", stream=True, timeout=120, headers=blast.HEADERS,
                          params=blast._ncbi({"db": "nuccore", "id": acc, "rettype": "gb",
                                              "retmode": "text"})) as r:
            lines = []
            for line in r.iter_lines(decode_unicode=True):
                if line is None:
                    continue
                if line.startswith("FEATURES"):
                    break
                lines.append(line)
    except requests.RequestException:
        return ""
    finally:
        time.sleep(blast.NCBI_DELAY)
    return "\n".join(lines)


def record_meta(acc: str, start: int | None = None, end: int | None = None) -> dict:
    """Definition and verified references of a nucleotide record, the paper
    that sequenced the part's span first."""
    head = _gb_header(acc)
    dfn = re.search(r"DEFINITION\s+(.*?)\nACCESSION", head, re.S)
    refs = []
    for r in rank_references(parse_gb_references(head), start, end):
        ref = pubmed_reference(r["pmid"])
        if ref:
            refs.append(ref)
        if len(refs) == 2:
            break
    return {"definition": " ".join(dfn.group(1).split()).rstrip(".") if dfn else acc,
            "references": refs}


RIDS: dict[bool, str] = {}   # short? -> an existing RID to re-fetch instead of submitting


def _blast(fasta: str, short: bool) -> dict:
    import blast
    if RIDS.get(short):
        txt = blast._request("GET", blast.BLAST, timeout=600, params={
            "CMD": "Get", "RID": RIDS[short], "FORMAT_TYPE": "JSON2_S"}).text
        return json.loads(txt)
    data = {"CMD": "Put", "PROGRAM": "blastn", "MEGABLAST": "on", "DATABASE": "nt",
            "QUERY": fasta, "HITLIST_SIZE": "1000"}
    if short:
        data.update({"MEGABLAST": "off", "WORD_SIZE": "7", "EXPECT": "1000"})
    r = blast._request("POST", blast.BLAST, data=data, timeout=120)
    rid = re.search(r"^\s*RID = (\S+)", r.text, re.M).group(1)
    print(f"  BLAST RID {rid} ({'short' if short else 'megablast'})", flush=True)
    for _ in range(360):
        time.sleep(30)
        t = blast._request("GET", blast.BLAST, timeout=60,
                           params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid}).text
        st = (re.search(r"Status=(\w+)", t) or [None, "?"])[1]
        if st == "READY":
            break
        if st in ("UNKNOWN", "FAILED"):
            raise RuntimeError(f"BLAST {rid}: {st}")
    txt = blast._request("GET", blast.BLAST, timeout=600,
                         params={"CMD": "Get", "RID": rid, "FORMAT_TYPE": "JSON2_S"}).text
    return json.loads(txt)


def scan_dna(parts: list[dict]) -> dict[str, dict]:
    """BLAST every DNA part (long ones in one megablast, short ones in one
    short-query blastn) and read iGEM for the registry-named ones."""
    import blast
    from verify_sources import _rc, fetch
    out: dict[str, dict] = {}
    for short in (False, True):
        group = [p for p in parts if (len(p["sequence"]) < 28) == short]
        if not group:
            continue
        doc = _blast("".join(f">{p['slug']}\n{p['sequence'].upper()}\n" for p in group), short)
        wanted = {p["slug"] for p in group}
        for rep in doc["BlastOutput2"]:
            s = rep["report"]["results"]["search"]
            slug, qlen = s.get("query_title", ""), int(s.get("query_len", 0))
            if slug not in wanted:   # a re-fetched RID may hold other parts too
                continue
            exact, near = [], []
            for h in s.get("hits", []):
                d = (h.get("description") or [{}])[0]
                hsp = max(h.get("hsps", [{}]), key=lambda x: x.get("identity", 0))
                rec = {"acc": d.get("accession", ""), "title": d.get("title", "")[:120],
                       "from": hsp.get("hit_from"), "to": hsp.get("hit_to"),
                       "strand": hsp.get("hit_strand")}
                # full length, every base identical, no gap (a gap inside a
                # full-length match means the record holds extra bases)
                if (hsp.get("identity") == qlen and hsp.get("align_len", 0) == qlen
                        and not hsp.get("gaps", 0)):
                    exact.append(rec)
                elif len(near) < 3:
                    rec.update(identity=hsp.get("identity"), align_len=hsp.get("align_len"),
                               qfrom=hsp.get("query_from"), qto=hsp.get("query_to"),
                               diffs=mismatches(hsp.get("qseq", ""), hsp.get("hseq", ""),
                                                hsp.get("query_from", 1))[:12])
                    near.append(rec)
            meta = blast._meta([e["acc"] for e in exact[:300]] + [n["acc"] for n in near])
            for e in exact + near:
                e["date"] = meta.get(e["acc"], {}).get("date", "")
            # a natural record (genome, gene) before a cloning vector, then oldest
            exact.sort(key=lambda e: (bool(VECTOR_WORDS.search(e["title"])),
                                      e["date"] or "9999", e["acc"]))
            out[slug] = {"kind": "DNA", "length": qlen, "n_exact": len(exact),
                         "exact": exact[:12], "near": near}
    for p in parts:   # iGEM registry, for parts named like a registry part
        r = out.setdefault(p["slug"], {"kind": "DNA", "length": len(p["sequence"]),
                                       "n_exact": 0, "exact": [], "near": []})
        for name in [p["slug"]] + p["names"]:
            m = IGEM_NAME.match(name.replace(" ", ""))
            if not m:
                continue
            bba = f"BBa_{m.group(1)}"
            rec = fetch("igem", bba)
            seq = p["sequence"].upper()
            if rec and (seq in rec or _rc(seq) in rec):
                r["igem"] = {"part": bba, "identical": rec == seq}
            elif rec:
                r["igem"] = {"part": bba, "identical": False, "length": len(rec)}
            break
    return out


def ipg_oldest(protein_id: str) -> dict | None:
    """The oldest non-patent nucleotide deposit of a protein's NCBI
    identical-protein group (every record coding exactly this protein), with
    its protein id and CDS span."""
    import blast
    tsv = _eutils("efetch.fcgi", db="protein", id=protein_id, rettype="ipg", retmode="text") or ""
    rows = [line.split("\t") for line in tsv.strip().splitlines()[1:]]
    rows = [r for r in rows if len(r) > 6 and r[2] and r[3].isdigit() and r[4].isdigit()]
    if not rows:
        return None
    meta = blast._meta(sorted({r[2] for r in rows})[:2000])
    best = None
    for r in rows:
        m = meta.get(r[2]) or meta.get(r[2].split(".")[0]) or {}
        if "Patent" in m.get("title", ""):
            continue
        cand = (m.get("date") or "9999", r[2], r[6], int(r[3]), int(r[4]), m.get("title", ""))
        if best is None or cand < best:
            best = cand
    if best is None:
        return None
    return {"nuc": best[1].split(".")[0], "protein_id": best[2], "start": best[3],
            "end": best[4], "date": best[0], "title": best[5][:120], "n_records": len(rows)}


def scan_protein(p: dict) -> dict:
    """Exact UniProt entries, the oldest nucleotide deposit behind them, and the
    FPbase entry for a fluorescent protein."""
    from import_uniprot_features import uniparc_exact_accessions
    seq = p["sequence"]
    r: dict = {"kind": "protein", "length": len(seq), "uniprot": [], "deposits": [], "_seq": seq}
    try:
        hits = uniparc_exact_accessions(seq)
    except Exception as exc:  # noqa: BLE001 -- report, keep going
        r["error"] = f"UniParc: {exc}"
        hits = []
    r["uniprot"] = [{"acc": a, "reviewed": rv} for a, rv in hits[:5]]
    deposits = []
    for acc, _ in hits[:3]:
        entry = _get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", json_out=True) or {}
        for x in entry.get("uniProtKBCrossReferences", []):
            if x.get("database") != "EMBL":
                continue
            pid = next((q["value"] for q in x.get("properties", []) if q["key"] == "ProteinId"), "-")
            if pid != "-":
                deposits.append({"nuc": x["id"], "protein_id": pid, "uniprot": acc})
    if deposits:
        import blast
        meta = blast._meta(sorted({d["nuc"] for d in deposits}))
        for d in deposits:
            d["date"] = meta.get(d["nuc"], {}).get("date", "")
            d["title"] = meta.get(d["nuc"], {}).get("title", "")[:120]
        deposits.sort(key=lambda d: (d["date"] or "9999", d["nuc"]))
    r["deposits"] = deposits[:6]
    r["n_exact"] = len(deposits)
    if any(FP_WORDS.search(n) for n in [p["slug"]] + p["names"]):
        for name in [p["slug"]] + p["names"]:
            fp = _get("https://www.fpbase.org/api/proteins/",
                      {"name__iexact": name, "format": "json"}, json_out=True) or []
            if fp:
                e = fp[0]
                r["fpbase"] = {"slug": e["slug"], "name": e["name"], "identical": e.get("seq") == seq,
                               "genbank": e.get("genbank"), "doi": e.get("doi")}
                break
    return r


def load_parts(slugs: list[str], unsourced: bool) -> list[dict]:
    from part_json import is_sourced
    out = []
    for jf in sorted(ROOT.glob("parts/*/*.json")):
        d = json.loads(jf.read_text(encoding="utf-8"))
        if slugs and d["slug"] not in slugs:
            continue
        if unsourced and is_sourced(d):
            continue
        q = d["features"][0]["qualifiers"]
        out.append({"slug": d["slug"], "sequence": d["sequence"], "molecule": d["molecule_type"],
                    "names": q.get("label", []) + q.get("synonym", [])})
    return out


def propose(slug: str, r: dict) -> None:
    """Fill ``r['status']``, ``r['flags']`` and, for an exact part, a
    ``proposal`` (sequence_source, db_xref, references) from the best source."""
    if r["kind"] == "DNA":
        titles = [e["title"] for e in r["exact"]]
        r["status"], r["flags"] = classify(r["n_exact"], titles, r["near"])
        if r["n_exact"] >= 900:
            # BLAST returns at most 1000 hits, score-ranked: with that many exact
            # carriers the oldest deposit may be beyond the list -- choose by hand
            r["flags"].append("capped:oldest-not-guaranteed")
        ig = r.get("igem") or {}
        if ig.get("identical"):
            r["status"] = "exact"
            r["proposal"] = {"sequence_source": f"iGEM Registry of Standard Biological Parts, "
                             f"{ig['part']} (parts.igem.org), identical over {r['length']} bp",
                             "db_xref": [], "references": []}
            return
        if r["status"] != "exact":
            return
        best = r["exact"][0]
        a, b = best["from"], best["to"]
        meta = record_meta(best["acc"], min(a, b), max(a, b))
        loc = f"{a}..{b}" if best.get("strand") != "Minus" else f"{b}..{a}, reverse strand"
        ref = meta["references"][0] if meta["references"] else None
        r["proposal"] = {
            "sequence_source": source_string(best["acc"], meta["definition"], loc, r["length"],
                                             "bp", r["n_exact"], ref),
            "db_xref": [f"GenBank:{best['acc']}"], "references": meta["references"][:1]}
        return
    r["status"], r["flags"] = classify(r["n_exact"], [d["title"] for d in r["deposits"]], [])
    fp = r.get("fpbase") or {}
    if fp and not fp.get("identical"):
        r["flags"].append(f"differs-from-FPbase:{fp['slug']}")
    if r["status"] != "exact" and fp.get("identical") and fp.get("genbank"):
        # no UniProt entry (an engineered fluorescent protein): FPbase is the
        # reference, and the GenBank protein it links is the deposit, if identical
        fa = _eutils("efetch.fcgi", db="protein", id=fp["genbank"], rettype="fasta",
                     retmode="text") or ""
        if "".join(fa.splitlines()[1:]).strip() == r["_seq"]:
            gp = _eutils("efetch.fcgi", db="protein", id=fp["genbank"], rettype="gp",
                         retmode="text") or ""
            src = re.search(r"DBSOURCE.*?accession\s+(\S+)", gp)
            nuc = src.group(1) if src else fp["genbank"]
            meta = record_meta(nuc)
            ref = meta["references"][0] if meta["references"] else None
            r["status"] = "exact"
            r["proposal"] = {
                "sequence_source": source_string(
                    nuc, meta["definition"], f"protein {fp['genbank']}", r["length"], "aa", 1,
                    ref, f" Identical to FPbase '{fp['name']}' (fpbase.org/protein/{fp['slug']}), "
                         "which links this GenBank protein."),
                "db_xref": [f"NCBI:{fp['genbank']}"], "references": meta["references"][:1]}
        return
    if r["status"] != "exact":
        return
    # a UniProt entry can cite deposits whose protein differs from it: take the
    # oldest deposit whose protein is the part, checked residue for residue
    best = None
    for d in r["deposits"]:
        fa = _eutils("efetch.fcgi", db="protein", id=d["protein_id"], rettype="fasta",
                     retmode="text") or ""
        if "".join(fa.splitlines()[1:]).strip() == r["_seq"]:
            best = d
            break
    if best is None:
        r["flags"].append("no-identical-deposit-protein")
        r["status"] = "near"
        return
    # the oldest deposit of exactly this protein anywhere (the UniProt entry may
    # cite only recent or odd records), not only those UniProt lists
    old_dep = ipg_oldest(best["protein_id"])
    if old_dep and old_dep["date"] < (best.get("date") or "9999"):
        r["ipg_oldest"] = old_dep
        best = {**best, "nuc": old_dep["nuc"], "protein_id": old_dep["protein_id"]}
        span = (old_dep["start"], old_dep["end"])
    else:
        gp = _eutils("efetch.fcgi", db="protein", id=best["protein_id"], rettype="gp",
                     retmode="text") or ""
        cb = parse_coded_by(gp)
        span = cb[1:] if cb else (None, None)
    meta = record_meta(best["nuc"], *span)
    ref = meta["references"][0] if meta["references"] else None
    extra = (f" UniProt:{best['uniprot']} (canonical sequence; match); the oldest "
             "deposit behind the exact UniProt entry.")
    r["proposal"] = {
        "sequence_source": source_string(best["nuc"], meta["definition"],
                                         f"protein {best['protein_id']}", r["length"], "aa",
                                         1, ref, extra),
        "db_xref": [f"UniProt:{best['uniprot']}", f"NCBI:{best['protein_id']}"],
        "references": meta["references"][:1]}


def cmd_scan(a: argparse.Namespace) -> int:
    RIDS.update({False: a.rid, True: a.rid_short})
    parts = load_parts(a.slug, a.unsourced)
    print(f"scanning {len(parts)} part(s)")
    report: dict[str, dict] = {}
    report.update(scan_dna([p for p in parts if p["molecule"] == "DNA"]))
    for p in parts:
        if p["molecule"] == "protein":
            report[p["slug"]] = scan_protein(p)
    for slug, r in sorted(report.items()):
        propose(slug, r)
        print(f"{slug:24} {r['status']:6} {r.get('n_exact', 0):4} {' '.join(r['flags'])}")
    for r in report.values():
        r.pop("_seq", None)
    Path(a.out).write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n")
    print(f"report: {a.out}")
    return 0


def cmd_apply(a: argparse.Namespace) -> int:
    report = json.loads(Path(a.report).read_text())
    for slug in a.slug:
        prop = (report.get(slug) or {}).get("proposal")
        if not prop:
            print(f"{slug}: no proposal in the report; skipped")
            continue
        jf = next(ROOT.glob(f"parts/*/{slug}.json"))
        d = json.loads(jf.read_text(encoding="utf-8"))
        q = d["features"][0]["qualifiers"]
        d.setdefault("provenance", {})["sequence_source"] = prop["sequence_source"]
        d["provenance"].pop("closest_deposit", None)
        q["db_xref"] = q.get("db_xref", []) + [x for x in prop["db_xref"]
                                               if x not in q.get("db_xref", [])]
        refs, cites = d.setdefault("references", []), q.setdefault("citation", [])
        for ref in prop["references"]:
            i = next((k for k, e in enumerate(refs) if e.get("pubmed_id") == ref["pubmed_id"]), None)
            if i is None:
                refs.append(ref)
                i = len(refs) - 1
            if f"[{i + 1}]" not in cites:
                cites.append(f"[{i + 1}]")
        if not cites:
            q.pop("citation")
        jf.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"{slug}: sourced -> {prop['sequence_source'][:90]}")
    print("next: tools/import_uniprot_features.py <protein slugs>; tools/verify_sources.py; "
          "tools/check_all.py")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("scan")
    s.add_argument("--slug", action="append", default=[])
    s.add_argument("--unsourced", action="store_true", help="every part with no sequence_source")
    s.add_argument("--out", default="source_batch_report.json")
    s.add_argument("--rid", help="re-fetch a finished megablast RID instead of submitting")
    s.add_argument("--rid-short", help="re-fetch a finished short-query RID")
    p = sub.add_parser("apply")
    p.add_argument("report")
    p.add_argument("--slug", action="append", required=True)
    a = ap.parse_args()
    return cmd_scan(a) if a.cmd == "scan" else cmd_apply(a)


if __name__ == "__main__":
    sys.exit(main())
