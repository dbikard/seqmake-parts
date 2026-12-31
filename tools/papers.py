#!/usr/bin/env python3
"""Local full-text library — the papers and supplements the catalog's claims rest on.

Papers you have access to, kept on your own computer and keyed by PMID/DOI, so that a later check
reads the text, the figures and the supplementary tables instead of an abstract. Nothing of it is
ever committed or passed on; only citations and short quotes go into the repo. All git worktrees share the main checkout's library
(see ``store_location.py``).

One folder per paper, under ``sourcing/papers/``:
    pmid-<pmid>/  (or doi-<slug>/ when there is no PMID)
        paper.json                 the card: identifiers, title, and every file with its checksum
        main.pdf / main.txt        the article and its text (pages separated by form feeds)
        supplements/<name>         supplementary files, under the publisher's own names
        supplements/<name>.txt     their text (PDF pages; spreadsheets as tab-separated rows)
        figures/                   pages rendered on demand
    coverage.json                  last `coverage` report
The cards are the only record; there is no separate index to fall out of step.

Commands:
    add <file> --pmid 12345 [--doi 10.x/y] [--title ".."] [--move]     file an article
    add <file>.. --supplement --pmid 12345 [--note ".."] [--move]      file its supplements
    resolve [--pmid 12345] [--doi 10.x/y] [--json] [--pdf]             where it is (agents use this)
    list [--pmid ..]                                                   what is held
    search <regex> [--pmid ..]                                         find words in everything held
    render --pmid 12345 --pages 3-5 [--file <supplement>]              pages as PNGs, to see figures
    verify                                                             every file present and unchanged
    coverage [--candidate]                                             cited papers: held vs. missing
    request / requests / prune                                         the fetch list, REQUESTS.md
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from store_location import store_dir  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
STORE = store_dir("papers")
COVERAGE = STORE / "coverage.json"
REQUESTS = store_dir("REQUESTS.md")
SENTINEL = "_No active requests._"
PARTS_DIRS = {"validated": ROOT / "parts" / "validated",
              "candidate": ROOT / "parts" / "candidate"}
# files that are already text: searched as they are
TEXT_EXTS = {".txt", ".csv", ".tsv", ".fa", ".fasta", ".gb", ".gbk", ".xml", ".html"}


# ---------- key / filename helpers ----------

def norm_doi(doi: str | None) -> str | None:
    if not doi:
        return None
    doi = doi.strip().lower()
    doi = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:)", "", doi)
    doi = re.sub(r"[*\s>).,]+$", "", doi)  # strip trailing markdown/punctuation (e.g. **)
    return doi or None


def doi_slug(doi: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", norm_doi(doi)).strip("_")


def basename_for(pmid: str | None, doi: str | None) -> str:
    """Filename stem: PMID wins (stable, short); else a slugified DOI."""
    if pmid:
        return f"pmid-{str(pmid).strip()}"
    if doi:
        return f"doi-{doi_slug(doi)}"
    raise ValueError("need a --pmid or --doi to key the paper")


# ---------- text extraction ----------

def extract_text(pdf: Path) -> tuple[str | None, int]:
    """(text, pages), pages separated by form feeds. Tries PyMuPDF then pypdf; (None, 0) if neither works."""
    try:
        import fitz  # PyMuPDF
        with fitz.open(pdf) as doc:
            return "\f".join(page.get_text() for page in doc), doc.page_count
    except Exception:
        pass
    try:
        from pypdf import PdfReader
        r = PdfReader(str(pdf))
        return "\f".join((p.extract_text() or "") for p in r.pages), len(r.pages)
    except Exception:
        return None, 0


def extract_sheets(xlsx: Path) -> str | None:
    """Every sheet as tab-separated rows under a '## sheet: <name>' line, sheets separated by form feeds."""
    try:
        import openpyxl
        book = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    except Exception:
        return None
    out = []
    for sheet in book.worksheets:
        rows = ["\t".join("" if v is None else str(v).replace("\n", " ") for v in row).rstrip("\t")
                for row in sheet.iter_rows(values_only=True)]
        out.append(f"## sheet: {sheet.title}\n" + "\n".join(r for r in rows if r))
    book.close()
    return "\f".join(out)


def text_of(path: Path) -> tuple[str | None, int]:
    ext = path.suffix.lower()
    if ext == ".pdf":
        return extract_text(path)
    if ext in (".xlsx", ".xlsm"):
        return extract_sheets(path), 0
    return None, 0


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------- the cards ----------

def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def cards() -> list[dict]:
    return [json.loads(p.read_text(encoding="utf-8")) for p in sorted(STORE.glob("*/paper.json"))]


def save_card(card: dict) -> None:
    folder = STORE / card["stem"]
    folder.mkdir(parents=True, exist_ok=True)
    tmp = folder / "paper.json.tmp"
    tmp.write_text(json.dumps(card, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(folder / "paper.json")


def _find(pmid: str | None, doi: str | None) -> dict | None:
    """The card of a paper, whether we hold the article, its supplements or both."""
    pmid = str(pmid).strip() if pmid else None
    doi = norm_doi(doi)
    for c in cards():
        if (pmid and c.get("pmid") == pmid) or (doi and c.get("doi") == doi):
            return c
    return None


def _resolve(pmid: str | None, doi: str | None) -> dict | None:
    """The card, only when the article itself is held."""
    c = _find(pmid, doi)
    return c if c and c.get("main") else None


def original_name(path: Path) -> str:
    """The publisher's name, without the '(1)' a browser adds to a repeated download."""
    stem = re.sub(r"\s*\(\d+\)$", "", path.stem)
    return re.sub(r"[^\w.+-]+", "_", stem) + path.suffix.lower()


def _deposit(src: Path, dest: Path) -> dict:
    """Copy a file in, check the copy, write its text beside it; the file's entry on the card."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    digest = sha256(src)
    shutil.copyfile(src, dest)
    if sha256(dest) != digest:
        raise OSError(f"the copy of {src} differs from the original")
    text, pages = text_of(dest)
    entry = {"file": str(dest.relative_to(dest.parents[1] if dest.parent.name == "supplements" else dest.parent)),
             "sha256": digest, "added_utc": _now()}
    if text and text.strip():
        txt = dest.with_suffix(".txt") if dest.name == "main.pdf" else dest.with_name(dest.name + ".txt")
        txt.write_text(text, encoding="utf-8")
        entry["text"] = str(txt.relative_to(STORE / dest.relative_to(STORE).parts[0]))
    elif dest.suffix.lower() == ".pdf":
        print("  note: no text extracted (scanned PDF?); read the PDF directly.", file=sys.stderr)
    if pages:
        entry["pages"] = pages
    return entry


# ---------- commands ----------

def cmd_add(args) -> int:
    pmid = str(args.pmid).strip() if args.pmid else None
    doi = norm_doi(args.doi)
    if not (pmid or doi):
        print("error: provide --pmid and/or --doi", file=sys.stderr)
        return 1
    srcs = [Path(f).expanduser() for f in args.file]
    for s in srcs:
        if not s.is_file():
            print(f"error: file not found: {s}", file=sys.stderr)
            return 1
    if not args.supplement and len(srcs) > 1:
        print("error: one article at a time; use --supplement for supplementary files", file=sys.stderr)
        return 1
    if not args.supplement and srcs[0].suffix.lower() != ".pdf":
        print("error: the article must be a PDF; use --supplement for other files", file=sys.stderr)
        return 1

    card = _find(pmid, doi) or {"stem": basename_for(pmid, doi), "pmid": None, "doi": None,
                                "title": None, "main": None, "supplements": []}
    for key, value in (("pmid", pmid), ("doi", doi)):
        if value and card.get(key) and card[key] != value:
            print(f"error: {card['stem']} is recorded with {key} {card[key]}, not {value}", file=sys.stderr)
            return 1
        card[key] = card.get(key) or value
    card["title"] = args.title or card.get("title")
    folder = STORE / card["stem"]

    for src in srcs:
        digest = sha256(src)
        if args.supplement:
            same = next((s for s in card["supplements"] if s["sha256"] == digest), None)
            if same:
                print(f"already held: {card['stem']}/{same['file']}")
            else:
                name = original_name(src)
                if (folder / "supplements" / name).exists():
                    print(f"error: another file named {name} is already held for {card['stem']}; "
                          "rename this one", file=sys.stderr)
                    return 1
                entry = _deposit(src, folder / "supplements" / name)
                if args.note:
                    entry["note"] = args.note
                card["supplements"].append(entry)
                save_card(card)
                print(f"added {card['stem']}/{entry['file']}")
        elif card["main"] and card["main"]["sha256"] == digest:
            save_card(card)
            print(f"already held: {card['stem']}/main.pdf")
        elif card["main"] and not args.replace:
            print(f"error: a different PDF is already held for {card['stem']}; --replace to change it, "
                  "or --supplement if this is one", file=sys.stderr)
            return 1
        else:
            card["main"] = _deposit(src, folder / "main.pdf")
            save_card(card)
            print(f"added {card['stem']}/main.pdf ({card['main'].get('pages', 0)} pp)")
        if args.move and folder.resolve() not in src.resolve().parents:
            src.unlink()  # its bytes were just checked in the library
    pruned = _prune_satisfied_requests()
    if pruned:
        print(f"cleared {pruned} request(s)")
    return 0


def _supplements(card: dict) -> list[dict]:
    folder = STORE / card["stem"]
    return [{"file": str(folder / s["file"]), "txt": str(folder / s["text"]) if s.get("text") else None,
             "note": s.get("note")} for s in card.get("supplements", [])]


def cmd_resolve(args) -> int:
    card = _find(args.pmid, args.doi)
    main_held = bool(card and card.get("main"))
    if not card or not (main_held or args.json):
        if args.json:
            print(json.dumps({"found": False}))
        return 1
    folder = STORE / card["stem"]
    pdf = folder / card["main"]["file"] if main_held else None
    txt = folder / card["main"]["text"] if main_held and card["main"].get("text") else None
    if args.pdf:
        print(pdf or "")
        return 0 if pdf else 1
    if args.json:
        print(json.dumps({"found": main_held, "txt": str(txt) if txt else None, "pdf": str(pdf) if pdf else None,
                          "pages": card["main"].get("pages") if main_held else None,
                          "title": card.get("title"), "supplements": _supplements(card),
                          "hint": "read txt for prose; render/Read the pdf at the cited page to inspect figures; "
                                  "supplements hold methods, sequences and data tables"}))
    else:
        print(txt or pdf)
    return 0 if main_held else 1


def cmd_list(args) -> int:
    held = [c for c in cards() if not (args.pmid or args.doi) or c is not None and
            ((args.pmid and c.get("pmid") == args.pmid) or (args.doi and c.get("doi") == norm_doi(args.doi)))]
    for c in held:
        print(f"{c['stem']}  {c.get('title') or '(no title)'}" + ("" if c.get("main") else "  [article missing]"))
        for s in c.get("supplements", []):
            print(f"    {s['file']}" + (f"  - {s['note']}" if s.get("note") else ""))
    print(f"{len(held)} paper(s), {sum(len(c.get('supplements', [])) for c in held)} supplement(s) in {STORE}")
    return 0 if held else 1


def cmd_search(args) -> int:
    """Lines matching a pattern in every article and supplement, with page (or sheet) numbers."""
    rx, hits = re.compile(args.pattern, re.I), 0
    for c in cards():
        if args.pmid and c.get("pmid") != args.pmid:
            continue
        for e in ([c["main"]] if c.get("main") else []) + c.get("supplements", []):
            source = e.get("text") or (e["file"] if Path(e["file"]).suffix.lower() in TEXT_EXTS else None)
            if not source:
                continue
            text = (STORE / c["stem"] / source).read_text(encoding="utf-8", errors="replace")
            for n, page in enumerate(text.split("\f"), 1):
                for line in page.splitlines():
                    m = rx.search(line)
                    if m:
                        hits += 1
                        a = max(0, m.start() - 100)
                        print(f"{c['stem']}/{e['file']} p{n}: {line[a:m.end() + 100].strip()}")
    return 0 if hits else 1


def cmd_verify(args) -> int:
    """Every file on a card is present and unchanged, and no file lacks a card."""
    faults, n = [], 0
    for c in cards():
        folder = STORE / c["stem"]
        known = {"paper.json"}
        for e in ([c["main"]] if c.get("main") else []) + c.get("supplements", []):
            n += 1
            known |= {e["file"], e.get("text")}
            path = folder / e["file"]
            if not path.exists():
                faults.append(f"missing: {path}")
            elif sha256(path) != e["sha256"]:
                faults.append(f"changed: {path}")
        faults += [f"not on the card: {p}" for p in folder.rglob("*") if p.is_file()
                   and str(p.relative_to(folder)) not in known and p.relative_to(folder).parts[0] != "figures"]
    if STORE.exists():
        faults += [f"not filed: {p}" for p in STORE.iterdir()
                   if p.name != COVERAGE.name and not (p / "paper.json").exists()]
    print("\n".join(faults + [f"{n} file(s) checked, {len(faults)} fault(s)"]))
    return 1 if faults else 0


def _parse_pages(spec: str) -> list[int]:
    """'3', '3-5', '2,4,7-9' -> sorted 1-indexed page list."""
    out: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-", 1)
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return sorted(out)


def cmd_render(args) -> int:
    """Render PDF pages to PNGs so an agent can visually inspect figures/tables."""
    card = _find(args.pmid, args.doi)
    if not card:
        print("error: paper not in the library (add it first)", file=sys.stderr)
        return 1
    folder = STORE / card["stem"]
    if args.file:
        entry = next((s for s in card.get("supplements", []) if Path(s["file"]).name == Path(args.file).name), None)
    else:
        entry = card.get("main")
    if not entry or not entry["file"].endswith(".pdf"):
        print("error: no such PDF held for this paper", file=sys.stderr)
        return 1
    pdf = folder / entry["file"]
    try:
        import fitz
    except Exception:
        print("error: PyMuPDF (fitz) not installed — cannot render. The agent can still Read the PDF directly:\n"
              f"  {pdf}", file=sys.stderr)
        return 1
    outdir = folder / "figures"
    outdir.mkdir(exist_ok=True)
    written = 0
    with fitz.open(pdf) as doc:
        for pg in _parse_pages(args.pages) if args.pages else range(1, doc.page_count + 1):
            if 1 <= pg <= doc.page_count:
                out = outdir / f"{pdf.stem}-p{pg:03d}.png"
                doc[pg - 1].get_pixmap(dpi=args.dpi).save(out)
                print(out)
                written += 1
    if not written:
        print("no pages rendered (check --pages range)", file=sys.stderr)
        return 1
    return 0


def _iter_part_files(include_candidate: bool):
    dirs = [PARTS_DIRS["validated"]]
    if include_candidate:
        dirs.append(PARTS_DIRS["candidate"])
    for d in dirs:
        if d.exists():
            yield from sorted(d.glob("*.json"))


def cmd_coverage(args) -> int:
    """Join every cited (pmid/doi) in the catalog against the store."""
    cited: dict[str, dict] = {}  # key -> {pmid, doi, citing: set("slug/claim_id" | "slug/ref")}

    def note(pmid, doi, where):
        pmid = str(pmid).strip() if pmid else None
        doi = norm_doi(doi)
        if not (pmid or doi):
            return
        key = f"pmid:{pmid}" if pmid else f"doi:{doi}"
        e = cited.setdefault(key, {"pmid": pmid, "doi": doi, "citing": set()})
        e["citing"].add(where)
        if pmid and not e["pmid"]:
            e["pmid"] = pmid
        if doi and not e["doi"]:
            e["doi"] = doi

    for pf in _iter_part_files(args.candidate):
        d = json.loads(pf.read_text())
        slug = d.get("slug", pf.stem)
        for ref in d.get("references", []):
            doi = None
            c = ref.get("comment", "")
            m = re.search(r"doi:(\S+)", c or "")
            if m:
                doi = m.group(1)
            note(ref.get("pubmed_id"), doi, f"{slug}/ref")
        for cl in d.get("functional_claims", []):
            s = cl.get("source", {})
            note(s.get("pmid"), s.get("doi"), f"{slug}/claim:{cl.get('id')}")

    have, missing = [], []
    for key, e in sorted(cited.items()):
        hit = _resolve(e["pmid"], e["doi"])
        rec = {"pmid": e["pmid"], "doi": e["doi"],
               "citing": sorted(e["citing"]),
               "claims": sorted(w for w in e["citing"] if "claim:" in w)}
        (have if hit else missing).append(rec)

    # a paper "needed" by a claim (not just a reference) is the priority fetch list
    missing_for_claims = [m for m in missing if m["claims"]]
    report = {"generated_utc": _now(),
              "cited_total": len(cited), "have": len(have), "missing": len(missing),
              "missing_blocking_claims": len(missing_for_claims),
              "have_papers": have, "missing_papers": missing}
    STORE.mkdir(parents=True, exist_ok=True)
    COVERAGE.write_text(json.dumps(report, indent=2) + "\n")

    print(f"cited papers: {len(cited)}  |  in store: {len(have)}  |  missing: {len(missing)}"
          f"  ({len(missing_for_claims)} are cited by a functional_claim)")
    if missing_for_claims:
        print("\nmissing & cited by a claim (priority to deposit):")
        for m in missing_for_claims[: args.limit]:
            ident = (f"PMID {m['pmid']}" if m["pmid"] else "") + (f" doi:{m['doi']}" if m["doi"] else "")
            print(f"  - {ident.strip()}  <- {', '.join(m['claims'])}")
        if len(missing_for_claims) > args.limit:
            print(f"  ... and {len(missing_for_claims) - args.limit} more (see {COVERAGE.relative_to(ROOT)})")
    return 0


def _split_requests(text: str) -> tuple[str, list[str]]:
    """(header-through-last-rule, managed-tail-lines)."""
    lines = text.splitlines()
    rules = [i for i, l in enumerate(lines) if l.strip() == "---"]
    if not rules:
        return text.rstrip() + "\n\n---\n", []
    idx = rules[-1]
    return "\n".join(lines[: idx + 1]), lines[idx + 1:]


def _parse_request_entries(tail: list[str]) -> list[dict]:
    """Each ``- [ ]`` block, kept VERBATIM, tagged with any pmid/doi it names."""
    entries: list[dict] = []
    cur: dict | None = None
    for l in tail:
        s = l.strip()
        if s.startswith("- [ ]"):
            if cur:
                entries.append(cur)
            mp = re.search(r"PMID\s+(\d+)", l)
            md = re.search(r"doi:([^\s*]+)", l)
            ms = re.search(r"supplement: ([^*]+?)\*\*", l)
            cur = {"pmid": mp.group(1) if mp else None,
                   "doi": norm_doi(md.group(1)) if md else None,
                   "supplement": ms.group(1) if ms else None, "lines": [l]}
        elif cur is not None and s and s != SENTINEL:
            cur["lines"].append(l)
    if cur:
        entries.append(cur)
    return entries


def _satisfied(e: dict) -> bool:
    """A paper request is met by the article; a supplement request, by a supplement of that paper."""
    if e.get("supplement"):
        return bool((_find(e["pmid"], e["doi"]) or {}).get("supplements"))
    return bool(_resolve(e["pmid"], e["doi"]))


def cmd_request(args) -> int:
    """Note a paper that is needed and not held — store-aware & self-pruning.

    Skips if we already hold the paper; drops any existing request now satisfied by
    the store; idempotent on (pmid/doi). This is the claim-evidence sibling of the
    sequence-source request path: it's how a blocked *paper* (not sequence) surfaces."""
    pmid = str(args.pmid).strip() if args.pmid else None
    doi = norm_doi(args.doi)
    if not (pmid or doi):
        print("error: provide --pmid and/or --doi", file=sys.stderr)
        return 1
    if _satisfied({"pmid": pmid, "doi": doi, "supplement": args.supplement}):
        held = _find(pmid, doi)
        print("already in store — not requesting: "
              + ", ".join(s["file"] for s in held["supplements"]) if args.supplement else "already in store — not requesting")
        return 0
    text = REQUESTS.read_text(encoding="utf-8") if REQUESTS.exists() else f"# Source documents needed\n\n---\n\n{SENTINEL}\n"
    head, tail = _split_requests(text)
    kept = [e for e in _parse_request_entries(tail) if not _satisfied(e)]
    dup = any(((pmid and e["pmid"] == pmid) or (doi and e["doi"] == doi))
              and bool(e["supplement"]) == bool(args.supplement) for e in kept)

    body_lines: list[str] = []
    for e in kept:
        body_lines += e["lines"]
    added = False
    if not dup:
        ident = " / ".join([x for x in (f"PMID {pmid}" if pmid else None,
                                        f"doi:{doi}" if doi else None,
                                        f"supplement: {args.supplement}" if args.supplement else None) if x])
        title = f" — {args.title}" if args.title else ""
        deposit = "`python tools/papers.py add " + ("<files> --supplement" if args.supplement else "<pdf>") + (f" --pmid {pmid}" if pmid else "") \
                  + (f" --doi {doi}" if doi else "") + "`"
        body_lines += [
            f"- [ ] **{ident}**{title} — unblocks: {args.unblocks or 'a functional_claim'} "
            f"— barrier: {args.barrier or 'no-access'}",
            f"      full-text not machine-accessible; deposit it: {deposit}",
        ]
        added = True

    body = "\n".join(body_lines) if body_lines else SENTINEL
    REQUESTS.parent.mkdir(parents=True, exist_ok=True)
    REQUESTS.write_text(head + "\n\n" + body + "\n", encoding="utf-8")
    print("requested" if added else "already requested")
    return 0


def _prune_satisfied_requests() -> int:
    """Drop REQUESTS.md entries whose paper is now in the store. Returns count pruned."""
    if not REQUESTS.exists():
        return 0
    head, tail = _split_requests(REQUESTS.read_text(encoding="utf-8"))
    entries = _parse_request_entries(tail)
    kept = [e for e in entries if not _satisfied(e)]
    pruned = len(entries) - len(kept)
    if pruned:
        body_lines: list[str] = []
        for e in kept:
            body_lines += e["lines"]
        body = "\n".join(body_lines) if body_lines else SENTINEL
        REQUESTS.parent.mkdir(parents=True, exist_ok=True)
    REQUESTS.write_text(head + "\n\n" + body + "\n", encoding="utf-8")
    return pruned


def cmd_prune(args) -> int:
    n = _prune_satisfied_requests()
    print(f"pruned {n} satisfied request(s) from sourcing/REQUESTS.md")
    return 0


def _request_url(pmid: str | None, doi: str | None) -> str | None:
    """A resolvable URL to fetch a paper: DOI (-> publisher) preferred, else PubMed."""
    if doi:
        return f"https://doi.org/{doi}"
    if pmid:
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    return None


def cmd_requests(args) -> int:
    """List requested papers (and optionally every claim-backing paper not in the store).
    With --urls, print one resolvable URL per line (for an opener to fetch)."""
    items: list[dict] = []
    seen = set()

    def add(pmid, doi, unblocks, supplement=None):
        pmid = str(pmid).strip() if pmid else None
        doi = norm_doi(doi)
        key = f"pmid:{pmid}" if pmid else (f"doi:{doi}" if doi else None)
        if key and supplement:
            key += " supplement"
        if not key or key in seen or _satisfied({"pmid": pmid, "doi": doi, "supplement": supplement}):
            return
        seen.add(key)
        items.append({"pmid": pmid, "doi": doi, "unblocks": unblocks,
                      "supplement": supplement, "url": _request_url(pmid, doi)})

    if REQUESTS.exists():
        _, tail = _split_requests(REQUESTS.read_text(encoding="utf-8"))
        for e in _parse_request_entries(tail):
            add(e["pmid"], e["doi"], "REQUESTS.md", e["supplement"])

    if args.all:  # every paper a functional_claim cites that we don't yet hold
        for pf in _iter_part_files(args.candidate):
            d = json.loads(pf.read_text())
            slug = d.get("slug", pf.stem)
            for cl in d.get("functional_claims", []):
                s = cl.get("source", {})
                add(s.get("pmid"), s.get("doi"), f"{slug}/claim:{cl.get('id')}")

    items = [it for it in items if it["url"]]
    if args.urls:
        for it in items:
            print(it["url"])
        return 0
    if not items:
        print("no outstanding paper requests")
        return 0
    print(f"{len(items)} requested paper(s) not in the store:")
    for it in items:
        ident = " ".join(x for x in (f"PMID {it['pmid']}" if it["pmid"] else "",
                                     f"doi:{it['doi']}" if it["doi"] else "",
                                     f"supplement: {it['supplement']}" if it["supplement"] else "") if x)
        print(f"  - {ident}  ({it['unblocks']})  ->  {it['url']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Local full-text paper store for cross-check / verification.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("add", help="file an article PDF, or its supplements, under a PMID/DOI")
    a.add_argument("file", nargs="+")
    a.add_argument("--supplement", action="store_true", help="these are supplementary files (any format)")
    a.add_argument("--note", help="what the supplement holds, e.g. 'Table S2: repressor sequences'")
    a.add_argument("--replace", action="store_true", help="replace the article PDF already held")
    a.add_argument("--pmid")
    a.add_argument("--doi")
    a.add_argument("--title")
    a.add_argument("--move", action="store_true",
                   help="delete the source file after it's safely stored (use for sourcing/incoming/)")
    a.set_defaults(func=cmd_add)

    r = sub.add_parser("resolve", help="print local path for a cited PMID/DOI (exit 1 if absent)")
    r.add_argument("--pmid")
    r.add_argument("--doi")
    r.add_argument("--json", action="store_true")
    r.add_argument("--pdf", action="store_true", help="print the PDF path (to inspect figures)")
    r.set_defaults(func=cmd_resolve)

    rn = sub.add_parser("render", help="render PDF pages to PNGs for figure/table inspection")
    rn.add_argument("--pmid")
    rn.add_argument("--doi")
    rn.add_argument("--file", help="a supplement's file name (default: the article)")
    rn.add_argument("--pages", help="e.g. '4' or '3-5' or '2,4,7-9' (default: all pages)")
    rn.add_argument("--dpi", type=int, default=150)
    rn.set_defaults(func=cmd_render)

    li = sub.add_parser("list", help="papers and supplements held")
    li.add_argument("--pmid")
    li.add_argument("--doi")
    li.set_defaults(func=cmd_list)

    se = sub.add_parser("search", help="find a pattern in every article and supplement held")
    se.add_argument("pattern")
    se.add_argument("--pmid")
    se.set_defaults(func=cmd_search)

    ve = sub.add_parser("verify", help="check that every file is present, unchanged and on its paper's card")
    ve.set_defaults(func=cmd_verify)

    c = sub.add_parser("coverage", help="report cited papers we have vs. still need")
    c.add_argument("--candidate", action="store_true", help="also scan parts/candidate/")
    c.add_argument("--limit", type=int, default=40)
    c.set_defaults(func=cmd_coverage)

    q = sub.add_parser("request", help="note a paper that is needed and not held")
    q.add_argument("--pmid")
    q.add_argument("--doi")
    q.add_argument("--title")
    q.add_argument("--supplement", help="the supplement needed, e.g. 'Table S2'")
    q.add_argument("--unblocks", help="what this paper would unblock, e.g. 'MBP/claim:ligand'")
    q.add_argument("--barrier", help="no-access | not-in-pmc | login | 403 | other")
    q.set_defaults(func=cmd_request)

    ls = sub.add_parser("requests", help="list requested papers (not yet in the store) + resolvable URLs")
    ls.add_argument("--urls", action="store_true", help="print one fetch URL per line (for an opener)")
    ls.add_argument("--all", action="store_true", help="include every claim-cited paper not in the store, not just REQUESTS.md")
    ls.add_argument("--candidate", action="store_true", help="with --all, also scan parts/candidate/")
    ls.set_defaults(func=cmd_requests)

    pr = sub.add_parser("prune", help="drop REQUESTS.md entries whose paper is now in the store")
    pr.set_defaults(func=cmd_prune)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
