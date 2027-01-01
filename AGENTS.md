# AGENTS.md — contributing with any coding agent

This catalog is **agent-agnostic**. It is plain files (one canonical `parts/<status>/<slug>.json`
per part), a documented SOP, and Python validation gates — so **any** coding agent (Claude Code,
Codex, Cursor, Antigravity, Aider, …) or a human can contribute. CI runs the same gates on every PR,
whoever authored it. Nothing here requires Claude.

**Correcting one statement, adding one fact or one part? [`CONTRIBUTING.md`](CONTRIBUTING.md) is all you need.** The rest of
this page is for larger work. **Changing the website, the annotation page or the format?** [`DEVELOPING.md`](DEVELOPING.md).

## The contract (what makes a contribution valid)

A part's authored source of truth is `parts/<status>/<slug>.json` (validated by
`schema/part.schema.json`); the `.gb`, `catalog.json`, RDF, and the site are **generated** from it.
The full SOP — sourcing, Sequence-Ontology typing, functional claims, the claim model — is
**[`AUTHORING.md`](AUTHORING.md)** (read it before authoring). Hard rules in brief:

- **Sequence from a cited source, never memory.** Source-verify it (independent re-fetch + byte/
  alignment compare) and record `provenance.sequence_source`.
- **Sourced means the record names the deposit the bases came from.** References alone do not make
  a part sourced. `tools/verify_sources.py` re-fetches every accession a part cites and checks it
  really contains the part's sequence (it needs the network, so run it yourself: CI does not). A
  deposit that matches only nearly goes in `provenance.closest_deposit` with the differences, and the
  part stays unsourced.
- **One name, one part; declare every overlap.** A name or synonym belongs to one part only, and a
  part that holds another's sequence (or is >= 98% identical to it) declares the link
  (`variant_of`, `component`, `sub_region_of`). `tools/check_library.py` enforces this.
- **Every feature is SO-typed**; every claim `type` is from the controlled vocabulary
  (`schema/claim_types.json`).
- **Text describes the part as it is now.** A description, note, `sequence_source` or `.md` never
  recounts how the part changed (that is git and `changes.json`), and "extracted from <plasmid>"
  belongs only in `sequence_source`, only when true. These are the agreed review criteria in
  **[`guides/REVIEW.md`](guides/REVIEW.md)** (`schema/review_criteria.json`).
- **Claims are sourced + cross-checked.** Each carries `confidence`, `usefulness`, and a verification
  `analysis_status` (`pending` / `verified` / `sources-pending` / `flagged`); a primary full text you
  can't reach → `sources-pending` + `python tools/papers.py request` (see [`CLAIM-MODEL.md`](guides/CLAIM-MODEL.md)).

## The gates (agent-agnostic CLIs — run these before opening a PR)

```bash
python tools/check_content.py && python tools/check_requests.py && python tools/check_links.py
python tools/validate_parts.py     # schema + SO coverage + claim model/vocab
python tools/build_gb.py           # regenerate each part's .gb from its JSON
python tools/build_format.py       # regenerate FORMAT.md from the schema
python tools/build_catalog.py      # regenerate catalog.json / index.json / llms.txt / downloads
python tools/check_library.py      # library quality gate: unique names, declared overlaps, sizes
python tools/check_descriptions.py # descriptions written for a person
python tools/build_rdf.py          # catalog.ttl / catalog.jsonld
pyshacl -s tools/shapes.ttl -i rdfs catalog.ttl
pytest tests/ -q
```

(The tests of the annotation page need its engine: `pip install docs/assets/annotate/seqmake_annotate-*.whl`.
Those that use a browser also need `playwright` and the built site; CI has both.)

(`tools/check_all.py` runs the regenerate-and-gate sequence in one shot.) These are exactly what
`.github/workflows/validate.yml` runs in CI — but tests that need a browser are skipped without `playwright` and the
built site, and CI runs them too.

## Useful tools (plain CLIs, any agent)

- `tools/new_part.py` — scaffold a schema-valid skeleton to author by hand; `--from ACC:start..end[:-]` takes the bases from the deposit and records the span, `--pmid` adds PubMed-built references.
- `tools/source_finder.py` — independent re-fetch + compare to source-verify a sequence.
- `tools/verify_references.py` — compare every reference with PubMed or Crossref (title, authors, year, DOI); `--write` corrects.
- `tools/verify_sources.py` — re-fetch each sourced part's cited records and check they contain it.
- `tools/import_uniprot_features.py` — import residue-level features of a protein part from UniProt.
- `tools/source_text.py` — what a part page says first about its sequence source, read from
  `sequence_source`; `--slug` shows one part, no slug lists the texts it cannot shorten.
- `tools/papers.py` — your own library of the papers you have access to (`add`/`resolve`/`list`/`search`/`render`/`verify`/`coverage`/`request`) for
  checking claims against the text, figures and tables. It stays on your computer.
- `tools/retire_part.py` — retire a part per the SOP (retired.json entry, names folded into the
  replacement, files removed, changelog entry, leftover links listed).
- `tools/changes.py` — `changes.json`, the machine-readable log of renames, slug changes, sequence
  changes and retirements that downstream tools sync from; `record` adds your branch's changes, and
  CI checks every PR records its own.
- `tools/review_text.py` — pre-check of part text against the review criteria (report only); a
  reviewer then emits findings and `tools/apply_review.py --findings <file> [--write]` applies the
  text fixes, guarded (see [`guides/REVIEW.md`](guides/REVIEW.md)).
- `tools/named_proteins.py` — regenerate `named_proteins.json`, the published relatives of our fluorescent proteins
  (from FPbase) that the annotate page calls by their own names; run it after adding such a part.
- `tools/completeness.py` — datasheet-gap audit (which parts are missing claims their peers have).
- `tools/build_site.py` — regenerate the static site locally.

## Contribution loop

1. Fork + clone (`gh repo fork plasmidpedia/plasmidpedia.github.io --clone && cd plasmidpedia.github.io`), branch, and
   run `python tools/setup_git.py` once (generated files then never conflict on a local merge;
   `tools/check_all.py` rebuilds them).
2. Author/edit `parts/<status>/<slug>.json` per [`AUTHORING.md`](AUTHORING.md) (and the `.md` prose for
   a validated part). Use the tools above.
3. Run the gates. Commit the JSON **and** the regenerated artifacts.
4. Open a PR.

## Releases (pin one to build on a fixed catalog)

A release is a calendar version (`2026.12.03`) listed in `releases.json` and tagged `v<version>`
on main. Pin the tag (`git checkout v2026.12.03`, or the
`archive/refs/tags/v2026.12.03.tar.gz` download); `catalog.json` and `index.json` name the release
they were built from, and `changes.json` says what each release renamed, re-sequenced or retired.
Maintainers cut one with `python tools/release.py prepare` (on a branch, then PR and merge) and
`python tools/release.py tag` (on main). Tags only: no GitHub Release, which would trigger a Zenodo
deposit.

## Claude Code shortcut (optional)

If you happen to use **Claude Code**, this repo ships turnkey packaging that automates the above:
the `/add-part` command drives a verified source→research→annotate→verify→merge **workflow**
(`.claude/workflows/annotate-part.js`), plus `/cross-check`, `/review-part`, `/incoming`, `/open-requests`. These run
on Claude Code's Workflow runtime and are **not** portable to other agents — but they produce ordinary
PRs that pass the same gates above, so they are a convenience, not a requirement. Other agents follow
the SOP directly; the bar is identical.
