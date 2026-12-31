# Reviewing a part's page

A part's page is its JSON text (`description`, the feature `note`s,
`provenance.sequence_source`, `provenance.closest_deposit`) and, for a validated
part, its `.md`. Review checks that text against an agreed list of criteria and
fixes it through a guarded tool. Any coding agent or person can do it: the
contract is two files, and nothing here needs Claude.

- **Criteria:** [`schema/review_criteria.json`](../schema/review_criteria.json),
  versioned. Each criterion has an `id`, the `fields` it applies to, the `rule`,
  fail and pass examples, a `severity` and a `fix` mode.
- **Findings:** [`schema/review_findings.schema.json`](../schema/review_findings.schema.json),
  what a review emits: per finding the part, the criterion, the field, the exact
  current text, the proposed replacement and the rationale.

Review covers the text only. Whether a functional claim holds is the
cross-check's job (`/cross-check`, `tools/apply_cross_check.py`); whether the
bases are in the cited deposit is `tools/verify_sources.py`'s.

## The criteria

A criterion is `agreed` (the catalog owner's rule: the pre-check flags it and
the applier fixes it) or `proposed` (awaiting the owner's decision: reviewers
report it, the applier refuses its fixes unless told `--include-proposed`).

Agreed (2026-12-03):

- **`no-change-history`**: the text says what the part is and where its bases
  come from, as of now. It never says how the part or its record changed
  (earlier lengths, bases, names, boundaries, parts split off or retired, or
  when): that history is in git and in [`changes.json`](../changes.json). A
  still-true fact inside a history sentence is kept in the present tense ("the
  SpeI form is the part J23119 (SpeI)").
- **`provenance-in-sequence-source`**: where the bases were taken from is stated
  in `provenance.sequence_source`, only when true. A description or note never
  says "extracted from ..."; if another deposit is the source the phrase is
  dropped, and a carrier worth naming goes in the `.md` Use section as an
  example carrier. Never a lab, a person or a lab-internal plasmid.

- **`description-for-a-reader`** (2026-12-22): the description tells a biologist what the
  part is, what it is for and what is worth knowing in use, in one to three short
  sentences without database talk (AUTHORING.md, "Writing a description").
  `tools/check_descriptions.py` is the gate for what a machine can see of it.

Proposed (for the owner to accept or reject):
`page-does-not-mislead`, `text-matches-record`, `sequence-source-complete`, `no-lab-or-person`,
`no-curation-log`, `md-sections`, `cited-in-references`, `claims-sourced`,
`note-concise`. Their rules and examples are in the criteria file.

Fix modes: `auto` (an agent's proposed edit may be applied without a further
human look), `review` (a human approves each edit: `--accept-review`), `report`
(no text edit can fix it; it needs a record change, research or a sourcing
decision).

To accept a criterion: set its `status` to `agreed`, add `"agreed": "<date>,
<who>"`, bump the file's `version` (minor for a new or accepted criterion, major
for a changed rule), and mirror the rule in AUTHORING.md if authors must follow
it too. To reject one, delete it and bump the version.

## The loop

1. **Pre-check (deterministic, free).**

   ```bash
   python tools/review_text.py                      # every criterion, every part
   python tools/review_text.py --agreed             # only the agreed criteria
   python tools/review_text.py --part CMV --json /tmp/CMV.precheck.json
   ```

   It flags what a pattern can find (history phrases, "extracted from" outside
   `sequence_source`, bare-name descriptions, missing `.md` sections, PMIDs absent
   from the references, ...) and writes findings with `proposed: null`. It is a
   report, not a gate (`--strict` exits 1 on an agreed finding, for CI once the
   catalog is clean).

2. **Review (agent, per part).** Give a reviewer the part, the criteria file
   and the pre-check findings, with the prompt below. It returns a findings
   file. Run it on the parts you mean to fix, not the whole catalog at once.

3. **Apply (guarded).**

   ```bash
   python tools/apply_review.py --findings review.json          # dry run: a diff per file
   python tools/apply_review.py --findings review.json --write  # agreed, auto-fix criteria only
   python tools/check_all.py
   ```

   It replaces each finding's `current` with its `proposed` text, and only in
   the text fields above. It refuses a finding whose `current` is not found
   exactly once; that would leave `description` or `sequence_source` empty, drop
   an accession or an identity statement from `sequence_source`, remove a
   required `.md` section, or bring in a phrase an agreed criterion forbids; or
   that touches anything else. After every edit it compares the rest of the
   record (sequence, slug, names and synonyms, feature types and coordinates,
   references, claims) with the original and refuses on any difference; the file
   never moves between `candidate/` and `validated/`. No rename, sequence change
   or status move goes through review.

4. **Commit** the edited JSON and `.md`, the regenerated artifacts, and the
   findings file under `proposals/part-review/` as the record of what was
   applied and why.

## Writing findings

- One finding per edit. `current` is copied verbatim from the field (or `.md`
  section, `md#<Heading>`) and occurs there exactly once; include the leading
  space or the trailing full stop when the edit removes a sentence.
- `proposed` is the smallest change that meets the criterion: `""` deletes, a
  rewrite keeps every still-true fact (accession, span, strand, identity,
  sibling parts that exist now).
- `proposed: null` for a problem no text edit fixes (a wrong coordinate in the
  record, a missing reference, a source to find). The applier reports it and
  changes nothing.
- Before keeping a carrier in `sequence_source` under
  `provenance-in-sequence-source`, check it holds the exact sequence
  (`python tools/verify_sources.py --slug <slug>`).
- Report findings for proposed criteria too; they are how the owner decides.

## Reviewer prompt (any agent)

> You review one part page of the DNA parts catalog against
> `schema/review_criteria.json` (read every criterion, agreed and proposed).
> Read `parts/<status>/<slug>.json` (not the sequence) and, if it exists,
> `parts/validated/<slug>.md`, and run `python tools/review_text.py --part <slug>`
> for the mechanical findings. Judge each criterion from the page and, where a
> criterion needs it, the records it cites (the `sequence_source` accession, the
> PMIDs). For each failure emit a finding as in
> `schema/review_findings.schema.json`: `part`, `criterion`, `field`, `current`
> (verbatim, unique in the field), `proposed` (minimal replacement, `""` to
> delete, `null` if no text edit fixes it) and a one- or two-sentence
> `rationale`. Never propose a change to a sequence, a name or synonym, a slug, a
> status, a feature coordinate or a claim. Write nothing to the repository;
> return `{criteria_version, reviewer, date, parts_reviewed, findings}`.

## Claude Code shortcut (optional)

`/review-part <slugs>` runs that prompt as one read-only reviewer per part
(`.claude/workflows/review-part.js`), saves the findings, shows the applier's
dry run and applies the agreed fixes. It produces the same findings file and
the same edits as any other reviewer.
