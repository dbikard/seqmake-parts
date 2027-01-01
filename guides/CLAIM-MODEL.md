# How statements are checked

What a part does is a list of `statements` in its file. Each says one thing, names the paper it comes from and carries the
paper's own words. This page says how a statement is checked and corrected. [`FORMAT.md`](../FORMAT.md) lists its fields.

## What a check decides

| Field | Question | Values |
|---|---|---|
| `confidence` | How well does the cited primary source support it? | low / medium / high |
| `type` | What *kind* of statement is it? | the list in `schema/claim_types.json` |
| `status` | How far has it been checked? | below |

There is no expert stamp.

| `status` | Meaning | Set by |
|---|---|---|
| `pending` | written from a source that could be read, **not read a second time yet** | whoever writes it |
| `verified` | a second reader opened the **primary** source and found that it says so | cross-check |
| `sources-pending` | the primary source **could not be opened** → noted with `plasmidpedia papers request` | the writer **or** the cross-check |
| `flagged` | the source was read and supports it only in part, or another statement replaces it (`comment`, `replaced_by`) | cross-check |

`checked` is the date of the last check and `read` says how much of the source it could read. A `sources-pending`
statement waits for a person with access to the paper: `/open-requests` → `/incoming` → the check runs again.

## What is worth stating

Write what somebody needs to choose or use the part: an inducer and its concentration, a copy number, a host where it was
shown to work, a limit or a way it fails. Leave out what repeats the name of the part ("MBP is a maltose-binding protein"),
what holds for the whole class ("is a fusion tag"), what is only history, and what cannot be tested ("is robust").

## The kinds of statements

`schema/claim_types.json` is a **flat controlled vocabulary**, organized by the **datasheet
section** a designer consults and tagged with the **part classes** each type applies to. Sections:
Regulation & control · Performance · Interaction & affinity · Processing & modification · Composition &
structure · Context & deployment · Selection & replication · Caveats & limitations · Identity & origin.
`datasheet_slot: true` marks types that fill an operational parameter.

- **Enforced now:** `plasmidpedia check schema` rejects any claim `type` not in the vocabulary. Older names of a type are
  registered as its `alias`.
- **Re-typing:** the cross-check agent assigns the correct canonical `claim_type` per claim (fixing
  mis-types); aliases are the bulk grandfather, the agent does the intelligent per-claim correction.
- **Later:** promote to a published SKOS scheme at `w3id.org/seqmake/claim-types` once stable — consistent
  with how SO/ChEBI are already used and with the existing RDF projections.

## Autonomous correction (no human in the loop)

The cross-check agent **corrects what it confidently can and annotates the rest** — git is the only undo, so
the guardrail is *never destroy, always supersede*, and *converge across passes* rather than be right once.

Three properties keep it safe:
1. **Corrections supersede, never overwrite.** A content correction writes a *new* claim, and the
   old one stays, flagged, with `replaced_by`. Nothing is lost; the change is auditable in the data, not just in git.
2. **Every correction carries its own primary quote** (gated by `shapes.ttl`), so it is itself a checkable
   claim — the *next* pass re-verifies it. The system self-heals over passes.
3. **Autonomy bounded by change kind**, via `correction_action`:

| `correction_action` | When | Effect |
|---|---|---|
| `none` | confirmed & clean | — |
| `fix_metadata` | replace a self-referential quote with the real primary one; re-point a wrong citation to the correct paper **already in the part's refs** | in-place metadata fix (reversible) |
| `supersede` | confident the content is over-stated/wrong and the correct form is known | new claim supersedes old; old retained |
| `downgrade_comment` | suspected problem, can't confidently rewrite | keep claim, lower `confidence`, attach the `uncertainty_note` as a comment |

The cross-check engine (`.claude/workflows/cross-check.js`) emits `correction_action` + `proposed_change`
per claim. The **applier** (`plasmidpedia apply-cross-check`) executes them against the part JSONs:
`fix_metadata` upgrades a self-referential quote to the verbatim primary one and re-points wrong
citations; `supersede` writes the corrected `<id>__v2` with its own primary quote, flags the
old one and names the new one in its `replaced_by`; `downgrade_comment` lowers confidence + attaches the note; an
unreachable source routes to `sources-pending` + a filed request. A supersede whose correction can't be
parsed cleanly **falls back to `downgrade_comment`** rather than write a guess. Dry-run by default;
`--write` applies, then the caller regenerates artifacts + runs the gates (`plasmidpedia check`).

## The autonomous loop

```
/cross-check <slugs>                      # workflow → verdicts (read-only, blind to prior scores)
plasmidpedia apply-cross-check --verdicts <file> --write   # verdicts → claims (verified / supersede / flagged / sources-pending)
plasmidpedia check                 # validate · build_* · pyshacl · pytest
# any sources-pending → /open-requests → a person with access gets the paper → /incoming → re-run /cross-check
```

The only human action is getting papers through their own access; everything else is mechanical and gated.
