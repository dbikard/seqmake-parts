# How statements are checked

What a part does is a list of `statements` in its file. Each says one thing, names the paper it comes from and carries the
paper's own words. This page says what is worth stating, and how a statement is checked and corrected.
[`FORMAT.md`](../FORMAT.md) lists the fields.

## What is worth stating

What somebody needs to choose or use the part: an inducer and its concentration, a copy number, a host where it was shown to
work, a limit or a way it fails. Leave out what repeats the name of the part ("MBP is a maltose-binding protein"), what holds
for the whole class ("is a fusion tag"), what is only history, and what cannot be tested ("is robust").

Its `type` is one of `schema/statement_types.json`; another one is refused. The types marked `datasheet_slot` are those people
compare between parts, and a few of them (copy number, inducer, strength) have a fixed form for their `value`.

## What is known of each statement

`confidence` (low, medium, high) says how well the source supports it. `status` says how far it was checked:

| `status` | Meaning | Who sets it |
|---|---|---|
| `pending` | written from a source that was read; nobody has read it a second time | the author |
| `verified` | a second reader opened the source and found that it says so, in the words quoted | the second reader |
| `sources-pending` | the source could not be opened, or not far enough | either |
| `flagged` | the source supports it only in part, or another statement replaces it | the second reader |

An author never writes `verified`. `read` says how much of the paper was open to the last reader (the full text, the abstract,
nothing), and `checked` is the date.

## The second reading

The second reader sees the statement without its confidence or status, opens the paper, and tries to prove the statement wrong.
The usual fault is not an invented fact but a sentence that says more than the paper: a cause it did not give, a lost
"in E. coli", a result on a relative credited to this part. The verdict names one action:

| Action | When | What happens |
|---|---|---|
| `keep` | it is right | with a passage copied from the paper, it becomes `verified` |
| `fix_source` | it is right, but the paper, the place or the quote is another one | the source is corrected |
| `replace` | the paper says something else | a new statement `<id>__v2` says that; the old one stays, flagged, with `replaced_by` |
| `comment` | it is doubtful, and the reader cannot do better | it is flagged, with the doubt as its `comment` |

So nothing is lost when a reader is wrong: the next one finds both versions in the file.

In Claude Code, `/cross-check <slugs>` runs one reader per statement. Any other reader, a person or an agent, writes the same
verdicts (`VERDICT_SCHEMA` in `.claude/workflows/cross-check.js`), and this puts them into the parts:

```bash
plasmidpedia apply-cross-check --verdicts <file>            # what it would change
plasmidpedia apply-cross-check --verdicts <file> --write
plasmidpedia check
```

A paper that could not be opened goes on a list, `plasmidpedia papers requests`. Somebody who has access to it files their
copy with `plasmidpedia papers add`, on their own computer only, and the statement is read again.
