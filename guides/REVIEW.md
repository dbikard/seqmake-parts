# Reviewing the text of a part

This is about the text: the `description`, the `note`s, the `source_note` and the longer page (`.md`) where there is one.
Whether a statement is true is another question ([`STATEMENTS.md`](STATEMENTS.md)), and whether the bases are in the record
is for `plasmidpedia check sources`.

**The criteria** are in [`schema/review_criteria.json`](../schema/review_criteria.json), each with its rule, examples that pass
and examples that fail. An `agreed` one is a rule. A `proposed` one is reported and waits for a maintainer to agree. The three
agreed ones:

- **The text says what the part is now**, never how its record changed: that history is in git and in `data/changes.json`.
- **Where the bases come from stands in `source`** (`other_records`, `source_note`) and nowhere else, and never names a lab or a person.
- **The description is for a biologist at the bench**: what it is, what it is for, what is worth knowing in use
  ([AUTHORING.md](../AUTHORING.md)).

## How

1. **Let the program look first.** `plasmidpedia check text --part <slug>` finds what a pattern can find.
2. **Read the page against every criterion**, and the records it cites where a criterion needs them. Write what fails as
   findings ([`schema/review_findings.schema.json`](../schema/review_findings.schema.json)):
   - one finding per change. `current` is copied from the field, and stands there exactly once;
   - `proposed` is the smallest change that meets the criterion, and keeps every fact that is still true. `""` deletes;
   - `null` when no change of text can repair it: a wrong position, a missing paper.
3. **Apply them.**

   ```bash
   plasmidpedia apply-review --findings <file>            # shows the changes
   plasmidpedia apply-review --findings <file> --write
   plasmidpedia check
   ```

   It changes text only, and only where the criterion is agreed. It refuses a change that would touch the sequence, a name, a
   place or a statement, lose an accession, or bring in a phrase that a criterion forbids.

In Claude Code, `/review-part <slugs>` does these steps, with one reader per part.

To agree a proposed criterion, set its `status` to `agreed`, add the date and who agreed, and raise the `version` of the file.
To reject it, delete it.
