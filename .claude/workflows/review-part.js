export const meta = {
  name: 'review-part',
  description: 'Review part pages (description, notes, sequence_source, closest_deposit, .md) against schema/review_criteria.json and emit findings (schema/review_findings.schema.json) with exact-match text fixes. Read-only: the findings are applied by python -m plasmidpedia apply-review.',
  whenToUse: 'To review the text of one or more parts against the agreed criteria (guides/REVIEW.md). args = array of part slugs. COMPLETE LOOP: save the returned {criteria_version, reviewer, date, parts_reviewed, findings} in a file outside the repository, run `python -m plasmidpedia apply-review --findings <file>` (dry run, shows a diff), then `--write` (applies only agreed, auto-fix criteria), then `python -m plasmidpedia check`. Findings on proposed criteria are reported, not applied.',
  phases: [
    { title: 'Precheck', detail: 'python -m plasmidpedia check text for the mechanical findings' },
    { title: 'Review', detail: 'one read-only reviewer per part against every criterion' },
  ],
}

let raw = args
if (typeof raw === 'string') { try { raw = JSON.parse(raw) } catch (e) { raw = raw.split(/[\s,]+/).filter(Boolean) } }
const slugs = (Array.isArray(raw) && raw.length && raw.every((s) => typeof s === 'string')) ? raw : null
if (!slugs) throw new Error('review-part: pass an array of part slugs')

const FINDING = {
  type: 'object',
  additionalProperties: false,
  required: ['part', 'criterion', 'field', 'current', 'proposed', 'rationale', 'severity'],
  properties: {
    part: { type: 'string' },
    criterion: { type: 'string', description: 'a criterion id from schema/review_criteria.json' },
    field: { type: 'string', description: 'description | provenance.sequence_source | provenance.closest_deposit | features[i].note | md | md#<Heading>' },
    current: { type: 'string', description: 'verbatim text from the field; must occur exactly once there' },
    proposed: { type: ['string', 'null'], description: 'replacement text; "" deletes; null when no text edit fixes it' },
    rationale: { type: 'string', description: 'one or two sentences; cite what you checked' },
    severity: { type: 'string', enum: ['major', 'minor'] },
  },
}
const PART_RESULT = {
  type: 'object',
  additionalProperties: false,
  required: ['part', 'findings'],
  properties: { part: { type: 'string' }, findings: { type: 'array', items: FINDING } },
}

const REVIEW_PROMPT = (slug) => `You review one part page of a public DNA parts catalog. Read guides/REVIEW.md, then
schema/review_criteria.json: every criterion, agreed and proposed, with its fields, rule and examples.

PART: ${slug}
1. Read parts/validated/${slug}.json or parts/candidate/${slug}.json (skip the "sequence" value; use
   python -c to get its length if a criterion needs it) and parts/validated/${slug}.md if it exists.
2. Run: python -m plasmidpedia check text --part ${slug}   (the mechanical findings; confirm or discard each).
3. Judge every criterion from the page itself and, where a criterion needs it, the records it cites
   (the sequence_source accession, cited PMIDs). Check lengths and coordinates the text states against the
   record (sequence length, feature start/end are 0-based end-exclusive; text usually uses 1-based).
4. For each failure emit a finding:
   - field: description | provenance.sequence_source | provenance.closest_deposit | features[i].note | md | md#<Heading>
   - current: copied VERBATIM from that field (or .md section), occurring exactly once there. Include the
     leading space or trailing full stop when you remove a whole sentence.
   - proposed: the smallest replacement that meets the criterion ("" deletes). Keep every still-true fact
     (accession, span, strand, identity, sibling parts that exist now). null if no text edit can fix it
     (a wrong record value, a missing reference, a source to find).
   - rationale: one or two sentences, citing what you checked.
   - severity: the criterion's severity.
   Never propose changing a sequence, a name or synonym, a slug, a status, a feature coordinate or a claim.
   Do not invent facts: a rewrite may only use what the page or its cited records say.
5. Write nothing to the repository. Return {part: "${slug}", findings: [...]} (an empty list if the page passes).`

log(`reviewing ${slugs.length} part(s): ${slugs.join(', ')}`)
const results = await parallel(
  slugs.map((slug) => () =>
    agent(REVIEW_PROMPT(slug), { label: `review:${slug}`, phase: 'Review', schema: PART_RESULT, agentType: 'Explore' })
  )
)

const findings = results.filter(Boolean).flatMap((r) => r.findings || [])
const tally = findings.reduce((m, f) => ((m[f.criterion] = (m[f.criterion] || 0) + 1), m), {})
log('Next: save this result in a file outside the repository, then ' +
    'python -m plasmidpedia apply-review --findings <file> (dry run) and --write, then python -m plasmidpedia check.')
return {
  criteria_version: '1.0.0',
  reviewer: 'review-part workflow (Claude Code)',
  date: new Date().toISOString().slice(0, 10),
  parts_reviewed: slugs,
  by_criterion: tally,
  findings,
}
