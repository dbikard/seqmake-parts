export const meta = {
  name: 'cross-check',
  description: 'Independently re-verify each statement of a part against its cited source; emit a fresh, skeptical verdict (confidence + status + uncertainty note). Earns the "verified" status instead of asserting it.',
  whenToUse: 'To turn "verified" into a status that is earned: run over a part\'s (or several parts\') statements to test whether each is actually supported by the primary source it cites. args = array of part slugs (defaults to a built-in sample). COMPLETE LOOP: after this returns, save the verdicts to a file and apply them autonomously — `python -m plasmidpedia apply-cross-check --verdicts <file> --write` — then regenerate + gate (`python -m plasmidpedia check`). Any unreachable source becomes status sources-pending and an entry in the list of wanted papers; fetch those via /open-requests -> /incoming, then re-run. No human input is needed except to fetch PDFs.',
  phases: [
    { title: 'Extract', detail: 'read each part, pass on its statements without their confidence and status' },
    { title: 'Cross-check', detail: 'one independent reader per statement' },
  ],
}

// args = array of part slugs to cross-check. Defaults to a diverse sample.
const DEFAULT_SLUGS = ['tetR_tetA_promoters', 'MBP', '6xHis', 'FLAG', 'T7lac', 'PtetA']
let raw = args
if (typeof raw === 'string') { try { raw = JSON.parse(raw) } catch (e) { raw = null } }
const slugs = (Array.isArray(raw) && raw.length && raw.every((s) => typeof s === 'string'))
  ? raw
  : DEFAULT_SLUGS

// What the first agent passes on: each statement without its confidence and status.
const STATEMENTS_SCHEMA = {
  type: 'object',
  additionalProperties: false,
  required: ['part', 'statements'],
  properties: {
    part: { type: 'string' },
    statements: {
      type: 'array',
      items: {
        type: 'object',
        additionalProperties: true,
        required: ['id', 'type', 'says'],
        properties: { id: { type: 'string' }, type: { type: 'string' }, says: { type: 'string' } },
      },
    },
  },
}

// The verdict on one statement. plasmidpedia/author/apply_cross_check.py writes it into the part.
const VERDICT_SCHEMA = {
  type: 'object',
  additionalProperties: false,
  required: ['part', 'statement', 'type', 'read', 'quote_check', 'verdict', 'verified', 'confidence', 'action', 'change', 'note', 'quote', 'reasoning'],
  properties: {
    part: { type: 'string' },
    statement: { type: 'string', description: 'the id of the statement' },
    type: { type: 'string', description: 'the type it should have, from schema/statement_types.json' },
    read: { type: 'string', enum: ['full_text', 'abstract', 'none'], description: 'how much of the cited source you read' },
    quote_check: { type: 'string', enum: ['verbatim', 'not_verbatim', 'ours', 'unread'],
      description: 'whether its quote stands word for word in the paper; ours = the words of the catalog itself' },
    verdict: { type: 'string', enum: ['confirmed', 'partly', 'disputed', 'undecided'] },
    verified: { type: 'boolean', description: 'true ONLY if the verdict is confirmed, by the cited primary source itself, which you read' },
    confidence: { type: 'string', enum: ['low', 'medium', 'high'] },
    action: { type: 'string', enum: ['keep', 'fix_source', 'replace', 'comment'] },
    change: {
      type: 'object',
      additionalProperties: false,
      description: 'for fix_source: the right source. For replace: what the statement should say, and its source if that changes. Otherwise {}',
      properties: {
        says: { type: 'string' },
        value: { type: 'object', additionalProperties: true },
        paper: { type: 'string', description: '"pmid:123" or "doi:10..."' },
        section: { type: 'string' },
        figure: { type: 'string' },
        table: { type: 'string' },
        page: { type: 'string' },
      },
    },
    note: { type: 'string', description: 'one sentence on what is doubtful; "" if nothing is' },
    quote: { type: 'string', description: 'the sentence that settles it, copied from the source you read; "" if there is none' },
    reasoning: { type: 'string', description: '2-4 sentences: what you read and how you judged' },
  },
}

const LISTER_PROMPT = (slug) => `Read parts/${slug}.json and return its "statements" as they stand, without those that have
"replaced_by", and WITHOUT the fields "confidence", "status", "comment", "checked", "read" and "by": the next reader must not
know what an earlier one decided. Also set part="${slug}". Do not read the .md file.`

const VERIFY_PROMPT = (c, slug) => `You are an INDEPENDENT verifier for a DNA/protein parts catalog. A prior AI pass
wrote the statement below and named a source. Decide, from scratch, whether the cited PRIMARY
source actually supports it. You are NOT told what confidence the prior pass assigned — do not guess it.
Default to skepticism: a statement you could not check is NOT confirmed.

PART: ${slug}
STATEMENT (treat every field as a hypothesis, including the quote):
${JSON.stringify(c, null, 2)}

PROCEDURE:
1. Load the source. FIRST check the LOCAL full-text paper store (papers the user has access to):
     python -m plasmidpedia papers resolve --json --pmid <number>      (or --doi <doi>)
   If found, Read the returned txt path for full text (read=full_text). It also lists the paper's
   supplements: read their txt when the statement cites a supplementary table, figure or method. If NOT found, use ToolSearch
   to pull PubMed + web tools, e.g.
   ToolSearch "select:mcp__plugin_pubmed_PubMed__get_article_metadata,mcp__plugin_pubmed_PubMed__get_full_text_article,mcp__plugin_pubmed_PubMed__search_articles"
   and ToolSearch "select:WebFetch,WebSearch". Fetch by pmid, then doi/url, then a title search.
   Prefer full text; fall back to abstract; record what you reached in "read".
2. Check its quote. Does it stand word for word in the PRIMARY paper? If quote_source is "catalog-doc",
   that quote is the catalog's OWN words — NOT primary support; you must find support in the paper itself
   or answer quote_check=ours.
3. Judge the statement on the source you read — not on background knowledge. If it names a
   FIGURE or TABLE (or is about numbers or structure), do not trust the caption text alone — when the
   paper is in the local store, INSPECT the figure: find its page in the .txt, then
     python -m plasmidpedia papers render --pmid <number> --pages <page>
   and Read the resulting PNG (or Read the PDF path from \`resolve --pdf\` at that page range). For a
   statement about the sequence you may also re-derive from the part's sequence (read parts/${slug}.json
   for the sequence only).
4. TYPE: read schema/statement_types.json and give the type the statement should have. A bare "function", or a "strength"
   that is about the limit of detection, gets its right type.
5. DECIDE, and correct what you can (no person reads this before it is written):
   - verified=true ONLY if the verdict is confirmed by the primary source itself and you read it there.
   - confidence: high only with strong support in the primary source; medium if it is partial or indirect; low if it is weak
     or you could not read enough. Say so in "note"; never invent support.
   - action:
       * keep        it is right as it stands.
       * fix_source  it is right, but another paper, section or figure supports it. Put only those fields in "change".
       * replace     you are CONFIDENT that it says more than the source, or something else, and you know what the source
                     says. Put the new sentence and value in "change" (says, value). The old one stays in the file, marked.
       * comment     you suspect a problem and do not know the right form: "note" becomes its comment.
   - quote is copied from the source YOU read ("" if there is none).
Be terse and honest. "disputed" and "undecided" are useful results.`

log(`cross-checking ${slugs.length} part(s): ${slugs.join(', ')}`)

const results = await pipeline(
  slugs,
  // Stage 1 — the statements, without what was decided on them. Read-only agent: a checker must never mutate the catalog.
  (slug) => agent(LISTER_PROMPT(slug), { label: `extract:${slug}`, phase: 'Extract', schema: STATEMENTS_SCHEMA, agentType: 'Explore' }),
  // Stage 2 — one independent reader per statement (read-only: can Read/Bash/WebFetch, cannot Write/Edit)
  (listed, slug) => parallel(
    ((listed && listed.statements) || []).map((c) => () =>
      agent(VERIFY_PROMPT(c, slug), { label: `verify:${slug}/${c.id}`, phase: 'Cross-check', schema: VERDICT_SCHEMA, agentType: 'Explore' })
    )
  )
)

const verdicts = results.flat().filter(Boolean)
const tally = (key) => verdicts.reduce((m, v) => ((m[v[key]] = (m[v[key]] || 0) + 1), m), {})
log(`Next: save these verdicts to a file and apply them autonomously — ` +
    `python -m plasmidpedia apply-cross-check --verdicts <file> --write — then python -m plasmidpedia check. ` +
    `Unreachable sources become sources-pending + an entry in the list of wanted papers (fetch via /open-requests).`)
return {
  parts: slugs,
  n_verdicts: verdicts.length,
  by_verdict: tally('verdict'),
  by_confidence: tally('confidence'),
  by_action: tally('action'),
  by_quote_check: tally('quote_check'),
  verified: verdicts.filter((v) => v.verified).length,
  next_step: 'python -m plasmidpedia apply-cross-check --verdicts <verdicts.json> --write ; python -m plasmidpedia check',
  verdicts,
}
