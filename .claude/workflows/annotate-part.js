export const meta = {
  name: 'annotate-part',
  description: 'Research one part, or a family of related parts: find the public record its sequence comes from, read the literature once, place the features inside it, check places and citations, and propose a part file. It writes nothing: /add-part merges the proposal.',
  whenToUse: 'To add a part, or to improve what an existing one says. args: a slug, { name, sequence?, type?, refs? }, an array of those, or { source, parts: [...] } for a family described by the same papers.',
  phases: [
    { title: 'Resolve', detail: 'read the parts that exist, and what else in the catalog resembles them', model: 'haiku' },
    { title: 'Source', detail: 'find the public record and compare the bases with it' },
    { title: 'Research', detail: 'read the literature, once for the whole family' },
    { title: 'Propose', detail: 'write the part file: features, statements, papers' },
    { title: 'Check', detail: 'places compared here, citations by a second reader' },
  ],
}

// The rules are in AUTHORING.md and FORMAT.md, and every agent is sent there: they are not repeated here.
const RUN = 'cd "$(git rev-parse --show-toplevel)" && python -m plasmidpedia'
const RULES = 'Read AUTHORING.md first: its rules decide. Never state a base, a position, a PubMed number or a fact from memory. What you could not open, you say you could not open.'

// ---- what was asked ---------------------------------------------------------
let asked = args
if (typeof asked === 'string' && /^\s*[[{]/.test(asked)) { try { asked = JSON.parse(asked) } catch (e) { /* a name */ } }
const family = asked && Array.isArray(asked.parts) ? asked.source || '' : ''
const wanted = (Array.isArray(asked) ? asked : (asked && asked.parts) || [asked])
  .map((x) => (typeof x === 'string' ? { name: x.trim() } : x || {}))
  .filter((x) => x.name)
if (!wanted.length) return { error: 'give a slug, { name, sequence?, type?, refs? }, or an array of them' }

// ---- the forms the agents answer in -----------------------------------------
const text = { type: 'string' }
const texts = { type: 'array', items: text }
const whole = { type: 'integer' }
const list = (properties, required) => ({ type: 'array', items: { type: 'object', properties, required } })
const form = (properties, required) => ({ type: 'object', properties, required })
const PAPER = { type: 'string', pattern: '^(pmid:[0-9]+|doi:10\\..+)$', description: 'pmid:123, or doi:10... when PubMed does not have it' }

const RESOLVED = form({
  parts: list({ asked: { ...text, description: 'the name as it was asked' }, name: text, slug: text, exists: { type: 'boolean' }, part: { type: 'object', additionalProperties: true }, resembles: text }, ['asked', 'name', 'slug', 'exists']),
}, ['parts'])

const SOURCE = form({
  verified: { type: 'boolean', description: 'the whole sequence was fetched from the record and is identical' },
  sequence: { type: 'string', description: 'the sequence as fetched' },
  source: { type: 'object', additionalProperties: true, description: 'the field "source" as AUTHORING.md section 2 shows it: record, title, start, end, strand' },
  other_records: { type: 'array', items: { type: 'object', additionalProperties: true } },
  source_note: text,
  closest_deposit: { type: 'string', description: 'instead of a source when the closest record differs: which, and where' },
  records: texts,
  doubts: { ...texts, description: 'foreign pieces, wrong strand, wrong ends, another element than the name says' },
  resembles: { ...texts, description: 'for each part of the catalog that shares sequence with it: what the shared piece is, and which of the two is at fault if one is' },
  not_opened: texts,
}, ['verified', 'doubts'])

const RESEARCH = form({
  facts: list({ part: text, fact: text, paper: PAPER, quote: text, where: text, read: { enum: ['full_text', 'abstract'] } }, ['part', 'fact', 'paper', 'quote', 'read']),
  elements: list({ part: text, name: text, motif: text, paper: PAPER, shown_by: { type: 'string', description: 'the experiment that gives its ends, or "consensus"' } }, ['part', 'name', 'motif', 'paper']),
  advice: { ...texts, description: 'another name, other ends, a piece that is used alone, parts always used together, a partner that is missing: with the evidence' },
  not_opened: list({ paper: PAPER, for: text }, ['paper', 'for']),
}, ['facts', 'elements', 'not_opened'])

// A part file (FORMAT.md). plasmidpedia check schema has the last word; this keeps the shape.
const PROPOSAL = form({
  part: {
    type: 'object',
    additionalProperties: true,
    properties: {
      name: text, synonyms: texts, description: text, type: text, subtypes: texts, hosts: texts, genbank_type: text, source: { type: 'object', additionalProperties: true }, other_records: { type: 'array', items: { type: 'object', additionalProperties: true } }, source_note: text, closest_deposit: text, records: texts,
      links: { type: 'object', additionalProperties: true },
      features: list({ name: text, type: text, start: whole, end: whole, strand: { enum: [1, -1] }, note: text, papers: { type: 'array', items: PAPER } }, ['name', 'type', 'start', 'end']),
      statements: list({
        id: text, type: text, says: text, value: { type: 'object', additionalProperties: true }, paper: PAPER, quote: text, section: text, figure: text, table: text, page: text,
        read: { enum: ['full_text', 'abstract', 'none'] }, confidence: { enum: ['low', 'medium', 'high'] }, status: { enum: ['pending', 'sources-pending'] }, by: text,
      }, ['id', 'type', 'says', 'confidence', 'status']),
      references: { type: 'array', items: PAPER },
    },
    required: ['name', 'description', 'type', 'genbank_type', 'references'],
  },
  bases: list({ feature: text, bases: text }, ['feature', 'bases']),
  for_a_person: { ...texts, description: 'what AUTHORING.md section 10 leaves to a person: another name, other ends, splitting or joining, a doubtful source' },
}, ['part', 'bases', 'for_a_person'])

const CITATIONS = form({
  wrong: list({ where: { type: 'string', description: 'the feature name or the statement id' }, why: text }, ['where', 'why']),
}, ['wrong'])

// ---- 1. what the catalog has ------------------------------------------------
phase('Resolve')
const { parts: known } = await agent(
  `For each of these parts: ${JSON.stringify(wanted.map((x) => x.name))}\n` +
  `find its file parts/<slug>.json by its slug, its name or a synonym (grep in parts/). If it exists, return the whole file as "part", and as "resembles" what this prints:\n` +
  `  ${RUN} overlap --slug <slug>\n` +
  'If it does not, set exists to false and give it a slug in the style of the other files. Invent nothing.',
  { schema: RESOLVED, label: 'resolve', phase: 'Resolve', model: 'haiku' },
)
const parts = wanted.map((x, i) => ({ ...x, ...(known.find((k) => k.asked === x.name) || known[i] || { slug: x.name, exists: false }) }))
log(parts.map((p) => `${p.slug}: ${p.exists ? 'in the catalog' : 'new'}`).join(', '))

// ---- 2. the record each sequence comes from ---------------------------------
async function findSource(p) {
  const stored = (p.part && p.part.sequence) || p.sequence
  p.source = await agent(
    `${RULES}\n\nFind the public record that the sequence of the part "${p.name}" comes from, fetch it, and compare the bases.\n` +
    (stored ? `The sequence to trace: ${stored}\n` : 'There is no sequence yet: take it from the record that first describes the part, or from the oldest sound deposit.\n') +
    (p.part ? `The file says now: ${JSON.stringify(p.part.source || 'no source')}. Confirm it, or correct it.\n` : '') +
    (p.refs && p.refs.length ? `Start from: ${[].concat(p.refs).join(', ')}.\n` : '') +
    `\n  ${RUN} find-source --help      # by slug or sequence, against records you name or by a search; if the search is interrupted, take it up again with --rid\n\n` +
    'The whole sequence has to match, not a piece of it. A migrated or copied sequence can carry pieces of a vector, have wrong ends or read the wrong strand: say so in "doubts".\n' +
    (p.resembles ? `A shared piece of 16 bases or more is no chance. Explain each of these:\n${p.resembles}\n` : ''),
    { schema: SOURCE, label: `source:${p.slug}`, phase: 'Source' },
  )
  log(`${p.slug}: ${p.source && p.source.verified ? JSON.stringify(p.source.source) : 'no source confirmed'}`)
}
await parallel(parts.map((p) => () => findSource(p)))

// ---- 3. the literature, once ------------------------------------------------
phase('Research')
const research = await agent(
  `${RULES}\n\nRead what is published about ${parts.map((p) => `"${p.name}" (${(p.part && p.part.type) || p.type || 'its type is for you to find'})`).join(', ')}${family ? `, described in ${family}` : ''}.\n` +
  'Collect, each with the paper and its own words:\n' +
  '- facts somebody needs to choose or use the part. schema/statement_types.json lists the kinds, and "datasheet_slot" marks those that count most;\n' +
  '- the functional elements inside a DNA part (boxes, operators, start of transcription, hairpins), and the experiment that gives their ends. Not for a protein: its domains come from UniProt;\n' +
  '- where it comes from, its usual name and synonyms, its closest variants and the partners it needs.\n' +
  `A paper may be on this computer already: ${RUN} papers resolve --json --pmid <number>. A fact read in an abstract only is marked so. Papers you needed and could not open go in "not_opened".`,
  { schema: RESEARCH, label: 'research', phase: 'Research' },
)
if (!research) return { error: 'the literature search ended without an answer' }
log(`${research.facts.length} facts, ${research.elements.length} elements, ${research.not_opened.length} papers could not be opened`)

// ---- 4 and 5. the proposal, checked -----------------------------------------
const complement = { A: 'T', T: 'A', G: 'C', C: 'G' }
const reverse = (s) => s.split('').reverse().map((c) => complement[c] || c).join('')

/** Features that lie outside the sequence, or whose bases are not the ones the author read there. */
function misplaced({ part, bases }, sequence) {
  const read = Object.fromEntries(bases.map((b) => [b.feature, b.bases.toUpperCase()]))
  return (part.features || []).flatMap((f) => {
    const there = sequence.slice(f.start, f.end)
    if (f.start < 0 || f.end > sequence.length || f.start >= f.end) return [`${f.name}: ${f.start}..${f.end} is outside the ${sequence.length} bases`]
    const want = f.strand === -1 ? reverse(there) : there
    return read[f.name] === want ? [] : [`${f.name}: ${f.start}..${f.end} reads ${want}, not ${read[f.name] || '(no bases given)'}`]
  })
}

async function propose(p) {
  const sequence = ((p.part && p.part.sequence) || p.sequence || (p.source && p.source.sequence) || '').toUpperCase()
  if (!sequence) return { slug: p.slug, error: 'no sequence was found' }
  const mine = (x) => !x.part || [p.slug, p.name].some((n) => n.toLowerCase() === x.part.toLowerCase())
  const write = (again) => agent(
    `${RULES} FORMAT.md describes every field.\n\nWrite the part file of "${p.name}" from what was found, without its sequence.\n` +
    `Sequence (${sequence.length}, counted from 0, the end not included): ${sequence}\n` +
    `Its source: ${JSON.stringify(p.source)}\n` +
    `What was read: ${JSON.stringify({ facts: research.facts.filter(mine), elements: research.elements.filter(mine), advice: research.advice, not_opened: research.not_opened })}\n` +
    (p.part ? `The file now: ${JSON.stringify({ ...p.part, sequence: undefined })}\nA statement with status "verified" stays as it is. Give a new one its own id.\n` : 'The part is new.\n') +
    'In "bases", write for each feature the bases it covers, read on its own strand: they are compared with the sequence.\n' +
    'A statement says no more than its quote. Its status is "pending", or "sources-pending" when only an abstract or nothing could be read and it needs more. Leave out what nothing supports.' +
    (again ? `\n\nYour last version had these faults. Correct them, or drop what cannot be corrected:\n${again}` : ''),
    { schema: PROPOSAL, label: `propose:${p.slug}`, phase: 'Propose' },
  )
  let proposal = await write()
  let faults = []
  for (let round = 0; proposal && round < 2; round++) {
    const cited = {
      features: (proposal.part.features || []).map((f) => ({ name: f.name, note: f.note, papers: f.papers })),
      statements: (proposal.part.statements || []).map((s) => ({ id: s.id, says: s.says, paper: s.paper, quote: s.quote })),
    }
    const second = await agent(
      `${RULES}\n\nSomebody else wrote this about the part "${p.name}". Try to prove it wrong: open each paper, see that it exists and is the one meant, that the quote stands in it, and that the sentence says no more than the quote. Return only what is wrong. What you could not open is not wrong: leave it out.\n${JSON.stringify(cited)}`,
      { schema: CITATIONS, label: `check:${p.slug}`, phase: 'Check' },
    )
    faults = [...misplaced(proposal, sequence), ...(second ? second.wrong.map((w) => `${w.where}: ${w.why}`) : ['the citations were not checked'])]
    log(`${p.slug}: ${faults.length} faults`)
    if (!faults.length || round === 1) break
    proposal = (await write(faults.join('\n'))) || proposal
  }
  if (!proposal) return { slug: p.slug, error: 'no proposal was written' }
  const sound = p.source && p.source.verified && !p.source.doubts.length
  return {
    slug: p.slug,
    exists: p.exists,
    part: { slug: p.slug, ...proposal.part, molecule: /[^ACGTUN]/.test(sequence) ? 'protein' : 'DNA', sequence },
    faults,
    for_a_person: [...proposal.for_a_person, ...(sound ? [] : ['the source of the sequence is not confirmed', ...((p.source && p.source.doubts) || [])])],
    resembles: (p.source && p.source.resembles) || [],
  }
}
const proposals = await parallel(parts.map((p) => () => propose(p)))

return { proposals: proposals.filter(Boolean), wanted_papers: research.not_opened, advice: research.advice || [] }
