// The protein of a gene or an open reading frame: compared with Swiss-Prot on this computer, or looked for at NCBI, each when asked.
import { ask } from "./engine.js";
import { yourCopy } from "./copy.js";
import { framesWanted } from "./state.js";
import { link, list } from "./text.js";
const { esc, num, plural } = Site;

let lastSearch = null;        // {id, protein, waiting, failed}
let searches = 0;

export function findProtein({ protein, known }) {
  lastSearch = { id: ++searches, protein, waiting: true, failed: false };
  ask({ type: "protein", id: searches, protein, known: JSON.stringify(known), orfs: framesWanted() });
}

/** Notes the answer to a search. False for one that was not waited for. */
export function proteinAnswered({ id, error }) {
  if (!lastSearch?.waiting || lastSearch.id !== id) return false;
  Object.assign(lastSearch, { waiting: false, failed: !!error });
  return true;
}

/** What a card says of its protein. */
export function proteinText(item) {
  const { hit, protein } = item;
  if (hit?.accession) return closest(hit, yourCopy(item, []));
  if (hit) return "<p>No protein like it in the reviewed proteins this page can search. NCBI compares it with many more.</p>";
  const search = lastSearch?.protein === protein ? lastSearch : null;
  if (search?.waiting) return "<p>Looking for it…</p>";
  return `<div class="opt"><button class="btn" data-find aria-describedby="findnote">Find this protein</button><p id="findnote">`
    + (search?.failed ? "The search stopped. Check your connection and try again. " : "")
    + "Compares it, on your computer, with 173,000 reviewed proteins from UniProt. The first time this downloads 8 MB.</p></div>";
}

/** ``marks``: the line of changes, when the map shows them. */
function closest(hit, marks) {
  const { changes, also } = hit, more = changes.length - 12, told = changes.slice(0, 12).map(difference).join(", ");
  return `<p><b>Closest protein in Swiss-Prot: ${esc(hit.name)}</b>${hit.gene ? `, ${esc(hit.gene)}` : ""}, from ${esc(hit.organism)}. `
    + `${num(hit.same)} of ${num(hit.aligned)} aligned residues are identical, `
    + `over residues ${num(hit.from)}–${num(hit.to)} of ${num(hit.length)}.</p>`
    + (also.length ? `<p>The protein of ${esc(list(also))} fits equally well.</p>` : "")
    + (marks || !changes.length ? "" : `<p>Differences: ${esc(told)}${more > 0 ? ` and ${num(more)} more` : ""}.</p>`)
    + marks
    + `<p>${link(`https://www.uniprot.org/uniprotkb/${encodeURIComponent(hit.accession)}`, `UniProt ${hit.accession}`)}</p>`;
}

function difference({ kind, from, at, to, residues }) {
  if (kind === "change") return `${from}${at}${to}`;
  if (kind === "missing") return `${at}${to > at ? `–${to}` : ""} missing`;
  return `${plural(residues.length, "residue")} more after ${at}`;
}

/** The form that sends a sequence to NCBI, and only when pressed. ``what``: "protein" or "stretch", as the button calls it. */
export function searchNcbi(program, query, what) {
  const fields = { CMD: "Put", PROGRAM: program, DATABASE: program === "blastn" ? "nt" : "nr", QUERY: query };
  const sent = what === "protein" ? "this protein sequence" : `these ${num(query.length)} bases`;
  return `<form method="post" action="https://blast.ncbi.nlm.nih.gov/Blast.cgi" target="_blank" rel="noopener">`
    + Object.entries(fields).map(([name, value]) => `<input type="hidden" name="${name}" value="${esc(value)}">`).join("")
    + `<button class="btn" title="Sends ${sent} to NCBI and opens the results in a new tab">Search at NCBI (sends this ${what})</button></form>`;
}
