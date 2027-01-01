// The white box of a card: what differs in this copy of the part, and what else was found about it.
// The changes stand in a line, each a button that shows it on the map and says more.
import { briefly, inPapers } from "./changes.js";
import { noteOf } from "./notes.js";
import { page } from "./state.js";
import { bare, place, sourceOf } from "./text.js";
const { esc, num } = Site;

/** The findings that are about the copy itself, and not about a piece of it elsewhere. */
export const IS_DIFFERENCE = new Set(["difference", "piece", "named"]);

/** A story is about the part as it usually is: on a copy that differs, the card says so. */
export const isChanged = (item) => !!item.unlike || !!item.left || item.kids.some((k) => k.differs);

export function yourCopy(item, findings) {
  const marks = item.kids.filter((k) => k.differs), picked = marks.find((k) => item.kids.indexOf(k) === page.sub);
  const rest = findings.map((f) => findingText(f, item, marks)).join("")
    || (!findings.length && !marks.length && item.unlike && !item.left ? `<p>${esc(item.unlike)}</p>` : "");
  if (!item.left && !marks.length && !rest) return "";
  const others = page.items.some((x) => x !== item && x.slug === item.slug && x.left);
  return `<div class="mine"><div class="line"><b>Your copy</b>`
    + (item.left ? `<span>${whatIsLeft(item.left, others)}</span>` : "")
    + marks.map((mark) => markButton(mark, item, marks.length === 1)).join("") + "</div>"
    + (picked ? `<p class="told">${esc(markText(picked, item, marks.length === 1))} At ${place(picked)} of your plasmid.</p>` : "")
    + rest + "</div>";
}

function markButton(mark, item, alone) {
  const i = item.kids.indexOf(mark);
  return `<button data-kid="${i}"${i === page.sub ? ' aria-current="true"' : ""}>${esc(bare(mark.label))}</button>`
    + (alone ? `<span>${esc(briefly(mark))}</span>` : "");
}

/** What is said of the picked change. Of one alone, the line above has told the change already. */
const markText = (mark, item, alone) => alone && /instead/.test(briefly(mark)) ? inPapers(item.slug, mark).trim() : noteOf(item, mark);

/** How much of the part a piece is: "bases 12–141 of 141; the first 11 are missing". */
function whatIsLeft({ from, to, of, unit }, others) {
  const has = `${unit} ${num(from)}–${num(to)} of ${num(of)}`;
  if (others) return `this piece: ${has}`;            // in two pieces: what one lacks the other may have
  const end = (n, side) => n > 0 ? [`the ${side} ${n === 1 ? unit.slice(0, -1) : num(n)}`] : [];
  const lost = [...end(from - 1, "first"), ...end(of - to, "last")];
  const isOne = lost.length === 1 && Math.max(from - 1, of - to) === 1;
  return lost.length ? `${has}; ${lost.join(" and ")} ${isOne ? "is" : "are"} missing` : has;
}

// the positions of a piece, which the line above gives already
const POSITIONS = /^These [\d,]+ bp (?:encode residues|match positions) [\d,]+–[\d,]+ of .+?(?:, \d+% of it)?\.(?: |$)(?=[A-Z]|$)/;
const COUNT = /(?:^| )(?:One base differs|It differs in \d+ places)\./;

/** A finding without what the line of changes says already. Its title stands before it only where the text needs one. */
function findingText(finding, item, marks) {
  const isThisPiece = item.left && finding.kind === "piece";
  let text = finding.text;
  if (isThisPiece && finding.start === item.start && /^Matches part of/.test(finding.title)) {
    text = text.replace(POSITIONS, "");
    if (marks.length) text = text.replace(COUNT, "");
  }
  if (marks.length && IS_DIFFERENCE.has(finding.kind)) {
    const names = new Set(marks.map((k) => bare(k.label)));
    const isSaid = (sentence) => onlyLists(sentence, names) || (item.left && /^It also lacks its (?:first|last) /.test(sentence));
    text = text.split(/(?<=\.) (?=[A-Z\d])/).filter((sentence) => !isSaid(sentence)).join(" ");
  }
  const needsNoTitle = isThisPiece || text !== finding.text || !finding.title || /^Your copy (carries|has|lacks|differs)/.test(text);
  text = text.replace(/^Your copy differs from the catalog's .+? (in|at) (?=(?:at least )?\d)/, "It differs $1 ");
  if (!text.trim()) return "";
  return `<p>${needsNoTitle ? "" : `<b>${esc(finding.title)}.</b> `}${esc(text)}${sourceOf(finding)}</p>`;
}

/** Whether a sentence only lists changes that all stand in the line: "Your copy carries E164K and lacks base 12." */
function onlyLists(sentence, names) {
  const run = /^Your copy lacks (?:bases|residues) ([\d,]+)–([\d,]+)\.$/.exec(sentence);
  if (run) return names.has(`Δ${run[1]}-${run[2]}`.replace(/,/g, ""));
  if (!/^Your copy (?:carries|has|lacks) /.test(sentence) || /lacks (?:bases|residues)/.test(sentence)) return false;
  const changed = sentence.match(/\b[A-Z]\d+[A-Z*]|\b[acgt]-?\d+[acgt]\b/g) || [];
  const lost = [...sentence.matchAll(/lacks (?:base|residue) [A-Z]?([\d,]+)/g)].map((m) => m[1].replace(",", ""));
  const positions = new Set([...names].map((name) => name.replace(/^Δ[A-Z]?/, "")));
  return changed.length + lost.length > 0 && changed.every((name) => names.has(name)) && lost.every((n) => positions.has(n));
}
