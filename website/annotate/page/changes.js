// Where a copy differs from its part: the marks of the map that are named like a mutation, and what is said of each.
import { page } from "./state.js";
import { bare } from "./text.js";
const { num } = Site;

// a residue changed (V163A), a base changed (a12g), something put in (32insA), and what else a label may call a change
const CHANGE = new RegExp("^(?:" + [
  "([A-Z])\\d+([A-Z*])", "([acgt])-?\\d+([acgt])", "(\\d+)ins([A-Z]+|\\d+(?:bp|aa))",
  "\\d+(?:_\\d+)?(?:del)?ins.+", "insertion \\(.+\\)", "Δ[A-Z*]?\\d+(?:-\\d+)?", "fs@\\d+", "start lost",
].join("|") + ")$");
const AMINO_ACIDS = {
  A: "Ala", C: "Cys", D: "Asp", E: "Glu", F: "Phe", G: "Gly", H: "His", I: "Ile", K: "Lys", L: "Leu",
  M: "Met", N: "Asn", P: "Pro", Q: "Gln", R: "Arg", S: "Ser", T: "Thr", V: "Val", W: "Trp", Y: "Tyr",
};

/** What a label says changed: residues or bases ``from`` and ``to``, or what was ``put`` in after position ``at``. */
function readChange(mark) {
  const [, residue, newResidue, base, newBase, at, put] = CHANGE.exec(bare(mark.label));
  return { residue, newResidue, base, newBase, at, put };
}

/** A mark of the map that names a change, and no part that happens to be named like one. */
export const isChange = (label) => CHANGE.test(bare(label));

/** The change as a sentence. */
export function inWords(mark) {
  const { residue, newResidue, base, newBase, at, put } = readChange(mark);
  if (at) {
    const inProtein = mark.type === "protein_domain" || /\[[^[\]]*ins/.test(mark.parent || "") || /aa$/.test(put);
    const n = /\d/.test(put) ? parseInt(put, 10) : put.length, unit = inProtein ? "residue" : "base";
    return `Your copy has ${n === 1 ? "an extra " + put : `${n} extra ${unit}s`} here, after ${unit} ${num(+at)} of the reference sequence.`;
  }
  if (!residue && !base) return "Your copy differs from the reference sequence here.";
  const here = newResidue === "*" ? "a stop codon" : newResidue ? AMINO_ACIDS[newResidue] : newBase.toUpperCase();
  return `Your copy has ${here} here. The reference sequence has ${residue ? AMINO_ACIDS[residue] : base.toUpperCase()}.`;
}

/** The change in a few words, beside its name. */
export function briefly(mark) {
  const { residue, newResidue, base, newBase, put } = readChange(mark);
  if (mark.label.startsWith("Δ")) return "missing";
  if (put) return !/\d/.test(put) && put.length === 1 ? `an extra ${put}` : `${put} put in`;
  if (newResidue === "*") return `stop codon instead of ${AMINO_ACIDS[residue]}`;
  if (residue) return `${AMINO_ACIDS[newResidue]} instead of ${AMINO_ACIDS[residue]}`;
  return base ? `${newBase.toUpperCase()} instead of ${base.toUpperCase()}` : "";
}

/** What differs in a copy is counted from the start of the part. Papers may count otherwise: E164K of a TEM beta-lactamase
 *  is their E166K, beside its active site E166. A card's numbering is a list of [first, last, offset]. */
export function inPapers(slug, mark) {
  const card = page.cards[slug], m = card?.scheme && /^(Δ?[A-Z*]?|fs@)(\d+)(?:-(\d+))?(.*)$/.exec(bare(mark.label));
  if (!m) return "";
  const numbers = [m[2], m[3]].filter(Boolean).map((n) => {
    const row = card.numbering.find(([first, last]) => +n >= first && +n <= last);
    return row ? +n - row[2] : 0;
  });
  if (numbers.includes(0) || numbers[0] === +m[2]) return "";
  return ` In papers: ${m[1]}${numbers.join("-")}${m[4]}, ${card.scheme}.`;
}

/** "T153 (M in EGFP)" of a published relative has the number of the papers, as the marks of a part do. */
export function residueInPart(slug, mark) {
  const card = page.cards[slug], m = card?.scheme && /^[A-Z](\d+) \([A-Z] in /.exec(bare(mark.label));
  const row = m && card.numbering.find(([first, last, offset]) => +m[1] + offset >= first && +m[1] + offset <= last);
  if (!row || !row[2]) return "";
  return `Number in the name: ${card.scheme}. Counted from the start of this part, it is residue ${num(+m[1] + row[2])}.`;
}
