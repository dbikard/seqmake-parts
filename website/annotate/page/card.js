// A card of the list: its title, and when it is open, what is known of the feature.
import { IS_DIFFERENCE, isChanged, yourCopy } from "./copy.js";
import { isRelative } from "./features.js";
import { noteOf } from "./notes.js";
import { proteinText, searchNcbi } from "./protein.js";
import { page } from "./state.js";
import { bare, link, list, partUrl, place, range, sourceOf, suggest, uncut } from "./text.js";
const { esc, num, sign } = Site;

export function cardHtml(item, i) {
  const open = i === page.picked;
  const classes = `${item.type ? "i-" + item.type : ""}${open ? " open" : ""}${item.within ? " member" : ""}`;
  const isPart = item.slug || (item.drawn && !item.own);
  return `<li class="${classes}"><button data-i="${i}" aria-expanded="${open}">`
    + (item.type || item.orf || item.fusion ? sign(item.type || "protein") : "")
    + `<b>${title(item, open)}${!open && hasNoStart(item) ? ' <i class="diff">no start codon here</i>' : ""}</b>`
    + `<small>${item.minor ? "minor, " : ""}${range(item)}</small>`
    + (item.first && !open ? `<span>${isChanged(item) ? "Of the usual form: " : ""}${esc(item.story.hook)}</span>` : "")
    + `</button>${isPart ? "" : addPart(item)}${open ? `<div class="in">${inside(item)}</div>` : ""}</li>`;
}

// ---------------------------------------------------------------- the title

const ONE_CHANGE = /^(?:[A-Z]\d+[A-Z*]|[acgt]-?\d+[acgt]|\d+(?:_\d+)?(?:del)?ins.+|Δ.+|fs@\d+|start lost|\d+ (?:other )?changes?)$/;

/** "EMCV IRES (32insA)" as a title: the name of the part, and beside it, marked as such, what this copy has instead. */
function title(item, open) {
  const hasMore = !item.left && item.label !== item.exact && item.label.startsWith(item.exact);
  const gives = hasMore ? item.label.slice(item.exact.length) : "";       // " (AmpR)"
  const label = item.left ? uncut(item.exact) : gives ? item.exact : item.label;
  const share = item.left && !open ? ` <i class="part">${item.left.percent}% of the part</i>` : "";
  const asItIs = esc(label + gives) + share;
  const m = item.slug && /^(.+?) ?([[(])([^()[\]]+)([)\]])(_\d+)?$/.exec(label);
  if (!m) return asItIs;
  const [, name, opens, inside, closes, number = ""] = m, said = inside.split(", ");
  // changes of residues stand in [ ]: "dCas9 (D10A, N863A)" is a name
  if (opens === "(" && said.some((t) => /^[A-Z]\d+[A-Z*]$/.test(t))) return asItIs;
  const changes = said.filter((t) => ONE_CHANGE.test(t)), other = said.filter((t) => !ONE_CHANGE.test(t));
  if (!changes.length || (page.cards[item.slug]?.name || "").includes(opens + inside + closes)) return asItIs;
  return esc(name + (other.length ? ` ${opens}${other.join(", ")}${closes}` : "") + number + gives) + share
    + (open ? "" : ` <i class="diff">differs: ${esc(changes.join(", "))}</i>`);
}

/** A gene that cannot be read from its own start says so on the closed card too. */
const hasNoStart = (item) => item.slug && page.result.insights.findings.some((f) =>
  f.kind === "broken" && f.slug === item.slug && f.start === item.start && /has no start codon here/.test(f.title));

// ---------------------------------------------------------------- an open card

function inside(item) {
  if (item.orf) return ofFrame(item);
  if (item.fusion) {
    const own = item.fusion.length > 1 ? "Each has its" : "It has its";
    return `<p>One open reading frame that holds ${esc(list(item.fusion.map((x) => x.label)))}. ${own} own card below.</p>`;
  }
  if (item.own) return ofFileFeature(item);
  return item.drawn ? `<p>${esc(item.note)}</p>` : ofPart(item);
}

function ofFrame(item) {
  const { codons, strand, seq, at, yours, holds, protein } = item;
  return `<p>Open reading frame, ${num(codons)} codons, on the ${strand === "-" ? "reverse" : "forward"} strand: `
    + `from the ${esc(seq.slice(0, 3))} at ${num(at[0])} to the stop codon that ends at ${num(at[1])}.</p><p>`
    + (yours.length ? `Your file names a piece of it: ${esc(list(yours))}. ` : "")
    + (holds.length ? `The same frame holds ${esc(list(holds))}. No part here matches the rest.` : "No part here matches it.") + "</p>"
    + proteinText(item) + searchNcbi("blastp", protein, "protein");
}

function ofFileFeature(item) {
  const protein = item.protein || proteinIn(item);
  return `<p>Named by your file; no part here matches it${item.inside ? `. It lies in ${esc(item.inside)}` : ""}.</p>`
    + (item.protein ? proteinText(item) : "")
    + (protein ? searchNcbi("blastp", protein, "protein") : searchNcbi("blastn", bases(item), "stretch"));
}

function ofPart(item) {
  const card = page.cards[item.slug] || {}, { story } = item, findings = findingsAbout(item);
  const section = (heading, html) => html ? `<div><h2>${heading}</h2>${html}</div>` : "";
  const suggestion = story
    ? { suggest: "text", part: item.slug, name: story.common_name, field: "story", file: `stories/${story.key}.json`,
        now: `${story.hook} ${story.text}` }
    : { suggest: "part", part: item.slug, name: card.name };
  return (isRelative(item) ? `<p>The closest part here is ${esc(card.name)}:</p>` : "")
    + `<p>${esc(card.about || card.type || "")}</p>`
    + yourCopy(item, findings)
    + section("Copy number", copyNumber(item))
    + (story ? storyHtml(story, isChanged(item)) : "")
    + section("Sub-features", subfeatures(item))
    + `<p class="foot"><a href="${partUrl(item.slug)}">Part page</a>`
    + suggest("Suggest a correction", { ...suggestion, private: findings.map((f) => `${f.title}. ${f.text}`).join(" ") }) + "</p>";
}

/** The findings that belong in the card of a part. Where the part is here twice, not what differs in the other copy. */
function findingsAbout(item) {
  const hasItsCard = (slug) => page.items.some((x) => x.slug === slug);
  const isAbout = (f) => f.slug === item.slug
    || (f.slug && !hasItsCard(f.slug) && item.kids.some((k) => k.slug === f.slug && k.start < f.end && k.end >= f.start));
  const overOrigin = (o) => o.start > o.end;
  const isHere = (f) => overOrigin(item) || overOrigin(f) ? f.start === item.start : f.start <= item.end && f.end >= item.start;
  const isTwice = page.result.parts.filter((p) => p.slug === item.slug).length > 1;         // hidden ones too
  return page.result.insights.findings.filter((f) => isAbout(f) && (!isTwice || !IS_DIFFERENCE.has(f.kind) || isHere(f)));
}

/** What was measured for an origin: how many copies, of which plasmid, where. */
function copyNumber(item) {
  if (item.left) return "";
  return (page.result.insights.profile.copies || []).filter((c) => c.slug === item.slug).map((c) => {
    const where = c.plasmid.replace(/ \(.*\)$/, "") + (c.host ? ` in ${c.host}` : "") + (c.condition ? `, ${c.condition}` : "");
    return `<p><b>${esc(c.copies)}</b> ${esc(c.unit)}, measured for ${esc(where)}${sourceOf(c)}.</p>`;
  }).join("");
}

function storyHtml(story, changed) {
  return `<div class="story"><h3>${esc(story.hook)}</h3>`
    + `<p>${changed ? "This is about the usual form. Your copy differs from it. " : ""}${esc(story.text)}</p>`
    + `<p class="src">${story.original ? `Original paper: ${esc(story.original.citation)}. ` : ""}`
    + `Sources: ${story.sources.map((s) => link(s.url, s.label)).join(", ")}</p></div>`;
}

function subfeatures(item) {
  const rows = item.kids.map((kid, i) => {
    if (kid.differs) return "";               // those stand in the box of this copy
    const picked = i === page.sub, name = esc(bare(kid.label)), note = picked && noteOf(item, kid);
    return `<li class="deep${kid.deep}"><button data-kid="${i}"${picked ? ' aria-current="true"' : ""}>`
      + `<b>${name}</b><span>${place(kid)}</span></button>`
      + (kid.slug && kid.slug !== item.slug ? `<a href="${partUrl(kid.slug)}" aria-label="Part page of ${name}">Part page</a>` : "")
      + (note ? `<p>${esc(note)}</p>` : "") + "</li>";
  }).join("");
  return rows && `<ul class="plist">${rows}</ul>`;
}

// ---------------------------------------------------------------- a feature that is no part yet

/** The form to add it, filled in with what is known here. */
function addPart(item) {
  const hit = item.hit?.accession ? item.hit : null, isSame = hit && hit.same === hit.aligned && !hit.changes.length;
  return suggest("Add part", {
    suggest: "missing", private: bases(item), name: item.own ? item.label : hit ? hit.gene || hit.name : "",
    what: hit ? `${hit.name}, from ${hit.organism}` : "",
    source: hit ? `${isSame ? "" : "Closest protein: "}UniProt ${hit.accession}` : "",
  }, "btn");
}

const COMPLEMENT = { A: "T", T: "A", G: "C", C: "G", R: "Y", Y: "R", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D" };

/** The bases of an item, in its reading direction. */
function bases(item) {
  if (item.seq) return item.seq;
  const all = page.result.molecule.watson.toUpperCase(), { start, end } = item;
  const top = start <= end ? all.slice(start - 1, end) : all.slice(start - 1) + all.slice(0, end);
  return page.onMap.get(item)?.strand === -1 ? [...top].reverse().map((base) => COMPLEMENT[base] || base).join("") : top;
}

/** The protein of an open reading frame that lies in the feature. */
const proteinIn = ({ start, end }) => page.result.insights.unexplained.find(({ orf_aa: residues, rival_aa: rival, orf }) =>
  residues > 0 && !rival && orf && Math.min(...orf) >= start - 3 && Math.max(...orf) <= end + 3)?.protein;
