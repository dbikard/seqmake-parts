// The annotation page: a plasmid goes to the engine, and its result is shown as a map over a sequence, with one list of the
// plasmid's features beside them. The box, files and drops are in ../../assets/site.js. Start reading here; then:
//   state.js     what the page holds                 features.js  the engine's result made into the map and the list
//   engine.js    the worker and its answers          card.js      a card of the list (copy.js, notes.js, protein.js, changes.js)
//   viewer.js    the map and the sequence            below.js     what stands below the list
import { showFileCheck, showFindings, showUnexplained } from "./below.js";
import { cardHtml } from "./card.js";
import { annotate, on, remind, start } from "./engine.js";
import { prepare } from "./features.js";
import { loadNotes } from "./notes.js";
import { findProtein, proteinAnswered } from "./protein.js";
import { page } from "./state.js";
import { say, showResult } from "./status.js";
import { $, bare } from "./text.js";
import { askFrames, framesAnswered, mount, point, unmount, update } from "./viewer.js";
const { num } = Site;

// ---------------------------------------------------------------- a plasmid comes in

function take(name, bytes, circular = true) {
  const head = new Uint8Array(bytes.slice(0, 5));
  // a GenBank or SnapGene file says itself whether it is circular
  const tells = head[0] === 9 || new TextDecoder().decode(head) === "LOCUS";
  page.input = { name, bytes, circular, tells };
  page.showFromFile = true;
}

const happened = (what) => document.dispatchEvent(new Event(what));      // for count.js, which learns only that it happened

function give(name, bytes, circular) {
  take(name, bytes, circular);
  annotate();
  happened("plasmid-annotated");
}

async function example() {
  try {
    take("", await (await fetch("example-pUC19.fasta")).arrayBuffer());
    annotate();
    happened("example-annotated");
  } catch {
    say("The example could not be loaded. Check your connection.", true);
  }
}

/** The plasmid that another page of the site handed over, with its result when it was annotated there. */
async function takeOver() {
  history.replaceState(null, "", location.pathname);
  const plasmid = await Site.taken();
  if (!plasmid) return;
  const { name, bytes, circular, json, cards } = plasmid;
  if (!json) { give(name, bytes, circular); return; }
  take(name, bytes, circular);
  page.cards = cards;
  show(JSON.parse(json));
  remind();
  happened("plasmid-annotated");
}

// ---------------------------------------------------------------- the result

function show(result) {
  const { insights, parts, topology } = result, { map_check: fileCheck = null, short_gaps: short = [] } = insights;
  const name = result.name === "sequence" ? "Your sequence" : result.name;
  page.result = result;
  page.picked = page.sub = null;
  page.showMinor = false;
  unmount();
  showResult(true);
  document.title = `${name}, annotated`;
  $("rname").textContent = name;
  $("rmeta").textContent = `${num(result.length)} bp, ${topology}`;
  $("rnotes").replaceChildren(...result.notes.map((note) => Object.assign(document.createElement("li"), { textContent: note })));
  $("rnotes").hidden = !result.notes.length;
  $("topology").hidden = !!page.input?.tells;
  $("topology").textContent = `Annotate as ${topology === "circular" ? "linear" : "circular"}`;
  const fromFile = (fileCheck?.only_yours || []).filter((x) => x.drawn).length, minor = parts.filter((p) => p.minor).length;
  offerToShow($("theirs"), $("filenames"), page.showFromFile, fromFile, "only in your file");
  offerToShow($("lesser"), $("minor"), false, minor, "minor");
  showUnexplained(result.beside, short);
  showFileCheck(fileCheck);
  draw();
  const slug = Site.params().get("part");
  if (slug) openCard((x) => x.slug === slug);
  offerDownload(null);
  $("panel").scrollTop = 0;
  scrollTo(0, 0);
  $("rname").focus({ preventScroll: true });
}

/** A box to tick, for features that are not always shown. */
function offerToShow(label, box, checked, n, what) {
  label.hidden = !n;
  box.checked = checked;
  label.lastChild.textContent = `Show ${num(n)} ${what}`;
}

/** The annotated file. It comes a moment after the map: until then, and with ``null``, the button waits. */
function offerDownload(genbank) {
  const button = $("dlgb");
  if (button.href) URL.revokeObjectURL(button.href);
  button.setAttribute("aria-disabled", !genbank);
  if (!genbank) { button.removeAttribute("href"); return; }
  button.href = URL.createObjectURL(new Blob([genbank], { type: "text/plain" }));
  button.download = (page.result.molecule.name || "annotated") + ".gb";
}

/** Draws the map and the list, with the same card open as before. */
function draw() {
  prepareAgain();
  showFindings(page.result.insights.findings);
  showList();
  mount(clicked);
  if (page.picked !== null) point();
}

/** Other open reading frames, or the protein of one: the map and the list stay where they are. */
function reframe(changes) {
  Object.assign(page.result, changes);
  prepareAgain();
  showList();
  update();
  showUnexplained(changes.beside, page.result.insights.short_gaps || []);
  offerDownload(null);
  if (page.picked !== null) point();
}

function prepareAgain() {
  const was = page.items[page.picked];
  prepare(page.result);
  const i = was ? page.items.findIndex((x) => x.start === was.start && x.end === was.end && (x.exact === was.exact || (x.orf && was.orf))) : -1;
  page.picked = i < 0 ? null : i;
  page.sub = null;
}

// ---------------------------------------------------------------- the list: every feature once, in map order

function showList() {
  const { items, picked, sub } = page;
  Site.ink(picked === null ? "" : items[picked].type);
  $("nfeats").textContent = `Features (${items.length})`;
  $("feats").innerHTML = items.map(cardHtml).join("");
  if (sub !== null && !items[picked].kids[sub].differs) loadNotes(() => { if (page.sub !== null) showList(); });
}

/** Opens a card, or a sub-feature in it, and closes the one that was open. */
function pick(i, sub = null) {
  page.picked = i;
  page.sub = sub;
  point();
  showPicked();
}

/** The list with the picked card scrolled into view. */
function showPicked() {
  showList();
  if (page.picked === null) return;
  const panel = $("panel"), open = $("feats").querySelector(".open"), target = open.querySelector("[data-kid][aria-current]") || open;
  if (getComputedStyle(panel).overflowY === "auto") panel.scrollTop += target.getBoundingClientRect().top - panel.getBoundingClientRect().top;
}

/** A feature was clicked on the map. */
function clicked(at) {
  const { items, molecule } = page;
  const isClicked = (f) => f.start === at.start && f.end === at.end && (f.label === at.label || bare(f.label) === at.label);
  const feature = at && molecule.features.find(isClicked);
  const own = feature?.item ? items.indexOf(feature.item) : -1;
  const holder = own < 0 && feature ? items.findIndex((x) => x.kids.includes(feature)) : own;
  page.picked = holder < 0 ? null : holder;
  page.sub = own < 0 && holder >= 0 ? items[holder].kids.indexOf(feature) : null;
  showPicked();
}

/** Opens the card of the first item for which ``is`` holds, or the card it is a sub-feature of. False when there is none. */
function openCard(is) {
  const ofKid = (kid) => is({ slug: kid.slug, start: kid.start + 1, end: kid.end });
  const own = page.items.findIndex(is), i = own >= 0 ? own : page.items.findIndex((x) => x.kids.some(ofKid));
  if (i < 0) return false;
  pick(i, own >= 0 ? null : page.items[i].kids.findIndex(ofKid));
  return true;
}

/** Shows a stretch that a finding is about: the card of its feature, or when it is none, only its place on the map. */
function goTo(stretch) {
  const { start, end, slug } = stretch;
  if (openCard((x) => x.start === start && x.end === end) || (slug && openCard((x) => x.slug === slug))) return;
  const feature = { label: "This stretch", type: "misc_feature", strand: 0, start: start - 1, end, qualifiers: {}, color: Site.UNKNOWN };
  const molecule = page.molecule;
  page.picked = page.sub = null;
  showList();
  page.molecule = { ...molecule, features: [...molecule.features, feature] };
  mount(clicked);
  page.molecule = molecule;
  point(feature);
}

// ---------------------------------------------------------------- what the engine answers, and what the visitor does

on("result", show);
on("rest", ({ json }) => {              // what takes longer than the map
  const { restriction_sites: sites, genbank } = JSON.parse(json);
  page.result.restriction_sites = sites;
  offerDownload(genbank);
  update();
});
on("orfs", (answer) => { if (framesAnswered(answer)) reframe(JSON.parse(answer.json)); });
on("protein", (answer) => {
  if (!proteinAnswered(answer)) return;
  if (answer.error) showList(); else reframe(JSON.parse(answer.json));
});

Site.onPlasmid = give;
$("example").onclick = example;
$("filenames").onchange = () => {
  page.showFromFile = $("filenames").checked;
  askFrames();
  showFileCheck(page.result.insights.map_check);
};
$("minor").onchange = () => { page.showMinor = $("minor").checked; draw(); };
$("topology").onclick = () => { page.input.circular = page.result.topology !== "circular"; annotate(); };

$("panel").addEventListener("click", ({ target }) => {
  const button = target.closest("[data-find], [data-kid], [data-i], [data-f], [data-g]");
  if (!button) return;
  const { find, kid, i, f, g } = button.dataset;
  if (find !== undefined) { findProtein(page.items[page.picked]); showList(); }
  else if (kid) pick(page.picked, page.sub === +kid ? null : +kid);
  else if (i) pick(page.picked === +i ? null : +i);
  else if (f) goTo(page.result.insights.findings[+f]);
  else if (g) goTo(page.result.beside[+g]);
});
document.addEventListener("keydown", (e) => {
  if (!page.result || $("result").hidden || e.target.closest("input,textarea,select,dialog") || e.ctrlKey || e.metaKey || e.altKey) return;
  const n = page.items.length, { picked } = page;
  if (e.key === "Escape") pick(null);
  else if (e.key === "ArrowRight" && n) pick(picked === null ? 0 : (picked + 1) % n);
  else if (e.key === "ArrowLeft" && n) pick(picked === null ? n - 1 : (picked + n - 1) % n);
});

say("Loading the annotation engine…");
if (typeof WebAssembly === "object") {
  if ("serviceWorker" in navigator) navigator.serviceWorker.register("sw.js").catch(() => {});      // it keeps the engine for the next visit
  start();
} else {
  say("This browser cannot run the annotation engine. A current Firefox, Chrome, Edge or Safari can.", true);
}
if (Site.params().has("example")) example();
else if (Site.params().has("mine")) takeOver();
