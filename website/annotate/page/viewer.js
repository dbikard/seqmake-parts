// The map above the sequence: seqmake's viewer (../../assets/seqmake-part-view.js), with its control of the open reading frames.
import { ask } from "./engine.js";
import { frames, framesWanted, page, pickedFeature, setFrames } from "./state.js";
const { num } = Site;

let viewer = null;
let asked = 0, lastAsked = 0;           // the frames asked for last: 0 when the engine has answered
let isDue = false;

/** Draws the plasmid anew. ``onSelect`` gets the feature that is clicked, or null. */
export function mount(onSelect) {
  const box = document.querySelector(".map"), height = Math.round(Math.min(600, box.clientWidth * .86)) + 400;
  viewer = SeqmakePartView.mount(box, molecule(), {
    height, panels: ["map", "sequence"], stacked: true, cutSitesOff: true, selectMain: false, bare: true,
    restrictionSites: cutSites(), onSelect, orfControl: frameControl(),
  });
  Site.recount(box);
}
export function unmount() { viewer = null; asked = 0; }

/** Other features in the same view. */
export function update() {
  viewer?.update({ molecule: molecule(), feature: key(pickedFeature()), orfControl: frameControl(), restrictionSites: cutSites() });
}
/** Points out a feature: the picked one, unless another is given. */
export const point = (feature = pickedFeature()) => viewer.select(key(feature));

const key = (feature) => feature ? { label: feature.label, start: feature.start, end: feature.end } : null;
/** The molecule without what only this page knows of its features. */
const molecule = () => ({ ...page.molecule, features: page.molecule.features.map(({ item, slug, deep, differs, ...feature }) => feature) });
/** Those of the enzymes most suppliers sell. They come a moment after the map. */
const cutSites = () => (page.result.restriction_sites || []).filter((enzyme) => enzyme.suppliers >= 6);

// ---------------------------------------------------------------- open reading frames

const frameControl = () => ({
  enabled: frames.shown, setEnabled: (shown) => changeFrames({ shown }),
  minLengthAa: frames.least, setMinLengthAa: (least) => changeFrames({ least }),
  altStarts: frames.alt, setAltStarts: (alt) => changeFrames({ alt }),
  count: page.result.orfs.length ? `(${page.result.orfs.length} unnamed)` : "", loading: !!asked, note: frameNote(page.result.orfs.length),
});

const frameNote = (n) => (n ? `${num(n)} on this map match${n === 1 ? "es" : ""} no part. ` : "")
  + (frames.least <= 75 ? "At this length, most are there by chance. " : "") + "Genes and proteins that match a part have its name instead.";

function changeFrames(change) {
  setFrames(change);
  askFrames();
}

/** Asks the engine for the frames of the present choice. One click may change two things: it is asked once. */
export function askFrames() {
  if (isDue) return;
  isDue = true;
  setTimeout(() => {
    isDue = false;
    asked = ++lastAsked;
    ask({ type: "orfs", id: asked, orfs: framesWanted() });
    update();
  });
}

/** Notes that the engine answered. False when other frames were asked for in the meantime. */
export function framesAnswered({ id }) {
  if (id !== asked) return false;
  asked = 0;
  return true;
}
