// What the page holds: the plasmid that was given, what the engine said of it, and what is picked. Every module reads it here.

export const page = {
  input: null,            // {name, bytes, circular, tells}: the plasmid being looked at
  cards: {},              // slug -> part_card in plasmidpedia/website/annotate.py
  result: null,           // what the engine said of it, as annotate_page.py returns it
  items: [],              // the cards of the list, in map order (features.js)
  molecule: null,         // what the map draws
  onMap: new Map(),       // item -> its feature on the map
  picked: null,           // the open card: its place in items
  sub: null,              // the sub-feature picked in it: its place in the item's kids
  showMinor: false,
  showFromFile: true,     // the features that only the visitor's file has
};

/** The feature picked on the map: a card's own, or a sub-feature of it. */
export function pickedFeature() {
  if (page.picked === null) return null;
  const item = page.items[page.picked];
  return page.sub === null ? page.onMap.get(item) : item.kids[page.sub];
}

// The open reading frames to show. The choice is kept in this browser.
export const frames = { shown: true, least: 150, alt: false };
try { Object.assign(frames, JSON.parse(localStorage.getItem("orfs") || "{}")); } catch { /* the usual settings */ }

export function setFrames(change) {
  Object.assign(frames, change);
  try { localStorage.setItem("orfs", JSON.stringify(frames)); } catch { /* for this visit only */ }
}

/** The same, as the engine takes it. */
export const framesWanted = () => JSON.stringify({ ...frames, file: page.showFromFile });
