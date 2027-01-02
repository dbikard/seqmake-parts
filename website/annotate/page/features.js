// From what the engine said to what the page shows: the features of the map, and the items of the list, each with its card.
import { isChange } from "./changes.js";
import { page } from "./state.js";
import { bare, uncut } from "./text.js";

const DIFFERENT = "#d01c1c";            // where a copy is not like the part: a color of its own

const isMinor = (feature) => (feature.qualifiers?.tier || []).includes("minor");
/** A feature of the map, which counts from 0, and an item, which counts from 1, are in one place. */
const samePlace = (feature, item) => feature.start === item.start - 1 && feature.end === item.end;
const sits = (feature, item) => samePlace(feature, item) && (feature.label === item.exact || feature.label === item.label
  || bare(feature.label) === bare(item.exact || item.label));
const inOrder = (items) => items.sort((a, b) => a.start - b.start || b.end - a.end);

/** A relative the page names itself (PAmCherry1) is not the part it was found with (mCherry); a His tag of another length is one. */
export function isRelative(item) {
  const name = page.cards[item.slug]?.name;
  return !!name && !item.exact.startsWith(name) && !/^\d+xHis/.test(name);
}

/** Fills in the items of the list and the molecule of the map. */
export function prepare(result) {
  const { parts, insights } = result;
  const shownAs = namesOnTheMap(parts), nameOf = (label) => shownAs.get(label) || shownAs.get(bare(label)) || label;
  const openFrames = result.orfs.map((x) => ({ ...x, orf: true, exact: x.label }));
  const items = group(inOrder([...partItems(result, nameOf), ...fileItems(result), ...openFrames]), result);
  tellStories(items, insights.stories);

  const itemAt = (feature) => {
    const here = items.filter((x) => samePlace(feature, x));
    return here.find((x) => x.exact === feature.label || x.exact === bare(feature.label)) || here.find((x) => !x.own) || here[0];
  };
  const shade = (item) => item?.type ? { part_type: item.type } : { color: Site.UNKNOWN };
  const isShown = (f) => page.showMinor || !isMinor(f) || (!f.parent && itemAt(f)?.story);
  const features = result.molecule.features.filter(isShown).map((f) => {
    const { tier, ...qualifiers } = f.qualifiers || {}, feature = { ...f, qualifiers, label: nameOf(f.label) };
    if (!f.parent) { const item = itemAt(f); return { ...feature, ...shade(item), item }; }
    const differs = isChange(f.label) && !parts.some((p) => sits(f, p));
    return { ...feature, parent: nameOf(f.parent), ...(differs && { color: DIFFERENT, differs }) };
  });
  for (const item of items) {
    if (item.within) Object.assign(features.find((f) => f.parent && sits(f, item)), { item, ...shade(item) });
  }
  page.items = items;
  page.molecule = { ...result.molecule, features };
  page.onMap = new Map(features.filter((f) => f.item).map((f) => [f.item, f]));
  for (const item of items) {
    const feature = page.onMap.get(item);
    item.kids = !feature ? [] : item.fusion ? foundIn(item, features) : subfeatures(feature, features, result.length);
    for (const kid of item.kids) kid.slug = parts.find((p) => sits(kid, p))?.slug;
  }
}

/** The labels that read otherwise on the map: a piece by its share of the part, and a resistance gene by its own name and what it
 *  gives, "blaTEM-1 (AmpR)". Not for a piece, a broken copy or a relative under its own name. */
function namesOnTheMap(parts) {
  const names = new Map();
  for (const p of parts) {
    const card = page.cards[p.slug], own = card && (p.label === card.name || p.label.startsWith(card.name + " ["));
    if (p.left) names.set(p.label, `${p.left.percent}% of ${uncut(p.label)}`);
    else if (own && card.marker && !p.piece && !/stop codon|frame broken/.test(p.label)) names.set(p.label, `${p.label} (${card.marker})`);
  }
  return names;
}

/** The parts found, without the minor ones, unless one has a story that no other copy tells. */
function partItems({ parts, insights }, nameOf) {
  const told = new Set(insights.stories.map((s) => s.slug));
  const isShown = (p) => page.showMinor || !p.minor || (told.has(p.slug) && !parts.some((q) => q.slug === p.slug && !q.minor));
  return parts.filter(isShown).map((p) => ({ ...p, exact: p.label, label: nameOf(p.label), type: page.cards[p.slug]?.part_type }));
}

/** The features that only the visitor's file has. */
function fileItems({ insights, genes = [] }) {
  if (!page.showFromFile) return [];
  return (insights.map_check?.only_yours || []).filter((x) => x.drawn).map(({ yours, start, end, inside }) => {
    const gene = genes.find((g) => g.label === yours && g.start === start && g.end === end);
    return { own: true, label: yours, exact: yours, start, end, inside, ...(gene && { protein: gene.protein, known: gene.known, hit: gene.hit, marked: gene.marked }) };
  });
}

/** What gets a card. A part inside another known part is one of its sub-features. A fusion made on this plasmid has a
 *  card, and its parts have theirs below it. Whatever else the map draws has a card too. */
function group(items, { molecule, length }) {
  const features = molecule.features, holder = new Map(), made = [];
  const from = (start, end) => (end - start + length) % length;
  for (const item of items) {
    const feature = features.find((f) => f.parent && sits(f, item));
    if (!feature || features.some((f) => !f.parent && sits(f, item))) continue;
    const parent = features.find((f) => f.label === feature.parent && from(f.start, feature.start) <= from(f.start, f.end));
    if (parent) holder.set(item, parent);
  }
  for (const f of features) {
    if (f.parent || isMinor(f)) continue;
    const fusion = items.filter((x) => holder.get(x) === f), there = items.filter((x) => samePlace(f, x));
    const frame = there.find((x) => x.orf);               // a fusion with a stretch no part covers: its reading frame has the card
    if (frame && fusion.length) frame.fusion = fusion;
    if (there.length) continue;
    const item = { label: f.label, exact: f.label, start: f.start + 1, end: f.end, drawn: true };
    made.push(fusion.length ? { ...item, fusion } : { ...item, note: f.qualifiers?.note?.[0] || "" });
  }
  const members = new Set([...items, ...made].flatMap((x) => x.fusion || []));
  const isKnownPart = (feature) => items.some((x) => x.slug && sits(feature, x));
  const isSubfeature = (x) => holder.has(x) && x.slug && isKnownPart(holder.get(x));
  return inOrder([...items.filter((x) => !members.has(x) && !isSubfeature(x)), ...made]).flatMap((item) => {
    if (!item.fusion) return [item];
    for (const member of item.fusion) member.within = item;
    return [item, ...item.fusion.sort((a, b) => from(item.start, a.start) - from(item.start, b.start))];
  });
}

/** Gives each item the story of its part. A story told by two items is shown on the first one's closed card. */
function tellStories(items, stories) {
  const seen = new Set();
  for (const item of items) {
    const story = item.slug && !isRelative(item) && stories.find((s) => s.slug === item.slug);
    if (!story) continue;
    Object.assign(item, { story, first: !seen.has(story.key) });
    seen.add(story.key);
  }
}

/** The protein found in Swiss-Prot for the rest of a fusion, and where this copy differs from it. The parts in a fusion have their own cards. */
const foundIn = (item, features) => item.marked ? features.filter((f) => f.label === item.marked || (f.differs && f.parent === item.marked)) : [];

/** The sub-features of a feature, and theirs, in the order of the map: each place once, with how ``deep`` it lies. */
function subfeatures(feature, features, length) {
  const from = (start, end) => (end - start + length) % length, seen = new Set();
  const isNew = (f) => { const at = `${f.start}-${f.end}`; return !seen.has(at) && seen.add(at); };
  const inside = (parent, deep) => features
    .filter((f) => f.parent === parent.label && f !== parent && from(parent.start, f.start) <= from(parent.start, parent.end || length))
    .filter(isNew)
    .sort((a, b) => from(feature.start, a.start) - from(feature.start, b.start))
    .flatMap((f) => [Object.assign(f, { deep }), ...(deep < 3 ? inside(f, deep + 1) : [])]);
  return inside(feature, 0);
}
