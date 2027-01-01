// What a part says of its sub-features. The file of these notes is loaded when one is first looked at.
import { inPapers, inWords, residueInPart } from "./changes.js";
import { isRelative } from "./features.js";
import { bare } from "./text.js";

let notes = null, loading = null;       // slug -> {label: note}

/** Loads the notes once, then calls ``then``. Without a connection it is tried again at the next call. */
export function loadNotes(then) {
  if (notes) return;
  loading ||= fetch(Site.ROOT + "assets/subfeatures.json")
    .then((response) => { if (!response.ok) throw new Error(response.status); return response.json(); })
    .then((said) => { notes = said; then(); })
    .catch(() => { loading = null; });
}

/** What is said of a sub-feature of an item: what differs here, or what the part says of it, unless it is a relative of the part. */
export function noteOf(item, kid) {
  if (kid.differs) return inWords(kid) + inPapers(item.slug, kid);
  if (!notes) return "";
  const ofPart = (!isRelative(item) && notes[item.slug]) || {};
  return ofPart[kid.label] || ofPart[bare(kid.label)] || residueInPart(item.slug, kid);
}
