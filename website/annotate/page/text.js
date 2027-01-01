// Small pieces of text and HTML that every part of the page writes.
const { esc, num } = Site;

export const $ = (id) => document.getElementById(id);

export const range = (o) => `${num(o.start)}–${num(o.end)}`;
/** Where a feature of the map is: it counts from 0, a reader from 1. */
export const place = (f) => f.end - f.start === 1 ? num(f.end) : `${num(f.start + 1)}–${num(f.end)}`;
export const list = (words) => words.length < 2 ? words.join("") : words.slice(0, -1).join(", ") + " and " + words.at(-1);

export const partUrl = (slug) => `../parts/${encodeURIComponent(slug)}/`;
export const link = (url, text) => `<a href="${esc(url)}" target="_blank" rel="noopener">${esc(text)}</a>`;
/** " (the source of a statement)", or nothing when it has none. */
export const sourceOf = (said) => said.url ? ` (${link(said.url, said.source)})` : "";

/** A button that opens the form of ../assets/suggest.js, filled in with what is known here. */
export function suggest(label, about, cls = "") {
  const data = Object.entries(about).filter(([, value]) => value).map(([key, value]) => `data-${key}="${esc(value)}"`);
  return `<button type="button" class="sugbtn ${cls}" ${data.join(" ")}>${label}</button>`;
}

/** A label without the number that tells two features of one name apart. */
export const bare = (label) => label.replace(/_\d+$/, "");
/** "bom (1-100)" says nothing to who does not know how long bom is: on the map a shortened part is "71% of bom", and its
 *  card has the positions. The file to download keeps them in the name. */
export const uncut = (label) => label.replace(/ ?\(\d+-\d+\)/, "").replace(/\(\d+-\d+, /, "(");
