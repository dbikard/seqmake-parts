// A part's sequence, with its sub-features on it, in the viewer the site shares with seqmake.
"use strict";
(() => {
  const { $, esc, num } = Site, box = $("#viewer");
  if (!box) return;
  const mol = JSON.parse($("script", box).textContent), unit = mol.kind === "protein" ? "residues" : "bases";
  const main = mol.features.find((f) => !f.parent), kids = mol.features.filter((f) => f.parent);
  if (main) main.part_type = box.dataset.t;
  if (!kids.length) $(".pnote").hidden = true;    // its space is kept for the note of a clicked sub-feature
  const picked = (f) => {
    const k = f && kids.find((q) => q.label === f.label && q.start === f.start);
    const note = k && [].concat(k.qualifiers?.note || []).join(" ");
    $(".pnote").innerHTML = k ? `<b>${esc(k.label)}</b>, ${k.end - k.start === 1 ? `${unit.slice(0, -1)} ${num(k.end)}` : `${unit} ${num(k.start + 1)}–${num(k.end)}`}${note ? `. ${esc(note)}` : ""}` : "";
  };
  const o = { selectMain: !mol.sites, bare: true, restrictionSites: mol.sites }, n = mol.length_bp || mol.watson.length, rows = Math.ceil(n / 70);
  // on a short part the sequence shows every sub-feature at once; a map would only repeat it.
  // The viewer has no map of a protein: it would draw the residues as single-stranded DNA.
  if (kids.length && n > 600 && mol.kind !== "protein") {
    SeqmakePartView.mount($(".pmap"), mol, { ...o, height: 240 + Math.min(460, 90 + rows * 46), panels: ["map", "sequence"], stacked: true, onSelect: picked });
    return Site.recount($(".pmap"));
  }
  // A clicked cut site opens its details under its line. Without room for them the viewer slides the line out of view.
  const lines = Math.ceil(n / Math.max(10, Math.floor($(".pseq").clientWidth / 10)));
  SeqmakePartView.mount($(".pseq"), mol, { ...o, height: mol.sites ? 233 + 27 * lines : Math.min(460, 90 + rows * (kids.length ? 46 : 22)), panels: ["sequence"], onSelect: picked });
  Site.recount($(".pseq"));
})();
