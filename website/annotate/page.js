// The annotation page: the worker that runs the engine, and the result, a map over a sequence with
// one list of the plasmid's features beside them. The box, files and drops are in ../assets/site.js.
"use strict";
(function () {
  const { esc, num, plural, sign } = Site;
  const $ = (id) => document.getElementById(id);
  const status = $("status");
  let busy = false, again = false, ready = false, lastId = 0, dlUrl = null, worker = null;
  let input = null;         // {name, bytes, circular}: the plasmid being looked at
  let cards = {};           // slug -> part_card in plasmidpedia/website/annotate.py
  let shown = null;         // the result on the page

  const range = (o) => `${num(o.start)}–${num(o.end)}`;
  const list = (a) => a.length < 2 ? a.join("") : a.slice(0, -1).join(", ") + " and " + a[a.length - 1];
  const out = (url, text) => `<a href="${esc(url)}" target="_blank" rel="noopener">${esc(text)}</a>`;
  const suggest = (label, about, cls = "") => `<button type="button" class="sugbtn ${cls}" ${Object.entries(about).filter(([, v]) => v)
    .map(([k, v]) => `data-${k}="${esc(v)}"`).join(" ")}>${label}</button>`;
  const partUrl = (slug) => `../parts/${encodeURIComponent(slug)}/`;

  function say(text, err) { status.textContent = text; status.classList.toggle("err", !!err); }
  function view(result) {
    $("start").hidden = result; $("result").hidden = !result;
    document.body.classList.toggle("full", result);
    if (!result) Site.ink("");
  }

  // ---------------------------------------------------------------- the engine
  let tries = 0;
  function start() {
    const mine = worker = new Worker("worker.js");
    worker.onmessage = (ev) => {
      if (worker !== mine) return;          // a late word from one that was given up
      const m = ev.data;
      if (m.type === "progress") progress(m.at);
      else if (m.type === "status") { if (!busy) say(m.text + " You can give your plasmid already."); }
      else if (m.type === "ready") {
        ready = true;
        cards = m.info.parts || {};
        progress(busy ? .93 : 1);
        keep(m.info.files).then(() => { if (!busy && !shown && !status.classList.contains("err")) say(`Ready. ${num(m.info.n_parts)} parts loaded.`); });
      } else if (m.type === "result") {
        if (m.id !== lastId) return;
        busy = false;
        if (again) { again = false; run(); return; }        // another plasmid came in meanwhile: this result is not shown
        const r = JSON.parse(m.json);
        if (r.error) { shown = null; view(false); say(r.error, true); return; }
        say(`Done in ${m.seconds} s, on your computer.`);
        show(r);
      } else if (m.type === "rest") {
        if (!shown || busy) return;             // it belongs to a plasmid that is being replaced
        const r = JSON.parse(m.json);
        shown.restriction_sites = r.restriction_sites; offer(r.genbank);
        if (map) update();        // they come a moment after the map
      } else if (m.type === "orfs") {
        if (m.id !== orfs.asked || busy || !shown) return;
        orfs.asked = 0; reframe(JSON.parse(m.json));
      } else if (m.type === "protein") {
        if (!shown || busy || m.id !== finding?.id) return;
        finding = { ...finding, id: 0, error: m.error };
        if (m.error) paint(false); else reframe(JSON.parse(m.json));
      } else if (m.type === "error") {
        if (m.boot && tries < 2) {          // one dropped download must not end the visit: start again, with a fresh worker
          tries++; worker.terminate(); worker = null;
          say("A download was interrupted. Trying again…");
          setTimeout(() => { start(); if (busy) { busy = false; again = false; run(); } }, 700 * tries);
          return;
        }
        if (m.id === QUIET || (shown && !busy)) return;         // what is on the page stays there
        busy = false;
        if (again && !m.boot) { again = false; run(); return; }
        again = false; view(false);
        const what = m.text.trim().split("\n").pop().slice(0, 200);
        say(m.boot ? m.text + " Check your connection and reload the page."
                   : `The annotation stopped on an unexpected problem. This is our fault, not your file’s: please tell us. (${what})`, true);
        if (!m.boot) status.insertAdjacentHTML("beforeend", " " + suggest("Report this problem", { suggest: "finding", part: "annotation page", field: "error", now: what }));
      }
    };
    worker.onerror = () => { busy = false; view(false); say("The annotation engine could not start. Try reloading the page, or another browser.", true); };
    worker.postMessage({ type: "boot" });
    remind();
  }
  // A plasmid that comes with its result (annotated on the homepage) is shown at once. The engine started here
  // goes over it quietly, so that it can answer for its open reading frames.
  const QUIET = -1;
  function remind() {
    if (!worker || !shown || busy) return;
    worker.postMessage({ type: "annotate", id: QUIET, name: input.name, bytes: input.bytes.slice(0), circular: input.circular, orfs: wanted() });
  }
  // "Ready" promises that the page works offline: wait until its files are kept. What was loaded before the service
  // worker was there, it takes from the browser's own cache.
  function keep(files) {
    if (!("serviceWorker" in navigator)) return Promise.resolve();
    return Promise.race([new Promise((ok) => setTimeout(ok, 8000)), navigator.serviceWorker.ready.then((r) => new Promise((ok) => {
      const c = new MessageChannel(); c.port1.onmessage = ok;
      r.active.postMessage({ keep: files }, [c.port2]);
    }))]);
  }
  function progress(at) {
    const b = $("bar"); b.firstElementChild.style.width = `${Math.round(100 * at)}%`; b.setAttribute("aria-valuenow", Math.round(100 * at));
    b.hidden = $("start").hidden || (at >= 1 && !busy);
  }
  say("Loading the annotation engine…");
  if (typeof WebAssembly !== "object") {
    say("This browser cannot run the annotation engine. A current Firefox, Chrome, Edge or Safari can.", true);
  } else {
    if ("serviceWorker" in navigator) navigator.serviceWorker.register("sw.js").catch(() => {});      // it keeps the engine for the next visit
    start();
  }

  function run() {
    if (!worker) { setTimeout(run, 150); return; }
    if (busy) { again = true; return; }
    busy = true; view(false);
    if (ready) progress(.93);
    say(ready ? "Annotating…" : "Got it. Annotating as soon as the engine has loaded…");
    const bytes = input.bytes.slice(0);
    worker.postMessage({ type: "annotate", id: ++lastId, name: input.name, bytes, circular: input.circular, orfs: wanted() }, [bytes]);
  }
  function give(name, bytes, circular) {
    take(name, bytes, circular); run(); happened("plasmid-annotated");
  }
  const happened = (what) => document.dispatchEvent(new Event(what));      // for count.js, which learns only that it happened
  function take(name, bytes, circular = true) {
    fromFile = true;
    const head = new Uint8Array(bytes.slice(0, 5));
    // a GenBank or SnapGene file says itself whether it is circular
    input = { name, bytes, circular, tells: head[0] === 9 || new TextDecoder().decode(head) === "LOCUS" };
  }
  Site.onPlasmid = give;
  async function example() {
    try { take("", await (await fetch("example-pUC19.fasta")).arrayBuffer()); run(); happened("example-annotated"); }
    catch (e) { say("The example could not be loaded. Check your connection.", true); }
  }
  $("example").onclick = example;
  const asked = Site.params();
  if (asked.has("example")) example();
  else if (asked.has("mine")) Site.taken().then((p) => {
    if (p?.json) { take(p.name, p.bytes, p.circular); cards = p.cards; show(JSON.parse(p.json)); remind(); happened("plasmid-annotated"); }
    else if (p) give(p.name, p.bytes, p.circular);
  });
  if (asked.has("mine")) history.replaceState(null, "", location.pathname);

  // ---------------------------------------------------------------- the result
  let items = [], mol = null, sel = null, kid = null, minor = false, map = null, toExact = null;
  // ---- open reading frames: seqmake's control in the sequence toolbar, its settings kept in this browser
  const orfs = { set: { shown: true, least: 150, alt: false }, asked: 0, last: 0, due: false };
  try { Object.assign(orfs.set, JSON.parse(localStorage.getItem("orfs") || "{}")); } catch { /* the usual settings */ }
  let fromFile = true;                     // whether the features only the visitor's file has are shown; a new plasmid starts with them
  const wanted = () => JSON.stringify({ ...orfs.set, file: fromFile });
  function setOrfs(change) {
    Object.assign(orfs.set, change);
    try { localStorage.setItem("orfs", JSON.stringify(orfs.set)); } catch { /* for this visit only */ }
    askFrames();
  }
  function askFrames() {
    if (orfs.due) return;
    orfs.due = true;                       // one click may set two things
    setTimeout(() => {
      orfs.due = false; orfs.asked = ++orfs.last;
      worker.postMessage({ type: "orfs", id: orfs.asked, orfs: wanted() });
      update();
    });
  }
  const orfControl = () => ({
    enabled: orfs.set.shown, setEnabled: (shown) => setOrfs({ shown }), minLengthAa: orfs.set.least, setMinLengthAa: (least) => setOrfs({ least }),
    altStarts: orfs.set.alt, setAltStarts: (alt) => setOrfs({ alt }), count: shown.orfs.length ? `(${shown.orfs.length} unnamed)` : "", loading: !!orfs.asked,
    note: (shown.orfs.length ? `${num(shown.orfs.length)} on this map match${shown.orfs.length === 1 ? "es" : ""} no part. ` : "") + (orfs.set.least <= 75 ? "At this length, most are there by chance. " : "") + "Genes and proteins that match a part have its name instead.",
  });
  const isMinor = (f) => (f.qualifiers?.tier || []).includes("minor");
  const bare = (label) => label.replace(/_\d+$/, "");

  // "bom (1-100)" says nothing to who does not know how long bom is: on the map a shortened part is "71% of bom", and its
  // card has the positions. The file to download keeps them in the name.
  const uncut = (label) => label.replace(/ ?\(\d+-\d+\)/, "").replace(/\(\d+-\d+, /, "(");
  // a resistance gene by its own name and what it gives: "blaTEM-1 (AmpR)". Not for a piece, a broken copy or a relative under its own name.
  function marked(parts) {
    const names = new Map();
    for (const p of parts) {
      const c = cards[p.slug], own = c && (p.label === c.name || p.label.startsWith(c.name + " ["));
      if (p.left) names.set(p.label, `${p.left.percent}% of ${uncut(p.label)}`);
      else if (own && c.marker && !p.piece && !/stop codon|frame broken/.test(p.label)) names.set(p.label, `${p.label} (${c.marker})`);
    }
    return names;
  }

  // a relative the page names itself (PAmCherry1) is not the part it was found with (mCherry); a His tag of another length is one
  const relative = (x) => { const n = cards[x.slug]?.name; return !!n && !x.exact.startsWith(n) && !/^\d+xHis/.test(n); };

  const sits = (f, x) => f.start === x.start - 1 && f.end === x.end && (f.label === x.exact || f.label === x.label || bare(f.label) === bare(x.exact || x.label));
  // What gets a card. A part inside another known part is one of its sub-features. A fusion made on this plasmid has a
  // card, and its parts have theirs below it. Whatever else the map draws has a card too.
  function group(r) {
    const all = r.molecule.features, holder = new Map(), made = [];
    for (const x of items) {
      const f = all.find((g) => g.parent && sits(g, x)), L = r.length;
      const up = f && !all.some((g) => !g.parent && sits(g, x)) && all.find((g) => g.label === f.parent && (f.start - g.start + L) % L <= (g.end - g.start + L) % L);
      if (up) holder.set(x, up);
    }
    for (const f of all) {
      if (f.parent || isMinor(f)) continue;
      const parts = items.filter((x) => holder.get(x) === f), there = items.filter((x) => x.start === f.start + 1 && x.end === f.end);
      const frame = there.find((x) => x.orf);                        // a fusion with a stretch no part covers: its reading frame has the card
      if (frame && parts.length) frame.fusion = parts;
      if (there.length) continue;
      const x = { label: f.label, exact: f.label, start: f.start + 1, end: f.end, drawn: true };
      made.push(parts.length ? { ...x, fusion: parts } : { ...x, note: f.qualifiers?.note?.[0] || "" });
    }
    const members = new Set([...items, ...made].flatMap((x) => x.fusion || [])), known = (f) => items.some((x) => x.slug && sits(f, x));
    items = [...items.filter((x) => !members.has(x) && !(holder.has(x) && x.slug && known(holder.get(x)))), ...made]
      .sort((a, b) => a.start - b.start || b.end - a.end)
      .flatMap((x) => {
        if (!x.fusion) return [x];
        for (const y of x.fusion) y.within = x;
        return [x, ...x.fusion.sort((a, b) => (a.start - x.start + r.length) % r.length - (b.start - x.start + r.length) % r.length)];
      });
  }

  function prepare(r) {
    const names = marked(r.parts), name = (l) => names.get(l) || names.get(bare(l)) || l;
    const told = new Set(r.insights.stories.map((s) => s.slug)), seen = new Set();
    items = r.parts.filter((p) => minor || !p.minor || (told.has(p.slug) && !r.parts.some((q) => q.slug === p.slug && !q.minor)))
      .map((p) => ({ ...p, exact: p.label, label: name(p.label), type: cards[p.slug]?.part_type }));
    for (const x of (r.insights.map_check?.only_yours || []).filter((y) => y.drawn && fromFile)) {
      const g = (r.genes || []).find((q) => q.label === x.yours && q.start === x.start && q.end === x.end);
      items.push({ own: true, label: x.yours, exact: x.yours, start: x.start, end: x.end, inside: x.inside, ...(g && { protein: g.protein, known: g.known, hit: g.hit }) });
    }
    for (const x of r.orfs) items.push({ ...x, orf: true, exact: x.label });
    items.sort((a, b) => a.start - b.start || b.end - a.end);
    group(r);
    for (const x of items) {
      const s = x.slug && !relative(x) && r.insights.stories.find((q) => q.slug === x.slug);
      if (s) { x.story = s; x.first = !seen.has(s.key); seen.add(s.key); }
    }
    // the item a feature of the map belongs to
    const itemOf = (f) => {
      const here = (x) => x.start === f.start + 1 && x.end === f.end;
      return items.find((x) => here(x) && (x.exact === f.label || x.exact === bare(f.label))) || items.find((x) => here(x) && !x.own) || items.find(here);
    };
    const shade = (x) => x?.type ? { part_type: x.type } : { color: Site.UNKNOWN };
    const features = r.molecule.features.filter((f) => minor || !isMinor(f) || (!f.parent && itemOf(f)?.story)).map((f) => {
      const q = { ...f.qualifiers }; delete q.tier;
      if (f.parent) return { ...f, qualifiers: q, label: name(f.label), parent: name(f.parent), ...(differs(f, r) ? { color: DIFFERENT, differs: true } : {}) };
      const x = itemOf(f);
      return { ...f, qualifiers: q, label: name(f.label), ...shade(x), item: x };
    });
    for (const x of items) if (x.within) Object.assign(features.find((f) => f.parent && sits(f, x)), { item: x, ...shade(x) });
    mol = { ...r.molecule, features };
    toExact = new Map(features.filter((f) => f.item).map((f) => [f.item, f]));
    for (const x of items) {
      const f = toExact.get(x), L = r.length, len = (a, b) => (b - a + L) % L, at = new Set();
      const inside = (g, deep) => features.filter((k) => k.parent === g.label && k !== g && len(g.start, k.start) <= len(g.start, g.end || L))
        .filter((k) => { const p = `${k.start}-${k.end}`; return !at.has(p) && at.add(p); })
        .sort((a, b) => len(f.start, a.start) - len(f.start, b.start)).flatMap((k) => [Object.assign(k, { deep }), ...(deep < 3 ? inside(k, deep + 1) : [])]);
      x.kids = !f || x.fusion ? [] : inside(f, 0);
      for (const k of x.kids) k.slug = r.parts.find((q) => sits(k, q))?.slug;
    }
  }

  // ---- map and sequence, kept on one feature
  const key = (f) => f && { label: f.label, start: f.start, end: f.end };
  const kidName = (f) => bare(f.label);
  // where this copy is not like the part: the only marks named like a mutation, in a color of their own
  const DIFFERENT = "#d01c1c", CHANGE = /^(?:([A-Z])\d+([A-Z*])|([acgt])-?\d+([acgt])|(\d+)ins([A-Z]+|\d+(?:bp|aa))|\d+(?:_\d+)?(?:del)?ins.+|insertion \(.+\)|Δ[A-Z*]?\d+(?:-\d+)?|fs@\d+|start lost)$/;
  const differs = (f, r) => CHANGE.test(bare(f.label)) && !r.parts.some((q) => sits(f, q));
  const AA = Object.fromEntries("A Ala C Cys D Asp E Glu F Phe G Gly H His I Ile K Lys L Leu M Met N Asn P Pro Q Gln R Arg S Ser T Thr V Val W Trp Y Tyr".match(/\w \w+/g).map((x) => x.split(" ")));
  function difference(k) {
    const [, a, b, c, d, at, put] = CHANGE.exec(kidName(k)), residues = k.type === "protein_domain" || /\[[^[\]]*ins/.test(k.parent || "") || /aa$/.test(put || "");
    if (at) {
      const n = /\d/.test(put) ? parseInt(put, 10) : put.length, unit = residues ? "residue" : "base";
      return `Your copy has ${n === 1 ? "an extra " + put : `${n} extra ${unit}s`} here, after ${unit} ${num(+at)} of the reference sequence.`;
    }
    if (!a && !c) return "Your copy differs from the reference sequence here.";
    return `Your copy has ${b === "*" ? "a stop codon" : b ? AA[b] : d.toUpperCase()} here. The reference sequence has ${a ? AA[a] : c.toUpperCase()}.`;
  }
  function briefly(k) {
    const [, a, b, c, d, , put] = CHANGE.exec(kidName(k));
    if (kidName(k).startsWith("Δ")) return "missing";
    if (put) return `${/\d/.test(put) ? put : put.length === 1 ? "an extra " + put : put} put in`.replace(/^(an extra .+) put in$/, "$1");
    return b === "*" ? `stop codon instead of ${AA[a]}` : a ? `${AA[b]} instead of ${AA[a]}` : c ? `${d.toUpperCase()} instead of ${c.toUpperCase()}` : "";
  }
  // What differs in a copy is counted from the start of the part. Papers may count otherwise: E164K of a TEM beta-lactamase
  // is their E166K, beside its active site E166.
  function inPapers(x, k) {
    const c = cards[x.slug], m = c?.scheme && /^(Δ?[A-Z*]?|fs@)(\d+)(?:-(\d+))?(.*)$/.exec(kidName(k));
    if (!m) return "";
    const said = [m[2], m[3]].filter(Boolean).map((n) => { const r = c.numbering.find(([a, b]) => +n >= a && +n <= b); return r ? +n - r[2] : 0; });
    if (said.includes(0) || said[0] === +m[2]) return "";
    return ` In papers: ${m[1]}${said.join("-")}${m[4]}, ${c.scheme}.`;
  }
  // "T153 (M in EGFP)" of a published relative has the number of the papers, as the marks of a part do
  function itsNumber(x, k) {
    const c = cards[x.slug], m = c?.scheme && /^[A-Z](\d+) \([A-Z] in /.exec(kidName(k)), r = m && c.numbering.find(([a, b, o]) => +m[1] + o >= a && +m[1] + o <= b);
    return r && r[2] ? `Number in the name: ${c.scheme}. Counted from the start of this part, it is residue ${num(+m[1] + r[2])}.` : "";
  }
  const differsTag = (what) => ` <i class="diff">differs: ${esc(what)}</i>`;
  // "EMCV IRES (32insA)" as a title: the name of the part, and beside it, marked as such, what this copy has instead
  const ONE_CHANGE = /^(?:[A-Z]\d+[A-Z*]|[acgt]-?\d+[acgt]|\d+(?:_\d+)?(?:del)?ins.+|Δ.+|fs@\d+|start lost|\d+ (?:other )?changes?)$/;
  function title(x, open) {
    const gives = !x.left && x.label !== x.exact && x.label.startsWith(x.exact) ? x.label.slice(x.exact.length) : "";       // " (AmpR)"
    const label = x.left ? uncut(x.exact) : gives ? x.exact : x.label, left = x.left && !open ? ` <i class="part">${x.left.percent}% of the part</i>` : "";
    const m = x.slug && /^(.+?) ?([[(])([^()[\]]+)([)\]])(_\d+)?$/.exec(label), said = m ? m[3].split(", ") : [];
    if (m && m[2] === "(" && said.some((t) => /^[A-Z]\d+[A-Z*]$/.test(t))) return esc(label + gives) + left;     // changes of residues stand in [ ]: "dCas9 (D10A, N863A)" is a name
    const other = said.filter((t) => !ONE_CHANGE.test(t)), diff = said.filter((t) => ONE_CHANGE.test(t));
    if (!diff.length || (cards[x.slug]?.name || "").includes(m[2] + m[3] + m[4])) return esc(label + gives) + left;
    return esc(m[1] + (other.length ? ` ${m[2]}${other.join(", ")}${m[4]}` : "") + (m[5] || "") + gives) + left + (open ? "" : differsTag(diff.join(", ")));
  }
  function whatIsLeft({ from, to, of, unit }, others) {
    const one = unit.slice(0, -1), few = (n, side) => `the ${side} ${n === 1 ? one : num(n)}`, lost = [from > 1 && few(from - 1, "first"), to < of && few(of - to, "last")].filter(Boolean);
    const said = lost.join(" and "), many = lost.length > 1 || from > 2 || of - to > 1;
    // in two pieces: what one lacks the other may have
    const has = `${unit} ${num(from)}–${num(to)} of ${num(of)}`;
    return others ? `this piece: ${has}` : has + (said ? `; ${said} ${many ? "are" : "is"} missing` : "");
  }
  // the positions a finding gives again
  const POSITIONS = /^These [\d,]+ bp (?:encode residues|match positions) [\d,]+–[\d,]+ of .+?(?:, \d+% of it)?\.(?: |$)(?=[A-Z]|$)/;
  // what the part says of a sub-feature; not for a relative of the part
  let notes = null, reading = null;
  const loadNotes = () => reading ||= fetch(Site.ROOT + "assets/subfeatures.json").then((r) => { if (!r.ok) throw new Error(r.status); return r.json(); })
    .then((d) => { notes = d; if (kid !== null) paint(false); }).catch(() => { reading = null; });
  function noteOf(x, k) {
    if (k.differs) return difference(k) + inPapers(x, k);
    if (!notes) { loadNotes(); return ""; }
    const of = notes[x.slug] || {}, n = relative(x) ? "" : of[k.label] || of[kidName(k)] || "";
    return n || itsNumber(x, k);
  }
  function clicked(k) {
    const f = k && mol.features.find((g) => g.start === k.start && g.end === k.end && (g.label === k.label || kidName(g) === k.label));
    const own = f?.item ? items.indexOf(f.item) : -1, top = own < 0 && f ? items.findIndex((x) => x.kids.includes(f)) : own;
    sel = top < 0 ? null : top; kid = own < 0 && sel !== null ? items[sel].kids.indexOf(f) : null;
    paint(true);
  }
  const drawn = () => ({ ...mol, features: mol.features.map(({ item, slug, deep, differs, ...f }) => f) });
  const cutSites = () => (shown.restriction_sites || []).filter((e) => e.suppliers >= 6);       // of the enzymes most suppliers sell
  function views() {
    // one viewer: the map above the sequence, one menu for both
    const box = document.querySelector(".map"), high = Math.round(Math.min(600, box.clientWidth * .86)) + 400;
    map = SeqmakePartView.mount(box, drawn(), { height: high, panels: ["map", "sequence"], stacked: true, cutSitesOff: true, selectMain: false, bare: true,
      restrictionSites: cutSites(), onSelect: clicked, orfControl: orfControl() });
    Site.recount(box);
  }
  function update() {                      // other features in the same views
    const x = sel === null ? null : items[sel], f = x && (kid === null ? toExact.get(x) : x.kids[kid]), feature = f ? key(f) : null, molecule = drawn();
    map.update({ molecule, feature, orfControl: orfControl(), restrictionSites: cutSites() });
  }
  function point() {
    const x = sel === null ? null : items[sel], f = x && (kid === null ? toExact.get(x) : x.kids[kid]);
    map.select(f ? key(f) : null);
  }
  function pick(i, k = null) { sel = i; kid = k; point(); paint(true); }

  // ---- the list: every feature once, in map order; the picked one opens in place
  const sources = (s) => `<p class="src">${s.original ? `Original paper: ${esc(s.original.citation)}. ` : ""}Sources: ${s.sources.map((x) => out(x.url, x.label)).join(", ")}</p>`;
  const DIFFERS = new Set(["difference", "piece", "named"]);
  // ---- a feature that is no part yet: the form to add it, filled in with what is known here
  const COMP = { A: "T", T: "A", G: "C", C: "G", R: "Y", Y: "R", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D" };
  function bases(x) {
    if (x.seq) return x.seq;
    const all = shown.molecule.watson.toUpperCase(), s = x.start <= x.end ? all.slice(x.start - 1, x.end) : all.slice(x.start - 1) + all.slice(0, x.end);
    return toExact.get(x)?.strand === -1 ? [...s].reverse().map((c) => COMP[c] || c).join("") : s;
  }
  function addPart(x) {
    const h = x.hit?.accession ? x.hit : null;
    return suggest("Add part", { suggest: "missing", private: bases(x), name: x.own ? x.label : h ? h.gene || h.name : "",
      what: h ? `${h.name}, from ${h.organism}` : "", source: h ? `${h.same === h.aligned && !h.changes.length ? "" : "Closest protein: "}UniProt ${h.accession}` : "" }, "btn");
  }
  // the protein of an open reading frame that lies in the feature
  const proteinIn = (x) => shown.insights.unexplained.find((g) => g.orf_aa > 0 && !g.rival_aa && g.orf && Math.min(...g.orf) >= x.start - 3 && Math.max(...g.orf) <= x.end + 3)?.protein;
  // sends a sequence to NCBI, and only when pressed
  const search = (program, query, what) => `<form method="post" action="https://blast.ncbi.nlm.nih.gov/Blast.cgi" target="_blank" rel="noopener">`
    + Object.entries({ CMD: "Put", PROGRAM: program, DATABASE: program === "blastn" ? "nt" : "nr", QUERY: query }).map(([k, v]) => `<input type="hidden" name="${k}" value="${esc(v)}">`).join("")
    + `<button class="btn" title="Sends ${what === "protein" ? "this protein sequence" : `these ${num(query.length)} bases`} to NCBI and opens the results in a new tab">Search at NCBI (sends this ${what})</button></form>`;
  // ---- the protein of an open reading frame, compared here with Swiss-Prot when asked
  let finding = null, asks = 0;            // {id, protein, error}: the last one asked for; id 0 when answered
  function find(x) {
    finding = { id: ++asks, protein: x.protein };
    worker.postMessage({ type: "protein", id: asks, protein: x.protein, known: JSON.stringify(x.known), orfs: wanted() });
    paint(false);
  }
  function protein(x) {
    const h = x.hit, mine = finding?.protein === x.protein, wait = mine && finding.id;
    if (h?.accession) {
      const c = h.changes, said = (d) => d.kind === "change" ? `${d.from}${d.at}${d.to}` : d.kind === "missing" ? `${d.at}${d.to > d.at ? `–${d.to}` : ""} missing` : `${plural(d.residues.length, "residue")} more after ${d.at}`;
      return `<p><b>Closest protein in Swiss-Prot: ${esc(h.name)}</b>${h.gene ? `, ${esc(h.gene)}` : ""}, from ${esc(h.organism)}. ${num(h.same)} of ${num(h.aligned)} aligned residues are identical, over residues ${num(h.from)}–${num(h.to)} of ${num(h.length)}.</p>`
        + (h.also.length ? `<p>The protein of ${esc(list(h.also))} fits equally well.</p>` : "")
        + (c.length ? `<p>Differences: ${esc(c.slice(0, 12).map(said).join(", "))}${c.length > 12 ? ` and ${num(c.length - 12)} more` : ""}.</p>` : "")
        + `<p>${out(`https://www.uniprot.org/uniprotkb/${encodeURIComponent(h.accession)}`, `UniProt ${h.accession}`)}</p>`;
    }
    if (h) return "<p>No protein like it in the reviewed proteins this page can search. NCBI compares it with many more.</p>";
    if (wait) return "<p>Looking for it…</p>";
    return `<div class="opt"><button class="btn" data-find aria-describedby="findnote">Find this protein</button><p id="findnote">${mine && finding.error ? "The search stopped. Check your connection and try again. " : ""}Compares it, on your computer, with 173,000 reviewed proteins from UniProt. The first time this downloads 8 MB.</p></div>`;
  }
  const notRight = (fs) => suggest("Not right?", { suggest: "finding", part: fs[0].slug || "annotation page", field: "result on the annotation page", private: fs.map((f) => `${f.title}. ${f.text}`).join(" ") });
  // a finding belongs in the card of its part, or of the feature that holds the part
  const about = (q, x) => q.slug && (q.slug === x.slug || (!items.some((y) => y.slug === q.slug) && x.kids.some((k) => k.slug === q.slug && k.start < q.end && k.end >= q.start)));
  // What differs in this copy, and what else was found about it, in one white box. The changes stand in a line, each a
  // button that shows it on the map and says more; a sentence that only lists them again is left out.
  const LISTS = /^Your copy (?:carries|has|lacks) /;
  function yourCopy(x, own) {
    const marks = x.kids.filter((k) => k.differs), names = new Set(marks.map(kidName));
    const listed = (t) => {                // every change the sentence names is in the line above it
      const said = t.match(/\b[A-Z]\d+[A-Z*]|\b[acgt]-?\d+[acgt]\b/g) || [], gone = [...t.matchAll(/lacks (?:base|residue) [A-Z]?([\d,]+)/g)].map((m) => m[1].replace(",", ""));
      const run = /^Your copy lacks (?:bases|residues) ([\d,]+)–([\d,]+)\.$/.exec(t);
      if (run) return names.has(`Δ${run[1]}-${run[2]}`.replace(/,/g, ""));
      return LISTS.test(t) && said.length + gone.length > 0 && !/lacks (?:bases|residues)/.test(t) && said.every((n) => names.has(n)) && gone.every((n) => [...names].some((m) => m.replace(/^Δ[A-Z]?/, "") === n));
    };
    const short = (q) => {
      let t = q.text;
      if (x.left && q.kind === "piece" && q.start === x.start && /^Matches part of/.test(q.title)) t = t.replace(POSITIONS, "").replace(marks.length ? /(?:^| )(?:One base differs|It differs in \d+ places)\./ : "", "");
      if (marks.length && DIFFERS.has(q.kind)) t = t.split(/(?<=\.) (?=[A-Z\d])/).filter((u) => !listed(u) && !(x.left && /^It also lacks its (?:first|last) /.test(u))).join(" ");
      const plain = (x.left && q.kind === "piece") || t !== q.text || /^Your copy (carries|has|lacks|differs)/.test(q.text) || !q.title;
      t = t.replace(/^Your copy differs from the catalog's .+? (in|at) (?=(?:at least )?\d)/, "It differs $1 ");
      return t.trim() && `<p>${plain ? "" : `<b>${esc(q.title)}.</b> `}${esc(t)}${q.url ? ` (${out(q.url, q.source)})` : ""}</p>`;
    };
    const left = x.left ? `<span>${whatIsLeft(x.left, items.some((y) => y !== x && y.slug === x.slug && y.left))}</span>` : "";
    const chip = (k) => { const j = x.kids.indexOf(k); return `<button data-kid="${j}"${j === kid ? ' aria-current="true"' : ""}>${esc(kidName(k))}</button>${marks.length === 1 ? `<span>${esc(briefly(k))}</span>` : ""}`; };
    const on = marks.find((k) => x.kids.indexOf(k) === kid), rest = own.map(short).join("") || (!own.length && !marks.length && x.unlike && !x.left ? `<p>${esc(x.unlike)}</p>` : "");
    if (!left && !marks.length && !rest) return "";
    return `<div class="mine"><div class="line"><b>Your copy</b>${left}${marks.map(chip).join("")}</div>`
      + (on ? `<p class="told">${esc(marks.length === 1 && /instead/.test(briefly(on)) ? inPapers(x, on).trim() : noteOf(x, on))} At ${on.end - on.start === 1 ? num(on.end) : `${num(on.start + 1)}–${num(on.end)}`} of your plasmid.</p>` : "") + rest + "</div>";
  }
  // a story is about the part as it usually is: on a copy that differs, the card says so
  const changed = (x) => !!x.unlike || !!x.left || x.kids.some((k) => k.differs);
  function opened(x) {
    if (x.fusion && !x.orf) return `<div class="in"><p>One open reading frame that holds ${esc(list(x.fusion.map((y) => y.label)))}. ${x.fusion.length > 1 ? "Each has its" : "It has its"} own card below.</p></div>`;
    if (x.drawn && !x.own) return `<div class="in"><p>${esc(x.note)}</p></div>`;
    if (x.orf) return `<div class="in"><p>Open reading frame, ${num(x.codons)} codons, on the ${x.strand === "-" ? "reverse" : "forward"} strand: from the ${esc(x.seq.slice(0, 3))} at ${num(x.at[0])} to the stop codon that ends at ${num(x.at[1])}.</p>
      <p>${x.yours.length ? `Your file names a piece of it: ${esc(list(x.yours))}. ` : ""}${x.holds.length ? `The same frame holds ${esc(list(x.holds))}. No part here matches the rest.` : "No part here matches it."}</p>
      ${protein(x)}
      ${search("blastp", x.protein, "protein")}</div>`;
    if (x.own) {
      const p = x.protein || proteinIn(x);
      return `<div class="in"><p>Named by your file; no part here matches it${x.inside ? `. It lies in ${esc(x.inside)}` : ""}.</p>
        ${x.protein ? protein(x) : ""}
        ${p ? search("blastp", p, "protein") : search("blastn", bases(x), "stretch")}</div>`;
    }
    const c = cards[x.slug] || {}, s = x.story, twice = shown.parts.filter((y) => y.slug === x.slug).length > 1;     // hidden ones too
    const here = (q) => x.start > x.end || q.start > q.end ? q.start === x.start : q.start <= x.end && q.end >= x.start;      // not what differs in another copy
    const own = shown.insights.findings.filter((q) => about(q, x) && (!twice || !DIFFERS.has(q.kind) || here(q)));
    const row = (k) => { const j = x.kids.indexOf(k); return `<li class="deep${k.differs ? 0 : k.deep}"><button data-kid="${j}"${j === kid ? ' aria-current="true"' : ""}><b>${esc(kidName(k))}</b><span>${k.end - k.start === 1 ? num(k.end) : `${num(k.start + 1)}–${num(k.end)}`}</span></button>${k.slug && k.slug !== x.slug ? `<a href="${partUrl(k.slug)}" aria-label="Part page of ${esc(kidName(k))}">Part page</a>` : ""}${j === kid && noteOf(x, k) ? `<p>${esc(noteOf(x, k))}</p>` : ""}</li>`; };
    const inside = x.kids.filter((k) => !k.differs), block = (title, h) => h ? `<div><h2>${title}</h2>${h}</div>` : "";
    return `<div class="in">${relative(x) ? `<p>The closest part here is ${esc(c.name)}:</p>` : ""}<p>${esc(c.about || c.type || "")}</p>`
      + yourCopy(x, own) + block("Copy number", copyNumber(x))
      + (s ? `<div class="story"><h3>${esc(s.hook)}</h3><p>${changed(x) ? "This is about the usual form. Your copy differs from it. " : ""}${esc(s.text)}</p>${sources(s)}</div>` : "")
      + block("Sub-features", inside.length ? `<ul class="plist">${inside.map(row).join("")}</ul>` : "")
      + `<p class="foot"><a href="${partUrl(x.slug)}">Part page</a>`
      + suggest("Suggest a correction", { ...(s ? { suggest: "text", part: x.slug, name: s.common_name, field: "story", file: `stories/${s.key}.json`, now: `${s.hook} ${s.text}` }
        : { suggest: "part", part: x.slug, name: c.name }), private: own.map((f) => `${f.title}. ${f.text}`).join(" ") }) + "</p></div>";
  }
  // a gene that cannot be read from its own start says so on the closed card too
  const unread = (x) => x.slug && shown.insights.findings.some((q) => q.kind === "broken" && q.slug === x.slug && q.start === x.start && /has no start codon here/.test(q.title)) ? ' <i class="diff">no start codon here</i>' : "";
  function paint(scroll) {
    Site.ink(sel === null ? "" : items[sel].type);
    $("nfeats").textContent = `Features (${items.length})`;
    $("feats").innerHTML = items.map((x, i) => { const on = i === sel; return `<li class="${x.type ? "i-" + x.type : ""}${on ? " open" : ""}${x.within ? " member" : ""}"><button data-i="${i}" aria-expanded="${on}">`
      + `${x.type || x.orf || x.fusion ? sign(x.type || "protein") : ""}<b>${title(x, on)}${on ? "" : unread(x)}</b><small>${x.minor ? "minor, " : ""}${range(x)}</small>`
      + (x.first && !on ? `<span>${changed(x) ? "Of the usual form: " : ""}${esc(x.story.hook)}</span>` : "") + `</button>${x.slug || (x.drawn && !x.own) ? "" : addPart(x)}${on ? opened(x) : ""}</li>`; }).join("");
    if (!scroll || sel === null) return;
    const open = $("feats").querySelector(".open"), panel = $("panel"), li = open.querySelector("[data-kid][aria-current]") || open;
    if (getComputedStyle(panel).overflowY === "auto") panel.scrollTop += li.getBoundingClientRect().top - panel.getBoundingClientRect().top;
  }

  // what is said of the sequence is in the card of the feature it is about; below the list stands what is about none
  function findings(all) {
    const h = all.map((f, i) => f.slug && (f.minor || shown.parts.some((p) => p.slug === f.slug)) ? "" : `<div class="fbox"><h4>${esc(f.title)}</h4><p>${esc(f.text)}${f.url ? ` (${out(f.url, f.source)})` : ""}</p>`
      + `<div class="where src"><button class="linkbtn" data-f="${i}">${range(f)}</button>${notRight([f])}</div></div>`).join("");
    $("findings").innerHTML = h && `<h2>Also in this sequence</h2>${h}`;
  }
  function fileCheck(c) {
    $("filecheck").hidden = !c;
    if (!c) return;
    const on = c.only_yours.filter((x) => x.drawn && fromFile), off = c.only_yours.filter((x) => !x.drawn);
    const renamed = c.matched.filter((m) => !m.same_name), link = (x, t) => x.slug ? `<a href="${partUrl(x.slug)}">${esc(t)}</a>` : esc(t);
    const table = (title, head, rows) => rows.length ? `<details class="flist"><summary>${title}</summary><table><thead><tr>${head.map((h) => `<th>${h}</th>`).join("")}</tr></thead><tbody>${rows.join("")}</tbody></table></details>` : "";
    const pos = (x) => `<td class="num">${range(x)}</td>`;
    $("filecheck").innerHTML = `<h2>Compared with your file</h2><p>${num(c.matched.length)} of the ${plural(c.n_own, "feature")} in your file match a part here`
      + (c.new.length ? `, and ${plural(c.new.length, "part")} found here ${c.new.length === 1 ? "is" : "are"} not in your file` : "") + "."
      + (on.length ? ` ${on.length === 1 ? "One name of yours is" : `${num(on.length)} names of yours are`} on the map, where no part here has one.` : "")
      + (shown.n_primers ? ` ${plural(shown.n_primers, "primer")} in your file ${shown.n_primers === 1 ? "is" : "are"} not shown.` : "") + " The download has what the map shows.</p>"
      + table(`${plural(c.new.length, "part")} not in your file`, ["Part", "Position"], c.new.map((x) => `<tr><td>${link(x, x.label)}</td>${pos(x)}</tr>`))
      + table(`${plural(renamed.length, "feature")} with another name here`, ["In your file", "Here", "Position"], renamed.map((x) => `<tr><td>${esc(x.yours)}</td><td>${link(x, x.ours)}</td>${pos(x)}</tr>`))
      + table(`${plural(off.length, "feature")} left out: on known parts, without a name, or there twice`, ["In your file", "Position"], off.map((x) => `<tr><td>${esc(x.yours)}</td>${pos(x)}</tr>`));
  }
  function gaps(all, short) {
    $("gaps").hidden = !all.length && !short.length;
    $("gaps").innerHTML = "<h2>No known part here</h2>" + all.map((g, i) => {
      const prot = g.orf_aa > 0 && !!g.frame, both = prot && g.rival_aa > 0, protein = prot && !both;
      const said = g.yours.length ? ` Your file ${g.all_yours ? "calls it" : "has here:"} ${esc(list(g.yours))}.` : "";
      return `<div class="gap"><button class="linkbtn" data-g="${i}"><b>${range(g)}</b></button> ${num(g.length)} bp.${said} ${esc(g.frame)}`
        + search(both ? "blastx" : prot ? "blastp" : "blastn", protein ? g.protein : g.seq, protein ? "protein" : "stretch")
        + suggest("Know what this is? Add it", { suggest: "missing", private: g.seq }) + "</div>";
    }).join("") + (short.length ? `<p class="src">${all.length ? "Shorter stretches" : "Short stretches"}: ${short.map((g) => `${range(g)} (${num(g.length)} bp)`).join(", ")}.</p>` : "");
  }
  // what was measured for an origin: how many copies, of which plasmid, where
  function copyNumber(x) {
    return (shown.insights.profile.copies || []).filter((c) => c.slug === x.slug && !x.left).map((c) => {
      const where = c.plasmid.replace(/ \(.*\)$/, "") + (c.host ? ` in ${c.host}` : "") + (c.condition ? `, ${c.condition}` : "");
      return `<p><b>${esc(c.copies)}</b> ${esc(c.unit)}, measured for ${esc(where)} (${out(c.url, c.source)}).</p>`;
    }).join("");
  }

  function refill() {                      // the features again, on the same one
    const was = sel === null ? null : items[sel];
    prepare(shown);
    const i = was ? items.findIndex((x) => x.start === was.start && x.end === was.end && (x.exact === was.exact || (x.orf && was.orf))) : -1;
    sel = i < 0 ? null : i; kid = null;
  }
  function draw() {
    refill(); findings(shown.insights.findings); paint(false); views();
    if (sel !== null) point();
  }
  function reframe(r) {                    // other open reading frames
    Object.assign(shown, r);
    refill(); paint(false); update(); gaps(r.beside, shown.insights.short_gaps || []); offer(null);
    if (sel !== null) point();
  }
  function offer(genbank) {
    if (dlUrl) URL.revokeObjectURL(dlUrl);
    dlUrl = null; $("dlgb").setAttribute("aria-disabled", !genbank);
    if (!genbank) return $("dlgb").removeAttribute("href");      // it comes a moment after the map
    dlUrl = URL.createObjectURL(new Blob([genbank], { type: "text/plain" }));
    $("dlgb").href = dlUrl; $("dlgb").download = (shown.molecule.name || "annotated") + ".gb";
  }
  function show(r) {
    shown = r; sel = kid = null; minor = false; map = null; orfs.asked = 0;
    view(true);
    const x = r.insights, name = r.name === "sequence" ? "Your sequence" : r.name;
    document.title = `${name}, annotated`;
    $("rname").textContent = name;
    $("rmeta").textContent = `${num(r.length)} bp, ${r.topology}`;
    $("rnotes").innerHTML = r.notes.map((n) => `<li>${esc(n)}</li>`).join(""); $("rnotes").hidden = !r.notes.length;
    $("topology").hidden = !!input?.tells; $("topology").textContent = `Annotate as ${r.topology === "circular" ? "linear" : "circular"}`;
    const theirs = (x.map_check?.only_yours || []).filter((y) => y.drawn).length;
    $("theirs").hidden = !theirs; $("filenames").checked = fromFile;
    $("theirs").lastChild.textContent = `Show ${num(theirs)} only in your file`;
    const hidden = r.parts.filter((p) => p.minor).length;
    $("lesser").hidden = !hidden; $("minor").checked = false;
    $("lesser").lastChild.textContent = `Show ${num(hidden)} minor`;
    gaps(r.beside, x.short_gaps || []); fileCheck(x.map_check);
    draw();
    const slug = Site.params().get("part");
    if (slug) goToPart((q) => q.slug === slug);
    offer(null);
    $("panel").scrollTop = 0; scrollTo(0, 0);
    $("rname").focus({ preventScroll: true });
  }

  $("filenames").onchange = () => { fromFile = $("filenames").checked; askFrames(); fileCheck(shown.insights.map_check); };
  $("minor").onchange = () => { minor = $("minor").checked; draw(); };
  $("topology").onclick = () => { input.circular = shown.topology !== "circular"; run(); };
  // opens the card of the part, or the card it is a sub-feature of
  function goToPart(is) {
    const i = items.findIndex(is), of = i >= 0 ? i : items.findIndex((x) => x.kids.some((k) => is({ slug: k.slug, start: k.start + 1, end: k.end })));
    if (of >= 0) pick(of, i >= 0 ? null : items[of].kids.findIndex((k) => is({ slug: k.slug, start: k.start + 1, end: k.end })));
    return of >= 0;
  }
  // a stretch of the plasmid that is no feature: the feature it touches most is opened, else it is only pointed out
  function goTo(o) {
    if (goToPart((x) => x.start === o.start && x.end === o.end) || (o.slug && goToPart((x) => x.slug === o.slug))) return;
    const f = { label: "This stretch", type: "misc_feature", strand: 0, start: o.start - 1, end: o.end, qualifiers: {}, color: Site.UNKNOWN };
    const base = mol; mol = { ...mol, features: [...mol.features, f] }; sel = kid = null; paint(false); views(); mol = base;
    map.select(key(f));
  }
  $("panel").addEventListener("click", (e) => {
    if (e.target.closest("[data-find]")) return find(items[sel]);
    const k = e.target.closest("[data-kid]"), a = e.target.closest("[data-i]"), f = e.target.closest("[data-f]"), g = e.target.closest("[data-g]");
    if (k) pick(sel, kid === +k.dataset.kid ? null : +k.dataset.kid);
    else if (a) pick(+a.dataset.i === sel ? null : +a.dataset.i);
    else if (f) goTo(shown.insights.findings[+f.dataset.f]);
    else if (g) goTo(shown.beside[+g.dataset.g]);
  });
  document.addEventListener("keydown", (e) => {
    if (!shown || $("result").hidden || e.target.closest("input,textarea,select,dialog") || e.ctrlKey || e.metaKey || e.altKey) return;
    const n = items.length;
    if (e.key === "Escape") pick(null);
    else if (e.key === "ArrowRight" && n) pick(sel === null ? 0 : (sel + 1) % n);
    else if (e.key === "ArrowLeft" && n) pick(sel === null ? n - 1 : (sel + n - 1) % n);
  });
})();
