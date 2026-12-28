// The annotation page: the worker that runs the engine, and the result, a map over a sequence with
// one list of the plasmid's features beside them. The box, files and drops are in ../assets/site.js.
"use strict";
(function () {
  const { esc, num, plural, sign } = Site;
  const $ = (id) => document.getElementById(id);
  const status = $("status");
  let busy = false, again = false, ready = false, lastId = 0, dlUrl = null, worker = null;
  let input = null;         // {name, bytes, circular}: the plasmid being looked at
  let cards = {};           // slug -> build_site.part_card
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
        keep(m.info.files).then(() => { if (!busy && !shown) say(`Ready. ${num(m.info.n_parts)} parts loaded.`); });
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
        if (cuts) { views(); if (sel !== null) point(); }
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
    worker.postMessage({ type: "annotate", id: QUIET, name: input.name, bytes: input.bytes.slice(0), circular: input.circular, orfs: JSON.stringify(orfs.set) });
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
    busy = true; kept = true; view(false);
    if (ready) progress(.93);
    say(ready ? "Annotating…" : "Got it. Annotating as soon as the engine has loaded…");
    const bytes = input.bytes.slice(0);
    worker.postMessage({ type: "annotate", id: ++lastId, name: input.name, bytes, circular: input.circular, orfs: JSON.stringify(orfs.set) }, [bytes]);
  }
  function give(name, bytes) {
    take(name, bytes); run(); happened("plasmid-annotated");
  }
  const happened = (what) => document.dispatchEvent(new Event(what));      // for count.js, which learns only that it happened
  function take(name, bytes) {
    const head = new Uint8Array(bytes.slice(0, 5));
    // a GenBank or SnapGene file says itself whether it is circular
    input = { name, bytes, circular: true, tells: head[0] === 9 || new TextDecoder().decode(head) === "LOCUS" };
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
    if (p?.json) { take(p.name, p.bytes); cards = p.cards; show(JSON.parse(p.json)); remind(); happened("plasmid-annotated"); }
    else if (p) give(p.name, p.bytes);
  });
  if (asked.has("mine")) history.replaceState(null, "", location.pathname);

  // ---------------------------------------------------------------- the result
  let items = [], mol = null, sel = null, kid = null, minor = false, cuts = false, map = null, seq = null, toExact = null;
  let kept = true;           // what only the visitor's file names, on the map and in the download
  const choices = () => JSON.stringify({ ...orfs.set, kept });
  // ---- open reading frames: seqmake's control in the sequence toolbar, its settings kept in this browser
  const orfs = { set: { shown: true, least: 150, alt: false }, asked: 0, last: 0, due: false };
  try { Object.assign(orfs.set, JSON.parse(localStorage.getItem("orfs") || "{}")); } catch { /* the usual settings */ }
  function setOrfs(change) {
    Object.assign(orfs.set, change);
    try { localStorage.setItem("orfs", JSON.stringify(orfs.set)); } catch { /* for this visit only */ }
    ask();
  }
  function ask() {
    if (orfs.due) return;
    orfs.due = true;                       // one click may set two things
    setTimeout(() => {
      orfs.due = false; orfs.asked = ++orfs.last;
      worker.postMessage({ type: "orfs", id: orfs.asked, orfs: choices() });
      update();
    });
  }
  const orfControl = () => ({
    enabled: orfs.set.shown, setEnabled: (shown) => setOrfs({ shown }), minLengthAa: orfs.set.least, setMinLengthAa: (least) => setOrfs({ least }),
    altStarts: orfs.set.alt, setAltStarts: (alt) => setOrfs({ alt }), count: shown.orfs.length, loading: !!orfs.asked,
    note: (orfs.set.least <= 75 ? "At this length, most are there by chance. " : "") + "Those inside known parts are not shown.",
  });
  const isMinor = (f) => (f.qualifiers?.tier || []).includes("minor");
  const bare = (label) => label.replace(/_\d+$/, "");

  // a resistance gene by its own name and what it gives: "blaTEM-1 (AmpR)". Not for a piece, a broken copy or a relative under its own name.
  function marked(parts) {
    const names = new Map();
    for (const p of parts) {
      const c = cards[p.slug], own = c && (p.label === c.name || p.label.startsWith(c.name + " ["));
      if (own && c.marker && !p.piece && !/stop codon|frame broken/.test(p.label)) names.set(p.label, `${p.label} (${c.marker})`);
    }
    return names;
  }

  // a relative the page names itself (PAmCherry1) is not the part it was found with (mCherry); a His tag of another length is one
  const relative = (x) => { const n = cards[x.slug]?.name; return !!n && !x.exact.startsWith(n) && !/^\d+xHis/.test(n); };

  function prepare(r) {
    const names = marked(r.parts), name = (l) => names.get(l) || names.get(bare(l)) || l;
    const told = new Set(r.insights.stories.map((s) => s.slug)), seen = new Set();
    items = r.parts.filter((p) => minor || !p.minor || (told.has(p.slug) && !r.parts.some((q) => q.slug === p.slug && !q.minor)))
      .map((p) => ({ ...p, exact: p.label, label: name(p.label), type: cards[p.slug]?.part_type }));
    if (r.kept !== false) for (const x of r.insights.map_check?.only_yours || []) items.push({ own: true, label: x.yours, exact: x.yours, start: x.start, end: x.end, inside: x.inside });
    for (const x of r.orfs) items.push({ ...x, orf: true, exact: x.label });
    items.sort((a, b) => a.start - b.start || b.end - a.end);
    for (const x of items) {
      const s = x.slug && !relative(x) && r.insights.stories.find((q) => q.slug === x.slug);
      if (s) { x.story = s; x.first = !seen.has(s.key); seen.add(s.key); }
    }
    const color = {};
    for (const x of items) if (x.type) color[x.type] ||= Site.typeColor(x.type);
    // the item a feature of the map belongs to
    const itemOf = (f) => {
      const here = (x) => x.start === f.start + 1 && x.end === f.end;
      return items.find((x) => here(x) && (x.exact === f.label || x.exact === bare(f.label))) || items.find((x) => here(x) && !x.own) || items.find(here);
    };
    const features = r.molecule.features.filter((f) => minor || !isMinor(f) || (!f.parent && itemOf(f)?.story)).map((f) => {
      const q = { ...f.qualifiers }; delete q.tier;
      if (f.parent) return { ...f, qualifiers: q, label: f.label, parent: name(f.parent) };
      const x = itemOf(f);
      return { ...f, qualifiers: q, label: name(f.label), color: color[x?.type] || "#94a3b8", item: x };
    });
    mol = { ...r.molecule, features };
    toExact = new Map(features.filter((f) => f.item).map((f) => [f.item, f]));
    for (const x of items) {
      const f = toExact.get(x), L = r.length, len = (a, b) => (b - a + L) % L, at = new Set();
      x.kids = !f ? [] : features.filter((k) => k.parent === f.label && len(f.start, k.start) <= len(f.start, f.end || L))
        .filter((k) => { const p = `${k.start}-${k.end}`; return !at.has(p) && at.add(p); })
        .sort((a, b) => len(f.start, a.start) - len(f.start, b.start));
    }
  }

  // ---- map and sequence, kept on one feature
  const key = (f) => f && { label: f.label, start: f.start, end: f.end };
  const kidName = (f) => bare(f.label);
  function clicked(other) {
    return (k) => {
      const f = k && mol.features.find((g) => g.start === k.start && g.end === k.end && (g.label === k.label || kidName(g) === k.label));
      other().select(f ? key(f) : null);
      const top = f?.parent ? items.findIndex((x) => x.kids.includes(f)) : f ? items.indexOf(f.item) : -1;
      sel = top < 0 ? null : top; kid = f?.parent && sel !== null ? items[sel].kids.indexOf(f) : null;
      paint(true);
    };
  }
  function molecules() {
    const clean = { ...mol, features: mol.features.map(({ item, ...f }) => f) };
    return [{ ...clean, features: clean.features.map((f) => f.parent ? { ...f, color: "#0b1220" } : f) }, clean];
  }
  function views() {
    const box = document.querySelector(".map"), sites = cuts ? (shown.restriction_sites || []).filter((e) => e.suppliers >= 6) : undefined;
    const [inMap, clean] = molecules();
    map = SeqmakePartView.mount(box, inMap, { height: Math.round(Math.min(600, box.clientWidth * .86)), panels: ["map"], selectMain: false, bare: true,
      restrictionSites: sites, onSelect: clicked(() => seq), mapConfig: Site.MAP });
    Site.fit(box);
    seq = SeqmakePartView.mount(document.querySelector(".seqv"), clean, { height: 400, panels: ["sequence"], selectMain: false, bare: true,
      restrictionSites: sites, onSelect: clicked(() => map), orfControl: orfControl() });
    Site.recount(document.querySelector(".seqv"));
  }
  function update() {                      // other features in the same views
    const x = sel === null ? null : items[sel], f = x && (kid === null ? toExact.get(x) : x.kids[kid]), feature = f ? key(f) : null, [inMap, clean] = molecules();
    map.update({ molecule: inMap, feature }); seq.update({ molecule: clean, feature, orfControl: orfControl() });
  }
  function point() {
    const x = sel === null ? null : items[sel], f = x && (kid === null ? toExact.get(x) : x.kids[kid]);
    map.select(f ? key(f) : null); seq.select(f ? key(f) : null);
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
    worker.postMessage({ type: "protein", id: asks, protein: x.protein, known: JSON.stringify(x.known), orfs: choices() });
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
  function opened(x) {
    if (x.orf) return `<div class="in"><p>Open reading frame, ${num(x.codons)} codons, on the ${x.strand === "-" ? "reverse" : "forward"} strand: from the ${esc(x.seq.slice(0, 3))} at ${num(x.at[0])} to the stop codon that ends at ${num(x.at[1])}.</p>
      <p>${x.holds.length ? `The same frame holds ${esc(list(x.holds))}. No part here matches the rest.` : "No part here matches it."}</p>
      ${protein(x)}
      ${search("blastp", x.protein, "protein")}</div>`;
    if (x.own) {
      const p = proteinIn(x);
      return `<div class="in"><p>Named by your file; no part here matches it${x.inside ? `. It lies in ${esc(x.inside)}` : ""}.</p>
        ${p ? search("blastp", p, "protein") : search("blastn", bases(x), "stretch")}</div>`;
    }
    const c = cards[x.slug] || {}, s = x.story, own = shown.insights.findings.filter((q) => q.slug === x.slug);
    const block = (title, fs) => fs.length ? `<h2>${title}</h2>` + fs.map((q) => `<p><b>${esc(q.title)}.</b> ${esc(q.text)}${q.url ? ` (${out(q.url, q.source)})` : ""}</p>`).join("") : "";
    return `<div class="in"><p>${esc(c.type || "")}${relative(x) ? `. The closest part here is ${esc(c.name)}:` : ""}</p>`
      + (c.about ? `<p>${esc(c.about)}</p>` : "")
      + (s ? `<h3>${esc(s.hook)}</h3><p>${esc(s.text)}</p>${sources(s)}` : "")
      + block("Differences from the reference sequence", own.filter((q) => DIFFERS.has(q.kind)))
      + (x.unlike && !own.some((q) => DIFFERS.has(q.kind)) ? `<h2>Differences from the reference sequence</h2><p>${esc(x.unlike)}</p>` : "")
      + block("On this plasmid", own.filter((q) => !DIFFERS.has(q.kind)))
      + (x.kids.length ? `<h2>Sub-features</h2><ul class="plist">${x.kids.map((k, j) => `<li><button data-kid="${j}"${j === kid ? ' aria-current="true"' : ""}><b>${esc(kidName(k))}</b><span>${num(k.start + 1)}–${num(k.end)}</span></button></li>`).join("")}</ul>` : "")
      + `<p class="acts"><a class="btn" href="${partUrl(x.slug)}">Part page</a>`
      + suggest("Suggest an edit", s ? { suggest: "text", part: x.slug, name: s.common_name, field: "story", file: `stories/${s.key}.json`, now: `${s.hook} ${s.text}` }
        : { suggest: "part", part: x.slug, name: c.name }, "btn") + "</p></div>";
  }
  function paint(scroll) {
    Site.ink(sel === null ? "" : items[sel].type);
    $("nfeats").textContent = `Features (${items.length})`;
    $("feats").innerHTML = items.map((x, i) => { const on = i === sel; return `<li class="${x.type ? "i-" + x.type : ""}${on ? " open" : ""}"><button data-i="${i}" aria-expanded="${on}">`
      + `${x.type || x.orf ? sign(x.type || "protein") : ""}<b>${esc(x.label)}</b><small>${range(x)}</small>`
      + (x.first && !on ? `<span>${esc(x.story.hook)}</span>` : "") + `</button>${x.slug ? "" : addPart(x)}${on ? opened(x) : ""}</li>`; }).join("");
    if (!scroll || sel === null) return;
    const li = $("feats").querySelector(".open"), panel = $("panel");
    if (getComputedStyle(panel).overflowY === "auto") panel.scrollTop += li.getBoundingClientRect().top - panel.getBoundingClientRect().top;
  }

  function findings(all) {
    const one = (f, i) => `<div class="fbox"><h4>${esc(f.title)}</h4><p>${esc(f.text)}${f.url ? ` (${out(f.url, f.source)})` : ""}</p>`
      + `<div class="where src"><button class="linkbtn" data-f="${i}">${range(f)}</button>`
      + suggest("Not right?", { suggest: "finding", part: f.slug || "annotation page", field: "result on the annotation page", private: `${f.title}. ${f.text}` }) + "</div></div>";
    const h = all.map((f, i) => minor || !f.minor ? one(f, i) : "").join("");
    $("findings").innerHTML = h && `<h2>What the sequence shows</h2>${h}`;
  }
  function fileCheck(c) {
    $("filecheck").hidden = !c;
    if (!c) return;
    const renamed = c.matched.filter((m) => !m.same_name), link = (x, t) => x.slug ? `<a href="${partUrl(x.slug)}">${esc(t)}</a>` : esc(t);
    const table = (title, head, rows) => rows.length ? `<details class="flist"><summary>${title}</summary><table><thead><tr>${head.map((h) => `<th>${h}</th>`).join("")}</tr></thead><tbody>${rows.join("")}</tbody></table></details>` : "";
    const pos = (x) => `<td class="num">${range(x)}</td>`;
    $("filecheck").innerHTML = `<h2>Compared with your file</h2><p>${num(c.matched.length)} of the ${plural(c.n_own, "feature")} in your file match a part here`
      + (c.new.length ? `, and ${plural(c.new.length, "part")} found here ${c.new.length === 1 ? "is" : "are"} not in your file` : "") + "."
      + (!c.only_yours.length ? "" : shown.kept === false ? " What only your file names is left out of the map and the download." : " What only your file names stays on the map and in the download; the button above the map leaves it out.")
      + (shown.n_primers ? ` ${plural(shown.n_primers, "primer")} in your file ${shown.n_primers === 1 ? "is" : "are"} not shown${shown.kept === false ? "" : ", but the download keeps them"}.` : "") + "</p>"
      + table(`${plural(c.new.length, "part")} not in your file`, ["Part", "Position"], c.new.map((x) => `<tr><td>${link(x, x.label)}</td>${pos(x)}</tr>`))
      + table(`${plural(renamed.length, "feature")} with another name here`, ["In your file", "Here", "Position"], renamed.map((x) => `<tr><td>${esc(x.yours)}</td><td>${link(x, x.ours)}</td>${pos(x)}</tr>`));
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
  function facts(p) {
    const f = [], short = (s) => s.replace(/ \(.*\)$/, "");
    if (p.origins.length) f.push(`${p.origins.length > 1 ? "Origins" : "Origin"} of replication: <b>${esc(list(p.origins))}</b>.`);
    for (const c of p.copies || []) {
      const where = short(c.plasmid) + (c.host ? ` in ${c.host}` : "") + (c.condition ? `, ${c.condition}` : "");
      f.push(`Copy number of the ${esc(short(c.origin))}: <b>${esc(c.copies)}</b> ${esc(c.unit)}, measured for ${esc(where)} (${out(c.url, c.source)}).`);
    }
    if (p.markers.length) f.push(`Marker genes: ${p.markers.map((m) => `<b>${esc(m)}</b>`).join(", ")}.`);
    return f.join(" ");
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
    refill(); paint(false); update(); fileCheck(shown.insights.map_check); gaps(r.beside, shown.insights.short_gaps || []); offer(null);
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
    shown = r; sel = kid = null; minor = false; cuts = false; orfs.asked = 0;
    view(true);
    const x = r.insights, name = r.name === "sequence" ? "Your sequence" : r.name;
    document.title = `${name}, annotated`;
    $("rname").textContent = name;
    $("rmeta").textContent = `${num(r.length)} bp, ${r.topology}.`;
    $("rfacts").innerHTML = facts(x.profile);
    $("rnotes").innerHTML = r.notes.map((n) => `<li>${esc(n)}</li>`).join(""); $("rnotes").hidden = !r.notes.length;
    $("topology").hidden = !!input?.tells; $("topology").textContent = `Annotate as ${r.topology === "circular" ? "linear" : "circular"}`;
    $("cutters").setAttribute("aria-pressed", "false");
    const theirs = x.map_check?.only_yours.length || 0; kept = true;
    $("theirs").hidden = !theirs; $("theirs").setAttribute("aria-pressed", "true"); $("theirs").textContent = `Named only by your file (${theirs})`;
    const hidden = r.parts.filter((p) => p.minor).length, notes = x.findings.filter((f) => f.minor).length;
    $("minor").hidden = !hidden && !notes; $("minor").setAttribute("aria-pressed", "false");
    $("minor").textContent = `Show ${[hidden && plural(hidden, "minor feature"), notes && plural(notes, "minor remark")].filter(Boolean).join(" and ")}`;
    gaps(r.beside, x.short_gaps || []); fileCheck(x.map_check);
    draw();
    const slug = Site.params().get("part"), i = slug ? items.findIndex((q) => q.slug === slug) : -1;
    if (i >= 0) pick(i);
    offer(null);
    $("panel").scrollTop = 0; scrollTo(0, 0);
    $("rname").focus({ preventScroll: true });
  }

  $("cutters").onclick = () => { cuts = !cuts; $("cutters").setAttribute("aria-pressed", cuts); views(); if (sel !== null) point(); };
  $("theirs").onclick = () => { if (busy) return; kept = !kept; $("theirs").setAttribute("aria-pressed", kept); ask(); };
  $("minor").onclick = () => { minor = !minor; $("minor").setAttribute("aria-pressed", minor); draw(); };
  $("topology").onclick = () => { input.circular = shown.topology !== "circular"; run(); };
  // a stretch of the plasmid that is no feature: the feature it touches most is opened, else it is only pointed out
  function goTo(o) {
    const same = items.findIndex((x) => x.start === o.start && x.end === o.end), of = items.findIndex((x) => o.slug && x.slug === o.slug), at = same >= 0 ? same : of;
    if (at >= 0) return pick(at);
    const f = { label: "This stretch", type: "misc_feature", strand: 0, start: o.start - 1, end: o.end, qualifiers: {}, color: "#94a3b8" };
    const base = mol; mol = { ...mol, features: [...mol.features, f] }; sel = kid = null; paint(false); views(); mol = base;
    map.select(key(f)); seq.select(key(f));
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
