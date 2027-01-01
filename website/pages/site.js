// On every page: the one box (a part's name, a pasted sequence, a file), light or dark, copying.
// Nothing here sends anything: a plasmid given on one page is handed to the annotation page
// through this browser's own storage, and deleted there as soon as it is read.
"use strict";
const Site = (() => {
  const ROOT = new URL("../", document.currentScript.src).href;
  const MAX_FILE = 5e6;
  const $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => [...r.querySelectorAll(s)];
  const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  const num = (n) => Number(n).toLocaleString("en-US");
  const plural = (n, one, many) => `${num(n)} ${n === 1 ? one : many || one + "s"}`;
  const params = () => new URLSearchParams(location.search);
  const sign = (t) => `<svg class="sign" aria-hidden="true"><use href="${ROOT}assets/signs.svg#${t}"/></svg>`;
  // the header takes the color of a part type; without one it goes back to the page's own
  const band = () => $(".band"), own = [...(band()?.classList || [])].find((c) => c.startsWith("i-")) || "";
  function ink(type) {
    const b = band(); if (!b) return;
    for (const c of [...b.classList]) if (c.startsWith("i-")) b.classList.remove(c);
    const c = type ? "i-" + type : own; if (c) b.classList.add(c);
  }

  // ---------------------------------------------------------------- messages, copying
  let live = null;
  function toast(t, stay) {
    if (!live) { live = document.createElement("div"); live.className = "toast"; live.setAttribute("role", "status"); document.body.append(live); }
    live.textContent = t; live.classList.add("on"); clearTimeout(live.t); if (!stay) live.t = setTimeout(() => live.classList.remove("on"), 2600);
  }
  async function copy(text, said) {
    try { await navigator.clipboard.writeText(text); }
    catch (e) { const a = document.createElement("textarea"); a.value = text; a.style.cssText = "position:fixed;opacity:0"; document.body.append(a); a.select(); document.execCommand("copy"); a.remove(); }
    toast(said);
  }
  document.addEventListener("click", async (e) => {
    const from = e.target.closest("[data-copyfrom]"); if (from) return copy($("#" + from.dataset.copyfrom).textContent, from.dataset.said);
    const t = e.target.closest("[data-copytext]"); if (t) return copy(t.dataset.copytext, "Copied the citation");
    const b = e.target.closest("[data-copy]"); if (!b) return;
    try {
      const r = await fetch(`${ROOT}parts/files/${encodeURIComponent(b.dataset.copy)}.fasta`); if (!r.ok) throw new Error(r.status);
      const seq = (await r.text()).replace(/^>.*$/gm, "").replace(/\s/g, "");
      copy(seq, `Copied ${b.dataset.name || b.dataset.copy}, ${num(seq.length)} letters`);
    } catch (err) { toast("The sequence could not be loaded. Check your connection."); }
  });

  // ---------------------------------------------------------------- light or dark (set before the page is drawn, see website/site.py)
  const KEY = "seqmake-parts-theme", root = document.documentElement;
  const paint = () => $$("[data-theme-toggle]").forEach((b) => { b.title = root.dataset.theme === "dark" ? "Light theme" : "Dark theme"; b.setAttribute("aria-label", b.title); });
  document.addEventListener("click", (e) => {
    if (!e.target.closest("[data-theme-toggle]")) return;
    root.dataset.theme = root.dataset.theme === "dark" ? "light" : "dark"; paint();
    try { localStorage.setItem(KEY, root.dataset.theme); } catch (err) { /* a private window */ }
  });

  // ---------------------------------------------------------------- finding a part by name
  const GREEK = { α: "alpha", β: "beta", γ: "gamma", λ: "lambda", φ: "phi", Δ: "delta" };
  const norm = (s) => (s || "").replace(/[αβγλφΔ]/g, (c) => GREEK[c]).toLowerCase().normalize("NFD").replace(/[\u0300-\u036f]/g, "")
    .replace(/[_\-–/(),.:;'’′"]+/g, " ").replace(/\s+/g, " ").trim();
  // each part: s slug, n name, c everyday name, y synonyms, t type, l length, u unit, h hosts, x other words, a first sentence, o has a history
  let loading = null;
  const index = () => loading ||= fetch(ROOT + "assets/search.json").then((r) => { if (!r.ok) throw new Error(r.status); return r.json(); }).then((d) => {
    for (const p of d.parts) p.q = [[1, norm(p.n)], [.97, norm(p.c)], [.95, norm(p.s)], ...p.y.map((y) => [.93, norm(y)])].filter((x) => x[1]);
    return d;
  }).catch((e) => { loading = null; throw e; });
  function score(p, words, whole) {
    const tight = whole.replace(/ /g, ""); let best = 0;
    for (const [w, n] of p.q) {
      const s = n === whole ? 100 : n.replace(/ /g, "") === tight ? 96 : n.startsWith(whole) ? 70 - Math.min(20, n.length - whole.length) / 2
        : (" " + n).includes(" " + whole) ? 50 : n.includes(whole) ? 30 : 0;
      best = Math.max(best, s * w);
    }
    if (best) return best + (p.o ? 6 : 0);
    p.w ||= " " + norm([p.n, p.c, ...p.y, p.x].join(" ")); p.z ||= " " + norm(p.a);
    let sum = 0;
    for (const w of words) {
      const i = p.w.includes(" " + w) ? 9 : p.w.includes(w) ? 5 : p.z.includes(" " + w) ? 3 : 0;
      if (!i) return 0;
      sum += i;
    }
    return sum / words.length + (p.o ? 1 : 0);
  }
  function search(d, q) {
    const whole = norm(q); if (!whole) return [];
    const words = whole.split(" ");
    return d.parts.map((p) => [score(p, words, whole), p]).filter((x) => x[0] > 0)
      .sort((a, b) => b[0] - a[0] || a[1].n.length - b[1].n.length || a[1].n.localeCompare(b[1].n)).map((x) => x[1]);
  }
  // the nearest names when nothing matches: a typing slip should not look like a missing part
  function near(d, q, n = 4) {
    const key = norm(q).replace(/ /g, ""); if (key.length < 3) return [];
    const dist = (a, b) => {
      const D = [...Array(a.length + 1)].map((_, i) => [i]); for (let j = 0; j <= b.length; j++) D[0][j] = j;
      for (let i = 1; i <= a.length; i++) for (let j = 1; j <= b.length; j++) {
        D[i][j] = Math.min(D[i - 1][j] + 1, D[i][j - 1] + 1, D[i - 1][j - 1] + (a[i - 1] !== b[j - 1]));
        if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1]) D[i][j] = Math.min(D[i][j], D[i - 2][j - 2] + 1);
      }
      return D[a.length][b.length];
    };
    return d.parts.map((p) => [Math.max(...p.q.map(([, s]) => { const t = s.replace(/ /g, "");
      return Math.abs(t.length - key.length) > 3 ? 0 : 1 - dist(key, t) / Math.max(t.length, key.length); })), p])
      .filter((x) => x[0] > .6).sort((x, y) => y[0] - x[0]).slice(0, n).map((x) => x[1]);
  }

  // ---------------------------------------------------------------- a sequence or a file
  // how many letters of sequence a text holds, 0 when it is a name
  function bases(text) {
    const t = text.trim();
    if (/^LOCUS\s/.test(t)) return t.length;
    const body = t.replace(/^>.*$/gm, "").replace(/[\s\d*]/g, "");
    if (/^>/.test(t) && /^[A-Za-z]{12,}$/.test(body)) return body.length;
    return /^[ACGTUN]{12,}$/i.test(body) || (/^[ACGTURYSWKMBDHVN]{40,}$/i.test(body) && (body.match(/[ACGTU]/gi) || []).length > .9 * body.length) ? body.length : 0;
  }
  const shelf = (mode, job) => new Promise((ok, no) => {
    const o = indexedDB.open("seqmake-parts-handover", 1);
    o.onupgradeneeded = () => o.result.createObjectStore("plasmid"); o.onerror = () => no(o.error);
    o.onsuccess = () => { const t = o.result.transaction("plasmid", mode), r = job(t.objectStore("plasmid")); t.oncomplete = () => { o.result.close(); ok(r?.result); }; t.onerror = () => no(t.error); };
  });
  const taken = () => shelf("readwrite", (s) => { const r = s.get("one"); s.delete("one"); return r; }).catch(() => null);
  let onPlasmid = null;             // the annotation page takes plasmids itself
  const FRAGMENT = 1500;            // pasted DNA shorter than this is taken for a linear piece, not for a plasmid
  async function give(name, bytes, circular = true) {
    if (bytes.byteLength > MAX_FILE) return toast(`${name || "This"} is ${(bytes.byteLength / 1e6).toFixed(1)} MB. The annotation takes plasmids of up to 200,000 bp.`);
    if (!bytes.byteLength) return toast(`${name || "This"} is empty.`);
    if (onPlasmid) return onPlasmid(name, bytes, circular);
    if (engine) return engine.annotate(name, bytes, circular);
    hand({ name, bytes, circular });
  }
  // to the annotation page, with the result when this page has it already
  async function hand(plasmid) {
    try { await shelf("readwrite", (s) => { s.put(plasmid, "one"); }); location.href = ROOT + "annotate/?mine"; }
    catch (e) { location.href = ROOT + "annotate/"; }     // no storage in this window: give it again there
  }

  // ---------------------------------------------------------------- the engine, started on the homepage
  // It is 13 MB, so it loads only once somebody goes to open a file or drags one in: choosing a file takes longer
  // than most of the loading. Anything that goes wrong only means that the annotation page does the work, as it does for a plasmid given on another page.
  let engine = null;
  function warm() {
    const net = navigator.connection || {};
    if (typeof WebAssembly !== "object" || net.saveData || /2g|3g/.test(net.effectiveType || "")) return;
    let worker, cards = null, last = 0, asked = null, slow = 0;
    const stop = () => { clearTimeout(slow); worker?.terminate(); engine = null; if (asked) hand(asked); };
    try { worker = new Worker(ROOT + "annotate/worker.js"); } catch (e) { return; }
    worker.onerror = stop;
    worker.onmessage = ({ data: m }) => {
      if (m.type === "ready") cards = m.info.parts || {};
      else if (m.type === "error") { if (m.boot || m.id === last) stop(); }
      else if (m.type === "result" && m.id === last) {
        clearTimeout(slow);
        const wrong = JSON.parse(m.json).error, done = asked;
        asked = null;
        if (wrong) toast(wrong); else hand({ ...done, json: m.json, cards });
      }
    };
    worker.postMessage({ type: "boot" });
    engine = { annotate(name, bytes, circular) {
      asked = { name, bytes, circular };
      toast(cards ? "Annotating…" : "Got it. Annotating as soon as the engine has loaded…", true);
      clearTimeout(slow); slow = setTimeout(stop, 60000);
      let orfs = ""; try { orfs = localStorage.getItem("orfs") || ""; } catch (e) { /* the usual settings */ }
      worker.postMessage({ type: "annotate", id: ++last, name, bytes: bytes.slice(0), circular, orfs });
    } };
  }
  function start() { if (!start.done && document.body.hasAttribute("data-home")) { start.done = true; warm(); } }
  document.addEventListener("click", async (e) => {
    const a = e.target.closest?.('a[href*="annotate/?example="]');
    if (!a || !engine || e.button || e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
    e.preventDefault();
    try { give("", await (await fetch(ROOT + "annotate/example-pUC19.fasta")).arrayBuffer()); } catch (err) { location.href = a.href; }
  });
  const giveText = (text) => give("", new TextEncoder().encode(text).buffer, bases(text) >= FRAGMENT);
  const giveFile = async (f) => { if (f.size > MAX_FILE) toast(`${f.name} is ${(f.size / 1e6).toFixed(1)} MB. The annotation takes plasmids of up to 200,000 bp.`); else give(f.name, await f.arrayBuffer()); };

  // ---------------------------------------------------------------- finding a part by its sequence
  let looking = null;
  const lookup = () => looking ||= Promise.all([
    new Promise((ok, no) => { const s = document.createElement("script"); s.src = ROOT + "assets/lookup.js"; s.onload = ok; s.onerror = no; document.head.append(s); }),
    fetch(ROOT + "assets/sequences.json").then((r) => { if (!r.ok) throw new Error(r.status); return r.json(); }),
  ]).then(([, d]) => (text) => Lookup.find(text, d)).catch((e) => { looking = null; throw e; });
  const LONGEST = 8000;             // longer than every part: nothing to look up, it can only be annotated
  const letters = (text) => text.replace(/^>.*$/gm, "").replace(/[\s\d*]/g, "");
  // a protein, or DNA too short to look for inside parts, is also a word: "GAATTC", "DYKDDDDK"
  const maybe = (q) => /^[ACDEFGHIKLMNPQRSTVWY]{5,}$/.test(letters(q)) || few(q);
  const few = (q) => /^[ACGTU]{5,11}$/i.test(letters(q));
  function told(h) {
    const what = h.n ? `, ${plural(h.n, h.unit)} ${h.n === 1 ? "differs" : "differ"}` : "";
    return (h.how === "same" ? (h.unit === "residue" ? "same protein" : "same sequence") : h.how === "inside" ? "contains your sequence" : "inside your sequence").replace(/^same (.*)/, h.n ? "nearly the same $1" : "$&") + what;
  }

  // the parts like a sequence, the closest first; null when the text is no sequence (suggest.js)
  const isSequence = (text) => bases(text) || (/^[ACDEFGHIKLMNPQRSTVWY]{12,}$/i.test(letters(text)) ? letters(text).length : 0);
  async function compare(text) {
    if (!isSequence(text) || letters(text).length > LONGEST) return null;
    const [find, known] = await Promise.all([lookup(), index()]), by = new Map(known.parts.map((p) => [p.s, p]));
    return find(letters(text).toUpperCase()).filter((h) => by.has(h.slug)).map((h) => ({ ...h, name: by.get(h.slug).c || by.get(h.slug).n }));
  }
  async function called(name) {
    const p = (await index()).parts.find((x) => x.q.some(([, s]) => s === norm(name)));
    return p ? { slug: p.s, name: p.c || p.n } : null;
  }

  function box() {
    const inp = $("#q"), ul = $("#qlist"); if (!inp) return;
    let rows = [], at = 0, asked = 0, pasted = "";
    const close = () => { rows = []; draw(); };
    function draw() {
      ul.innerHTML = rows.map((r, i) => `<li role="option" id="q${i}" data-i="${i}" aria-selected="${i === at}">${r.html}</li>`).join("");
      ul.hidden = !rows.length; inp.setAttribute("aria-expanded", !!rows.length);
      if (rows.length) inp.setAttribute("aria-activedescendant", "q" + at); else inp.removeAttribute("aria-activedescendant");
      $("#q" + at)?.scrollIntoView({ block: "nearest" });
    }
    const go = (i) => { const r = rows[i]; if (!r) return; close(); r.go(); };
    const open = (p) => () => { location.href = `${ROOT}parts/${encodeURIComponent(p.s)}/`; };
    const row = (p) => ({ html: `<b>${esc(p.c || p.n)}</b>${p.c ? ` <span>${esc(p.n)}</span>` : ""} <small>${num(p.l)} ${p.u}</small>`, go: open(p) });
    async function look(fresh = false) {
      const q = inp.value.trim(), n = bases(q), me = ++asked; at = 0;
      if (!q) return close();
      const all_of_it = pasted && letters(pasted) === letters(q) ? pasted : q;
      const annotate = { html: `<b>Annotate this sequence</b> <small>${num(n)} letters</small>`, go: () => giveText(all_of_it) };
      let hits = [];
      if (n ? n <= LONGEST && !/^LOCUS\s/.test(q) : maybe(q)) {
        if (n) { rows = [annotate]; draw(); }
        try { const [find, known] = await Promise.all([lookup(), index()]); const by = new Map(known.parts.map((p) => [p.s, p]));
          if (me !== asked) return;
          hits = find(letters(q)).filter((h) => by.has(h.slug)).map((h) => ({ ...h, p: by.get(h.slug) })); } catch (e) { /* it can still be annotated */ }
        if (me !== asked) return;
      }
      const found = hits.map((h) => ({ html: `<b>${esc(h.p.c || h.p.n)}</b>${h.p.c ? ` <span>${esc(h.p.n)}</span>` : ""} <small>${told(h)}</small>`, go: open(h.p) }));
      if (n) {
        // a part, or a piece of one: show it first. Anything that holds more than a part is for the annotation.
        const is = hits.length && hits[0].how !== "holds";
        if (fresh && !is && n >= FRAGMENT) return annotate.go();
        rows = is ? [...found.slice(0, 7), annotate] : [annotate, ...found.slice(0, 7)];
        return draw();
      }
      let d; try { d = await index(); } catch (e) { return toast("The list of parts could not be loaded. Check your connection."); }
      if (me !== asked) return;
      const all = search(d, q), some = all.length ? all.slice(0, 8) : few(q) ? [] : near(d, q);
      const exact = hits.filter((h) => h.how === "same" || few(q)), own = new Set(exact.map((h) => h.slug));
      rows = [...found.slice(0, Math.min(exact.length, 4)), ...some.filter((p) => !own.has(p.s)).map(row)].slice(0, 8);
      if (all.length > 8) rows.push({ html: `All ${num(all.length)} parts for “${esc(q)}”`, go: () => { location.href = `${ROOT}parts/?q=${encodeURIComponent(q)}`; } });
      if (!all.length && few(q)) rows.push({ html: `${rows.length ? "" : "<b>No short part has this sequence.</b> "}To search inside longer parts, give at least 12 bases`, go: () => inp.focus() });
      else if (!all.length) rows.push({ html: `<b>${some.length ? "None of these?" : `No part called “${esc(q)}”.`}</b> Add a missing part`, go: () => $("[data-suggest=missing]")?.click() });
      draw();
    }
    inp.addEventListener("focus", () => index().catch(() => {}), { once: true });
    let busy = null; const see = (fresh) => { const b = busy = look(fresh).finally(() => { if (busy === b) busy = null; }); };
    inp.addEventListener("input", () => see());
    inp.addEventListener("focus", () => { if (inp.value.trim() && !rows.length) look(); });
    inp.addEventListener("blur", () => setTimeout(close, 150));
    inp.addEventListener("paste", (e) => { 
      const t = e.clipboardData.getData("text"); if (!bases(t)) return;
      e.preventDefault();
      if (/^LOCUS\s/.test(t.trim()) || bases(t) > LONGEST || (t.match(/^>/gm) || []).length > 1) return giveText(t);
      pasted = t; inp.value = letters(t); see(true);
    });
    inp.addEventListener("keydown", async (e) => {
      if (e.key === "ArrowDown" || e.key === "ArrowUp") { e.preventDefault(); if (rows.length) { at = (at + (e.key === "ArrowDown" ? 1 : rows.length - 1)) % rows.length; draw(); } }
      else if (e.key === "Enter") { e.preventDefault(); if (busy) await busy; else if (!rows.length) await look(); go(at); }
      else if (e.key === "Escape") { e.stopPropagation(); close(); }
    });
    ul.addEventListener("mousedown", (e) => { const li = e.target.closest("li"); if (li) { e.preventDefault(); go(+li.dataset.i); } });
    $("#open").onclick = () => { $("#file").click(); start(); };
    $("#file").addEventListener("change", (e) => { if (e.target.files[0]) giveFile(e.target.files[0]); e.target.value = ""; });
    // a file dropped anywhere is meant for the page, not for the browser
    ["dragenter", "dragover"].forEach((t) => document.addEventListener(t, (e) => { e.preventDefault(); document.body.classList.add("drag"); start(); }));
    ["dragleave", "drop"].forEach((t) => document.addEventListener(t, () => document.body.classList.remove("drag")));
    document.addEventListener("drop", (e) => {
      e.preventDefault();
      if (e.dataTransfer.files[0]) giveFile(e.dataTransfer.files[0]);
      else { const t = e.dataTransfer.getData("text"); if (t && bases(t)) giveText(t); }
    });
  }

  // ---------------------------------------------------------------- the viewer, shared with seqmake
  // It colors a feature by the ``part_type`` it is given, in the colors of this site. What is no part here (a frame
  // no part covers, a feature of the visitor's own) stays grey: the color would say more than the page knows.
  const UNKNOWN = "#8e9cb0";
  // The sequence viewer counts the bases that fit on a line when it starts, often before its font has arrived, and
  // counts again only when its width changes: with a narrower font in the meantime, the lines end up too long.
  // So its frame gets one pixel narrower once the font is there. Call it right after mounting the viewer in ``el``.
  function recount(el) {
    const f = $("iframe", el);
    f.addEventListener("load", async () => {
      await f.contentDocument.fonts.load("12px 'JetBrains Mono'", "ACGT").catch(() => {});
      f.style.width = "calc(100% - 1px)";
    }, { once: true });
  }
  // the frame of a map takes the height of its drawing
  function fit(el, max = 9999, n = 0) {
    const f = $("iframe", el), all = [...(f?.contentDocument?.querySelectorAll("svg[viewBox]") || [])];
    const h = Math.max(0, ...all.map((v) => v.getBoundingClientRect().bottom));
    if (h > 50) f.style.height = Math.min(max, Math.ceil(h + 4)) + "px";
    if (n < 25) setTimeout(fit, h > 50 ? 200 : 80, el, max, h > 50 ? n + 5 : n + 1);
  }

  document.addEventListener("DOMContentLoaded", () => { paint(); box(); });
  return { ROOT, $, $$, esc, num, plural, params, sign, ink, toast, copy, index, search, near, compare, called, isSequence, taken, UNKNOWN, fit, recount, set onPlasmid(f) { onPlasmid = f; } };
})();
