// The annotation page: input, the worker that runs the engine, and the result.
"use strict";
(function () {
  const $ = (id) => document.getElementById(id);
  const seq = $("seq"), go = $("go"), status = $("status"), inbox = $("inbox");
  let file = null;          // {name, bytes} when a file was opened or dropped
  let busy = false, ready = false, nextId = 1, dlUrl = null;

  // theme toggle, shared with the rest of the site
  const KEY = "seqmake-parts-theme";
  try { const t = localStorage.getItem(KEY); if (t) document.documentElement.setAttribute("data-theme", t); } catch (e) {}
  const tt = $("themeToggle");
  if (tt) tt.onclick = () => {
    const n = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", n);
    try { localStorage.setItem(KEY, n); } catch (e) {}
  };

  function say(text, err) { status.textContent = text; status.classList.toggle("err", !!err); }
  function refresh() { go.disabled = busy || !(file || seq.value.trim()); }

  const worker = new Worker("worker.js");
  worker.onmessage = (ev) => {
    const m = ev.data;
    if (m.type === "status") { if (!busy || !ready) say(m.text); }
    else if (m.type === "ready") {
      ready = true;
      if (!busy) say(`Ready: ${m.info.n_parts} catalog parts loaded in ${m.info.load_s} s.`);
    } else if (m.type === "result") {
      busy = false; refresh();
      const r = JSON.parse(m.json);
      if (r.error) { say(r.error, true); return; }
      say(`Annotated in ${m.seconds} s.`);
      show(r);
    } else if (m.type === "error") {
      busy = false; refresh();
      say(m.text, true);
    }
  };
  worker.postMessage({ type: "boot" });
  say("Loading the annotation engine (about 20 MB, first visit only)…");

  function run() {
    let name, bytes;
    if (file) { name = file.name; bytes = file.bytes.slice(0); }
    else { name = ""; bytes = new TextEncoder().encode(seq.value).buffer; }
    busy = true; refresh();
    say(ready ? "Annotating…" : "Annotating as soon as the engine is loaded…");
    worker.postMessage({ type: "annotate", id: nextId++, name, bytes,
                         circular: $("circular").checked }, [bytes]);
  }

  async function openFile(f) {
    const buf = await f.arrayBuffer();
    file = { name: f.name, bytes: buf };
    const head = new Uint8Array(buf.slice(0, 1))[0];
    seq.value = head === 9 ? `[SnapGene file ${f.name}]`
      : new TextDecoder().decode(buf.slice(0, 200000));
    refresh(); run();
  }

  go.onclick = run;
  seq.addEventListener("input", () => { file = null; refresh(); });
  $("file").addEventListener("change", (e) => { if (e.target.files[0]) openFile(e.target.files[0]); });
  ["dragenter", "dragover"].forEach((t) => inbox.addEventListener(t, (e) => {
    e.preventDefault(); inbox.classList.add("drag"); }));
  ["dragleave", "drop"].forEach((t) => inbox.addEventListener(t, () => inbox.classList.remove("drag")));
  inbox.addEventListener("drop", (e) => {
    e.preventDefault();
    if (e.dataTransfer.files[0]) openFile(e.dataTransfer.files[0]);
  });
  $("example").onclick = async () => {
    const text = await (await fetch("example-pUC19.fasta")).text();
    file = null; seq.value = text; $("circular").checked = true; refresh(); run();
  };

  function esc(s) {
    return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  }

  function show(r) {
    $("result").hidden = false;
    $("rname").textContent = r.name;
    const nParts = new Set(r.parts.map((p) => p.slug)).size;
    $("rmeta").innerHTML = [`${r.length.toLocaleString()} bp`, r.topology,
      `${nParts} catalog part${nParts === 1 ? "" : "s"}`, `${r.n_features} features`]
      .map((x) => `<span>${esc(x)}</span>`).join("");
    const notes = $("rnotes");
    notes.innerHTML = r.notes.map((n) => `<li>${esc(n)}</li>`).join("");
    notes.hidden = !r.notes.length;
    window.SeqmakePartView.mount($("view"), r.molecule,
      { height: 560, panels: ["features", "map", "sequence"], selectMain: false });
    if (dlUrl) URL.revokeObjectURL(dlUrl);
    dlUrl = URL.createObjectURL(new Blob([r.genbank], { type: "text/plain" }));
    const dl = $("dlgb");
    dl.href = dlUrl;
    dl.download = (r.molecule.name || "annotated") + ".gb";
    const body = $("found").querySelector("tbody");
    body.innerHTML = r.parts.map((p) =>
      `<tr class="${p.minor ? "minor" : ""}"><td><a href="../parts/${encodeURIComponent(p.slug)}/">${esc(p.label)}</a>`
      + `${p.minor ? '<span class="mtag">minor</span>' : ""}</td><td>${esc(p.type)}</td>`
      + `<td class="num">${p.start.toLocaleString()}–${p.end.toLocaleString()}</td>`
      + `<td class="num">${p.strand}</td></tr>`).join("");
    $("found").hidden = !r.parts.length;
    $("nofound").hidden = !!r.parts.length;
  }

  refresh();
})();
