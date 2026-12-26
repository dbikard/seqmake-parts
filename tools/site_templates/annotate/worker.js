// The annotation page's worker: Pyodide + seqmake-annotate, off the main thread.
// Everything is fetched from this site (no CDN): Pyodide under ../../pyodide/,
// the engine wheel, the catalog bundle and the page's Python next to this file.
// Messages in:  {type: "boot"} | {type: "annotate", id, name, bytes (ArrayBuffer), circular, orfs} |
//               {type: "protein", id, protein, known, orfs}   name the protein of one open reading frame
//               {type: "orfs", id, orfs}     orfs: the open reading frames to show, as JSON
// Messages out: {type: "status", text} | {type: "ready", info} |
//               {type: "result", id, json} | {type: "orfs", id, json} | {type: "error", id?, text}
"use strict";

const HERE = self.location.href.replace(/[^/]*$/, "");
const PY = ["record.py", "compare.py", "facts.py", "naming.py", "genes.py", "stretches.py", "findings.py", "tidying.py", "insights.py", "design.py", "check.py", "proteins.py", "annotate_page.py"];
let cfg = null, proteins = null, ready = null, up = false, used = false;

const get = async (rel) => {
  const r = await fetch(new URL(rel, HERE).href);
  if (!r.ok) throw new Error(`could not load ${rel} (${r.status})`);
  return r;
};

async function boot() {
  const t0 = performance.now();
  cfg = await (await get("config.json")).json();
  self.postMessage({ type: "status", text: "Loading the annotation engine…" });
  // the catalog and the scripts come down while Python starts
  const bundleP = get(cfg.catalog).then((r) => r.json());
  const pyP = Promise.all(PY.map((f) => get(f).then((r) => r.text())));
  bundleP.catch(() => {}); pyP.catch(() => {});
  importScripts(new URL(cfg.pyodide_dir + "pyodide.js", HERE).href);
  const pyodide = await loadPyodide({ indexURL: new URL(cfg.pyodide_dir, HERE).href,
                                      packages: ["biopython", "pydantic"] });
  await pyodide.loadPackage(new URL(cfg.wheel, HERE).href);
  self.postMessage({ type: "status", text: "Loading the catalog…" });
  const [bundle, py] = await Promise.all([bundleP, pyP]);
  pyodide.FS.mkdirTree("/catalog");
  for (const [fname, text] of Object.entries(bundle.files)) {
    pyodide.FS.writeFile("/catalog/" + fname, text);
  }
  PY.forEach((f, i) => pyodide.FS.writeFile("/home/pyodide/" + f, py[i]));
  pyodide.runPython("import sys, warnings; sys.path.insert(0, '/home/pyodide'); "
                    + "warnings.simplefilter('ignore')");
  const page = pyodide.pyimport("annotate_page");
  const info = JSON.parse(page.init("/catalog", JSON.stringify(bundle.parts || {}),
                                    JSON.stringify(bundle.stories || [])));
  info.release = bundle.release || null;
  info.parts = bundle.parts || {};
  info.load_s = +((performance.now() - t0) / 1000).toFixed(1);
  self.postMessage({ type: "ready", info });
  // Fill the engine's indexes while the visitor looks for their file, unless they were faster.
  setTimeout(() => { if (!used) page.warm_up(); }, 50);
  return page;
}

// The protein of one open reading frame: the fingerprints of all proteins once, then the few files that hold the likely
// ones. The protein itself is compared here; what is asked for says no more than "one of these several hundred".
async function protein(page, msg) {
  try {
    const file = async (name) => new Uint8Array(await (await get(cfg.proteins + name)).arrayBuffer());
    proteins = proteins || file("fingerprints.gz").then((b) => page.load_proteins(b));
    await proteins.catch((e) => { proteins = null; throw e; });
    const files = await Promise.all(JSON.parse(page.protein_bundles(msg.protein, msg.known)).map((n) => file(`p${n}.gz`)));
    return { type: "protein", id: msg.id, json: page.name_protein(msg.protein, msg.known, files, msg.orfs) };
  } catch (e) { return { type: "protein", id: msg.id, error: String(e.message || e) }; }
}

self.onmessage = async (ev) => {
  const msg = ev.data;
  if (msg.type === "annotate") used = true;
  try {
    ready = ready || boot();
    const page = await ready;
    up = true;
    if (msg.type === "orfs") self.postMessage({ type: "orfs", id: msg.id, json: page.frames(msg.orfs) });
    if (msg.type === "protein") return void self.postMessage(await protein(page, msg));
    if (msg.type !== "annotate") return;
    const t = performance.now();
    const json = page.annotate(new Uint8Array(msg.bytes), msg.name || "", !!msg.circular, msg.orfs || "");
    self.postMessage({ type: "result", id: msg.id, json,
                       seconds: +((performance.now() - t) / 1000).toFixed(2) });
  } catch (e) {
    // an annotation asked for while the engine loads fails with it: that is no fault of the file
    if (!up) ready = null;                // let the next try start again
    self.postMessage({ type: "error", id: msg.id, boot: !up,
                       text: !up ? "The annotation engine could not start. " + e.message : String(e.message || e) });
  }
};
