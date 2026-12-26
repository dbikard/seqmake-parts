// The annotation page's worker: Pyodide + seqmake-annotate, off the main thread.
// Everything is fetched from this site (no CDN): Pyodide under ../../pyodide/,
// the engine wheel, the prepared parts and the page's compiled Python next to this file.
// Messages in:  {type: "boot"} | {type: "annotate", id, name, bytes (ArrayBuffer), circular, orfs} |
//               {type: "protein", id, protein, known, orfs}   name the protein of one open reading frame
//               {type: "orfs", id, orfs}     orfs: the open reading frames to show, as JSON
// Messages out: {type: "status", text} | {type: "progress", at} | {type: "ready", info} |
//               {type: "result", id, json} | {type: "rest", id, json} | {type: "orfs", id, json} | {type: "error", id?, text}
"use strict";

const HERE = self.location.href.replace(/[^/]*$/, "");
let cfg = null, proteins = null, ready = null, up = false, used = false;

const get = async (rel) => {
  const r = await fetch(new URL(rel, HERE).href);
  if (!r.ok) throw new Error(`could not load ${rel} (${r.status})`);
  return r;
};

// How far the start has come, 0 to 1: the bytes that have arrived count for the first two thirds, then each step.
let done = 0, far = 0;
function step(to) { far = Math.max(far, to); self.postMessage({ type: "progress", at: far }); }
const load = self.fetch.bind(self);
self.fetch = async (...a) => {              // Pyodide's own downloads are counted too
  const r = await load(...a);
  if (up || !r.ok || !r.body) return r;
  const count = new TransformStream({ transform(part, c) {
    done += part.byteLength; c.enqueue(part);
    if (cfg) step(Math.floor(65 * Math.min(1, done / cfg.bytes)) / 100);
  } });
  return new Response(r.body.pipeThrough(count), { status: r.status, headers: r.headers });
};

async function boot() {
  const t0 = performance.now();
  cfg = await (await get("config.json")).json();
  self.postMessage({ type: "status", text: "Loading the annotation engine…" });
  // the catalog and the page's Python come down while Python starts
  const bytes = (rel) => get(rel).then((r) => r.arrayBuffer()).then((b) => new Uint8Array(b));
  const rest = Promise.all([get(cfg.catalog).then((r) => r.json()), bytes(cfg.parts), bytes(cfg.code)]);
  rest.catch(() => {});
  importScripts(new URL(cfg.pyodide_dir + "pyodide.js", HERE).href);
  const pyodide = await loadPyodide({ indexURL: new URL(cfg.pyodide_dir, HERE).href,
                                      packages: ["biopython", new URL(cfg.wheel, HERE).href] });
  step(.7);
  const [bundle, parts, code] = await rest;
  pyodide.FS.writeFile("/home/pyodide/page.zip", code);
  pyodide.runPython("import sys, warnings; sys.path.insert(0, '/home/pyodide/page.zip'); "
                    + "warnings.simplefilter('ignore')");
  const page = pyodide.pyimport("annotate_page");
  step(.85);
  const info = JSON.parse(page.init(parts, JSON.stringify(bundle.parts || {}),
                                    JSON.stringify(bundle.stories || [])));
  step(.9);
  info.release = bundle.release || null;
  info.parts = bundle.parts || {};
  info.load_s = +((performance.now() - t0) / 1000).toFixed(1);
  info.files = performance.getEntriesByType("resource").map((e) => e.name);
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

// The restriction sites and the GenBank file follow: nobody waits for them to see the map. When something else is asked
// meanwhile, that comes first.
let later = 0;
function more(page, id) {
  clearTimeout(later);
  later = setTimeout(() => { try { self.postMessage({ type: "rest", id, json: page.rest() }); } catch (e) { /* they come with the next plasmid */ } }, 30);
}

self.onmessage = async (ev) => {
  const msg = ev.data;
  if (msg.type === "annotate") used = true;
  try {
    ready = ready || boot();
    const page = await ready;
    up = true;
    if (msg.type === "orfs") { self.postMessage({ type: "orfs", id: msg.id, json: page.frames(msg.orfs) }); more(page, msg.id); }
    if (msg.type === "protein") { self.postMessage(await protein(page, msg)); return more(page, msg.id); }
    if (msg.type !== "annotate") return;
    const t = performance.now();
    const json = page.annotate(new Uint8Array(msg.bytes), msg.name || "", !!msg.circular, msg.orfs || "");
    self.postMessage({ type: "result", id: msg.id, json,
                       seconds: +((performance.now() - t) / 1000).toFixed(2) });
    more(page, msg.id);
  } catch (e) {
    // an annotation asked for while the engine loads fails with it: that is no fault of the file
    if (!up) ready = null;                // let the next try start again
    self.postMessage({ type: "error", id: msg.id, boot: !up,
                       text: !up ? "The annotation engine could not start. " + e.message : String(e.message || e) });
  }
};
