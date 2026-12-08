// The annotation page's worker: Pyodide + seqmake-annotate, off the main thread.
// Everything is fetched from this site (no CDN): Pyodide under ../../pyodide/,
// the engine wheel, the catalog bundle and annotate_page.py next to this file.
// Messages in:  {type: "annotate", id, name, bytes (ArrayBuffer), circular}
// Messages out: {type: "status", text} | {type: "ready", info} |
//               {type: "result", id, json} | {type: "error", id?, text}
"use strict";

const HERE = self.location.href.replace(/[^/]*$/, "");
const CONFIG_URL = HERE + "config.json";
let ready = null;

async function boot() {
  const cfg = await (await fetch(CONFIG_URL)).json();
  const t0 = performance.now();
  self.postMessage({ type: "status", text: "Loading Python (first visit only)…" });
  importScripts(new URL(cfg.pyodide_dir + "pyodide.js", HERE).href);
  const pyodide = await loadPyodide({ indexURL: new URL(cfg.pyodide_dir, HERE).href });
  self.postMessage({ type: "status", text: "Loading the annotation engine…" });
  await pyodide.loadPackage(["biopython", "pydantic"]);
  await pyodide.loadPackage(new URL(cfg.wheel, HERE).href);
  self.postMessage({ type: "status", text: "Loading the catalog…" });
  const bundle = await (await fetch(new URL(cfg.catalog, HERE).href)).json();
  pyodide.FS.mkdirTree("/catalog");
  for (const [fname, text] of Object.entries(bundle.files)) {
    pyodide.FS.writeFile("/catalog/" + fname, text);
  }
  const src = await (await fetch(HERE + "annotate_page.py")).text();
  pyodide.FS.writeFile("/home/pyodide/annotate_page.py", src);
  pyodide.runPython("import sys, warnings; sys.path.insert(0, '/home/pyodide'); "
                    + "warnings.simplefilter('ignore')");
  const page = pyodide.pyimport("annotate_page");
  const info = JSON.parse(page.init("/catalog", JSON.stringify(bundle.parts || {})));
  info.release = bundle.release || null;
  info.parts = bundle.parts || {};
  info.load_s = +((performance.now() - t0) / 1000).toFixed(1);
  self.postMessage({ type: "ready", info });
  return page;
}

self.onmessage = async (ev) => {
  const msg = ev.data;
  if (msg.type === "boot") {
    ready = ready || boot().catch((e) => {
      self.postMessage({ type: "error", text: "Could not start the annotation engine: " + e });
      ready = null;
      throw e;
    });
    return;
  }
  if (msg.type !== "annotate") return;
  try {
    ready = ready || boot();
    const page = await ready;
    const t = performance.now();
    const json = page.annotate(new Uint8Array(msg.bytes), msg.name || "", !!msg.circular);
    self.postMessage({ type: "result", id: msg.id, json,
                       seconds: +((performance.now() - t) / 1000).toFixed(2) });
  } catch (e) {
    self.postMessage({ type: "error", id: msg.id, text: String(e) });
  }
};
