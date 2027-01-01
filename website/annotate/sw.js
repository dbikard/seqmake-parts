// Keeps the engine and the catalog in the browser, so a second visit starts at once
// and the page works offline. It only ever handles files of this site; a visitor's
// sequence is never part of a request, so it is never seen here.
"use strict";
const CACHE = "annotate-{{BUILD}}";
const ENGINE = "engine-{{PYODIDE}}";      // the 20 MB that a new build of the page does not change
const HEAVY = /\/(pyodide|wheels|fonts|proteins)\/|\/(catalog|parts|page)-[0-9a-f]+\.(json|gz|zip)$/;   // named by content or version

// what the page needs besides the engine: kept before the page says it is ready
const PAGE = ["./", ..."{{PAGE_FILES}}".split(" "), "worker.js", "../assets/site.css", "../assets/site.js", "../assets/count.js", "../assets/signs.svg", "../assets/search.json",
              "../assets/seqmake-part-view.js", "../assets/suggest.js", "../assets/fonts/fonts.css", "example-pUC19.fasta", "config.json"];

self.addEventListener("install", (e) => {
  self.skipWaiting();
  e.waitUntil(caches.open(CACHE).then((c) => c.addAll(PAGE)));
});
self.addEventListener("activate", (e) => e.waitUntil((async () => {
  for (const k of await caches.keys()) if (/^(annotate|engine)-/.test(k) && k !== CACHE && k !== ENGINE) await caches.delete(k);
  await self.clients.claim();
})()));

// one wheel, one catalog and one build of the page's code are kept: a new one takes the place of the old
async function keep(cache, request, response) {
  await cache.put(request, response);
  const path = new URL(request.url).pathname, kind = [/\/wheels\//, /\/catalog-[0-9a-f]+\.json$/, /\/parts-[0-9a-f]+\.gz$/, /\/page-[0-9a-f]+\.zip$/].find((x) => x.test(path));
  if (!kind) return;
  for (const old of await cache.keys()) {
    const p = new URL(old.url).pathname;
    if (kind.test(p) && p !== path) await cache.delete(old);
  }
}

// what the page loaded before this worker was there
self.addEventListener("message", (e) => {
  if (!e.data?.keep) return;
  e.waitUntil((async () => {
    const c = await caches.open(ENGINE).catch(() => null);
    for (const u of c ? e.data.keep : []) {
      const url = new URL(u);
      if (url.origin !== self.location.origin || !HEAVY.test(url.pathname) || await c.match(u, { ignoreVary: true })) continue;
      const r = await fetch(u, { cache: "force-cache" }).catch(() => null);
      if (r?.ok) await keep(c, new Request(u), r).catch(() => {});
    }
    e.ports[0]?.postMessage("kept");
  })());
});

self.addEventListener("fetch", (e) => {
  const url = new URL(e.request.url);
  if (e.request.method !== "GET" || url.origin !== self.location.origin) return;
  if (HEAVY.test(url.pathname)) {              // from the cache when it is there
    e.respondWith((async () => {
      // storage that is full or blocked must not stop the page: then it comes from the network
      const c = await caches.open(ENGINE).catch(() => null);
      const hit = c && await c.match(e.request, { ignoreVary: true }).catch(() => null);
      if (hit) return hit;
      const r = await fetch(e.request);
      if (r.ok && c) keep(c, e.request, r.clone()).catch(() => {});
      return r;
    })());
    return;
  }
  e.respondWith((async () => {                 // the page itself: fresh when online
    const c = await caches.open(CACHE).catch(() => null);
    try {
      const r = await fetch(e.request);
      if (r.ok && c) c.put(e.request, r.clone()).catch(() => {});
      return r;
    } catch (err) {
      const hit = c && await c.match(e.request, { ignoreSearch: true, ignoreVary: true });
      if (hit) return hit;
      throw err;
    }
  })());
});
