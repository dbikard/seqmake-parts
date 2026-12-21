// Keeps the engine and the catalog in the browser, so a second visit starts at once
// and the page works offline. It only ever handles files of this site; a visitor's
// sequence is never part of a request, so it is never seen here.
"use strict";
const CACHE = "annotate-{{BUILD}}";
const HEAVY = /\/(pyodide|wheels|fonts)\/|\/catalog-[0-9a-f]+\.json$/;   // named by content or version

self.addEventListener("install", () => self.skipWaiting());
self.addEventListener("activate", (e) => e.waitUntil((async () => {
  for (const k of await caches.keys()) if (k.startsWith("annotate-") && k !== CACHE) await caches.delete(k);
  await self.clients.claim();
})()));

self.addEventListener("fetch", (e) => {
  const url = new URL(e.request.url);
  if (e.request.method !== "GET" || url.origin !== self.location.origin) return;
  if (HEAVY.test(url.pathname)) {              // from the cache when it is there
    e.respondWith((async () => {
      const c = await caches.open(CACHE);
      const hit = await c.match(e.request, { ignoreVary: true });
      if (hit) return hit;
      const r = await fetch(e.request);
      if (r.ok) c.put(e.request, r.clone()).catch(() => {});
      return r;
    })());
    return;
  }
  e.respondWith((async () => {                 // the page itself: fresh when online
    const c = await caches.open(CACHE);
    try {
      const r = await fetch(e.request);
      if (r.ok) c.put(e.request, r.clone()).catch(() => {});
      return r;
    } catch (err) {
      const hit = await c.match(e.request, { ignoreSearch: true, ignoreVary: true });
      if (hit) return hit;
      throw err;
    }
  })());
});
