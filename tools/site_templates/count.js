// Counts visits, to know whether anybody uses the site (privacy/#counted says so). The only file of
// the site that sends anything on its own. It never reads what a visitor gives: a page tells it that a
// plasmid was annotated with an event that carries nothing. The page's title is not sent either: on the
// annotation page it holds the plasmid's name. Only the public site counts, not a copy or a test.
"use strict";
(() => {
  const TO = "https://plasmidpedia.goatcounter.com/count";
  if (location.hostname !== "plasmidpedia.github.io" || navigator.webdriver || navigator.globalPrivacyControl || navigator.doNotTrack === "1") return;
  const count = (path, event) => {
    const q = new URLSearchParams({ p: path, rnd: Math.random().toString(36).slice(2, 7) });
    if (event) q.set("e", "true");
    else try { const from = new URL(document.referrer).origin; if (from !== location.origin) q.set("r", from); } catch (e) { /* came from nowhere */ }
    try { navigator.sendBeacon(`${TO}?${q}`); } catch (e) { /* not counted */ }
  };
  count(location.pathname);
  document.addEventListener("plasmid-annotated", () => count("annotated-a-plasmid", true));
  document.addEventListener("example-annotated", () => count("annotated-the-example", true));
  document.addEventListener("click", (e) => {      // the site's own files; an annotated plasmid is a blob: and is not counted
    const a = e.target.closest("a[download]"); if (!a) return;
    const u = new URL(a.href, location.href);
    if (u.origin === location.origin && /^https?:/.test(a.href)) count("download" + u.pathname, true);
  });
})();
