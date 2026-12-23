// The list of all parts: narrowed by type, host and words. The page holds every part already,
// grouped by type, so it also works without this script.
"use strict";
(() => {
  const { $, $$, plural, params } = Site;
  const type = $("#ftype"), host = $("#fhost"), text = $("#ftext"), count = $("#fcount"), found = $("#found"), groups = $$("section[data-t]");
  const HOSTS = JSON.parse($("#hosts").textContent);          // id -> its broader group
  const rows = new Map($$("li[data-s]").map((li) => [li.dataset.s, li])), home = new Map([...rows].map(([s, li]) => [s, li.parentNode]));
  // a part works in the host asked for, in a narrower group of it, or anywhere
  const works = (li, h) => !h || li.dataset.h.split(" ").some((x) => {
    if (x === "any") return true;
    for (; x; x = HOSTS[x]) if (x === h) return true;
    return false;
  });
  let turn = 0;
  async function show(push) {
    const t = type.value, h = host.value, q = text.value.trim(), me = ++turn;
    let order = null;
    if (q) {
      try {
        const d = await Site.index();
        if (me !== turn) return;
        order = Site.search(d, q).map((p) => p.s);
        if (!order.length) order = Site.near(d, q, 8).map((p) => p.s);
      } catch (e) { order = null; }
    }
    const wanted = order && new Set(order);
    let n = 0;
    for (const [s, li] of rows) {
      li.hidden = !((!t || li.dataset.t === t) && works(li, h) && (!wanted || wanted.has(s)));
      if (!li.hidden) n++;
    }
    // words sort the parts by how well they fit; without words they stand under their type
    if (found.children.length) for (const [s, li] of rows) home.get(s).append(li);
    if (order) found.replaceChildren(...order.map((s) => rows.get(s)).filter((li) => li && !li.hidden));
    found.hidden = !order;
    for (const g of groups) { g.hidden = !!order || !$("li:not([hidden])", g); $("h2", g).hidden = !!t; }
    count.textContent = plural(n, "part");
    $("#none").hidden = !!n;
    const c = type.selectedOptions[0];
    $("#ptitle").textContent = t ? c.textContent : "All parts";
    $("#pabout").textContent = t ? c.title : "";
    Site.ink(t);
    if (push) {
      const u = new URLSearchParams(Object.entries({ t, host: h, q }).filter((x) => x[1])).toString();
      history.replaceState(null, "", u ? "?" + u : location.pathname);
    }
  }
  const p = params(), set = (el, v) => { if (v && [...el.options].some((o) => o.value === v)) el.value = v; };
  set(type, p.get("t")); set(host, p.get("host")); text.value = p.get("q") || "";
  type.onchange = host.onchange = () => show(true);
  let wait;
  text.oninput = () => { clearTimeout(wait); wait = setTimeout(show, 120, true); };
  $("#filters").hidden = false;
  show(false);
})();
