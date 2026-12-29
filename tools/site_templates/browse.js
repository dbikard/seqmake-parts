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
  // the facts a part of this type is chosen by (tools/part_filters.py); a part without one is "not stated"
  const FACTS = JSON.parse($("#factdata").textContent), box = $("#facts"), NONE = "not stated", FEW = 12;
  const chosen = () => $$("[data-f]", box).map((el) => [el.dataset.f, el.value.trim()]).filter((x) => x[1]);
  const states = (s, f, v) => { const have = FACTS.parts[s]?.[f] || []; return v === NONE ? !have.length : have.some((x) => x.toLowerCase() === v.toLowerCase()); };
  function filters(t, asked) {
    const mine = [...rows].filter(([, li]) => li.dataset.t === t).map(([s]) => s);
    box.replaceChildren(...(FACTS.types[t] || []).map(({ id, label, values }) => {
      const n = (v) => mine.filter((s) => states(s, id, v)).length, all = [...values, ...(n(NONE) ? [NONE] : [])];
      const el = document.createElement("label"), field = document.createElement(values.length > FEW ? "input" : "select");
      el.append(label + " ", field); field.dataset.f = id;
      if (values.length > FEW) {                              // many values: type to search among them
        const list = document.createElement("datalist"); list.id = "l-" + id;
        list.append(...all.map((v) => new Option(`${n(v)}`, v))); el.append(list);
        field.setAttribute("list", list.id); field.type = "search"; field.placeholder = "Any"; field.autocomplete = "off";
        field.value = asked?.get(id) || ""; field.oninput = () => show(true);
      } else {
        field.append(new Option("Any", ""), ...all.map((v) => new Option(`${v} (${n(v)})`, v)));
        field.value = all.includes(asked?.get(id)) ? asked.get(id) : ""; field.onchange = () => show(true);
      }
      return el;
    }));
    box.hidden = !box.children.length;
  }
  let turn = 0;
  async function show(push) {
    const t = type.value, h = host.value, q = text.value.trim(), want = chosen(), me = ++turn;
    // a value half typed narrows nothing yet
    const by = want.filter(([f, v]) => v === NONE || (FACTS.types[t] || []).some((x) => x.id === f && x.values.some((y) => y.toLowerCase() === v.toLowerCase())));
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
      li.hidden = !((!t || li.dataset.t === t) && works(li, h) && (!wanted || wanted.has(s)) && by.every(([f, v]) => states(s, f, v)));
      if (!li.hidden) n++;
    }
    // words sort the parts by how well they fit; without words they stand under their type
    if (found.children.length) for (const [s, li] of rows) home.get(s).append(li);
    if (order) found.replaceChildren(...order.map((s) => rows.get(s)).filter((li) => li && !li.hidden));
    found.hidden = !order;
    for (const g of groups) { g.hidden = !!order || !$("li:not([hidden])", g); $("h2", g).hidden = !!t; }
    count.textContent = plural(n, "part");
    // a part missing from the list may only lack the fact: say how many do
    const silent = by.filter(([, v]) => v !== NONE).map(([f]) => [(FACTS.types[t] || []).find((x) => x.id === f).label, [...rows].filter(([s, li]) => li.dataset.t === t && states(s, f, NONE)).length]).filter((x) => x[1]);
    $("#nofact").hidden = !silent.length;
    $("#nofact").textContent = silent.map(([label, k]) => `“${label}” is not stated for ${plural(k, "more part")}.`).join(" ");
    $("#none").hidden = !!n;
    const c = type.selectedOptions[0];
    $("#ptitle").textContent = t ? c.textContent : "All parts";
    $("#pabout").textContent = t ? c.title : "";
    Site.ink(t);
    if (push) {
      const u = new URLSearchParams(Object.entries({ t, host: h, q, ...Object.fromEntries(by) }).filter((x) => x[1])).toString();
      history.replaceState(null, "", u ? "?" + u : location.pathname);
    }
  }
  const p = params(), set = (el, v) => { if (v && [...el.options].some((o) => o.value === v)) el.value = v; };
  set(type, p.get("t")); set(host, p.get("host")); text.value = p.get("q") || "";
  filters(type.value, p);
  type.onchange = () => { filters(type.value); show(true); };
  host.onchange = () => show(true);
  let wait;
  text.oninput = () => { clearTimeout(wait); wait = setTimeout(show, 120, true); };
  $("#filters").hidden = false;
  show(false);
})();
