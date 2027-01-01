// The list of all parts: narrowed by type, host, the facts of a type, and words. The page holds
// every part already, grouped by type, so it also works without this script.
"use strict";
(() => {
  const { $, $$, plural, num, esc, params } = Site;
  const DATA = JSON.parse($("#filterdata").textContent);      // types, hosts, facts: see browse_page in website/site.py
  const text = $("#ftext"), found = $("#found"), groups = $$("section[data-t]"), bar = $("#filters"), menu = $("#fmenu");
  const rows = new Map($$("li[data-s]").map((li) => [li.dataset.s, li])), home = new Map([...rows].map(([s, li]) => [s, li.parentNode]));
  const NONE = "not stated", FEW = 12, picked = {}, broader = Object.fromEntries(DATA.hosts.map((h) => [h.v, h.broader]));
  // a part works in the host asked for, in a narrower group of it, or anywhere
  const works = (li, h) => li.dataset.h.split(" ").some((x) => {
    if (x === "any") return true;
    for (; x; x = broader[x]) if (x === h) return true;
    return false;
  });
  const states = (s, f, v) => { const have = DATA.facts[s]?.[f] || []; return v === NONE ? !have.length : have.some((x) => x.toLowerCase() === v.toLowerCase()); };

  // the filters in use: type and host always, then the facts a part of this type is chosen by
  const TYPE = { id: "t", label: "Type", options: DATA.types, fits: (s, v) => rows.get(s).dataset.t === v };
  const HOST = { id: "host", label: "Host", options: DATA.hosts, fits: (s, v) => works(rows.get(s), v) };
  const facts = (t) => (DATA.filters[t] || []).map(({ id, label, values }) => ({ id, label, fact: true, fits: (s, v) => states(s, id, v),
    options: [...values.map((v) => ({ v, label: v })), { v: NONE, label: "Not stated", last: true }] }));
  let all = [TYPE, HOST], wanted = null, order = null;
  const passes = (s, but) => (!wanted || wanted.has(s)) && all.every((f) => f === but || !picked[f.id] || f.fits(s, picked[f.id]));
  const name = (f) => f.options.find((o) => o.v === picked[f.id])?.label;

  // ---- one button per filter; one in use shows its value, and a cross to drop it
  function draw() {
    $(".fset", bar).innerHTML = all.map((f) => `<span class="fone${picked[f.id] ? " on" : ""}"><button type="button" class="fopen" data-open="${f.id}" aria-haspopup="dialog" aria-expanded="false">`
      + `${esc(f.label)}${picked[f.id] ? ` <b>${esc(name(f))}</b>` : '<svg viewBox="0 0 12 12" aria-hidden="true"><path d="M2.5 4.5 6 8l3.5-3.5"/></svg>'}</button>`
      + `${picked[f.id] ? `<button type="button" class="fdrop" data-drop="${f.id}" aria-label="Remove the filter ${esc(f.label)}"><svg viewBox="0 0 12 12" aria-hidden="true"><path d="m3 3 6 6M9 3 3 9"/></svg></button>` : ""}</span>`).join("");
  }
  function pick(id, v) {
    if (v) picked[id] = v; else delete picked[id];
    if (id === "t") { for (const f of all) if (f.fact) delete picked[f.id]; all = [TYPE, HOST, ...facts(v)]; }
    close(); draw(); show(true);
    $(`[data-open="${id}"]`, bar)?.focus({ preventScroll: true });
    if (bar.getBoundingClientRect().top <= 0) $("#ptitle").scrollIntoView();
  }

  // ---- the menu: the values with how many parts each would leave; many values can be searched
  let open = null, at = -1;
  const items = () => $$("[role=option]", menu);
  function mark(i) {
    const its = items(); at = its.length ? (i + its.length) % its.length : -1;
    its.forEach((el, k) => el.classList.toggle("at", k === at));
    const box = $("input", menu) || $("[role=listbox]", menu);
    if (at < 0) return box.removeAttribute("aria-activedescendant");
    box.setAttribute("aria-activedescendant", its[at].id); its[at].scrollIntoView({ block: "nearest" });
  }
  function list(q) {
    const rest = [...rows.keys()].filter((s) => passes(s, open)), words = q.toLowerCase(); let group = "";
    const out = open.options.filter((o) => o.label.toLowerCase().includes(words)).map((o, i) => {
      const n = rest.filter((s) => open.fits(s, o.v)).length, on = picked[open.id] === o.v;
      if (!n && !on) return "";
      const head = o.group && o.group !== group ? `<div class="fgroup" role="presentation">${esc(group = o.group)}</div>` : "";
      return `${head}<div role="option" id="fo-${i}" data-v="${esc(o.v)}" aria-selected="${on}" class="${o.broader ? "sub" : ""}${o.last ? " last" : ""}">`
        + `${open === TYPE ? `<span class="sg i-${o.v}">${Site.sign(o.v)}</span>` : ""}<span>${esc(o.label)}</span><small>${num(n)}</small></div>`;
    }).join("");
    $("[role=listbox]", menu).innerHTML = out || '<p class="src">Nothing by that name.</p>';
    const now = q ? 0 : items().findIndex((el) => el.getAttribute("aria-selected") === "true");
    at = -1; if (now >= 0) mark(now);                          // nothing chosen: the menu opens at its top
  }
  function show_menu(button) {
    const f = all.find((x) => x.id === button.dataset.open), again = open === f;
    close(); if (again) return;
    open = f; button.setAttribute("aria-expanded", "true");
    const many = f.options.length > FEW;
    menu.innerHTML = `${many ? `<input type="search" placeholder="Search" aria-label="Search ${esc(f.label)}" role="combobox" aria-expanded="true" aria-controls="fo" autocomplete="off">` : ""}<div role="listbox" id="fo" aria-label="${esc(f.label)}" tabindex="-1"></div>`;
    menu.setAttribute("aria-label", f.label); menu.hidden = false;
    const left = button.getBoundingClientRect().left - bar.getBoundingClientRect().left;
    menu.style.left = Math.max(0, Math.min(left, bar.clientWidth - menu.offsetWidth)) + "px";
    list(""); (many ? $("input", menu) : $("[role=listbox]", menu)).focus({ preventScroll: true });
  }
  function close() { if (open) $(`[data-open="${open.id}"]`, bar)?.setAttribute("aria-expanded", "false"); open = null; menu.hidden = true; }

  bar.addEventListener("click", (e) => {
    const b = e.target.closest("[data-open]"), x = e.target.closest("[data-drop]"), o = e.target.closest("[role=option]");
    if (b) show_menu(b); else if (x) pick(x.dataset.drop, ""); else if (o) pick(open.id, picked[open.id] === o.dataset.v ? "" : o.dataset.v);
  });
  menu.addEventListener("input", (e) => list(e.target.value.trim()));
  menu.addEventListener("keydown", (e) => {
    const step = { ArrowDown: 1, ArrowUp: -1 }[e.key];
    if (step) mark(at < 0 ? (step < 0 ? -1 : 0) : at + step);
    else if (e.key === "Enter") items()[at]?.click();
    else if (e.key === "Escape") { const b = $(`[data-open="${open.id}"]`, bar); close(); b.focus(); }
    else return;
    e.preventDefault();
  });
  document.addEventListener("pointerdown", (e) => { if (open && !e.target.closest("#fmenu,[data-open]")) close(); });
  bar.addEventListener("focusout", (e) => { if (open && e.relatedTarget && !menu.contains(e.relatedTarget) && !e.relatedTarget.closest("[data-open]")) close(); });
  $("#fclear").onclick = () => { text.value = ""; for (const f of all) if (f !== TYPE) delete picked[f.id]; draw(); show(true); text.focus(); };

  // ---- the list
  let turn = 0;
  async function show(push) {
    const t = picked.t || "", q = text.value.trim(), me = ++turn;
    order = null;
    if (q) {
      try {
        const d = await Site.index();
        if (me !== turn) return;
        order = Site.search(d, q).map((p) => p.s);
        if (!order.length) order = Site.near(d, q, 8).map((p) => p.s);
      } catch (e) { order = null; }
    }
    wanted = order && new Set(order);
    let n = 0, of = 0;
    for (const [s, li] of rows) {
      li.hidden = !passes(s);
      if (!li.hidden) n++;
      if (!t || li.dataset.t === t) of++;
    }
    // words sort the parts by how well they fit; without words they stand under their type
    if (found.children.length) for (const [s, li] of rows) home.get(s).append(li);
    if (order) found.replaceChildren(...order.map((s) => rows.get(s)).filter((li) => li && !li.hidden));
    found.hidden = !order;
    for (const g of groups) { g.hidden = !!order || !$("li:not([hidden])", g); $("h2", g).hidden = !!t; }
    const narrowed = !!q || all.some((f) => f !== TYPE && picked[f.id]);
    $("#fcount").textContent = narrowed ? `${num(n)} of ${plural(of, "part")}` : plural(n, "part");
    // a part missing from the list may only lack the fact: say how many do
    const silent = all.filter((f) => f.fact && picked[f.id] && picked[f.id] !== NONE)
      .map((f) => [f.label, [...rows.keys()].filter((s) => passes(s, f) && f.fits(s, NONE)).length]).filter((x) => x[1]);
    $("#nofact").textContent = silent.map(([label, k]) => `“${label}” is not stated for ${plural(k, "more part")}.`).join(" ");
    $("#fnote").hidden = !narrowed;
    $("#none").hidden = !!n;
    const c = DATA.types.find((x) => x.v === t);
    $("#ptitle").textContent = c ? c.label : "All parts";
    $("#pabout").textContent = c ? c.about : "";
    if (c?.more) { const a = document.createElement("a"); [a.href, a.textContent] = c.more; $("#pabout").append(" ", a); }
    Site.ink(t);
    if (push) {
      const u = new URLSearchParams([...all.map((f) => [f.id, picked[f.id]]), ["q", q]].filter((x) => x[1])).toString();
      history.replaceState(null, "", u ? "?" + u : location.pathname);
    }
  }

  // ---- what the address asks for
  const asked = params(), take = (f) => { const v = (asked.get(f.id) || "").toLowerCase(), o = v && f.options.find((x) => x.v.toLowerCase() === v); if (o) picked[f.id] = o.v; };
  take(TYPE); all = [TYPE, HOST, ...facts(picked.t)]; all.slice(1).forEach(take);
  text.value = asked.get("q") || "";
  let wait;
  text.oninput = () => { clearTimeout(wait); wait = setTimeout(show, 120, true); };
  bar.hidden = false; draw(); show(false);
})();
