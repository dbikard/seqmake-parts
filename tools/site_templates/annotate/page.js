// The annotation page: input, the worker that runs the engine, and the result.
"use strict";
(function () {
  const $ = (id) => document.getElementById(id);
  const seq = $("seq"), go = $("go"), status = $("status"), inbox = $("inbox");
  const MAX_FILE = 5e6;
  let file = null;          // {name, bytes} when a file was opened or dropped
  let busy = false, again = false, ready = false, lastId = 0, dlUrl = null;
  let cards = {};           // slug -> build_site.part_card
  let worker = null, shown = null;

  // theme toggle, shared with the rest of the site
  const KEY = "seqmake-parts-theme";
  try { const t = localStorage.getItem(KEY); if (t) document.documentElement.setAttribute("data-theme", t); } catch (e) {}
  const tt = $("themeToggle");
  if (tt) tt.onclick = () => {
    const n = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", n);
    try { localStorage.setItem(KEY, n); } catch (e) {}
  };

  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  const num = (n) => Number(n).toLocaleString("en-US");
  const range = (o) => `${num(o.start)}–${num(o.end)}`;
  const plural = (n, one, many) => `${num(n)} ${n === 1 ? one : (many || one + "s")}`;
  const list = (a) => a.length < 2 ? a.join("") : a.slice(0, -1).join(", ") + " and " + a[a.length - 1];
  const suggest = (label, about) => `<button type="button" class="sugbtn" ${Object.entries(about).filter(([, v]) => v)
    .map(([k, v]) => `data-${k}="${esc(v)}"`).join(" ")}>${label}</button>`;
  const partUrl = (slug) => `../parts/${encodeURIComponent(slug)}/`;

  function say(text, err) { status.textContent = text; status.classList.toggle("err", !!err); }
  function refresh() {
    go.disabled = busy || !(file || seq.value.trim());
    $("bar").hidden = !busy;
  }

  // ---------------------------------------------------------------- the engine
  function start() {
    worker = new Worker("worker.js");
    worker.onmessage = (ev) => {
      const m = ev.data;
      if (m.type === "status") { if (!busy) say(m.text + " You can paste your sequence already."); }
      else if (m.type === "ready") {
        ready = true;
        cards = m.info.parts || {};
        kept.then(() => { if (!busy && !shown) say(`Ready. ${num(m.info.n_parts)} parts loaded.`); });
      } else if (m.type === "result") {
        if (m.id !== lastId) return;
        busy = false; refresh();
        if (again) { again = false; run(); return; }        // another file came in meanwhile: this result is not shown
        const r = JSON.parse(m.json);
        if (r.error) { $("result").hidden = true; say(r.error, true); return; }
        say(`Done in ${m.seconds} s, on your computer.`);
        show(r);
      } else if (m.type === "error") {
        busy = false; refresh();
        if (again && !m.boot) { again = false; run(); return; }
        again = false;
        say(m.boot ? m.text + " Check your connection and reload the page."
                   : "The annotation stopped on an unexpected problem. This is our fault, not your file’s: please tell us. (" + m.text.trim().split("\n").pop().slice(0, 200) + ")", true);
        if (!m.boot) status.insertAdjacentHTML("beforeend", " " + suggest("Report this problem", { suggest: "finding", part: "annotation page",
          field: "error", now: m.text.trim().split("\n").pop().slice(0, 200) }));
      }
    };
    worker.onerror = () => { busy = false; refresh(); say("The annotation engine could not start. Try reloading the page, or another browser.", true); };
    worker.postMessage({ type: "boot" });
  }
  // "Ready" promises that the page works offline: wait until its files are kept
  const kept = !("serviceWorker" in navigator) ? Promise.resolve()
    : Promise.race([navigator.serviceWorker.ready, new Promise((ok) => setTimeout(ok, 8000))]);
  say("Loading the annotation engine…");
  if (typeof WebAssembly !== "object") {
    say("This browser cannot run the annotation engine. A current Firefox, Chrome, Edge or Safari can.", true);
  } else {
    // The service worker keeps the engine for the next visit. Give it a moment to take
    // over, so this visit's downloads are kept; never wait for it longer than that.
    let started = false;
    const once = () => { if (!started) { started = true; start(); } };
    if ("serviceWorker" in navigator && !navigator.serviceWorker.controller) {
      navigator.serviceWorker.addEventListener("controllerchange", once);
      navigator.serviceWorker.register("sw.js").catch(once);
      setTimeout(once, 2000);
    } else {
      if ("serviceWorker" in navigator) navigator.serviceWorker.register("sw.js").catch(() => {});
      once();
    }
  }

  function run() {
    if (!worker) { setTimeout(run, 150); return; }
    if (busy) { again = true; return; }
    let name, bytes;
    if (file) { name = file.name; bytes = file.bytes.slice(0); }
    else { name = ""; bytes = new TextEncoder().encode(seq.value).buffer; }
    if (!bytes.byteLength) return;
    busy = true; refresh();
    say(ready ? "Annotating…" : "Got it. Annotating as soon as the engine has loaded…");
    worker.postMessage({ type: "annotate", id: ++lastId, name, bytes,
                         circular: $("circular").checked }, [bytes]);
  }

  async function openFile(f) {
    if (f.size > MAX_FILE) { say(`${f.name} is ${(f.size / 1e6).toFixed(1)} MB. This page takes plasmids of up to 200,000 bp.`, true); return; }
    const buf = await f.arrayBuffer();
    file = { name: f.name, bytes: buf };
    seq.value = new Uint8Array(buf.slice(0, 1))[0] === 9 ? `[SnapGene file ${f.name}]`
      : new TextDecoder().decode(buf);
    refresh(); run();
  }

  go.onclick = run;
  seq.addEventListener("input", () => { file = null; refresh(); });
  seq.addEventListener("keydown", (e) => { if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); run(); } });
  $("open").onclick = () => $("file").click();
  $("file").addEventListener("change", (e) => { if (e.target.files[0]) openFile(e.target.files[0]); e.target.value = ""; });
  // a file dropped anywhere on the page is meant for it, not for the browser
  ["dragenter", "dragover"].forEach((t) => document.addEventListener(t, (e) => { e.preventDefault(); inbox.classList.add("drag"); }));
  ["dragleave", "drop"].forEach((t) => document.addEventListener(t, () => inbox.classList.remove("drag")));
  document.addEventListener("drop", (e) => {
    e.preventDefault();
    if (e.dataTransfer.files[0]) openFile(e.dataTransfer.files[0]);
    else { const t = e.dataTransfer.getData("text"); if (t) { file = null; seq.value = t; refresh(); run(); } }
  });
  $("example").onclick = async () => {
    try {
      const text = await (await fetch("example-pUC19.fasta")).text();
      file = null; seq.value = text; $("circular").checked = true; refresh(); run();
    } catch (e) { say("The example could not be loaded. Check your connection.", true); }
  };

  // ---------------------------------------------------------------- the result
  function toggle(btn, more, less, set) {
    let open = false;
    const paint = () => { btn.textContent = open ? less : more; btn.setAttribute("aria-expanded", open); set(open); };
    btn.onclick = () => { open = !open; paint(); };
    paint();
  }

  const names = (slug, label) => {      // "T7 promoter" with the precise name after it
    const c = cards[slug] || {};
    const short = (c.common || "").replace(/ \([^()]*\)$/, "");      // one bracket is enough
    const common = short.toLowerCase() !== label.toLowerCase() ? short : "";
    return common ? `${esc(common)} <span class="alt">${esc(label)}</span>` : esc(label);
  };
  const link = (slug, html) => `<a href="${partUrl(slug)}" data-slug="${esc(slug)}">${html}</a>`;

  function mark(o) {                    // show a finding's place on the strip
    const s = $("strip"), n = shown.length;
    s.querySelectorAll("u").forEach((x) => x.remove());
    if (!o) return;
    (o.start <= o.end ? [[o.start, o.end]] : [[o.start, n], [1, o.end]]).forEach(([a, b]) => {
      const u = document.createElement("u");
      u.style.left = 100 * (a - 1) / n + "%"; u.style.width = 100 * (b - a + 1) / n + "%";
      s.appendChild(u);
    });
  }

  function strip(r) {
    $("strip").innerHTML = r.parts.filter((p) => !p.minor).flatMap((p) => {
      const c = cards[p.slug] || {};
      const col = `var(--c-cat-${c.category || "other"})`;
      const seg = (a, b) => `<i style="left:${100 * (a - 1) / r.length}%;width:${100 * (b - a + 1) / r.length}%;background:${col}"></i>`;
      return p.start <= p.end ? [seg(p.start, p.end)] : [seg(p.start, r.length), seg(1, p.end)];
    }).join("");
  }

  function findings(all) {
    const main = all.filter((f) => !f.minor), minor = all.filter((f) => f.minor);
    const li = (f, i) => `<li class="${f.tone}${f.minor ? " minor" : ""}" data-i="${i}">`
      + (f.tone === "check" ? '<div class="tag">Worth checking</div>' : "")
      + `<h4>${esc(f.title)}</h4><p>${esc(f.text)}${f.url ? ` (<a href="${esc(f.url)}" target="_blank" rel="noopener">${esc(f.source)}</a>)` : ""}</p>`
      + `<div class="where">${range(f)}${f.slug ? ` · ${link(f.slug, "about this part")} · `
        + suggest("Not right?", { suggest: "finding", part: f.slug, field: "result on the annotation page", private: `${f.title}. ${f.text}` }) : ""}</div></li>`;
    const ordered = [...main, ...minor];
    const btn = $("moref");
    btn.hidden = !minor.length;
    toggle(btn, `Show ${plural(minor.length, "minor finding")}`, "Hide minor findings", (open) => {
      $("finds").innerHTML = ordered.slice(0, open ? undefined : main.length).map(li).join("");
      $("nofinds").hidden = open || !!main.length;
    });
    $("nofinds").textContent = "Nothing unusual: the parts found here match the catalog’s sequences.";
    $("sfind").classList.toggle("quiet", !main.length);
    if (!main.length && minor.length) $("nofinds").textContent = "Nothing major: only small differences and short pieces.";
    const at = (e) => { const x = e.target.closest("li[data-i]"); if (x) mark(ordered[+x.dataset.i]); };
    $("finds").onmouseover = at; $("finds").onfocusin = at; $("finds").onmouseleave = () => mark(null);
  }

  function stories(all) {
    $("sstory").hidden = !all.length;
    if (!all.length) return;
    const art = (s) => `<article><a class="who" href="${partUrl(s.slug)}">${esc(s.common_name)}</a>`
      + `<h4>${esc(s.hook)}</h4><p>${esc(s.text)}</p><div class="src">`
      + (s.original ? `Original paper: ${esc(s.original.citation)}. ` : "")
      + "Sources: " + s.sources.map((x) => `<a href="${esc(x.url)}" target="_blank" rel="noopener">${esc(x.label)}</a>`).join(", ")
      + "</div>" + suggest("Suggest an improvement", { suggest: "text", part: s.slug, name: s.common_name, field: "story",
        file: `stories/${s.key}.json`, now: `${s.hook} ${s.text}` }) + "</article>";
    $("morest").hidden = all.length <= 4;
    toggle($("morest"), `Show all ${all.length} stories`, "Show fewer", (open) => {
      $("stories").innerHTML = all.slice(0, open ? undefined : 4).map(art).join("");
    });
  }

  function fileCheck(c) {
    $("sfile").hidden = !c;
    if (!c) return;
    const renamed = c.matched.filter((m) => !m.same_name);
    $("fsum").innerHTML = `We found <b>${num(c.matched.length)}</b> of the ${plural(c.n_own, "feature")} in your file`
      + (c.new.length ? `, and <b>${plural(c.new.length, "part")}</b> it does not mention` : "") + "."
      + (c.only_yours.length ? " What only your file names stays on the map and in the download, marked “from your file”." : "");
    const table = (head, rows) => `<table class="found"><thead><tr>${head.map((h) => `<th>${h}</th>`).join("")}</tr></thead><tbody>${rows.join("")}</tbody></table>`;
    const block = (title, head, rows) => rows.length ? `<details class="flist"><summary>${title}</summary>${table(head, rows)}</details>` : "";
    const pos = (x) => `<td class="num">${range(x)}</td>`;
    $("flists").innerHTML =
      block(`${plural(c.new.length, "part")} your file does not mention`, ["Part", "Position"],
        c.new.map((x) => `<tr><td>${link(x.slug, names(x.slug, x.label))}</td>${pos(x)}</tr>`))
      + block(`${plural(c.only_yours.length, "feature")} only your file has`, ["Your name", "Position", ""],
        c.only_yours.map((x) => `<tr><td>${esc(x.yours)}</td>${pos(x)}<td>${x.inside ? "inside " + esc(x.inside) : ""}</td></tr>`))
      + block(`${plural(renamed.length, "feature")} under another name`, ["Your name", "Our name", "Position"],
        renamed.map((x) => `<tr><td>${esc(x.yours)}</td><td>${x.slug ? link(x.slug, names(x.slug, x.ours)) : esc(x.ours)}</td>${pos(x)}</tr>`));
  }

  function gaps(all, short) {
    $("sgap").hidden = !all.length && !short.length;
    $("shortgaps").hidden = !short.length;
    $("shortgaps").textContent = short.length ? `${all.length ? "Shorter stretches" : "Short stretches"} without a known part: ${short.map((g) => `${range(g)} (${num(g.length)} bp)`).join(", ")}.` : "";
    $("gaps").innerHTML = all.map((g, i) => {
      const prot = g.orf_aa > 0, both = prot && g.rival_aa > 0;
      const flip = (s) => [...s].reverse().map((b) => ({ A: "T", C: "G", G: "C", T: "A" })[b] || b).join("");
      const what = g.repeat ? `The ${g.repeat.length} bases ${esc(g.repeat)} (${esc(flip(g.repeat))} on the other strand), repeated ${num(g.times)} times.` : prot ? /\b[PTEF]2A\b/.test(g.into) && g.runs_on ? `The reading frame goes on behind the ${esc(g.into)}, for ${num(g.orf_aa)} codons: a protein of its own, which the 2A peptide separates from the one before.` : g.runs_on ? `The reading frame of ${esc(g.into)} runs on into this stretch, for ${num(g.orf_aa)} codons: probably a fusion protein.`
        : /\b[PTEF]2A\b/.test(g.into) ? `An open reading frame of ${num(g.orf_aa)} codons covers this stretch and the ${esc(g.into)}, which separates the proteins on either side of it.`
        : g.into ? `An open reading frame of ${num(g.orf_aa)} codons ${g.opens ? `covers this stretch and runs on into ${esc(g.into)}, which has a start codon of its own.` : `covers this stretch and ${esc(g.into)}: probably a fusion protein.`}`
        : g.rival_aa ? `Two long open reading frames lie in it, one on each strand, of ${num(g.orf_aa)} and ${num(g.rival_aa)} codons.`
        : g.beyond ? `An open reading frame of ${num(g.orf_aa)} codons covers part of it and goes on beyond it.` : `An open reading frame in it would encode ${num(g.orf_aa)} amino acids.` : "No open reading frame of 100 codons or more lies wholly inside it.";
      const said = g.yours.length ? ` Your file calls it ${esc(list(g.yours))}.` : "";
      return `<div class="gap" data-i="${i}"><b>${range(g)}</b><span>${num(g.length)} bp.${said} ${what}</span>`
        + `<form method="post" action="https://blast.ncbi.nlm.nih.gov/Blast.cgi" target="_blank" rel="noopener">`
        + Object.entries({ CMD: "Put", PROGRAM: both ? "blastx" : prot ? "blastp" : "blastn", DATABASE: prot ? "nr" : "nt",
                           QUERY: prot && !both ? g.protein : g.seq }).map(([k, v]) => `<input type="hidden" name="${k}" value="${esc(v)}">`).join("")
        + `<button class="ghostbtn" title="Sends ${prot && !both ? "this protein sequence" : "these " + num(g.length) + " bases"} to NCBI and opens the results in a new tab">Search at NCBI (sends this ${prot && !both ? "protein" : "stretch"})</button></form>`
        + suggest("Know what this is? Add it to the catalog", { suggest: "missing", private: g.seq }) + "</div>";
    }).join("");
    $("gaps").onmouseover = (e) => { const x = e.target.closest(".gap"); if (x) mark(all[+x.dataset.i]); };
    $("gaps").onmouseleave = () => mark(null);
  }

  function partsTable(all) {
    const minor = all.filter((p) => p.minor).length;
    $("found").hidden = !all.length; $("nofound").hidden = !!all.length;
    $("morep").hidden = !minor;
    toggle($("morep"), `Show ${num(minor)} minor`, "Hide minor", (open) => {
      $("found").querySelector("tbody").innerHTML = all.filter((p) => open || !p.minor).map((p) =>
        `<tr class="${p.minor ? "minor" : ""}"><td>${link(p.slug, names(p.slug, p.label))}`
        + `${p.piece ? '<span class="mtag">piece</span>' : ""}</td><td>${esc((cards[p.slug] || {}).type || p.type)}</td>`
        + `<td class="num">${range(p)}</td><td class="num">${p.strand}</td></tr>`).join("");
    });
  }

  function show(r) {
    shown = r;
    const x = r.insights, p = x.profile;
    $("result").hidden = false;
    $("rname").textContent = r.name === "sequence" ? "Your sequence" : r.name;
    const nParts = new Set(r.parts.filter((q) => !q.minor).map((q) => q.slug)).size;
    $("rmeta").innerHTML = [`${num(r.length)} bp`, r.topology, plural(nParts, "catalog part")]
      .map((s) => `<span>${esc(s)}</span>`).join("");
    const facts = p.kind.map(esc);      // then where it replicates, and what selects for it: a gene that works in one kind of cell says which
    if (p.replicates_in.length) facts.push(`${p.shuttle ? "A shuttle vector: it replicates" : "Replicates"} in <b>${esc(list(p.replicates_in))}</b> (${esc(list(p.origins))}).`);
    for (const c of p.copies || []) {
      const bare = (s) => s.replace(/ \(.*\)$/, "");
      const where = bare(c.plasmid) + (c.host ? ` in ${c.host}` : "") + (c.condition ? `, ${c.condition}` : "");
      facts.push(`Copy number with the ${esc(bare(c.origin))}: <b>${esc(c.copies)}</b> ${esc(c.unit)}, measured for ${esc(where)} (<a href="${esc(c.url)}" target="_blank" rel="noopener">${esc(c.source)}</a>).`);
    }
    if (p.markers.length) facts.push(`Selection: ${list(p.markers.map((m) => `<b>${esc(m)}</b>${(p.selects[m] || []).length === 1 ? ` (${esc(list(p.selects[m]))})` : ""}`))}.`);
    $("rfacts").innerHTML = facts.join(" ");
    $("rnotes").innerHTML = r.notes.map((n) => `<li>${esc(n)}</li>`).join("");
    $("rnotes").hidden = !r.notes.length;
    strip(r); findings(x.findings); stories(x.stories); fileCheck(x.map_check); gaps(x.unexplained, x.short_gaps || []); partsTable(r.parts);
    // the map draws no narrower than this: on a phone, draw it at that size and shrink it
    const view = $("view"), room = view.parentElement.clientWidth, need = 520;
    const k = room < need ? room / need : 1;
    view.style.cssText = k < 1 ? `width:${need}px;transform:scale(${k});transform-origin:0 0;margin-bottom:${-(1 - k) * 500}px` : "";
    window.SeqmakePartView.mount(view, r.molecule,
      { height: k < 1 ? 500 : 560,
        panels: k < 1 ? ["map"] : ["features", "map", "sequence"], selectMain: false,
        restrictionSites: r.restriction_sites });
    if (dlUrl) URL.revokeObjectURL(dlUrl);
    dlUrl = URL.createObjectURL(new Blob([r.genbank], { type: "text/plain" }));
    $("dlgb").href = dlUrl;
    $("dlgb").download = (r.molecule.name || "annotated") + ".gb";
    $("result").focus({ preventScroll: true });
    $("result").scrollIntoView({ block: "start",
      behavior: matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth" });
  }

  // ---------------------------------------------------------------- the hover card
  const card = document.createElement("div");
  card.className = "hovercard";
  card.hidden = true;
  card.setAttribute("role", "tooltip");
  document.body.appendChild(card);
  function cardHtml(slug) {
    const c = cards[slug];
    if (!c) return "";
    const facts = [c.type, c.length, c.sourced ? "traced to a public record" : "source not established"].filter(Boolean);
    return `<div class="hc-name">${esc(c.common || c.name)}</div>`
      + (c.common && c.common !== c.name ? `<div class="hc-piece">Catalog name: ${esc(c.name)}</div>` : "")
      + (c.synonyms.length ? `<div class="hc-syn">Also known as ${c.synonyms.map(esc).join(", ")}</div>` : "")
      + `<div class="hc-facts">${facts.map(esc).join(" · ")}</div>`
      + (c.about ? `<div class="hc-about">${esc(c.about)}</div>` : "");
  }
  function showCard(a) {
    const html = cardHtml(a.dataset.slug);
    if (!html) return;
    card.innerHTML = html;
    card.hidden = false;
    const r = a.getBoundingClientRect();
    const w = Math.min(380, window.innerWidth - 24);
    card.style.width = w + "px";
    card.style.left = Math.max(12, Math.min(r.left, window.innerWidth - w - 12)) + window.scrollX + "px";
    const below = r.bottom + 8 + card.offsetHeight < window.innerHeight;
    card.style.top = (below ? r.bottom + 8 : r.top - 8 - card.offsetHeight) + window.scrollY + "px";
  }
  const hide = () => { card.hidden = true; };
  const res = $("result");
  ["mouseover", "focusin"].forEach((t) => res.addEventListener(t, (e) => {
    const a = e.target.closest("a[data-slug]"); if (a) showCard(a); }));
  ["mouseout", "focusout"].forEach((t) => res.addEventListener(t, (e) => {
    if (e.target.closest("a[data-slug]")) hide(); }));
  document.addEventListener("keydown", (e) => { if (e.key === "Escape") hide(); });
  window.addEventListener("scroll", hide, { passive: true });

  refresh();
})();
