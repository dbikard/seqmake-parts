// "Suggest an edit": a small form next to any statement on the site. It sends
// nothing itself: it opens a filled-in GitHub issue. Buttons carry what they are about:
//   data-suggest="text|part|missing|finding|mistake"  data-part  data-file  data-field
//   data-now       the statement, shown and sent
//   data-name, data-what, data-source   what the page knows already of a part to add
//   data-private   text that describes the visitor's own plasmid: sent only if ticked
"use strict";
(function () {
  const REPO = "https://github.com/plasmidpedia/plasmidpedia.github.io";
  const RAW = "https://raw.githubusercontent.com/plasmidpedia/plasmidpedia.github.io/main/";
  const MAX_URL = 7500;      // GitHub refuses longer links
  const el = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstChild; };
  let box = null, about = {}, opener = null;

  function build() {
    box = el(`<dialog class="sugg" aria-labelledby="sg-t"><form method="dialog">
      <div class="sg-head"><h2 id="sg-t"></h2><button class="sg-x" value="close" aria-label="Close">×</button></div>
      <blockquote id="sg-now"></blockquote>
      <label class="sg-new" id="sg-seql">Its sequence, or where to find it <small>Paste the DNA or protein sequence, or give a GenBank or UniProt accession, an Addgene number or a paper. What you paste will be public.</small>
        <textarea id="sg-seq" rows="3" spellcheck="false" placeholder="e.g. GenBank L09137"></textarea></label>
      <p class="sg-same" id="sg-same" role="status"></p>
      <label id="sg-namel">Name of the part<input id="sg-name" autocomplete="off"></label>
      <p class="sg-same" id="sg-called" role="status"></p>
      <label><span id="sg-newl"></span><textarea id="sg-new" rows="2"></textarea></label>
      <label id="sg-srcl"><span></span><small></small><input id="sg-src" autocomplete="off"></label>
      <div class="sg-two sg-new"><label>A paper about it (optional) <input id="sg-ref" autocomplete="off" placeholder="e.g. PMID 1093175"></label>
        <label>Public plasmids that carry it (optional) <input id="sg-in" autocomplete="off" placeholder="e.g. Addgene 69669"></label></div>
      <label id="sg-whol">Your name, if you want credit (optional) <small>With a name, and your ORCID if you like, you are credited on the part's page. Leave it empty and Plasmidpedia names nobody.</small>
        <input id="sg-who" autocomplete="name"></label>
      <label class="sg-chk" id="sg-privl"><input type="checkbox" id="sg-priv"> <span></span></label>
      <pre id="sg-privt" hidden></pre>
      <div class="sg-act"><button type="button" class="btn go" id="sg-gh">Continue on GitHub</button>
        <p class="sg-note" id="sg-note" role="status"></p></div>
      </form></dialog>`);
    document.body.append(box);
    const $ = (id) => box.querySelector("#" + id);
    $("sg-gh").onclick = () => {
      const url = issueUrl();
      if (!url) return copy(issueBody(), "This is too long for a link, so the text was copied. Paste it into the GitHub page that opens.",
        () => window.open(`${REPO}/issues/new`, "_blank", "noopener"));
      window.open(url, "_blank", "noopener");
      note("GitHub opens in a new tab with everything filled in. Nothing is sent until you press its Create button. GitHub shows your account name there.");
    };
    let timer = 0;
    $("sg-seq").oninput = () => { clearTimeout(timer); timer = setTimeout(compare, 250); };
    $("sg-name").oninput = () => { clearTimeout(timer); timer = setTimeout(() => { compare(); called(); }, 250); };
    $("sg-priv").onchange = () => { $("sg-privt").hidden = !$("sg-priv").checked; };
    box.addEventListener("click", (e) => { if (e.target === box) box.close(); });
    box.addEventListener("close", () => { if (opener) opener.focus(); });
  }
  const val = (id) => box.querySelector("#" + id).value.trim();
  const note = (t) => { box.querySelector("#sg-note").textContent = t; };
  function copy(text, done, then) {
    const ok = () => { note(done); if (then) then(); };
    const byHand = () => {          // no clipboard permission: show it, selected
      const p = box.querySelector("#sg-privt"); p.hidden = false; p.textContent = text;
      const r = document.createRange(); r.selectNodeContents(p);
      const s = getSelection(); s.removeAllRanges(); s.addRange(r);
      note("Select and copy the text above.");
    };
    if (navigator.clipboard) navigator.clipboard.writeText(text).then(ok, byHand); else byHand();
  }

  // what the catalog has already, found here in the browser: nothing is sent
  const esc = (t) => t.replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);
  const link = (h) => `<a href="${Site.ROOT}parts/${encodeURIComponent(h.slug)}/" target="_blank">${esc(h.name)}</a>`;
  let asked = 0;
  async function compare() {
    const me = ++asked, out = box.querySelector("#sg-same"), text = val("sg-seq");
    const found = missing() && text ? await Site.compare(text).catch(() => null) : null;
    if (me !== asked) return;
    if (!found) { out.innerHTML = ""; return; }
    const [h] = found, all = found.slice(0, 3).map(link).join(", "), n = h && h.n, unit = h && h.unit + (n === 1 ? " differs" : "s differ");
    out.innerHTML = !h ? "We found no part with this sequence."
      : h.how === "same" && !n ? `We have this one already: ${link(h)}.`
      : h.how === "same" ? `Nearly the same as ${link(h)}: ${n} ${unit}. If you mean this form, say what sets it apart.`
      : h.how === "inside" ? `This sequence lies inside ${all}. If it is a part of its own, go on.`
      : `It contains ${all}. If the whole is a part of its own, go on.`;
  }
  async function called() {
    const out = box.querySelector("#sg-called"), name = val("sg-name"), h = missing() && name ? await Site.called(name).catch(() => null) : null;
    if (name === val("sg-name")) out.innerHTML = h ? `There is a part with this name: ${link(h)}.` : "";
  }

  const missing = () => about.suggest === "missing";
  const priv = () => about.private && box.querySelector("#sg-priv").checked ? about.private : "";
  function fields() {
    if (missing()) {
      const first = val("sg-seq"), bases = !!Site.isSequence(first);
      return { title: `[new part] ${val("sg-name")}`, name: val("sg-name"), what: val("sg-new"),
               source: about.private ? val("sg-src") : bases ? "" : first, paper: val("sg-ref"), plasmids: val("sg-in"),
               sequence: about.private ? priv() : bases ? first : "", same: about.private ? "" : box.querySelector("#sg-same").textContent, who: val("sg-who") };
    }
    return { title: `[${about.part}] ${about.field || ""}`.trim(), part: about.part || "", where: about.field || "",
             now: [about.now, priv()].filter(Boolean).join("\n\n"), proposed: val("sg-new"), evidence: val("sg-src"), who: val("sg-who") };
  }
  // The whole report goes in the issue's text. GitHub's own forms (.github/ISSUE_TEMPLATE) can be filled
  // from a link too, but drop every field without a word when a name in the link and the form disagree.
  function issueBody() {
    const f = fields(), row = (k, v) => v ? `### ${k}\n\n${v}\n\n` : "";
    const quote = (t) => t.split("\n").map((l) => `> ${l}`).join("\n");
    const fence = (t) => t && "```\n" + t + "\n```";
    return ((missing()
      ? row("Part", f.name) + row("What is it?", f.what) + row("Where does its sequence come from?", f.source) + row("A paper about it", f.paper)
        + row("Public plasmids that carry it", f.plasmids) + row("Sequence", fence(f.sequence)) + row("Compared with the catalog", f.same)
      : row("Part", f.part) + row("Where", f.where) + row("File", about.file) + row("What it says now", f.now && quote(f.now))
        + row("What it should say, or what is wrong", f.proposed) + row("How do we know?", f.evidence))
    + row("Credit", f.who)).trim();
  }
  function issueUrl() {
    const url = `${REPO}/issues/new?${new URLSearchParams({ title: fields().title, body: issueBody() })}`;
    return url.length > MAX_URL ? null : url;
  }
  const TITLES = { missing: "Add a part", finding: "Something wrong with this result?", mistake: "Report a mistake" };
  function open(btn) {
    if (!box) build();
    const $ = (id) => box.querySelector("#" + id);
    opener = btn; about = { ...btn.dataset };
    $("sg-t").textContent = TITLES[about.suggest] || `Suggest an edit: ${about.name || about.part}`;
    $("sg-now").textContent = about.now || ""; $("sg-now").hidden = !about.now;
    $("sg-namel").hidden = !missing();
    $("sg-newl").textContent = missing() ? "What is it?" : about.now ? "What should it say, or what is wrong with it?" : "What is wrong, or missing?";
    ["sg-name", "sg-new", "sg-src", "sg-ref", "sg-in", "sg-seq"].forEach((i) => { $(i).value = ""; });
    ["sg-same", "sg-called"].forEach((i) => { $(i).innerHTML = ""; });
    box.querySelectorAll(".sg-new").forEach((x) => { x.hidden = !missing(); });
    // a stretch of the visitor's plasmid brings its own sequence: the first box is not asked for
    $("sg-seql").hidden = !missing() || !!about.private; $("sg-srcl").hidden = missing() && !about.private;
    $("sg-srcl").querySelector("span").textContent = missing() ? "Where does its sequence come from? (optional)" : "How do we know?";
    $("sg-srcl").querySelector("small").textContent = missing() ? "A GenBank or UniProt accession is best." : "A paper (PMID or DOI), an accession or a link. Leave empty if you are not sure.";
    $("sg-src").placeholder = missing() ? "e.g. UniProt P0AEE8" : "e.g. PMID 1093175";
    if (missing()) { $("sg-name").value = about.name || ""; $("sg-new").value = about.what || ""; $("sg-src").value = about.source || ""; called(); }
    $("sg-priv").checked = false; $("sg-privt").hidden = true; $("sg-privt").textContent = about.private || "";
    $("sg-privl").hidden = !about.private;
    $("sg-privl").querySelector("span").textContent = missing()
      ? "Include this stretch of my sequence (GitHub issues are public)" : "Include the text of this result, which describes my plasmid (GitHub issues are public)";
    note("");
    box.showModal(); $(!missing() || about.name ? "sg-new" : about.private ? "sg-name" : "sg-seq").focus(); box.scrollTop = 0;
  }
  document.addEventListener("click", (e) => {
    const b = e.target.closest("[data-suggest]");
    if (b) { e.preventDefault(); open(b); }
  });
})();
