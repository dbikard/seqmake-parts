// "Suggest an edit": a small form next to any statement on the site. It sends
// nothing itself: it opens a filled-in GitHub issue, or copies the text, or copies
// instructions for the visitor's own AI agent. Buttons carry what they are about:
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
      <label id="sg-namel">Name of the part<input id="sg-name" autocomplete="off"></label>
      <label><span id="sg-newl"></span><textarea id="sg-new" rows="3"></textarea></label>
      <label><span id="sg-srcl"></span><small id="sg-srch"></small>
        <input id="sg-src" autocomplete="off"></label>
      <label class="sg-new">A paper about it (optional) <small>One that describes it or shows that it works: a PMID, a DOI or a link.</small>
        <input id="sg-ref" autocomplete="off" placeholder="e.g. PMID 1093175"></label>
      <label class="sg-new">Other plasmids that carry it (optional) <small>Public ones: Addgene numbers or GenBank accessions. They show where the part begins and ends, and which form is common.</small>
        <input id="sg-in" autocomplete="off" placeholder="e.g. Addgene 69669, GenBank L09137"></label>
      <label id="sg-seql">Its sequence (optional) <small>It will be public.</small><textarea id="sg-seq" rows="2" spellcheck="false"></textarea></label>
      <label id="sg-whol">Your name, only if you want credit (optional) <small>Leave this empty and Plasmidpedia names nobody. With a name, and your ORCID if you like, you are credited on the part's page.</small>
        <input id="sg-who" autocomplete="name"></label>
      <label class="sg-chk" id="sg-privl"><input type="checkbox" id="sg-priv"> <span></span></label>
      <pre id="sg-privt" hidden></pre>
      <div class="sg-act"><button type="button" class="btn go" id="sg-gh">Continue on GitHub</button>
        <button type="button" class="btn" id="sg-copy">Copy as text</button>
        <button type="button" class="btn" id="sg-agent">Copy for your AI agent</button></div>
      <p class="sg-note" id="sg-note" role="status"></p>
      </form></dialog>`);
    document.body.append(box);
    const $ = (id) => box.querySelector("#" + id);
    $("sg-gh").onclick = () => {
      const url = issueUrl();
      if (!url) return copy(asText(), "This is too long for a link, so the text was copied. Paste it into the GitHub page that opens.",
        () => window.open(`${REPO}/issues/new`, "_blank", "noopener"));
      window.open(url, "_blank", "noopener");
      note("GitHub opens in a new tab with everything filled in. Nothing is sent until you press its Create button. GitHub shows your account name there. No account? Use “Copy as text”.");
    };
    $("sg-copy").onclick = () => copy(asText(), "Copied. Paste it anywhere, for instance in an email to someone with a GitHub account.");
    $("sg-agent").onclick = () => copy(forAgent(), "Copied. Paste it into Claude Code, Codex, Cursor or another coding agent. It checks the source, makes the change and shows it to you before proposing it.");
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

  const missing = () => about.suggest === "missing";
  const priv = () => about.private && box.querySelector("#sg-priv").checked ? about.private : "";
  function fields() {
    if (missing()) return { title: `[new part] ${val("sg-name")}`, name: val("sg-name"),
                            what: val("sg-new"), source: val("sg-src"), paper: val("sg-ref"), plasmids: val("sg-in"),
                            sequence: about.private ? priv() : val("sg-seq"), who: val("sg-who") };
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
        + row("Other plasmids that carry it", f.plasmids) + row("Sequence", fence(f.sequence))
      : row("Part", f.part) + row("Where", f.where) + row("What it says now", f.now && quote(f.now))
        + row("What it should say, or what is wrong", f.proposed) + row("How do we know?", f.evidence))
    + row("Credit", f.who)).trim();
  }
  function issueUrl() {
    const url = `${REPO}/issues/new?${new URLSearchParams({ title: fields().title, body: issueBody() })}`;
    return url.length > MAX_URL ? null : url;
  }
  function asText() {
    const f = fields(), row = (k, v) => v ? `${k}: ${v}\n` : "";
    return missing()
      ? `Missing part for Plasmidpedia (${REPO})\n\n` + row("Name", f.name) + row("What it is", f.what)
        + row("Its sequence comes from", f.source) + row("Paper", f.paper) + row("Other plasmids that carry it", f.plasmids)
        + row("Sequence", f.sequence) + row("Credit", f.who)
      : `Suggestion for Plasmidpedia (${REPO})\n\n` + row("Part", f.part) + row("Where", f.where)
        + row("Now", f.now) + row("Should say", f.proposed) + row("Evidence", f.evidence) + row("Credit", f.who);
  }
  function forAgent() {
    const f = fields(), row = (k, v) => v ? `- ${k}: ${v}\n` : "";
    const head = missing()
      ? "Help me propose a missing part to an open catalog of DNA parts.\n\n" + row("Repository", REPO)
        + row("Part name", f.name) + row("What it is", f.what) + row("Source I know of", f.source) + row("Paper I know of", f.paper)
        + row("Other plasmids that carry it", f.plasmids) + row("Sequence I have", f.sequence) + row("Credit me as", f.who)
        + (f.paper && f.plasmids ? "" : `\nLook for ${[!f.paper && "a paper that describes it", !f.plasmids && "other public plasmids that carry it (Addgene, GenBank)"].filter(Boolean).join(" and ")}, `
          + "show me what you find and ask me whether I know better ones. Both are optional: go on without them if there are none.\n")
      : "Help me propose a correction to an open catalog of DNA parts.\n\n" + row("Repository", REPO)
        + row("Part", f.part) + row("File", about.file) + row("Where in it", f.where) + row("It says now", f.now)
        + row("What I think it should say", f.proposed) + row("My evidence", f.evidence) + row("Credit me as", f.who);
    return `${head}\nFollow ${RAW}CONTRIBUTING.md${missing() ? ' (section "Add a missing part")' : ""}. In short: check it against a source `
      + "you open yourself, never from memory; I may be wrong, so tell me if the source says otherwise. "
      + "Change as little as possible, run the checks, and show me the change and the source's own words "
      + "before you open a pull request or an issue in my name."
      + (f.who ? " Draft the sentence that credits me, name yourself in it as CONTRIBUTING.md says, and show it to me too."
        : " I have not asked for credit: do not put my name in the text, and tell me that GitHub will still show my account name.") + "\n";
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
    box.querySelectorAll(".sg-new").forEach((x) => { x.hidden = !missing(); });
    $("sg-seql").hidden = !missing() || !!about.private;
    $("sg-srcl").textContent = missing() ? "Where does its sequence come from? (optional)" : "How do we know?";
    $("sg-srch").textContent = missing() ? "A GenBank or UniProt accession is best." : "A paper (PMID or DOI), an accession or a link. Leave empty if you are not sure.";
    $("sg-src").placeholder = missing() ? "e.g. UniProt P0AEE8" : "e.g. PMID 1093175";
    if (missing()) { $("sg-name").value = about.name || ""; $("sg-new").value = about.what || ""; $("sg-src").value = about.source || ""; }
    $("sg-priv").checked = false; $("sg-privt").hidden = true; $("sg-privt").textContent = about.private || "";
    $("sg-privl").hidden = !about.private;
    $("sg-privl").querySelector("span").textContent = missing()
      ? "Include this stretch of my sequence (GitHub issues are public)" : "Include the text of this result, which describes my plasmid (GitHub issues are public)";
    note("");
    box.showModal(); $(missing() && !about.name ? "sg-name" : "sg-new").focus();
  }
  document.addEventListener("click", (e) => {
    const b = e.target.closest("[data-suggest]");
    if (b) { e.preventDefault(); open(b); }
  });
})();
