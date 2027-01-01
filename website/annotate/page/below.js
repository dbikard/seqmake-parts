// What stands below the list: findings that are about no feature, the stretches no part explains, and the visitor's file compared.
import { searchNcbi } from "./protein.js";
import { page } from "./state.js";
import { $, list, partUrl, range, sourceOf, suggest } from "./text.js";
const { esc, num, plural } = Site;

/** What is said of the sequence is in the card of the feature it is about; here stands what is about none. */
export function showFindings(findings) {
  const isInACard = (f) => f.slug && (f.minor || page.result.parts.some((p) => p.slug === f.slug));
  const rows = findings.map((f, i) => isInACard(f) ? "" : `<div class="fbox"><h4>${esc(f.title)}</h4><p>${esc(f.text)}${sourceOf(f)}</p>`
    + `<div class="where src"><button class="linkbtn" data-f="${i}">${range(f)}</button>`
    + suggest("Not right?", {
      suggest: "finding", part: f.slug || "annotation page", field: "result on the annotation page", private: `${f.title}. ${f.text}` })
    + "</div></div>").join("");
  $("findings").innerHTML = rows && `<h2>Also in this sequence</h2>${rows}`;
}

/** The stretches that no part explains, and the ``short`` ones in one line. */
export function showUnexplained(stretches, short) {
  const isEmpty = !stretches.length && !short.length;
  $("gaps").hidden = isEmpty;
  const places = short.map((g) => `${range(g)} (${num(g.length)} bp)`).join(", ");
  $("gaps").innerHTML = "<h2>No known part here</h2>" + stretches.map(stretchHtml).join("")
    + (places && `<p class="src">${stretches.length ? "Shorter stretches" : "Short stretches"}: ${places}.</p>`);
}

function stretchHtml(g, i) {
  const hasFrame = g.orf_aa > 0 && !!g.frame, facesAnother = hasFrame && g.rival_aa > 0;      // which of the two is read cannot be told
  const search = facesAnother ? searchNcbi("blastx", g.seq, "stretch")
    : hasFrame ? searchNcbi("blastp", g.protein, "protein") : searchNcbi("blastn", g.seq, "stretch");
  return `<div class="gap"><button class="linkbtn" data-g="${i}"><b>${range(g)}</b></button> ${num(g.length)} bp.`
    + (g.yours.length ? ` Your file ${g.all_yours ? "calls it" : "has here:"} ${esc(list(g.yours))}.` : "") + ` ${esc(g.frame)}`
    + search + suggest("Know what this is? Add it", { suggest: "missing", private: g.seq }) + "</div>";
}

/** ``check``: how the features of the visitor's file compare with the parts found, from compare.py; null without such a file. */
export function showFileCheck(check) {
  $("filecheck").hidden = !check;
  if (!check) return;
  const { matched, only_yours: onlyYours, new: added } = check;
  const drawn = onlyYours.filter((x) => x.drawn && page.showFromFile), leftOut = onlyYours.filter((x) => !x.drawn);
  const renamed = matched.filter((x) => !x.same_name), primers = page.result.n_primers;
  const named = (x, name) => x.slug ? `<a href="${partUrl(x.slug)}">${esc(name)}</a>` : esc(name);
  const onTheMap = drawn.length === 1 ? "One name of yours is" : `${num(drawn.length)} names of yours are`;
  $("filecheck").innerHTML = `<h2>Compared with your file</h2><p>`
    + `${num(matched.length)} of the ${plural(check.n_own, "feature")} in your file match a part here`
    + (added.length ? `, and ${plural(added.length, "part")} found here ${added.length === 1 ? "is" : "are"} not in your file` : "") + "."
    + (drawn.length ? ` ${onTheMap} on the map, where no part here has one.` : "")
    + (primers ? ` ${plural(primers, "primer")} in your file ${primers === 1 ? "is" : "are"} not shown.` : "")
    + " The download has what the map shows.</p>"
    + table(`${plural(added.length, "part")} not in your file`, ["Part"], added, (x) => [named(x, x.label)])
    + table(`${plural(renamed.length, "feature")} with another name here`, ["In your file", "Here"], renamed, (x) => [esc(x.yours), named(x, x.ours)])
    + table(`${plural(leftOut.length, "feature")} left out: on known parts, without a name, or there twice`,
      ["In your file"], leftOut, (x) => [esc(x.yours)]);
}

/** A folded table of features, with the position of each in the last column; nothing when it has no rows. */
function table(title, head, features, cells) {
  if (!features.length) return "";
  const rows = features.map((x) => `<tr>${cells(x).map((cell) => `<td>${cell}</td>`).join("")}<td class="num">${range(x)}</td></tr>`);
  const heads = [...head, "Position"].map((name) => `<th>${name}</th>`).join("");
  return `<details class="flist"><summary>${title}</summary><table><thead><tr>${heads}</tr></thead>`
    + `<tbody>${rows.join("")}</tbody></table></details>`;
}
