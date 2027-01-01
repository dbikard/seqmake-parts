// The line that says what happens, the bar below it, and which of the two views shows: the start or a result.
import { $ } from "./text.js";

export function say(text, isError = false) {
  $("status").textContent = text;
  $("status").classList.toggle("err", isError);
}
export const showsError = () => $("status").classList.contains("err");

export function showResult(on) {
  $("start").hidden = on;
  $("result").hidden = !on;
  document.body.classList.toggle("full", on);
  if (!on) Site.ink("");
}

/** ``at``: from 0 to 1. The bar goes away at 1, unless a plasmid is ``waiting`` for its result. */
export function progress(at, waiting) {
  const bar = $("bar"), percent = Math.round(100 * at);
  bar.firstElementChild.style.width = `${percent}%`;
  bar.setAttribute("aria-valuenow", percent);
  bar.hidden = $("start").hidden || (at >= 1 && !waiting);
}
