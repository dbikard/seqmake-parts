// The annotation engine, which runs in a worker (../worker.js): starting it, giving it a plasmid, and hearing its answers.
import { framesWanted, page } from "./state.js";
import { progress, say, showResult, showsError } from "./status.js";
import { $, suggest } from "./text.js";
const { num } = Site;

const QUIET = -1;             // the id of an annotation whose result is on the page already
const LOADED = .93;           // where the bar stands when only the annotation itself is left

let worker = null, ready = false, starts = 0;
let busy = false;             // a plasmid is being annotated
let again = false;            // another one came in meanwhile
let lastId = 0;

const listeners = {};
/** ``listener`` gets each answer of a kind: "result", "rest", "orfs" or "protein" (see worker.js). */
export function on(type, listener) { listeners[type] = listener; }
export function ask(message) { worker.postMessage(message); }

export function start() {
  const mine = worker = new Worker("worker.js");
  worker.onmessage = ({ data }) => {
    if (worker === mine) hear[data.type]?.(data);         // not a late word from one that was given up
  };
  worker.onerror = () => {
    busy = false;
    showResult(false);
    say("The annotation engine could not start. Try reloading the page, or another browser.", true);
  };
  ask({ type: "boot" });
  remind();
}

/** Annotates the plasmid on the page. */
export function annotate() {
  if (!worker) { setTimeout(annotate, 150); return; }
  if (busy) { again = true; return; }
  busy = true;
  showResult(false);
  if (ready) progress(LOADED, busy);
  say(ready ? "Annotating…" : "Got it. Annotating as soon as the engine has loaded…");
  send(++lastId);
}

/** A plasmid that comes with its result (annotated on the homepage) is shown at once. The engine started here
 *  goes over it quietly, so that it can answer for its open reading frames. */
export function remind() {
  if (worker && page.result && !busy) send(QUIET);
}

function send(id) {
  const { name, circular } = page.input, bytes = page.input.bytes.slice(0);
  worker.postMessage({ type: "annotate", id, name, bytes, circular, orfs: framesWanted() }, [bytes]);
}

/** Starts on the plasmid that came in meanwhile, when there is one. */
function nextOne() {
  if (!again) return false;
  again = false;
  annotate();
  return true;
}

/** Passes on an answer about the plasmid on the page, unless that one is being replaced. */
function passOn(message) {
  if (page.result && !busy) listeners[message.type](message);
}

const hear = {
  progress: ({ at }) => progress(at, busy),
  status({ text }) { if (!busy) say(text + " You can give your plasmid already."); },
  async ready({ info }) {
    ready = true;
    page.cards = info.parts || {};
    progress(busy ? LOADED : 1, busy);
    await keep(info.files);
    if (!busy && !page.result && !showsError()) say(`Ready. ${num(info.n_parts)} parts loaded.`);
  },
  result({ id, json, seconds }) {
    if (id !== lastId) return;
    busy = false;
    if (nextOne()) return;
    const result = JSON.parse(json);
    if (result.error) {
      page.result = null;
      showResult(false);
      say(result.error, true);
      return;
    }
    say(`Done in ${seconds} s, on your computer.`);
    listeners.result(result);
  },
  rest: passOn,
  orfs: passOn,
  protein: passOn,
  error({ id, boot, text }) {
    if (boot && starts < 2) { startAgain(); return; }
    if (id === QUIET || (page.result && !busy)) return;         // what is on the page stays there
    busy = false;
    if (!boot && nextOne()) return;
    again = false;
    showResult(false);
    if (boot) { say(text + " Check your connection and reload the page.", true); return; }
    const what = text.trim().split("\n").pop().slice(0, 200);
    say(`The annotation stopped on an unexpected problem. This is our fault, not your file’s: please tell us. (${what})`, true);
    $("status").insertAdjacentHTML("beforeend", " " + suggest("Report this problem",
      { suggest: "finding", part: "annotation page", field: "error", now: what }));
  },
};

/** One dropped download must not end the visit: it starts again, with a fresh worker. */
function startAgain() {
  starts++;
  worker.terminate();
  worker = null;
  say("A download was interrupted. Trying again…");
  setTimeout(() => {
    start();
    if (busy) { busy = again = false; annotate(); }
  }, 700 * starts);
}

/** "Ready" promises that the page works offline: wait until its files are kept. What was loaded before the service
 *  worker was there, it takes from the browser's own cache. */
function keep(files) {
  if (!("serviceWorker" in navigator)) return Promise.resolve();
  const kept = navigator.serviceWorker.ready.then((registration) => new Promise((done) => {
    const channel = new MessageChannel();
    channel.port1.onmessage = done;
    registration.active.postMessage({ keep: files }, [channel.port2]);
  }));
  return Promise.race([kept, new Promise((done) => setTimeout(done, 8000))]);
}
