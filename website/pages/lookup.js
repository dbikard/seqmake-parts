// Which parts a pasted sequence is, lies in, or holds. Loaded with the sequences of the parts (assets/sequences.json)
// the first time somebody pastes a sequence; the sequence itself stays in the browser.
// An exact or nearly exact comparison, letter against letter: what holds a gap is left to the annotation.
"use strict";
const Lookup = (() => {
  const SHORTEST = 12;      // the fewest bases to look for inside parts: shorter ones turn up by chance
  const FEWEST = 5;         // fewer still say something of a part no more than twice as long
  const PAIR = { A: "T", C: "G", G: "C", T: "A" };
  const flip = (s) => [...s].reverse().map((c) => PAIR[c] || "N").join("");
  const AA = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF", AT = { A: 0, C: 1, G: 2, T: 3 };
  function translate(s) {
    let out = "";
    for (let i = 0; i + 3 <= s.length; i += 3) { const n = AT[s[i]] * 16 + AT[s[i + 1]] * 4 + AT[s[i + 2]]; out += AA[n] || "X"; }
    return out;
  }
  // where ``small`` fits in ``big`` with the fewest differing letters, at most 1 in 20: [place, differences] or null
  function fit(small, big) {
    const at = big.indexOf(small); if (at >= 0) return [at, 0];
    const most = Math.floor(small.length / 20), K = 10; if (!most || big.length < small.length) return null;
    let best = null; const tried = new Set(), step = Math.max(1, Math.floor((small.length - K) / 12));
    for (let i = 0; i + K <= small.length; i += step) for (let j = big.indexOf(small.slice(i, i + K)); j >= 0; j = big.indexOf(small.slice(i, i + K), j + 1)) {
      const from = j - i; if (from < 0 || from + small.length > big.length || tried.has(from)) continue;
      tried.add(from); let n = 0;
      for (let k = 0; k < small.length && n <= most; k++) if (small[k] !== big[from + k]) n++;
      if (n <= most && (!best || n < best[1])) best = [from, n];
    }
    return best;
  }
  const RANK = { same: 0, inside: 1, holds: 2 };
  // ``slack``: letters beyond the part that still count as the part itself (a stop codon, a start codon)
  function compare(q, part, least, slack = 0) {
    if (q.length <= part.length) {
      if (q.length < part.length && q.length < least) return null;
      const f = fit(q, part); if (!f) return null;
      return { how: q.length === part.length ? "same" : "inside", at: f[0], n: f[1], length: q.length };
    }
    if (part.length < least) return null;
    const f = fit(part, q); if (!f) return null;
    return { how: q.length - part.length <= slack ? "same" : "holds", at: f[0], n: f[1], length: part.length };
  }
  // a few bases ("AGGAGG") and a part about as short: only letter for letter
  function few(q, part) {
    const [small, big] = q.length <= part.length ? [q, part] : [part, q];
    if (small.length < FEWEST || big.length > 2 * small.length) return null;
    const at = big.indexOf(small); if (at < 0) return null;
    return { how: small.length === big.length ? "same" : big === part ? "inside" : "holds", at, n: 0, length: small.length };
  }
  const better = (a, b) => !b || (a && (RANK[a.how] - RANK[b.how] || a.n - b.n) < 0) ? a : b;
  // d: {dna: [[slug, sequence]...], protein: [...]}. Gives [{slug, how, at, n, unit, length}], the closest first.
  function find(text, d) {
    const q = text.toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, ""), out = [];
    const add = (slug, hit, unit) => { if (hit) out.push({ slug, unit, ...hit }); };
    if (/^[ACGTN]+$/.test(q)) {
      const r = flip(q), vs = q.length < SHORTEST ? (a, b) => few(a, b) : (a, b) => compare(a, b, SHORTEST);
      for (const [slug, s] of d.dna) add(slug, better(vs(q, s), vs(r, s)), "base");
      if (q.length >= SHORTEST) {
        const frames = [q, r].flatMap((s) => [0, 1, 2].map((k) => translate(s.slice(k)).replace(/\*$/, "")));
        for (const [slug, s] of d.protein) {
          let hit = null;
          for (const f of frames) {
            const h = compare(f, s, 7, 1); if (!h) continue;
            // a frame of a longer DNA ends anywhere: it lies in the part only if it holds no stop
            if (h.how === "inside" && f.includes("*")) continue;
            hit = better(h, hit);
          }
          add(slug, hit, "residue");
        }
      }
    } else for (const [slug, s] of d.protein) add(slug, compare(q, s, 5, 1), "residue");
    // where a part fits exactly, its near relatives say nothing more
    const exact = out.filter((h) => h.how === "holds" && !h.n);
    const over = (a, b) => a.unit === b.unit && a.at < b.at + b.length && b.at < a.at + a.length;
    return out.filter((h) => h.how !== "holds" || !h.n || !exact.some((e) => over(h, e))).sort((a, b) => RANK[a.how] - RANK[b.how] || a.n - b.n || (a.how === "holds" ? b.length - a.length : 0));
  }
  return { find, fit, flip, translate };
})();
if (typeof module !== "undefined") module.exports = Lookup;
