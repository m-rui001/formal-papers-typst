// Rewrites units whose math still carries leaked LaTeX (`\mu`, `\varphi`) or the letter-by-letter
// debris an earlier repair left behind (`l o g`, `x t r i a n g l e r i g h t y`), then recompiles.
//   bun tools/normfix.mjs [--dry] [id ...]     (no ids: every unit under paper/units)
import { Glob } from "bun";
import { normalizeMath, fixAndCompile, splitMath, LATEX_FIX, SYMBOL_FIX } from "./typfix.mjs";

const dry = process.argv.includes("--dry");
const want = new Set(process.argv.slice(2).filter(a => a !== "--dry"));
const ids = (await Array.fromAsync(new Glob("*.typ").scan("paper/units")))
  .map(x => x.replace(/\.typ$/, ""))
  .filter(id => !want.size || want.has(id));
const bodies = new Map();
for (const id of ids) bodies.set(id, await Bun.file(`paper/units/${id}.typ`).text());

// Lexicon of names that must never be spelled as single letters: every multi-letter name the
// corpus already uses unspaced inside math, plus the LaTeX spellings we know how to convert.
const seen = new Map();
for (const body of bodies.values()) {
  for (const seg of splitMath(body)) {
    if (!seg.math) continue;
    for (const m of seg.text.matchAll(/(?<![A-Za-z.\\])([A-Za-z]{2,})(?![A-Za-z])/g)) {
      seen.set(m[1], (seen.get(m[1]) ?? 0) + 1);
    }
  }
}
const lex = new Map();
for (const [name, n] of seen) if (n >= 2) lex.set(name, name);
for (const [k, v] of Object.entries({ ...SYMBOL_FIX, ...LATEX_FIX })) if (v && !lex.has(k)) lex.set(k, v);
for (const [k, v] of Object.entries({
  triangleright: "triangle.r", triangleleft: "triangle.l", fraktur: "frak", mathfrak: "frak",
  varepsilon: "epsilon.alt", vartheta: "theta.alt", varpi: "pi.alt", varphi: "phi",
  sqcup: "union.sq", sqcap: "inter.sq", emptyset: "emptyset", varnothing: "emptyset",
  operatorname: "op", ldots: "dots.h", cdots: "dots.c", vdots: "dots.v", ddots: "dots.down",
  longrightarrow: "arrow.r.long", longleftarrow: "arrow.l.long", Longrightarrow: "arrow.r.double.long",
  downarrow: "arrow.b", uparrow: "arrow.t", nearrow: "arrow.tr", searrow: "arrow.br",
  nwarrow: "arrow.tl", swarrow: "arrow.bl", rightleftharpoons: "harpoons.rtlb",
  vert: "bar.v", Vert: "bar.v.double", lvert: "abs(", rvert: ")", lVert: "norm(", rVert: ")",
  overline: "overline", underline: "underline", widehat: "hat", widetilde: "tilde",
  setminus: "without", smallsetminus: "without", colon: ":", ast: "ast", star: "star",
})) if (!lex.has(k)) lex.set(k, v);

// `x t r i a n g l e r i g h t y` -> `x triangle.r y`: the longest known name inside the run wins,
// the surrounding single letters stay variables.
const SHORT = new Set([]);
function repairRun(run) {
  const letters = run.replace(/[ \t]+/g, "");
  if (lex.has(letters)) return lex.get(letters);
  for (let len = letters.length - 1; len >= 2; len--) {
    for (let start = 0; start + len <= letters.length; start++) {
      const word = letters.slice(start, start + len);
      if (len === 2 && !SHORT.has(word)) continue;
      if (!lex.has(word)) continue;
      const pre = letters.slice(0, start).split("").join(" ");
      const post = letters.slice(start + len).split("").join(" ");
      return [pre, lex.get(word), post].filter(Boolean).join(" ");
    }
  }
  return null;
}

// Only inside math, and never inside a `"..."` literal (those are upright operator names).
// Several passes: `O m e g a t a u` first yields `Omega t a u`, then `Omega tau`.
function repairSplits(body) {
  let cur = body;
  for (let pass = 0; pass < 4; pass++) {
    const out = [];
    for (const seg of splitMath(cur)) {
      if (!seg.math) { out.push(seg.text); continue; }
      out.push(seg.text.replace(/"([^"]*)"|(?<![A-Za-z.\\])([A-Za-z](?:[ \t]+[A-Za-z]){2,})(?![A-Za-z])/g,
        (m, quoted, run) => (run === undefined ? m : (repairRun(run) ?? m))));
    }
    const next = out.join("$");
    if (next === cur) return cur;
    cur = next;
  }
  return cur;
}

let changed = 0, broken = 0, touched = 0;
const samples = [];
for (const [id, body] of bodies) {
  const next = repairSplits(normalizeMath(body));
  if (next === body) continue;
  changed++;
  if (samples.length < 5) {
    const i = [...body].findIndex((c, k) => next[k] !== body[k]);
    samples.push(`${id}: ${body.slice(Math.max(0, i - 20), i + 60).replace(/\n/g, " ")}  ->  ${next.slice(Math.max(0, i - 20), i + 60).replace(/\n/g, " ")}`);
  }
  if (dry) continue;
  const r = await fixAndCompile(id, next);
  if (r.ok) { await Bun.write(`paper/units/${id}.typ`, r.body); touched++; }
  else { broken++; console.log(`FAIL ${id}: ${(r.err || "").slice(0, 200)}`); }
  if (changed % 25 === 0) console.log(`${changed} changed, ${broken} failed`);
}
for (const s of samples) console.log("  " + s);
console.log(`normfix: ${changed} unit(s) ${dry ? "would change" : "rewritten"}, ${broken} failed${dry ? " (dry run)" : ""}`);
