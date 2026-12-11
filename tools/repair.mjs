// Repair pass: run the compile-driven fixer over every unit that does not compile standalone.
//   bun tools/repair.mjs            repair all failing units, print what is left
//   bun tools/repair.mjs id1 id2    repair the named units only
import { fixAndCompile } from "./typfix.mjs";

const only = process.argv.slice(2);
const ids = only.length
  ? only
  : (await Array.fromAsync(new Bun.Glob("*.typ").scan("paper/units"))).map(x => x.replace(/\.typ$/, "")).sort();

await Bun.$`mkdir -p .work/check`;
let bad = 0, fixed = 0;
const left = [];
for (const id of ids) {
  const body = await Bun.file(`paper/units/${id}.typ`).text();
  const zh = (body.match(/[\u4e00-\u9fff]/g) || []).length;
  if (zh < 50) { left.push(`${id}: empty or nearly empty (${zh} 汉字)`); continue; }
  const r = await fixAndCompile(id, body, 40);
  if (r.ok) {
    if (r.fixes.length) {
      await Bun.write(`paper/units/${id}.typ`, r.body);
      fixed++;
    }
  } else {
    bad++;
    left.push(`${id}: ${r.err}`);
  }
}
console.log(`repaired ${fixed}, still failing ${bad}`);
for (const l of left) console.log("  " + l.slice(0, 220));
