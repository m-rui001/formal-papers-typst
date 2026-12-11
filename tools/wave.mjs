// Wave driver: author the next N not-yet-written units. `completion` is injected by the caller.
//   const { runWave } = await import("tools/wave.mjs");
//   await runWave(completion, { n: 300 });
import { createRunner } from "./authorlib.mjs";

export async function runWave(completion, { n = 192, concurrency = 192, model = "default", log = ".work/author_log.jsonl" } = {}) {
  const guide = await Bun.file("tools/author_guide.md").text();
  const units = JSON.parse(await Bun.file(".work/units.json").text()).units;
  await Bun.$`mkdir -p paper/units .work/check`;
  const done = new Set((await Array.fromAsync(new Bun.Glob("*.typ").scan("paper/units"))).map(x => x.replace(/\.typ$/, "")));
  const todo = units.map(u => u.id).filter(id => !done.has(id));
  if (!todo.length) return { batch: 0, dt: 0, ok: 0, failed: 0, remaining: 0 };
  const batch = todo.slice(0, n);
  const runner = createRunner({ completion, model, guide, units, log, maxConcurrent: concurrency });
  const t0 = Date.now();
  await runner.run(batch);
  const dt = (Date.now() - t0) / 1000;
  const rows = (await Bun.file(log).text()).trim().split("\n").filter(Boolean).map(l => JSON.parse(l));
  const mine = rows.filter(r => batch.includes(r.id));
  const okRows = mine.filter(r => r.ok);
  const zh = okRows.map(r => r.zh).sort((a, b) => a - b);
  const secs = mine.map(r => r.secs).sort((a, b) => a - b);
  const totalZh = zh.reduce((a, b) => a + b, 0);
  console.log(`wave: ${batch.length} units in ${dt.toFixed(0)}s (${(dt / batch.length).toFixed(1)}s/unit), ok=${okRows.length}, failed=${mine.length - okRows.length}, secs median=${secs[secs.length >> 1]} max=${secs[secs.length - 1]}, zh median=${zh[zh.length >> 1]}, total zh=${totalZh} (${(totalZh / dt).toFixed(0)} zh/s)`);
  for (const r of mine.filter(r => !r.ok)) console.log(`  FAIL ${r.id}: ${(r.err || "").slice(0, 220)}`);
  console.log(`remaining: ${todo.length - batch.length}`);
  return { batch: batch.length, dt, ok: okRows.length, failed: mine.length - okRows.length, remaining: todo.length - batch.length };
}
