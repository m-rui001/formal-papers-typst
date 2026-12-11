// Keeps `width` per-unit authoring agents alive until every unit exists or time runs out.
// `agent` is injected by the caller (eval namespace).
//   const { spawner } = await import("tools/spawner.mjs");
//   await spawner(agent, { width: 90, minutes: 50 });
export async function spawner(agent, { width = 90, minutes = 50, maxTries = 3 } = {}) {
  const tpl = await Bun.file("tools/unit_task.md").text();
  const guide = await Bun.file("tools/author_guide.md").text();
  const units = JSON.parse(await Bun.file(".work/units.json").text()).units;
  const byId = Object.fromEntries(units.map(u => [u.id, u]));
  const prompt = async (id) => {
    const digest = await Bun.file(`.work/units/${id}.md`).text();
    return tpl.replaceAll("{guide}", guide).replaceAll("{id}", id).replaceAll("{path}", byId[id].path)
      .replaceAll("{n}", String(byId[id].modules.length)).replace("{digest}", digest);
  };
  const doneUnits = async () => new Set((await Array.fromAsync(new Bun.Glob("*.typ").scan("paper/units"))).map(x => x.replace(/\.typ$/, "")));
  await Bun.$`mkdir -p paper/units .work/check`;

  const running = new Map(); // id -> handle
  const tries = new Map();
  const t0 = Date.now();
  const end = t0 + minutes * 60000;
  let spawned = 0, blocked = 0;
  while (Date.now() < end) {
    for (const [id, h] of running) {
      let st;
      try { st = await h.status(); } catch { st = "completed"; }
      if (st !== "running") running.delete(id);
    }
    const done = await doneUnits();
    const todo = units.map(u => u.id).filter(id => !done.has(id) && !running.has(id) && (tries.get(id) || 0) < maxTries);
    if (!todo.length && !running.size) break;
    for (const id of todo.slice(0, Math.max(0, width - running.size))) {
      try {
        running.set(id, await agent(await prompt(id), { agent: "task", label: `unit ${id}` }));
        tries.set(id, (tries.get(id) || 0) + 1);
        spawned++;
      } catch (e) {
        blocked++;
        if (blocked % 20 === 1) console.log("spawn blocked:", String(e.message).slice(0, 80));
        break; // job cap: wait for the next sweep
      }
    }
    await Bun.sleep(15000);
  }
  const done = await doneUnits();
  const stuck = units.map(u => u.id).filter(id => !done.has(id));
  console.log(`spawner: ${spawned} spawned, ${blocked} blocked, ${((Date.now() - t0) / 60000).toFixed(1)} min; done ${done.size}/${units.length}; not written ${stuck.length}`);
  if (stuck.length) console.log("  not written:", stuck.slice(0, 40).join(" "));
  return { spawned, done: done.size, stuck: stuck.length };
}
