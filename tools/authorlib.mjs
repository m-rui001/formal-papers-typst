// Authoring runner: one completion per unit, then compile-driven repair.
// `completion` is injected (eval namespace); everything else is plain file work.

import { appendFileSync } from "node:fs";
import { fixAndCompile } from "./typfix.mjs";

const BANNED = [
  [/PaperLib\./, "出现了 Lean 模块名"], [/`/, "出现了反引号"], [/\bsorry\b/, "出现了 sorry"],
  [/Lean/, "出现了 Lean 字样"], [/形式化/, "出现了“形式化”"], [/\\cite|\\ref|\\label/, "出现了引用命令"],
  [/参考文献|References/, "出现了参考文献"], [/^\s*#import|^\s*#set/m, "出现了导言命令"],
  [/^\s*#{1,6}\s/m, "出现了 Markdown 标题"], [/```/, "出现了代码围栏"],
];

async function withRetry(fn, n = 4) {
  for (let i = 0; i < n; i++) {
    try { return await fn(); }
    catch (e) { if (i === n - 1) throw e; await Bun.sleep(5000 * (i + 1)); }
  }
}

export function stripFence(s) {
  let t = s.trim();
  const m = t.match(/^```(?:typst|typ)?\s*\n([\s\S]*?)\n?```$/);
  if (m) t = m[1];
  return t.replace(/^\s*#import[^\n]*\n/gm, "").trim() + "\n";
}

export function problems(body) {
  const out = [];
  if (!/^==\s+\S/.test(body)) out.push("第一行必须是 `== 中文标题`");
  const zh = (body.match(/[\u4e00-\u9fff]/g) || []).length;
  if (zh < 500) out.push(`正文过短（汉字 ${zh}），应不少于 800`);
  if (zh > 1900) out.push(`正文过长（汉字 ${zh}），应不超过 1300`);
  for (const [re, why] of BANNED) if (re.test(body)) out.push(why);
  return out;
}

export function createRunner({ completion, model = "default", guide, units, outDir = "paper/units", log = ".work/author_log.jsonl", maxConcurrent = 16 }) {
  const byId = Object.fromEntries(units.map(u => [u.id, u]));
  const state = { running: 0, done: 0, failed: 0, total: 0, started: Date.now() };

  async function author(id) {
    const t0 = Date.now();
    const digest = await Bun.file(`.work/units/${id}.md`).text();
    const base = `${guide}\n\n---\n\n下面是单元 ${id}（${byId[id].path}，${byId[id].modules.length} 个模块）的摘要。请按规范写出这一节的 Typst 正文。\n\n${digest}`;
    let body = "", notes = [], why = [];
    for (let attempt = 0; attempt < 3; attempt++) {
      const prompt = attempt === 0 ? base
        : `${base}\n\n---\n\n上一次输出存在以下问题，请重写整节并修正：\n${notes.map(n => "- " + n).join("\n")}\n\n上一次输出：\n${body}`;
      const text = await withRetry(() => completion(prompt, { model }).wait());
      body = stripFence(text);
      notes = problems(body);
      if (notes.length) { why.push(...notes); continue; }
      const r = await fixAndCompile(id, body);
      if (r.ok) {
        await Bun.write(`${outDir}/${id}.typ`, r.body);
        return { id, ok: true, zh: (body.match(/[\u4e00-\u9fff]/g) || []).length, fixes: r.fixes, attempt: attempt + 1, why, secs: Math.round((Date.now() - t0) / 1000) };
      }
      why.push(`编译失败：${r.err}`);
      notes = why;
      body = r.body;
    }
    return { id, ok: false, zh: 0, fixes: [], attempt: 3, secs: Math.round((Date.now() - t0) / 1000), err: notes.join("；").slice(0, 300) };
  }

  async function run(ids) {
    state.total += ids.length;
    let next = 0;
    const worker = async () => {
      while (next < ids.length) {
        const id = ids[next++];
        state.running++;
        let rec;
        try {
          rec = await author(id);
        } catch (e) {
          rec = { id, ok: false, err: String(e && e.message || e).slice(0, 300), secs: 0 };
        }
        state.running--;
        rec.done ? state.done++ : state.failed++;
        appendFileSync(log, JSON.stringify(rec) + "\n");
      }
    };
    await Promise.all(Array.from({ length: Math.min(maxConcurrent, ids.length) }, worker));
    return state;
  }

  return { run, state, byId };
}
