# Lean 形式化数学全书（Typst 版）

把 [google-deepmind/formal-papers](https://github.com/google-deepmind/formal-papers) 的 PaperLib 库改写成数学家叙述的论文集，全部以 [Typst](https://typst.app) 写成。

- 2,008 节，约 234 万汉字，覆盖 23 个领域、35,466 个 Lean 模块
- 47 卷正文 + 总目录卷 + 总结卷，合计约 3,350 页
- 每节：定义 → 引理 → 定理 → 证明思路 → 推论；无摘要、无引用、无 Lean 代码
- 章节按 import 依赖图排序，前一节的概念在后一节使用

本仓库只含 Typst 源码，不含编译后的 PDF。

## 目录

```
paper/
  lib/preamble.typ      定理环境与页面设置
  units/<id>.typ        单节正文（2008 个）
  overviews/<Area>.typ  领域开篇的范围说明
  overviews/summary.typ 全书总结
  volumes/*.typ         装配好的各卷（可直接编译）
  units.json            单元清单：领域、依赖顺序、所含模块
  volumes.json          分卷清单
tools/                  生成与校验脚本
```

## 编译

需要 Typst 0.15 及以上。

```sh
typst compile paper/volumes/00-index.typ      --root . out/index.pdf
typst compile paper/volumes/99-summary.typ    --root . out/summary.pdf
typst compile paper/volumes/01-Meta-1.typ     --root . out/meta.pdf
```

`--root .` 必须从仓库根目录运行：`paper/lib/preamble.typ` 以绝对路径 `/paper/...` 被引用。

单节同样可以独立编译：

```sh
{ echo '#import "/paper/lib/preamble.typ": *'; cat paper/units/analysis-001.typ; } > /tmp/u.typ
typst compile /tmp/u.typ --root . /tmp/u.pdf
```

## 校验

```sh
python tools/verify.py --all     # 逐节编译，并检查标题、Lean/Markdown 残留、引用
python tools/assemble.py         # 重新装配各卷并编译
python tools/index.py            # 重新生成总目录卷与总结卷
```

`tools/verify.py` 的结果写入 `.work/verify.json`（未纳入版本控制）。

## 覆盖范围

已写完的领域：分析、组合数学、概率、数论、代数、群论、环论、拓扑、线性代数、代数几何、测度论、统计、信息论（44/57 节）、代数拓扑、范畴论、序理论、逻辑、集合论、表示论、域论、几何（2/132 节）、可计算性理论（1/38 节）、元数学。

未写：最优化、动力系统、数值分析、模型论、纽结理论、数据结构、低维拓扑。`paper/units.json` 保留了全部 2,488 节的规划清单，`tools/assemble.py` 会跳过尚未写出的节。

## 生成流程

`tools/` 保留了完整的生成脚本。依赖上游源码的步骤（`digest.py`、`units.py`）需要先解压 PaperLib 到 `.work/src`，该目录与派生数据未纳入版本控制：

1. `digest.py`：解析 Lean 模块，抽取模块文档、定义与主要定理 → `.work/digest.jsonl`
2. `units.py`：按 import 依赖图把模块聚合成节并排序 → `.work/units.json`、`.work/units/<id>.md`
3. `spawner.mjs` / `wave.mjs`：按 `tools/unit_task.md` 与 `tools/author_guide.md` 逐节写成 Typst
4. `repair.mjs` + `typfix.mjs`：编译驱动的机械修复（未知符号、未转义字符等）
5. `verify.py`、`fixfailing.py`、`assemble.py`、`index.py`：校验与出书

## 来源与许可

本仓库的数学内容改写自 PaperLib 的 Lean 形式化代码。上游仓库为 Apache-2.0 许可，其形式化对象来自 CC BY、CC0、MIT、Apache-2.0 或公有领域的原始文献；原始文献本身未随本仓库分发。本仓库的文本与脚本以 MIT 许可发布，见 [LICENSE](LICENSE)。
