压缩一个已写好但篇幅超标的单元。

文件：`paper/units/{id}.typ`（正文，首行是 `== 标题`）。当前汉字数 {count}，要求压到 800–1300。

## 步骤

1. 读 `paper/units/{id}.typ`。
2. 压缩正文：合并或删除次要定理、合并情形讨论、删去与主线无关的旁支与例子，把多个短句并成一句。只保留定义 → 主要结果 → 证明思路 → 推论这条主线。数学陈述本身不得改动含义。
3. 编译并统计，直到通过：

```sh
{ echo '#import "/paper/lib/preamble.typ": *'; cat paper/units/{id}.typ; } > .work/check/{id}.typ
typst compile .work/check/{id}.typ .work/check/{id}.pdf --root . --diagnostic-format short
python -c "import re,sys;print(len(re.findall(r'[\u4e00-\u9fff]',open('paper/units/{id}.typ',encoding='utf-8').read())))"
```

4. 通过后只回复一行：`TRIMMED {id} <汉字数>`。

## 约束

- 目标区间 800–1300 汉字；环境（`#definition` `#theorem` `#lemma` `#proposition` `#corollary` `#remark` `#proof`）保留 3–6 个。
- 不引入新的编译错误；不新增内容；不写摘要、不加引用、不出现 Lean 代码。
- 只修改 `paper/units/{id}.typ`。
