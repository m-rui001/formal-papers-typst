修复一个已写好但无法编译的单元。

文件：`paper/units/{id}.typ`（正文，首行是 `== 标题`）。当前 Typst 编译错误：

```
{error}
```

## 步骤

1. 读 `paper/units/{id}.typ`，定位并修正该错误（之后可能还有下一个错误，Typst 每次只报第一个）。
2. 编译验证，重复直到通过：

```sh
{ echo '#import "/paper/lib/preamble.typ": *'; cat paper/units/{id}.typ; } > .work/check/{id}.typ
typst compile .work/check/{id}.typ .work/check/{id}.pdf --root . --diagnostic-format short
```

3. 通过后只回复一行：`FIXED {id}`。若实在无法修复，回复 `FAILED {id} <原因>`。

## 常见原因

- 数学模式里未加引号的多字母标识符：`Spec` → `"Spec"`。
- Typst 不支持的符号名：`implies` → `=>`，`sect` → `inter`，`harpoon.r` → `harpoon.rt`，`angle.l` → `chevron.l`，`norm.l x norm.r` → `norm(x)`，`plus.circle` → `plus.o`，`rtimes` → `times.r`，`ltimes` → `times.l`，`downarrow` → `arrow.b`，`grad` → `op("grad")`。
- 正文或公式里未转义的 `#` `$` `_` `*`：写成 `\#` `\$` `\_` `\*`。
- 环境的第二个参数缺失：`#lemma[标题] 正文` 应写成 `#lemma[标题][正文]`；`#proof[内容]` 只有一个参数。
- `cases(...)` 各行用逗号或分号分隔，每行两格用 `&` 分隔；`mat(...)` 同理，行用分号。
- 不认识的命令：改用普通中文叙述，不要发明 Typst 函数。

## 约束

只修改 `paper/units/{id}.typ`，保持数学内容与篇幅基本不变（800–1300 汉字，3–6 个环境）。不要修改其他文件。
