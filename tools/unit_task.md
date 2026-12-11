{guide}

---

下面是单元 {id}（{path}，{n} 个模块）的摘要。请按规范写出这一节的 Typst 正文。

## 你的任务

直接动笔，不要先探测符号、读模板或读其他文件。步骤：

1. 把这一节的 Typst 正文写入文件 `paper/units/{id}.typ`。只写正文：首行是 `== 中文标题`，不要 `#import`、`#set`、代码围栏、任何说明文字。
2. 验证编译（Typst 每次只报第一个错误，修正后重新编译，直到通过）：

```sh
{ echo '#import "/paper/lib/preamble.typ": *'; cat paper/units/{id}.typ; } > .work/check/{id}.typ
typst compile .work/check/{id}.typ .work/check/{id}.pdf --root . --diagnostic-format short
```

最常见的错误：数学模式里未加引号的多字母标识符（写成 `"Spec"`）、Typst 不支持的符号名（`implies`、`sect`、`harpoon.r`、`angle.l`、`norm.l`、`plus.circle`、`rtimes`、`ltimes`）、未转义的 `#` `$` `_` `*`。
3. 完成后只回复一行：`OK {id} 汉字数=<n>`，其中 n 由
   `python -c "import re,sys;print(len(re.findall(r'[一-鿿]',open(sys.argv[1],encoding='utf-8').read())))" paper/units/{id}.typ`
   得到。

不要修改 `paper/lib/`、`tools/` 或其他单元的文件；不要创建其他文件。

---

{digest}
