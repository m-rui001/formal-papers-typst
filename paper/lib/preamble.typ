// Shared preamble for every unit file and every volume.
// Units include only the body (headings, prose, environments); they never define layout.
#let series = "Formal Papers · 新版"
#let paper-title = "Lean 形式化数学全书"
#let unit-label = sys.inputs.at("unit", default: "")

// ---------- page ----------
#set page(
  width: 170mm, height: 240mm,
  margin: (inside: 20mm, outside: 16mm, top: 18mm, bottom: 18mm),
  numbering: "1",
  header: context {
    if counter(page).get().first() > 1 {
      set text(size: 7.5pt, fill: luma(110))
      if calc.odd(counter(page).get().first()) { align(right, series) } else { align(left, unit-label) }
      v(-4pt)
      line(length: 100%, stroke: 0.3pt + luma(190))
    }
  },
)

// ---------- text ----------
#set text(size: 9.5pt, lang: "zh", font: ("Noto Serif SC", "SimSun", "DejaVu Serif"))
#set par(justify: true)
#set par(leading: 0.62em, spacing: 0.9em, first-line-indent: 1.5em)
#set heading(numbering: (..n) => numbering("1", n.last()))
#show heading: set text(font: ("Noto Sans SC", "Microsoft YaHei", "Arial"))
#show heading.where(level: 1): it => block(above: 1.6em, below: 0.9em)[
  #set text(size: 17pt, weight: "bold")
  #it
]
#show heading.where(level: 2): it => block(above: 1.2em, below: 0.6em)[
  #set text(size: 12.5pt, weight: "bold")
  #it
]
#show heading.where(level: 3): it => block(above: 1em, below: 0.45em)[
  #set text(size: 10.5pt, weight: "bold")
  #it
]
#show link: set text(fill: rgb("#1a4f8a"))
#show raw: set text(font: "DejaVu Sans Mono", size: 8.2pt)
#show raw.where(block: true): block.with(fill: luma(246), inset: 5pt, radius: 2pt, width: 100%)

// ---------- theorem environments ----------
// Always two arguments; an untitled statement uses an empty title.
//   #definition[标题][内容]   #theorem[标题][内容]   #lemma[标题][内容]
//   #proposition[标题][内容] #corollary[标题][内容] #example[标题][内容]
//   #remark[标题][内容]      #theorem[][无标题的陈述]
//   #proof[内容]             #lean[内容]
#let thm-env(kind, stroke-color) = (title, body) => block(
  above: 0.9em, below: 0.9em, width: 100%, breakable: true,
  stroke: (left: 1.6pt + stroke-color), inset: (left: 8pt, top: 2pt, bottom: 2pt),
)[
  #set par(first-line-indent: 0em)
  #text(weight: "bold", fill: stroke-color)[#kind]
  #if title != none and title != "" { text(weight: "bold")[（#title）] } else { h(0.3em) }
  #h(0.35em)
  #body
]
#let definition = thm-env("定义", rgb("#1a4f8a"))
#let theorem = thm-env("定理", rgb("#8a1a1a"))
#let lemma = thm-env("引理", rgb("#7a4a12"))
#let proposition = thm-env("命题", rgb("#8a1a1a"))
#let corollary = thm-env("推论", rgb("#8a1a1a"))
#let example = thm-env("例", rgb("#1a6a3a"))
#let remark = thm-env("注", rgb("#555555"))
#let proof = (body) => block(above: 0.5em, below: 0.9em, width: 100%, breakable: true)[
  #set par(first-line-indent: 0em)
  #text(style: "italic", weight: "bold")[证明]
  #h(0.35em)
  #body
  #h(0.2em) #sym.qed
]
#let lean = (body) => block(
  above: 0.6em, below: 0.8em, width: 100%, breakable: true,
  fill: luma(247), inset: 5pt, radius: 2pt,
)[
  #set par(first-line-indent: 0em)
  #text(size: 8pt, fill: luma(90), weight: "bold")[Lean 形式化]
  #h(0.4em)
  #set text(size: 8.4pt)
  #body
]
