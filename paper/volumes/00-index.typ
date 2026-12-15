#import "/paper/lib/preamble.typ": *
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 28pt, weight: "bold")[#paper-title]
  #v(0.6em)
  #text(size: 12pt, fill: luma(80))[总目录]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[59 卷 · 2488 节 · 4111 页]
]]
#pagebreak()
== 全书结构
全书按依赖关系组织：先建立基础（逻辑、集合、序、范畴、代数、线性代数、拓扑、测度），再进入分析、代数几何、数论、组合、概率及其应用领域。每一卷内部，章节同样按依赖顺序排列，前一章的概念在后一章中使用。最后一卷是全书的总结。

#table(
  columns: (auto, 1fr, auto, auto),
  inset: (x: 6pt, y: 4pt),
  align: (right, left, right, right),
  stroke: (x, y) => if y == 0 { (bottom: 0.6pt + luma(120)) } else { (bottom: 0.2pt + luma(220)) },
  table.header[卷][内容][节数][页数],
  [1], [元数学与形式化基础设施 #text(size: 8pt, fill: luma(110))[Metamathematics]], [1], [4],
  [2], [数理逻辑 #text(size: 8pt, fill: luma(110))[Logic]], [24], [43],
  [3], [集合论 #text(size: 8pt, fill: luma(110))[Set Theory]], [23], [37],
  [4], [序理论 #text(size: 8pt, fill: luma(110))[Order Theory]], [26], [45],
  [5], [范畴论 #text(size: 8pt, fill: luma(110))[Category Theory]], [27], [43],
  [6], [代数学（1/2） #text(size: 8pt, fill: luma(110))[Algebra]], [60], [126],
  [7], [代数学（2/2） #text(size: 8pt, fill: luma(110))[Algebra]], [43], [79],
  [8], [环论（1/2） #text(size: 8pt, fill: luma(110))[Ring Theory]], [60], [105],
  [9], [环论（2/2） #text(size: 8pt, fill: luma(110))[Ring Theory]], [10], [20],
  [10], [域论 #text(size: 8pt, fill: luma(110))[Field Theory]], [14], [25],
  [11], [线性代数 #text(size: 8pt, fill: luma(110))[Linear Algebra]], [58], [111],
  [12], [群论（1/2） #text(size: 8pt, fill: luma(110))[Group Theory]], [60], [90],
  [13], [群论（2/2） #text(size: 8pt, fill: luma(110))[Group Theory]], [23], [33],
  [14], [表示论 #text(size: 8pt, fill: luma(110))[Representation Theory]], [28], [48],
  [15], [拓扑学（1/2） #text(size: 8pt, fill: luma(110))[Topology]], [60], [84],
  [16], [拓扑学（2/2） #text(size: 8pt, fill: luma(110))[Topology]], [10], [14],
  [17], [测度论 #text(size: 8pt, fill: luma(110))[Measure Theory]], [37], [60],
  [18], [分析学（1/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [108],
  [19], [分析学（2/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [100],
  [20], [分析学（3/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [103],
  [21], [分析学（4/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [102],
  [22], [分析学（5/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [97],
  [23], [分析学（6/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [108],
  [24], [分析学（7/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [109],
  [25], [分析学（8/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [103],
  [26], [分析学（9/10） #text(size: 8pt, fill: luma(110))[Analysis]], [60], [105],
  [27], [分析学（10/10） #text(size: 8pt, fill: luma(110))[Analysis]], [15], [23],
  [28], [代数拓扑 #text(size: 8pt, fill: luma(110))[Algebraic Topology]], [26], [39],
  [29], [代数几何 #text(size: 8pt, fill: luma(110))[Algebraic Geometry]], [38], [56],
  [30], [数论（1/3） #text(size: 8pt, fill: luma(110))[Number Theory]], [60], [103],
  [31], [数论（2/3） #text(size: 8pt, fill: luma(110))[Number Theory]], [60], [100],
  [32], [数论（3/3） #text(size: 8pt, fill: luma(110))[Number Theory]], [29], [51],
  [33], [组合数学（1/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [97],
  [34], [组合数学（2/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [77],
  [35], [组合数学（3/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [86],
  [36], [组合数学（4/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [87],
  [37], [组合数学（5/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [83],
  [38], [组合数学（6/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [60], [80],
  [39], [组合数学（7/7） #text(size: 8pt, fill: luma(110))[Combinatorics]], [10], [14],
  [40], [概率论（1/4） #text(size: 8pt, fill: luma(110))[Probability]], [60], [112],
  [41], [概率论（2/4） #text(size: 8pt, fill: luma(110))[Probability]], [60], [105],
  [42], [概率论（3/4） #text(size: 8pt, fill: luma(110))[Probability]], [60], [105],
  [43], [概率论（4/4） #text(size: 8pt, fill: luma(110))[Probability]], [42], [72],
  [44], [统计学 #text(size: 8pt, fill: luma(110))[Statistics]], [37], [65],
  [45], [信息论 #text(size: 8pt, fill: luma(110))[Information Theory]], [57], [94],
  [46], [动力系统（1/2） #text(size: 8pt, fill: luma(110))[Dynamical Systems]], [60], [90],
  [47], [动力系统（2/2） #text(size: 8pt, fill: luma(110))[Dynamical Systems]], [21], [32],
  [48], [几何学（1/3） #text(size: 8pt, fill: luma(110))[Geometry]], [60], [99],
  [49], [几何学（2/3） #text(size: 8pt, fill: luma(110))[Geometry]], [60], [97],
  [50], [几何学（3/3） #text(size: 8pt, fill: luma(110))[Geometry]], [12], [20],
  [51], [最优化（1/2） #text(size: 8pt, fill: luma(110))[Optimization]], [60], [101],
  [52], [最优化（2/2） #text(size: 8pt, fill: luma(110))[Optimization]], [50], [84],
  [53], [数值分析（1/2） #text(size: 8pt, fill: luma(110))[Numerical Analysis]], [60], [105],
  [54], [数值分析（2/2） #text(size: 8pt, fill: luma(110))[Numerical Analysis]], [19], [32],
  [55], [可计算性理论 #text(size: 8pt, fill: luma(110))[Computability Theory]], [38], [50],
  [56], [模型论 #text(size: 8pt, fill: luma(110))[Model Theory]], [18], [24],
  [57], [纽结理论 #text(size: 8pt, fill: luma(110))[Knot Theory]], [6], [11],
  [58], [低维拓扑 #text(size: 8pt, fill: luma(110))[Low-Dimensional Topology]], [1], [5],
  [59], [数据结构 #text(size: 8pt, fill: luma(110))[Data Structures]], [5], [10],
  [60], [总结 #text(size: 8pt, fill: luma(110))[Summary]], [1], [—],
)

== 各领域起始卷
元数学与形式化基础设施（第 1 卷）、数理逻辑（第 2 卷）、集合论（第 3 卷）、序理论（第 4 卷）、范畴论（第 5 卷）、代数学（第 6 卷）、环论（第 8 卷）、域论（第 10 卷）、线性代数（第 11 卷）、群论（第 12 卷）、表示论（第 14 卷）、拓扑学（第 15 卷）、测度论（第 17 卷）、分析学（第 18 卷）、代数拓扑（第 28 卷）、代数几何（第 29 卷）、数论（第 30 卷）、组合数学（第 33 卷）、概率论（第 40 卷）、统计学（第 44 卷）、信息论（第 45 卷）、动力系统（第 46 卷）、几何学（第 48 卷）、最优化（第 51 卷）、数值分析（第 53 卷）、可计算性理论（第 55 卷）、模型论（第 56 卷）、纽结理论（第 57 卷）、低维拓扑（第 58 卷）、数据结构（第 59 卷）。

