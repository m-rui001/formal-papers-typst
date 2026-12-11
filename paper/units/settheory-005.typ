== 描述集合论中的层次、编码与 Borel 图

#definition[有限 Borel 层次、Baire 类、Bernstein 集与 Borel 图][
设 $X$ 为拓扑空间。有限 Borel 层次以既开又闭的集合为 $Sigma^0_0$，以开集为 $Sigma^0_1$，并递归令 $Sigma^0_(n+2)$ 为 $Pi^0_(n+1)$ 集合的可数并；$Pi^0_n$ 由补集定义，而 $Delta^0_n=Sigma^0_n inter Pi^0_n$。映射 $f:X -> Y$ 称为 Baire 第一类，若每个开集的原像属于 $Sigma^0_2$。子集 $B subset X$ 称为 Bernstein 集，若每个不可数闭集 $F$ 都满足 $F inter B != emptyset$ 与 $F inter (X without B) != emptyset$。若存在 Borel 集 $F subset X times (bb(N) -> bb(N))$ 使 $A=pi_X(F)$，则称 $A subset X$ 为解析集；Borel 码是 $bb(N) -> bb(N)$ 中的序列，其在有限自然数序列树上的子关系良基，叶节点表示可数基中的集合，递归求值所得集合记为 $W_d$。标准 Borel 空间上的图称为 Borel 图，若其邻接关系是 $X times X$ 的 Borel 子集；它具有至多 $n$ 的 Borel 渐近维数，若对每个有限半径 $r$ 存在 Borel 等价关系 $F$ 和有限常数 $D$，使每个 $F$-类的直径至多 $D$，且每个闭 $r$-球至多与 $n+1$ 个 $F$-类相交。
]

#theorem[Baire 定理、Bernstein 构造与解析编码][
设 $X$ 为伪可度量空间。实值映射 $f:X -> bb(R)$ 属于 Baire 第一类，当且仅当它是连续映射列的逐点极限；若 $X$ 为 Polish 空间而 $Y$ 为可分伪可度量空间，则 $f:X -> Y$ 属于 Baire 第一类，当且仅当它在每个非空紧子集上的限制都有连续点。任意 Polish 空间均有由 Cantor 空间索引的两两不交 Bernstein 集族；包含于 Bernstein 集或与其不交的闭集均可数，不可数 Bernstein 集不是 $sigma$-紧的；若 $X$ 完美且完全可度量，则 Bernstein 集与每个非空开集的交均非第一纲。

游程编码把 Baire 空间同胚到 Cantor 空间中由含有无穷多个 $1$ 的序列组成的 $G_delta$ 子空间，因此 Polish 空间中的解析集恰为 $X times (bb(N) -> lr(\{0,1\}))$ 中某个 $G_delta$ 集的第一投影。良基 Borel 码集属于 $Pi^1_1$，第二可数空间中的每个 Borel 集均为某个 $W_d$；病态树集 $op("IF")_omega$ 是 $Sigma^1_1$-完备的，故每个不可数 Polish 空间含有非 Borel 的解析集。
]

#proof[
实值情形由闭集分解和逐点逼近得到，紧集上的振荡引理给出 Baire 大定理；Bernstein 构造枚举所有不可数闭集，并在每一步选取两个尚未使用的新点，范畴结论由 Mycielski 型论证得到。游程编码给出以 Cantor 空间为纤维的投影刻画，良基递归产生全部 Borel 码，病态树构造给出解析完备性。
]

#theorem[约化、一致化、Borel 着色与渐近维数][
设 $X$ 为伪可度量空间且 $n >= 2$。可数个 $Sigma^0_n$ 集合有保持总并的两两不交 $Sigma^0_n$ 约化，两个不交的 $Pi^0_n$ 集合可由 $Delta^0_n$ 集合分离，每个第二坐标为可数离散空间的 $Sigma^0_n$ 关系都有同层一致化；实直线上的连通性说明第一层的开约化与开一致化均可能失败。若 Borel 关系具有可数竖截面，则 Lusin–Novikov 定理把它分解为可数多个 Borel 部分图；若 Borel 图的度至多为 $d$，则 Kechris–Solecki–Todorcevic 构造给出 Borel 正常 $(d+1)$-着色，其边还可分解为 $d^2$ 个 Borel 部分双射，而图 $G_0$ 的 Borel 色数不可数。局部有限 Borel 图的路径度量是可数 Borel 扩张度量，距离关系与连通关系均可测；渐近维数为零的局部有限 Borel 图是超有限的，持久边界上的选择构造把重数 $n+2$ 降为渐近维数至多 $n$。
]

#proof[
约化由逐层不交化得到，分离与一致化由同一递归给出。Lusin–Novikov 分解由可测截面选择得到；Kechris–Solecki–Todorcevic 着色先取可数 Borel 着色，再按颜色次序逐阶段改色，边分解则来自可测的邻点枚举；图距离关系由归纳得到，渐近维数的分解族给出超有限逼近。
]
