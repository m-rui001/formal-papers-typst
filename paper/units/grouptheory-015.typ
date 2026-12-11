== Coxeter 群的结构：抛物分解、约化字图、弦 C-群与 Tits 系的腔几何

设 $(W,S)$ 为 Coxeter 系，简单反射由 $B$ 标号，Coxeter 矩阵为 $M$，长度记为 $ell(w)$。对 $J subset B$，标准抛物子群 $W_J$ 是由 $lr(\{ s_i : i in J \})$ 生成的子群，它本身仍是 Coxeter 系。元素 $w$ 称为关于 $J$ 的极小陪集代表，若对每个 $i in J$ 都有 $ell(w s_i) > ell(w)$，记作 $w in W^J$。

#theorem[抛物分解与 Poincaré 多项式][
乘法给出双射 $W tilde.eq W^J times W_J$：每个 $w$ 唯一地写成 $w = u v$，其中 $u in W^J$、$v in W_J$，且 $ell(u v) = ell(u) + ell(v)$。对 $I subset J$ 有嵌套分解 $W^I tilde.eq W^J times (W_J)^I$。若 $W$ 有限，记商 Poincaré 多项式为 $W^J(q) = sum_(u in W^J) q^(ell(u))$，则 $W(q) = W^J(q) W_J(q)$，$W^I(q) = W^J(q) (W_J)^I(q)$；$W^J(q)$ 的系数关于 $ell(w_0^J)/2$ 对称，其中 $w_0^J$ 是最长元 $w_0$ 的极小代表分量。
]

#proof[
长度可加的分解由 Deodhar 三分法归纳得到：对 $u in W^J$ 与 $i in B$，$s_i u$ 恰落入三种情形之一：仍属于 $W^J$ 而长度加一、长度减一，或不再属于 $W^J$。多项式分解把该双射逐项求和，回文性由 $W^J$ 上的对合 $u mapsto w_0 u w_0(J)$ 给出。
]

Coxeter 图以 $B$ 为顶点集，$i$ 与 $j$ 相邻当 $M_(i j) != 2$。称 $M$ 不可约，若其 Coxeter 图连通；这等价于 $B$ 非空且不存在与补集之间无边的非平凡子集，也等价于没有非平凡子集 $J$ 使 $J$ 中的简单反射与 $J$ 外的简单反射都交换；每个连通分支上的限制矩阵仍不可约。

#theorem[抛物子群的正规性与直积分解][
$W_J$ 在 $W$ 中正规，当且仅当 Coxeter 图中没有边连接 $J$ 与 $B without J$。此时乘法给出同构 $W_J times W_(B without J) tilde.eq W$，并且限制到中心上给出 $Z(W_J) times Z(W_(B without J)) tilde.eq Z(W)$。一般地，$W$ 是各连通分支所对应的抛物子群 $W_C$ 的直积。
]

#proof[
若有边连接 $i in J$ 与 $j in.not J$，则共轭元 $s_j s_i s_j$ 不属于 $W_J$，故 $W_J$ 不正规；反之，无边时两个抛物子群逐元素交换且生成 $W$，中心的分解随之得到。
]

设 $w in W$。以 $w$ 的约化字为顶点，两个约化字若只在一段连续位置上相差一次辫子移动，即把长为 $M_(i j)$ 的交错字 $i j i dots$ 换成 $j i j dots$，则以边相连；所得图记为 $cal(G)(w)$。称 $M$ 为单线的，若其非对角元只取 $2$ 或 $3$，$A_n$ 型即如此。

#theorem[约化字图的连通性][
对任意 $w in W$，$cal(G)(w)$ 连通。给定 $E subset bb(N)$，把所有长度不属于 $E$ 的边收缩并合并平行边，得到收缩图 $cal(G)_E(w)$，它仍连通。按生成元对筛选所得的收缩图同样连通，且当筛选由 $M_(i j) in E$ 给出时与 $cal(G)_E(w)$ 典范同构。取 $E = bb(N)$ 恢复 $cal(G)(w)$。若 $M$ 单线，则交换类图与奇辫子图同构，$3$-辫子类图、偶辫子图与 $2$-辫子图彼此同构。
]

#proof[
连通性即 Matsumoto 定理：对两个约化字的最长公共前缀作归纳，用强交换条件把分歧处的字母移到可以消去的位置。收缩连通图的边所得的商仍连通；两个长度集合若在 $M$ 的每个有限非对角元上取值一致，则相应的收缩图同构。
]

#definition[弦 C-群][
设 $G$ 为群，$rho_0, dots, rho_(n-1) in G$。若各 $rho_i$ 互异且均为对合，则称 $rho$ 为对合组。若此外 $rho_i$ 生成 $G$ 且非相邻的 $rho_i$ 两两交换，则称 $rho$ 为由对合生成的弦群。若对任意 $I, J subset lr(\{ 0, dots, n-1 \})$ 成立交律
$ lr(chevron.l rho_i : i in I chevron.r) inter lr(chevron.l rho_j : j in J chevron.r) = lr(chevron.l rho_k : k in I inter J chevron.r) $，
则称 $rho$ 为秩 $n$ 的弦 C-群。
]

Schläfli 符号为 $p_i(rho) = op("ord")(rho_i rho_(i+1))$。当 $G$ 有限时 $p_i >= 2$；弦 C-群称为非退化的，若没有 $p_i = 2$；称为紧的，若 $G$ 有限且 $abs(G) = 2 product_(i=0)^(n-2) p_i(rho)$。把生成元次序颠倒得到对偶组 $rho^*$，它是对合，且 $p_i(rho^*) = p_(n-2-i)(rho)$；带标记的同构及其对偶版本保持这些性质。两个对合生成的子群总是阶为 $2 op("ord")(a b)$ 的二面体群，故有限秩二弦 C-群满足 $abs(G) = 2 p_0(rho)$，总是紧的。

#theorem[秩三弦 C-群][
设 $rho = (rho_0, rho_1, rho_2)$ 为对合组。则 $rho$ 为弦 C-群，当且仅当三者生成 $G$、$rho_0$ 与 $rho_2$ 交换，且交律只需对这一对检验。此时 $lr(chevron.l rho_0, rho_2 chevron.r)$ 是 Klein 四元群，故秩不小于 $3$ 的弦群满足 $4 divides abs(G)$。在秩三弦 C-群中，若 $p_0(rho) = 2$，则 $rho_0$ 是中心元，且 $lr(chevron.l rho_0 chevron.r) times lr(chevron.l rho_1, rho_2 chevron.r) tilde.eq G$；对偶地，$p_1(rho) = 2$ 时 $rho_2$ 是中心元。
]

#proof[
秩三时非相邻的生成元只有 $rho_0$ 与 $rho_2$ 一对，交律只需比较它生成的 Klein 四元群与相邻抛物子群的交。若 $p_0(rho) = 2$，则 $rho_0$ 与全部生成元交换，再由交律即得直积分解。
]

例如，八元初等阿贝尔群的标准基给出符号为 $(2,2)$ 的退化紧秩三弦 C-群；$S_4$ 中三个相邻换位给出符号为 $(3,3)$ 的非退化但非紧的弦 C-群；六阶二面体群中的反射三元组 $s_0, s_1, s_3$ 是符号为 $(6,3)$ 的弦群，却不是弦 C-群，因为 $s_3$ 落在两个相邻抛物子群的交中却不在 $lr(chevron.l s_1 chevron.r)$ 中。

设 $(G,B,N,S)$ 为 Tits 系，$W = N/(B inter N)$ 为其 Weyl 群。腔空间是 $G/B$，$J$-剩余是投影 $pi_J : G/B -> G/P_J$ 的纤维，标准公寓为 $Sigma_0 = lr(\{ n B : n in N \})$。

#theorem[Tits 系的 Weyl 距离、门与标准公寓][
存在唯一的 $W$-值 Weyl 距离 $delta : (G/B) times (G/B) -> W$，使 $delta(c,d) = w$ 当且仅当 $c$ 与 $d$ 的相对位置为 $w$；它满足 $delta(g c, g d) = delta(c,d)$、$delta(c,d) = 1 <=> c = d$ 与 $delta(d,c) = delta(c,d)^(-1)$，从而 $d_(upright("gal"))(c,d) = ell(delta(c,d))$ 是距离。两个腔位于同一 $J$-剩余当且仅当 $delta(c,d) in W_J$。对 $J$-剩余 $R$ 与腔 $c$，存在唯一的门 $g_R(c) in R$ 使 $delta(c, g_R(c)) in W^J$；对任意 $d in R$ 有
$ delta(c,d) = delta(c, g_R(c)) delta(g_R(c), d) $，
故廊道距离沿门可加，且门是 $R$ 中离 $c$ 严格最近的腔。标准公寓与 $W$ 典范同构，且 $delta(alpha_0(u), alpha_0(v)) = u^(-1) v$。
]

#proof[
Weyl 距离的良定性来自 Bruhat 分解的唯一性。门的存在唯一性由抛物分解 $W = W^J W_J$ 的唯一性及其长度可加性得到，乘法公式随之而来；标准公寓上的等距性由 $B inter N$ 的定义直接验证。
]

若 $delta(c,d) = s$，称 $c$ 与 $d$ 为 $s$-相邻，这等价于二者相异且位于同一 $s$-板。若 $delta(d,e) = w$，则当 $ell(w) < ell(s w)$ 时，每个 $s$-相邻于 $d$ 的 $c$ 都满足 $delta(c,e) = s w$；当 $ell(s w) < ell(w)$ 时，存在这样的 $c'$ 使 $delta(c',e) = s w$。例如，当 $abs(k^times) >= 2$ 时 $"GL"_(n+1)(k)/B$ 非平凡，$1 B$ 与 $dot(s)_i B$ 相邻，而下三角初等矩阵所在的腔落在标准公寓之外。
