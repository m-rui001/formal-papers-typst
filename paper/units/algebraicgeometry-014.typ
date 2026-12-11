== 希尔伯特函数的 Macaulay 界、仿射希尔伯特概形与周期域

设 $K$ 为域，$S = K[X_0, dots, X_n]$，对 $S$ 的齐次理想 $I$ 记 $H(S/I, d)$ 为 $S_d / I_d$ 的 $K$-维数。组合的核心是自然数的二项式展开：每个 $c$ 唯一地写成 $c = sum_(i=0)^(d-1) binom(a_i, i+1)$，其中 $a_0 < a_1 < dots < a_(d-1)$。由此定义上增长算子 $c^(chevron.l d chevron.r) = sum_(i=0)^(d-1) binom(a_i + 1, i+2)$ 与下阴影算子 $partial_d (c) = sum_(a_i >= i+1) binom(a_i, i)$；二者都单调，并满足 $binom(m, d)^(chevron.l d chevron.r) = binom(m+1, d+1)$ 及相应的 Pascal 型分解。同一展开给出 Green 的下算子 $c_(chevron.l d chevron.r) = sum_(i=0)^(d-1) binom(a_i - 1, i+1)$ 及其对偶版本。对 $d$-均匀集合族，Kruskal–Katona 定理断言其下阴影至少含 $partial_d$ 个元素，并由反字典序初始段取到等号；Gotzmann 的持续性恒等式则说明，由非增正整数序列给出的 Hilbert 多项式在相邻次数上的取值恰由上增长算子联系。

#theorem[Macaulay 界][
  设 $I$ 为 $S$ 的齐次理想，$d >= 1$，则
  $ H(S/I, d+1) <= H(S/I, d)^(chevron.l d chevron.r). $
  对每个 $c <= binom(n+d, d)$，存在齐次单项式理想 $I$ 使 $H(S/I, d) = c$ 且等号成立。
]

#proof[
  对 $I_d$ 的指数向量集合作两个超平面的坐标压缩，每一步保持基数而不减小向下扩张的基数，反复压缩后得到字典序初始段；而初始段的向下扩张仍是下一次数的初始段，其基数由 Pascal 型分解逐步算出。
]

#theorem[Green 超平面限制定理][
  设 $K$ 的特征为零，$n >= 1$，$d >= 1$，$W subset.eq S_d$ 为子空间。则存在非零多项式 $P in S$，使对每个满足 $P(a) != 0$ 的非零 $a in K^(n+1)$，$W$ 限制到超平面 $sum_i a_i X_i = 0$ 上的像的余维数不超过 $c_(chevron.l d chevron.r)$，其中 $c$ 是 $W$ 在 $S_d$ 中的余维数。
]

证明的思路是取升次反字典序的泛初始理想，它在特征零时强稳定；对强稳定指数集有组合的 Green 界，再由伴随矩阵给出的 Zariski 开特化把这一界拉回一般超平面。对偶下算子给出限制像维数的下界，相应的方向集合是稠密的；去掉一般性条件或取 $d = 0$ 时结论失效。

设 $R$ 为交换环，$S$ 为 $R$-代数。对 $R$-代数 $A$，记 $A$ 与 $S$ 在 $R$ 上的张量积为 $T$。Grassmannian $G_R(k, S)$ 的 $A$-点 $N$ 是 $T$ 的 $A$-子模，使商为秩 $k$ 的有限生成射影模。定义 $N$ 的理想乘法律位 $L(N)$ 为所有 $1 times 1$ 子式理想的和，乘子取遍 $1 times s$，$s in S$。则 $N$ 是某个理想的底层子模，当且仅当 $L(N) = bot$，也当且仅当它对所有左乘 $1 times s$ 封闭；律位与任意基变换交换，并在 $S$ 有限型时有限生成。

#theorem[仿射希尔伯特概形][
  存在闭浸入 $"Hilb"^k_(S/R) arrow.r.hook G_R(k, S)$，其 $A$-点自然同构于 $T$ 中满足如下条件的理想 $I$：$T / I$ 是有限生成射影 $A$-模，且在每个素理想处秩为 $k$。该概形对 $S$ 无条件分离；当 $S$ 作为 $R$-模有限生成时它是固有的。
]

这是把律位在 Grassmannian 的仿射开上粘成理想层得到的。在极端秩处，$"Hilb"^0_(S/R) tilde.eq "Spec" R$，而 $"Hilb"^1_(S/R) tilde.eq "Spec" S$，其 $A$-点即 $R$-代数同态 $S -> A$；但闭浸入一般并不满，例如 $bb(Z)[X]$ 中由取一次项系数的映射之核给出的秩 1 点不在律位上。

设 $I$ 为有限指标集。Siegel 上半空间 $frak(S)_I$ 由虚部逐项正定的复对称 $I times I$ 矩阵 $tau$ 组成。它对锥组合、实对称平移与实合同封闭，其中每个 $tau$ 都可逆，且 Weyl 反演 $tau mapsto -tau^(-1)$ 是对合。

#theorem[Siegel 上半空间与权一周期域][
  $frak(S)_I$ 与标准权一周期域典范等价。矩阵 $tau$ 给出 $bb(Z)^I plus bb(Z)^I$ 上的有效纯权一 Hodge 结构，其 $F^1$ 为 $lr(\{ (tau v, v) | v in bb(C)^I \})$，并被标准辛 Riemann 形式极化；反之，周期域的点 $D$ 给出归一化 Riemann 周期矩阵 $tau(D) in frak(S)_I$。
]

一般地，设 $V$ 带纯 Hodge 结构与极化 $P$。极化形式的无穷小等距构成复 Lie 代数 $frak(g)_bb(C)$，它是权零内部 Hom 结构的纯子结构，并按双次数 $(r, -r)$ 直和分解。Griffiths 水平切空间 $frak(g)^(-1, 1)$ 同构于 $frak(g)_bb(C) inter F^(-1)$ 模去 $frak(g)_bb(C) inter F^0$ 的商；算术等距群作用于周期域，任一点的稳定子有限。

#theorem[水平交换子刚性][
  对任意水平无穷小等距 $xi$，若 $[xi, overline(xi)] = 0$ 则 $xi = 0$。此外，若 $u$ 位于使 $F^(p+1) = 0$ 的 Hodge 分量 $V^(p, -p)$ 中，则 $h_P([xi, overline(xi)] u, u) <= 0$。
]

关键恒等式把 $h_P([xi, overline(xi)] u, u)$ 写成 $h_P(overline(xi) u, overline(xi) u) - h_P(xi u, xi u)$，而水平元与 Weil 算子反交换，于是正定性与顶步分量上滤波的消失给出结论。水平且两两交换的子空间称为无穷小 Hodge 结构变分，权一标准结构上由一个水平元张成的一维子空间是非平凡的例子。

$I$ 上的半整数 theta 特征是模 2 的向量对 $(a, b)$，其奇偶性为 $e(a, b) = sum_i a_i b_i$；当 $g = abs(I) >= 1$ 时偶特征有 $2^(2g-1) + 2^(g-1)$ 个，比奇特征多 $2^g$ 个。Siegel 实坐标 $y_1 = (op("Im") tau)^(-1) y$、$x_1 = x - (op("Re") tau) y_1$ 满足 $x + i y = x_1 + tau y_1$。Moret–Bailly 权因子 $(op("det") op("Im") tau)^(1/4) op("exp")(-pi y^t (op("Im") tau)^(-1) y)$ 恒为正，在基点处化为标准高斯；它在 $y = 0$ 处对所有偶特征的平方之积等于 $(op("det") op("Im") tau)^(N/2)$，$N$ 为偶特征的个数。
