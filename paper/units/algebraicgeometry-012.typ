== 特殊酉群的 Weyl 室、乘法 Horn 问题与几何局部性质

设 $n$ 为自然数，$"SU"(n)$ 为 $n$ 阶特殊酉群。

#definition[基本 Weyl 室][
基本 Weyl 室 $Delta(n) subset.eq bb(R)^n$ 由满足下列条件的实 $n$ 元组 $alpha$ 组成：$alpha$ 关于下标单调不增；对任意 $i, j$ 有 $alpha_i - alpha_j <= 1$；且 $sum_i alpha_i = 0$。
]

$Delta(n)$ 是凸的紧集，其中每个坐标满足 $abs(alpha_i) <= (n-1)/n < 1$，而对任意下标子集 $I$ 有 $n sum_(k in I) alpha_k <= abs(I)(n - abs(I))$。对迹为零的 $alpha$，令
$ D(alpha) = "diag"(e^(2 pi i alpha_0), dots, e^(2 pi i alpha_(n-1))) in "SU"(n). $
当 $n = 2$ 时，$theta mapsto (theta/(2 pi), -theta/(2 pi))$ 给出 $[0, pi]$ 与 $Delta(2)$ 之间的同胚。对偶向量 $alpha^*_i = -alpha_(n-1-i)$ 仍属于 $Delta(n)$，且 $D(alpha)$ 的逆与 $D(alpha^*)$ 共轭。

#theorem[共轭分类][
每个 $A in "SU"(n)$ 都与某个 $D(alpha)$（$alpha in Delta(n)$）在 $"SU"(n)$ 中共轭，且这样的 $alpha$ 唯一。因此 $Delta(n)$ 与 $"SU"(n)$ 的共轭类集合之间有典范双射。
]
#proof[
酉矩阵可酉对角化；调整各特征值的整数相位并重新排列，即得单调不增、迹为零的 $alpha$，而对这样的 $alpha$，两两坐标差不超过 $1$ 等价于 $alpha_0 - alpha_(n-1) <= 1$。唯一性来自 $e^(2 pi i t) = 1$ 仅当 $t in bb(Z)$，以及 $Delta(n)$ 内坐标差的界。
]

设 $R$ 为交换环。Siebert–Tian 小量子 Schubert 环 $cal(Q)cal(S)_(k,m)(R)$ 是 $k$ 个变量的对称多项式环 $Lambda_k(R[q])$ 对理想
$ (h_d : m < d < k+m) + (h_(k+m) - (-1)^(k-1) q) $
的商，Schubert 类 $sigma^q_mu$ 是 Schur 函数的像。当 $k, m > 0$ 时有 Wronski 周期性 $sigma^q_(k+m+d) = (-1)^(k-1) q sigma^q_d$（$d >= -(k-1)$）及其迭代形式，量子 Giambelli 公式把 $sigma^q_mu$ 写成特殊类的行列式。令 $q = 0$ 的经典特化是满射，其核是由 $q$ 生成的主理想，故商环同构于经典 Schubert 环；$sigma^q_lambda$（$lambda$ 取遍 $k times m$ 矩形内的图形）构成自由 $R[q]$-模基，秩为 $binom(k+m, k)$。

$"Gr"(r, n)$ 上的亏格零 Gromov–Witten 不变量 $lr(chevron.l sigma_(I_0), dots, sigma_(I_(s-1)) chevron.r)_d$ 是量子 Schubert 基下展开式的 $q^d$ 系数，它关于插入对称，且除非 $sum_j abs(lambda(I_j)) = r(n-r) + n d$ 否则为零。对 $alpha in (bb(R)^n)^s$，量子 Horn 条件是：对所有 $0 < r < n$、所有次数 $d$ 与所有 $r$ 元子集族 $(I_j)$，只要相应的不变量等于 $1$，就有由各 $alpha_j$ 在 $I_j$ 上的坐标之和给出的一个线性不等式。由余维数选择规则，这些不等式中只需检查 $d <= s r (n-r)$ 的有限多个次数。乘法 Horn 轨迹 $cal(H)(n,s) subset.eq Delta(n)^s$ 由可实现性刻画：存在 $A_0, dots, A_(s-1) in "SU"(n)$，每个 $A_j$ 属于 $alpha_j$ 对应的共轭类，且 $A_0 A_1 dots A_(s-1) = 1$。它是含零元组的紧集。

#theorem[乘法 Horn 定理][
假设 Agnihotri–Woodward 乘法 Horn 性质成立，则 $alpha in cal(H)(n,s)$ 当且仅当 $alpha$ 满足量子 Horn 条件；特别地，$cal(H)(n,s)$ 是凸集。
]

当 $n <= 1$、$s = 0$ 或 $s = 1$ 时该性质无条件成立；秩 $2$ 的中心三元组表明正次数的量子不等式不可省略。

设 $lr(chevron.l thin, thin chevron.r) : M times Lambda -> k$ 为取值于全序交换环的权配对。对非空有限支集 $S subset.eq M$，Hilbert–Mumford 极小权为 $mu(S, lambda) = min_(m in S) lr(chevron.l m, lambda chevron.r)$；$S$ 称为配对半稳定的，若对所有 $lambda$ 有 $mu(S, lambda) <= 0$，稳定、严格半稳定与不稳定的变体照此给出。Mumford 极大权在每个凸子集上是凸函数。若非负权 $w$ 在 $S$ 上满足 $sum_m w(m) lr(chevron.l m, lambda chevron.r) = 0$（对所有 $lambda$）且 $sum_m w(m) > 0$，则 $S$ 半稳定；处处严格为正的权与相应的严格条件给出稳定性。对 $"SL"_2$ 的对角一参数子群，权配对为 $lr(chevron.l j, r chevron.r)_d = (d - 2j) r$，$d$ 次二元形式的单项式支集半稳定当且仅当它含有下标 $j_-, j_+$ 使 $2 j_- <= d <= 2 j_+$；例如 $X_0^2 + X_1^2$ 稳定，$X_0 X_1$ 严格半稳定，$X_0^2$ 不稳定。

设 $k$ 为交换环，$A$ 为交换 $k$-代数，$Omega_(A slash k)$ 为 Kähler 微分模。存在唯一的 $k$-线性外微分 $d : Omega_(A slash k) -> and.big^2_A Omega_(A slash k)$，满足 $d(a omega) = (upright(d) a) and omega + a thin d omega$。对导子 $v, w$ 的双向量收缩满足 Cartan–Palais 对偶
$ lr(chevron.l d omega, v and w chevron.r) = v(lr(chevron.l omega, w chevron.r)) - w(lr(chevron.l omega, v chevron.r)) - lr(chevron.l omega, [v, w] chevron.r). $
若 $F$ 是导子模的 $A$-子模，则被 $F$ 中每个导子零化的 $1$-形式构成余法向子模 $N_F^*$，由它生成的二次外理想被 $F$ 中任意两个导子的收缩零化。

设 $R$ 为交换环。交换 $R$-代数 $A$ 称为几何连通的（相应地几何不可约、几何约化），若对 $R$ 上每个域 $K$，$K times.o_R A$ 的素谱连通（相应地不可约、约化）。这些代数条件与相应概形态射的几何性质等价，并对局部化与多项式扩张封闭；几何连通性对张量积与单射同态下降。

#theorem[几何性质的域扩张判据][
设 $k$ 为域，$f : X -> "Spec" k$ 为概形态射。在适当的无有限性或约化假设下：$f$ 几何连通，当且仅当在 $k^("alg")$、$k^("sep")$ 或某个可分闭扩张 $Omega$ 上基变换后连通；几何不可约有同样的三种判据；$f$ 几何约化，当且仅当在 $k^("alg")$、某个代数闭扩张 $Omega$、$k$ 的完美闭包或每个有限纯不可分扩张上基变换后约化；几何整可由 $k^("alg")$ 上的整性或 $k^("sep")$ 上的不可约性与约化性刻画。特别地，完美域上几何约化等价于约化，代数闭域上几何整等价于整。
]

纯不可分扩张诱导的谱态射是泛同胚，故基变换保持连通分支与不可约分支。在域上，几何约化（相应地几何连通、几何整）概形与约化（连通、整）概形的纤维积仍是约化（连通、整）的，无需 Noetherian 或有限性假设。

环的性质 $Q$ 称为仿射局部的，若它对同构封闭、对主局部化保持，并沿生成单位理想的有限集的主开覆盖下降；主局部化闭包算子是到仿射局部性质的幂等左伴随。

#theorem[仿射交流定理][
环的仿射局部性质与概形的 Zariski 局部性质之间有保序同构：正向把 $Q$ 送到“$X$ 的每个仿射开子概形的坐标代数满足 $Q$”，反向把 $P$ 送到 $R mapsto P("Spec" R)$。
]

若 $L$ 对同构封闭，则“$R$ 在每个素理想处的局部化满足 $L$”是仿射局部的，而“$X$ 的每个茎满足 $L$”是 Zariski 局部的，二者经上述对应互为对应。由此得到约化、局部 Noetherian、局部 Artin、正规、正则与 Cohen–Macaulay 概形分别对应约化环、Noetherian 环、Artin 环、正规环、正则环与 Cohen–Macaulay 环。
