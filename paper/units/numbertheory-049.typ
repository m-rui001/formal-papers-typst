== 模一均匀分布与代数点的极限分布

设 $(m_i)_(i >= 0)$ 为满足 $m_i >= 2$ 的整数序列，记 $B_n = product_(i=0)^(n-1) m_i$。对满足 $0 <= d_j < m_j$ 的数字序列，康托尔级数 $sum_(j >= 0) frac(d_j, B_(j+1))$ 收敛且不超过 $1$，取最大数字时其和为 $1$。每个 $alpha in [0, 1]$ 都等于其标准数字的康托尔级数，且当 $alpha < 1$ 时这一展开在 $d_j < m_j - 1$ 无穷多次的展开中唯一。深度 $n$ 的柱区间 $[frac(j, B_n), frac(j+1, B_n))$（$0 <= j < B_n$）划分 $[0, 1)$，其下标与长度 $n$ 的混合进位数字前缀一一对应。

对实数 $theta$ 记 $norm(theta) = op("min")(\{theta\}, 1 - \{theta\})$ 为到最近整数的距离，并令 $e(theta) = exp(2 pi upright(i) theta)$；弦长恒等式 $abs(e(theta) - 1) = 2 sin(pi norm(theta))$ 给出 $abs(e(alpha) - e(beta)) <= 2 pi norm(alpha - beta)$。

#definition[模一均匀分布与良好分布][
设 $s : bb(N) -> bb(R)$。若对任意 $0 <= a < b <= 1$，
$ lim_(N -> infinity) frac(op("card") lr(\{ n | 1 <= n <= N, a <= \{s_n\} < b \}), N) = b - a, $
则称 $s$ 模一均匀分布。若把左端的计数换成平移子列 $n mapsto s_(n+m)$ 的相应比例，并要求其关于 $m$ 的上确界趋于 $0$，则称 $s$ 模一良好分布。
]

均匀分布在自然密度为零的指标集上改变取值、或作渐近模整数扰动（即 $norm(t_n - s_n) -> 0$）时保持不变。在二进块 $\{2^k + 1, dots, 2^k + k\}$ 上取 $0$、其余处取 $n sqrt(2)$ 的序列均匀分布却不良好分布。

#theorem[Weyl 判据与 Petersen 判据][
序列 $s$ 模一均匀分布当且仅当对每个整数 $h >= 1$，
$ lim_(N -> infinity) frac(1, N) sum_(n=1)^N e(h s_n) = 0. $
它模一良好分布当且仅当对每个 $h >= 1$，
$ lim_(N -> infinity) op("sup")_(m >= 0) abs(frac(1, N) sum_(n=1)^N e(h s_(n+m))) = 0. $
]
#proof[以有限个特征函数的线性组合逼近区间的示性函数，再用连续周期函数逼近；一致性部分对平移量取上确界后重复同一逼近.]

判据中的特征函数可换成连续 $1$-周期函数或 $[0, 1]$ 上的 Riemann 可积函数。均匀分布使每个单点的访问频率为 $0$，并使有限个区间的并的访问集具有等于其 Lebesgue 测度的自然密度；这不能推广到仅为有界 Lebesgue 可积的函数。

#theorem[Weyl–Lawton 定理][
设 $P(X) = sum_(l=0)^d alpha_l X^l in bb(R)[X]$。序列 $n mapsto P(n)$ 模一均匀分布（等价地，良好分布）当且仅当存在 $1 <= l <= d$ 使 $alpha_l$ 为无理数。特别地，$n mapsto n alpha + beta$ 良好分布当且仅当 $alpha$ 无理。
]
#proof[由 Weyl 判据与 van der Corput 差分不等式对次数归纳：差分 $P(n + r) - P(n)$ 的次数降低，而无理系数不会在差分中消失.]

二次情形有对一次项与常数项一致的定量版本：$op("sup")_(b, c in bb(R)) abs(frac(1, m) sum_(j=1)^m e(a j^2 + b j + c)) -> 0$ 当且仅当 $a$ 无理。多维情形中，$s : bb(N) -> bb(R)^k$ 模一均匀分布当且仅当对每个非零 $h in bb(Z)^k$ 有 $frac(1, N) sum_(n=1)^N e(chevron.l h, s_n chevron.r) -> 0$；多维 Kronecker–Weyl 定理断言 $n mapsto n theta + eta$ 均匀分布当且仅当 $1, theta_1, dots, theta_k$ 在 $bb(Q)$ 上线性无关，多项式轨道稠密当且仅当每个非平凡整系数组合含次数不低于 $1$ 的无理系数。

以调和权重 $frac(1, n)$ 代替均匀权重得到对数密度，对数均匀分布同样有 Weyl 判据，并等价于对数 Benford 性质。Buck 测度密度则用有限个算术级进的覆盖来定义，模数为 $d$ 的算术级进的密度为 $frac(1, d)$；满足 $d^*(A) + d^*(A^c) = 1$ 的集合是 Buck 可测的，其 Buck 密度等于自然密度，Buck 均匀分布蕴含 Weyl 意义下的均匀分布。
对 $a : bb(N) -> bb(R)$ 与 $s >= 0$，令
$ R_N(s; a) = frac(1, N) op("card") lr(\{ (m, n) | 1 <= m != n <= N, norm(a_n - a_m) <= frac(s, N) \}). $
若对每个 $s >= 0$ 有 $R_N(s; a) -> 2 s$，则称 $a$ 具有泊松型对相关；把 $norm(a_n - a_m)$ 换成 $norm(a_n - a_m - gamma)$ 得到带偏移 $gamma$ 的非齐次版本，它在 $gamma = 0$ 时与齐次版本一致，对 $gamma$ 以 $1$ 为周期且关于 $gamma mapsto -gamma$ 对称。若对几乎处处的 $alpha$，序列 $n mapsto alpha a_n$ 具有泊松型对相关，则称 $a$ 是度量泊松的。

#theorem[光滑检验函数判据与度量方差判据][
对 $g in C_c(bb(R))$ 令 $R_N(g; a) = frac(1, N) sum_(1 <= m != n <= N) sum_(l in bb(Z)) g(N (a_n - a_m + l))$。则 $a$ 具有泊松型对相关当且仅当对每个这样的 $g$ 有 $R_N(g; a) -> integral_(-infinity)^infinity g(u) dif u$。若对每个紧区间 $[a_0, b_0] subset.eq (0, infinity)$ 与每个实值偶光滑紧支函数 $g$，$R_N(g; alpha a) - integral g$ 的 $L^2$ 范数平方被 $C N^(-delta) (log(2 N))^p$（$delta > 0$）控制，则 $a$ 是度量泊松的。
]
#proof[用积分与 $2 s$ 相近的偶光滑函数从上下两侧夹逼 $[-s, s]$ 的示性函数，并沿稠密子列插值；度量部分用二阶矩方法.]

正规数与几何序列相接：若 $x$ 在底 $m$ 下正规，则 $k mapsto m^k x$ 模一均匀分布，反之该序列的均匀分布蕴含 $x$ 的简单正规性。

#theorem[Borel 正规数定理][
对每个整数底 $m > 1$，Lebesgue 几乎处处的实数在底 $m$ 下正规。更强地，若 $bb(R)$ 上的 Borel 概率测度 $mu$ 的 Fourier 变换满足 $norm(hat(mu)(u)) <= C abs(u)^(-sigma)$（$sigma > 0$，$abs(u) >= 1$），则 $mu$-几乎处处的实数是绝对正规的，且对每个整数 $r >= 2$，序列 $n mapsto r^n z$ 模一均匀分布。
]
#proof[对独立的均匀数字序列应用逐点遍历定理，再经贪心数字映射推回到 $[0, 1)$ 上的 Lebesgue 测度；Fourier 衰减情形由二阶矩判据给出.]

度量情形的另一侧面是二阶矩判据：若对每个 $h >= 1$ 有 $sum_(N >= 1) frac(1, N) integral_Omega abs(frac(1, N) sum_(n=1)^N e(h x_n(omega)))^2 dif mu < infinity$，则对 $mu$-几乎处处的 $omega$ 序列 $x(omega)$ 模一均匀分布；由此得到 Koksma 定理，即当 $alpha > 1$ 时 $n mapsto zeta alpha^n$ 对几乎处处的 $zeta$ 均匀分布。Mendès France 谱由使 $n mapsto s_n - n theta$ 不均匀分布的无理数 $theta in (0, 1)$ 组成，总是 Lebesgue 零测集，并在平移与渐近扰动下不变。

#theorem[Bilu 定理][
设 $(xi_n)$ 是 $(bb(C)^times)^iota$ 中的严格序列：每个 $xi_(n,i)$ 是非零代数数，且对每个非零 $a in bb(Z)^iota$，等式 $product_(i in iota) xi_(n,i)^(a_i) = 1$ 只对有限多个 $n$ 成立。若 $xi_n$ 的对数高度趋于 $0$，则对每个连续可观测量 $phi$，
$ lim_(n -> infinity) frac(1, op("card") G_n) sum_(z in G_n) phi(z) = integral_(bb(T)^iota) phi(e(theta)) dif theta, $
其中 $G_n$ 是 $xi_n$ 在 $bb(Q)$ 上的 Galois 轨道，$bb(T) = bb(R) / bb(Z)$，右端是单位多圆周上的 Haar 平均。
]
#proof[一维情形结合 Mahler 高度界、判别式界与 Jensen 圆周势公式，用三角多项式逼近；一般情形经 Laurent 单项式投影归结为一维.]

一维中，次数趋于无穷的非零代数数序列自动严格；幂对 $(alpha_n, alpha_n^(d_n))$ 在 $alpha_n$ 不是单位根且 $d_n -> infinity$ 时亦然。两个假设都是尖锐的；一维定量版本给出误差的显式界。
