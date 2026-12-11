== Vilenkin 群上的调和分析

#definition[Vilenkin 群与区间][
设 $m = (m_k)_(k in bb(N))$ 为一列整数且 $m_k >= 2$，并令
$ G_m = product_(k in bb(N)) bb(Z)_(m_k) $，
其中 $bb(Z)_(m_k)$ 是模 $m_k$ 的剩余类群；$G_m$ 取乘积拓扑与逐坐标加法。混合进制的位值由 $M_0 = 1$、$M_(k+1) = m_k M_k$ 给出，$n$ 的第 $k$ 位数字为 $n_k = floor(n / M_k) - m_k floor(n / M_(k+1))$。$G_m$ 上赋以归一化 Haar 概率测度 $mu$，即各坐标上均匀计数测度的乘积。对 $x in G_m$，$n$ 阶区间 $I_n(x)$ 是由前 $n$ 个坐标与 $x$ 相同的元素组成的集合，并记 $I_n = I_n(0)$。
]

这些区间既开又闭，构成 $G_m$ 的拓扑基，且 $mu(I_n(x)) = M_n^(-1)$、$I_n(x) = x + I_n$。余集 $G_m without I_M$ 分解为互不相交的壳层 $I_t without I_(t+1)$，每个壳层又可按两个坐标同时跳变或单个坐标跳变进一步细分；这一分解是后面尾估计的基础。

#theorem[特征系与条件期望][
设 $r_k(x) = exp(2 pi upright("i") x_k / m_k)$，$psi_n = product_k r_k^(n_k)$。则 $(psi_n)_(n in bb(N))$ 是 $L^2(G_m, mu)$ 的标准正交基。对可积函数 $f$，其关于由 $n$ 阶区间生成的 $sigma$-代数的条件期望几乎处处等于区间平均 $M_n integral_(I_n(x)) f dif mu$，也等于第 $M_n$ 阶 Fourier 部分和 $S_(M_n) f(x)$；因而 $(S_(M_n) f)_(n in bb(N))$ 构成鞅。
]

#proof[
特征的正交性由各坐标上单位根的正交关系逐坐标积分得到；只依赖有限个坐标的函数在 $L^2$ 中稠密，故特征系完备。条件期望的等式则由 $psi_i$（$i < M_n$）在 $n$ 阶区间上取常值、且这些特征张成该 $sigma$-代数上可测函数的 $L^2$ 闭包推出。
]

#theorem[Fejér 核的一致可积性][
设 $D_n = sum_(k < n) psi_k$，$K_n = (1/n) sum_(k < n) D_k$，并令 $sigma_n f = f * K_n$。若 $m_k <= B$ 对所有 $k$ 成立，则存在只依赖 $B$ 的常数 $C$，使 $integral_(G_m) norm(K_n) dif mu <= C$ 对一切 $n$ 成立；特别地，$sigma_n$ 在 $L^infinity(G_m)$ 与 $L^1(G_m)$ 上一致有界。
]

#proof[
把 $n K_n$ 按 $n$ 的混合进制展开分块，每一块由某个 $K_(M_A)$ 控制。在 $I_A$ 上 $K_(M_A)$ 取常值，在壳层 $I_t without I_(t+1)$ 上由 Gát 公式显式给出；结合 $x_t != 0$ 时 $norm(1 - r_t(x)) >= 4 / B$ 的弦长下界逐层积分，即得只依赖 $B$ 的界。
]

#theorem[Lebesgue 常数][
令 $L_n = integral_(G_m) norm(D_n) dif mu $。则 $L_(M_k) = 1$，$n >= 1$ 时 $L_n >= 1$，并且存在绝对常数 $C$ 与 $c > 0$，使 $L_n <= C log n$（$n >= 2$）以及 $c log n <= (1/n) sum_(k=1)^n L_k <= C log n$。
]

#proof[
把柱面上的积分化为一维循环 Dirichlet 核在 $bb(Z)_(m_j)$ 上的平均，再用单位根的几何和估计得上界；下界则来自对两个坐标同时跳变的壳层的估计。
]

在 Walsh–Paley 情形 $m_k = 2$ 有更精确的刻画：若 $V(n)$ 是 $n$ 的二进制展开中的数位变差，则 $V(n) / 4 <= L_n <= V(n)$，且 $(sum_(k=1)^n V(k)) / (n log n) -> 1 / (2 log 2)$。

对关于上述 $sigma$-代数序列的鞅 $f = (f_n)_(n in bb(N))$，令 $f^*(x) = sup_n norm(f_n(x))$，并定义 $norm(f)_(H_p) = (integral_(G_m) (f^*)^p dif mu)^(1/p)$；使此量有限的鞅构成鞅 Hardy 空间 $H_p(G_m)$。可积函数 $a$ 称为 $p$-原子，若它支集含于某个 Vilenkin 区间 $I$、在 $I$ 上积分为零且 $norm(a)_infinity <= mu(I)^(-1/p)$；常数函数 $1$ 也列为原子。

#theorem[原子分解][
设 $2 <= m_k <= B$，$0 < p <= 1$。则 $f in H_p(G_m)$ 当且仅当存在 $p$-原子 $a_j$ 与系数 $mu_j$，使 $f$ 由级数 $sum_j mu_j a_j$ 的区间平均鞅给出，且 $sum_j norm(mu_j)^p < infinity$；此时该系数和的 $p$ 次根与 $norm(f)_(H_p)$ 以只依赖 $p$ 与 $B$ 的常数相互控制。若 $f$ 取实值，则原子可以取为实值函数。
]

#proof[
充分性由单个原子的极大函数估计与 $p <= 1$ 时的次可加性得到。必要性用停时 $nu_k(x) = inf lr(\{ n : exists y in I_n(x), norm(S_(M_(n+1)) f(y)) > 2^k \})$ 逐层截断，把每一层写成有限个柱面常值函数的组合，再把它们分解为原子；$m_k$ 的有界性保证常数一致。
]

由此得到 Weisz 的判别法：若 $sigma$-次线性算子 $T$ 在 $L^2$ 上有界，在原子的支集上满足点态控制，在支集外满足适当的尾估计，则 $T$ 从 $H_p(G_m)$ 到 $L_p(G_m)$ 有界。

#corollary[极大 Fejér 算子的弱型估计][
设 $2 <= m_k <= B$，$sigma^* f = sup_(n >= 1) norm(sigma_n f)$。则存在只依赖 $B$ 的常数 $C$，使对任意 $f in H_(1/2)(G_m)$ 与 $t > 0$ 有
$ t^(1/2) mu(lr(\{ x in G_m : sigma^* f(x) > t \})) <= C norm(f)_(H_(1/2)) $。
]

#proof[
先对单个原子利用壳层分解与核的离原点估计得到一致的尾估计，再用原子分解与 $sigma$-次线性性求和。
]

二维乘积群 $G_m times G_m$ 可逐坐标等同于底数为 $m_k^2$ 的 Vilenkin 群，方形柱面随之成为一维区间，因此上述理论有乘积版本：$norm(f)_(H_1) = integral sup_k norm(S_(M_k, M_k) f) dif mu_2$，且 $H_p(G_m times G_m)$ 具有带一致常数的原子分解。
