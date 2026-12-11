== Köthe 函数空间、有界下振荡与分布同构

#definition[Köthe 函数空间][设 $(Omega, Sigma, mu)$ 为测度空间。实 Banach 格 $X$ 称为 $(Omega, mu)$ 上的 Köthe 函数空间，若它带有线性嵌入 $X arrow.r.hook L^0(mu)$，$f |-> [f]$，且 $abs([f]) <= abs([g])$ 蕴含 $norm(f) <= norm(g)$；若常值类 $1$ 属于 $X$，则称 $X$ 为 Banach 函数空间。若 $X$ 中单调、范数有界且几乎处处收敛于 $g in L^0(mu)$ 的序列必有 $g in X$，则称 $X$ 具有 Fatou 性质。]

绝对可和级数满足 Riesz–Fischer 定理：若 $sum_(k in bb(N)) norm(f_k) < infinity$，则 $sum_(k in bb(N)) [f_k]$ 几乎处处绝对收敛，且 $[sum_(k in bb(N)) f_k] = sum_(k in bb(N)) [f_k]$ 几乎处处成立；特别地，范数收敛蕴含某个子列几乎处处收敛。其证明只需对部分和应用 $L^0(mu)$ 中的三角不等式与单调收敛。对 $1 <= p <= infinity$，$L^p(mu)$ 是具有等距 Fatou 性质的 Köthe 函数空间；$mu$ 有限时它是 Banach 函数空间，而 $L^1(bb(R))$ 不是，因为 $1$ 不可积。

设 $X$、$Y$ 为 Köthe 函数空间。乘子空间 $cal(M)(X, Y)$ 由所有 $h in L^0(mu)$ 组成，使逐点乘积 $h [f]$ 对每个 $f in X$ 都是 $Y$ 中某元素的像。

#theorem[乘子的自动连续性][从实 Banach 格到赋范实心格的每个正线性算子自动有界；特别地，$h in cal(M)(X, Y)$ 给出的乘法算子 $M_h : X -> Y$ 连续。若 $X$ 为 Banach 函数空间，则 $cal(M)(X, Y)$ 在算子范数下完备，且 $h |-> M_h$ 是线性等距。]

取 $Y = L^1(mu)$ 得伴随空间 $X'$。此时有 Köthe–Hölder 不等式 $integral abs(h [f]) dif mu <= norm(h) norm(f)$，且 $norm(h)$ 等于 $abs(integral h [f] dif mu)$ 在单位球上的上确界。

#theorem[Lorentz–Luxemburg 定理][设 $mu$ 有限，$X$ 为具有等距 Fatou 性质的 Banach 函数空间。则 $f |-> [f]$ 给出 $X$ 到 $X''$ 的线性等距同构，且 $norm(f) = sup_(norm(h) <= 1) integral abs(h [f]) dif mu$。]

#proof[压缩性来自 Köthe–Hölder 不等式；反向估计由单位球上的对偶公式与等距 Fatou 性质得到，满性随之而来。]

$cal(M)(X, X)$ 恒等距同构于 $L^infinity(mu)$；有限测度下 $L^p$ 到 $L^q$ 的乘子空间是 $L^r$，其中 $q^(-1) = p^(-1) + r^(-1)$，而在无原子情形中 $p < q$ 时该空间为零。

设 $E$ 为赋范空间。Köthe–Bochner 空间 $Z(mu, E)$ 由范数轮廓 $omega |-> norm(Phi(omega))$ 落入 $Z$ 的等价类组成；$E$ 完备时它完备而无需 $Z$ 的 Fatou 性质，$Z = L^p$ 时它等距同构于 $L^p(mu; E)$。代数张量积 $E times Z$ 上的范数 $Delta_Z$ 在基本张量上满足 $norm(x) norm(g)$ 的乘积公式，介于内射与投射张量范数之间；其完备化在可测简单函数稠密时等距同构于 $Z(mu, E)$。当 $E$ 为 Banach 格时，$Z(mu, E)$ 按逐点几乎处处序成为实心 Banach 格。

若 $X$ 中与 $f$ 范数等可测的函数都与 $f$ 等范数，则称 $X$ 重排不变；$L^p$ 空间均如此。在无原子或原子等质量的有限测度空间上，对 $f in X$ 与 $h in X'$ 有
$ integral abs(h [f]) dif mu <= integral_0^infinity f^*(t) h^*(t) dif t <= norm(h) norm(f) $，
其中 $f^*$ 为递减重排。概率空间中这给出连续嵌入 $L^infinity(mu) arrow.r.hook X arrow.r.hook L^1(mu)$，且 $norm(1) integral abs([f]) dif mu <= norm(f)$。

以下设 $f : bb(R) -> bb(R)$。它在有界区间 $I$ 上的下平均振荡为 $frac(integral_I f dif x, abs(I)) - op("ess inf")_I f$；BLO 半范数是它在 $I_0$ 的所有有界子区间上的上确界，局部可积且半范数有限时记 $f in "BLO"(I_0)$。该半范数对正仿射变换协变、次可加，且为零当且仅当 $f$ 几乎处处为常数。

#lemma[F. Riesz 上升日引理][设 $I$ 为非退化有界区间，$g$ 在 $I$ 上可积，且 $frac(integral_I g dif x, abs(I)) <= a$。则存在可数个两两不交的开子区间 $J subset I$，使 $g$ 在每个 $J$ 上的平均值等于 $a$，且在 $I without union.big_J J$ 上几乎处处有 $g <= a$。]

#theorem[Coifman–Rochberg 比较定理][在有界区间 $I_0$ 上，BMO 半范数不超过 BLO 半范数的两倍，故 $"BLO"(I_0) subset "BMO"(I_0)$；并且 $f$ 与 $-f$ 同属 BLO 当且仅当 $f$ 本性有界。]

例如 $x |-> -log x$ 属于 $"BLO"((0, 1))$，半范数为 $1$ 而它本性无界；$log x$ 不属于 $"BLO"((0, 1))$，但其 BMO 半范数不超过 $2$。反复应用上升日引理可得单侧 John–Nirenberg 衰减：集合 $lr(\{ x in I_0 | t < f(x) - op("ess inf")_(I_0) f \})$ 的测度随 $t$ 指数衰减；若 $alpha norm(f)_("BLO") < log 2$，则 $exp(alpha f)$ 在 $I_0$ 上指数可积。

最后考虑 $L^p$ 子空间之间的分布结构。线性映射 $T : X -> L^p(mu')$ 称为保分布的，若每个 $x in X$ 与 $T x$ 同分布。

#theorem[Cramér–Wold 定理与延拓][有限测度空间上，保分布的线性映射保持任意有限元组的联合分布；同分布关系在 $L^p$ 极限下稳定，且保分布同构可同时延拓到由子空间生成的 $sigma$-代数所对应的 $L^p$ 与 $L^2$ 空间上。]

若 $L^2$ 上的正交投影在 $L^p$ 上有界，则称其像为正交补子空间；这类子空间在保分布同构下保持，并在共轭指数之间具有对偶性。条件期望子空间是 $1$-正交补的，概率空间上的零均值超平面是 $2$-正交补的。对取值于 $\{-1, 0, 1\}$ 的函数有 Rosenthal 三值对偶 $norm(f)_p norm(f)_q = norm(f)_2^2$。沿保分布嵌入压缩算子即得正交因子，其误差与精确形式对恒等算子之差及复合封闭。
