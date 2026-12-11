== 渐近记号、渐近展开与积分的渐近分析

设 $bb(K)$ 为赋范域，$E$ 为 $bb(K)$ 上的半赋范向量空间，$l$ 为集合 $alpha$ 上的滤子。沿用 $f = o_l(g)$ 与 $f = O_l(g)$ 的记号。Hardy–Littlewood 的振荡记号刻画频繁出现的下界：若存在 $c > 0$ 使 $c norm(g(x)) < f(x)$ 沿 $l$ 频繁成立，记作 $Omega_(plus)$；把 $f$ 换成 $-f$ 得到 $Omega_(minus)$，二者同时成立记作 $Omega_(plus.minus)$。正振荡排除 $f = o_l(g)$，双侧振荡则迫使符号沿 $l$ 频繁变号，例如 $sin x$ 沿 $x -> +infinity$ 相对常数 $1$ 作双侧振荡。Vinogradov 的两个下界关系分别定义为 $g = O_l(f)$ 与 $g = o_l(f)$。

#definition[渐近尺度与 Poincaré 展开][设 $phi_k : alpha -> bb(K)$。若对每个 $k$ 有 $phi_(k+1) = o_l(phi_k)$，则称 $(phi_k)$ 为沿 $l$ 的渐近尺度。称 $f : alpha -> E$ 沿 $(phi_k)$ 有 Poincaré 展开 $f approx sum_k phi_k c_k$，其中 $c_k in E$，若对每个 $N$ 都有
$ f(x) - sum_(k < N) phi_k(x) c_k = O_l(phi_N) . $
]

渐近尺度在滤子加细与沿趋于 $l$ 的映射拉回下保持不变，且由 $m < n$ 可得 $phi_n = o_l(phi_m)$。幂尺度 $x^k$（$x -> 0$）、$x^(-k)$ 与 $x^(-(alpha + k))$（$x -> +infinity$）以及分数幂 $t^(alpha + beta k)$（$beta > 0$）都是典型例子。

#theorem[Poincaré 展开的唯一性与代数运算][设 $(phi_k)$ 为渐近尺度，$l$ 非平凡，且每个 $phi_k$ 沿 $l$ 最终非零。则展开系数唯一；两个函数有相同的展开，当且仅当其差对每个 $n$ 都是 $o_l(phi_n)$。展开对有限和线性、沿幂尺度 $phi_k = psi^k$（$psi = o_l(1)$）的 Cauchy 乘法、整数次幂以及与形式幂级数的复合封闭。若 $u = sum_k c_k psi^k$ 满足 $c_0 = 0$ 且 $c_1 != 0$，则 $psi$ 本身可展为 $u$ 的幂级数，其首项为
$ psi = c_1^(-1) u - frac(c_2, c_1^3) u^2 + O(u^3) . $
]
#proof[系数唯一性由逐项提取得到：第 $N$ 个系数是 $phi_N^(-1) (f - sum_(k < N) phi_k c_k)$ 的极限。乘法、复合与反演都是把形式幂级数的相应运算搬到渐近尺度上，再由余项的阶逐项验证。]

特别地，$y mapsto (1 + y)^(-1)$ 与 $y mapsto log(1 + y)$ 在 $0$ 处分别有系数为 $(-1)^k$ 与 $(-1)^(k - 1) / k$ 的展开；$x mapsto (1 - x^(-1))^(-1)$ 沿 $x^(-k)$ 的展开就是几何级数。

#theorem[Watson 引理与 Laplace 方法][设 $E$ 为实 Banach 空间，$sigma_0 > 0$，函数 $t mapsto e^(-sigma_0 t) f(t)$ 在 $(0, infinity)$ 上可积，且 $f$ 在 $0^+$ 沿分数幂尺度 $t^(alpha + beta k)$（$beta > 0$）有展开 $f(t) approx sum_k a_k t^(alpha + beta k)$。则 Laplace 积分 $integral_0^infinity e^(-lambda t) f(t) dif t$ 在 $lambda -> +infinity$ 时有同阶的展开，其第 $k$ 项为 $a_k Gamma(alpha + beta k + 1) lambda^(-alpha - beta k - 1)$。若相位 $phi$ 在集合 $S$ 上满足 $phi >= phi_0 + eta$，$eta > 0$，则对任意 $gamma$ 有 $e^(lambda phi_0) integral_S e^(-lambda phi(x)) g(x) dif x = o(lambda^(-gamma))$。对在端点或内部取非退化极小的相位，相应积分的主项由极小点处的相位导数与振幅值给出。
]
#proof[把积分按 $t$ 的大小截断：小 $t$ 部分用 $f$ 的展开逐项积分，大 $t$ 部分由指数衰减控制；相位远离极小值的区域由尾局部化估计排除。]

缓变函数是另一条主线。Borel 可测函数 $L$ 在 $+infinity$ 处缓变，是指对每个 $lambda > 0$ 有 $L(lambda x) / L(x) -> 1$。它在每个二进块 $[2^k, 2^(k+1))$ 上与 $L(2^k)$ 之比一致趋于 $1$，由此得到块上的两侧估计以及几何级数与尾和的收敛性；指数函数则给出反例。

#theorem[Karamata 表示定理与积分定理][Borel 可测的 $L$ 在 $+infinity$ 处缓变，当且仅当存在 $x_0 > 0$、可测且最终有界的 $epsilon$、$epsilon(t) -> 0$ 以及 $c(x) -> c_0 > 0$，使
$ L(x) = c(x) exp(integral_(x_0)^x frac(epsilon(t), t) dif t) quad (x >= x_0) . $
此外，若 $alpha > -1$，则 $integral_(x_0)^x t^alpha L(t) dif t tilde.eq frac(x^(alpha + 1) L(x), alpha + 1)$；若 $alpha < -1$，则 $integral_x^infinity t^alpha L(t) dif t tilde.eq frac(x^(alpha + 1) L(x), -alpha - 1)$；若 $beta > -1$，则 $sum_(k = 1)^n k^beta L(k) tilde.eq frac(n^(beta + 1) L(n), beta + 1)$。
]
#proof[充分性由表示式直接积分得到；必要性取 $g(u) = log L(e^u)$ 并在对数坐标下作单位区间平均。积分定理把积分按 $t = x u$ 换元，再用缓变函数的一致收敛定理与 Potter 界控制两端。]

这些结论在 $0^+$ 处有对应版本，并由此推出渐近逆函数的正则变化、单调密度定理，以及 de Haan 类在 $0^+$ 处的 Laplace–Stieltjes 余项定理；Abel 方向与单边 Tauberian 方向分别给出 Laplace 变换亏损与幂级数部分和的渐近。广义 L'Hôpital 比值不等式则用 $f' / g'$ 的下极限与上极限夹住 $f / g$ 的相应极限。

#proposition[Euler–Maclaurin 求和][记 $tilde(B)_n(x) = B_n(lr(\{ x \}))$ 为周期 Bernoulli 函数。则 $tilde(B)_n$ 在 $n >= 2$ 时连续，在每个开单位区间上满足 $tilde(B)_(n+1)' = (n + 1) tilde(B)_n$，且 $integral_k^(k + 1) tilde(B)_n = 0$；此外 $abs(tilde(B)_1) <= 1 / 2$，$integral_k^(k + 1) abs(tilde(B)_1) = 1 / 4$。设 $a, b in bb(Z)$，$a <= b$，$f$ 在 $[a, b]$ 上连续、在 $(a, b)$ 上可微且 $f'$ 在 $[a, b]$ 上可积，则有一阶 Euler–Maclaurin 公式；若 $f$ 光滑到相应阶，则有带周期 Bernoulli 积分余项的任意阶公式。在一阶情形下，若 $abs(f') <= M_1$，则梯形和的误差不超过 $frac(b - a, 4) M_1$。
]
#proof[由连续积分形式的 Abel 分部求和逐阶迭代得到，余项由周期 Bernoulli 函数的逐点界控制；端点处导数可积地爆破的函数同样适用。]

#corollary[高斯型积分、格点求和与振荡积分][设 $A$ 为 $d$ 阶实对称正定矩阵，则
$ integral_(bb(R)^d) e^(-frac(1, 2) x^T A x) dif x = frac((2 pi)^(d / 2), sqrt(op("det") A)) . $
设 $S_n$ 为 $bb(Z)^d$ 中使 $k / n$ 落在以 $c$ 为中心、半径 $R_n$ 的 $ell^infinity$ 盒内的格点，若 $R_n -> 0$ 且 $sqrt(n) R_n -> infinity$，则 $n^(-d) sum_(k in S_n) e^(-frac(1, 2) (k / n)^T A (k / n))$ 收敛到上述高斯积分；被加项在盒内与高斯型函数一致时，格点和的渐近也由同一积分给出。设 $psi$ 为 $C^5$ 相位，$psi'(0) = 0$，在 $[u_-, u_+]$（$u_- < 0 < u_+$）上有 $0 < kappa_0 <= psi'' <= kappa$，$g$ 为 $C^3$ 振幅，则存在显式常数 $C$ 使 $integral_(u_-)^(u_+) e^(i Lambda psi(u)) g(u) dif u$ 与其主项之差不超过 $C Lambda^(-3 / 2)$。
]
#proof[高斯公式由正交对角化与一维高斯积分得到，格点情形是盒内的一致 Riemann 和收敛；稳相估计用 Morse 坐标把相位化为二次型，再分部积分并对余项商逐阶估计。]

最后给出几个具体求值。平衡积分 $I(k) = integral_0^infinity (1 + y^((k + 1) / k))^(-1) dif y$ 在 $k > 0$ 时有闭式 $I(k) = frac(k, k + 1) frac(pi, sin(pi k / (k + 1)))$，故 $I(1) = pi / 2$、$I'(1) = pi / 4$，且 $I(k) - pi / 2 - (pi / 4)(k - 1) = O((k - 1)^2)$；对数矩 $integral_0^infinity frac((log y)^2, 1 + y^2) dif y = pi^3 / 8$。取二进光滑截断 $chi$（在 $r <= 1$ 上为 $1$，在 $r >= 2$ 上为 $0$），若 $w(r) - A = O(r^delta)$，则
$ frac(integral_0^R (1 - chi(r / epsilon))^p w(r) r^(-1) dif r, abs(log epsilon)) -> A quad (epsilon -> 0^+) . $
指数型与双曲型奇异势则给出 $r^(-k)$（$1 <= k <= 6$）的整体一致逼近，其误差为 $O(lambda^k)$。
