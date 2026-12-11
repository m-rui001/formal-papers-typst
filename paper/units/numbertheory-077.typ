== Barnes zeta 函数、Beurling 广义素数与 Dirichlet beta、eta 函数

设 $iota$ 为有限指标集，$omega : iota -> bb(R)$ 为频率族，$a in bb(C)$，并记
$ a^* = a - sum_(omega_i < 0) omega_i $ 与钥匙孔半径
$ r_omega = pi / (sum_i abs(omega_i) + 1) $。
生成核 $ K_omega (a, t) = e^(-a t) / product_i (1 - e^(-omega_i t)) $ 在右半平面之外以及以原点为心的去心小圆盘上全纯，在正实轴上按 $a^*$ 的实部指数衰减。

#definition[Barnes zeta 函数][
  设 $cal(C)_r$ 为绕正实轴、缺口半径为 $r$ 的钥匙孔围道。定义
  $ zeta_iota (s, a | omega) = frac(i Gamma(1 - s), 2 pi) integral.cont_(cal(C)_(r_omega)) z^(s - 1) K_omega (a, z) dif z $。
]

若每个 $omega_i != 0$ 且 $"Re" a^* > 0$，则右端与半径的选取无关；这一半径不变性由圆环上的微积分基本定理与 Fubini 定理得到。

#theorem[Barnes zeta 的解析性与级数表示][
  在上述条件下，$s |-> zeta_iota (s, a | omega)$ 在去掉正整数集 $bb(Z)_(>= 1)$ 的复平面上全纯；若所有 $omega_i > 0$ 且 $"Re" s > op("card") iota$，则
  $ zeta_iota (s, a | omega) = sum_(n in bb(N)^iota) (a + sum_i n_i omega_i)^(-s) $。
]

#proof[
  射线积分的绝对收敛由核的指数衰减给出，对 $s$ 在积分号下求导即得全纯性；多重级数表示则由核按几何级数展开后逐项积分得到。
]

在非正整数 $-m$ 处，$zeta_iota (-m, a | omega)$ 是 $a$ 的加权 Nörlund–Bernoulli 多项式；把一部分频率换成相反数可得反射公式，例如单位频率时
$ zeta_d (-m, d - a | bold(1)_d) = (-1)^(d + m) zeta_d (-m, a | bold(1)_d) $。
一维单位频率的 Barnes zeta 与 Hurwitz zeta 函数一致，且
$ partial_s zeta_1 (0, a | 1) = log Gamma(a) - frac(1, 2) log(2 pi) $。

#definition[Beurling 素数集][
  子集 $P subset bb(R)$ 称为 Beurling 素数集，若其元素均大于 $1$，且每个区间 $(1, x]$ 只含有限多个 $P$ 中的元素。它生成的乘法子幺半群 $bb(N)_P = lr(chevron.l P chevron.r)$ 的元素称为 Beurling 整数。
]

Beurling 整数有唯一素因子分解：$e |-> product_(p in P) p^(e(p))$ 是从 $P$ 上有限支撑的自然数值函数到 $bb(N)_P$ 的乘法同构。非空时 $bb(N)_P$ 有唯一的严格递增枚举 $(nu_n)$，计数函数为 $pi_P (x) = op("card"){p in P : p <= x}$ 与 $N_P (x) = op("card"){nu in bb(N)_P : nu <= x}$；普通素数给出的枚举是 $nu_n = n + 1$。丢番图逼近方面，指数 $r > 0$ 称为 $x$ 的 Beurling 逼近指数，若只有有限多对 $mu, nu in bb(N)_P$ 满足 $abs(x - mu / nu) < nu^(-r)$；其下确界 $mu_P (x)$ 关于 $P$ 单调，在 Beurling 有理数处为 $+infinity$，在负数处为 $0$。

对非负、严格递增且趋于 $+infinity$ 的频率序列 $lambda$ 与复系数 $a_n$，考虑广义 Dirichlet 级数 $sum_n a_n e^(-lambda_n s)$。由 Abel 分部求和，若级数在 $s_0$ 处收敛，则在 $"Re" s > "Re" s_0$ 上局部一致收敛，故和函数在收敛横坐标 $sigma_c$ 的右侧全纯，并且
$ sigma_c (lambda, a) <= sigma_u (lambda, a) <= sigma_a (lambda, a) $，
系数非负时 $sigma_c = sigma_a$。频率间隙条件形成层级
$ "Bohr" => "Landau" => "Bayart" $，
其中 Bohr 条件为 $lambda_(n + 1) - lambda_n >= c_1 e^(-c_2 lambda_(n + 1))$；序列 $lambda_n = sqrt(log(n + 3))$ 满足 Landau 条件而不满足 Bohr 条件。

#theorem[Bohr 定理][
  设 $lambda$ 满足 Bohr 间隙条件。若广义 Dirichlet 级数可全纯延拓为半平面 $"Re" s > theta$ 上的有界函数 $F$，则其部分和在每个更靠右的闭半平面上一致收敛于 $F$，特别地 $sigma_u (lambda, a) <= theta$。
]

#proof[
  用高斯平滑的 Perron 反演核截取部分和；Bohr 条件使核的误差项可求和，从而把解析延拓的边界行为传回部分和。
]

#theorem[Beurling zeta 的 Euler 乘积][
  设 $P$ 为 Beurling 素数集，$sigma_c (zeta_P)$ 为级数 $sum_(nu in bb(N)_P) nu^(-sigma)$ 的收敛横坐标。则当 $"Re" s > sigma_c (zeta_P)$ 时
  $ zeta_P (s) = sum_(nu in bb(N)_P) nu^(-s) = product_(p in P) (1 - p^(-s))^(-1) != 0 $，
  且 $zeta_P (s)^(-1) = sum_(nu in bb(N)_P) mu_P (nu) nu^(-s)$，其中 $mu_P$ 为 Beurling Möbius 函数。
]

#proof[
  乘积展开由唯一素因子分解给出，绝对收敛则由素数级数 $sum_(p in P) norm(p^(-s))$ 的可和性保证。
]

删去有限多个素数 $S$ 相当于把 $zeta_P$ 乘以 $product_(p in S) (1 - p^(-s))$。若枚举满足多项式间隙 $nu_(n + 1) - nu_n >= c_1 nu_(n + 1)^(-C)$，则 $sigma_c (zeta_P) <= max(C, 0) + 1$；普通素数的情形给出 $sigma_c = 1$ 与 $zeta_(P_"ord") (s) = zeta(s)$。

#theorem[Dirichlet beta 函数][
  设 $chi_4$ 为模 $4$ 的非主奇二次特征。则 $beta(s) = L(s, chi_4)$ 是整函数，满足 $beta(bar(s)) = bar(beta(s))$ 与 $beta(-2n - 1) = 0$；当 $"Re" s > 0$ 时
  $ beta(s) = sum_(n = 0)^infinity frac((-1)^n, (2n + 1)^s) $，
  且 $beta(1) = pi / 4$，$beta(2k + 1) = frac((-1)^k E_(2k) pi^(2k + 1), 2^(2k + 2) (2k)!)$。
]

#proof[
  配对项满足 $norm((4k + 1)^(-s) - (4k + 3)^(-s)) <= 2 norm(s) / (4k + 1)^("Re" s + 1)$，故配对级数在右半平面上一致收敛，由此从 $"Re" s > 1$ 解析延拓；奇整数值公式来自 $B_(2k + 1) (1 / 4) = -frac(2k + 1, 2^(4k + 2)) E_(2k)$。
]

特别地 $beta(3) = pi^3 / 32$，而 $beta(2) = G = "Im" "Li"_2 (i)$ 是 Catalan 常数；对任意 $sigma > 0$ 有 $"Re" beta(sigma) > 0$。

#theorem[Dirichlet eta 函数][
  令 $eta(s) = (1 - 2^(1 - s)) zeta(s)$（$s != 1$）且 $eta(1) = log 2$。则 $eta$ 是整函数，在直线 $"Re" s = 1$ 之外与 $zeta$ 有相同的零点，而在该直线上其零点恰为 $s_k = 1 + frac(2 pi i k, log 2)$（$k != 0$）；并且当 $"Re" s > 0$、$x > 0$ 时
  $ integral_0^infinity frac(t^(s - 1), e^(x t) + 1) dif t = x^(-s) Gamma(s) eta(s) $。
]

#proof[
  因子 $1 - 2^(1 - s)$ 在 $s = 1$ 处的单零点抵消了 $zeta$ 的单极点；Mellin 恒等式由展开 $1 / (e^t + 1) = sum_n (-1)^(n - 1) e^(-n t)$ 后逐项积分得到。
]

在非正整数处 $eta(-n) = (2^(n + 1) - 1) frac(B'_(n + 1), n + 1)$，例如 $eta(-1) = 1 / 4$、$eta(-3) = -1 / 8$；导数满足 $eta'(s) = (log 2) 2^(1 - s) zeta(s) + (1 - 2^(1 - s)) zeta'(s)$。对实 $s > 0$，尾级数 $eta_n (s) = sum_(k >= n) (-1)^(k + 1) k^(-s)$ 的符号为 $(-1)^(n + 1)$。最后，$0 < sigma < 1$ 时 $zeta(sigma) < 0$，结合 Landau 振荡定理可知 Liouville 部分和 $sum_(n <= N) lambda(n) / sqrt(n)$ 不可能最终非负。
