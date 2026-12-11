== Hermite 函数与 Hankel 函数的渐近分析

本节汇集两类经典特殊函数的精确公式与渐近结果。记 $H_n$ 为物理学家 Hermite 多项式，$J_n$、$Y_n$ 为整数阶 Bessel 函数与 Weber–Bessel 函数，$H_n^{(1)} = J_n + i Y_n$、$H_n^{(2)} = J_n - i Y_n$ 为柱 Hankel 函数，$K_nu$ 为 Macdonald 函数。

#definition[规范 Hermite 函数][
对 $n in bb(N)$ 与 $x in bb(R)$，令 $ h_n (x) = frac(H_n (x) e^(-x^2/2), sqrt(2^n n! sqrt(pi))) $。由 Rodrigues 恒等式 $H_n (x) = (-1)^n e^(x^2) frac(d^n, upright(d) x^n) e^(-x^2)$ 可得 $h_n$ 的 $n$ 阶导数表示。
]

#theorem[原点值与 Wallis 界][
奇数阶 Hermite 函数在原点消失，偶数阶有闭式
$ h_(2r)(0) = (-1)^r pi^(-1/4) sqrt(frac(binom(2r, r), 4^r)) $。
对 $r >= 1$ 成立
$ pi^(-1/2) (r + 1/2)^(-1/4) <= abs(h_(2r)(0)) <= pi^(-1/2) r^(-1/4) $，
而对一切 $r$ 有 $abs(h_(2r)(0)) <= pi^(-1/4) (2r+1)^(-1/4)$；$r = 1$ 时两侧均为严格不等式。
]
#proof[由 Rodrigues 公式在原点求值，并利用中心二项式系数与 Gamma 函数的倍乘公式；界由相邻阶 Gamma 函数比值的 Wallis 不等式得到。]

高斯矩可以精确求出：对 $alpha > -1$，函数 $abs(x)^alpha e^(-x^2/2) h_n (x)$ 可积，奇数阶的矩为零，偶数阶的矩由 Gamma 函数与升阶 Pochhammer 符号给出闭式。特别地，对任意 $d in bb(C)$ 与 $k in bb(N)$，
$ integral_(-infinity)^infinity e^(-x^2/2 + d x) h_k (x) dif x = frac(pi^(1/4) e^(d^2/4), sqrt(k!)) (frac(d, sqrt(2)))^k $。

#theorem[Muckenhoupt 转折点包络][
存在绝对常数 $C > 0$，使对一切 $k$ 与 $x$ 有
$ abs(h_k (x)) <= C ((2k+1)^(1/3) + abs(x^2 - (2k+1)))^(-1/4) $。
特别地 $abs(h_k (x)) <= C (k+1)^(-1/12)$；反之存在 $c > 0$，使每个 $k$ 都有一点满足 $abs(h_k (x)) >= c (k+1)^(-1/12)$，故上确界范数的阶 $k^(-1/12)$ 是精确的。
]
#proof[在转折点 $sqrt(2k+1)$ 附近使用 Airy 型渐近，在其外部使用 Sonin–Pólya 型单调性论证，两区域拼接给出一致包络；对 $x$ 取最大值得到上界，下界由转折点处的 Airy 渐近给出。]

#theorem[Airy 软边极限与体内渐近][
设 $tilde(h)_N$ 为以第 $N$ 阶转折点为原点、按 Airy 尺度重标度的 Hermite 函数，则在任意紧区间上 $tilde(h)_N$ 一致收敛到 Airy 函数 $"Ai"$。相应地，存在 $u_0 in (0, 1)$ 与 $c > 0$，使对充分大的 $k$ 及 $u in [-u_0, u_0]$ 有 $abs(h_k (x_k (u))) >= c k^(-1/12)$。另一方面，对任意 $B > 0$ 存在 $C > 0$，使当 $abs(x) <= B slash sqrt(k)$ 时
$ abs(h_k (x) - sqrt(frac(2, pi)) (2k)^(-1/4) cos(sqrt(2k) x - k pi slash 2)) <= C k^(-5/4) $。
]
#proof[软边极限由相移轮廓积分表示与 Airy 函数的轮廓积分表示比较得到，紧区间上的一致性来自被积函数的一致指数衰减；体内渐近由局部振荡积分展开得到。]

转折点 $2k+1$ 构成奇数网格：给定 $x$ 与 $m$，满足 $abs(x^2 - (2k+1)) < m$ 的指标至多 $m$ 个。由此对 $A > 0$、$q >= 0$ 有重排不等式 $sum_(k in S) (A + abs(x^2 - (2k+1)))^(-q) <= sum_(j < abs(S)) (A + j)^(-q)$，这正是包络求和时所需的稀疏性。

在 Hankel 一侧，实轴上的一般复阶函数与整数阶函数相一致；$H_0^{(1)}$ 在原点处对数发散，而 $r Y_0'(r) -> 2 slash pi$、$r (H_0^{(1)})'(r) -> 2 i slash pi$。

#theorem[Hankel 大自变量渐近][
对每个整数 $n$ 存在常数 $C > 0$，使当 $x >= 1$ 时
$ abs(Y_n (x) - sqrt(frac(2, pi x)) sin(x - n pi slash 2 - pi slash 4)) <= C x^(-3 slash 2) $，
$ norm(H_n^{(1)} (x) - sqrt(frac(2, pi x)) e^(i (x - n pi slash 2 - pi slash 4))) <= C x^(-3 slash 2) $。
]
#proof[由 Watson 振幅表示及其递推式逐阶展开，余项由振幅的 $x^(-1)$ 阶导数界控制。]

作为直接推论有 Sonin–Pólya 型衰减 $abs(Y_n (x)) <= C x^(-1/2)$ 与 $norm(H_n^{(1)} (x)) <= C x^(-1/2)$；对 $v(x) = sqrt(x) Y_0 (x)$ 还有精确的能量极限 $v(x)^2 + v'(x)^2 -> 2 slash pi$。此外 $abs(J_0 (x)) < 1$ 对一切非零 $x$ 成立。

#definition[出射 Helmholtz 基本解][
令 $ Phi_1 (x) = frac(i, 2) e^(i abs(x)) $，$ Phi_2 (x) = frac(i, 4) H_0^{(1)} (norm(x)) $，更一般地对 $k > 0$ 与 $xi in bb(R)^2$ 令 $ Phi_(k, xi) (x) = frac(i, 4) H_0^{(1)} (k norm(x - xi)) $。
]

#theorem[基本解方程][
在缓增分布意义下 $ (-Delta - 1) Phi_1 = delta_0 $、$ (-Delta - 1) Phi_2 = delta_0 $，且对 $k > 0$ 有 $ (-Delta - k^2) Phi_(k, xi) = delta_xi $。
]
#proof[一维情形由 $Phi_1$ 在原点处的导数跳跃直接得到；二维情形结合 $H_0^{(1)}$ 的小自变量对数奇性与分部积分，大自变量衰减保证积分收敛。]

沿负虚轴有 $K_0 (-i x) = frac(i pi, 2) H_0^{(1)} (x)$，故当 $x != xi$ 时 $Phi_(k, xi) (x) = frac(1, 2 pi) K_0 (-i k norm(x - xi))$，其中 $K_0$ 取割线平面上的解析延拓；右半平面上则有 $K_nu (z) = frac(pi i, 2) e^(i pi nu slash 2) H_nu^{(1)} (i z)$。两个相关的积分表示为
$ Y_0 (x) = -frac(2, pi) lim_(M -> infinity) integral_1^M frac(cos(x t), sqrt(t^2 - 1)) dif t $，
$ integral_0^infinity frac(s J_0 (s r), s^2 + kappa^2) dif s = K_0 (kappa r) $（$kappa, r > 0$）。

#proposition[Weyl 切片公式与卷积势][
令 $gamma(k_0, xi) = sqrt(k_0^2 - (2 pi xi)^2)$。若 $psi$ 的支集严格位于传播带 $abs(2 pi xi) < k_0$ 内且 $y != 0$，则
$ integral_x frac(i, 4) H_0^{(1)} (k_0 sqrt(x^2 + y^2)) hat(psi) (x) dif x = integral_xi psi (xi) frac(i e^(i gamma(k_0, xi) abs(y)), 2 gamma(k_0, xi)) dif xi $。
若 $h$ 为平面上的 Schwartz 函数，则卷积势 $V = h * Phi_2$ 处处二阶连续可微，满足 $(Delta + 1) V = -h$ 以及出射 Sommerfeld 条件 $sqrt(norm(x)) norm(partial_r V - i V) -> 0$。
]
#proof[切片公式对 $x$ 作一维 Fourier 变换并用一维基本解的因子分解得到；卷积势的方程由基本解方程与微分同卷积交换得到，Sommerfeld 条件由径向导数的渐近余项控制。]

#remark[振荡尾积分][
由径向恒等式 $frac(d, upright(d) r)(r J_1 (a r)) = a r J_0 (a r)$ 作分部积分，二维 Helmholtz 尾积分 $integral_2^infinity frac(r J_0 (a r), r^2 - 1) dif r$ 关于 $a > 0$ 一致为 $O(a^(-1/2))$；对数尾积分满足一致界 $abs(integral_2^infinity frac(J_0 (a r), r (op("log") r)^3) dif r) <= frac(1, 2 (op("log") 2)^2)$ 与 $abs(integral_2^infinity frac(sin(a r), r (op("log") r)^2) dif r) <= frac(1, op("log") 2)$。此外，若 $g$ 在 $[0, infinity)$ 上一阶连续可微、$g$ 与 $g'$ 可积且在无穷远处趋于零，则 $frac(N, op("log") N) integral_0^infinity g(r) J_1 (N r) dif r -> 0$。
]
