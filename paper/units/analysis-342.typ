== 零点受限多项式类的极值不等式、矩增长与稳定性

#definition[零点受限类与区间矩增长][
设 $K subset.eq bb(C)$。记 $Pi_n(K)$ 为次数恰为 $n$、全部复根落在 $K$ 中的复多项式之集；取 $K = [-1, 1]$ 时记作 $Pi_n$，取闭单位上半圆盘 $D^+ = lr(\{ z in bb(C) | abs(z) <= 1 and "Im" z >= 0 \})$ 时记作 $Pi_n(D^+)$。对 $[a, b]$ 上的复值函数 $f$ 与自然数 $p$，令
$ M_p(f; a, b) = integral_a^b f(x)^p dif x, quad Gamma(f; a, b) = op("limsup")_(p -> infinity) abs(M_p(f; a, b))^(1/p). $
]

这些类关于根约束集单调；若 $K$ 是实凸集，则由 Gauss–Lucas 定理，求导把 $Pi_n(K)$ 映入 $Pi_(n-1)(K)$，特别地 $Pi_n subset.eq Pi_n(D^+)$。紧区间上的连续函数属于每个 $L^p$，且非零多项式的 $L^p$ 范数严格为正。

实指数多项式 $f(t) = sum_i c_i e^(lambda_i t)$ 提供了另一类工具。它们光滑，求导使零点重数减一，乘以 $e^(mu t)$ 不改变重数；带重数的 Rolle 定理于是给出 Laguerre 变号规则：当 $lambda_0 < dots < lambda_(m-1)$ 严格递增时，$f$ 在任意有限实零点集上的重数之和不超过系数列的变号数，从而不超过 $m - 1$（Pólya–Szegő 界）。此外，若 $x_0 < dots < x_(n-1)$ 与 $y_0 < dots < y_(n-1)$ 严格递增，则矩阵 $(e^(x_i y_j))$ 的行列式严格为正。

角分布的估计依赖一个盒核的 Parseval 恒等式：对 $0 < delta <= 2 pi$，
$ sum_(k=1)^infinity lr((frac(sin(k delta / 2), k delta / 2)))^2 = frac(pi, delta) - frac(1, 2). $
帐篷核 $K_delta(t) = max(frac(1, delta) - frac(abs(t), delta^2), 0)$ 支在 $[-delta, delta]$ 上且积分为 $1$；其 $2 pi$-周期化在 $[-pi, pi]$ 上与之一致，非零 Fourier 系数为 $frac(1, 2 pi) lr((frac(sin(n delta / 2), n delta / 2)))^2$，且绝对可和。卷积 $W(a, b, delta, theta) = integral_a^b K_delta(theta - u) dif u$ 非负、$2 pi$-周期，并在 $[a + delta, b - delta]$ 上不小于 $1$。

#theorem[加权 Turán 不等式][
对任意 $n >= 1$ 与 $P in Pi_n$，
$ norm(P'(x) sqrt(1 - x^2))_(L^infinity([-1, 1])) >= A_infinity(n) norm(P)_(L^infinity([-1, 1])), $
其中 $A_infinity(n) = frac(sqrt(n), sqrt(2)) lr((1 - frac(1, 2 n)))^(n - 1/2)$ 满足 $frac(sqrt(n), sqrt(2 e)) < A_infinity(n) <= frac(sqrt(n), sqrt(2))$。对 $1 <= p < infinity$，
$ norm(P'(x) (1 - x^2)^((p - 1)/(2 p)))_(L^p([-1, 1])) >= A_p(n) norm(P)_(L^infinity([-1, 1])), $
其中 $A_p(n) = n "B"lr((frac((2 n - 1) p + 1, 2), frac(p + 1, 2)))^(1/p)$，$A_1(n) = 1$，$A_p(n) -> A_infinity(n)$（$p -> infinity$），且 $A_p(n) = Theta(n^((1 - 1/p)/2))$。两式在 $P(X) = (X + 1)^n$ 处取等。
]
#proof[
极值核 $g_n(theta) = n cos^(2 n - 1)(theta / 2) sin(theta / 2)$ 在 $[0, pi]$ 上非负，其 $L^p$ 范数恰为 $A_p(n)$，并在 $[0, pi]$ 上取到 $A_infinity(n)$；对实零点三角多项式在全局最大点附近作逐点斜率估计即可得到所需下界。
]

下水平集的测度由有理函数的精确测度恒等式控制。Borwein 与 Boole 的恒等式给出带简单实极点与正留数的有理函数的下水平集与上水平集的 Lebesgue 测度；配合把单位圆盘映到下半平面的 Cayley 变换以及实部为正的解析函数的调和弱型 $(1, 1)$ 界，可以得到如下结果。

#theorem[对数导数的下水平集测度][
设 $n >= 1$。若 $P in Pi_n$，则对任意 $alpha > 0$，
$ m lr(\{ x in [-1, 1] | (1 - x^2) abs(P'(x) / (n P(x))) <= alpha \}) <= 2 alpha, $
且常数 $2$ 最佳：对 $P(X) = X^2 - 1$ 与 $0 < alpha <= 1$，该集合的测度恰为 $2 alpha$。若 $P in Pi_n(D^+)$，则
$ m lr(\{ x in [-1, 1] | abs(P'(x) / (n P(x))) <= alpha \}) < 15 pi alpha, $
并且 $norm(P')_(L^infinity([-1, 1])) > sqrt(frac(2, 135 pi)) sqrt(n) norm(P)_(L^infinity([-1, 1]))$。
]

#theorem[Erdős–Turán 角分布不等式][
设 $P in bb(C)[X]$ 的次数 $n >= 1$ 且 $P(0) != 0$，以 $N_P(alpha, beta)$ 记 $P$ 的根（计重数）中辐角落在闭弧 $[alpha, beta] subset [0, 2 pi]$ 内的个数。则偏差 $abs(N_P(alpha, beta) - frac(beta - alpha, 2 pi) n)$ 被一个由 $n$、$P$ 在单位圆周上的确界高度与 $abs(P(0))$ 构成的量控制，常数可取为 $C = 4 / sqrt(pi)$，较弱的形式为 $C = 8 / pi$ 与经典的 $C = 16$。对极值余弦三角多项式 $T(theta) = plus.minus 2 cos(m theta) + sum_(j = -m + 1)^(m - 1) a_j e^(i j theta)$ 的零点，同样的不等式成立。
]
#proof[
用帐篷核的周期化及其 Fourier 系数展开构造主控函数，由 Parseval 恒等式与分部求和估计高度，再对弧的指示函数作 Fourier 逼近。
]

矩增长的严格正性依赖复平面上的全纯延拓。取 $r_0 > 0$ 小于临界值与端点值的一切非零模数，则闭下水平集紧，且在其上导数有按根重数的下界；对数裂缝走廊 $lr(\{ u in bb(C) | "Re" u < log r_0 or abs("Im" u) < epsilon_0 \})$ 关于实基点 $log(r_0 / 2)$ 星凸且单连通，因而可以在其上全纯地提升根与对数的分支。

#theorem[Müger–Tuset 矩增长定理][
设 $a < b$。若 $f$ 在 $[a, b]$ 上连续且取实值，则 $Gamma(f; a, b) = sup_(x in [a, b]) abs(f(x))$。若 $P$ 是非零复多项式，则 $0 < Gamma(P; a, b) <= norm(P)_(L^infinity([a, b]))$；当 $P$ 的系数全为实数，或 $op("deg") P <= 1$ 时等号成立。
]
#proof[
上界由积分的指数型估计得到；严格正性则把单位区间上的 Cauchy 变换作部分分式分解，并在上述走廊上延拓其对数增长。
]

#theorem[Aissen–Schoenberg–Whitney 定理][
实序列 $a_0, a_1, dots$ 称为 Pólya 频率序列，若其上三角 Toeplitz 矩阵 $(a_(j - i))$ 的一切有限子式非负。非零实多项式 $p$ 的系数序列是 Pólya 频率序列，当且仅当 $p$ 的根全为非正实数；有限序列的情形对其生成多项式同样成立。
]

Pólya 频率序列的各项非负且对数凹。与之相邻的是 Hurwitz 稳定性：非零实多项式称为 Hurwitz 稳定的，若其一切复根的实部严格为负。首项系数为正的实多项式 $p$ 是 Hurwitz 稳定的，当且仅当其 Hurwitz 矩阵的顺序主子式 $Delta_1, dots, Delta_k$ 全为正；等价地，其 Hermite–Biehler 偶部与奇部互素、实根交错，亦即 Cauchy 指标达到 $k$，而 Routh 约化保持该判据。由此，若实方阵特征多项式的 Hurwitz 主子式全为正，则线性方程组 $y' = A y$ 的解指数衰减并趋于零。
