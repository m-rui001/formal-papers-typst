== 黎曼 zeta 函数的显式零点自由区域与零点验证

设 $zeta(s)$ 为黎曼 zeta 函数，$xi(s)$ 为它的整完备化函数。本节的零点均指 $xi$ 的零点，也就是 $zeta$ 的非平凡零点。先交代所需的指数和与解析工具，再给出显式零点自由区域，最后叙述由数值证书支撑的零点验证及其算术推论。

#definition[Vinogradov 平均值][对正整数 $s, k, X$，记 $J_(s,k)(X)$ 为数组 $x, y in lr(\{0, dots, X-1\})^s$ 的个数，使得对每个 $1 <= j <= k$ 都有
$ sum_(i=1)^s x_i^j = sum_(i=1)^s y_i^j $]

借助离散 Fourier 正交性与 $p$-进 Vandermonde 提升，可以初等地证明：固定 $s, k$ 后，$J_(s,k)(X)$ 被 $X$ 的一个只依赖于 $s, k$ 的幂所控制，这就是 Linnik–Karatsuba–Vinogradov 平均值定理。它在指数和估计中的用场如下。

#lemma[指数和的三段估计][设 $N < M <= 2 N$，并记 $S(N, M; t) = sum_(N < n <= M) n^(-i t)$。当 $t <= N$ 时有 Kusmin–Landau 界；当 $t^(3/5) <= N <= t$ 时有 Weyl 差分与 Kusmin–Landau 界；当 $exp((log t)^(4/5)) <= N <= t^(3/5)$ 时有离散网格上的 Vinogradov 界。]

这些界与以下解析基础配合使用：zeta 函数与 Gamma 函数的定量 Euler–Maclaurin 延拓公式、Stirling 公式在竖直带内的上下界、zeta 函数在竖直带内的多项式增长，以及虚轴上的凸性界。另一个工具是 $xi$ 的有限 Blaschke 分解：$xi$ 的零点全部落在 $0 < op("Re") rho < 1$ 内，且 $xi(1/2) != 0$；在任意给定的圆盘上，$xi$ 的对数导数可写成有限个 Blaschke 因子的对数导数与一个在该圆盘上全纯的函数之和。零点检测则用截断 Möbius mollifier
$ M_(X_0)(s) = sum_(1 <= m <= X_0) mu(m) m^(-s) $
把 $Y^w Gamma(w) zeta(w+rho) M_(X_0)(w+rho)$ 的 Mellin 反演从 $op("Re") w = 2$ 移到 $op("Re") w = 1/2 - op("Re") rho$，对每个满足 $7/12 < op("Re") rho < 1$ 的零点给出二者择一的检测判据。

#definition[零点计数函数][对 $T > 0$，记 $N^+(T)$ 为满足 $0 < op("Im") rho <= T$ 的零点个数，$N(T)$ 为满足 $abs(op("Im") rho) <= T$ 的零点个数，重数均计入。零点集在每个有界高度内有限，故二者良定义；把 $rho$ 变为 $overline(rho)$ 的共轭对应是零点集上的对合，由它得到 $N(T) = 2 N^+(T)$。为了在后续估计中使用，还给出 $N^+(T)$ 的一个只含整数运算的显式上界。]

#theorem[显式零点自由区域][设 $rho = beta + i gamma$ 为非平凡零点，且 $abs(gamma) >= 2000$。则
$ 1 - beta >= frac(1, 7.46 log abs(gamma) - 10) $]

#proof[记 $L(s) = frac(zeta'(s), zeta(s))$，在 $s = rho$ 附近展开导数增强的对数导数 $- op("Re") L(s) + delta op("Re") L'(s)$，代入 mollifier 检测判据与上述指数和界，再对 $delta$ 与截断长度作显式优化，即得所述常数。]

数值方面，Hardy 函数 $Z(t)$ 由 $Z(t) = e^(i theta(t)) zeta(1/2 + i t)$ 定义，为实值函数，其零点恰为临界线上的零点。$Z(t)$ 的符号由显式平滑近似函数方程计算：该方程由平滑 Mellin 表示、有理核的 Mellin 反演与显式 Stirling 界得到，对 $6 <= A <= 16$ 与 $30 A <= t$ 成立，其相位也可换成初等的 $theta(t)$。经核检验的符号表配合连续性与介值定理，给出下面的验证结果。

#theorem[临界线零点的验证][Hardy 函数在开区间 $(27/2, 1158889/1000)$ 与 $(1158889/1000, 4005/2)$ 内分别有 779 个与 740 个互异零点；另有十六个分块证书在 $13 <= t <= 9019$ 上给出共 8985 个互异零点。正虚部不超过 671 的零点恰有 393 个，并且虚部绝对值不超过 671 的非平凡零点全部位于临界线上。]

#proof[符号表给出零点个数的下界，Backlund 的顶线界与 Riemann–von Mangoldt 零点计数公式给出上界，二者在所述高度内吻合，临界线外的零点因此被排除。]

最后，零点信息反过来给出素数分布的显式下界。窗口化 Perron 公式以紧支撑的 Hann 核代替围道移位，无条件地给出 $psi(x)$ 的显式下界；再把零点按二进区间分组求和，并使用显式零点自由区域以及高度 $4005/2$ 以下的已验证零点界，即得

#corollary[Chebyshev 函数的渐近下界][若 $log x >= 2000$，则
$ theta(x) >= x lr((1 - frac(19, 20 log x))) $]
