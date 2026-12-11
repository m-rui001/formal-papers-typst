== 黎曼 zeta 函数导数的离散矩

设 $zeta$ 为黎曼 zeta 函数，$Lambda$ 为 von Mangoldt 函数。记 $rho = beta + i gamma$ 为 $zeta$ 的非平凡零点，重数为 $m_rho$，求和均按重数计。本节讨论导数 $zeta'$ 在零点处取值的离散矩，其分析由三部分组成：显式公式、逐点界与随机模型。

#definition[归一化离散导数矩][
  对 $k > 0$ 与 $T >= 2$，令
  $ M_k(T) = frac(1, T) sum_(0 < gamma <= T) m_rho abs(zeta'(rho))^(2k) $。
]

首先估计显式公式中的算术误差。Selberg 筛给出短区间上的弱 Brun–Titchmarsh 界：存在绝对常数 $C$，使对任意 $a$ 与 $L >= 2$，区间 $(a, a + L]$ 内的素数个数不超过 $C L / log L$。与高次素数幂的间距估计合起来即得下述调和和界。

#lemma[二进素数幂调和和界][
  存在绝对常数 $C > 0$，使得对一切 $x >= 2$，
  $ sum_(x/2 < n < 2 x, abs(x - n) > 1) frac(Lambda(n), abs(x - n)) <= C log(2 x) log log(3 x) $。
]
#proof[素数部分在 $abs(x - n)$ 的二进区间上用弱 Brun–Titchmarsh 界求和；高次素数幂的贡献由其间距的初等估计给出。]

与它配套的是平方 Perron 核的有限高度公式：对 $v, c, A, B > 0$，截断积分 $frac(1, 2 pi) integral_(-A)^B v^(c + i u) / (c + i u)^2 dif u$ 以显式误差逼近 $max(0, log v)$。同一批估计还给出洛伦兹型零点和 $sum_(0 < gamma <= H) m_rho / (1 + (gamma_0 - gamma)^2) lt.eq.slant log(gamma_0 + 2)$，以及黎曼假设下 $norm((zeta' / zeta)(3/4 + i t)) lt.eq.slant log(abs(t) + 2)$。

将 $(zeta' / zeta)(s) x^s$ 沿矩形路径积分并计算留数，三条边的贡献分别处理：右边线由 Dirichlet 级数展开给出主项，上水平线用 $zeta' / zeta$ 的局部部分分式展开，左边线用函数方程与 Stirling 公式的 Cauchy 估计。

#theorem[Gonek–Landau 一致显式公式][
  设 $x > 1$，$T >= 2$，并设 $d > 0$ 满足对每个素数幂 $p^r != x$ 都有 $d <= abs(x - p^r)$。则存在绝对常数 $C$ 使得
  $ abs( sum_(0 < gamma <= T) m_rho x^rho + frac(T, 2 pi) Lambda(x) ) <= C ( x log(2 x T) log log(3 x) + log(2 T) min(T, frac(1, log x)) + log x min(T, frac(x, d)) ) $。
]
#proof[把矩形路径从右竖线移到左竖线，零点留数给出左端求和，极点 $s = 1$ 与 $x$ 处的素数幂给出主项；三条边上的积分分别用前述估计与调和和界控制。]

显式公式的进一步精细化需要 Gamma 函数的竖带估计、复 Cahen–Mellin 公式与 van der Corput 的一阶导数界。相应积分的相位为 $Phi_r(t) = t log(t / (2 pi e r)) - pi / 4$，其导数为 $log(t / (2 pi r))$，在 $(0, infinity)$ 上严格递增，故 $t_0 = 2 pi r$ 是唯一驻点。这些估计给出 Milinovich–Ng 的稳相积分界与非对角零点矩的渐近。

#theorem[黎曼假设下的逐点界][
  假设黎曼假设成立。存在绝对常数 $C_1, C_2 > 0$，使得对 $T >= 10$、$e^2 <= x <= T^2$ 以及满足 $T < gamma <= 2T$ 的零点 $rho = 1/2 + i gamma$，导数 $abs(zeta'(rho))$ 不超过 $C_1 log T abs(zeta(sigma_0 + i gamma))$ 与一个只依赖于 $C_2$ 和 $log T$ 的指数型因子之积，其中 $sigma_0 = 1/2 + 1 / log x$。去掉高次素数幂与超过 $log T$ 的素数平方后，同一界可写成 $abs(zeta'(rho))^2$ 关于长度不超过 $x$ 的光滑化 Dirichlet 多项式的二进界。
]
#proof[在 $beta = 1/2$ 与 $beta = sigma_0$ 之间对 $log abs(zeta)$ 用平均值定理，并把平方 Perron 核的积分换成 Dirichlet 级数；素数平方的尾部用三重指数的矩形路径平移控制。]

随机部分在可数 Steinhaus 环面 $bb(T)^(bb(N))$ 上进行。依赖于两两不交的有限坐标集的连续函数相互独立，故有限素数和的指数矩可精确分解；特别地，若 $0 <= a_p$，则 $bb(E) exp(u sum_p a_p "Re" chi_p) <= exp(frac(u^2, 4) sum_p a_p^2)$，从而其 $2s$ 次矩满足次高斯界。Kirila 的二进块和可同时写成时间域的二元 Dirichlet 多项式与 Steinhaus 随机变量，二元均值定理于是给出各块乘积的矩界。

#theorem[Kirila 的离散矩上界][
  假设黎曼假设成立。对每个实数 $k > 0$，存在常数 $C > 0$，使得对充分大的 $T$，
  $ M_k(T) <= C (log T)^(k (k + 2)) $。
]
#proof[在二进区间上用逐点界控制典型零点；对大值零点用 Kirila 的初始块大值计数，再结合弱多项式矩界与 Cauchy–Schwarz 说明异常零点集合的贡献可忽略。]

#corollary[Gonek 的一阶离散导数矩][
  假设黎曼假设成立。存在 $C > 0$ 与 $T_0 >= 2$，使得对 $T >= T_0$，
  $ abs( sum_(0 < gamma <= T) m_rho zeta'(rho) - frac(T, 4 pi) (log T)^2 ) <= C T log T $。
]
#proof[把显式公式与稳相积分代入非对角零点矩的渐近，误差由调和和界控制。]
