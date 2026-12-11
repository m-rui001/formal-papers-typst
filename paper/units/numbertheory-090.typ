== 马斯形式、庞加莱级数、Theta 函数与月影群

设 $cal(H) = lr(\{ z in bb(C) | op("Im") z > 0 \})$，并写 $z = x + i y$。其上的双曲拉普拉斯算子为
$ Delta_"hyp" = -y^2 (partial_x^2 + partial_y^2). $
它对实平移与正伸缩不变，而幂函数 $z arrow.r y^s$ 是它的特征函数，特征值为 $s(1 - s)$，这只需直接求导即得。尖点处的增长条件是区分各类自守函数的关键。

#definition[Maass 形式与 Maass 尖点形式][设 $Gamma$ 为 $op("GL")_2(bb(R))$ 的子群。$cal(H)$ 上的光滑函数 $f$ 称为 $Gamma$ 的、特征值为 $lambda$ 的 Maass 形式，若 $f$ 在 $Gamma$ 下不变，满足 $Delta_"hyp" f = lambda f$，并且在 $Gamma$ 的每个尖点处至多多项式增长。若此外 $f$ 在每个尖点处快速衰减，且在每个尖点处的常数 Fourier 项消失，则称 $f$ 为 Maass 尖点形式。]

此处“多项式增长”“快速衰减”与“常数项消失”均指把尖点拉回无穷远点后，对虚部趋于无穷的函数 $y arrow.r f(x + i y)$ 逐个成立。

设 $k >= 3$ 为整数，$m in bb(Z)$。一级庞加莱级数是最基本的全纯模形式构造之一。

#definition[一级庞加莱级数][对互素整数对 $(c, d)$，任取 $gamma in op("SL")_2(bb(Z))$ 使其第二行为 $(c, d)$，并令
$ G_k(z, m) = frac(1, 2) sum_(lr((c, d) in bb(Z)^2, op("gcd")(c, d) = 1)) frac(e^(2 pi i m gamma(z)), (c z + d)^k). $
该定义与 $gamma$ 的选取无关。]

对任意整数指标 $m$，该级数在上半平面全纯，并在斜作用下是权 $k$ 的模形式；当 $m = 0$ 时它就是归一化的 Eisenstein 级数。偶权且 $m >= 1$ 时它是尖点形式；偶权且 $m <= 0$ 时，乘以判别式的 $-m$ 次幂即可消去其极点，而由于判别式在上半平面不为零，这一乘积的零点与 $G_k(z, m)$ 的零点相同。当 $m >= 1$ 或 $m = 0$ 时，$G_k(z, m)$ 在无穷远点的主部恰为指数项 $e^(2 pi i m z)$。

为了研究 $G_k$ 的零点，取单位圆弧 $z = e^(i theta)$，$0 < theta < pi$，并作实值化
$ H_(k,m)(theta) = e^(2 pi m sin theta) e^(i k theta slash 2) G_k(e^(i theta), m), $
其中取实部。偶权 $k >= 3$ 时有精确分解
$ H_(k,m)(theta) = 2 cos b_(k,m)(theta) + T_(k,m)(theta), quad b_(k,m)(theta) = frac(k theta, 2) + 2 m pi cos theta. $
摄动项 $T_(k,m)$ 由来自 $(c, d) = plus.minus (1, 1)$ 与 $(c, d) = plus.minus (1, -1)$ 的两个显式包络项以及范数 $c^2 + d^2 >= 5$ 的尾项组成，后者在 $theta in [pi slash 2, 2 pi slash 3]$ 上由 Chebyshev 壳层给出的一致界控制。当 $m <= 0$ 时相位 $b_(k,m)$ 在该弧上严格递增，且有 $abs(T_(k,m)(theta)) < 2$，只要 $k >= 4$ 为偶数且 $m <= -1$ 或 $k >= 10$。

将偶数 $k$ 写成 $k = 12 m(k) + s$，其中 $s in lr(\{0, 4, 6, 8, 10, 14\})$，并令 $r_k = k op("mod") 4$。变号点 $beta_(k,m)^(j)$ 由
$ b_(k,m)(beta_(k,m)^(j)) = lr((frac(k + r_k, 4) + j)) pi $
确定，在这些点上 $cos b_(k,m)$ 的符号为 $(-1)^((k + r_k) slash 4 + j)$。它们与余弦主项的零点严格交错。

#theorem[单位圆弧上零点的唯一性与局部化][设 $k >= 4$ 为偶数，$m <= 0$，且 $m <= -1$ 或 $k >= 10$。对每个 $1 <= i <= m(k) - m$，$H_(k,m)$ 在开区间 $(beta_(k,m)^(i-1), beta_(k,m)^(i))$ 内恰有一个零点；这些零点给出 $H_(k,m)$ 在 $(pi slash 2, 2 pi slash 3)$ 内的全部零点，并且都是单零点。]

#proof[在相邻变号点处 $H_(k,m)$ 的符号相反，故每个区间中至少有一个零点；又 $abs(T_(k,m)) < 2$ 排除了余弦主项的额外零点。另一方面，对乘以判别式幂所得模形式应用价公式，可知非椭圆标准代表元上的零点阶数之和不超过 $m(k) - m$，从而每个区间中的零点恰好一个。]

由此还可得到标准基本域内全部零点的完整定位，并给出一类保号位移判据，用以比较精确零点与余弦主项零点之间的距离。

Kac 的自守斜作用作用于 $cal(H) times V times bb(C)$ 上的函数，其在偶整数权下满足上同调关系。借助它可以统一处理 Dedekind eta 函数与各类 theta 函数。

#definition[Kac Theta 函数与带特征标的 Mumford Theta 函数][对正整数 $m$ 及整数 $j, a, b$，定义
$ theta_(j, m)(tau, z) = sum_(n in bb(Z)) e^(2 pi i m (n + frac(j, 2m)) z + 2 pi i m (n + frac(j, 2m))^2 tau), $
$ theta_(a, b)(tau, z) = sum_(n in bb(Z)) e^(pi i (n + a slash 2)^2 tau + 2 pi i (n + a slash 2)(z + b slash 2)). $
二者的级数均绝对收敛。]

指标 $j$ 以 $2m$ 为周期，且 $theta_(j,m)(tau, -z) = theta_(-j, m)(tau, z)$；它们在 $z$ 的平移与拟周期变换下满足通常的椭圆变换律。Mumford theta 函数则有 Jacobi 三重积表示，并由此得到一般的非消失判据：$theta_(a,b)(tau, z) != 0$，只要 $z$ 避开相应的平移格点。半整数特征标的四种特例 $theta_(00), theta_(01), theta_(10), theta_(11)$ 满足
$ theta_00(tau, z)^2 + theta_01(tau, z)^2 = 2 theta_00(2 tau, 0) theta_00(2 tau, 2 z) $
等倍角公式，以及 Jacobi 导数公式 $theta'_11(tau, 0) = -2 pi eta(tau)^3$。在生成元 $S$、$T$ 及 $S T^2 S$ 下，eta 函数、Kac theta 函数与特征标 $a, b in lr(\{0, 1\})$ 的 Mumford theta 函数都满足显式的模变换公式；偶数水平的相应公式由二次 Gauss 和给出。

最后考虑由 Atkin–Lehner 对合扩充得到的算术群。

#definition[月影群][设 $N in bb(N)$。对每个精确除数 $e parallel N$ 及相应的 Atkin–Lehner 整矩阵 $M$，作行列式为一的重标度 $W_e = e^(-1 slash 2) M in op("GL")_2(bb(R))$。所有这样的 $W_e$ 构成的子群记作 $Gamma_0(N)^+$，称为水平 $N$ 的月影群。]

恒有 $Gamma_0(N) subset Gamma_0(N)^+$，且指数为 $[Gamma_0(N)^+ : Gamma_0(N)] = 2^(omega(N))$，其中 $omega(N)$ 是 $N$ 的不同素因子个数。当 $N$ 无平方因子时，$Gamma_0(N)^+$ 恰为 $Gamma_0(N)$ 在 $op("GL")_2(bb(R))$ 中的行列式为一的正规化子；其射影像为余有限的 Fuchsian 群，且只有一个尖点轨道。此时 $X_0(N) -> X_0(N)^+$ 是次数 $2^(omega(N))$ 的 Galois 覆盖，并满足 Riemann–Hurwitz 公式
$ 2 g(X_0(N)) - 2 = 2^(omega(N)) (2 g(X_0(N)^+) - 2) + R. $
椭圆轨道的稳定子阶只取 $1, 2, 3, 4, 6$ 五个值，其中二阶轨道的个数可由 Hurwitz 类数与迹为零的 Atkin–Lehner 矩阵的分类显式计算。结合 Gauss–Bonnet 面积公式与椭圆亏格之和，便得到 $X_0(N)^+$ 亏格的可计算有理表达式，并可与由函数域定义的代数亏格相等同。

#theorem[素数水平月影群的低亏格分类][对素数 $p$，$g(Gamma_0(p)^+) <= 3$ 当且仅当 $p$ 属于下列四组之一：
$ lr(\{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 47, 59, 71\}), $
$ lr(\{37, 43, 53, 61, 79, 83, 89, 101, 131\}), $
$ lr(\{67, 73, 103, 107, 167, 191\}), $
$ lr(\{97, 109, 113, 127, 139, 149, 151, 179, 239\}), $
它们分别对应亏格 $0, 1, 2, 3$。特别地，$p > 239$ 时亏格至少为 $4$。]

#proof[将椭圆轨道计数代入亏格的有理公式，逐个素数计算即可；四个列表外的素数给出非负亏格中的更大值。]
