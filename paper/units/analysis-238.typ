== 多孔介质自相似解与抛物型 Neumann 问题

设 $E$ 为有限维实内积空间，$n = op("dim") E$。多孔介质方程 $partial_t u = Delta(u^m)$（$m > 1$）的基本解由自相似构造给出，其自由边界的位置与质量衰减速率由三个标度指数决定。

#definition[多孔介质标度指数与 Barenblatt–Pattle 解][
  记 $alpha_(n,m) = frac(n, n(m-1)+2)$，$beta_(n,m) = frac(1, n(m-1)+2)$，$kappa_(n,m) = frac(m-1, 2m(n(m-1)+2))$。对 $A > 0$ 与 $t > 0$，令界面半径 $R_(n,m,A)(t) = sqrt(frac(A, kappa_(n,m))) t^(beta_(n,m))$，并定义
  $ B_(m,A)(t,x) = t^(-alpha_(n,m)) op("max")(A - kappa_(n,m) norm(x)^2 t^(-2 beta_(n,m)), 0), quad v_(m,A)(t,x) = frac(m, m-1) B_(m,A)(t,x)^(m-1), $
  二者分别称为 Barenblatt–Pattle 基本解与相应的 Darcy 压力。
]

当 $m > 1$ 时 $alpha_(n,m)$ 与 $beta_(n,m)$ 均为正，并满足 $alpha_(n,m) = n beta_(n,m)$ 与 $(m-1) alpha_(n,m) + 2 beta_(n,m) = 1$；在分母退化为零的临界情形，这些量按约定取零。

#theorem[有限传播、自相似标度与精确方程][
  设 $m > 1$，$A > 0$，$t > 0$。则 $B_(m,A)(t,x) > 0$ 当且仅当 $norm(x) < R_(n,m,A)(t)$，故正性集恰为开球 $lr(\{ x | norm(x) < R_(n,m,A)(t) \})$，且空间切片 $x tack.r B_(m,A)(t,x)$ 连续。对任意 $lambda > 0$ 有
  $ B_(m,A)(lambda t, lambda^(beta_(n,m)) x) = lambda^(-alpha_(n,m)) B_(m,A)(t,x). $
  在正性锥内，$B_(m,A)$ 关于 $t$ 可微、非线性通量 $y tack.r B_(m,A)(t,y)^m$ 在 $x$ 附近光滑，并且
  $ partial_t B_(m,A)(t,x) = Delta_x (B_(m,A)(t,x)^m), quad Delta v_(m,A)(t,x) = - frac(alpha_(n,m), t). $
]

压力的空间切片总是整体 Lipschitz 连续的；当 $m >= 2$ 时基本解的空间切片整体 $frac(1, m-1)$-Hölder 连续，而当 $m > 2$ 时它在自由边界球面的每一点都不可微，说明这一指数已无法改进。切片具有紧支集，故关于 $E$ 上任意加性 Haar 测度可积，且质量精确守恒：$integral_E B_(m,A)(t,x) dif x = integral_E B_(m,A)(1,x) dif x > 0$。

转向齐次 Neumann 边值问题。设 $Omega subset.eq bb(R)^N$ 为开集，$T > 0$，$1 <= p < infinity$。

#definition[抛物柱面上的弱导数、弱 Laplace 算子与初值迹][
  柱面 $Omega times (0,T)$ 上取乘积 Lebesgue 测度 $mu_Q$，当 $Omega$ 有界时它是有限测度。对任意实 Banach 空间 $X$，$W^(1,p)(0,T;X)$ 由 $L^p$ 轨迹及其弱时间导数给出，弱导数算子 $partial_t : W^(1,p)(0,T;X) -> L^p(0,T;X)$ 连续线性。对 $u in W^(2,p)(Omega)$，弱 Laplace 算子 $Delta_w u in L^p(Omega)$ 定义为弱 Hessian 的迹，对 $C^2$ 代表元它几乎处处等于经典 Laplace 算子。若 $T > 0$，则每个 $U in W^(1,p)(0,T;X)$ 有在闭区间上连续的代表，其在 $t = 0$ 处的初值迹存在且唯一；反之，由 $L^p$ 轨迹与其弱导数可构造 $W^(1,p)$ 元素，范数由两者范数之和控制。
]

#definition[齐次 Neumann 相容性][
  称 $u_0 in W^(2,p)(Omega)$ 与齐次 Neumann 边界条件相容，若对一切 $psi in C_c^1(bb(R)^N)$ 成立
  $ integral_Omega lr(chevron.l nabla u_0, nabla psi chevron.r) dif x = - integral_Omega (Delta_w u_0) psi dif x. $
]

当 $Omega$ 有界时，上述条件由紧支测试函数延拓到一切 $psi in C^1(bb(R)^N)$；相容元素对加法与数乘封闭，常值函数总是相容的，而坐标函数 $x tack.r x_1$ 在任何非空有界开集上都不相容。相容性给出弱解的变分表述：方程 $kappa partial_t u - Delta u = f$（$kappa > 0$）在 $Omega times (0,T)$ 上按空间测试函数积分的意义下成立。强解则要求轨迹同时属于 $L^p(0,T;W^(2,p)(Omega))$、$W^(1,p)(0,T;L^p(Omega))$ 与 $L^p(Omega times (0,T))$，这三部分由柱面上的等价类唯一确定。

#theorem[De Giorgi–Moser 临界指数][
  记 $r_N = op("max")(2, 1 + frac(N,2))$，$q_"LSU"(N) = frac(r_N^2, r_N - 1)$。则 $r_N >= 2$ 且 $q_"LSU"(N) >= 4$；当 $N <= 2$ 时 $q_"LSU"(N) = 4$，当 $N >= 2$ 时 $q_"LSU"(N) = frac((N+2)^2, 2N)$。
]

带阻尼的弱解满足 $kappa partial_t u - Delta u + beta u = F$（$beta >= 0$），其定义可分解为有界性、可积性、逐切片等同与变分恒等式。若 $rho$ 满足 $kappa partial_t rho - Delta rho = G$，且 $G$ 的弱时间导数为 $-beta u + F$，则 $u = partial_t rho$ 是以 $kappa^(-1)(Delta_w rho_0 + G_0)$ 为初值的弱解。

#example[抛物面见证与尖锐性反例][
  二维衰减抛物面 $u(x,t) = e^(-t)(1 - norm(x)^2)$ 在单位球上满足 $partial_t u = Delta u - 2 lr(chevron.l x, nabla u chevron.r) + 3 u$，是一致抛物性常数为 $(1,1)$ 的光滑解，并在整个时间半轴上给出 $k = infinity$、$T_"max" = infinity$ 的极大抛物延拓，其各阶导数在闭单位球上具有与时间跨度无关的界。另一族振荡解 $u_m(x,t) = t (m^(-4) cos(m^2 x_1) + m^(-1) x_2)$ 是某个奇异反应算子的光滑解，并满足一致的 $C^(2,1)$ 界。
]

这些见证同时说明：边界正则性结论中的领口包含条件不可去掉，算子在射流紧集上的光滑性以及整体的连续性，分别是内部正则性与极大延拓结论的必要条件。
