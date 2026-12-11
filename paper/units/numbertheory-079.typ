== 实二次域的 Shintani 锥分解与锥 zeta 函数

设 $F$ 为实二次域，$sigma_1, sigma_2$ 为它的两个实嵌入。取单位 $epsilon in cal(O)_F^times$，使 $sigma_1(epsilon) > 1$ 且 $sigma_1(epsilon) sigma_2(epsilon) = 1$，以下把 $sigma_1(epsilon)$ 仍记作 $epsilon$。Shintani 锥分解在正象限中取出一块基本区域，使单位 $epsilon$ 的幂把正象限切成互不相交的锥。

#definition[Shintani 锥与边界射线][
对 $epsilon > 1$，由 $(1,1)$ 与 $(epsilon, epsilon^(-1))$ 张成的开锥为
$ C_epsilon = lr(\{ (l_1 + l_2 epsilon, l_1 + l_2 epsilon^(-1)) | l_1 > 0, l_2 > 0 \}) $，
其边界射线为 $D = lr(\{ (x, x) | x > 0 \})$。当 $epsilon > 1$ 时 $C_epsilon$ 与 $D$ 不相交，并且 $C_epsilon$ 可由一组显式不等式刻画。
]

#theorem[基本区域][
对 $bb(R)_+^2$ 中每一点 $p$，存在唯一的整数 $k$，使
$ (epsilon^k p_1, epsilon^(-k) p_2) in C_epsilon union D $。
]

#proof[
沿双曲线 $x y = p_1 p_2$ 移动时，$k$ 的取值使点依次穿过一串相邻的锥，而 $C_epsilon union D$ 恰为其中一个基本区间，唯一性由 $epsilon > 1$ 时该移动的单调性得到。
]

把上述分解搬到代数整数上。记 $C_1$ 为嵌入对落在 $C_epsilon$ 中的代数整数所成的集合，$C_2$ 为落在 $D$ 中的那些，并令 $C = C_1 union C_2$。则 $cal(O)_F$ 中全正元素在 $lr(chevron.l epsilon chevron.r)$ 作用下的每个轨道在 $C$ 中恰有一个代表元。为把 $C_1$ 与 $C_2$ 中的元素写成显式的格点参数，对正整数 $p$ 引入两个平移集：$R_1$ 由 $bb(Q) inter (0,1]$ 中的数对 $(r_1, r_2)$ 组成，满足 $r_1 + r_2 epsilon in (1/p) cal(O)_F$；$R_2$ 由满足 $r_3 in (1/p) cal(O)_F$ 的 $r_3 in bb(Q) inter (0,1]$ 组成。二者都是有限集。

#proposition[格点参数化][
映射 $((r_1, r_2), n_1, n_2) arrow.r.bar p((n_1 + r_1) + (n_2 + r_2) epsilon)$ 给出 $R_1 times bb(N) times bb(N)$ 到 $C_1$ 的双射；$R_2$ 给出 $C_2$ 的类似参数化。两者合起来，便得到全正代数整数的 $lr(chevron.l epsilon chevron.r)$ 轨道与这些格点参数之间的一一对应。
]

格点参数中的平移量正是下列两级数中的平移。

#definition[射线 zeta 级数与锥 zeta 级数][
对 $r > 0$，令
$ Z_(r)(s) = sum_(n=0)^infinity (n + r)^(-2 s) $；
对 $r_1, r_2 > 0$ 与 $epsilon > 1$，令
$ Z_(r_1, r_2, epsilon)(s) = sum_(m, n = 0)^infinity (m + r_1 + epsilon (n + r_2))^(-s) (m + r_1 + epsilon^(-1) (n + r_2))^(-s) $。
]

当 $r > 0$ 且 $op("Re") s > 1 slash 2$ 时第一级数绝对收敛，当 $r_1, r_2 > 0$、$epsilon > 1$ 且 $op("Re") s > 1$ 时第二级数绝对收敛；二者分别在各自半平面上全纯。

要把它们延拓到收敛半平面之外，需把级数写成 Mellin 积分。令
$ g(r, -u) = frac(u e^(-r u), 1 - e^(-u)) $，在 $u = 0$ 处取值为 $1$；又令
$ a(v) = epsilon v + epsilon^(-1) (1 - v) $，并置
$ K(v, u) = frac(g(r_1, -u) g(r_2, -a(v) u), a(v)) $。
射线情形的核减去一阶项 $1 - B_1(r) u$ 后，余项在 $r in [0,1]$、$u in [0,1]$ 上被 $u^2$ 控制。锥情形的核减去二次 Taylor 多项式
$ P_0(v) + P_1(v) u + P_2(v) u^2 $ 后，余项在 $v in [0,1]$、$u in [0, epsilon^(-1)]$ 上被 $C(epsilon) u^3$ 一致控制，其中
$ P_0(v) = a(v)^(-1) $，$ P_1(v) = -B_1(r_1) slash a(v) - B_1(r_2) $，
$ P_2(v) = B_2(r_1) slash (2 a(v)) + B_1(r_1) B_1(r_2) + B_2(r_2) a(v) slash 2 $。而在 $u >= epsilon^(-1)$ 上，核 $K$ 关于 $u$ 指数衰减。

#theorem[Mellin 延拓][
设 $r, r_1, r_2 in (0, 1]$，$epsilon > 1$。把上述核的 Mellin 积分分别在 $u = 1$（射线情形）与 $u = epsilon^(-1)$（锥情形）处分裂，并分别除以 $op("Gamma")(2 s)$ 与 $op("Gamma")(s)^2$，所得积分给出 $Z_(r)$ 与 $Z_(r_1, r_2, epsilon)$ 的延拓；射线延拓在 $op("Re") s > 0$ 上除 $s = 1 slash 2$ 外全纯，锥延拓除 $s = 1 slash 2$ 与 $s = 1$ 外全纯。
]

#proof[
二次与三次余项界使 $u = 0$ 附近的积分在 $op("Re") s > 0$ 上绝对收敛，指数衰减处理 $u -> infinity$ 的尾部；被减去的低阶项给出有限个有理项，其极点由积分与 $op("Gamma")$ 因子补足。
]

在原收敛半平面上，延拓与级数一致：当 $op("Re") s > 1 slash 2$ 时延拓等于 $Z_(r)(s)$，当 $op("Re") s > 1$ 时延拓等于 $Z_(r_1, r_2, epsilon)(s)$。证明只需在积分表示中交换求和与积分。

延拓在 $s = 0$ 处的行为由 Bernoulli 多项式的值给出。

#theorem[特殊值与极点][
设 $r, r_1, r_2 in (0, 1]$，$epsilon > 1$。记射线与锥的延拓分别为 $M_("ray")(r, s)$ 与 $M_("cone")(r_1, r_2, epsilon, s)$。则
$ lim_(s -> 0^+) M_("ray")(r, s) = -B_1(r) $，
$ lim_(s -> 0^+) M_("cone")(r_1, r_2, epsilon, s) = frac(B_2(r_1) + B_2(r_2), 4) (epsilon + epsilon^(-1)) + B_1(r_1) B_1(r_2) $。
此外 $M_("ray")(1, 2) = pi^4 slash 90$，与 $op("zeta")(4)$ 一致；对每个 $r in (0,1]$，当 $s -> (1 slash 2)^+$ 时 $abs(M_("ray")(r, s)) -> infinity$，故 $s = 1 slash 2$ 是真极点。
]

同一批结果还包含短区间上所需的解析估计。区间 $[-a, a]$ 上的一维 Sobolev 不等式用 $f$ 与 $f'$ 的 $L^2$ 范数控制 $C^1$ 函数 $f$ 的逐点大小；把它与带三角帽权的 Dirichlet 多项式的均方估计结合，再对 Euler–Maclaurin 余项与 $op("zeta")'(s)$ 应用 Cauchy 导数估计，即得 $op("zeta")(s)$ 减去其部分和的竖直平移 $L^2$ 界。这些估计构成 $op("Re") s = 1$ 上短区间 $L^1$ 渐近式上界一半的解析输入。
