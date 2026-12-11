== L 函数的解析结构：乘积、Postnikov 相位与零点分布

#definition[完备 L 函数数据][一个完备 L 函数数据由 Dirichlet 系数 $(a_n)_(n >= 1)$、导数 $q$、实 Gamma 平移多重集与复 Gamma 平移多重集、根数 $w$、完备函数 $cal(L)(s)$ 以及取值于自然数的极点阶函数组成，算术规范的数据还要求 $a_0 = 0$。两个数据 $d_1, d_2$ 的直积 $d_1 * d_2$ 取系数为 Dirichlet 卷积，导数与根数分别为 $q_1 q_2$ 与 $w_1 w_2$，Gamma 平移多重集取两者之和，完备函数逐点相乘，极点阶逐点相加。]

直积以平凡数据为单位元，在算术规范下构成交换幺半群，并与同权的规范变换相容；用 Legendre 倍元公式把每个复平移 $nu$ 拆成实平移对 $nu$ 与 $nu + 1$ 不改变未完备的 L 函数。各项解析性质都对直积封闭：平均系数增长、Dirichlet 级数的一致性、亚纯延拓、函数方程与有限阶均保持，极点阶精确相加，故无需非消去假设，经修正的整函数完备化逐点相乘。$zeta$ 与自身之积是次数为 $2$、在 $0$ 与 $1$ 处有二重极点的例子，与一个在 $0$ 处有单零点的整数据相乘则说明极点阶可以相消。若未完备的 L 函数除 $s = 1$ 外全纯且在 $1$ 处至多有一阶极点，则其典范留数 $r$ 满足 $r = 0$ 当且仅当它在 $1$ 处全纯，且 $(s - 1) L(s)$ 在 $1$ 处补值 $r$ 后成为整函数；配合函数方程、有限阶与平均系数增长，Phragmén–Lindelöf 原理给出竖直带上的多项式增长。

#theorem[主单位群上的截断 p 进对数][设 $p$ 为素数，$kappa >= 2$，$gamma > kappa$，$K >= 1$，并令 $M_K$ 为 $1, dots, K$ 的最小公倍数。截断 p 进对数 $ell(m) = sum_(j < K) c_j m^(j + 1)$ 的系数 $c_j$ 取值于 $bb(Z) slash p^(gamma - kappa) bb(Z)$。若 $gamma + nu_p(M_K) <= kappa (K + 1)$，其中 $nu_p$ 为 p 进赋值，则 $ell$ 把主单位的乘法映为加法，且在模 $p^(gamma - kappa)$ 意义下为单射，从而是双射。]

#proof[展开 $(1 + p^kappa m)(1 + p^kappa n)$ 并代入截断级数，交叉项由 $nu_p(M_K) <= kappa (K + 1) - gamma$ 控制；单射性则由最低次项的系数为单位得到。]

于是每个模 $p^gamma$ 的 Dirichlet 特征都可写成多项式相位：存在 $A < p^(gamma - kappa)$ 使 $chi(1 + p^kappa m) = e(A ell(m))$，其中 $e(x) = exp(2 pi i x)$。把 $m$ 换成 $a^(-1) m$（$a$ 与 $p$ 互素）即得算术级数 $a + p^kappa m$ 上的表示，其相位系数是分母为 $p$ 的幂的有理数。

#lemma[Korobov 双线性 Weyl 和不等式][对实数 $theta_1, dots, theta_K$ 令
$ S = sum_(x < X) sum_(y < Y) e(sum_(j = 1)^K theta_j (x y)^(j + 1)) $
则对每个整数 $s >= 1$，$abs(S)^(4 s^2)$ 不超过 $(X Y)^(4 s^2 - 2 s)$、两个 Vinogradov 型均值 $J_(s, K)(X)$ 与 $J_(s, K)(Y)$ 以及各坐标上的截断倒数距离和之积。]

#proof[对相位作二进分解，用 Linnik–Karatsuba–Vinogradov 均值定理控制解的个数，再对每个坐标的有理逼近应用几何和估计 $abs(sum_(abs(v) <= V) e(alpha v)) <= min(V, 1 slash (2 norm(alpha)))$，其中 $norm(alpha)$ 表示 $alpha$ 到最近整数的距离。]

#theorem[素数幂模扭曲特征和的统一界][对每个素数 $p$ 存在常数 $c_0, C_0 > 0$ 与 $H_0 >= 4$，使得对一切 $gamma$（含 $gamma = 0$ 的平凡特征）以及模 $p^gamma$ 的本原特征 $chi$，当 $H = max(p^gamma, abs(t) + 3) >= H_0$ 且 $N < M <= 2 N$ 时，二进区间上的扭曲和 $sum_(N < n <= M) chi(n) n^(-i t)$ 不超过 $C_0 H^(c_0) N^(1 - delta)$，其中 $delta > 0$ 给出相对平凡界的幂次节省。]

#proof[证明分三个区域：$N$ 相对导数足够大时用 Abel 分部与 Pólya–Vinogradov 界；中等范围用 Postnikov 相位表示把特征和化为双线性 Weyl 和，再用上述引理在足够多的坐标上提取指数节省；小导数而 $abs(t)$ 很大时用 Taylor 展开与 Weyl–van der Corput 差分。]

以此为输入，分部求和给出 $7 slash 8 <= op("Re")(s) <= 2$ 上素数幂模本原 L 函数的 Richert 型竖直带上界，常数只依赖于 $p$；$gamma = 0$ 的情形即 $zeta$ 的无条件上界。

#theorem[zeta 的 Korobov–Vinogradov 无零点区域][存在 $c_0 > 0$，使得对 $H = max(abs(op("Im")(s)), 3)$，只要
$ op("Re")(s) >= 1 - c_0 slash ((op("log") H)^(2 slash 3) (op("log") op("log") H)^(1 slash 3)) $
就有 $zeta(s) != 0$。]

#proof[由竖直带上界出发，结合 zeta 的对数导数与标准的零点检测论证，把零点排除在上述区域之外。]

#theorem[Ingham 零点密度定理][对每个 $epsilon > 0$ 存在只依赖于 $epsilon$ 的常数 $C > 0$，使得对一切模数 $l >= 1$、$1 slash 2 <= sigma <= 1$ 与 $T >= 1$，模 $l$ 的所有 Dirichlet L 函数在 $op("Re")(rho) >= sigma$、$abs(op("Im")(rho)) <= T$ 内的零点按重数计的总数，由只依赖于 $sigma$ 的 Ingham 上界控制，其上界形如 $C (l T)^(A(sigma) + epsilon)$。]

#proof[先用固定模数的四次矩估计与零点检测，把带内零点的个数转化为临界线附近短区间内 L 函数四次积分的下界，再对特征求和。]

其余结论沿同一批工具展开。广义 Riemann–Siegel 函数 $theta(t, chi)$ 满足极坐标恒等式 $e^(i theta(t, chi)) L(1 slash 2 + i t, chi) = Z_chi(t)$ 及对 $q$ 与 $chi$ 一致的 Stirling 竖直渐近，误差为 $O(1 slash t)$；由此得到严格递增趋于无穷的广义 Gram 点序列，相邻 Gram 点若使 $op("Re")(L(1 slash 2 + i g, chi))$ 同号，则其间临界线上有零点；沿 Gram 点列，闭式估计量分别收敛到 $q$、相位与奇偶性，故模数与奇偶性由最终共享的 Gram 点唯一确定。显式公式一侧，对 $x >= 2$ 与 $2 <= T <= x$，半跳跃规范化的 Chebyshev 函数 $psi_0(x)$ 等于 $x - sum_(abs(op("Im")(rho)) <= T) m_rho x^rho slash rho$ 加上由 $x$ 与 $T$ 的对数幂控制的误差，且 $psi_0$ 与 Chebyshev 函数 $Psi(x)$ 相差不超过 $op("log") x$。Stechkin 核不等式给出右半平面上的二阶渐近 $abs(psi(z) - op("log") z + 1 slash (2 z)) <= 1 slash (sqrt(2) abs(z)^2)$，并推出广义的 Stechkin–McCurley 差分不等式；实二次 L 函数的临界线凸性界则给出 $1 slash 4$ 这一可容许的导数指数。二维矩形 Epstein zeta 函数经 theta 级数的象限 Poisson 求和得到模反演、Mellin 表示与解析延拓，并可求出 $s = 0$ 处的值 $1 slash 4$。最后，Klingen–Siegel 定理断言全实数域 $K$ 的 Dedekind zeta 在正偶整数 $2 m$ 处的值是 $pi^(2 m [K : bb(Q)]) slash sqrt(abs(d_K))$ 的正有理数倍，由函数方程即得它在 $1 - 2 m$ 处为非零有理数。
