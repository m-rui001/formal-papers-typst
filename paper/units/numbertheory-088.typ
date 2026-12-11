== 戴德金 eta 函数的乘子、Appell–Lerch 函数与艾森斯坦级数的零点

设 $bb(H)$ 为庞加莱上半平面，$eta(tau)$ 为戴德金 eta 函数。为写出它的模变换律，Knopp 引入修正符号 $epsilon(x)$：当 $x < 0$ 时取 $-1$，其余情形取 $1$。对奇数 $c$ 记 $lr((frac(d, c)))_ast = lr((frac(d, abs(c))))$；对任意整数 $c, d$ 记 $lr((frac(c, d)))_ast = lr((frac(c, abs(d))))$，当 $c, d$ 皆为负时再乘以 $-1$。这些符号与修正符号之间有显式的幂次关系。

#definition[Knopp 乘子][
对 $M = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$，当 $c$ 为奇数时令
$ nu_eta(M) = lr((frac(d, c)))_ast exp(frac(pi i, 12) ((a + d) c - b d (c^2 - 1) - 3 c)) $，
当 $c$ 为偶数时取相应的显式表达式。则 $nu_eta(M)$ 的模为 $1$，并且是 $24$ 次单位根。
]

#theorem[eta 函数的模变换律][
对任意 $M = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 与 $tau in bb(H)$，
$ eta(M dot tau) = nu_eta(M) sqrt(c tau + d) eta(tau) $。
]

#proof[先验证生成元 $T$ 与 $S$ 的情形，再用乘子在左乘 $T$、$S$ 下的上同调关系以及取负矩阵时的规律推到一般矩阵。]

乘子在单位矩阵与 $T$ 处的取值有显式公式，取负矩阵时它与原值相差一个由 $M$ 决定的符号。

水平 $m > 0$ 的 Kac–Wakimoto theta 级数与秩 $1$ Appell–Lerch 函数是 Jacobi 形式理论的基本对象。

#definition[Kac–Wakimoto theta 级数与秩 1 Appell–Lerch 函数][
对实数 $r, m$（$m > 0$）、$tau in bb(H)$ 与 $z in bb(C)$，令
$ theta_(r, m)(tau, z) = sum_(j in bb(Z)) exp(2 pi i m (j + frac(r, 2 m)) z + 2 pi i m (j + frac(r, 2 m))^2 tau) $。
对 $sigma in bb(C)$、实数 $m, s$ 与 $z_1, z_2, t in bb(C)$，令 $Phi_1^((sigma)[m,s])(tau, z_1, z_2, t)$ 为以 $sigma^j$ 为权、以 $z_1, z_2, t$ 的线性式与 $j^2 tau$ 的二次式为指数的双无限和式，并令
$ Phi_2^((sigma)[m,s])(tau, z_1, z_2, t) = Phi_1^((sigma)[m,s])(tau, -z_2, -z_1, t) $，
$ Phi^((sigma)[m,s]) = Phi_1^((sigma)[m,s]) - Phi_2^((sigma)[m,s]) $。
]

这些级数与带特征的 Jacobi theta 函数一致，例如
$ theta_(r, m)(tau, z) = exp(frac(pi i r^2 tau, 2 m) + pi i r z) theta_(00)(2 m tau, m z + r tau) $。高斯恒等式给出
$ theta_(0, m)(tau, 0) = frac(eta(2 m tau)^5, eta(m tau)^2 eta(4 m tau)^2) $，故它在 $z = 0$ 处不为零。指标按 $2m$ 周期，并满足反射律、有理平移律与椭圆位移律；模变换 $T$ 给出乘子 $exp(pi i n^2 / (2 m))$，$S$ 变换把指标按模混合。Appell–Lerch 函数在反对角线 $z_1 = -z_2$ 上消失；$Phi_1^([1,0])$ 在 $z_1 = 0$ 处有简单极点，留数为 $-(2 pi i)^(-1)$，乘以 $theta(tau, z_1)$ 后成为可去奇点；它对 $z_1$ 以 $1$ 为周期，并沿 $tau$ 满足拟周期关系。半周期倍增恒等式与半整数水平的约化一并成立，由此得到仿射李超代数 $hat("sl")(2|1)$ 的分母恒等式。

设 $S_k(Gamma_0(N))$ 为权 $k$ 的尖点形式空间，$S_k^("old")$ 与 $S_k^("new")$ 分别为旧形式与新形式子空间。

#theorem[Atkin–Lehner–Li 分解][
对 $N >= 1$ 有 $S_k(Gamma_0(N)) = S_k^("old")(Gamma_0(N)) plus.o S_k^("new")(Gamma_0(N))$，并且
$ op("dim")_(bb(C)) S_k(Gamma_0(N)) = sum_(M divides N) d(N / M) op("dim")_(bb(C)) S_k^("new")(Gamma_0(M)) $。
]

#proof[每个旧形式块由 $V_e g$（$e divides N / M$）张成，维数为 $d(N / M)$；这些块相互独立且张成整个空间，对水平求和即得。]

新空间的维数等于该水平上特征平凡的归一化本原新形式的个数，莫比乌斯平方卷积给出它的反演公式，维数沿 $M divides N$ 单调。

#theorem[Shimura 维数公式][
对 $N >= 1$ 与整数 $k >= 1$，
$ op("dim")_(bb(C)) S_(2k)(Gamma_0(N)) = frac(2k - 1, 12) psi(N) - frac(1, 2) nu_infinity(N) + c_2(k) nu_2(N) + c_3(k) nu_3(N) + delta(k) $，
其中 $psi(N) = lr([ "SL"_2(bb(Z)) : Gamma_0(N) ])$，$nu_infinity(N)$、$nu_2(N)$、$nu_3(N)$ 分别为尖点、阶 $2$ 与阶 $3$ 椭圆点的个数，$c_2(k) = floor(2 k / 4) - (2 k - 1) / 4$，$c_3(k) = floor(2 k / 3) - (2 k - 1) / 3$，$delta(k)$ 仅在 $k = 1$ 时非零。
]

#proof[把尖点与椭圆点的计数同亏格的黎曼–胡尔维茨公式比较；新空间情形再对水平作莫比乌斯平方卷积。]

奇数权与非正权的尖点形式恒为零，条件 $k >= 1$ 是精确的：在 $(N, k) = (2, 0)$ 处表达式给出 $-1$，而实际维数为 $0$。在无平方因子水平上，归一化的 Atkin–Lehner 算子 $cal(W)_d$ 保持旧空间并可限制到新空间，符号模式与 $lr(\{ 1, -1 \})^omega(N)$ 一一对应，空间按同时符号模式直和分解，并满足相应的迹–维数公式。Yamauchi–Skoruppa–Zagier 迹公式断言：当 $d parallel N$、$d != 1$、$k >= 1$ 时，$op("Tr")_(S_(2k)(Gamma_0(N)))(cal(W)_d)$ 等于 $frac((-1)^k, 2)$ 与 $N / d$ 的 Hurwitz 类数因子及局部因子之积，该迹在 $k$ 中以 $12$ 为周期。Martin 猜想：$lr(\{ op("dim")_(bb(C)) S_2^("new")(Gamma_0(N)) : N >= 1 \})$（它含 $0$）具有渐近密度 $0$。

最后考虑水平 $1$ 上偶数权 $k >= 4$ 的艾森斯坦级数 $E_k$。记 $cal(F)$ 为严格标准基本域：$abs(z) >= 1$ 且 $0 <= "Re" z <= 1 / 2$，或 $abs(z) > 1$ 且 $-1 / 2 < "Re" z < 0$；每条轨道在其中恰有一个代表点。令 $F_k(theta) = exp(i k theta / 2) E_k(exp(i theta))$，$theta in (0, pi)$，它在 $(0, pi)$ 上连续且取实值，其零点与 $E_k$ 在单位圆上的零点一致。Rankin–Swinnerton-Dyer 的估计给出：对偶数 $k >= 12$ 与 $theta in [pi / 3, pi / 2]$，
$ abs(F_k(theta) - 2 cos(k theta / 2)) <= 1 + frac(1, 64) + frac(32, 729) < 2 $，
故 $F_k$ 在 $cos(k theta / 2) = 1$ 处为正，在 $cos(k theta / 2) = -1$ 处为负。

#theorem[Rankin–Swinnerton-Dyer 零点定理][
设 $k >= 4$ 为偶数。$E_k$ 在 $cal(F)$ 中的零点全部落在单位圆弧上；它在 $i$ 处的阶为 $1$（若 $k equiv 2 mod 4$），否则为 $0$，在 $rho$ 处的阶为 $k mod 3$；其余零点均为单零点，其个数为 $floor(k / 12)$，当 $k equiv 2 mod 12$ 时再减 $1$。
]

#proof[把圆弧估计给出的变号与水平 $1$ 的赋值公式比较阶数，即得零点的位置与个数。]

$E_k$ 在 $cal(F)$ 中有唯一的高度最大的零点 $z_0$。当 $k >= 12$ 且 $4 divides k$ 时，Kohnen 的角度界把 $z_0 = exp(pi i phi / 2)$ 的辐角限制在一个显式区间内。换到 $q$ 坐标，$E_k$ 在单位圆盘内的零点都满足 $abs(q) >= abs(q(z_0))$；等号情形是：$k equiv 2 mod 4$ 时唯一最小模零点为 $q(i) = e^(-2 pi)$，$k in lr(\{ 4, 8 \})$ 时为 $q(rho + 1) = -e^(-pi sqrt(3))$，$k >= 12$ 且 $4 divides k$ 时为一对共轭点 $q(z_0)$ 与 $overline(q(z_0))$。除 $k = 8$ 时最大高度零点为二阶外，其余情形均为单零点。特殊值方面，$E_8 = E_4^2$、$E_10 = E_4 E_6$，且
$ E_4 = frac(1, 2) (theta_2^8 + theta_3^8 + theta_4^8) $，于是
$ E_4(i) = frac(3 Gamma(1 / 4)^8, (2 pi)^6) > 0 $；伯努利数的符号 $B_(4 m) < 0$ 与 $B_(4 m + 2) > 0$ 一并成立。
