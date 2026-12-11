== 广义 Dirichlet 多项式、离散分数阶演算与 Dirichlet 型

设 $omega : I -> bb(R)$ 为一族实频率，$J subset I$ 为有限集。对 $xi in bb(R)$，边界指数特征
$ e_xi (t) = exp(-i xi t) $
是一致范数为 $1$ 的有界连续函数，满足 $e_(xi+eta) = e_xi e_eta$、$e_(-xi) = overline(e_xi)$，且不同的频率给出不同的特征。记
$ cal(H)_infinity^J (omega) = "span"_(bb(C)) lr(\{ e_(omega_j) | j in J \}), $
这是广义 Dirichlet 多项式空间；$omega$ 单射时 $lr(\{ e_(omega_j) | j in J \})$ 线性无关并构成无条件基，故维数等于 $J$ 的基数。取 $omega(n) = log n$ 即得普通 Dirichlet 多项式 $sum_(n in J) a_n n^(-i t)$。

#theorem[均值正交性与系数提取][
对任意 $xi in bb(R)$，
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T e^(-i xi t) dif t = cases(1 & "若" xi = 0, 0 & "若" xi != 0). $
若 $omega$ 单射，$D = sum_(j in J) a_j e_(omega_j)$ 且 $m in J$，则
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T D(t) e^(i omega_m t) dif t = a_m, $
从而 $abs(a_m) <= norm(D)_infinity$。
]
#proof[
把积分直接算出并取极限即得正交性。将 $D$ 的展开代入后，除 $j = m$ 外的各项都由正交性消失，剩下的一项给出系数；系数不等式则是取一致范数的直接推论。
]

把 $D$ 延拓为整函数 $F(s) = sum_(j in J) a_j exp(-omega_j s)$。若所有频率非负，则 Phragmén–Lindelöf 原理给出闭右半平面上的逐点界 $abs(F(s)) <= norm(D)_infinity$，因而
$ sup_(op("Re") s >= 0) abs(F(s)) = norm(D)_infinity. $
若某个频率为负，则相应的单项在开右半平面上无界，说明频率非负这一条件不可省去。

设 $G$ 为交换拓扑群。连续同态 $beta : bb(R) -> G$ 的像稠密时称为 Dirichlet 映射；若对每个 $i in I$ 存在连续特征 $h_(omega_i)$ 使 $h_(omega_i)(beta(t)) = e^(-i omega_i t)$，则称 $beta$ 对 $omega$ 适配。稠密性保证这样的特征唯一，$omega$ 单射时 $i mapsto h_(omega_i)$ 也是单射。每个连续特征沿 $beta$ 都由唯一实频率表示，且 $bb(R)$ 的连续特征恰为 $t mapsto e^(-i xi t)$。

#theorem[紧群上的遍历均值公式][
设 $G$ 为紧交换群，$beta$ 为 Dirichlet 映射，$mu_G$ 为 Haar 概率测度。则对任意 $f in C(G, bb(C))$，
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T f(beta(t)) dif t = integral_G f dif mu_G, $
并且拉回保持一致范数：$norm(t mapsto f(beta(t)))_infinity = norm(f)_infinity$。
]
#proof[
先对特征函数验证：特征沿 $beta$ 是指数函数，由均值正交性知极限为它在群上的积分。再用三角多项式的一致稠密性推广到连续函数；范数等式由像的稠密性得到。
]

在适配的紧群上，Bohr 对应
$ cal(H)_infinity^J (omega) arrow.l.r.double C_(E_(omega, J))(G), quad E_(omega, J) = lr(\{ h_(omega_j) | j in J \}) $
是线性等距同构，逆为沿 $beta$ 的拉回。借此，多项式空间的投影常数可写成 Haar 积分，也可与辅助群无关地由遍历均值表示，一般有上界 $sqrt(abs(J))$。若频率在 $bb(Q)$ 上线性无关，则
$ norm(sum_(j in J) a_j e_(omega_j))_infinity = sum_(j in J) abs(a_j), $
单项式基常数等于 $1$，投影常数化为有限维环面上的积分。普通 Dirichlet 多项式的情形可由素数指数向量的截断化为有限素数环面，其单项式基常数等于相应指数集合的 Sidon 常数；整数频率上的投影常数恰为 Lebesgue 常数，$J = lr(\{1, 2\})$ 时为 $4/pi$。

在离散一侧，记 $bb(N)_(x_0) = lr(\{ x_0 + n | n in bb(N) \})$ 为单位步长的离散射线。Cesàro 核 $K_nu (j)$ 是离散分数阶二项式系数，$Gamma(nu) != 0$ 时等于 $frac(Gamma(nu + j), Gamma(nu) Gamma(j + 1))$，一般由二项环上的多重选取给出：零阶时为 Kronecker 符号，一阶时恒为 $1$，正整数阶时化为普通二项式系数。

#definition[因果分数阶和与 Caputo 差分][
对实数阶 $nu$ 与取值于实线性空间的序列 $f$，定义
$ (S^nu f)(n) = sum_(j=0)^n K_nu (n - j) f(j), quad Delta_C^nu x = S^(1 - nu) (Delta x), $
其中 $Delta$ 为单位前向差分。二者都只依赖不超过 $n$ 的前缀，并且对输入序列线性。
]

核的 Chu–Vandermonde 恒等式 $sum_(k=0)^n K_alpha (k) K_beta (n - k) = K_(alpha + beta) (n)$ 对任意实阶成立，故 $S^alpha S^beta = S^(alpha + beta)$，$S^(-nu)$ 是 $S^nu$ 的左逆。

#theorem[Caputo–Volterra 等价与分数阶微积分基本定理][
对任意实阶 $nu$ 与序列 $x$、$f$，
$ Delta_C^nu x = f quad <=> quad x(n) = x(0) + sum_(j=1)^n K_nu (n - j) f(j - 1) quad (n >= 1), $
并且 $S^nu (Delta_C^nu x)(n) = x(n) - x(0)$。特别地，当 $0 < alpha <= 1$ 时，Caputo 方程 $Delta_C^alpha x(1 - alpha + n) = f(x(n)) - x(n)$ 与分数阶 Volterra 求和方程等价，而 $alpha = 1$ 时后者退化为迭代 $x(t + 1) = f(x(t))$。
]
#proof[
把 $x$ 写成常数部分与移位分数阶和之和，再用 $S^nu$ 与 $S^(1 - nu)$ 互为逆的卷积恒等式验证；反向则对 $x - x(0)$ 作同样计算。移位分数阶和在第 $n$ 项恰为 Cesàro 和的第 $n - 1$ 项，故两式互相转化。
]

向后差分一侧同样成立：$nabla$ 分数阶和满足半群律，Riemann–Liouville 差分把上升阶乘幂 $s mapsto (s - x_0)^(overline(beta - 1)) / Gamma(beta)$ 送到 $K_(beta - alpha) (n)$，并把 $s mapsto (s - x_0)^(overline(alpha - 1)) / Gamma(alpha)$ 变为点质量。离散 Laplace 变换把下降阶乘幂 $t^((upsilon - 1))$ 变为 $Gamma(upsilon) / s^upsilon$（$s > 0$）并满足卷积定理；离散 Mittag-Leffler 核在 $abs(lambda) < 1$ 时收敛，并由同一类卷积递推刻画。

线性 Volterra 方程的特征系数为 $c_m = K_(-alpha) (m) - delta_(m, 1) (a - 1)$；带一步延迟时特征符号为 $(1 - b z)(1 - z)^alpha - (a - 1) z$，系数多出 $- b K_(-alpha) (m - 1)$ 一项。稳定区域由曲线
$ B_alpha (t) = frac(sin(alpha pi / 2 + t(1 - alpha / 2)), sin(alpha pi / 2 - t alpha / 2)) $
与纵坐标 $A_alpha (t)$ 界定；在此区域内特征符号在闭单位圆上无零点，方程具有因果 $ell^1$ 预解式与常数变易公式，由此得到平衡点的线性化渐近稳定性。$0 < alpha < 1$ 时不存在非常数的精确周期解。

#definition[Beurling–Deny 型与 Kigami 型 Dirichlet 型][
设 $mu$ 为 $X$ 上的测度，$cal(D)$ 为 $L^2(mu)$ 的稠密线性子空间。对称、非负、闭且对正常收缩满足 $cal(E)(phi compose u, phi compose u) <= cal(E)(u, u)$ 的双线性型 $cal(E)$ 称为 Beurling–Deny 型 Dirichlet 型。有限顶点集 $V$ 上对称、非负、零空间恰由常数函数组成、并对单位截断 $u mapsto min(max(u, 0), 1)$ 满足同一收缩不等式的双线性型称为 Kigami 有限 Dirichlet 型。
]

#theorem[基本不等式与离散实现][
两种情形都满足极化恒等式与 Cauchy–Schwarz 不等式
$ cal(E)(u, v)^2 <= cal(E)(u, u) cal(E)(v, v). $
若测试子空间在 $L^2(mu)$ 中稠密，则弱 Dirichlet Laplace 算子由关系 $cal(E)(u, v) = - lr(chevron.l f, v chevron.r)$ 唯一确定。Kigami 型对正数倍与和封闭；有限图上的每个离散 Laplace 矩阵 $D$ 都给出能量型 $cal(E)(u, v) = - sum_(p, q) D_(p q) u(p) v(q)$，而有限离散空间上的对称非负 Markov 型都给出定义域为全空间的 Beurling–Deny 型。
]
#proof[
极化恒等式把双线性型化为二次型，Cauchy–Schwarz 不等式由非负性得到，唯一性则来自测试子空间的稠密性。离散情形只需直接验证矩阵诱导的型满足零空间条件与收缩条件；两点能量型 $(u(1) - u(0))(v(1) - v(0))$ 是最小的非平凡例子，零型与负型都不满足所需条件。
]
