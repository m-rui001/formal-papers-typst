== Clifford 分析、卷积型极大算子与 David–Journé 的 T(1) 定理

设 $bb(R)_n$ 为由 $e_1, dots.c, e_n$ 生成的实 Clifford 代数，满足 $e_i e_j + e_j e_i = -2 delta_(i j)$。向量 $x in bb(R)^n$ 自然嵌入为其一次向量部分，$bb(R)^(n+1)$ 中的点则嵌入为副向量 $x_0 + sum_(i=1)^n x_(i+1) e_i$。

#definition[Dirac 算子与单演函数][对 $f : bb(R)^n -> bb(R)_n$ 定义左 Euclid Dirac 算子
$ D f (x) = sum_(i=1)^n e_i partial_i f (x) $,
对 $f : bb(R)^(n+1) -> bb(R)_n$ 定义广义 Cauchy–Riemann 算子
$ overline(partial) f (x) = partial_0 f (x) + sum_(i=1)^n e_i partial_(i+1) f (x) $.
若 $f$ 在集合 $s$ 上连续可微且 $D f = 0$（相应地 $overline(partial) f = 0$）在 $s$ 上成立，则称 $f$ 在 $s$ 上左单演（相应地左广义单演）；右算子与两侧单演的定义类似。]

这些算子满足伸缩法则 $D_x (f(c x)) = c (D f)(c x)$ 及标量乘积的 Leibniz 法则，并且 $D(D f) = - sum_i partial_i partial_i f$，即 Dirac 算子的平方给出 Laplace 算子的负值；径向幂函数的 Dirac 导数为 $alpha norm(x)^(alpha - 2) x$，而 $norm(x)^alpha x$ 的 Dirac 导数为 $-(n + alpha) norm(x)^alpha$。

多 Cauchy 核 $E_(k, n)$ 由常数 $C_(k, n)$ 归一化，其中 $C_(0, n) = 0$，$C_(1, n) = 1$，其余各项按阶数的奇偶分别除以 $n - k$ 或 $k - 1$ 递推；$k = 0$ 时核恒为零，$k$ 为奇数时 $E_(k, n)(z) = (C_(k, n) / abs(S^(n-1))) norm(z)^(k - n - 1) z$，偶数阶情形为相应的标量型表达式。

#theorem[多 Cauchy 核的递推与多单演性][设 $n$ 为奇数或 $k < n$，且 $x != y$。则对 $m < k$ 有
$ D_x^m E_(k, n)(y - x) = E_(k - m, n)(y - x) $,
从而 $D_x^k E_(k, n)(y - x) = 0$；对变量 $y$ 作用右 Dirac 算子 $m$ 次则得到 $(-1)^m E_(k - m, n)(y - x)$，故右 $k$ 次作用亦为零。特别地，经典 Cauchy 核 $E_(1, n)(y - x)$ 在 $y != x$ 处左单演。]

#proof[递推关系由核的显式表达式与径向幂的 Dirac 导数公式直接算出，迭代即得各阶关系。]

在 Euclid 球 $B(x_0, R) subset bb(R)^n$（$n >= 1$）上，以 Lebesgue 测度为内部测度、以球面上归一化的 $(n - 1)$ 维 Hausdorff 测度为边界测度并配以单位外法向场，即得到一个 Gauss–Green 边界域。于是对 $F in C(bar(B), bb(R)^n) inter C^1(B, bb(R)^n)$ 且散度在 $B$ 上可积的向量场，有
$ integral_B "div" F dif x = integral_(partial B) chevron.l F, nu chevron.r dif sigma $.
同一框架还给出有界可测 Gauss–Green 域上的向量值 $C^1$ 散度定理与挖去小球后的散度定理；以零向量场代替单位法向场则不满足边界条件。

#lemma[Weyl 正则性][设 $f$ 在开集 $s subset bb(R)^(n+1)$ 上连续可微且左单演，则 $f$ 在 $s$ 的一个邻域上调和，因而在 $s$ 上光滑并实解析。]

#proof[由分解 $overline(partial)(D f) = sum_j partial_j partial_j f$，任一实线性分量 $L(f)$ 满足 $Delta L(f) = L(overline(partial)(D f)) = 0$；再对调和函数应用 Weyl 引理。]

关于权 $e^(-2 phi) dif x$，$D$ 的形式伴随为 $D_phi^* alpha = 2 (overline(D) phi) alpha - overline(D) alpha$，并满足指数共轭公式。分部积分给出 $integral e^(-2 phi) overline(alpha) D u dif x = integral e^(-2 phi) overline(D_phi^* alpha) u dif x$，其标量形式即加权的 Bochner–Kodaira 恒等式。

以下转向拟度量空间上的奇异积分。设 $(X, d, mu)$ 为加倍拟度量测度空间，即 $d(x, z) <= K (d(x, y) + d(y, z))$，拟度量球 $B(x, r) = lr(\{ y : d(x, y) < r \})$ 构成 $X$ 的拓扑基，且 $0 < mu(B(x, r)) < infinity$、$mu(B(x, 2 r)) <= C_d mu(B(x, r))$。非中心极大算子定义为
$ M f (x) = op("sup")_(x in B(y, r)) frac(1, mu(B(y, r))) integral_(B(y, r)) norm(f) dif mu $.

#theorem[加倍拟度量空间上的 Calderón–Zygmund 定理][设 $T$ 为取值于 Hilbert 空间的 $L^2$ 有界线性算子，它在支集之外由算子值核表示，且该核满足拟度量意义下的 Hörmander 条件。则 $T$ 具有弱型 $(1, 1)$ 估计，并对 $1 < p < infinity$ 具有强型 $(p, p)$ 估计，常数只依赖于 $K$、$C_d$ 与核的常数。]

#proof[先由二进 Vitali 覆盖定理得到 $M$ 的弱型 $(1, 1)$ 估计，再由核表示与 Hörmander 条件得到 $T$ 的弱型 $(1, 1)$ 估计；对 $1 < p < 2$ 用常数可显式写出的 Marcinkiewicz 插值，对 $p > 2$ 则用 Hilbert 空间伴随的对偶性。所得 $L^p$ 估计可唯一地延拓到 $L^p$ 上去。]

再设 $E$ 为有限维实赋范空间，$mu$ 为其上的加法 Haar 测度，$d = dim E$。对核 $phi$ 记 $phi_t (x) = t^(-d) phi(t^(-1) x)$，卷积型极大算子为
$ M_phi f (x) = op("sup")_(t > 0) integral_E norm(f(y)) phi_t (x - y) dif mu(y) $,
其符号型变体在积分号内不带绝对值。该算子对平移、正伸缩、反射以及（对径向核的）线性等距等变，下半连续且次可加。

#theorem[分层蛋糕控制与径向单调性][若 $phi >= 0$ 径向递减、可积且 $integral phi dif mu = 1$，则对一切 $f$ 有 $M_phi f (x) <= M f (x)$，其符号型变体对有界可测函数成立。若 $f >= 0$ 与 $phi$ 都径向递减，则 $M_phi f$ 也径向递减。]

#proof[将 $phi$ 按水平集分解为球指标的积分，再用球交体积 $mu(B(x, R) inter B(0, r))$ 关于 $norm(x)$ 的单调性交换积分次序。]

一维情形中，卷积型极大算子不增大有界变差函数的全变差，以及高维的相应估计，被表述为待证的变差猜想。

最后设 $V$ 为非平凡有限维实内积空间。取光滑、径向、非负且积分为 $1$ 的函数 $phi$，其支集含于半径 $1/2$ 的闭球；令 $psi(x) = 2^n phi(2 x) - phi(x)$，$g = psi * psi$，并由 $g$ 在尺度 $s in (1, infinity)$ 上的积分定义紧支光滑的再生核 $Theta$。

#theorem[David–Journé 的 T(1) 定理][设 $T$ 为 $V$ 上由标准光滑核给出的 Calderón–Zygmund 算子，它满足弱有界性，且 $T(1)$ 与其转置算子作用于 $1$ 的结果都属于 $"BMO"(V)$。则 $T$ 延拓为 $L^2(V; bb(C))$ 上的有界算子。]

#proof[对 $b in "BMO"(V)$ 构造连续小波旁积，其核为 $c_psi^(-1) integral_0^infinity integral_V psi_t (x - z) Q_t b (z) phi_t (z - y) dif z dif t / t$；由 Carleson 测度的嵌入定理得旁积的 $L^2$ 有界性，并证明它作用于 $1$ 得到 $b$、其转置作用于 $1$ 为零。减去旁积后归结为 $T_0 (1) = T_0^t (1) = 0$ 的情形，此时用光滑截断、截断的再生展开与双重 Schur 检验得到矩阵衰减，从而得到 $L^2$ 有界性；最后令尺度趋于无穷并作稠密延拓。]
