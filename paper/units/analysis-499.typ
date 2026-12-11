== Koornwinder 多项式、广义 Laguerre 多项式与 Jacobi 乘积公式

设 $P_n$ 为区间 $[-1, 1]$ 上次数为 $n$ 的经典 Legendre 多项式。与在右端点附加质点的 Legendre 权相联系的 Koornwinder 多项式由下式给出。

#definition[Koornwinder 多项式][
对每个 $n in bb(N)$，令
$ K_n(X) = -(1 + X) P_n'(X) + (n^2 + n + 1) P_n(X) in bb(Q)[X] , $
并把它沿 $bb(Q) arrow.r.hook bb(R)$ 嵌入实多项式环，仍记作 $K_n$。
]

其代数性质归结为下述 Legendre 展开。

#lemma[Legendre 展开与端点值][
对任意 $n >= 1$，
$ (1 + X) P_n'(X) = n P_n(X) + sum_(i=0)^(n-1) (2 i + 1) P_i(X) , $
从而
$ K_n(X) = (n^2 + 1) P_n(X) - sum_(i=0)^(n-1) (2 i + 1) P_i(X) . $
因此 $K_n$ 的次数为 $n$，首项系数为 $(n^2 + 1) binom(2 n, n) / 2^n > 0$，并且
$ K_n(1) = 1 , quad K_n(-1) = (n^2 + n + 1) (-1)^n . $
]
#proof[将 $(1 + X) P_n'(X)$ 按 Legendre 基展开并比较系数；端点值由 $P_n(1) = 1$、$P_n(-1) = (-1)^n$ 及上述展开直接读出。]

低次情形可由展开直接算出：$K_0 = 1$，$K_1(X) = 2 X - 1$，$K_2(X) = frac(15, 2) X^2 - 3 X - frac(7, 2)$。

求导展开由一个上三角方程组决定。设 $T = (t_(i j))_(0 <= i, j < n)$，其中 $t_(i j) = 0$ 当 $j < i$，$t_(i i) = i^2 + 1$，$t_(i j) = -(2 i + 1)$ 当 $j > i$；它把 $K_0, dots, K_(n-1)$ 的线性组合换成 Legendre 系数，且 $det T = product_(i=0)^(n-1) (i^2 + 1) > 0$，因而可逆。又由
$ P_m'(X) = sum_(i < m, m + i "为奇数") (2 i + 1) P_i(X) $
可得 $K_n'(X) = sum_(i=0)^(n-1) b_(n, i) P_i(X)$，其中当 $n + i$ 为奇数时 $b_(n, i) = frac(1, 2) (2 i + 1) (n^2 + n + i^2 + i + 2)$。

#theorem[Koornwinder 导数展开][
对任意 $n >= 1$，存在唯一系数向量 $a_n = (a_(n, 0), dots, a_(n, n-1))$ 使
$ K_n'(X) = sum_(k=0)^(n-1) a_(n, k) K_k(X) , $
它恰为上三角方程组 $T a_n = b_n$ 的解；逐点地，对每个实数 $s$ 有
$ (dif)/(dif s) K_n(s) = sum_(k=0)^(n-1) a_(n, k) K_k(s) . $
]
#proof[把 $K_n'$ 的 Legendre 展开与 $K_0, dots, K_(n-1)$ 的展开对照即得上三角方程组；$T$ 的对角元全为正，故解存在唯一。]

#theorem[Koornwinder 正交性与完备性][
在测度 $mu = frac(1, 2) upright("d")x|_([-1, 1]) + delta_1$ 下，
$ integral K_n(s) K_p(s) dif mu(s) = delta_(n, p) norm(K_n)^2 , quad norm(K_n)^2 = frac((n^2 + 1)((n + 1)^2 + 1), 2 n + 1) . $
归一化族 $lr(\{ K_n / norm(K_n) \}_(n in bb(N)))$ 构成 $L^2(mu)$ 的完备正交规范基；在区间上则成立拟正交关系
$ frac(1, 2) integral_(-1)^1 K_n(s) K_p(s) dif s = delta_(n, p) norm(K_n)^2 - 1 . $
]
#proof[区间部分由 Legendre 展开与端点值 $K_n(1) = 1$ 合并得到，完备性则由多项式稠密性推出。]

把 $L^2(mu)$ 分解为区间部分与端点值部分，得到增广乘积空间 $cal(E) = L^2([-1, 1)) times bb(R)$，其内积为 $frac(1, 2) integral_([-1, 1)) u_1(s) v_1(s) dif s + u_2 v_2$；这一分解是等距同构。向延迟区间 $[-tau, 0]$ 作伸缩 $K_n^tau(theta) = K_n(1 + 2 theta / tau)$（$tau > 0$），则 $K_n^tau(0) = 1$，导数展开变为
$ (dif)/(dif theta) K_n^tau(theta) = frac(2, tau) sum_(k=0)^(n-1) a_(n, k) K_k^tau(theta) , $
且增广向量 $cal(K)_n^tau$ 构成 $cal(H)_tau = L^2([-tau, 0)) times bb(R)$ 的完备正交基，范数与 $cal(K)_n$ 相同。

广义 Laguerre 多项式 $L_n^(alpha)$ 满足三项递推
$ (n + 2) L_(n + 2)^(alpha) = (2 n + alpha + 3 - X) L_(n + 1)^(alpha) - (n + alpha + 1) L_n^(alpha) $
与 Pascal 移位 $L_(n + 1)^(alpha) = L_(n + 1)^(alpha + 1) - L_n^(alpha + 1)$，其首项系数为 $(-1)^n / n!$，常数项为 $binom(alpha + n, n)$。当 $alpha > -1$ 时，它们在 $(0, infinity)$ 上关于权 $x^alpha e^(-x)$ 正交，平方范数为 $Gamma(alpha + n + 1) / n!$，故次数低于 $n$ 的多项式都与 $L_n^(alpha)$ 正交。

#proposition[Bailey 乘积恒等式][
设 $K$ 为特征零域。对任意 $n in bb(N)$，
$ L_n^(alpha)(x) L_n^(alpha)(y) = sum_(k=0)^n frac((n - k)!, n!) frac(binom(alpha + n, n - k), k!) (x y)^k L_(n - k)^(alpha + 2 k)(x + y) . $
当 $alpha > -1$ 时，它可改写为 Gamma 归一化形式。
]
#proof[对 $n$ 作归纳，并使用三项递推与 Pascal 移位整理系数。]

指数权下的 Rodrigues 型求导恒等式为
$ (dif^k)/(dif x^k) lr((x^alpha e^(-x) L_n^(alpha)(x))) = frac((n + k)!, n!) x^(alpha - k) e^(-x) L_(n + k)^(alpha - k)(x) , $
由此得到左侧 Riemann–Liouville 分数阶积分
$ I_(0^+)^mu (t^alpha L_n^(alpha))(x) = frac(Gamma(alpha + n + 1), Gamma(alpha + n + mu + 1)) x^(alpha + mu) L_n^(alpha + mu)(x) , $
其任意阶分数阶导数及右侧 Weyl 积分
$ integral_x^infinity frac((t - x)^(mu - 1), Gamma(mu)) e^(-t) L_n^(alpha)(t) dif t = e^(-x) L_n^(alpha - mu)(x) $
也都有同一类型的闭式。

令 $alpha -> infinity$、$z -> z_0$，则有向 Hermite 多项式的标度极限
$ (2 / alpha)^(n / 2) L_n^(alpha)(alpha + sqrt(2 alpha) z) -> ((-1)^n / n!) H_n(z_0) . $
Hermite 多项式的移位对的 Gaussian 积分亦可精确求出：
$ integral_(-infinity)^infinity e^(-s^2 - 2 i v s) H_n(u - s) H_n(u + s) dif s = (-1)^n 2^n n! sqrt(pi) e^(-v^2) L_n^(0)(2 (u^2 + v^2)) . $

Turán 多项式 $Delta_n^(alpha) = (L_n^(alpha))^2 - L_(n-1)^(alpha) L_(n+1)^(alpha)$ 有 Skovgaard 的平方和分解
$ Delta_n^(alpha) = sum_(k=0)^n frac(binom(alpha + n - 1, n - k), (n + 1) binom(n, k)) (L_k^(alpha - 1))^2 , $
故当 $alpha >= 0$ 时它处处非负；其原点归一化形式满足 Szegő 的 Turán 不等式，且在 $x != 0$ 处严格，在 $alpha = -5/2$ 时该结论失效。

在 Gamma 测度下，$Q_n(X) = (-1)^n L_n^(r-1)("rate" X) / sqrt(binom(n + r - 1, n))$ 构成 $L^2$ 的完备正交规范基，其复 Laplace 变换有显式闭式；同样地，Laguerre 函数 $sqrt(k! / Gamma(k + alpha + 1)) L_k^(alpha)(t) t^(alpha / 2) e^(-t / 2)$ 构成 $L^2((0, infinity))$ 的完备正交规范基。加权矩
$ integral_0^infinity e^(-z) z^(alpha + 1) (L_n^(alpha)(z))^2 dif z = (2 n + 1 + alpha) frac(Gamma(n + 1 + alpha), n!) $
以及相邻次与相离次情形均有精确值。径向函数 $psi_(beta, c, n)(r) = r^(beta + 1 / 2) e^(c r^2) L_n^(beta)(-2 c r^2)$ 满足二阶径向方程
$ psi'' = lr((4 c^2 r^2 + 4 c (2 n + beta + 1) + (beta^2 - 1 / 4) / r^2)) psi , $
而在 $beta = 3 / 2$ 时它在整个实轴上光滑并满足清除分母后的方程。

#theorem[Koornwinder 正 Jacobi 乘积公式][
设 $-1 / 2 < beta < alpha$，$n in bb(N)$，$x, y in [-1, 1]$，并令
$ z(x, y, r, psi) = frac((1 + x)(1 + y), 2) + r^2 frac((1 - x)(1 - y), 2) + r sqrt(1 - x^2) sqrt(1 - y^2) cos psi - 1 . $
则存在只依赖于 $alpha, beta$ 的常数 $C_(alpha, beta)$，使
$ frac(P_n^(alpha, beta)(x), P_n^(alpha, beta)(1)) frac(P_n^(alpha, beta)(y), P_n^(alpha, beta)(1)) = C_(alpha, beta) integral_0^1 integral_0^pi P_n^(alpha, beta)(z(x, y, r, psi)) (1 - r^2)^(alpha - beta - 1) r^(2 beta + 1) (sin psi)^(2 beta) dif psi dif r . $
]
#proof[构造双变量平均核并分部积分，径向与角向边界项均消失，再与 Jacobi 多项式的乘积公式比较常数。]

在 $-1 / 2 <= beta <= 0$ 时，相应地有一族支撑在 $[-1, 1]$ 上的概率测度 $mu_(beta, x, y)$，满足矩作用
$ integral P_j^(0, beta)(u) dif mu_(beta, x, y)(u) = P_j^(0, beta)(x) P_j^(0, beta)(y) , $
并关于权 $(1 + t)^beta$ 满足加权不变性。Jacobi 情形的 Liouville 正规形势
$ Phi(theta) = N^2 + frac(A, 4 sin^2(theta / 2)) + frac(B, 4 cos^2(theta / 2)) $
及其一、二阶导数恒等式，为相应的 Bernstein 型不等式提供了分析工具。
