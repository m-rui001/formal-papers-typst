== 经典正交多项式：Jacobi 族及其特例

设 $K$ 为特征零的域，$alpha, beta in K$。

#definition[经典 Jacobi 多项式][
$ P_n^((alpha, beta))(X) = sum_(k=0)^n binom(alpha + n, k) binom(beta + n, n - k) lr((frac(X - 1, 2)))^(n - k) lr((frac(X + 1, 2)))^k . $
]

它满足反射对称 $P_n^((alpha, beta))(-X) = (-1)^n P_n^((beta, alpha))(X)$，次数不超过 $n$，且当 $k + n + alpha + beta + 1 != 0$ 对所有 $k < n$ 成立时次数恰为 $n$；首项系数以及按 $lr((X - 1)/2)$ 的幂展开由 Chu–Vandermonde 恒等式给出。导数与参数平移相容：
$ (P_n^((alpha, beta)))^((k)) = frac((n + alpha + beta + 1)_k, 2^k) P_(n - k)^((alpha + k, beta + k)) , $
其中 $(a)_k$ 为升 Pochhammer 记号。参数平移、乘以 $lr((X plus.minus 1)/2)$ 的公式以及三项递推在 $K[X]$ 中成立，只需相应分母非零；在边界 $alpha = -1$ 处，$P_(n + 1)^((-1, beta))$ 被 $X - 1$ 整除。

#theorem[Jacobi 微分方程][
$ (1 - X^2) y'' + (beta - alpha - (alpha + beta + 2) X) y' + n (n + alpha + beta + 1) y = 0 $
以 $P_n^((alpha, beta))$ 为解；若上述非共振条件成立，则它在次数不超过 $n$ 的多项式解中张成整个解空间。
]
#proof[对定义式逐项求导，用 Chu–Vandermonde 恒等式比较系数即得微分方程；把低次解按 $X^k$ 展开，递推关系在非共振条件下迫使 $k < n$ 的系数全为零。]

以下设 $alpha, beta in bb(R)$，$-1 < alpha$，$-1 < beta$，权函数 $w_(alpha, beta)(x) = (1 - x)^alpha (1 + x)^beta$。Rodrigues 公式 $w_(alpha, beta)(x) P_n^((alpha, beta))(x) = frac((-1)^n, 2^n n!) frac(dif^n, dif x^n) lr([(1 - x)^(alpha + n) (1 + x)^(beta + n)])$ 对任意实参数成立。

#theorem[正交性与范数][
对 $m != n$ 有
$ integral_(-1)^1 w_(alpha, beta)(x) P_m^((alpha, beta))(x) P_n^((alpha, beta))(x) dif x = 0 , $
而 $n$ 次平方范数有 Gamma 函数闭式；$alpha = beta = 0$ 时它化为 $2 / (2n + 1)$。
]
#proof[把微分方程写成自伴形式，对两个次数不同的解分部积分，边界项因端点指数为正而消失；范数公式由 Rodrigues 公式反复分部积分得到。]

#theorem[零点与交错][
$P_n^((alpha, beta))$ 在 $(-1, 1)$ 内恰有 $n$ 个单实根。将其递增排列为 $x_(1, n) < dots < x_(n, n)$，则
$ x_(k, n + 1) < x_(k, n) < x_(k + 1, n + 1) , $
且 $P_n^((alpha, beta))$ 在相邻零点之间严格变号；最大零点随 $n$ 严格递增并趋于 $1$，并满足 $1 - x_(n, n) <= 2 (alpha + 1) / (alpha + beta + 2n)$。
]
#proof[正交性说明次数低于 $n$ 的多项式不可能有 $n$ 个变号点，故零点恰为 $n$ 个且落在开区间内；相邻次数的多项式互素并满足交错条件，由此得到严格交错与符号交替；极端零点的界由端点归一化多项式的乘积分解与符号估计给出。]

#theorem[Gauss–Jacobi 求积][
以 $n$ 个零点为节点、以 Lagrange 基多项式的加权积分为权 $lambda_(j, n)$，则对每个次数小于 $2n$ 的实多项式 $p$，
$ integral_(-1)^1 w_(alpha, beta)(x) p(x) dif x = sum_(j=1)^n lambda_(j, n) p(x_(j, n)) , $
且所有权为正；次数低于 $n$ 的 Jacobi 多项式关于该离散测度仍然正交。
]
#proof[把 $p$ 除以节点多项式写成 $p = q P_n + r$，对 $q P_n$ 用正交性，对 $r$ 用 Lagrange 插值；权的正性来自它等于相应基多项式的加权平方范数。]

把两端点并入节点，得到 $(n + 2)$ 点 Gauss–Jacobi–Lobatto 公式，它对次数不超过 $2n + 1$ 的多项式精确，端点权有 Gamma 闭式，误差由最佳一致逼近控制。

#theorem[完备性][
归一化多项式 $p_n = P_n^((alpha, beta)) / norm(P_n^((alpha, beta)))$ 构成 $L^2(w_(alpha, beta) dif x)$ 的一组 Hilbert 基；若 $f$ 与所有 $P_n^((alpha, beta))$ 正交，则 $f$ 几乎处处为零。
]
#proof[指数权可积，故多项式在该 $L^2$ 中稠密；Gram–Schmidt 正交化保持多项式空间不变，于是得到正交归一基。]

对称情形 $alpha = beta = lambda - 1/2$ 给出 Gegenbauer 多项式，其完备性是上述结论的特例。Legendre 情形 $alpha = beta = 0$ 有 Rodrigues 公式 $2^n n! P_n(X) = frac(dif^n, dif X^n) (X^2 - 1)^n$、Bonnet 递推与端点值 $P_n(1) = 1$；在 $[-1, 1]$ 上有 Szegő 界 $abs(P_n(x)) <= 1$，Christoffel 常数为 $m^2 / 2$。归一化 Legendre 多项式的高阶导数按指标奇偶性展开，系数非负。Laguerre 多项式 $L_n(X) = sum_(k=0)^n (-1)^k binom(n, k) / k! X^k$ 满足 $X L_n'' + (1 - X) L_n' + n L_n = 0$ 与三项递推，其乘积可按线性化系数展开，Laplace 变换给出超几何闭式。

在有界区间 $(a, b)$ 上，Klibanov 基 $psi_n(theta) = P_n(theta) e^(theta - (a + b) / 2)$ 构成 $L^2(a, b)$ 的正交归一 Hilbert 基，其中 $P_n$ 由平移单项式在权 $e^(2 (theta - (a + b) / 2))$ 下正交化得到；导数矩阵 $S_(m, n) = integral_a^b psi_m(theta) psi_n'(theta) dif theta$ 为上三角且对角元为 $1$，故任意阶截断的行列式为 $1$。

界与渐近方面，Sonin 能量函数 $E(x) = P_n^((alpha, beta))(x)^2 + frac(1 - x^2, n (n + alpha + beta + 1)) ((P_n^((alpha, beta)))'(x))^2$ 的导数有显式符号，由此得到 Szegő 端点极大定理：当 $-1/2 <= op("max")(alpha, beta)$ 时 $abs(P_n^((alpha, beta))(x)) <= binom(op("max")(alpha, beta) + n, n)$，且在端点取到；阈值 $-1/2$ 是尖锐的。Chow–Gatteschi–Wong 的 Bernstein 型不等式给出内点导数界。在复平面上，外部 Darboux–Szegő 渐近把首一 Jacobi 多项式写成 Joukowsky 逆映射的幂与外因子的乘积，余项为 $O(n^(-1))$；Legendre 多项式的内点渐近余项为 $O(k^(-3/2))$。对称 Jacobi 多项式的 Fourier 变换由 Bessel 函数表示。连接公式、Schläfli 围道积分与终止超几何求和（Chu–Vandermonde、Pfaff–Saalschütz、Dougall）提供了统一的证明工具。
