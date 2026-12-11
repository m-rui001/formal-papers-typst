== 素数簇与素数计数的精细估计

设 $k$ 个整系数线性形式为 $L_i (n) = u_i n + v_i$，其中 $u_i >= 1$。称该族#emph[可容许]，若对每个素数 $p$ 都存在整数 $m$，使 $p$ 不整除任何一个 $L_i (m)$；这等价于对每个素数 $p$，同余式 $u_i m + v_i equiv 0 (mod p)$ 的解数严格小于 $p$。可容许性在重新编号与整体平移下保持，并且蕴含 $op("gcd")(u_i, v_i) = 1$。位移族 $n$、$n + 1$ 不可容许，而 $(0, 2, 6)$ 给出可容许的例子。

#definition[二进区间上的素数簇计数][
设 $cal(A) subset.eq bb(Z)$，$cal(P) subset.eq bb(N)$ 为素数集。记
$ cal(A)[x] = \#\{ n in cal(A) : x <= n < 2x \}, quad cal(A)[x; q, a] = \#\{ n in cal(A) : x <= n < 2x, n equiv a (mod q) \}, $
以及素数簇计数
$ cal(N)_(cal(A), m)[x] = \#\{ n in cal(A) : x <= n < 2x, \#\{ i : L_i (n) in cal(P) \} >= m \}. $
Maynard 的良分布假设由 $cal(A)[x; q, a]$ 关于模数 $q$ 的分布估计与各形式 $L_i$ 的素数值计数估计两部分组成。
]

Dickson 猜想断言：对任意单射的可容许位移族 $a_1, dots, a_k$，存在无穷多个 $n$ 使所有 $n + a_i$ 同时为素数，其定量形式允许 $k$ 随 $x$ 增长。$k = 1$ 的情形无条件成立，而位移对 $(0, 1)$ 说明可容许性不可省去。

#proposition[可容许子族的提取][
存在绝对常数 $c > 0$，使任意由 $s >= 5$ 个两两不同且系数互素的线性形式组成的族，都含有基数不小于 $c s / log s$ 的可容许子族。
]
#proof[逐个素数筛去使所有形式同时为零的剩余类，被筛去的比例由 Mertens 第三定理控制。]

分析方面的输入是 Dirichlet 特征均分：Landau–Page 定理断言，对充分大的 $x$ 存在不超过 $exp(c_1 sqrt(log x))$ 的异常模数 $B$，使除该模数之外，带特征的 Chebyshev 和在模数的平方根范围内均分；其证明工具是复合模数上的 Vaughan 四项分解与 Pólya–Vinogradov 界。

#theorem[稠密素数簇定理][
设 $alpha > 0$，$theta in (0, 1)$，整数集 $cal(A)$ 满足关于 $(cal(P), (L_i), B, x, theta)$ 的 Maynard 良分布假设，且形式族 $(L_i)$ 可容许、两两不同。则存在常数 $C, c > 0$，使当 $x$ 充分大且 $m <= c log log x$ 时，
$ cal(N)_(cal(A), m)[x] >= C frac(x, (log x)^k). $
]
#proof[这是 Maynard 的多维筛法定理，由加权筛法作用于良分布序列得到。]

与可容许子族的提取相结合，可把可容许性假设换成“两两不同且系数互素”。两个假设都不能去掉：$L_0 (n) = n$ 与 $L_1 (n) = n + 1$ 在 $n >= 3$ 时不可能同时为素数，而常值形式族在每个 $n$ 处至多给出一个值。

记 $theta(x) = sum_(p <= x) log p$，$psi(x) = sum_(p^k <= x) log p$，$pi(x)$ 为不超过 $x$ 的素数个数。

#theorem[Chebyshev 界与 Mertens 估计][
存在正常数 $c_1, c_2, a, b$，使对一切 $x >= 2$，
$ c_1 x <= theta(x) <= psi(x) <= c_2 x, quad a frac(x, log x) <= pi(floor(x)) <= b frac(x, log x). $
此外，$sum_(p <= x) frac(log p, p) - log x = O(1)$，且 $product_(p <= x) (1 - 1/p)$ 与 $1 / log x$ 同阶。
]
#proof[从恒等式 $log(n!) = sum_(m=1)^n psi(n/m)$ 出发作部分求和，结合 $n!$ 的素因子分解与显式 Euler 乘积估计。]

由素数定理，第 $k$ 个素数满足 $p_k tilde k log k$，前 $k$ 个素数之积 $P_k$ 满足 $log P_k tilde k log k$。令
$ S(x) = sum_(p <= x) log frac(p, p - 1), quad R(x) = S(x) - log log x - gamma, quad Q(x) = S(x) - log log theta(x) - gamma, $
并记 Chebyshev 尾积分
$ H(x) = integral_x^infinity (theta(t) - t) frac(log t + 1, t^2 (log t)^2) dif t. $
Stieltjes–Abel 分部积分给出 $R(x) = frac(theta(x) - x, x log x) - H(x) - sum_(p > x) d_p$，其中 $d_p = log frac(p, p - 1) - frac(1, p)$；由 $log log$ 的凹性还得到 $Q(x) >= -H(x) - sum_(p > x) d_p$。尾积分 $H(x)$ 在 $[2, infinity)$ 上连续、有界并趋于零。

#theorem[Gronwall 定理与 Robin 判据][
记 $G(n) = frac(sigma_1 (n), n log log n)$。则 $limsup_(n -> infinity) G(n) = e^gamma$，并且 $G("lcm"(1, dots, m)) -> e^gamma$。若黎曼猜想成立，则对每个整数 $n > 5040$ 有 $G(n) < e^gamma$；Robin 不等式对所有 $n > 5040$ 成立又等价于黎曼猜想。
]
#proof[上界与下界分别由 Mertens 乘积估计和高度合成数的构造给出；Robin 的判据则把显式公式的误差项与 $sigma_1$ 的乘积展开相比较。]

常数 $e^gamma$ 不可减小，阈值 $5040$ 也不可放宽，因为 $e^gamma < G(5040)$；不等式对 $n = 5041$ 以及一切素数 $p >= 23$ 无条件成立。

#theorem[Schoenfeld 判据与 Mertens 余项的振荡][
无条件地存在常数 $C_0, C_1 > 0$，使 $abs(theta(x) - x) < C_0 x / log x$，且 $p_(k+1) - p_k < C_1 p_k / log p_k$。黎曼猜想成立当且仅当对每个 $epsilon > 0$ 存在 $C > 0$ 使 $abs(theta(x) - x) < C x^(1/2 + epsilon)$ 对一切 $x > 1$ 成立，也当且仅当存在 $X_0 > 0$ 使 $abs(theta(x) - x) < sqrt(x) (log x)^2 / (8 pi)$ 对一切 $x > X_0$ 成立。若黎曼猜想不成立，则存在 $0 < b < 1/2$ 与 $delta > 0$，使 $Q(x)$ 与 $H(x)$ 在任意远处都取得大于 $delta x^(-b)$ 与小于 $- delta x^(-b)$ 的值。
]
#proof[两个等价性来自显式公式的误差估计与零点存在性的反证；振荡结论则是 Landau 振荡定理应用于 $H(x)$ 的 Mellin 变换。]

在黎曼猜想下，$abs(Q(x)) < log x / (3 pi sqrt(x))$，且 $abs(R(x) - Q(x)) < (1 + epsilon) log x / (8 pi sqrt(x))$，其中 $x$ 充分大。
