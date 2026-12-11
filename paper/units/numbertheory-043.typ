== 丢番图逼近：最佳逼近、贪心埃及分数与位移向量

记 $norm(x)_bb(Z) = min_(p in bb(Z)) abs(x - p)$ 为实数到整数格点的距离。

#definition[最佳有理逼近][
设 $xi in bb(R)$，$p in bb(Z)$，$q in bb(N)$ 且 $q >= 1$。若对任意满足 $1 <= q' <= q$ 的 $q' in bb(N)$ 与任意 $p' in bb(Z)$，只要 $(p', q') != (p, q)$ 就有
$ abs(xi - p/q) < abs(xi - p'/q') , $
则称 $(p, q)$ 为 $xi$ 的第一类最佳逼近。若 $abs(q xi - p) < abs(q xi - p')$ 对一切 $p' != p$ 成立，并且对一切 $1 <= q' < q$ 与一切 $p' in bb(Z)$ 有 $abs(q xi - p) < abs(q' xi - p')$，则称 $(p, q)$ 为第二类最佳逼近。若对一切 $1 <= q' < q$ 有 $norm(q xi)_bb(Z) < norm(q' xi)_bb(Z)$，则称 $q$ 为 $xi$ 的最佳逼近分母。
]

第一类最佳逼近必为既约分数，其分子是 $q xi$ 的最近整数；有理数只有有限多个第一类最佳逼近。第二类最佳逼近同时是第一类最佳逼近；反之，若 $q$ 是最佳逼近分母，且 $q >= 2$ 或 $norm(xi)_bb(Z) < 1/2$，则以 $q xi$ 的最近整数为分子的数对是第二类最佳逼近。两类最佳逼近并不等价：$xi = sqrt(2)/2$ 时，$(1, 2)$ 是第一类最佳逼近，却不是第二类最佳逼近。

#theorem[Lagrange 定律][
设 $xi$ 的正则连分数在第 $k$ 步之前未终止，$(p_k, q_k)$ 为其第 $k$ 个渐近分数。则
$ p_k q_(k+1) - q_k p_(k+1) = (-1)^(k+1) , $
第 $k+1$ 个渐近分数的误差严格小于第 $k$ 个的误差，且对一切 $1 <= q < q_(k+1)$ 有 $abs(q_k xi - p_k) <= norm(q xi)_bb(Z)$。若 $xi$ 无理，则每个渐近分数都是第二类最佳逼近；反之，每个第二类最佳逼近都是渐近分数，$q$ 是最佳逼近分母当且仅当它是某个渐近分数的分母。相邻的两个第二类最佳逼近之间若没有其他最佳逼近分母，则其行列式的绝对值为 $1$。
]
#proof[由三项递推与行列式恒等式，对 $q < q_(k+1)$ 作归纳即得误差的最优性；反向刻画则把第二类最佳逼近与渐近分数的交错性相比较。]

在相邻渐近分数之间，中间分数形如 $(p_i + k p_(i+1))/(q_i + k q_(i+1))$，其中 $0 <= k <= a_(i+2)$，$a_(i+2)$ 为相应的部分商。Fatou–Khinchin–Lang 定理断言：若既约分数 $p/q$ 满足 $abs(xi - p/q) < 1/q^2$，则它或是渐近分数，或是相邻渐近分数的中间分数 $(p_k plus.minus p_(k-1))/(q_k plus.minus q_(k-1))$，或是第零个中间分数 $floor(xi) + 1$；严格不等式不可放宽。

设 $theta in (0, 1]$。贪心步 $G(theta) = floor(1/theta) + 1$ 是满足 $1/x < theta$ 的最小正整数 $x$，并且 $theta <= 1/(G(theta) - 1)$。令 $r_0 = theta$，$a_n = G(r_n)$，$r_(n+1) = r_n - 1/a_n$，于是
$ r_m = theta - sum_(i < m) 1/a_i . $

#theorem[贪心埃及分数展开][
对每个 $theta in (0, 1]$，有 $2 <= a_n$、$1/a_n < r_n <= 1/(a_n - 1)$ 与 $a_(n+1) >= a_n^2 - a_n + 1$，因而 $a_n >= n + 2$，级数 $sum_(n >= 0) 1/a_n$ 收敛且
$ sum_(n >= 0) 1/a_n = theta . $
反之，整数序列 $(c_n)_(n >= 0)$ 是某个 $theta in (0, 1]$ 的贪心分母序列，当且仅当 $c_0 >= 2$ 且对一切 $n$ 有 $c_(n+1) >= c_n^2 - c_n + 1$。
]
#proof[由 $1/a_n < r_n <= 1/(a_n - 1)$ 得 $r_(n+1) < r_n^2$，换算成分母即得二次增长，它保证级数收敛，而余项趋于零。反向则逐步用贪心步恢复每个分母。]

#proposition[最佳埃及下逼近][
设 $0 < p < q$ 且 $p divides q + 1$。则 $p/q$ 的贪心分母满足 $a_0 = (q + 1)/p$ 与 $a_(n+1) = q product_(i <= n) a_i + 1$，并且对每个 $m$，贪心和 $sum_(i < m) 1/a_i$ 是 $p/q$ 的唯一最佳 $m$ 项下逼近，即在一切小于 $p/q$ 的 $m$ 项单位分数和中最大，且任何达到同一和的非降正整数组必与 $(a_0, dots, a_(m-1))$ 相同。
]
#proof[关键是两项情形：若 $a_1(a_1 - 1) + 1 <= a_2$ 且 $1/a_1 + 1/a_2 <= 1/x_1 + 1/x_2 < 1/a_1 + 1/(a_2 - 1)$，则 $a_1 + 1 <= x_1 <= 2 a_1 - 1 <= x_2$；一般情形由此归纳。]

更一般地，若正数序列 $a$ 的每个前缀积都不超过非降正数序列 $x$ 的相应前缀积且 $x != a$，则 $sum_i 1/x_i < sum_i 1/a_i$；此处单调性不可省略。特别地，$theta = 1$ 的贪心分母构成 Sylvester 序列 $2, 3, 7, 43, dots$，它在所有满足上述二次增长条件的序列中逐项最小。

#definition[位移向量与 Dirichlet 谱][
设 $N$ 为 $bb(R)^d$ 上的半范数。对 $u in bb(R)^d$ 令 $"dist"_N (u) = inf_(p in bb(Z)^d) N(u - p)$，并令 $m_N (v, T) = min_(1 <= q <= T) "dist"_N (q v)$。若 $q_0 = 1$，分母 $q_n$ 严格递增，$q_(n+1)$ 是使 $"dist"_N (q v)$ 变小的最小分母，且误差 $N(q_n v - p_n)$ 严格递减，则称 $(q_n, p_n)$ 为 $v$ 的最佳逼近序列。短位移向量为 $alpha_n = q_n^(1/d)(q_n v - p_n)$，以 $q_(n+1)$ 取代 $q_n$ 则得长位移向量 $beta_n$。Dirichlet 谱 $bb(D)_(d, N)$ 是所有无理向量 $v$ 的上极限 $limsup_(n -> infinity) N(beta_n)$ 所成的集合。
]

对定半范数，每个非有理向量都存在最佳逼近序列，其分母唯一，分子最终唯一，并且 $N(alpha_n) < N(beta_n) <= gamma_N$，其中 $gamma_N$ 是使 $T^(1/d) "dist"_N (q v) <= gamma$ 对某个 $1 <= q <= T$ 恒成立的最小常数。渐近常数 $gamma_N^"asymp" = sup_v limsup_(T -> infinity) T^(1/d) m_N (v, T)$ 不超过 $gamma_N$，而谱含于 $[0, gamma_N^"asymp"]$。向量 $v$ 相对于 $N$ 坏逼近，当且仅当 $N(alpha_n)$ 一致地远离零。对 $bb(R)^2$ 上的对角二次半范数 $N(u) = sqrt(a u_1^2 + c u_2^2)$，有 $gamma_N^"asymp" <= (4 a c/3)^(1/4)$；取 $(a, c) = (1/100, 1)$ 时 $gamma_N^"asymp" < gamma_N$，说明两个常数确有区别。

最后考虑 $m$ 个实仿射形式在 $n$ 个整数变量中的逼近。设 $A in [0, 1)^(m times n)$，$gamma in [0, 1)^m$，$q in bb(Z)^n$，令 $norm(q) = max_j abs(q_j)$，$chevron.l y chevron.r = max_i norm(y_i)_bb(Z)$。记 $W_(m,n)^gamma (psi)$ 为使 $chevron.l A q - gamma chevron.r < psi(norm(q))$ 对无穷多个 $q$ 成立的矩阵 $A$ 的集合，记 $D_(m,n)^gamma (psi)$ 为使下述条件成立的 $A$ 的集合：对充分大的 $T$ 存在 $q$ 满足 $1 <= norm(q)^n <= T$ 且 $chevron.l A q - gamma chevron.r < psi(T)$。令
$ "Sing"_(m,n)^gamma (kappa) = inter.big_(epsilon > 0) D_(m,n)^gamma (epsilon T^(-kappa)) , $
并称 $union.big_(kappa > 1) "Sing"_(m,n)^0 (kappa)$ 为甚奇异矩阵集。对固定的 $A$，以 $W_(m,n,A)(psi)$ 记相应的移位纤维，并令 $V_(m,n)(psi)$ 为使 $mu_m (W_(m,n,A)(psi)) = 1$ 的矩阵集；发散速率类 $cal(D)_(m,n)$ 由非负非增的 $psi$ 组成，并要求 $sum_(q >= 1) q^(n-1) psi(q)^m$ 发散。

#theorem[非齐次逼近的测度与维数][
设 $m, n >= 1$，$gamma in [0, 1)^m$。
- 若 $sum_(q >= 1) q^(n-1) psi(q)^m < infinity$，则 $mu_(m n)(W_(m,n)^gamma (psi)) = 0$；特别地，$mu_(m n)("Sing"_(m,n)^gamma (1)) = 0$。
- 若 $m n > 1$，则齐次 $1$-奇异矩阵集与甚奇异矩阵集的 Hausdorff 维数相等，并由变分原理给出；此外有 $"dim"_H "Sing"_(m,1)^gamma (n kappa) + m(n - 1) <= "dim"_H "Sing"_(m,n)^gamma (kappa)$。
- Kurzweil 反定理：$inter.big_(psi in cal(D)_(m,n)) V_(m,n)(psi) subset op("Bad")^0 (m, n)$。
- 对无理数 $alpha$ 与 $tau > 0$，双侧均匀非齐次旋转集的 Hausdorff 维数不超过 $(1/tau + 1)/(w(alpha) + 1)$，其中 $w(alpha)$ 为同时逼近指数；若 $w(alpha) > 1$ 且 $0 < tau < 1/w(alpha)$，则单侧集合的 Hausdorff 维数为 $1$。
]
#proof[收敛情形用切片体积估计与 Borel–Cantelli 引理；维数结论来自多列块填充与变分原理；Kurzweil 的构造则对非坏逼近的 $A$ 逐步选取稀疏的分母，使覆盖纤维的测度为零。]

基例与尖锐性如下：$"Sing"_(1,1)^0 (1) = [0, 1) inter bb(Q)$，维数为零；几乎每个列向量属于 $"Sing"_(m,1)^gamma (0)$；对任意 $c > 1$，齐次 Dirichlet 性质 $D_(m,n)^0 (c T^(-1))$ 覆盖整个单位立方体。均匀旋转方面，$cal(U)_0 [alpha] = [0, 1)$，而有理参数给出 $cal(U)_tau [0] = {0}$，说明无理性假设不可去。Fibonacci 割投集建立在 Dirichlet 环 $bb(Z)[tau] = bb(Z) + tau bb(Z)$ 上，其中 $tau^2 = tau + 1$；典范嵌入把 $tau$ 送到黄金比，并给出准加法 $x tack.r y = phi^2 x - phi y$。
