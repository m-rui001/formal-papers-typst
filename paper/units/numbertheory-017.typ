== Beatty 序列与 Bernoulli 型数

设 $r$ 为实数。自然数 Beatty 序列指 $m mapsto floor(m r)$（$m in bb(N)$），其正指标之像称为正 Beatty 集。对 $0 <= alpha < 1$，特征函数 $chi_alpha (n) = floor((n+1) alpha) - floor(n alpha)$ 只取 $0$ 与 $1$，并与下机械 Sturmian 字一致。对无理 $beta > 1$，有 $chi_(1/beta)(n) = 1$ 当且仅当 $n$ 是某个正指标 Beatty 项；区间 $[a, b)$ 内正指标 Beatty 项的个数由两端的累计计数之差给出。

#definition[正 Beatty 集与共轭对][
对实数 $r$ 记 $B(r) = lr(\{ floor(k r) | k in bb(N), k >= 1 \})$。称 $r, s > 1$ 构成 Hölder 共轭对，若 $r^(-1) + s^(-1) = 1$。
]

#theorem[Rayleigh 分划定理][
设 $(r, s)$ 为无理的 Hölder 共轭对。则 $B(r)$ 与 $B(s)$ 不交，且 $B(r) union B(s) = bb(N)_(>0)$；每个正整数恰以唯一的正指标出现在这两个序列之一中。
]
#proof[
对 $x > 0$，等式 $floor(m r) = x$ 等价于 $m = ceil(x / r)$，故 $x$ 至多出现一次。区间内 Beatty 项的精确计数与 $r^(-1) + s^(-1) = 1$ 相加即得覆盖。
]

若 $alpha > 1$ 无理，则 $N in B(alpha)$ 当且仅当 $N / alpha$ 的小数部分大于 $1 - 1/alpha$，且满足此条件的指标唯一，为 $floor((N+1)/alpha)$。

Fraenkel 给出一族互补参数：对自然数 $a$ 令 $alpha_a = (2 - a + sqrt(a^2+4)) / 2$、$beta_a = alpha_a + a$，则 $(alpha_a, beta_a)$ 是 Hölder 共轭对，$alpha_a$ 无理，且 $floor(m beta_a) = floor(m alpha_a) + a m$。$a = 1$ 时它们是黄金比 $phi$ 与 $phi^2$，即经典 Wythoff 对 $a(n) = floor(n phi)$、$b(n) = floor(n phi^2)$；它满足 $a(a(n)) = a(n) + n - 1$（$n >= 1$）与 $a(b(n)) = 2 a(n) + n$，交换两列的 Wythoff 变换是对合。Hofstadter 的嵌套递归序列 $G(0) = 0$、$G(n+1) = n + 1 - G(G(n))$ 的闭式为 $G(n) = floor((n+1)/phi)$，因而单调且相邻项之差至多为 $1$。

#theorem[Skolem–Bang 不交定理][
设 $alpha, beta > 1$ 无理。则 $B(alpha) inter B(beta) = emptyset$ 当且仅当存在正整数 $r, s$ 使 $r / alpha + s / beta = 1$。
]

包含关系也有相应的判别；例如 $B(phi^3) subset B(phi)$，但 $phi^3$ 不是 $phi$ 的整数倍。

当 $1/(k+1) < alpha < 1/k$ 时，每个自然数在正指标序列 $n mapsto floor(n alpha)$ 中的重数只能是 $k$ 或 $k+1$。Möbius 约化 $alpha mapsto alpha/(1 - k alpha)$ 保持无理性并把斜率送到大于 $1$ 的范围；迭代 $k$ 次得到约化斜率 $beta$ 后，重数为 $k+1$ 的值恰为 $B(beta)$ 的项，重数为 $k$ 的正整数恰为共轭斜率 $beta/(beta-1)$ 的项。按重数归并两个整数列的运算满足交换律与结合律，且单调序列由其纤维重数唯一确定。将 $m+1$ 份 $bb(N)$ 归并得到序列 $n mapsto floor(n/(m+1))$，而与 $k$ 份 $bb(N)$ 归并使每个值的重数增加 $k$。

以 Zeckendorf 表示 $n = sum_(k in Z(n)) F_k$ 定义后继移位 $sigma(n) = sum_(k in Z(n)) F_(k+1)$ 与前驱移位 $tau(n) = sum_(k in Z(n)) F_(k-1)$，则 $floor((n+1) phi) = sigma(n) + 1$、$floor((n+1) phi^(-1)) = tau(n)$，且恒有 $tau(sigma(m) + 1) = m + 1$。下 Wythoff 集由 Zeckendorf 表示的最小指标的奇偶性刻画。

#theorem[Frobenius–Euler 多项式][
设 $F$ 为域，$u != 1$。扭曲差分算子 $Delta_u P (X) = P(X+1) - u P(X)$ 是单射，故对每个 $n$ 存在唯一多项式 $H_n(u, X) in F[X]$ 满足 $Delta_u H_n(u, X) = (1 - u) X^n$。
]
#proof[
由 $H_0(u) = 1$ 及比较系数所得的递归式得到存在性，单射性给出唯一性。
]

这些多项式构成 Appell 序列：$H_n(u, X+y) = sum_(k=0)^n binom(n,k) y^(n-k) H_k(u, X)$，并满足求导与反射恒等式；$u = -1$ 时回到经典 Euler 多项式。指数生成级数满足 $cal(H)(u, x; X) = cal(H)(u; X) e^(x X)$ 与 $(e^X - u) cal(H)(u, x; X) = (1 - u) e^(x X)$。复核 $K(u, x, z) = (1-u)/(e^z - u) e^(x z)$ 在 $z = 0$ 处解析，其 Taylor 系数为 $H_n(u, x)$，并在 $norm(z) < log(1 + norm(1-u)/2)$ 内绝对收敛。

#theorem[Nörlund 高阶 Bernoulli 数][
高阶 Bernoulli 数由 $B_n^((0)) = delta_(n,0)$ 与 $B_n^((r+1)) = sum_(k=0)^n binom(n,k) B_k^((r)) B_(n-k)$ 递归定义。记其指数生成级数为 $cal(B)^((r))(X)$，则在任意交换 $bb(Q)$-代数中有 $cal(B)^((r))(X) = cal(B)(X)^r$ 与 $cal(B)^((r))(X) (e^X - 1)^r = X^r$。
]

特别地 $B_n^((1))$ 是经典 Bernoulli 数，$B_1^((r)) = -r/2$，且阶数可加。复级数在 $norm(z) < 2 pi$ 内绝对收敛到 $(z/(e^z - 1))^r$。带参数族 $d_i$ 的高阶 Nörlund–Bernoulli 多项式由 $e^(s X) product_i cal(B)(d_i X)$ 定义，满足 Appell 加法公式、反射律与乘法定理；完全退化 Bernoulli 数则由 $L_lambda (X) / (e_lambda^1 (X) - 1)$ 的形式展开定义。

#theorem[超调和数][
超调和数由 $H_0^((r)) = 0$、$H_n^((0)) = 1/n$（$n >= 1$）与 $H_n^((r+1)) = sum_(j=1)^n H_j^((r))$ 定义。则对 $r >= 1$ 有 $H_n^((r)) = binom(n+r-1, r-1) (H_(n+r-1) - H_(r-1))$，且当 $norm(z) < 1$ 时 $sum_(n=0)^infinity H_n^((r)) z^n = - log(1-z) / (1-z)^r$。
]

加权和满足 $sum_(k=1)^n k H_k^((r)) = n H_n^((r+1)) - H_(n-1)^((r+2))$。Euler 的解析调和函数 $H_z = psi(z+1) + gamma$ 在自然数处与调和数一致，并满足移位递推；定向奇调和数 $O_n$ 给出半整数恒等式 $H_(n-1/2) - H_(-1/2) = 2 O_n$。其 $q$-模拟满足 Conway–Guy 公式的 $q$-模拟，并在 $q -> 1$ 时回到经典值；复阶解析延拓关于阶参数是整函数。在 $p$-进情形，设 $p$ 为奇素数且 $norm(q - 1) < 1$，Kim 的费米子 $p$-进 $q$-积分给出矩公式 $integral_(bb(Z)_p) x^n dif mu_(-q)(x) = H_n(-q^(-1))$，且 $norm(H_n(-q^(-1))) <= 1$；相应的指数生成级数在 $p$-进指数函数的收敛半径内收敛到 $(1 - (-q)^(-1)) / (exp(t) - (-q)^(-1))$。
