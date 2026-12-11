== Fibonacci 多项式及其亲缘序列

设 $R$ 为半环，$X$ 为不定元。

#definition[Fibonacci 多项式与 Lucas 多项式][
  Fibonacci 多项式 $(F_n(X))_(n in bb(N))$ 与 Lucas 多项式 $(L_n(X))_(n in bb(N))$ 是 $R[X]$ 中分别由

  $ F_0 = 0, quad F_1 = 1, quad F_(n+2) = X F_(n+1) + F_n $

  与

  $ L_0 = 2, quad L_1 = X, quad L_(n+2) = X L_(n+1) + L_n $

  递归确定的两列多项式。
]

两列序列满足同一三项递推，只是初值不同。在非平凡半环上，$F_(n+1)$ 与 $L_n$（$n >= 1$）首一且次数为 $n$，因而 $F_n$（$n >= 1$）非零。$F_(n+1)$ 有二项式展开

$ F_(n+1)(X) = sum_(i=0)^(floor(n/2)) binom(n-i, i) X^(n-2i), $

即 $X^(n-2i)$ 的系数为 $binom(n-i, i)$，其余系数为零。代入 $1$ 分别得到 Fibonacci 数与 Lucas 数；沿半环同态映系数以及在任意点求值都与递归相容。

在交换环上，$F_n(X)$ 正是以 $X$ 和 $-1$ 为参数的 Lucas 序列，并有伴随关系 $L_(n+1) = F_n + F_(n+2)$ 与 $2 F_(n+1) = X F_n + L_n$。形式导数满足 $L_n'(X) = n F_n(X)$ 和 $(X^2 + 4) F_n'(X) = n L_n(X) - X F_n(X)$。

#theorem[基本恒等式][
  设 $R$ 为交换环。对任意 $m, n in bb(N)$，

  $ F_(n+1)^2 - F_(n+2) F_n = (-1)^n, quad F_(m+n+1) = F_(m+1) F_(n+1) + F_m F_n. $

  特别地 $F_m divides F_(m k)$，故 $m divides n$ 时 $F_m divides F_n$；相邻两项 $F_n$ 与 $F_(n+1)$ 互素。若 $K$ 是域，$p in K[X]$ 不可约，$m_0 > 0$ 是使 $p divides F_(m_0)$ 成立的最小正整数，则 $p divides F_n$ 当且仅当 $m_0 divides n$。
]

#proof[前两式由递推分别对 $n$ 与 $m$ 归纳得到；整除性由加法公式反复使用得到，不可约情形再用相邻两项互素推出。]

把指标延拓到整数：$F_(-(n+1)) = (-1)^n F_(n+1)$，$L_(-(n+1)) = (-1)^(n+1) L_(n+1)$。此时三项递推与伴随关系对一切整数指标成立，并且

$ L_n(X)^2 - (X^2 + 4) F_n(X)^2 = 4 (-1)^n. $

在 $X = 1$ 处求值便得到 Fibonacci 数与 Lucas 数的相应范数恒等式。

在复数域上，$F_(n+1)(2 upright("i") X) = upright("i")^n U_n(X)$，$L_n(2 z) = 2 (-upright("i"))^n T_n(upright("i") z)$，其中 $T_n$ 与 $U_n$ 分别是第一类与第二类 Chebyshev 多项式。

#theorem[根的分布][
  对 $n >= 1$，复数 $z$ 是 $F_n$ 的根当且仅当

  $ z = 2 upright("i") cos(((k+1) pi)/n), quad 0 <= k <= n-2. $

  因此 $F_n$ 的根全为纯虚数，虚部落在 $[-2, 2]$ 内；所有 $F_n$（$n >= 1$）的根所成集合的闭包恰为线段 $2 upright("i") [-1, 1]$，而该线段上不属于任何 $F_n$ 的根的点也在其中稠密。
]

#proof[由 $U_(n-1)$ 的根为 $cos((k+1) pi / n)$ 得到第一个结论，再用有理角余弦值的稠密性。]

Fibonacci 多项式的解析性质可以由 Laplace 变换读出。对任意实多项式 $f(X) = sum_k c_k X^k$，积分 $integral_0^infinity e^(-t) f(t) dif t$ 收敛并等于 $sum_k k! c_k$；于是

$ integral_0^infinity e^(-t) F_n(t) dif t = sum_(i=0)^(floor((n-1)/2)) frac((n-i-1)!, i!), quad n >= 1. $

Chebyshev 多项式在 Lucas 数与 Fibonacci 数处也有特殊取值，例如 $T_n(3/2) = L_(2n)/2$、$U_n(3/2) = F_(2n+2)$、$U_n(7/2) = F_(4n+4)/3$，并有沿离散圆周求平均的预解式和的闭式。

特征 2 的情形格外简单。

#proposition[特征 2 下的平方恒等式][
  设 $R$ 为特征 2 的交换环。则 $F_(2n) = X F_n^2$，$F_(2^k) = X^(2^k - 1)$（$k >= 1$），且 $F_(2^k - 1)$ 与 $F_(2^k + 1)$ 都是稀疏多项式的平方，二者之积为 $(X^(2^k - 1) + 1)^2$。
]

事实上在任意交换环上都有 $F_(2n+1) = F_n^2 + F_(n+1)^2$；而在 $bb(F)_2$ 上，$F_(2^k - 1) F_(2^k + 1)$ 等于所有次数整除 $k$ 且不等于 $X$ 的首一不可约多项式之积的平方。称 $p$ 自共轭，若 $p(X+1) = p$；在非平凡的特征 2 交换环上没有奇数次数的自共轭多项式，而在 $bb(F)_2$ 上，$F_(2^k - 1)(X+1)$ 与 $F_(2^k - 1)(X)$（$k >= 4$）不互素。

同一递推还产生若干亲缘序列。Pell 多项式为 $P_n(X) = F_n(2X)$，其伴随的 Pell–Lucas 多项式由 $Q_0 = 2$、$Q_1 = 2X$ 与同一递推确定；在 $1$ 处求值得到 Pell 数与 Pell–Lucas 数。Jacobsthal 数由 $J_0 = 0$、$J_1 = 1$、$J_(n+2) = J_(n+1) + 2 J_n$ 确定，满足 $3 J_n = 2^n - (-1)^n$ 与 $J_(n+1) + J_n = 2^n$，并有指标分裂卷积与加权有限和等恒等式。Leonardo 多项式由 $cal(L)_0 = 1$、$cal(L)_1 = 2X - 1$、$cal(L)_(n+2) = X cal(L)_(n+1) + cal(L)_n + X$ 确定，且 $cal(L)_n = 2 F_(n+1) - 1$。三阶 Jacobsthal 数满足 $J_(n+3)^((3)) = J_(n+2)^((3)) + J_(n+1)^((3)) + 2 J_n^((3))$ 及 $J_(n+2)^((3)) + J_(n+1)^((3)) + J_n^((3)) = 2^(n+1)$，相应的多项式在含有 $X^2 + X + 1$ 的两个不同根的域上有 Binet 型闭式。

对双参数递推 $w_(n+2) = s w_(n+1) + t w_n$，设 $s, t in bb(R)$，$s > 0$，$s^2 + 4t > 0$，记特征根 $phi_(s,t) = (s + sqrt(s^2 + 4t)) / 2$，另一根为 $phi'_(s,t)$，并令 $q = phi'_(s,t) / phi_(s,t)$；此时 $abs(q) < 1$ 且 $q phi_(s,t)^2 = -t$。定义复指标的广义 Fibonacci 数

$ cal(F)_(s,t)(alpha) = (phi_(s,t)^alpha - phi'_(s,t)^alpha) / (phi_(s,t) - phi'_(s,t)), $

它在自然数指标上与 Lucas 序列 $U_n(s, -t)$ 一致。由此定义广义 Fibonomial 系数 $binom(alpha, k)_(s,t)$，以及 $(s, t)$-Catalan 数 $C_n = binom(2n, n)_(s,t) / U_(n+1)(s, -t)$。

#theorem[广义 Fibonomial 系数与 $q$-二项式][
  在上述记号下，对 $k <= n$ 有

  $ binom(n, k)_(s,t) = phi_(s,t)^(k(n-k)) binom(n, k)_q, quad C_n = binom(2n, n)_q phi_(s,t)^(2 binom(n, 2)) frac(1 - q, 1 - q^(n+1)). $
]

#proof[把 $cal(F)_(s,t)(alpha) = phi_(s,t)^(alpha - 1) (1 - q^alpha) / (1 - q)$ 代入阶乘商即可。]

这些量另有 $q$-Pochhammer 分解。特例 $(s, t) = (1, 1)$ 给出 $binom(4, 2)_(1,1) = 6$ 与 $C_2 = 3$，$(s, t) = (3, -2)$ 给出 $35$ 与 $5$；而取 $s^2 + 4t = 0$ 时根比不再严格小于 $1$，说明这一假设不可省。

#corollary[多步 Fibonacci 数的生成函数][
  设 $R$ 为交换环，$m >= 1$。$m$ 步 Fibonacci 数由 $F_0^((m)) = 0$、$F_1^((m)) = 1$ 及 $F_n^((m)) = sum_(j=1)^m F_(n-j)^((m))$（$n >= 2$）确定，其普通生成函数满足

  $ (1 - sum_(j=1)^m X^j) F^((m))(X) = X. $

  $m = 2$ 回到 Fibonacci 数，$m = 3, 4, 5$ 依次为 Tribonacci、Tetranacci、Pentanacci 数。
]
