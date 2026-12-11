== 算术函数的乘法结构与若干变体

设 $R$ 为交换环。取值于 $R$ 的算术函数在 Dirichlet 卷积 $(f * g)(n) = sum_(d divides n) f(d) g(n/d)$ 下构成交换环，其单位元 $delta$ 满足 $delta(1) = 1$ 而在其余处为 $0$。若 $h$ 完全乘法，则逐点乘 $f mapsto f dot h$ 是该环的自同态；对完全加法的权 $w$，$D_w : f mapsto f dot w$ 是环的导子，取 $w = log$ 时得到 $D_(log)(zeta) = Lambda * zeta$。乘法函数在 $f(1)=1$ 时有唯一的卷积逆，且逆仍为乘法函数。

移位素数幂函数 $phi^+(n) = product_(p divides n) (phi(p^(v_p(n))) + 1)$ 与 $sigma^+(n) = product_(p divides n) (sigma(p^(v_p(n))) + 1)$ 亦为乘法函数，对 $n > 1$ 有 $sigma(n) < sigma^+(n) < 2^(omega(n)) sigma(n)$。

#proposition[扭曲与 Möbius 反演][若 $h$ 完全乘法，则 $(f * g) dot h = (f dot h) * (g dot h)$；因而 $f * (zeta dot h) = g$ 当且仅当 $f = g * (mu dot h)$。]

#theorem[Piltz 因子函数][令 $d_k = zeta^(ast k)$，则 $d_k(n)$ 是乘积为 $n$ 的有序 $k$ 元组的个数。$d_k$ 为乘法函数，$d_(k+1)(p^alpha) = binom(alpha + k, k)$，且对 $k >= 1$、$x >= 1$ 有 $ sum_(n <= floor(x)) d_k(n) <= 3^(k-1) x (log(2x))^(k-1) $。]

与之平行，MacMahon 的非平凡因子函数 $c_L = (zeta - delta)^(ast L)$ 计数 $n$ 的长度为 $L$ 的有序非平凡因子分解，并满足
$ c_L(n) = sum_(k=0)^L (-1)^k binom(L, k) product_(p divides n) binom(v_p(n) + L - k - 1, v_p(n)) $。
Kalmár 函数 $f$ 是有序因子分解的总数，由 $f(1) = 1$ 与 $f(n) = sum_(m divides n, m < n) f(m)$ 唯一确定，且 $f(p^c) = 2^(c-1)$，在平方自由数上取有序 Bell 数。

#theorem[素因子和与素数分拆][设 $B(n) = sum_(p divides n) v_p(n) p$，$beta(n) = sum_(p divides n) p$。则 $B$ 完全加法，$beta$ 加法且 $beta(n) <= B(n) <= n$，其中 $B(n) = n$ 当且仅当 $n$ 为素数或 $n = 4$。记 $kappa(m)$ 为 $m$ 分拆成素数的方案数，则 $lr(\{ n >= 1 | B(n) = m \})$ 与这些分拆一一对应，并且 $ log kappa(m) tilde.eq 2 pi sqrt(m / (3 log m)) $。]

#theorem[Euler 函数的两类变体][Schemmel 函数 $S_k(n)$ 是模 $n$ 下使 $a, a+1, dots, a+k-1$ 均为单位的剩余类个数。它是乘法函数，$S_k(p^r) = p^(r-1)(p-k)$，故 $S_k(n) > 0$ 当且仅当 $n != 0$ 且 $n$ 的每个素因子都大于 $k$。Nagell 函数 $theta(n, k)$ 是模 $k$ 下使 $x$ 与 $n - x$ 均为单位的剩余类个数，它对模数互素乘法，$theta(n, p^e) = p^(e-1) cases(p - 1 & "若" p divides n, p - 2 & "否则") $；对 $k != 0$，$theta(n,k) = 0$ 当且仅当 $k$ 为偶数而 $n$ 为奇数。]

#theorem[无幂因子数的计数][设 $Q_k(X)$ 为不超过 $X$ 且不被任何素数的 $k$ 次幂整除的正整数个数，$k >= 2$。则 $ Q_k(X) = X / zeta(k) + O(X^(1/k)) $，从而这类数的密度为 $1/zeta(k)$；其示性函数的 Dirichlet 级数为 $ sum_(n >= 1) mu^((k))(n) n^(-s) = zeta(s)/zeta(k s) $（$s > 1$）。猜想余项可改进为 $O(x^(1/(2k) + epsilon))$。]

在倒数方向，$sigma_(-1)(n) = sum_(d divides n) 1/d = sigma_1(n)/n$ 是乘法函数，其各阶矩之和均不超过 $C_k N$。Euler 函数超乘法，即 $phi(a) phi(b) <= phi(a b)$，由此得到 Landau 界 $sum_(l=1)^N 1/phi(l) <= 4 log(e N)$。

Ramanujan 和由 Kluyver 公式 $c_n(m) = sum_(d divides op("gcd")(n, m)) d mu(n/d)$ 给出，它等于本原 $n$ 次单位根上的指数和，并满足 $ zeta(s) sum_(i >= 1) c_i(n)/i^s = sum_(d divides n) d^(1-s) $（$s > 1$）。级数 $sum_k mu(k)/k = 0$ 收敛当且仅当对每个 $m >= 1$ 有 $sum_n c_n(m)/n = 0$。

对加法函数，Turán–Kubilius 不等式给出 $ sum_(n <= N) norm(f(n) - A_f(N))^2 <= 118 N B_f(N) $，其中 $A_f$、$B_f$ 分别为素数幂上 $f(q)/q$ 与 $norm(f(q))^2/q$ 的和。Saffari 的渐近展开断言，对每个 $r$ 有 $ sum_(k <= n) omega(k) = n log log n + B n + sum_(j=1)^r c_j n/(log n)^j + O(n/(log n)^(r+1)) $。

在条件性结果方面，若 Riemann 假设不成立，则存在任意大的巨量过剩数违反 Robin 不等式。Bombieri–Vinogradov 定理给出 $pi(y; q, a)$ 对 $q <= sqrt(x)/(log x)^B$ 的一致逼近，并推出 Halberstam 的二阶矩估计 $ sum_(p <= T) (omega(p-1) - log log T)^2 <= C T log log T / log T $。

设 $b >= 2$，记 $P_b(n)$ 为 $n$ 的 $b$ 进制数位之积。则 $P_b(n) <= n$，且当 $n >= b$ 时严格小于 $n$；$P_b(n) = 0$ 当且仅当 $n$ 的某个数位为 $0$，其素因子都小于 $b$。反复迭代 $P_b$ 直至落入 $lr([0, b))$，所需步数称为 $b$ 进制乘性持久性，终值称为乘性数字根；后者是 $P_b$ 的不动点，且迭代过程在到达它之前的每一步都严格下降。

称 $n$ 为 $k$-近完全数，若存在由 $k$ 个真因子组成的集合 $S$ 使 $sigma_1(n) = 2n + sum_(d in S) d$；称 $n$ 为怪数，若它过剩而其过剩量不能表为互异真因子之和。在 $sigma_1(n) < 3n$ 的前提下，$n$ 为怪数当且仅当它过剩且对任何 $k$ 都不是 $k$-近完全数。$70$ 是最小的怪数，也是最小的原始怪数；若 $n$ 为怪数而 $p > sigma_1(n)$ 为素数，则 $n p$ 仍为怪数。

#theorem[真因子和与粗糙数][真因子和 $s(n) = sigma_1(n) - n$ 满足 $s(m p) = p s(m) + sigma_1(m)$（$p divides.not m$）与 $sum_(n <= x) s(n)/n <= x$。若集合 $A$ 的渐近密度为零，则其原像 $s^(-1)(A)$ 仍密度为零，这已对单点集 $A = lr(\{k\})$（$k != 1$）证明。素因子全大于 $w$ 的整数在 $lr([1, x])$ 中所占比例，当 $w$ 趋于无穷时趋于零。]

此外，当 $n$ 为正偶数时，$bb(Q)^times$ 模 $n$ 次幂子群的每个陪集有唯一的 $n$-无幂整数代表；$n = 2$ 时它就是平方自由部分。

尚未解决的问题包括：十进制乘性持久性是否至多为 $11$；原始怪数的无穷性（$70$ 是最小者）；支撑在 $r$ 次幂上的算术函数的 floor 和的余项；以及关于 $sigma_2$ 与 $sigma_0$ 的移位卷积恒等式。
