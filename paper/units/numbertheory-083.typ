== Lehmer 序列及其本原素因子

设 $R$ 为交换环，$a_1, a_2, u_1 in R$。以 $u_0 = 0$、$u_1$ 为初值、$u_(k+2) = a_1 u_(k+1) + a_2 u_k$ 定义齐次二阶线性递推序列 $(u_k)_(k >= 0)$。设 $alpha, beta in bb(C)$ 满足 $alpha + beta = a_1$、$alpha beta = -a_2$。若 $alpha beta != 0$ 且 $alpha \/ beta$ 不是单位根，则对一切 $k >= 0$ 有广义 Binet 公式
$ u_k = frac(alpha^k - beta^k, alpha - beta) u_1 . $
反之，当 $alpha != beta$ 且 $a_2, u_1 != 0$ 时，$u_k != 0$ 对一切 $k >= 1$ 成立，当且仅当 $(alpha \/ beta)^m != 1$ 对一切 $m >= 1$ 成立。

#definition[Lehmer 对与 Lehmer 序列][设 $zeta, eta in bb(C)$，$c_1, c_2 in bb(Z)$，称 $(zeta, eta, c_1, c_2)$ 为 Lehmer 对，若 $c_1 = (zeta + eta)^2$，$c_2 = zeta eta$，$(zeta + eta)^2$ 与 $(zeta - eta)^2$ 是互素的非零整数，它们的商不是单位根，并约定取法使 $abs(zeta) >= abs(eta)$。整数 Lehmer 序列 $(tilde(u)_k)_(k >= 0)$ 由 $tilde(u)_0 = 0$、$tilde(u)_1 = 1$ 及
$ tilde(u)_(k+2) = cases(tilde(u)_(k+1) - c_2 tilde(u)_k & "若" k "为偶数", c_1 tilde(u)_(k+1) - c_2 tilde(u)_k & "若" k "为奇数") $
确定；其伴随序列记为 $(tilde(v)_k)$。]

对 Lehmer 对，恒有严格主根模长 $|zeta| > 1$，且 Binet 恒等式给出 $(tilde(u)_k : bb(C)) = (zeta^k - eta^k) \/ (zeta - eta)$（$k$ 为奇数）或 $(zeta^k - eta^k) \/ (zeta^2 - eta^2)$（$k$ 为偶数）。特别地 $tilde(u)_k != 0$ 对一切 $k >= 1$ 成立。又有倍增恒等式 $tilde(u)_(2k) = tilde(u)_k tilde(v)_k$ 与范数恒等式 $tilde(v)_k^2 - c_1 (c_1 - 4 c_2) tilde(u)_k^2 = 4 c_2^k$（$k$ 为偶数）。

#theorem[强整除性][对任意 Lehmer 对及一切 $k, h >= 0$，
$ gcd(tilde(u)_k, tilde(u)_h) = abs(tilde(u)_(gcd(k, h))) . $
特别地，$d divides k$ 时 $tilde(u)_d divides tilde(u)_k$；$gcd(k, h) = 1$ 时 $tilde(u)_k$ 与 $tilde(u)_h$ 互素。此外 $gcd(abs(tilde(u)_k), abs(c_2)) = 1$，而同时整除 $tilde(u)_k$ 与 $tilde(v)_k$ 的素数只能是 $2$。]

#proof[由 Binet 公式把 $tilde(u)_(d r)$ 看作以 $zeta^d, eta^d$ 为特征根的递推序列，再用整数环上的欧几里得算法对指标作归纳，即得最大公因子的指标公式。]

定义分圆 Lehmer 数
$ phi_k(zeta, eta) = product_(1 <= h <= k, gcd(h,k) = 1) (zeta - e^(2 pi i h \/ k) eta) , $
它满足 $product_(d divides k) phi_d(zeta, eta) = zeta^k - eta^k$，故由 Möbius 反演 $phi_k = product_(d divides k) (zeta^d - eta^d)^(mu(k \/ d))$。对 Lehmer 对及 $k >= 3$，后一乘积可换成整数项：$phi_k = product_(d divides k) tilde(u)_d^(mu(k \/ d))$，从而 $phi_k$ 是整数，并且 $tilde(u)_n = product_(d divides n) phi_d$。于是对每个素数 $p$ 有 $sum_(d divides n) nu_p(phi_d) = nu_p(tilde(u)_n)$。$phi_n$ 与 $c_2$ 互素。

#definition[出现秩与进入赋值][对 $m >= 1$ 且 $gcd(m, abs(c_2)) = 1$，令 $rho.alt(m)$ 为使 $m divides tilde(u)_k$ 的最小正指标 $k$；令 $kappa(p) = nu_p(tilde(u)_(rho.alt(p)))$。]

由鸽巢原理，对每个与 $abs(c_2)$ 互素的 $m >= 1$ 存在正指标 $k$ 使 $m divides tilde(u)_k$，故 $rho.alt(m)$ 为正，且 $m divides tilde(u)_k$ 当且仅当 $rho.alt(m) divides k$。

#theorem[出现秩的 Fermat 分类][设 $p$ 为奇素数且 $gcd(p, abs(c_2)) = 1$。则 $rho.alt(p)$ 恰为下列之一：$p$（若 $p divides c_1 - 4 c_2$）、$2 p$（若 $p divides c_1$ 而 $p divides.not c_1 - 4 c_2$），或 $rho.alt(p) divides p - 1$，或 $rho.alt(p) divides p + 1$。此外，$rho.alt(p)$ 的每个素因子 $q$ 都满足 $q <= p$。]

#proof[关键步骤是素数指标同余 $p divides tilde(u)_p - (c_1 - 4 c_2)^((p-1)\/2)$，它由伴随序列的奇指标二项式展开给出；再按判别式 $c_1 - 4 c_2$ 是否为模 $p$ 的平方分类讨论，即得四种可能。]

对奇素数 $p$，提升指数引理给出 $nu_p(tilde(u)_(t d)) = nu_p(tilde(u)_d) + nu_p(t)$，于是 $rho.alt(p^k) = p^(k - kappa(p))rho.alt(p)$；$2$-进情形有平行的公式，基点为 $rho.alt(4) in {4, 8}$。相应地，分圆 Lehmer 数的赋值剖面为 $nu_p(phi_(rho.alt(p) t)) = kappa(p)$（$t = 1$）、$1$（$t = p^e$，$e >= 1$），其余情形为 $0$；$p = 2$ 时按 $rho.alt(4) =rho.alt(2)$ 或 $rho.alt(4) = 2rho.alt(2)$ 分两种形状。

经典 Lucas 序列 $L_m(P, Q)$ 是 Lehmer 序列的特例：当 $m$ 为奇数时 $L_m(P, Q) = tilde(u)_m(P^2, Q)$，当 $m$ 为偶数时 $L_m(P, Q) = P tilde(u)_m(P^2, Q)$。Lucas 对总给出一个 Lehmer 对（必要时交换两个特征根）。若 $p divides.not P$，则 Lucas 序列的出现秩 $m_p$ 等于相应 Lehmer 序列的 $rho.alt(p)$。Carmichael 定理由此读出：$p divides Q$ 时 $p divides.not L_m$；$p divides.not Q$ 时 $p divides L_m$ 当且仅当 $m_p divides m$；$p divides P^2 - 4Q$ 时 $m_p = p$；判别式为模 $p$ 平方时 $m_p divides p - 1$。

#theorem[Stewart 外界因子界][对任意 Lehmer 对及 $k >= 13$，令 $Pi_k = product_(rho.alt(p) = k) p^(kappa(p))$，$lambda_k = abs(phi_k) \/ Pi_k$。则 $abs(phi_k) = lambda_k Pi_k$，且
$ lambda_k divides P^+(k \/ gcd(k, 3)) , $
其中 $P^+$ 表示最大素因子；特别地 $lambda_k = 1$ 或 $lambda_k = P^+(k \/ gcd(k, 3))$。]

#proof[若素数 $p divides phi_k$ 而 $rho.alt(p) != k$，则 $rho.alt(p) divides k$，且 $p$ 必须整除 $k \/ gcd(k, 3)$ 的某个素因子；对这些素数的赋值作精细估计后取乘积即得。]

#theorem[本原素因子定理][设 $(zeta, eta, c_1, c_2)$ 为 Lehmer 对。若 $k >= 5$ 且 $k != 6$，则 $tilde(u)_k$ 有本原素因子，除非符号规范化的三元组 $(k, abs(c_1), c_2)$ 落在有限个例外表之中；这些例外在 $k >= 13$ 时恰为 $17$ 个零散三元组。特别地，$k >= 31$ 时 $tilde(u)_k$ 必有本原素因子；对实 Lehmer 对（$c_1 > 0$ 且 $c_1 - 4 c_2 > 0$），$k >= 13$ 即足够。]

#proof[Stewart 的外界因子界把 $abs(phi_k) > 1$ 化为一个阿基米德下界：把 $log abs(phi_k)$ 按 Möbius 分解为 $phi.alt(k) log abs(zeta)$ 加一个由 $abs(log abs(1 - (eta\/zeta)^d))$ 控制的误差，再用 $tau(r) log(r+1) <= A phi.alt(r)$ 控制除数和；$k >= 13$ 时外界因子界严格小于 $abs(phi_k)$，故 $Pi_k > 1$。小指标与零散情形由初等分类表逐一验证。]

#corollary[Fibonacci 与 Lucas 数列][取参数 $(c_1, c_2) = (1, -1)$，则 $tilde(u)_k$ 即 Fibonacci 数 $F_k$，伴随序列即 Lucas 数 $L_k$。于是对 $n >= 1$，$F_n$ 有本原素因子当且仅当 $n in.not {1, 2, 6, 12}$；对 $n >= 7$，$L_n$ 有奇素数 $p > 5$ 满足 $rho.alt(p) = 2 n$。界 $k >= 13$ 是精确的：$Pi_12 = 1$。]

此外，若 $k >= 5$ 且 $p$ 是 $tilde(u)_k$ 的本原素因子，则 $p != 2$ 且 $k divides p - 1$ 或 $k divides p + 1$；在 Lucas 情形这给出 $m divides ell - 1$ 或 $m divides ell + 1$。实根序列 $U_n(r) = L_n(r, -1)$（$r >= 1$）满足 $alpha_r^(n-2) <= U_n(r) <= alpha_r^(n-1)$，其中 $alpha_r = (r + sqrt(r^2 + 4)) \/ 2$，并同样具有强整除性。
