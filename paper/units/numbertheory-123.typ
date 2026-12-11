== 光滑数与 Dickman–de Bruijn 函数

设 $B$ 为正整数。若正整数 $m$ 的每个素因子都不超过 $B$，则称 $m$ 为 $B$-光滑的；记不超过 $X$ 的 $z$-光滑正整数所成的有限集为 $cal(S)(X, z)$，闭区间 $[Y, X]$ 上的相应集合记为 $cal(S)([Y, X], z)$。若 $m$ 的每个素数幂因子 $p^e$ 都不超过 $B_1$，则称 $m$ 为 $B_1$-幂光滑的；若 $e$ 的每个素因子都整除 $R$，则称 $e$ 为 $R$-根光滑的，并记 $[1, H]$ 中这类整数所成的集合为 $cal(E)(R, H)$。这些概念彼此相容：$m$ 为 $B$-光滑当且仅当 $m$ 的最大素因子不超过 $B$；当 $B_1 >= 1$ 时，$m$ 为 $B_1$-幂光滑当且仅当 $m$ 整除 $op("lcm")(1, dots, B_1)$；当 $R$ 与 $e$ 均非零时，$e$ 为 $R$-根光滑当且仅当 $op("rad")(e)$ 整除 $R$。每个非零整数唯一地分解为 $R$-根光滑部分与同 $R$ 互素部分的乘积，也唯一地写成无平方因子核与一个平方数之积。

对有限素数集 $P$、界 $H$ 与实指数 $s$，有限欧拉乘积给出

$ sum_(e in cal(E)_P (H)) e^(-s) <= product_(p in P) sum_(j=0)^H (p^(-s))^j, $

而当 $s > 0$ 时右端可换成 $product_(p divides R) (1 - p^(-s))^(-1)$；特别地，$cal(E)(R, H)$ 上的平方根倒数和被同一乘积在 $s = 1/2$ 处控制。更精细的解析估计依赖除数函数 $tau$ 的矩，这些估计都是无条件的：$tau$ 次乘，对每个自然数 $k$ 有 $sum_(n=1)^M tau(n)^k / n <= (log M + 1)^(2^k)$，并且对任意 $epsilon > 0$ 存在显式常数 $C_epsilon$ 使 $tau(n) <= C_epsilon n^epsilon$。结合 $d / phi(d) = product_(p divides d) p/(p - 1)$ 与平方自由除数的欧拉展开，可得二阶矩 $sum_(d=1)^M tau(d)^2 d / phi(d)^2 <= C (log (M + 2))^4$，以及 Chebyshev–Mertens 型上界 $sum_(p <= M) (log p)/p <= log M + 2$ 与 $sum_(p <= M) 1/p <= log log M + 6$。

#theorem[Rankin 鞍点界][
设 $X >= 0$，$z >= 0$，$sigma > 0$。则

$ abs(cal(S)(X, z)) <= X^sigma product_(p <= floor(z)) (1 - p^(-sigma))^(-1). $

取鞍点指数 $sigma(z, u) = 1 - log(u + 2)/log z$，则当 $z >= 3$、$u >= 0$ 且 $u + 2 <= z^(1/4)$ 时，

$ abs(cal(S)(z^u, z)) <= e^30 z^u (log z)^3 exp(-u log (u + 2) + 3u), $

区间上光滑数倒数和的相应变体同样成立。
]
#proof[
将光滑数按其素因子分解展开成欧拉乘积，并用 $n^sigma$ 控制 $n <= X$ 的贡献；代入鞍点指数后，$sigma >= 3/4$ 处的乘积由素数倒数和的 Mertens 上界控制。
]

#definition[Dickman–de Bruijn 函数][
函数 $rho : bb(R) -> bb(R)$ 在 $u <= 1$ 时取值 $1$，在 $u > 1$ 时满足时滞微分方程

$ u rho'(u) = -rho(u - 1), $

它由逐段递归定义的阶段函数拼接而成。等价地，对 $u >= 1$ 有

$ rho(u) = 1 - integral_1^u rho(t - 1)/t dif t. $
]

函数 $rho$ 在 $bb(R)$ 上连续、处处为正，并且是 $1$-Lipschitz 的；$u rho(u)$ 在 $[1, infinity)$ 上严格递减。其衰减是超指数的：$rho(u) <= exp(-u log u + 2u)$，$rho(u) <= 1/(floor(u)!)$，而对 $u >= 2$ 有双向界

$ c (e/(2 u log u))^u <= rho(u) <= C (e^3/(u log u))^u. $

与之对偶的 Buchstab 函数 $omega(u) = sigma(u - 1)/u$ 满足 $u sigma'(u) = sigma(u - 1)$ 与 $u omega'(u) = omega(u - 1) - omega(u)$，并由 de Bruijn 卷积恒等式 $integral_0^u rho(t) sigma(u - t) dif t = u$ 与 $rho$ 相联系。由此可得总积分 $integral_0^infinity rho(u) dif u = e^gamma$、Laplace 变换 $integral_0^infinity rho(u) e^(-s u) dif u = e^(-E_1(s))/s$（$s > 0$），以及 $omega(u)$ 以指数速率收敛于 $e^(-gamma)$。

#theorem[光滑数计数的 Dickman–de Bruijn 渐近][
对每个固定的 $u >= 1$，

$ lim_(x -> infinity) abs(cal(S)(x, x^(1/u)))/x = rho(u). $

更定量地，存在绝对常数 $C > 0$，使得对所有实数 $x >= y >= 2$ 一致地有

$ abs(abs(cal(S)(x, y)) - x rho(log x / log y)) <= C x / log y. $
]
#proof[
利用光滑整数的素数幂赋值恒等式展开 $sum log n$，再结合 $rho$ 的时滞方程与上述衰减界归纳控制误差。
]

在小素数范围 $2 <= y <= sqrt(log x)$ 内，Ennola 主项

$ M(x, y) = (log x)^(pi(y)) / (pi(y)! product_(p <= y) log p) $

给出更精确的估计 $M(x, y) <= abs(cal(S)(x, y)) <= M(x, y) (1 + theta.alt(y)/log x)^(pi(y))$，其中 $theta.alt(y)$ 为 Chebyshev 函数。其证明依赖加权格点单纯形 $Delta_(bb(N))(w, T) = lr(\{ a in bb(N)^r | sum_i a_i w_i <= T \})$ 的双向体积界

$ T^r/(r! product_i w_i) <= abs(Delta_(bb(N))(w, T)) <= (T + sum_i w_i)^r/(r! product_i w_i), $

以及 $cal(S)(x, y)$ 与权为 $log p$（$p <= y$）的单纯形之间的计数恒等式。

Størmer 数是指使 $n^2 + 1$ 具有不小于 $2n$ 的素因子的正整数 $n$，这等价于 $n^2 + 1$ 不是 $(2n - 1)$-光滑数。若连续乘积 $r(r+1)$ 为 $B$-光滑数，令 $x = 2r + 1$，$D$ 与 $y$ 分别为 $4r(r+1)$ 的无平方因子核与平方部分，则 $x^2 - D y^2 = 1$，而 $D$ 仍为 $B$-光滑数；这样的 $D$ 恰有 $2^(pi(B))$ 个。

#remark[猜想与无条件结果][
Erdős 的二分光滑移位素数猜想断言：对任意非零整数 $a$ 及 $delta, eta > 0$，当 $x$ 充分大时，区间 $(x, 2x]$ 内满足 $p - a > 0$ 且 $p - a$ 为 $x^delta$-光滑的素数个数至少为 $x^(1 - eta)$；其累积形式由二分形式推出，而在 $a = 0$ 时不成立。Pomerance 猜想断言：对 $c in (0, 1)$，不超过 $x$ 且 $p - 1$ 为 $x^c$-光滑的素数个数渐近于 $rho(1/c) pi(x)$。Erdős 第 824 题断言：满足 $1 <= a < b < x$、互素且 $sigma_1(a) = sigma_1(b)$ 的有序整数对的个数 $h(x)$ 对充分大的 $x$ 满足 $h(x) > x^(2 - epsilon)$，这等价于 $lim_(x -> infinity) log h(x)/log x = 2$。Everest–Harman 猜想断言 Størmer 数的渐近密度为 $log 2$。无条件地，在固定的互素剩余类中，不超过 $Y$ 且 $q - 1$ 为 $Y^(23/50)$-光滑的素数 $q$ 构成正比例。
]
