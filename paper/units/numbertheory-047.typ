== 除数、合数序列与数值半群计数

本节汇集围绕整除关系的若干结果。称自然数 $m$ 为合数，若 $1 < m$ 且 $m$ 不是素数；整数的合数性作同样定义，并在整数中理解素性。自然数 $m$ 为合数，当且仅当存在 $a, b > 1$ 使 $m = a b$；特别地，若 $1 < d < m$ 且 $d divides m$，或素数 $p < m$ 整除 $m$，则 $m$ 为合数，而每个合数至少为 $4$。若存在 $n_0 >= 1$，使 $a_n$ 对一切 $n >= n_0$ 都是合数，则称序列 $(a_n)$ 最终无素数；这等价于它只取有限多个素数值并且最终严格大于 $1$。对 $t >= 1$ 与 $d >= 1$，序列 $n^t / d$ 最终无素数，当且仅当它只取有限多个素数值；若 $s divides t$，这一性质由 $n^s / d$ 传给 $n^t / d$。

有效的判别来自模幂的周期性。设 $B > 0$；若对一切 $n$ 有 $(n + B)^t equiv n^t (mod d)$，则称 $B$ 是 $(t, d)$ 的模幂周期。每个正模数都是自身的周期，周期性沿模数的因子与周期的正倍数传递；若对 $1 <= j <= t$ 均有 $d divides binom(t, j) B^j$，则 $B$ 是 $(t, d)$ 的周期。

#theorem[剩余类合成性判别][
设 $e >= 2$，$k >= 1$，$d >= 2$，$n >= 2 d$。若存在 $r$ 使 $n^(e k) mod d = r^e$ 且 $r^e < d$，则 $n^(e k) / d$ 是合数。特别地，若 $t >= 2$ 为偶数，则只需 $n^t mod d$ 是完全平方数。
]
#proof[
把余数条件改写为 $d divides n^(e k) - r^e$ 并作差分解，即得商 $n^(e k) / d$ 的一个非平凡因子；条件 $n >= 2 d$ 保证商本身大于 $1$，于是由因子刻画可知它是合数。
]

周期性把检验压缩到有限个剩余类：若 $B$ 是 $(t, d m)$ 的模幂周期，则 $n^t / d$ 模 $m$ 的余数只依赖于 $n mod B$。因此只要对每个剩余类 $r < B$ 验证上述判据，即可断定 $n^t / d$ 最终无素数；配合快速模幂以及完全平方数、完全立方数的判定，整个验证可以有效地完成。

另一条主线是平方自由分解。每个自然数 $n$ 唯一地写成 $n = b(n)^2 a(n)$，其中 $a(n)$ 无平方因子，并约定 $b(0) = 0$、$a(0) = 1$。按 $a(n)$ 对 $lr(\{1, dots, N\})$ 分组，则 $sqrt(n) = b(n) sqrt(a(n))$，而这些倍数族两两不交，其并恰为 $lr(\{sqrt(1), dots, sqrt(N)\})$。

称整数序列 $(C_n)$ 为强整除序列，若对 $n >= 1$ 有 $C_n != 0$，且对 $m, n >= 1$ 有 $op("gcd")(C_m, C_n) = abs(C_(op("gcd")(m, n)))$；此时 $m divides n$ 蕴含 $C_m divides C_n$。对自然数 $q$，以 $rho(q)$ 记使 $q divides C_j$ 成立的最小正指标 $j$，称为出现秩。

#theorem[强整除序列的整除结构][
设 $(C_n)$ 为强整除序列。若 $rho(m) > 0$，则对一切 $j > 0$ 有 $m divides C_j$ 当且仅当 $rho(m) divides j$；若 $d divides m$，则 $rho(d) divides rho(m)$。记 $lr([n])_C! = product_(j=1)^n C_j$，则对 $m <= n$ 有 $lr([m])_C! lr([n - m])_C! divides lr([n])_C!$，故广义二项式系数 $lr([n])_C! / (lr([m])_C! lr([n - m])_C!)$ 是非零整数；更一般地，$product_i lr([m_i])_C! divides lr([sum_i m_i])_C!$。
]

整性可由赋值公式 $v_p(lr([n])_C!) = sum_(k >= 0) floor(n / rho(p^(k+1)))$ 逐素数验证。Fibonacci 序列是典型的强整除序列，其中 $2$ 的出现秩为 $3$。

#theorem[除数函数的显式上界][
记 $op("tau")(x)$ 为自然数 $x$ 的正因数个数。对任意 $epsilon > 0$ 与任意 $x$ 有
$ op("tau")(x) <= lr((frac(2^epsilon, 2^epsilon - 1)))^(floor(2^(1 / epsilon)) + 1) x^epsilon $。
又存在显式阈值 $X_0 = ceil(op("exp")(op("exp")(400)))$，使 $x >= X_0$ 时
$ op("tau")(x) <= op("exp")(frac(4, 5) op("log") x / (op("log") op("log") x)) $，
而对一切 $x >= 3$ 有 $op("tau")(x) <= op("exp")(400 op("log") x / (op("log") op("log") x))$。
]

广义 Fermat 数 $F_n(a) = a^(2^n) + 1$ 满足 $F_(n+1)(a) = (F_n(a) - 1)^2 + 1$，并在 $a > 1$ 时严格递增。其因子具有刚性：每个大于 $2$ 的因子 $d$ 都与 $a$ 互素，且 $a$ 模 $d$ 的乘法阶恰为 $2^(n+1)$。与之相关的 Proth 判别断言：若 $P = k 2^n + 1$，其中 $k$ 为奇数且 $k < 2^n$，并存在 $a$ 使 $a^((P - 1) / 2) equiv -1 (mod P)$，则 $P$ 为素数；反之，当 $P$ 为素数且 Jacobi 符号为 $-1$ 时同一同余成立。条件 $k < 2^n$ 不可省去，因为 $91 = 45 dot 2 + 1$ 满足 $10^45 equiv -1 (mod 91)$，但 $91 = 7 dot 13$。

最后考虑数值半群。设 $S$ 的重数为 $m$，导数为 $c$，属为 $g$。对 $1 <= r < m$，Kunz 坐标 $d_r$ 是使 $(q + 1) m + r in S$ 成立的最小 $q$。它们满足 Selmer 属公式 $sum_(r=1)^(m-1) (d_r + 1) = g$ 以及次可加不等式：$r_1 + r_2 < m$ 时 $d_(r_1 + r_2) <= d_(r_1) + d_(r_2) + 1$，$r_1 + r_2 > m$ 时 $d_(r_1 + r_2 - m) <= d_(r_1) + d_(r_2) + 2$；重数与全部 Kunz 坐标唯一确定 $S$。

#theorem[Zhai 渐近属定理][
记 $N(g)$ 为属 $g$ 的数值半群个数，$phi$ 为黄金比。则
$ lim_(g -> infinity) N(g) / phi^g = frac(phi, sqrt(5)) lr((1 + sum_(M=0)^infinity w_M)) $，
其中 $w_M >= 0$ 是由深度三的有限配置给出的黄金比权重，级数收敛，极限常数为正。
]
#proof[
把 $c <= 3 m$ 的半群按 Frobenius 余数与有限配置作纤维枚举，得到 Fibonacci 数 $F_(g+1)$ 与由权重控制的修正项；权重级数可和，故由控制收敛得到极限。满足 $3 m < c$ 的半群个数至多 $306 (g + 1)^3 (323 / 200)^g = o(phi^g)$，而满足 $5 m < c$ 的至多 $6 (g + 1)^2 (8 / 5)^g$。
]

等差数列的最小公倍数 $L_(a, b, n) = op("lcm")(a, a + b, dots, a + n b)$ 也由整除性控制。Farhi 的 $p$-进引理断言：若 $a, b$ 互素且 $r <= n$，则 $product_(j = n - r)^n (a + j b) divides r! L_(a, b, n)$；由此得到无条件下界 $a (b + 1)^(n - 1) <= L_(a, b, n)$。设 $a, b$ 为互素正整数，并令 $M(b) = frac(1, phi.alt(b)) sum_(i=1, op("gcd")(i, b) = 1)^b frac(1, i)$，其中 $phi.alt$ 为 Euler 函数，则 Bateman–Kalb–Stenger 渐近给出 $lim_(n -> infinity) op("log") L_(a, b, n) / n = b M(b)$。
