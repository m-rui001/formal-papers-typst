== 线性丢番图方程的非负整数解数

设 $a_1, dots, a_n$ 为正整数，$b$ 为整数。方程 $sum_(i=1)^n a_i x_i = b$ 的非负整数解的个数记作 $d(b; a_1, dots, a_n)$，称为该方程的解数。

#definition[线性解数与盒约束解数][
  设 $a_1, dots, a_n$ 为正整数，$b in bb(Z)$。线性解数是集合
  $ lr(\{ x in bb(N)^n | sum_(i=1)^n a_i x_i = b \}) $
  的基数，记作 $d(b; a_1, dots, a_n)$；给定上界 $u_1, dots, u_n in bb(N)$，盒约束解数 $d_u (b; a_1, dots, a_n)$ 是其中还满足 $x_i < u_i$ 的解的个数。
]

若 $b < 0$，则 $d(b; a) = 0$；而 $d(0; a) = 1$，因为此时只有零解。每个线性解集都是有限集，盒约束解集自然更是如此；当 $b > sum_(i=1)^n a_i (u_i - 1)$ 时 $d_u (b; a) = 0$。

当系数全为 $1$ 时，隔板法给出 $d(b; 1, dots, 1) = binom(b + n - 1, n - 1)$（$b >= 0$），其余情形为 $0$。对一般系数，容斥原理给出
$ d_u (b; a) = sum_(S subset.eq lr(\{1, dots, n\})) (-1)^(abs(S)) d(b - sum_(i in S) a_i u_i; a) $，
即盒约束解数是若干平移后的线性解数的交错和。另一条途径是把每个 $x_i$ 写成 $u_i y_i + t_i$（$0 <= t_i < u_i$），从而得到分块分解
$ d(b; a) = sum_(t_1 < u_1) dots sum_(t_n < u_n) d(b - sum_(i=1)^n a_i t_i; u_1 a_1, dots, u_n a_n) $。
系数互素时，周期 $op("lcm")(a_1, dots, a_n)$ 的余数类上的盒约束解数之和也给出相应的显式表达式。

解数还满足关于最后一个系数的递推：若 $b >= 0$，则
$ d(b; a_1, dots, a_n) = sum_(j=0)^(floor(b / a_n)) d(b - j a_n; a_1, dots, a_(n-1)) $，
对任意整数目标也有相应的带符号变体。三元情形中，要求 $x_i >= 1$ 的解数等于 $d(b - a_1 - a_2 - a_3; a_1, a_2, a_3)$。论证中反复用到分数部分的恒等式，例如 $op("frac")(x / b) = (x mod b) / b$、$floor(floor(x / b) / c) = floor(x / (b c))$，以及 $op("frac")(i a / b)$ 以 $b / op("gcd")(a, b)$ 为周期。

#proposition[Binner 化简][
  设 $a, b, c > 0$ 且 $op("gcd")(op("gcd")(a, b), c) = 1$。令
  $ g_1 = op("gcd")(b, c), quad g_2 = op("gcd")(a, c), quad g_3 = op("gcd")(a, b) $，
  $ A = a / (g_2 g_3), quad B = b / (g_3 g_1), quad C = c / (g_1 g_2) $。
  则 $A, B, C$ 为正整数且两两互素，并且存在由 $n$ 显式确定的整数 $N$，使 $d(n; a, b, c) = d(N; A, B, C)$。
]

#proof[
  三个最大公因数两两互素，故约化后的系数两两互素。取 $a, b, c$ 分别模 $g_1, g_2, g_3$ 的逆元作变量替换，可得两个解集之间的显式双射；位移后的右端项被 $g_1 g_2 g_3$ 整除。
]

于是任何三元解数都可化为两两互素权的情形。退化情形可直接读出：没有权时解数在 $b = 0$ 处为 $1$、其余为 $0$；只有一个权 $a > 0$ 时，解数为 $1$ 当且仅当 $b >= 0$ 且 $a divides b$。此外，对正整数 $m$，有 $d(b; m a_1, dots, m a_n) = d(b / m; a_1, dots, a_n)$（当 $m divides b$），否则为 $0$；权的逐点相等自然不改变解数。

若权的个数为 $k + 1$ 且全为 $1$，则解数即弱合成数 $binom(b + k, k)$，隔板法公式是它的特例。

记 $B_m (X) = 1/(m!) product_(j=0)^(m-1) (X - j) in bb(Q)[X]$，则 $B_m (k) = binom(k, m)$（$k in bb(N)$），且 $op("deg") B_m = m$。

#theorem[余数类准多项式][
  设 $a_1, dots, a_n$ 为正整数，$M = op("lcm")(a_1, dots, a_n)$，$r < M$。则存在唯一的多项式 $Q_(a, r) in bb(Q)[X]$，使对每个 $q in bb(N)$ 有
  $ d(q M + r; a) = Q_(a, r)(q) $。
  并且 $op("deg") Q_(a, r) <= n - 1$，$Q_(a, r)(0) = d(r; a)$；若 $op("gcd")(a_1, dots, a_n) = 1$，则 $op("deg") Q_(a, r) = n - 1$，首项系数为 $M^(n-1) / ((product_(i=1)^n a_i) (n - 1)!)$。
]

#proof[
  将 $d(q M + r; a)$ 按分块分解写成盒约束解数与 $B_(n-1)(q + c)$ 的有限和，即得多项式 $Q_(a, r)$。唯一性来自多项式在无穷多个点取值相同。
]

#theorem[Schur 渐近定理][
  设 $n >= 1$，$a_1, dots, a_n$ 为正整数且 $op("gcd")(a_1, dots, a_n) = 1$。则当 $b -> infinity$ 时
  $ d(b; a) / b^(n-1) -> 1 / ((product_(i=1)^n a_i) (n - 1)!) $；
  当 $n >= 2$ 时有
  $ d(b; a) = b^(n-1) / ((product_(i=1)^n a_i) (n - 1)!) + O_a (b^(n-2)) $。
  特别地，对充分大的 $b$ 有 $d(b; a) > 0$。
]

#proof[
  写 $b = q M + r$，代入准多项式并除以 $b^(n-1)$，由次数与首项系数即得极限；误差项由低次项给出。
]

二元情形有封闭公式。若 $op("gcd")(a, b) divides.not n$，则无需任何正性假设即有 $d(n; a, b) = 0$。

#theorem[Popoviciu 定理][
  设 $a, b > 0$，$delta = op("gcd")(a, b)$，且 $delta divides n$。令 $a' = a / delta$，$b' = b / delta$，$n' = n / delta$，并取 $beta b' equiv 1 mod a'$，$alpha a' equiv 1 mod b'$。则
  $ d(n; a, b) = n' / (a' b') - op("frac")(beta n' / a') - op("frac")(alpha n' / b') + 1 $。
]

#proof[
  将方程模 $b'$ 化简可定出 $x_1$ 的一个剩余类，再数出其中落在 $0 <= x_1 <= n' / a'$ 内的代表元，余数部分和的公式给出所述表达式。
]

例如 $d(5; 2, 3) = 1$，$d(3; 2, 4) = 0$，$d(30; 6, 10, 15) = 3$；又 $a = (2, 3)$ 时余数 $1$ 上的准多项式为 $X$，其余余数上为 $X + 1$，故 $d(6 q + 1; 2, 3) = q$。

生成函数是另一条主线。形式幂级数 $sum_(n >= 0) d(n; a) X^n$ 等于 $product_(i=1)^n (1 - X^(a_i))^(-1)$，它在形式幂级数环中可逆；添入一个权 $c$ 相当于乘以 $1 - X^c$，由此得到递推 $d(n + c; a, c) = d(n + c; a) + d(n; a, c)$。在 Laurent 级数环中，$X^z sum_(n >= 0) d(n; a) X^n$ 的常数项为 $d(-z; a)$。

#theorem[留数公式][
  设 $a_1, dots, a_n$ 为正整数。函数 $f(z) = product_(i=1)^n (1 - z^(a_i))^(-1)$ 在 $0$ 处解析，其 $n$ 阶导数为 $n! d(n; a)$，并且
  $ op("Res")_(z = 0) frac(z^(-n-1), product_(i=1)^n (1 - z^(a_i))) = d(n; a) $。
  更一般地，对任意整数 $k$ 有
  $ op("Res")_(z = 0) frac(z^(k - 1), product_(i=1)^n (1 - z^(a_i))) = d(-k; a) $。
]

#proof[
  形式 Taylor 展开给出 $f$ 的系数正是 $d(n; a)$，形式留数的定义即给出恒等式；由解析函数在 $0$ 处的展开便得到复留数公式。
]
