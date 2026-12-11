== 分圆多项式的高度、单位根和与本原素除数

设 $R$ 为交换环，$f(X) = sum_(m=0)^d a_m X^m in R[X]$。$f$ 的系数集是有限集 $lr(\{ a_m | 0 <= m <= d \})$。当 $R$ 有序时，系数集中的最大元与最小元分别称为最大系数与最小系数，二者之差称为系数直径。对整系数多项式，高度定义为 $H(f) = max_(0 <= m <= d) abs(a_m)$。于是 $n$ 次分圆多项式 $Phi_n(X) in bb(Z)[X]$ 有高度 $A(n) = H(Phi_n)$ 与直径 $D(n) = max_m a_m - min_m a_m$，这里 $a_m$ 是 $Phi_n$ 的系数。

#definition[三元容斥多项式][
设 $p, q, r$ 为正整数，$R$ 为交换环。令
$ Q_(lr(\{p,q,r\}))(X) = product_(d_p divides p, d_p > 1) product_(d_q divides q, d_q > 1) product_(d_r divides r, d_r > 1) Phi_(d_p d_q d_r)(X) in R[X]. $
]

#theorem[三元容斥恒等式][
若 $p, q, r >= 1$ 两两互素，则在任意交换环 $R$ 上
$ Q_(lr(\{p,q,r\}))(X)(X^(p q) - 1)(X^(q r) - 1)(X^(r p) - 1)(X - 1) = (X^(p q r) - 1)(X^p - 1)(X^q - 1)(X^r - 1), $
并且 $Q_(lr(\{p,q,r\}))(X)$ 的次数等于 $(p - 1)(q - 1)(r - 1)$。
]

#proof[将恒等式两端都分解为分圆多项式之积：右端的每个因子恰由一个三元组 $(d_p, d_q, d_r)$ 贡献，左端的四个因子则除去了 $d_p = 1$、$d_q = 1$、$d_r = 1$ 以及三者全为 $1$ 的情形，两相对照即得；次数由比较两端的次数得到。]

无论 $p, q, r$ 是否互素，$Q_(lr(\{p,q,r\}))(X)$ 的常数项恒为 $1$，且在 $bb(Z)$ 上是回文多项式。特别地，当 $p, q, r$ 为素数时，$Q_(lr(\{p,q,r\}))(X) = Phi_(p q r)(X)$；对两两互素的 $p, q, r$，其高度不超过 $2p$。对奇素数 $p$，令 $M(p) = max_(p < q < r, q, r "为素数") A(p q r)$，即三元分圆多项式高度的最大值。

#remark[Bachman–Bao–Wu 猜想][
设 $p$ 为奇素数。对任意满足 $1 <= h <= M(p)$ 的整数 $h$ 以及任意 $N$，存在素数 $q, r$，使得 $N < q < r$ 且 $A(p q r) = h$。
]

设 $m$ 为正整数，$K$ 为交换环，$zeta in K$。单位根和定义为 $cal(U)_m(zeta) = sum_(y in (bb(Z)/m bb(Z))^times) zeta^(tilde(y))$，其中 $tilde(y)$ 是 $y$ 在 $0$ 到 $m - 1$ 之间的代表元。把单位群分成高斯周期部分与其余部分，相应的和分别记为 $cal(R)_m$ 与 $cal(N)_m$，于是 $cal(U)_m = cal(R)_m + cal(N)_m$。对素数 $q$ 与 $k >= 1$，
$ cal(U)_(q^k)(zeta) = sum_(y=0)^(q^k - 1) zeta^y - sum_(z=0)^(q^(k-1) - 1) (zeta^q)^z, $
而对奇素数 $p$ 有 $cal(R)_(p^k)(zeta) = cal(R)_p(zeta) sum_(j=0)^(p^(k-1) - 1) (zeta^p)^j$，其取值的三分法与下述定理类似。

#theorem[素数幂单位根和的三分法][
设 $K$ 为整环，$q$ 为素数，$k >= 1$，$zeta in K$ 满足 $zeta^(q^k) = 1$。则 $cal(U)_(q^k)(zeta)$ 在 $zeta = 1$ 时等于 $phi(q^k)$，在 $zeta$ 的阶恰为 $q$ 时等于 $-q^(k-1)$，在其余情形等于 $0$。等价地，若 $zeta_0$ 是本原 $q^k$ 次单位根而 $u$ 为自然数，则 $cal(U)_(q^k)(zeta_0^u)$ 按 $q^k divides u$、$q^(k-1) divides u$ 而 $q^k divides.not u$、$q^(k-1) divides.not u$ 三种情形依次取上述三个值。
]

#proof[由素数幂公式，$cal(U)_(q^k)(zeta)$ 是两个几何级数之差；第一个级数在 $zeta != 1$ 时为零，第二个级数在 $zeta^q != 1$ 时为零，三种取值由此得出。]

中国剩余定理给出加法组合映射 $Psi_(m_1, m_2)(x, y) = m_2 tilde(x) + m_1 tilde(y) mod m_1 m_2$，它把模 $m_1$ 与模 $m_2$ 的单位群的直积一一对应到模 $m_1 m_2$ 的单位群。因此，若 $m_1, m_2$ 互素且 $alpha^(m_1 m_2) = 1$，则
$ cal(U)_(m_1 m_2)(alpha^u) = cal(U)_(m_1)(alpha^(u m_2)) cal(U)_(m_2)(alpha^(u m_1)), $
更一般的有限集合上的指数和也按同一方式分解。

#definition[Zsigmondy 素数][
设 $a >= 1$，$n > 0$，$p$ 为素数。称 $p$ 是 $(a, n)$ 的 Zsigmondy 素数，如果 $p divides a^n - 1$，而对所有 $0 < k < n$ 都有 $p divides.not a^k - 1$。
]

$p$ 是 $(a, n)$ 的 Zsigmondy 素数，当且仅当 $a$ 模 $p$ 的乘法阶为 $n$，也当且仅当 $a$ 模 $p$ 是本原 $n$ 次单位根。记 $Phi_n(a)$ 为分圆多项式在 $a$ 处的值。若 $a > 1$，$n > 1$，则 $Phi_n(a) > 1$。若素数 $p divides Phi_n(a)$，并写成 $n = p^e m$ 且 $p divides.not m$，则 $p$ 是 $(a, m)$ 的 Zsigmondy 素数。因此 $Phi_n(a)$ 的素因子中至多有一个不是 $(a, n)$ 的 Zsigmondy 素数；这样的素因子必整除 $n$，并且在 $Phi_n(a)$ 中只出现一次。反之，$(a, n)$ 的每个 Zsigmondy 素数都整除 $Phi_n(a)$。

#theorem[Zsigmondy 定理][
设 $a > 1$，$n > 1$。则 $(a, n)$ 有 Zsigmondy 素数，当且仅当既不出现 $n = 2$ 且 $a = 2^k - 1$（$k > 0$），也不出现 $(a, n) = (2, 6)$。
]

#proof[若 $Phi_n(a)$ 有不整除 $n$ 的素因子，则它是 $(a, n)$ 的 Zsigmondy 素数；其余情形只需分析 $Phi_n(a)$ 的唯一非本原素因子，逐一排除后剩下上述两类例外，它们由直接计算确认。]

当 $n = 2$ 时，$(a, 2)$ 的 Zsigmondy 素数恰是整除 $a + 1$ 的奇素数；对 $j >= 1$，$(2, 2^j)$ 的 Zsigmondy 素数恰是整除 $2^(2^(j-1)) + 1$ 的素数。作为定理的特例，$a >= 3$ 且 $n >= 3$ 时 $(a, n)$ 总有 Zsigmondy 素数。特别地，对 $m >= 2$ 且 $m != 6$，$2^m - 1$ 有 Zsigmondy 素数，这就是 Bang 定理。又若 $a > 1$，$n >= 1$，$(a, n) != (2, 3)$，并且当 $n = 1$ 时 $a$ 不是形如 $2^k - 1$（$k >= 2$）的数，则 $(a, 2n)$ 有 Zsigmondy 素数整除 $a^n + 1$。对素数幂底数，$(p^e, N)$（$p$ 为素数，$N > 1$）没有 Zsigmondy 素数，当且仅当 $e = 1$ 且或者 $N = 2$ 而 $p = 2^i - 1$（$i >= 2$），或者 $N = 6$ 而 $p = 2$；特别地指数 $e >= 2$ 时没有例外。
