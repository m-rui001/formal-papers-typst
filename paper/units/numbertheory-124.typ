== 有理同余、Pochhammer 超同余与两平方和

本节先建立有理数的模同余与上升阶乘的算术基础，由此导出 Wolstenholme、Lehmer 与 Morley 的素数幂同余；随后讨论分圆扩张上的扰动同余、$q$-同余的显微镜下降与二次 $p$-进扩张，最后给出两平方和表示数的精确公式与圆问题估计。

#definition[有理数的模同余][
设 $M >= 1$。称 $x in bb(Q)$ 为 $M$-整的，若其既约分母与 $M$ 互素。对 $M$-整的 $x, y$，若 $x - y$ 的既约分母与 $M$ 互素且其分子被 $M$ 整除，则称 $x$ 与 $y$ 模 $M$ 同余，记作 $x equiv y mod M$。
]

同余关系与等式相容，模 $M$ 的剩余类可由 $a / b |-> (a mod M) (b mod M)^(-1)$ 计算：两个 $M$-整有理数模 $M$ 同余当且仅当其余数相同。对素数 $p$ 与 $m >= 1$，$x equiv y mod p^m$ 当且仅当 $x = y$ 或 $v_p(x - y) >= m$。$p$-整有理数构成 $bb(Q)$ 的子环 $bb(Z)_(p)$，其单位恰为非零且分子不被 $p$ 整除的元素；若 $u$ 为单位且 $p divides x - u$，则 $x$ 仍为单位。

上升阶乘定义为 $(a)_n = product_(j=0)^(n-1) (a + j)$，负整数阶由 $(a)_(-k) = ((a - k)_k)^(-1)$ 延拓。常用的闭式为 $(1/2)_n = (2n)! / (4^n n!)$ 与 $(1/4)_n (3/4)_n = (1/2)_(2n) / 2^(2n)$；当 $Gamma(a) != 0$ 时还有 $(a)_n = Gamma(a + n) / Gamma(a)$。对奇素数 $p$，$n <= (p - 1)/2$ 时 $(1/2)_n / n!$ 的 $p$-进赋值为零，而 $(p + 1)/2 <= n < p$ 时恰为 $1$，故此时 $((1/2)_n / n!)^3 equiv 0 mod p^3$。

#lemma[Pochhammer 扰动同余][
设 $R$ 为交换环，$zeta in R$。若对任意 $u, v in R$ 都有 $product_(r < m) (u + v zeta^r) = u^m - (-v)^m$，则对任意 $a, b in R$ 与 $k in bb(N)$，
$ t^m divides product_(r < m) (a + b zeta^r t)_k - ((a)_k)^m. $
]
#proof[把左边按 $t$ 的幂次展开；$t^j$ 的系数是关于 $zeta^r$ 的对称和，由假设的恒等式对 $j < m$ 为零。]

其特例包括：任意交换环中的二阶同余 $t^2 divides (a + b t)_k (a - b t)_k - ((a)_k)^2$；在含 $i^2 = -1$ 的环中，四重乘积 $(a + b t)_k (a - b t)_k (a + b i t)_k (a - b i t)_k$ 与 $((a)_k)^4$ 之差被 $t^4$ 整除；在 $1 + zeta + zeta^2 + zeta^3 + zeta^4 = 0$ 的环中，相应的五重乘积与 $((a)_k)^5$ 之差被 $t^5$ 整除，并且 $(1 + 2 zeta + 2 zeta^2)(1 + 2 zeta + 2 zeta^3)(1 + 2 zeta^2 + 2 zeta^3) = 5$。

首一多项式 $f in bb(Z)[X]$ 给出单射 $bb(Z)_(p)[X] / (f) arrow.r.hook bb(Q)[X] / (f)$，因而商环中 $p^m$ 对 $q in bb(Z)_(p)$ 的整除性下降到 $bb(Z)_(p)$。取 $f = X^2 + 1$ 与 $f = "Phi"_5 = X^4 + X^3 + X^2 + X + 1$，得到特征零的域 $bb(Q)(i)$ 与 $bb(Q)(zeta_5)$；在 $bb(Z)_(p)[i]$ 与 $bb(Z)_(p)[zeta_5]$ 中，模 $p$ 接近单位的元素仍为单位。在 $bb(Q)(i)$ 中 $b != 0$ 蕴含 $a + b i != 0$；在 $bb(Q)(zeta_5)$ 中，$(a_1, a_2, a_3) != (0, 0, 0)$ 蕴含 $a_0 + a_1 zeta + a_2 zeta^2 + a_3 zeta^3 != 0$。

#theorem[Wolstenholme、Lehmer 与 Morley 同余][
设 $p$ 为素数，$n = (p - 1)/2$，$H_m = sum_(k=1)^m 1/k$，$Q_p(a) = (a^(p-1) - 1)/p$。若 $p >= 5$，则
$ H_(p-1) equiv 0 mod p^2, quad binom(2p - 1, p - 1) equiv 1 mod p^3, quad (-1)^n binom(p - 1, n) equiv 4^(p-1) mod p^3. $
若 $p > 2$，则
$ 2^(p-1) equiv 1 - (p/2) H_n + (p^2/8) H_n^2 mod p^3, quad Q_p(2) equiv -(1/2) H_n + (p/8) H_n^2 mod p^2, $
并且
$ 2^(12n) equiv 1 - 3 p H_n + (9/2) p^2 H_n^2 mod p^3. $
]
#proof[将 $product_(i in s) (1 + p a_i)$ 模 $p^2$ 与模 $p^3$ 展开为对称多项式，再把 $1/k$ 与 $1/(p - k)$ 配对；Morley 同余由中心二项式系数的对称乘积展开得到。]

在 $p = 3$ 时，Wolstenholme 与 Morley 同余对模 $3^2$ 成立而对模 $3^3$ 不成立。

#theorem[中心阶乘比超同余][
对素数 $p >= 5$ 与 $n = (p - 1)/2$，
$ (6n + 1)! / ((3n)! (n!)^3) equiv p (1 - 3 p H_n + (9/2) p^2 H_n^2) equiv p 2^(12n) mod p^4. $
]
#proof[将阶乘比按 $p$ 的倍数分块，用对称乘积展开得到模 $p^4$ 的调和数展开，再代入 Lehmer 的十二次幂同余。]

在有理函数域 $bb(Q)(q)$ 中，对 $P in bb(Z)[q]$，称 $R = A_1 / A_2$（$A_1, A_2 in bb(Z)[q]$，$A_2 != 0$）为 $P$-整的，若 $A_2$ 与 $P$ 互素；若还有 $P divides A_1$，则称 $R$ 模 $P$ 为零，并据此定义模 $P$ 同余。分圆多项式 $"Phi"_n(q)$ 与 $q$ 以及 $1 - q^k$（$n divides.not k$）互素。

#proposition[显微镜下降与 $q -> 1$ 特化][
设关于 $a$ 的 Laurent 多项式 $F in bb(Z)[q, q^(-1)][a, a^(-1)]$ 被 $(T - q^n)(1 - q^n T)$ 整除，$D in bb(Z)[q]$ 非零且与 $"Phi"_n(q)$ 互素，则 $F(1) / D(q)$ 模 $"Phi"_n(q)^2$ 为零。若 $n = p$ 为素数，$R equiv S mod "Phi"_p(q)^2$ 且 $R - S = N / D$，$op("gcd")(abs(D(1)), p) = 1$，则 $N(1) / D(1) equiv 0 mod p^2$。
]
#proof[整环上对称的 Laurent 多项式在单位 $u$ 与 $u^(-1)$ 处同时消失，当且仅当它被 $(T - u)(1 - u T)$ 整除；令 $T = 1$ 得 $(1 - u)^2$ 的整除性，再由 $"Phi"_p(1) = p$ 得到特化。]

设 $a, b in bb(Z)$，二次代数由 $omega^2 = a + b omega$ 定义，判别式为 $b^2 + 4a$。若 $b^2 + 4a$ 是模 $p$ 的非平方剩余，则该二次代数模 $p$ 为域并满足 Frobenius 恒等式，$bb(Q)_p$ 上相应的二次代数为非分歧二次扩张，其整数环同构于 $bb(Z)_p[omega]$。此时赋值是两个坐标赋值的最小值，元素为单位当且仅当两坐标不同时被 $p$ 整除。有理二次代数中的 $M$-整性与模 $M$ 同余按坐标定义，$p$-整元素可提升到 $bb(Z)_p[omega]$，且 $x equiv y mod p^r$ 当且仅当提升之差被 $p^r$ 整除。$a = -1$、$b = 0$ 时得到高斯整数环及其到 $bb(C)$ 的嵌入。

#theorem[两平方和的表示数][
自然数 $n$ 是两个平方之和，当且仅当每个满足 $p equiv 3 mod 4$ 的素因子在 $n$ 中以偶数指数出现。若 $n > 0$ 是两个平方之和，记 $r_2(n)$ 为满足 $a^2 + b^2 = n$ 的有序整数对 $(a, b)$ 的个数，则
$ r_2(n) = 4 product_(p | n, p equiv 1 mod 4) (v_p(n) + 1). $
]
#proof[对素数幂逐一计算表示数，并利用 $r_2(n) / 4$ 在互素正整数上的乘法性。]

圆问题方面，对 $x >= 0$ 有
$ abs(sum_(n=0)^(floor(x)) r_2(n) - pi x) <= pi (sqrt(2) sqrt(x) + 1/2), $
特别地误差为 $O(sqrt(x))$；此外存在常数 $C > 0$ 使 $sum_(n <= x) r_2(n)^2 <= C x log x$ 且 $sum_(1 <= n <= x) r_2(n) / n <= C log x$。若集合 $A$ 的计数函数在 $x$ 充分大时至少为 $c x / sqrt(log x)$，而 $B_k subset A inter [2^k, 2^(k+1))$ 的元素个数为 $o(2^k / sqrt(k))$，则 $union.big_k B_k$ 在 $A$ 中相对密度为零；可数个零相对密度集合可对角化为一个零相对密度集合。
