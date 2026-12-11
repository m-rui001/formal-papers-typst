== 高斯和的互反律与椭圆曲线的惯性作用

#definition[高斯和与雅可比和][设 $F$ 为有限域。对 $F$ 上取值于交换环的乘法特征 $chi_1, chi_2$ 与加法特征 $psi$，定义雅可比和与高斯和
$ J(chi_1, chi_2) = sum_(x in F) chi_1(x) chi_2(1 - x), quad g(chi, psi) = sum_(x in F) chi(x) psi(x). $
对整数 $a, b, c$ 与正整数 $C$，定义广义二次高斯和与半周期和
$ G(a, b, c) = sum_(n=0)^(abs(c)-1) exp(2 pi i (a n^2 + b n)/c), quad S(A, B, C) = sum_(n=0)^(C-1) exp(pi i (A n^2 + B n)/C). $]

特征为素数 $p$ 的有限域上有典范加法特征 $psi_0(x) = exp(2 pi i "Tr"(x)/p)$，其中 $"Tr"$ 为到 $bb(F)_p$ 的迹映射。它非平凡且本原，并满足 $psi_0(x^p) = psi_0(x)$，因而 $g(chi^p, psi_0) = g(chi, psi_0)$。其完全正交关系为
$ sum_(x in F) psi_0(b x) = cases(abs(F) & "若" b = 0, 0 & "否则"), $
在 $F^times$ 上求和则在 $b != 0$ 时给出 $-1$。此外，若 $op("gcd")(m, abs(F) - 1) = 1$，则幂映射 $u mapsto u^m$ 是 $F^times$ 的自同构。

#theorem[雅可比和的赋值][设 $K$ 为域且 $abs(F)$ 在 $K$ 中非零。若 $chi_1 chi_2 != 1$ 且 $psi != 1$，则
$ J(chi_1, chi_2) = frac(g(chi_1, psi) g(chi_2, psi), g(chi_1 chi_2, psi)). $
取 $K = bb(C)$：若 $chi_1, chi_2, chi_1 chi_2$ 均非平凡，则 $abs(J(chi_1, chi_2)) = sqrt(abs(F))$；若 $chi_1 chi_2 = 1$ 而 $chi_1 != 1$，则其模为 $1$。只要 $chi_1, chi_2$ 之一非平凡，就有 $abs(J(chi_1, chi_2)) <= sqrt(abs(F))$。]

#proof[将 $g(chi_1, psi) g(chi_2, psi)$ 按和式 $x + y$ 分组并作变量替换，即得商公式；再取复共轭并利用乘法特征的正交关系即得模平方恒等式，退化情形由 $J(chi_1, chi_1^(-1)) = -chi_1(-1)$ 单独算出。]

把乘法特征换成幂函数即可把雅可比和化为多项式幂和：若环同态把 $chi_1(x)$ 映为 $x^A$、把 $chi_2(x)$ 映为 $x^B$，则 $J$ 的像等于 $sum_(x in F) x^A (1 - x)^B$。当 $1 <= A$ 且 $A + B < abs(F) - 1$ 时该和为零，当 $A + B = abs(F) - 1$ 时等于 $-(-1)^B$，在分裂素数 $p equiv 1 mod M$ 处它还可用升阶乘多项式的取值表示。

#theorem[二次高斯和的模与非零判别][设 $q > 0$ 且 $op("gcd")(abs(a), q) = 1$。若 $q$ 为奇数，则 $abs(G(a, b, q)) = sqrt(q)$；若 $q$ 为偶数，则当 $q/2 mod 2 != b mod 2$ 时 $G(a, b, q) = 0$，否则 $abs(G(a, b, q)) = sqrt(2 q)$。特别地，总有 $abs(G(a, b, q)) <= sqrt(2 q)$。]

#proof[先按 $op("gcd")(abs(a), abs(c))$ 作公因子约化，再用中国剩余定理把模分解为互素因子，最后在奇模与 $2$ 的幂模上分别配方并用 Kronecker 符号求值。]

二次相位 $exp(2 pi i (p_i m + p_1 m^2)/q)$ 的每个离散傅里叶系数在奇模时模为 $1/sqrt(q)$，一般模时不超过 $sqrt(2)/sqrt(q)$。对长度为 $q$ 的二次 Weyl 和，只要 $abs(t - a/q) <= 1/q^2$，便有 $abs(W_q(x, t)) <= 5 sqrt(q (1 + log q))$。

#definition[Dedekind 和][记 $tilde(B)_1(x) = x - floor(x) - 1/2$ 为周期伯努利函数，整数处取 $-1/2$。对整数 $a, c$ 定义
$ s(a, c) = sum_(k=0)^(abs(c)-1) tilde(B)_1(k/abs(c)) tilde(B)_1(a k/abs(c)). $]

它对模为偶函数、对分子为奇函数，且只依赖分子模 $c$ 的剩余类；$s(1, c) = frac((c-1)(c-2), 12 c)$。

#theorem[两类互反律][对正整数 $A, C$ 与整数 $B$，若 $2 divides A C + B$，则
$ S(A, B, C) = sqrt(frac(C, A)) exp(pi i/4) exp(- pi i B^2/(4 A C)) S(-C, -B, A). $
对互素正整数 $a, c$，有
$ s(a, c) + s(c, a) = -1/4 + frac(a^2 + c^2 + 1, 12 a c). $]

#proof[前半由把一半周期和写成完整和的差并对模作变量替换得到，后半由周期伯努利函数的傅里叶展开与部分分式求和得到。]

Dedekind 互反律使 Rademacher 函数 $Phi: "SL"_2(bb(Z)) -> bb(Z)$ 取整数值，并满足上同调律
$ Phi(A B) = Phi(A) + Phi(B) - 3 op("sgn")(c(A) c(B) c(A B)). $
它还给出余切公式 $sum_(j=1)^(p-1) op("cot")(pi j/p) op("cot")(pi q j/p) = 4 p s(q, p)$，以及 $c^2 equiv -1 mod b$ 时 $s(c, b) = 0$ 的消失引理。对反对称化的移位高斯和 $F(c, a, r) = f(c, a, r) - f(c, a, -r)$，换模 $c <-> a$ 给出 Gauss–Dedekind 公式，并把指标为 $2$ 的 Jacobi–Kloosterman 和之差精确约化为 Dedekind 相位。

#theorem[半稳定椭圆曲线的惯性作用][设 $E$ 为 $bb(Q)$ 上的椭圆曲线，$p$ 为奇素数，$H$ 为 $E[p]$ 的非平凡真 $"Gal"(overline(bb(Q))/bb(Q))$ 不变子群。若 $E$ 在 $p$ 处半稳定，则 $p$ 处的惯性群在 $H$ 上平凡作用，或在商 $E[p]/H$ 上平凡作用；若 $v$ 是不整除 $p$ 的半稳定素数，则 $v$ 处的惯性群在 $H$ 与 $E[p]/H$ 上均平凡作用。若 $H$（或 $E[p]/H$）在每个有限素数处的惯性作用都平凡，则伽罗瓦群在其上的作用处处平凡。]

#proof[野惯性情形依赖形式群 $[p]$ 级数在局部域上的 Weierstrass 分解与半稳定约化的惯性像结构；驯惯性情形由半稳定曲线的 Tate 曲线型描述给出；最后对处处非分歧的特征应用 Minkowski 定理。]

相关的局部结论还有：若特征零非阿基米德局部域的剩余域特征为 $p$ 且 $p$ 为一致化子，则良约化且约化为超奇异的椭圆曲线在约化核中除零外没有 $p$-挠点；在 $p >= 5$ 且 $v divides.not p$ 时，势良约化保证 $p$ 不整除模 $p$ 惯性像的阶。整体上，若两条椭圆曲线的模 $p$ 表示不可约且在几乎所有 $v divides.not p$ 处 Frobenius 迹相同，则这两个表示同构。
