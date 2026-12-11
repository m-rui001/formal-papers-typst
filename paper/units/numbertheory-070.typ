== Jacobsthal 函数与 Kloosterman 和

记 $omega(n)$ 为正整数 $n$ 的不同素因子个数，$P_r = product_(i < r) p_i$ 为前 $r$ 个素数之积。

#definition[Jacobsthal 函数][对 $n >= 1$，$j(n)$ 是最小的正整数 $L$，使得任意 $L$ 个连续整数中都含有与 $n$ 互素的数；等价地，$j(n) - 1$ 是使得存在这么多个连续整数均与 $n$ 不互素的最大长度。]

$j(n)$ 只依赖于 $n$ 的根，即 $j("rad"(n)) = j(n)$；对素数 $p$ 与 $k >= 1$ 有 $j(p^k) = 2$，对奇数 $m$ 有 $j(2m) <= 2 j(m)$，而用一个不整除 $m$ 的素数相乘会使其严格增大；此外 $m divides n$ 时 $j(n) <= j(m)$，于是 $r |-> j(P_r)$ 严格递增。这些事实都可由连续整数块在中国剩余定理下的刻画读出，例如 $j(2) = 2$。

#theorem[Kanold 界与 Brun 多项式界][对一切 $n >= 1$ 有 $j(n) <= 2^(omega(n))$。令 $H(r) = "max" lr(\{ j(n) | omega(n) = r \})$，则该上确界由某个 $n$ 取到，且 $H(r) <= 2^r$，$r <= 3$ 时的值可以精确求出。另一方面，存在由筛的基阶显式给出的常数 $K, C$，使 $j(n) <= K (omega(n) + 1)^C$ 对一切 $n >= 1$ 成立；特别地 $j(P_r) <= K r^C$。]

#proof[前一个界对素因子个数归纳：设 $n = p m$，取 $2 j(m)$ 个连续整数，其中至少有两个与 $m$ 互素，而这两个数中至多有一个被 $p$ 整除，故所需长度至多加倍。后一个界则把问题化为下界平方根 Brun 组合筛对算术级数中与 $n$ 互素的数的计数。]

#definition[Kloosterman 和][设 $R$ 为有限交换环，$psi : R -> S$ 为加法特征，$chi$ 为乘法特征，$a, b in R$。置 $ K(psi; a, b) = sum_(u in R^times) psi(a u + b u^(-1)) $ 与 $ K(psi, chi; a, b) = sum_(u in R^times) chi(u) psi(a u + b u^(-1)) $。当 $R$ 为有限域而 $chi$ 为二次特征时，后者称为 Salié 和，记作 $T(psi; a, b)$。]

这些和在环同构与系数环同态下相容，对直积环相乘，并满足参数对称 $K(psi, chi; a, b) = K(psi, chi^(-1); b, a)$、单位转移 $K(psi, chi; a v, b) = chi^(-1)(v) K(psi, chi; a, b v)$ 以及 Frobenius 不变性；未扭曲的复值和为实数。取 $psi_c(u) = "exp"(2 pi upright("i") u / c)$ 即得整数 Kloosterman 和 $S(a, b; c)$，它满足中国剩余分解 $S(a, b; q_1 q_2) = S(a, b overline(q)_2^2; q_1) S(a, b overline(q)_1^2; q_2)$。

在有限域上各阶矩有精确公式：$sum_(b in F) norm(K(psi, chi; a, b))^2 = |F|(|F| - 1)$，而 $sum_((a, b) in F times F) norm(K(psi; a, b))^4 = |F|^2 |cal(N)(F)|$，其中 $cal(N)(F)$ 是满足 $u + v = x + y$ 且 $u^(-1) + v^(-1) = x^(-1) + y^(-1)$ 的单位四元组集合，奇特征下其基数为 $3(|F| - 1)(|F| - 2)$，特征 $2$ 下为 $(|F| - 1)(3|F| - 5)$。乘法 Mellin 变换给出 $sum_(x in F^times) chi(x) K(psi; 1, x) = g(chi, psi)^2$。高维的 $k$ 重 Kloosterman 和 $sum_(u_1 ... u_k = c) psi(u_1 + ... + u_k)$ 满足卷积递推，其均方根不超过 $|F|^(k/2)$。

#theorem[有限域上的 Weil 界][设 $F$ 为有限域，$psi$ 为非平凡复加法特征，$chi$ 为任意乘法特征。若 $(a, b) != (0, 0)$，则 $ norm(K(psi; a, b)) <= 2 sqrt(|F|) $ 且 $ norm(K(psi, chi; a, b)) <= 2 sqrt(|F|) $。对 Salié 和有 $norm(T(psi; a, b)) <= 2 sqrt(|F|)$；当 $a b$ 不是平方时它为零，当 $a b$ 为平方时有显式闭式。]

#proof[Carlitz 的多项式特征给出扩张恒等式：若 $alpha + beta = -K(psi; a, b)$，$alpha beta = |F|$，则把 $psi$ 沿迹拉回到次数为 $n$ 的扩张上所得的和等于 $-(alpha^n + beta^n)$。在偶数次数的扩张上，用去极点的 Hasse 导数与 Artin–Schreier 辅助多项式的非零性作 Stepanov 论证，可把迹纤维的重数控制在 $|E|$ 的平方根量级，从而 $|alpha| = |beta| = sqrt(|F|)$。]

#theorem[素数幂与合数模的界][设 $p$ 为奇素数，$m >= 2$，且 $a, b$ 不同时被 $p$ 整除，则 $norm(S(a, b; p^m)) <= 2 sqrt(p^m)$；若 $a, b$ 不同时为偶数，则 $norm(S(a, b; 2^m)) <= 2 sqrt(2) sqrt(2^m)$。对任意 $c >= 1$ 有 $ norm(S(a, b; c)) <= tau(c) sqrt("gcd"(a, b, c)) sqrt(c) $，且当 $32 divides.not c$ 时可把 $tau(c)$ 换成 $2^(omega(c))$。]

证明的思路是：平稳相方法把 $S(a, b; p^m)$ 限制到满足 $a u equiv b u^(-1) mod p^(floor(m/2))$ 的单位上，由 Hensel 提升，该同余式至多有两个单位根，故和等于 $p^(floor(m/2))$ 乘以有限个相位之和，无解时和为零；随后用互素模数的中国剩余分解逐个素数幂归纳。例如 $S(a, b; 4) = 2 "cos"(pi(a + b) / 2)$，而 $S(1, 9; 64) = 16 sqrt(2) "cos"(pi / 16) > 16$，说明二进情形中的因子 $sqrt(2)$ 不可略去。

最后考虑特征 $2$ 的有限域 $F$，记 $m = [F : bb(F)_2]$，并置 $cal(K)_(2^m)(a) = 1 + sum_(x in F^times) (-1)^("Tr"_(F / bb(F)_2)(x^(-1) + a x))$。则 $cal(K)_(2^m)(0) = 0$ 且 $cal(K)_(2^m)(a^2) = cal(K)_(2^m)(a)$；当 $m >= 2$ 且 $a != 0$ 时 $4 divides cal(K)_(2^m)(a)$；当 $m >= 3$ 时 $8 divides cal(K)_(2^m)(a)$ 当且仅当 $ "Tr"_(F / bb(F)_2)(a) = 0 $；当 $m >= 4$ 时 $16$ 整除它当且仅当绝对迹与二次子迹同时为零。其证明是把和提升到 2-典型 Witt 向量中，利用 Teichmüller 代表的乘法性与模 $8$ 的和分解读出前两个 Witt 分量。若 $E / K$ 为特征 $2$ 有限域的真扩张且 $a in K^times$，则 $cal(K)_(|E|)(a) = 0$ 当且仅当 $[E : bb(F)_2] = 4$ 且 $a = 1$；特别地 $cal(K)_(16)(1) = 0$。
