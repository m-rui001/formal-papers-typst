== 轴平行盒的括号覆盖与 Carmichael 数

设 $cal(C)_d$ 为单位立方体 $[0, 1]^d$ 中锚定于原点的半开盒族，即各坐标满足 $0 <= t_i < x_i$（$x in [0, 1]^d$）的盒；$cal(R)_d$ 为一般的轴平行半开盒族。对 $bb(R)^d$ 的子集族 $cal(F)$，一对集合 $A subset.eq B$ 称为 $cal(F)$ 中的 $delta$-括号，如果 $A, B in cal(F)$ 且体积差 $lambda^d(B) - lambda^d(A) <= delta$。若有限族 $cal(B)$ 的成员都是 $delta$-括号，并且每个 $C in cal(F)$ 都被某个 $(A, B) in cal(B)$ 夹住，即 $A subset.eq C subset.eq B$，则称 $cal(B)$ 为 $cal(F)$ 的 $delta$-括号覆盖。

#definition[括号数与覆盖数][记 $N_"br"(cal(F), delta)$ 为 $cal(F)$ 的 $delta$-括号覆盖的最小基数，不存在有限覆盖时取无穷大；记 $N(cal(F), delta)$ 为有限子族 $Gamma subset.eq cal(F)$（可并入空集）的最小基数，使得每个 $C in cal(F)$ 都被 $Gamma$ 中体积差不超过 $delta$ 的一对集合从内外两侧夹住。]

#theorem[括号数的双侧估计][对任意整数 $d >= 1$ 与实数 $delta > 0$，
$ delta^(-d) <= N_"br"(cal(C)_d, delta) <= frac(d^d, d!) (delta^(-1) + 1)^d . $]

#proof[下界来自盒体积的算术—几何平均不等式 $product_(i=1)^d (v_i^d - u_i^d) <= (V_v - V_u)^d$，一个 $delta$-括号所能覆盖的角点区域体积因此受 $delta^d$ 控制，覆盖的基数至少为 $delta^(-d)$。上界由坐标切片与维数归纳给出：每一步沿一个坐标方向把立方体切成 $O(d \/ delta)$ 个薄片，再在各薄片上递归地构造覆盖。]

把角点空间 $[0, 1]^d$ 上的括号覆盖与盒族 $cal(C)_d$ 的括号覆盖互相转换，基数不增，故两者的括号数恒等。非锚定盒族可由锚定盒族控制：
$ N_"br"(cal(C)_d, delta) <= N_"br"(cal(R)_d, delta) <= N_"br"(cal(C)_d, delta / 2)^2 , $
上界由逐坐标反射与两次覆盖配对得到。括号数与覆盖数之间有 $N(cal(F), delta) <= 2 N_"br"(cal(F), delta)$，以及 $2 N_"br"(cal(F), delta) <= (N(cal(F), delta) + 1)(N(cal(F), delta) + 2)$（设空集属于 $cal(F)$），其中的一次平移不可去除。给定上角点 $z$ 与 $0 <= delta <= V_z = product_i z_i$，体积最大的 $delta$-括号的下角点为 $(1 - delta / V_z)^(1/d) z$；当 $d >= 2$ 时它在所有含 $z$ 的 $delta$-括号中唯一达到最大体积，而在 $d = 1$ 时唯一性失效。

#lemma[加权对数黎曼和][对每个整数 $N >= 1$，
$ 1/2 <= sum_(h=1)^N "ln"(1 + 1/h) (h/N)^2 <= 1/2 + 1/(2N) . $]

#proof[把 $"ln"(1 + 1/h)$ 写成交错级数 $h^(-1) - h^(-2) sum_(k >= 0) (-1)^k h^(-k) / (k + 2)$，用 $1/h - 1/(2h^2) <= "ln"(1 + 1/h) <= 1/h$ 逐项估计，再与 $sum_h h^2$ 的显式值比较，余项之和不超过 $1/(2N)$。]

取 $N = 2^p$ 即得二进黎曼和，其误差不超过 $2^(-p-1)$；同一组估计还给出 $0.69314718 < "ln" 2 < 0.69314719$。

对 $[0, 1]^d$ 中的 $n$ 点配置 $P$，星偏差定义为 $d^*_infinity(P) = sup_(C in cal(C)_d) abs(lambda^d(C) - A(P, C) / n)$，其中 $A(P, C)$ 是落入 $C$ 的点数；记 $d^*_infinity(n, d)$ 为其最小值，$n^*_infinity(epsilon, d)$ 为使 $d^*_infinity(n, d) <= epsilon$ 成立的最小 $n$。括号覆盖给出夹逼：若 $A subset.eq C subset.eq B$，则 $C$ 的归一化局部偏差不超过两端点偏差与 $lambda^d(B) - lambda^d(A)$ 之和，因此一个 $delta$-括号覆盖把星偏差压到各端点偏差的最大值再加 $delta$。

#theorem[逆星偏差的界][存在绝对常数 $c, C > 0$ 与 $epsilon_0 > 0$，使对所有 $d >= 1$ 与 $0 < epsilon <= epsilon_0$，
$ c d epsilon^(-1) <= n^*_infinity(epsilon, d) <= C d epsilon^(-2) ; $
当 $d$ 固定时，存在 $C_d > 0$ 使 $n^*_infinity(epsilon, d) <= C_d epsilon^(-1) (1 + "ln" epsilon^(-1))^(d - 1)$。]

#proof[上界是 $d^*_infinity(n, d) <= C sqrt(d / n)$ 的等价形式，下界属于 Hinrichs 与 Steinerberger，固定维数的情形由 Hammersley 点集给出。概率证明则对指示函数用 Hoeffding 不等式：若一个 $(epsilon / 2)$-括号覆盖 $cal(B)$ 满足 $2 abs(cal(B)) e^(-n epsilon^2 / 2) <= 1$，则存在 $n$ 点配置使星偏差不超过 $epsilon$。]

整数 $m > 1$ 称为 Carmichael 数，如果它不是素数且对每个与 $m$ 互素的整数 $a$ 都有 $a^(m-1) equiv 1 ("mod" m)$。Korselt 判别法把这一条件化为：$m$ 无平方因子且每个素因子 $p$ 满足 $p - 1 divides m - 1$。Carmichael 的除子定理给出更强的 $p - 1 divides m / p - 1$，从而 $p^2 < m$；任意两个素因子还满足 $p divides.not q - 1$。

#theorem[Kellner–Sondow 数字和判别][记 $s_p(m)$ 为 $m$ 的 $p$ 进制数字和。整数 $m > 1$ 是 Carmichael 数，当且仅当 $m$ 无平方因子，且对每个素因子 $p$ 都有 $p <= s_p(m)$ 与 $s_p(m) equiv 1 ("mod" p - 1)$。]

#proof[数字和满足 $s_p(m) equiv m ("mod" p - 1)$，故第二个条件等价于 $p - 1 divides m - 1$；条件 $p <= s_p(m)$ 则排除了 $p^2$ 整除 $m$ 的情形，于是与 Korselt 判别法吻合。]

若进一步要求每个素因子 $p$ 满足 $s_p(m) = p$，则称 $m$ 为本原 Carmichael 数。$561$ 是最小的 Carmichael 数，但 $s_3(561) = 7 != 3$；$1729$ 则是本原的，因为 $s_7(1729) = 7$、$s_13(1729) = 13$、$s_19(1729) = 19$。

Carmichael 数的构造依赖有限阿贝尔群 $G$ 中的子集积。记 $D(G)$ 为 Davenport 常数，$Omega(n)$ 为 $n$ 的素因子个数，并定义 Baker–Schmidt 阈值
$ B_"BS"(G) = Omega(abs(G)) (ceil(frac("exp"(G)^2, 2) "ln"(2 abs(G))) + ceil("log"_2 (2 abs(G))) + 2) , $
其中 $"exp"(G)$ 为 $G$ 的指数。若 $G$ 中非单位元族 $(s_i)_(i in I)$ 满足 $abs(I) >= B_"BS"(G)$，则存在非平凡子群 $H$，其每个元素都可表为某个非空子集积；由此得到 $D(G) <= B_"BS"(G) + 1$。进一步，若 $D(G) <= r <= abs(P')$，则 $P'$ 中大小不超过 $r$ 且乘积为 $1$ 的非空子集至少有 $(abs(P') / r)^(r - D(G))$ 个。

最后考虑算术级数中的 Carmichael 数，记 $C_(a, M)(X)$ 为不超过 $X$ 且同余于 $a$ 模 $M$ 的 Carmichael 数个数。

#theorem[Matomäki 的二次剩余定理][对每个模数 $M >= 1$，存在 $X_0 >= 561$，使当 $X >= X_0$ 时，对每个满足 $"gcd"(a, M) = 1$ 且为模 $M$ 二次剩余的剩余类 $a$，都有 $C_(a, M)(X) >= X^(1/5)$。特别地，每个这样的剩余类含有无穷多个 Carmichael 数。]

#proof[证明以 Alford–Granville–Pomerance 的例外模数素数定理为输入：对 $0 < B < 5/12$，除去至多有限个例外除数，模数不超过 $x^B$ 的互素剩余类中的素数个数有对数级下界；配合二次剩余类的中国剩余定理粘合与上述子集积计数即得结论。互素性与 $M >= 1$ 的假设均不可去：模数为 $0$ 时计数恒为零，而 $M = 4$、$a = 0$ 时所有 Carmichael 数都是奇数。]
