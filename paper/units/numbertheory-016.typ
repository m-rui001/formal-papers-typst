== Artin 原根猜想、渐近加性基与自守形式

设 $p$ 为素数，$a$ 为整数。若 $a$ 模 $p$ 的乘法阶等于 $p-1$，则称 $a$ 为模 $p$ 的原根。称整数 $a$ 为 Artin 原根基，如果使 $a$ 成为原根的素数有无穷多个；这等价于对每个界 $n$ 都存在素数 $p > n$，使 $a$ 模 $p$ 的阶为 $p-1$。原根性有若干等价的刻画：$a$ 模 $p$ 生成非零剩余类的乘法群，$a^(p-1) = 1$，并且对 $p-1$ 的每个素因子 $l$ 都有 $a^((p-1)/l) != 1$。

#theorem[Artin 原根猜想][若整数 $a != -1$ 且 $a$ 不是完全平方数，则 $a$ 是 Artin 原根基。]

两个排除条件都是必要的：$-1$ 模 $p$ 的阶为 $p-1$ 当且仅当 $p in {2,3}$，完全平方数模任一奇素数的阶都整除 $(p-1)/2$，故二者都不是原根基；在猜想成立的条件下，这两个条件反过来也刻画了全部原根基。猜想的局部障碍可由二次互反律给出：若 $q$ 为素数，$16 divides L$，$q divides L$，$b$ 与 $L$ 互素且 Jacobi 符号 $lr((q/b)) = 1$，则同余于 $b$ 模 $L$ 的素数中没有一个以 $q$ 为原根；例如同余于 $899$ 模 $1680$ 的素数不以 $3$、$5$、$7$ 中任何一个为原根。Heath-Brown 证明了：只要 $q_1, q_2, q_3$ 是互异素数，即可构造模数 $L$ 与剩余类 $b$，使三者中至少有一个是 Artin 原根基；特别地，至多两个素数不是原根基，并且存在无穷多对素数互为原根。对非零整数 $a$，阶倒数和
$ S_a (x) = sum_(p < x, p divides.not a) 1 / op("ord")_p (a) $
非负且关于 $x$ 单调，以 $O(x / log x)$ 为上界，并随 $x -> infinity$ 趋于无穷。

设 $A subset bb(N)$，记 $A(x) = abs(lr(\{ a in A : 1 <= a <= x \}))$，并以 $h A$ 表示 $A$ 的 $h$ 重和集。若 $bb(N) without h A$ 有限，则称 $A$ 为 $h$ 阶渐近加性基；若它的任何真子集都不是 $h$ 阶渐近加性基，则称它极小。对 $a in A$，本质和集 $E_h (A, a) = h A without h (A without {a})$ 由那些删去 $a$ 后无法表示的数组成。若此外存在 $c > 0$ 使 $A(x) < c x^(1/h)$ 对充分大的 $x$ 成立，则称该基是瘦的。

#proposition[极小性判别][设 $A$ 为 $h$ 阶渐近加性基。则 $A$ 极小当且仅当对每个 $a in A$，本质和集 $E_h (A, a)$ 无穷。若 $h >= 2$，且对每个 $a in A$ 存在 $c > 0$，使
$ c A(x)^(h-1) <= abs(E_h (A, a) inter lr([1, x])) $
对充分大的 $x$ 成立，则 $A$ 极小。]

自然数全体与每个上射线都是任意正阶的渐近加性基，但都不是极小的；偶数集合不是任何阶的渐近加性基。构造瘦基的经典方法是用数位支撑。记 $"supp"(n)$ 为正整数 $n$ 的二进制展开中非零位的指标集合，则 $n$ 由其支撑唯一确定，支撑互不相交的数相加时支撑取并。对 $g >= 2$ 与 $W subset bb(N)$，令 $A_g (W)$ 由所有形如 $sum_(f in F) a_f g^f$ 的数组成，其中 $F$ 遍历 $W$ 的非空有限子集且 $1 <= a_f <= g-1$；其元素恰为非零 $g$ 进制数字都落在 $W$ 中的正整数。若 $W(x) = theta x + O(1)$ 且 $theta > 0$，则 $A_g (W)(x) approx x^theta$。

#theorem[g 进分拆基定理][设 $g >= 2$，$h >= 1$，且 $W_1, dots, W_h$ 覆盖 $bb(N)$。则 $union.big_(i=1)^h A_g (W_i)$ 的 $h$ 重和集恰为 $lr(\{ n : n >= h \})$，因而是 $h$ 阶渐近加性基。若 $W_1, dots, W_h$ 两两不交且 $abs(W_i inter lr([1, m])) = m/h + O(1)$，则该基是瘦的。]

将一个数集反复作数位提升可得另一种构造：若 $A$ 对 $b a + 1$ 与 $b a + 2$ 封闭，且种子区间 $lr([M, b M + h - 1])$ 已含于 $h A$，则当 $h >= b - 1$ 时有 $lr([M, infinity)) subset h A$；每一步把 $n$ 换成 $(n-h)/b$，故所需步数为 $O(log (n/M))$。底数 $4$ 时 $h = 2$ 不再足够。另一类问题以渐近公式的形式出现：记 $G(N)$ 为和为 $N$ 的有序奇素数对的数目，
$ M(N) = frac(N, phi(N)) product_(p divides.not N) lr((1 - frac(1, (p-1)^2))) frac(N, (log N)^2) $。
Hardy–Littlewood 猜想断言 $G(2k) / M(2k) -> 1$；其中的 Euler 乘积对偶数 $N$ 收敛且为正，对奇数 $N$ 则因 $p = 2$ 的因子而为零。

转到上半平面 $bb(H)$ 上的自守问题。点对不变量
$ u(z, w) = frac(norm(z - w)^2, 4 op("Im") z op("Im") w) $
与双曲距离由 $2 u + 1 = op("cosh") d(z, w)$ 相联系。

#theorem[双曲轨道计数][不变量 $u$ 在 $"SL"(2, bb(R))$ 的作用下不变。设 $sqrt(3)/2 <= op("Im") z$ 且 $X >= 1$，则满足 $u(z, gamma z) <= X$ 的 $gamma in "SL"(2, bb(Z))$ 不超过 $256 op("Im") z X$ 个。于是对任意 $w$，Poincaré 级数 $sum_gamma (1 + u(w, gamma z))^(-s)$ 在 $s > 1$ 时收敛，并在 $s = 2$ 时有 $O(op("Im") z)$ 的界。]

Fuchsian 群的算术性按 Borel–Margulis 的方式定义，即它在与正时 Lorentz 群的标准同构下的像为算术子群；这一性质在换位化、共轭与有限指数扩张下不变。模群与 Sanov 子群都是算术的，而由单个双曲元生成的循环群不是，说明非初等性不可省去。

#theorem[算术 Fuchsian 群的换位化子][设 $Gamma$ 为 $op("PSL")(2, bb(R))$ 的离散、余有限、非初等算术子群。则 $Gamma$ 的换位化子与它的轴自同构群相同，二者在 $op("PSL")(2, bb(R))$ 中稠密，而 $Gamma$ 在轴自同构群中的指数为无穷。特别地，轴集相同的两个这类群彼此换位。]

自守形式一侧的局部数据由 Hecke 关系与 Satake 参数给出。设 $R$ 为交换环，$q in R$。二次关系 $H_q (T) = (T-q)(T+1) = 0$ 等价于 $T^2 = (q-1) T + q$；当 $q+1$ 可逆时，$u^(-1)(T+1)$ 与 $-u^(-1)(T-q)$ 是幂等、正交且和为 $1$ 的两个投影。完全齐次 Satake 多项式 $h_m (alpha, beta) = sum_(j=0)^m alpha^j beta^(m-j)$ 满足
$ (alpha - beta) h_m (alpha, beta) = alpha^(m+1) - beta^(m+1) $
以及相应的二阶递推；当 $alpha beta = 1$ 时它化为第二类 Chebyshev 多项式 $S_m (alpha + beta)$，且有 $abs(S_m (2 cos theta)) <= m + 1$。由此得到 Petersson–Kuznetsov 谱迹的界：非负权与温和参数下，$abs(sum_f w_f S_m (lambda_f)) <= (m+1) sum_f w_f$。三变量情形用形状为 $(k+l, k, 0)$ 的三次 Schur 多项式描述 $op("GL")_3$ 的局部 Hecke 特征值，它由 Jacobi 双交替式刻画，满足 Pieri 乘法规则，并在 $gamma = 0$ 时化为 $(alpha beta)^k h_l (alpha, beta)$；幂和则满足三项 Newton 递推。

#theorem[三次 Schur 多项式的维数与范数][对 $k, l in bb(N)$，有
$ 2 s_((k+l, k, 0)) (1, 1, 1) = (k+1)(l+1)(k+l+2) $；
若复数 $alpha, beta, gamma$ 满足 $norm(alpha), norm(beta), norm(gamma) <= B$，则
$ norm(s_((k+l, k, 0)) (alpha, beta, gamma)) <= frac((k+1)(l+1)(k+l+2), 2) B^(2k+l) $。]

作为具体例子，模 $5$、$8$、$40$ 的三个本原二次特征的乘积给出一个 $1600$ 级三次自偶 $L$ 函数：它在不整除 $1600$ 的素数处的 Satake 参数都是单位模且乘积为 $1$，其 Dirichlet 系数由这些参数的三次 Schur 多项式给出。
