== 次线性期望、Choquet 积分与弱大数定律

设 $E$ 为半赋范实向量空间。若存在 $C > 0$ 与 $m in bb(N)$，使函数 $phi : E -> bb(R)$ 满足
$ abs(phi(x) - phi(y)) <= C (1 + norm(x)^m + norm(y)^m) norm(x - y) quad (x, y in E), $
则称 $phi$ 属于局部 Lipschitz 且多项式增长的检验函数类 $C_(l, "Lip")(E)$；一致有界且全局 Lipschitz 的函数构成 $C_(b, "Lip")(E)$。这两个类对有限元复合封闭，$C_(l, "Lip")(E)$ 对自然数幂封闭；$x mapsto abs(x)^p$（$p >= 1$）以及 $abs(x)$ 与 $1$ 的较大者的 $p$ 次幂（$p >= 0$）都属于 $C_(l, "Lip")(bb(R))$，截断的指数函数属于 $C_(b, "Lip")(bb(R))$。

#definition[次线性期望空间][
设 $Omega$ 为可测空间，$cal(H) subset.eq Omega -> bb(R)$ 由可测函数组成，并且对任意 $n in bb(N)$、$X_1, dots, X_n in cal(H)$ 与 $phi in C_(l, "Lip")(bb(R)^n)$ 有 $phi(X_1, dots, X_n) in cal(H)$。泛函 $hat(E) : cal(H) -> [-infinity, infinity]$ 称为次线性期望，若它单调、保常数、次可加且正齐次；此时 $(Omega, cal(H), hat(E))$ 称为次线性期望空间，其共轭下期望定义为 $underline(E)(X) = -hat(E)(-X)$。
]

由次可加性与正齐次性可得现金可加性 $hat(E)(X + c) = hat(E)(X) + c$。若 $hat(E)(abs(X)) != infinity$，则 $hat(E)(X)$ 与 $underline(E)(X)$ 皆为有限实数，且 $-hat(E)(abs(X)) <= hat(E)(X) <= hat(E)(abs(X))$。其诱导的上容量为 $V(A) = inf lr(\{ hat(E)(xi) : xi in cal(H), 1_A <= xi \})$，下容量为 $v(A) = 1 - V(A^c)$；以示性函数代入即得 Markov 型不等式。若改在有限维向量空间上以序单位 $u$ 表述，则次线性期望与一致性风险度量等价，且满足 $underline(epsilon)(-x) = -epsilon(x)$ 的元素构成均值确定子空间，$epsilon$ 在其上为正线性泛函。

#definition[Choquet 积分][
设 $V : cal(P)(Omega) -> bb(R)$ 为集合函数，$X : Omega -> bb(R)$。令
$ C_V[X] = integral_0^infinity V lr(\{ omega : X(omega) >= t \}) dif t - integral_(-infinity)^0 (1 - V lr(\{ omega : X(omega) >= t \})) dif t, $
其中两个尾积分取非负广义实值。两者皆有限时，称 $X$ 关于 $V$ Choquet 可积。
]

正的尾积分关于 $V$ 单调，负的尾积分关于 $V$ 反单调。若 $V(Omega) = 1$ 且 $X >= 0$，则负部消失且 $C_V[X] >= 0$；在 $V(Omega) = 1$ 时常值观测量 $c$ 的 Choquet 积分为 $c$。正尾积分可由二进单调尾块之和从上下两侧夹逼，其变体给出带符号积分的相应估计。

#theorem[线性包络表示][
设 $E$ 为带偏序的实向量空间，$u in E$ 为序单位，$epsilon : E -> bb(R)$ 为次线性期望。令 $cal(M)_epsilon$ 为满足 $phi(u) = 1$ 且 $phi(x) <= epsilon(x)$（对一切 $x in E$）的正线性泛函 $phi$ 之集。则 $cal(M)_epsilon$ 非空，在代数对偶中为凸集，并且
$ epsilon(x) = sup_(phi in cal(M)_epsilon) phi(x), quad underline(epsilon)(x) = inf_(phi in cal(M)_epsilon) phi(x). $
]
#proof[对给定的 $x_0$，先在由 $u$ 与 $x_0$ 张成的子空间上构造满足 $phi(x_0) = epsilon(x_0)$ 的正线性泛函，再用 Hahn–Banach 定理保序延拓到整个 $E$，故上确界可达。反向不等式由 $cal(M)_epsilon$ 的定义直接得到，凸性来自正线性泛函的凸组合仍为正线性泛函。]

反之，非空、归一化且逐点有上界的正线性泛函族的上包络总是次线性期望。因此次线性期望可由一致性、两点归一化与线性包络表示三者互相刻画。

记 $N_p(X) = (epsilon(abs(X)^p))^(1/p)$（$p > 0$）。

#proposition[次线性期望的积分不等式][
设 $Phi : bb(R) -> bb(R)$ 为凸函数，$p, q > 1$ 为共轭指数。则
$ Phi(epsilon(X)) <= epsilon(Phi compose X), quad epsilon(abs(X Y)) <= N_p(X) N_q(Y), $
$ N_p(X + Y) <= N_p(X) + N_p(Y) quad (p >= 1), quad N_r(X) <= N_s(X) quad (0 < r <= s). $
]
#proof[Jensen 不等式由凸函数的支撑仿射下界与单调性、次可加性得到；其余各条由 Young 不等式与次可加性、正齐次性推出。]

特别地，$p = q = 2$ 给出次线性 Cauchy–Schwarz 不等式。若 $epsilon(-X) = -epsilon(X)$，则含混方差满足 $inf_mu epsilon((X - mu)^2) = epsilon(X^2) - epsilon(X)^2$，并有相应的 Steiner 型分解。

给定非空的可数可加概率测度族 $cal(P)$，上概率 $V(A) = sup_(P in cal(P)) P(A)$ 与下概率 $v(A) = inf_(P in cal(P)) P(A)$ 满足 $v(A) = 1 - V(A^c)$；$V$ 有限次可加，$v$ 对不交可测集超可加。由此得到 Markov、Chebyshev 与指数型 Chernoff 尾界，以及 Borel–Cantelli 第一引理：若 $sum_n V(A_n) < infinity$，则 $V(lim sup_n A_n) = 0$。在广义实值框架下，同一结论对满足规范性、单调性与可数次可加性的公理化次可加容量成立，并可由扩展次线性期望经示性函数相容性诱导。全体 Dirac 测度组成的族表明，向下的单调连续性一般不成立。

设 $X : Omega -> V_1$ 与 $Y : Omega -> V_2$ 为有界连续观测量。若对每个有界连续函数 $phi : V_1 times V_2 -> bb(R)$，有界连续函数 $psi$ 满足 $psi(omega) = epsilon(phi(X(omega), Y))$ 且 $epsilon(phi(X, Y)) = epsilon(psi)$，则称 $Y$ 次线性独立于 $X$。当 $V_1, V_2$ 为 $bb(R)$ 或有限维坐标空间时，$psi$ 可取为迭代切片，故该定义与无辅助函数的表述等价。由此得到连续检验函数的解耦、非负观测量矩的分解 $epsilon(X Y) = epsilon(X) epsilon(Y)$，以及中心化时的二阶矩可加性 $epsilon((X + Y)^2) = epsilon(X^2) + epsilon(Y^2)$。

#example[六状态空间上的不对称性][
在 $Omega = {1, 2, 3} times {1, 2}$ 上取由两个乘积测度组成的可信集，并令 $epsilon$ 为相应的上期望。则存在中心化的 $X, Y$，即 $epsilon(plus.minus X) = epsilon(plus.minus Y) = 0$，使 $Y$ 次线性独立于 $X$ 而反向不成立，并且 $X$ 与 $Y$ 不具有相同的次线性分布。
]

#theorem[最大分布与弱大数定律][
设 $epsilon$ 为有界连续函数空间上的次线性期望，$a <= b$，观测量列 $X_1, X_2, dots$ 依次次线性独立，且每个 $X_i$ 在 $[a, b]$ 上最大分布，即对一切有界连续 $phi$ 有 $epsilon(phi compose X_i) = sup_(v in [a, b]) phi(v)$。记 $overline(X)_n = (1/n) sum_(i=1)^n X_i$。则 $overline(X)_n$ 仍在 $[a, b]$ 上最大分布，并且
$ lim sup_(n -> infinity) epsilon(phi compose overline(X)_n) <= sup_(v in [a, b]) phi(v), quad lim inf_(n -> infinity) underline(epsilon)(phi compose overline(X)_n) >= inf_(v in [a, b]) phi(v). $
]
#proof[关键估计是 $epsilon(d^2(overline(X)_n)) = O(1/n)$，其中 $d$ 为到区间 $[a, b]$ 的距离；它由逐点二次铰链不等式与对 $n$ 的归纳得到。再与 $phi$ 的 Lipschitz 性结合，即得 $O(n^(-1/2))$ 的两侧估计。]

在均值确定的情形，即 $underline(epsilon)(X_i) = epsilon(X_i) = mu$ 且二阶矩一致有界时，两侧极限重合为 $phi(mu)$。取区间乘积空间上的坐标投影可知，在严格含混 $a < b$ 时上述速率不可改进。同分布与扩展负相依的相应概念在多项式增长的检验函数类上定义，其典型例子由乘积可信集给出，常数 $K = 2$ 即为尖锐的。
