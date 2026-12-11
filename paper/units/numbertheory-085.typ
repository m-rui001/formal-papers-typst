== Mahler 测度、Markoff 数、模群与 Lucas 序列

设 $sigma$ 为有限指标集，$bb(T) = bb(R) slash bb(Z)$ 为单位圆群。多元多项式的 Mahler 测度由环面上的积分给出。

#definition[Mahler 测度][
设 $P in bb(C)[X_1, dots, X_sigma]$ 且 $P != 0$。其对数 Mahler 测度为
$ m(P) = integral_(bb(T)^sigma) log norm(P(e^(2 pi i theta_1), dots, e^(2 pi i theta_sigma))) dif theta_1 dots dif theta_sigma $，
并记 $M(P) = exp(m(P))$。
]

一元的稀疏情形有与次数无关的次水平集估计：若 $Q$ 至多有 $K$ 个非零项，则存在只依赖于 $K$ 的常数 $C_K >= 1$，使圆周上的 Haar 概率测度满足
$ mu(lr(\{ theta | norm(Q(e^(2 pi i theta))) <= y \})) <= C_K y^(alpha_K) $，
其中 $alpha_K = 1/(2^K - 1)$。更一般地，若概率空间上的非负可测函数 $f$ 满足幂次次水平集估计 $mu(lr(\{ f <= y \})) <= C y^alpha$（$alpha > 0$），则其零点集为零测集，且 $log f$ 的各阶矩有一致上界。测度的另一端是判别式：次数为 $d$ 的整系数多项式 $f$ 满足 $abs(op("disc")(f)) <= d^d M(f)^(2 d - 2)$，由此得到整本原元与数域根判别式的相应界。

为把一元结果搬到多元情形，对 $r in bb(Z)^sigma$ 定义格 Boyd 高度 $beta(r)$ 为所有满足 $sum_i v_i r_i = 0$ 的非零整向量 $v$ 的 $norm(v)_infinity$ 的下确界。高度超过多项式的指数直径时，Kronecker 代换 $X_i arrow.r X^(r_i)$ 在支集上是单射，故保持非零项数与系数上确界范数。

#theorem[Boyd–Lawton 定理][
设 $P != 0$。对 $r in bb(Z)^sigma$，令 $tilde(P)^((r))$ 为清除负指数后的 Kronecker 特化。则当 $beta(r) -> infinity$ 时，
$ m(tilde(P)^((r))) -> m(P) $，等价地 $M(tilde(P)^((r))) -> M(P)$。
]

#proof[
特化沿单项式曲线 $theta arrow.r (r_i theta)_i$ 取值，故其模与 $P$ 在该曲线上的值一致；稀疏次水平集估计给出对数矩的一致可积性，再结合连续环面上的均分布即得极限。
]

正整数解 $a^2 + b^2 + c^2 = 3 a b c$ 称为正 Markoff 三元组。沿最大坐标作 Vieta 下降，可把任意三元组化为最大坐标不超过 $6$ 的情形；反向的 Vieta 上升则说明 Markoff 数有无穷多个。

#definition[Markoff 数][
整数 $q$ 称为 Markoff 数，如果它是某个正 Markoff 三元组的坐标。每个 Markoff 数都为正，并且可作为某个有序解 $0 < a <= b <= q$ 的最大坐标出现。
]

#theorem[Markoff 数的算术性质][
正 Markoff 三元组的任意两个不同坐标互素，且没有坐标被 $3$ 整除。若 $q$ 为 Markoff 数，则 $-1$ 是模 $q$ 的平方，$q$ 的每个奇素因子都模 $4$ 余 $1$；特别地，$q$ 是两个自然数平方之和，且模 $4$ 余 $1$ 或 $2$。
]

Frobenius 猜想断言：Markoff 数 $q$ 唯一确定有序解中的 $(a, b)$，等价地，最大坐标相同的两个正三元组只相差坐标置换。该断言对不超过 $5$ 的整数成立；$1, 2, 5, 29, 34$ 是 Markoff 数，而 $3$ 不是。去掉正性或最大坐标条件时结论失效。

设 $bb(H)$ 为上半平面，$S$ 与 $T$ 为模群 $op("SL")_2(bb(Z))$ 的标准生成元。

#theorem[模群的自由积分解][
$ bb(Z) slash 2 bb(Z) * bb(Z) slash 3 bb(Z) arrow.l.r.double op("PSL")_2(bb(Z)) $，同构由 $S$ 与 $T S$ 的像诱导。特别地，$op("PSL")_2(bb(Z))$ 的中心平凡，其有限阶元素共轭于 $1$、$S$、$U$ 或 $U^2$，可实现的阶恰为 $1, 2, 3$；而 $op("SL")_2(bb(Z))$ 中有限阶元素的阶只能是 $1, 2, 3, 4, 6$。
]

Ford 圆把尖点 $p slash q$ 对应到圆心为 $p slash q + i slash (2 q^2)$、半径为 $1 slash (2 q^2)$ 的圆。互素分数 $p_1 slash q_1$ 与 $p_2 slash q_2$ 所对应的两圆相切，当且仅当 $abs(p_1 q_2 - p_2 q_1) = 1$；此时切点为 $(p_1 q_1 + p_2 q_2 + i) slash (q_1^2 + q_2^2)$，并且它们都与中间分数对应的圆相切。这些圆在上半平面中即 horoball，其定义在模群作用下协变。

同余子群方面，$Gamma_0(2)$ 由 $T$、$S T^2 S$ 与 $-1$ 生成；theta 子群 $Gamma_theta$ 在模群中指数为 $3$，主同余子群 $Gamma(2)$ 指数为 $6$，且 $Gamma_theta$ 模 $Gamma(2)$ 的指数为 $2$。相应的基本域为标准域 $cal(D)$、$cal(F)_3$ 以及 $cal(F)_6 = cal(F)_3 union S cal(F)_3$，边界粘合由 $T$、$S$、$T^2$ 及水平剪切给出。标准域在高度 $y >= 1$ 处截断后，双曲面积为 $pi slash 3 - 1 slash y$，且标准域中的点在轨道上取得最大虚部。射影群 $op("PGL")_2(bb(Z))$ 有表示 $chevron.l R, S, N | S^2 = (R S)^3 = N^2 = (N R)^2 = (N S)^2 = 1 chevron.r$；其上的整 metaplectic 双覆盖是三股辫群模去全扭转四次幂的商，核由 $S^4$ 生成，奇 theta 子群在其中指数为 $3$，并含有秩二的自由 Sanov 子群。

最后考虑二阶递推给出的 Lucas 序列 $U_n(P, Q)$ 与 $V_n(P, Q)$。

#theorem[强整除性][
设 $P, Q in bb(Z)$ 互素，则对任意 $m, n$，
$ op("gcd")(U_m(P, Q), U_n(P, Q)) = abs(U_(op("gcd")(m, n))(P, Q)) $。
特别地，相邻两项互素；$P >= 2$、$Q = 1$ 时序列非退化。
]

模奇素数 $p$ 且 $p divides.not Q$ 时，$U_p(P, Q)$ 模 $p$ 等于判别式 $P^2 - 4 Q$ 的 Legendre 符号，$V_p(P, Q)$ 模 $p$ 等于 $P$；出现阶 $r(p)$ 整除 $p$ 减去该符号的绝对值，判别式模 $p$ 为零时 $r(p) = p$，而 $p divides P$ 时 $r(p) = 2$。二进指标满足 $V_(2^(k+1))(P, Q) = V_(2^k)(P, Q)^2 - 2 Q^(2^k)$；当 $P = 2 c$、$Q = 1$ 时有 $V_(2^k)(2 c, 1) = 2 S_k(c)$，其中 $S_(k+1)(c) = 2 S_k(c)^2 - 1$，且这些迭代多项式两两互素。经典 Lucas 数 $L_n$ 满足 $L_n = phi^n + psi^n$ 与 $phi^(n-1) <= L_n <= phi^(n+1)$。一个未解决的猜想是：若 $n >= 2$ 且存在 $1 <= k < 2^n - 1$ 使 Fermat 数 $F_n$ 整除 $V_(2^k)(6, 1)$，则 $F_n$ 为素数。
