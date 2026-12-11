== 错位度量、G-度量与欧氏畸变

错位度量只放宽了自距离为零这一条要求。设 $X$ 为集合。

#definition[错位度量与部分度量][
映射 $delta : X times X -> bb(R)$ 称为 $X$ 上的错位度量，如果对任意 $x, y, z in X$ 有 $0 <= delta(x, y)$，$delta(x, y) = 0$ 蕴含 $x = y$，$delta(x, y) = delta(y, x)$，并且 $delta(x, z) <= delta(x, y) + delta(y, z)$。若把第一条分离性公理换成 $x = y <=> delta(x, x) = delta(x, y) = delta(y, y)$，并附加 $delta(x, x) <= delta(x, y)$ 与 $delta(x, z) <= delta(x, y) + delta(y, z) - delta(y, y)$，则称 $delta$ 为部分度量。
]

每个度量都是错位度量，每个部分度量也都是错位度量；反过来，错位度量若在所有对角点取零，就恰好是度量。把对角线置零，令 $d_0 (x, y) = 0$（若 $x = y$），$d_0 (x, y) = delta(x, y)$（若 $x != y$），则 $d_0$ 是 $X$ 上的度量，并且逐点有 $d_0 <= delta$。例如 $bb(R)_(>=0)$ 上的 $p_(a, b)(x, y) = a abs(x - y) + b op("max")(x, y)$ 在 $a, b >= 0$ 且 $a + b > 0$ 时是部分度量；而 $bb(R)$ 上由 $delta_(3 slash 2)(x, y) = abs(x) + abs(y)$（$x != y$）与 $delta_(3 slash 2)(x, x) = 3 abs(x) slash 2$ 给出的函数是错位度量，却既非度量也非部分度量。

#theorem[零对角化与完备性][
设 $(X, delta)$ 为错位度量空间。称序列 $(x_n)$ $0$-收敛于 $l$，若 $delta(x_n, l) -> 0$；称其自收敛于 $l$，若 $delta(x_n, l) -> delta(l, l)$。若每个满足 $lim_(m, n -> infinity) delta(x_m, x_n) = L$ 的序列都自收敛于某个 $l$ 且 $delta(l, l) = L$，则每个 $0$-Cauchy 序列都 $0$-收敛；并且 $(X, delta)$ 是 $0$-完备的当且仅当 $(X, d_0)$ 是完备度量空间。
]

正半径的 Hitzler–Seda 球 $B_delta^("HS")(x, r) = lr(\{ x \}) union lr(\{ y in X | delta(x, y) < r \})$ 恰是 $d_0$ 的开球，因此由它生成的拓扑就是 $d_0$ 的度量拓扑：它可度量化且是 Hausdorff 的，自距离严格为正的点是孤立点，$delta$-有界性与 $d_0$-有界性一致，紧性等价于序列紧性。序列 $(x_n)$ 在此拓扑中收敛于 $l$，当且仅当它 $0$-收敛于 $l$ 或最终恒等于 $l$。

记 $cal(B)(X)$ 为非空闭 $delta$-有界子集，$cal(C)(X)$ 为非空紧子集。以 $delta(x, A) = op("inf")_(a in A) delta(x, a)$ 记点到集的距离，令 $sigma_delta(A, B) = op("sup")_(a in A) delta(a, B)$，$H_delta(A, B) = op("max")(sigma_delta(A, B), sigma_delta(B, A))$，则 $H_delta$ 在 $cal(B)(X)$ 与 $cal(C)(X)$ 上都是错位度量，且 $H_(d_0) <= H_delta$。若 $(X, delta)$ 为 $0$-完备，则 $(cal(C)(X), H_delta)$ 也是 $0$-完备的。若自映射对 $(f, g)$ 满足 $0 <= alpha < 1$ 与 $delta(f(x), g(y)) <= alpha delta(x, y)$，则称其为广义压缩对。非空 $0$-完备空间上的广义压缩对有唯一公共不动点；它诱导的紧超空间算子仍为广义压缩对，故有限族广义压缩对生成的 Hutchinson 算子有唯一公共紧吸引子 $A^*$，并且只要 $H_delta(A, T(A)) <= epsilon$ 或 $H_delta(A, S(A)) <= epsilon$，就有 $H_delta(A, A^*) <= epsilon slash (1 - alpha_*)$。

#definition[G-度量与 g-度量][
设 $l >= 1$。映射 $g : X^(l+1) -> bb(R)$ 称为 $X$ 上的 $l$ 阶 g-度量，如果 $g$ 非负，$g(v) = 0$ 当且仅当 $v$ 的各分量全相等，$g$ 在分量的任意置换下不变，关于取值范围单调（$u$ 的取值集合含于 $v$ 的取值集合时 $g(u) <= g(v)$），并满足把一个分量换成任意点所得到的多边形型三角不等式。特别地，$l = 2$ 的情形与满足相应公理的三元函数 $G : X^3 -> bb(R)$ 完全等价；$l = 1$ 时 g-度量恰好是普通度量。
]

#theorem[诱导度量与完备性][
令 $d_g (x, y) = op("max")(g(x, y, dots, y), g(y, x, dots, x))$。对 $l$ 阶 g-度量 $g$，$d_g$ 是 $X$ 上的度量，且 $g(x, y, dots, y) <= d_g (x, y) <= l g(x, y, dots, y)$；序列收敛、Cauchy 序列与完备性在 $(X, g)$ 与 $(X, d_g)$ 中一致。对三元情形，令 $d_G (x, y) = G(x, y, y) + G(y, x, x)$，则 $3 slash 2 G(x, y, y) <= d_G (x, y) <= 3 G(x, y, y)$，同样的等价也成立。
]

在度量空间上取 $g(v) = op("max")_(i, j) d(v_i, v_j)$ 即得 $l$ 阶 g-度量，所以 $bb(R)$ 是完备的而 $(0, infinity)$ 不是。布尔集上的一个例子表明三元函数可以不对称，此时 $d_G$ 仍给出度量。

设 $I$ 为有限集。中心化半正定矩阵构成 $cal(O)_I (bb(R)) = lr(\{ Q in M_I (bb(R)) | Q >= 0, sum_j Q_(i j) = 0 \})$；其正部之和 $op("pos")(Q)$ 连续，单位切片 $op("pos")(Q) = 1$ 是紧集。对核 $d$ 与参数 $C$，$C$-畸变二次型把 $Q$ 的正部按 $d$ 的值相加、负部乘以 $C^2$ 后再相加。半度量 $d$ 具有 $p$-负型，是指对每个有限子集与每个零和向量，核 $d^p$ 的二次型非正。

#theorem[有限半度量空间的欧氏畸变][
设 $(I, d)$ 为有限半度量空间，$C >= 1$。则存在到某个实 Hilbert 空间的畸变至多 $C$ 的双 Lipschitz 嵌入，当且仅当对每个非零的中心化半正定矩阵 $Q$，以 $d^2$ 为核的 $C$-畸变二次型在 $Q$ 处非正。此时欧氏畸变满足 $c_2 (I, d)^2 = op("max")(1, op("sup")_Q op("llr")(d, Q))$，其中上确界取遍单位切片中的 $Q$，$op("llr")(d, Q)$ 是正部之和与负部之和的比值。
]

半度量 $d$ 具有 $p$-负型当且仅当存在实 Hilbert 空间 $H$ 与映射 $phi : X -> H$，使 $d(x, y)^p = norm(phi(x) - phi(y))^2$；并且 $0 <= p < q$ 时，$q$-负型蕴含严格 $p$-负型。有限决定性则表明：可嵌入某个 Hilbert 空间当且仅当每个有限子集可嵌入同维的欧氏空间。

控制函数是指在 $(0, infinity)$ 上不减且 $lim_(t -> 0^+) f(t) = - infinity$ 的函数。称 $D : X times X -> bb(R)$ 为带见证 $(f, alpha)$ 的 $cal(F)$-度量，如果 $D$ 非负、分离、对称，且对任意有限链 $x = x_0, dots, x_n = y$，只要 $D(x, y) > 0$，就有 $f(D(x, y)) <= sum_(i < n) f(D(x_i, x_(i+1))) + alpha$。每个度量都是 $cal(F)$-度量；有界 2-度量给出的 $D_sigma (x, y) = op("sup")_a sigma(a, x, y)$ 也是。由开球生成的拓扑是 Hausdorff 且第一可数的，其序列收敛与 $D$-收敛一致，紧性等价于序列紧性。非空完备 $cal(F)$-度量空间中压缩常数 $k in (0, 1)$ 的自映射有唯一不动点，Picard 迭代收敛于它。

#definition[模糊度量][
设 $T$ 为连续三角模。映射 $M : X times X times bb(R) -> [0, 1]$ 称为 $X$ 上的模糊度量，如果 $M(x, y, 0) = 0$；对 $t > 0$ 有 $M(x, y, t) > 0$，且 $M(x, y, t) = 1$ 当且仅当 $x = y$；$M$ 关于两个点对称；并且对任意 $x, y, z in X$ 与 $s, t > 0$ 有 $M(x, y, s + t) >= T(M(x, z, s), M(z, y, t))$。
]

模糊度量关于时间单调，相异两点在任意正时刻的值严格小于 $1$。度量空间给出标准模糊度量 $M_d (x, y, t) = t slash (t + d(x, y))$（$t > 0$），它满足 $lim_(t -> infinity) M_d (x, y, t) = 1$；而把相异点的值恒取为 $1 slash 2$ 的离散阈值模糊度量不满足这一渐近条件。
