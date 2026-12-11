== 不动点定理

设 $(X, d)$ 为度量空间，$T : X -> X$ 为自映射，$T^n$ 为其 $n$ 次迭代。称 $T$ 为 Picard 算子，若它有唯一不动点 $x^*$，且对每个 $x_0 in X$ 均有 $T^n x_0 -> x^*$；若只要求每条轨道收敛到某个可依赖于初值的不动点，则称 $T$ 为弱 Picard 算子。度量压缩条件有多种互不等价的形式。

#definition[压缩型自映射][
若对每个 $epsilon > 0$ 存在 $delta > 0$，使 $epsilon <= d(x, y) < epsilon + delta$ 时有 $d(T x, T y) < epsilon$，则称 $T$ 为 Meir–Keeler 压缩；若存在辅助函数 $F$ 与正控制函数 $phi$，使 $T x != T y$ 时
$ F(d(T x, T y)) + phi(d(x, y)) <= F(d(x, y)) $，
则称 $T$ 为 $(phi, F)$-压缩。此外还有 Ćirić 拟压缩、弱压缩与 Boyd–Wong 压缩、双度量压缩以及沿轨道平均的多项式压缩等变体。
]

#theorem[单值压缩的不动点定理][
设 $X$ 非空完备。Meir–Keeler 压缩、$(phi, F)$-压缩、弱压缩与连续的路径平均多项式压缩各自具有唯一不动点 $x^*$，且对每个 $x_0 in X$ 有 $T^n x_0 -> x^*$。对 Ćirić 拟压缩，只需假设 $X$ 关于 $T$ 轨道完备；对双度量压缩，辅助度量可以不完备。
]
#proof[
压缩不等式使相邻步长 $d(T^(n+1) x_0, T^n x_0)$ 几何地或超几何地衰减，故轨道为 Cauchy 列；完备性或轨道完备性给出极限，再由连续性或闭图性知极限为不动点。严格压缩性给出唯一性，步长估计则给出到不动点的先验与后验误差界。
]

多步情形把单值压缩推广到 $k$ 元算子。

#theorem[多步压缩的不动点定理][
设 $k >= 1$，$X$ 非空完备，$T : X^k -> X$。若存在非负权 $alpha_0, dots, alpha_(k-1)$，其和严格小于 $1$，使对任意 $x_0, dots, x_k in X$ 有
$ d(T(x_0, dots, x_(k-1)), T(x_1, dots, x_k)) <= sum_(i=0)^(k-1) alpha_i d(x_i, x_(i+1)) $，
则 $T$ 有唯一 Prešić 不动点 $x^* = T(x^*, dots, x^*)$，且由任意初始 $k$ 元组出发的递推序列 $x_(n+k) = T(x_n, dots, x_(n+k-1))$ 收敛到 $x^*$。以比较函数取代权和，可得广义 Matkowski 压缩的同一结论。
]
#proof[
取对角映射 $x mapsto T(x, dots, x)$。逐项伸缩给出它以权之和为常数压缩，故其唯一不动点即唯一的 Prešić 不动点。多步序列的误差由特征方程 $sum_(i=0)^(k-1) alpha_i theta^i = theta^k$ 在 $(0, 1)$ 内的唯一正根控制。
]

集值情形先在闭有界超空间上建立度量结构。

#theorem[集值压缩的不动点定理][
设 $X$ 非空完备，$cal(F) : X -> cal(P)(X)$ 取非空闭有界值，$H$ 为 Hausdorff 距离。若存在 $L in [0, 1)$ 使
$ H(cal(F)(x), cal(F)(y)) <= L d(x, y) $，
则存在 $x in X$ 使 $x in cal(F)(x)$；若 $cal(F)$ 另有严格不动点，则该不动点问题关于 Pompeiu–Hausdorff 距离是良定的。
]
#proof[
逐步选取 $x_(n+1) in cal(F)(x_n)$ 使其与 $x_n$ 的距离接近点到集距离，压缩条件给出步长的几何控制，故 $(x_n)$ 为 Cauchy 列。极限由闭值性与 Hausdorff 距离的估计成为不动点。闭有界超空间的完备性与全有界性分别由底空间的相应性质传递。
]

在有限维实赋范空间的非空紧凸集上，闭图对应有 Kakutani 不动点；Lassonde 的定理把它推广到两因子以及有限循环的耦合对应。同一框架还给出概率测度空间上的 Kakutani–Fan–Glicksberg 定理，其中概率测度经由对有界连续函数的积分嵌入弱星对偶。

#theorem[KKM 定理与 Ky Fan 不等式][
设 $E$ 为实拓扑向量空间，$X subset E$，$(F(x))_(x in X)$ 满足：对每个有限非空 $A subset X$ 有 $op("conv")(A) subset union_(x in A) F(x)$。若 $K subset E$ 非空紧凸，$X subset K$，且每个 $F(x)$ 在 $K$ 中闭，则 $inter.big_(x in X) F(x) != emptyset$。特别地，若 $phi : E times E -> bb(R)$ 满足 $phi(y, y) <= 0$，且 $lr(\{ x in K | phi(x, y) > 0 \})$ 对每个 $y in K$ 闭，则存在 $y^* in K$ 使 $phi(x, y^*) <= 0$ 对一切 $x in K$ 成立。
]
#proof[
有限情形归结为标准单纯形上的闭覆盖交定理，一般情形由有限交性质与紧性得到。Ky Fan 不等式只需验证严格正截口构成 KKM 族。以凸下半连续势与两个满足 $h <= g$ 的双函数耦合，可得 Mosco 的均衡择一。
]

#example[分离与反例][
恒等映射是弱 Picard 算子但不是 Picard 算子；半开区间 $(0, 1]$ 上的压缩 $x mapsto x \/ 2$ 无不动点，说明完备性不可省。权和等于 $1$ 的两步算子 $T(u_0, u_1) = (u_0 + u_1) \/ 2 + 1$ 没有 Prešić 不动点。实直线上某个闭离散子集上的左移满足极小型扩张条件却无不动点，说明其中的增长条件或紧性假设不可省。
]

其余方向包括近似轨道的 Ostrowski 稳定性、性质 (P) 与完备性的关系、半群作用的轨道 Lipschitz 条件与左理想预序、Jungck 相容映射对的公共不动点与模拟函数，以及周长非扩张映射在一致凸 Banach 空间中的不动点定理。
