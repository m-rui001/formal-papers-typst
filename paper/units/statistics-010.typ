== 半空间深度与中心区域

设 $E$ 为实内积空间。对 $u in E$ 与 $c in bb(R)$，记
$ H(u, c) = lr(\{ y in E | lr(chevron.l y, u chevron.r) <= c \}) $。

#definition[闭半空间][集合 $H subset E$ 称为闭半空间，若存在非零向量 $u in E$ 及实数 $c$，使 $H = H(u, c)$。]

闭半空间在拓扑、测度与凸性方面都很规整：它是拓扑闭集，因而是 Borel 可测的；它对实线性组合封闭，即为凸集。当 $u != 0$ 时，$H(u,c)$ 的内部是由严格不等式 $lr(chevron.l y, u chevron.r) < c$ 给出的开半空间，其边界是非空的超平面。

固定一点 $x in E$，记
$ cal(H)_x = lr(\{ H | exists u in E, u != 0 and H = lr(\{ y in E | lr(chevron.l y - x, u chevron.r) <= 0 \}) \}) $，
即边界超平面经过 $x$ 的闭半空间全体。集合 $H$ 属于 $cal(H)_x$，当且仅当 $H$ 是闭半空间且 $x$ 位于 $H$ 的边界上。在非平凡的 $E$ 中，$cal(H)_x$ 非空，其中每个半空间都含有 $x$，并且都是 Borel 可测的。

#definition[接触半空间][设 $A subset E$。闭半空间 $H$ 称为 $A$ 的接触半空间，若 $H inter A != emptyset$，且 $A$ 与 $H$ 的内部不相交。]

若 $H$ 是 $A$ 的接触半空间，则 $A$ 必与 $H$ 的边界相交。这一概念刻画了闭凸集与其支撑半空间之间的接触：接触半空间只在边界上碰到 $A$，而不含 $A$ 的任何内点。

直观上，深度衡量点 $x$ 相对分布 $mu$ 的居中程度：过 $x$ 的每个方向都把空间分成两个闭半空间，深度就是这些半空间中测度最小者的测度。

设 $E$ 上给定可测结构，$mu$ 为 $E$ 上的测度，以 $mu(H)$ 记集合 $H$ 的实值测度。

#definition[半空间深度][点 $x$ 关于测度 $mu$ 的半空间深度定义为
$ D(mu, x) = op("inf") lr(\{ mu(H) | H in cal(H)_x \}) $。
]

#theorem[深度的界与下确界刻画][对任意 $x in E$，有 $0 <= D(mu, x) <= mu(E)$，且对每个 $H in cal(H)_x$ 有 $D(mu, x) <= mu(H)$。对任意实数 $alpha$，
$ alpha <= D(mu, x) <=> forall H in cal(H)_x, alpha <= mu(H) $；
若 $D(mu, x) < beta$，则存在 $H in cal(H)_x$ 使 $mu(H) < beta$。]

#proof[闭半空间的测度非负，而 $cal(H)_x$ 非空且其中每个半空间的测度不超过 $mu(E)$，故下确界落在该区间内；其余断言都是下确界的一般性质。]

深度在测度与几何变换下的行为如下。

#proposition[单调性与不变性][若测度 $nu$ 有限且 $mu <= nu$，则 $D(mu, x) <= D(nu, x)$。在点 $a$ 处添加权重为 $delta >= 0$ 的点质量，深度至多增加 $delta$。此外 $mu(lr(\{x\})) <= D(mu, x)$；把 $mu$ 沿平移 $y arrow.r y + v$ 推送，深度在 $x + v$ 处不变；把 $mu$ 沿线性等距同构 $T$ 推送，深度在 $T x$ 处不变。]

#proof[前两条由 $cal(H)_x$ 中半空间的测度逐点比较得到；点质量的断言与平移、等距不变性则来自这些变换把 $cal(H)_x$ 分别映为 $cal(H)_(x+v)$ 与 $cal(H)_(T x)$。]

若 $H in cal(H)_x$ 且 $mu(H) = D(mu, x)$，则称 $H$ 为 $mu$ 在 $x$ 处的极小半空间。极小半空间是使测度达到下确界的方向；下确界未必总能达到，但由上面的严格上界断言，只要 $D(mu, x) < beta$，就存在 $H in cal(H)_x$ 使 $mu(H) < beta$。

#definition[中心区域][对 $alpha in bb(R)$，水平 $alpha$ 的中心区域是深度的上水平集
$ C_alpha(mu) = lr(\{ x in E | alpha <= D(mu, x) \}) $；
严格中心区域相应地由严格不等式定义。]

#theorem[中心区域的几何性质][设 $alpha, beta in bb(R)$。若 $beta <= alpha$，则 $C_alpha(mu) subset.eq C_beta(mu)$，且严格中心区域包含于同水平的中心区域。每个 $C_alpha(mu)$ 是凸集；在非平凡空间中，严格中心区域也是凸集。若 $mu$ 是有限 Borel 测度，则 $C_alpha(mu)$ 是闭集。]

#proof[反单调性直接由定义得到。凸性只需注意：任取线段 $lr([x, y])$ 上一点 $z$ 与边界过 $z$ 的闭半空间 $H$，两个端点中至少有一个落在 $H$ 内；把 $H$ 沿法向平移使边界过该端点，所得半空间包含于 $H$，其测度不超过 $mu(H)$，而该端点属于 $C_alpha(mu)$ 又给出这个测度至少为 $alpha$。闭性依赖于测度的有限性。]

#example[平面上的点质量][取 $E = bb(R)^2$ 与原点处的点质量 $delta_0$。则 $D(delta_0, 0) = 1$，而对每个 $x != 0$ 有 $D(delta_0, x) = 0$，于是 $C_(1/2)(delta_0) = lr(\{0\})$。此外，由第一个标准基向量 $e_1$ 给出的闭半空间 $lr(\{ y | lr(chevron.l y, e_1 chevron.r) <= 0 \})$ 是 $delta_0$ 在 $0$ 处的极小半空间，并且接触 $C_(1/2)(delta_0)$。]
