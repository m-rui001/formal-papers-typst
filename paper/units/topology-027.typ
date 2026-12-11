== 广义压缩映射的不动点

设 $X$ 为拓扑空间，$(Y, d)$ 为伪度量空间。映射 $T : X arrow.r Y$ 称为序列收敛的，如果 $X$ 中每个序列 $(y_n)$，只要像序列 $(T(y_n))$ 在 $Y$ 中收敛，就必在 $X$ 中收敛；只要求存在收敛子列时，称 $T$ 为子列收敛的。恒等映射与序列收敛映射的复合仍序列收敛，从序列紧空间出发的任何映射都子列收敛，而序列紧空间到 Hausdorff 空间的连续单射是序列收敛的；$[0,1]$ 上的常值映射说明单射性不可省去。

#definition[$T$-压缩与 $T$-可缩映射][设 $S : X arrow.r X$。若存在 $0 <= k < 1$，使 $d(T(S x), T(S y)) <= k thin d(T x, T y)$ 对一切 $x, y in X$ 成立，则称 $S$ 为常数为 $k$ 的 $T$-压缩；若只在 $T x != T y$ 时要求 $d(T(S x), T(S y)) < d(T x, T y)$，则称 $S$ 为 $T$-可缩的。]

取 $T = "id"_X$ 时两者分别退化为 Banach 压缩与严格可缩；Banach 压缩总是恒等压缩，而度量值域上的 $T$-压缩总是 $T$-可缩的。$T$-压缩在 $T$-距离下非扩张，相邻迭代步满足 $d(T(S^n x_0), T(S^(n+1) x_0)) <= k^n d(T x_0, T(S x_0))$，故像轨道 $(T(S^n x_0))$ 是 Cauchy 列；若 $T$ 为单射，则不动点至多一个。

#theorem[Beiranvand–Moradi–Omid–Pazandeh 不动点定理][设 $X$ 非空，$Y$ 完备，$T : X arrow.r Y$ 连续、单射且子列收敛，$S$ 为连续的 $T$-压缩。则 $S$ 有唯一不动点；若 $T$ 序列收敛，则每个 Picard 轨道都收敛到它。]

#proof[像轨道是 Cauchy 列，其极限由 $T$ 的子列收敛性拉回 $X$，再由连续性得到不动点，唯一性来自 $T$-距离下的压缩估计。]

若 $X$ 是非空的第一可数紧空间，$Y$ 为伪度量空间，$T : X arrow.r Y$ 连续且单射，则每个 $T$-可缩自映射也具有唯一不动点，且其 Picard 轨道收敛；此时 $S$ 的连续性无需假设。实直线上的映射 $x arrow.r x / 2$ 是常数为 $1/2$ 的恒等压缩，而由 $T(x) = x$（$x <= 0$）与 $T(x) = 4x$（$x > 0$）以及相应的分段线性自映射可构造出非平凡的 $T$-压缩。

另一类推广借助辅助函数改变距离的度量方式。Wardowski 族 $cal(F)$ 由 $(0, infinity)$ 上严格递增、在 $0$ 的右侧趋于 $-infinity$ 且 $t^k F(t)$ 在零点附近有界的函数组成，典型例子是 $op("ln") t$、$op("ln") t + t$、$-1 / sqrt(t)$ 与 $op("ln")(t^2 + t)$。Zheng–Cai–Wang 的 $Theta$ 族由把 $(0, infinity)$ 映入 $(1, infinity)$、单调连续且在 $0$ 处趋于 $1$ 的函数组成；$Phi$ 族由 $[1, infinity)$ 上单调连续且迭代趋于 $1$ 的函数组成。函数 $op("exp") t$、$op("exp")(sqrt(t))$、$sqrt(t) + 1$ 属于 $Theta$，而 $t^alpha$（$0 < alpha < 1$）与 $c t + 1 - c$（$0 <= c < 1$）属于 $Phi$。

#definition[辅助函数压缩][设 $S : X arrow.r X$。若 $F in cal(F)$，$tau > 0$，且对满足 $d(S x, S y) > 0$ 的 $x, y$ 有 $tau + F(d(S x, S y)) <= F(d(x, y))$，则称 $S$ 为 $(F, tau)$-压缩；若存在 $theta in Theta$ 与 $phi in Phi$，使 $d(S x, S y) > 0$ 时 $theta(d(S x, S y)) <= phi(theta(d(x, y)))$，则称 $S$ 为 $theta$-$phi$ 压缩。]

更弱的条件只需控制三角形构型或迭代。Suzuki 的控制函数 $theta(r)$ 在 $r < (sqrt(5) - 1)/2$ 时取 $1$，在 $r < 1/sqrt(2)$ 时取 $(1 - r)/r^2$，其余情形取 $1/(1+r)$；它在 $[0, 1)$ 上单调不增且满足 $1/2 < theta(r) <= 1$。若 $0 <= r < 1$，且由 $theta(r) thin d(x, S x) <= d(x, y)$ 可推出 $d(S x, S y) <= r thin d(x, y)$，则称 $S$ 为 $r$-Suzuki 压缩。Rhoades 的控制函数类是 $[0, infinity)$ 上连续单调、$psi(0) = 0$、正处取正且在无穷远趋于无穷的函数 $psi$，条件 $d(S x, S y) <= d(x, y) - psi(d(x, y))$ 定义弱压缩。Singh 压缩则要求某个 $p$ 次迭代满足 Kannan 型不等式 $d(S^p x, S^p y) <= a (d(x, S^p x) + d(y, S^p y))$，其中 $0 <= a < 1/2$。

#theorem[辅助函数压缩的不动点定理][设 $X$ 为非空完备度量空间。$(F, tau)$-压缩、$theta$-$phi$ 压缩、Suzuki 压缩、Rhoades 弱压缩与 Singh 压缩都有唯一不动点，且每个 Picard 轨道都收敛到它。]

#proof[各类条件都使轨道成为 Cauchy 列，其极限由完备性得到；唯一性分别由 $F$ 的严格单调性、辅助函数在 $1$ 处的压缩性以及 Suzuki 与 Kannan 型估计推出。]

Banach 压缩同时落入上述各类：它是以 $op("ln")$ 为辅助函数的 Wardowski 压缩、以 $op("exp")$ 为 $theta$ 的 $theta$-$phi$ 压缩、$r$-Suzuki 压缩以及取 $psi(t) = (1 - K) t$ 的 Rhoades 弱压缩。反过来这些类严格更大，例如 $x arrow.r 0$（$x <= 2$）而 $x arrow.r -1/4$（$x > 2$）的映射是不连续的 Suzuki 压缩，却不是任何 Banach 压缩。

令三角形周长为 $p(x, y, z) = d(x, y) + d(y, z) + d(x, z)$。若 $0 <= alpha < 1$，且对两两不同的 $x, y, z$ 有 $p(S x, S y, S z) <= alpha thin p(x, y, z)$，则称 $S$ 为三角形周长压缩；去掉两两不同的限制后，该条件等价于 $d(S x, S y) <= alpha thin d(x, y)$。

#theorem[Petrov 不动点定理][设 $X$ 为非空完备度量空间，$S$ 为三角形周长压缩。若 $S$ 没有最小周期为 $2$ 的周期点，则 $S$ 有不动点，且每个 Picard 轨道收敛到不动点。]

#proof[在聚点处周长条件退化为 Banach 型压缩估计，由此得到轨道的 Cauchy 性；排除二元周期保证轨道不陷入循环。]

在任何度量空间上，三角形周长压缩至多有两个不动点；在完美空间中它本身就是常数 $alpha$ 的 Banach 压缩。设 $iota$ 为指标集，$bb(R)^iota$ 取乘积拓扑。

#theorem[坐标盒的 Tychonoff–Brouwer 不动点定理][若 $a_i <= b_i$ 对所有 $i in iota$ 成立，且坐标盒 $product_(i in iota) [a_i, b_i]$ 紧，则它的每个连续自映射都有不动点。]

#proof[对有限个坐标作有限维 Brouwer 逼近，再用紧性取极限。]

单纯形上的 KKM 覆盖给出另一种存在性工具。设 $Delta_iota$ 为标准概率单纯形，$sigma_s$ 为有限指标集 $s$ 张成的坐标面。开集族 $(A_i)$ 若使每个非空有限坐标面被 $union_(i in s) A_i$ 覆盖，就称为开 KKM 覆盖。有限指标集上的开 KKM 覆盖可收缩为闭 KKM 覆盖，而闭 KKM 覆盖的全交非空；Gale 的彩色版本断言，若对每种颜色 $c$ 都有一个闭 KKM 覆盖 $A_c$，则存在置换 $pi$ 使 $inter.big_i A_(pi(i), i)$ 非空。

最后考虑非自映射的逼近问题。对子集对 $(A, B)$ 记 $d(A, B) = op("inf")_(x in A, y in B) d(x, y)$，并令 $A_0$ 为 $A$ 中与 $B$ 达到该距离的点。若任何两对达到距离 $d(A, B)$ 的点 $(x_1, y_1)$、$(x_2, y_2)$ 都满足 $d(x_1, x_2) = d(y_1, y_2)$，则称 $(A, B)$ 具有 $P$-性质；只要求由 $d(x_1, y_1) = d(x_2, y_2)$ 推出上述等式的版本称为弱 $P$-性质。前者蕴含后者，度量空间的任意非空子集与自身具有 $P$-性质，区间对 $([0, 1], [2, 3])$ 具有 $P$-性质，而离散对 $(\{-1, 1\}, \{0\})$ 连弱 $P$-性质也不满足。
