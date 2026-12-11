== 常微分方程的全局解、定性与稳定性

设 $E$ 为实 Banach 空间。若向量场 $a : E -> E$ 满足全局 Lipschitz 条件 $norm(a(x) - a(y)) <= K norm(x - y)$，则初值问题 $x' = a(x)$ 的解同时依赖于时间与初值，从而给出一个整体流。

#definition[全局流与双参数演化][
对全局 $K$-Lipschitz 的自治向量场 $a$，记 $Phi^a_s (x)$ 为满足 $alpha(0) = x$、$alpha'(s) = a(alpha(s))$ 的唯一整体解在时刻 $s$ 的取值。对依赖时间的向量场 $f : bb(R) -> E -> E$，记 $Phi^f_(t_0, t)(x_0)$ 为满足 $alpha(t_0) = x_0$、$alpha'(t) = f(t, alpha(t))$ 的整体解在时刻 $t$ 的取值。
]

#theorem[全局存在唯一性与流性质][
设 $a$ 为 $E$ 上全局 $K$-Lipschitz 的向量场。则对每个 $x in E$ 存在唯一整体解，并且
$ Phi^a_0 (x) = x, quad Phi^a_(s_1 + s_2)(x) = Phi^a_(s_1)(Phi^a_(s_2)(x)), quad Phi^a_(-s)(Phi^a_s (x)) = x, $
$ norm(Phi^a_s (x) - Phi^a_s (y)) <= exp(K abs(s)) norm(x - y). $
此外 $(s, x) mapsto Phi^a_s (x)$ 连续，平衡点保持不动。若 $f$ 关于时间连续且关于空间一致 $K$-Lipschitz，则 $Phi^f_(t_0, t)$ 在整个 $bb(R)$ 上有定义，并满足传递律
$ Phi^f_(t_1, t_2)(Phi^f_(t_0, t_1)(x_0)) = Phi^f_(t_0, t_2)(x_0) $
以及沿时间正反两个方向的互逆性。
]
#proof[先由 Grönwall 不等式得到唯一性与指数型空间 Lipschitz 估计，再把局部解逐段延拓到全直线；时间依赖的情形对固定的初值时刻重复同一论证。]

当空间 Lipschitz 常数仅在每个紧区间上连续时，Picard 迭代仍给出半直线 $[0, infinity)$ 上的整体解，并且解等价于积分方程 $x(t) = x_0 + integral_0^t f(s, x(s)) dif s$。

一阶线性方程可以显式求解。

#theorem[积分因子公式][
设 $g, h : bb(R) -> bb(R)$ 连续，$a, y_0 in bb(R)$。则 $y' = g y + h$、$y(a) = y_0$ 的唯一整体解为
$ y(s) = y_0 exp(integral_a^s g(xi) dif xi) + integral_a^s exp(integral_tau^s g(xi) dif xi) h(tau) dif tau. $
当 $g, h$ 仅为区间可积时，同一公式给出 Carathéodory 意义下积分方程的唯一解；把初值条件换成终端条件时公式反向成立。
]
#proof[对乘以积分因子后的函数求导即得公式，唯一性则由齐次方程的解只能为零得到。]

对 $d$ 阶线性方程 $L_d (y) = rho$，解组的 Wronskian 矩阵满足 $Z' = C(x) Z$，其中 $C$ 为相应的伴随矩阵。由此得到 Cauchy 唯一性，以及线性无关解组的 Wronskian 处处非零。推迟 Green 函数在 $x > xi$ 一侧满足齐次方程，在 $x = xi$ 处的 $(d-1)$ 阶右导数为 $(a_d (xi))^(-1)$，因而常数变易给出非齐次方程的特解，其在锚点处低于 $d$ 阶的导数全为零。二阶常系数情形中，受迫谐振子 $y'' + lambda^2 y = -F(t)$ 在各模态非共振时具有由模态系数 $f_j / (omega_j^2 - lambda^2)$ 叠加而成的整体解；共振时解含 $t sin(omega t)$ 型的长期项，因而无界。

时滞方程的稳定性由特征根的位置控制。

#theorem[Hayes 特征根定位定理][
设 $alpha, beta in bb(R)$，$tau > 0$，特征拟多项式为
$ Delta_(alpha, beta, tau)(z) = z - alpha - beta e^(-tau z). $
其所有复根的实部严格为负，当且仅当 $(tau alpha, tau beta)$ 落在稳定性楔形
$ lr(\{ (alpha, beta) in bb(R)^2 | alpha <= 1, b(alpha) <= beta <= -alpha \}) $
内，其中 $b(alpha) = -theta(alpha) / sin theta(alpha)$，而 $theta(alpha) in (0, pi)$ 是方程 $theta cos theta / sin theta = alpha$ 的唯一解。特别地，若 $abs(beta) + alpha < 0$，则对一切 $tau > 0$ 所有特征根的实部均为负。
]
#proof[用缩放 $Delta_(alpha, beta, tau)(z) = tau^(-1) Delta_(tau alpha, tau beta)(tau z)$ 化为单位时滞；纯虚根恰由主 Hopf 曲线参数化，而其余各分支均与楔形不相交。]

#theorem[扰动 Halanay 型时滞不等式][
设 $b, r >= 0$，$v$ 在 $[-r, T]$ 上连续，并在 $[0, T)$ 上满足
$ D^+ v(t) <= -a v(t) + b sup_(s in [-r, 0]) v(t + s) + alpha c e^(-beta t). $
若 $b + alpha < a$，则方程 $b e^(lambda r) + lambda + alpha = a$ 有唯一正根 $lambda$，且 $v$ 以速率 $lambda$ 指数衰减，初值由历史区间 $[-r, 0]$ 上的上界控制；$alpha = 0$ 时即经典的 Halanay 不等式。
]
#proof[把 $v$ 与 $e^(-lambda t)$ 比较，并利用特征方程消去时滞项，再由右 Dini 导数的比较原理推出结论。]

#theorem[全局渐近稳定性][
设 $E$ 为真赋范空间，$f$ 局部 Lipschitz 且 $f(x_0) = 0$。若连续函数 $V$ 正定、径向无界，且沿向量场严格递减，则 $x_0$ 是全局渐近稳定的；若 $f$ 在 $x_0$ 处的导数为 Hurwitz 稳定的，则 $x_0$ 局部指数稳定。
]
#proof[径向无界性使轨道留在紧的子水平集中，从而解整体存在；严格递减性排除非平凡的极限集。后一断言由线性化与指数二分得到。]

若导数的特征根既有正实部又有负实部，则平衡点是双曲鞍点，由 Chetaev 定理不稳定。对依赖参数的自治向量场族，若线性化有一对穿越虚轴的简单共轭复特征根，则 Poincaré–Andronov–Hopf 定理给出平衡点分支附近的周期轨道分支。齐次向量场在齐次度为负时具有有限时间稳定性，而在非负齐次度下不可能如此。含脉冲的线性微分不等式可由逐段的 Grönwall 估计与跳跃项的加权和控制。

复域上，右端全纯时由 Cauchy 控制函数法给出局部解与定量的存在半径，并在连通域上唯一；解对初值与参数联合全纯，实解析右端时则联合实解析。在 Hilbert 空间中，右端上半连续且取非空闭凸值的集值微分包含 $dot(x)(t) in F(t, x(t))$ 有局部解；对保守的最速下降包含 $dot(gamma) in -alpha G(gamma)$，能量沿解严格耗散，并可结合非光滑的 LaSalle 不变性原理与 Polyak–Łojasiewicz 条件得到收敛与指数衰减。实解析势的阻尼二阶梯度系统在 Łojasiewicz 不等式下收敛到单个平衡点。
