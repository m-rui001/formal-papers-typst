== 亚历山德罗夫 Monge–Ampère 狄利克雷问题、轴对称调和函数与后推法

设 $E$ 为有限维实内积空间，$Omega subset E$ 为有界开凸集。若对每个 $x in partial Omega$ 都存在 $q in E$，使 $lr(chevron.l q, y - x chevron.r) < 0$ 对一切 $y in overline(Omega) without \{x\}$ 成立，则称 $Omega$ 具有严格支撑超平面；严格凸的光滑区域满足这一条件，而多面体区域不满足。

#definition[狄利克雷凸包络][
对 $partial Omega$ 上连续的 $phi$，定义
$ u_phi (x) = sup lr(\{ lr(chevron.l p, x chevron.r) + c | p in E, c in bb(R), forall z in partial Omega, lr(chevron.l p, z chevron.r) + c <= phi(z) \}). $
]

包络 $u_phi$ 在 $overline(Omega)$ 上是凸的，并且是所有在边界上不超过 $phi$ 的连续凸函数的上界；在严格支撑超平面假设下，它在边界上取到 $phi$ 并在闭包上连续。它的 Monge–Ampère 测度为零，因而给出齐次边值问题的解。另一个基本障碍函数是以 $x_0 in Omega$ 为顶点的零边值锥函数 $c_(x_0)(x) = gamma(x - x_0) - 1$，其中 $gamma$ 是 $Omega - x_0$ 的 Minkowski 泛函；它在 $E$ 上凸，在 $partial Omega$ 上为零，在 $overline(Omega)$ 上非正，并且当 $Omega subset overline(B)(x_0, R)$ 时其顶点次微分含有半径 $R^(-1)$ 的闭球，故顶点处的 Monge–Ampère 测度为正。

给定斜率权 $theta : E -> bb(R)$，加权 Monge–Ampère 测度由 $mu_u^theta (s) = integral_(partial u(s inter Omega)) theta(p) dif p$ 定义。它在 $Omega$ 外为零，$theta = 1$ 时退化为通常的 Monge–Ampère 测度；若几乎处处 $theta >= c >= 0$，则 $c mu_u <= mu_u^theta$。局部一致收敛的凸函数列的（加权）Monge–Ampère 测度按局部有限测度的弱收敛意义连续；又由正算子行列式的超可加性得到 $mu_u + mu_v <= mu_(u+v)$。凸函数沿 $Omega$ 的边界下极限延拓为全空间上的下半连续凸函数，其边界次微分在法向与切向分解下呈射线状，极值边界斜率即落入该射线的最小法向系数，它永不为负无穷。

#theorem[狄利克雷问题的适定性][
设 $Omega$ 非空、有界、开、凸并具有严格支撑超平面，$phi$ 在 $partial Omega$ 上连续，$nu$ 是 $Omega$ 上的有限 Borel 测度。若 $theta$ 局部可积且几乎处处不小于某个正常数，则存在 $overline(Omega)$ 上连续的凸函数 $u$，在 $partial Omega$ 上等于 $phi$，其加权 Monge–Ampère 测度在 $Omega$ 上等于 $nu$。在不加权的情形，这样的 $u$ 存在且唯一。
]
#proof[对有限原子源用 Perron 方法构造解，并以凸包络与仿射障碍函数作上下障碍；一般有限测度由有限原子测度按弱收敛逼近，再由凸函数列的局部一致紧性与 Monge–Ampère 测度的弱连续性取极限，边界处的控制来自极大值原理与凸包络。唯一性由比较原理给出。]

若 $nu_k$ 弱收敛到 $nu$ 且 $phi_k$ 在边界上一致收敛到 $phi$，则相应解在 $overline(Omega)$ 上一致收敛。严格支撑超平面可以去掉，只要 $phi$ 在边界上与某个 $overline(Omega)$ 上的连续凸函数一致，此时凸包络仍在边界上取到 $phi$ 且连续，存在性与稳定性照旧成立。单位正方形上的零边值问题有解，但边值 $phi(x) = -(x_1 - 1/2)^2$ 对零源无可解。

#definition[轴对称调和函数][
在子午半平面 $H = lr(\{ (rho, z) in bb(R)^2 | rho > 0 \})$ 上，轴对称拉普拉斯算子为 $Delta_(op("ax")) U = U_(rho rho) + rho^(-1) U_rho + U_(z z)$。满足 $Delta_(op("ax")) U = 0$ 的函数称为轴对称调和函数；它在柱坐标下与三维欧氏调和性精确对应。
]

其共轭（Stokes 流函数）由 $H_rho = -rho U_z$、$H_z = rho U_rho$ 确定，在连通区域上只相差常数。基本势 $log(rho^2)$ 的共轭为 $2z$；势 $U_0 = 2R - 2z log((R + z) / rho)$ 的共轭为 $H_0 = z R + rho^2 log((R + z) / rho)$，其中 $R = sqrt(rho^2 + z^2)$。极大值原理对轴对称调和函数以及 $U_rho$（它满足带 $rho^(-2)$ 势的同类方程）成立。

#theorem[可去奇点与刚性][
若 $U$ 在 $H$ 上二阶连续可微且轴对称调和，并且当 $rho -> 0^+$ 时 $U(rho, z) = o(abs(log rho))$ 关于 $z$ 局部一致，则 $x arrow.r.bar U(rho(x), z(x))$ 可延拓为整个 $bb(R)^3$ 上的调和函数。又若 $bb(R)^3$ 上的轴对称调和函数 $u$ 满足 $abs(u(x)) = o(norm(x)^2)$，则 $u$ 是 $z$ 坐标的仿射函数。
]
#proof[用柱坐标积分公式与支集远离对称轴的光滑对数截断函数作分部积分，轴附近的边界项由小 $o$ 增长条件消去，从而得到弱调和性，再由弱解的正则性得到经典延拓。]

增长条件是尖锐的：$log(rho^2)$ 是 $O(abs(log rho))$ 增长的轴对称调和函数，却没有连续延拓。

最后考虑一维双曲后推法。记 $cal(T) = lr(\{ (sigma, y) | 0 <= y <= sigma <= 1 \})$，$Delta = lr(\{ (alpha, beta) | alpha >= 0, beta >= 0, alpha + beta <= 1 \})$。

#theorem[后推核的存在唯一性][
设 $G$ 在 $[0, 1]$ 上连续，$F$ 在 $cal(T)$ 上连续。则特征坐标下的核积分方程在 $Delta$ 上有唯一连续解 $tilde(k)$，相应的三角核 $k(sigma, y) = tilde(k)(sigma - y, y)$ 是 $cal(T)$ 上唯一的连续解。若 $G$、$F$ 一阶连续可微，则 $k in C^1(cal(T))$，并在三角形内部满足 Goursat 方程 $partial_sigma k + partial_y k = integral_y^sigma k(sigma, xi) F(xi, y) dif xi - F(sigma, y)$。
]
#proof[以 Bielecki 权把核方程化为特征单纯形上的压缩映射，Picard 迭代给出存在性与唯一性；导数方程由对积分上限求导得到。]

核 $k$ 的 Volterra 预解核 $r$ 满足 $r(sigma, y) - k(sigma, y) = integral_y^sigma k(sigma, tau) r(tau, y) dif tau$ 与 $r(sigma, 0) = -G(sigma)$，并满足对偶的 Goursat 方程；变换 $w = bar(w) + integral_0^sigma r(sigma, y) bar(w)(y, t) dif y$ 精确逆转正向 Volterra 变换，并在 $C^1$ 核下保持时空 $C^1$ 正则性。显式例子有 $F = 0$、$G(y) = gamma e^(b y)$ 时的 $k(sigma, y) = -gamma e^((b + gamma)(sigma - y))$。所需的一维工具包括区间上的 Cauchy–Schwarz、Agmon 与 Poincaré 不等式、动边界积分的 Leibniz 法则以及带移动边界的 Lyapunov 比较引理。

#theorem[闭环有限时间稳定化][
对 $partial_t w = partial_sigma w + G(sigma) w(0, t) + integral_0^sigma F(sigma, y) w(y, t) dif y$ 配以边界反馈 $w(1, t) = integral_0^1 k(1, y) w(y, t) dif y$。在仅连续的系数下，变换后的状态 $bar(w)(sigma, t) = w(sigma, t) - integral_0^sigma k(sigma, y) w(y, t) dif y$ 沿特征线纯输运：当 $sigma + t <= 1$ 时 $bar(w)(sigma, t) = bar(w)(sigma + t, 0)$，当 $sigma + t >= 1$ 时 $bar(w) = 0$。因此闭环解在 $t >= 1$ 时恒为零，且由初值唯一确定；若 $G$、$F$ 一阶连续可微且初值满足相容条件，则存在唯一的 $C^1$ 经典解。
]
#proof[核方程与 Goursat 方程把变换后的状态化为沿特征线的常微分方程，故由 $y = 0$ 处的边界条件与预解核的逆转公式得到结论。]
