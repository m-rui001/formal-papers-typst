== 边界法向、高斯–格林公式与 Stokes 流的边界积分表示

设 $Omega subset.eq bb(R)^d$（$d >= 2$）为区域，$partial Omega$ 为其边界，$dif sigma$ 表示边界上的 $(d-1)$ 维面积测度。

#definition[几何外法向][
  设 $x in bb(R)^d$。若单位向量 $nu$ 满足 $norm(nu) = 1$，存在 $epsilon > 0$ 使得对每个 $t in (0, epsilon)$ 都有 $x - t nu in Omega$ 与 $x + t nu in.not overline(Omega)$，并且 $nu$ 与 $Omega$ 在 $x$ 附近的局部形状相容，则称 $nu$ 为 $Omega$ 在 $x$ 处的几何外法向。
]

凡存在几何外法向的点必属于 $partial Omega$。若在每个边界点处几何外法向存在且唯一，便可定义典范的外法向场 $nu_Omega : bb(R)^d -> bb(R)^d$，它在 $partial Omega$ 上取该唯一法向，在其余点取 $0$。

#theorem[图卡中的法向公式与正则性][
  设 $Omega$ 为有界 $C^{k,gamma}$ 域，$k >= 1$。则在每个边界点处几何外法向存在且唯一，并且 $nu_Omega$ 在该点取此法向。若 $partial Omega$ 在一点附近由 $C^k$ 函数 $psi$ 的图像给出，则在该图卡内 $nu_Omega$ 由 $psi$ 的梯度与竖直单位向量按定向取号并归一化后显式写出；沿图卡参数化，法向场为 $C^{k-1}$ 类。
]
#proof[在图卡中把区域写成函数的图像，边界上的外法向只能是与切平面垂直且指向区域外的单位向量，故由梯度公式唯一确定。正则性由该公式与 $psi$ 的 $C^k$ 正则性直接得到；有界 $C^{k,gamma}$ 域的整体结论则由各点处的局部图卡拼接而成。]

正则水平集是这类图卡的典型来源。若 $phi$ 为 $C^1$ 函数且在其零点处梯度非零，则 $lr(\{ z | phi(z) < 0 \})$ 的闭包是 $lr(\{ z | phi(z) <= 0 \})$，其外法向为 $-nabla phi / norm(nabla phi)$；特别地，半径为 $R$ 的球的外法向是径向单位向量。借助隐函数定理，有界 $C^{k,0}$ 域的每个边界点都有与切平面对齐的 $C^k$ 边界图卡；当 $k = 2$ 时，沿法向的弦长与法向场还满足一致的二次估计与 Lipschitz 估计，这一估计是后文处理边界奇性的主要工具。

#theorem[高斯–格林散度定理][
  设 $Omega subset.eq bb(R)^d$ 为有界 $C^{k,gamma}$ 域，$k >= 1$，$gamma in [0, 1]$。若 $F in C^1(U, bb(R)^d)$，其中 $U$ 是 $overline(Omega)$ 的开邻域，则
  $ integral_Omega op("div") F dif x = integral_(partial Omega) chevron.l F(x), nu_Omega(x) chevron.r dif sigma(x). $
  同一等式对 $F in C^0(overline(Omega)) inter C^1(Omega)$ 且 $op("div") F in L^1(Omega)$ 的向量场也成立。
]
#proof[在局部图卡中把区域写成函数图像，沿竖直方向应用一维微积分基本定理，再用单位分解把各图卡拼接起来；图卡中的法向公式把边界项化为面积分。对仅在内部 $C^1$ 的情形，先截断再取 $L^1$ 极限。]

在这样的域上，$cal(H)^(d-1)$ 限制到 $partial Omega$ 是有限测度，因此连续向量场与法向的内积在边界上可积。将定理用于坐标向量场并作线性组合，即得逐坐标的分部积分公式：光滑函数 $u$ 的第 $j$ 个偏导在 $Omega$ 上可积时，其积分等于 $u$ 与 $nu_Omega$ 的第 $j$ 个分量在边界上的积分；标量与向量场的混合形式随之得到。

以下转入三维 Stokes 理论。三维基本 Stokeslet 的坐标矩阵为
$ G_(i j)(y, x) = frac(delta_(i j), norm(y - x)) + frac((y_i - x_i)(y_j - x_j), norm(y - x)^3), $
应力子张量为
$ T_(i j k)(y, x) = -6 frac((y_i - x_i)(y_j - x_j)(y_k - x_k), norm(y - x)^5). $
二者分别关于指标与空间变量具有对称性，而应力子关于 $x$ 与 $y$ 反对称。把应力子看作以 $x$ 为变量的列向量场 $T_(i j dot.c)(y, x)$，则它在极点 $y$ 之外光滑且无散。其球面通量可以精确求出：
$ integral_(partial B(y, R)) chevron.l T_(i j dot.c)(y, x), R^(-1)(x - y) chevron.r dif sigma(x) = 8 pi delta_(i j). $

#theorem[应力子高斯恒等式][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{k,gamma}$ 域，$k >= 1$，$y in.not partial Omega$。则
  $ integral_(partial Omega) chevron.l T_(i j dot.c)(y, x), nu_Omega(x) chevron.r dif sigma(x) = c_Omega(y) delta_(i j), $
  其中 $y in Omega$ 时 $c_Omega(y) = 8 pi$，$y in.not overline(Omega)$ 时 $c_Omega(y) = 0$。若 $Omega$ 为有界 $C^{2,0}$ 域，则该等式对一切 $y in bb(R)^3$ 成立，边界点处取 $c_Omega(y) = 4 pi$。
]
#proof[挖去以 $y$ 为心的小球，对无散的列向量场应用高斯–格林公式，再令半径趋于零；小球面上的通量由上面的球面公式给出。边界点处的情形借助 $C^2$ 图卡中的法向弦估计控制奇性，并作核的相减。]

同一几何在毛细现象中表现为曲率与表面张力的组合。沿单位法向 $nu$ 的切向投影为 $P_nu w = w - chevron.l w, nu chevron.r nu$，曲面梯度为 $nabla_S gamma = P_nu(nabla gamma)$，算术平均曲率 $H$ 是 $D nu$ 限制到切平面 $nu^perp$ 上的迹的一半。毛细牵引跃变为
$ [f] = 2 gamma H nu - nabla_S gamma, $
其中两项正交，故 $norm([f])^2 = 4 gamma^2 H^2 + norm(nabla_S gamma)^2$；对半径 $R$ 的球面及外法向，有 $H = R^(-1)$。

#definition[Stokes 单层势与双层势][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{2,0}$ 域，$f, q$ 为边界上的连续密度。定义
  $ (cal(S)_Omega[f](y))_i = frac(1, 8 pi) integral_(partial Omega) sum_j G_(i j)(y, x) f_j(x) dif sigma(x), $
  $ (cal(D)_Omega[q](y))_i = frac(1, 8 pi) integral_(partial Omega) sum_j chevron.l T_(i j dot.c)(y, x), nu_Omega(x) chevron.r q_j(x) dif sigma(x). $
]

牛顿流体的 Cauchy 应力张量为 $sigma_(i k)(u, p) = -p delta_(i k) + mu (partial_k u_i + partial_i u_k)$，它在 $u$ 为 $C^2$、$p$ 为 $C^1$ 时逐分量 $C^1$，相应的边界牵引 $sigma(u, p) nu_Omega$ 在 $partial Omega$ 上连续。对两个流 $(u, p)$ 与 $(v, q)$，Lorentz 互易通量场为
$ W_k = sum_j (sigma_(j k)(u, p) v_j - sigma_(j k)(v, q) u_j); $
若二者都是齐次 Stokes 方程的经典解且压力为 $C^1$，则 $op("div") W = 0$。

#theorem[内部 Somigliana 边界积分表示][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{2,0}$ 域，$mu > 0$，$U$ 为 $overline(Omega)$ 的开邻域，$(u, p)$ 为 $U$ 上的经典齐次 Stokes 解且 $p$ 为 $C^1$。则对每个 $y in Omega$，
  $ mu^(-1) cal(S)_Omega[sigma(u, p) nu_Omega](y) + cal(D)_Omega[u](y) = frac(c_Omega(y), 8 pi) u(y), $
  其中 $c_Omega(y) = 8 pi$；在边界点 $y in partial Omega$ 处取 $c_Omega(y) = 4 pi$。
]
#proof[取以 $y$ 为心的基本 Stokeslet 的平移作为第二个流，用光滑径向截断在 $y$ 附近挖去小球，对 $W$ 应用高斯–格林公式。体积项由 Lorentz 互易恒等式消失，边界上的应力子积分由应力子高斯恒等式及其相减公式求出，小球面通量的极限给出右端。]

对 $Omega^c$ 上衰减的齐次 Stokes 流有相应的外部表示。把内部流与外部流拼接起来，即得跨 $partial Omega$ 的 Somigliana 跳跃恒等式及其在边界点上的特化；若内外两侧的黏度分别为 $mu_1, mu_0 > 0$ 且比值为 $lambda = mu_1 / mu_0$，则在界面匹配条件下得到两黏度界面边界积分方程。
