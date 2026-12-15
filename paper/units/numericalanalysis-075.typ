== 双线性有限元与协调单纯形网格

设 $T$ 为平面三角形，$lambda_0,lambda_1,lambda_2$ 为其重心坐标，$abs(T)$ 为面积。重心坐标的 Beta 积分公式为

$ integral_T lambda_0^(mu_0) lambda_1^(mu_1) lambda_2^(mu_2) dif x = frac(2 abs(T) thin mu_0! mu_1! mu_2!, (mu_0 + mu_1 + mu_2 + 2)!). $

特别地，三次气泡 $b_T = lambda_0 lambda_1 lambda_2$ 满足 $integral_T 60 b_T = abs(T)$，且 $abs(T)^(-1) integral_T b_T lambda_i lambda_j$ 在对角线上为 $1/420$，非对角线上为 $1/630$。这些恒等式为三角形上的局部质量与气泡函数提供精确积分。

#definition[均匀双线性有限元矩阵][设一维均匀网格步长为 $h$，$G_m$ 与 $T_m$ 分别记其 $P_1$ 质量三对角矩阵和离散拉普拉斯三对角矩阵。二维 $Q_1$ 双线性质量矩阵与刚度矩阵定义为
$ M_(m,h) = M_(m,h)^((1)) times.o M_(m,h)^((1)), quad K_(m,h) = K_(m,h)^((1)) times.o M_(m,h)^((1)) + M_(m,h)^((1)) times.o K_(m,h)^((1)), $
其中 $M_(m,h)^((1)) = (h/6) G_m$，$K_(m,h)^((1)) = h^(-1) T_m$。五点差分 Dirichlet 拉普拉斯为
$ Delta_(m,h) = h^(-2) (T_m times.o I_m + I_m times.o T_m). $
]

#theorem[离散正弦变换对角化][定义 $S_m$ 的元素为 $sqrt(2/(m+1)) sin((i+1)(j+1) pi/(m+1))$。则 $S_m^2 = I_m$，且
$ S_m T_m S_m = upright("diag")(lambda_0, dots, lambda_(m-1)), quad lambda_k = 2 - 2 cos(frac(pi(k+1), m+1)). $
张量积 $S_m times.o S_m$ 同时对角化 $M_(m,h)$、$K_(m,h)$ 与 $Delta_(m,h)$；复提升还对角化任意复铅笔 $mu M_(m,h) + tau K_(m,h)$。因此 $M_(m,h)$ 对称正定并满足 $kappa_2(M_(m,h)) <= 9$；它和一维质量矩阵的条件数均与网格尺度无关。两点、五点及九点模板分别给出稀疏界
$ norm(T_m)_0 <= 3m, quad norm(Delta_(m,h))_0 <= 5m^2, quad norm(M_(m,h))_0 <= 9m^2. $
]

#definition[协调单纯形网格与拉格朗日空间][设 $Omega subset bb(R)^d$ 为开集，$cal(T)$ 是有限个非退化 $d$-单纯形。若这些单纯形的内部两两不交、并为 $Omega$（差零测集），任意交为公共面，且内切半径与直径之比以及各单元直径之比分别受常数 $sigma,Q$ 控制，则称其为 $(sigma,Q)$ 协调、形状正则且拟一致的网格。次数 $k >= 1$ 的协调标量拉格朗日空间由在每个单元上为次数不超过 $k$ 的多项式、跨公共面连续且离开 $overline(Omega)$ 为零的函数组成；向量空间按分量定义。其上有分片梯度 $nabla_h$ 与分片散度 $op("div")_h$。]

#proposition[单纯形迹与多项式逆不等式][对 $sigma$-形状正则单纯形 $T$，其第 $i$ 面 $F_i$ 上的高 $a_(T,i)$ 满足
$ a_(T,i) thin H^(d-1)(F_i) = d thin abs(T). $
存在有界线性 $H^1(T) -> L^2(F_i)$ 迹算子，它在光滑函数上为通常的限制，且在 $H_0^1(T)$ 上为零；相邻单元在公共内面上的迹一致。由此得到高度加权的迹估计、经 $sigma$ 形状正则性缩放后的 $H^1$ 迹估计，以及对所有次数不超过 $k$ 的多项式成立的 $L^2$--$H^1$ 逆不等式。在协调网格上，边界 curl 配对还满足与网格尺寸无关的离散迹估计。]

#theorem[弱形式的无条件估计与可解性][在协调网格上，对零边界向量场有
$ norm(op("div")_h u)_(L^2(Omega)) <= norm(nabla_h u)_(L^2(Omega)). $
Temam 反对称形式的边界通量恒等式表明齐次边界下自配对为零；当边界外流非负时相关能量项非负。连通区域上压力梯度半范数的核恰为常数，故在零均值空间中严格正定。由有限维 Lax--Milgram 定理，右端消去常数的零均值压力 Poisson 方程以及满足正反应与出流条件的齐次 Dirichlet 辅助对流--扩散步骤均有唯一解。]

#theorem[全局插值误差与尖锐性][设 $Omega$ 为凸平面区域，网格为 $(sigma,Q)$ 协调，$k >= 1$。对 $u in W^(k+1,2)(Omega) inter H_0^1(Omega)$（无边界条件时要求凸性），次数 $k$ 的协调拉格朗日节点插值 $I_h^k u$ 满足
$ norm(u - I_h^k u)_(L^2(Omega)) <= C h^(k+1) norm(u)_(W^(k+1,2)(Omega)), quad norm(u - I_h^k u)_(H^1(Omega)) <= C h^k norm(u)_(W^(k+1,2)(Omega)), $
其中 $h$ 为最大单元直径，$C$ 只依赖 $sigma,Q,k$ 和区域。对 $(0,1)^2$ 上的 $N times N$ 均匀三角剖分，这给出 $O(N^(-(k+1)))$ 的 $L^2$ 误差界。次数条件 $k >= 1$ 是最优的：二维 $H^1$ 不存在连续点值估计，而次数 $k+1$ 的多项式可在全部 $k$ 次主格点上消失，故不能被次数 $k$ 插值精确表示。$P_1$ 节点插值还满足离散最大值原理与一致 Lipschitz 稳定性。]
