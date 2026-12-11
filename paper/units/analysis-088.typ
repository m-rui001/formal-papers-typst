== 平面 Beltrami 方程、Cauchy 奇异积分与 corona 定理

#definition[Beltrami 系数与规范化解][设 $mu : bb(C) -> bb(C)$ 可测，$0 <= k < 1$。若几乎处处有 $abs(mu(z)) <= k$，则称 $mu$ 为一个 $k$-Beltrami 系数。映射 $f$ 称为 $mu$ 的 Beltrami 解，若它几乎处处满足 $partial_(bar z) f = mu partial_z f$，其中 $partial_z$ 与 $partial_(bar z)$ 是 Wirtinger 导数；若它还把 $0$ 与 $1$ 分别送到 $0$ 与 $1$，则称它为规范化解。]

记 $T$ 为紧支函数与 Cauchy 核 $1/(z - w)$ 作卷积所得的 Cauchy 变换，$B$ 为 Beurling 变换，于是 $partial_(bar z)(T h) = B h$。当 $mu$ 紧支时，主解形如 $f(z) = z + T h(z)$，其中 $h$ 是方程 $h = mu + mu B h$ 的 $L^p$ 解。对 $p > 2$，$T$ 在紧支 $L^p$ 数据上有一个只依赖支撑半径与 $p$ 的全局上确界界，并且几乎处处可微，其实线性导数为 $v -> (B h)(z) v + h(z) bar(v)$。

#lemma[光滑紧支系数的主解正则性][设 $mu$ 是紧支的 $C^1$ 函数，$abs(mu) <= k$，且 $p > 2$ 满足 $k norm(B)_(L^p) < 1$。则 $h$ 有一个支集含于某个闭圆盘内的全局 $(1 - 2/p)$-Hölder 连续代表 $h^*$，而 $f(z) = z + T h^*(z)$ 是全平面上的 $C^1$ 映射，逐点满足 Beltrami 方程。]

这是用差商估计 $h$ 的 $W^(1,p)$ 范数、再取 Morrey 型 Hölder 代表并代入 $T$ 的导数公式得到的。

在 Lipschitz 图 $gamma(t) = t + i phi(t)$ 上，取核 $K_epsilon(z) = phi_("cut")(norm(z) / epsilon) / z$ 的光滑截断 Cauchy 算子。其 $L^2$ 有界性由 $T(1)$ 方法给出：三点的 Menger 曲率满足 Melnikov 恒等式，Haar 系数矩阵反对称，再对二进区间作嵌套分裂与 Schur 检验，并结合 Carleson 装填估计。

#theorem[Lipschitz 图上 Cauchy 积分的有界性][设 $phi$ 是 $L_0$-Lipschitz 函数。则对每个 $epsilon > 0$，截断 Cauchy 算子在 $L^2(bb(R))$ 上一致有界，其算子范数只依赖 $L_0$；相应的极大截断算子在 $L^2$ 上有界，并且对 $1 < p < infinity$ 有只依赖 $L_0$ 与 $p$ 的 $L^p$ 界。]

#proof[由 Melnikov 曲率恒等式得到与尺度无关的局部 $L^2$ 检验估计，再由 $L^2$ 界推出弱 $(1,1)$ 界与极大算子的 good-$lambda$ 不等式，最后作分层积分得到 $L^p$ 界。]

同样的论证适用于连通的 Ahlfors–David $1$-正则平面集，并给出同时控制所有截断尺度的 $L^p$ 控制函数。借助光滑逼近、等度连续子列、Lusin $(N)$ 性质与面积公式，光滑紧支情形的结果可以传给任意紧支 $L^infinity$ 系数；再用反演把外部问题化归为紧支问题。

#theorem[可测 Riemann 映射定理][设 $0 <= k < 1$，$mu$ 是任意的 $k$-Beltrami 系数。则存在球面上的 Beltrami 解 $Phi$，它把 $0$、$1$ 与 $infinity$ 分别送到 $0$、$1$ 与 $infinity$；这样的解唯一，并且在 $mu$ 几乎处处为零的开集上全纯。此外，解关于 $mu$ 的 $L^infinity$ 范数在每个紧集上一致 Lipschitz 连续，任意两个具有同一 Beltrami 系数的解只相差一个 Möbius 变换。]

#proof[先对光滑紧支系数取 $C^1$ 逼近列，用面积公式与 Lusin 性质抽取等度连续子列的极限；外部部分经反演得到，唯一性与刚性则由 Weyl 全纯性与 Möbius 变换的三点传递性推出。]

#corollary[整体 Stoïlow 分解][设 $f : bb(C) -> bb(C)$ 是整体 $K$-拟正则映射，$K >= 1$。则存在整函数 $g$ 与全平面上的拟共形同胚 $h$，使得 $f = g compose h$；反之，每个这样的复合都是整体拟正则映射。]

取 $f$ 的 Beltrami 系数并解相应的 Beltrami 方程，再对 $g = f compose h^(-1)$ 应用 Weyl 全纯性，即得分解；逆向命题由拟正则映射的复合封闭性给出。

#theorem[Carleson corona 定理][设 $Omega subset bb(C)$ 为开集，$f_1, ..., f_n in H^infinity(Omega)$，$n >= 1$。若存在 $delta > 0$ 使 $max_j abs(f_j(z)) >= delta$ 在 $Omega$ 上处处成立，则存在 $g_1, ..., g_n in H^infinity(Omega)$ 与只依赖 $n$、$delta$ 的常数 $C$，使得 $sum_j f_j g_j = 1$ 且 $norm(g_j) <= C$。]

#proof[把问题化为有界全纯函数代数 $H^infinity_b(Omega)$ 中的 corona 问题；$n = 1$ 时解是显式的，$n = 2$ 的基例由 Wolff 的 $bar partial$ 构造给出，一般情形则由 Gelfand 的 corona 等价与单位圆盘在极大理想空间中的弱 $*$ 稠密性得到。]

上半平面的情形由 Cayley 变换拉回。在代数上，上述条件等价于有限元组生成单位理想，也等价于它在 Gelfand 特征标空间上不同时为零；均匀下界假设不可去掉，因为 $(1 - z)/2$ 在圆盘上逐点非零却不给出 corona 解。圆盘内的点值特征标两两属于同一个 Gleason 部分，而由边界超滤子得到的特征标落在平凡 Gleason 部分上；每个非零元都有内-外分解，外函数可逆当且仅当它在平凡 Gleason 部分上处处非零。

同一框架还给出 Poincaré–Koebe 一致化：每个覆盖单连通的 Hausdorff 第二可数一维复解析流形都双全纯同胚于 Riemann 球面、$bb(C)$ 或上半平面 $bb(H)$；紧的情形只能是球面，而带有非常值有界全纯函数的非紧情形只能是上半平面。
