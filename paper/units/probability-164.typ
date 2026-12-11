== 副本重叠、Ghirlanda–Guerra 恒等式与临界三角渗流

设 $s$ 为有限指标集，$sigma, tau$ 为实值自旋构型，其归一化格点重叠为
$ R_s(sigma, tau) = frac(1, abs(s)) sum_(i in s) sigma_i tau_i . $
若二者于 $s$ 上取值于 $[-1, 1]$，则重叠仍落在 $[-1, 1]$ 内；自重叠 $R_s(sigma, sigma) = 1$ 当且仅当每个 $sigma_i$ 都属于 $lr(\{1, -1\})$。

#definition[副本重叠矩阵][设 $H$ 为实内积空间，$(sigma_a)_(a in A)$ 为 $H$ 中的指标族。定义副本重叠矩阵 $Q_sigma (a, b) = lr(chevron.l sigma_a, sigma_b chevron.r)$，$a, b in A$。]

对有限指标集有二次型恒等式
$ sum_a sum_b c_a c_b Q_sigma (a, b) = norm(sum_a c_a sigma_a)^2 , $
故每个副本重叠矩阵半正定，且其矩阵元满足 $abs(Q_sigma (a, b)) <= norm(sigma_a) norm(sigma_b)$。

称子集 $S subset H$ 满足重叠超度量性，若对任意 $x, y, z in S$ 有
$ min(lr(chevron.l x, y chevron.r), lr(chevron.l y, z chevron.r)) <= lr(chevron.l x, z chevron.r) . $
当三点的平方范数同为 $r$ 时，球面极化恒等式 $norm(x - y)^2 = 2 (r - lr(chevron.l x, y chevron.r))$ 表明该条件等价于 Hilbert 范数所诱导度量的超度量性。于是任意三点的三个两两重叠中，较小者彼此相等且不超过第三个；若 $lr(chevron.l x, y chevron.r) != lr(chevron.l y, z chevron.r)$，则第三个重叠恰为前两者的最小值。平面单位球面上既有满足该性质的子集，也有反例。

#definition[Ghirlanda–Guerra 恒等式][设 $mu$ 为概率测度，$K$ 为实值核，$(sigma_i)_(i in bb(N))$ 为随机变量序列，记 $R_(i j) = K(sigma_i, sigma_j)$。称该序列满足 $n$ 阶 Ghirlanda–Guerra 恒等式，若对任意有界可测函数 $f$ 与 $psi$ 有
$ bb(E)[f(sigma_1, dots, sigma_n) psi(R_(0, n+1))] = frac(1, n) bb(E)[f] bb(E)[psi(R_(0, 1))] + frac(n - 1, n) bb(E)[f psi(R_(0, 1))] . $
若对一切 $n >= 2$ 成立，则称其为 Ghirlanda–Guerra 副本阵列。]

二阶情形给出双函数恒等式
$ bb(E)[phi(R_(0 1)) psi(R_(0 2))] = frac(1, 2) bb(E)[phi(R_(0 1))] bb(E)[psi(R_(0 1))] + frac(1, 2) bb(E)[phi(R_(0 1)) psi(R_(0 1))] $
以及 Talagrand 半方差恒等式
$ bb(E)[psi(R_(0 1)) psi(R_(0 2))] - bb(E)[psi(R_(0 1))]^2 = frac(1, 2) (bb(E)[psi(R_(0 1))^2] - bb(E)[psi(R_(0 1))]^2) , $
后者立即推出副本相关非负；三阶情形给出相应的三次矩公式。常值序列是副本阵列，而独立公平自旋对乘积核违反二阶恒等式。把满足上述恒等式的可交换重叠分布量化到均匀网格 $frac(r, k)$ 上，所得深度阵列几乎必然超度量，其有限维分布与递归中国餐馆过程的权重一一对应。

设 $S_0$ 为 $n times n$ 重叠矩阵的事件，$c$ 为阈值，$m$ 步 urn 事件要求左上主块落在 $S_0$ 内且 $Q_(0, n+j) <= c$（$j < m$）。若 $S_0$ 中每个阵列都满足 $Q_(0, ell) <= c$（$1 <= ell < n$），则该事件的概率由一列上升乘积显式给出；再设 $theta = mu(Q_(0, 1) <= c) > 0$ 且零步事件有正测度，则当 $m -> infinity$ 时 $(m + 1)$ 乘以 $m$ 步事件的概率无界。

#theorem[Talagrand 正性][设可交换的副本重叠分布满足 Ghirlanda–Guerra 恒等式，则几乎必然 $Q_(0, 1) >= 0$。]

设 $eta : bb(Z) -> lr(\{0, 1\})$ 为排斥构型，$eta^(x, x+1)$ 为最近邻格点交换。连续时间 TASEP 的生成元对柱可观测量 $f$ 取值为
$ cal(L) f (eta) = sum_(x in bb(Z)) eta(x)(1 - eta(x+1)) (f(eta^(x, x+1)) - f(eta)) ; $
阶梯初值在 $x <= 0$ 处取 $1$、其余取 $0$，穿过键 $(0, 1)$ 的积分流为 $J(eta) = sum_(k >= 0) eta(k+1)$，高度剖面在原点处锚定为 $-2 J(eta)$。宏观形状为
$ Phi(x) = cases(frac(1 + x^2, 2) & abs(x) <= 1, abs(x) & abs(x) > 1) , $
并在 $abs(x) <= 1$ 上满足 $(1 - Phi(x))^2 = Phi(x)^2 - x^2$。在 $bb(N)_(>= 1)^2$ 上以角点递推（边界取零）定义最后通道时间 $L(M, N)$，它等于所有从 $(1, 1)$ 到 $(M, N)$ 的右上格路的顶点权之和的上确界。取独立同分布的 $"Exp"(1)$ 权时，Rost 耦合把第 $n$ 个粒子的位置写成 $X_n (t) = 1 - n +$ 满足 $L(m, n) <= t$ 的 $m >= 1$ 的个数。

#theorem[Rost 耦合与流–通道对偶][设顶点权非负，并令 $J_t$ 为满足 $L(n, n) <= t$ 的 $n >= 1$ 的个数。当 $t$ 小于相应的对角通道时间时，有 $J_t >= N <=> L(N, N) <= t$；特别地在独立同分布 $"Exp"(1)$ 权下，
$ bb(P)(J_t >= N) = bb(P)(L(N, N) <= t) $
对一切 $t in bb(R)$ 与 $N >= 1$ 成立。]

空构型与全占据构型是平稳过程，而冻结的阶梯构型不是；耦合轨道在 $t = 0$ 处对每个柱可观测量都满足生成元方程。

最后考虑平面三角晶格。记 $tau = frac(1, 2) + frac(sqrt(3), 2) upright("i")$，顶点为 $0, 1, tau$ 的开等边三角形是 Jordan 域，其闭包是 $lr(\{0, 1, tau\})$ 的凸包。Eisenstein 嵌入把 $(m, n)$ 映为 $m - n / 2 + (sqrt(3) / 2) n upright("i")$，两个格点相邻当且仅当其像的欧氏距离为 $1$。以格点为中心的六边形 Voronoi 胞腔覆盖全平面且局部有限；给定构型，取被占据格点的开胞腔之并得开区域，穿越事件要求一条连续路径在该区域内连接两条边界弧。穿越事件是增事件，其概率关于密度、区域与边界弧均单调，并在正伸缩与复共轭下不变。

连续一侧，由 Brouwer 不动点定理推出的 Poincaré–Miranda 定理表明正方形中左右穿越与上下穿越必相交；经 $[0, 1]^2$ 到闭三角形的双线性同胚，得到三角形中两族对边穿越的相交性。对收缩弧，开穿越与闭穿越互斥，故在临界密度 $p_c = 1 / 2$ 处二者概率之和不超过 $1$，而离散游走可提升为连续穿越。

#proposition[RSW 倍增不等式与单臂衰减][在临界三角晶格上，存在一致正常数，使宽 $8 m$、高 $m$ 的六边形矩形中存在水平穿越的概率对一切 $m >= 1$ 有正下界；由此得到欧氏球内单臂事件的概率随半径一致多项式衰减。]

Smirnov 的三个分离概率 $H_A, H_B, H_C$ 满足染色交换恒等式，其全纯组合 $H_A + omega H_B + omega^2 H_C$ 的离散围道积分消失。子序列极限在三角形内任意矩形上满足 Morera 条件，因而唯一地等于 Carleson–Cardy 重心坐标经共形映射拉回所得的函数，反向边界定向被排除。

#theorem[Smirnov 的 Cardy 公式][三角晶格上临界（$p_c = 1 / 2$）点渗流的穿越概率在网格尺度趋于零时收敛到等边三角形中相应的 Carleson–Cardy 重心坐标；特别地，连接底边与参数为 $x$ 的左上弧的穿越概率由该重心坐标给出。]
