== 点过程：强度、分布唯一性与 Gibbs 测度

设 $(Omega, cal(F), P)$ 为带滤流的概率空间。半直线上的随机测度 $M$ 称为有序计数测度，若它几乎必然在 $(0, infinity)$ 上取整数值、是简单的（每点质量不超过 $1$），并在每个有界区间上有限。记其第 $k$ 个正跳点为 $tau_k$，累计计数为 $N_t = M((0, t])$。有序性使有限跳点严格递增，且 $M$ 在正半轴上等于这些跳点处 Dirac 质量之和。

#definition[随机强度][设 $r_t >= 0$ 且局部可积，$Lambda_t = integral_0^t r_s dif s$ 关于滤流适应，而 $N - Lambda$ 为鞅，则称 $r$ 为 $N$ 的随机强度，$Lambda$ 为其补偿子。]

强度在补偿子唯一的意义下确定。对非齐次 Poisson 随机测度，计数减去均值测度的积分是鞅，其平方减去同一积分也是鞅；在其自然滤流下，确定的常强度就是它的随机强度。

#theorem[Watanabe 刻画][设 $N$ 适应且几乎必然具有单调、右连续的单位跳路径，$r$ 确定、非负、局部可积，而 $N_t - integral_0^t r_s dif s$ 为鞅，则 $N$ 的增量独立于过去，且 $N_t - N_s$ 服从均值为 $integral_s^t r_u dif u$ 的 Poisson 分布；反之，具有这种独立增量与 Poisson 分布的计数过程满足上述鞅性质。]

#proof[对每个复数 $theta$，指数过程 $exp(i theta N_t - (e^{i theta} - 1) integral_0^t r_s dif s)$ 是鞅，取条件期望即知条件特征函数只依赖均值；反向对同一指数过程逐个 $theta$ 验证鞅性质。]

若强度由历史决定，同一论证给出条件存活公式：给定到时刻 $s$ 的历史，下一个跳点超过 $t$ 的条件概率为 $exp(- integral_s^t r_u dif u)$。

#theorem[到达间隔的分布唯一性][若两个有序计数过程分别定义在各自的带滤流概率空间上，且随机强度都由历史决定，则它们的跳点序列同分布，因而限制在 $(0, infinity)$ 上的随机测度同分布。]

#proof[由条件存活公式对跳点序列归纳。]

应用于线性 Hawkes 过程，其历史强度为基线率的正部加上各既往跳点处激发核正部之和，于是非齐次与齐次线性 Hawkes 过程的随机测度、积分强度以及中心化并归一化后的积分强度都同分布。简单性假设不可省：去掉简单性而保留整数值性、局部有限性与同一强度，唯一性即失效。

指数过程 $Z_t = exp(-a N_t + (1 - e^{-a}) Lambda_t)$ 在有界阶段上由二进分割与控制收敛成为真鞅，局部化后为局部鞅，无界情形下则为正超鞅。

#theorem[指数尾界][设 $a > 0$ 使 $Z$ 为超鞅，$0 < epsilon < 1$，$s <= t$。则对任意 $cal(F)_s$-可测事件 $G$ 与 $v >= 0$，
$ P(G inter {N_t - N_s <= (1 - epsilon) v} inter {v <= Lambda_t - Lambda_s}) <= P(G) exp(- epsilon^2 v / 2). $
]

取 $a = -log(1 - epsilon)$ 即得最优的二次速率。单位跳假设是尖锐的：把单个指数跳加倍后，适应性、补偿子的连续性与鞅性质都保持，指数过程的相应结论却失效。

设 $S$ 为正常度量 Borel 空间，$nu$ 局部有限且无原子，$phi(x, y)$ 为对称配对势，取值于 $[0, infinity]$，硬核情形取 $infinity$。给定活度 $z$ 与逆温度 $beta$，窗口内的总能量是内部对能量与边界相互作用能量之和，Boltzmann 权即其指数衰减；单点剥离与嵌套窗口分解是配分函数计算的基础。概率测度 $P$ 称为连续统 Gibbs 测度，如果它在每个有界可测窗口上的边缘由相应的有限体积 Gibbs 核给出。

#theorem[DLR 与 GNZ 的等价及存在性][在上述假设下，$P$ 是连续统 Gibbs 测度当且仅当它满足 Georgii–Nguyen–Zessin 方程
$ integral sum_(x in omega) F(x, omega without x) dif P = z integral integral F(x, omega) exp(- beta sum_(y in omega) phi(x, y)) dif nu(x) dif P(omega). $
若 Mayer 函数 $1 - exp(- beta phi)$ 可积（例如势有有限程），则至少存在一个这样的测度。]

#proof[有限体积核满足嵌套窗口的一致性，且由单点剥离得到有限体积的 GNZ 方程，取极限即得正向结论；反向由同一恒等式与可测逼近恢复窗口边缘。存在性则由配置空间上受控的集合型序列紧性得到。]

Mayer 可积性是尖锐的：在无限质量空间上取恒为无穷的势，不存在 Gibbs 测度；而实直线上距离小于 $1$ 时取无穷的硬核势则存在 Gibbs 测度。

行列式点过程由相关核刻画。设 $K$ 是关于 $mu$ 的 Hermite 再生核，即 $K(x, y) = overline(K(y, x))$ 且 $integral K(x, z) K(z, y) dif mu(z) = K(x, y)$；概率测度称为行列式点过程，如果它的 $n$ 点相关函数是 $det(K(x_i, x_j))$。平移不变的 Fourier 投影核 $K_A(x, y) = cal(F)(1_A)(x - y)$ 是典型例子。

#theorem[线性统计量的二阶矩][设 $K$ 为 Hermite 再生核且对角线局部可积。则对有界可测、紧支集的 $f$，
$ bb(E) lr([ sum_(x in omega) f(x) ]) = integral f(x) K(x, x) dif mu(x), quad "Var" lr(( sum_(x in omega) f(x) )) = integral f(x)^2 K(x, x) dif mu(x) - integral integral f(x) f(y) abs(K(x, y))^2 dif mu(x) dif mu(y). $
]

#proof[由相关函数的行列式展开，取 $n=1,2$ 阶矩。]

最后考虑可料被积函数。配置空间上的左极限历史定义为 $cal(H)_(u-) = union.big_(r < u) cal(H)_r$；被积函数 $U(p, mu)$ 称为可料的，若它联合可测，且对每个 $p = (t, theta)$，截面 $mu arrow.r U(p, mu)$ 关于 $cal(H)_(t-)$ 可测。左极限历史随时间单调，包含严格过去的历史并被当前历史控制，因此可料泛函只通过过去的窗口族依赖配置，在加入现在或未来时刻的点时保持不变。对强度为 $Lambda$ 的 Poisson 随机测度与平方可积的可料被积函数，补偿 Poisson 积分满足等距 $bb(E) lr([ (integral U dif tilde(N))^2 ]) = integral U(p, N)^2 dif (Lambda times.o P)$；对有界可料散度，其加一点差分关于 $cal(H)_(t-)$ 的条件期望等于 $U$ 本身，这正是条件 Malliavin 导数的恒等式。
