== 更新测度、缺陷更新与破产概率

设 $F$ 是 $bb(R)_(>=0)$ 上的 Borel 概率测度，$F^(ast n)$ 为其 $n$ 重卷积幂，更新测度为
$ U = sum_(n=0)^infinity F^(ast n) . $
若 $F$ 不集中在任何格 $a bb(N)$ 上，则称它非格。对支于 $[0, infinity)$、一阶矩有限且均值为正的测度 $mu$，记 $m = integral_0^infinity x dif mu(x)$，积分尾平衡分布 $mu_I$ 关于 Lebesgue 测度的密度为 $mu((x, infinity)) / m$；它与右尾积分所得的构造一致，并满足停止损失恒等式
$ integral_0^infinity max(x - d, 0) dif mu(x) = m mu_I((d, infinity)) . $
指数分布是这一构造的不动点，而 $mu_I$ 的每个正卷积幂都无原子；其 Laplace 变换由尾恒等式 $integral_0^infinity e^(-s x) mu((x, infinity)) dif x = (1 - hat(mu)(s)) / s$ 给出。

#theorem[非格 Blackwell 更新定理][
设 $F$ 非格，均值 $m$ 有限且为正。则对任意 $d > 0$，
$ U((t, t + d]) -> d / m quad (t -> infinity) . $
]

格情形由周期极限代替：若最大步长为 $ell$，则对具有双侧指数衰减的连续函数 $z$，更新卷积趋于
$ (ell / m) sum_(k in bb(Z)) z(t + k ell) ， $
其在一个周期上的平均值恰为 $m^(-1) integral_(-infinity)^infinity z(x) dif x$。有限支撑的离散更新律 $sum_i p_i delta_(alpha_i)$ 的最大步长为 $ell$ 当且仅当每个 $alpha_i$ 都是 $ell$ 的整数倍，且其 $n$ 重卷积幂支于 $[n alpha_min, infinity)$。非格性可由散布性保证：绝对连续的推前必非格，独立随机变量之和只要有一个加数绝对连续便仍绝对连续；散布时更新测度还有 Stone 分解 $U = W_1 + W_2 ast U$，其中 $W_1$ 有限而 $W_2$ 为概率测度。

设在非爆炸轨道上到达时刻为 $S_n = sum_(i < n) T_i$，记 $N(t)$ 为 $[0, t]$ 内完成的周期数。已完成周期报酬为 $R(t) = sum_(k < N(t)) R_k$，把正在进行的周期一并计入则得 $overline(R)(t)$；二者都可写成按到达时刻截断的级数。

#theorem[更新报酬定理][
设各周期 $(T_k, R_k)$ 相互独立且同分布，$T_0$ 可积，$bb(P)(T_0 = 0) < 1$，$R_0$ 非负可积。则几乎必然
$ R(t) / t -> bb(E)[R_0] / bb(E)[T_0] quad (t -> infinity) ， $
且期望的相应比值也收敛到同一极限；夹在 $R(t)$ 与 $overline(R)(t)$ 之间的累积过程同样如此。
]

每个固定时域上的期望由 Wald 恒等式给出，即对各周期按到达时刻截断后求和；并且第 $k$ 个到达时刻与第 $k$ 个周期报酬相互独立。

把 $F$ 换成总质量 $p < 1$ 的次概率测度 $mu$，同一构造给出缺陷更新测度 $U_mu$，其总质量为 $(1 - p)^(-1)$；条件 $p < 1$ 不可去，因为 $delta_a$ 的更新测度总质量为无穷。对局部有界的可测 $z$，$z ast U_mu$ 是更新方程的唯一解。

#theorem[缺陷更新极限定理][
设 $mu(bb(R)_(>=0)) = p < 1$，$z$ 可测、有界且 $z(t) -> L$。则 $ (z ast U_mu)(t) -> L / (1 - p) $。
]

临界情形借助 Esscher 倾斜处理：设 $mu$ 支于 $[0, Q]$ 且 $p in (0, 1)$，记 $kappa(mu, p)$ 为 Cramér 指数，$m^sharp(mu, p)$ 为倾斜均值。缺陷更新常数为 $c_2 = (1 - p) / (kappa(mu, p) m^sharp(mu, p))$，尾核 $z_(mu, p)(x) = p e^(kappa(mu, p) x) mu((x, infinity))$（$x >= 0$）在 $(0, infinity)$ 上可积，积分为 $(1 - p) / kappa(mu, p)$；它与半直线倾斜测度的卷积幂作卷积可化为 $e^(kappa t)$ 乘以相邻两阶卷积幂的分布函数之差，于是正向区间极限可经单调分裂转移。

重尾情形用积分右尾 $m_mu(t) = integral_0^t mu((x, infinity)) dif x$ 与缓变函数刻画。若 $mu((t, infinity)) = L(t) t^(-alpha)$，$L$ 缓变，$alpha in (0, 1)$，则 Erickson 常数 $c^*(alpha) = 1 / (Gamma(alpha) Gamma(2 - alpha))$ 与 Dynkin–Lamperti 常数 $c_"DL"(alpha) = 1 / (Gamma(alpha) Gamma(1 - alpha))$ 是相应的基本常数，并可写成 Beta 归一化形式；但由前者给出的极限函数不能归一化为概率分布，故不存在使 $bb(P)(E_t / t <= x)$ 收敛于该极限的概率模型。

在 Cramér–Lundberg 模型中，设理赔额分布为 $mu_U$，到达率为 $lambda$，保费率为 $c$，并设净利条件 $rho = lambda m / c < 1$ 成立。记 $h_n$ 为由积分尾密度迭代定义的 Volterra 累积序列，则 $h_n$ 正是 $mu_(U, I)^(ast n)$ 的分布函数。

#theorem[Pollaczek–Khinchine 破产级数][
对每个 $u >= 0$，
$ psi(u) = (1 - rho) sum_(n=1)^infinity rho^n mu_(U, I)^(ast n)((u, infinity)) ， quad 1 - psi(u) = (1 - rho) sum_(n=0)^infinity rho^n h_n(u) . $
]

等价地，取几何分布的 $M$（$bb(P)(M = n) = (1 - rho) rho^n$）与独立同分布的 $mu_(U, I)$ 样本 $X_i$，则 $psi(u) = bb(P)(X_1 + dots.h + X_M > u)$。零准备金时 $psi(0) = rho$，而 $u > 0$ 时严格破产与弱破产概率相同。理赔额为参数 $beta$ 的指数分布时 $rho = lambda / (beta c)$，且 $psi(u) = rho e^(-(1 - rho) beta u)$。逐步分析时，生存函数满足带缺陷的 Volterra 更新方程，其解在压缩意义下唯一并可展开为迭代 Volterra 级数；负漂移的强数定律保证相应随机游走趋于负无穷。

#proposition[连续 Takács 投票定理][
设 $T, c > 0$，$t_1, dots, t_n$ 为任意到达时刻，$u_i >= 0$。拟周期准备金过程 $h(x) = c x - sum_i u_i floor((x - t_i) / T)$ 在一个周期内不低于其起点水平的循环起点集合，其 Lebesgue 测度为
$ T max(1 - (sum_i u_i) / (c T), 0) . $
]

把到达时刻取为 $[0, T]$ 上独立同分布的均匀随机变量，即得零准备金生存概率 $max(1 - (sum_i u_i) / (c T), 0)$；理赔额随机时对理赔额分布取期望。泊松到达时这一结论换成停止损失形式。

#theorem[有限时域零准备金破产概率][
在泊松到达、到达率为 $lambda$、理赔额独立同分布且非负的模型中，记 $S_T$ 为 $[0, T]$ 内的总理赔额。则零准备金的有限时域破产概率为
$ (c T)^(-1) bb(E)[min(S_T, c T)] = 1 - (c T)^(-1) integral_0^(c T) bb(P)(S_T <= x) dif x ， $
其中 $bb(E)[min(S_T, c T)] = bb(E)[S_T] - bb(E)[max(S_T - c T, 0)]$。对混合泊松到达过程，同一公式仍然成立，只需把计数过程换成时间变换所得的混合泊松计数。
]
