== 随机优化的场景方法、机会约束与分布鲁棒性

设 $X$ 为决策空间，$Xi$ 为不确定参数空间，$X(xi) subset.eq X$ 为参数 $xi$ 下的可行集。对有限指标集 $s$ 与样本 $omega$，场景可行集为
$ X_s(omega) = X_0 inter.big_(i in s) X(omega_i), $
其决策 $x$ 的违约概率记为 $V_P(x) = P\{xi | x in.not X(xi)\}$。以下约定 $P$ 为概率测度，并记二项尾式。

#definition[二项尾与后验风险][
对 $h <= N$ 与 $epsilon in [0,1]$，令
$ B(N,h,epsilon) = sum_(i=0)^(h-1) binom(N,i) epsilon^i (1-epsilon)^(N-i). $
定义最小样本量
$ N_0(h,epsilon,beta) = op("inf") lr(\{ N in bb(N) | B(N,h,epsilon) <= beta \}), $
以及由 $B(N,h,epsilon(N,h,beta)) = beta$ 确定的后验风险 $epsilon(N,h,beta)$；约定 $h=0$ 时它等于 $0$，$N<h$ 时等于 $1$。
]
该尾式等于 $1-I_epsilon(h,N-h+1)$，也等于二项分布质量与 Beta 上尾质量；当 $1<= h<= N$ 时它关于 $epsilon$ 严格递减、关于 $N$ 不增。后验风险关于 $h$ 递增、关于 $N$ 递减；特别地 $epsilon(N,1,beta) = 1-beta^(1/N)$。

#theorem[场景可行性保证][
设随机约束确定凸可行集，目标凸，样本最优解唯一，且最优解由至多 $h$ 个支撑场景决定。则对 $epsilon,beta in (0,1]$，当 $B(N,h,epsilon) <= beta$ 时，样本最优解的违约概率不超过 $epsilon$ 的概率至少为 $1-beta$。特别地，若
$ N >= frac(2,epsilon) lr((h + log frac(1,beta))), $
则该保证成立。有限池 $M$ 中相应的超几何尾为
$ H(M,N,h,k) = sum_(i=0)^(h-1) binom(k-1+i,i) binom(M-k-i,N-i), $
当池中比例 $k/M -> epsilon$ 时，除以 $binom(M,N)$ 后趋于 $B(N,h,epsilon)$。
]
#proof[
关键是支撑计数与样本交换性。留一法改变最优解的坐标构成支撑集；若支撑数至多为 $h$，则违约概率大于 $epsilon$ 时相应的坏坐标数不足 $h$，故其概率受 $B(N,h,epsilon)$ 控制。有限池情形只需把有序子集改为超几何抽取，令池规模趋于无穷即得二项极限。
]

#proposition[联合约束的分摊与核分解][
若决策在所有 $P in cal(P)$ 下满足联合机会约束 $P(forall j, g_j(x,xi) <= 0) >= 1-epsilon$，则每个单独约束均满足 $P(g_j(x,xi) <= 0) >= 1-epsilon$。反之，若各单独约束的违约为 $epsilon_j$ 且 $sum_j epsilon_j <= epsilon$，则联合约束成立；统一取 $epsilon_j = epsilon/m$ 即可。对马尔可夫核 $kappa$ 与联合分布 $P_theta times.o kappa$，若联合满足概率至少 $1-bar epsilon$ 且 $bar epsilon <= epsilon_1 epsilon_2$，则
$ P_theta lr( kappa_theta(S_theta) >= 1-epsilon_1 ) >= 1-epsilon_2. $
]
#proof[
联合推出单个来自事件包含，反方向由并集界得到；核分解则由条件违约概率的马尔可夫不等式给出。
]

记 $Phi$ 为标准正态分布函数，并令
$ kappa_G(epsilon) = -Phi^(-1)(epsilon), quad kappa_C(epsilon) = sqrt((1-epsilon)/epsilon). $

#theorem[高斯与均值--协方差半空间约束][
对 $zeta$ 服从 $N(m,S)$ 与 $epsilon in (0,1)$，有
$ P lr(\{ c + lr(chevron.l v, zeta chevron.r) <= 0 \}) >= 1-epsilon $
当且仅当
$ c + lr(chevron.l v, m chevron.r) + kappa_G(epsilon) norm(S^(1/2) v) <= 0. $
将 $N(m,S)$ 换为均值 $m$、协方差 $S$ 的全体概率分布，则同一命题中的 $kappa_G$ 恰换为 $kappa_C$；且 $kappa_G <= kappa_C$。对角协方差 $"diag"(sigma_i^2)$ 时，在 $eta <= 1/2$ 下该约束等价于 Lorentz 二阶锥条件，因而可行集凸；当 $eta > 1/2$ 时凸性一般失效。高斯期望损失在全空间上凸，并可写成二阶锥约束。
]
#proof[
高斯情形由线性泛函为正态变量及分位数直接得到；均值--协方差情形化为单边切比雪夫不等式，等号由两点分布达到。对角情形识别标准差向量后即为二阶锥的旋转表示；凸性阈值来自分位数变号，超过一半后可取相反方向的两点分布破坏凸性。
]

设正半定核 $k$ 满足 $k(xi,xi) <= C$，以 $mu_P$ 记概率测度的核均值嵌入，$"MMD"$ 为两个嵌入之距离。半径 $rho$ 的球记为 $cal(B)_"MMD"(mu_0,rho)$。有限型 $I$ 上，给定凸函数 $phi$ 且 $phi(1)=0$，令 $Delta_I$ 为概率单纯形，
$ cal(B)_phi(q,delta) = lr(\{ p in Delta_I | sum_(j in I) q_j phi(p_j / q_j) <= delta \}). $

#theorem[分布鲁棒模糊集的集中与对偶][
MMD 球关于半径单调、可凸组合封闭。若 $xi_1,dots.h,xi_N$ 独立取自 $P_0$，经验核均值嵌入记为 $mu_N$，则
$ P_0^(times.o N) lr(\{ norm(mu_(P_0)-mu_N) <= sqrt(frac(C,N)) + sqrt(frac(2 C log(1/delta),N)) \}) >= 1-delta, $
从而经验球以概率 $1-delta$ 覆盖 $P_0$。对 $phi$ 散度球，若 $phi >= 0$ 且其延拓下半连续，则当 $delta > 0$ 满足 Slater 条件时
$ op("sup")_(p in cal(B)_phi(q,delta)) lr(chevron.l p, u chevron.r) = op("inf")_(lambda >= 0, xi in bb(R)) lr(\{ xi + delta lambda + sum_j q_j phi_lambda(u_j-xi) \}), $
其中 $phi_lambda(t) = op("sup")_(w >= 0)(t w - lambda phi(w))$。平方 Hellinger 散度给出旋转二阶锥规划，总变差给出线性规划；单纯形上平方 Hellinger 半径的锐界为 $2(1-1/sqrt(abs(I)))$。
]
#proof[
MMD 球凸性由核均值嵌入的线性性与三角不等式得到；集中界来自有界差分的指数矩估计，再对尾概率求和。对偶由芬切尔和杨不等式给出弱对偶，Slater 条件保证强对偶；两种特例分别代入平方 Hellinger 与总变差的共轭，化为旋转二阶锥与线性约束。
]

给定样本损失，经验条件风险价值为最大 $m$ 个损失的平均值；取第 $m+d$ 大损失为阈值，样本外短缺概率记为 $S_D$。

#theorem[经验短缺风险的精确 Beta 律][
在无并列与推送测度无原子的正则条件下，设经验条件风险价值的唯一样本最优解满足支撑假设，且 $1 <= m+d <= N$。则 $S_D$ 服从参数为 $m+d$ 与 $N+1-m-d$ 的 Beta 分布。等价地，对 $epsilon in [0,1]$，
$ P^N lr(\{ S_D <= epsilon \}) = sum_(k=m+d)^N binom(N,k) epsilon^k (1-epsilon)^(N-k). $
无原子性或无并列条件不能去掉：退化点质量或常值损失会使结论失效。
]
#proof[
将样本按损失排序，把 $d$ 维支撑约束与顶部 $m$ 个次序统计量合并；删除一个决定支撑的样本后，短缺事件是否翻转只取决于该样本落在相应分位点之上还是之下。交换坐标计数得到恰好有 $m+d$ 个坐标越过阈值的组合数，除以 $N$ 次独立抽取即得二项上尾，而该上尾由 Beta 分布的累积分布表示。
]

最后，对两阶段随机规划，在最大化约定下先决策后观察的值不超过逐情形最优值的期望，最小化约定下方向相反；对凹或凸收益，Jensen 不等式给出固定决策处的界，取负运算给出值函数之间的对偶。有限场景加权形式与测度积分形式具有相同的单调性、可达性和对偶结构。
