== 马尔可夫链的不变测度、遍历性与混合

设 $E$ 为可测空间，$kappa$ 为 $E$ 上的马尔可夫核，即每个状态 $x$ 对应概率测度 $kappa(x, dot)$。给定初始测度 $nu$ 与一列核 $(kappa_n)_n$，逐步延拓得到 $bb(N) -> E$ 上的路径测度：第 $0$ 个坐标的分布为 $nu$，前缀 $(x_0, dots, x_n)$ 与 $x_(n+1)$ 的联合分布由前缀分布经 $kappa_n$ 推进一步得到，第 $n+1$ 个边缘分布由第 $n$ 个边缘分布经 $kappa_n$ 推前得到。这样的路径测度唯一，核恒定时即化为齐次链的路径律。它对过去事件满足一步马尔可夫性，并可由独立噪声经可测映射逐步模拟得到。

#definition[不变测度与可逆性][测度 $pi$ 称为 $kappa$-不变的，若 $pi$ 经 $kappa$ 推前仍为 $pi$；若对任意可测集 $A, B$ 有
$ integral_A kappa(x, B) dif pi(x) = integral_B kappa(x, A) dif pi(x) $，
则称链关于 $pi$ 可逆。]

#theorem[Kolmogorov 环判据][设不可约可数状态链的转移概率满足：$kappa(x, y) > 0$ 蕴含 $kappa(y, x) > 0$。它存在严格正的 $sigma$-有限可逆测度，当且仅当任一闭合路径的正向转移概率乘积等于其反向乘积；此时由基点 $x_0$ 到 $y$ 的路径权之比给出的测度可逆，且它可和当且仅当存在可逆概率测度。]

惰化核 $kappa_alpha = alpha thin op("id") + (1 - alpha) kappa$ 保持不变性与可逆性，当 $alpha < 1$ 时反之亦然，并在 $alpha > 0$ 时使链非周期。

#theorem[Foster–Lyapunov 正则性][设 $A$ 有限非空，$V >= 0$ 可测，且在 $A$ 外有 $epsilon + kappa V(x) <= V(x)$，$epsilon > 0$。则自 $A$ 出发的首次回访平均时间不超过 $1 + kappa V(x)/epsilon$；若链不可约，则它正常返并存在唯一的不变概率测度。更一般地，若 $f + kappa V <= V + c$，则 $integral f dif pi <= integral c dif pi$。]

多步一致负漂移配合轻尾增量给出 $pi$ 下 $V$ 的指数矩与各阶多项式矩的显式界，并推出不可约非周期链的遍历性。Feller 核的 Cesàro 平均的弱聚点仍是不变概率测度；紧性不可省，实轴上的平移核没有不变概率测度。

一般状态空间上，Harris 常返性由正时刻访问集合的期望次数刻画。排除非平凡循环分解的非周期性，加上小集上的 Doeblin 小化，使链依全变差收敛到唯一的不变概率测度；若小集上首次返回时间的指数矩有限，则收敛是几何的。几何遍历性要求存在 $pi$-可积包络 $M$ 与 $rho < 1$ 使
$ norm(kappa^n(x, dot) - pi)_(upright("TV")) <= M(x) rho^n $，
其最优速率小于 $1$ 当且仅当链几何遍历。漂移条件与小集小化还给出加权振幅半范数的一步压缩 $norm(kappa phi)_(V, beta) <= rho thin norm(phi)_(V, beta)$，从而得到有界可测量的几何 $L^1(pi)$ 压缩。不可约的 Metropolis–Hastings 核在目标密度的正集上 Harris 常返；平稳链的坐标 $phi$-混合系数次可乘，并在几何遍历时几何衰减。

#theorem[有限链的几何混合][设 $P$ 为有限状态空间上的行随机矩阵，不可约且非周期，$pi$ 为其平稳分布。记 $delta(Q) = sum_(y in S) min_(x in S) Q(x, y)$，则存在 $k$ 使 $delta(P^k) > 0$，且对 $rho = (1 - delta(P^k)/2)^(1/k) in (0, 1)$ 及任意初始分布 $nu$ 有
$ norm(nu P^t - pi)_(upright("TV")) <= 2 rho^t $。]

对时间非齐次链，Dobrushin 系数 $delta(M) = sup_(x, y) norm(M(x, dot) - M(y, dot))_(upright("TV"))$ 次可乘并给出全变差压缩；一致的分块压缩保证每个时刻存在唯一的秩一极限分布 $pi_t$，且 $d(s, t) <= delta(P^(s, t)) <= 2 d(s, t)$。若 $kappa_n$ 以参数 $alpha_n$ 全局小化并保持 $pi_n$ 不变，则当 $sum alpha_n = infinity$ 且漂移与 $alpha_n$ 之比趋于零时，边缘分布与瞬时平衡分布的距离趋于零。有界能量 $0 <= g <= Delta$ 的 Gibbs 测度对逆温度满足 $norm(pi_(beta_1) - pi_(beta_2))_(upright("TV")) <= 2 abs(beta_2 - beta_1) Delta$。

#theorem[命中时间与混合时间][设 $P$ 不可约可逆，$pi$ 为其平稳分布，$"hit"_alpha(P)$ 为平稳测度至少为 $alpha$ 的目标集上最坏的平均命中时间。若最坏全变差距离 $d_P(t) <= alpha/2$，则 $"hit"_alpha(P) <= 2 max(t, 1)/alpha$；对惰化链，存在常数 $C$ 使 $t_("mix")(1/4) <= C thin "hit"_(1/4)(P)$，且不可约性与惰化均不可省。]

有限群 $G$ 上由 $nu$ 驱动的右不变随机游走以均匀分布为平稳分布；它遍历当且仅当 $nu$ 的支集生成 $G$ 且不包含于任何真正规子群的陪集。分离距离次可乘，路径 Poincaré 不等式进一步给出谱隙下界。有限群的传递作用配对称跳率给出连续时间链，其生成元自伴，半群 $P_t = exp(t L)$ 行随机；对两两正交的不变子空间分解，谱方法给出
$ 4 norm(P_t(x, dot) - pi)_("TV")^2 <= sum_i op("dim")(W_i) exp(-2 t lambda_i) $
并由此得到混合时间上界。惰化可逆链的非平凡特征值落在 $[0, 1]$ 内，并在 $ell^2(pi)$ 中满足二进极大不等式。

单点 Glauber 动力学在网格图的正常 $q$-着色上对称，均匀分布平稳；对 $3$-着色，混合时间关于网格规模是多项式的。有限链的平均命中时间由离散边值问题唯一刻画：在目标集上为零、在其外满足 $h = 1 + P h$。不可约链的基本矩阵 $Z = (I - P + Pi)^(-1)$ 与偏差矩阵 $D = Z - Pi$ 给出 Poisson 方程的解，$op("tr")(D)$ 是与起点无关的 Kemeny 常数。

若干具体模型的边缘计算呈现为矩阵乘积与流的守恒。隐马尔可夫模型的片段似然为 $pi^top product_(t < r) M(s_t) bold(1)$，其中 $M(y) = P thin op("Diag")(S(dot, y))$；指数型 Bayes 前向滤波的逐步证据之积等于轨道上的 Boltzmann 期望。Hamilton 滤波给出两状态高斯区制切换模型每步的后验概率，它随新息平方单调递增。有限有向无环图上的生成流网络在非源节点处守恒，故源点总流出等于各汇点奖励之和，前向策略访问汇点的概率与奖励成比例，并满足轨道平衡 $Z thin P_F(tau) = R(tau) thin P_B(tau)$。
