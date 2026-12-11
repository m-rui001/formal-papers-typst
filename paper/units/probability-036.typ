== 有限状态控制：折扣决策过程、平均场博弈与吸收博弈

设 $cal(P)_2(E)$ 为可分希尔伯特空间 $E$ 上概率测度的 2-Wasserstein 空间。Lions 微积分把泛函沿分布律映射提升到 $L^2(P;E)$ 上并求 Fréchet 导数。

#definition[Lions 导数][设 $f : cal(P)_2(E) -> bb(R)$。若提升 $theta |-> f("law" theta)$ 在每个 $theta in L^2(P;E)$ 处 Fréchet 可微，导数由 $partial_mu f("law" theta)(theta) in L^2(P;E)$ 经 Riesz 表示给出，则称 $partial_mu f$ 为 $f$ 的 Lions 导数。]

由此得到 $C^1$、$C^2$、$C^(2,2)$、$C^(1,2)$ 等正则类及其局部一致有界变体，核心结论是可交换性：对 $f in C_(b,"loc")^(2,2)$，$partial_x partial_mu f = partial_mu partial_x f$ 几乎处处成立，时间导数与测度导数同样可交换。

设 $S$、$A$ 有限，$E(s) subset A$ 为可行动作集，$Delta(s,a) subset S$ 为转移对应，$0 <= gamma < 1$。轨道 $(s_t,a_t)$ 称为可容许的，若 $a_t in E(s_t)$ 且 $s_(t+1) in Delta(s_t,a_t)$ 。乐观贝尔曼算子为 $(overline(T)^*v)(s) = max_(a in E(s)) (r(s,a) + gamma max_(s' in Delta(s,a)) v(s'))$。

#theorem[折扣非确定性过程的值][乐观贝尔曼算子及其 $Q$-版本都是上确界范数下的 $gamma$-压缩，故有唯一不动点 $overline(v)^*$ 与 $overline(q)^*$，满足 $overline(v)^*(s) = max_(a in E(s)) overline(q)^*(s,a)$ 与 $overline(q)^*(s,a) = r(s,a) + gamma max_(s' in Delta(s,a)) overline(v)^*(s')$。对确定性策略 $pi$ 同样有唯一的 $overline(v)^pi$；任何相容轨道的折扣回报不超过 $overline(v)^pi(s_k)$，且可处处取等号。]

#proof[压缩性来自最大值算子的 1-Lipschitz 性，不动点由压缩映射定理给出，可达性由逐步选取实现最大值的继任状态得到。]

悲观版本对偶成立；任意策略满足 $overline(v)^pi <= overline(v)^*$，贪心策略达到后者。

设 $T$ 为有限指标集上的 $gamma$-压缩，迭代只更新部分坐标，并以步长 $alpha_n(i) in [0,1]$ 混入有界零条件均值噪声。

#proposition[异步随机迭代][若对每个坐标有 $sum_n alpha_n(i) = infinity$ 且 $sum_n alpha_n(i)^2 < infinity$，则迭代几乎处处按上确界范数收敛到 $T$ 的唯一不动点。]

#proof[把迭代写成 $w_(n+1) = (1-alpha_n) w_n + alpha_n (T w_n + e_n)$，用压缩估计控制误差的加权和，再应用鞅收敛定理。]

应用于最优 $Q$-贝尔曼算子即得异步 Q 学习的收敛；把继任状态上的最大值与最小值分别代入，则得到非确定性过程的区间 Q 学习迭代。

有限时域 $T$ 的决策过程由初始分布 $mu_0$、转移核 $P$、阶段代价 $c_t$ 与历史依赖策略给出；状态前缀分布族由初始边缘、截断相容性与一步条件转移公式唯一刻画。

#theorem[有限时域最优性与马尔可夫化][令 $V_T equiv 0$，并逆向归纳定义 $V_t(s) = min_(a in A) (c_t(s,a) + sum_(s') P_t(s,a,s') V_(t+1)(s'))$。则任意历史依赖策略的总期望代价不小于 $sum_s mu_0(s) V_0(s)$，而在每个阶段与状态都取到该最小值的马尔可夫策略达到此下界，因而在所有历史依赖策略中最优。]

#proof[对状态前缀分布作逆向归纳，把总代价与贝尔曼值之差写成逐步非负的余项。]

熵正则平均场博弈在有限状态空间 $S_t$ 与依赖状态的动作空间 $A_t(x)$ 上展开。负熵与 KL 散度满足 Gibbs 不等式，温度 $epsilon > 0$ 的 Gibbs 软极小值为 $g_epsilon(c) = -epsilon op("log") sum_a op("exp")(-c(a)/epsilon)$，对应策略严格正且落在单纯形内。给定边缘流 $M$，价值函数由终端代价逆向递归，$V_t^M(x) = g_epsilon(a |-> ell_t(M_t,x,a) + sum_y P_t(x,a,y) V_(t+1)^M(y))$，相应 Gibbs 策略的前向传播定义最佳响应流。

#theorem[熵正则平均场博弈均衡][设 $epsilon > 0$。可容许策略及其前向流相对参考流 $M$ 的总熵正则代价与 $sum_x M_0(x) V_0^M(x)$ 之差恰为 $epsilon$ 乘以路径加权的 KL 散度，故 $V_0^M$ 是全局最优值。最佳响应映射在可容许流的紧凸集上连续，因而存在均衡；若代价可分离且满足 Lasry–Lions 单调性，则均衡唯一。]

#proof[望远镜恒等式给出最优性，存在性由 Brouwer 不动点定理给出，唯一性由对称化的 KL 对偶恒等式与反单调性不等式推出。]

该结论不要求边缘流处处严格正；去掉单调性后，一步两状态的反单调代价即给出多个均衡。

对称性方面，$n$ 个智能体的经验分布 $frac(1,n) sum_i delta_(x_i)$ 在坐标置换下不变，两个剖面诱导同一经验分布当且仅当相差一个置换，故置换不变的概率空间上的条件期望可在置换纤维上取均匀平均。若子 $sigma$-代数 $cal(G)$ 是 $d$-丰富的，即每个 2-Wasserstein 概率律都有 $cal(G)$-可测的平方可积实现，则由逆变换抽样可从一个均匀随机变量分裂出分布任意指定的可数族独立变量。

两人零和吸收博弈由 $(g,q,w)$ 给出，$q_(i j) in [0,1]$：在唯一的活动状态下，行动对 $(i,j)$ 以概率 $q_(i j)$ 被吸收并永久获得 $w_(i j)$，否则获得 $g_(i j)$。平稳策略对的折扣收益为 $gamma_lambda(x,y) = lambda sum_(i,j) x_i g_(i j) y_j + (1-lambda) sum_(i,j) x_i q_(i j) w_(i j) y_j$，折扣值 $v_lambda(G)$ 是它对两个单纯形的上确界下确界；辅助矩阵为 $W_lambda(z)_(i j) = lambda g_(i j) + (1-lambda) q_(i j) w_(i j) - z(lambda + (1-lambda) q_(i j))$。

#theorem[吸收博弈的折扣值与极限值][对 $0 < lambda <= 1$，$v_lambda(G)$ 是使 $"val"(W_lambda(z)) = 0$ 的唯一实数，且 $gamma_lambda$ 的最优平稳策略对恰为 $W_lambda(v_lambda(G))$ 的混合鞍点。映射 $lambda |-> v_lambda(G)$ 连续，并在 $lambda -> 0^+$ 时收敛到极限值 $v(G)$；若 $g$、$q$、$w$ 的元素皆有理，则 $v(G)$ 在 $bb(Q)$ 上代数。]

#proof[双线性分解把 $gamma_lambda$ 写成 $x^top W_lambda(z) y + z$，于是结论归结为 $z |-> "val"(W_lambda(z))$ 的严格单调性与介值定理；极限的存在性由 Shapley–Snow 核定理对辅助矩阵的子式行列式消元得到，代数性则来自极限值所满足的有理系数非零多项式。]

折扣值与极限值对矩阵元素 Lipschitz，角色互换并取负时值取相反数，且 $v(G_(a,b)) = a v(G) + b$。Everett 大博弈中 $g = w = mat(delim: "(", 1, 0; 0, 1)$，各折扣值均为 $1/2$，故 $v(G) = 1/2$，而任何平稳策略在消失折扣极限下至多保证 0。
