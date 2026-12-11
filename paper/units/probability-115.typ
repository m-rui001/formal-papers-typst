== 蒙特卡洛估计与马尔可夫链抽样

设 $mu$ 为参考测度，$p$ 与 $q$ 是关于 $mu$ 的密度，分别给出目标分布与提议分布。重要性抽样从提议分布抽取样本，再用似然比加权以逼近目标积分。

#definition[重要性抽样估计量][
逐点估计量为 $hat(ell)(x) = f(x) p(x) / q(x)$；$N$ 样本的蒙特卡洛估计量为
$ hat(mu)_N = 1/N sum_(k=1)^N f(Z_k) p(Z_k) / q(Z_k) $。
]

#theorem[无偏性与方差阶][
设 $P = p dif mu$，$Q = q dif mu$，且 $f(x) p(x) != 0$ 蕴含 $q(x) > 0$（$mu$-几乎处处）。若 $Z_1, dots, Z_N$ 相互独立且服从 $Q$，则 $hat(mu)_N$ 是 $integral f dif P$ 的无偏估计，其方差为单样本估计量方差的 $1/N$；一般地，只要 $P$ 关于 $Q$ 绝对连续，就有换元公式 $integral f (dif P)/(dif Q) dif Q = integral f dif P$。
]

#proof[无偏性由 Radon–Nikodym 换元给出，方差阶由独立性和二阶矩恒等式 $integral (f p)^2 / q dif mu$ 给出。]

二阶矩恒等式配合 Cauchy–Schwarz 不等式给出下界 $integral (f p)^2 / q dif mu >= (integral f dif P)^2$，而取最优密度 $q^star = f p / Z_f$ 时估计量方差为零。相应地，最小化关于最优分布 $P^star$ 的 Kullback–Leibler 散度等价于最大化加权对数似然 $integral f p log q dif mu$，这正是交叉熵方法；有限样本下，分类情形的极大似然解是权重在各精英类别上的归一化比例，指数速率情形的解为 $sum_k w_k / sum_k w_k tau_k$，联合族与稀有事件条件情形类似。

样本平均近似考虑有限决策集上的经验最优化。

#theorem[样本平均近似][
设 $F : X times Xi -> RR$ 为场景成本，$D subset X$ 为非空有限决策集，$\xi_1, dots, \xi_N$ 独立同分布，经验目标为 $hat(v)_N(x) = 1/N sum_(i=1)^N F(x, xi_i)$，$hat(v)_N^star = min_(x in D) hat(v)_N(x)$。若各 $F(x, xi_i)$ 可积，则 $hat(v)_N(x)$ 逐点无偏且方差为 $sigma^2(x) / N$，最优值有向下的偏差 $bb(E) hat(v)_N^star <= min_(x in D) bb(E) F(x, xi)$；若方差一致有界，则 $hat(v)_N^star$ 依概率收敛到真最优值，在独立同分布乘积测度下该收敛几乎必然成立，且经验最优解集最终落入真最优解集。
]

#proof[逐点无偏性与方差来自独立性与二阶矩计算；向下偏差来自有限个随机变量最小值的期望不超过期望的最小值；收敛由逐点 Chebyshev 估计、最小值算子的 Lipschitz 稳定性与有限决策集上的 Borel–Cantelli 论证给出。]

对有限总体，在所有 $k$ 元子集上平均子样本均值恰等于总体均值，两阶段追索成本同样如此。在估计量改进方面，两个平方可积估计量的仿射组合仍无偏，其方差是权重的二次式，最优权重为 $("Var"(Y) - "Cov"(X, Y)) / "Var"(X - Y)$，相应的最小方差有显式表达式，经验代入形式给出同样的结论。

精确抽样部分基于接受–拒绝原理。若 $M > 0$ 且 $|D(x)| <= M$ 几乎处处，则从提议测度与 $cal(U)(0, M)$ 的乘积中抽取 $(x, r)$ 并接受 $r <= |D(x)|$ 的样本，其分布恰为 $|D|$ 关于提议测度的归一化密度测度，全局接受率为 $M^(-1) integral |D| dif nu$。对标准正态密度，$Z$ 层 Ziggurat 分割对每个 $Z >= 2$ 都存在，各层面积相等，逐层密度的逐点伸缩和等于 $e^(-x^2/2) / (2 A)$，故条件化后的单步输出精确服从标准正态分布；Marsaglia 尾部的接受概率为 $r e^(r^2/2) sqrt(2 pi) Q(r)$，其输出精确服从截断于 $(r, infinity)$ 的标准正态分布，附加独立公平符号即得对称尾部。

#definition[Metropolis–Hastings 转移核][
设 $Theta$ 为可测状态空间，$pi$ 为未归一化目标密度，$q(theta, theta')$ 为提议密度。接受概率为 $alpha(theta, theta') = min(1, (pi(theta') q(theta', theta)) / (pi(theta) q(theta, theta')))$，其中约定退化情形取 $1$；转移核由提议核与接受概率按接受–拒绝规则给出，即以概率 $alpha$ 接受提议，否则留在原状态。
]

#theorem[细致平衡与遍历性][
设参考测度 $nu$ 为 $sigma$-有限，$pi$ 与 $q$ 可测且 $q$ 关于 $nu$ 归一化。则上述转移核是马尔可夫核，关于 $nu$ 上密度为 $pi$ 的测度满足细致平衡，因而保持该测度及其归一化；若 $pi$ 与 $q$ 处处严格为正，则从任意初始分布出发，链的边缘分布依总变差收敛到归一化目标分布，对零均值观测量有等价的 $L^2$ 遍历性。
]

#proof[接受通量 $pi(theta) q(theta, theta') alpha(theta, theta')$ 关于交换 $theta$ 与 $theta'$ 对称，由此得细致平衡；遍历性由自伴压缩算子的谱论证以及正密度下转移律的绝对连续控制得到。]

这一框架涵盖多种变体：两阶段延迟接受先用便宜的替代密度筛选提议，第二阶段只涉及细密密度与替代密度的交叉比；预条件 Crank–Nicolson 提议在 $|beta| <= 1$ 时关于高斯先验可逆；以对称正定质量矩阵做单步蛙跳的哈密顿蒙特卡洛核恰等于预条件 MALA 核；分块 Metropolis-within-Gibbs 扫描与多块 pCN 扫描保持相应的 Gibbs 后验不变。对高斯随机游走，接受率等于 $2 Phi(-|a|/2)$，纵向二阶矩函数严格递减，故最优步长由唯一的临界点给出。
