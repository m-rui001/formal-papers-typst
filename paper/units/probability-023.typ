== 集合伯努利测度、Janson 下尾不等式与 Shearer 测度

设 $iota$ 为指标集。给定 $u subset iota$ 与 $p in [0, 1]$，集合伯努利测度 $mu_(u,p)$ 是 $iota$ 的子集空间上的概率测度：随机子集 $S$ 中，$u$ 的每个元素以概率 $p$ 独立地被选入，而 $u$ 之外的元素几乎必然不被选入。

#definition[柱集律][若 $B, C subset u$ 是互不相交的有限集，则
$ mu_(u,p) lr(\{ S | B subset S and S inter C = emptyset \}) = p^(|B|) (1-p)^(|C|) . $
特别地，包含柱集的概率为 $p^(|B|)$，不交柱集的概率为 $(1-p)^(|C|)$；当 $B$ 不含于 $u$ 时，包含柱集的概率为 $0$。]

该测度对基本集合运算具有函子性：与固定集合 $v$ 取交把 $mu_(u,p)$ 变为 $mu_(u inter v,p)$，沿单射取原像得到 $mu_(g^(-1)(u),p)$，沿单射取像得到 $mu_(f(u),p)$；互不相交区域上的事件相互独立，取相对补 $S mapsto u without S$ 把 $mu_(u,p)$ 变为 $mu_(u,1-p)$。它也是伯努利乘积测度在 $omega mapsto lr(\{ i in u | omega_i \})$ 下的像。

#proposition[二阶矩方法与相关性][在任意概率空间上，若 $Z >= 0$ 平方可积且 $integral Z dif P > 0$，则对 $0 <= theta <= 1$ 有
$ P(Z >= theta E Z) >= (1-theta)^2 (E Z)^2 / E Z^2 . $
对事件指示函数之和 $X = sum_(i in s) bold(1)_(A_i)$，方差可精确分解为各对协方差之和，并以均值与交叉协方差之和为上界。在 $mu_(u,p)$ 上，递增事件正相关，并成立相应的负相关不等式。]

#example[整除命中指示变量][取 $u = lr(\{1, ..., n\})$，令 $I_r(S)$ 表示 $S$ 含有 $1, ..., n$ 中某个 $r$ 的倍数。则 $E I_r = 1 - (1-p)^(floor(n/r))$，$I_r$ 与 $I_s$ 的协方差有显式上界，加权之和的方差亦然。当 $p = 1/2$ 时，$mu_(u,p)$ 下性质的概率等于满足该性质的子集所占的比例；于是若 $g_n$ 相对依概率收敛于 $y_n$，则相对误差超过 $epsilon$ 的子集个数为 $o(2^n)$。]

设 $(B_i)_(i in s)$ 是 $iota$ 的有限子集族，$B_i subset u$ 且非空，$X(S) = sum_(i in s) bold(1)_(B_i subset S)$。记
$ mu = sum_(i in s) p^(|B_i|) , quad Delta = sum_(i != j,\ B_i inter B_j != emptyset) p^(|B_i union B_j|) , quad overline(Delta) = mu + Delta . $

#theorem[Janson–Riordan–Warnke 下尾不等式][若 $overline(Delta) > 0$，则对任意 $a >= 0$，
$ mu_(u,p)(X <= mu - a) <= exp(-a^2 / (2 overline(Delta))) ; $
取 $a = gamma mu$ 得乘法形式，而下界由 Harris–FKG 不等式给出。]

对非负实权重 $w_i$，加权和 $X_w = sum_i w_i bold(1)_(B_i subset S)$ 满足以 $mu_w$ 与 $overline(Delta)_w$ 表述的同一不等式，权取负值时结论不再成立；各坐标概率不同的非齐次乘积测度上有对应的形式。在有限指标集上，$mu_(iota,p)$ 是均匀 $m$-子集测度的二项混合，故 $|S|$ 服从二项律。子集性质称为凸的，若它是一个上闭集与一个下闭集的交；对凸性质，二项尾概率有正下界的两个参数 $p_1 <= p_2$ 所对应的测度值之间有显式比较不等式。作为应用，把 $n$ 个球独立均匀地投入有限个箱子时，单箱负载服从二项律，空箱概率不超过 $exp(-n/|B|)$，最大负载的偏差由 Chernoff 界控制。

设 $G$ 是有限顶点集 $V$ 上的简单图。临界函数定义为 $Xi_W(p) = sum_(T subset W,\ T "独立") (-(1-p))^(|T|)$，它关于 $p$ 连续，并满足递推 $Xi_(W union \{v\})(p) = Xi_W(p) - (1-p) Xi_(W without N(v))(p)$。对配置 $sigma: V -> {"Bool"}$，记 $B(sigma) = \{ v | sigma_v = "假" \}$；带符号的 Shearer 权之和为 $1$，且当 $B(sigma)$ 独立时等于 $(1-p)^(|B(sigma)|) Xi_(V without N[B(sigma)])(p)$。概率测度称为 $(G,p)$ 的 Shearer 测度，若 $G$ 是其强依赖图且每个顶点取真的概率为 $p$。临界值定义为 $p_"Sh"(G) = sup \{ p in [0,1] | exists W, Xi_W(p) <= 0 \}$，它是 $Xi_V$ 在 $[0,1]$ 中的最大根，并随诱导嵌入单调。

#theorem[Shearer 测度的存在唯一性][对有限图 $G$ 与 $p in [0,1]$，存在 $(G,p)$ 的 Shearer 测度当且仅当 $p in [p_"Sh"(G), 1]$，此时该测度唯一；它由带符号权的非负部分给出，且独立集全取假的概率为 $(1-p)^(|B|)$，全取真的概率为 $Xi_W(p)$。Shearer 最小性引理给出任意强依赖图测度下联合取真与条件取真概率的下界。]

单边图是基本例子：此时 $Xi(p) = 2p - 1$，临界值为 $1/2$。

最后考虑 $n$ 个顶点的递归树。$n$ 阶附接序列给每个 $i in \{1, ..., n-1\}$ 指定一个标号更小的父顶点，其个数为 $(n-1)!$；由它生成的图恰为递增树，即每个正顶点有唯一更小的邻点，两者一一对应。均匀随机递归树测度是乘积均匀测度在上述对应下的像，限制到前缀保持到根的距离；边 ${u, v}$（$u < v$）出现的概率为 $1/v$，较大端点互异的边事件相互独立。

#theorem[根高度的尾界][在 $n$ 个顶点的均匀随机递归树中，对 $h >= 1$，
$ P(exists v, d(0, v) >= h) <= H_(n-1)^h / h! . $
于是对任意 $delta > 0$，存在到根距离至少 $e log n + e log(e/delta)$ 的顶点的概率不超过 $delta$。]

#proof[对各顶点的父顶点按层数做一阶矩估计并取并界，再对指数矩作优化即得两个尾界。]
