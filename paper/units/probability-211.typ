== 风险包络、对偶理论与鲁棒马尔可夫决策过程

设 $iota$ 为有限集合，$Delta_iota$ 为其上概率分布构成的单纯形。风险包络理论从一个取值于扩充实数的函数 $g : (iota -> bb(R)) -> overline(bb(R))$ 出发，由它同时生成一个概率分布的模糊集与一个最坏情形风险度量。

#definition[风险包络生成元][
称 $g$ 为凸风险包络生成元，如果它是真函数，其实上图 $lr(\{ (p, t) | g(p) <= t \})$ 为凸集，它下半连续，并且存在概率分布 $p$ 使 $g(p) < 0$。其生成的模糊集为
$ Q(g) = lr(\{ q in Delta_iota | g(q) <= 0 \}) , $
相应的风险度量为
$ rho_g (eta) = sup_(q in Q(g)) sum_(i in iota) q_i eta_i . $
]

#theorem[风险包络的基本性质][
若 $g$ 为凸风险包络生成元，则 $Q(g)$ 为凸集，上确界 $rho_g(eta)$ 由某个 $q in Q(g)$ 取到，并且 $rho_g$ 是相干风险度量：它单调、平移不变、正齐次且次可加。若 $g$ 在所有概率分布上取有限值，则 $Q(g)$ 中存在严格正的分布。
]
#proof[凸性由上图的凸性直接得到；上确界的取到依赖单纯形的紧性与 $g$ 的下半连续性；相干性各条都是取上确界的直接后果。]

若 $delta mapsto g_delta (q)$ 对每个概率分布 $q$ 严格递减，则模糊集随 $delta$ 扩大，$rho_(g_delta)(eta)$ 关于 $delta$ 单调。两个极端情形是：$Q(g) = lr(\{ q_0 \})$ 时 $rho_g$ 退化为线性期望 $sum_i q_(0,i) eta_i$；$Q(g) = Delta_iota$ 时退化为坐标最大值 $op("max")_i eta_i$，此时 $rho_g(eta) <= c$ 当且仅当每个 $eta_i <= c$。

对偶理论以 $chevron.l x, y chevron.r = sum_i x_i y_i$ 作配对。记 $g^star$ 为 $g$ 的 Legendre–Fenchel 共轭，$tilde(P)_f (w, lambda)$ 为 $f$ 的闭透视函数，它在 $lambda > 0$ 时由透视函数给出，在 $lambda = 0$ 时由衰退函数给出。

#theorem[Fenchel–perspective 强对偶][
对任意凸风险包络生成元 $g$ 与 $eta : iota -> bb(R)$，有 $(g^star)^star = g$，并且
$ rho_g(eta) = inf_(lambda > 0) sup_(q in Delta_iota) lr(( chevron.l q, eta chevron.r - lambda g(q) )) = inf_(lambda >= 0) tilde(P)_(g^star) (eta, lambda) . $
若 $g$ 在某个概率分布的邻域上有界，或 $g$ 的有效定义域含于 $Delta_iota$，则下确界可以取到。
]
#proof[弱对偶由共轭不等式与透视函数的定义给出。反向不等式对二元扰动集作 Lagrange 乘子分离，再用 Fenchel–Moreau 定理把 $g$ 换成其双共轭。]

三个典型生成元都可以用上述对偶写出显式表达。固定严格正分布 $p$。条件风险价值由 $g^("CVaR")_alpha (q) = (1 - alpha) op("max")_i (q_i / p_i) - 1$ 生成，其模糊集与范数对称形式 $op("max")_i abs(q_i) / p_i <= (1 - alpha)^(-1)$ 生成的模糊集相同，并满足 Rockafellar–Uryasev 型下确界公式。熵风险价值由 $g^("EVaR")_alpha (q) = sum_i q_i op("log")(q_i / p_i) + op("log")(1 - alpha)$ 生成，它在单纯形外取 $+infinity$，并且
$ rho_(g^("EVaR")_alpha) (eta) = inf_(lambda > 0) lambda op("log") lr(( (1 - alpha)^(-1) sum_i p_i op("exp")(eta_i / lambda) )) . $
全变差生成元 $g^("TV")_delta (q) = 1/2 sum_i abs(q_i - p_i) - delta$ 生成的模糊集是半径 $delta$ 的全变差球，其风险度量可分解为条件风险价值与最坏情形风险的凸组合。

#definition[鲁棒马尔可夫决策过程的不确定集][
设状态空间 $S$ 与动作空间 $A$ 有限。平稳随机策略是映射 $pi : S -> A -> bb(R)$，使每个 $pi(s)$ 为概率分布；转移核是 $P : S -> A -> S -> bb(R)$，使每个 $P(s,a)$ 为概率分布。不确定集 $cal(P)$ 是转移核的集合。其 $(s,a)$-矩形扩张是各切片 $lr(\{ P(s,a) | P in cal(P) \})$ 的直积，$s$-矩形扩张是各状态切片 $lr(\{ P(s) | P in cal(P) \})$ 的直积；$r$-矩形与广义矩形不确定集则由有限个因子集与因子权重生成。
]

给定报酬 $r$ 与折扣因子 $gamma in [0,1)$，名义策略 Bellman 算子为
$ (T^pi_P v)(s) = sum_a pi(s,a) sum_(s') P(s,a,s') lr(( r(s,a,s') + gamma v(s') )) . $
鲁棒 $s$-矩形算子对 $P in cal(P)$ 取下确界，$(s,a)$-矩形算子先对每个 $(s,a)$ 取下确界再按策略加权，最优算子再对策略取上确界。

#theorem[压缩性与平稳最优性][
设 $cal(P)$ 非空且 $s$-矩形。则鲁棒 Bellman 算子在 $S -> bb(R)$ 上是压缩系数为 $gamma$ 的压缩映射，其不动点分别给出策略值 $u^pi$ 与最优值 $u^*$。对每个初始分布 $mu$ 有
$ sum_s mu(s) u^pi(s) = inf_(P in cal(P)) sum_s mu(s) v^(pi,P)(s) , $
其中 $v^(pi,P)$ 为名义值函数；并且存在与 $mu$ 无关的最优平稳策略。
]
#proof[压缩性对下确界与上确界封闭，故由 Banach 不动点定理得到唯一不动点，名义值函数另有 Neumann 级数表示；最优策略由逐状态取最大值得到。]

#theorem[动态规划相容性与矩形性][
设 $cal(P)$ 非空、紧且凸。强 $s$-动态规划相容性、值可行性条件与强 $s$-同时可解性三者等价，并且等价于 $cal(P)$ 为 $s$-矩形；这里强 $s$-同时可解性是指对任意张量 $V$，存在 $P in cal(P)$ 在所有状态上同时极小化 $sum_a sum_(s') P(s,a,s') V(s,a,s')$。$(s,a)$ 情形有相应的等价。
]

于是在弱 $s$-相容性、紧性与凸性下，历史依赖策略与历史依赖对手所给出的四个极小极大值都等于 $sum_s mu(s) u^*(s)$，且存在与 $mu$ 无关的最优平稳策略；弱 $(s,a)$-相容性下该策略可取为确定性的。这些条件不可减弱：非凸的五点不确定集可以满足两种强同时可解性却不是矩形集；三点状态空间上存在紧凸核集，违反弱 $s$-同时可解性并具有严格的对偶间隙。
