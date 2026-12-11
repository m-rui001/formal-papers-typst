== 保序回归与线性模型的最小二乘理论

设 $iota$ 为有限指标集，$X$ 为带偏序的集合，$x : iota -> X$ 为指标映射。函数 $f : iota -> bb(R)$ 称为关于 $x$ 反序，若 $x_i <= x_j$ 蕴含 $f_j <= f_i$；保序函数则满足相反的不等式。

#definition[序锥与加权最小二乘估计][
给定严格正权重 $w : iota -> bb(R)$ 与响应 $z : iota -> bb(R)$，加权平方损失为 $cal(L)(w, z, f) = sum_j w_j (z_j - f_j)^2$。反序锥 $cal(A)_x$ 由全体反序函数组成。反序最小二乘估计 $hat(f)$ 是该损失在 $cal(A)_x$ 上的唯一极小元，等价地是 $z$ 在 $cal(A)_x$ 上的加权 $L^2$ 投影；保序最小二乘估计由 $z$ 与 $-z$ 的符号对偶给出。
]

记 $cal(U)_x(j)$ 为含 $j$ 的诱导上集族，$cal(L)_x(j)$ 为含 $j$ 的诱导下集族，$W(S) = sum_(i in S) w_i$，$bar(z)_S = (sum_(i in S) w_i z_i) / W(S)$，$L_xi = lr(\{ i | hat(f)_i = xi \})$。

#theorem[水平集校准与极小极大表示][
对每个水平 $xi$ 有 $bar(z)_(L_xi) = xi$，且对每个 $j$ 有
$ hat(f)_j = max_(U in cal(U)_x(j)) min_(L in cal(L)_x(j)) bar(z)_(U inter L) $ .
]
#proof[投影的变分不等式给出残差与锥的极锥的内积非正；把它限制在水平集上即得加权平均等于水平值，再对上集与下集取极值便得到极小极大公式。]

残差满足 $sum_j w_j (z_j - hat(f)_j) phi(hat(f)_j) = 0$，其中 $phi$ 为任意实函数；估计量关于 $z$ 逐点单调，并在 $L^infinity$ 范数下非扩张。在线性序 $iota = lr(\{0, dots, m - 1\})$ 上，极小极大公式具体化为相邻违背者池化算法：自左向右扫描单点块，一旦相邻块均值违反单调性便合并为以加权平均为均值的块。由此得到的分块唯一，即任何给出同一估计且块均值严格递减的连续分块都与它相同，其取值恰为反序最小二乘估计；若估计在某个有序区间分划的每一块上为常数，则它等于块均值的加权反序回归的展开。保序情形由符号对偶得到。

#theorem[Bregman 散度的最优性][
设 $s subset bb(R)$ 为凸集，$phi$ 在 $s$ 上凸且可微，且 $z_j in s$。对任意取值于 $s$ 的保序函数 $g$，
$ sum_j w_j lr(( phi(z_j) - phi(hat(f)_j) - phi'(hat(f)_j) (z_j - hat(f)_j) )) <= sum_j w_j lr(( phi(z_j) - phi(g_j) - phi'(g_j) (z_j - g_j) )) $ .
若 $phi$ 严格凸，则等号成立当且仅当 $g$ 就是保序最小二乘估计。
]
#proof[由极锥变分不等式，对每个 $j$ 取 $phi'(hat(f)_j)$ 方向的分量作比较，再按权重求和。]

取 $phi(u) = u^2$ 回到平方损失，取 $phi(u) = -log u$ 则得到 QLIKE 损失；凸性假设不可去掉。

线性模型部分在有限维内积空间中展开。

#definition[设计矩阵与最小二乘估计][
设 $X in bb(R)^(iota times kappa)$，$y in bb(R)^iota$。Gram 矩阵 $G(X) = X^top X$，残差平方和 $cal(L)(X, y; beta) = sum_i (y_i - (X beta)_i)^2$，估计量 $hat(beta) = G(X)^(-1) X^top y$，残差 $hat(e) = y - X hat(beta)$，帽子矩阵 $H(X) = X G(X)^(-1) X^top$。
]

#theorem[正规方程与投影结构][
若 $G(X)$ 可逆，则 $hat(beta)$ 是 $cal(L)(X, y; beta)$ 关于 $beta$ 的唯一全局极小元，且 $G(X) hat(beta) = X^top y$，$X^top hat(e) = 0$；对任意 $beta$ 有
$ cal(L)(X, y; beta) = cal(L)(X, y; hat(beta)) + norm(X(beta - hat(beta)))^2 $ .
矩阵 $H(X)$ 是到 $X$ 的列空间的正交投影，$norm(y)^2 = norm(X hat(beta))^2 + cal(L)(X, y; hat(beta))$。把 $top$ 换成共轭转置、把 $bb(R)$ 换成 $bb(C)$ 后结论不变。
]
#proof[把目标函数在 $hat(beta)$ 处展开，交叉项由正规方程消去；唯一性来自 $G(X)$ 的正定性。]

Gram 矩阵对称半正定，其核与 $X$ 的核相同，可逆当且仅当 $X$ 列满秩；最小残差能量等于 $norm((I - H(X)) y)^2$，并随列空间的扩大单调不增。

#theorem[分块回归的 Frisch--Waugh--Lovell 定理][
设 $lr([X_0, X_1])$ 列满秩，$M(X_1) = I - H(X_1)$。则
$ hat(beta)_0 = (X_0^top M(X_1) X_0)^(-1) X_0^top M(X_1) y $ ，
全模型残差等于 $M(X_1) y$ 对 $M(X_1) X_0$ 回归的残差，$G(lr([X_0, X_1]))^(-1)$ 的左上块为 $(X_0^top M(X_1) X_0)^(-1)$。
]
#proof[对分块正规方程左乘 $M(X_1)$，消去 $X_1$ 的系数即得；残差恒等式与 Schur 补恒等式由同一次消元给出。]

若两块正交，则加入 $X_1$ 不改变 $X_0$ 的系数，部分正交条件可推广到三块。固定截距的回归归结为对 $y - a$ 的普通最小二乘，但此时残差之和不必为零；一元回归给出斜率 $op("Cov")_n(x, y) / op("Var")_n(x)$ 与 $R^2 = rho^2$。部分 $R^2$ 对列的包含单调。

#proposition[广义 Mallows 准则的无偏性][
设 $Y$ 与 $tilde(Y)$ 独立，均值 $mu$、协方差 $sigma^2 I$。对任意权矩阵 $M$ 与线性估计矩阵 $B$，记 $norm(z)_M^2 = z^top M z$，则
$ C_p(M, B, hat(sigma)^2; Y) = norm(B Y - Y)_M^2 + hat(sigma)^2 op("tr")(M(B + B^top)) $
是样本外预测风险 $bb(E)[norm(tilde(Y) - B Y)_M^2]$ 的无偏估计，只要 $hat(sigma)^2$ 可积且无偏。
]

协方差为正定矩阵 $Omega$ 时，广义最小二乘估计无偏，并在一切线性无偏估计中协方差最小；线性约束 $R beta = r$ 下的解有闭式，其残差平方和超出无约束的部分恰为 Wald 统计量，相应的 $F$ 统计量在正态模型下服从 Fisher--Snedecor 分布。杠杆值 $h_i = H(X)_(i i)$ 满足 $0 <= h_i <= 1$ 且 $sum_i h_i = |kappa|$；异方差稳健的三明治协方差 $(X^top X)^(-1) M^((m)) (X^top X)^(-1)$，其中 $M^((m))_(a b) = sum_i (1 - h_i)^(-m) hat(e)_i^2 X_(i a) X_(i b)$，对称半正定，且对角元随 $m$ 不减。对簇抽样序列，经验 Gram 矩阵依元素收敛到可逆矩阵且扰动与设计正交时，合并最小二乘估计几乎必然并依概率收敛到真值；秩亏重参数化下可识别的线性泛函仍然一致。给定控制变量对 $d$ 与 $y$ 的决定系数上界，$d$ 的系数在一切控制变量子集上的取值落入一个由有理包络给出的闭区间，且端点可达。

在正态线性模型 $Y = mu + sigma U$ 中，嵌套子空间上的投影平方比服从 Fisher--Snedecor 分布，残差方向服从正交补上的均匀球面分布并与充分统计量独立，投影差的线性二次型有 Chernoff 型指数尾界。标准高斯向量夹角余弦的平方服从 Beta 分布，由此得到球冠概率的上下界与子空间能量比的尾界。学生 $t$ 临界值与正态临界值关于显著性水平严格递减，并随自由度趋于无穷收敛到正态临界值。有效自由度 $op("df")(g) = sigma^(-2) sum_i op("Cov")(Y_i, g_i(Y))$ 对最小二乘拟合算子等于预测变量的个数。
