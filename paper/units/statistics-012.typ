== 估计量、统计泛函与散度的若干结构

设 $iota$ 为有限指标集，$X$ 为可测空间。有限样本 $x : iota -> X$ 的经验测度是归一化的点质量之和
$ hat(mu)_x = (abs(iota))^{-1} sum_(i in iota) delta_(x_i) $。
它在可测集上取经验频率，对它的积分化为样本平均，并在可测映射下推移、对指标重排不变。同分布样本的经验频率与经验积分均无偏；两两独立时，二者的协方差与方差有精确的有限样本表达式。

#proposition[样本均值与样本方差][设 $E$ 为实内积空间，$bar(x) = (abs(iota))^{-1} sum_(i in iota) x_i$。则对任意 $c in E$ 有
$ sum_(i in iota) norm(x_i - c)^2 = sum_(i in iota) norm(x_i - bar(x))^2 + abs(iota) norm(bar(x) - c)^2 $，
故样本均值是平方距离和的唯一极小点。对两两独立同分布的平方可积样本，Bessel 修正的样本方差与样本协方差矩阵无偏；未修正的样本协方差矩阵半正定，其二次型等于样本在相应方向上投影的方差。]

对 $k >= 2$，Heffernan 的 $k$ 次中心矩核 $psi_k : bb(R)^k -> bb(R)$ 是对称的 $k$ 次 $U$-统计量核，且 $psi_2(x_0, x_1) = (x_0 - x_1)^2 / 2$。它在平移下不变、在伸缩下 $k$ 次齐次，并且处处连续可微，偏导数满足递推式
$ partial_(x_j) psi_(k+1)(x) = product_(m != j) (x_j - x_m) - psi_k(x_(-j)) $，
由此得到相应的 Euler 齐次恒等式。

#theorem[Heffernan 无偏性][若 $mu$ 为 $bb(R)$ 上的概率测度且 $k$ 次矩有限，则 $psi_k$ 关于乘积测度 $mu^(times.o k)$ 的期望等于 $mu$ 的 $k$ 阶中心矩；因而以它为核的经验 $U$-统计量是中心矩的无偏估计。]

在闭盒子 $lr([a, b])^k$ 上，$psi_k$ 有精确界
$ -binom(k, m_k)^{-1} (b - a)^k <= psi_k(x) <= (b - a)^k / k $，其中 $m_k = (3 + (-1)^k) / 2$。
两端在只取两个值的样本点上取到；在端点固定且严格递增的 $k$ 元组上（$k >= 3$），像集恰为相应的开区间。

设 $cal(F)$ 为实值概率密度族，$T$ 为集合值泛函。评分函数 $s$ 对 $T$ 严格一致，是指对每个 $f in cal(F)$，$t in T(f)$ 恰好使 $y mapsto s(t, y) f(y)$ 的积分最小；存在这样的 $s$ 时称 $T$ 可激发。类似地，严格识别函数 $v$ 满足 $integral v(x, y) f(y) dif y = 0$ 当且仅当 $x in T(f)$，存在时称 $T$ 可识别。

#proposition[Osband 原理][若 $v$ 严格识别 $T$，且 $f_1$、$f_2$ 与凸组合 $c f_1 + (1 - c) f_2$ 均属于 $cal(F)$，则 $T(f_1) inter T(f_2) subset T(c f_1 + (1 - c) f_2)$；对严格一致的评分函数有同样的包含关系，并且当 $0 < c < 1$、交集非空时取等号。]

只有一个局部极大点的函数称为严格单峰。连续严格单峰概率密度处处为正，众数集是单点，并在峰值点两侧分别严格递增与严格递减。

对 $beta >= 0$，标量密度幂散度在 $beta > 0$ 时由
$ d_beta(u, v) = v^(1 + beta) - (1 + 1 / beta) u v^beta + u^(1 + beta) / beta $
给出，在 $beta = 0$ 时取 $u log(u / v) - u + v$。它是由 $t mapsto t^(1 + beta) / beta$ 生成的 Bregman 散度，$beta = 1$ 时化为 $(u - v)^2$，并在 $beta arrow.b 0$ 时右连续地回到 Kullback–Leibler 散度的被积函数。

#theorem[密度幂散度的定性性质][在 $u >= 0$、$v > 0$ 上，$d_beta(u, v) >= 0$，且取零当且仅当 $u = v$；对固定的 $u > 0$，$v mapsto d_beta(u, v)$ 在 $(0, u]$ 上严格递减、在 $[u, infinity)$ 上严格递增。有限离散情形为逐坐标求和，在概率单纯形上 $beta = 0$ 时即 Kullback–Leibler 散度，并同样非负且严格定性。]

设参数族由关于控制测度 $nu$ 的密度 $p(theta, x)$ 给出，得分向量是 $log p(theta, x)$ 关于参数各坐标的方向导数。在相应的可微性与可积性假设下，得分向量均值为零，Fisher 信息矩阵由得分向量给出；由此得到无偏估计量协方差矩阵的 Cramér–Rao 型下界，以及带先验时 Bayes 风险的 van Trees 型下界。

设 $pi$ 为参数空间 $Theta$ 上的先验概率测度，$P$ 为取值于数据空间的 Markov 核。联合模型测度是 $pi times.o P$ 经坐标交换的像，数据边缘测度是 $P$ 对 $pi$ 的积分。沿两个坐标投影，可把参数侧与数据侧的平方可积函数等距嵌入联合的平方可积空间；取伴随便得到一对互为对偶的算子。

#theorem[无偏性与 Bayes 估计的对偶][无偏性算子 $E$ 把估计量 $U$ 映为参数函数 $theta mapsto integral U(x) dif P(theta)$，在非空的标准 Borel 参数空间上，Bayes 算子 $B$ 把被估量 $gamma$ 映为后验期望 $x mapsto integral gamma(theta) dif (P^dagger pi)(x)$，二者互为 Hilbert 伴随：
$ lr(chevron.l gamma, E U chevron.r) = lr(chevron.l B gamma, U chevron.r) $。
$E$ 的值域的闭包与 $B$ 的核互为正交补，反之亦然；因而两个空间分别沿值域闭包与对方的核有唯一正交分解，且一个算子的值域闭当且仅当另一个的值域闭。]

在联合空间中，二次 Bayes 风险围绕 $E U$ 满足勾股分解；从 $gamma$ 中去掉属于 $op("ker") B$ 的非零分量不改变 $B gamma$，却严格降低风险，风险为零当且仅当二者几乎处处相等。在支配模型中，两个算子都由密度公式给出，后验密度是 $p(theta, x) pi_d(theta)$ 与边缘密度 $integral p(theta, x) pi_d(theta) dif nu$ 之商。对 $n$ 个条件独立同分布样本，无偏估计量的平均仍无偏，Bayes 风险精确地按 $1/n$ 衰减；若被估量有平方可积无偏估计，则最优 Bayes 风险趋于零，样本平均与 $n$ 样本 Bayes 估计在平方可积意义下渐近一致。闭值域假设不可省：在 $bb(N) times bb(N)$ 上取几何先验与稀疏原子核，两个算子的值域都稠密而不闭。

最后，有限字典缩放量化器是形如 $Q x = alpha(x) beta(x)$ 的映射，其中 $beta$ 的值域含于某个有限集；若存在 $delta > 0$ 使 $norm(x - Q x) <= (1 - delta) norm(x)$，则称它是线性压缩的。$bb(R)^d$ 上按坐标取三值的量化器 $Q x = norm(x)_infinity sigma(x)$ 以 $lr(\{ -1, 0, 1 \})^d$ 为字典，并以 $delta = 1 - sqrt(1 - 1 / d)$ 线性压缩。自适应矩方法的调度取步长 $alpha_t = alpha / sqrt(t)$、二阶矩参数 $theta_t = 1 - theta / t$，比值 $alpha_t / sqrt(1 - theta_t)$ 与 $t$ 无关；设 $N$ 为使 $theta_j < theta'$ 成立的最大指标，则 $j > N$ 时 $theta_j >= theta'$，且乘积 $product_(j = i + 1)^t theta_j$ 有形如 $C_1 theta'^(t - i)$ 的下界。常数视界调度是同一框架的特例。
