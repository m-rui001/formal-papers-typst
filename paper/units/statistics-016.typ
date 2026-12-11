== 拟合优度、概率评分与层次聚类

设 $iota$ 为有限指标集，$s subset iota$ 为有限样本。实值轨道 $y : iota -> bb(R)$ 的样本均值记为 $overline(y)$。

#definition[拟合优度与概率评分][
  对预测轨道 $hat(y)$ 与参考轨道 $y$，残差平方和与总平方和分别为
  $ "RSS"(hat(y), y) = sum_(t in iota) (hat(y)_t - y_t)^2, quad "TSS"(y) = sum_(t in iota) (y_t - overline(y))^2, $
  方差解释率定义为 $ "VAF"(hat(y), y) = 1 - "RSS"(hat(y), y) / "TSS"(y) $，向量值与矩阵值轨道的相应指标逐分量、逐元素取值。对样本 $s$ 上的结果 $y$ 与概率预报 $p$，Brier 分数为 $ "BS"_s(y, p) = frac(1, abs(s)) sum_(i in s) (y_i - p_i)^2 $；对实数集合 $u$ 与观测 $y$，集合 CRPS 为
  $ "CRPS"_s(u, y) = frac(1, abs(s)) sum_(i in s) abs(u_i - y) - frac(1, 2 abs(s)^2) sum_(i in s) sum_(j in s) abs(u_i - u_j), $
  赋范空间上的能量分数把其中的绝对值换成范数。
]

以非负权重对两个评分块加权并按 $ell_1$ 范数归一化，得到复合 VAF 目标；去掉权重的非负性后它可以严格超过 $1$。相对参数误差有直接形式 $abs(1 - hat(theta) / theta)$ 及其尺度归一化变体。

#theorem[Brier 分数的分解与严格恰当性][
  设 $q$ 为真实成功概率、$p$ 为预报概率，则 $ q (1 - p)^2 + (1 - q) p^2 = q (1 - q) + (p - q)^2 $。对带非负权重 $mu$ 的有限样本，加权期望分数分解为不可约的 Bernoulli 不确定度 $sum_(i in s) mu_i q_i (1 - q_i)$ 与加权校准惩罚 $sum_(i in s) mu_i (p_i - q_i)^2$ 之和；因此如实预报使期望分数最小，等号成立当且仅当在每个正权重点上有 $p_i = q_i$。
]
#proof[展开平方并逐项比较即得分解；各平方项非负给出极小性，等号情形由平方项为零读出。]

当结果与预报都取值于 $[0, 1]$ 时，样本 Brier 分数不超过 $1$，且为零当且仅当两者逐点一致；以 $1/2$ 为阈值的分类准确率满足 $1 - 4 "BS"_s(y, p) <= "Acc"$。成对比较中，正逆序选择的一致率为 $1$ 当且仅当逐对一致；顺序不变的选择恰有一半次序选中第一选项，若正逆序选择概率之和为 $1 + 2 delta$，则期望选择率为 $1/2 + delta$。

#theorem[CRPS 的积分表示与恰当性][
  对可积的概率测度 $mu$ 与实数 $y$，
  $ "CRPS"(mu, y) = integral_(bb(R)) (F_mu(x) - bb(1)_(x >= y))^2 dif x = bb(E)_mu [abs(X - y)] - frac(1, 2) bb(E)_(mu times.o mu) [abs(X_1 - X_2)], $
  且该值为零当且仅当 $mu = delta_y$。对两个可积概率测度 $mu, nu$，有
  $ bb(E)_nu ["CRPS"(mu, Y) - "CRPS"(nu, Y)] = integral_(bb(R)) (F_mu(x) - F_nu(x))^2 dif x, $
  故真实分布使平均分数最小，等号成立当且仅当 $mu = nu$。
]
#proof[积分表示由分布函数的分层积分恒等式在上下两尾分别展开得到；零点刻画与严格恰当性则由被积函数平方的非负性推出。]

集合 CRPS 不超过平均绝对误差，等号当且仅当成员全相同；它为零当且仅当所有成员都等于观测值。预测区间加宽时经验覆盖率单调不减，覆盖率与名义水平之差的均方误差正是以名义水平为结果的 Brier 分数。能量分数在一维实直线上与 CRPS 重合，在一般赋范空间上介于 $frac(1, abs(s)^2) sum_(i in s) norm(x - u_i)$ 与平均范数误差之间。经验平方能量距离等于两个集合平均能量分数之差的两倍；欧氏范数是条件负定的，故该距离非负，且为零当且仅当两者的经验分布相同。

#proposition[正交标架对齐与 Khmaladze 变换][
  设 $H$ 为实内积空间。等长向量 $u, v$ 所确定的、关于 $bb(R)(u - v)$ 的正交补的反射是线性等距同构并把 $u$ 送到 $v$；对相异单位向量有
  $ R_(u, v) x = x - frac(lr(chevron.l u - v, x chevron.r), 1 - lr(chevron.l u, v chevron.r)) (u - v). $
  递归复合反射得到的 $W_(b, c)$ 把一组标准正交 $p$ 元组 $c$ 逐项送到另一组 $b$，并保持与两者正交的向量不动，正交残差算子在它之下交织。若概率测度 $F$ 与 $G$ 互为绝对连续，则 $phi mapsto sqrt(frac(d F, d G)) phi$ 是 $L^2(F)$ 到 $L^2(G)$ 的线性等距同构；把它与互换根似然元和常数函数的反射复合，再接上标架对齐，即得 Khmaladze-2 变换，它在零均值子空间上诱导线性等距同构并可搬运任意 Hilbert 基。
]
#proof[反射把 $u - v$ 变为 $v - u$ 并在正交补上恒等；递归中每一步只改变当前方向而保持已对齐的向量。测度论部分由 Radon–Nikodym 导数平方根的等距性与反射的保范性得到。]

#theorem[完全连接层次聚类][
  设 $d$ 为对称相异度，$t$ 为良构的二元层次树，其每个合并节点的高度等于左右子树叶集之间的完全连接距离。则阈值 $h$ 处的切割给出叶集的一个聚类划分，切割随 $h$ 增大而加细，且当 $h >= 0$ 时每个切割簇的直径不超过 $h$。共形距离 $u_t(x, y)$，即分离 $x$ 与 $y$ 的最低合并节点的高度，满足超度量不等式
  $ u_t(x, z) <= max(u_t(x, y), u_t(y, z)), $
  且 $u_t(x, y) <= h$ 当且仅当 $x$ 与 $y$ 落在同一切割簇中。
]
#proof[切割的划分性质与加细性对树作归纳即可；直径界与超度量不等式由合并高度的单调性与完全连接距离的取大结构得到。]

完全连接距离满足递推 $D(A union B, C) = max(D(A, C), D(B, C))$，且不超过逐对距离之和；有限簇族中总存在使 $D$ 最小的不同簇对，故贪心合并总是可行的。

#theorem[岭惩罚逻辑回归][
  设 $E$ 为实内积空间，$sigma(t) = 1 / (1 + e^(-t))$。Bernoulli 负对数似然 $ell(y, eta) = -y eta + log(1 + e^eta)$ 关于 $eta$ 严格凸，其导数为 $sigma(eta) - y$，二阶导为 $sigma(eta)(1 - sigma(eta)) > 0$；当 $y in (0, 1)$ 时其唯一极小点为 $log(y / (1 - y))$。对有限样本与协变量 $a_i in E$，岭惩罚经验风险
  $ L(theta) = sum_(i in s) ell(y_i, lr(chevron.l a_i, theta chevron.r)) + frac(rho, 2) norm(theta)^2 $
  在 $rho > 0$ 时是 $rho$-强凸的，其梯度为 $sum_(i in s) (sigma(lr(chevron.l a_i, theta chevron.r)) - y_i) a_i + rho theta$，梯度映射是 $(frac(1, 4) sum_(i in s) norm(a_i)^2 + abs(rho))$-Lipschitz 的；故它在非空紧凸集上有唯一极小点，在 Hilbert 空间中无约束极小点唯一且由梯度为零刻画。
]
#proof[严格凸性由二阶导恒正得到，与仿射映射复合保持凸性，再加二次项即得强凸性；梯度公式直接求导，Lipschitz 界来自 $sigma$ 的 $1/4$-Lipschitz 性。条件 $rho > 0$ 是尖锐的，取零时在单位盒上即可出现多个极小点。]

配对二元预测中，两种不一致情形计数之差等于经验分类准确率之差乘以样本量。精确 McNemar 检验的双侧 $p$ 值为 $min(1, 2 bb(P)(X <= min(b, c)))$，其中 $X$ 服从参数为 $b + c$ 与 $1/2$ 的二项分布；它等于 $1$ 当且仅当 $abs(b - c) <= 1$。对观测计数 $N_i$、样本量 $n$ 与原假设概率 $p_i$，Pearson 统计量 $X^2 = sum_i frac((N_i - n p_i)^2, n p_i)$ 等于经验分类测度相对于原假设分布的卡方散度。
