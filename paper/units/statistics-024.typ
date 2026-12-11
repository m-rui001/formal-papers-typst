== 经验分布函数、保形预测与非参数估计

设 $kappa$ 为有限指标集，$x = (x_i)_(i in kappa)$ 为实值样本。把多重集 $(x_i)$ 按非增次序重排，其第 $tau$ 大元素记作 $Gamma_tau(x)$，$1 <= tau <= |kappa|$。降序顺序统计量由计数条件刻画：$c <= Gamma_tau(x)$ 当且仅当至少有 $tau$ 个指标 $i$ 满足 $c <= x_i$，严格不等式的版本类似。它关于 $tau$ 非增、关于样本逐点单调，并在重指标化下不变，$Gamma_1(x)$ 即样本最大值。按非降次序重排则得升序顺序统计量；有限样本 $r_1, dots, r_L$ 的经验 $alpha$-分位数是使至少 $ceil(L alpha)$ 个 $r_i <= z$ 的最小 $z$，因而恰为第 $ceil(L alpha)$ 阶升序顺序统计量。

#definition[经验分布函数与 Kolmogorov–Smirnov 距离][
有限样本 $x$ 的经验分布函数是阶梯函数
$ hat(F)_x (t) = |kappa|^{-1} lr(\{ i in kappa | x_i <= t \}) $。
对实直线上的两个 Borel 概率测度 $mu, nu$，令
$ D_"KS"(mu, nu) = sup_(t in bb(R)) abs(F_mu (t) - F_nu (t)) $；
由分布函数的右连续性，该上确界可在有理数上取，并且 $D_"KS"(mu, nu) = 0$ 当且仅当 $mu = nu$。
]

#theorem[Dvoretzky–Kiefer–Wolfowitz–Massart 不等式][
设 $Q$ 为实直线上的 Borel 概率测度，$(X_i)_(i in kappa)$ 相互独立且同分布于 $Q$，$n = |kappa| >= 1$。则对任意 $epsilon >= 0$，
$ bb(P)( D_"KS"(hat(P)_X, Q) > epsilon ) <= 2 exp(-2 n epsilon^2) $，
而两个单侧偏差 $sup_t (F_Q (t) - hat(F)_X (t))$ 与 $sup_t (hat(F)_X (t) - F_Q (t))$ 各自以至多 $exp(-2 n epsilon^2)$ 的概率超过 $epsilon$。
]
#proof[
把 $D_"KS"$ 写成两个单侧上确界的较大者，分别用停时乘积鞅或鞍点乘子法得到单侧界，再取并。常数 2 是最优的：$n = 1$、$Q$ 为 $[0, 1]$ 上均匀分布时，$epsilon in [1/2, 1]$ 的尾部概率恰为 $2(1 - epsilon)$。
]

由此得到置信半径 $sqrt(log(2 / delta) / (2 n))$。去掉同分布假设后，以平均边际分布替代 $Q$，在分位数网格上用 Hoeffding 不等式可得非独立同分布的窗口一致界；Glivenko–Cantelli 定理则断言两两独立同分布序列的 $D_"KS"$ 几乎必然趋于 0。只用独立性的版本给出中心化统计量的 McDiarmid 次高斯尾界。

#theorem[分裂保形预测的有限样本覆盖][
设 $Z_0, dots, Z_n$ 可交换，$s$ 为可测的非一致性得分，$hat(q)_n (alpha)$ 为校准得分 $s(Z_1), dots, s(Z_n)$ 的第 $ceil((n + 1)(1 - alpha))$ 阶升序顺序统计量，下标越界时取 $+infinity$。则预测集 $C_alpha (x) = lr(\{ y | s(x, y) <= hat(q)_n (alpha) \})$ 满足
$ bb(P)(Y_n in C_alpha (X_n)) >= 1 - alpha $；
若各得分几乎必然两两不同，则覆盖率至多为 $1 - alpha + 1/(n + 1)$。
]
#proof[
留一秩引理断言：$Z_n$ 的得分不超过校准阈值的位置至少有 $k_n (alpha)$ 个；可交换性使 $n + 1$ 个坐标对称，故检验点的秩均匀分布，由此得下界。无并列时秩恰为 $k_n (alpha)$，给出上界。
]

交换性可作多种放宽。以权 $w_i$（$0 <= w_i <= w_"test"$）构造加权经验得分测度并取其 $(1 - alpha)$-分位数，在独立得分下覆盖率至少为 $1 - alpha - 2 sum_i w_i d_"TV"(P_(S_i), P_(S_n))$，校准与检验坐标可交换时退化为 $1 - alpha$。按分组函数取组内分位数即得 Mondrian 保形预测，它在每个具有正概率的组内给出条件覆盖。多分类问题中常用自适应预测集得分 $s_"APS"(p, pi, y) = sum_(i <= pi^(-1)(y)) p_(pi(i))$，其中 $pi$ 把各类概率按非增次序排列；其在前 $k$ 个类别上的最大值等于相应前缀和，因而与并列的处理方式无关。

#theorem[Parzen–Rosenblatt 估计的偏差与逐点速率][
设 $K$ 为概率密度核，$hat(f)_(K, h)(t) = n^(-1) sum_(i=1)^n h^(-1) K((t - X_i) / h)$。若密度 $f$ 满足 $0 <= f <= M$ 且 $abs(f(y) - f(t)) <= L abs(y - t)^beta$，$0 < beta <= 1$，则偏差为 $O(h^beta)$；若 $f$ 可微、$K$ 为二阶核且导数满足 $alpha$-Hölder 条件，则偏差为 $O(h^(1 + alpha))$。在第一种情形取 $h = c n^(-1 / (2 beta + 1))$，逐点均方误差达到 $O(n^(-2 beta / (2 beta + 1)))$。
]
#proof[
作变量替换并用 Hölder 条件控制被积函数即得偏差界，二阶核消去一阶项。方差由有限样本的精确公式给出，偏差与方差平衡即得所述带宽与速率。
]

#theorem[两假设与多假设极小极大下界][
设 $P_0, P_1$ 为概率测度，目标 $theta_0, theta_1$ 满足 $2 s <= d(theta_0, theta_1)$。则任意估计量的最大错误概率至少为 $(1 - d_"TV"(P_0, P_1)) / 2$，因而不小于 $(1 - sqrt(op("KL")(P_1 | P_0) / 2)) / 2$ 与 $exp(-op("KL")(P_1 | P_0)) / 2$ 中的较大者。更一般地，若有 $N$ 个备择测度，其相对于 $P_0$ 的似然比 $Z_j$ 非负且 $integral (N^(-1) sum_j Z_j)^2 dif P_0 <= c$，则对任意 $r >= 1$ 的 $L^r$ 风险存在正的下界，其常数因子为 $eta(c) = (1 - sqrt((c - 1) / (c + 3))) / 2$。
]
#proof[
按估计量离哪个目标更近把样本空间分成两个可测事件，再用 Pinsker 与 Bretagnolle–Huber 不等式；多假设情形对平均似然比作二阶矩估计。KL 散度对有限乘积可加，故 $n$ 个独立同分布样本给出 $N^(-1/2)$ 量级的下界。
]

其余主题在同一框架下给出补充结果。局部多项式估计在等距设计与矩形核下具有一致偏差界，其权满足归一化、矩消去与 $l^1$ 界。中位数之均值估计在块均值独立的条件下具有指数集中不等式，在重尾块均值下仍可积。样本高阶中心矩满足 Pearson 型不等式 $gamma_1^2 - 2 <= gamma_2$。有界凹函数类在 $L_2([0, 1])$ 中的熵由内部 Lipschitz 界与二进帐篷量化控制。距离到测度与 $p$ 近邻半径在伪度量空间上给出 1-Lipschitz 的稳健距离。
