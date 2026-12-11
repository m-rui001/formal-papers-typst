== 最优传输的离散结构与经验逼近

设 $X$ 为度量空间，记 $cal(P)_"fin"(X)$ 为 $X$ 上有限支撑概率测度的全体。对 $0 < p < infinity$，概率测度 $mu$ 与 $nu$ 的 $p$-Wasserstein 距离是在所有耦合上取的下确界
$ W_p(mu, nu) = inf_pi (integral_(X times X) d(x, y)^p dif pi)^(1/p) $。
若 $mu = sum_i w_i delta_(x_i)$ 而 $nu = sum_j v_j delta_(y_j)$，则耦合可以用矩阵刻画。

#definition[离散耦合][设 $w = (w_i)_(i in I)$ 与 $v = (v_j)_(j in J)$ 是有限指标集上的权向量，即各分量非负且总和为 $1$。非负矩阵 $W = (W_(i j))$ 称为 $w$ 与 $v$ 的 #emph[离散耦合]，若对每个 $i$ 有 $sum_j W_(i j) = w_i$，对每个 $j$ 有 $sum_i W_(i j) = v_j$。]

每个这样的矩阵给出耦合 $sum_(i, j) W_(i j) delta_((x_i, y_j))$，反之有限支撑测度之间的任何耦合都由某个离散耦合矩阵实现。这类矩阵构成传输多面体，它在有限维空间中紧，所以 $W_p^p$ 的下确界总由某个离散耦合达到。

把总质量为零的有限支撑符号测度记作 $cal(F)_0(X)$，并赋予 Arens–Eells 范数 $norm(eta) = sup_f abs(integral f dif eta)$，其中 $f$ 取遍 $X$ 上所有 $1$-Lipschitz 函数。

#theorem[有限支撑的 Kantorovich–Rubinstein 对偶][设 $mu, nu in cal(P)_"fin"(X)$。则 $W_1(mu, nu) = norm(mu - nu)$。特别地，固定基点 $x_0$ 后，把 $mu$ 送到 $mu - delta_(x_0)$ 的映射是到 $cal(F)_0(X)$ 的等距嵌入，其像为凸集。]

#proof[任一耦合与任一 $1$-Lipschitz 函数给出 $norm(mu - nu) <= W_1(mu, nu)$；反向不等式在有限支撑上对逐点 Lipschitz 延拓取极值即得。]

在实赋范空间上，线性期望 $sum_x mu(x) x$ 是关于 $W_1$ 的 $1$-Lipschitz 重心。

对 $N$ 个点 $x_1, dots, x_N in X$，其经验测度为 $frac(1, N) sum_(i=1)^N delta_(x_i)$。

#lemma[Birkhoff–von Neumann 经验匹配][设 $N >= 1$，$x_1, dots, x_N$ 与 $y_1, dots, y_N$ 为 $X$ 中的点。则
$ W_2^2(frac(1, N) sum_(i=1)^N delta_(x_i), frac(1, N) sum_(i=1)^N delta_(y_i)) = min_(sigma in S_N) frac(1, N) sum_(i=1)^N d(x_i, y_(sigma(i)))^2 $，
其中 $S_N$ 是 $N$ 元置换群；将 $d^2$ 换成 $d$ 得到 $W_1$ 的相应公式。]

#proof[经验测度之间的耦合矩阵是双随机矩阵，Birkhoff–von Neumann 定理把它写成置换矩阵的凸组合，而线性代价在顶点处取到极小。]

在配置空间上取平方可和的乘积度量并按 $N^(-1/2)$ 归一化，所得距离具有张量化性质：$N$ 重乘积测度之间的归一化距离恰为 $W_2(mu, nu)$。

#theorem[经验测度的确定性逼近][设 $X$ 为可分伪度量空间且开集可测，$0 < p < infinity$。则每个具有有限 $p$ 阶矩的概率测度都是一列经验测度在 $W_p$ 下的极限。若 $X$ 为第二可数的标准 Borel 空间且 $1 <= p < infinity$，则该逼近在 $p$-Wasserstein 空间中成立。]

#proof[取直径趋于零的可数有限划分，把每个胞腔中的测度替换为该胞腔内一点处的原子测度，误差由胞腔直径控制。]

#theorem[紧底空间上的拓扑与一致收敛][设 $X$ 为紧度量空间，$1 <= p < infinity$。则 $p$-Wasserstein 空间与赋弱拓扑的全体 Borel 概率测度同胚，因而是紧的，并且 $W_p$-收敛等价于弱收敛。在闭球紧的赋范空间上，对由矩约束给出的矩球以及任意 $eta > 0$，存在 $N$，使一切 $n >= N$ 的 $n$ 点经验测度与球中任一概率测度之间的期望 $W_1$ 误差都不超过 $eta$。]

若概率测度具有轻尾，即某个拉伸指数矩有限，则经验 $W_p$ 偏差满足拉伸指数集中；当尾指数不小于 $p$ 时得到真正的指数衰减。

#corollary[无穷阶的障碍][在 $bb(R)$ 上，$frac(1, 2) delta_0 + frac(1, 2) delta_1$ 在 $W_infinity$ 度量下不能由任何确定性点列的经验测度逼近，因此经验逼近定理中 $p < infinity$ 的限制不可去掉。]

在绝对连续一侧，最优耦合由凸势刻画：若有限维实内积空间上的概率测度 $mu$ 在所有 Lipschitz 图像上为零（例如 $mu$ 关于 Haar 测度绝对连续，或 $mu$ 是指数高于余维一的 Ahlfors 正则测度），则二次代价的最优耦合唯一，并集中在某个凸函数的梯度图像上。相应的位移 $T(x) - x$ 属于由光滑紧支撑函数的梯度在 $L^2(mu)$ 中的闭包所定义的 Wasserstein 切空间，并与所有无散向量场正交。沿连续性方程的绝对连续曲线，最小范数的切速度给出位移的一阶展开。熵正则化的 Schrödinger 势在零噪声极限下收敛到具有 $C^(1,1)$ 正则性的 Brenier 势，并给出协方差收缩估计。
