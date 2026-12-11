== 信道容量：算法、删除信道、有限码长与阵列信道

设 $X$、$Y$ 为有限字母表，离散无记忆信道由转移律 $W(y | x)$ 给出。对输入分布 $p$，记输出分布为 $p W$，互信息为 $I(p, W)$，信道容量为 $C(W) = max_p I(p, W)$。有限字母表编码所需的组合与集中工具是标准的：长度为 $n$ 的序列的经验类型个数至多为 $(n + 1)^(abs(X))$，类型类的乘积概率由相对熵控制；取值于 $[0, 1]$ 的独立随机变量之和有 Chebyshev 尾界与指数型 Markov 上界；结合二元 Hamming 球体积的估计，贪心法给出码距大于 $m / 4$、码字不少于 $(27 / 16)^(m / 4)$ 个的二元码。

#definition[Arimoto–Blahut 算子][
对输入分布 $p$ 与输入符号 $x$，令
$ T_W(p)(x) = frac(p(x) exp(D_"KL"(W(dot.c | x) parallel p W)), sum_(x' in X) p(x') exp(D_"KL"(W(dot.c | x') parallel p W))) $，
并定义辅助泛函 $J_W(p) = log sum_(x in X) p(x) exp(D_"KL"(W(dot.c | x) parallel p W))$ 与最优性间隙 $Delta_W(p) = (log 2) C(W) - J_W(p)$。
]

达到容量的输入分布 $p^*$ 由 KKT 条件刻画：对每个 $x$ 有 $D_"KL"(W(dot.c | x) parallel p^* W) <= (log 2) C(W)$，且当 $p^*(x) > 0$ 时取等号；按是否取等号，输入符号被分成互不相交的三类。任意两个达到容量的输入分布诱导同一输出分布。

#theorem[Arimoto–Blahut 迭代的收敛性][
设 $p^*$ 达到容量且 $op("supp")(p^*) subset.eq op("supp")(p_0)$，令 $p_(t+1) = T_W(p_t)$。则
$ (log 2) I(p_t, W) <= J_W(p_t) <= (log 2) I(p_(t+1), W) $，
间隙序列 $Delta_W(p_t)$ 单调不增，且当 $t >= 1$ 时 $Delta_W(p_t) <= D_"KL"(p^* parallel p_0) / t$；特别地 $I(p_t, W) -> C(W)$。若达到容量的输入分布唯一，则 $p_t$ 依 $L^1$ 距离收敛到它。
]
#proof[迭代相当于对输出分布与输入分布交替极大化，恒等式 $J_W(p) - (log 2) I(p, W) = D_"KL"(p parallel T_W(p))$ 给出夹逼。KL 散度的望远镜恒等式表明每一步至少下降一个间隙，累加即得次线性收敛率；均匀初始化的界为 $log abs(X) / t$。]

对字母表 $alpha$ 上长度不超过 $n$ 的字，删去位置集 $S$ 所得的子字记为 $x_S$，而 $N_n(x, y)$ 表示把 $x$ 删成 $y$ 的位置子集个数。它满足 $sum_(abs(y) = k) N_n(x, y) = binom(n, k)$ 与 $sum_x N_n(x, y) = abs(alpha)^(n - abs(y)) binom(n, abs(y))$，并有 Pascal 型递推。以概率 $d in [0, 1]$ 独立删除各位置的 $n$ 块删除信道，其转移概率为 $N_n(x, y) d^(n - abs(y)) (1 - d)^(abs(y))$；均匀输入时，输出字的概率只依赖于它的长度。

#theorem[删除信道的渐近容量][
$n$ 块删除信道的信息容量满足次可加性 $C(W_(m + n, d)) <= C(W_(m, d)) + C(W_(n, d))$，故每符号容量 $C(W_(n, d)) / n$ 收敛到某个 $C(alpha, d) in [0, log_2 abs(alpha)]$，且该极限是所有非零块长对应的每符号容量的下确界。
]
#proof[两条信道独立作用时互信息对联合输入分布次可加，取极大后容量仍次可加，再应用 Fekete 引理。]

例如单次使用的二元删除信道的容量恰为 $1 - d$。

#definition[高斯尾函数与正态近似码率][
记 $Q(x) = 1 - Phi(x)$，$Q^(-1)$ 为它在 $(0, 1)$ 上的反函数，$phi$ 为标准正态密度。实 AWGN 信道在信噪比 $gamma > 0$ 下的色散为 $V(gamma) = 1 - (1 + gamma)^(-2) in (0, 1)$；码长 $n$、容量 $C$、色散 $V$、误块率 $epsilon$ 时的二阶正态近似码率为 $R(n, C, V, epsilon) = C - sqrt(V / n) Q^(-1)(epsilon)$。
]

Mills 比给出 $x Q(x) < phi(x)$，由此 $Q^(-1)(e^(-x))$ 在 $x -> infinity$ 时渐近等价于 $sqrt(2 x)$。作为误差指数的函数，正态近似码率严格凸；作为误块率的函数，它在 $(0, 1 / 2)$ 上严格凹。

#theorem[并行 AWGN 信道的有限码长近似][
设 $n$ 条并行实 AWGN 信道的信噪比为 $gamma_1, ..., gamma_n$，码长为 $N$。标准化量
$ x(N, bold(gamma), R) = frac(sqrt(N) (sum_j log(1 + gamma_j) - R log 2), sum_j sqrt(V(gamma_j))) $
给出正态近似误块率 $Q(x(N, bold(gamma), R))$，它关于码率严格递减，并在码率低于和容量时关于码长递增。可达码率 $R^*(N, bold(gamma), epsilon)$ 与该误块率互为反演，且当 $epsilon in (0, 1 / 2)$ 时严格小于和容量 $sum_j log_2 (1 + gamma_j)$。
]

有效吞吐 $R (1 - epsilon(N, bold(gamma), R))$ 在目标误块率不超过 $1 / 2$ 的相应码率区间上严格凹。复高斯 MIMO 信道的瞬时量同样由谱给出：若半正定矩阵 $Gamma$ 的特征值为 $lambda_i$，则瞬时容量为 $sum_i log(1 + lambda_i)$，瞬时色散为 $sum_i (1 - (1 + lambda_i)^(-2)) <= n_R$。Weinstein–Aronszajn 恒等式给出 $C(c H H^dagger) = C(c H^dagger H)$，信息密度的期望与条件方差分别等于 $A A^dagger$ 对应的瞬时容量与瞬时色散。

最后考虑阵列与可重构智能表面。均匀线阵的导向矢量为 $a(sigma)_k = e^(-i pi k sigma)$，各分量模为 $1$；均匀面阵的响应矢量是水平与垂直两个线阵导向矢量的张量积；窄带视距信道矩阵的每个元素模为 $abs(g)$，并可分解为秩一的外积。反射矩阵取幺模对角矩阵，这等价于由相位角参数化的对角相移矩阵。

#theorem[相干合并的最优性][
单次反射的等效信道为 $g_0 + sum_i overline(g_"R"(i)) Phi_(i i) g_"T"(i)$。对任意幺模对角反射矩阵有
$ abs(g_0 + sum_i overline(g_"R"(i)) Phi_(i i) g_"T"(i)) <= abs(g_0) + sum_i abs(g_"R"(i)) abs(g_"T"(i)) $，
且取 $Phi_(i i) = e^(i (op("arg") g_0 - op("arg") overline(g_"R"(i)) - op("arg") g_"T"(i)))$ 时等号成立；当 $g_0 != 0$ 且各反射路径非零时，这样的矩阵唯一。若两面之间的信道秩为一，则存在一对协同相移矩阵，使双重反射信道达到其范数上界，并在所有幺模对角矩阵对中全局最优；在常模条件下，两条单次反射路径同时与双重反射路径同相叠加。
]

阵列信道的容量标度由每实自由度的速率 $C_R(s n r) = frac(1, 2) log_2 (1 + s n r)$ 决定：信噪比收敛于非负常数时，归一化速率趋于 $0$；若 $g(M) / M^p -> L > 0$，则 $C_R(g(M)) / log_2 M -> p / 2$。于是线性阵列增益 $gamma (a + b M)^2$ 给出标度指数 $1$，而两个线性增长的子阵之积的平方给出标度指数 $2$；精细项中的 $rho (1 - 2 rho)$ 在 $rho = 1 / 4$ 处取得最大值 $1 / 8$，对应的整数子阵规模为 $M / 4$ 与 $M - 2 (M / 4)$。
