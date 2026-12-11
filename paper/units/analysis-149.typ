== Gibbs 测度与梯度流的变分结构

设 $X$ 为可测空间，$nu$ 为其上的参考测度，$beta > 0$ 为逆温度，$H : X -> bb(R)$ 为可测的哈密顿量，并设 $exp(-beta H)$ 关于 $nu$ 可积。

#definition[Gibbs 测度与 Helmholtz 自由能][
配分函数为 $Z_nu(beta, H) = integral exp(-beta H(x)) dif nu(x)$，Helmholtz 自由能为 $F_nu(beta, H) = -frac(1, beta) log Z_nu(beta, H)$。相应的 Gibbs 测度 $mu_(nu, beta, H)$ 是 $nu$ 按权重 $exp(-beta H)$ 作的指数倾斜，其关于 $nu$ 的 Radon–Nikodym 导数几乎处处等于 $exp(-beta H(x) - log Z_nu(beta, H))$。对概率测度 $mu$，变分自由能定义为 $cal(F)_(nu, beta, H)(mu) = integral H dif mu + beta^(-1) "Ent"_nu(mu)$，其中 $"Ent"_nu(mu)$ 是 $mu$ 相对于 $nu$ 的相对熵。
]

指数倾斜具有可加性：对 $mu_(nu, beta, H_1)$ 再以 $H_2$ 倾斜，得到的就是 $mu_(nu, beta, H_1 + H_2)$，相应的配分函数按 $Z_nu(beta, H_1)$ 归一化。先倾斜再限制到可测事件上，与先把参考测度限制到该事件再倾斜所得的测度相同；把参考测度乘以有限正数则不改变 Gibbs 测度。

#theorem[Gibbs 变分原理][
设 $nu != 0$，且 $H$ 关于 $mu_(nu, beta, H)$ 可积。则对任意使 $H$ 可积的概率测度 $mu$，
$ cal(F)_(nu, beta, H)(mu) - F_nu(beta, H) = D_"KL"(mu parallel mu_(nu, beta, H)) >= 0. $
因此 $F_nu(beta, H)$ 是变分自由能在所有这类概率测度上的最小值，而 $mu$ 取得该最小值当且仅当 $mu = mu_(nu, beta, H)$。
]
#proof[
把 $mu$ 相对于 $nu$ 的密度分解为 Gibbs 密度与余因子，余因子给出相对熵，于是得到间隙恒等式；相对熵非负，且取零当且仅当两个测度相等。
]

#proposition[有限情形的对偶与零温极限][
设 $s$ 为非空有限集，$f$ 为 $s$ 上的实函数，记 $op("lse")_s (f) = log sum_(i in s) exp(f(i))$。则
$ op("lse")_s (f) = max_(p in Delta_s) lr(( sum_(i in s) p_i f_i - sum_(i in s) p_i log p_i )), $
其中 $Delta_s$ 是 $s$ 上概率权重向量的全体，最大值恰在 Boltzmann 权重 $p_i = exp(f(i)) slash sum_(j in s) exp(f(j))$ 处取得。取 $f = -beta H$ 即得有限自由能，它与基态能量之差被 $beta^(-1) log abs(s)$ 控制；当 $beta -> infinity$ 时它收敛到基态能量，Boltzmann 权重则集中在基态上，$beta -> 0$ 时回到均匀权重。
]
#proof[
对权重 $p$ 直接展开 $sum p_i (f_i - log p_i - op("lse")_s (f)) = - sum p_i log (p_i / exp(f_i - op("lse")_s (f)))$，由 Gibbs 不等式得结论。
]

#theorem[条件一致性、有效哈密顿量与可逆性][
设 $nu_X, nu_Y$ 分别为 $X, Y$ 上的 $s$-有限测度，$nu_X != 0$，$H : X times Y -> bb(R)$ 可测且 $exp(-beta H)$ 关于乘积参考测度 $nu_X times nu_Y$ 可积。令有效哈密顿量 $H_"eff" (y)$ 为 $x |-> H(x, y)$ 关于 $nu_X$ 的自由能。则联合 Gibbs 测度在 $Y$ 上的边缘正是以 $H_"eff"$ 为哈密顿量的 Gibbs 测度。以纤维 Gibbs 测度 $mu_(nu_X, beta, x |-> H(x, y))$ 重采样第一坐标的热浴核关于联合 Gibbs 测度满足细致平衡，因而保持它不变；反过来，$X times Y$ 上的测度在该热浴核下不变当且仅当它是联合 Gibbs 测度。
]

#theorem[热力学凸性与最大熵原理][
映射 $beta |-> log Z_nu(beta, H)$ 在指数可积区域内是凸的，并在该区域内部实解析；其一阶导数为 $-integral H dif mu_(nu, beta, H)$，二阶导数为 $H$ 在 $mu_(nu, beta, H)$ 下的方差。于是期望能量随逆温度升高而单调下降。若 $nu$ 为概率测度，则在能量取为 $integral H dif mu_(nu, beta, H)$ 的概率测度中，Gibbs 测度恰是相对熵最大的那个，而且只有它一个。
]
#proof[
一阶与二阶导数由被积函数对 $beta$ 求导得到，凸性来自 Hölder 不等式；最大熵的刻画则是把变分原理限制在给定能量的超平面上。
]

#theorem[EVI 梯度流的生成与正则性][
设 $X$ 为完备度量空间，$phi$ 为下半连续能量。设存在 $tau_* > 0$，使对每个 $0 < tau < tau_*$，惩罚泛函 $phi + frac(1, 2 tau) d(·, x)^2$ 沿测地线一致 $lambda$-凸，且其预解式非空。则隐式 Euler 链的分片常值插值在每个紧区间上一致收敛到唯一的 $"EVI"_lambda$ 轨道，其定义域为 $lr(\{ x | phi(x) != infinity \})$ 的闭包。沿该轨道，能量在 $t = 0$ 附近可积，$t |-> e^(lambda t) abs(partial phi)(u(t))$ 在 $(0, infinity)$ 上单调不增，且在每个正时刻右速度等于下降斜率。
]

在 Hilbert 空间上，这套度量理论有线性泛函的精确对应。对正常、下半连续、$lambda$-测地凸的能量 $phi$，$"EVI"_lambda$ 轨道恰好是几乎处处满足 $-u'(t) in partial_lambda phi(u(t))$ 的强次微分梯度轨道；其中速度由最小范数次梯度选出，能量满足耗散恒等式，初始点落在次微分定义域时轨道整体 Lipschitz。对 $lambda = 0$ 能量以 $O(1 slash t)$ 的速度下降并收敛到下确界，对 $lambda > 0$ 则存在唯一极小点且能量按 $e^(-2 lambda t)$ 指数衰减。与之相对，在 $lambda = 0$ 时由 $"EVI"_0$ 轨道存在性可沿测地线反推 $lambda$-凸性。

在完备度量空间上，若能量在某个临界水平附近满足度量 Kurdyka–Łojasiewicz 不等式，则由 Ekeland 变分原理得到全局误差界，沿极大斜率曲线的步长可由去奇异化函数控制，从而轨道长度有限并强收敛到极限点。在有限维实内积空间上，实解析势函数自动满足 Łojasiewicz 梯度不等式，于是带指数衰减外力的梯度系统也收敛到平衡点。在 Hilbert 空间上，能量列的 $Gamma$-收敛配合次梯度范数与下降斜率的下半连续性，保证相应梯度流在良好准备的初值下收敛。

#example[两点系统][
取两点均匀参考测度 $nu = frac(1, 2)(delta_(x_0) + delta_(x_1))$，并令 $H(x_0) = 0$，$H(x_1) = 1$。则期望能量为 $(1 + e^beta)^(-1)$，均匀先验与单点质量都不是该能量下的最大熵测度。
]
