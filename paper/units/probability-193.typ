== 极值吸引域、重尾正则变化与 GARCH 波动率

设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，其生存函数记为 $bar(F)(x) = mu((x, infinity))$，右端点记为 $x_F$。若独立同分布样本的最大值经线性规范化后依分布收敛于某个非退化分布，则称 $mu$ 属于该分布的最大吸引域。

#definition[典型极值分布][
标准 Gumbel 分布的分布函数为 $e^(-e^(-x))$，右端点为 $+infinity$。指数为 $alpha > 0$ 的典型 Fréchet 分布，其分布函数在 $(0, infinity)$ 上为 $e^(-x^(-alpha))$，在 $(-infinity, 0]$ 上为 $0$，右端点为 $+infinity$。典型反 Weibull 分布的分布函数在 $(-infinity, 0)$ 上为 $e^(-(-x)^alpha)$，在 $[0, infinity)$ 上为 $1$，右端点为 $0$。形状参数为 $xi != 0$ 的单位尺度广义 Pareto 分布，在 $z >= 0$ 且 $1 + xi z > 0$ 处的生存函数为 $(1 + xi z)^(-1/xi)$。
]

若 $mu$ 属于形状参数非零的极值分布吸引域，则存在全局正的尺度函数 $sigma$，使超阈值生存比 $bar(F)(u + sigma(u) y) / bar(F)(u)$ 在紧集上一致收敛于广义 Pareto 生存函数，并满足尺度上链关系 $sigma(u + sigma(u) t) / sigma(u) -> 1 + xi t$。此外，上分位数 $mu^(-1)(1 - 1/n)$ 恒收敛于右端点。

Fréchet 部分由 Potter 界与独立和的尾等价得到，反 Weibull 部分经反射与倒数变换化归前者。

#theorem[Gnedenko 吸引域定理][
设 $alpha > 0$。$mu$ 属于典型 Fréchet 分布的最大吸引域，当且仅当 $bar(F)$ 以指数 $-alpha$ 正则变化；等价地，可用上分位数的幂律刻画。$mu$ 属于典型反 Weibull 分布的最大吸引域，当且仅当 $x_F < infinity$ 且函数 $u |-> bar(F)(x_F - 1/u)$ 以指数 $alpha$ 正则变化；等价地，可用上分位数的间隔刻画。
]

例如参数为 $(x_0, alpha)$ 的 Pareto 分布，生存函数为 $(x_0/x)^alpha$（$x >= x_0$），取 $a_n = x_0 n^(1/alpha)$、$b_n = 0$ 即属于典型 Fréchet 分布的最大吸引域；区间 $[a, b]$ 上的连续均匀分布取 $gamma_n = (b - a)/n$、$b_n = b$ 即属于指数为 $1$ 的典型反 Weibull 分布的最大吸引域。二者把两个吸引域分开：Pareto 分布不属于任何典型反 Weibull 分布的吸引域，均匀分布不属于任何典型 Fréchet 分布的吸引域。

#definition[多元正则变化][
设 $iota$ 为有限非空指标集，在 $bb(R)^iota$ 上取上确界范数 $norm(x) = max_(i in iota) abs(x_i)$，记 $S$ 为其单位球面。称随机向量 $R$ 以指数 $alpha > 0$ 多元正则变化，若存在 $S$ 上的概率测度 $Theta$，使对每个 $x > 0$ 与 $S$ 上的每个连续函数 $f$，
$ (bb(E)[f(R / norm(R)) bb(1)_(norm(R) > x t)]) / (bb(P)(norm(R) > t)) -> x^(-alpha) integral_S f dif Theta quad (t -> infinity). $
]

径向投影 $x |-> x / norm(x)$ 在原点处取常值向量，给出极分解 $norm(x) pi(x) = x$，且可测并在原点之外连续。由此，范数尾 $t |-> bb(P)(norm(R) > t)$ 必以指数 $-alpha$ 正则变化，上述定义等价于归一化角测度在紧球面上的弱收敛；对任意连续的正一齐次泛函 $g$，超阈值概率与范数尾之比收敛于 $x^(-alpha) integral_S (g^+(theta))^alpha dif Theta$。独立同分布正则变化变量的有限线性组合仍多元正则变化，其谱测度是原子位于各列球面投影上的有限原子测度。

正则变化尾保证 $abs(xi)^delta$ 对每个 $delta in (0, alpha)$ 可积，而系数满足 $0 < delta <= beta$ 与 $sum_u abs(psi_u)^delta < infinity$ 时自动有 $sum_u abs(psi_u)^beta < infinity$。

#theorem[无穷移动平均的单大跳尾渐近][
设 $(xi_u)_(u in iota)$ 独立同分布，其双侧尾以指数 $-alpha$ 正则变化，上尾平衡比 $p = lim_(t -> infinity) bb(P)(xi_u > t) / bb(P)(abs(xi_u) > t)$ 存在，且 $sum_u abs(psi_u)^delta < infinity$ 对某个 $delta in (0, alpha) inter (0, 1]$ 成立。则级数 $Z = sum_u psi_u xi_u$ 几乎必然绝对收敛，且
$ (bb(P)(abs(Z) > x)) / (bb(P)(abs(xi_0) > x)) -> sum_u abs(psi_u)^alpha quad (x -> infinity). $
右尾与左尾的相应极限分别为 $p$ 与 $1-p$ 乘以同一和。
]

#proof[绝对收敛由分数阶矩的可积性与可数项截断得到；尾渐近先对有限和应用单大跳原理，再令截断集趋于全指标集，Chernoff–Potter 界保证余项可忽略。]

特别地，只要有一个系数非零，$Z$ 的双侧尾仍以指数 $-alpha$ 正则变化；系数不超过 $1$ 时有统一的 Chernoff–Potter 上界。

设 $(xi_v)_(v in bb(Z))$ 独立同分布，因子 $A_v = alpha_1 xi_v^2 + beta_1$。因果 GARCH(1,1) 的平方波动率为永续级数 $Z_v^2 = alpha_0 (1 + sum_(k=0)^infinity product_(j=0)^k A_(v-1-j))$，波动率为 $Z_v = sqrt(Z_v^2)$。若存在 $s in (0, 1]$ 使 $bb(E)[A_0^s] < 1$，或 Kesten 的对数漂移条件 $bb(E)[op("log") A_0] < 0$ 成立，则该级数对所有 $v$ 几乎必然收敛，过程满足递推 $Z_v^2 = alpha_0 + A_(v-1) Z_(v-1)^2$ 并严格平稳。

#theorem[GARCH(1,1) 波动率的 Kesten–Goldie 尾渐近][
设 $A_0 > 0$，$bb(E)[op("log") A_0] < 0$，且存在 $kappa_0 > 0$ 使 $bb(E)[A_0^(kappa_0)] in (1, infinity)$。则方程 $bb(E)[A_0^s] = 1$ 在 $(0, kappa_0)$ 中有唯一解 $alpha$，并且存在常数 $c_1, c_2 > 0$ 使
$ x^alpha bb(P)(Z_0^2 > x) -> c_1, quad x^(2 alpha) bb(P)(Z_0 > x) -> c_2 quad (x -> infinity). $
]

#proof[令 $nu$ 为 $op("log") A_0$ 在权重 $A_0^alpha$ 下的倾斜分布，则指数化尾函数满足更新方程 $r(t) = g(t) + integral r(t - z) dif nu(z)$，其中强迫项非负、可积且积分严格为正；由关键更新定理即得极限。]

长度为 $2m+1$ 的块满足展开式 $Z_(-m+k)^2 = (R_k^m)^2 Z_(-m)^2 + W_k^m$，前向乘积块与初始值独立且具有所需有限阶矩。以 $norm(R^m)^(2 alpha)$ 加权的角分布给出块谱测度 $Theta^m$；加权 Breiman 定理给出块向量的多元正则变化，范数尾比收敛于 $bb(E)[norm(R^m)^(2 alpha)]$，归一化角积分收敛于 $x^(-2 alpha) integral phi dif Theta^m$。在分数阶矩压缩与创新密度严格为正时，平稳波动率过程是几何强混合的，证明用 Foster–Lyapunov 漂移与两步 Doeblin 小集下界。此外，$bb(E)[A_0^(alpha/2)] < 1$ 给出反聚类界，簇泛函可精确表为谱测度上的积分。

#theorem[指数序列的记录值][
设 $(X_n)_(n in bb(N))$ 独立同分布，服从参数为 $1$ 的指数分布，$R_k$ 为其第 $k$ 个严格上记录值。则 $R_0$ 与各增量 $R_(k+1) - R_k$ 相互独立且均服从参数为 $1$ 的指数分布；特别地 $R_k$ 服从形状参数为 $k+1$ 的 Gamma 分布，且 $bb(P)(R_k > r) = e^(-r) sum_(s=0)^k r^s / s!$。
]

#proof[指数分布的无记忆性使每个记录时刻之后的等待仍为指数分布，逐次条件化即得独立性。]

若 $X$ 的分布函数 $F$ 连续，则 $-op("log")(1 - F(X))$ 服从参数为 $1$ 的指数分布。严格下记录则几乎必然无穷多且严格递减，且第 $k$ 个严格下记录值超过 $r$ 的概率严格小于 $R_k$ 超过 $r$ 的概率。
