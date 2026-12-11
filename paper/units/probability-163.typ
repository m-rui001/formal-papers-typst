== 自旋玻璃的 Parisi 变分公式与临界渗流的共形极限

设 $g = (g_(i j))$ 为标准高斯独立同分布族，$sigma in \{plus.minus 1\}^N$ 为自旋构型。Sherrington–Kirkpatrick 模型的哈密顿量与配分函数为
$ H_N(g, sigma) = (2N)^(-1/2) sum_(i,j) g_(i j) sigma_i sigma_j, quad Z_N(beta, h; g) = sum_sigma exp(beta H_N(g, sigma) + h sum_i sigma_i) $，
其淬火自由能为 $F_N(beta, h) = (1/N) bb(E)_g log Z_N(beta, h; g)$。

更一般地，设混合 $p$-自旋权重 $(beta_p)_(p >= 2)$ 满足 $sum_(p >= 2) 2^p beta_p^2 < infinity$，并记协方差级数 $xi(s) = sum_(p >= 2) beta_p^2 s^p$。对 $[0, 1]$ 上的概率测度 $zeta$，以 $alpha_zeta(t) = zeta([0, t])$ 记其分布函数，以 $Phi_zeta$ 记终端条件为 $Phi(1, x) = log(2 cosh x)$ 的后向 Parisi 抛物型方程的解。Parisi 变分泛函为
$ cal(P)_(beta, h)(zeta) = Phi_zeta(0, h) - (1/2) integral_0^1 t xi''(t) alpha_zeta(t) dif t $。

#theorem[Talagrand–Panchenko 公式][对任意 $beta, h in bb(R)$，有
$ lim_(N -> infinity) F_N(beta, h) = inf_(zeta) cal(P)_(beta, h)(zeta) $，
其中右端取遍 $[0, 1]$ 上的全体概率测度，而 $xi(s) = beta^2 s^2$。特别地，热力学极限存在。]

#proof[上界是 Guerra 插值不等式。下界依赖于 Ghirlanda–Guerra 恒等式的渐近成立：在哈密顿量中加入尺度为 $N^(3/8)$ 的多自旋高斯微扰并对微扰参数取平均，高斯分部积分与 Poincaré 不等式给出缺陷的一致小量估计。所得重叠阵列的极限点由无胞腔噪声的核表示与克隆论证而具有超度量支撑，再用尺度为 $floor(N^(7/8))$ 的介观块作腔分解，最后由弱星紧性取出极限。]

#proposition[重叠阵列的超度量性][设 $mu$ 为可交换的重叠阵列分布。则存在取值于 $[-1, 1]$ 的可测对称核 $r : I^3 -> bb(R)$ 表示 $mu$；若 $mu$ 还满足 Ghirlanda–Guerra 恒等式，则 $mu$ 的支撑由超度量阵列组成。]

#proof[核表示是 Aldous–Hoover 定理的对称化形式。超度量性由克隆论证得到：对给定的基事件与枢轴条件，逐个复制副本并比较重叠的分布，归纳可得任意三点重叠的强三角不等式。]

有限分支的 Ruelle 概率级联给出了上述变分问题的离散逼近。其 Pareto 权重的 Laplace 变换在分支数趋于无穷的迭代极限下收敛到离散 Parisi 泛函，其中用到 Frullani 恒等式
$ log(a/b) = integral_0^infinity (e^(-b t) - e^(-a t)) / t dif t $；
相应的中国餐馆过程权重之和为 $1$，且同一组有限分支可同时逼近泛函与任意有限个重叠深度分布。

#example[副本对称解及其失效][对 Dirac 测度 $delta_0$ 有 $cal(P)_(beta, h)(delta_0) = log(2 cosh h) + (1/2) xi(1)$。当 $2 log 2 < xi(1)$ 时有严格不等式 $sqrt(2 xi(1) log 2) < cal(P)_(beta, 0)(delta_0)$；特别地在 $beta = 100$、$h = 0$ 时，$F_N(100, 0)$ 对充分大的 $N$ 严格低于副本对称变分下确界。]

对任意 $epsilon > 0$，存在有限步的 Parisi 试验参数，使其离散泛函低于变分下确界加 $epsilon$，因此变分问题可由有限步逼近。

#theorem[Smirnov 的 Cardy 公式][设 $Omega subset bb(C)$ 为 Jordan 域，$phi : Omega -> T$ 为到正三角形的共形双射，$a, b, c, d$ 为依次排列的边界点，满足 $phi(a) = 0$、$phi(b) = 1$、$phi(c) = tau$、$phi(d) = x tau$，其中 $0 < x < 1$。则三角格点上临界点渗流（$p_c = 1/2$）在弧 $(a, b)$ 与弧 $(c, d)$ 之间的穿越概率，当网格尺度趋于零时收敛于 $x$。]

#proof[先用 Voronoi 胞与 Schoenflies 同胚把 $Omega$ 逼近为六边形 Jordan 域，使三条边界弧分别靠近三个角点。在这类域上建立双色探索游走的颜色翻转双射，得到离散旁费米子观测量在每个内部顶点处的旋转对称恒等式。由等度连续性与边界极限取子列，极限函数为边界取给定值的全纯函数，再由唯一性确定穿越概率的极限。]

#corollary[共形不变性与对偶性][模数相同的两个 Jordan 四边形具有相同的渐近穿越概率；在 $x = 1/2$ 处穿越概率趋于 $1/2$；互补穿越概率趋于 $1 - x$，且一对互补穿越概率之和趋于 $1$。]

#theorem[弦 $"SLE"_kappa$ 的相变与维数][设 $kappa > 0$。弦 $"SLE"_kappa$ 的迹的 Hausdorff 维数为 $d(kappa) = min(1 + kappa/8, 2)$。当 $kappa <= 4$ 时迹为简单曲线，当 $4 < kappa < 8$ 时迹自触而不充满，当 $kappa >= 8$ 时迹充满整个区域。弦 $"SLE"_6$ 满足局部性，且恰为 $kappa = 6$ 时满足该性质的弦过程；它是临界三角格点渗流界面的标度极限，其内部迹的维数为 $7/4$。弦 $"SLE"_3$ 是临界平面 Ising 界面在任意弦 Jordan 域中的标度极限，几乎必然为简单曲线，只在两个端点处接触边界，维数为 $11/8$。]

#proof[各相的拓扑刻画由驱动 Brown 运动的 Bessel 维数阈值给出，局部性由域 Markov 性与共形变换的协变性推出。渗流与 Ising 的标度极限分别由 Cardy 公式与相应的离散全纯观测量得到，维数结论则由 Beffara 的估计结合相的划分给出。]
