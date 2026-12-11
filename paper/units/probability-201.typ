== 随机矩阵的软边普适性

设 $H$ 为 $N times N$ 厄米随机矩阵，其上三角元素相互独立、均值为零、方差为 $1/N$，并满足一致的 $(4+epsilon)$ 阶矩界；实对称情形允许对角元方差为 $sigma^2$。在此归一化下，$H$ 的经验谱分布收敛于支撑为 $[-2,2]$ 的半圆律，记其 Stieltjes 变换为 $m_"sc"(z)$。软边普适性讨论最大特征值在 $2$ 附近的极限分布。论证分两步：先建立边缘处的强局部半圆律与特征值刚性，再用逐坐标替换把一般系综与高斯系综比较。

分析的基本对象是预解式的虚部，以及删去若干行列后得到的子式预解式。

#definition[边缘观测量与子式预解式][
设 $A$ 为厄米矩阵，$E, eta in bb(R)$，$eta > 0$。称
$ W_E(A) = eta "Im" "Tr" (A - (E + i eta) I)^(-1) $
为 $E$ 处的归一化谱权，而
$ N_(E_1, E_2, eta)(A) = 1/pi integral_(E_1)^(E_2) "Im" "Tr" (A - (E + i eta) I)^(-1) dif E $
为区间 $[E_1, E_2]$ 上分辨率为 $eta$ 的 Poisson 平滑计数。取一个在 $(-infinity, 1/3]$ 上等于 $1$、在 $[2/3, infinity)$ 上等于 $0$ 的单调 $C^5$ 截断函数 $chi$，令 $chi_eta(x) = chi((x-2)/eta)$，则 $integral chi_eta dif N_(dot.op, eta)$ 是谱边缘处的一个光滑计数函数。

对指标集 $T$，记 $G^{(T)}(z)$ 为删去 $T$ 中全部行与列所得主子阵的预解式，并按自然方式延拓为 $N times N$ 矩阵，使其在 $T$ 之外的块与该预解式一致；$T = emptyset$ 时 $G^{(emptyset)}(z) = (H - z I)^(-1)$。
]

边缘处的刚性来自两类工具：子式预解式的精确代数恒等式，以及逐行的条件期望与大偏差估计。

#lemma[子式预解式恒等式][
设 $A$ 厄米，$"Im" z != 0$。对 $i in.not T$ 有 Ward 恒等式
$ sum_j abs(G^{(T)}_{i j})^2 = "Im" G^{(T)}_{i i} / "Im" z; $
对 $k in.not T union {i}$ 有秩一更新公式
$ G^{(T)}_{i j} - G^{(T union {k})}_{i j} = G^{(T)}_{i k} G^{(T)}_{k j} / G^{(T)}_{k k}; $
并且
$ (G^{(T)}_{i i})^(-1) = A_(i i) - z - sum_(a,b) A_(i a) G^{(T union {i})}_{a b} A_(b i). $
]
#proof[三式都是分块矩阵求逆公式的直接推论；将最后一个等式中的二次型与 $G^{(T)}_{i i}$ 作差，即得逆对角元的秩一更新公式，它是涨落平均的核心恒等式。]

在概率一侧，把矩阵写成上三角坐标的乘积分布。对第 $i$ 行，记 $bb(E)_i$ 为给定第 $i$ 行与第 $i$ 列之外全部元素后的条件期望，$Q_i = "id" - bb(E)_i$。$Q_i$ 与无关行的替换可交换，并在 $L^m$ 中是压缩的；行内线性项与 Schur 二次型的中心化涨落满足无条件的大偏差尾部界，其概率由矩常数与 $t^(-2q)$ 控制。逐坐标的 Lindeberg 替换分两个阶段进行：先作硬截断并重新中心化，再把剩余测度分解为有限混合的乘积测度；单步误差由预解式的稳定性与 Fubini 解耦控制，最后沿对称坐标对作望远镜求和。

#proposition[涨落平均][
设非对角元满足 $abs(G_(i j)) <= Phi$（$i != j$），对角涨落满足 $abs(H_(i i) - "diagFluct"_i) <= Phi$，且 $abs(G_(i i)) >= c_"lo"$，上述事件 complement 的概率不超过 $delta$。则对任意整数 $p >= 1$，
$ bb(E) norm(1/N sum_i Q_i ((G_(i i))^(-1)))^(2p) <= C(p, c_"lo") Phi^(4p) + "误差项", $
其中误差项随 $delta$ 趋于零；由 Markov 不等式得到相应的高概率尾部界。
]
#proof[把 $2p$ 次幂展开为因子之积，在好事件上用逐因子的大偏差估计控制每个因子，再用 Hölder 不等式与凸性估计合并；坏事件由 $delta$ 控制。]

#theorem[强边缘局部半圆律与上边缘刚性][
在上述矩条件下，对任意 $epsilon, gamma, delta > 0$，以趋于 $1$ 的概率，对所有 $E in [3/2, 4]$ 与 $eta in [N^(-1+gamma), 2]$，$z = E + i eta$，有
$ max_i abs(G_(i i)(z) - m_"sc"(z)) + max_(i != j) abs(G_(i j)(z)) <= N^epsilon (Psi(N, z) + N^(-1/3 - delta)), $
其中
$ Psi(N, z) = sqrt("Im" m_"sc"(z) / (N eta)) + 1/(N eta). $
此外，以趋于 $1$ 的概率有 $abs(lambda_(max)(H) - 2) <= N^(-2/3 + epsilon)$。
]
#proof[在间距 $N^(-6)$ 的二维网格上对误差指数作有限步自举：每一步把指数 $beta$ 改进为 $beta/2 + 5 zeta$，所用的输入是半圆律的二次稳定性、块 Schur 估计与涨落平均；再由预解式的 Lipschitz 稳定性延拓到整个区域。刚性由局部律与半圆分布函数的反演得到，辅助的 Dyson 耦合给出所需的矩估计。]

#theorem[Tracy–Widom 边缘普适性][
记 $F_2$ 为由 Airy 核的 Fredholm 行列式给出的分布函数，$F_1$ 为由 Ferrari–Spohn 的 Hankel 型 Airy 行列式给出的分布函数。则对满足一致 $(4+epsilon)$ 阶矩界的渐近广义 Wigner 系综，
$ lim_(N -> infinity) bb(P)(N^(2/3)(lambda_(max)(H_N) - 2) <= s) = F_beta(s), $
其中实对称情形 $beta = 1$，复厄米情形 $beta = 2$。次指数尾的系综与下边缘情形得到同样的极限。
]
#proof[强局部律与刚性把问题化为光滑边缘计数函数的期望；借由两阶段 Lindeberg 替换将一般系综与高斯系综逐坐标比较，而高斯系综的极限由 Airy 行列式的展开给出。]

四阶矩条件是最优的。

#example[重尾反例][
设 $alpha in (2, 4)$，取方差为 $1$、尾指数为 $alpha$ 的对称 Pareto 分布，令 $H_N$ 为对角为零、非对角元独立同分布于该分布的实对称矩阵（复厄米情形类似）。则 $H_N$ 满足广义 Wigner 的方差上下界条件，但四阶矩发散；最大非对角元的尺度为
$ a_N = t_alpha 2^(-1/alpha) N^(2/alpha - 1/2), quad t_alpha = sqrt((alpha - 2)/alpha), $
最大特征值由最大元素支配，因而不服从 Tracy–Widom 极限。
]
