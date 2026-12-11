== 矩、矩不等式与矩问题

设 $(Omega, P)$ 为概率空间。实值随机变量 $X$ 的 $n$ 阶中心矩为 $integral (X - integral X dif P)^n dif P$，方差即二阶中心矩。Pearson 峰度是四阶中心矩与方差平方之比，超额峰度为其减去 $3$。峰度在非退化仿射变换下不变，由 Cauchy–Schwarz 不等式不小于 $1$；高斯分布取到 $3$，对称 Rademacher 分布取到 $1$，自由度 $r > 4$ 的 $t$ 分布取到 $(3r - 6)/(r - 4)$。

#definition[累积量与指数 Orlicz 范数][
若矩母函数 $M(t) = integral e^(t X) dif P$ 在原点的邻域内有限，则 $K(t) = log M(t)$ 称为累积量生成函数，$K$ 在 $0$ 处的 $n$ 阶导数称为 $n$ 阶累积量。对 $alpha > 0$，指数 Orlicz 范数 $norm(X)_("psi"_alpha)$ 是使 $integral (e^((abs(X)/c)^alpha) - 1) dif P <= 1$ 成立的最小正数 $c$。
]

当 $alpha = 2$ 时，$norm(X)_("psi"_2) <= K$ 蕴含 $integral X^2 dif P <= (log 2) K^2$，而中心化的 $X$ 满足以 $2 K^2$ 为方差代理的次高斯矩母函数界。最优次高斯方差代理是合法参数的下确界，它总不小于方差，且在变量几乎必然取值于 $[a, b]$ 时不超过 $((b - a)/2)^2$。代理恰等于方差者称为严格次高斯，高斯分布与对称 Rademacher 分布属于此类，指数分布的最优代理则为无穷大。

#theorem[Hilbert 空间中的 Rosenthal 不等式][
设 $H$ 为实 Hilbert 空间，$(X_i)_(i in s)$ 为取值于 $H$ 的有限个相互独立、中心化的随机变量，且 $X_i in L^p(P)$，$p >= 2$。则 $norm(sum_(i in s) X_i)_p$ 不超过 $C_p$ 与 $norm((sum_(i in s) norm(X_i)^2)^(1/2))_p$ 及 $(sum_(i in s) norm(X_i)_p^p)^(1/p)$ 之和的乘积，其中 $C_p = sqrt(p (p - 1) 2^(p - 2))$，特别地 $C_2 = sqrt(2)$。
]
#proof[
独立性与中心化使不同分量的内积的期望为零，故平方范数的期望等于各分量平方范数期望之和，即 $L^2$ 勾股恒等式。对 $p$ 阶矩展开平方范数的幂并逐项使用 Hölder 不等式，再用独立性控制平方和的范数，即得所述常数。
]

对可数族，沿有限部分和的 $L^2$ 极限、$L^p$ 极限或几乎必然穷尽取极限，结论保持成立。Lowther 不等式给出另一种无维度控制的比较：若 $(X_i)_(i in s)$ 相互独立且对称，$f$ 在 $[0, infinity)$ 上非减、凹且 $f(0) = 0$，则 $integral f(sqrt(sum_i X_i^2)) dif P$ 不超过常数 $(1/sqrt(2) - 1/4)^(-1)$ 与 $integral f(abs(sum_i X_i)) dif P$ 之积；去掉独立性、对称性或凹性中任一条，结论都不再成立。

高斯族的矩由配对结构完全决定。中心化联合高斯族的乘积矩等于对指标集的一切配对求和的协方差乘积，这一 Isserlis–Wick 公式对高斯测度的连续线性泛函同样成立。对均值为 $m$、协方差为 $C$ 的真复高斯向量，$integral z_i overline(z_j) dif P = m_i overline(m_j) + C_(i j)$，中心化情形的四阶混合矩为 $C_(i j) C_(k l) + C_(i l) C_(k j)$。

#theorem[整数值随机变量的最小方差][
设 $X in L^2(P)$ 几乎必然取整数值，期望为 $rho$，并写 $rho = floor(rho) + theta$，$0 <= theta < 1$。则方差不小于 $theta (1 - theta)$，等号成立当且仅当 $X$ 的分布是以 $1 - theta$ 与 $theta$ 为质量分别置于 $floor(rho)$ 与 $floor(rho) + 1$ 的两点分布。
]

只需对每个整数 $k$ 验证 $theta (1 - theta) + (1 - 2 theta)(k - rho) <= (k - rho)^2$ 并取期望；等号情形要求质量只落在 $floor(rho)$ 与 $floor(rho) + 1$ 上。

矩问题的表示一侧由 Riesz–Haviland 定理刻画：闭集 $K subset bb(R)^d$ 上的线性泛函可由支集在 $K$ 内的测度表示，当且仅当它在 $K$ 上逐点非负的多项式锥上非负。该结论可推广到有限生成交换实代数的特征空间，且表示测度之集在弱拓扑下紧。

#theorem[Richter–Tchakaloff 定理][
设 $mu$ 为可测空间 $X$ 上的任意测度（不必有限或 $sigma$ 有限），$V$ 为由 $mu$ 可积函数组成的有限维实子空间。则存在至多 $op("dim") V$ 个点及正权重，使每个 $v in V$ 的积分等于这些点处取值的加权和；若 $mu$ 的支集在 $S$ 内，则这些点可取自 $S$。
]

把 $x$ 映到 $V$ 的一组基在 $x$ 处的取值所成的向量，其积分属于该向量场的凸包，再取凸组合的重心坐标即得结论。对有限个矩约束，Richter–Rogosinski 定理给出至多 $d + 1$ 个原子的精确匹配，Winkler 定理则断言矩等式约束集的中点极点具有至多 $m + 1$ 个点的支集。Stieltjes 矩序列的表示测度则满足 Markov–Stieltjes 交错不等式。

解析一侧由 Lukacs 定理刻画。若有限 Borel 测度的特征函数在 $(-r, r)$ 上与一个在原点开圆盘内复可微的函数重合，则先由 Fatou 引理得到二阶矩有限，归纳可得各阶矩有限与 $abs(u) < r$ 上的指数可积性；解析延拓给出 $f(z) = integral e^(upright("i") z x) dif nu$。若特征函数在原点邻域内与高斯分布的特征函数重合，则测度就是该高斯分布。

#theorem[Krein 矩不定性判别][
设 $mu$ 为 $bb(R)$ 上具有各阶有限矩的概率测度，且 $mu$ 控制一个密度 $h$ 处处严格为正的 Lebesgue 绝对连续测度，$h$ 满足 $integral abs(log h(x))/(1 + x^2) dif x < infinity$ 并具有 $e^(-sqrt(abs(x)))$ 型的次指数衰减。则 $mu$ 不是矩确定的。
]

证明构造上半平面的外函数，取其沿水平线的弱 $L^2$ 边界值，得到被 $h$ 控制、各阶矩皆为零的非零函数；密度为 $e^(-sqrt(abs(x)))/4$ 的测度是其实例，而单点测度说明严格正性条件不可去。半直线上的相应判别及多元的 Jacobi–Prestel、Nussbaum 定理给出同一主题的其他版本。

其余结果沿同一主题展开：均值—标准差风险泛函在 $alpha >= 0$ 时是凸的与次可加的，其对偶权重均值为 $1$、方差为 $alpha^2$；独立非负整数值对的联合概率母函数分解为边缘母函数之积；非负独立和的负阶矩由 Gamma–Laplace 表示给出，部分和的 Cesàro 均值趋于 $mu > 0$ 时，$n^alpha integral (sum_(k < n) Y_k)^(-alpha) dif P$ 趋于 $mu^(-alpha)$；多元累积量在指数可积域内部实解析。
