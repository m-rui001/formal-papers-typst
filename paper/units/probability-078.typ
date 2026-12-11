== 高斯测度的刻画、格点求和与白噪声模型

设 $E$ 为有限维实内积空间。对 $E$ 上的 Borel 概率测度 $mu$，记其特征函数为
$ hat(mu)(s) = integral_E e^(i lr(chevron.l s, x chevron.r)) dif mu(x) $。
拓扑实向量空间之间的连续加法同构自动是实线性的。

#definition[高斯测度][
  概率测度 $mu$ 称为高斯的，若存在 $x_0 in E$ 与半正定算子 $Q$，使得
  $ hat(mu)(s) = exp(i lr(chevron.l x_0, s chevron.r) - frac(1, 2) lr(chevron.l s, Q s chevron.r)) quad (s in E) $。
  在坐标空间上，这等价于 $mu$ 是均值为 $x_0$、协方差矩阵为 $Q$ 的多元高斯测度。
]

设 $alpha$ 为 $E$ 的连续加法自同构，且 $x arrow.r.bar x + alpha x$ 为双射；若 $hat(mu)$ 非负并满足由 $alpha$ 及其对偶自同构给出的 Heyde 方程，则称 $mu$ 满足非负 Heyde 条件。

#theorem[Feldman 非负 Heyde 定理][
  设 $E$ 为有限维实内积空间，$alpha$ 为 $E$ 的连续加法自同构，且 $x arrow.r.bar x + alpha x$ 为双射。若 $E$ 上的概率测度 $mu$ 满足非负 Heyde 条件，则 $mu$ 是对称高斯测度。
]
#proof[
  先把 $alpha$ 升级为实线性同构，并在原点的邻域上由 Heyde 方程得到局部平行四边形恒等式。连续非负函数若在某个球上满足平行四边形恒等式，则在该球上与一个二次型 $f$ 一致，于是在该邻域上 $hat(mu)(s) = exp(-f(s)/2)$。特征函数在原点邻域由二次型决定，故 $mu$ 为高斯测度；又 $hat(mu)$ 非负，故 $mu$ 对称。
]

双射性条件不可去：$alpha = -I$ 时仍有非高斯测度满足相应的 Heyde 恒等式。

#theorem[Lévy–Cramér 分解定理][
  设 $E$ 为第二可数的 Borel 实赋范空间，$mu_1, mu_2$ 为 $E$ 上的概率测度。若卷积 $mu_1 * mu_2$ 是高斯测度，则 $mu_1$ 与 $mu_2$ 都是高斯测度。
]
#proof[
  一维情形先证卷积因子的指数可积域为全直线，因而其复矩母函数是增长阶不超过 2 的整函数。恒等式 $M_1(z) M_2(z) = exp(m z + v z^2 / 2)$ 解析延拓到整个复平面，故 $M_1$ 处处无零点；零自由且阶不超过 2 的整函数迫使 $mu_1$ 为高斯测度。一般情形由拓扑实向量空间上的相应定理给出。
]

由此得到独立随机变量之和服从高斯分布则每个加项都服从高斯分布，以及有限个相互独立加项的版本。一维情形还给出卷积因子的次高斯尾界：若 $mu_1 * mu_2 = cal(N)(m, v)$ 且 $v > 0$，则 $mu_1 lr(\{ x : r <= abs(x - m_1) \}) <= 2 e^(-r^2 / (2 v))$。独立性不可去：在标准高斯空间上取 $X = bb(1)_([-1, 1])$ 与 $Y = bb(1)_(bb(R) without [-1, 1])$，则 $X + Y$ 服从标准高斯分布而 $X$ 与 $Y$ 都不是高斯的。

概率论 Hermite 多项式 $"He"_n$ 满足单项式展开、Feldheim 线性化
$ "He"_n "He"_m = sum_(j=0)^(op("min")(n, m)) binom(n, j) binom(m, j) j! "He"_(n+m-2j) $
以及 Taylor 平移等恒等式。Carlitz 双线性位移核 $Q_(m, k)(x, y; rho)$ 在 $|rho| < 1$ 上满足位移 Mehler 级数与对称性；当 $|rho| >= 1$ 时，相应的对角级数发散。

#proposition[平移各向异性高斯格点级数的上界][
  设 $A$ 为 $k times k$ 正定实矩阵，$t > 0$，$h > 0$，$theta in bb(R)^k$。则格点级数
  $ sum_(z in bb(Z)^k) exp(-t h^2 (z + theta)^top A (z + theta)) $
  不超过各向异性高斯积分 $frac((pi / t)^(k / 2), sqrt(op("det")(A)))$ 与 $h^(-k) exp(t h^2 op("tr")(A) / 12)$ 的乘积；当 $t h^2 op("tr")(A) <= 12$ 时，后一因子可换成 $1 + t op("tr")(A) h^2 / 6$。
]
#proof[
  把每个格点项与以该格点为中心、边长 $h$ 的立方体上的积分比较。二次型在中心立方体上的平均等于中心处的值加上 $h^2 op("tr")(A) / 12$，由指数函数的凸性即得修正因子。各向异性高斯积分由谱分解得到。
]

对独立 Rademacher 变量 $r_i$ 与 $bb(R)^k$ 中的向量 $z_i$，归一化 Rademacher 和的高斯二次核期望可由余弦乘积恒等式化为标准高斯向量二次型的期望，从而得到非渐近下界 $op("det")(I + 2 t T)^(-1 / 2)$，其中 $T = frac(1, n) sum_i z_i z_i^top$ 为经验 Gram 矩阵；在 $norm(z_i)^2 <= b$ 时，再由迹–行列式不等式得到只含 $b, t, k$ 的显式下界。

对有限族实数 $(x_j)_(j in iota)$，记使 $sum_(j in A) x_j$ 取最大值的 $k$ 元子集全体为 $cal(A)_k(x)$。随机打破平局是指先在 $cal(A)_k(x)$ 中均匀选取子集，再在其中均匀选取一个指标。当各族变量联合高斯且各分量方差为 1 时，用高斯残差投影与单调切片权重可写出所得替代量的 Lebesgue 密度分解，由此得到反集中界。

#corollary[高斯次序统计量的维数无关反集中][
  设 $(X_j)_(j in iota)$ 为有限族联合高斯随机变量，各分量方差为 1，相关结构任意（协方差可奇异）。则第 $k$ 大的分量满足 Lévy 型反集中界：存在只依赖于 $k$ 的常数 $C_k$，使该分量落入任一长为 $r$ 的区间的概率不超过 $C_k r$。
]
#proof[
  用残差投影把第 $k$ 大的分量表示为切片事件上的单调函数并分解其密度，再用 Mills 比的倒数界控制一维高斯尾部，即得与族的大小及相关结构无关的界。
]

最后考虑路径空间 $C([0, 1], bb(R))$ 上的高斯白噪声模型。对可积的回归函数 $f$，令 $I(f)(t) = integral_0^t f(s) dif s$，并令 $P_(sigma, f)$ 为 $sigma W + I(f)$ 的分布，其中 $W$ 为标准 Wiener 测度。则其增量 $gamma(t) - gamma(s)$ 服从均值为 $integral_s^t f$、方差为 $sigma^2 (t - s)$ 的高斯分布。记 Hellinger 亲和度为 $rho$；它对拉回的 σ-代数不变，对有限乘积测度具有乘法性，并沿生成 σ-代数的递增滤过收敛，一维高斯测度的亲和度为 $exp(-(m_1 - m_2)^2 / (8 v))$。

#theorem[Cameron–Martin–Hellinger 公式][
  设 $sigma != 0$，$f, g in L^2([0, 1])$。则
  $ rho(P_(sigma, f), P_(sigma, g)) = exp(-frac(1, 8 sigma^2) integral_0^1 (f(s) - g(s))^2 dif s) $，
  相应的平方 Hellinger 距离为 $1 - exp(-frac(1, 8 sigma^2) integral_0^1 (f(s) - g(s))^2 dif s)$。
]
#proof[
  二进增量映射把 $P_(sigma, f)$ 推前为有限乘积高斯测度，其亲和度由一维公式与乘积乘法性显式给出。由亲和度对拉回的不变性以及沿二进滤过的鞅收敛，取极限即得所述公式。
]

噪声为零且两条漂移路径不同时，相应两测度互相奇异。取 $sigma = 1 / sqrt(n)$ 即得样本量为 $n$ 的版本。
