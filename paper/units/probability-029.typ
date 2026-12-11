== 凸距离、乘积空间上的集中与向量值 Bernstein 不等式

设 $iota$ 为有限指标集，$(alpha_i, mu_i)$ 为概率空间，记 $X = product_(i in iota) alpha_i$ 与 $mu = product_(i in iota) mu_i$。对 $x, y in X$，令 $Delta(x, y) = lr(\{ i in iota | x_i != y_i \})$ 为不一致坐标集，并以 $delta(x, y) in bb(R)^iota$ 表示其示性向量。

#definition[凸距离与扩大集][
对 $x in X$ 与 $A subset X$，定义
$ d_T(x, A) = sup_(w in bb(R)_+^iota, sum_(i in iota) w_i^2 <= 1) inf_(y in A) sum_(i in Delta(x, y)) w_i . $
当 $A$ 非空时该值有限，且对任意 $y in A$ 不超过 $x$ 与 $y$ 的汉明距离的平方根。集合 $A$ 的 $t$-扩大集为 $A_t = lr(\{ x in X | d_T(x, A) <= t \})$。
]

凸距离具有原对偶刻画：$d_T(x, A)$ 等于不一致向量族 $lr(\{ delta(x, y) | y in A \})$ 的凸包中向量欧氏范数的下确界，并且当 $A$ 非空时该下确界由凸包中唯一的向量达到。对乘积矩形 $A = product_(i in iota) B_i$，有 $d_T(x, A)$ 等于 $x$ 落在矩形之外的坐标个数的平方根。这一几何刻画是下列浓度不等式的核心。

#theorem[凸距离的浓度不等式][
设每个 $alpha_i$ 为标准 Borel 空间。则对任意可测集 $A subset X$ 与 $t >= 0$，
$ mu(A) mu(lr(\{ x in X | d_T(x, A) >= t \})) <= exp(-t^2 / 4) . $
]

#proof[
对紧集 $K$ 先证明指数矩不等式 $mu(K) integral exp(d_T(x, K)^2 / 4) dif mu <= 1$，再由测度的紧内正则性过渡到一般可测集。证明沿坐标个数归纳：单点指标集与乘积矩形是基例，归纳步依赖次水平集与凸包之间的凸 Lipschitz 几何引理。
]

#theorem[凸 Lipschitz 函数的中位数集中][
设 $mu$ 支撑在乘积盒 $B = product_(i in iota) [a_i, b_i]$ 上，各坐标直径不超过 $D > 0$，$f : bb(R)^iota -> bb(R)$ 可测、凸，且关于欧氏范数 $L$-Lipschitz。则对 $f$ 的任一中位数 $m$ 与 $s >= 0$，
$ mu(lr(\{ f <= m \})) mu(lr(\{ m + s <= f \})) <= exp(-s^2 / (4 L^2 D^2)) , $
下尾 $mu(lr(\{ f <= m - s \})) mu(lr(\{ m <= f \}))$ 满足同一界，因而得到围绕中位数的两侧高斯型尾部估计；在单位立方体上取 $D = 1$。
]

#proof[把 $f$ 的次水平集代入凸距离不等式，并利用次水平集到 $f$ 的凸 Lipschitz 几何引理把函数值偏差转化为凸距离的下界。]

#theorem[两级不等式与非均匀差分][
若可测集 $E_1, E_2$ 互不相交，且分别落在 $A_(s_1)$ 与 $A_(s_2)$ 的补集中，则乘积 $mu(A) mu(E_1) mu(E_2)$ 有只依赖于 $s_1, s_2$ 的高斯型指数上界。特别地，若 $f(x) <= f(y) + sum_(i in Delta(x, y)) w_i(x)$，其中 $w_i(x) >= 0$ 且 $sum_(i in iota) w_i(x)^2 <= c$，则对任一中位数 $M$ 与 $t >= 0$，
$ mu(lr(\{ t <= abs(f - M) \})) <= 2 exp(-t^2 / (4 c)) . $
]

#proof[沿树状结构逐坐标暴露，用两层扩大集给出凸距离的下界，再代入两级不等式；单层情形与上下尾形式由同一论证得到。]

#proposition[凸距离与凸性假设的必要性][
对每个 $t >= 3$ 及充分大的 $m$，布尔超立方体 $lr(\{0, 1\})^(2 m)$ 上的半立方体 $H = lr(\{ y | sum_i y_i <= m \})$ 给出反例：在均匀乘积测度下，把凸距离换成汉明距离、甚至其平方根，指数集中不等式均不成立；另一方面，到嵌入半立方体的欧氏距离函数在 $[0, 1]^(2 m)$ 上全局 $1$-Lipschitz、中位数为 $0$ 但非凸，它同样破坏凸 Lipschitz 集中不等式。
]

#theorem[Hilbert 空间中的 Bernstein 型不等式][
设 $H$ 为可分实 Hilbert 空间，$(X_i)_(i in s)$ 相互独立且均值为零。若对一切 $p >= 2$ 有 $integral norm(X_i)^p dif P <= (p! / 2) sigma_i^2 L^(p - 2)$，则对 $u >= 0$，
$ P(lr(\{ u <= norm(sum_(i in s) X_i) \})) <= 2 exp(-u^2 / (2 (sum_(i in s) sigma_i^2 + L u))) . $
若改为 $norm(X_i) <= mu$ 几乎必然且二阶矩不超过 $sigma^2$，则凸 $1$-Lipschitz 观测的指数矩有同型的 Bernstein 控制，从而得到和的范数围绕其期望的尾部不等式，以及单样本、两样本经验平均的偏差界与显式样本复杂度。
]

#proof[先建立单项的指数矩余项估计，再用光滑化的双曲余弦不等式对独立和作归纳；Pinelis–Gross 情形以凸 $1$-Lipschitz 函数的单步指数矩界代替。]

其余结果沿同一主题展开。次高斯性有两种等价刻画：方差代理的指数矩控制与 $L^p$ 矩增长 $norm(X)_p <= B sqrt(p)$ 互相推出（常数显式），中心化单位方差类在独立高斯扰动下稳定，并由此得到平方指数矩与乘积指数矩的精确高斯因子界，以及按色类或分块独立时的和的尾部界。独立次高斯变量的半正定二次型满足次伽马型上尾不等式，阈值由迹、$op("tr")(A^2)$ 与算子范数给出；经 Gram 矩阵可化为 Hilbert 空间中向量和平方范数的偏差界。球面上，$K$-Lipschitz 的正齐次函数在维数 $d >= 2$ 时有方差代理 $K^2 / (d - 1)$ 的精确次高斯集中，而在 $d = 1$ 时失效；酉群上的 Haar 测度对 Frobenius-Lipschitz 函数给出同型集中，并可精确计算共轭平均。组合结构方面，均匀 $q$-子集与均匀排列上的换元 Lipschitz 观测量满足 Azuma–Hoeffding 型指数尾界，由此得到超几何交集大小与随机诱导超图边数的集中；完全有序 $U$-统计量有 Hoeffding 型次高斯界。加权中心化经验分布函数的上确界满足二阶矩界 $16 sum_i w_i^2$ 与 McDiarmid 型指数尾界，并有 Ottaviani 型极大不等式。形状约束下的单侧分位数界（Cantelli、对称 Chebyshev、Gauss 与 Vysochanskij–Petunin）及其锐性，以及由二进树与正态分位数耦合给出的经验桥 $O(log n / sqrt(n))$ 尾界，构成同一图景的另外两端。
