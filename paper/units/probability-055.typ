== 球面对称分布的径向律与高斯矩演算

设 $E$ 为 $d$ 维实内积空间，$S$ 为其单位球面，$nu$ 为 $S$ 上的均匀概率测度。$nu$ 的各阶矩都是显式的：二阶矩给出 $integral_S u_i u_j dif nu(u) = delta_(i j) / d$，而四阶矩由指标的两两配对完全决定。

#theorem[球面四阶矩][对任意指标 $i, j, k, l$，
$ integral_S u_i u_j u_k u_l dif nu(u) = (delta_(i j) delta_(k l) + delta_(i k) delta_(j l) + delta_(i l) delta_(j k)) / (d (d + 2)) $。
特别地，$ integral_S chevron.l u, M u chevron.r dif nu(u) = op("tr")(M) / d $，而矩阵值恒等式 $ integral_S chevron.l u, M u chevron.r u u^"T" dif nu(u) = (M + M^"T" + op("tr")(M) 1) / (d (d + 2)) $ 只通过对称化与迹出现。]

#proof[把 $S$ 上的积分换成球极坐标下高斯测度的积分，再用高斯坐标的独立性与 Wick 配对；子空间上的相应公式由正交投影化归到全空间。]

标准高斯测度 $gamma_d$ 可按半径与方向分解。

#theorem[高斯测度的球极分解][在 $E$ 上，标准高斯向量可写成 $X = R v$，其中方向 $v$ 服从 $nu$，半径 $R$ 服从自由度为 $d$ 的卡方律，二者独立；即
$ integral_E f(x) dif gamma_d(x) = integral_S integral_0^infinity f(r v) chi_d(r) dif r dif nu(v) $。
协方差为 $L L^"T"$ 的多元高斯律是 $gamma_d$ 在仿射映射 $z mapsto mu + L z$ 下的推前，因而同样具有球极坐标下的积分公式与事件概率公式。]

半径的分布在低维时就是熟知的 Rayleigh 律与 Rice 律。

#definition[Rayleigh 分布与 Rice 分布][设 $sigma > 0$。Rayleigh 分布是 $(0, infinity)$ 上密度为 $f_sigma(x) = (x / sigma^2) exp(-x^2 / (2 sigma^2))$ 的概率测度。Rice 分布另有非中心参数 $nu >= 0$，其密度为 $ (x / sigma^2) exp(-(x^2 + nu^2) / (2 sigma^2)) I_0 (x nu / sigma^2) $，其中 $I_0$ 是零阶修正 Bessel 函数。]

Rayleigh 分布就是自由度为 $2$ 的卡方律，也是形状参数为 $2$ 的 Weibull 律；当 $nu = 0$ 时 Rice 分布退化为 Rayleigh 分布，一般情形下它是自由度为 $2$ 的非中心卡方律。Rayleigh 分布的众数在 $sigma$ 处严格唯一，均值为 $sigma sqrt(pi / 2)$，方差为 $(2 - pi / 2) sigma^2$；实幂 $x^q$ 可积当且仅当 $q > -2$。Rice 分布的二阶矩为 $nu^2 + 2 sigma^2$，均值至少为 $nu$，且 $integral (x - nu)^2 dif mu <= 2 sigma^2$；其均值与方差由半阶 Laguerre 函数 $L_(1/2)(-nu^2 / (2 sigma^2))$ 显式给出。

三维球面上的随机游走给出另一类球面对称律。

#theorem[球面随机游走的径向密度][设 $X_1, dots, X_n$ 独立且均匀分布于 $bb(R)^3$ 的单位球面，$S_n = sum_i X_i$。当 $n >= 3$ 时，$S_n$ 关于三维勒贝格测度绝对连续，其径向密度 $g_n$ 为偶函数，整体连续，在 $abs(r) >= n$ 处为零，在 $0 <= abs(r) < n$ 上严格为正；$S_n$ 的特征函数为 $"sinc"(norm(t))^n$。]

#proof[对一步的球面积分作 Fourier 反演，得到特征函数为 $n$ 次幂；密度由反演积分给出，分段多项式表达式与振荡积分表达式逐点相同。]

$n = 2$ 时密度为 $(8 pi norm(z))^(-1)$，支集为半径 $2$ 的开球；$n >= 3$ 时拓扑支集恰为半径 $n$ 的闭球，向量求和映射在非共线的点处是浸没。给定和 $y$ 的条件分布可取成 $O(3)$ 等变、随 $y$ 弱连续的概率测度族，从而给出乘积球面测度沿求和映射的连续 Tjur 分解。

复高斯向量的四阶矩具有同样干净的配对结构。

#proposition[真复高斯的四阶矩][设 $z$ 为标准真复高斯向量，$u^"H"$ 表示共轭转置。则
$ bb(E)[abs(u^"H" z)^2 abs(v^"H" z)^2] = norm(u)^2 norm(v)^2 + abs(u^"H" v)^2 $，
更一般的四因子半双线性 Wick 恒等式以及带平移、正交切片分解的变体由同一递推得到。]

#proof[利用单位模旋转的反不变性消去含奇数个共轭因子的项，再把余下的项按配对方式求和。]

高斯二次型的分布则由伽马混合级数显式给出。

#theorem[Ruben 级数][设 $Y_i$ 独立且服从标准正态分布，$Q = sum_i lambda_i (Y_i + eta_i)^2$，$beta > 0$ 且 $abs(1 - beta / lambda_i) < 1$。则 $Q$ 具有勒贝格密度 $sum_(k >= 0) a_k g_k$，其中 $g_k$ 是形状为 $n / 2 + k$、率为 $1 / (2 beta)$ 的伽马密度，系数 $a_k$ 由 $a_0 = exp(-sum_i eta_i^2 / 2) product_i sqrt(beta / lambda_i)$ 及卷积型递推确定；该级数绝对收敛、逐点非负，且 $sum_k a_k = 1$。]

其余各族的结论可归为几条统一的现象。密度收敛方面，Scheffé 引理说：非负可积密度几乎处处收敛且积分收敛时，$L^1$ 差趋于零，相应的概率测度弱收敛。把它用于均值 $-lambda t$、方差 $t + c$ 的正态在区间上截断的密度，即得它按 $L^1$ 收敛于截断指数密度，乘积情形逐坐标成立。同类的截断律还有对称区间截断的 Laplace 分布，其密度是截断的 Laplace 密度除以 $1 - exp(-s / b)$，均值为 $mu$，二阶中心矩严格小于 $2 b^2$；以及条件于欧氏球的截断高斯坐标边缘及其尺度混合，其分位数随混合权重单调。

矩与变换方面：两个独立 $U(0, 1)$ 变量之差有帐篷密度 $max(1 - abs(z), 0)$，绝对间距有密度 $2 (1 - r)$，其均值为 $1 / 3$、方差为 $1 / 18$；半圆律的偶数阶矩是 Catalan 数、奇数阶矩为零，矩收敛加上紧支集即推出弱收敛；以计数 $k$ 加权的尺寸偏倚把 Poisson 律变成其后继律，并满足复合 Poisson 的 Mecke 分解；Steinhaus 随机乘法函数满足特征正交性，其 $2 k$ 阶矩等于指标乘积相等的 $k$ 元组对的数目。

绝对连续性与构造方面：多元 $alpha$-稳定律集中在谱测度支撑所张成的子空间上，谱 Gram 行列式非零时它在该子空间上绝对连续；对几乎处处的 $c in (1 / 2, 1)$，对称 Bernoulli 卷积关于勒贝格测度绝对连续；统一偏正态密度在 Schur 补正定时严格为正，其尺度混合给出偏 $t$ 分布；白噪声是缓增分布空间上由 $L^2$ 因子分解得到的中心高斯测度，其特征泛函为 $exp(-A(s, s) / 2)$。此外，广义均匀比法给出由核函数与指数 $r$ 决定的区域、包围矩形以及到目标密度的推前，移位几何分布之和则满足指数型尾界。
