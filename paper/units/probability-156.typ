== 整直线上的乘性随机热方程

设 $alpha > 0$。一维热方程 $partial_t u = frac(alpha, 2) partial_(x x) u$ 在 $bb(R)$ 上的基本解为
$ G_alpha(t, x) = (2 pi alpha t)^(-1/2) exp(-frac(x^2, 2 alpha t)) $，当 $t > 0$ 时严格为正且空间总质量为 $1$；它满足 Chapman–Kolmogorov 恒等式
$ integral_(bb(R)) G_alpha(s, x - y) G_alpha(t, y) dif y = G_alpha(s + t, x) $。
由此定义热传播算子 $ (P_t^alpha f)(x) = integral_(bb(R)) G_alpha(t, x - y) f(y) dif y $。
对次指数增长的连续初值 $z_0$，即存在 $C, kappa >= 0$ 使 $abs(z_0(x)) <= C exp(kappa abs(x))$，轨道 $t |-> P_t^alpha z_0$ 在 $[0, T] times bb(R)$ 上连续。

#definition[整直线温和解与窄楔温和解][
设 $xi$ 为 $(0, infinity) times bb(R)$ 上的时空白噪声，$J$ 为由它驱动的适应 Walsh 随机积分，$lambda in bb(R)$。整直线温和解是指取值于 $C([0, T], C(bb(R)))$ 的随机过程 $Z$，满足
$ Z(t, x) = (P_t^alpha z_0)(x) + lambda integral_0^t integral_(bb(R)) G_alpha(t - s, x - y) Z(s, y) xi(dif s, dif y) $。
窄楔温和解是指取值于 $C((0, T], C(bb(R)))$ 的过程，满足同一等式，但以 $G_alpha(t, x)$ 取代热传播项，并以 $delta_0$ 为初始迹。
]

热核的平方与指数权估计给出了 Duhamel 项的先验控制；带指数权的 Volterra 压缩不等式（分别对应整直线核 $(t - s)^(-1/2)$ 与窄楔核 $sqrt(t) ((t - s) s)^(-1/2)$）以及偶数阶矩估计，使 Picard 迭代在 $L^{2m}$ 中收敛。

#theorem[存在性与矩估计][
在任一携带适应 Walsh 积分的概率空间上，整直线温和解存在，且对 $m = 7$ 有
$ sup_(t in [0, T]) bb(E)[Z(t, x)^(2m)] <= C exp(a abs(x)) $；
窄楔温和解存在，且满足高斯包络估计
$ bb(E)[Z(t, x)^(2m)] <= B G_alpha(t, x)^(2m) $。
]

证明思路是 Picard 迭代：迭代序列在加权 $L^{2m}$ 中一致有界，差分由 Volterra 压缩不等式控制，再由 Fatou 引理把界传到极限。所得解在每个紧盒 $[epsilon, T] times [-K, K]$ 上 $L^2$ 一致连续；配合 $[0, 1]^2$ 上的二进链式 Kolmogorov–Chentsov 定理与可数有理点上确界，得到连续修正。整直线情形下，若两解具有次指数二阶矩增长，则逐轨道唯一；窄楔情形亦然。解还满足时间平移半流（cocycle）恒等式。

Martingale 问题以空间配对 $lr(chevron.l f, phi chevron.r) = integral_(bb(R)) f(x) phi(x) dif x$ 表述：线性泛函 $M_t(phi)$ 与补偿二次泛函 $Q_t(phi)$ 都是鞅。

#theorem[温和解与鞅解的等价及分布唯一性][
具有次指数连续初值的整直线温和解恰为 Bertini–Giacomin 鞅解；窄楔温和解在正时间上给出相应的线性与二次鞅，并在 $t arrow.r 0$ 时以 $L^2$ 意义收敛到 Dirac 初始迹。任两个（可在不同概率空间上的）整直线温和解具有相同的路径分布；窄楔温和解亦然。
]

证明思路为双向的。正向由 Itô 等距与热核估计直接计算二次变差。反向则用截断的后向热核测试函数 $chi_R(y) G_alpha(t + delta - s, x - y)$，先在紧区间上作二进望远镜求和，再令截断半径趋于无穷、$delta arrow.r 0$，得到全直线上的 Duhamel 恒等式；所构造的正交随机积分由 Lévy 特征刻画识别为时空白噪声。分布唯一性则由夹断的时空网格离散格式给出：有限多个 $L^2$ 测试函数对白噪声的取值具有与具体实现无关的联合分布，而网格格式可在任意两个 Walsh 概率空间上同时实现，故有限维分布一致。

#theorem[比较原理与严格正性][
设整直线温和解的初值几乎必然非负，且满足 $bb(E)[Z(0, y)^2] <= C_0 exp(c_0 abs(y))$。则 $Z(t, x) >= 0$ 对所有 $(t, x) in [0, T] times bb(R)$ 同时几乎必然成立，并且二阶矩增长界沿时间传播。若 $Z_1(0, y) <= Z_2(0, y)$ 几乎必然成立，则 $Z_1(t, x) <= Z_2(t, x)$ 同时几乎必然成立。若初值连续、次指数、非负且不恒为零，则 $Z(t, x) > 0$ 在 $(0, T] times bb(R)$ 上几乎必然成立；窄楔解同样在 $(0, T] times bb(R)$ 上几乎必然严格为正。
]

证明思路是把噪声在空间上截断并磨光，用常系数比较得到非负性与比较原理，再取极限；严格正性则借助梯形初值经热传播后的统一正下界与噪声的局部小涨落估计。条件是尖锐的：去掉初值非平凡性时零解不严格为正；$alpha = lambda = 0$ 时紧支非负鼓包给出常值解；增长条件也不能去掉，$exp(x^2)$ 不满足次指数增长界。

#remark[基本情形][
当 $lambda = 0$ 时，$Z(t, x) = exp(x + frac(alpha t, 2))$ 既是整直线温和解也是鞅解，$G_alpha(t, x)$ 是严格为正的窄楔解；对任意 $alpha, lambda$，零初值给出零解。
]
