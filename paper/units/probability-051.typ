== 指数分布的变体与若干分布族的结构

设 $r > 0$，以 $op("Exp")(r)$ 记速率为 $r$ 的指数分布，其分布函数在 $x >= 0$ 处等于 $1 - e^(- r x)$。本节考察由指数分布经截断、变换与取极值得到的若干分布族，并给出指数次序统计量的表示。

#definition[截断指数分布与对数伽马分布][设 $r > 0$、$W > 0$。把 $op("Exp")(r)$ 条件化在 $(0, W)$ 上，得到上截断指数分布，其密度为 $ f_(r, W)(x) = frac(r e^(- r x), 1 - e^(- r W)) quad (0 < x < W) $，在其余点处取 $0$。又设 $alpha > 0$、$beta > 0$：形状为 $beta$、速率为 $alpha$ 的伽马分布在 $t mapsto e^(- t)$ 下的推前称为对数伽马分布，它支于 $[0, 1]$，在 $(0, 1)$ 上的密度为 $ frac(alpha^beta, Gamma(beta)) (- op("log") x)^(beta - 1) x^(alpha - 1) $。]

截断指数分布的均值为 $ 1/r - frac(W e^(- r W), 1 - e^(- r W)) $。对数伽马分布在 $alpha + q > 0$ 时有 $q$ 阶矩 $ (alpha / (alpha + q))^beta $，故其方差为 $ (alpha / (alpha + 2))^beta - (alpha / (alpha + 1))^(2 beta) $，而 $x mapsto x^c$（$c > 0$）把参数为 $(alpha, beta)$ 的对数伽马分布变为参数为 $(alpha/c, beta)$ 的对数伽马分布。参数越界时上述测度均取为零测度。

#theorem[指数化分布与最大值][设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，$alpha > 0$，记其分布函数为 $F_mu$。由分布函数 $F_mu^alpha$ 生成的 Lebesgue–Stieltjes 测度记作 $mu^alpha$。则 $mu^alpha$ 是概率测度，$mu^1 = mu$，并且 $(mu^alpha)^beta = mu^(alpha beta)$（$beta > 0$）；当 $alpha = d$ 为正整数时，$mu^d$ 恰为 $d$ 个独立 $mu$ 分布随机变量最大值的分布。]

#proof[$u mapsto u^alpha$ 把 $[0, 1]$ 映入自身并保持端点与单调性，故 $F_mu^alpha$ 仍是分布函数；幂的复合给出指数相乘，最大值的分布由独立性直接算出。]

此外，若 $alpha >= 1$，则 $F_(mu^alpha)(x) <= F_mu(x)$ 对一切 $x$ 成立；若 $0 < alpha <= 1$，则不等号反向。广义分位数满足 $ F_(mu^alpha)^(-1)(u) = F_mu^(-1)(u^(1/alpha)) $（$u in [0, 1]$）。

取 $mu = op("Exp")(r)$ 即得指数化指数分布，其密度为 $ alpha r (1 - e^(- r x))^(alpha - 1) e^(- r x) $（$x > 0$）；把底分布换成 Weibull 分布则得到三参数的指数化 Weibull 分布，其分布函数为 $(1 - e^(- b x^a))^theta$，并在 $a <= 1$、$theta <= 1$ 时具有递减失效率。

#theorem[指数次序统计量的 Rényi 表示][设 $n >= 1$、$r > 0$，$X_0, dots, X_(n-1)$ 独立同分布于 $op("Exp")(r)$，其降序排列记作 $X_((0)) >= dots >= X_((n-1))$。则 $ (X_((k)))_(k < n) tilde.eq (sum_(j >= k) X_j / (j + 1))_(k < n) $。因此对任意系数 $c_k$，加权和 $sum_k c_k X_((k))$ 与独立加权和 $sum_k (frac(1, k + 1) sum_(j <= k) c_j) X_k$ 同分布。]

#proof[把间距按 $1/(j+1)$ 缩放再作部分和，所得线性变换的行列式为 $(n!)^(-1)$；指数分布的尺度不变性说明缩放后的间距仍独立同分布于 $op("Exp")(r)$。]

由此可得降序次序统计量的线性组合的期望、方差与 Chebyshev 型集中界。特别地，$L$ 个独立 $op("Exp")(r)$ 变量的最大值的密度为 $ L r e^(- r x) (1 - e^(- r x))^(L - 1) $，其矩母函数在 $t < r$ 时等于 $ L! / product_(l = 1)^L (l - t/r) $，而 $t >= r$ 时指数矩不可积。两个独立的指数时钟竞争时，先响者由 $P(X < Y) = r_0 / (r_0 + r_1)$ 给出。

#proposition[独立指数和的分布函数][设 $M > 0$，$c_0, dots, c_(M-1) > 0$，$X_i$ 相互独立且 $X_i tilde.eq op("Exp")(c_i^(-1))$。则对 $y >= 0$，
$ P(sum_(i < M) X_i <= y) = frac(y^M, (product_(i < M) c_i) M!) "Phi"_2^((M))(1, dots, 1; M + 1; - y / c) $，
其中 $"Phi"_2^((M))$ 为 Lauricella 型级数，并满足 $ abs("Phi"_2^((M))(1, dots, 1; M + 1; z) - 1) <= e^(sum_i abs(z_i)) - 1 $。]

#proof[对卷积个数归纳，卷积积分由单项式区间积分 $ integral_0^y frac((y - z)^A, A!) frac(z^B, B!) dif z = frac(y^(A + B + 1), (A + B + 1)!) $ 展开，余项估计由级数的绝对收敛性给出。]

在伽马一侧，两个独立伽马变量之和的密度由 Kummer 函数给出，率偏移为零时退化为同率伽马分布；多维相关伽马分布与相关的 Nakagami 分布可由一个潜在伽马变量作条件混合得到。

#theorem[单变量阶乘猜想][设 $p in bb(C)[X]$。若对每个整数 $m >= 1$，$p^m$ 的阶乘矩泛函——它把 $sum_k c_k X^k$ 送到 $sum_k c_k k!$——都等于零，则 $p = 0$。]

#proof[由半直线 Laplace 公式，$p^m$ 的阶乘矩等于 $ integral_0^infinity p(t)^m e^(- t) dif t $，即 $p$ 在 $op("Exp")(1)$ 下的 $m$ 阶矩；再对 $p$ 的值域上的复测度应用矩的唯一性，即得 $p$ 恒为零。]

条件 $m >= 1$ 不可减弱：$X - 1$ 的一阶阶乘矩为零，而 $(X - 1)^2$ 的阶乘矩为 $1$。

#remark[指数分布的稳定性][对几乎处处非负的随机变量 $X$ 与 $0 < rho < 1$，缩放后的 $rho X$ 与 $op("Exp")(1)$ 的 Kolmogorov–Smirnov 距离不超过 $1 - rho$；若 $X$、$Y$ 独立、几乎处处非负且 $Y$ 可积，则 $X + Y$ 与 $op("Exp")(1)$ 的距离不超过 $bb(E)[Y]$。一般地，任意两个非负随机变量的 Laplace 变换之差被它们的 Kolmogorov–Smirnov 距离控制。]

#theorem[Cramér 分解定理][设 $mu_1$、$mu_2$ 是 $bb(R)$ 上的 Borel 概率测度。若卷积 $mu_1 * mu_2$ 为高斯测度，则 $mu_1$、$mu_2$ 均为高斯测度；有限维实内积空间上的 Borel 概率测度也满足同一结论。]

#proof[特征函数把卷积化为乘积，取对数后比较二阶导数所给出的正定二次型，可推出两个因子各自为高斯型。]

高斯假设不可换成别的稳定律：参数为 $1$ 与 $2$ 的两个 Poisson 测度的卷积仍是 Poisson 测度，而两者都不是高斯。

在计数分布一侧，$bb(N)$ 上具有有限二阶矩的概率测度所能实现的均值—方差对，恰好是满足 $mu >= 0$、$mu = 0$ 时 $sigma^2 = 0$ 且 $sigma^2 >= (mu - floor(mu))(1 - mu + floor(mu))$ 的那些对，并且每个可行的对都可由四类分布显式构造。$bb(N)$ 上概率测度的弱收敛等价于全变差收敛、单点质量收敛与上尾概率收敛，概率母函数在 $(0, 1)$ 内某点邻域上的逐点收敛即已足够。Dirichlet 分布的坐标对数矩由 digamma 函数给出，其微分熵有 Gamma 函数闭式；椭球对称分布的一维投影则是球对称分布的尺度变换。

