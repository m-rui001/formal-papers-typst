== Rényi 熵、Rényi 散度与熵幂不等式

设 $p$ 是集合 $X$ 上的概率质量函数。对阶数 $alpha in [0, infinity]$，离散 Rényi 熵定义为
$ H_alpha(p) = frac(1, 1 - alpha) log sum_(x in X) p(x)^alpha $
并在 $alpha = 0$、$alpha = 1$、$alpha = infinity$ 处分别延拓为 Hartley 熵、Shannon 熵与最小熵；把对数换成以 $2$ 为底即得到以比特计的版本。

#definition[离散 Rényi 熵的初等性质][
对任意阶数 $alpha$，$H_alpha(p) = 0$ 当且仅当 $p$ 是点质量；映射 $alpha |-> H_alpha(p)$ 在 $[0, infinity]$ 上反单调；对独立乘积分布，$H_alpha$ 可加；在有限字母表上有 $H_alpha(p) <= log abs(X)$，等号由均匀分布取到。此外，对 $r > 1$ 有夹逼 $H_infinity(p) <= H_r(p) <= frac(r, r - 1) H_infinity(p)$。
]

$alpha = 2$ 的情形即重合熵 $H_2(p) = - log_2 sum_(x in X) p(x)^2$。相应的条件重合熵、重合互信息与带距离阈值的近重合信息，都由二阶 Escort 权重 $rho_2(y) = p(y)^2 / sum_x p(x)^2$ 对逐点重合概率加权平均得到。

以下设 $(X, cal(X))$ 为可测空间，$mu$、$nu$ 为 $sigma$-有限测度，$rho$ 为同时控制二者的 $sigma$-有限测度。

#definition[Hellinger 积分与 Rényi 散度][
对 $alpha > 0$、$alpha != 1$，令
$ H_alpha(mu parallel nu) = integral (dif mu / dif rho)^alpha (dif nu / dif rho)^(1 - alpha) dif rho, quad D_alpha(mu parallel nu) = frac(1, alpha - 1) log H_alpha(mu parallel nu). $
阶数 $alpha = 1$ 时取 $D_1$ 为 Kullback–Leibler 散度，$alpha = infinity$ 时取 $D_infinity$ 为最大散度。$H_(1/2)$ 称为 Hellinger 亲和，由它可给出平方 Hellinger 距离与 Pearson 卡方散度。
]

#theorem[Rényi 散度的结构性质][
设 $mu$、$nu$ 为概率测度。对 $alpha in (0, infinity]$，$D_alpha(mu parallel nu) = 0$ 当且仅当 $mu = nu$；当 $0 < alpha < 1$ 时有斜对称性 $(1 - alpha) D_alpha(mu parallel nu) = alpha D_(1 - alpha)(nu parallel mu)$。若把 $mu$、$nu$ 经同一 Markov 核推前为 $mu'$、$nu'$，则 $D_alpha(mu' parallel nu') <= D_alpha(mu parallel nu)$；在乘积测度上 $D_alpha$ 可加。$alpha <= 1$ 时 $D_alpha$ 联合凸，一般阶数下联合拟凸。阶数映射 $alpha |-> D_alpha(mu parallel nu)$ 单调，并在 $0$、$1$、$infinity$ 处分别收敛到 $D_0$、$D_"KL"$ 与 $D_infinity$。
]
#proof[前两条分别由 Hölder 不等式与 Radon–Nikodym 导数的换元给出；数据处理不等式是条件 Jensen 不等式的直接应用，乘积可加性来自 Hellinger 积分的乘法性。单调性归结为幂平均不等式，边界极限由控制收敛定理推出，负阶情形则通过阶数对偶 $H_alpha^"neg"(mu parallel nu) = H_(1 - alpha)(nu parallel mu)$ 归入同一族。]

由此得到 Rényi–Pinsker 不等式 $norm(mu - nu)_"TV"^2 <= 2 D_alpha(mu parallel nu)$、Bretagnolle–Huber 界 $norm(mu - nu)_"TV"^2 / 4 + exp(- D_alpha(mu parallel nu)) <= 1$，以及 Hellinger 距离与全变差之间的 Le Cam 型比较。一维高斯测度的 Hellinger 积分与 Rényi 散度有显式公式，其有限性由方差阈值 $(1 - alpha) v_1 + alpha v_2 > 0$ 决定。

#definition[Sibson 互信息与最大泄露][
设 $mu$ 为 $X$ 上的概率测度，$kappa$ 为 $X$ 到 $Y$ 的 Markov 核。对 $alpha in [0, infinity]$ 令
$ I_alpha(mu, kappa) = inf_(Q) D_alpha(mu times kappa parallel mu times Q), $
下确界取遍 $Y$ 上所有概率测度 $Q$。$I_infinity(mu, kappa)$ 称为 $mu$ 经 $kappa$ 到 $Y$ 的最大泄露，记作 $cal(L)(X -> Y)$。
]

#theorem[Sibson 互信息的变分性质][
映射 $alpha |-> I_alpha(mu, kappa)$ 单调，且 $I_alpha(mu, kappa) = 0$ 当且仅当 $mu times kappa$ 的两个边缘独立。$alpha = 1$ 时 $I_1(mu, kappa)$ 即 Shannon 互信息，并满足 Kullback–Leibler 勾股分解；对输出作后处理或对输入作预处理均不增大 $I_alpha$。在有限字母表上有 $I_alpha(mu, kappa) <= log min(abs(X), abs(Y))$，且当 $alpha > 0$、$alpha != 1$ 时
$ I_alpha(mu, kappa) = frac(alpha, alpha - 1) log sum_(y in Y) (sum_(x in X) mu({x}) kappa(x, {y})^alpha)^(1/alpha), $
下确界由相应的倾斜输出测度唯一取到。$alpha = infinity$ 时右端化为 $log sum_(y in Y) max_(x) kappa(x, {y})$，此时还有链式法则与有限字母表上的运算刻画。
]
#proof[有限字母表上的公式及其唯一极小点由 Hölder 不等式的等号条件给出；一般空间上的结论由同一变分问题的下半连续性得到，$alpha = 1$ 时退化为经典的勾股分解。]

最后设 $E$ 为 $n$ 维实内积空间。对概率密度 $f$ 令
$ h_alpha(f) = frac(1, 1 - alpha) log integral f(x)^alpha dif x, quad N_alpha(f) = exp(frac(2, n) h_alpha(f)), $
其中 $h_1$ 为 Shannon 微分熵，$h_0$ 为本质支集体积的对数，$N_infinity(f) = norm(f)_infinity^(-2/n)$。

#theorem[Rényi 熵幂不等式][
设 $mu$、$nu$ 为 $E$ 上的 Borel 概率测度，卷积记为 $mu ast nu$。则
$ N_1(mu ast nu) >= N_1(mu) + N_1(nu). $
对 $alpha in [1, infinity]$，存在只依赖于 $alpha$ 的常数 $c(alpha) in [exp(-1), 1]$，使 $N_alpha(mu ast nu) >= c(alpha) (N_alpha(mu) + N_alpha(nu))$，而在 $alpha = infinity$ 时任何此类常数都不超过 $1/2$。对 $alpha = 0$ 有 $N_0(mu ast nu)^(1/2) >= N_0(mu)^(1/2) + N_0(nu)^(1/2)$。若 $mu$、$nu$ 对数凹，则不等式推广到全部阶数，并成立反向的熵幂不等式；单侧指数分布使次临界阶数上的反向常数最优。
]
#proof[$alpha = 1$ 的情形沿热流对熵幂求导并用 Fisher 信息的对偶性得到；$alpha > 1$ 的情形由两点不等式对求和项数归纳得到；$alpha = 0$ 的情形是 Prékopa–Leindler 不等式与 Lebesgue 密度点论证的推论。对数凹情形则利用卷积保持对数凹性以及幂积分的对数凹性。]

#corollary[Barenblatt 廓线的最优性][
记 $E(f)$ 为二阶矩，$I_p(f)$ 为 $p$-Fisher 信息。对 $p > 0$、$p != 1$，定常 Barenblatt 廓线 $tilde(M)_p(x) = max(C - lambda norm(x)^2, 0)^(1/(p - 1))$ 在 $p$-Cramér–Rao 不等式 $n^2 exp((1 - p) h_p(f)) <= E(f) I_p(f)$ 中取等，并在质量与二阶矩的约束下使 Rényi 熵幂达到最优；沿其自相似解，熵幂随时间线性增长。
]
