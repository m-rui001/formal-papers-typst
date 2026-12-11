== 布朗运动的调和测度、格林势与分布函数

设 $bb(R)^d$ 赋予欧氏内积，$D subset.eq bb(R)^d$ 为开集。从 $x in D$ 出发的标准布朗运动记为 $(X_t)_(t >= 0)$，首次离开 $D$ 的时刻为 $tau_D$。

#definition[布朗调和测度][对 $x in D$，令 $omega_D^x$ 为退出点 $X_(tau_D)$ 的分布，即对 Borel 集 $A$ 有 $omega_D^x (A) = bb(P)^x (X_(tau_D) in A)$。对边界函数 $f$，随机 Dirichlet 算子定义为
$ (H_D f)(x) = integral f(z) dif omega_D^x (z). $
当 $D$ 有界时，$omega_D^x$ 是概率测度，并且在边界之外不赋任何质量。]

#theorem[停时调和再生与球的平均退出时间][设 $V subset.eq bb(R)^d$ 为有界开集，$u$ 在 $overline(V)$ 的邻域上调和，则 $(H_V u)(z) = u(z)$ 对每个 $z in V$ 成立。又对球 $B(c, R)$ 及 $x in B(c, R)$，
$ bb(E)^x [tau_(B(c, R))] = frac(R^2 - norm(x - c)^2, d). $
因此若 $D subset.eq B(0, R)$，则 $bb(E)^x [tau_D] <= R^2 / d$。]

#proof[对 $u(X_(t and tau_V))$ 应用可选停止定理即得再生性；球的情形利用 $norm(X_t - c)^2 - d t$ 是鞅来计算期望，再由区域包含关系比较退出时刻。]

#definition[格林核与格林紧权][设 $d >= 3$。记 $c_d = Gamma(d / 2 - 1) / (2 pi^(d / 2))$，牛顿核为 $N_d(z) = c_d norm(z)^(2 - d)$，区域 $D$ 上的格林核为 $G_D(x, y) = integral_0^infinity p_D(t, x, y) dif t$，其中 $p_D$ 是被杀死过程的转移密度。若对每个 $x in D$，函数 $y mapsto |w(y)| / norm(x - y)^(d - 2)$ 在 $D$ 上可积且其积分对 $x$ 一致有界，则称 $w$ 在 $D$ 上格林紧，并以 $norm(w)_D$ 记该上确界。]

#theorem[格林势的正则性][设 $d >= 3$，$D$ 为有界正则开集，$q$ 在 $D$ 上格林紧。则格林势
$ (G_D q)(x) = integral_D G_D(x, y) q(y) dif y $
在 $D$ 上连续，沿 $D$ 趋于任一边界点时趋于 $0$，并在分布意义下满足 $frac(1, 2) Delta (G_D q) = -q$。]

#proof[关键是 Hunt–Doob 减法公式 $G_D(x, y) = N_d(x - y) - bb(E)^x [N_d(X_(tau_D) - y)]$，它把牛顿核的奇性与调和部分分开；后一项由调和测度的边界性质控制，由此得到连续性与边界消失，分布恒等式则对光滑检验函数分部积分得到。]

#theorem[Feynman–Kac 边界表示与唯一性][设 $D subset.eq bb(R)^d$ 为有界开集，$d >= 3$，$q <= 0$ 在 $D$ 上格林紧，$phi$ 为边界上的有界 Borel 函数。令
$ (H_D^q phi)(x) = bb(E)^x [e_q(tau_D) phi(X_(tau_D)) ; tau_D < infinity], quad e_q(t) = exp(integral_0^t q(X_s) dif s). $
则 $H_D^q phi - H_D phi = G_D(q H_D^q phi)$。若 $D$ 正则，则 $H_D^q phi$ 是方程 $frac(1, 2) Delta u + q u = 0$ 的弱解；此外，满足同一弱方程并在同一控制函数下收敛到同一 Borel 边界数据的两个有界函数必相等。]

#proof[把 $e_q(tau_D)$ 按路径积分展开并作停时分解，即得边界值与格林势的 Duhamel 公式；弱解性质由格林势的分布恒等式给出，唯一性则由受控收敛的差消去引理得到。]

实直线上的分布函数是另一条线索。单调不减、右连续且在 $plus.minus infinity$ 处分别趋于 $0$ 与 $1$ 的函数 $F$ 称为分布函数，它恰是某个 Lebesgue–Stieltjes 概率测度的分布函数。

#definition[广义逆与分布函数距离][$F$ 的广义逆为 $Q_F (u) = inf lr(\{ x | u <= F(x) \})$，在 $u in (0, 1)$ 上满足 $Q_F (u) <= x <=> u <= F(x)$。对概率测度 $mu, nu$ 及其分布函数，Lévy 距离是使
$ F_mu (x - epsilon) - epsilon <= F_nu (x) <= F_mu (x + epsilon) + epsilon $
对一切 $x$ 成立的正数 $epsilon$ 的下确界；Cramér 距离为 $lr((integral (F_mu (x) - F_nu (x))^2 dif x))^(1/2)$。]

#theorem[随机化概率积分变换][设随机变量 $X$ 的律为 $nu$，$U$ 服从 $(0, 1)$ 上的均匀分布，且 $X$ 与 $U$ 独立。记 $F$ 为 $nu$ 的分布函数，$F(x^-)$ 为其左极限，则 $V = U F(X) + (1 - U) F(X^-)$ 在 $[0, 1]$ 上均匀分布。]

#proof[在 $X = x$ 的条件下，$V$ 在跳跃区间 $(F(x^-), F(x)]$ 上均匀分布，再用 Fubini 定理对 $X$ 的律积分即得 $bb(P)(V <= v) = v$。]

#theorem[多元分布函数收敛准则][设 $mu_i$ 与 $nu$ 为 $bb(R)^d$ 上的概率测度，联合分布函数为 $F_mu (x) = mu(lr(\{ y | forall k, y_k <= x_k \}))$。沿可数生成的滤子，$mu_i$ 弱收敛于 $nu$ 当且仅当 $F_(mu_i)(x) -> F_nu (x)$ 对 $nu$ 的每个边际连续点 $x$ 成立。]

#proof[必要性由弱收敛的 Portmanteau 定理给出；充分性先用容斥公式把半开盒子上的概率写成各角点处分布函数值的交错和，再利用边际连续点的稠密性逼近连续函数。]

#proposition[Gil–Pelaez 反演][对概率测度 $mu$、$x in bb(R)$ 与特征函数 $phi_mu$，
$ frac(1, 2) - frac(1, pi) lim_(epsilon -> 0^+, T -> infinity) integral_epsilon^T frac("Im"(e^(-i omega x) phi_mu (omega)), omega) dif omega = frac(mu((-infinity, x)) + mu((-infinity, x]), 2). $
在 $F_mu$ 的连续点处，右端等于 $F_mu (x)$。]

#proof[对截断区间应用 Fubini 定理把特征函数写成积分，再用 Dirichlet 积分的一致估计与控制收敛定理取极限。]

同样的框架还给出生存函数与半直线单调函数的广义逆、概率扭曲函数及其分位数等变性、对数凹分布函数的反危险率单调性，以及高斯律的 Kolmogorov–Smirnov 距离与 Lévy 集中函数估计等结论。
