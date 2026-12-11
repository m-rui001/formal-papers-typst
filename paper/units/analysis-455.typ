== 上半空间上的 Carleson 空间与 de la Vallée-Poussin 强求和

设 $E$ 为 $n$ 维实内积空间，$n >= 1$，体积测度记为 $mu$，上半空间 $E times (0, infinity)$ 中的点记为 $(x, t)$。函数 $u$ 称为上半空间上的调和函数，若它关于 $(x, t)$ 调和；称为热型函数，若它二阶连续可微且 $partial_t u = Delta_x u$。两种梯度满足勾股分解 $norm(nabla_(x, t) u)^2 = norm(nabla_x u)^2 + (partial_t u)^2$。Poisson 核
$ P_t(x) = Gamma((n + 1) / 2) pi^(-(n + 1) / 2) t (norm(x)^2 + t^2)^(-(n + 1) / 2) $
在 $t > 0$ 时总质量为 $1$，由此定义 Poisson 延拓 $e^(-t sqrt(-Delta)) f(x) = integral_E P_t(x - y) f(y) dif y$，并以热核 $K_t$ 定义热延拓 $e^(t Delta) f(x) = integral_E K_t(x - y) f(y) dif y$。

#definition[平方 Campanato 空间与 $Q_beta$ 空间][
设 $f$ 在 $E$ 上局部可积，$B = B(x_0, r)$ 为球，$f_B$ 为 $f$ 在 $B$ 上的平均。令
$ norm(f)_(cal(L)_(2, n + 2 alpha))^2 = op("sup")_(x_0, r > 0) r^(-(n + 2 alpha)) integral_B abs(f(x) - f_B)^2 dif x $，
$ norm(f)_(Q_beta)^2 = op("sup")_(x_0, r > 0) r^(2 beta - n) integral_B integral_B abs(f(x) - f(y))^2 norm(x - y)^(-(n + 2 beta)) dif y dif x $。
半范数有限的局部可积函数分别构成 $cal(L)_(2, n + 2 alpha)(E)$ 与 $Q_beta(E)$。
]

#theorem[Campanato 空间的刻划][
开球与闭球给出同一半范数，半范数为零的局部可积函数几乎处处为常数。对 $alpha > 0$，$f in cal(L)_(2, n + 2 alpha)(E)$ 当且仅当它几乎处处等于一个整体 $alpha$-Hölder 函数；对 $alpha = 0$，$cal(L)_(2, n)(E) = "BMO"(E)$。Morrey 空间连续嵌入其中：$norm(f)_(cal(L)_(2, n + 2 alpha)) <= 2 norm(f)_(cal(M)^(2, n + 2 alpha))$。
]

平方 Campanato 半范数还满足双积分刻划
$ 2 mu(B(0, 1)) norm(f)_(cal(L)_(2, n + 2 alpha))^2 = op("sup")_(x_0, r > 0) r^(-2(n + alpha)) integral_B integral_B abs(f(x) - f(y))^2 dif y dif x $
与伸缩律 $norm(x |-> f(c x))_(cal(L)_(2, n + 2 alpha)) = c^alpha norm(f)_(cal(L)_(2, n + 2 alpha))$，$c > 0$。当 $n + 2 alpha < 0$ 时该空间只含几乎处处常值的函数；而在 $0 <= n + 2 alpha$ 时，对 $alpha, beta in (-1, 1)$、$alpha != beta$，存在属于 $cal(L)_(2, n + 2 alpha)$ 而不属于 $cal(L)_(2, n + 2 beta)$ 的函数。

#definition[Carleson 空间、Bloch 空间与 Kato 空间][
设 $u$ 为上半空间上的函数，$alpha in bb(R)$。调和与热型 Bloch 半范数为
$ norm(u)_("HB") = op("sup")_(x, t > 0) t norm(nabla_(x, t) u(x, t)), quad norm(u)_("CB") = op("sup")_(x, t > 0) sqrt(t) norm(nabla_x u(x, t)) $；
Carleson 半范数为
$ norm(u)_(H^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^r norm(nabla_(x, t) u(x, t))^2 t dif t dif x $，
$ norm(u)_(cal(H)^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^r norm(nabla_(x, t) u(x, t))^2 t^(1 + 2 alpha) dif t dif x $，
$ norm(u)_(T^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^(r^2) norm(nabla_x u(x, t))^2 dif t dif x $。
调和函数中相应半范数有限者构成 $H^(alpha, 2)$、$cal(H)^(alpha, 2)$ 与 $"HB"$；热型函数中相应半范数有限者构成 $T^(alpha, 2)$ 与 $"CB"$。对初值 $f$，热型齐次 Besov 半范数为 $op("sup")_(x, t > 0) sqrt(t) abs(e^(t Delta) f(x))$；Kato 解空间 $X_(n + 2 alpha, T)$ 的半范数由 $op("sup")_(x, 0 < t < T) sqrt(t) abs(u(x, t))$ 与 $op("sup")_(x_0, 0 < r < sqrt(T)) r^(-(2 alpha + n)) integral_0^(r^2) integral_B abs(u(y, t))^2 dif y dif t$ 之和给出。
]

调和 Carleson 空间具有如下结构性质。对调和函数 $u$ 及任意 $x_0 in E$、$t_0 > 0$，有内部梯度估计 $norm(nabla_(x, t) u(x_0, t_0)) <= C(E, alpha) t_0^(alpha - 1) norm(u)_(H^(alpha, 2))$，它来自 $nabla u$ 的调和性与实心球的平均值性质。沿双曲路径的振荡估计将近场 $norm(x - x_0) <= t$ 与远场 $norm(x - x_0) > t$ 分开：远场在 $alpha > 0$ 时给出幂次增长，在 $alpha = 0$ 时给出 $A(1 + 2 log(norm(x - x_0) / t))$。当 $alpha < 1$ 时竖直平移稳定，即 $norm((x, t) |-> u(x, t + delta))_(H^(alpha, 2)) <= C(E, alpha) norm(u)_(H^(alpha, 2))$，常数与 $delta > 0$ 无关。各向同性伸缩给出精确等式 $norm((x, t) |-> u(lambda x, lambda t))_(H^(alpha, 2)) = lambda^alpha norm(u)_(H^(alpha, 2))$，而 $cal(H)^(alpha, 2)$ 与 $"HB"$ 的半范数在伸缩下不变；又 $gamma <= alpha$ 时 $norm(u)_(cal(H)^(alpha, 2)) <= norm(u)_(cal(H)^(gamma, 2))$，并且对每个 $beta > 0$ 有 $cal(H)^(beta, 2) = "HB"$。

Poisson 核满足半群律 $P_t * P_s = P_(t + s)$ 与 Fourier 变换公式 $cal(F) P_t(xi) = e^(-2 pi t norm(xi))$，并可由热核经 Bochner 从属得到，其导数具有相应的衰减估计。若 $f$ 满足尾部条件 $integral_E (1 + norm(y))^(-(n + 1)) abs(f(y)) dif y < infinity$，则其 Poisson 延拓在上半空间上调和且可微，并在几乎处处的 Lebesgue 点 $x$ 满足 $e^(-t sqrt(-Delta)) f(x) -> f(x)$（$t -> 0^+$）；对 $f in cal(L)_(2, n + 2 alpha)$、$alpha < 1$，该尾部条件由二进球平均的望远镜求和得到。$Q_beta$ 空间在伸缩下不变，对 $beta >= 0$ 连续嵌入 $cal(L)_(2, n)$，且 $beta_1 <= beta_2$ 时 $Q_(beta_2)(E) subset Q_(beta_1)(E)$。

#theorem[从 $Q_beta$ 到 Carleson 空间的嵌入][
设 $beta in (0, 1)$。存在只依赖于 $E$ 与 $beta$ 的常数 $C$，使每个 $f in Q_beta(E)$ 的 Poisson 延拓满足
$ norm(e^(-t sqrt(-Delta)) f)_(cal(H)^(-beta, 2)) <= C norm(f)_(Q_beta) $。
]

#proof[将 Carleson 积分按 $t$ 与 $norm(y - x_0)$ 的大小分解：近场部分由 $Q_beta$ 半范数的双积分定义控制，远场部分由 Poisson 核的球外环域估计与 $integral_0^infinity t^(-beta) (d + t)^(-(n + 1 + beta)) dif t <= K d^(-(n + 2 beta))$ 控制，最后对球半径取上确界。]

反向估计所需的准备是一维竖直 Hardy 不等式
$ integral_0^R r^(-(1 + 2 beta)) (integral_0^r g(s) dif s)^2 dif r <= 1 / beta^2 integral_0^R g(s)^2 s^(1 - 2 beta) dif s $
以及球上径向函数的极坐标公式。

#definition[广义 de la Vallée-Poussin 权与强求和空间][
设 $lambda : bb(N) -> bb(R)$ 满足 $lambda_0 = 1$、单调不减、相邻两项之差不超过 $1$ 且 $lambda_k -> infinity$，称其为广义 de la Vallée-Poussin 权。令指标块 $I_k = lr(\{ j <= k | k - lambda_k + 1 <= j \})$，并对赋范交换群中的序列 $x = (x_j)$ 定义向量平均与绝对平均 $sigma_k(x) = lambda_k^(-1) sum_(j in I_k) x_j$ 与 $tau_k(x) = lambda_k^(-1) sum_(j in I_k) norm(x_j)$。若 $tau_k(x) -> 0$，记 $x in lr([V, lambda])_0$；若存在 $l$ 使 $x - l in lr([V, lambda])_0$，记 $x in lr([V, lambda])$；若 $(tau_k(x))$ 有界，记 $x in lr([V, lambda])_infinity$。取 $lambda_k = k + 1$ 得 Cesàro 权，其零空间即 Maddox 的 $w_0$。
]

这些空间对加法与数乘封闭，强极限在赋范交换群中唯一，常值序列的绝对平均趋于其范数，块上的点态收敛蕴含绝对平均的相应收敛。在任意实赋范域上，上述包含关系均为严格：$w_0$ 真包含于 $w$，$w$ 真包含于 $w_infinity$，且存在不属于 $w_infinity$ 的序列。
