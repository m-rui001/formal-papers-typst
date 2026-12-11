== Bernstein 卷积、Marchaud–Caputo 导数与 Mittag-Leffler 演算

Bernstein 函数的 Lévy–Khintchine 表示把一个完全单调的指数与一个 Lévy 测度联系起来，由此可以把经典的分数阶导数纳入统一的卷积框架。

#definition[Stieltjes 尾核与 Bernstein 卷积导数][
设 $(a, b, nu)$ 为 Bernstein 三元组，其中 $nu$ 为 $bb(R)_(>= 0)$ 上的 Bernstein Lévy 测度。Stieltjes 尾核定义为 $nu_f(t) = a + nu(lr((t, infinity)))$。它在 $(0, infinity)$ 上有限、单调不增、几乎处处连续且局部可积，并满足
$ integral_0^T nu_f(t) dif t = a T + integral_([0, infinity)) op("min")(w, T) dif nu(w) $。
对 $u in C^1$，广义 Caputo–Bernstein 导数与 Riemann–Liouville 型导数分别定义为
$ cal(D)_t^f u(t) = b u'(t) + integral_0^t u'(t - s) nu_f(s) dif s $
与
$ bb(D)_t^f u(t) = b u'(t) + frac(upright("d"), upright("d") t) integral_0^t u(t - s) nu_f(s) dif s $。
]

尾核的单侧 Laplace 变换是精确的：
$ integral_0^infinity e^(- x s) nu_f(s) dif s = frac(a + integral_([0, infinity)) (1 - e^(- x w)) dif nu(w), x) $，
因而对 $x > 0$ 有 $x lr(( b + integral_0^infinity e^(- x s) nu_f(s) dif s )) = f(x)$。在尾核的每个连续点 $t in (0, T)$ 处，卷积积分可以对 $t$ 求导，从而得到边界缺陷公式
$ cal(D)_t^f u(t) = bb(D)_t^f u(t) - nu_f(t) u(0) $。
两种导数的单侧 Laplace 变换都有显式表达式；结合 Lerch 唯一性定理可知，非平凡三元组对应的线性 Caputo–Bernstein 方程在连续解类中解唯一。取 $f(x) = x^alpha$（$0 < alpha < 1$）时，相应的 $alpha$-稳定 Lévy 测度给出 $nu_f(s) = s^(- alpha) / Gamma(1 - alpha)$，此时两种广义导数分别退化为经典的 Caputo 导数与 Riemann–Liouville 导数。

#theorem[Marchaud–Caputo 导数的正则性][
设 $E$ 为实赋范空间，$mu < 1$。以 $a$ 为基点的 Marchaud–Caputo 导数定义为
$ D_a^mu f(t) = frac(1, Gamma(1 - mu)) lr(( (t - a)^(- mu) (f(t) - f(a)) + mu integral_a^t (t - s)^(- 1 - mu) (f(t) - f(s)) dif s )) $。
若 $f$ 在 $[a, t]$ 上为 $gamma$-Hölder 连续，$0 <= mu < gamma$，则
$ norm(D_a^mu f(t)) <= C (t - a)^(gamma - mu) lr((1 + frac(mu, gamma - mu))) $；
当 $0 < mu < gamma$ 时，$D_a^mu f$ 在 $(a, b)$ 内连续。
]
#proof[把 Hölder 估计代入被积函数，$(t - s)^(- 1 - mu)$ 在端点 $s = t$ 处的奇性由 $mu < gamma$ 控制，积分收敛并给出所述界；连续性由同一估计下的控制收敛得到。]

若 $f$ 在 $[a, t]$ 上连续、在 $(a, t)$ 上可微且 $s mapsto (t - s)^(- mu) f'(s)$ 可积，则 $D_a^mu f(t)$ 与经典 Caputo 导数相等；特别地在 $C^1([a, t])$ 上二者一致。对 Hölder 函数，由 Fubini 定理与微积分基本定理，$f - f(a)$ 的 Riemann–Liouville 导数也与 Caputo 导数一致。阶数的微扰满足定量估计：当 $mu_0 <= mu, hat(mu) <= mu_1 < gamma <= 1$ 且 $abs(hat(mu) - mu) op("log") T <= 1$ 时，$D_a^hat(mu) f - D_a^mu f$ 被 $abs(hat(mu) - mu) op("log") T$ 的常数倍控制。

在等距网格 $t_k = k Delta t$ 上对节点值作连续分段线性插值，网格点处的 Caputo 导数与 Marchaud–Caputo 导数都等于经典的 L1 差分格式
$ frac(1, Gamma(2 - alpha)) sum_(k = 0)^(N - 1) frac(v_(k + 1) - v_k, Delta t) lr(( (t_N - t_k)^(1 - alpha) - (t_N - t_(k + 1))^(1 - alpha) )) $；
对线性节点 $v_k = k Delta t$，该和式望远镜相消为 $(N Delta t)^(1 - alpha) / Gamma(2 - alpha)$。

Erdélyi–Kober 算子用缩放指数 $(p_1, p_2)$ 参数化二元的分数阶积分与导数。

#definition[二元 Erdélyi–Kober 算子][
对 $alpha > 0$、$tau in bb(R)$，令
$ I_(tau, alpha)^(p_1, p_2) omega (z_1, z_2) = frac(1, Gamma(alpha)) integral_1^infinity (theta - 1)^(alpha - 1) theta^(- (tau + alpha)) omega(z_1 theta^(p_1), z_2 theta^(p_2)) dif theta $，
并约定 $alpha = 0$ 时为恒等算子。Euler 缩放算子为 $L_c^(p_1, p_2) F = c F - p_1 z_1 partial_1 F - p_2 z_2 partial_2 F$；取 $n in bb(N)$ 且 $alpha <= n$，分数阶导数定义为
$ D_(n, tau, alpha)^(p_1, p_2) omega = product_(j = 0)^(n - 1) L_(tau + j)^(p_1, p_2) lr(( I_(tau + alpha, n - alpha)^(p_1, p_2) omega )) $。
]

这些算子关于参数 $c$ 两两交换，迭代 $n$ 次使正则性降低一阶。可积性在代换 $r = theta^(- 1)$ 下化为 $(0, 1)$ 上权函数 $(1 - r)^(alpha - 1) r^(tau - 1)$ 的可积性。对常数函数，可积性条件恰为 $tau > 0$，此时 $I_(tau, alpha) c = frac(Gamma(tau), Gamma(tau + alpha)) c$；对正象限上的单项式 $w_1^a w_2^b$，条件为 $sigma = tau - (a p_1 + b p_2) > 0$，积分与导数的值都由 $Gamma(sigma) / Gamma(sigma + alpha)$ 型的比值给出，并由此得到导数对积分的左逆。沿幂律相似曲线 $s mapsto (x s^(- p), y s^(- p))$，左 Riemann–Liouville 积分与二元 Erdélyi–Kober 积分精确对应：
$ I_(0^+)^mu (s mapsto omega(x s^(- p), y s^(- p))) (t) = t^mu I_(1, mu)^(p, p) omega (x t^(- p), y t^(- p)) $，
相应的导数归约由 Euler 缩放算子的链式法则给出。

Hadamard 积分与 Katugampola 积分是另一族以幂函数为核的积分算子。

#proposition[Katugampola 积分的有界性与极限][
设 $E$ 为实 Banach 空间，$alpha > 0$，$rho > 0$。左侧 Katugampola 积分与 Hadamard 积分分别为
$ cal(J)_(a)^(alpha, rho) f(x) = frac(rho^(1 - alpha), Gamma(alpha)) integral_a^x t^(rho - 1) (x^rho - t^rho)^(alpha - 1) f(t) dif t $，
$ cal(H)_(a)^alpha f(x) = frac(1, Gamma(alpha)) integral_a^x (op("log")(x / t))^(alpha - 1) f(t) / t dif t $。
以对数权测度 $dif t / t$ 定义的加权空间 $X_c^p(a, b)$ 满足 $f in X_(1 / p)^p(a, b) arrow.l.r.double f in L^p(a, b)$。当 $1 <= p$ 且 $c <= rho$（$a = 0$ 时要求 $c < rho$）时，$cal(J)_(a)^(alpha, rho)$ 是 $X_c^p(a, b)$ 上的有界算子；并且当 $rho -> 1$ 与 $rho -> 0^+$ 时，它分别逐点收敛到左 Riemann–Liouville 积分与 Hadamard 积分。右侧情形由对称性得到。
]

Mittag-Leffler 函数给出 Caputo 导数的特征函数，并由此解出常系数线性分数阶方程。以下记 $E_alpha$ 与 $E_(alpha, beta)$ 为单参数与双参数 Mittag-Leffler 函数。

#theorem[线性 Caputo Cauchy 问题][
设 $E$ 为实 Banach 空间，$0 < rho < 1$。初值问题
$ upright("C") D_(0^+)^rho y(t) + lambda y(t) = c, quad y(0) = y_0 $
的解为
$ y(t) = E_rho(- lambda t^rho) y_0 + t^rho E_(rho, rho + 1)(- lambda t^rho) c $。
在仅假设 $y$ 在 $[0, T]$ 上连续、在 $(0, T]$ 上可微并满足方程的条件下，该解唯一；$rho = 1$ 时它退化为经典一阶常系数方程的解。
]
#proof[由 Mittag-Leffler 级数的逐项求导与卷积的 Laplace 变换验证方程；唯一性由 Volterra 积分表示的右逆性质得到，初值条件不可去。]

事实上对 $0 < rho < 1$ 有 $upright("C") D_(0^+)^rho (s mapsto E_rho(w s^rho))(t) = w E_rho(w t^rho)$，更一般地对 $mu < 1$、$alpha > 0$ 有 $upright("C") D_(0^+)^mu (s mapsto E_alpha(A s^alpha))(t) = A t^(alpha - mu) E_(alpha, alpha + 1 - mu)(A t^alpha)$。在负实轴方向上有双边衰减估计：当 $0 < rho <= 1$ 时存在 $c, C > 0$ 使 $c / (1 + t) <= E_(rho, rho + 1)(- t) <= C / (1 + t)$，且 $abs(t E_(rho, rho)(- t)) <= C$。对强迫项 $eta$，非齐次解由卷积
$ cal(K)_(alpha, A) eta (t) = integral_0^t (t - s)^(alpha - 1) E_(alpha, alpha)(A (t - s)^alpha) eta(s) dif s $
给出，其 Marchaud–Caputo 导数满足 $D_(0^+)^alpha cal(K)_(alpha, A) eta = A cal(K)_(alpha, A) eta + eta$；在耗散情形 $A < 0$ 下，$cal(K)_(alpha, A)$ 把有界强迫映为有界函数，并保持 $gamma$-Hölder 正则性。

最后，分形曲线上的 $F^alpha$-演算给出另一种以分割质量取极限的分数阶结构。对平面自相似曲线 $u$，有限分割 $P$ 的 $alpha$-质量为 $sigma^alpha[u, P] = frac(1, Gamma(alpha + 1)) sum_i norm(u(t_(i + 1)) - u(t_i))^alpha$，粗粒化质量取网格不超过 $delta$ 的分割上的下确界，分形质量 $gamma^alpha$ 是 $delta -> 0^+$ 时的极限。临界 $gamma$-维数 $d$ 由“$alpha < d$ 时质量发散、$alpha > d$ 时质量为零”刻画；此时上下 $gamma$-维数相等，单位速率线段的临界维数为 $1$，而抽象的单调质量函数可以出现上下维数严格分离。
