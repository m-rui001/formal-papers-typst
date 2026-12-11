== 一维标量守恒律的变分解、熵解与分析工具

设 $f : bb(R) -> bb(R)$ 是 $C^2$ 严格凸通量，允许 $f''$ 在孤立点处为零，并假设 $f'$ 在 $plus.minus infinity$ 处分别趋于 $plus.minus infinity$。对这样的通量，可在 $[-R, R]$ 之外用与 $f$、$f'$、$f''$ 相接的三次多项式延拓，得到仍为 $C^2$ 严格凸的超线性通量；它在 $[-R, R]$ 上与 $f$ 及其导数一致，导数严格递增。于是 $f'$ 是 $bb(R)$ 上的同胚，记其逆为 $(f')^(-1)$，Legendre–Fenchel 共轭显式地写作
$ f^(*)(v) = v (f')^(-1)(v) - f((f')^(-1)(v)) $
且满足 Fenchel–Young 不等式 $u v - f(u) <= f^(*)(v)$，等号当且仅当 $u = (f')^(-1)(v)$。共轭 $f^(*)$ 属于 $C^1(bb(R))$，导数为 $(f')^(-1)$，严格凸并且有超线性仿射下界。

以下记 $L = f^(*)$。给定局部可积的初值 $u_0$ 及其原函数 $U_0(y) = integral_0^y u_0(s) dif s$（当 $abs(u_0) <= M$ 时它是 $M$-Lipschitz 的），变分解由下述极小问题给出。

#definition[Lax–Oleinik 变分公式][对 $t > 0$ 与 $x in bb(R)$，置
$ G(t, x, y) = U_0(y) + t L((x - y)/t) $。
定义值函数 $U(t, x) = op("inf")_(y in bb(R)) G(t, x, y)$、极小点集 $Y(t, x) = lr(\{ y in bb(R) | G(t, x, y) = U(t, x) \})$ 以及极小足点 $y_-(t, x) = op("inf") Y(t, x)$，并令
$ u_("LO")(t, x) = L'((x - y_-(t, x))/t) $。]

极小问题由下面的非交叉性质控制。

#lemma[极小点的非交叉性与直线特征][设 $L$ 严格凸且 $t > 0$。若 $x_1 < x_2$，而 $y_1$、$y_2$ 分别是 $G(t, x_1, dot.c)$ 与 $G(t, x_2, dot.c)$ 的极小点，则 $y_1 <= y_2$。因此 $x |-> y_-(t, x)$ 单调不减，且除至多可数个 $x$ 外极小点唯一。进一步，若 $y^*$ 是 $G(T, x, dot.c)$ 的极小点而 $0 < t < T$，则 $y^*$ 是 $G(t, xi(t), dot.c)$ 在
$ xi(t) = y^* + (t/T)(x - y^*) $
处的唯一极小点，从而 $u_("LO")(t, xi(t)) = u_("LO")(T, x)$。]

#proof[严格凸性使极小点关于 $x$ 保序；沿极小点作二阶变分可知中间时刻的极小点唯一，故后向特征是直线。]

此外，$U$ 在 $(0, infinity) times bb(R)$ 上联合连续，极小点在唯一时上半连续；若 $U_0$ 是 $M$-Lipschitz 的，则 $abs(u_("LO")(t, x)) <= M$。当 $x |-> f'(u_("LO")(T, x))$ 连续时，后向特征映射 $xi(x, T; t) = x - (T - t) f'(u_("LO")(T, x))$ 连续且单调不减。

熵不等式先在有限极小包络上验证，再取极限。

#theorem[有限极小包络的熵不等式][设 $f$ 是 $C^2$ 超线性通量且处处 $f'' > 0$，$y_0 < dots < y_n$，$c_i in bb(R)$，并令
$ U_S(t, x) = op("min")_(0 <= i <= n) (c_i + t f^(*)((x - y_i)/t)), quad u_S(t, x) = (f^(*))'((x - y_(i^*(t, x)))/t) $，
其中 $i^*(t, x)$ 是达到极小的最小指标。则对任意 $C^2$ 凸熵对 $(eta, q)$（$eta'' >= 0$，$q' = eta' f'$）与任意非负的 $phi in C_c^infinity((0, infinity) times bb(R))$，有
$ integral.double (eta(u_S) partial_t phi + q(u_S) partial_x phi) dif t dif x >= 0 $。]

#proof[包络由有限多个光滑分支组成，相邻两组分支之间的分界面是 Lipschitz 曲线。在每个分支内部用移动边界的 Leibniz 法则分部积分，熵等式使内部项消失；界面处向下跳跃满足 Rankine–Hugoniot 条件，凸熵的耗散项非负。再对 $eta_delta(u) = sqrt((u - k)^2 + delta^2)$ 令 $delta -> 0$，即得 Kružkov 熵不等式。]

取均匀网格上的有限极小逼近并令网格加密，极小点集在几乎处处收缩为单点，由此得到 Lax–Oleinik 解的 Kružkov 不等式；对仅有严格凸性的通量，再以 $f_m(u) = f(u) + (m + 1)^(-1) u^2$ 逼近并令 $m -> infinity$。

#theorem[熵解的存在唯一性与变分解的识别][设 $f$ 是严格凸的 $C^2$ 超线性通量，$u_0 in L^infinity(bb(R))$ 且几乎处处 $abs(u_0) <= M$。则上述变分解是 $partial_t u + partial_x (f(u)) = 0$ 的整体 Kružkov 熵解，属于 $C([0, infinity); L^1_("loc")(bb(R)))$ 且 $abs(u) <= M$；反之，具有同一初值的任何一维熵解与它几乎处处相等。]

#proof[熵不等式由有限极小逼近与网格极限给出，$L^1_("loc")$ 迹连续性来自变分公式在 $t -> 0$ 时的稳定性；唯一性则由一维 Kružkov 熵解的比较论证得到。]

作为最简单的例子，取 Burgers 通量 $f(u) = u^2/2$。

#example[无粘 Burgers 方程的中心稀疏波][对 $w_- < w_+$，令
$ w(t, x) = cases(w_- & "若" x <= w_- t, x/t & "若" w_- t < x <= w_+ t, w_+ & "否则") $，
则其空间导数在扇形区域 $w_- t < x < w_+ t$ 内为 $1/t$，在扇外为 $0$。光滑逼近取 $w_0(x) = (w_- + w_+)/2 + ((w_+ - w_-)/2) K_q integral_0^(epsilon x) (1 + y^2)^(-q) dif y$，其中 $K_q$ 是归一化常数。]

由特征线法，$w(t, x) = w_0(x_0(t, x))$，其中足点满足 $x_0 + t w_0(x_0) = x$；于是
$ partial_x w = w_0'(x_0)/(1 + t w_0'(x_0)), quad partial_t w = -w partial_x w $，
从而 $w$ 是 $partial_t w + w partial_x w = 0$ 的经典解，并且二至四阶空间导数都有显式公式；具有同一初值的有界 $C^1$ 经典解是唯一的。

#theorem[熵缺陷测度、初值 Young 测度迹与紧性][设 $f$ 是真非线性连续通量。则 $(0, infinity) times bb(R)$ 上一致有界的熵解列在 $L^1_("loc")$ 中相对紧；满足内部熵不等式的有界弱解在 $t -> 0$ 时具有有界的初值 Young 测度迹，且若该迹几乎处处等于 $delta_(u_0(x))$，则它是整体边界熵解。特别地，对局部 Lipschitz 的真非线性通量，满足内部熵不等式的有界弱 Cauchy 解本身就是整体边界熵解。]

#proof[Tartar 的交换关系把 Young 测度与所有熵—通量对的交换子约化为点质量，故测度退化为 Dirac；熵缺陷测度的局部尺度估计与 Vitali 覆盖给出紧性。零耗散判据则排除支撑在 $[-B, B]$、重心为 $u_0$ 而不退化为 $delta_(u_0)$ 的初始迹。]

余下的工具在别处使用，这里只列出其要点。记 $G(x) = (1/2) e^(-abs(x))$，$G'(x) = -(1/2) op("sgn")(x) e^(-abs(x))$。卷积 $f |-> G * f$ 与 $f |-> G' * f$ 是 $L^p(bb(R))$（$1 <= p <= infinity$）上的有界算子，范数不超过 $1$；$G * f$ 处处连续可微且导数为 $G' * f$，并保持质量。自伴性由 Fubini 定理给出，而在 $H^2(bb(R))$ 上有精确反演 $G * (u - u'') = u$ 与 $G' * (u - u'') = u'$，故每个 $f in L^2(bb(R))$ 有唯一的 $H^2$ 解 $w - w'' = f$。对指数权 $e^(-abs(x)/lambda)$（$lambda > 1$）与平移伸缩的 $op("sech")^2$ 权，$G$ 的作用有显式表达式及一致的上下界；对数多项式尺度 $lambda_c(t) = t^c / op("log") t$ 在 $c <= 1$ 时于任意尾部不可积，由此得到加权尾部的 $op("liminf")$ 消失判据。

在三维球 $B_rho$ 上，径向 Dirichlet 空间 $H^1_(0, "rad")(B_rho)$ 是 $H^1_0(B_rho)$ 中在所有线性等距变换下不变的闭子空间，因而是 Hilbert 空间；它连续嵌入 $L^2$、$L^4$ 与 $L^6$，且到 $L^2$ 的嵌入是紧的。对 $u in C^2(bb(R))$ 且 $u'(0) = 0$，径向提升 $U(x) = u(norm(x))$ 属于 $C^2(bb(R)^3)$，满足 $Delta U(0) = 3 u''(0)$，而在 $x != 0$ 处 $Delta U(x) = u''(norm(x)) + (2/norm(x)) u'(norm(x))$；若还有 $u(rho) = 0$，则 $U$ 给出 $H^1_(0, "rad")(B_rho)$ 中的元素并满足相应的弱散度公式。

最后，在时空柱 $Q_T = (0, T) times Omega$ 上，$L^2((0, T); H^1(Omega))$ 可按时间切片刻画：$u$ 具有空间弱梯度 $g$ 当且仅当对几乎处处的 $t$，切片属于 $W^(1, 2)(Omega)$ 且其梯度与 $g(t, dot.c)$ 一致。弱梯度几乎处处唯一，且对导数有界的 $f in C^1(bb(R))$，$f(u)$ 的弱梯度为 $f'(u) g$；带混合 Dirichlet 条件的子空间是它的闭子空间。
