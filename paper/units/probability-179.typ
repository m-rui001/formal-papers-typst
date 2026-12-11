== 概率阶、凸序与随机偏微分方程

设 $E$ 为半赋范空间，$(Omega_n, mu_n)$ 为一列概率空间，$X_n : Omega_n -> E$ 为三角阵列。

#definition[渐近速率与随机阶][
对实数列 $(a_n)$ 与 $(b_n)$，若对任意 $epsilon > 0$ 最终有 $abs(a_n) <= epsilon abs(b_n)$，称 $a_n$ 相对 $b_n$ 渐近可忽略；若存在常数 $0 < c <= C$ 使最终有 $c abs(b_n) <= abs(a_n) <= C abs(b_n)$，则记 $a_n asymp b_n$。称阵列 $X$ 为 $o_p (a_n)$，若对任意 $epsilon > 0$，
$ mu_n lr(\{ omega | epsilon abs(a_n) < norm(X_n (omega)) \}) -> 0 $；
称其为 $O_p (a_n)$，若对任意 $epsilon > 0$ 存在 $M > 0$，使最终
$ mu_n lr(\{ omega | M abs(a_n) < norm(X_n (omega)) \}) <= epsilon $。
]

#theorem[随机阶的演算][
$o_p (a_n)$ 的阵列对加、减、数乘与取负封闭，且必为 $O_p (a_n)$；若 $X$ 为 $O_p (a_n)$ 且 $a_n$ 相对 $b_n$ 渐近可忽略，则 $X$ 为 $o_p (b_n)$；速率等价 $a_n asymp b_n$ 保持 $o_p$；半赋范环中两个 $O_p$ 阵列的乘积为 $O_p (a_n b_n)$；若 $bb(E)[norm(X_n)] = o(a_n)$，则 $X$ 为 $o_p (a_n)$。
]

在固定概率空间上，$o_p (1)$ 与依测度收敛到零等价。两点概率空间上的消失 Rademacher 序列同时为 $o_p (1)$ 与 $O_p (1)$，而常值序列为 $O_p (1)$ 但不是 $o_p (1)$。

转向凸序。设 $E$ 为 Borel 实 Banach 空间，$(mu_t)_(t in T)$ 为概率测度族。若对 $s <= t$ 及任意凸函数 $phi$ 有 $integral phi dif mu_s <= integral phi dif mu_t$，则称该族在凸序下递增。

#theorem[凸序递增族的马氏实现][
取值于 Borel 实 Banach 空间的任一鞅，其边缘分布族在凸序下递增。反之，设 $(kappa_n)$ 为一步膨胀核，$mu_0$ 为初始概率测度，则由二者生成的轨道测度的坐标过程是离散时间鞅，其边缘分布族在凸序下递增；更一般地，作用在具有限一阶矩的初始分布上的鞅转移族给出该测度族的 Kellerer 马氏实现。
]

伸缩与时间反演给出具体例子：若 $nu$ 中心化且具有限一阶矩，$phi$ 非负单调，则 $t |-> nu_(phi(t))$ 在凸序下递增，其中 $nu_c$ 为 $nu$ 在伸缩 $x |-> c x$ 下的推前；族 $t |-> nu_(t phi(1/t))$（$t > 0$）亦然。

对具有 Lebesgue 密度 $f$ 的边缘分布，看涨价格变换为 $ C_f (K) = integral (x - K)^+ f(x) dif x $。Breeden–Litzenberger 恒等式给出 $ C_f ' (K) = - integral_K^infinity f(x) dif x $，以及当 $f$ 在 $K$ 处连续时 $ C_f '' (K) = f(K) $。沿凸序递增族，到期方向的切片单调，执行价方向的切片为凸函数。

#theorem[Dupire 前向方程与局部波动率][
设 $C(t, K)$ 为看涨价格曲面，在区域 $D subset bb(R)^2$ 上对到期时间可微、对执行价二阶可微，且 $partial_K^2 C(t, K) != 0$。则在 $D$ 上存在唯一的波动率平方曲面满足 Dupire 前向方程，它由
$ sigma^2 (t, K) = frac(2 partial_t C(t, K), partial_K^2 C(t, K)) $
给出。对密度族 $f(t, x)$，其中的条件化为 $partial_K^2 C(t, K) = f(t, K) != 0$ 与 $t |-> C(t, K)$ 可微。
]

无限维随机积分建立在 $Q$-Wiener 过程之上。设 $U$ 与 $H$ 为实 Hilbert 空间，$Q$ 为 $U$ 上的对称非负有界算子。对滤过的 $Q$-Wiener 过程 $W$ 与任意 Hilbert 基 $(b_i)$，有 $ bb(E)[norm(W_t - W_s)^2] = (t - s) sum_i chevron.l Q b_i, b_i chevron.r $；而在无限维完备 Hilbert 空间上不存在以恒等算子为协方差的滤过 Wiener 过程，这是柱状白噪声的障碍；若 $chevron.l Q u, u chevron.r = norm(G^* u)^2$，则对简单可预测阶梯被积过程，初等随机积分满足 Itô 等距；线性推前 $B W$ 则是以 $B Q B^*$ 为协方差的 Wiener 过程。

#theorem[无限维 Ornstein–Uhlenbeck 协方差][
设 $(T(t))_(t >= 0)$ 为实 Hilbert 空间 $H$ 上指数稳定的强连续半群，增长界为 $(gamma, M)$，$R$ 为有界算子。有限时域协方差算子满足余圈恒等式 $Q_(s + t) = Q_s + S(s) Q_t S(s)^*$（$S(t) = T(t)^*$），且当 $R$ 为正算子时在 Loewner 序下随时间递增；平稳协方差 $Q_infinity$ 满足 $S(t) Q_infinity S(t)^* + Q_t = Q_infinity$，且 $ norm(Q_infinity - Q_t) <= frac(M^2 norm(R), 2 gamma) e^(- 2 gamma t) $。弱代数 Lyapunov 方程在生成元的定义域上存在解，而以 $Q_infinity$ 为协方差的中心化 Gauss 测度在 Ornstein–Uhlenbeck 转移步下不变。
]

协方差算子的迹类性由噪声算子的 Hilbert–Schmidt 能量刻画。有限维情形中，一般（可非对称）漂移的 Lyapunov 方程 $L S + S L^top = Q$ 在 $L + L^top$ 正定时有唯一解；离散时间的 Stein 方程 $S - G S G^* = Q$ 在 $norm(G^n) <= C r^n$（$0 <= r < 1$）时有唯一解 $S = sum_k G^k Q (G^k)^*$。标量模态下，$norm(g) != 1$ 时 $n$ 步方差为几何和，平稳极限为 $sigma^2 / (1 - norm(g)^2)$；$norm(g) = 1$ 时方差线性发散而方程无解。

设 $(b_k)$ 为 Hilbert 基，$lambda_k >= 0$，热半群由谱乘子 $e^(- lambda_k t)$ 给出，Galerkin 投影 $P^N$ 投到前 $N$ 个模态。模态随机热卷积的方差为 $ v_k (t) = q_k (1 - e^(- 2 lambda_k t)) / (2 lambda_k) $，平稳值为 $q_k / (2 lambda_k)$。在柱状时空白噪声下，若 $c_1 (k + 1)^(2 alpha / d) <= lambda_k <= c_2 (k + 1)^(2 alpha / d)$，则模态方差可和当且仅当 $d < 2 alpha$，二阶随机热方程即 $alpha = 1$ 时仅一维可和；一维区间 $(0, ell)$ 上的 Dirichlet 谱 $lambda_k = pi^2 (k + 1)^2 / ell^2$ 给出精确的平稳迹 $sum_k v_k (infinity) = ell^2 / 12$。若 $sum_k q_k lambda_k^(theta - 1) < infinity$，则模态增量具有 $theta$ 阶的时间 Hölder 型估计，结合 Gauss 增量的偶次矩界即得 Kolmogorov 连续性。指数矩方面，条件期望界递推给出对所有时刻一致的界 $bb(E)[e^(Y_k)] <= max(1, bb(E)[e^(Y_0)]) e^(B / (1 - r))$（$0 <= r < 1$），而 $e^(mu norm(W)^2)$ 可积蕴含各偶次矩可积。

#theorem[温和半线性演化方程的适定性][
设 $X$ 为实 Banach 空间，$(S(t))_(t >= 0)$ 为强连续半群，漂移 $F$ 联合连续且关于状态 Lipschitz，$x_0 in X$，$z$ 为连续加性扰动。则温和半线性方程
$ u(t) = S(t) x_0 + integral_0^t S(t - s) F(s, u(s)) dif s + (z(t) - S(t) z(0)) $
存在唯一的全局连续解 $Phi_(S, F)(x_0, z)$，它由 Picard 迭代逐点收敛得到，并满足余圈律 $Phi_(S, F)(x_0, z)(r + t) = Phi_(S, F_r)(Phi_(S, F)(x_0, z)(r), tilde(z)_r)(t)$，其中 $F_r (s, x) = F(r + s, x)$，$tilde(z)_r (s) = z(r + s) - S(s) z(r)$。
]

在有限区间上，解对初值、漂移与扰动满足 Grönwall–Duhamel 型的定量 Lipschitz 稳定性。漂移为零或与状态无关时即为线性 Duhamel 解。超线性情形则有障碍：取 $X = bb(R)$、$S = id$、$F(t, x) = x^2$、$x_0 = 1$ 且 $z = 0$ 时不存在全局温和解。随机情形下，初值强可测、扰动适应且样本轨道连续时，解过程适应并满足任意指数 $p$ 的 $L^p$ 极大矩界。

若马氏核在二阶 Wasserstein 距离下以因子 $r < 1$ 压缩，则存在唯一的不变概率测度，唯一性不需要矩条件，且对 $C^1_q$ 观测量有几何遍历性；以速率 $gamma > 0$ 压缩的连续时间马氏半群则有指数遍历性与矩的继承。谱 Galerkin 截断方面，若线性部分满足 $chevron.l A w, w chevron.r <= - lambda norm(w)^2$ 且漂移单调，则截断方程的解之差同步收缩，前 $N$ 个模态张成的子空间对温和解不变，并由此得到耗散解的路径先验界。
