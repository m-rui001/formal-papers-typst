== 随机微分方程的离散格式、跳驱动解流与适定性

设 $(Omega, cal(F), (cal(F)_t)_(t >= 0), P)$ 为带滤概率空间，$W$ 为关于 $(cal(F)_t)$ 的实值预布朗运动。

#definition[Euler–Maruyama 与 Milstein 网格格式][
设 $b, sigma : bb(R) -> bb(R)$，$tau$ 为 $bb(R)_(>= 0)$ 中的非降确定性时间网格，$xi$ 为初值。记 $h_n = tau_(n+1) - tau_n$，$Delta W_n = W_(tau_(n+1)) - W_(tau_n)$。由 $X_0 = xi$ 与
$ X_(n+1) = X_n + b(X_n) h_n + sigma(X_n) Delta W_n $
递推得到的序列 $(X_n)$ 称为沿 $(tau, W)$ 的 Euler–Maruyama 网格逼近。给定 $sigma'$，在右端加上修正项
$ sigma(X_n) sigma'(X_n) I_2, quad I_2 = frac(1, 2) ((Delta W_n)^2 - h_n) $
即得 Milstein 网格逼近；当 $sigma' equiv 0$ 时它与 Euler–Maruyama 格式逐点重合。
]

#theorem[网格格式的漂移恒等式与均方稳定性][
设 $b, sigma$ Borel 可测，$xi$ 关于 $cal(F)_(tau_0)$ 强可测。则对每个 $n <= N$，$X_n$ 关于 $cal(F)_(tau_n)$ 强可测，$sigma(X_n) Delta W_n$ 平方可积，且几乎处处
$ E[sigma(X_n) Delta W_n | cal(F)_(tau_n)] = 0, quad E[X_(n+1) - X_n | cal(F)_(tau_n)] = h_n b(X_n) . $
若 $(b, sigma)$ 还满足线性增长与全局 Lipschitz 条件，则 $X_n in L^2(P)$，且存在只依赖于系数与网格的常数 $C$，使 $sup_(n <= N) E[X_n^2] <= C$；初值或系数受到扰动时，相应的均方误差满足离散的 Grönwall 界。
]

#proof[
适应性由递推与非降网格归纳得到。条件期望恒等式来自增量 $W_t - W_s$ 与 $cal(F)_s$ 的独立性；均方估计则由正交恒等式 $E[(U + V (W_t - W_s))^2] = E[U^2] + (t - s) E[V^2]$（$U, V$ 关于 $cal(F)_s$ 强可测且平方可积）与一步线性增长界归纳，再用离散 Grönwall 不等式封闭。
]

取仿射漂移 $b(x) = -gamma x + c$ 与常波动率 $sigma_0$，有 $E[X_(n+1)] = (1 - gamma h_n) E[X_n] + c h_n$；在等距网格 $tau_n = n h$ 上 $E[X_n] = (1 - gamma h)^n E[xi]$，而方差有界当且仅当 $0 < gamma h < 2$，此时它收敛到 $sigma_0^2 / (2 gamma - gamma^2 h)$。对线性乘性噪声方程 $dif X_t = alpha X_t dif t + beta X_t dif W_t$，Milstein 格式在等距网格上的均方演化有闭式
$ E[Y_n^2] = ((1 + alpha h)^2 + beta^2 h + frac(1, 2) beta^4 h^2)^n E[xi^2] , $
其一步二阶矩分解为漂移项、扩散项与双重 Itô 增量三部分的正交和。

路径唯一性可以在弱于 Lipschitz 的模条件下得到。设 $delta_0 > 0$；若 $kappa : bb(R) -> bb(R)$ 在 $[0, infinity)$ 上连续、非降，$kappa(0) = 0$，在 $(0, infinity)$ 上取正值，且
$ integral_r^(delta_0) frac(1, kappa(u)) dif u -> infinity quad (r -> 0^+) , $
则称 $kappa$ 为 $(0, delta_0]$ 上的 Osgood 模；若把被积函数换成 $rho(u)^(-2)$，则称 $rho$ 为 Yamada–Watanabe 模，这等价于 $rho^2$ 为 Osgood 模。

#theorem[幂模的精确分类与加性噪声的路径唯一性][
对 $alpha > 0$ 令 $rho_alpha (u) = max(u, 0)^alpha$。则 $rho_beta$ 在 $(0, 1]$ 上是 Osgood 模当且仅当 $beta >= 1$，而 $rho_alpha$ 在 $(0, 1]$ 上是 Yamada–Watanabe 模当且仅当 $alpha >= 1/2$。若 $kappa$ 是 $(0, 1]$ 上的 Osgood 模，且漂移满足 $abs(b(x) - b(y)) <= kappa(abs(x - y))$，则加性噪声方程的解在路径意义下唯一。
]

#proof[
分类归结为 $integral_0^1 u^(-beta) dif u$ 在 $0$ 附近的发散性。唯一性由 Bihari–Osgood 型比较引理给出：若非负连续函数 $v$ 满足 $v(t) <= integral_0^t kappa(v(s)) dif s$，则积分条件的发散性迫使 $v$ 恒为零；把它作用于两个解之差即可。
]

作为对照，当 $0 < beta < 1$ 时，漂移 $b(y) = max(y, 0)^beta$ 从 $0$ 出发、零噪声的方程除零解外还有非零解 $Y_t = ((1 - beta) t)^(1 / (1 - beta))$，说明 Osgood 条件不能减弱。平方根模 $u mapsto sqrt(max(u, 0))$ 是 Yamada–Watanabe 模，它给出 Cox–Ingersoll–Ross 型波动率的 $1/2$-Hölder 界。

另一类模型由跳过程驱动。设 $E$ 为实 Banach 空间，$kappa$ 为有限通道指标集，$(N_k)_(k in kappa)$ 为一族相互独立的适应 Poisson 计数过程，强度为 $r_k$；设 $f, g_k : bb(R) -> E -> E$。对每条样本轨道，解流 $X(t_0, x_0, t, omega)$ 递归地定义：在相邻跳时之间沿时变常微分方程 $dot(x)(t) = f(t, x(t))$ 的流演化，在每个跳时按唯一发生跳的通道作替换 $x |-> x + g_k(tau_j, x)$。几乎必然地，各通道的轨道只发生单位跳且不同时跳，因此递归良定。

#theorem[跳驱动解流的正则性与 Dynkin 公式][
设 $f$ 与各 $g_k$ 满足全局 Lipschitz 与线性增长条件。则解流适应于滤、几乎处处强可测，样本轨道几乎必然右连续，且在每个 $t > t_0$ 处几乎必然两侧连续；对每个 $t >= 0$ 有 $X(t_0, x_0, t) in L^2(P)$。若 $V : E -> bb(R)$ 为 $C^1$ 函数且至多二次增长，则生成元
$ (cal(L) V)(t, x) = D V(x) [f(t, x)] + sum_(k in kappa) r_k (V(x + g_k(t, x)) - V(x)) $
沿解轨道可积，$u mapsto E[V(X(t_0, x_0, u))]$ 在每个 $t >= t_0$ 处右可微，右导数为 $E[(cal(L) V)(t, X(t_0, x_0, t))]$，相应的积分形式给出期望的演化公式。
]

#proof[
沿简单不相交的样本轨道，解流是常微分方程流与有限次跳跃的复合，可测性与连续性由此得到；$L^2$ 界来自轨道指数增长的 Grönwall 估计。Itô–Poisson 链式法则把 $V(X)$ 写成漂移积分与跳增量之和，取期望并用 $E[N_k(t) - N_k(s)] = r_k (t - s)$ 即得生成元公式。
]

再转向连续时间的多维 Itô 方程。设 $(W^(j))_(j=1)^m$ 为相互独立的适应布朗运动，$b, sigma_j : bb(R)^d -> bb(R)^d$；强 $L^2$ 解指强可预测、几乎必然连续并满足相应积分方程的过程。

#theorem[全局 Lipschitz 系数下的强适定性][
设 $b$ 与各 $sigma_j$ 全局 Lipschitz，初值 $xi$ 关于 $cal(F)_0$ 强可测且平方可积。则
$ dif X_t = b(X_t) dif t + sum_(j=1)^m sigma_j (X_t) dif W_t^(j), quad X_0 = xi $
存在强 $L^2$ 解，且任意两个初值几乎必然相等的强解不可区分。解关于初值在固定时刻与运行上确界的 $L^2$ 范数下均连续依赖，相应的误差界由 Grönwall 型估计给出。
]

#proof[
Picard 逐次逼近在每个紧区间上按运行上确界的 $L^2$ 范数收敛，其极限满足积分方程。唯一性与稳定性由范数平方的 Itô 公式、Doob 极大不等式与 Grönwall 不等式得到；系数仅满足单侧 Lipschitz 条件时，同一论证给出轨道唯一性与相应的 $L^p$ 增长界。
]

#theorem[抛物型 Cauchy 问题的 Feynman–Kac 表示][
设 $cal(L)_(b, sigma, c) phi = frac(1, 2) sum_(i, j) (sigma sigma^top)_(i j) partial_i partial_j phi + sum_i b_i partial_i phi + c phi$。若 $u$ 是 $(0, T] times bb(R)^N$ 上的经典 $C^(1,2)$ 解，在 $[0, T] times bb(R)^N$ 上连续，满足 $partial_t u = cal(L)_(b, sigma, c) u$ 与 $u(0, z) = g(z)$，且空间上至多二次增长，$c$ 连续有界，则
$ u(t, x) = E[exp(integral_0^t c(s, X_s^x) dif s) g(X_t^x)] , $
其中 $X^x$ 是以 $x$ 为初值的强解。$c equiv 0$ 时退化为 Kolmogorov 后向表示，$sigma equiv 0$ 时退化为输运–反应方程的确定性表示。
]

系数不必全局 Lipschitz：在每个紧区间上局部 Lipschitz 且满足 Khasminskii 型单调增长条件时，强解仍存在且轨道唯一；去掉单调增长条件则可能出现有限时间爆破。非 Lipschitz 漂移 $b(x) = sqrt(max(x, 0))$ 使解不唯一，而 $exp(W_t + t / 2)$ 满足 $dif X_t = X_t dif t + X_t dif W_t$ 却不满足零漂移的同一方程，说明 Itô 公式中的漂移修正不可省略。
