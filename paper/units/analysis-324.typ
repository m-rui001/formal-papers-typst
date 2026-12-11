== 单相 Stefan 自由边界问题与 Ornstein–Uhlenbeck 权空间

一维因果高斯热核定义为
$ K(x, sigma) = cases((4 pi sigma)^(-1/2) exp(- x^2 / (4 sigma)) & "若" sigma > 0, 0 & "若" sigma <= 0), $
其空间导数为 $K_x(x, sigma) = - x / (2 sigma) K(x, sigma)$ 与 $K_(x x)(x, sigma) = (x^2 / (4 sigma^2) - (2 sigma)^(-1)) K(x, sigma)$（$sigma <= 0$ 时均取零）。在 $sigma = 0$ 处的截断使得对每个 $x != 0$，函数 $tau |-> K(x, tau)$ 在整个 $bb(R)$ 上可微并满足 $partial_tau K = K_(x x)$；在 $sigma_0 > 0$ 处，$K$、$K_x$、$K_(x x)$ 关于 $(x, sigma)$ 联合连续。

#theorem[热核的一致估计与跳跃积分][若 $x != 0$，则对一切 $sigma$ 有 $K(x, sigma) <= (sqrt(pi) abs(x))^(-1)$；对每个 $delta > 0$，$K$、$abs(K_x)$、$abs(K_(x x))$ 在 $abs(x) >= delta$、$sigma in bb(R)$ 上一致有界。若 $sigma > 0$，则
  $ abs(K_x(x, sigma)) <= M / (4 sqrt(pi) sqrt(sigma)) quad (abs(x) <= M sigma), quad abs(K_(x x)(x, sigma)) <= 1 / (2 sqrt(pi) sigma sqrt(sigma)), $
  $ integral_(-infinity)^infinity abs(K_x(z, sigma)) dif z = 1 / sqrt(pi sigma). $
  对 $h > 0$ 与 $0 < d_0 <= d$，有
  $ 0 <= integral_0^d (-2 K_x(h, sigma)) dif sigma <= 1, quad 1 - integral_0^d (-2 K_x(h, sigma)) dif sigma <= h / sqrt(pi d_0). $]

归一化高斯 $rho(y) = (4 pi)^(-N/2) exp(- norm(y)^2 / 4)$ 与 $bb(R)^N$ 上的单位时间热核一致，它处处为正、任意阶光滑且总积分为 $1$。

#definition[高斯权空间][对 $theta in bb(R)$，$X_theta$ 是 $bb(R)^N$ 上满足
  $ norm(f)_theta = op("sup")_(y in bb(R)^N) exp(theta norm(y)^2 / 4) abs(f(y)) < infinity $
  的连续函数所成的 Banach 空间。]

当 $theta_1 <= theta_2$ 时有连续线性嵌入 $X_(theta_2) arrow.r.hook X_(theta_1)$；当 $theta > 0$ 时积分是 $X_theta$ 上的连续线性泛函，且 $rho in X_theta$（$theta <= 1$）。因此 $P f = (integral f) rho$ 与 $Q = I - P$ 是 $X_theta$ 上的连续线性投影，并满足 $norm(P) <= theta^(-N/2)$。所需的积分恒等式为
$ (4 pi b)^(-N/2) integral_(bb(R)^N) exp(- norm(y - omega x)^2 / (4 b) - gamma norm(x)^2 / 4) dif x = D^(-N/2) exp(- gamma norm(y)^2 / (4 D)), quad D = omega^2 + gamma b, $
其中 $b, gamma > 0$；特别地 $integral rho^q dif y = (4 pi)^(-N(q-1)/2) q^(-N/2)$。

#definition[单相 Stefan 自由边界问题][设 $alpha, beta, k > 0$，$T_"m" in bb(R)$，$s_0 > 0$，初值 $T_0$ 定义在 $[0, s_0]$ 上，边界热流 $q$ 在 $[0, infinity)$ 上分段连续。记
  $ overline(Omega)_s = lr(\{ (x, t) in bb(R)^2 | t >= 0, 0 <= x <= s(t) \}), quad Omega_s = lr(\{ (x, t) in bb(R)^2 | t > 0, 0 < x < s(t) \}). $
  称 $(T, s)$ 为古典解，若 $s(0) = s_0$，$T$ 在 $Omega_s$ 上满足 $T_t = alpha T_(x x)$，并且 $T(x, 0) = T_0(x)$，$T_x(0, t) = - q(t) / k$，$T(s(t), t) = T_"m"$，$dot(s)(t) = - beta T_x(s(t), t)$，其中最后一个导数取界面内侧的极限。]

相应的总焓为 $H(t) = (k / alpha) integral_0^(s(t)) (T(x, t) - T_"m") dif x + (k / beta) s(t)$。沿曲线 $gamma$、带密度 $mu$ 的因果单层热位势为
$ S[gamma, mu](x, t) = integral_0^T K(x - gamma(tau), t - tau) mu(tau) dif tau. $
若 $abs(gamma) <= Gamma$、$abs(mu) <= M$，则当 $x > Gamma$ 时 $abs(S[gamma, mu](x, t)) <= (T M / sqrt(pi)) / (x - Gamma)$；在曲线之外它是 $C^(2, 1)$ 的并满足热方程。

#lemma[单层位势的法向导数跳跃][设 $gamma$ 在 $[0, T]$ 上 Lipschitz，$mu$ 在 $[0, T]$ 上可测有界，$t_0 in (0, T]$ 且 $mu$ 在 $t_0$ 处连续。记直接值 $V(t_0) = integral_0^T K_x(gamma(t_0) - gamma(tau), t_0 - tau) mu(tau) dif tau$。则当 $(x, t)$ 从 $x > gamma(t)$ 一侧趋于 $(gamma(t_0), t_0)$ 时 $S_x(x, t) -> V(t_0) - mu(t_0) / 2$，从 $x < gamma(t)$ 一侧趋于时 $S_x(x, t) -> V(t_0) + mu(t_0) / 2$。]

在归一化参数 $alpha = beta = k = 1$、$T_"m" = 0$ 下，温度可写成 $u = U_0 + 2 S[0, q] + S[s, v] + S[-s, v]$，其中 $U_0$ 是偶延拓初值的 Cauchy 热位势。自由边界由界面梯度密度 $v$ 给出：$s(t) = s_0 - integral_0^t v(tau) dif tau$；$v$ 在 $[0, T]$ 上连续，在 $0$ 处取初值在 $s_0$ 处的导数，并满足曲线上的 Volterra 积分方程 $v(t) = 2 u_x(s(t), t)$（直接值意义下）。这样的解对使 $u$ 在外部区域 $x >= s(t)$ 上恒为零。若 $u_0 >= 0$、$q >= 0$，则 $u >= 0$、$v <= 0$、$s >= s_0$；若 $abs(u_0') <= G$ 且 $0 <= q <= B$，则 $abs(v(t)) <= op("max")(G, op("max")(B, 0))$，该界与时域长度无关。相应的不动点算子 $Phi$ 满足：若 $w_1 = w_2$ 于 $[0, t_s]$，$abs(w_1 - w_2) <= D$ 于 $[t_s, t]$，$0 < t - t_s <= 1$，则
$ abs(Phi w_1 (t) - Phi w_2 (t)) <= C sqrt(t - t_s) D, $
其中 $C$ 只依赖于数据。由此得到有限时域上的唯一性，并可沿嵌套时域延拓为整体解。

#theorem[Cannon–Fasano–Primicerio 全局古典适定性][设 $alpha, beta, k > 0$，$T_"m" in bb(R)$，$s_0 > 0$，$T_0 in C^1([0, s_0])$ 满足 $T_0 >= T_"m"$ 且 $T_0(s_0) = T_"m"$，$q$ 在 $[0, infinity)$ 上分段连续、非负且有上界。则单相 Stefan 问题存在唯一的古典解 $(T, s)$，并且 $T >= T_"m"$，$s$ 单调不减，$H(t) - H(0) = integral_0^t q(tau) dif tau$。若 $q$ 连续且 $0 <= q <= Q$，则还有 $dot(H)(t) = q(t)$ 以及 $s(t)$ 的线性上界。]

#proof[先用仿射变换把参数化为 $alpha = beta = k = 1$、$T_"m" = 0$。把温度写成上述层位势并令自由边界满足 $s(t) = s_0 - integral_0^t v$，问题化为关于 $v$ 的 Volterra 积分方程。抛物超解的极小原理与线性障碍函数给出 $v$ 的一致界，使解可以逐步延拓到任意长的时域；平方根型压缩估计给出有限时域上的唯一性；严格单调比较（以倾斜正弦函数为障碍）则把唯一性带回一般参数。]

上述定性结论的来源是弯曲时空板 $S_(t_1, t_2) = lr(\{ (x, t) | t in [t_1, t_2], 0 <= x <= s(t) \})$ 上的抛物极小原理：当 $s$ 连续时该板是紧的，并且在其上可以对带移动上界的积分求导。由极小原理得到 $T >= T_"m"$，进而界面梯度 $T_x(s(t)^-, t) <= 0$，界面速度 $dot(s)(t) >= 0$，故 $s(t) >= s_0$。在零热流与常值熔点初值的情形，这一单调性连同焓守恒说明平衡解是唯一的。

以 $s(t) = s_0 + c t$（$c >= 0$）为界面的指数行波 $T = T_"m" + (alpha / beta) (exp(c / alpha (s_0 + c t - x)) - 1)$ 是古典解，其边界热流为 $q(t) = (k c / beta) exp(c / alpha (s_0 + c t))$；$c = 0$ 时退化为平衡解。反之，若 $T_0(s_0) != T_"m"$，或常负热流 $q equiv -1$，则不存在整体古典解，这说明初值相容性与热流非负性不可省去。
