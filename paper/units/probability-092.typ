== Lévy 过程的基础理论

设 $E$ 为赋范空间。取值于 $E$ 的随机过程 $(X_t)_(t >= 0)$ 称为 Lévy 过程，若 $X_0 = 0$ 几乎处处，每个 $X_t$ 可测，增量相互独立，且 $X_t - X_s$ 的分布只依赖于 $t - s$。若其轨道右连续且有左极限，则称为 càdlàg Lévy 过程；这样的过程几乎必然在每个固定时刻连续。轨道在 $t$ 处的左极限记作 $X_(t-)$，跳跃大小为 $Delta X_t = X_t - X_(t-)$。

#definition[谱正过程与从属过程][
实值 càdlàg Lévy 过程称为谱正的，若其轨道没有负跳跃；称为从属过程，若其轨道在 $[0, infinity)$ 上单调不减。
]

测度 $nu$ 称为 $E$ 上的 Lévy 测度，若 $nu(\{0\}) = 0$ 且 $integral_E min(1, norm(x)^2) dif nu < infinity$；若还有 $integral_E min(1, norm(x)) dif nu < infinity$，则称其具有有限变差。Lévy 测度在任意正半径之外总质量有限，其和仍为 Lévy 测度。

Lévy 过程的边际分布构成卷积半群，即满足 $P_0 = delta_0$ 与 $P_(s+t) = P_s * P_t$ 的概率测度族。有限跳强度 $nu$ 给出复合 Poisson 半群，其特征函数为 $exp(t integral (e^(i lr(chevron.l z, u chevron.r)) - 1) dif nu(z))$，无穷小生成元为 $(L_nu f)(x) = integral (f(x + z) - f(x)) dif nu(z)$。

#theorem[Lévy–Khintchine 定理][
设 $b in bb(R)^d$，$Q$ 为半正定矩阵，$nu$ 为 $bb(R)^d$ 上的 Lévy 测度。则存在卷积半群 $(P_t^tau)_(t >= 0)$，使得
$ hat(P_t^tau)(u) = exp(t Psi_tau(u)) $
对一切 $t >= 0$ 与 $u in bb(R)^d$ 成立，其中
$ Psi_tau(u) = i lr(chevron.l b, u chevron.r) - frac(1, 2) lr(chevron.l u, Q u chevron.r) + integral (e^(i lr(chevron.l z, u chevron.r)) - 1 - frac(i lr(chevron.l z, u chevron.r), 1 + norm(z)^2)) dif nu(z) $.
反之，每个无穷可分概率测度都唯一地表示为某个三元组 $tau$ 的 $P_1^tau$，且其特征函数处处不为零。
]

#proof[存在性由补偿核对 $nu$ 的可积性与特征函数的连续性定理得到；唯一性则由特征指数在漂移、协方差与 Lévy 测度上的逐项可辨识性推出。]

对 càdlàg 轨道与阈值 $a > 0$，$(0, t]$ 内跳跃大小至少为 $a$ 的时刻只有有限多个，其跳跃之和记作 $X_t^((a))$，称为大跳部分，而 $X_t - X_t^((a))$ 称为小跳部分。

#proposition[大跳的复合 Poisson 律][
设 $X$ 为实值 càdlàg Lévy 过程，$nu$ 为其 Lévy 测度，$a > 0$。则对每个 $t >= 0$，大跳部分 $X_t^((a))$ 服从跳强度为 $nu$ 在 $[a, infinity)$ 上的限制的复合 Poisson 分布，并与小跳部分独立。
]

#theorem[时间反转对偶与 Spitzer 恒等式][
设 $X$ 为实值 càdlàg Lévy 过程，$t >= 0$，则 $sup_(0 <= s <= t) (X_t - X_s)$ 与 $sup_(0 <= s <= t) X_s$ 同分布。设 $(S_k)_(k >= 0)$ 为独立同分布增量随机游走的部分和，$M_n = max_(0 <= k <= n) S_k$，则 $bb(E)[M_n] = sum_(k=1)^n frac(1, k) bb(E)[max(0, S_k)]$；对 $n$ 作几何加权求和即得几何时间的相应恒等式。
]

#proof[第二个等式来自循环移位恒等式：把长度为 $n$ 的增量在 $n$ 个起点上循环移位并求和，恰得到最大增量的 $n$ 倍，再取期望即得所述公式。]

从属过程 $H$ 的 Laplace 指数形如 $f(lambda) = b lambda + integral_(0, infinity) (1 - e^(- lambda x)) dif nu(x)$，其中 $b >= 0$。其逆过程定义为 $L(t) = inf lr(\{ x >= 0 : H(x) >= t \})$，在 $H$ 严格递增时具有连续轨道，并关于时间与样本联合可测。

#theorem[逆从属过程的指数时间恒等式][
设 $H$ 为非平凡的 Bernstein 从属过程，Laplace 指数为 $f$，$tau$ 为与之独立的参数 $lambda > 0$ 的指数随机变量，则 $L(tau)$ 服从参数为 $f(lambda)$ 的指数分布。若再用独立的参数为 $a$ 的指数时间截断 $L$，则所得分布的参数为 $a + f(lambda)$。
]

Lévy 测度 $nu$ 的 Blumenthal–Getoor 指标定义为 $beta = inf lr(\{ p > 0 : integral_(0 < norm(x) < 1) norm(x)^p dif nu < infinity \})$。它总满足 $0 <= beta <= 2$，对有限变差测度与从属过程的 Lévy 测度有 $beta <= 1$；当 $p > beta$ 时小跳的 $p$ 阶矩可积。

无穷可分性在卷积与弱收敛下封闭，且在线性映射的推前下保持；每个卷积半群的边际分布都是无穷可分的。高斯分布与复合 Poisson 分布给出无穷可分的典型例子，而对称 Bernoulli 分布的特征函数会取到零，故不是无穷可分的。与之相关，支撑在非退化格点上的概率测度是拟无穷可分的，当且仅当其特征函数处处不为零；这一判据的必要性在去掉离散性假设后不再成立，指数分布即为反例。

在轨道空间方面，$[0, 1]$ 上的 càdlàg 函数空间配以由时间变换的对数斜率界定义的 Billingsley 度量是完备的，从而是 Polish 空间。由 càdlàg 轨道 $L$ 驱动的 Ornstein–Uhlenbeck 过程可逐轨道地写成 $Y_t = e^(- lambda t) Y_0 + L_t - lambda integral_0^t e^(- lambda (t - u)) L_u dif u$；其转移三元组的特征指数为 $integral_0^t Psi_tau(e^(- lambda s) u) dif s$，并满足 Chapman–Kolmogorov 关系。
