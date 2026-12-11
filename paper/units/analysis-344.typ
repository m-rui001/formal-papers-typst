== 退化抛物方程的预解式方法与多孔介质方程

设 $X$ 为实赋范空间。增生预解式族是构造非线性压缩半群的基本工具，它把椭圆型预解式与抛物型演化联系起来。

#definition[增生预解式族与广义定义域][
对每个 $lambda > 0$ 给定映射 $J_lambda : X -> X$。称 $(J_lambda)$ 为增生预解式族，若每个 $J_lambda$ 是 $1$-Lipschitz 的，且对任意 $lambda, mu > 0$ 成立预解恒等式
$ J_mu x = J_lambda lr(( frac(lambda, mu) x + lr((1 - frac(lambda, mu))) J_mu x )) $。
称点 $x$ 属于广义定义域 $hat(D)(J)$，若存在常数 $L$ 使 $norm(J_lambda x - x) <= lambda L$ 对一切 $lambda > 0$ 成立。
]

#lemma[Kobayashi–Crandall–Liggett 离散格点比较][
设 $(J_lambda)$ 为增生预解式族，$x in hat(D)(J)$ 且相应常数为 $L$。则对任意 $lambda, mu > 0$ 与 $m, n in bb(N)$，
$ norm(J_lambda^m x - J_mu^n y) <= norm(x - y) + L sqrt((m lambda - n mu)^2 + m lambda^2 + n mu^2) $，
其中 $J_lambda^m$ 表示 $m$ 次迭代。特别地，预解式值域中的点自动属于广义定义域。
]

#proof[
对两个格点上的迭代逐步应用预解恒等式与压缩性，并把每一步的误差用 $L$ 控制；所得误差的平方和给出右端的平方根。
]

#theorem[Crandall–Liggett 指数公式][
设 $X$ 为实 Banach 空间，$(J_lambda)$ 为增生预解式族。对 $t > 0$ 令
$ S(t)x = lim_(n -> infinity) J_(t\/n)^n x $，并令 $S(0)x = x$。若 $x in overline(hat(D)(J))$，则极限存在；$S(t)$ 在 $overline(hat(D)(J))$ 上是压缩映射，并满足半群律 $S(s + t)x = S(s)(S(t)x)$。对 $x in hat(D)(J)$，映射 $t |-> S(t)x$ 以 $L$ 为 Lipschitz 常数；对 $x in overline(hat(D)(J))$，它在 $[0, infinity)$ 上强连续。进一步，若一列增生预解式族逐点收敛，则相应的半群随之稳定。
]

#proof[
离散格点比较给出隐式 Euler 逼近的柯西性；压缩性、半群律与时间连续性由同一比较估计取极限得到。
]

最简单的例子是 $J_lambda x = (1 + lambda)^(-1) x$，它生成指数衰减半群 $S(t)x = exp(-t)x$；而实直线上的倍增映射 $x |-> 2x$ 不是增生预解式。预解式方法也给出 $L^1$ 框架下的压缩性判据。

#lemma[Crandall–Tartar 引理][
设 $(Omega, mu)$ 为测度空间，$D$ 为可积函数中关于上确界 $u or v$ 封闭的集合，$T : D -> D$ 保持积分。若 $T$ 保持序，即由 $u <= v$ 可得 $T u <= T v$，则
$ integral abs(T u - T v) dif mu <= integral abs(u - v) dif mu $。
反之，对保积分的 $T$，序保持、正部压缩与 $L^1$ 压缩三者互相等价。
]

#proof[
把 $|T u - T v|$ 写成正部与负部之和，并利用 $T$ 对 $u or v$ 的序关系以及积分守恒逐项比较。
]

该引理适用于空间平移等保持序与积分的算子。与之配套的是 $L^1$ 空间中的相对紧性判据。

#theorem[Kolmogorov–Riesz 预紧性][
设 $(f_n)$ 是 $L^1(bb(R))$ 中的序列。若它一致有界，平移等度连续，即
$ sup_n integral abs(f_n (x + h) - f_n (x)) dif x -> 0 quad (h -> 0) $，
并且在无穷远处一致紧，则 $(f_n)$ 在 $L^1(bb(R))$ 中有收敛子列。
]

两个条件都不可去掉：平移的示性函数 $1_([n, n + 1])$ 满足其余两条却无收敛子列，而 $sin(2 pi (n + 1) x) 1_([0, 1])$ 满足其余两条亦然。

一维 Helmholtz 算子 $1 - alpha partial_(x x)$ 的预解式可由指数核显式表示。设 $alpha > 0$，令
$ G_alpha (x) = frac(1, 2 sqrt(alpha)) exp(- abs(x) / sqrt(alpha)) $。
则 $G_alpha$ 非负、连续、可积，总质量为 $1$，且逐点不超过 $(2 sqrt(alpha))^(-1)$。对 $g in L^1(bb(R))$，卷积
$ T_alpha g (x) = integral_(-infinity)^infinity G_alpha (x - y) g(y) dif y $
保持序与总积分，并满足 Young 型压缩 $integral abs(T_alpha g) dif x <= integral abs(g) dif x$。其预解式意义由恒等式
$ integral_(-infinity)^infinity G_alpha (x - y) lr(( phi(x) - alpha phi''(x) )) dif x = phi(y) $
给出，其中 $phi in C_c^infinity(bb(R))$；从而在分布意义下 $(1 - alpha partial_(x x))(T_alpha g) = g$。

在带 Fisher–KPP 反应的多孔介质方程 $u_t = Delta(u^m) + u(1 - u)$（$m > 1$）中，压力变量
$ v = frac(m, m - 1) u^(m - 1) $ 与密度互为反函数 $u = lr((frac(m - 1, m) v))^(1 / (m - 1))$，单位密度对应平衡压力 $v_* = frac(m, m - 1)$，反应项化为
$ f(v) = (m - 1) v lr((1 - lr((frac(m - 1, m) v))^(1 / (m - 1)))) $。
Darcy 通量的演算、反应项的 PQV 型界与 Riccati 障碍函数，以及 $bb(R)^N$ 上的弱解概念，均在这一坐标下展开。

一维 Dirichlet 正弦基
$ e_k (x) = frac(1, sqrt(L)) sin(frac((k + 1) pi (x + L), 2 L)) $，$x in [- L, L]$，
给出 Parseval 恒等式与 $N$ 模投影。光滑截断 $chi_R$ 支于 $[- 2 R, 2 R]$ 且在 $[- R, R]$ 上等于 $1$；正则化扩散系数 $min(q / w, 1 / epsilon) + epsilon$ 与区间积分的 Cauchy–Schwarz 估计是椭圆与抛物唯一性证明的辅助工具。

最后考虑一维多孔介质方程 $u_t = frac(1, 2) (u^(m + 1))_(x x)$，其中 $m > 0$。记
$ rho(m) = frac(m, 2 (m + 2)) $，$ D(m) = rho(m)^(-1/2) cal(B) lr((frac(1, 2), frac(m + 1, m))) $，
自由边界半径为
$ Pi^theta (t) = frac(theta^(m / (m + 2)) (m + 1)^(1 / (m + 2)), 2^(1 / (m + 2)) rho(m)^(1/2) D(m)^(m / (m + 2))) t^(1 / (m + 2)) $。
源型自相似解定义为
$ hat(U)(x, t; theta) = t^(-1 / (m + 2)) lr(( max(0, lr((frac(sqrt(2) theta, D(m) sqrt(m + 1))))^(2 m / (m + 2)) - frac(2 rho(m) x^2, (m + 1) t^(2 / (m + 2)))) ))^(1 / m) $
（$t > 0$），并在 $t <= 0$ 时取 $0$。

#theorem[一维 ZKB 源解的性质][
设 $m > 0$，$theta > 0$。则对一切 $t > 0$ 有质量守恒 $integral_(-infinity)^infinity hat(U)(x, t; theta) dif x = theta$；在开集 $lr(\{ (x, t) | t > 0 and abs(x) < Pi^theta (t) \})$ 上逐点成立
$ partial_t hat(U) = frac(1, 2) partial_(x x) lr((hat(U)^(m + 1))) $。
对任意 $epsilon > 0$、$T > 0$ 及满足 $phi(dot, T) = 0$ 的 $C^2$ 检验函数 $phi$，时间平移后的解在 $bb(R) times [0, T]$ 上满足该方程的弱恒等式，即把 $hat(U)(x, t + epsilon; theta)$ 与通量 $frac(1, 2) hat(U)(x, t + epsilon; theta)^(m + 1)$ 分别与 $partial_t phi$、$partial_(x x) phi$ 配对所得的积分为零；并且 $t |-> hat(U)(dot, t + epsilon; theta)$ 在 $L^1(bb(R))$ 中连续。在 $t = 1$、$theta = 1$ 时，其分布函数是 Beta 分布 $cal(B) lr((frac(m + 1, m), frac(m + 1, m)))$ 经仿射变换 $b |-> 2 Pi (b - frac(1, 2))$ 后的分布函数，其中 $Pi$ 为此时的支集半径。
]

#proof[
支集内部的情形由直接微分验证；自由边界上的边界项因解在该处消失而消失，弱恒等式随之成立。质量守恒由自相似缩放与 Beta 积分给出，分布函数的识别是同一积分的仿射换元。
]

其空间原函数 $v_epsilon (x, t; theta) = integral_(-infinity)^x hat(U)(y, t + epsilon; theta) dif y$ 则用于熵型论证。
