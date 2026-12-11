== 离散时间鞅变换的尖锐不等式与轨道式超对冲

设 $(Omega, cal(F), mu)$ 为测度空间，$cal(F)_bullet$ 为离散时间滤流，$E$ 为实 Hilbert 空间。过程 $X$ 的鞅变换与两种二次变差由下式给出。

#definition[鞅变换与二次变差][
对过程 $H$ 与 $X$，令
$ (H bullet X)_n = sum_(k=0)^(n-1) H_(k+1)(X_(k+1) - X_k) . $
其可选二次变差与可料二次变差分别为
$ [X]_n = sum_(k=0)^(n-1) norm(X_(k+1) - X_k)^2 , quad chevron.l X chevron.r_n = sum_(k=0)^(n-1) bb(E)[norm(X_(k+1) - X_k)^2 | cal(F)_k] . $
]

可料性是这一理论的关键。

#lemma[可料变换的保持性][
设 $X$ 为 $E$-值鞅，$H_(k+1)$ 关于 $cal(F)_k$ 可测且加权增量可积，则 $H bullet X$ 仍为鞅；若 $X$ 为实值次鞅而 $H$ 非负，则 $H bullet X$ 仍为次鞅。又对停时 $tau$，停时过程有表示 $X_n^tau = X_0 + (H^tau bullet X)_n$，其中 $H^tau$ 是 $tau$ 的可料示性过程。
]

#proof[对第 $n$ 个增量取条件期望并利用可料性即得；停时表示只是望远镜求和。]

在 Hilbert 空间中，平方可积鞅的不同增量彼此正交，$chevron.l X chevron.r$ 恰为过程 $(norm(X_n)^2)$ 的 Doob 可料部分，于是得到 $L^2$ Itô 等距
$ bb(E)[(H bullet X)_n^2] = bb(E)[sum_(k=0)^(n-1) H_(k+1)^2 norm(X_(k+1) - X_k)^2] . $

为得到尖锐常数，固定 $1 < p < infinity$，记 $p^* = op("max")(p, p/(p-1)) >= 2$ 与 $alpha_p = p (1 - (p^*)^(-1))^(p-1) > 0$。

#definition[Burkholder 的 Bellman 函数][
在 $bb(R)^2$ 上令
$ u_p(x, y) = alpha_p (abs(y) - (p^* - 1) abs(x)) (abs(x) + abs(y))^(p-1) , $
并以 $(A_p, B_p)$ 记它的显式超梯度。
]

#lemma[控制与锯齿凹性][
对一切 $x, y in bb(R)$ 有 $abs(y)^p - (p^* - 1)^p abs(x)^p <= u_p(x, y)$，且 $abs(u_p(x, y)) <= alpha_p (p^* - 1)(abs(x) + abs(y))^p$；若 $abs(e) <= abs(d)$，则
$ u_p(x + d, y + e) <= u_p(x, y) + A_p(x, y) d + B_p(x, y) e . $
函数 $u_p$、$A_p$、$B_p$ 都是 Borel 可测的。
]

#proof[按 $abs(y)$ 与 $(p^* - 1)abs(x)$ 的大小分情形作初等估计，零点处由齐次性得到。]

#theorem[尖锐的 Burkholder 变换不等式][
设 $X$ 为 $sigma$-有限滤流上的 $E$-值鞅，$H$ 可料且 $abs(H_(k+1)) <= 1$ 几乎处处，$X_n in L^p(mu; E)$。则
$ norm((H bullet X)_n)_(L^p) <= (p^* - 1) norm(X_n)_(L^p) , $
并且
$ "sup"_n norm((H bullet X)_n)_(L^p) <= (p^* - 1) "sup"_n norm(X_n)_(L^p) . $
]

#proof[把 Bellman 函数作用于 $(X_k, (H bullet X)_k)$，用锯齿凹性沿可料增量逐项展开后取条件期望并归纳；无限时域情形再对上确界取极限。]

取确定性乘子并作对偶可得平方函数估计：对 $p >= 2$ 与 $L^p$ 中的有限鞅差序列 $(d_k)_(k < N)$，
$ norm(sqrt(sum_(k < N) d_k^2))_(L^p) <= (p - 1) norm(sum_(k < N) d_k)_(L^p) <= (p - 1)^2 (p/2) norm(sqrt(sum_(k < N) d_k^2))_(L^p) , $
上界中的 $p/2$ 来自插值的 Khintchine 估计。把它与 Stein 的对偶 Doob 不等式及 $L^p$–$L^q$ 对偶结合，得到 Bourgain–Rosenthal–Schechtman 型估计：若 $g_k^2 <= bb(E)[d_k^2 | cal(G)_k]$ 几乎处处，其中 $cal(G)$ 为辅助滤流，则
$ norm(sum_(k < N) g_k)_(L^p) <= (p - 1)^2 (p/2)^(3/2) norm(sum_(k < N) d_k)_(L^p) , $
对 Doob 差与条件鞅投影也有相应的形式。常数不能换成 $1$：在四点均匀空间上取 $p = 4$ 时不等式严格失效；若去掉可料性，即使 $p = 2$ 也不成立。

轨道式方法完全不用概率测度。设 $cal(S)$ 为离散时间轨道空间，即满足 $T_0 = s_0$ 的轨道 $T : bb(N) -> bb(R)$ 的集合；节点 $(S, j)$ 处的条件轨道空间为
$ cal(S)_((S, j)) = lr(\{ T in cal(S) | T_i = S_i, i <= j \}) . $
按条件空间中第 $j$ 步增量 $Delta_j T = T_(j+1) - T_j$ 的符号，节点分为上升-下降节点、平台节点与套利节点，前两类合称无套利节点。函数在时刻 $n$ 非预期，是指它在每个条件轨道空间 $cal(S)_((S, n))$ 上为常数。组合 $(V, H)$ 的价值过程为
$ Pi_(j, n)^(V, H)(T) = V + sum_(i=j)^(n-1) H_i(T) Delta_i T . $
在扩充实数上采用上加法，约定 $infinity + (-infinity) = infinity$。条件外算子 $overline(I)_j f(S)$ 是使 $f$ 被一列非负条件组合的渐近下极限控制的最小初始资本，$overline(sigma)_j f(S)$ 是 $f$ 在节点 $(S, j)$ 处的超对冲外积分，并令 $underline(sigma)_j f = -overline(sigma)_j(-f)$。零性由外算子刻画：$overline(I)_j abs(f)(S) = 0$ 当且仅当 $f$ 在该节点条件几乎处处为零。条件连续性自下有四种等价刻画，其中之一是 $underline(sigma)_j f <= overline(sigma)_j f$ 对一切 $f$ 成立；在此条件下外积分对可积函数是线性的。序列 $(f_j)$ 称为轨道式超鞅，若它非预期且 $overline(sigma)_j f_(j+1) <= f_j$ 几乎处处；序列 $(overline(sigma)_j f)$ 总是一个轨道式超鞅。

#theorem[轨道式极大不等式与上穿不等式][
设 $H$ 非预期，且 $Pi_(0, n)^(V, H)(S) >= 0$ 对一切 $n$ 与 $S in cal(S)$ 成立。记
$ E_M = lr(\{ S in cal(S) | "sup"_n Pi_(0, n)^(V, H)(S) >= M \}) , $
则对 $M > 0$ 有 $overline(I)(1_(E_M)) <= V / M$；对 $0 <= a < b$，记 $U_infinity(a, b; S)$ 为轨道 $S$ 上穿区间 $lr([a, b])$ 的总次数，则
$ (b - a) overline(I)(U_infinity(a, b; dot)) <= op("min")(V, a) . $
于是使价值过程无上界的轨道以及上穿无穷多次的轨道都构成零集，而在零集之外价值过程收敛。
]

#proof[在价值过程首次越过 $M$ 时停止组合即得极大不等式；上穿不等式来自低买高卖策略与原组合的逐轨道财富比较，再取外算子；收敛性由上穿次数有限的轨道构成零集推出。]

轨道式 Doob 不等式的来源是路径上的恒等式。对非负实数列 $(s_i)$，由 Young–Doob 多项式 $(p - 1) - (p^2/(p - 1)) c + (p/(p - 1))^p c^p$ 的非负性可构造显式的非预期乘子 $lambda_p(x) = -(p^2/(p - 1)) x^(p-1)$，使 $(\op("max")_(i <= T) s_i)^p$ 被终端值 $s_T^p$ 与增量求和 $sum_(i < T) lambda_p(s_i)(s_(i+1) - s_i)$ 的线性组合逐轨道控制，且常数是尖锐的；$p = 1$ 时用乘子 $-op("log") x$，此时 $s_0 > 0$ 的假设不可放宽。证明用到运行最大值的分部求和恒等式。取期望即得离散时间 Doob 不等式的尖锐形式：设 $S$ 为次鞅，$S_0 >= 0$ 几乎处处，$1 < p < infinity$，则
$ psi_p(norm(S_0)_(L^p), norm(op("max")_(i <= T) S_i)_(L^p)) <= norm(S_T)_(L^p) , quad psi_p(c, x) = (p - 1)/p x + c^p/(p x^(p-1)) , $
其中 $psi_p(c, dot)$ 在 $lr([c, infinity))$ 上严格单调。由此可得常数 $p/(p - 1)$ 的经典极大不等式；在 $p = 2$ 时有更精细的
$ norm(op("max")_(i <= T) S_i)_(L^2) <= norm(S_T)_(L^2) + norm(S_T - S_0)_(L^2) , $
而 $p = 1$ 时需假设终端值 $L log L$ 可积。

与上述不等式相邻的另一个模型是有限整数区间上的随机沙堆。设 $a <= b$，配置 $eta$ 在每个格点 $v in lr([a, b])$ 上取整数值；若 $eta(v) >= 2$ 则称 $v$ 不稳定，若处处 $eta(v) <= 1$ 则称配置稳定。在不稳定格点 $v$ 处的一次倒塌以各 $1/3$ 的概率向左、向右或同时向两侧各送出一个粒子，相应的增量向量为 $delta_(v-1) - delta_v$、$delta_(v+1) - delta_v$ 与 $delta_(v+1) + delta_(v-1) - 2 delta_v$，这就给出了 $v$ 处的均匀倒塌分布。区间的平移给出 $lr([1, b - a + 1])$ 与 $lr([a, b])$ 之间的保序等价。
