== 接触过程的相变

设 $G = (V, E)$ 为简单图，$lambda$ 为感染率：感染者以速率 $1$ 恢复，并沿每条边以速率 $lambda$ 传染。组合工具是有限指标集 $I$ 上的乘积 Bernoulli 测度：参数 $pi = (pi_e)_(e in I)$ 下配置 $omega$ 的权为 $product_(e in I) pi_e^(omega_e) (1 - pi_e)^(1 - omega_e)$，加权求和即得期望与概率，并满足边缘化与独立分解。沿 logistic 轨道 $p(u) = frac(e^u p_0, (1 - p_0) + e^u p_0)$（满足 $p' = p(1 - p)$）对单调事件求导，导数为各坐标翻转概率之和，这是 Margulis–Russo 公式；单调事件的概率关于参数向量单调。

#definition[Harris 图环境][
环境 $omega$ 为每个顶点 $u$ 指定恢复标记集 $R_u (omega) subset bb(R)$，为每个有序对 $(u, v)$ 指定箭头集 $A_(u v)(omega) subset bb(R) times bb(R)$；$(t, r) in A_(u v)(omega)$ 表示时刻 $t$ 有一条阈值为 $r$ 的箭头由 $u$ 指向 $v$，当 $u, v$ 相邻且 $r in [0, lambda)$ 时称其在速率 $lambda$ 下活跃。开感染路径 $(s, u) arrow.r.squiggly (t, v)$ 归纳定义：$u$ 在 $[s, t]$ 上无恢复标记时可原地停留，遇到活跃箭头时可跳到相邻顶点。初始感染集 $A$ 在时刻 $t$ 的感染集为 $xi_t^A (omega) = lr(\{ v in V | exists u in A, (0, u) arrow.r.squiggly (t, v) \})$。环境可作时间平移 $theta_s omega$、以 $T$ 为终点的反射 $cal(R)_T omega$（时刻变为 $T - tau$，箭头端点互换），也可沿顶点映射拉回。
]

#theorem[路径式的聚合自对偶][
对任意 $t >= 0$ 与 $A, B subset V$，$xi_t^A (omega) inter B != emptyset$ 当且仅当 $xi_t^B (cal(R)_t omega) inter A != emptyset$。
]

把从 $A$ 通往 $B$ 的开路径反向：反射把箭头时刻变为 $T - tau$ 并互换端点，恢复标记随之反射，故反向路径恰是反射环境中从 $B$ 通往 $A$ 的开路径，反向映射给出逆命题；路径可在任意中间时刻分解为两段，拼接性质同时给出 Chapman–Kolmogorov 分解。

典型概率空间上，每个顶点配一条速率为 $1$ 的恢复时钟流，每个有序对配一条速率为 $lambda$ 的箭头流，各流为独立的单位速率指数间隔序列，其无穷乘积测度给出典型环境；可数图上几乎必然没有同时发生的活跃箭头，相关事件均可测，有限图上图表示给出的期望与半群完全一致。在确定性时刻 $t$ 把每条时钟流拆成 $[0, t]$ 上的过去部分与 $t$ 之后重启的未来部分，二者独立且各自保持原测度，由此得到感染集的半群复合与多时刻 Harris–FKG 不等式。

有限图上感染配置是 $V$ 的有限子集，生成元 $cal(L)_(G, lambda)$ 由恢复跳跃与沿边的传染跳跃速率给出，半群为 $P_t = exp(t cal(L)_(G, lambda))$。它关于击中核 $H(xi, eta) = bb(1)_(xi inter eta != emptyset)$ 自对偶，保持包含单调性、并次可加性以及关于子图和速率的单调性，并在边封闭的两两不交的顶点块上分解为各诱导子图半群的乘积。动态 Harris–FKG 断言单调可观测量 $f, g$ 满足 $(P_t f)(xi) (P_t g)(xi) <= (P_t (f g))(xi)$。每个有限图上存在 $delta in (0, 1]$ 使存活概率经单位时间后至多为 $1 - delta$，故有限图上存活概率随时间趋于零。

记 $s_t (G, lambda, A)$ 为包含 $A$ 的有限顶点集上有限子图存活概率的上确界，$theta (G, lambda, A) = inf_(t >= 0) s_t (G, lambda, A)$，并令 $lambda_c (G, v)$ 为使 $theta (G, lambda, lr(\{v\})) > 0$ 的非负速率的下确界；有限图上 $theta = 0$ 且 $lambda_c = infinity$。

#theorem[亚临界灭绝与 Hammersley 下界][
设图的最大度不超过 $Delta$，$A$ 为有限初始集。若 $op("max")(lambda, 0) Delta < 1$，则 $s_t (G, lambda, A) <= abs(A) e^(-(1 - op("max")(lambda, 0) Delta) t)$ 且 $theta (G, lambda, A) = 0$；若每个顶点的邻域至多含 $Delta$ 个点且 $Delta >= 1$，则 $lambda_c (G, v) >= 1 / Delta$。
]

#proof[
对感染质量 $cal(N)(xi) = abs(xi)$ 计算生成元：每个感染者以速率 $1$ 减少一点，每条边至多以速率 $lambda$ 增加一点，故 $(cal(L) cal(N))(xi) <= (op("max")(lambda, 0) Delta - 1) cal(N)(xi)$。由此得质量的指数衰减，再对有限子图取上确界；令 $t -> infinity$ 即得灭绝，并给出临界速率的下界。超临界一侧由 $lambda_c$ 的定义与单调性得到。
]

砖块重整化需要两个组合输入。其一是两点全感染门：若 $u, v$ 相邻，$lambda >= 1$，$h >= 0$，且 $u in xi$ 或 $v in xi$，则时间 $h$ 后 $u, v$ 同时感染的概率至少为 $e^(-2h) - e^(-(1 + lambda) h)$；单边传染下界由同一计算给出。其二是第一象限上的有向点渗流：记 $theta_("op")(p)$ 为从原点出发的湿簇无限的概率，若 $p in (255/256, 1]$，则
$ 1 - theta_("op")(p) <= (1 - p) + frac(1, 4) sum_(m = 0)^infinity (16 sqrt(1 - p))^(m + 2) . $
这是 Peierls 论证：有限湿簇的有向对偶边界是锚定的简单有向闭轮廓，按长度与其右手象限上的闭格点数分层计数即得。

#theorem[整数格点上的 Harris 相变][
对每个 $d >= 1$ 与 $x in bb(Z)^d$，
$ 0 < frac(1, 2 d) <= lambda_c (bb(Z)^d, x) <= 45056 < infinity . $
]

#proof[
下界由期望质量衰减给出，因为 $bb(Z)^d$ 的度为 $2 d$。上界：取 $T > 0$ 与 $lambda >= 1$，令 $p = e^(-2T) - e^(-(1 + lambda) T)$，把第一象限的格点 $(x, y)$ 对应到直线上的两点门区间 $I_(x y) = lr(\{x - y, x - y + 1\})$；同层的门区间两两不交，相邻层的恰交于一点。由两点全感染门界与块分解，直线上沿砖块方向的存活概率控制参数为 $p$ 的有向点渗流，即 $theta_("op")(p) <= theta (bb(Z), lambda, 0)$。取 $lambda = 45056$ 及适当的 $T$ 使 $p >= 1023/1024$，此时 $theta_("op")(p) >= 895/1024$；直线到 $bb(Z)^d$ 的图嵌入把结论搬到所有维数。
]

零维格点上对一切 $lambda$ 都有 $lambda_c = infinity$。对 $d$ 次正则树 $bb(T)^d$，$d <= 1$ 时树有限，故 $lambda_c = infinity$；$d >= 2$ 时 $1/d <= lambda_c (bb(T)^d, v) <= 45056$，且 $bb(T)^2$ 与 $bb(Z)$ 的临界速率相同。把存活加强为某固定顶点在任意大时刻仍被感染，即局部存活，它蕴含整体存活，临界速率不小于 $lambda_c$；有限图上局部存活概率恒为零，亚临界时期望灭绝时间有限。
