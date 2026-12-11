== 常微分方程的比较、不变性与线性稳定性

设 $E$ 为实赋范空间。曲线在紧区间上绝对连续，指它可表示为其几乎处处导数的积分；两条绝对连续曲线的内积仍绝对连续，并满足乘积法则与微积分基本定理。全文以 $integral_s^t$ 记区间积分。

#definition[常数速率的 Grönwall 上界][对 $delta, K, epsilon, x in bb(R)$，令 $G(delta, K, epsilon, x) = delta e^(K x) + epsilon integral_0^x e^(K (x - s)) dif s$。当 $delta, epsilon, x >= 0$ 时，$G$ 关于 $delta$、$epsilon$ 与 $K$ 单调不减，且 $G <= e^("max"(K, 0) x) (delta + epsilon x)$；当 $K <= 0$ 时进一步有 $G <= delta e^(K x) + epsilon x <= delta + epsilon x$。]

#lemma[Grönwall 比较][设 $u$ 在 $[t_0, t_1]$ 上绝对连续，$a, b$ 在其上可积，且几乎处处有 $u'(t) <= a(t) u(t) + b(t)$。则 $u(t) <= u(t_0) e^(integral_(t_0)^t a(r) dif r) + integral_(t_0)^t e^(integral_s^t a(r) dif r) b(s) dif s$。在内积空间中，若 $u$ 连续且有右导数，$norm(u(a)) <= delta$，并对所有 $s$ 有 $chevron.l u(s), u'(s) chevron.r <= alpha norm(u(s))^2 + epsilon norm(u(s))$，其中 $epsilon >= 0$，则 $norm(u(t)) <= e^("max"(alpha, 0) (t - a)) (delta + epsilon (t - a))$。]

#proof[第一式由对 $u(t) e^(- integral_(t_0)^t a)$ 求导并积分得到；第二式先对平方范数应用同一论证，再取平方根，速率的三种符号统一为上述包络。]

#theorem[箱体与质量单纯形的不变性][设 $iota$ 为有限指标集，$l <= u$，且 $v(t, x)$ 对 $t$ 连续、在闭超立方体 $Q = lr(\{ x | forall i, l <= x_i <= u \})$ 上对 $x$ 一致 $L$-Lipschitz，并在 $Q$ 的每个边界面指向内部。则对任意 $x_0 in Q$ 与紧区间 $[a, b]$，初值问题 $x' = v(t, x)$ 在 $[a, b]$ 上有唯一解，且解始终留在 $Q$ 内。若 $v$ 的各分量之和恒为零，并在非负象限的边界指向内部，则质量单纯形 $lr(\{ x | (forall i, 0 <= x_i) and sum_i x_i = N \})$ 正向不变；该单纯形紧，并含于闭超立方体 $lr([0, N])^iota$。]

#proof[对到达边界的分量用单侧导数与 $L$-Lipschitz 条件作比较即可阻止越界；把各分量相加得质量守恒，结合非负象限的不变性即得单纯形的不变性。存在唯一性由一致 Lipschitz 条件与紧集上的 Grönwall 界给出。]

右端受到扰动时，两条轨道的差满足 $norm(x(t) - y(t)) <= G(norm(x(a) - y(a)), L, delta, t - a)$，其中 $delta$ 控制扰动的范数；线性方程的反向终值问题有同一形式的界。常时滞方程 $u'(t) = f(t, u(t), u(t - tau))$ 在 $[-tau, 0]$ 上给定连续初值历史后，若 $f$ 联合连续且在每个紧区间上一致 Lipschitz，则逐步法给出有限时域与半直线上的唯一解。

#lemma[加权对数范数][设 $P$ 为正定实对称矩阵，$A$ 为同阶实方阵。$A$ 关于 $P$ 的加权对数范数是使 $P A + A^T P <= (2 b) P$ 成立的最小实数 $b$；等价地，$mu_P(A) <= b$ 当且仅当 $(2 b) P - (P A + A^T P)$ 半正定。当 $P$ 为单位矩阵时它退化为通常的对数范数。]

#theorem[收缩流的指数收敛][设 $E$ 为实 Banach 空间，$C subset E$ 为凸集，向量场 $f(t, x)$ 在 $C$ 上强无穷小收缩，速率 $c > 0$，即它在 $C$ 上导数的对数范数不超过 $-c$。则 $C$ 中任意两条前向轨道满足 $norm(x(t) - y(t)) <= e^(- c (t - t_0)) norm(x(t_0) - y(t_0))$。若 $F$ 全局 Lipschitz 且满足同一条件，则它有唯一平衡点 $z^*$，且任意轨道满足 $norm(gamma(t) - z^*) <= e^(- c t) norm(gamma(0) - z^*)$；在幅值不超过 $W$ 的加性扰动下，右端再加 $(W / c) (1 - e^(- c t))$。]

#proof[凸性使线段上的方向导数控制两端之差，沿轨道积分即得；线性化算子由加权对数范数的刻画给出二次型形式的收缩条件，有限维时再用 Rademacher 定理推广到局部 Lipschitz 向量场。]

在 Hilbert 空间中，全局指数稳定的 $C^1$ 全局 Lipschitz 向量场具有二次 Lyapunov 函数；沿轨道的导数不超过 $-c V^alpha$ 且 $0 < alpha < 1$ 时出现有限时间熄灭；类 KL 比较函数连同 Lambert W 型有理饱和族给出显式的轨道界。拟单调系统的 Kamke–Müller 比较与不可约 Metzler 导数下的强单调性，则保证序区间内的轨道单调收敛到平衡点。

#theorem[复系数 Routh–Hurwitz 判据][设 $P(mu) = sum_(j=0)^n (a_j + i b_j) mu^(n - j)$，$n >= 1$，首项系数非零，$Delta_(2k)$ 为由实部与虚部系数排成的 $2k$ 阶 Bilharz 行列式。则 $P$ 的全部根满足 $op("Re")(i mu) < 0$，当且仅当对 $1 <= k <= n$ 有 $0 < (-1)^k Delta_(2k)$；该条件在乘以非零复相位时不变。二次时它化为 $0 < -b_1$ 与 $0 < a_1 b_1 b_2 - a_2 b_1^2 - b_2^2$，四次时化为广义 Hastir–Muolo 表的四个实主元全为正，而 $s^2 + a s + mu$ 的根全在左半平面当且仅当 $0 < a$ 且 $op("Im")(mu)^2 < a^2 op("Re")(mu)$。]

#proof[对 $P$ 与其共轭作实部、虚部分解并应用 Hermite–Biehler 型交替变号准则；低次情形由直接因式分解与根的显式公式验证。]

阻尼二阶方程 $u'' + c u' + q(t) u = 0$ 经积分因子 $e^(c t)$ 化为 Sturm–Liouville 形式，Sturm–Picone 比较给出欠阻尼情形的零点与振动，过阻尼情形则由特征根给出指数障碍与锥不变性；常数系数阻尼振子有模态叠加、Rayleigh 耗散恒等式与 Haraux–Komornik 能量指数衰减，受迫共振时出现长期项 $t sin(omega t)$。重根算子 $(dif / dif t + lambda)^m$ 的解是次数低于 $m$ 的多项式与 $e^(- lambda t)$ 的乘积，其系数由初值射流唯一确定，$lambda > 0$ 时呈指数衰减。一维 Schrödinger 算子的 Wronskian 演算给出迭代 Darboux–Crum 等谱变换。周期矩阵方程有 Floquet 表示与乘法子刻画，并可按调制频率折叠作微扰展开；复 Hamiltonian 矩阵与连续代数 Riccati 方程由有序 Schur 分解给出唯一稳定解；时滞特征拟多项式的纯虚根由 Beretta–Kuang 穿越条件刻画。此外还有圆周上循环负载均衡的 Lyapunov 指数衰减、弱收敛的 Opial 原理与 Gelfand 三元组插值、$L^1$ 中可分解集值映射的连续选择，以及衰减卷积估计与 Serrin 周期极限收敛。
