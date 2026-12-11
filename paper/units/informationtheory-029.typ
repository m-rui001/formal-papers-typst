== 逻辑熵、图熵与非随机信息

设 $U$ 为有限集，$pi$ 为 $U$ 的一个划分。$pi$ 的区分集 $"dit"(pi)$ 由 $U times U$ 中分属不同块的有序对组成，其补集 $"indit"(pi)$ 是各块笛卡尔平方之并；两者不交，基数之和为 $|U|^2$。区分关系反自反、对称且余传递，反之满足这三条的关系唯一确定一个划分。细化序可由区分集刻画：$pi$ 细于 $sigma$ 当且仅当 $"dit"(sigma) subset.eq "dit"(pi)$，共同细化的区分集是两者区分集之并；映射 $f : U -> V$ 的余像划分以纤维为块，后复合只使其变粗。

#definition[逻辑熵][设 $p$ 是 $U$ 上的概率分布。$p$ 的逻辑熵为 $h(p) = 1 - sum_(u in U) p(u)^2$；划分 $pi$ 关于 $p$ 的逻辑熵为 $h(pi, p) = sum_((u, v) in "dit"(pi)) p(u) p(v)$，它等于 $1 - sum_(B in pi) p(B)^2$。]

条件逻辑熵与互逻辑信息分别在 $"dit"(pi) without "dit"(sigma)$ 与 $"dit"(pi) inter "dit"(sigma)$ 上求和，并满足相应的韦恩分解。逻辑熵即 $2$ 阶 Tsallis 熵，在均匀分布处取最大值，在点质量处为零；由点态不等式 $1 - x <= log_2 (1/x)$，它不超过 Shannon 熵，等号仅在退化分布时成立。

#theorem[共同区分定理][若 $pi$ 与 $sigma$ 都不是只有一个块的划分，则 $"dit"(pi) inter "dit"(sigma)$ 非空；因此当 $p$ 处处为正时，互逻辑信息严格为正。对偶地，若两个同块集的并为 $U times U$，则其中之一必为只有一个块的划分。]

#proof[反设每对元素都被两个等价关系之一关联，由传递性即推出其中一个关系是全域关系；图论形式是：非预连通的简单图，其补图预连通。]

在概率论一侧，有限字母表上的 Shannon 熵 $H(p) = sum_(u in U) (- p(u) log p(u))$ 在概率单纯形上凹，取到 $log |U|$ 当且仅当 $p$ 为均匀分布。二元熵在 $[0, 1]$ 上严格凹，并满足 $4 p (1 - p) <= h_2(p)$ 与 $h(p) <= log 2 - 2 (p - 1/2)^2$，由此得到二项尾和的界 $sum_(k = 0)^m binom(n, k) <= 2^(n h_2(m/n))$（$2 m <= n$）。交叉熵 $H_"cross"(t, p) = - sum_x t(x) log p(x)$ 满足 Gibbs 不等式 $H(t) <= H_"cross"(t, p)$，等号当且仅当 $t = p$；相对熵非负，且 $(sum_x abs(p(x) - q(x)))^2 <= 2 D_"KL"(p parallel q)$。Jensen–Shannon 散度对称、非负，为零当且仅当两个分布相同。

以先验 $q$ 和充分统计量族 $(phi_k)_(k in I)$ 倾斜得到的 Gibbs 分布为

$ p_(q, lambda)(x) = frac(q(x) exp(sum_(k in I) lambda_k phi_k(x)), Z_q(lambda)), quad Z_q(lambda) = sum_x q(x) exp(sum_(k in I) lambda_k phi_k(x)) $

其对数配分函数 $psi_q(lambda) = log Z_q(lambda)$ 是凸函数，并对各 $lambda_k$ 可微，导数即 $phi_k$ 在 $p_(q, lambda)$ 下的期望。

连续情形中，设 $p$ 是关于测度 $mu$ 的密度。Jaynes 相对微分熵 $S^J(p | m) = - integral p(x) log frac(p(x), m(x)) dif mu(x)$ 在保持加权测度 $m dot.o mu$ 的变换下不变，特别地对欧氏空间的线性伸缩不变，而通常的微分熵则平移 $n log c$；它非正，为零当且仅当 $p = m$ 几乎处处成立。等质量密度的相对熵非负，微分熵满足 $h(p) <= log mu(U)$。

离散分布的 $alpha$ 阶 Rényi 熵对阶数反单调，在点质量处为零，在独立乘积上可加，并满足 $H_alpha(f_* p) <= H_alpha(p)$ 与 $H_alpha(p) <= log_2 |X|$。逐点信息量 $iota_p(x) = - log_2 p(x)$ 的尾谱 $G_p(t) = sum_(iota_p(x) > t) p(x)$ 单调不增且不超过 $1$；对每个 $alpha in [0, infinity)$，Rényi 熵可由尾谱的积分表示精确恢复。

图的 OR 积 $G or H$ 定义在 $V times W$ 上，两点相邻当且仅当其第一坐标在 $G$ 中相邻或第二坐标在 $H$ 中相邻。它交换、结合，并对图同构相容；独立数相乘，且 $G^(or (m+n)) tilde.eq G^(or m) or G^(or n)$。

#definition[概率图与图熵][概率图是带顶点分布 $p$ 的有限简单图 $G$。其色熵 $H_chi(G, p)$ 是 $H_2(p dot.o c)$ 关于 $G$ 的所有着色 $c$ 的最小值，其中 $p dot.o c$ 为颜色上的推前分布；其 Körner 熵 $H_kappa(G, p)$ 是互信息关于所有覆盖信道的下确界，覆盖信道是指把顶点只传给包含它的独立集的信道。]

色熵与 Körner 熵都在概率图同构下不变，总有 $0 <= H_kappa(G, p) <= H_chi(G, p) <= H_2(p)$；无边图的两者均为零，完全图上两者都等于 $H_2(p)$，完全多部图上二者相等。色熵对 OR 积次可加，而 Körner 熵对 OR 积可加。

#theorem[OR 幂的渐近色熵][对任意概率图 $(G, p)$，极限 $lim_(n -> infinity) 1/n H_chi(G^(or n), p^(times.o n))$ 存在且等于 $H_kappa(G, p)$；对每个 $n >= 1$ 有 $H_kappa(G, p) <= 1/n H_chi(G^(or n), p^(times.o n))$，且这一收敛对有限族概率图的所有组成一致。]

#proof[下界由把单字母的最优覆盖信道提升到 OR 幂得到；上界利用信息密度的 Chebyshev 集中，并以独立乘积盒贪心覆盖 OR 幂的顶点。]

最后考虑非随机信息论。设 $Omega$ 非空，不确定变量是 $Omega$ 上的函数，记 $R(X) = lr(\{ X(omega) | omega in Omega \})$ 为其值域。若 $X$ 与 $Z$ 在给定 $Y$ 时条件无关，则称 $X - Y - Z$ 构成不确定马尔可夫链。

设 $X$ 与 $Y$ 的值域有限。对有限值域属性 $U$，$U$ 到 $Y$ 的暴力猜测泄漏为

$ cal(L)(U -> Y) = log frac(abs(R(U)), op("min")_(y in R(Y)) abs(lr(\{ u | exists omega, U(omega) = u and Y(omega) = y \}))) $

而 $X$ 到 $Y$ 的极大泄漏 $cal(L)_star(X -> Y) = op("sup")_(U = g dot.o X) cal(L)(U -> Y)$ 是它对 $X$ 的所有有限值域属性取的上确界。

#theorem[极大泄漏的闭式][在上述记号下，$cal(L)_star(X -> Y) = log (abs(R(X)) - op("min")_(y in R(Y)) abs(lr(\{ x | exists omega, X(omega) = x and Y(omega) = y \})) + 1)$。它非负，为零当且仅当 $X$ 与 $Y$ 无关，满足数据处理不等式，并且 $cal(L)_star(X -> Y) <= H_0(X) = log abs(R(X))$；若 $X$ 是 $Y$ 的函数，则等号成立。]

#proof[上确界由一个把条件值域最小的那一层整体坍缩为一个值、把其余值保持单射的属性达到；其余性质由闭式直接推出。]

按条件值域的重叠连通性把 $R(X)$ 分成重叠块，其块数记为 $N_star(X | Y)$，极大极小信息为 $I_star(X; Y) = log N_star(X | Y)$。它对称，不超过极大泄漏与 Hartley 熵，并对 $Y$ 的后处理单调；共同不确定变量 $X and Y$ 达到它，即 $cal(L)(X and Y -> Y) = I_star(X; Y)$。随机一侧的极大泄漏为 $tilde(cal(L))_star(P_(X Y)) = log (sum_y op("max")_x P_(Y | X)(y | x))$，与 $alpha = infinity$ 阶的 Sibson 互信息相同。三种量在有限非空字母表上的信道上确界分别为 $min \{ log |alpha|, log |beta| \}$（随机极大泄漏与极大极小信息）和 $log |alpha|$（极大猜测泄漏，$|beta| >= 2$ 时）；对实值变量作步长 $delta$ 的均匀量化只使这些量不增。
