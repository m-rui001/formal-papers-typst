== 随机矩阵采样、度量图上的斜扩散与混合截断

随机矩阵采样的核心工具是把非对角的双线性型与独立选择子解耦。设 $E$ 为实 Banach 空间，$(xi_i)_(i in I)$ 为相互独立的有界实随机变量，$(x_(i j))_(i, j in I)$ 为 $E$ 中对角元为零的数组。

#definition[割范数与 $ell_infinity arrow.r ell_1$ 范数][对实矩阵 $A in bb(R)^(m times n)$，定义
$ norm(A)_C = max_(I, J) abs(sum_(i in I) sum_(j in J) A_(i j)), $
其中 $I$ 与 $J$ 分别取遍行指标与列指标的子集；又定义
$ norm(A)_(infinity arrow.r 1) = max_(x in lr(\{ -1, 1 \})^n) sum_(i=1)^m abs(sum_(j=1)^n A_(i j) x_j). $
两者满足 $norm(A)_C <= norm(A)_(infinity arrow.r 1) <= 4 norm(A)_C$，且均在转置下不变。]

#theorem[非对角去耦与随机主子矩阵的割范数衰减][若 $(xi_i)$ 相互独立、有界且均值为零，则
$ integral norm(sum_(i != j) xi_i xi_j x_(i j)) dif mu <= 4 integral norm(sum_(i != j) xi_i xi'_j x_(i j)) dif mu, $
其中 $xi'$ 是 $xi$ 的独立副本；去掉零均值假设时常数换成 $20$。若 $A in bb(R)^(n times n)$，而 $Q subset.eq [n]$ 是坐标指示变量相互独立、均值为 $p$ 的随机子集，则主子矩阵 $A_Q$ 的割范数的期望随 $p arrow.r 0$ 衰减；行 Bernoulli 采样对 $ell_infinity arrow.r ell_1$ 范数的期望至多放大 $p$ 倍。]

#proof[把指标集随机地二剖分，并在每个剖分上做零均值的坐标拼接，即可把耦合的 $xi_i xi_j$ 换成独立副本；再对符号逐列应用 Talagrand 收缩不等式即得采样界。]

工具之一是 Talagrand 的 Rademacher 收缩不等式：对每个 $1$-Lipschitz 的 $phi_i$ 与任意偏移 $g$，
$ bb(E)_epsilon sup_t lr(( g_t + sum_i epsilon_i phi_i(a_(i t)) )) <= bb(E)_epsilon sup_t lr(( g_t + sum_i epsilon_i a_(i t) )). $
其单侧的 $ell_infinity arrow.r ell_1$ 形式比较 $sup_x sum_i epsilon_i abs(sum_j y_(i j) x_j)$ 与 $sum_j abs(sum_i epsilon_i y_(i j))$。列欧氏范数之和 $sum_j sqrt(sum_i A_(i j)^2)$ 不超过 $sqrt(n) norm(A)_F$。

度量多重图由有限长的边与无界的射线在顶点处粘合而成。在顶点 $v$ 处沿每条半边 $h$ 取局部坐标，记 $partial_h u(v)$ 为函数 $u$ 沿 $h$ 的向外右导数。

#definition[斜 Kirchhoff 扩散算子][给定顶点处半边上的权 $alpha(h) >= 0$ 且 $sum_h alpha(h) = 1$，定义加权通量
$ cal(K)_alpha (u)(v) = sum_(h in cal(H)(v)) alpha(h) partial_h u(v). $
经典 Kirchhoff 区域由逐边二阶可微且在每个顶点满足 $cal(K)_alpha (u)(v) = 0$ 的函数组成，其上的算子逐边为二阶扩散算子。]

Green–Lagrange 分部积分给出一个反对称的边界恒等式；以光滑的紧支函数试验可知，一般的斜权破坏 $L^2$-对称性。通量核的包含关系 $op("ker") cal(K)_alpha subset op("ker") cal(K)_c$ 成立当且仅当 $c = kappa alpha$，而 Kolmogorov 圈判据把对称性归结为沿每个闭路的正反两个方向的传递权乘积相等。极大值原理断言：连通紧度量多重图上的经典 $alpha$-Kirchhoff 调和函数必为常数。

#theorem[斜布朗运动与 Walsh 蜘蛛的热核][记 $phi_t(z) = (2 pi t)^(-1/2) e^(-z^2/(2t))$，$p_t^D(x, y) = phi_t(x - y) - phi_t(x + y)$。对单顶点星形图与一组权 $p$，有
$ q_t^(p)(iota_i(r), iota_j(s)) = delta_(i j) p_t^D(r, s) + 2 p_j phi_t(r + s). $
当 $sum_j p_j = 1$ 且 $t > 0$ 时质量守恒：$sum_j integral_0^infinity q_t^(p)(x, iota_j(u)) dif u = 1$；对 $r, s > 0$ 有细致平衡 $p_j q_t^(p)(iota_i(r), iota_j(s)) = p_i q_t^(p)(iota_j(s), iota_i(r))$。]

#proof[第一项是各条射线上的 Dirichlet 半直线核，第二项是来自顶点的像电荷；镜像法同时给出热方程与顶点处的零通量条件。]

在一条直线上，斜布朗运动的转移密度 $p_t^(beta)(x, y)$ 由同样的像电荷构造得到；当 $beta in [-1, 1]$ 时它给出马尔可夫核，并关于速度权 $m_beta(y) = cases(1 + beta & y >= 0, 1 - beta & y < 0)$ 满足细致平衡。把星形图按径向折叠后，其半群退化为半直线上的 Neumann 半群；射线上的占位概率可用误差函数写出。

#definition[混合时间与截断现象][对偏差剖面 $d : bb(N) -> bb(R)$ 与 $epsilon in (0, 1)$，定义
$ tau(d, epsilon) = inf lr(\{ k in bb(N) | d(k) <= epsilon \}), $
并以阈值 $(2 e)^(-1)$ 定义标准混合时间。称剖面族 $(d_n)$ 在尺度 $t_n arrow.r infinity$ 处呈现 Aldous–Diaconis 截断，若对每个 $epsilon in (0, 1)$，有 $d_n(floor((1 + epsilon) t_n)) arrow.r 0$ 且 $d_n(floor((1 - epsilon) t_n)) arrow.r 1$。]

#theorem[截断的混合时间刻画][设 $d_n$ 单调不增并在尺度 $t_n$ 处截断，则对每个 $epsilon in (0, 1)$ 有 $tau(d_n, epsilon) / t_n arrow.r 1$；若还有 $c_0 lambda_n^k <= d_n(k)$，其中 $c_0 > 0$，则 $t_n (1 - lambda_n) arrow.r infinity$。连续时间的情形同样成立，并且反过来由任意两个阈值的混合时间之比趋于一刻画。]

#proof[单调性把截断的两侧估计夹在 $tau(d_n, epsilon)$ 的两侧；对指数下界取对数即得乘积条件。]

连续时间剖面的混合时间定义为 $inf lr(\{ t >= 0 | d(t) <= epsilon \})$；当 $d$ 连续且取到阈值时，它在混合时间处恰好达到 $epsilon$。连续时间截断在渐近等价的尺度替换下不变，并可由窗口条件 $abs(tau(d_n, epsilon) - t_n) <= C w_n$（其中 $w_n / t_n arrow.r 0$）刻画；取值无界的剖面与度量转移各有相应的版本。集邮者问题给出典型例子：$k$ 次抽样后仍有奖券未覆盖的概率在 $k >= n log n + c n$ 时不超过 $e^(-c)$，并在 $t_n = n log n$ 处截断。

对 $P = delta I + (1 - delta) Q$（$0 < delta < 1$），生成元按 $1 - delta$ 缩放，平稳分布与 $Q$ 相同，且有一步总变差正则性 $O(k^(-1/2))$。因此连续时间链在尺度 $t_c (n)$ 处截断时，懒惰离散链在 $t_c (n) / (1 - delta)$ 处截断，两者混合时间之比趋于 $1 - delta$。所用的 Tauberian 论证建立在 Poisson 尾的 Chebyshev 界、标准化 Poisson 中心极限定理、分段线性插值与 Arzelà–Ascoli 对角线抽子列之上。

无需可逆性，有限马尔可夫核的 Poincaré 常数 $gamma$ 与等周常数 $Phi$ 满足非可逆的 Cheeger 不等式 $1/2 Phi^2 <= gamma <= 2 Phi$；平稳分布由马尔可夫链树定理的权给出，矩阵指数 $e^(t(K - I))$ 的每个元素在 $t > 0$ 时为正，总变差距离关于时间 $1$-Lipschitz，Salez 的变熵窗口界也只要求谱隙为正。

分离距离 $d_("sep")(x, t) = max_y lr(( 1 - P^t(x, y) / pi(y) ))$ 总是控制总变差距离，其 Gumbel 截断剖面为 $c arrow.r.bar 1 - op("exp")(-op("exp")(-c))$。对随机换位链，$n = 2$ 时分离距离恰为 $e^(-t)$，而一般情形下尺度为 $1/2 n log n$ 的 Gumbel 分离截断猜想蕴含 Aldous–Diaconis 截断。

最后，连续时间截断也可定义为任意两个阈值的混合时间之比趋于一。扩张图序列等价于随机游走矩阵的 Cheeger 常数有一致正下界，而 Levin–Peres 猜想断言任何顶点传递的扩张图序列的随机游走都呈现这种截断。对 $(d, mu)$-谱扩张图，Poincaré 常数有下界 $1 - mu/d$。
