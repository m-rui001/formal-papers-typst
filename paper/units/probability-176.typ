== 泊松随机测度的矩公式、簇过程与几何渗流

设 $(Omega, cal(F), P)$ 为概率空间，$X$ 为可测空间，$cal(M)(X)$ 为 $X$ 上测度的空间，赋予使积分映射可测的最弱 $sigma$-代数。可测映射 $N : Omega -> cal(M)(X)$ 称为随机测度；若几乎必然有 $N(omega)$ 取整数值，则称 $N$ 为点过程。若对任意两两不交的可测集 $A_1, dots, A_k$，随机变量 $N(A_i)$ 相互独立，且 $N(A_i)$ 服从参数为 $Lambda(A_i)$ 的泊松分布，则称 $N$ 是强度为 $Lambda$ 的泊松随机测度。

#definition[空概率与球形接触分布][
随机测度 $N$ 在可测集 $A$ 上的空概率是 $P lr(\{ omega | N(omega)(A) = 0 \})$。在伪度量空间上，$N$ 在点 $x$、半径 $r$ 处的球形接触分布是 $P lr(\{ omega | N(omega)(bar(B)(x, r)) != 0 \})$。给定取值于测度的核 $kappa$，空空间 $J$-函数是约化 Palm 分布 $kappa(x)$ 与无条件分布在闭球 $bar(B)(x, r)$ 上空概率之比。
]

同分布的随机测度具有相同的空概率、球形接触分布与 $J$-函数。泊松随机测度的空概率等于 $exp(-Lambda(A))$，其均值测度等于 $Lambda$。Campbell 定理给出 $bb(E) integral f dif N = integral f dif Lambda$，对非负可测函数与 $Lambda$-可积的实值函数均成立，且不需要 $Lambda$ 的 $sigma$-有限性；在此一般性下，强度相同的两个泊松随机测度在 $cal(M)(X)$ 上诱导相同的分布律。在有限维实内积空间上，强度为 $lambda$ 倍体积测度的泊松随机测度满足 $H(x, r) = 1 - exp(-lambda v_d r^d)$，其常值核下的 $J$-函数在空概率为正处恒为 $1$；若强度 $sigma$-有限且无原子，则几乎必然每个单点的质量至多为 $1$。

#theorem[Slivnyak–Mecke 刻画][
设 $Lambda$ 为 $sigma$-有限测度，$N$ 为概率空间上的可测随机测度。则 $N$ 是强度为 $Lambda$ 的泊松随机测度，当且仅当对任意联合可测函数 $g : X times cal(M)(X) -> lr([0, infinity])$ 都有
$ bb(E) integral g(x, N) dif N = integral bb(E) lr([ g(x, N + delta_x) ]) dif Lambda(x) $.
]
#proof[正向由泊松律的独立增量性及无穷乘积分解得到；反向对 $g$ 取指示函数并求解 Laplace 泛函所满足的积分方程，其解唯一。]

对乘积测度应用同一恒等式，可得泊松线性泛函 $I_f = integral f dif N$ 的二阶矩公式：当 $f, g in L^1(Lambda) inter L^2(Lambda)$ 时，$I_f in L^2(P)$，且
$ op("Cov")(I_f, I_g) = integral f g dif Lambda, quad op("Var")(I_f) = integral f^2 dif Lambda. $

#theorem[多元阶乘矩公式][
设 $Lambda$ 为 $sigma$-有限的无原子测度，$X$ 的对角线可测，$N$ 为强度 $Lambda$ 的泊松随机测度。对 $q$ 元非负可测函数 $f$，令
$ M_q(N, f) = integral_(x_1) integral_(x_2 in.not lr(\{ x_1 \})) dots integral_(x_q in.not lr(\{ x_1, dots, x_(q-1) \})) f(x_1, dots, x_q) dif N(x_q) dots dif N(x_1), $
即逐层限制在已选点之补集上的 $q$ 重互异元组积分。则 $bb(E) lr([M_q(N, f)])$ 等于 $f$ 关于 $Lambda$ 的 $q$ 重乘积测度的积分；对可积的实值 $f$，分正负部分后同一等式仍成立。
]
#proof[反复应用 Mecke 恒等式，每插入一点便从积分域中去掉该点；无原子性保证对角线上的贡献为零。]

#definition[Neyman–Scott 簇过程][
设 $E$ 为可测加法群，$Lambda_p$ 为母点强度，$nu_d$ 为总质量有限的子代强度。母–簇强度是 $E times cal(M)(E)$ 上的测度 $Lambda_p times.o cal(P)(nu_d)$，其中 $cal(P)(nu_d)$ 是强度为 $nu_d$ 的泊松律。若 $M$ 是以此为强度的泊松随机测度，则 Neyman–Scott 簇过程由 $Phi(omega)(A) = integral mu lr(\{ y | x + y in A \}) dif M(omega)(x, mu)$ 给出；把每个子代点与其母点配对，即得 $E times E$ 上的带标记簇过程。
]

簇过程的一阶矩满足 Campbell 恒等式：可测集 $A$ 中簇点数的期望为 $integral nu_d(lr(\{ y | x + y in A \})) dif Lambda_p(x)$。在母点强度为 $lambda$ 倍体积测度的平稳情形，这一期望等于 $lambda nu_d(E)$ 与 $A$ 的体积之积，且过程几乎必然局部有限；带标记过程在第一坐标上的投影逐点恢复无标记过程。

#theorem[平稳簇 Boolean 模型的容量泛函][
设 $E$ 为有限维实内积空间，母点强度为 $lambda$ 倍体积测度，子代强度 $nu_d$ 总质量有限，$K_0$ 为紧颗粒。记 $H_x = lr(\{ y | (x + y) + K_0 inter K != emptyset \})$。则命中紧集 $K$ 的 Choquet 容量泛函为
$ T(K) = 1 - exp lr((- lambda integral_E (1 - exp(- nu_d(H_x))) dif x) ) $。
它关于 $K$ 的包含关系单调，且不超过强度匹配的独立泊松 Boolean 模型的容量泛函；颗粒为闭球时，$H_x$ 可写成 $K$ 与球的闵可夫斯基和的平移。
]
#proof[位于 $x$ 的簇不命中 $K$ 的概率是 $exp(-nu_d(H_x))$，对母点用空概率公式即得；比较不等式由被积函数的逐点估计得到。]

#theorem[Gilbert 渗流的亚临界消失][
设 $v_d$ 为 $d$ 维单位闭球的体积，$theta_d(z, r)$ 为强度 $z$、连接半径 $r$ 的齐次泊松–Gilbert 图中含原点的簇为无限集的概率，$z_c(d)$ 为 $r = 1$ 时的临界强度。则对任意 $n$ 有 $theta_d(z, r) <= (z r^d v_d)^(n+1)$；特别地，$z r^d v_d < 1$ 时 $theta_d(z, r) = 0$，从而 $v_d^(-1) <= z_c(d)$ 且 $z_c(d) > 0$。
]
#proof[从 $bar(B)(0, r)$ 出发的 $n$ 步自回避链的期望条数不超过 $(z r^d v_d)^(n+1)$；由 König 引理，无限簇蕴含任意长的自回避链，令 $n -> infinity$ 即得。]

渗流概率在平移下不变，并满足 $theta_d(z, r) = theta_d(z r^d, 1)$；在亚临界区域，由 Slivnyak–Mecke 公式可得自有界 Borel 集出发到达远边界的概率随距离衰减。Laguerre 镶嵌由幂距离 $norm(y - p_1)^2 + p_2$ 给出：点 $p$ 的闭胞腔是 $S$ 中各点幂距离均不小于 $p$ 的点集，故为闭半空间之交，从而是凸集；该构造在仿射变换下不变，并可由空球排除区域与锥覆盖给出体积界。

在单位立方体 $[0, 1]^d$ 上，均匀测度是体积为 $1$ 的概率测度。$n$ 个点的最短闭合回路长度对点的重标号不变，删点不增，插入一点所增长度不超过该点到其余点中最近邻距离的两倍，并且关于上确界度量为 $2n$-Lipschitz。在平面上，把 $[0, 1]^2$ 切成条带并蛇形穿行，可得任意 $n$ 个点的闭合回路长度不超过 $4 sqrt(n) + 5$；对矩形上独立均匀的 $n$ 个点，最近点唯一这一性质失效的概率不超过 $6/n$。
