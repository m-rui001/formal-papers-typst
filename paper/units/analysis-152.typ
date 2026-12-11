== 分布次调和性、多调和函数与调和估计

设 $E$ 为有限维实内积空间，$F$ 为实赋范空间。称局部可积函数 $u : E -> bb(R)$ 在开集 $Omega$ 上分布次调和，若对每个非负的紧支光滑函数 $phi$ 都有 $integral_Omega u Delta phi dif mu >= 0$，其中 $mu$ 为 $E$ 上的加性 Haar 测度。

#theorem[次调和性的等价刻画][以下条件等价：(i) $u$ 在 $Omega$ 上分布次调和；(ii) $u in C^2(Omega)$ 且 $Delta u >= 0$；(iii) $Omega$ 凸、$u in C^2(Omega)$ 且 $u$ 在 $Omega$ 上凸，亦即对一切 $x in Omega$ 与 $v in E$ 有 $D^2 u(x, v, v) >= 0$。若 $u$ 连续，则还等价于 (iv) $u$ 是次调和函数，满足球面与球上的次平均值不等式；并且在每个相对紧开子集上，$u$ 可由光滑次调和函数列从上方逼近。]

#proof[在 $C^2$ 情形对 $integral u Delta phi$ 分部积分即可；一般情形用径向磨光子作上逼近。凸函数无须任何可微性假设即分布次调和，而函数弱调和当且仅当它与其负函数同时分布次调和。]

记 $Delta^{[m]}$ 为 $m$ 重迭代 Laplace 算子。称 $f$ 在点 $x$ 处 $m$-多调和，若它在 $x$ 处 $C^{2m}$ 且 $Delta^{[m]} f$ 在 $x$ 的某邻域上恒为零。多调和性对线性组合以及与连续线性映射的左复合封闭，并在平移、线性等距变换与非零伸缩下不变；$Delta^{[m]}$ 使正则性降低 $2m$ 阶。例如 $norm(x)^2$ 在 $bb(R)^2$ 上双调和但并不调和。

#theorem[径向反幂轮廓的迭代 Laplace 算子][设 $N$ 为 $E$ 的实维数，$b in bb(R)$。则 $y |-> (1 + norm(y)^2)^(-b)$ 光滑，且
$ (-Delta)^m (1 + norm(y)^2)^(-b) = sum_(k=0)^m 4^m binom(m, k) product_(i=0)^(m+k-1) (b + i) product_(i=k+1)^m (N/2 - b - i) (1 + norm(y)^2)^(-(b+m+k)) . $
当 $0 < b$ 且 $2b + 2m < N$ 时所有系数为正，故该 $m$ 重迭代负 Laplace 算子处处为正。]

#proof[对 $m$ 作归纳，每一步直接计算径向函数的 Laplace 算子并按 $1 + norm(y)^2$ 的幂次整理。]

Riesz 核的卷积具有一致的衰减。设 $0 < alpha < N$，$N - alpha < sigma$。则对任意 $lambda > 0$ 与 $x in E$，函数 $y |-> norm(x - y)^(-alpha) (lambda + norm(y)^2)^(-sigma/2)$ 可积且积分为正，在 $norm(x) <= 1$ 上一致有界；当 $sigma < N$、$1 <= lambda <= 2$ 且 $norm(x) >= 1$ 时，存在与 $lambda$、$x$ 无关的常数 $C$，使该积分不超过 $C (lambda + norm(x)^2)^(-(N - sigma)/2)$。阈值 $sigma = N$ 与 $sigma = N - alpha$ 都是不可积的临界情形。

调和 Schwarz 引理给出有界调和函数在球心处的最佳导数估计。设 $n >= 1$，$K_n = 2 omega_(n-1) / omega_n$，其中 $omega_n$ 为 $bb(R)^n$ 中单位球的体积；于是 $K_n = 2 Gamma(n/2 + 1) / (sqrt(pi) Gamma((n + 1)/2))$，$K_2 = 4/pi$ 且 $K_n >= 1$。

#theorem[多维调和 Schwarz 引理][设 $u : E -> F$ 在单位球上调和且 $norm(u) <= 1$。则 $norm(D u(0)) <= K_n$；当 $F = bb(R)$ 时，对每个 $v in E$ 有 $abs(D u(0)(v)) <= K_n norm(v)$，特别地 $norm(nabla u(0)) <= K_n$。]

#proof[把 $u$ 限制到过原点的二维圆盘上并应用经典 Schwarz 引理，再对方向取上确界。]

由平移与缩放，若 $u$ 在球 $B(x, R)$ 上调和且 $norm(u) <= M$，则 $norm(D u(x)) <= K_n M / R$；对边界非空的开集 $D$，有 $norm(D u(x)) <= K_n M / op("dist")(x, partial D)$。有界整调和映射的导数恒为零，其导数在远离边界时趋于零。

#theorem[Fefferman–Stein 次平均值不等式][设 $mu$ 为 $E$ 上的正交不变 Borel 测度，$u : E -> F$ 在球 $B(x_0, R)$ 的某邻域上调和，$0 < p < infinity$，且 $norm(u)^p$ 在该球上可积。则
$ frac(1, mu(B(x_0, R))) integral_(B(x_0, R)) norm(u)^p dif mu <= c(d, p) norm(u(x_0))^p , $
其中 $d$ 为 $E$ 的维数，$p >= 1$ 时 $c(d,p) = 1$，$p < 1$ 时 $c(d,p) = 2^(d/p + d)$。]

#proof[把正交不变测度按球面与半径分解，逐层应用调和函数的平均值性质；$p < 1$ 时改用初等不等式估计。]

该不等式对闭球同样成立，并可把球体积写成 $R^d mu(B(0,1))$ 得到显式的半径形式。缺少正交不变性时结论失效，偏离原点的点质量即是反例。径向加权的形式为 $integral_E w(norm(x)) u(x) dif mu = u(0) integral_E w(norm(x)) dif mu$。

单位球面反演 $iota(x) = norm(x)^(-2) x$ 给出 Kelvin 变换 $cal(K)[u](x) = norm(x)^(2-n) u(iota(x))$（$x != 0$），并约定 $cal(K)[u](0) = 0$。它在去心空间上是对合，关于 $u$ 线性，与连续线性映射的后复合及正交变换交换，并保持正则性。由共形 Laplace 恒等式，对每个 $x != 0$，$cal(K)[u]$ 在 $x$ 处调和当且仅当 $u$ 在 $iota(x)$ 处调和。因此整调和映射若满足 $norm(u(x)) = o(norm(x))$ 则为常数，增长不超过线性时为仿射，实值且下有界时亦为常数。

在伪度量测度空间 $(X, mu)$ 上，对几乎处处正且有限的权 $w$ 及 $1 < p < infinity$，令
$ [w]_(A_p(mu)) = sup_B (frac(1, mu(B)) integral_B w dif mu) (frac(1, mu(B)) integral_B w^(-1/(p-1)) dif mu)^(p-1) , $
上确界取遍测度有限且为正的开球 $B$；$A_1$ 特征则把第二个因子换成 $op("ess inf")_B w$ 的倒数。权属于 $A_p (mu)$ 指其特征有限。

#theorem[Muckenhoupt 权的结构][设 $1 < p <= q$，权几乎处处正且有限。则 $1 <= [w]_(A_p)$，$A_1 subset.eq A_p subset.eq A_q$，且 $[w]_(A_q) <= [w]_(A_p) <= [w]_(A_1)$。若 $p$、$q$ 共轭，则 $w in A_p$ 当且仅当 $w^(-1/(p-1)) in A_q$，且 $[w^(-1/(p-1))]_(A_q) = [w]_(A_p)^(1/(p-1))$。又若 $w_1$、$w_2$ 满足常数分别为 $K_1$、$K_2$ 的 $A_1$ 条件，则 $w_1 w_2^(1-p)$ 满足常数不超过 $K_1 K_2^(p-1)$ 的 $A_p$ 条件。]

#proof[各条均由特征的定义与球上的 Hölder 不等式得到；对偶性利用权与其共轭权的对称性，Jones 分解则对两个 $A_1$ 平均逐球相乘。]

在实直线上，幂权 $abs(x)^alpha$ 属于 $A_1$ 当且仅当 $-1 < alpha <= 0$，属于 $A_p$ 当且仅当 $-1 < alpha < p - 1$。

最后考虑二进立方体族 $Q_(k,m)$ 上的非负权序列 $lambda$，其 Carleson 常数定义为
$ norm(lambda)_(cal(C)) = sup_(k_0, m_0) frac(1, abs(Q_(k_0, m_0))) sum_(Q in cal(Q)(Q_(k_0, m_0))) lambda(Q) , $
其中 $cal(Q)(Q_0)$ 表示包含于 $Q_0$ 的二进立方体族；常数有限时称 $lambda$ 为二进 Carleson 序列。

#theorem[二进 Carleson 嵌入][设 $1 < p < infinity$，$f$ 为有限重乘积空间 $bb(R)^iota$ 上的函数且 $norm(f)$ 可测。则
$ sum_Q lambda(Q) (frac(1, abs(Q)) integral_Q norm(f) dif x)^p <= norm(lambda)_(cal(C)) (p/(p-1))^p integral norm(f)^p dif x , $
而二进极大算子满足最佳常数为 $(p/(p-1))^p$ 的强型 $(p,p)$ 估计；对 $p >= 1$ 相应的极大控制无须可测性与可积性假设。]

#proof[用 Calderón–Zygmund 超水平集分解把立方体分成互不相交的超水平层，再逐层应用装填条件与极大算子的强型估计。]
