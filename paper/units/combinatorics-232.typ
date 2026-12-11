== 图的谱、扩张性与谱不变量

设 $G$ 为有限简单图，$A(G)$、$D(G)$、$L(G) = D(G) - A(G)$ 分别为其邻接矩阵、度矩阵与组合 Laplace 矩阵，$cal(L)(G) = I - D^(-1/2) A(G) D^(-1/2)$ 为归一化 Laplace 矩阵，约定 $0^(-1) = 0$。记 $lambda_1 >= dots >= lambda_n$ 为 $A(G)$ 的实特征值，$rho(G)$ 为其谱半径；对顶点子集 $S$，以 $e(S, V without S)$ 记从 $S$ 伸向其补集的边数。

#definition[边扩张图][设 $d >= 1$，$0 < alpha < 1$。称 $G$ 是 $(d, alpha)$-边扩张图，若 $G$ 为 $d$-正则图，且每个满足 $2 abs(S) <= abs(V)$ 的顶点子集 $S$ 都有 $alpha d abs(S) <= e(S, V without S)$。此性质在图同构下保持，且非空的边扩张图必连通。]

#theorem[常数度扩张图的存在性][对任意 $epsilon > 0$ 与 $delta in (0, 1)$，存在度数 $d$ 与阈值 $N_0$，使每个阶数 $N >= N_0$ 的有限顶点集上都有一张 $d$-正则图，其邻接算子在均值零子空间上的 $L^2$ 范数不超过 $epsilon d$。此外，存在偶数度 $d$、常数 $alpha in (0, 1)$ 与阈值 $N_0$，使每个阶数不小于 $N_0$ 的有限顶点集上都存在 $(d, alpha)$-边扩张图。]

#proof[在 $(bb(Z) slash m bb(Z))^2$ 上取 Margulis–Gabber–Galil 的 8 个置换，用离散 Fourier 变换计算可得其平均算子在均值零向量上的二次型不超过 $(199 slash 25)$ 倍平方范数，故范数严格小于 8；将置换族迭代 $t$ 次得到 $8^t$ 度的算子，范数不超过 $(199 slash 200)^t 8^t$。再对循环群上的 Fourier 核作四阶矩选取，即得任意充分大阶数上的置换与符号，使相应的块和满足所需的均值零压缩估计。]

扩张性还控制顶点到集合的逃逸距离：在 $(d, alpha)$-边扩张图中，对每个满足 $2 abs(U) <= abs(V)$ 的顶点子集 $U$，有 $sum_(x in U) "dist"(x, V without U) <= abs(U) slash alpha$，其中 $"dist"(x, V without U)$ 是 $x$ 到该集合的最短步数。

谱方法反过来给出直径的界。记 $Delta$ 为最大度，$a(G)$ 为 Laplace 矩阵的最小正特征值。

#theorem[谱直径界][若 $G$ 连通，则 $"diam" G <= 2 floor(sqrt(2 Delta slash a(G)) log_2 abs(V))$。若 $G$ 是连通的 $d$-正则图，则 $"diam" G <= 3 abs(V) slash d$，代入前式得 $"diam" G <= root(3, (24 slash (log 2)^2) (abs(V) slash a(G)) (log abs(V))^2)$。增加一条边，或删除一条边而仍保持连通，直径至多改变 2 倍。]

带参数的凸矩阵把邻接矩阵与 Laplace 矩阵纳入同一族。

#definition[凸邻接矩阵与凸 Laplace 矩阵][对 $alpha in bb(R)$，令 $A_alpha (G) = alpha D(G) + (1 - alpha) A(G)$，$L_alpha (G) = alpha D(G) + (alpha - 1) A(G)$。]

二者皆对称，且 $L_alpha (G) = (2 alpha - 1) D(G) + (1 - alpha) L(G)$，故 $alpha >= 1 slash 2$ 时 $L_alpha (G)$ 半正定；$alpha = 1 slash 2$ 时 $2 A_(1 slash 2)(G)$ 是无符号 Laplace 矩阵，$2 L_(1 slash 2)(G) = L(G)$。若 $u, v$ 是真孪生顶点，则 $alpha (d(u) - 1) + 1$ 是 $L_alpha (G)$ 的特征值，成对真孪生的集合贡献相应的重数。当 $0 <= alpha <= 1$ 时，$rho(A_alpha (G))$ 等于最大特征值，并满足下界
$ rho(A_alpha (G)) >= (alpha (Delta + 1) + sqrt(alpha^2 (Delta + 1)^2 + 4 Delta (1 - 2 alpha))) slash 2 $，
在连通图上等号（$alpha < 1$）当且仅当 $G$ 是星；用最小度与最大度可得更精细的下界及其星图等号刻画。凸邻接谱展度 $s_alpha (G) = lambda_(max)(A_alpha) - lambda_(min)(A_alpha)$ 的极值问题由 Lin–Miao–Guo 猜想断言：当 $n >= 5$、$1 slash 2 <= alpha < 1$ 时，风筝图 $"Ki"_(n, n-1)$ 在 $n$ 阶连通图中极大化 $s_alpha$；此猜想尚未解决，而 $n = 4$ 时钻石图 $K_4 - e$ 在 $alpha = 1 slash 2$ 处给出反例。

#theorem[若干图类的谱][设 $n >= 2$，$D_n$ 为 $n$ 阶错排数，则错排 Cayley 图的最小邻接特征值为 $- D_n slash (n - 1)$。对有限指标图 $Q$ 与非空纤维图族 $(H_i)$，广义联图的邻接谱由对称商矩阵 $op("diag")(r) + sqrt(R) A(Q) sqrt(R)$ 的谱与各纤维去掉 $r_i$ 后的谱并成，Laplace 谱有相应的商矩阵刻画。记 $c_4 (G)$ 为无向四圈数，则
$ 8 c_4 (G) = sum_i (lambda_i^4 + lambda_i^2) - 2 sum_v d(v)^2 $，
二部图时右端可用 $rho(G)$ 改进为 $2 (rho(G)^4 + rho(G)^2) - 2 sum_v d(v)^2 <= 8 c_4 (G)$。连通三次整图的阶数必属于 $lr(\{4, 6, 8, 10, 12, 20, 24, 30\})$，非二部时至多 12 个顶点。]

在 Dirichlet 谱理论中，边界取为悬挂顶点（度为 1 的顶点）的集合，内部为其补集。对 $p > 0$ 与正权 $mu$，定义边能量 $cal(E)_p (f) = sum_(e = \{x, y\} in E(G)) abs(f(x) - f(y))^p$ 与 Rayleigh 商 $cal(E)_p (f) slash sum_x mu(x) abs(f(x))^p$，第一 Dirichlet $p$-特征值 $lambda_(1, p)(G, mu)$ 是该商在边界上为零的非零函数上的下确界；组合 $p$-Laplace 算子为 $(Delta_p f)(x) = sum_(y ~ x) abs(f(x) - f(y))^(p - 2) (f(x) - f(y))$。Dirichlet Cheeger 常数定义为 $h_D (G) = inf_(emptyset != U subset.eq "int" G) e(U, V without U) slash abs(U)$。

#theorem[第一 Dirichlet $p$-特征值与 Cheeger 常数][设 $G$ 连通，内部非空，权在内部为正。则对 $p > 0$ 有 $lambda_(1, p)(G, mu) > 0$，且下确界由某个非负函数达到；对 $p > 1$，极小函数满足特征方程并在内部严格为正，任意两个第一特征函数相差非零常数倍。对无权情形有 $lambda_(1, 1)(G) = h_D (G)$，且 $lim_(p -> 1^+) lambda_(1, p)(G) = h_D (G)$。]

其余谱不变量也得到刻画。Estrada 指标 $upright("EE")(G) = op("tr") exp(A(G))$ 满足 $abs(V) + abs(E(G)) <= upright("EE")(G)$，取等当且仅当 $G$ 无边，并且对子图严格单调。距离矩阵的谱半径在连通图上有唯一的正单位特征向量，且随加边严格下降。广义 Laplace 矩阵（对称、非邻接处为零、邻接处为负）在连通图上有严格正的基态特征向量，最小特征值代数单；行和为零时，最大特征值不超过相邻顶点开邻域之并的最大基数。增益图在顶点势切换下给出群代数邻接矩阵的共轭，故切换同构蕴含余谱性。圈图上的近乎完美态转移恰发生在 $n = 2^k$（$k >= 2$）的对径顶点之间；Grover 游走的谱由归一化邻接矩阵的谱经 $t mapsto exp(plus.minus i arccos t)$ 提升得到。
