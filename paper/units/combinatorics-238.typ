== 团计数、符号 Laplace 谱、代数连通度与距离谱

设 $G$ 为有限简单图，顶点集为 $V$。记 $cal(K)_s(G)$ 为 $G$ 中 $s$ 元团的集合，$k_s(G)$ 为其个数。

#definition[团计数与团的扩张][对顶点 $u in V$，令 $k_s(G,u)$ 为含 $u$ 的 $s$ 元团的个数；对顶点集 $C subset.eq V$，令 $d_G(C)$ 为 $C$ 外与 $C$ 中每个顶点都相邻的顶点数。]

关联双重计数给出
$ sum_(u in V) k_s(G,u) = s k_s(G), quad sum_(C in cal(K)_s(G)) d_G(C) = (s+1) k_(s+1)(G), $
其特例为 $k_1(G) = abs(V)$、$k_2(G) = abs(E(G))$ 与 $k_2(G,u) = d_G(u)$。

#theorem[Moon–Moser 团比单调性][设 $1 <= s <= t$ 且 $k_t(G) > 0$，则 $k_s(G) > 0$，并且
$ frac((s+1) k_(s+1)(G), s k_s(G)) - frac(abs(V), s) <= frac((t+1) k_(t+1)(G), t k_t(G)) - frac(abs(V), t). $]

#proof[把 $s$ 元团与含它的 $(s+1)$ 元团作关联计数，再用 Cauchy–Schwarz 不等式比较相邻两级的团数，所得递推对 $s$ 归纳即得。]

多步的超饱和版本在此基础上反复迭代：若 $1 <= s <= r < omega(G)$、$alpha >= 0$，且 $(s+1) k_(s+1)(G)$ 不小于由 $abs(V)$、$r$ 与 $alpha$ 构成的乘积下界 $abs(V)^(s+1) product_(t=1)^s (frac(r-t, r t) + alpha)$，则 $k_r(G)$ 有显式的正下界；其中关键的乘积恒等式为
$ product_(t=1)^(r-1) frac(r-t, r t) = frac(1, r^(r-1)). $

符号图在底图上给每条边赋予正负号。

#definition[符号图与净 Laplace 矩阵][符号图 $Gamma$ 由顶点集 $V$ 上两个边不相交的简单图 $Gamma^+$ 与 $Gamma^-$ 组成，底图为二者之并；边 $e$ 的符号在正边上取 $1$、在负边上取 $-1$。顶点 $v$ 的净度为 $d_Gamma^plus.minus(v) = d_Gamma^+(v) - d_Gamma^-(v)$。以 $A(Gamma)$ 记符号邻接矩阵，以 $D^plus.minus(Gamma)$ 记净度对角矩阵，净 Laplace 矩阵定义为
$ L^plus.minus(Gamma) = D^plus.minus(Gamma) - A(Gamma). $]

净 Laplace 矩阵是实对称的，列和为零，全一向量在其核中，故在非空顶点集上其行列式为零；它的特征多项式、特征值、秩与零化度都是同构不变量，其特征多项式可按主子式展开为生成森林的贡献。限制到子图、删边、取诱导子图以及整体变号都保持符号结构，同构保持净度。

#theorem[净零化度的可加性][设 $eta(Gamma) = op("dim")_(bb(R)) op("ker") L^plus.minus(Gamma)$。若 $V_1$、$V_2$ 划分 $V$ 且底图中没有边横跨二者，记 $Gamma_1$、$Gamma_2$ 为相应的诱导子图，则
$ eta(Gamma) = eta(Gamma_1) + eta(Gamma_2). $
若 $Gamma$ 由 $Gamma_1$ 在顶点 $u$ 处与 $Gamma_2$ 在顶点 $v$ 处粘合而成，则
$ eta(Gamma) = eta(Gamma_1) + eta(Gamma_2) - 1. $
此外，$eta(Gamma) = abs(V)$ 当且仅当底图无边；底图连通且 $abs(V) >= 2$ 时，$eta(Gamma) <= abs(V) - 1$。]

#proof[两部分的核在粘合顶点处共享同一个全一方向，由秩–零化度定理即得粘合公式；划分情形是直和，无边情形则由矩阵为对角阵直接得到。]

例如完全半负连接图（两部各为完全图，部内边为正、部间边为负）的净 Laplace 矩阵为 $-chi chi^T$，其中 $chi$ 在两部上分别取 $1$ 与 $-1$，故其秩为 $1$；正号的 $K_2$ 的净 Laplace 特征值为 $2$ 与 $0$。

记 $a(G)$ 为 $G$ 的代数连通度。

#theorem[Fiedler 不等式][设 $G$ 为有限非完全图，$kappa(G)$、$kappa'(G)$、$delta(G)$ 分别为其点连通度、边连通度与最小度，则
$ a(G) <= kappa(G) <= kappa'(G) <= delta(G). $]

#proof[把支撑在点割或边割上的向量代入 Rayleigh–Ritz 变分刻画，再结合 Whitney 不等式 $kappa(G) <= delta(G)$。]

完全图满足 $a(K_n) = n$；对两部非空且 $abs(alpha) + abs(beta) >= 3$ 的完全二部图，$a(K_(alpha,beta)) = op("min")(abs(alpha), abs(beta))$。Petersen 图有 $15$ 条边、满足 $A^2 + A - 2I = J$ 且 $a = 2$，而同为 $10$ 个顶点、$a = 2$ 的 $K_(2,8)$ 有 $16$ 条边，故二者不同构。四圈使 Fiedler 不等式取等：$a(C_4) = kappa(C_4) = kappa'(C_4) = delta(C_4) = 2$；而 $K_3$ 说明非完全性假设不可去。删去顶点集 $U$ 后，$a(G) <= a(G without U) + abs(U)$；若删去 $U$ 使图不连通且 $abs(U) + 2 <= abs(V)$，则 $a(G) <= abs(U)$，特别地顶点数至少为 $4$ 而非 $3$-点连通的图满足 $a(G) <= 2$。

设 $i(G)$ 为边等周数，即 $abs(partial S)/abs(S)$ 在 $0 < abs(S)$ 且 $2 abs(S) <= abs(V)$ 上取到的最小值，$Delta(G)$ 为最大度。连通图满足
$ frac(i(G)^2, 2 Delta(G)) <= a(G) <= 2 i(G), $
因而 $n >= 2$ 个顶点的连通图有 $a(G) > 2/n^3$；$K_2$ 使 $2/n <= i(G)$ 与上界同时取等，$C_4$ 满足 $i(C_4) = 1$ 且上界取等。

设 $mu_0(G) >= dots >= mu_(abs(V)-1)(G) = 0$ 为降序排列的组合 Laplace 特征值，其和为 $2 abs(E(G))$；对 $r$-正则图有 $mu_i(G) = r - lambda_(abs(V)-1-i)(G)$，其中 $lambda$ 为邻接特征值。定义 Laplace 型能量
$ op("LEL")(G) = sum_(i=0)^(abs(V)-1) sqrt(mu_i(G)). $
它等于任一取向的关联矩阵转置的核范数，且 $op("LEL")(G) = 0$ 当且仅当 $G$ 无边。对任意子图 $H$，有
$ abs(op("LEL")(G) - op("LEL")(H)) <= op("LEL")(G without H), $
图能量的相应双边不等式同样成立。

对顶点 $v$，传输为 $op("Tr")(v) = sum_u d_G(u,v)$，最大传输记为 $op("Tr")_max(G)$，Wiener 指数为 $W(G) = frac(1,2) sum_v op("Tr")(v)$。若所有顶点的传输相同，则称 $G$ 传输正则；顶点传递图必传输正则。恒有 $2 W(G) <= abs(V) op("Tr")_max(G)$，等号当且仅当 $G$ 传输正则。连通图中各距离球按半径划分顶点集，且传输可按距离球分层求和；在笛卡尔盒积 $G square H$ 上，传输由两个因子的传输线性给出。路 $P_n$ 的最大传输为 $n(n-1)/2$，圈 $C_n$ 的最大传输为 $floor(n/2) ceil(n/2)$，星图的最大传输为 $2n-3$。

#theorem[距离谱半径与最大传输][设 $rho_D(G)$ 为距离矩阵的实谱半径，$G$ 连通且 $abs(V) >= 2$。则 $rho_D(G)$ 等于距离矩阵的最大特征值，并且
$ rho_D(G) <= op("Tr")_max(G), $
等号成立当且仅当 $G$ 传输正则。进一步，$op("Tr")_max(G) = abs(V) - 1$ 当且仅当 $G$ 是完全图，而 $op("Tr")_max(G) = abs(V)(abs(V)-1)/2$ 当且仅当 $G$ 同构于路 $P_n$。]

#proof[上界由行和给出，等号情形由最大特征向量的正性得到；两个极值情形则沿最短路逐点比较传输。]

非回溯游走算子的谱由一类多项式控制。设 $R$ 为交换环，Vieta–Fibonacci 多项式 $X_r in R[X]$ 与 Vieta–Lucas 多项式 $Y_r in R[X]$ 由
$ X_0 = Y_0 = 1, quad X_1 = Y_1 = X, quad X_(r+2) = X X_(r+1) - X_r, quad Y_(r+2) = X_(r+2) - X_r $
递推定义。对除环 $K$ 与参数 $q$（取非负整数或 $infinity$，并约定此时 $q^(-1)$ 的取值），Serre–Chebyshev 多项式由 $X_(0,q) = 1$、$X_(1,q) = X$、$X_(r+2,q) = X_(r+2) - q^(-1) X_r$ 定义，它们满足三项递推 $X_(r+3,q) = X X_(r+2,q) - X_(r+1,q)$，且 $lr(\{ X_(r,q) \})_(r in bb(N))$ 构成 $K[X]$ 的一组 $K$-线性基，反演公式为
$ X_r = sum_(k=0)^(floor(r/2)) q^(-k) X_(r-2k,q). $
其生成函数为
$ sum_(r=0)^infinity X_(r,q)(x) t^r = frac(1 - q^(-1) t^2, 1 - x t + t^2), $
在 $abs(x) <= R + R^(-1)$、$abs(t) < op("min")(R, R^(-1))$ 内绝对收敛。Joukowsky 代入给出
$ X_r(z + z^(-1)) = frac(z^(r+1) - z^(-(r+1)), z - z^(-1)), quad Y_r(z + z^(-1)) = z^r + z^(-r) quad (r >= 1), $
从而 $Y_r(2 cos theta) = 2 cos(r theta)$，$X_r(2 cos theta) sin theta = sin((r+1) theta)$；在特征零的域上，$X_r(x) = U_r(x/2)$，$Y_r(x) = 2 T_r(x/2)$。单项式在 Vieta–Lucas 基下展开为
$ X^n = sum_(k=0)^(floor(n/2)) binom(n, k) Y_(n-2k), $
其系数差 $binom(n, k) - binom(n, k-1)$ 在 $2k <= n$ 时非负。另有增长估计 $norm(X_(r,q)(t + t^(-1))) <= (r+1) norm(t)^r$（$q != 0$ 且 $norm(t) >= 1$）。
