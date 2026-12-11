== 加权图 Laplacian、Cheeger 常数与量子着色

设 $V$ 为有限集。#definition[加权图][加权无向图由顶点集 $V$ 与边权函数 $w : V times V -> bb(R)$ 给出，其中 $w$ 对称、非负、在对角线上为零，并且 $w(u, v) > 0$ 恰好刻画 $u$ 与 $v$ 相邻。]

记 $W$ 为权矩阵，加权 Laplacian 定义为 $L = D - W$，即
$ (L x)(v) = sum_u w(v, u) (x(v) - x(u)) . $
它实对称、半正定，核含全体常值向量，且 $L x$ 在 $x$ 加常数时不变。其二次型满足 Dirichlet 恒等式
$ x^top L x = frac(1, 2) sum_(u, v) w(u, v) (x(u) - x(v))^2 >= 0 . $
为每条边选定定向，并令定向关联矩阵 $B$ 在该边两端分别取 $sqrt(w(e))$ 与 $-sqrt(w(e))$，则 $L = B B^top$，因而 $x^top L x = norm(B^top x)^2$。

#theorem[加权代数连通度][令
$ lambda_2(X) = inf lr(\{ x^top L x | norm(x) = 1, sum_v x(v) = 0 \}) . $
若 $X$ 连通且 $|V| >= 2$，则 $lambda_2(X) > 0$，它是 $L$ 的最小非零特征值，并由某个零均值非零向量取到；零特征值在特征多项式中的重数为 $1$，且 $x^top L x = 0$ 当且仅当 $x$ 为常值。对任意零均值向量有 $lambda_2(X) norm(x)^2 <= x^top L x$，并且
$ frac(lambda_2(X), 2) (op("max") x - op("min") x)^2 <= x^top L x <= frac(1, 2) sum_(u, v) w(u, v) (op("max") x - op("min") x)^2 . $]
#proof[前两条由半正定矩阵的谱分解与 Rayleigh 变分原理得到。跨度估计把 $x$ 平移为零均值后，对 $L$ 的零空间与常值向量作正交分解，并利用上式的变分不等式与 Dirichlet 恒等式。]

边权为 $w$ 的两点完全图满足 $lambda_2 = 2 w$，且两条跨度不等式同时取等；三点路的代数连通度为 $1$；无边图的代数连通度为 $0$。

简单图以单位权嵌入加权图；诱导子图、重标号、非负缩放与逐边相加仍是加权图。加权图与以边权为电导的电阻网络是同一对象的两种说法，由此得到两点间的有效电阻 $R_"eff"(s, t)$。Rayleigh 单调性断言增大边权不会增大有效电阻，Foster 第一定理给出 $frac(1, 2) sum_(u, v) w(u, v) R_"eff"(u, v) = |V| - 1$。

#definition[体积、割与加权 Cheeger 常数][加权度为 $d(v) = sum_u w(v, u)$，体积为 $op("vol")(S) = sum_(v in S) d(v)$，割权为 $w(S, T) = sum_(u in S) sum_(v in T) w(u, v)$。子集 $S$ 的导通率为 $phi(S) = w(S, S^c) \/ min(op("vol")(S), op("vol")(S^c))$，加权 Cheeger 常数 $h_G$ 是所有满足 $op("vol")(S) > 0$ 与 $op("vol")(S^c) > 0$ 的割上导通率的最小值。]

体积满足握手恒等式 $op("vol")(V) = sum_(u, v) w(u, v) = 2 sum_e w(e)$。当每个顶点的加权度都为正时，$h_G = 0$ 当且仅当图不连通；$h_G$ 在正数缩放与重标号下不变，在单位权简单图上与简单图的边 Cheeger 常数一致。

回到无权简单图 $G$。子集 $S$ 的体积是度数之和 $op("vol")_G(S) = sum_(v in S) op("deg")(v)$，总体积为边数的两倍，$S$ 与其补的体积之和等于总体积。割比 $abs(partial S) \/ min(op("vol")_G(S), op("vol")_G(S^c))$ 恒在 $0$ 与 $1$ 之间并关于补对称。边 Cheeger 常数 $h(G)$ 是所有非空真子集上割比的下确界，在 $|V| >= 2$ 时可以取到，连通图的 $h(G)$ 为正。

设 $cal(L)$ 为归一化 Laplacian，其第二小特征值记为 $nu_2(G)$。则 $0 <= nu_2(G) <= 2$；连通时 $cal(L)$ 的核由 $v |-> sqrt(op("deg")(v))$ 张成且 $nu_2(G) > 0$；对 $k$-正则图有 $cal(L) = L \/ k$，从而 $nu_2(G) = lambda_2(G) \/ k$，而 $L$ 的第二小特征值就是代数连通度。

#theorem[归一化 Cheeger 不等式][设 $G$ 为连通有限简单图，$|V| >= 2$。则
$ 1 - sqrt(1 - h(G)^2) <= nu_2(G) <= 2 h(G) . $]
#proof[上界由取定达到 $h(G)$ 的割并对示性函数作 Rayleigh 商估计得到。下界是 Chung 的证明，关键是对非负函数 $f$ 的离散余面积不等式
$ 2 h(G) sum_v op("deg")(v) f(v) <= sum_(u tilde.eq v) abs(f(u) - f(v)) , $
再代入截断函数并优化截断水平。]

完全图满足 $lambda_2(K_n) = n$ 与 $nu_2(K_n) = n \/ (n - 1)$。两点完全图上 $h = 1$、$nu_2 = 2$，上界取等；三点路上 $nu_2 = 1 = 1 - sqrt(1 - h^2)$，根式下界取等。

#lemma[矩阵挤压与酉平均][设 $(P_s)_(s in I)$ 是有限族方阵，定义 $cal(P)(X) = sum_s P_s X P_s$。它是线性算子；若 $P_s$ 是和为 $1$ 的两两正交幂等元，则 $cal(P)(1) = 1$，并且 $cal(P)(D) = D$ 蕴含 $D$ 与每个 $P_s$ 交换。对复矩阵，令 $U = sum_(s=0)^(c-1) op("exp")(2 pi upright("i") s \/ c) P_s$，则 $U$ 是酉矩阵，且
$ c cal(P)(X) = sum_(k=0)^(c-1) U^k X (U^k)^dagger , quad cal(P)(X) = 0 <=> -X = sum_(k=1)^(c-1) U^k X (U^k)^dagger . $]
#proof[酉性由投影的正交完备性直接展开得到。平均恒等式是 $U^k$ 的 Fourier 展开：展开后只有 $s = t$ 的项存活，而这些项恰好合成挤压算子。]

设 $d > 0$。从 $G$ 到 $H$ 的 $d$ 维量子同态，是指对每对 $(v, w)$ 给定 $d$ 阶正交投影 $P_(v, w)$，使每个顶点处的族完备，并且 $v_1 = v_2$、$w_1 != w_2$ 时投影正交，$v_1$ 与 $v_2$ 相邻而 $w_1$ 与 $w_2$ 不相邻时投影也正交。取 $H$ 为 $c$ 个顶点上的完全图即得 $(d, c)$-量子着色：每个顶点处有一族完备的正交投影 $(P_v(h))_(h in lr([c]))$，相邻顶点取同色时对应投影正交。经典着色给出一维量子着色，量子同态与量子着色对子图、沿同态的拉回及同构封闭。Mančinska–Roberson 单调性断言 $G ->_q H$ 蕴含 $theta.alt(overline(G)) <= theta.alt(overline(H))$。

量子色数 $chi_q(G)$ 是使 $G$ 量子 $c$-可着色的最小 $c$，于是 $theta.alt(overline(G)) <= chi_q(G) <= chi(G)$；且 $chi_q(K_n) = n$，四边形的量子色数为 $2$。对距离 $k$ 的情形取 $k$ 次距离幂 $G^k$，定义 $chi_q^((k))(G) = chi_q(G^k)$；它随 $k$ 单调不减，$chi_q^((1))(G) = chi_q(G)$，$chi_q^((0))(G) = 1$，并且 $theta.alt(overline(G^k)) <= chi_q^((k))(G) <= chi(G^k)$。

#theorem[量子距离着色的挤压刻画][设 $P$ 是 $G$ 的一个 $(k, d, c)$-量子距离 $k$ 着色。在 $V times lr([d])$ 上定义分块对角投影 $Q_s$，其元素为 $Q_s((v, a), (w, b)) = delta_(v w) (P_v(s))_(a b)$，则它们是完备的正交投影族。若矩阵 $M$ 在对角线上为零，且在距离大于 $k$ 的顶点对处为零，则 $cal(Q)(M times.o 1_d) = 0$；特别地，对 $ell <= k$ 有 $cal(Q)((A^ell - op("diag")(A^ell)) times.o 1_d) = 0$，对次数不超过 $k$ 的任意邻接多项式亦然。反之，若完备正交投影族 $Q$ 在挤压下保持所有 $op("diag")(f) times.o 1_d$，并把 $(A^ell - op("diag")(A^ell)) times.o 1_d$ 映为零，其中 $1 <= ell <= k$，则 $G$ 存在 $(k, d, c)$-量子距离 $k$ 着色。]
#proof[正向把 $Q_s$ 展开为按顶点分块的投影之和，挤压后的矩阵元只在同一顶点内非零，正交性恰好消灭相应的交叉项。反向取 $P_v(s)$ 为 $Q_s$ 在顶点 $v$ 的块上的限制，由保持对角矩阵得到各块构成完备正交投影族，再由零挤压条件读出距离不超过 $k$ 的顶点对上的正交性。]

当 $k >= 2$ 时必须先减去对角部分：在两点完全图上存在 $(2, 1, 2)$-量子距离 $2$ 着色，其对 $A^2 times.o 1_d$ 的挤压不为零。四边形的距离 $2$ 量子色数为 $4$。
