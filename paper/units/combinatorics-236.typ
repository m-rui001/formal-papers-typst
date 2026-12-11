== 谱投影、Steklov 特征值与谱极值界

设 $G$ 为顶点集 $V$ 有限的简单图，记 $A$、$L$ 与 $Q = D + A$ 分别为其邻接矩阵、组合 Laplace 矩阵与无符号 Laplace 矩阵，并令 $n = |V|$。这些矩阵均为实对称矩阵，故其特征值皆为实数。

#definition[谱投影与顶点特征值支撑][对实数 $theta$，令 $cal(E)_theta$ 为 $A$ 的 $theta$-特征空间，$E_theta$ 为到 $cal(E)_theta$ 的正交投影在标准基下的矩阵。顶点 $u$ 的特征值支撑定义为 $sigma_u (G) = lr(\{ theta | E_theta e_u != 0 \})$。]

#theorem[谱分解与特征值支撑][设 $Lambda$ 为 $A$ 的互异特征值集。诸 $E_theta$ 对称、幂等，不同特征值的谱投影互相正交，且 $sum_(theta in Lambda) E_theta = 1$；对任意 $k >= 0$ 与实多项式 $p$ 有
$ A^k = sum_(theta in Lambda) theta^k E_theta, quad p(A) = sum_(theta in Lambda) p(theta) E_theta. $
此外 $op("tr")(E_theta)$ 等于 $theta$ 的代数重数，$(E_theta)_(u u) >= 0$，且 $(E_theta)_(u v)^2 <= (E_theta)_(u u) (E_theta)_(v v)$。每个顶点的特征值支撑非空，其上的对角权重之和为 $1$；若 $G$ 为二分图，则 $sigma_u (G)$ 关于 $0$ 对称。]

#proof[前一部分是实对称矩阵谱定理的直接改写。对角元的结论由 $E_theta = E_theta^2 = E_theta E_theta^"T"$ 与 Cauchy–Schwarz 不等式得到，二分情形则来自二染色所给出的符号反射。]

对 $d > 0$ 令 $A_d = d^(-1) A$。若 $G$ 为 $k$-正则且连通，则全 $1$ 向量张成 $A$ 的 $k$-特征空间，$A_k$ 的最大特征值为 $1$，其余特征值的绝对值均小于 $1$。

#theorem[Hoffman 比值界与离散 Cheeger 不等式][设 $G$ 为非空 $k$-正则图（$k >= 1$），$mu_"min" < 0$ 为 $A_k$ 的最小特征值，则任一独立集 $S$ 满足
$ |S| / n <= (- mu_"min") / (1 - mu_"min"). $
若 $G$ 连通且 $n >= 2$，$theta_1$ 为 $A_k$ 的第二大特征值，则任一非空真子集 $W$ 满足
$ 1 - theta_1 <= n e(W, V without W) / (k |W| |V without W|), $
其中 $e(W, V without W)$ 为跨越该割的边数。两界中的等号都刻画为：示性向量的中心化 $1_W - |W|/n dot 1$ 落在相应的特征空间中。]

#proof[把示性向量分解为全 $1$ 方向与其正交补，并对相应的特征空间作 Rayleigh 商估计即可；等号条件由 Rayleigh 商取等的特征向量刻画读出。]

给定边界 $B subset V$，边 Dirichlet 能量为 $cal(E)(f) = frac(1, 2) sum_(x y in E(G)) (f(x) - f(y))^2$。若非零函数 $f$ 在 $V without B$ 上满足 $L f = 0$、在 $B$ 上满足 $L f = sigma f$，则称 $sigma$ 为 $(G, B)$ 的 Steklov 特征值；其第 $k$ 个变分特征值 $sigma_k (G, B)$ 是使某个 $k$ 维子空间上 Rayleigh 商 $cal(E)(f) / sum_(x in B) f(x)^2$ 不超过 $r$ 的最小实数 $r$。

#theorem[Steklov 特征值与惩罚 Laplace 逼近][恒有 $sigma_1 (G, B) = 0$；$sigma_k$ 关于 $k$ 以及关于生成子图均单调不减；当 $B = V$ 时，$sigma_(k+1) (G, V)$ 等于 $L$ 的第 $k$ 个升序特征值。设 $D^(r)$ 为在 $B$ 上取 $1$、在 $V without B$ 上取 $r$ 的对角矩阵，$L^(r) = D^(r) L D^(r)$，并以 $mu_i^(r)$ 记其升序特征值。若每个顶点都能到达 $B$，则当 $r -> +infinity$ 时，$mu_i^(r) -> sigma_(i+1) (G, B)$（$i < |B|$），而 $i >= |B|$ 时 $mu_i^(r) -> +infinity$。]

#proof[惩罚 Laplace 的二次型等于 $cal(E)(D^(r) f)$，其零特征向量在内部取 $1/r$；比较两端子空间的维数与 Rayleigh 商即得极限。]

无条件地有 $sigma_2 (G, B) <= frac(|B|, |B| - 1) delta_B <= 2 Delta$，其中 $delta_B$ 为边界顶点的最小度、$Delta$ 为最大度；Cauchy 交错还给出 $sigma_(i+1) (G, B) <= mu_i (L[B, B])$，当 $B$ 为独立集时右端就是按度排序的边界度。这些界在 $K_2$ 与 $K_3$ 上取等。

#theorem[邻接谱半径的极值性质][记 $rho(G)$ 为 $A$ 的谱半径。连通图有严格正的单位特征向量，且其非零非负特征向量必属于 $rho(G)$；若 $H <= G$，则 $rho(H) <= rho(G)$，而 $G$ 连通时等号当且仅当 $H = G$。若 $G$ 不含 $K_(r+1)$，则
$ rho(G)^2 <= 2 (1 - 1/r) |E(G)|, quad rho(G) <= (1 - 1/r) n. $
当 $r = 2$ 时第一式取等当且仅当 $G$ 为完全二分图，第二式取等当且仅当 $G$ 为 Turán 图。]

#proof[正性来自非负不可约矩阵的 Perron–Frobenius 理论，单调性来自 Rayleigh 商。Motzkin–Straus 定理与邻接二次型的边和公式相结合即得两界，等号情形由 Motzkin–Straus 的等号刻画导出。]

若每个顶点的度至少为 $r$，则 Hong–Shu–Fang 与 Nikiforov 的界给出 $rho(G) <= (r - 1 + sqrt((r + 1)^2 + 4 (2 |E(G)| - n r))) / 2$。Kelmans 变换不减 $rho$；在内部路或内部圈上细分一条边则严格减小 $rho$，例外是谱半径为 $2$ 的双叉树族。另有 $chi(G) <= floor(rho(G)) + 1$，以及非完全图的第二大特征值非负。

#theorem[无符号 Laplace 的谱半径与核][矩阵 $Q$ 半正定，其二次型等于 $sum_(x y in E(G)) (f(x) + f(y))^2$。记 $q(G)$ 为其谱半径，则 $q(G) <= 2 Delta$，且 $G$ 连通时等号当且仅当 $G$ 正则；又 $q(G) <= 2 |E(G)| / (n - 1) + n - 2$（$n >= 2$）。向量 $f$ 属于 $ker Q$ 当且仅当每条边两端的取值互为相反数，因而 $ker Q$ 的维数等于 $G$ 的二分连通分支数。特别地，连通图的最小无符号 Laplace 特征值为 $0$ 当且仅当 $G$ 二分，此时核是一维的。]

#proof[二次型恒等式给出半正定性与核的刻画；在各连通分支上沿路交替变号即得核向量。谱半径的上界由 Rayleigh 商与 Perron 特征向量的正性给出。]

删边交错 $q_(i+1) (G) <= q_i (G - e)$ 以及区间特征值计数的可加性是同一谱变分原理的推论；路径、圈与星的特征值都有显式公式。

两个同阶图的谱距离定义为特征值之差的 $p$ 次幂和的 $p$ 次根，它为零当且仅当两图同谱；强积的谱由 $(lambda + 1)(mu + 1) - 1$ 给出，故强积保持同谱性。$d$-正则连通图若非平凡特征值的绝对值不超过 $mu$，则称为谱扩张子，其混合引理给出 $|2 e(U) - d |U|^2 / n| <= mu |U|$；若 $mu < d$，则连通性可由谱间隙自动推出。

对参数为 $(n, k, ell, mu)$ 的强正则图，$A^2 + (mu - ell) A + (mu - k) I = mu J$，非主特征值为 $r, s = (ell - mu plus.minus sqrt((ell - mu)^2 + 4 (k - mu))) / 2$；谱投影给出显式矩阵公式，相应的单位向量欧氏表示在相邻顶点处的内积为 $theta / k$。Delsarte 的团界为 $omega(G) <= 1 - k/s$，在 $C_4$ 上取等。最大谱展问题中，分裂图给出 $sqrt((k - 1)^2 + 4 k (n - k))$ 型的界，而对称非负矩阵的极大谱展具有 $0$-$1$ 刚性。平方和方面，Nikiforov 定理给出 $S_1 (G) / |E(G)| <= 2 (1 - 1/omega(G))$；$k = 2$ 的 Bollobás–Nikiforov 猜想仍未解决。
