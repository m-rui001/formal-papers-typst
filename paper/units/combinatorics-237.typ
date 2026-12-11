== 加权图与单纯复形的谱理论

设 $V$ 为有限顶点集，$w_1 : V times V -> bb(R)$ 对称、非负、对角为零，且 $sum_(u,v) w_1(u,v) = 1$。令 $w_0(u) = sum_v w_1(u,v)$，加权内积 $lr(chevron.l f, g chevron.r) = sum_u w_0(u) f(u) g(u)$，归一化游走算子 $(A f)(u) = w_0(u)^(-1) sum_v w_1(u,v) f(v)$。若对一切满足 $lr(chevron.l f, 1 chevron.r) = 0$ 的 $f$ 都有 $lr(chevron.l f, A f chevron.r) <= lambda norm(f)^2$，则称该图有谱界 $lambda$。以正权支撑定义连通性，并记 $w_0(A) = sum_(u in A) w_0(u)$，$w_1(E(A, A^c)) = sum_(u in A) sum_(v in A^c) w_1(u,v)$。

#definition[加权 Cheeger 常数][
  $ h(G) = inf_(emptyset != A != V) frac(2 w_1(E(A, A^c)), min(w_0(A), 1 - w_0(A))) $
]

#theorem[加权 Cheeger 界与渗流定理][
  若 $G$ 有谱界 $lambda <= 1$，则 $1 - lambda <= h(G)$。设 $X$ 为有限二维加权单纯复形，其一骨架连通，且每个顶点的链图都有谱界 $lambda < 1$，则 $X$ 的一骨架有谱界 $lambda/(1 - lambda)$；特别地，当 $lambda < 1/2$ 时 $h(X) >= frac(1 - 2 lambda, 1 - lambda)$。
]

#proof[
  连通图上均值为零的非零函数满足严格的 Rayleigh 不等式，故存在由特征向量达到的谱界 $mu < 1$。把集合的示性函数代入谱界即得割的下界。渗流定理则把全局二次型按顶点分解为各链上二次型之和，局部谱界经这些恒等式传递到整体。
]

若每个顶点的度数至多为 $Delta$ 且顶点边界扩张为 $alpha > 0$，则任意两点的距离不超过 $frac(2 log |V|, log(1 + alpha))$。

对实对称非负权矩阵 $S$，外 Laplacian $L_S = D_S - S$ 对称且半正定。

#proposition[零空间与秩][
  $L_S x = 0$ 当且仅当 $x$ 在 $S$ 的每个连通分支上为常数。因此零特征值的重数等于连通分支数 $c(S)$，且 $op("rank") L_S = |V| - c(S)$。
]

#proof[
  由 Dirichlet 恒等式 $op("tr")(Q^top L_S Q) = frac(1,2) sum_(i,j) S_(i j) norm(Q_i - Q_j)^2$ 直接得到。
]

设 $L$ 对称且 $L 1 = 0$，其代数连通度为 $lambda_2(L) = inf { u^top L u : norm(u) = 1, sum_u u = 0 }$。对电阻网络，$lambda_2 > 0$ 当且仅当网络连通，且增大电导不会减小 $lambda_2$。

#theorem[代数连通度的半定刻画][
  对任意 $s in bb(R)$，$s (1 - |V|^(-1) J) <= L$ 当且仅当 $s <= lambda_2(L)$，其中 $J$ 为全一矩阵；此外 $lambda_2$ 在对称矩阵的凸集上是凹函数。
]

设 $L$ 半正定，$lambda >= 0$，$r$ 为参考信号。平滑目标 $F(s) = norm(s - r)^2 + lambda s^top L s$ 的极小元为 $s^* = (1 + lambda L)^(-1) r$。

#lemma[闭式解与多项式逼近][
  当 $1 + lambda L$ 正定时，$F(s) = F(s^*) + (s - s^*)^top (1 + lambda L)(s - s^*)$，故 $s^*$ 是唯一的全局极小元。若 $0 <= P <= 1$，则截断 Neumann 多项式 $N_K = (1 + lambda)^(-1) sum_(k=0)^K (lambda/(1 + lambda))^k P^k$ 在算子范数下逼近 $(1 + lambda (1 - P))^(-1)$；二阶展开给出 $norm((1 + lambda A)^(-1) - (1 - lambda A)) <= lambda^2$。
]

#proof[
  第一部分是配方，第二部分利用 $norm(P) <= 1$ 与几何级数的余项估计。
]

对满足 $0 <= L_m <= 1$ 的算子作凸组合，聚合逆与各个逆的凸组合之差不超过 $2 lambda^2$，这给出了多视图滤波的解耦估计。

#theorem[加权 Hoffman 比值界][
  设 $W$ 是零对角实对称加权邻接矩阵，行和为常数 $d > 0$，最小特征值为 $mu < d$。则每个独立集 $I$ 满足 $|I| <= |V| frac(-mu, d - mu)$，且等号成立当且仅当平衡示性向量 $1_I - frac(|I|, |V|) 1$ 是 $mu$ 的特征向量。
]

#proof[
  在平衡示性向量上计算 Rayleigh 商，并利用 $W 1 = d 1$ 以及独立集上二次型为零。
]

同一论证给出交叉独立集 $S_1, S_2$ 的界 $sqrt(frac(|S_1|, |V|) frac(|S_2|, |V|)) <= frac(M, r + M)$，其中 $r$ 为行和，$M$ 为与全一向量正交的子空间上 Rayleigh 商绝对值的上界。

若每个顶点的各长度闭步行数都相同，则称图步行正则。顶点 $v$ 的子图中心度为 $"SC"(v) = (exp(beta A))_(v v)$，步行熵为 $S(beta) = - sum_v p_v log p_v$，其中 $p_v = "SC"(v) / sum_u "SC"(u)$。

#proposition[Benzi 定理][
  非空有限图步行正则，当且仅当对一切 $beta >= 0$ 有 $S(beta) = log |V|$；事实上，只要 $S$ 在一个有聚点的集合上取到最大值即可。
]

#theorem[无三角形非二部图的谱半径界][
  设 $G$ 无三角形且非二部，$m$ 为其边数，$beta(m)$ 为 $X^3 - X^2 - (m - 2) X + (m - 3)$ 的最大实根。则 $rho(G) <= beta(m)$，且等号当且仅当 $m$ 为奇数且 $G$ 同构于相应的细分完全二部图；又有 $rho(G) <= sqrt(m - 1)$，等号当且仅当 $m = 5$ 且 $G$ 同构于五边形。
]

其余方向的结果可概括如下。换位图的邻接谱含有区间 $[-n, n]$ 中的全部整数（$n >= 19$），并含有二次量级长度的整数段。三角形计数满足 $frac(1,3)(rho^2 - m) rho <= t(G)$。亏格 $g$ 的曲面画法满足 $|E| <= |X| + 3|V| + 6g$，从而完全图的交叉数有 $Omega(|V|^4/g)$ 量级的下界。单位增益图的 Laplacian 最小特征值为零刻画平衡性，最大特征值不超过符号 Laplacian 的谱半径。树的 Laplacian 特征值重数不超过叶子数减一。
