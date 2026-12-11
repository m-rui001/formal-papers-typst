== 矩阵范数、奇异值分解与核范数邻近算子

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$A in M_(m times n)(bb(K))$，$A^H$ 表示共轭转置。$A$ 的紧奇异值分解是指
$ A = U op("diag")(sigma) V^H $，
其中 $U^H U = 1$，$V^H V = 1$，奇异值 $sigma_1 >= sigma_2 >= dots >= sigma_r > 0$，$r = op("rank") A$。这样的分解总存在，内维数必等于 $r$，而奇异值与分解的选取无关。在实矩阵上，核范数还可写成正半定平方根的迹 $norm(A)_"nuc" = op("tr") sqrt(A^t A)$。

#definition[矩阵范数][
对实矩阵 $A in M_(m times n)(bb(R))$，令
$ norm(A)_F = sqrt(sum_(i j) A_(i j)^2) ，quad norm(A)_"op" = sigma_1 ，quad norm(A)_"nuc" = sum_(i=1)^r sigma_i $，
依次称为 Frobenius 范数、欧氏算子范数与核范数。若 $A$ 正半定，则 $norm(A)_"nuc" = op("tr") A$。
]

#theorem[范数的比较与对偶][
对任意实矩阵 $A$ 有
$ norm(A)_"op" <= norm(A)_F <= norm(A)_"nuc" <= sqrt(min(m, n)) norm(A)_F $，
并且
$ norm(A)_F^2 <= norm(A)_"op" norm(A)_"nuc" ，quad norm(A)_"nuc" = sup_(norm(G)_"op" <= 1) op("tr")(G^t A) $。
]

前两个不等式由 $norm(A)_F^2 = sum_i sigma_i^2$ 与 $sigma_1 = norm(A)_"op"$ 得出，后两个是 Cauchy–Schwarz 不等式的直接后果；对偶公式则是 von Neumann 迹不等式取极因子 $G = U V^t$ 的结论。

算子范数还可由行、列的绝对值和估计：若每行绝对值之和不超过 $R$，每列绝对值之和不超过 $C$，则 $norm(A)_"op" <= sqrt(R C)$，这是 Schur 判别法。有界范数插值是它的对偶形式：存在 $M$ 使 $M P = Q$ 且 $norm(M)_"op" <= L$，当且仅当 $L^2 P^H P - Q^H Q$ 正半定。

奇异值对扰动相当稳定。若 $R$ 为 $n$ 阶正交矩阵而 $M$ 为任意 $n$ 阶实矩阵，则对每个指标 $k$ 有
$ abs(sigma_k(R + M) - 1) <= norm(M)_"op" $。
更精细地，$R + M$ 中异于 $1$ 的奇异值个数恰为某个 Gram 缺陷矩阵的秩，因而不超过 $2 op("rank") M$，其中常数 $2$ 不可改进。若 $A$ 与 $B - A$ 均正半定，则 $B$ 的每个奇异值、每个 Ky Fan 部分和以及任意酉不变范数都不小于 $A$ 的相应量。

#theorem[低秩逼近的最优性][
设 $A in M_(m times n)(bb(K))$，$A_r$ 为保留前 $r$ 个奇异值及相应奇异向量所得的截断奇异值分解。则对任意满足 $op("rank") X <= r$ 的 $X$ 以及任意酉不变范数 $Phi$，有
$ Phi(A - A_r) <= Phi(A - X) $。
]

#proof[
秩不超过 $r$ 的扰动使第 $j + r$ 个奇异值不超过原矩阵的第 $j$ 个奇异值，而截断残差的奇异值恰为原奇异值去掉前 $r$ 个；Ky Fan 支配不等式随即给出结论。
]

核范数的邻近算子由奇异值的逐坐标软阈值给出。

#definition[奇异值阈值算子][
对 $nu >= 0$ 与 $Y in M_(m times n)(bb(R))$，设其紧奇异值分解为 $Y = U op("diag")(sigma) V^t$，定义
$ S_nu(Y) = U op("diag")(max(sigma_i - nu, 0)) V^t $。
]

#theorem[核范数邻近算子][
设 $nu >= 0$。则 $S_nu(Y)$ 是函数
$ X mapsto nu norm(X)_"nuc" + frac(1, 2) norm(X - Y)_F^2 $
在 $M_(m times n)(bb(R))$ 上的唯一极小点。若 $nu > 0$，则 $X_0$ 为极小点当且仅当 $nu^(-1)(Y - X_0)$ 属于核范数在 $X_0$ 处的次微分；该次微分由条件 $norm(G)_"op" <= 1$ 与 $op("tr")(G^t X_0) = norm(X_0)_"nuc"$ 刻画。
]

#proof[
恒等式 $op("tr")((Y - S_nu(Y))^t S_nu(Y)) = nu norm(S_nu(Y))_"nuc"$ 给出以 $S_nu(Y)$ 为中心的变分不等式，展开二次项即得唯一性；次微分刻画由核范数的对偶公式推出。
]

阈值算子不增加秩与核范数，并且是强非扩张的：
$ norm(S_nu(Y_1) - S_nu(Y_2))_F^2 + norm((Y_1 - S_nu(Y_1)) - (Y_2 - S_nu(Y_2)))_F^2 <= norm(Y_1 - Y_2)_F^2 $。
若 $gamma > 0$ 且不超过 $norm(Z)_"nuc"$，则闭核范数球 $lr(\{ C | norm(C)_"nuc" <= gamma \})$ 上的 Frobenius 投影存在且唯一，它等于 $S_zeta(Z)$，其中 $zeta >= 0$ 是满足 $norm(S_zeta(Z))_"nuc" = gamma$ 的唯一阈值。

#theorem[正交 Procrustes 问题][
设 $L, M in M_(m times n)(bb(R))$。则
$ min_(Q^t Q = 1) norm(L - M Q)_F^2 = norm(L)_F^2 + norm(M)_F^2 - 2 norm(L^t M)_"nuc" $。
正交矩阵 $Q$ 达到该极小值，当且仅当 $Q$ 属于使 $P mapsto op("tr")(L^t M P)$ 在算子范数单位球上达到最大值的压缩矩阵之集；该集合为单点集当且仅当 $L^t M$ 可逆。
]

#proof[
展开平方后只需在正交群上最大化 $op("tr")(L^t M Q)$，von Neumann 迹不等式给出上界 $norm(L^t M)_"nuc"$，极因子 $V U^t$ 给出等号；由奇异值分解的块参数化可得全部极大元。
]

正交极分解是同一变分原理的另一种表述：当 $m >= n$ 时，$B = P Lambda$，其中 $P$ 列正交，$Lambda$ 为 $B^H B$ 的正半定平方根且唯一，而 $P$ 唯一当且仅当 $op("rank") B = n$；此时 $norm(B)_"nuc"$ 正是 $op("tr")(P^H B)$ 在列正交矩阵上取到的最大值。最小正奇异值 $sigma_min$ 则刻画值域上的强制性：$B^H$ 在 $B$ 的值域上把每个向量至少伸长 $sigma_min$ 倍，而 Moore–Penrose 伪逆的算子范数恰为 $sigma_min^(-1)$。
