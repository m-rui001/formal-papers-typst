== 矩阵的谱变分原理、扰动界与算子范数

设 $bb(K)$ 为实数域或复数域，$A$ 为有限指标集 $n$ 上的 Hermite 矩阵。把 $A$ 的特征值按重数排成非减序列 $lambda_0 (A) <= lambda_1 (A) <= dots <= lambda_(n-1) (A)$，并简记最小、最大特征值为 $lambda_("min") (A)$ 与 $lambda_("max") (A)$。

#definition[Rayleigh 商][对非零向量 $x$，令 $R_A (x) = frac(lr((chevron.l x, A x chevron.r)), lr((chevron.l x, x chevron.r)))$。]

二次型满足 $lambda_("min") (A) chevron.l x, x chevron.r <= chevron.l x, A x chevron.r <= lambda_("max") (A) chevron.l x, x chevron.r$，且两端分别由相应特征值的单位特征向量取到。Hermite 矩阵的对角元实部都不超过 $lambda_("max") (A)$；半正定矩阵的 $k$ 次幂的对角元实部不超过 $lambda_("max") (A)^k$，而最大对角元的 $1/k$ 次幂随 $k -> infinity$ 趋于 $lambda_("max") (A)$。若 $A$ 半正定，则二次型为零蕴含 $A x = 0$；若 Rayleigh 商取到最小特征值，则 $x$ 是相应的特征向量。

#theorem[Courant–Fischer 变分刻画][设 $0 <= k < n$。对任意 $k$ 个向量 $y_1, dots, y_k$，存在与它们全部正交的单位向量 $x$ 使 $R_A (x) <= lambda_k (A)$；又存在线性无关的 $y_1, dots, y_k$，使每个与它们正交的非零向量 $x$ 满足 $R_A (x) >= lambda_k (A)$。]

#proof[取 $A$ 的标准正交特征基。属于前 $k+1$ 个特征值的特征向量张成一个 $k+1$ 维子空间，它与 $y_1, dots, y_k$ 所张成空间的正交补之交非零，取其中单位向量即得第一部分。第二部分取 $y_1, dots, y_k$ 为属于前 $k$ 个特征值的特征向量。]

#theorem[特征值交错][设 $A$、$B$ 分别为 $n$ 阶、$m$ 阶 Hermite 矩阵，$m <= n$。若存在单射线性映射 $e_1, e_2 : bb(K)^m -> bb(K)^n$，使对一切非零 $x$ 有 $R_A (e_1 x) <= R_B (x) <= R_A (e_2 x)$，则对 $0 <= i < m$ 有 $lambda_i (A) <= lambda_i (B) <= lambda_(i+n-m) (A)$。]

#proof[把 Courant–Fischer 刻画分别用于上下两侧：两个单射把 $bb(K)^m$ 中的 $k$ 维子空间映为 $bb(K)^n$ 中的 $k$ 维子空间，在这些像空间上取 Rayleigh 商的极值并比较即可。]

Hermite 矩阵的等距压缩是交错定理的特例；余维一的情形即 $lambda_i (A) <= lambda_i (B) <= lambda_(i+1) (A)$。更精细的紧交错要求存在阈值 $k$，使前 $k$ 个特征值与 $A$ 的对应特征值相等，其余取 $A$ 的高位特征值。交错还给出谱计数：若 $B$ 交错 $A$，则 $A$ 的不小于 $c$ 的特征值个数不少于 $B$ 的相应个数；特别地，若等距压缩 $U^* A U$ 的对角元都不小于 $c$，则 $A$ 至少有 $m$ 个不小于 $c$ 的特征值。

#theorem[Weyl 型扰动与逆的稳定性][设 $A$、$B$ 为同阶 Hermite 矩阵，则
$ abs(lambda_("min") (A) - lambda_("min") (B)) <= norm(A - B) $，$ lambda_("max") (A + B) <= lambda_("max") (A) + lambda_("max") (B) $。
若 $A$ 正定、$B$ Hermite、$0 <= b < 1$ 且 $norm(A - B) <= b lambda_("min") (A)$，则 $B$ 正定，且
$ norm(B^(-1) - A^(-1)) <= norm(A - B) / ((1 - b) lambda_("min") (A)^2) $。]

#proof[前两条由 Rayleigh 商的变分刻画对 $A - B$ 的二次型作估计得到。后一条先用 Weyl 界控制 $lambda_("min") (B)$ 的相对偏移，再代入预解式恒等式 $B^(-1) - A^(-1) = B^(-1) (A - B) A^(-1)$。]

对正定矩阵还有 $norm(A^(-1)) = lambda_("min") (A)^(-1)$ 与 $norm(A) norm(A^(-1)) = lambda_("max") (A) / lambda_("min") (A)$；二阶实对称矩阵在迹为正时满足 $op("det") M / op("tr") M <= lambda_("min") (M)$。对一般复矩阵，Schur 上三角化 $U^* A U = D + N$ 给出 Henrici 型扰动界：$A + E$ 的特征值到 $A$ 的谱的距离由 $norm(E)$ 的某个分数次幂控制，二阶幂零 Jordan 块的例子表明线性界不成立；正规矩阵则有精确的线性界 $norm(E)$。

#theorem[Jordan–Wielandt 扩张的谱][对 $m times n$ 矩阵 $X$，令 $S(X) = mat(delim: "(", 0, X; X^*, 0)$。则 $S(X)$ 的特征值按重数恰为 $sigma_j (X)$ 与 $- sigma_j (X)$，其中 $sigma_j (X)$ 是 $X$ 的奇异值；当 $m != n$ 时还须补上 $abs(m - n)$ 个零。按非增次序排列时，$S(X)$ 的正特征值与 $X$ 的奇异值逐项相等。]

#proof[分块特征方程给出 $X z_2 = c z_1$ 与 $X^* z_1 = c z_2$，它表明非零特征值 $c$ 的特征空间与 $X^* X$ 的 $c^2$-特征空间线性同构，重数由此相等；零特征值由维数比较给出。]

残差型界与之平行：若 $A$ Hermite、$x != 0$ 且 $norm(A x - mu x) <= epsilon norm(x)$，则 $A$ 有特征值与 $mu$ 相距不超过 $epsilon$；对任意方阵 $B$、单位向量 $u, v$ 与 $sigma >= 0$，$B$ 有奇异值与 $sigma$ 相距不超过 $frac(1, sqrt(2)) sqrt(norm(B^* u - sigma v)^2 + norm(B v - sigma u)^2)$。

#theorem[对数行列式的凹性][在正定 Hermite 矩阵锥上，$A -> log op("det") A$ 对 Loewner 序单调且严格凹。对半正定矩阵族 $B_1, dots, B_r$，逐次干扰抵消的和
$ sum_m log op("det") lr((1 + (1 + sum_(i<m) B_i)^(-1) B_m)) $
等于 $log op("det") (1 + sum_m B_m)$，因而与解码顺序无关。]

#proof[单调性由特征值的 Loewner 单调性得到；严格凹性经实化把复情形化为实对称情形，再用特征值函数的凹性。逐次干扰抵消的和是矩阵行列式引理的反复应用，故望远镜相消。]

最后考虑算子范数与矩阵族。$m times m$ 矩阵 $H_m$ 的 $(j,k)$ 元为 $1/(j+k+1)$，加权 Schur 检验给出 $norm(H_m) < pi$，其下三角 Cholesky 因子有闭式 $C_m (j,k) = sqrt(2k+1) (j!)^2 / ((j+k+1)! (j-k)!)$，且 $norm(H_n^(-1)) <= e^(4n)$。对有限矩阵族 $A_i$，记 $N_k$ 为长度 $k$ 的词乘积范数的最大值，则联合谱半径 $rho = inf_k N_(k+1)^(1/(k+1))$ 非负、相似不变，且不小于任一生成元特征值的模；若可逆矩阵 $S$ 把全体 $A_i$ 同时化为上三角阵，则 $rho$ 等于这些上三角阵对角元模的上确界。若复矩阵的特征多项式在单位圆上无根，则存在幂等投影把空间分解为稳定与不稳定子空间，双侧有界轨道必恒为零。
