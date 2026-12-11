== 矩阵分解、分块结构与谱不等式

设标量域为 $bb(R)$ 或 $bb(C)$，$A^*$ 表示共轭转置，$norm(dot)$ 与 $norm(dot)_p$ 分别为 Euclid 谱算子范数与 Schatten $p$-范数。

#definition[升序谱与单调锥][设 $A$ 为 $n$ 阶 Hermite 矩阵。将其特征值按非降次序排列为 $lambda_1 <= dots <= lambda_n$，称为 $A$ 的升序谱。$bb(R)^n$ 中全体非降向量构成闭凸锥，严格递增向量构成包含于其中的开凸锥。]

升序谱由特征多项式唯一确定：其和为迹，平方和为 Frobenius 范数的平方，酉共轭不改变它，实对称矩阵可正交对角化为以它为对角元的对角阵。它在 Frobenius 度量下是 $1$-Lipschitz 的，值域恰为单调锥。

#theorem[Autonne–Takagi 分解][设 $A$ 为复对称矩阵，即 $A^T = A$。则存在酉矩阵 $U$ 与非负实数 $d_1, dots, d_n$，使 $U^T A U = op("diag")(d_1, dots, d_n)$。这些 $d_i$ 可按非降次序排列，此时由 $A$ 唯一确定，且 $d_i^2$ 恰为 $A^* A$ 的特征值。反之，能经酉合同化为非负实对角阵的矩阵必为复对称矩阵。]

#proof[在 $A^* A$ 的各特征空间中依次取出满足 $A u = d overline(u)$ 的单位向量并正交化，即得所需的 $U$。]

对偶地，斜 Hermite 矩阵可酉对角化为纯虚对角阵，其虚部按非降次序排列时唯一。实方阵正交相似于分块上三角阵，对角块为 $2 times 2$ 实模态块或一阶块；块三角矩阵的特征多项式等于各对角块之积，故其实矩阵 Hurwitz 稳定当且仅当每个对角块都稳定。

#theorem[升序 Weyl 不等式][设 $A, B$ 为 $n$ 阶 Hermite 矩阵，$lambda_i$ 为升序特征值。若 $i + j < n$，则
$ lambda_i(A + B) <= lambda_(i+j)(A) + lambda_(n-1-j)(B) $；
若 $j <= i$，则
$ lambda_(i-j)(A) + lambda_j(B) <= lambda_i(A + B) $。
特别地，最大特征值对有限求和次可加，最小特征值对有限求和超可加。]

#proof[由极小极大原理，对 $A + B$ 的极值子空间与 $A$、$B$ 的适当子空间取交并比较维数，即得两个方向的估计。]

仿射变换的谱可直接写出：$c_2 >= 0$ 时 $lambda_k(c_1 I + c_2 A) = c_1 + c_2 lambda_k(A)$，$c_2 < 0$ 时指标次序反转。若实对称矩阵 $C$ 以 $1$ 为最大特征值，其余特征值绝对值严格小于 $1$，则 $C^t$ 收敛于相应特征向量的秩一外积。

分块结构贯穿其余结果。每个块的谱范数不超过整体范数；若每个块行至多含 $gamma_R$ 个非零块、块列至多含 $gamma_C$ 个非零块，且每块范数不超过 $M$，则整体范数不超过 $sqrt(gamma_R gamma_C) M$。对 Hermite 矩阵，块对角部分的降序特征值被原矩阵的降序特征值优超；正定矩阵的对角块之逆不超过逆矩阵的对应块。

#theorem[分块特征值扰动][设 $T = mat(delim: "(", T_1, 0; 0, T_2)$ 与 $hat(T) = mat(delim: "(", T_1, E^*; E, T_2)$ 为 Hermite 矩阵，$r = norm(E)$，$eta$ 为 $T$ 的第 $i$ 个降序特征值到 $T_1$、$T_2$ 的谱的距离。则 $T$ 与 $hat(T)$ 的第 $i$ 个降序特征值之差的绝对值不超过
$ frac(2 r^2, eta + sqrt(eta^2 + 4 r^2)) $，
且在 $2 times 2$ 情形等号可以成立。]

#proof[谱间隙为零时该界退化为 Weyl 界；一般情形把耦合块视为秩二扰动，并结合块对角情形的谱分裂。]

记方阵的最小增益为 $m(X) = inf lr(\{ norm(X x) | norm(x) = 1 \})$，可逆时它等于 $norm(X^(-1))^(-1)$。Feingold–Varga 分块 Gershgorin 定理断言，其特征值 $lambda$ 必使某个 $i$ 满足 $m(B_(i i) - lambda I) <= sum_(j != i) norm(B_(i j))$。严格块谱对角占优蕴含可逆；Hermite 情形下严格与弱占优分别蕴含正定与半正定。合同变换满足 Ostrowski 界 $lambda_(min)(A) lambda_(min)(C^* C) <= lambda_(min)(C^* A C)$ 与 $lambda_(max)(C^* A C) <= lambda_(max)(A) norm(C)^2$。

#theorem[分块 Schatten 范数压缩不等式][设 $mat(delim: "(", P, Q; Q^*, R)$ 半正定。若 $1 <= p <= 2$，则
$ norm(mat(delim: "(", P, Q; Q^*, R))_p^p <= norm(P)_p^p + norm(R)_p^p + (2^p - 2) norm(Q)_p^p $；
若 $p >= 2$，则不等号反向。$p = 1$ 与 $p = 2$ 时为等式。]

#proof[关键是倍增步骤：若不等式在指数 $r$ 处对一切维数成立，则在 $2 r$ 处也成立；由 $2 <= p <= 4$ 的情形即可推出 $p >= 2$ 的全部结论。]

#proposition[Kantorovich 与 Bauer–Householder 不等式][设 $T$ 正定，$kappa = lambda_(max)(T) / lambda_(min)(T)$，$kappa_psi = kappa (1 + sin psi) / (1 - sin psi)$。对非零向量 $x$，
$ frac(4 lambda_(max) lambda_(min), (lambda_(max) + lambda_(min))^2) <= frac(norm(x)^4, lr(chevron.l x, T x chevron.r) lr(chevron.l x, T^(-1) x chevron.r)) $；
若非零向量 $p, q$ 满足 $cos psi <= lr(chevron.l p, q chevron.r) / (norm(p) norm(q))$，其中 $0 <= psi < pi/2$，则
$ frac(4 kappa_psi, (kappa_psi + 1)^2) <= frac(lr(chevron.l p, q chevron.r)^2, lr(chevron.l p, T p chevron.r) lr(chevron.l q, T^(-1) q chevron.r)) $。
两个界都可由极值特征向量的适当组合取到。]

其余结果沿同一思路展开。Birkhoff–James 正交等价于存在单位向量 $x, y$ 使 $lr(chevron.l x, A y chevron.r) = norm(A)$ 且 $lr(chevron.l x, B y chevron.r) = 0$。Frobenius 范数下交换子满足 $norm(A B - B A)^2 <= 2 norm(A)^2 norm(B)^2$，常数 $2$ 最佳。Goldberg–Straus $C$-数值域非空且紧，关于两个变元对称；每个复方阵都酉相似于对角元全等于 $op("tr")(A) / n$ 的矩阵，迹为零时恰可化为零对角。双重交换的复矩阵族可同时酉共轭为张量槽直和，故其联合数值域为凸集。

正保序映射给出 Bhatia–Davis 方差不等式，取坐标泛函即得对角元的界，再结合带符号的 Gershgorin 行和与子集 Schur 优超可定位谱。Cauchy–Binet 公式把 Gram 矩阵 $J^T J$ 的 $k$ 阶主子式写成 $J$ 的 $k$ 阶子式的平方和，故实对称矩阵特征值的第 $k$ 个初等对称多项式等于 $k$ 阶主子式之和。Lieb 幂凹性与 Ando 联合凸性表明：当 $p, q >= 0$ 且 $p + q <= 1$ 时，$(X, Y) mapsto op("Re") op("tr")(X^p K^* Y^q K)$ 在正定矩阵上联合凹，在 Ando 区域上联合凸。

加边矩阵的特征对满足长期方程，节点权重有显式乘积公式；给定子矩阵的单谱与严格交错的目标谱，可构造实现该谱的加边矩阵。标量块加边矩阵的正定性与行列式都化为一个二次式，相应矩阵束的广义谱半径界可达。形变族 $Phi(t)$ 满足 $Phi(0) = I$、$Phi'(0) = D$ 时，右 Cauchy–Green 张量在 $0$ 处的导数为 $D + D^T$，短时 FTLE 的正向极限为 $frac(1, 2)(D + D^T)$ 的最大特征值，反向极限为其最小特征值的相反数。Sinkhorn 迭代满足 Csiszár–Tusnády 五点性质并以 $O(1/ell)$ 的速率收敛；平衡 Procrustes 分解给出 Frobenius 最优的低秩逼近与对齐界；中心 Hermite 扩张经酉变换化为实矩阵。
