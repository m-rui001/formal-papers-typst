== 白化变换与主成分压缩的最优性

设 $Sigma in bb(R)^(d times d)$ 为实对称正定协方差矩阵。记 $V = op("diag")(Sigma_11, dots, Sigma_(d d))$ 为方差对角矩阵，$V^(1/2)$ 为逐元取平方根得到的标准差对角矩阵。由连续函数演算可取 $Sigma$ 的对称半正定平方根 $Sigma^(1/2)$，并记 $Sigma^(-1/2) = (Sigma^(1/2))^(-1)$。方差与相关的分解由相关矩阵 $P = V^(-1/2) Sigma V^(-1/2)$ 给出，其对角元全为 $1$。在 $2 times 2$ 的情形可以显式写出满足以及不满足下述白化条件的矩阵，故这些概念均非空。

#definition[白化矩阵与交叉矩阵][若方阵 $W$ 满足 $W Sigma W^T = I$，则称 $W$ 为 $Sigma$ 的白化矩阵，亦称球化矩阵。对白化矩阵 $W$，称 $Phi = W Sigma$ 为白化变量 $z = W x$ 与原变量 $x$ 的交叉协方差矩阵，称 $Psi = W Sigma V^(-1/2)$ 为相应的交叉相关矩阵。]

白化矩阵一般不唯一。若 $W$ 白化 $Sigma$，则 $Q_1 = W Sigma^(1/2)$ 与 $Q_2 = W V^(1/2) P^(1/2)$ 都是正交矩阵；反之，任一正交矩阵 $Q_1$ 都给出白化矩阵 $Q_1 Sigma^(-1/2)$，故全体白化矩阵构成正交群作用下的一个轨道。两种标架由正交矩阵 $A = P^(-1/2) V^(-1/2) Sigma^(1/2) = P^(1/2) V^(1/2) Sigma^(-1/2)$ 相联系，满足 $Q_1 = Q_2 A$；正交旋转不改变奇异值因子。

#theorem[正定白化矩阵的唯一性][在 $Sigma$ 的全体白化矩阵中，$W$ 正定当且仅当 $W = Sigma^(-1/2)$；交叉相关矩阵 $Psi$ 正定当且仅当 $W = P^(-1/2) V^(-1/2)$。]

#proof[由 $W Sigma W^T = I$ 及 $W$ 的对称正定性得 $W^2 = Sigma^(-1)$，故 $W = Sigma^(-1/2)$。另一方面 $Psi = Q_2 P^(1/2)$，故 $Psi$ 正定当且仅当 $Q_2 = I$。]

#definition[五种规范白化过程][ZCA–Mahalanobis 白化取 $W^("ZCA") = Sigma^(-1/2)$。设 $Sigma = U Lambda U^T$ 为按特征值降序排列的正交特征分解，其中 $Lambda = op("diag")(lambda_1, dots, lambda_d)$，则 PCA 白化取 $W^("PCA") = Lambda^(-1/2) U^T$。Cholesky 白化取精度矩阵的唯一分解 $L L^T = Sigma^(-1)$，其中 $L$ 为对角元为正的下三角矩阵，并令 $W^("Chol") = L^T$。在相关标架上，ZCA-cor 白化取 $W^("ZCA-cor") = P^(-1/2) V^(-1/2)$；若 $P = G Theta G^T$ 为降序正交特征分解，则 PCA-cor 白化取 $W^("PCA-cor") = Theta^(-1/2) G^T V^(-1/2)$。]

这些过程由正交因子相互转换，例如 $W^("ZCA") = U W^("PCA")$。以 ZCA 白化为例，交叉协方差与交叉相关分别为 $Phi = Sigma^(1/2)$ 与 $Psi = Sigma^(1/2) V^(-1/2)$，而 PCA 白化的交叉协方差为 $Lambda^(1/2) U^T$；这些恒等式把各过程的正交因子直接读出。为比较它们，对正交矩阵 $Q_1$ 令 $h_1(Q_1) = op("diag")(Q_1 Sigma Q_1^T)$，即交叉协方差的逐行平方和；在相关标架上对正交矩阵 $Q_2$ 令 $h_2(Q_2) = op("diag")(Q_2 P Q_2^T)$。

#theorem[前缀和优超不等式][设 $Sigma = U Lambda U^T$ 为降序正交特征分解，$lambda_1 >= dots >= lambda_d$。则对任意正交矩阵 $Q_1$ 与任意 $k <= d$，有
$ sum_(i=1)^k h_1(Q_1)_i <= sum_(i=1)^k lambda_i . $
]

#proof[把 $Q_1$ 换成 $Q_1 U$，只需对 $Lambda$ 证明该不等式；这正是 Ky Fan 极大原理在特征值上的表述。]

#theorem[PCA 白化的压缩最优性][设 $Sigma$ 正定并具有降序正交特征分解 $Sigma = U Lambda U^T$。则 PCA 白化给出的压缩向量恰为 $(lambda_1, dots, lambda_d)$，单调递减，并在前缀和意义下优于任意其他白化矩阵。若 $P = G Theta G^T$ 为相关矩阵的降序正交特征分解，则 PCA-cor 白化给出压缩向量 $(theta_1, dots, theta_d)$，并在尺度不变的意义下达到同样的最优性。]

#proof[在上述不等式中取 $Q_1$ 为 PCA 白化的正交因子即得等号，相关情形把 $Sigma$ 换成 $P$ 后逐字重复。同一矩阵的两个降序正交特征分解给出相同的特征值向量；特征值严格递减时，等号条件迫使各行落在相应的特征方向上，因而只差符号。]

#corollary[压缩向量的唯一性][若 $lambda_1 > dots > lambda_d$，则正交矩阵 $Q_1$ 满足 $h_1(Q_1) = lambda$（等价地，达到全部前缀和等号）当且仅当 $Q_1 = op("diag")(s) U^T$，其中每个 $s_i in {1, -1}$。相关标架上的相应结论对 $Q_2$ 与 $G$ 同样成立。]
