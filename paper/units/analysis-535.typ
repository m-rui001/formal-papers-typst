== 矩阵模、酉轨道平均与 Procrustes 问题

设 $bb(K)$ 为实数域或复数域，矩阵均为有限维，$A^H$ 表示共轭转置。等距矩阵指满足 $U^H U = 1$ 的矩阵，$cal(U)(n)$ 表示 $n$ 阶酉群。记 $norm(A)_(F)$ 为 Frobenius 范数，$norm(A)_(1)$ 为 Schatten $1$-范数，奇异值按降序排列。

#definition[右矩阵模][
对 $m times n$ 矩阵 $A$，定义其右模为
$ abs(A) = sqrt(A^H A) $，
其中平方根由正半定矩阵的连续函数演算给出。右模是正半定的 Hermitian 矩阵，满足 $abs(A)^2 = A^H A$；它对数乘正齐次，在左乘等距矩阵下不变，并逐点保持 Euclid 范数，即 $norm(abs(A) x) = norm(A x)$。因此 $A$ 与 $abs(A)$ 的奇异值完全相同。
]

#theorem[极分解与函数演算的交织][
若 $n <= m$，则 $m times n$ 矩阵 $A$ 可分解为 $A = U abs(A)$，其中 $U$ 为等距矩阵；$A$ 为方阵时可取 $U in cal(U)(n)$。同一 $U$ 还给出 Gram 共轭
$ A A^H = U (A^H A) U^H $。
若 $B$ 为 Hermitian 矩阵，$U$ 等距且 $f(0) = 0$，则 $f(U B U^H) = U f(B) U^H$，正半定矩阵的正实幂满足同样的交织关系。
]

#proof[
在 $abs(A)$ 的值域上令 $U(abs(A) x) = A x$；由 $norm(abs(A) x) = norm(A x)$ 知其良定义且为等距，延拓到全空间即得所需分解。函数演算的交织则由谱分解及 $f(0) = 0$ 时在核上的消失得到。
]

等距共轭保持迹、正实幂的迹与 Schatten 范数，块对角矩阵的正实幂与迹也逐块分解。分块正半定矩阵可分解为各对角块的等距嵌入之和。

#theorem[块等距分解与酉轨道平均][
设 $M = (B_(i j))$ 为分块正半定矩阵，则存在等距矩阵 $U_i$ 使
$ M = sum_(i=1)^r U_i B_(i i) U_i^H $。
对 $2 times 2$ 分块，存在酉矩阵 $U, V$ 使
$ M = U mat(A, 0; 0, 0) U^H + V mat(0, 0; 0, B) V^H $。
若 Hermitian 矩阵 $A$ 的特征值被 Hermitian 矩阵 $B$ 的特征值优超，则存在酉矩阵 $U_1, ..., U_n$ 使
$ A = (1/n) sum_(i=1)^n U_i B U_i^H $。
]

取 $r$ 次单位根 $omega = e^(2 pi upright("i") / r)$，并令酉矩阵 $Omega_j$ 在第 $k$ 块上乘以 $omega^(j k)$，则 $(1/r) sum_(j=0)^(r-1) Omega_j M Omega_j^H$ 恰为 $M$ 的块对角部分。特征值的逐项序可提升为酉轨道上的 Loewner 序：若 Hermitian 矩阵 $A, B$ 的特征值满足 $lambda_k(A) <= lambda_k(B)$，则存在酉矩阵 $U$ 使 $A <= U B U^H$；单调函数作用于特征值时保持或反转这一排序。

#theorem[酉轨道的凸凹不等式][
设 $X_1, ..., X_r$ 为正半定矩阵。若 $g$ 是 $[0, infinity)$ 上的凸函数，$g(0) <= 0$，且单调，则存在酉矩阵 $U_i$ 使
$ sum_(i=1)^r U_i g(X_i) U_i^H <= g(sum_(i=1)^r X_i) $。
若 $phi$ 是 $[0, infinity)$ 上的非负凹函数，则存在酉矩阵 $V_i$ 使
$ phi(sum_(i=1)^r X_i) <= sum_(i=1)^r V_i phi(X_i) V_i^H $，
其中 $phi(0) = 0$ 的情形可换成单调凹函数。
]

#theorem[迹幂不等式与 Weyl 加法界][
设 $A, B$ 为正半定矩阵，$0 < s <= 1$。则
$ (op("tr") A^s)^(1/s) + (op("tr") B^s)^(1/s) <= (op("tr") (A + B)^s)^(1/s) $，
而 $1 <= s$ 时不等号反向；此外 $A <= B$ 与 $0 < p$ 蕴含 $op("tr") A^p <= op("tr") B^p$。对任意矩阵 $A, B$ 与指标 $j, k$，
$ sigma_(j+k)(A + B) <= sigma_j(A) + sigma_k(B) $，
有限和的形式同样成立。
]

#theorem[酉 Procrustes 问题][
对 $m times k$ 矩阵 $A, B$，
$ min_(Omega in cal(U)(m)) norm(Omega A - B)_(F)^2 = norm(A)_(F)^2 + norm(B)_(F)^2 - 2 norm(B A^H)_(1) $。
若 $B A^H = U "diag"(sigma) V^H$ 是奇异值分解，则 $Omega = U V^H$ 取到该极小值；当 $B A^H$ 可逆时极小化子唯一。实矩阵情形在正交群上取极小。
]

#proof[
展开平方后交叉项为 $op("tr")((B A^H)^H Omega)$，由迹对偶不等式 $op("tr")(M^H Omega) <= norm(M)_(1)$ 及其等号条件即得结论。
]

上述极大化可延拓到收缩球：对满足 $norm(Omega) <= 1$ 的矩阵 $Omega$，有 $op("tr")(M^H Omega) <= norm(M)_(1)$，且该上界在收缩球上可以取到；可逆时取到上界的矩阵由极分解 $M = V abs(M)$ 唯一给出。右作用的 Procrustes 距离也有闭式：对 $m times r$ 矩阵 $W, V$，
$ min_(R in cal(U)(r)) norm(W - V R)_(F)^2 = norm(W)_(F)^2 + norm(V)_(F)^2 - 2 norm(V^H W)_(1) $，
且存在 $R$ 使 $R^H V^H W$ 为正半定并取到极小。由此可得 $W W^H - V V^H$ 对该距离平方的定量下界，其系数含最小奇异值 $sigma_(r-1)(V V^H)$ 与常数 $2 (sqrt(2) - 1)$。

各假设的尖锐性由低维例子给出：不定分块矩阵 $mat(1, 2; 2, 1)$ 的对角块为正却无等距分解，行数小于列数时等距极分解不存在，$s = 2$ 与 $s = 1/2$ 分别破坏两类迹幂不等式，秩一情形下 Procrustes 极小化子不唯一。
