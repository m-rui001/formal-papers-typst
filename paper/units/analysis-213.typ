== 矩阵的谱、几何与最佳逼近

设 $A$ 为 Hermite 矩阵，特征值为 $lambda_1, dots, lambda_n$，$f$ 为实函数。一阶差商矩阵 $Gamma(f, A)_(i j) = f lr([lambda_i, lambda_j])$ 刻画了谱函数 $A -> f(A)$ 的导数：若 $A = U "diag"(lambda) U^*$，则 $D f(A)(H) = U (Gamma(f, A) dot.o (U^* H U)) U^*$，其中 $dot.o$ 为 Schur 乘积。迹谱函数 $Phi_f(A) = op("tr")(f(A))$ 的梯度为 $H -> op("tr")(f'(A) H)$，二阶导数由对 $f'$ 的同一公式给出；当 $f'$ 在包含谱的凸集上为凸函数时，$Gamma(f, A)_(i j) <= (f'(lambda_i) + f'(lambda_j)) / 2$。对长方矩阵 $X$，Hermite 块扩张 $S(X) = mat(delim: "(", 0, X; X^*, 0)$ 保持 Euclid 谱范数；若 $f$ 为偶函数且 $f(0) = 0$，则 $op("tr")(f(S(X))) = 2 sum_i f(sigma_i(X))$，特别地核范数加倍。

借助连续函数演算，在特征值 $x$ 处取 $x^(-1)$（在 $0$ 处取 $0$）可定义 Hermite 矩阵的谱伪逆 $A^+$。它满足四个 Penrose 方程并由之唯一刻画，保持 Hermite 性与正半定性，且 $(A^+)^+ = A$。投影 $A A^+$ 是到 $A$ 的值域的正交投影，幂等且算子范数不超过 $1$。Albert 广义 Schur 补定理断言：分块矩阵 $mat(delim: "(", A, B; B^*, D)$ 半正定，当且仅当 $A$ 半正定、$B (1 - A A^+) = 0$ 且 $A - B A^+ B^*$ 半正定。

#theorem[谱块 Gershgorin 定位][设 $B = (B_(i j))$ 为分块方阵，$mu$ 为其特征值。则存在指标 $i$，使 $B_(i i) - mu$ 不可逆，或 $1 <= sum_(j != i) norm((B_(i i) - mu)^(-1) B_(i j))$。特别地，若每个 $B_(i i)$ 可逆且 $sum_(j != i) norm(B_(i i)^(-1) B_(i j)) < 1$，则 $B$ 可逆。]

#proof[将特征向量按块分解并估计各块方程；可逆性结论是 $mu = 0$ 情形的逆否命题。]

记 $sqrt(A)$ 为正半定矩阵的主平方根。

#theorem[平方根的 Hölder 扰动估计][对任意正半定矩阵 $S, T$，有 $norm(sqrt(S) - sqrt(T)) <= sqrt(norm(S - T))$，常数 $1$ 不可改进。]

#proof[由正锥上平方根的算子单调性与块矩阵表示，把差分解为可交换部分与交换子部分分别估计。]

即使秩退化，平方根仍保持 Lipschitz 正则性：若矩阵场 $A(x)$ 二阶连续可微、处处半正定且二阶导数一致有界，则 $x -> sqrt(A(x))$ 为 Lipschitz 映射；仅有一阶连续可微性则不够。对长方矩阵，Gram 矩阵的平方根满足 $norm(sqrt(A A^*) - sqrt(B B^*)) <= sqrt(norm(A - B) (norm(A - B) + 2 norm(B)))$。

记 $d(A, "SO"(n)) = op("inf")_(R in "SO"(n)) norm(A - R)$，范数取 Frobenius 范数。特殊正交群紧，故下确界可达；该距离在左乘特殊正交矩阵与转置下不变，且为零当且仅当 $A in "SO"(n)$。

#theorem[平面矩阵到特殊正交群的距离][对任意 $2 times 2$ 实矩阵 $A$，有 $d(A, "SO"(2))^2 = norm(A)^2 + 2 - 2 sqrt(norm(A)^2 + 2 op("det") A)$。若 $op("det") A >= 0$，则 $d(A, "SO"(2)) <= norm(A^T A - 1)$。]

#proof[恒等式 $norm(A)^2 + 2 op("det") A = (a_(11) + a_(22))^2 + (a_(21) - a_(12))^2$ 把极小化化为单变量三角极值问题；后一断言由 $norm(A^T A - 1)^2 = norm(A)^4 - 2 (op("det") A)^2 - 2 norm(A)^2 + 2$ 与前一公式比较得出。]

设 $v_1, v_2, v_3$ 为平面上单位正三角形的三条边向量。则 Cauchy–Green 应变 $norm(A^T A - 1)^2$ 可由三个伸长量 $norm(A v_i)^2 - 1$ 精确重构；若 $op("det") A >= 0$ 且 $abs(norm(A v_i) - 1) <= 1$，则 $d(A, "SO"(2))^2 <= 58 norm(A^T A - 1)^2$，对一般的非负误差界也有相应的定量形式。

#theorem[Kabsch–Umeyama 定理][设 $A = U Sigma V^T$ 为实矩阵 $A$ 的奇异值分解，取 $s = 1$ 若 $op("det")(U V) > 0$，否则取 $s = -1$，并令 $R_0 = U "diag"(1, dots, 1, s) V^T$。则 $R_0 in "SO"(n)$，且对一切 $R in "SO"(n)$ 有 $op("tr")(R A^T) <= op("tr")(R_0 A^T)$。]

#proof[把迹改写为 $op("tr")(R V Sigma U^T)$ 并对正交矩阵的对角元作 Abel 分部估计；行列式为 $-1$ 的正交矩阵以 $-1$ 为特征值，其迹不超过 $n - 2$，故最后一位奇异值须带符号修正。]

若 $H = sum_i w_i x_i y_i^T$ 是两族向量的加权互协方差矩阵，则以其奇异值分解代入上述定理，即得加权最小二乘 $Q -> sum_i w_i norm(x_i - Q y_i)^2$ 在 $"SO"(n)$ 上的全局极小点。

#definition[Stiefel 流形的切空间与法空间][实 Stiefel 流形为 $cal(S)(n, r) = lr(\{ Z in bb(R)^(n times r) | Z^T Z = 1 \})$。在 $Z$ 处，切空间由满足 $D^T Z + Z^T D = 0$ 的 $D$ 组成，法空间由形如 $Z S$（$S$ 对称）的矩阵组成；环境 Euclid 梯度 $G$ 对应的典范梯度为 $op("grad") f(Z) = G - Z G^T Z$。]

切空间投影有显式公式，其法向分量为 $Z$ 乘以对称矩阵，并满足勾股分解；典范梯度与该投影的范数相差不超过两倍。极分解回缩满足一阶界 $norm(P(Z + D) - Z) <= norm(D)$，QR 回缩满足二阶界 $norm(Q(Z + D) - (Z + D)) <= 2 norm(D)^2$。流形在每点法向正则，Fréchet 法锥恰为法空间；线性函数限制在流形上的临界点由典范梯度为零刻画。

#corollary[典范梯度的充分下降性][在 $Z in cal(S)(n, r)$ 处有 $norm(op("grad") f(Z))^2 <= 2 lr(chevron.l G, op("grad") f(Z) chevron.r)$。因此对具有一阶与二阶界的回缩，沿负典范梯度回缩一步所得函数值充分下降。]

其余结果可概括如下。旋转 Stroh 矩阵族的旋转声学张量在一切角度正定，当且仅当首末系数正定且二次矩阵铅笔对一切实参数正定；此时 Barnett–Lothe 积分矩阵对称正定，平均 Stroh 矩阵的平方为 $-1$ 并与原 Stroh 矩阵可交换，表面阻抗矩阵为 Hermite 且满足代数 Riccati 方程，相应二次特征值方程的解在谱实部为正的条件下唯一。若 $A = H J H^(-1)$ 且 $norm(J) <= 1 - gamma$、$norm(H) norm(H^(-1)) <= kappa$，则 $norm(A^k) <= kappa (1 - gamma)^k$，幂级数可和且等于 $(1 - A)^(-1)$。Pick 不等式给出反对称部分元素有界时特征值虚部的界，并推出反对称矩阵的谱范数界。沿单射取子矩阵不增大任何奇异值、谱范数与低秩截断残差。正半定矩阵族的迹、正则化对数行列式与秩分别给出多阵秩函数与次模函数。Kiefer–Wolfowitz 最优设计与 Batson–Spielman–Srivastava 谱稀疏化分别给出有限生成集上的最优权与稀疏近似。特殊酉群的指数映射满射，Lie–Trotter 乘积公式成立，且生成其 Lie 代数的子集的单参数子群生成整个群。
