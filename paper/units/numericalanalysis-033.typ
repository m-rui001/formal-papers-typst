== 数值线性代数中的结构化矩阵、迭代与随机正则化

求解线性方程组与最小二乘时，结构化表示、迭代分裂、随机降维与正则化是四种基本工具。下面先讨论前两者，再转向后两者。

#definition[半可分矩阵][设 $p,q in NN$。若存在 $U,V in bb(R)^{n times p}$ 与 $W,Z in bb(R)^{n times q}$，使 $A$ 等于 $U V^T$ 的上三角部分和 $W Z^T$ 的严格下三角部分之和，则称 $A$ 为 $(p,q)$-半可分。若还允许加上一个对角矩阵，则称为对角加半可分。等价地，严格上或严格下三角部分可写为秩 $s$ 的和 $sum_(r=1)^s u_(i r) v_(j r)$。]

#theorem[结构化矩阵的秩界与对角化][严格上三角半可分矩阵在弱上三角中的任一子矩阵秩不超过 $s$，而对角加半可分矩阵在严格下三角中的子矩阵秩不超过 $q$。两侧非对角秩 $s$ 的矩阵可由前缀和后缀扫描以 $cal(O)(N)$ 次运算完成矩阵向量积；二维有效卷积则等价于向量化后的双块 Toeplitz 矩阵乘法。记 $S_m$ 为 Type-I 离散正弦变换矩阵，则 $S_m^T=S_m$ 且 $S_m^2=I$；Bini–Capovani $tau$ 矩阵 $T_m(w)$ 满足 $S_m T_m(w) S_m = "diag"(lambda_0, dots, lambda_(m-1))$，其中 $lambda_i=w_0+2 sum_(k=1)^(m-1) w_k cos(frac(pi(i+1)k,m+1))$。]

#definition[矩阵分裂与松弛][设 $A=M-N$ 且 $M$ 可逆，称 $(M,N)$ 为 $A$ 的分裂，$G=M^(-1)N$ 为迭代矩阵，一步更新为 $x -> M^(-1)(N x+b)$。取 $D$ 为 $A$ 的对角部分，$L,U$ 为严格下、上三角部分的负，则 Jacobi、Gauss–Seidel 与 SOR 迭代矩阵分别为
$ D^{-1}(D-A), quad (D-L)^{-1}U, quad (D-omega L)^{-1}((1-omega)D+omega U). $
]

#theorem[迭代收敛判据][对任意初始向量与右端，平稳迭代收敛当且仅当 $rho(G)<1$；等价地，存在可逆 $S$ 使 $norm(S G S^(-1))<1$。若 $A$ 为 Hermitian 且对角元为正，则 $0<omega<2$ 时 SOR 收敛当且仅当 $A$ 正定；$omega=1$ 即得 Gauss–Seidel 的 Ostrowski–Reich 判据。若干松弛因子依次作用于 Jacobi 步得到 SRJ 循环，其迭代矩阵由放大多项式 $G_M(lambda)=product_(i=1)^M lr((1-omega_i)+omega_i lambda)$ 给出，谱为该多项式在 Jacobi 谱上的像。]

称 $Theta in bb(K)^{s times m}$ 为子空间 $Y subset.eq bb(K)^m$ 的 $epsilon$-子空间嵌入，若 $0<=epsilon<1$ 且
$ (1-epsilon)norm(y)^2 <= norm(Theta y)^2 <= (1+epsilon)norm(y)^2 $
对所有 $y in Y$ 成立。

#theorem[子空间嵌入与草图误差][若 $Theta$ 是 $Y$ 的 $epsilon$-子空间嵌入，则对所有 $y_1,y_2 in Y$，
$ abs(lr(chevron.l y_1, y_2 chevron.r) - lr(chevron.l Theta y_1, Theta y_2 chevron.r)) <= epsilon norm(y_1) norm(y_2). $
当 $Q$ 的列为 $Y$ 的标准正交基时，$Q^H Theta^H Theta Q$ 正定，且其逆的谱范数不超过 $(1-epsilon)^(-1)$，从而草图最小二乘由正规方程唯一确定。随机 CountSketch 与 $d$ 阶 TensorSketch 在相应哈希和符号独立时，分别满足二阶矩近似乘法恒等式，并在桶数足够大时以高概率给出近似矩阵乘法误差界；若 $s<m$，则不存在对全空间的子空间嵌入。]

对 $K in bb(R)^{m times n}$ 与 $L in bb(R)^{n times m}$，定义影响矩阵 $H=K L$、残差矩阵 $R=I-H$、有效残差自由度 $d=op("tr") R$，以及广义交叉验证得分
$ "GCV"(g)=frac(norm(K L g-g)^2,d^2). $
若 $Omega$ 为惩罚算子且 $alpha>0$，一般形式 Tikhonov 正则化算子取 $L=(K^T K+alpha Omega^T Omega)^(-1)K^T$。

#theorem[Tikhonov 正则化的唯一性与自由度][若 $K$ 与 $Omega$ 的联合核平凡且 $alpha>0$，则目标 $norm(K x-g)^2+alpha norm(Omega x)^2$ 有唯一极小点，由正规方程 $(K^T K+alpha Omega^T Omega)x=K^T g$ 刻画。相应影响矩阵与残差矩阵均对称半正定，有效残差自由度满足 $0<=d<=m$；当 $Omega=I$ 且观测指标非空时 $d>0$，而一般情形 $d>0$ 等价于存在某个观测方向不属于 $K(ker Omega)$。]

此外，对称约束 Frobenius 最小二乘的驻点满足 Lyapunov 方程 $S^T S B+B S^T S=2 "symm"(S^T Y)$，其最优解使残差平方和按 $A$-能量正交分解；$A$-正交的 Ritz–Galerkin 投影满足相应的能量正交性与极小性，而带岭项的正规方程在惩罚矩阵半正定时不会增大能量。稳健最小二乘中，半径 $lambda$ 的 Frobenius 扰动最坏残差为 $norm(A x-b)+lambda sqrt(norm(x)^2+1)$，故其目标凸、强制，并在 $lambda>0$ 时具有全局极小点。
