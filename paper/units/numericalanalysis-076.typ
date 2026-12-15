== Krylov 子空间方法：重启、加权与谱终止

#definition[Krylov 子空间][[
设 $A in M_(I times I)(bb(K))$，$b,x_0 in bb(K)^I$，$r_0=b-A x_0$。记
$ cal(K)_k(A,v)=op("span") lr(\{v, A v, ..., A^(k-1) v\}) $
并记 $cal(K)_A(v)=union.big_(k>=0) cal(K)_k(A,v)$，分解指数 $m(A,v)=op("dim") cal(K)_A(v)$。标准 GMRES 的第 $k$ 步在 $x_0+cal(K)_k(A,r_0)$ 中最小化 $norm(b-A x)$。
]]

GMRES 及其重启变体都围绕同一仿射 Krylov 空间上的最小残差条件展开。

#theorem[重启 GMRES][[
定义 $m$ 步重启 GMRES：每完成 $m$ 步便以当前迭代为初值重新启动。第一次重启前它与完整 GMRES 一致；每个周期内是相应子问题的 GMRES。任一满足相同极小残差条件的序列有相同残差范数。若完整 GMRES 有统一因子 $rho$，则重启序列按周期以 $rho$ 给出几何界，逐步也有相应界，且 $m>=1$ 时残差范数不增。若 $A$ 可逆且 $op("deg") μ_A <= k$，则第 $k$ 步残差为零；又因 $op("deg") μ_A <= op("rank")(A-I)+1$，低秩扰动 $A-I$ 在 $op("rank")(A-I)+1$ 步内精确终止。若
$ nu norm(v)^2 <= "Re" lr(chevron.l v, A v chevron.r)_bb(C) $
对某个 $nu>0$ 成立，Elman 收缩给出因子 $sqrt(1-nu^2/norm(A)^2)$；实矩阵的对称部分 $H=(A+A^T)/2$ 正定时，由 Rayleigh 下界得到相应界。若 $norm(A-I)<=delta<1$，则因子为 $2sqrt(delta)/(1+delta)<1$。
]]

当残差度量改为由正定矩阵诱导的内积，并允许变预条件时，得到如下更一般的框架。

#theorem[加权与预条件最小残差][[
对 $M>0$，定义 $M$-内积 $lr(chevron.l u, v chevron.r)_M=lr(chevron.l u, M v chevron.r)$。加权 GMRES 的第 $k$ 步迭代在 $x_0+cal(K)_k(A,b-A x_0)$ 中最小化 $norm(b-A x)_M$，其残差满足 Galerkin 正交性
$ lr(chevron.l y, b-A x_k chevron.r)_M=0 $
对一切 $y in A cal(K)_k(A,r_0)$ 成立，且残差范数随 $k$ 单调不增。记 $m=op("dim") cal(K)_A(b)$，则存在 $M$-正交嵌套残差基 $w_0,...,w_(m-1)$，并有尾和公式
$ norm(b-A x_k)_M^2 = sum_(j=op("min")(k,m))^(m-1) abs(lr(chevron.l w_j, b chevron.r)_M)^2 . $
在预条件 GCR 分解 $A Z=C Γ$（$C^T C=I_m$，$Γ$ 上三角且对角为正）下，经济迭代 $u_m=u_0+Z Γ^(-1) C^T r_0$ 是 $u_0+op("range")(Z)$ 中的最小残差解，且 $C^T(b-A u_m)=0$；其残差消失当且仅当 $r_0 in op("range")(A Z)$。
]]

最小残差框架在奇异二次型和最小二乘中表现为可解性二分与伪逆终止。

#theorem[奇异二次型、LSQR 与谱终止][[
设 $H=H^T>=0$，$C(y)=g^T y+1/2 y^T H y$。若 $g in op("range")(H)$，则 $C$ 有全局极小值，极小点集为 $y_*+op("ker")(H)$；CG 从零开始保持在 $op("range")(H)$ 内，并在至多 $op("rank")(H)$ 步达到零残差，此时给出最小欧氏范数极小点。若 $g in.not op("range")(H)$，存在 $d in op("ker")(H)$ 使 $g^T d<0$，故 $C$ 无下界，CG 在至多 $op("rank")(H)$ 步出现 $p_k^T H p_k=0$ 的崩溃。对算子 $T:X->Y$ 与 $b in Y$，Golub–Kahan 双对角化产生的投影最小二乘近似与 Paige–Saunders LSQR 迭代一致，并在终止步等于 $T$ 的 Moore–Penrose 伪逆作用于 $b$ 的解。]

谱方面，Hermitian 矩阵的极小多项式次数等于不同特征值个数；对实对称 $A$，分解指数 $m(A,v)$ 等于 $v$ 的活跃特征值个数，且 Krylov Gram 矩阵
$ G_k(A,v)_(i j)=lr(chevron.l A^i v, A^j v chevron.r) $
正定当且仅当 $k<=m(A,v)$。因此 CG 在至多不同特征值个数步精确终止；若 $p(A)v=0$ 且 $p(0)!=0$，则至多 $op("deg") p$ 步终止。对 $P>0$，左预条件 $P^(-1)A$ 与分裂预条件 $P^(-1/2) A P^(-1/2)$ 相似，故有相同特征多项式与谱；PCG 等价于最小化 $A$-能量误差，并在 $P^(-1)A$ 的极小多项式次数步或 $P^(-1/2) A P^(-1/2)$ 的不同特征值个数步终止。若 $op("rank")(A-P)+1<=k$，则 PCG 第 $k$ 步精确。
]

对称情形下，三项递推与平移 Krylov 子空间给出更结构化的描述。

#theorem[对称 Lanczos 与范围限制][[
对称矩阵 $A$ 的 Lanczos 三项递推生成 Krylov 正交基 $V_k$，满足 $A V_k=V_(k+1) T_k$，其中 $T_k$ 为矩形三对角矩阵。Lanczos 阶 $ell$ 是最小使 $beta_ell=0$ 的正整数；在阶以下 $V_k$ 有正交列且 $op("range")(V_k)=cal(K)_k(A,b)$，在阶 $ell$ 有 $A V_ell=V_ell T_ell$ 且 $cal(K)_ell(A,b)=cal(K)_A(b)$。Choi–Paige–Saunders 判据说明 $T_ell$ 可逆当且仅当 $b in op("range")(A)$。]

对一般自同态 $f$，平移 Krylov 子空间满足
$ f^ell(cal(K)_m(f,v)) = cal(K)_m(f, f^ell(v)) subset.eq cal(K)_(m+ell)(f,v) . $
矩形 Arnoldi 与双 Lanczos 分解可限制到前缀，并可用逐次薄 QR 平移；由此范围限制 GMRES 与 QMR 的残差范数分别约化为上梯形最小二乘问题。TSVD 的平方误差分解为反演噪声与截断偏差，Morozov 偏差原则则控制精确数据残差。
]
