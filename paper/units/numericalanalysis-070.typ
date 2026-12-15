== 数值线性代数中的算子、预条件与随机化方法

本节讨论有限维数值线性代数的若干主线：矩阵值算子的变分理论、低秩更新与投影、区域分解与多重网格，以及随机化方法。统一使用 Frobenius 内积 $lr(chevron.l X,Y chevron.r)_F = op("tr")(X^T Y)$ 与 Euclidean 谱范数。

#definition[多项 Sylvester 算子][
设 $A_i in M_(m m)(bb(R))$，$B_i in M_(n n)(bb(R))$。定义
$ cal(L)(X) = sum_i A_i X B_i, quad X in M_(m n)(bb(R)). $
其向量化由 Kronecker 矩阵 $K = sum_i B_i^T ⊗ A_i$ 表示：
$ op("vec")(cal(L)(X)) = K op("vec")(X). $
在 Frobenius 内积下，伴随算子为 $cal(L)^T(X)=sum_i A_i^T X B_i^T$；若所有 $A_i,B_i$ 对称，则 $cal(L)$ 自伴且 $K$ 对称。相应的二次能量泛函是
$ q_(cal(L),C)(X) = 1/2 lr(chevron.l X, cal(L) X chevron.r)_F - lr(chevron.l X, C chevron.r)_F. $
]

#theorem[Fredholm 择一与变分刻画][
有限矩阵算子 $cal(L)$ 满足通常的 Fredholm 五等价。若 $cal(L)$ 自伴且严格正，即 $X != 0$ 时 $lr(chevron.l X, cal(L)X chevron.r)_F > 0$，则 $K$ 正定，方程 $cal(L)(X)=C$ 对每个 $C$ 唯一可解。若所有 $A_i,B_i$ 对称半正定且至少一对正定，则严格正性成立。对任意子空间 $W$，在仿射子空间 $X+W$ 上极小化 $q_(cal(L),C)$、Galerkin 正交条件 $lr(chevron.l C-cal(L)Z, w chevron.r)_F=0$（$w in W$）、以及极小化能量范数和能量二次型三者等价，并满足勾股能量恒等式。
]

#proof[
严格正性推出 $cal(L)$ 单射，有限维线性算子单射即满射，故唯一可解。若 $cal(L)$ 还保持对称性，则由 $C=C^T$ 得 $cal(L)(X-X^T)=0$，单射性给出 $X=X^T$。变分部分只需把 $q_(cal(L),C)(Z)$ 在 $X+W$ 上展开，剩余项正是能量二次型与正交残差之和。
]

#theorem[低秩更新与 Woodbury 公式][
设 $D in M_(n n)(bb(R))$、$C in M_(k k)(bb(R))$ 均正定，$V in M_(n k)(bb(R))$。则 $D+V C^{-1}V^T$ 正定，且
$ (D+V C^{-1}V^T)^{-1} = D^{-1} - D^{-1}V (C+V^T D^{-1}V)^{-1} V^T D^{-1}. $
取 $C=1$ 得单位容量版本。若 $P=D+VV^T$，$H=P+R$ 且 $R$ 半正定，则 $P^{-1/2}H P^{-1/2}=1+P^{-1/2}R P^{-1/2}$ 不小于 $1$，其谱条件数由低秩项和残差控制。对任意矩阵 $A$，正交范围投影为 $P_A=AA^+$；有 $P_(A B) <= P_A$（Loewner 序），且当 $B$ 满行秩时 $P_(A B)=P_A$。
]

#proof[
正定性来自 $x^T(D+V C^{-1}V^T)x=x^T D x+(V^T x)^T C^{-1}(V^T x)$。逆公式可直接相乘验证，关键是合并 $C^{-1}$ 与 $C+V^T D^{-1}V$ 两项；取 $C=1$ 即得简化形式。
]

#theorem[数值秩与最优低秩逼近][
矩阵 $A$ 的数值 $ε$-秩定义为
$ op("rank")_ε(A) = inf lr(\{ k in bb(N) | exists Q, op("rank")(Q) <= k, norm(A-Q) <= ε \}). $
当 $ε >= 0$ 时，Mirsky–Eckart–Young 定理表明它恰为 $A$ 的奇异值中严格大于 $ε$ 的个数；$ε=0$ 时等于代数秩，并随 $ε$ 单调不增。对双边低秩族 $Z B Z^H$，Frobenius 最优核为
$ B_("opt") = (Z^H Z)^+ (Z^H P Z) (Z^H Z)^+, $
对应近似为 $P_Z P P_Z$，其中 $P_Z=ZZ^+$；残差 $P-Z B_("opt")Z^H$ 与所有 $Z B Z^H$ Frobenius 正交，从而有勾股恒等式并达到全局最优。
]

#theorem[Schwarz 预条件与多重网格收缩][
受限加性 Schwarz 预条件取
$ B^{-1} = sum_s R_s^T D_s A_s^{-1} R_s. $
若权重满足离散单位分解 $sum_s R_s^T D_s R_s=1$，则在单位局部算子、对角解耦及非重叠分块等情形预条件精确；右预条件 GMRES 的最小化量仍是未预条件真残差 $norm(f-A u)_2$。两网格粗网格校正为 $C=P(P^H A P)^{-1}P^H$，误差传播 $E_c=1-P(P^H A P)^{-1}P^H A$ 消去粗空间、为幂等投影，并使 $A$-能量满足勾股分解与不增性。加入 $ν$ 步前后平滑得到 $E_("TG")(ν)=S_("post")^ν E_c S_("pre")^ν$；当 $A$ 对称且前后平滑满足 $A$-伴随关系时它 $A$-自伴并给出能量收缩。几何粗化下总自由度不超过 $C_m/(C_m-1)n_0$，故 V-循环工作量为 $O(n_0)$。最优 AMG 中，归一化铅笔 $M^{-1/2}A M^{-1/2}$ 的广义特征值控制两网格因子，最优插值取前若干个广义特征向量。
]

#theorem[随机化范围查找、杠杆得分与 Kaczmarz][
设 $Ω$ 为 $n times (k+p)$ 标准高斯矩阵，$P_(A Ω)$ 为 $A Ω$ 列空间的正交投影。Halko–Martinsson–Tropp 范围查找的 Frobenius 误差以最优秩 $k$ 截断误差的倍数控制，失败概率不超过 $t^{-p}+e^{-s^2}$。杠杆得分 $ℓ_i(A)="Re"((A(A^H A)^+ A^H)_(i i))$ 满足 $0<=ℓ_i<=1$ 且 $sum_i ℓ_i=op("rank")(A)$；按 $ℓ_i/op("rank")(A)$ 抽行得到的草图最小二乘具有 Frobenius 近似保证。随机 Kaczmarz 按行范数平方概率选行，在相容系统中期望平方误差按因子 $1-σ_("min")(A)^2/norm(A)_F^2$ 收缩；含噪情形有有限时域误差界，平均块版本在块谱范数控制下同样收敛。
]
