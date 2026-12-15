== Krylov 子空间与迭代约化

#definition[Krylov 子空间与残差多项式][
设 $R$ 为交换环，$M$ 为 $R$-模，$f in "End"_R(M)$，$v in M$。对 $k >= 0$，令
$ cal(K)_k(f,v)=op("span")_R \{v, f v, dots, f^(k-1) v\}, quad cal(K)(f,v)=union.big_(k>=0) cal(K)_k(f,v). $
当 $R=K$ 为域且 $M$ 有限维时，记 $d(f,v)=op("dim")_K cal(K)(f,v)$。子空间满足 $cal(K)_(k+1)=cal(K)_k$ 当且仅当 $f(cal(K)_k) subset.eq cal(K)_k$；一经相等，所有更高阶均相同。另定义单位常数项残差多项式集
$ cal(P)_k^((1))(R)=\{p in R[X] | op("deg") p <= k,\ p(0)=1\} =\{1-X q | op("deg") q < k\}. $
]

#theorem[Arnoldi 分解与 Krylov 精确性][
设 $K$ 为域，$A$ 为 $n$ 阶方阵。$k$ 步 Arnoldi 分解指
$ A Q = Q H + h q_("next") e_(k-1)^*, quad Q^* Q=I_k, quad Q^* q_("next")=0, quad norm(q_("next")) in \{0,1\}, $
其中 $H$ 为上 Hessenberg 矩阵。此时 $Q^* A Q=H$；若 $h=0$，则 $A Q=Q H$，且对任意多项式 $p$ 有 $p(A)Q=Q p(H)$。若 $op("deg") p<k$，则
$ p(A)(Q e_0)=Q(p(H)e_0), quad Q^* p(A)(Q e_0)=p(H)e_0. $
修正 Gram--Schmidt 过程在非中断条件 $op("dim")_K cal(K)_j(A,v)=j$ 下构造出这样的分解，并使前 $j$ 个向量正交归一且张成 $cal(K)_j(A,v)$；其子对角元满足
$ cal(K)_(j+1)=cal(K)_j arrow.l.r.double h_(j,j-1)=0 arrow.l.r.double A Q_j=Q_j H_j. $
非约化上 Hessenberg 矩阵的任一非零特征向量的末坐标为非零。
]
#proof[
关键是用修正 Gram--Schmidt 逐列正交化 $A q_r$：与已有基向量的内积给出 $H$ 的第 $r$ 列，剩余向量范数给出次对角元。正交性直接给出 Galerkin 压缩 $Q^*A Q=H$，再对 $j$ 归纳得到单项式与多项式精确性。剩余向量为零等价于当前 Krylov 子空间在 $A$ 下不变，故出现上述中断判据。
]

#theorem[Krylov 方法的变分最优性][
在有限维内积空间中，GMRES 迭代 $x_k in x_0+cal(K)_k(A,b-A x_0)$ 是残差范数 $norm(b-A x)_2$ 在该仿射 Krylov 空间上的极小元，等价于在 $cal(P)_k^((1))$ 中极小化残差多项式；它至多经维数步终止。若 $A$ 为 Hermitian 正定矩阵，共轭梯度迭代唯一极小化 $A$-能量误差，残差多项式刻画给出 Chebyshev 型收敛界及 Greenbaum 相对误差界，并在至多维数步内终止。共轭残差法与 MINRES 在对称情形分别给出残差最小化表述；MINRES 对对称不定算子有两区间 Chebyshev 界；LSQR 是正规方程上的共轭梯度法。
]
#proof[
GMRES 的最优性来自正交投影：仿射 Krylov 空间残差为 $p(A)r_0$，故极小化即在单位常数项多项式中选最小者。共轭梯度法用 $A$-内积的 Galerkin 正交性，使误差与搜索子空间 $A$-正交；残差多项式则把误差写成多项式作用并化为 Chebyshev 极小化问题。有限终止由 Krylov 子空间的维数界直接得到。
]

#theorem[Lanczos 与 Golub--Kahan 约化][
若 $A$ 为 Hermitian 矩阵，其 Arnoldi 压缩矩阵 $T_k$ 为三对角矩阵，三项递推为
$ A q_r=beta_(r-1)q_(r-1)+alpha_r q_r+beta_r q_(r+1), $
并有无条件矩阵关系 $A Q_k=Q_k T_k+beta_(k-1)q_k e_(k-1)^*$。无需非中断或 Hermitian 假设，任意多项式 $p$ 若 $op("deg") p<k$，满足
$ p(A)v=norm(v) Q_k(p(T_k)e_0). $
在 Hermitian 非中断情形，三对角 Lanczos 与修正 Gram--Schmidt Arnoldi 一致，Ritz 值满足 Kaniel--Paige--Saad 的 Chebyshev 收敛界。对矩形矩阵，Golub--Kahan 下双对角化给出双对角压缩及左右 Krylov 子空间，Craig 法与 LSQR 分别以 Petrov--Galerkin 和正规方程极小化解释；分块、全局及度量版本保持相应的块双对角、Frobenius 正交与 $K$-正交 Lanczos 关系。
]
#proof[
三对角性来自 $A=A^*$ 及 Arnoldi 压缩的 Hermitian 性；将 $A q_r$ 与 $q_i$ 作内积，只有 $i=r-1,r,r+1$ 可能非零。无条件精确性只需沿三项递推展开 $A^j v$，无需正交归一假设。Ritz 收敛界通过 Hermite 插值多项式在谱区间上的 Chebyshev 估计得到。
]

#theorem[预条件、灵活与不精确 Krylov 方法][
对称预条件矩阵 $B^(frac(-1, 2)) A B^(frac(-1, 2))$ 保持正定性并与 $B^(-1) A$ 相似，Kantorovich 不等式用谱条件数控制二次型与其逆二次型的乘积。对灵活共轭梯度法，在截断窗口嵌套和相对预条件误差假设下，Notay 收敛定理给出由 $B^(frac(-1, 2)) A B^(frac(-1, 2))$ 的条件数及失真因子控制的能量误差收缩。FGMRES 以逐列变预条件基 $Z$ 构造灵活 Arnoldi 分解 $A Z=V H$，其迭代等价于 $H$ 上的最小二乘问题，且残差随内迭代及重启单调不增。对不精确 Arnoldi 分解 $A V_([m])+F=V H$，真残差可由估计残差与扰动列范数之和界定；Krylov 子空间上的 $phi$ 函数可用增广 Hessenberg 矩阵同时求值，秩一校正给出误差估计。
]
