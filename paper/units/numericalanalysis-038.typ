== 稀疏矩阵、矩阵函数与随机嵌入

设指标集有限，标量域为实数域或复数域。对矩阵 $A$，其支撑模式为 $"supp"(A)=lr(\{(i,j) | A_(i j)!=0\})$，非零元个数记为 $"nnz"(A)$。给定 $S subset.eq I times J$，定义标准稀疏子空间与坐标投影
$ V_S = lr(\{ A | (i,j) in.not S => A_(i j)=0 \}), quad (P_S A)_(i j) = cases(A_(i j) & (i,j) in S, 0 & "否则"). $
#definition[稀疏模式与坐标投影][
上述 $V_S$ 与 $P_S$ 分别称为由 $S$ 定义的标准稀疏子空间和坐标投影。
]

对角、上三角、块三角模式均为其特例。$V_S$ 随 $S$ 单调，由 $S$ 中位置对应的标准矩阵单位张成，维数为 $abs(S)$；当 $S$ 包含对角模式时，单位矩阵属于 $V_S$。坐标投影是 Frobenius 内积下的正交投影，满足勾股恒等式与最佳逼近
$ norm(A-V)_F^2 = norm((I-P_S)A)_F^2 + norm(P_S A-V)_F^2, quad V in V_S. $
此外，Frobenius 范数与谱范数下的残差夹逼可由
$ norm(A W-V)_F <= norm(A W V^(-1)-I)_F norm(V)_F $
及其反向估计得到。令 $"walk"(S,0)$ 为对角模式，递推地用 $S$ 的边连接 $"walk"(S,k)$，则任意半环上 $(T^p)$ 的支撑包含于 $"walk"("supp"(T),p)$；当 $T$ 逐元非负时取等号。

#theorem[截断 Neumann 级数与向量丢弃][
设 $N_k(S)=sum_(ell=0)^k S^ell$。恒有 $(I-S)N_k(S)=I-S^(k+1)$；若 $S$ 的谱范数小于 $1$，则 $I-S$ 可逆，且
$ norm((I-S)^(-1)-N_k(S)) <= frac(norm(S)^(k+1), 1-norm(S)). $
对向量先用相对阈值 $tau$ 丢弃小幅坐标，再保留绝对值最大的至多 $p$ 个坐标，所得向量 $D_(tau,p)(v)$ 不增大范数，至多有 $p$ 个非零分量，并满足
$ norm(v-D_(tau,p)(v)) <= sqrt(n) tau norm(v). $
]

对于非零半正定矩阵 $A$，取 $Y_0=frac(A, norm(A)_F)$、$Z_0=I$，并令
$ (Y_(k+1), Z_(k+1)) = lr( (1/2)Y_k(3I-Z_k Y_k), (1/2)(3I-Z_k Y_k)Z_k ). $
#definition[耦合 Newton--Schulz 迭代][
缩放近似 $X_k=sqrt(norm(A)_F) Y_k$ 称为 $A$ 的第 $k$ 步耦合 Newton--Schulz 平方根近似。
]

#theorem[平方根收敛界][
对任意非零半正定 $A$，存在 $C>0$ 与 $0<=q<1$ 使
$ norm(X_k-A^(frac(1,2)))_2 <= C q^(2^k) $
（Frobenius 范数同理），故 $X_k$ 二次收敛到主平方根；$A=0$ 时所有迭代均为零。迭代与酉共轭相容，并在 $A$ 的特征基上化为标量迭代，这正是双指数误差界的来源。
]

任一实或复矩形矩阵均有满酉奇异值分解，其奇异值向量与对应线性算子的奇异值一致；取前 $"rank"(A)$ 个分量即得约化酉分解，其左、右奇异向量分别张成列空间与行空间。同样，秩为 $k$ 的矩阵具有列主元 QR 分解 $A=Q R P^H$，其中 $Q$ 为酉矩阵，$R$ 为上梯形秩揭示矩阵；截取前 $k$ 列得到瘦形式 $A=Q_1 R_1 P^H$。主元置换不可省略：存在矩阵使无主元分解的首个对角元恒为零。

记秩相对条件数为 $kappa_r(A)=frac(norm(A)_2, sigma_min^+(A))$。若 $0<=epsilon<1$ 且
$ (1-epsilon) norm(y) <= norm(Theta y) <= (1+epsilon) norm(y) quad (y in Y), $
则称 $Theta$ 为子空间 $Y$ 上的 $epsilon$-范数嵌入；随机矩阵分布若以至少 $1-delta$ 的概率对每个 $r$ 维子空间成立此性质，则称为 $(r,epsilon,delta)$-遗忘子空间嵌入。

#theorem[高斯遗忘嵌入与几何平衡][
设高斯矩阵 $G$ 的元素独立服从 $cal(N)(0,s^(-1))$，令 $Theta=s^(-frac(1,2))G$。若 $1<=r$、$0<epsilon<1$、$0<delta<frac(1,10)$ 且
$ s >= 96 epsilon^(-2) r op("log")(r/delta), $
则 $Theta$ 的分布是 $(r,epsilon,delta)$-遗忘子空间嵌入。另一方面，若 $B$ 的秩为 $r$ 且奇异值为 $sigma_i$，置 $g=(product_i sigma_i)^(frac(1,r))$，则
$ W = U "diag"(g/sigma_i) U^T + I_s-U U^T $
使 $W B$ 的非零奇异值全等于 $g$，从而 $kappa_r(W B)=1$。对 $epsilon$-嵌入 $Phi$，有
$ kappa_r(Phi A) <= frac(1+epsilon, 1-epsilon) kappa_r(A); $
再施以上述平衡变换，即得以至少 $1-delta$ 概率成立的两重网格谱与扰动估计。
]

最后考虑 Ruge--Stüben 能量范数。对实方阵 $A$，定义
$ chevron.l u,v chevron.r_(0,A)=sum_i A_(i i)u_i v_i, quad chevron.l u,v chevron.r_(1,A)=u^T A v, quad chevron.l u,v chevron.r_(2,A)=(A u)^T "diag"(A)^(-1)(A v). $
一维全权限制矩阵 $R_N$ 在 $2r,2r+1,2r+2$ 三列分别取值 $1,2,1$，其转置 $P_N=R_N^T$ 为延拓。

#theorem[全权插值与两重网格逼近][
$P_N$ 列满秩，且对任意 $v$，存在粗网格向量 $e_H$ 使 $v-P_N e_H$ 的能量误差由 $L_N v$ 的能量范数控制，其中 $L_N$ 是符号为 $4 sin^2(theta/2)$ 的 Toeplitz 矩阵。二维限制 $R_N times.o R_N$ 具有相应的 Kronecker 逼近；若 $A$ 的对角元为正常数并在二次型意义下控制 $c(L_N times.o I+I times.o L_N)$，则两重网格能量误差严格收缩。$N=3$ 的二维离散 Laplacian 给出具体的严格收缩见证。
]
