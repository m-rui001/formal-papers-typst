== 三阶张量的乘积、Stein 方程与对称 Gauss–Seidel 迭代

设 $p,m,n$ 为正整数，三阶实张量由其正面切片 $X_k$（$k=0,dots.h,p-1$）给出。

#definition[张量积、转置与傅里叶变换][
对 $X=(X_k)$ 与 $Y=(Y_k)$，定义 T-乘积
$ (X ast Y)_k = sum_(j=0)^(p-1) X_(k-j) Y_j, $
其中下标模 $p$。令 $I_(m,p)$ 的第 $0$ 个切片为单位矩阵 $I_m$，其余切片为零；令 $(X^T)_k = X_(-k)^T$。若 $X^T=X$，称 $X$ 为 t-对称；若 $Q^T ast Q=Q ast Q^T=I$，称 $Q$ 为 t-正交。存在 $Y$ 使 $X ast Y=Y ast X=I$ 时记 $X^{-1}=Y$。管状傅里叶变换定义为
$ hat(X)_xi = sum_(k=0)^(p-1) e^(-(2 pi i xi k) / p) X_k, $
逆变换由逐频率平均给出。实张量的傅里叶谱满足共轭对称 $hat(X)_(-xi)=overline(hat(X)_xi)$。若每个正面切片均为对角矩阵，则称该张量为 f-对角。另记实 Frobenius 内积
$ chevron.l X, Y chevron.r_F = sum_(k,i,j) X_k i j Y_k i j. $
]

#theorem[傅里叶对角化与张量分解][
T-乘积在傅里叶域逐切片相乘：
$ hat(X ast Y)_xi = hat(X)_xi hat(Y)_xi, $
且 Frobenius 范数满足 Parseval 恒等式。由此，t-对称、t-正交与 f-对角分别等价于每个傅里叶切片为埃尔米特、酉与对角矩阵。每个实张量均有 T-QR 分解 $X=Q ast R$，其中 $Q$ 为 t-正交而 $R$ 的各切片为上梯形；当 $n <= m$ 时有薄分解 $X=Q_1 ast R_1$，$Q_1^T ast Q_1=I_(n,p)$，且当傅里叶对角元严格为正时分解唯一。每个 t-对称张量有对称特征分解 $X=V ast D ast V^T$，其中 $V$ 为 t-正交，$D$ 为 f-对角且傅里叶特征值非增。每个实张量均有 T-SVD $X=U ast S ast V^T$，其管秩等于所有傅里叶切片矩阵秩的最大值；截断到管秩 $R$ 的 T-SVD 是所有管秩不超过 $R$ 的张量中 Frobenius 误差最小者。此外，张量 t-正半定当且仅当所有傅里叶切片半正定，正定情形同理，其谱平方根由逐切片平方根合并得到。
]

#proof[
关键想法是沿模 $3$ 作离散傅里叶变换。由上述乘积公式，T-乘积化为每个频率处矩阵的通常乘积，转置化为共轭转置，而实性使共轭频率成对出现。于是逐频率应用矩阵 QR 分解、埃尔米特谱分解和奇异值分解，再由逆变换合并，并利用共轭对称性得到实分解。最后，截断误差恰为被舍去的傅里叶奇异值平方和，故最优性归结为矩阵的 Eckart–Young 定理。
]

#theorem[张量伪逆与低秩恢复][
复张量的 Moore–Penrose 伪逆 $X^dagger$ 由逆傅里叶变换逐频率取矩阵伪逆得到，它唯一满足四条彭罗斯方程，并与共轭转置交换；实张量情形的伪逆仍为实张量。满列秩时
$ X^dagger = (X^T ast X)^(-1) ast X^T, $
满行秩时 $X^dagger = X^T ast (X ast X^T)^(-1)$。张量 $X^dagger B$ 是 Frobenius 最小二乘的最小范数解。若交子张量 $W$ 的每个傅里叶切片均与 $X$ 同秩，则张量 CUR 骨架满足 $C ast W^dagger ast R=X$，从而精确恢复原张量。
]

#theorem[矩形 Stein 方程][
列堆叠向量化把 $X-A X B=C$ 化为乘以 $I-B^T times.o A$ 的线性方程，把移位方程 $A X B+d X=C$ 化为乘以 $B^T times.o A+d I$ 的线性方程。设 $A,B$ 为实正半定矩阵且 $d>0$，则移位 Stein 方程对任意 $C$ 唯一可解，其谱条件数为
$ (lambda_("max")(B) lambda_("max")(A)+d)/(lambda_("min")(B) lambda_("min")(A)+d). $
若 $A,B$ 为 Schur 稳定矩阵，则 $X-A X B=C$ 的唯一解为 $sum_(j=0)^infinity A^j C B^j$，由 $X_0=C$、$X_(k+1)=A X_k B+C$ 给出的 Smith 迭代收敛，而平方加倍迭代每步把部分和的项数加倍。Cayley 变换把连续时间 Sylvester 方程等价地化为此类 Stein 方程；当 $A,B$ 正定且移位参数为正时，所得 Cayley 矩阵均 Schur 稳定。
]

#theorem[对称 Gauss–Seidel 迭代][
线性定常迭代对所有初值收敛，当且仅当迭代矩阵的谱半径小于 $1$。令 $A=D-L-U$ 分别为对角、严格下三角与严格上三角部分，并记
$ G_f=(D-L)^(-1)U, quad G_b=(D-U)^(-1)L, quad G_s=G_b G_f. $
对角元均非零时，$G_s=(D-U)^(-1)L(D-L)^(-1)U$；令 $M=(D-L)D^(-1)(D-U)$、$N=L D^(-1)U$，则 $A=M-N$，其分裂迭代矩阵正是 $G_s$。逐分量正向扫描与反向扫描的复合给出同一步更新。转置对偶给出
$ chi_(G_b(A^T))=chi_(G_f(A)), quad chi_(G_s(A^T))=chi_(G_s(A)). $
严格行对角占优时，$norm(G_b)_infinity <= norm(J)_infinity < 1$ 且 $norm(G_s)_infinity <= norm(G_f)_infinity$，故各类迭代全局收敛；严格列对角占优通过转置对偶保证反向迭代收敛。若 $A$ 为埃尔米特正定矩阵，则 $(M,N)$ 是 $P$-正则分裂，因而 $rho(G_s)<1$。在二维情形，$G_s$ 与 $G_f$ 的特征多项式相同。
]
