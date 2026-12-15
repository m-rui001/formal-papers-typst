== 鞍点系统的舒尔补、惯性与预条件

有限维鞍点系统由正定或半正定的主块与线性约束块组成。舒尔补消元和核空间上的强制性分别刻画其可逆性、惯性、离散下确界常数与预条件谱。

#definition[鞍点矩阵与舒尔补][
设 $A in bb(R)^(n times n)$、$B in bb(R)^(m times n)$、$S in bb(R)^(m times m)$。称 $B$ 满行秩，若线性映射 $x |-> B x$ 满射；在实数域上这等价于 $y |-> B^T y$ 单射。以
$
K(A,B,S) = mat(delim: "(", A, B^T; B, -S)
$
记稳定化对称鞍点矩阵。当 $A$ 可逆时，称
$
Sigma(B,S) = B A^{-1} B^T + S
$
为其舒尔补。$S=0$ 时得到标准 KKT 矩阵；三块双鞍点矩阵和混合鞍点矩阵可经逐层块消元化为嵌套舒尔补。
]

#theorem[舒尔补与惯性][
设 $A$ 对称正定，$S$ 对称半正定。则 $Sigma(B,S)$ 对称半正定，且 $Sigma(B,S)$ 正定当且仅当
$
"ker" B^T inter "ker" S = lr(\{0\}).
$
故 $K(A,B,S)$ 可逆当且仅当上述核交平凡，此时线性系统有唯一解。取 $S=0$，该条件恰为 $B$ 满行秩。更一般地，当 $A$ 与 $Sigma(B,S)$ 均可逆时，合同变换给出 $K$ 的惯性等于 $A$ 与 $-Sigma(B,S)$ 的惯性之和；因而若 $A$ 与 $Sigma(B,S)$ 均正定，则 $K$ 的惯性为 $(n,m,0)$。对 KKT 矩阵 $K(H,B,0)$，在 $B$ 满行秩时，其惯性为 $(n,m,0)$ 当且仅当 $H$ 在 $"ker" B without \{0\}$ 上严格正。若左上块取负，则正惯性指数为 $m$，符号差为 $m-n$。
]

#proof[
合同恒等式
$
mat(delim: "(", I, 0; -B A^{-1}, I) K(A,B,S) mat(delim: "(", I, -A^{-1}B^T; 0, I) = mat(delim: "(", A, 0; 0, -Sigma(B,S))
$
同时给出可逆性与惯性结论。对任意 $z$，
$
z^T Sigma(B,S) z = norm(A^{-(1/2)} B^T z)^2 + z^T S z.
$
右端两项非负，其和为零当且仅当 $B^T z=0$ 且 $S z=0$；因此核交平凡等价于 $Sigma(B,S)$ 正定，并进而等价于 $K(A,B,S)$ 可逆。$S=0$ 时 $Sigma(B,0)=B A^{-1}B^T$ 正定恰等价于 $B$ 满行秩。
]

当 $Q$ 正定且 $E$ 满行秩时，等式约束 KKT 矩阵可用符号对角矩阵 $op("diag")(I,-I)$ 作符号 Cholesky 分解，所得因子下三角且对角元严格正；同一分解给出投影逆块及相应 Gram 恒等式。对混合鞍点系统，若 $M$ 正定、$E$ 满行秩且堆叠矩阵 $mat(-E; N^T)$ 满行秩，则乘子舒尔补正定，系统可逆，原系统与局部约束消元所得的凝聚方程等价；子域块对角情形的乘子舒尔补按子域求和。

#theorem[加权下确界常数][
设 $C in bb(R)^(m times n)$，$T,W$ 对称。定义 $T$-加权正交补
$
V_C = lr(\{ v in bb(R)^n | C u=0 => u^T T v=0 \})
$
及离散下确界常数
$
beta(C,T,W) = inf_(mu != 0) sup_(v != 0) frac(v^T C^T mu, sqrt(v^T T v) sqrt(mu^T W mu)).
$
若 $C$ 满行秩且 $T,W$ 正定，则 $beta(C,T,W)>0$，并且
$
beta(C,T,W)^2 = lambda_"min" lr(W^{-(1/2)} C T^{-1} C^T W^{-(1/2)})
 = inf_(0 != v in V_C) frac(v^T C^T W^{-1} C v, v^T T v).
$
等价地，$beta(C,T,W)^2$ 是广义特征值问题 $(C^T W^{-1}C)v=nu T v$ 的最小正特征值，也是在 $V_C without \{0\}$ 上相应 Rayleigh 商的下确界。此外，对 $c>0$ 有伸缩律 $beta(C,T,c W)=c^{-(1/2)} beta(C,T,W)$。
]

#theorem[罚鞍点系统的参数一致稳定性][
设 $X,M$ 为实 Hilbert 空间，对称双线性形式 $a$ 在 $X$ 上半正定，且在 $"ker" b$ 上具有常数 $alpha>0$ 的强制性；$b$ 满足 LBB 下确界常数 $beta>0$。则对任意 $epsilon_"max" > 0$，存在只依赖 $alpha,beta,norm(a),epsilon_"max"$ 的常数 $C>0$，使得当 $abs(epsilon) <= epsilon_"max"$ 时，系统
$
a(x,y)+b(y,lambda)=F(y), quad b(x,mu)-epsilon^2 c(lambda,mu)=G(mu)
$
对任意连续线性泛函 $F,G$ 有唯一解 $(x,lambda)$，并满足与 $epsilon$ 无关的估计
$
norm(x)+norm(lambda) <= C lr(norm(F)+norm(G)).
$
特别地，$abs(epsilon)<=1$ 时该稳定性常数可只依赖 $alpha,beta,norm(a)$。
]

#theorem[预条件子的谱包络][
设 $hat(A)$ 对称半正定且 $"ker" hat(A) inter "ker" C=\{0\}$，$W$ 对称正定，$gamma>0$，并令 $hat(A)_gamma=hat(A)+gamma C^T W^{-1}C$。增广系统矩阵 $mat(delim: "(", hat(A)_gamma, C^T; C, 0)$ 的理想上三角预条件子为
$
mat(delim: "(", hat(A)_gamma, C^T; 0, -gamma^{-1} W).
$
其预条件算子的复谱全部为实数并含于 $[eta,1]$，其中 $eta$ 是相应增广商的 $hat(A)$-加权正交补上的下确界；$1$ 的几何重数至少为 $n$。若 $hat(A)$ 正定，则 $eta=gamma beta(C,hat(A),W)^2 / lr(1+gamma beta(C,hat(A),W)^2)$。

对块对角预条件子 $mat(delim: "(", G+C^T W^{-1}C, 0; 0, W)$，当 $G$ 半正定、$W$ 正定且 $"ker" G inter "ker" C=\{0\}$ 时它正定；其预条件算子的复谱均为实数并含于 $\{1,-1\} union (-1,0)$，其中 $1$ 的几何重数至少为 $n$，$-1$ 的几何重数至少为 $G$ 的零度；若 $G$ 正定，则 $-1$ 不出现。约束预条件子 $mat(delim: "(", E, A^T; A, 0)$ 的非 $1$ 特征值对应于 $"ker" A$ 上的广义特征值问题，而 $1$ 的代数重数至少为 $2m$。
]

最后，非奇异矩阵分裂 $A=M-N$ 的平稳迭代收敛，当且仅当迭代矩阵谱半径小于 $1$；复化保持可逆性与迭代矩阵。若可逆矩阵 $A$ 满足 $p(A)=0$，其中 $"deg" p <= k$ 且 $p(0) != 0$，则第 $k$ 步 GMRES 残差消失并给出精确解；最小多项式次数因此给出终止步数。对实对称矩阵，任意非零复向量处的复 Rayleigh 商均落在最小特征值与最大特征值之间。
