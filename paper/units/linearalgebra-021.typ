== 矩阵的结构、扰动与稳定性

设指标集有限。记 $M^*$ 为共轭转置，$M^+$ 为 Moore–Penrose 伪逆。Kronecker 积按二进制元组的大端编号重排；递归拆分前缀与末位比特所得的量子比特张量积给出实 Sylvester–Hadamard 矩阵。

复矩阵 $M$ 称为对称酉矩阵，若它酉且 $M^T=M$。对酉矩阵，这一条件等价于 $M overline(M)=I$。若 $M=X+i Y$ 为复对称酉矩阵，则 $X,Y$ 是可交换的实对称矩阵，并满足 $X^2+Y^2=I$。

#theorem[Autonne–Takagi 平方根分解][
设 $M$ 为复对称酉矩阵。存在实正交矩阵 $Q$ 及满足 $abs(d_i)=1$ 的 $d_i$，使
$ M=Q op("diag")(d)Q^T. $
此外，存在复对称酉矩阵 $U$，使
$ U^2=M, quad U^*M overline(U)=I. $
由逐项共轭后左乘 $M$ 给出的反酉对合还具有一组由不动向量组成的标准正交基。
]
#proof[将 $M$ 写成 $X+i Y$，利用 $X,Y$ 的交换性作实正交同时对角化，再逐项选取单位模平方根。同一对角化经适当改变各基向量的相位后给出反酉对合的不动正交基。]

#theorem[Woodbury 求逆公式][
设 $R$ 为环，矩阵尺寸相容。若
$ A_1B_1=A_3B_3=I, quad (B_3+A_4B_1A_2)D=I, $
则
$ (A_1+A_2A_3A_4)(B_1-B_1A_2D A_4B_1)=I. $
若 $(A_1,B_1)$ 与 $(A_3,B_3)$ 均为双侧逆对，则 $A_1+A_2A_3A_4$ 可逆当且仅当 $B_3+A_4B_1A_2$ 可逆。在交换环上，若 $A,C$ 及 $C^{-1}+V A^{-1}U$ 可逆，则
$ (A+U C V)^{-1}=A^{-1}-A^{-1}U(C^{-1}+V A^{-1}U)^{-1}V A^{-1}. $
若 $A_1,A_3$ 可逆，还有
$ op("det")(A_1+A_2A_3A_4)=op("det")(A_1)op("det")(A_3)op("det")(A_3^{-1}+A_4A_1^{-1}A_2). $
]
#proof[右逆公式直接展开得到；可逆性等价、交换情形的逆矩阵公式及行列式公式均由相应分块矩阵的 Schur 补消元得到。]

在带对合的有序域上，对正定矩阵 $A,B$，$B^{-1}-A^{-1}$ 正定当且仅当 $A-B$ 正定。对实对称正定矩阵 $K$ 及 $lambda>0$，定义
$ cal(J)(x)=frac(1,2)chevron.l x-m_0,K^{-1}(x-m_0)chevron.r+frac(1,2lambda)norm(F x+b)^2. $
Woodbury 公式给出
$ (K^{-1}+lambda^{-1}F^T F)^{-1}=K-K F^T(F K F^T+lambda I)^{-1}F K, $
而精确配方给出唯一全局极小点
$ x_"opt"=m_0-K F^T(F K F^T+lambda I)^{-1}(F m_0+b). $
在实数域或复数域上，若 $d>0$、$mu>=0$ 且 $Psi$ 半正定，则 $d I+mu U P s i U^*$ 正定。

给定实矩阵 $A,B$ 及权重 $w$，令
$ cal(L)_w(G)=sum_i sum_j w_i(A_(j i)-(G B)_(j i))^2, quad S_w=B op("diag")(w)B^T, quad T_w=A op("diag")(w)B^T, $
并定义 $G_w=T_w S_w^+$。

#theorem[无秩假设的加权最小二乘][
设 $w_i>=0$。则 $G_w S_w=T_w$，且对任意 $G$，
$ cal(L)_w(G)=cal(L)_w(G_w)+sum_i sum_j w_i((G-G_w)B)_(j i)^2. $
因此，$G$ 为全局极小点当且仅当 $G S_w=T_w$。任意极小点还满足
$ norm(G)_F^2=norm(G_w)_F^2+norm(G-G_w)_F^2, $
故 $G_w$ 在所有极小点中具有严格最小的 Frobenius 范数。若 $S_w$ 可逆，则 $G_w=T_w S_w^{-1}$，且极小点唯一。
]
#proof[将加权残差化为标准欧氏范数，并使用恒等式 $M(M^T M)^+(M^T M)=M$。正规方程、目标函数的勾股分解及极小范数性质随即成立。]

对扰动 $A+U V^*$，令 $X$ 的列块依次为 $V,A^*U$，令 $Y$ 的列块依次为 $(A+U V^*)^*U,V$，并定义
$ cal(M)=(A^*A)^{-1}X(I+Y^*(A^*A)^{-1}X)^{-1}Y^*. $

#theorem[满列秩的伪逆 Woodbury 更新][
在带对合的有序域上，若 $A$ 与 $A+U V^*$ 均满列秩，且 $U,V$ 有 $r$ 列，则
$ (A+U V^*)^+=(I-cal(M))(A^++(A^*A)^{-1}V U^*). $
差矩阵的列空间包含于 $(A^*A)^{-1}X$ 的列空间，且
$ op("rank")((A+U V^*)^+-A^+)<=2r. $
满行秩的对偶公式由共轭转置得到。
]
#proof[使用 Gram 分解 $(A+U V^*)^*(A+U V^*)=A^*A+X Y^*$，再对电容矩阵作 Schur 补消元，并代入满列秩矩阵的伪逆公式。]

列 Vandermonde 矩阵 $V_M(z)$ 定义为平移参数为 $1$ 的矩形 Vandermonde 矩阵的转置。在域上，若其列数不超过行数且生成元两两不同，则它满列秩；若两组生成元对 $(a_p,b_p)$ 两两不同，则相应列 Vandermonde 矩阵的逐列 Khatri–Rao 积也满列秩。

对含幺结合环上的 $Phi in M_n(R)$，其 Zelisko 群为
$ cal(G)_Phi=lr(\{H in op("GL")_n(R) | exists S in op("GL")_n(R), H P h i=Phi S\}). $
右乘可逆矩阵不改变该群。对整环上的正则对角矩阵 $Phi=op("diag")(phi)$，
$ H in cal(G)_Phi arrow.l.r.double forall i,j, phi_i divides H_(i j)phi_j. $
若交换整环具有稳定范围 $1.5$，且 $Phi$ 为正则 Smith 有序对角矩阵，则一般线性群可分解为 Zelisko 群、下单位三角群与上单位三角群的三重乘积。该稳定范围条件也等价于所有 $n>=3$ 的幺模行均可作加边单位三角补全。

记 $A_S$ 为指标集 $S$ 上的主子矩阵。交换环上有
$ op("det")(op("diag")(r)+A)=sum_(S subset.eq I)(product_(i in S)r_i)op("det")(A_(I without S)). $
因此，对所有 $r$ 均有 $op("det")(op("diag")(r)+A)=product_i r_i$，当且仅当 $A$ 的所有非空主子式均为零。在无零因子的交换环上，这又等价于存在同步行列置换使 $A$ 严格下三角化。

实方阵 $A$ 称为 D-稳定，若每个正对角矩阵左乘 $A$ 后均 Hurwitz 稳定。若存在 $h_i>0$ 使
$ -(op("diag")(h)A+A^T op("diag")(h)) $
正定，则称 $A$ 为 Volterra–Lyapunov 稳定；若存在 $pi_i>0$ 使
$ sum_(j != i)pi_j abs(a_(i j))<-pi_i a_(i i), $
则称 $A$ 行负对角拟占优。

#theorem[Volterra–Lyapunov 稳定性定理][
Volterra–Lyapunov 稳定蕴含 Hurwitz 稳定与 D-稳定；行负对角拟占优蕴含 Volterra–Lyapunov 稳定。若 $A$ 为 Metzler 矩阵，即非对角元均非负，则 Volterra–Lyapunov 稳定、D-稳定与 Hurwitz 稳定彼此等价。对实对称矩阵 $A$，Volterra–Lyapunov 稳定等价于 $-A$ 正定。
]
#proof[加权 Lyapunov 二次型经复特征向量分解给出 Hurwitz 稳定性，取权重 $h_i d_i^{-1}$ 得到 D-稳定性。拟占优情形由对角加权构造 Lyapunov 矩阵，Metzler 情形则归结为非奇异 M-矩阵刻画。]

#theorem[Wielandt 刚性定理][
设 $M$ 为不可约非负实矩阵，复矩阵 $N$ 满足逐项不等式 $abs(N_(i j))<=M_(i j)$。记 $p(M)$ 为 $M$ 的 Perron 根，$rho(N)$ 为 $N$ 的谱半径，则 $rho(N)<=p(M)$。等号成立当且仅当存在 $abs(c)=1$ 及对角酉矩阵 $U$，使
$ N=c U M U^*. $
若 $mu$ 是模等于 $p(M)$ 的特征值，则可取 $c=mu p(M)^{-1}$。
]
#proof[将 Perron 正特征向量代入 $N z=mu z$，逐项应用三角不等式。等号迫使所有非零项具有一致相位，从而得到对角酉共轭形式。]

若实对称矩阵 $A$ 有非零非负特征向量，对应特征值为 $mu$，则
$ op("min")_i sum_j a_(i j)<=mu<=op("max")_i sum_j a_(i j). $
对复半正定矩阵 $H$，其第 $j$ 列还满足
$ sum_i abs(H_(i j))^2<=rho(H)op("Re")(H_(j j)). $

二阶交换矩阵 $sigma_x$ 给出非对角复对称酉矩阵 $i sigma_x$，其对称酉平方根为 $(I+i sigma_x)/sqrt(2)$。矩阵 $mat(delim: "(", -2, -3; 1, 1)$ Hurwitz 稳定但不 D-稳定，而 $mat(delim: "(", -1, 2; -1, -1)$ Volterra–Lyapunov 稳定却不拟占优。整数矩阵 $mat(delim: "(", 1, 1; -1, -1)$ 满足 $op("det")(t I+A)=t^2$，但具有非零主子式；可约矩阵 $I$ 与 $op("diag")(1,-1)$ 则说明 Wielandt 定理中的不可约性不可省略。
