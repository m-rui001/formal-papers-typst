== 矩阵的张量运算、结构分解与非负谱理论

设 $R$ 为交换半环，所有指标集均有限，除非另有说明。

#definition[张量型运算][列堆叠向量化 $op("vec")(A)$ 将 $A in M_(m times n)(R)$ 视为 $(n times m) -> R$ 上的函数。Kronecker 积 $A times.o B$ 的 $((i,k),(j,l))$ 元为 $A_(i j) B_(k l)$。对列数相同的矩阵，Khatri–Rao 积 $A dot.o B$ 取 Kronecker 积的对角列。Kronecker 重排 $cal(R)$ 交换四个指标，是分块矩阵空间之间的线性同构；Kronecker 秩是写成 Kronecker 积之和所需的最少项数。对 $A in M_(m times m)(R)$、$B in M_(n times n)(R)$，Kronecker 和为 $A times.o I_n+I_m times.o B$，Sylvester 算子为 $cal(S)_(A,B)(X)=A X-X B$。]

#lemma[线性化恒等式][尺寸相容时，
$ op("vec")(A X-X B)=(I_n times.o A-B^T times.o I_m)op("vec")(X), $
$ op("tr")(A B C D)=op("vec")(B)^T(C times.o A^T)op("vec")(D^T), $
$ cal(R)(Y times.o Z)=op("vec")(Z)op("vec")(Y)^T, $
且
$ (A times.o B)(C dot.o D)=(A C) dot.o (B D). $]
#proof[逐项展开矩阵元即可；重排情形只涉及指标置换。]

这些恒等式把张量问题化为普通矩阵问题。在域 $K$ 上，Kronecker 积的秩相乘，重排矩阵的秩等于 Kronecker 秩，而 Khatri–Rao 积的秩不超过两因子秩之积及列数。实对称矩阵的 Kronecker 积的特征根是按重数计的两矩阵特征根的全部乘积；在带对合的有序域上，Moore–Penrose 伪逆对 Kronecker 积相乘。若 $R$ 为 $bb(Q)$-代数，令反向特征多项式 $p_A(X)=op("det")(I-X A)$，则在幂级数环中
$ -op("log")p_A(X)=sum_(k>=1) op("tr")(A^k)X^k/k. $
对 $A in M_(m times n)(bb(R))$，有 $norm(A)_F^2=sum_i sum_j a_(i j)^2$、$norm(A)_2=sigma_0(A)$，故 $norm(A)_2<=norm(A)_F<=sqrt(n)norm(A)_2$；非空时谱范数由单位奇异向量对达到。若 $D_k(A)$ 为最大绝对 $k$ 阶子式，则它可由前 $k$ 个奇异值之积控制，相邻比值在仅依赖尺寸的常数因子内可比，并可由同一列置换同时控制所有前缀子式。秩、谱与迹结论分别来自重排同构、特征多项式分解和幂级数求导，子式估计则归结为 Cauchy–Binet 公式。

#theorem[Sylvester–Rosenblum 定理][设 $R$ 为交换环，$A in M_(m times m)(R)$、$B in M_(n times n)(R)$。若特征多项式 $chi_A$ 与 $chi_B$ 在 $R[X]$ 中互素，则对每个 $C in M_(m times n)(R)$，方程 $A X-X B=C$ 有唯一解；等价地，$cal(S)_(A,B)$ 是线性同构。]
#proof[由 Cayley–Hamilton 定理和 Bézout 等式，互素性给出相应矩阵多项式的可逆性。再用多项式差商算子构造 $cal(S)_(A,B)$ 的逆。]

若存在可逆矩阵 $P,Q$ 使 $P E Q=E'$、$P A Q=A'$，称矩阵束 $(E,A)$ 与 $(E',A')$ 严格等价。方阵束满足 $op("det")(X E-A)!=0$ 时称为正则。

#theorem[矩阵束的 Kronecker 标准形][设 $K$ 为代数闭域。每个尺寸为 $m times n$ 的矩阵束都严格等价于由右奇异块、左奇异块、有限 Jordan 块和无穷 Jordan 块组成的四块直和。它正则当且仅当没有奇异块，此时化为 Weierstrass 标准形。]
#proof[先以可逆行、列变换分离奇异链，再对正则部分应用 Weierstrass 标准形；将所得各块作直和即得结论。]

对线性有序的有限指标，非零矩阵字典序最小的非零位置称为主元。若域 $K$ 上的子空间 $W subset M_(m times n)(K)$ 中每个矩阵的秩均不超过 $r$，则全部主元可由行集 $I$ 与列集 $J$ 覆盖，使 $abs(I)+abs(J)<=r$；特别地，$op("dim")_K W<=r op("max")(m,n)$。主元个数等于子空间维数，而部分主元匹配迫使某个矩阵具有足够大的秩，由此得到 Meshulam 线覆盖定理及 Flanders 维数界。

实方阵的非对角元均非正时称为 Z-矩阵。若 $A=alpha I-N$，其中 $N$ 逐元非负且 $rho(N)<=alpha$，则称 $A$ 为 M-矩阵；严格不等式对应非奇异 M-矩阵。在非空指标集上，块不可约是指不存在真非空指标集 $S$ 使 $A_(S^c,S)=0$。Kolmogorov 矩阵是非对角元均非负且各列和为零的实方阵；以 $C_(i j)>0$、$i!=j$ 为边 $j->i$ 得到转移有向图，其强连通分支称为转移类，无出边的类称为闭类，其余称为瞬时类。

#theorem[非负与保守矩阵的谱结构][对实 Z-矩阵 $A$，下列条件等价：$A$ 为非奇异 M-矩阵；所有主子式为正；$A$ 可逆且 $A^(-1)$ 逐元非负；存在逐元正的 $w$ 使 $A w>0$；存在逐元正的 $w$ 使 $A^T w>0$。若指标线性有序，还等价于所有顺序主子式为正。对非奇异 M-矩阵，$A^(-1)>0$ 当且仅当 $A$ 块不可约，且对主块作 Schur 补仍得到非奇异 M-矩阵。对 Kolmogorov 矩阵 $C$，按转移类重排后得到块上三角形：闭类对角块是块不可约 Kolmogorov 矩阵，瞬时类对角块是谱界严格为负的块不可约 Metzler 矩阵。因此右零特征向量在瞬时类上消失；对 $t>=0$，$op("exp")(t C)$ 逐元非负并保持坐标和，在每个闭类上指数收敛到由正 Perron 向量给出的秩一投影，在瞬时类上指数衰减。]
#proof[前一部分由正向量比较、主子式展开、Schur 消元及不可约图上的正性传播得到。转移类构成有限无环图，其拓扑排序给出块上三角正规形。瞬时块的稳定性与矩阵指数估计给出最后的收敛结论。]

对对称双随机矩阵，Kronecker 提升按其余特征值的最大绝对值压缩到常向量子空间的距离；Marcus–Ree 不等式断言其 Frobenius 范数平方不超过最大置换对角和。在保持逐元非负的容许转移下，Kelmans 变换不降低 Perron 根。

#example[二阶分离例][矩阵 $mat(delim: "(", 2, -1; -1, 2)$ 是块不可约非奇异 M-矩阵，其逆为 $frac(1,3)mat(delim: "(", 2, 1; 1, 2)$；$mat(delim: "(", 1, -1; -1, 1)$ 是块不可约奇异 M-矩阵；$mat(delim: "(", 0, 0; 0, 1)$ 则是块可约奇异 M-矩阵。]
