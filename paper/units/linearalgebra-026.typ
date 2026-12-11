== 矩阵结构、序与谱理论

设指标集有限，$Delta_S(A)$ 为主子式。以 $(A^m)_(i j)>0$ 定义正权路径；互通即双向可达，周期为正返回时间的最大公因数。记 $r(A)$ 为谱半径，$s(A)$ 为复谱实部的上确界，$A^\*$ 为共轭转置。

#definition[基本矩阵类][
称 $A$ 逐项非负，若 $0<=A_(i j)$；称方阵 $A$ 为 Metzler 矩阵，若其非对角元均非负。非负方阵不可约，若任意两个指标互通。$P$、$P_0$、$N$ 矩阵分别要求所有非空主子式严格为正、所有主子式非负、所有非空主子式严格为负。实 $Z$ 矩阵的非对角元非正，实 $M$ 矩阵即同时为 $Z$ 矩阵与 $P_0$ 矩阵。广义置换矩阵是形如 $U=D_w P_sigma$ 且 $norm(w_i)=1$ 的矩阵。非负秩是最小内维数 $r$，使 $A=B^T C$，其中 $B,C$ 逐项非负。Hartwig 减序要求存在 $G$ 满足 $A G A=A$、$G A=G B$ 与 $A G=B G$；Moore–Penrose 逆还满足 $G A G=G$、$(A G)^\*=A G$ 与 $(G A)^\*=G A$。
]

#lemma[结构、分解与秩公式][
逐项非负矩阵对加法、乘法、幂、转置及逐项极限封闭；Metzler 性质对转置、加法、非负数乘和任意对角扰动封闭，且 $A$ 为 Metzler 矩阵当且仅当某个 $A+c I$ 逐项非负。广义置换矩阵组成群并保持全部 $ell^p$ 范数；$N$ 矩阵的一阶主元 Schur 补为 $P$ 矩阵。

行序非交换行列式为
$ op("ncDet")(M)=sum_(sigma in frak(S)_n) op("sgn")(sigma) product_i M_(i,sigma(i)) $
它对各行线性，列置换按符号变化，并在交换环上等于通常的行列式。齐次单项式维数与 Kronecker 混合乘积满足
$ sigma(n,p)=binom(n+p-1,p), quad (A⊗B)(u⊗v)=(A u)⊗(B v), quad (A⊗B)(C⊗D)=(A C)⊗(B D). $
在 $bb(Z)_(q^b)$ 上，每个有限矩阵可写成 $X=U D V$，其中 $U,V$ 可逆而 $D$ 为 Smith 对角阵；若 $X Y$ 的各项均含因子 $q^(b-1)$，则逐项提取该系数所得矩阵满足 $op("rank")(tau_q(X Y))<=n$。特征零时，特征多项式的平移系数满足 $c_a(A)=(a!)^(-1)op("det")H_a$，其中 $H_a$ 是由幂迹组成的 Newton 下 Hessenberg 矩阵。若 $f$ 为 $d$ 元多重线性多项式且各 $B_h$ 的秩不超过 $n$，则 $op("rank")(f(B))<=(n+1)^d$。此外，实秩不超过 $2$ 时非负秩等于实秩，而 $op("nrank")(A)=op("rank")(A)/n$ 在 $n>0$ 时是秩函数。若 $D$ 是 $d>=2$ 个标准正交基之并，则 $op("spark")(D)>=(1+1/(d-1))/mu(D)$。
]
#proof[各式分别由逐项展开、分块消元、伴随矩阵公式及 Cauchy–Binet 恒等式得到；Schur 桥归结为主子式的商公式。]

#theorem[非负与 Metzler 矩阵的 Perron–Frobenius 理论][
对实方阵 $A$，下列条件等价：$A$ 为 Metzler 矩阵；对所有 $t>=0$，$op("exp")(t A)$ 逐项非负；该指数半群保持非负正卦限；对充分小的 $tau>0$，$I-tau A$ 可逆且其逆逐项非负。若 $norm(A)_infinity<1$，则
$ (I-A)^(-1)=sum_(k=0)^infinity A^k. $

若 $A$ 不可约且逐项非负，则 $r=r(A)>0$ 是复谱半径，并有严格正的右、左特征向量 $u,v$，满足 $v^T u=1$。周期为 $p$ 时，在可达剩余类上有
$ lim_(q->infinity) r^(-(q p+ell))(A^(q p+ell))_(i j)=p u_i v_j, $
而 Cesàro 平均满足
$ lim_(N->infinity) 1/(N+1) sum_(k=0)^N r^(-k)(A^k)_(i j)=u_i v_j. $
若 $A$ 不可约且为 Metzler 矩阵，则 $s(A)$ 是简单、严格占优的实特征值，并存在正特征向量使
$ op("exp")(-s(A)t)op("exp")(t A) -> u v^T. $
对非负矩阵的满射 equitable 分割，其商矩阵 $Q$ 满足 $r(A)=r(Q)$。对称双随机矩阵若具有正对角元且正权支撑图连通，则其第二奇异值严格小于 $1$。
]
#proof[指数与预解式结论由幂级数及有限几何级数取极限得到。不可约 Metzler 情形经充分大的标量平移化为非负情形，再使用循环分解；商矩阵及双随机情形分别由不变子空间和 Dirichlet 能量恒等式处理。]

#theorem[符号结构与谱阈值][
实方阵 $A$ 为 $P$ 矩阵，当且仅当每个非零 $x$ 均存在 $i$ 使 $x_i(A x)_i>0$；它为 $P_0$ 矩阵，当且仅当可要求 $x_i!=0$ 且 $x_i(A x)_i>=0$。逐项严格为负的 $A$ 为 $N$ 矩阵，当且仅当每个同时含正、负坐标的 $x$ 均在某处满足 $x_i(A x)_i>0$。实 $Z$ 矩阵为 $M$ 矩阵，当且仅当它是 $P_0$ 矩阵。

若 $F$ 逐项非负，$V$ 为非奇异 $M$ 矩阵，并令 $R=r(F V^(-1))$，则
$ s(F-V)<0 <=> R<1, quad s(F-V)=0 <=> R=1, quad s(F-V)>0 <=> R>1, $
且 $V-F$ 为 $M$ 矩阵当且仅当 $R<=1$。对 $P$ 矩阵及 $d_i in [0,1]$、$t>0$，还有 $op("det")(D_d+t A D_(1-d))>0$；若 $A$ 同时为 $Z$ 矩阵，则存在正对角阵 $D_d$ 使 $D_d A+A^T D_d$ 正定。
]
#proof[符号刻画由最小反例主子式及对角扰动得到；阈值结论结合非奇异 $M$ 矩阵的 Hurwitz 等价与 Collatz–Wielandt 界。]

#theorem[广义逆、减序与互补子式][
在域上，Hartwig 减序成立当且仅当
$ op("rank")(B-A)+op("rank")(A)=op("rank")(B), $
也当且仅当 $B$ 的列空间是 $A$ 与 $B-A$ 的列空间的内部直和。Moore–Penrose 逆在任意带对合的半环上唯一，并对酉变换及行列重指标保持不变。若 $A=L R_0$ 且 $L^\*L$、$R_0R_0^\*$ 均可逆，则其唯一逆为
$ G=R_0^\*(R_0R_0^\*)^(-1)(L^\*L)^(-1)L^\*. $
若 $A,B$ 互为双侧逆，则对指标谓词 $P,Q$ 有
$ op("rank") B[Q,P]+op("card") lr(\{j|not Q j\})=op("rank") A[not P,not Q]+op("card") lr(\{i|P i\}). $
若 $Q Q^\*=I$，则
$ Delta_S(Q^\*Q)=sum_(T supset.eq S, op("card")(T)=k) abs(op("det")Q_T)^2, $
而 $I-A$ 的主子式由 $A$ 的主子式作交错展开。
]
#proof[减序的秩刻画来自值域分解；Moore–Penrose 唯一性来自投影唯一性，互补秩式由分块消元得到，主子式公式则是 Cauchy–Binet 的直接应用。]

#example[典型例子与尖锐性][
归一化矩阵 $frac(1,sqrt(2))mat(delim: "(", 1, 1; 1, -1)$ 是酉矩阵但不是广义置换矩阵。矩阵 $mat(delim: "(", -3, 2; 1, -2)$ 是不可约 Metzler 矩阵，且 $s(A)=-1$。在 $q$ 元有限域上，$n$ 阶幂零矩阵恰有 $q^(n^2-n)$ 个；正交群的阶为
$ op("card")(O_m(bb(F)_2))=cases(2^(k^2) product_(i=1)^(k-1)(2^(2 i)-1) & "若" m=2 k, 2^(k^2) product_(i=1)^k(2^(2 i)-1) & "若" m=2 k+1). $
对全一矩阵 $J$，恒有 $op("rank")(J-I)>=n-1$，且特征 $2$ 的三阶情形取等号。
]
