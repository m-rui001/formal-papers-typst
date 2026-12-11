== Weyl 代数与 Witt 向量

设 $R$ 为交换环，$B$ 为交换 $R$-代数，$sigma$ 为 $R$-代数自同构，$a in B$。次数一广义 Weyl 代数 $B(sigma,a)$ 由 $B$ 及 $x,y$ 生成，并满足
$ y x=a, quad x y=sigma(a), quad x b=sigma(b)x, quad y b=sigma^(-1)(b)y. $
记 $v_n=x^n$（$n>=0$），$v_n=y^(-n)$（$n<0$）。取 $B=R[X]$、$sigma(X)=X-1$、$a=X$，即恢复第一 Weyl 代数。

#definition[泛 Weyl 代数][设 $k$ 为交换半环，$I$ 为指标集。$k$-代数 $A$ 中的两族 $X_i,D_i$ 构成 Weyl 对，若
$ X_i X_j=X_j X_i, quad D_i D_j=D_j D_i, quad D_i X_j=X_j D_i (i != j), quad D_i X_i=X_i D_i+1. $
泛 Weyl 代数 $W_I(k)$ 由这些生成元和关系给出；$k$-代数同态 $W_I(k) -> A$ 与 $A$ 中的 Weyl 对典范一一对应。]

在多元多项式环上，坐标乘法与形式偏导数生成多项式微分算子代数；两层多项式环上的符号表示给出泛代数的特征自由表示。广义 $q$-Weyl 代数由 $D X=q X D+h X^s$ 定义，扩展 Weyl 代数则是群代数 $R[E]$ 沿 $delta(e^alpha)=phi(alpha)e^(alpha-tau)$ 的 Ore 扩张。

#theorem[PBW 基与结构][在 $B(sigma,a)$ 中，齐次片 $B v_n$ 给出 $bb(Z)$-分次分解，且 $lr(\{v_n | n in bb(Z)\})$ 构成左 $B$-基。若 $B$ 为整环且 $a != 0$，则 $B(sigma,a)$ 为整环，而 $a=0$ 时不是整环。对任意交换半环 $k$，正规序单项式 $X^alpha D^beta$ 构成 $W_I(k)$ 的 $k$-基。若 $R$ 为整环，则 $W_I(R)$ 为整环；特征零整环上其中心为标量，特征零域上它是单环。若 $R$ 为特征 $p$ 的整环，第一 Weyl 代数的中心由 $X^p,D^p$ 生成。]
#proof[符号表示将正规序单项式化为系数稀疏的线性算子，从而给出特征自由的 PBW 基。齐次乘法、交换子降次及导数降次分别给出整环、中心和单环结论。]

广义 $q$-Weyl 代数同样具有特征自由的 PBW 基；在相应非退化条件下，变形 Weyl 代数可嵌入扩展 Weyl 代数。GKZ 模是由盒算子与 Euler 算子生成的左理想之商。Fourier、转置、变号及星运算给出自然对称，复 Fock 表示忠实且与伴随相容。特征零的 Wintner–Wielandt 障碍排除非平凡有限自由表示，特征二的矩阵单位给出尖锐反例。

#definition[大 Witt 环][设 $A$ 为交换环。大 Witt 环是
$ W(A)=1+t A[[t]], quad P(t)=1+sum_(n=1)^infinity P_n t^n. $
其加法取幂级数乘法，环乘法由泛对称多项式构造。Teichmüller 提升为 $[a](t)=(1-a t)^(-1)$，幽灵生成级数为
$ G_P(t)=t frac(upright("d")P(t), upright("d")t)P(t)^(-1)=sum_(n=1)^infinity b_n(P)t^n. $]

对预 $lambda$-环，相反 $lambda$-级数定义为
$ sigma_t(x)=lr((sum_(n=0)^infinity (-1)^n lambda^n(x)t^n))^(-1). $
若 $sigma_t$ 是含幺环同态，则称该环为特殊 $lambda$-环。

#theorem[幽灵坐标与 $lambda$-结构][对 $n>=1$ 及 $P,Q in W(A)$，有
$ b_n(P+Q)=b_n(P)+b_n(Q), quad b_n(P Q)=b_n(P)b_n(Q), quad n P_n=sum_(k=0)^(n-1)P_k b_(n-k)(P). $
若 $A$ 无正整数挠，则总幽灵映射单射；若 $A$ 为 $bb(Q)$-代数，则它是环同构。Frobenius 与 Verschiebung 满足
$ F_d(V_d(P))=d P, quad V_d(F_d(P)Q)=P V_d(Q). $
此外，$b_n(sigma_t(x))=psi^n(x)$；Knutson 的 $lambda$-结构使 $W(A)$ 成为特殊 $lambda$-环，而每个无正整数挠的 Adams $lambda$-环都是特殊的。]
#proof[对数导数把幂级数乘法变为幽灵坐标的加法，泛对称多项式保证其乘法相容。Newton 递推、Frobenius 的幽灵坐标公式及相反级数恒等式给出其余结论。]

固定素数 $p$，记 $p$-典型 Witt 环为 $W_p(R)$，长度 $n$ 的截断为 $W_n(R)$。自同态 $sigma$ 称为模 $p$ 的 Frobenius 提升，若对每个 $r$ 都有 $p divides sigma(r)-r^p$。严格 $p$-环是 $p$-进完备、无 $p$-挠且模 $p$ 剩余环完美的交换环。

#theorem[Dwork 判据与提升][设 $R$ 带有模 $p$ 的 Frobenius 提升 $sigma$。序列 $g:bb(N)->R$ 属于幽灵映射的像，当且仅当对所有 $n$ 都有
$ p^(n+1) divides g(n+1)-sigma(g(n)). $
该像即 Dwork 幽灵子环，且不依赖提升的选取；幽灵映射单射当且仅当乘以 $p$ 在 $R$ 上单射。若 $R$ 为特征 $p$ 的完美环，则 Teichmüller 坐标给出 $W_p(R)$ 与 $bb(N)->R$ 的双射，环同态 $W_p(R)->C$ 与 $R->C/(p)$ 一一对应。严格 $p$-环 $A$ 典范同构于 $W_p(A/(p))$，而每个特征 $p$ 的域都是某个完备特征零离散赋值环的剩余域。]
#proof[素数幂二项同余给出 Dwork 整除条件，Newton 递推和逐次提升给出反向构造。Teichmüller 坐标、完备性及 $p$-基分别给出完美 Witt 环、严格 $p$-环和 Cohen 环的结构。]

截断与迭代 Verschiebung 给出正合列
$ 0 -> W_k(R) -> W_(n+k)(R) -> W_n(R) -> 0. $
若 $R$ 的特征为 $p$，则 $W_n(R)$ 的特征为 $p^n$。Frobenius 与恒等映射之差定义 Artin–Schreier–Witt 算子，其满射性等价于基环上映射 $r arrow.r r^p-r$ 的满射性。幽灵分量刻画可逆元；在特征 $p$ 或 $p$ 属于 Jacobson 根基时，零次坐标足以判定截断 Witt 向量是否可逆。

对有限域 $bb(F)_(p^s)$，典范 Galois 环定义为 $"GR"(p^n,p^(n s))=W_n(bb(F)_(p^s))$。参数为 $(p,n,s)$ 的 Galois 环是特征 $p^n$、剩余域有 $p^s$ 个元素且极大理想由 $p$ 生成的有限局部环。

#theorem[Galois 环的分类][典范 Galois 环是极大理想由 $p$ 生成的有限局部环，基数为 $p^(n s)$，每个元素都有唯一的 Teichmüller 展开
$ x=sum_(i<n)[c_i]p^i. $
任意具有参数 $(p,n,s)$ 的 Galois 环均与之同构。若 $h$ 是 $bb(Z)/(p^n)$ 上次数为 $s$ 的基本不可约多项式，则
$ (bb(Z)/(p^n))[X]/(h) arrow.l.r.double W_n(bb(F)_(p^s)). $]
#proof[截断 Witt 环的局部理想结构和 Teichmüller 数字给出典范模型，Hensel 提升给出基本不可约多项式的根。Frobenius 不动子环与广义迹刻画其结构，并给出分类同构。]
