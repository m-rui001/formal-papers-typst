#import "/paper/lib/preamble.typ": *
#let unit-label = "线性代数"
#set document(title: "线性代数——Linear Algebra", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[线性代数]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Linear Algebra]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[58 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 1057 个模块的内容，分为 58 节，涵盖 Matrix、量子信息、射影化、行列式、二次型、非负张量、四元数、Finite Dimensional、Tensor Product、Linear Set、特征多项式、Sesquilinear Form、General Linear Group、根系、Structured Tensor、双线性型，等 62 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Matrix 399 个模块；量子信息 66 个模块；射影化 44 个模块；行列式 35 个模块；二次型 28 个模块；非负张量 24 个模块；四元数 23 个模块；Finite Dimensional 22 个模块；Tensor Product 22 个模块；Linear Set 18 个模块；特征多项式 16 个模块；Sesquilinear Form 16 个模块；General Linear Group 15 个模块；根系 15 个模块；Structured Tensor 15 个模块；双线性型 14 个模块。]
#pagebreak()
== 齐次映射、固定秩矩阵与半对角占优

设 $R$ 为交换环，$X,Y$ 为 $R$-模；以下定义本身只需标量作用。

#definition[一次齐次映射][若映射 $f:X -> Y$ 对所有 $r in R$ 与 $x in X$ 满足
$ f(r x)=r f(x) $，则称 $f$ 为一次齐次映射。]

一次齐次映射把零元映为零元，并对复合、逐点加法和数乘封闭。线性映射自然嵌入全体一次齐次映射所成的 $R$-模，其像是一个子模。

设 $F$ 为域，$X,Y$ 为 $F$-向量空间。给定线性泛函 $alpha,beta$ 及 $v_0 in Y$，可定义
$ h_(alpha,beta,v_0)(x)=cases(frac(alpha(x)^2,beta(x))v_0 & "若" beta(x)!=0, 0 & "若" beta(x)=0) $。
直接检验可知它是一次齐次的；若 $alpha,beta$ 线性无关且 $v_0!=0$，则它不是线性映射。

#theorem[齐次映射的线性性判别][设 $F$ 为域，$X,Y$ 为 $F$-向量空间。对任意一次齐次映射 $H:X -> Y$ 及任意 $a,b in X$，存在线性映射 $L:X -> Y$，使 $L(a)=H(a)$ 且 $L(b)=H(b)$。特别地，若 $op("dim")_F X<=1$，则每个一次齐次映射自动线性。若 $X$ 有限维，则所有一次齐次映射 $X -> Y$ 均线性，当且仅当 $op("dim")_F X<=1$，或 $Y$ 仅含零元。]

#proof[若 $a,b$ 线性相关，齐次性保证它们在 $H$ 下的值彼此相容；若二者线性无关，便可在这两个向量张成的子空间上指定线性映射，再延拓到 $X$。维数至多一时，任意向量都是同一基向量的标量倍，故齐次性直接推出线性性。反之，当维数至少为二且 $Y$ 非零时，取线性无关的 $alpha,beta$ 及非零 $v_0$，上述有理型映射给出非线性的一次齐次映射。]

现设 $F$ 为有限域，$q=abs(F)$，$I,J$ 为有限指标集，并令 $m=abs(I)$、$n=abs(J)$。记 $N_k(I,J)$ 为 $I times J$ 型矩阵中秩等于 $k$ 的矩阵个数。

#theorem[固定秩矩阵的计数][对任意 $k in bb(N)$，有
$ N_k(I,J)=product_(j=0)^(k-1) frac((q^m-q^j)(q^n-q^j),q^k-q^j) $，
其中空积等于 $1$。等价地，
$ N_k(I,J) thin abs(op("GL")_k(F))=product_(j=0)^(k-1)(q^m-q^j)(q^n-q^j) $。]

#proof[每个秩为 $k$ 的矩阵可写成 $A=L R$，其中 $L$ 的列线性无关，$R$ 的行线性无关。群 $op("GL")_k(F)$ 通过 $(L,R) mapsto (L g,g^(-1)R)$ 作用于这些分解，同一矩阵的分解构成一个轨道。分别计算有序线性无关列与线性无关行的数目，再除以 $abs(op("GL")_k(F))$，即得所述公式。]

特别地，$N_0(I,J)=1$，而
$ N_1(I,J)=frac((q^m-1)(q^n-1),q-1) $。
秩层非空当且仅当 $k<=op("min")(m,n)$，所有秩层的计数之和为 $q^(m n)$；转置还给出 $N_k(I,J)=N_k(J,I)$。

最后设 $K$ 为赋范域，$Lambda$ 为有限指标集，$n=abs(Lambda)$。对矩阵 $A=(a_(i j))$，分别以 $r_i(A)$ 和 $c_j(A)$ 表示第 $i$ 行及第 $j$ 列中非对角元的范数之和。

#definition[半对角占优][称 $A$ 为半行对角占优的，若对每个 $i in Lambda$ 都有 $r_i(A)<2 thin norm(a_(i i))$。类似地，若对每个 $j in Lambda$ 都有 $c_j(A)<2 thin norm(a_(j j))$，则称 $A$ 为半列对角占优的。]

转置互换这两种条件，沿指标集等价的重排保持半行占优。严格行对角占优蕴含半行对角占优，而且半行对角占优矩阵的对角元均非零。对角矩阵满足半行占优当且仅当其对角元全非零；以对角元全非零的对角矩阵左乘，会保持并反映半行占优。对于实数域或复数域上的厄米矩阵，半行与半列占优等价。

#theorem[半行对角占优的秩下界][若 $A$ 是赋范域 $K$ 上的半行对角占优矩阵，则
$ n<=2 thin op("rank") A $，
等价地，$frac(n,2)<=op("rank") A$。]

#proof[记 $D$ 为 $A$ 的对角部分，则 $D$ 可逆，并可写成 $A=D(I-B)$，其中 $B$ 的每一行非对角元范数之和严格小于 $2$。对 $I-B$ 的核空间作维数估计可得其零度不超过 $n/2$，再由秩—零化度定理得到结论。]

半列形式由转置立即得到。

#example[界的尖锐性][令
$ J_2=mat(delim: "(", 1,1;1,1) $，$ J_3=mat(delim: "(", 1,1,1;1,1,1;1,1,1) $。
矩阵 $J_2$ 半行对角占优但不严格行对角占优，其秩为 $1$，并达到等号 $2=2 thin op("rank")J_2$。矩阵 $J_3$ 的每行非对角元范数之和恰为 $2$，故不满足严格不等式；同时 $2 thin op("rank")J_3=2<3$，说明常数 $2$ 处的严格性不可放宽。]

== 仿射子空间、单纯形与交替形式

设 $K$ 为除环，$P$ 是以左 $K$-向量空间 $V$ 为平移空间的仿射空间。非空仿射子空间 $A$ 的方向记为 $D(A)=lr(\{q-p | q in A\})$，它与基点 $p in A$ 无关；平移 $v arrow.r p+v$ 给出 $D(A)$ 与 $A$ 的双射。若 $K$ 有限且 $op("dim")_K D(A)=s$，则 $abs(A)=abs(K)^s$。在 $K^d$ 中，余维 $r$ 的非空仿射子空间恰由 $r$ 个线性无关的线性方程刻画；常和超平面的方向是零和子模，在非空有限指标集上秩少一。

#theorem[有限维仿射逆极限][设 $I$ 为任意有向预序，$(P_i)$ 为有限维仿射空间的有向逆系统，转移映射均为仿射映射。若非空仿射子空间 $A_i subset.eq P_i$ 满足 $f_(i j)(A_j) subset.eq A_i$（$i<=j$），则其相容点族的逆极限非空。]
#proof[包含关系的维数刚性使下降有向族取得最小元，故转移像稳定；稳定像中的相容选择给出极限点。]

将布尔向量按逐位异或等同于 $bb(F)_2^d$。若 $W subset.eq bb(F)_2^n$ 的维数至多为 $d$，先均匀选取 $i in lr(\{0,dots,d\})$，再均匀选取一个 $i times n$ 矩阵 $A$，则
$ op("Pr") lr((abs(lr(\{x in W | A x=0\}))=1)) >= frac(1,4(d+1)) $。
在有限支撑有理数列空间中，$A_n=lr(\{v | forall k<n, v(k)=1\})$ 均为非空且递减，但交与恒等转移的逆极限均为空，故有限维条件不可删。

对任意环 $k$，模中 $n+1$ 个点仿射独立，当且仅当边向量 $x_(i+1)-x_0$ 线性无关。实向量空间中的闭单纯形是顶点的凸包，面由顶点子集取凸包得到。令
$ E_n=lr(\{alpha in bb(R)^n | (forall i, alpha_i>=0) and sum_(i=0)^(n-1) alpha_i<=1\}) $，
则 $phi_s(alpha)=x_0+sum_(i=0)^(n-1) alpha_i(x_(i+1)-x_0)$ 将 $E_n$ 双射到闭单纯形，因而每点具有唯一重心坐标。在实赋范空间中，该坐标映射的 Fréchet 导数处处为其线性部分。

以下设 $R$ 为交换环，$M,N$ 为 $R$-模。$n$ 元交替映射是重复变元处为零的多线性映射，外幂泛性质将其与线性映射 $Lambda_R^n M arrow.r N$ 等同。设 $b=(e_i)_(i in I)$ 为有限线性有序基，$cal(P)_n(I)$ 为 $n$ 元子集族；对 $s in cal(P)_n(I)$，令 $b_s$ 为递增的基元组，并令 $epsilon_s(v)$ 为坐标矩阵 $lr((c_(s_j)(v_i))_(i,j))$ 的行列式。

#theorem[Grassmann-Cauchy-Binet 展开][对任意取值于 $N$ 的 $n$ 元交替映射 $f$ 及 $n$ 元组 $v$，有
$ f(v)=sum_(s in cal(P)_n(I)) epsilon_s(v) f(b_s) $。]
#proof[将 $v$ 的外积按外幂的诱导基展开，再应用交替映射的泛性质即可。]

坐标形式在有序基元组上彼此双正交。记 $cal(A)_n(M,N)$ 为 $N$ 值交替形式模；若 $M,N$ 有限自由且 $r=op("rank")_R M$，则
$ op("rank")_R cal(A)_n(M,N)=binom(r,n) op("rank")_R N $，
而 $n>r$ 时所有交替映射均为零。若 $S$ 为交换 $R$-代数，且 $N$ 的两种标量作用相容，则 $R$-交替映射 $M^n arrow.r N$ 与 $S$-交替映射 $(S ⊗_R M)^n arrow.r N$ 之间有 $S$-线性等价。

交替映射的 Cauchy 根 $rho(f)$ 是各槽根的交；对 $n+1$ 元映射，$x in rho(f)$ 当且仅当收缩 $iota_x f$ 为零。在有限指标集上，若 $W subset.eq rho(f)$，则 $f$ 唯一降到商模 $M/W$，商掉整个根后所得映射非退化；余法向子模与联合根构成反序 Galois 连接。

给定双线性配对 $B$，配对楔积 $phi ∧_B psi$ 由对所有混洗带符号求和得到，无需除以阶乘；它满足收缩的 Leibniz 法则、Koszul 翻转法则，并在相容配对下满足结合律。取 $B$ 为结合 $R$-代数的乘法即得代数值交替形式的外积；代数交换时，每个一形式的平方为零。对二形式 $omega$ 可构造特征自由的除幂 $gamma_m(omega)$，满足
$ iota_x gamma_(m+1)(omega)=(iota_x omega) ∧ gamma_m(omega), quad gamma_p(omega) ∧ gamma_q(omega)=binom(p+q,p) gamma_(p+q)(omega) $，
且其 $m$ 次外幂等于 $m!gamma_m(omega)$。在 $bb(F)_2^4$ 的标准辛形式上，$omega ∧ omega=0$，但 $gamma_2(omega)!=0$。

$(p,q)$-双形式是取值于标量 $q$ 元交替形式的 $p$ 元交替形式。对称双二形式在交换两组变元时不变，并带有对称积 $alpha ⊙ beta=alpha ⊗ beta+beta ⊗ alpha$；当 $2$ 可逆且 $M$ 有限自由时，它们等同于二形式模的对称平方。循环 Bianchi 和给出映射 $W$ 到四形式，其核为 Bianchi 子模；自然嵌入 $i$ 满足 $W(i(eta))=3eta$。若 $3$ 可逆，则对称双二形式分解为 Bianchi 子模与 $i$ 的像的直和。域中 $2,3$ 可逆且 $n=op("dim") M$ 时，两者的秩分别为
$ frac(n(n-1)(n^2-n+2),8), quad frac(n^2(n+1)(n-1),12) $。

最后，一对交替双线性形式 $(A,B)$ 构成交替铅笔；保持两形式的同时线性合同给出其等价。规范块包括奇维 Kronecker 块和偶维斜 Jordan 块，线性组合的核按块分解。有限支撑序列若满足 $A(c_0)=0$ 及 $A(c_(n+1))+B(c_n)=0$，则称为多项式核链；这类链刻画 Kronecker 指数并给出块的不变量。

#theorem[常核维数铅笔的 Kronecker 分解][设 $K$ 为代数闭域，$V$ 为有限维 $K$-向量空间，$A,B$ 为 $V$ 上的交替双线性形式。若对所有 $(mu,lambda)!=(0,0)$ 均有
$ op("dim")_K op("ker")(mu A+lambda B)=r $，
则 $(A,B)$ 同时合同于 $r$ 个奇维 Kronecker 块的直和。]
#proof[多项式核链的次数约束排除斜 Jordan 块；常核维数保证正交直和分裂，归纳即得纯 Kronecker 分解。]

== 基、双线性形式与 Dyson 演化

设 $R$ 为交换半环，$V$ 为左 $R$-模。若指标族 $v:alpha -> V$ 线性无关且张成 $V$，称其为 $R$-基族。给定有限基 $e$ 与方阵 $A=(a_(i j))$，取第 $j$ 列作为第 $j$ 个向量的 $e$-坐标，所得向量族的坐标矩阵仍为 $A$。基族在模同构和指标重排下不变；在环上，互补子模的基可以合并，像中的线性无关族可以提升。

#definition[正交性与拉格朗日子模][设 $B$ 是 $R$-模 $M$ 上的双线性形式，定义其右正交补为 $L^(perp)=lr(\{ x in M | forall y in L, B(y,x)=0 \})$。若 $L subset.eq L^(perp)$，称 $L$ 各向同性；若 $L^(perp) subset.eq L$，称其余各向同性；若 $L^(perp)=L$，称 $L$ 为拉格朗日子模。对称、非退化且含拉格朗日子模的形式称为代谢形式。]

#lemma[基的判别与提升][在交换环上，上述列向量族是基族当且仅当 $op("det") A$ 为单位。对线性映射 $f$，沿 $f$ 推得的向量族线性无关，当且仅当原族线性无关且其张成子模与 $op("ker") f$ 相交为零。除环上，子空间的基可扩张为有限维全空间的基；像有限维时，像基的提升张成核的补空间。]

#theorem[交替形式的正规形][设 $K$ 为域，$B$ 为有限维 $K$-空间 $V$ 上的交替形式。则存在由双曲对 $(e_i,f_i)$ 和向量 $h_l$ 组成的基，使 $B(e_i,f_j)=delta_(i j)$，$B(e_i,e_j)=B(f_i,f_j)=0$，且 $(h_l)$ 张成 $op("ker") B$；相应矩阵合同于辛块与零块的分块对角形。若 $L$ 是有限生成自由 $bb(Z)$-模，并带有非退化交替形式，则其秩为 $2g$，且存在基使形式矩阵为 $mat(delim: "(", 0, D; -D, 0)$，其中 $D$ 为正对角矩阵，对角元 $d_i$ 满足 $d_i divides d_j$（$i<=j$）；这些不变量唯一。]

#theorem[Witt 延拓与辛换位][设 $K$ 为任意域，$V$ 为有限维非退化交替空间。任意子空间上的保形式单射均可延拓为等距自同构；辛换位 $T_(v,c)(x)=x+c B(v,x)v$ 生成整个等距群，且该群等于行列式为一的等距群。若形式非退化且对称，则在 $2 != 0$ 时同样有 Witt 延拓。]

自反形式满足三项恒等式 $B(x,y)B(z,x)=B(x,z)B(y,x)$；Artin 定理说，在整环上自反当且仅当对称或交替，而有零因子时此二分法可失效。零极性把每条直线送到含它的超平面，并满足关联对称性和单射性；任意域上，它在直线上的取值恰由某个非退化交替形式的正交对应诱导，故承载零极性的空间必为有限偶数维。

记 $M^*$ 为代数对偶。代数余切模 $M times M^*$ 上的典范交替形式为 $omega((v,alpha),(w,beta))=beta(v)-alpha(w)$。双线性形式 $A$ 的图与余切纤维互补，且该图为拉格朗日子模当且仅当 $A$ 对称。在域上，代谢空间与有限维非退化对称空间作张量积仍为代谢空间。对完美配对，Riehm 不对称算子由 $B(x,Theta_B y)=B(y,x)$ 确定；有限自由模上其行列式为一，特征多项式在取逆下不变。

在特征为 $2$ 且每个元素均为平方的域上，有限维非退化对称形式或者交替，或者有标准正交基；其 Frobenius 特征向量 $w$ 由 $B(x,x)=B(w,x)^2$ 唯一确定。

非平凡实空间上的对称形式满足反向 Cauchy–Schwarz 不等式 $0<=B(y,y) => B(x,x)B(y,y)<=B(x,y)^2$ 时称为双曲型；这等价于它在某个超平面上半负定，有限维时也等价于正惯性指数至多为一。实洛伦兹等距的复特征根成倒数对，单位圆外至多有一个且为单根；若保持未来锥的整系数等距在单位圆外的根有单位圆上的伽罗瓦共轭，则其实部为 Salem 数。有限域 $bb(F)_q$ 上，$r$ 维非退化交替空间中 $d$ 维各向同性子空间的数目，由参数为 $r/2,d$ 的 $q^2$-高斯二项式系数与 $product_(j=0)^(d-1)(q^(j+1)+1)$ 之积给出。

#proposition[Dyson 演化与物理内积][设 $H,L$ 为复 Hilbert 空间，$Omega(t):H -> L$ 在开区间上可微且可逆。记上标 $dagger$ 为伴随，并令 $Theta(t)=Omega(t)^dagger Omega(t)$、$Sigma(t)=upright("i")Omega(t)^(-1)dot(Omega)(t)$。若 $frak(h)(t)$ 自伴，且 $G(t)=Omega(t)^(-1)frak(h)(t)Omega(t)-Sigma(t)$，则 $G(t)^dagger Theta(t)-Theta(t)G(t)=upright("i")dot(Theta)(t)$，故演化 $upright("i")dot(psi)(t)=G(t)psi(t)$ 保持物理内积 $lr(chevron.l phi(t), Theta(t)psi(t) chevron.r)$。对拉回观测量 $A(t)=Omega(t)^(-1)frak(a)Omega(t)$，有 $upright("i")dot(A)(t)=A(t)Sigma(t)-Sigma(t)A(t)$。]

#proof[正规形先分裂根基并在非退化商空间取辛基，再提升到原空间；整数情形反复约化双曲对。Witt 延拓把给定子空间及其正交补化为适配基，换位再将双曲对逐对送到标准位置。双曲型等价由负半定超平面上的分解与极化得到，各向同性计数按维数分层。Dyson 情形对物理内积求导并代入度量交织恒等式，拉回观测量的方程则由逆映射求导法则得到。]

Rota 基猜想要求：对每个 $i$ 给定一组基 $B_i$ 后，存在置换 $sigma_i$，使对每个 $j$，从各 $B_i$ 取第 $sigma_i(j)$ 个向量所得的族为基。该断言在指标集至多含一个元素时对任意半环成立，域上的二阶情形也成立；$bb(Z)^2$ 上，标准基与坐标矩阵为 $mat(delim: "(", 2, 3; 3, 5)$ 的基给出反例。在 $bb(F)_2^4$ 的点积形式下，所有等距自同构都固定 $(1,1,1,1)$，故把 $(1,1,0,0)$ 映到它的直线等距嵌入不能延拓。

== 双线性映射与特征多项式的结构

设 $R$ 为交换半环，$V$、$N$ 为 $R$-模。二元多重线性映射 $V^2 -> N$ 与 $R$-双线性映射携带同样的数据：双线性映射 $B$ 给出 $v |-> B(v_0, v_1)$，反之多重线性映射 $m$ 给出 $(x,y) |-> m(x,y)$，二者互为逆并构成线性同构。

#definition[对称与交替双线性映射][双线性映射 $B$ 称为对称的，若对一切 $x,y$ 有 $B(x,y)=B(y,x)$；称为交替的，若对一切 $x$ 有 $B(x,x)=0$。这两类映射分别构成双线性映射模的子模。]

结合二阶外幂，线性映射 $Lambda_R^2 V -> N$ 与交替双线性映射典范同构：$f$ 对应于 $(x,y) |-> f(x and y)$，反向则把交替双线性映射扩张到外幂上。$bb(Z)^2$ 上的行列式配对是交替子模中的非零元，标准点积属于对称子模却不交替。

#theorem[外幂的谱][设 $K$ 为域，$f$ 是有限维 $K$-空间 $V$ 的自同态，其特征多项式分裂。则存在一组基使 $f$ 的矩阵为上三角矩阵。若 $lambda_1, dots, lambda_n$ 是 $f$ 的特征根（计重数），则外幂自同态 $Lambda^p f$ 的特征根恰为一切乘积 $product_(i in s) lambda_i$，其中 $s$ 取遍 $p$ 元子集并计重数。特别地，$Lambda^p f$ 的特征多项式也分裂。]

#proof[对维数归纳，取特征向量并对商空间应用归纳假设即得上三角化。外幂的基由基向量的 $p$ 元子集给出，上三角矩阵在该基下仍为上三角，对角元为原对角元之积，于是读出全部特征根。]

#theorem[Kronecker 构造与 Sylvester 算子][设 $R$ 为交换环，$A$、$B$ 为方阵。Kronecker 差 $A times.o 1 - 1 times.o B$ 的行列式等于 $op("Res")(chi_A,chi_B)$，Kronecker 和的特征多项式为 $op("Res")_X(chi_A(X),chi_B(T-X))$，而 $A times.o B$ 的特征多项式只通过 $chi_A$、$chi_B$ 及两个阶数依赖于 $(A,B)$。Sylvester 算子 $X |-> A X - X B$ 的行列式同为 $op("Res")(chi_A,chi_B)$，且它在矩阵空间上可逆当且仅当 $chi_A$ 与 $chi_B$ 互素。]

#proof[在整环上先取代数闭包并三角化，此时三种构造的特征根分别为 $alpha beta$、$alpha+beta$、$alpha-beta$，结式公式由此读出；一般交换环的情形由整环上的泛矩阵恒等式特化得到。Sylvester 算子的可逆性则由结式为单位元与互素性等价推出。]

#proposition[系数的迹公式][设 $f$ 是秩为 $n$ 的有限自由 $R$-模 $M$ 的自同态，则
$ chi_f = sum_(k=0)^n (-1)^k op("tr")(Lambda_R^k f) X^(n-k) $
对有限生成投射模，反向特征多项式 $det(1-X f)$ 的第 $k$ 个系数等于 $(-1)^k$ 乘以 $Lambda_R^k f$ 的迹。又若 $A$ 为方阵，则主对角线及以下各元为 $op("tr")(A^(i-j+1))$ 的 $m$ 阶下 Hessenberg 矩阵，其行列式等于 $(-1)^m m!$ 乘以 $det(1-X A)$ 的第 $m$ 个系数。]

Faddeev–Le Verrier 矩阵 $B_m (A)=sum_(k<=m) lr([X^k])det(1-X A) dot A^(m-k)$ 满足递推 $B_(m+1) (A)=A B_m (A)+lr([X^(m+1)])det(1-X A) dot 1$，并在 $m$ 不小于矩阵阶数时为零；它与 $A$ 的中心化子、矩阵转置及环同态相容。$A$ 的行列式为单位元时，Cayley–Hamilton 逆多项式给出 $A^(-1) in R[A]$。主子式之和则给出另一种展开：$chi_A$ 的第 $n-k$ 个系数等于 $(-1)^k$ 乘以一切 $k$ 阶主子式之和。

#theorem[极小多项式的整除与平方自由性][设 $K$ 为域，$f$ 为有限维 $K$-空间 $V$ 的自同态，记 $mu_f$、$chi_f$ 为其极小多项式与特征多项式，并令 $n=op("dim")_K V$。则 $chi_f divides mu_f^n$，更精确地 $chi_f divides mu_f^(n+1-op("deg")(mu_f))$；二者有相同的不可约因子，因而在任何域扩张中有相同的根。$f$ 半单当且仅当 $mu_f$ 无平方因子，而 $chi_f$ 无平方因子当且仅当 $f$ 既半单又循环。]

#proof[取向量 $v$ 使其 Krylov 零化理想为 $(mu_f)$，则 $f$ 在 $K_f(v)$ 上的限制以 $mu_f$ 为特征多项式；再反复使用短正合列上特征多项式的乘法性即得整除关系。根的比较来自 $mu_f$ 整除 $chi_f$ 与 Cayley–Hamilton，平方自由部分则由广义特征空间在 $mu_f$ 的根重数处稳定推出。]

沿短正合列，特征多项式、反向特征多项式与行列式都相乘，对直和与有限乘积亦然。循环自同态由一个向量生成：有限维空间上存在极小多项式为 $p$ 的循环自同态，当且仅当 $p$ 首一且 $op("deg") p=op("dim")_K V$；此时商 $K[X] slash (p)$ 与 $V$ 典范同构，该自同态在 Krylov 基下的矩阵是 $p$ 的友矩阵，两个循环自同态相似当且仅当极小多项式相同。

不变子空间带有自己的极小多项式，即零化该子空间的首一最低次多项式，并整除 $A$ 的极小多项式与特征多项式。若 $U$ 为 $A$-不变子空间，$W$ 为 $A^T$-不变子空间，且二者关于点积正交，则 $A$ 限制在 $U$ 上与 $A^T$ 限制在 $W$ 上的特征多项式之积整除 $chi_A$；取 $W=U^perp$ 时等号成立，极小多项式也有相应的乘积整除。

#corollary[反对易与实闭域上的分解][设 $f$、$g$ 是无 $2$-挠交换环上自由模的自同态，$f g=-g f$ 且 $g$ 可逆。则 $chi_f (-X)=(-1)^n chi_f (X)$，其中 $n$ 为秩；与 $n$ 奇偶性不同的系数全为零，故 $n$ 为奇数时 $f$ 不可逆。又若 $K$ 为实闭域，则特征多项式分解为一次因子与判别式为负的首一二次因子之积；奇数维空间上的自同态必有特征值，正维数时总有一维或二维的不变子空间。]

四分之一转动 $(x,y) |-> (-y,x)$ 的特征多项式为 $X^2+1$，它既无特征值也无一维不变子空间，故二维界不可改进。行常矩阵 $M$ 的第 $i$ 行恒为 $m_i$，它是秩至多一的外积，满足 $M^(k+1)=(sum_i m_i)^k M$，特征多项式为 $X^(n-1)(X-sum_i m_i)$；阶数至少为二时其行列式为零，整环上它幂零当且仅当元素之和为零。

== Clifford 代数的结构、积分与矩阵模型

#definition[Clifford 代数][
设 $R$ 为交换环，$M$ 为 $R$-模，$Q$ 为 $M$ 上的二次型。$op("Cl")(M,Q)$ 是由线性映射 $iota:M -> op("Cl")(M,Q)$ 生成的结合幺代数，满足 $iota(v)^2=Q(v)1$。主对合 $sigma$ 满足 $sigma(iota(v))=-iota(v)$，其不动部分与反不动部分分别称为偶部和奇部；反演 $tau$ 反转乘积次序。按生成元乘积的长度定义字滤。
]

若双线性型 $B$ 满足 $B(v,v)=-Q(v)$，则换型给出线性同构
$ Phi_B: op("Cl")(M,Q) arrow.l.r.double Lambda_R(M) $
并保持奇偶分次，毋须 $2$ 可逆。自由模上总可取上三角提升，故标量映射和 $iota$ 均为单射。给定线性序基 $b$，将外代数的有序子集基拉回即得 Clifford 代数的基；秩为 $n$ 时字滤在第 $n$ 层稳定，其自由秩为 $2^n$。当 $2$ 可逆时，按序排列的生成元乘积给出 PBW 基；特征非 $2$ 的域上，子空间包含诱导的代数映射为单射，每个元素均落在某个有限维子空间生成的子代数中。

分裂双曲平面 $H$ 由 $q_H(x_0,x_1)=x_0^2-x_1^2$ 给出。若 $2$ 可逆，则
$ op("Cl")(Q perp H) arrow.l.r.double op("Mat")_2(op("Cl")(Q)) $
其正、负生成元给出互补正交幂等元
$ p_(+)=frac(1,2)(1+e_(-)e_(+)), quad p_(-)=frac(1,2)(1-e_(-)e_(+)) $
在特征非 $2$ 的代数闭域 $bb(F)$ 上，偶数维非退化二次空间具有标准正交标架，其 Clifford 代数同构于 $op("Mat")_(2^k)(bb(F))$。无限维非退化二次空间的 Clifford 代数局部为矩阵代数：每个有限子集包含于某个这样的幺子代数中，且每个 $k>=1$ 均出现。

为统一处理特征 $2$，记 $B_Q$ 为 $Q$ 的极化型。辛极化标架是满足
$ B_Q(e_i,f_j)=delta_(i j), quad B_Q(e_i,e_j)=B_Q(f_i,f_j)=0 quad (i != j) $
的两族向量。置 $z_i=iota(e_i)iota(f_i)$，并以
$ x star y=x+y-2x y, quad c diamond d=c+d-4c d $
分别折叠各平面的 $z_i$ 与 $Q(e_i)Q(f_i)$，得到 $z$ 与 Arf 标量 $Delta$。这些平面元素两两交换，$z$ 属于偶部中心并满足 $z^2-z+Delta 1=0$；在辛极化基下还有 $z iota(v)=iota(v)(1-z)$。

#theorem[中心化子定理][
设 $bb(F)$ 为特征非 $2$ 的域。若 $U$ 是有限维非退化偶数维子空间并取正交基，则其在 $op("Cl")(V,Q)$ 中的中心化子为
$ op("Cent")_(op("Cl")(V,Q))(op("Cl")(U))=op("Cl")_0(U^perp)+omega op("Cl")_1(U^perp) $
右边为直和，其中 $omega$ 是 $U$ 的生成元的有序乘积。特别地，若全空间有正交基且各基向量的二次型值非零，则偶部的中心化子由体积元生成，维数非零时为二维。
若 $R$ 为特征 $2$ 的交换环并有任意半秩的辛极化基，则
$ Z(op("Cl")_0)=R[z]=op("Cent")_(op("Cl"))(op("Cl")_0), quad Z(op("Cl"))=R $
其中 $Z$ 表示中心；在特征 $2$ 的域上，正半秩时该中心化子的维数为 $2$。
]
#proof[
正交基下，生成元穿过 $U$ 中元素时只改变 $U^perp$ 中生成元的奇偶，故中心化子由所列两项穷尽。特征 $2$ 时，平面元素彼此交换，折叠运算的判别式恒等式给出 $z$ 的二次关系，再用辛极化坐标展开即可确定中心与中心化子。
]

在特征 $2$ 的整环上，等距变换使 $Delta$ 相差一个 Artin–Schreier 元素，因而得到 Arf 不变量，它在正交直和下可加。正交群带有取值于二元群的 Dickson 方向特征，可逆范数向量的反射取非平凡值；在 $bb(F)_2$ 上，它区分极化型相同而不同距的两个二元型。

设有限自由模有有序基 $b$，记 $B_b$ 为 $-Q$ 的上三角双线性提升，并定义
$ op("Ber")_(Q,b)(x)=op("top")_b(Phi_(B_b)(x)) $
即换型后外代数的顶次系数。

#theorem[Berezin–Clifford 积分][
该定义与双线性提升的选择无关。它在低于 $n$ 的滤层以及奇偶次数不等于 $n$ 模 $2$ 的齐次元上为零，并且
$ op("Ber")_(Q,b)(product_(i=1)^n iota(v_i))=op("det")_b(v) $
此公式与 $Q$ 无关。主对合与反演分别给出因子 $(-1)^n$ 与 $(-1)^(binom(n,2))$，换基时则按相应行列式缩放。若秩 $n$ 为偶数，则对奇偶次数为 $p,q$ 的齐次元有
$ op("Ber")_(Q,b)(x y)=(-1)^(p q)op("Ber")_(Q,b)(y x) $
故其为超迹；若 $n$ 为奇数，则它是整个 Clifford 代数上的循环迹。
]
#proof[
换型保持滤与奇偶分次，外代数顶次系数在换基时按行列式缩放。交换齐次乘积只产生 Koszul 符号，因而得到偶数秩的超迹公式与奇数秩的循环迹公式。
]

特别地，秩为 $2$ 且 $2!=0$ 时该积分不是循环迹，而秩为 $1$ 时它给出非零的奇循环迹。

实内积空间取二次型 $Q(x)=chevron.l x,x chevron.r$。记双向量为 $beta(x,n)$；对单位向量 $n$，
$ beta(x,n)iota(n)=iota(x-chevron.l x,n chevron.r n) $
即右乘 $iota(n)$ 将双向量降为正交投影的向量像，而且所有 $(iota(x)iota(n))^p iota(n)$ 仍属于向量部分。三维欧氏情形中，体积元给出向量与双向量的对偶，半交换子与纯双向量提供相应的几何乘积。

若实二次空间有正交基且 $Q(b_i)in lr(\{1,-1\})$，则其子集基元的 $bb(Z)$-张成是限制在整数格上的整二次型 Clifford 代数。复化后，由子集基元及其 $i$ 倍张成的复整数子环同构于实整数子环与 $bb(Z)[i]$ 的张量积。有限指标集时，复单项群的阶为 $2^(abs(I)+2)$；模去 $1+i$ 后所得商环交换，而当 $abs(I)>=2$ 时存在无限阶非平凡幂幺单位。

#example[Dirac 矩阵模型][
对 $bb(R)^(2k)$ 上的负定二次型
$ q_k(x)=-sum_(j=1)^(2k)x_j^2 $
存在矩阵 $Gamma_j in op("Mat")_(2^k)(bb(C))$，其元素均为高斯整数，且
$ Gamma_j^2=-I_(2^k), quad Gamma_j Gamma_l=-Gamma_l Gamma_j quad (j != l) $
它们斜厄米，并给出
$ op("Cl")_(bb(C))(q_k) arrow.l.r.double op("Mat")_(2^k)(bb(C)) $
在四维闵可夫斯基符号 $(+,-,-,-)$ 下，Dirac 矩阵满足
$ gamma^mu gamma^nu+gamma^nu gamma^mu=2eta^(mu nu)I_4, quad (x_mu gamma^mu)^2=eta(x,x)I_4 $
对仿射核 $K=i alpha xi_mu gamma^mu+beta I_4$ 与其 Dirac 伴随组成的闭链矩阵 $H$，有
$ op("charpoly")_X(H)=((X-b)^2-Delta)^2 $
其中 $b,Delta$ 分别为其实标量系数与谱判别式。自由有质量 Dirac 哈密顿量
$ H_D(m,k)=gamma^0(sum_(j=1)^3 k_j gamma^(j+1)+m I_4) $
满足
$ H_D(m,k)^2=(sum_(j=1)^3 k_j^2+m^2)I_4 $
]

== 列有限无限矩阵与下三角 Toeplitz 代数

设 $I$ 为集合，$R$ 为含幺结合环。对于 $I times I$ 矩阵 $A=(A_(i j))$，以下几类有限性条件控制矩阵乘法的定义域。

#definition[支撑有限性与矩阵环][
若对每个 $j in I$，集合 $lr(\{ i in I | A_(i j) != 0 \})$ 有限，则称 $A$ 为列有限矩阵；若对每个 $i in I$，集合 $lr(\{ j in I | A_(i j) != 0 \})$ 有限，则称 $A$ 为行有限矩阵；若 $lr(\{ (i,j) in I times I | A_(i j) != 0 \})$ 有限，则称 $A$ 具有有限支撑。相应矩阵类分别记作
$ cal(M)_"cf"(I,R), quad cal(M)_"rf"(I,R), quad cal(M)_"rc"(I,R), quad cal(M)_0(I,R). $
其中 $cal(M)_"rc"$ 同时行有限且列有限。矩阵乘法由
$ (A B)_(i j) = sum_k A_(i k) B_(k j) $
给出；列有限类与行有限类分别构成含幺结合环，双向有限类是其含幺子环，而有限支撑类构成不一定含幺的子环。
]

对于 $A in cal(M)_"rf"(I,R)$ 及任意族 $x:I -> R$，定义
$ (A x)_i = sum_k A_(i k)x_k. $
由于第 $i$ 行只有有限多个非零元，此和有限；矩阵乘积恰好对应这些作用的复合。设 $I=bb(N)$，若 $i<j$ 时 $A_(i j)=0$，则称 $A$ 为下三角矩阵。下三角行有限矩阵构成含幺子环，记为 $cal(L)(bb(N),R)$。取首 $T times T$ 主子矩阵的截断映射 $tau_T$ 是含幺环同态，因而互逆矩阵的各阶截断仍互逆。

给定序列 $a:bb(N) -> R$，其下三角 Toeplitz 矩阵定义为
$ "Tpl"(a)_(i j) = cases(a_(i-j) & "若" j <= i, 0 & "若" i < j). $
它的每一行只有有限多个非零元，故属于 $cal(M)_"rf"(bb(N),R)$。

#theorem[列有限矩阵的自同态表示][
有限支撑函数组成自由 $R^"op"$-模 $I ->_0 R^"op"$，且有典范含幺环同构
$ cal(M)_"cf"(I,R) tilde.eq op("End")_(R^"op")(I ->_0 R^"op"). $
其标准基由各坐标函数组成。若 $R^"op"$ 满足强秩条件，则该自由模的秩等于 $I$ 的基数。
]
#proof[
把矩阵的第 $j$ 列视为第 $j$ 个标准基向量的像。列有限性保证有限支撑向量的像仍具有有限支撑；反之，自同态作用于每个标准基向量所得的像具有有限支撑，从而给出列有限矩阵。矩阵乘积对应自同态的复合，而标准基给出秩的结论。
]

#theorem[Toeplitz 矩阵的乘法与可逆性][
对任意序列 $a,b:bb(N) -> R$，有卷积公式
$ "Tpl"(a)"Tpl"(b) = "Tpl"(c), quad c_k = sum_(j=0)^k a_(k-j)b_j. $
特别地，若 $R$ 交换，则任意两个下三角 Toeplitz 矩阵交换。设 $K$ 为除环，$a:bb(N) -> K$，递归定义
$ b_0=a_0^(-1), quad b_(k+1)=-a_0^(-1)sum_(j=0)^k a_(k+1-j)b_j. $
若 $a_0 != 0$，则
$ "Tpl"(a)"Tpl"(b)=1, $
且这是唯一的右逆；因此 $cal(M)_"rf"(bb(N),K)$ 中的 $"Tpl"(a)$ 可逆，当且仅当 $a_0 != 0$。
]
#proof[
下三角性把乘积中第 $k$ 条下对角线的系数限制为有限卷积。递归式逐项解出右逆的各系数，故右逆唯一；非零元在除环中可逆，而 $a_0=0$ 时主对角元不可能成为单位。
]

对 $i,j in I$ 与 $a in R$，令 $e_(i j)(a)$ 为仅在 $(i,j)$ 处取值为 $a$ 的矩阵单位。每个有限支撑矩阵都是有限多个这样的矩阵单位之和。有限支撑类 $cal(M)_0(I,R)$ 是 $cal(M)_"rc"(I,R)$ 的双边理想。对固定的 $k$，恒等式
$ A=e_(k k)(1_R)A+A e_(k k)(1_R) $
成立，当且仅当所有满足 $i != k$ 且 $j != k$ 的项以及 $A_(k k)$ 均为零。

记 $[v,x]=v x-x v$。若 $v in cal(M)_"rc"(I,R)$，则
$ lr([v,cal(M)_0(I,R)]) subset cal(M)_0(I,R). $
反之，对 $v in cal(M)_"cf"(I,R)$，有
$ lr([v,cal(M)_0(I,R)]) subset cal(M)_"rc"(I,R) quad <=> quad v in cal(M)_"rc"(I,R). $
特别地，在 $bb(N)$ 与 $bb(Z)$ 上，
$ cal(M)_0(bb(N),bb(Z)) subset cal(M)_"rc"(bb(N),bb(Z)) subset cal(M)_"cf"(bb(N),bb(Z)) $
且两处包含均为严格包含。

#example[差分算子与边界现象][
在任意含幺结合环中，令
$ a=(1,-alpha,0,dots), quad b=(1,alpha,alpha^2,dots), $
则 $"Tpl"(a)"Tpl"(b)=1$。类似地，令 $u=(1,-1,0,dots)$、$v=(1,2,3,dots)$，则 $"Tpl"(u)^2"Tpl"(v)=1$。在 $bb(Q)$ 上，序列为 $(0,1,0,dots)$ 的单侧下移位主对角元为零，因而不可逆；而 $bb(Z)$ 上的全一下三角 Toeplitz 矩阵虽行有限，却不是列有限矩阵。
]

== 行列式的展开、复合与结构公式

设 $R$ 为交换环。有限线性有序指标集上的子矩阵 $A_(I,J)$ 均按递增次序编号，$epsilon(I)$ 为 $I$ 与其补集洗牌成全序的符号，$cal(P)_k(beta)$ 为 $beta$ 的 $k$ 元子集族。$p$ 阶复合矩阵 $C_p(A)$ 按字典序以 $p$ 元子集为行列指标，其 $(I,J)$ 元为 $op("det") A_(I,J)$。

#theorem[展开与乘法公式][
若 $A$ 的指标集 $beta$ 有 $n$ 个元素，$H$ 为 $k$ 元列集，则
$ op("det") A = epsilon(H) sum_(I in cal(P)_k(beta)) epsilon(I) op("det") A_(I,H) op("det") A_(I^c,H^c). $
若 $A$ 为 $alpha times beta$ 矩阵，$B$ 为 $beta times alpha$ 矩阵，其中 $beta$ 有限且 $alpha$ 有 $n$ 个元素，则
$ op("det")(A B) = sum_(S in cal(P)_n(beta)) op("det") A_(alpha,S) op("det") B_(S,alpha). $
对有限集 $iota$ 上的函数 $f_i,g_j:iota -> R$，Andreief 恒等式为
$ sum_(k in iota^n) op("det") lr([f_i(k_j)]) op("det") lr([g_j(k_i)]) = n! op("det") lr([sum_(x in iota) f_i(x)g_j(x)]). $
]
#proof[前两式按排列的像集分组；Andreief 再将单射元组唯一分解为递增元组与排列。若各 $f_i,g_j$ 在 $bb(C)$ 上平方可和，则无穷和也无条件收敛，递增与无序情形分别给出右端及其 $n!$ 倍。]

零块大小之和超过阶数时，行列式为零；等于阶数时，它化为两个互补子式的乘积并带洗牌符号。Cullis 矩形行列式是全部最大行子式的符号和，方阵时即普通行列式。

对分块矩阵 $M=mat(delim: "(", A, B; C, D)$，令
$ op("BM")(A,B,C,D)=op("det")(A)D-C op("adj")(A)B. $

#theorem[凝聚恒等式][
若 $A$ 为 $p$ 阶方阵，$D$ 为 $q$ 阶方阵，则
$ op("det")(A) op("det")(op("BM")(A,B,C,D)) = op("det")(A)^q op("det")(M). $
当 $q>=1$ 时，无需任何可逆性假设即有
$ op("det")(op("BM")(A,B,C,D)) = op("det")(A)^(q-1) op("det")(M). $
对 $(m+2)$ 阶矩阵 $A$，记删去首末行列所得的内部核为 $A_"core"$，并以 $A^((i,j))$ 表示删去第 $i$ 行、第 $j$ 列的子式，则
$ op("det") A_"core" op("det") A = op("det") A^((m+1,m+1)) op("det") A^((0,0)) - op("det") A^((m+1,0)) op("det") A^((0,m+1)). $
]
#proof[先在 $op("det")(A)$ 可逆时作 Schur 补消元，再清除分母；所得多项式恒等式遂推广到任意交换环。Desnanot–Jacobi 公式由连续的 Laplace 展开得到。]

三阶 Dodgson 凝聚与三对角连续式递推是上述公式的特例。

#theorem[Sylvester–Franke 复合行列式律][
若 $1<=p<=n$，则
$ op("det")(C_p(A)) = op("det")(A)^binom(n-1,p-1). $
由互补子式与洗牌符号组成的矩阵是 $C_p(A)$ 的双侧伴随；特别地，$C_p(A)$ 可逆当且仅当 $A$ 可逆。
]
#proof[伴随关系由 Binet–Cauchy 乘法性与成对 Laplace 展开得到；行列式律则由外幂的基变换公式推出。]

其无坐标形式给出外幂自同态的行列式律以及张量积自同态的行列式乘法公式。

在域 $K$ 上，令 Cauchy 矩阵 $cal(C)(x,y)_(i,j)=(x_i+y_j)^(-1)$。广义 Vandermonde 矩阵定义为 $V(c,e)_(i,j)=c_i^(e_j)$。若 $mu_j$ 是 Young 图 $mu$ 的第 $j$ 行长度，且 $mu$ 至多有 $M$ 行，则其倒序 beta 数为 $beta_i=mu_(M-1-i)+i$；令 $e_0=(0,1,dots,M-1)$。若 $p_0,dots,p_(M L-1)$ 首一且 $p_n$ 的次数恰为 $n$，则以 Hasse 导数 $D_H^l p_n(x_r)$ 为元的矩阵记为 $W(p,x)$。

#theorem[经典结构行列式][
若所有 $x_i+y_j$ 均非零，则
$ op("det") cal(C)(x,y) = frac(product_(1<=i<j<=n)(x_j-x_i)(y_j-y_i), product_(i=1)^n product_(j=1)^n(x_i+y_j)). $
在任意交换环上，若 $mu$ 至多有 $M$ 行，则
$ op("det") V(z,beta(mu)) = s_mu(z) op("det") V(z,e_0). $
对节点 $x_1,dots,x_M$ 及完备首一多项式族 $p_n$，有
$ op("det") W(p,x) = product_(1<=r<s<=M)(x_s-x_r)^(L^2). $
]
#proof[Cauchy 公式用单位三角消元归纳；Schur 商由交错式恒等式得到；Hasse 公式则由系数矩阵的三角性及完备首一族的基不变性得到。]

于是 Cauchy 矩阵非奇异当且仅当 $x,y$ 均单射；差分形式由 $y -> -y$ 得到，逆矩阵有节点乘积的显式公式。特征零时，Hilbert 矩阵满足
$ op("det") H_n = product_(i=0)^(n-1) frac((i!)^3,(n+i)!). $
实正且严格递增的节点与指数给出正的广义 Vandermonde 行列式。Toeplitz–Hessenberg 行列式由 Trudi 公式按正合成求和，$a_0=1$ 时得到 Brioschi 公式；二项式环上的移位二项式矩阵行列式恒为 $1$。分层树单项式矩阵在整环上非奇异，当且仅当每层兄弟顶点的标签两两不同。

在 $2$ 可能为零因子的交换环上，交替矩阵满足 $M^T=-M$ 且对角元全为零。以相应二形式在标准基上的 $m$ 次除幂外代数取值定义 $2m$ 阶矩阵的 Pfaffian。

#theorem[Pfaffian 的合同律与 Cayley 恒等式][
对任意 $2m$ 阶矩阵 $P$ 及交替矩阵 $M$，
$ op("Pf")(P^T M P)=op("det")(P) op("Pf")(M), quad op("Pf")(M)^2=op("det")(M). $
Pfaffian 对偶数阶分块对角和相乘；奇数阶交替矩阵的行列式为零。
]
#proof[除幂定义给出合同律和分块乘法；将匹配和展开与行列式展开比较即得 Cayley 恒等式。]

Grassmann 顶次数积分把配对指数映为 Pfaffian，双变量高斯积分则给出行列式；奇数维时相应积分恒为零。

在有限生成射影模上，Goldman 射影行列式沿短正合列相乘，并对分块上三角的非对角项及代数对偶不变。域上的伪行列式定义为
$ op("pdet")(A)=(-1)^(n-m_0(A)) lr([X^(m_0(A))]) chi_A(X), $
其中 $m_0(A)$ 是零特征值的代数重数。它等于非零特征值按重数之积，非奇异时即普通行列式，并可由正则化极限得到。结合环上的行序非交换行列式仍满足下 Hessenberg 递推，交换时与普通行列式一致。

#example[节点单射不可省略][
在 $bb(Q)$ 上取 $x=(1,1)$、$y=(0,1)$。所有 $x_i+y_j$ 均非零，但 $cal(C)(x,y)$ 有两行相同，故其行列式为零。
]

== 行列式的差商、循环与三对角结构

设 $R$ 为交换环，$s$ 为有限指标集，$x=(x_i)_(i in s)$。记 $cal(M)_d(s)$ 为支撑在 $s$ 上、大小为 $d$ 的多重集族，定义完全齐次对称函数
$ h_d(x;s)=sum_(M in cal(M)_d(s)) product_(i in M) x_i, $
其中乘积按重数计算。插入新节点时它满足 Pascal 型递推。在域 $K$ 上，对非空 $s$ 和非零节点，记 $x^(-1)=(x_i^(-1))_(i in s)$，可将次数延拓至整数：
$ overline(h)_d(x;s)=cases(h_d(x;s) & d>=0, (-1)^(abs(s)+1) product_(i in s)x_i^(-1) h_(-d-abs(s))(x^(-1);s) & d<=-abs(s), 0 & -abs(s)<d<0). $
该延拓满足倒数律
$ overline(h)_d(x;s)=(-1)^(abs(s)+1) product_(i in s)x_i^(-1) overline(h)_(-d-abs(s))(x^(-1);s). $
若节点两两不同，其 Lagrange 差商定义为
$ Delta_s(f;x)=sum_(k in s) frac(f(x_k), product_(l in s without \{k\})(x_k-x_l)). $

#lemma[差幂行列式][设 $x_0,dots,x_(n-1),y_0,dots,y_(n-1) in R$，并令 $M_(i j)=x_i^(j+1)-y_i^(j+1)$。则
$ op("det")(M)=sum_(sigma in S_n) op("sgn")(sigma) product_(i=0)^(n-1) product_(j=i)^(n-1)(x_(sigma(j))-y_(sigma(i))). $]

#proof[以基本对称函数作列组合，再沿末列展开；组合系数由插入节点时的 Pascal 递推给出。整个论证只使用交换环中的加法、乘法和符号，故不需要整环条件。]

对单项式有
$ Delta_s(t^m;x)=overline(h)_(m-abs(s)+1)(x;s). $
自然数指数的情形在 $m+1<abs(s)$ 时取零；整数指数的情形要求所有节点非零。多项式与 Laurent 多项式的差商随即按系数线性展开。

#theorem[Vandermonde 商恒等式][设 $x_0,dots,x_(n-1) in K$ 两两不同，$f_0,dots,f_(n-1):K->K$。记 $Delta_i$ 为节点 $x_0,dots,x_i$ 上的差商，并令
$ V(x)=(x_i^j)_(0<=i,j<n), quad D_(i j)=Delta_i(f_j;x), quad F_(i j)=f_j(x_i). $
则
$ op("det")(V(x)) op("det")(D)=op("det")(F). $
由于两两不同的节点使 Vandermonde 行列式非零，亦可将 $op("det")(D)$ 写成 $op("det")(F)/op("det")(V(x))$。]

#proof[对函数值矩阵逐列作差商消元，并利用差商关于节点的递推；所得消元矩阵与 Vandermonde 矩阵的乘积正是差商矩阵。]

对 $m>=1$，令 $W_m$ 为首行依次为 $binom(m,0),dots,binom(m,m-1)$ 的 $m$ 阶整数行循环矩阵的行列式。

#theorem[Wendt 行列式与 Lehmer 定理][若整环 $L$ 含有本原 $m$ 次单位根 $zeta$，则 $W_m$ 在 $L$ 中的像满足
$ W_m=product_(j=0)^(m-1)((1+zeta^j)^m-1). $
特别地，$W_m=0$ 当且仅当 $6 divides m$。]

#proof[循环行列式的谱分解把行列式化为各循环特征值上的多项式值，而二项式和等于 $(1+z)^m-1$。考察所得根的阶，分别得到 $2$ 与 $3$ 的整除条件。]

仍设 $R$ 为交换环。由上三角列参数 $p(j,i)$ 和次对角参数 $d_j$ 定义
$ H_n(p,d)_(i j)=cases(p(j,i) & i<=j, -d_j & i=j+1, 0 & "其他"). $
三对角矩阵记为
$ T_n(a,b,c)_(i j)=cases(b_i & i=j, c_i & i+1=j, a_j & i=j+1, 0 & "其他"). $
每个三对角矩阵都是上 Hessenberg 矩阵。

#theorem[Hessenberg 与三对角递推][若序列 $u$ 对所有 $0<=j<n$ 满足
$ u_(j+1)=sum_(i=0)^j product_(r=i)^(j-1)d_r p(j,i)u_i, $
其中空乘积取 $1$，则
$ op("det")(H_n(p,d))u_0=u_n. $
特别地，
$ op("det")(T_(n+2))=b_(n+1)op("det")(T_(n+1))-a_n c_n op("det")(T_n), $
初值为 $op("det")(T_0)=1$ 与 $op("det")(T_1)=b_0$。]

#proof[沿末列展开并归纳追踪各子式即得一般递推；三对角情形中展开式只剩两个非零项。]

次对角线恒为 $-1$ 时，上述三项递推给出 Euler 连分式连乘式，并在适当选取对角元与上对角元后给出两类 Lucas 序列。若 $a_s=sum_(r=0)^(m-1)p(s,r)a_(s-m+r)$，则前 $m$ 列在首行取初值、其余列取递推系数的单位次对角 Hessenberg 矩阵，其 $k$ 阶行列式等于 $a_(k-1)$。

定义对称最大指标矩阵
$ A_n(alpha)_(i j)=cases(0 & i=j, alpha_(op("max")(i,j)) & i!=j), $
并令 $C_n$ 为对角元为 $1$、第一条上对角线为 $-1$ 的单位上双对角矩阵。对三对角矩阵定义主元
$ d_0=b_0, quad d_(i+1)=b_(i+1)-frac(a_i c_i,d_i). $

#theorem[Bapat–Mikkawy 分解][令 $B_n(alpha)$ 为满足 $a_j=c_j=alpha_(j+1)$、对角元在 $i+1<n$ 时为 $-2alpha_(i+1)$ 且末项为 $0$ 的三对角矩阵。则
$ C_n A_n(alpha) C_n^T=B_n(alpha), quad op("det")(A_n(alpha))=op("det")(B_n(alpha)). $
若 $B_n(alpha)$ 的非末项主元均非零，则其行列式等于全部主元之积。在线性有序域上，若 $abs(beta_(i+1))=1$ 对所有 $i+1<n$ 成立，则相应非末项主元均满足 $abs(d_i)>1$，故该乘积公式无条件适用于 $A_n(beta)$。]

#proof[合同等式由相邻行、列作差直接验证，且 $op("det")(C_n)=1$。主元乘积来自逐次消元；单位非对角元情形则对主元递推作归纳估计。]

当 $d_i!=0$ 对所有 $i+1<n$ 成立时，令 $L_D$ 为次对角元 $a_j/d_j$ 的单位下双对角矩阵，$U_D$ 为对角元 $d_i$、上对角元 $c_i$ 的上双对角矩阵；类似地定义 Crout 因子 $L_C,U_C$。直接相乘得到
$ T_n=L_D U_D=L_C U_C=L_D D U_C, $
其中 $D$ 为对角元 $d_0,dots,d_(n-1)$ 的对角矩阵。对称情形遂有 $T_n=L_D D L_D^T$。

#theorem[三对角正定性判别][实对称三对角矩阵 $T_n(a,b,a)$ 正定，当且仅当其全部主元均为正，即 $d_i>0$ 对所有 $0<=i<n$ 成立。]

#proof[非零主元给出 $op("det")(T_(i+1))=d_i op("det")(T_i)$。正定矩阵的各阶顺序主子式均为正，故主元为正；反之，正主元给出对称 $L_D D L_D^T$ 分解，并由 Sylvester 判别推出正定性。]

== 维数、直和与线性自同态的结构

设 $R$ 为交换环，$M$ 为 $R$-模，$f in op("End")_R(M)$。对 $mu in R$ 与 $k in bb(N)$，置
$ E_mu^k(f) = op("ker")((f-mu op("id")_M)^k), quad I_mu^k(f) = op("im")((f-mu op("id")_M)^k) $。
再令 $E_mu^infinity(f)$ 为各 $E_mu^k(f)$ 的并，$I_mu^infinity(f)$ 为各 $I_mu^k(f)$ 的交。若 $E_mu^1(f) != 0$，称 $mu$ 为特征值；若 $E_mu^1(f) subset E_mu^infinity(f)$，称其为缺陷特征值；若它为特征值且二者相等，则称其为半单特征值。

若 $M=dot.o.big_(i in I)M_i$，称此式为内部直和分解；若 $U=dot.o.big_(i in I)(U inter M_i)$，称 $U$ 为齐次子模。对除环 $K$ 上的线性映射 $h:M->N$，若 $op("dim")_K(N/op("im")h)=1$，则称 $h$ 余秩一。

#lemma[直和与余秩][
设 $R$ 满足强秩条件，且 $M$ 为自由子模族的内部直和。则各分量的基合并为 $M$ 的基，且
$ op("rank")_R M = sum_(i in I) op("rank")_R M_i $，
其中右端按基数求和。若 $U$ 为齐次子模且各 $U inter M_i$ 均为自由模，则
$ op("rank")_R U = sum_(i in I) op("rank")_R(U inter M_i) $。
若 $y in N without op("im")h$，则 $h$ 余秩一当且仅当 $op("im")h+K dot y=N$。在交换域上，这又等价于 $op("dim")_K op("ker")h^*=1$；若 $M,N$ 有限维且维数相等，则还等价于 $op("dim")_K op("ker")h=1$。
]

对 $v in M$，定义 Krylov 子模
$ cal(K)_f(v)=op("span")_R lr(\{ f^n(v) | n in bb(N) \}) $。
若它等于 $M$，则称 $v$ 为循环向量，并称 $f$ 为循环自同态。多项式求值映射以 $p(f)(v)$ 为值，其核是 $v$ 的零化理想。

#theorem[多项式结构与 Fitting 分解][
若 $M$ 同时为诺特模和阿廷模，则对每个 $mu$ 存在指标 $n$ 使上述两滤链同时稳定，并且
$ M=E_mu^n(f) dot.o.big I_mu^n(f)=E_mu^infinity(f) dot.o.big I_mu^infinity(f) $。
若线性同构 $e$ 满足 $e f=g e$，则它把 $E_mu^k(f)$ 与 $I_mu^k(f)$ 分别送到对应的 $E_mu^k(g)$ 与 $I_mu^k(g)$；对直和族有
$ E_mu^k(dot.o.big_(i in I)f_i)=dot.o.big_(i in I)E_mu^k(f_i) $。
在有限维域空间 $V$ 上，$f$ 为循环自同态当且仅当
$ op("deg")mu_(K,f)=op("dim")_K V $，
也当且仅当 $mu_(K,f)=chi_f$；此时把 $V$ 视为 $K[X]$-模，有
$ V_f arrow.l.r.double K[X]/(mu_(K,f)) $，
且 $f$ 的中心化子为 $K[f]$。对有限个两两互素的多项式 $p_i$，
$ op("ker")((product_(i in s)p_i)(f))=dot.o.big_(i in s)op("ker")(p_i(f)) $；
若 $f$ 循环且 $d$ 整除 $mu_(K,f)$，则 $op("dim")_K op("ker")(d(f))=op("deg")d$。
]
#proof[核滤链上升而像滤链下降；在共同稳定处，移位自同态在稳定核上幂零、在稳定像上可逆，由此得到直和分解。循环向量的求值映射满射且其核由极小多项式生成；贝祖等式则给出互素多项式核的直和分解及相应维数公式。]

对偶与换基保持上述多项式结构。有限阶时
$ E_mu^k(f^*)=I_mu^k(f)^perp $；
若 $E_mu^k(f)$ 与 $I_mu^k(f)$ 互补，则限制映射给出
$ E_mu^k(f^*) arrow.l.r.double (E_mu^k(f))^* $。
记 $iota:R->A$ 为交换 $R$-代数的结构映射，$f_A$ 为标量扩张。若 $A$ 平坦，则
$ A times.o_R E_mu^k(f) arrow.l.r.double E_(iota(mu))^k(f_A) $；
忠实平坦性还可检测纯张量的归属、特征值及包含关系。有限维时，$mu$ 为缺陷特征值当且仅当
$ op("dim")_K E_mu^1(f)<op("mult")_mu(chi_f) $，
半单性则对应等号。

以下允许 $R$ 仅为结合环。给定线性函数 $phi:M->R$ 与 $v in M$，秩一自同态 $phi times.o v$ 作用为 $x$ 映到 $phi(x) dot v$。若 $R$ 交换且 $M$ 有限生成射影，则定义分裂无关的反向特征多项式
$ P_f(X)=op("det")_M^("proj")(op("id")_M-X f) $。

#theorem[秩一扰动与射影行列式][
秩一自同态满足
$ (phi times.o v)^(n+1)=phi times.o(phi(v)^n dot v) $。
扰动 $1-(phi times.o v)$ 可逆当且仅当 $1-phi(v)$ 为可逆元；若 $u=1-phi(v)$ 可逆，则其逆为 $1+phi times.o(u^(-1) dot v)$。在有限生成射影模上，
$ op("det")_M^("proj")(op("id")_M-phi times.o v)=1-phi(v), quad P_(phi times.o v)(X)=1-phi(v)X $。
若 $f:M->N$、$g:N->M$ 定义在有限生成射影模之间，则 $P_(g compose f)=P_(f compose g)$。
]
#proof[秩一算子的复合只改变函数或向量槽，因此其幂与可逆性都归结为标量自配对。射影行列式可在分裂后计算，而矩形恒等式保证所得结果与所选分裂无关。]

对 $Delta subset.eq op("End")_R(V)$，若每个向量都含于某个有限生成的 $Delta$-不变子模，则称 $Delta$ 局部有限；若其每个有限子集局部有限，则称其弱局部有限。若对每个向量及 $Delta$ 中的任意序列，某个正长度的前缀乘积 annihilates 该向量，则称 $Delta$ 局部幂零；若长度可对所有字统一选取，则称其一致局部幂零。有限局部幂零集必一致局部幂零，局部幂零集必弱局部有限；有限生成的局部幂零李子代数局部有限。在诺特环上，若 $Delta$ 与 $T$ 均局部有限且对每个 $F in Delta$ 都有 $T F-F T in Delta$，则 $Delta union lr(\{T\})$ 仍局部有限。

#corollary[三个自同构之和][
设 $G$ 为阿贝尔群。$G times G$ 的每个自同态，以及 $G^n$ 的每个自同态（$n>=2$），均可写成三个自同构之和。
]

例如，有限支撑序列空间上的右移是单射却余秩一；$bb(Q)[X]$ 上的求导局部有限，而乘以 $X$ 不局部有限。在 $bb(Z)$ 上取 $f=2op("id")$，模 $2$ 换基后零特征空间严格变大，说明平坦性不可省略；二阶若尔当块给出缺陷特征值，而恒等自同态在二维域空间上不是循环的。

== 内自同态与外代数

先设 $R$ 为环，$M$ 为左 $R$-模；外代数部分均假定 $R$ 交换。

#definition[不变子商与有限滤过][
设 $f in op("End")_R(M)$。若 $P,Q$ 为 $f$-不变子模，则它诱导
$ f_(M/P)(x+P)=f(x)+P, quad f_(Q/P)(x+(P inter Q))=f(x)+(P inter Q). $
滤过是子模链 $0=F_0 subset.eq F_1 subset.eq dots.h subset.eq F_n=M$。若 $f(F_i) subset.eq F_i$，称 $f$ 保持该滤过；若 $f(F_(i+1)) subset.eq F_i$，称其严格降阶；若对 $x in F_(i+1)$ 有 $f(x)-x in F_i$，称其幂幺。
]

在交换情形，这些诱导映射与加法、幂、标量及多项式求值相容。典范同构 $Q/(P inter Q) arrow.l.r.double (Q+P)/P$ 将子商映射变为商映射在 $(Q+P)/P$ 上的限制。

#lemma[滤过谱分解][
沿 $n$ 步滤过，严格降阶自同态满足 $f^n=0$。若 $f$ 保持滤过，且多项式 $p_i$ 零化第 $i$ 个分次自同态 $f_i$，则 $product_(i<n) p_i$ 零化 $f$。在域上的有限维情形，$f$ 的特征多项式是各 $f_i$ 特征多项式之积，迹为各迹之和，行列式为各行列式之积。
]
#proof[对滤过逐层归纳，子商上的零化子相乘便零化整体。取与滤过相容的基后，矩阵呈分块上三角形，故谱不变量按分次相乘或相加。]

幂幺自同态可逆。核链与像链的稳定指标分别记为 $op("asc")(f)$ 与 $op("dsc")(f)$；二者同时有限当且仅当 $f$ 是 Drazin 可逆的，此时指标相同，$M$ 分解为 $op("ker")(f^d)$ 与稳定像的直和。当 $2$ 可逆时，幂等元与对合通过 $2e-1$ 及 $(1+s)/2$ 对应；Cayley 变换 $cal(C)(f)=(1+f)(1-f)^(-1)$ 及其逆给出相应定义域间的双射。在交换情形，对任意双线性型，$cal(C)(f)$ 保型当且仅当 $f$ 斜伴随。

#definition[外代数的基本运算][
设 $V$ 为 $R$-模，记其外代数为 $Lambda(V)$，以 $epsilon_v$ 表示左乘一次生成元。对 $phi in V^*$，左内收缩 $iota_phi$ 是满足 $iota_phi(epsilon_v)=phi(v)$ 的降次运算；高次收缩由 $Lambda(V^*)$ 的泛性质延拓。欧拉算子 $E$ 在 $q$ 次齐次元上乘以 $q$。双线性型 $B$ 正交分级延拓为 $B_Lambda$。若 $V$ 有限自由、$B$ 非退化且 $op("vol"):Lambda^m V arrow.l.r.double R$ 为体积同构，则 Hodge 星由 $B_Lambda(x,star_(l,m-l)y)=op("vol")(x y)$ 唯一确定，并定义
$ Delta(B,op("vol"))=B_Lambda(op("vol")^(-1)(1),op("vol")^(-1)(1)). $
给定配对基及其生成元 $theta_i,bar(theta)_i$，Berezin 积分 $op("Int")_b$ 是依序作两个坐标收缩后取常数项。
]

若 $x,y$ 的次数分别为 $p,q$，则
$ x y=(-1)^(p q)y x. $
奇次齐次元的平方为零，偶次齐次元位于中心；高次收缩按次数降低，并与反转后的行列式配对一致。欧拉算子与 Lagrange 恒等式满足
$ E(epsilon_u omega)=epsilon_u omega+epsilon_u E(omega), quad epsilon_u iota_phi(omega)+iota_phi epsilon_u(omega)=phi(u)omega. $
对有限基 $b$ 还有 $E=sum_i epsilon_(b_i)iota_(b_i^*)$。外基的换基系数是过渡矩阵的子式，交叉符号控制外基乘积；在对称非退化时，$B_Lambda$ 的伴随性给出结合的左内乘。

#theorem[Berezin 行列式与 Hodge 星][
对有限指标集 $kappa$、配对基 $b$ 及矩阵 $A$，有
$ op("Int")_b lr(( product_(i in kappa) product_(j in kappa) (1-A_(i j)bar(theta)_i theta_j) ))=op("det")(A). $
若 $V$ 有限自由，$B$ 对称非退化，且 $k+l=m$，则 $Delta(B,op("vol"))$ 是单位，并且
$ Delta(B,op("vol"))star_(l,k)(star_(k,l)x)=(-1)^(k l)x, quad Delta(B,op("vol"))B_Lambda(star_(k,l)x,star_(k,l)y)=B_Lambda(x,y). $
]
#proof[Berezin 展开中只有排列项存活，其 Grassmann 符号恰给出行列式。Hodge 恒等式则由定义配对、顶次楔积的交错性以及非退化性唯一确定。]

相应的截断指数与复指数型恒等式也给出同一行列式。各次数的星算子拼成全代数上的线性自同构；秩二的洛伦兹型与欧氏型分别给出 $Delta=-1$、$star^2=op("id")$ 及 $Delta=1$、$star^2=-op("id"))$。

取四元基 $b$。固定 $v$ 的 $alpha$-平面由 $w mapsto v w$ 的像组成，$phi$ 的 $beta$-平面是 $iota_phi$ 在二次外幂上的核。以 $x_(i j)$ 记标准坐标，令
$ Q_b(x)=x_(01)x_(23)-x_(02)x_(13)+x_(03)x_(12). $
任意交换环上均有 $x x=2Q_b(x)op("vol")_b$，故纯楔积满足 $Q_b=0$；在域上，这一条件又等价于可分解性，非零 $phi$ 的整个 $beta$-平面均由此可分解。若 $2$ 可逆，秩四 Hodge 星把二次外幂正交直和分解为两个秩三的自对偶与反自对偶部分，并满足
$ 2Q_b(x)=B_(Lambda^2)(x_(+),x_(+))-B_(Lambda^2)(x_(-),x_(-)). $
坐标展开给出上述 Plücker 关系；例如 $b_(01)+b_(23)$ 是不可分解的自对偶双向量。

此外，在平方自由代数上令 $L$ 为乘以所有一次生成元之和。若 $2d<r$，特征零时 $L$ 在 $d$ 次部分单射；特征 $p$ 时其核由低 $p-1$ 次部分经 $L^(p-1)$ 的像组成，特别在 $d+1<p$ 时仍单射。顶次积分按自同态的行列式缩放，Künneth 纤维积分满足推拉公式，而 $Lambda(V) times.o_R L$ 带有满足超 Jacobi 恒等式的分次 Lie 括号。有限自由外代数是 Frobenius 代数，域上有限维时自内射；其增广理想幂零，socle 由顶次元刻画。齐次左理想必为双边理想，非平凡环上外单项式理想与下闭集族反序对应；初始子模与一般初始子模保持 Hilbert 函数，后者在 Zariski 开集上恒定，并在无限域上唯一且可达到。

== 外幂上的分解准则、余乘法与 Pfaffian 理论

设 $R$ 为交换环，$V$ 为 $R$-模，记外代数为 $Lambda(V)$，其 $d$ 次齐次部分为 $Lambda_R^d V$。对 $alpha in V^*$，对偶内乘 $i_alpha$ 是零二次型 Clifford 收缩在外幂上的限制；在纯楔上
$ i_alpha(v_0 and dots and v_r) = sum_(j=0)^r (-1)^j alpha(v_j) v_0 and dots and hat(v_j) and dots and v_r. $
这些内乘与左外乘关于行列式配对互为伴随，并满足分次导子规则、平方为零及反交换性。逐次内乘给出对偶外代数的作用；能写成若干向量之楔的齐次元素称为可分解的。

#theorem[Weitzenböck–Gautheron 判别准则][
设 $K$ 为任意域，$V$ 为有限维 $K$-向量空间，且 $r>=2$。则 $theta in Lambda_K^(r+1)V$ 可分解，当且仅当它满足 Weitzenböck 二次交换恒等式。若对偶向量 $beta_0,dots,beta_r$ 满足
$ chevron.l beta_0 and dots and beta_r, theta chevron.r=1, $
则归一化重构公式把 $theta$ 写成由带符号的对偶 $r$-向量内乘所得各因子的纯楔。
]
#proof[纯楔方向由删因子公式直接验证；反向利用归一化重构，并以下交换恒等式消去交叉项。]

条件 $r>=2$ 是锐利的：$r=1$ 时该二次恒等式对所有双向量恒成立。三向量 $theta$ 可分解，当且仅当对所有 $alpha,beta in V^*$ 都有
$ (i_alpha theta) and (i_beta theta)=0. $
特别地，外平方非零的双向量不可分解。

对非负整数 $p,q$，无洗牌余乘法
$Delta_(p,q):Lambda_R^(p+q)V -> Lambda_R^p V times.o Lambda_R^q V$
由配对外乘沿张量积映射下降得到，不需要在 $R$ 中除以阶乘。令 $I$ 为全部指标组成的有序集，则
$ Delta_(p,q)(v_0 and dots and v_(p+q-1)) = sum_(S subset.eq I, abs(S)=p) epsilon(S) v_S times.o v_(I without S), $
其中 $v_S$ 表示按递增次序取得的楔积，$epsilon(S)$ 是相应无洗牌排列的符号。它对线性映射自然，并满足余单位性、余结合性及 Koszul 分次余交换性；若 $mu_(p,q)$ 为外乘，则
$ mu_(p,q)(Delta_(p,q)(theta))=binom(p+q,p)theta. $

#proposition[余乘法对偶与 Laplace 展开][
在相应行列式配对下，对偶空间上的外乘与 $Delta_(p,q)$ 互为伴随。因而任意交换环上的 $(p+q)$ 阶矩阵沿前 $p$ 行或列与其余 $q$ 行或列的 Laplace 展开，均由互补主子式之积组成，并带有无洗牌符号。
]
#proof[在纯楔上按指标子集展开，再将张量积配对分解为两个行列式配对即可。]

自同态 $f$ 在外代数上诱导无穷小导子 $D_f$，其 $d$ 次部分记为 $D_f^d$；同时诱导乘法性的外幂映射 $Lambda^d f$。标准坐标下，后者由 $d$ 阶复合矩阵表示。

#theorem[Sylvester–Franke 迹公式][
设 $V$ 有有限基，其基数为 $n$，且 $1<=d<=n$。则
$ op("tr")(D_f^d)=binom(n-1,d-1)op("tr")(f). $
在次数零及 $d>n$ 时，相应迹均为零。
]
#proof[对由 $d$ 元子集组成的外幂基求对角系数；每个原基指标恰出现在 $binom(n-1,d-1)$ 个子集中。]

复合矩阵的行列式等于 $Lambda^d f$ 的行列式。若模的秩至少为 $k+1$，则 $Lambda^k f=upright("id")$ 当且仅当 $f$ 是标量自同态且其标量的 $k$ 次幂为一；自同构情形相同。最高次外幂上任意行列式为一的自同态均恒等，说明秩界是锐利的。

交替双线性形式 $omega$ 的 $m$ 次除幂给出 $Lambda_R^(2m)V$ 上的线性泛函 $D_m(omega)$；对有序基 $b$ 定义
$ op("Pf")_b(omega)=D_m(omega)(b_1,dots,b_(2m)). $
更一般地，对大小为 $L m$ 的有序基 $b$ 和 $omega in Lambda_R^L V$，超 Pfaffian $op("HPf")_(L,m)(b,omega)$ 由含首指标的 $L$ 元子集上的带符号坐标递推定义，同样不需要除以 $m!$ 或 $2$。记 $I_b$ 为顶次数外积分。

#theorem[超 Pfaffian 的阶乘恒等式][
若 $L$ 为正偶数，$b$ 为大小 $L m$ 的有序基，且 $omega in Lambda_R^L V$，则在交换环 $R$ 中有
$ m! op("HPf")_(L,m)(b,omega)=I_b(omega^m). $
]
#proof[将递推式按首块分组，并用补指标投影的顶积分公式计算其余各项。]

当 $L=2$ 时，超 Pfaffian 与矩阵 Pfaffian 一致。偶次数下成立行列式等变性
$ op("HPf")_(L,m)(b,Lambda^L f omega)=op("det")(f)op("HPf")_(L,m)(b,omega), $
并满足基变换律、指标反转不变性及可分解 $L$-向量的消失律。分块补投影与多项式幂展开进一步把相关顶积分化为后缀超 Pfaffian 的阶乘倍。

对 $2m$ 阶矩阵 $A$，以其严格上三角元构造交替双线性形式，即得特征无关的矩阵 Pfaffian。除幂的顶外积分解给出
$ D_m(omega)(v_1,dots,v_(2m))=op("Pf")_b(omega)op("det")_b(v). $
对交替矩阵还有合同公式
$ op("Pf")(B^T A B)=op("det")(B)op("Pf")(A), $
以及标量齐次性、首行展开、块对角乘法性和环同态自然性。

#theorem[Cayley 恒等式][
设 $R$ 为任意交换环，$A$ 为 $2m$ 阶交替矩阵，即 $A^T=-A$ 且对角元全为零。则
$ op("Pf")(A)^2=op("det")(A). $
]
#proof[比较除幂的顶外积分解与行列式的多线性展开，并将所得恒等式归结到泛交替矩阵。]

奇数阶交替矩阵的行列式在任意特征下均为零。特征二中，未经除幂修正的外幂平方可能恒为零，而 Pfaffian 仍非零；Cayley 恒等式中的零对角条件也不可省略。

对偶数元指标集 $S$，以 $A_S$ 表示相应主子矩阵，并定义主子 Pfaffian 为 $op("Pf")(A_S)$。泛交替矩阵的主子 Pfaffian 对严格上三角变量的偏导数，是删去相应两个指标后的带符号主子 Pfaffian。以补主子 Pfaffian 为下三角元构造的交替矩阵称为 Pfaffian 伴随矩阵 $op("Pfadj")(A)$；它满足
$ op("Pfadj")(A)A=op("Pf")(A)upright("id"), $
并给出任意行的余子式展开。

#theorem[Pfaffian 的 Jacobi 互补子式恒等式][
设 $G$ 为 $2(k+m)$ 阶交替矩阵，$S$ 与 $T$ 分别为前 $2k$ 个和后 $2m$ 个指标。若 $op("det")(G)$ 为单位，则
$ op("Pf")(G_S)=op("Pf")(G)op("Pf")((-G^(-1))_T). $
其普遍多项式版本以 Pfaffian 伴随矩阵代替逆矩阵，因而无需可逆性；按任意排列选取互补指标时还须加入排列符号。
]
#proof[将普遍伴随恒等式代入 $op("Pfadj")(G)=op("Pf")(G)G^(-1)$，再由 Cayley 恒等式取得所需单位性。]

在赋范域且 $2!=0$ 时，沿交替方向 $H$ 的 Fréchet 导数为
$ frac(1,2)op("tr")(op("Pfadj")(A)H). $
若 $A$ 可逆，代入伴随矩阵公式即得以 $op("tr")(A^(-1)H)$ 表示的 Jacobi 逆迹公式。

== 有限二次模、Witt 群与高斯子空间

#definition[有限二次模][
设 $A$ 为有限阿贝尔群，$b:A times A -> bb(Q)/bb(Z)$ 为对称双线性型。对子群 $H$ 令
$ H^perp = lr(\{ x in A | forall h in H, b(x,h)=0 \}) $，
并定义 $op("rad")(A)=A^perp$；根为零时称 $A$ 非退化。若 $q:A -> bb(Q)/bb(Z)$ 的极化形式为 $b$，则称 $(A,q)$ 为有限二次模。配对限制为零或 $q$ 在其上为零分别定义双线性迷向与二次迷向；满足 $H=H^perp$ 的相应子群称为拉格朗日子群，存在时称模为代谢的。若 $q(x)=0$ 仅在 $x=0$ 时成立，则称模为各向异性的；极大二次迷向子群 $H$ 的商 $H^perp/H$ 称为各向异性核。整数 $k$ 扭曲把 $(b,q)$ 换成 $(k b,k q)$，并记模 $8$ Gauss 和不变量为 $epsilon(A)$。
]

对有限阿贝尔群 $G$，在 $G times op("Hom")(G,bb(Q)/bb(Z))$ 上以评估配对定义典范双曲二次模 $H(G)$。在组合部分，设 $R$ 为半环，递归定义
$ binom(n,0)_q=1, quad binom(0,k+1)_q=0, quad binom(n+1,k+1)_q=q^(k+1)binom(n,k+1)_q+binom(n,k)_q $。
对有限除环 $F$ 及有限维左向量空间 $V$，记 $cal(G)_k(V)$ 为 $k$ 维子空间集，$Omega_k=bb(R)^(cal(G)_k(V))$。包含关系给出算子 $W_(j,k)$ 及其伴随 $W_(j,k)^*$；令 $U_(k,i)=op("im")(W_(i,k)^*)$，并递归定义谐波子空间 $cal(H)_(k,0)=U_(k,0)$ 与 $cal(H)_(k,i+1)=U_(k,i+1) inter cal(H)_(k,i)^perp$。以交为零为核的关联算子记为 $K_(s,k)$。

在复函数空间 $bb(C)^A$ 上赋予标准 Hermite 内积。令 $e(t)=exp(2 pi upright("i")t)$，定义
$ (C_A f)(x)=f(-x), quad (T_A f)(x)=e(q(x))f(x), quad (cal(F)_A f)(x)=sum_(y in A)e(-b(x,y))f(y), quad S_A=cal(F)_A/sqrt(abs(A)) $。

#lemma[正交结构][
对任意子群 $H,K$，有
$ (H+K)^perp=H^perp inter K^perp, quad (H inter K)^perp supset.eq H^perp+K^perp $；
若 $op("rad")(A) subset.eq H$，第二个包含取等。非退化时，正交补是子群格的反序对合，并给出 $A/H^perp$ 与 $H$ 的特征群、$H^perp$ 与 $A/H$ 的特征群之间的典范同构。非退化模之间的同态 $f$ 有唯一伴随 $f^*$，满足
$ b_A(f^*(y),x)=b_B(y,f(x)), quad op("ker")(f^*)=(op("im")(f))^perp, quad op("im")(f^*)=(op("ker")(f))^perp $。
若 $H$ 二次迷向，则 $H^perp/H$ 的子群与中间子群 $H subset.eq K subset.eq H^perp$ 保序对应，嵌套子商之间有典范等距。
]

#theorem[二次模的结构与 Weil 表示][
非退化二次模等距于某个 $H(G)$，当且仅当它有一对互补的二次拉格朗日子群。称 $A$ 与 $B$ Witt 等价，若 $A perp (-B)$ 代谢；非退化模 Witt 等价当且仅当其各向异性核等距，而模代谢当且仅当其各向异性核平凡。等价类以正交和为加法、形式变号为负组成阿贝尔群 $cal(W)$，其指数为 $8$，奇数阶模的类被 $4$ 零化；$epsilon$ 下降为满同态
$ epsilon:cal(W) -> bb(Z)"/"8 bb(Z) $，
其核非平凡且 $cal(W)$ 中有八阶元素。

对非退化 $A$，有 $S_A^2=C_A$ 及
$ T_A S_A T_A S_A T_A=e(epsilon(A)/8)S_A $。
这些关系给出辛群双覆盖的酉 Weil 表示；若 $4epsilon(A)=0$，该表示下降到 $"SL"(2,bb(Z))$。当 $A$ 被奇素数幂 $p^k$ 零化时，Bruhat 生成元关系使表示进一步经过 $"SL"(2,bb(Z)"/"p^k bb(Z))$；若 $2q=0$，则水平 $2$ 的主同余子群作用平凡。
]

#theorem[高斯计数与 Grassmann 极值][
在交换半环中，Cauchy 恒等式为
$ product_(i=0)^(n-1)(1+z q^i)=sum_(m=0)^n z^m q^(binom(m,2))binom(n,m)_q $，
并有相应的吸收、加权弱合成、$q$-Vandermonde 及反演公式。若 $abs(F)=q$、$n$ 为 $V$ 的维数，则
$ abs(cal(G)_k(V))=binom(n,k)_q $，
仿射 $k$-平坦的数目为 $q^(n-k)binom(n,k)_q$，而 $m times n$ 矩阵中秩为 $r$ 的数目为
$ binom(m,r)_q product_(i=0)^(r-1)(q^n-q^i) $。
Grassmann 格还具有保补双射。子空间格的 Möbius 系数在 $U subset.eq W$ 时为
$ mu(U,W)=(-1)^d q^(binom(d,2)) $，
其中 $d$ 为维数差；否则为零，并由此得到区间反演。

空间 $Omega_k$ 有正交谐波分解，$K_(k,k)$ 在 $cal(H)_(k,i)$ 上以
$ lambda_i=(-1)^i q^(k(k-i)+binom(i,2))binom(n-k-i,k-i)_q $
为特征值；Grassmann 邻接算子同样在谐波分量上对角化，并给出 Poincaré 不等式。因此，当 $1<=k$ 且 $2k<=n$ 时，$k$-一致交族满足
$ abs(cal(F))<=binom(n-1,k-1)_q $；
$2k<n$ 时等号仅由星族取得，$n=2k$ 时还包括超平面余星族，而 $n=2k-1$ 时整个 Grassmannian 是唯一极值族。实变量延拓给出 Lovász 下阴影与 Chowdhury–Patkós 余阴影界及其等号刻画。对实 $q>1$，令
$ C_q=product_(j=0)^infinity(1-q^(-(j+1)))^(-1) $，
则 $q^(r(n-r))<=binom(n,r)_q<=C_q q^(r(n-r))$，且当 $q -> infinity$ 时该比值一致趋于 $1$。此外，一般位置线性映射在维数条件或指标数不超过 $abs(F)$ 时存在；零填充在 $m<=n$ 时为线性等距嵌入，固定行空间及行扩张的矩阵纤维具有乘积公式。
]

#proof[
正交补、伴随与子商规律由配对逐点检验及有限特征标对偶得到，关系复合依赖根修正后的交并律。Witt 部分先以双曲模和代谢核作稳定分解，再用极大迷向商的唯一性；Gauss 符号按素数主分量分解。Weil 关系来自有限 Fourier 变换与 Gauss 和计算，Bruhat 生成元关系遂给出同余下降。计数部分由 $q$-Pascal 递推、Cauchy 乘积及子空间格 Möbius 反演归纳；谐波分解则把极值问题化为特征值估计。
]

#example[二元情形][
在 $(bb(F)_2)^4$ 的二平面 Grassmann 图上，度为 $18$，谐波特征值为 $18,3,-3$；极大交族有 $binom(3,1)_2=7$ 个成员，等号恰由星族或超平面余星族取得。空间 $(bb(F)_2)^3$ 有 $7$ 个一维子空间和 $28$ 条仿射直线。对二元 Grassmann 概形，当 $m>=2$ 且 $m+2<=n$ 时，次数一布尔函数在取补意义下只有常值零函数、点指标、超平面指标及二者不交之和；射影对偶互换点指标与超平面指标。
]

== 自由结合代数与自由模

设 $R$ 为交换半环，$X$ 为字母集。自由含幺结合 $R$-代数 $A=R chevron.l X chevron.r$ 以单词 $w in X^*$ 为基，生成元记作 $iota(x)$。每个 $p in A$ 有唯一有限展开 $p=sum_(w in X^*) c_w(p)e_w$，故 $p=q$ 当且仅当所有字坐标相同。字母映射诱导代数同态，字母双射诱导代数同构；字的反序给出对合 $R$-线性自同构。若 $B$ 为 $R$-代数且 $S subset B$，则 $op("ev")_S:R chevron.l S chevron.r arrow.r B$ 是把生成元送到 $S$ 的典范同态，其像为由 $S$ 生成的子代数；$S$ 生成 $B$ 当且仅当该同态满射。

#theorem[自由结合代数的结构][
令 $A_n$ 为长度 $n$ 的字基向量张成的子模，则 $(A_n)$ 给出 $A$ 的内部 $bb(N)$-分次。给定 $w:X arrow.r bb(N)$，按字母权之和也得到分次；权全为正时，零次分量恰为标量。令 $D_n$ 为长度至多 $n$ 的字张成的子模，则 $(D_n)$ 递增且穷尽 $A$。常数项映射 $epsilon:A arrow.r R$ 满足 $epsilon(p)=c_1(p)$，其核记为 $I$。若 $J_n$ 由长度小于 $n$ 的字上坐标全为零的元素组成，则 $J_1=I$、$I^n=J_n$、$inter.big_(n in bb(N)) J_n=0$，并有典范 $R$-线性同构 $A tilde.eq D_n times J_(n+1)$。典范同态 $A arrow.r.hook R chevron.l chevron.l X chevron.r chevron.r$ 的像恰为有限支撑形式字级数。在交换 $bb(Q)$-代数上，形式指数与移位对数给出常数项分别为 $0$ 与 $1$ 的级数之间的双射；若 $f g=g f$，则 $op("exp")(f+g)=op("exp")(f)op("exp")(g)$。生成集 $S$ 极小，当且仅当每个 $s in S$ 均不属于由 $S without \{s\}$ 生成的子代数；每个有限生成集均包含极小生成子集。若 $R$ 为交换环，称 $B$ 结合有限呈示，如果存在有限字母集 $Y$ 及满射 $phi:R chevron.l Y chevron.r arrow.r.twohead B$，使 $op("ker") phi$ 为有限生成双边理想。此时从有限字母集上的自由代数到 $B$ 的每个满射，其核均有限生成；该性质在代数同构下不变，并对有限生成双边理想取商保持。若 $X$ 有限且 $c_1(b)=0$，令 $rho_i$ 为取末字母 $i$ 的右坐标算子，则 $b=sum_(i in X) rho_i(b)iota(i)$，且系数唯一。
]
#proof[字基的正交性把分次与滤过断言化为坐标支集，乘法按字的拼接分解。非空字可按长度分块，由此得到增广理想各幂的坐标刻画及直和分解。有限支撑级数的注入性由字坐标直接给出，指数与对数的互逆则来自形式幂级数恒等式。有限呈示的独立性由自由代数映射的泛性质比较两个呈示得到。右字母分解只需将每个非空字按末字母分组。]

现设 $R$ 为交换环。范畴 $cal(M)_R$ 的对象是带线性自同态的模 $(M,f)$，态射是满足 $g f_X=f_Y g$ 的线性映射 $g$。不变子模给出子对象与商对象；沿交换 $R$-代数 $S$ 的基变换给出 $(S times.o_R M,upright("id")_S times.o f)$，直积与直和逐坐标定义。乘法 Kronecker 张量积为 $(M,f) times.o (N,g)=(M times.o_R N,f times.o g)$，单位对象为 $(R,upright("id")_R)$，并有典范的结合与交换同构。平移 $f arrow.r f+c upright("id")_M$ 给出范畴自等价；若 $f$ 双射，其逆自同态的对偶给出对偶对象。若 $f-upright("id")_M$ 幂零，则称 $f$ 为幺幂。

#theorem[谱、半单性与分裂谱][
称 $mu in R$ 为 $f$ 的特征值，如果存在 $v !=0$ 使 $f(v)=mu v$；称 $f$ 半单，如果 $M$ 有由特征向量组成的基。在域 $K$ 上，$f$ 半单当且仅当其特征空间张成 $M$。Kronecker 张量积保持半单性；在域上，它也保持分裂谱，且两个分裂谱对象的张量积的每个特征值均为二者特征值之积。分裂谱是指存在有限全序基，使 $f$ 的矩阵为上三角矩阵；代数闭域上的每个有限维对象均有分裂谱。半单性对满射象、不变商、有限维不变子模、任意直和及有限直积封闭。两个可交换的有限维半单自同态之差仍为半单。
]
#proof[特征向量基的张量积给出张量积的特征向量基；有序基的张量积按字典序排列时仍给出上三角矩阵。域上的张成判别由特征空间直和分解得到，而代数闭域上的有限维自同态可三角化。不变子模分解给出商与直和的结论；可交换半单自同态可在共同特征空间分解后同时对角化。]

#theorem[Bézout 环上的自由性][
设 $R$ 为无零因子的含幺结合环，且每个有限生成左理想均为主理想。则 $R^m$ 的每个有限生成左子模都有由 $r<=m$ 个元素组成的基；任意自由左模的有限生成子模均自由，而有限生成左模自由当且仅当它投射。若 $R$ 为交换 Bézout 整环，则对有限生成 $R$-模 $M$，下列条件等价：$M$ 自由、$M$ 投射、$M$ 无挠、$M$ 可线性嵌入某个 $R^n$。若 $M$ 无挠，$N subset.eq M$ 且 $M/N$ 有限生成，则 $N$ 饱和、$M/N$ 自由以及 $N$ 为 $M$ 的直和项三者等价。
]
#proof[对 $m$ 归纳；主坐标像给出坐标投影的收缩，从而将子模逐步分裂。有限支撑把结论推广到任意自由模，投射模则作为自由模的直和项。交换情形下，有限生成无挠模可嵌入有限秩自由模；饱和性与商模的分裂由同一分解给出。]

有限生成条件不可省略：在 $bb(Z)$ 上，$bb(Q)$ 无挠，却既非有限生成，也非自由或投射。Bézout 条件同样不可省略：整数多项式环中的理想 $(2,T)$ 有限生成且无挠，却既非投射模，也非自由模。

== 一般线性群：中心、初等子群与射影群

设 $R$ 为结合环，$M$ 为左 $R$-模，记 $"GL"_R(M)$ 为 $M$ 的线性自同构群，在矩阵情形写作 $"GL"_n(R)$。若 $R$ 为交换环，单位 $u in R^times$ 给出纯量位似 $h_u(x)=u x$，并定义 $"PGL"_R(M)="GL"_R(M)/Z("GL"_R(M))$。对 $i != j$ 及 $a in R$，令 $e_(i j)(a)=I+a E_(i j)$，记 $E_n(R)$ 为这些初等换位矩阵生成的子群，$D_n(R)$ 为可逆对角矩阵子群，并令 $"GE"_n(R)=lr(chevron.l E_n(R),D_n(R) chevron.r)$。给定左理想 $I$，$E(n,R,I)$ 是 $E_n(R)$ 中参数属于 $I$ 的初等换位矩阵的相对正规闭包。

在任意环上，$e_(i j)(a)^(-1)=e_(i j)(-a)$，其幂公式由平方零部分的二项式截断得到。若 $d$ 为可逆对角矩阵，则
$ d e_(i j)(a) d^(-1)=e_(i j)(d_i a d_j^(-1)) $。
因此 $D_n(R)$ 规范化 $E_n(R)$，$E_n(R)$ 是 $"GE"_n(R)$ 的正规子群，且每个一般初等矩阵均可写成 $d e$ 与 $e d$ 两种形式，其中 $d in D_n(R)$、$e in E_n(R)$。这些子群对环同态、坐标重排及左上角添 $1$ 的块稳定化稳定；满环同态在初等群上诱导满射。对除环 $K$ 有 $"GE"_n(K)="GL"_n(K)$。特征为 $2$ 时，三指标换位 $I+a E_(i r)+b E_(r j)$ 的阶整除 $4$。在交换环上，初等群与相对初等群的元素行列式均为 $1$，并对逆转置封闭。

#theorem[中心与射影群][设 $R$ 为交换环，$M$ 为自由 $R$-模，则
$ Z("GL"_R(M))=lr(\{h_u | u in R^times\}) $。
若 $M$ 忠实，则 $u arrow.r h_u$ 给出群同构 $R^times tilde.eq Z("GL"_R(M))$。线性等价诱导射影群的同构，而任一自由基将 $"PGL"_R(M)$ 与矩阵射影群等同。]

#theorem[抛物稳定子的 Levi 分解][设 $W$ 为 $M$ 的 $R$-子模，并令
$ P_R(M,W)=lr(\{g in "GL"_R(M) | g(W)=W\}) $。
限制与商映射给出
$ L_W:P_R(M,W) -> "GL"_R(W) times "GL"_R(M/W) $。
其核 $U_R(M,W)$ 由剪切 $x arrow.r x+iota_W(phi(q_W(x)))$ 组成，并与 $op("Hom")_R(M/W,W)$ 同构。若 $W$ 有补模 $W'$，则 $L_W$ 分裂，$P_R(M,W)$ 是该核与 Levi 群的半直积，共轭作用为 $phi arrow.r g_1 phi g_2^(-1)$。]

#proof[对中心结论，取一组自由基；中心元与所有坐标初等换位交换，逐列比较即迫使它为同一单位倍，秩一与零秩情形直接。对抛物结论，核中元素在 $W$ 及商模上均为恒等，故 $g(x)-x in W$，由此得到唯一的 $phi$，反向构造正是上述剪切。若有补模，分别在 $W$ 与补模上作用便给出 Levi 分裂。]

对有限滤链 $0=F_0 subset.eq dots.c subset.eq F_m=M$，逐商恒等的自同构构成一个幺幂子群。补模条件不能省略：对于 $5bb(Z) subset.eq bb(Z)$，相应的 Levi 映射并非满射。中心结论在非自由模上也不必成立；例如在忠实有限生成模 $bb(Z) times bb(Z)/2bb(Z)$ 上，纯量位似子群严格包含于中心。

对交换环上的列向量 $d,w$，若 $sum_i w_i d_i=0$，则秩一矩阵
$ u(d,w)=I+(d_i w_j) $
可逆，其逆为 $I-(d_i w_j)$，且行列式为 $1$。

#theorem[Suslin 初等换位引理][设 $R$ 为交换环，$n>=3$，且
$ sum_i c_i d_i=1, quad sum_i w_i d_i=0 $。
则 $u(d,w) in E_n(R)$；若每个 $w_i$ 均属于理想 $I$，则 $u(d,w) in E(n,R,I)$。右作用版本由转置得到。]

称群为残余有限的，如果每个非单位元都能被某个到有限群的同态映为非单位元。

#theorem[马尔采夫残余有限性定理][设 $A$ 为交换整环，$G$ 为 $"GL"_n(A)$ 的有限生成子群，则 $G$ 残余有限。同一结论适用于 $"SL"_n(A)$ 的有限生成子群以及有限生成自由 $A$-模上的线性自同构群；它也适用于有限维复酉群，以及交换带对合整环上的矩阵酉群。]

#proof[Suslin 引理先以反对称二指标分解把 $w$ 写成若干二稀疏且与 $d$ 正交的向量，再用秩一 Chevalley 换位恒等式逐项分解；参数属于 $I$ 时，每一步仍留在相对群中。对残余有限性，取生成元矩阵的全部条目生成的有限型 $bb(Z)$-子整环；非单位元在某个条目上非零，具有有限剩余域的极大理想可避开该条目，约化便给出分离它的有限商。酉群情形用标准正交基化为矩阵情形，并把共轭条目一并加入有限生成环。]

在欧几里得整环 $R$ 上且 $n>=2$ 时，每个幺模行都可由 $E_n(R)$ 化为 $(1,0,dots.c,0)$。由此，域、整数环、欧几里得整环以及域上的一元 Laurent 多项式环上的特殊线性群均由初等换位生成；交换环是 $"GE"_2$-环，当且仅当 $E_2(R)="SL"_2(R)$。

在 $"GL"_2(bb(Z))$ 中，每个矩阵的行列式为 $plus.minus 1$，可能的阶为 $1,2,3,4,6$ 或无穷。阶为 $2$ 当且仅当 $g=-I$，或 $op("det")g=-1$ 且 $op("tr")g=0$。若 $g != -I$ 的阶为 $2$，或 $g$ 的阶为 $4$，则其中心化子为 $lr(\{I,-I,g,-g\})$；阶为 $3$ 或 $6$ 时，中心化子为 $lr(\{I,-I,g,g^(-1),-g,-g^(-1)\})$。无穷阶元的中心化子则形如 $lr(\{b^m,-b^m | m in bb(Z)\})$，其中 $b$ 仍为无穷阶元。

实二维情形中，正行列式群到 $"PSL"_2(bb(R))$ 的射影下降是满射，其核为纯量矩阵，故相应的中心商同构于 $"PSL"_2(bb(R))$。转置在特殊线性群及其射影群上诱导反自同构。射影群在实射影直线上的作用由
$ x arrow.r frac(a x+b,c x+d) $
给出；正行列式矩阵在无极点的区间上严格递增，而 $op("diag")(r,1)$ 作用于 $x$ 时给出 $r x$。

最后，在除环 $D$ 上，Dieudonné 行列式给出群同态
$ op("det")_D:"GL"_n(D) -> D^times/[D^times,D^times] $，
它由 Schur 补递推定义，在初等换位下不变，并按对角单位缩放。乘积环分解与孙子定理给出
$ "GL"_n(bb(Z)/d bb(Z)) tilde.eq product_(p divides d) "GL"_n(bb(Z)/p^(v_p(d))bb(Z)) $，
并由此得到有限一般线性群的精确基数公式。

== 分次线性代数与格拉斯曼几何

#definition[内部与齐次分次][设 $R$ 为环，$G$ 为加法幺半群。模 $M$ 的内部 $G$-分次是子模族 $cal(A)=(cal(A)_g)_(g in G)$，使 $M$ 为这些子模的内部直和；$cal(A)_g$ 称为 $g$ 次分量。若 $cal(A),cal(B)$ 分别分次 $M,N$，线性映射 $f:M->N$ 称为 $d$ 次齐次，是指 $f(cal(A)_g) subset.eq cal(B)_(g+d)$ 对所有 $g$ 成立。]

对任意线性映射 $f$，其 $r$ 次齐次部分在 $cal(A)_g$ 上先取 $f$，再投影到 $cal(B)_(g+r)$，并线性延拓。源模有限生成，或两端只有有限多个非零分量时，齐次映射子模形成内部直和；复合使次数相加，因而给出分次自同态代数。分次平移 $c$ 后的 $p$ 次分量是原来的 $p+c$ 次分量；$bb(N)$-分次可补零延拓到 $bb(Z)$。带号悬置给出多重线性映射的对合自同构。若 $d$ 次齐次满射的陪域为投射模，则有 $-d$ 次齐次右逆；商为投射模的齐次子模有齐次直和补。

预 Jordan 链基是一族链，其截断链向量合成基，而链尾像落在深度不小于链长的链向量张成空间中。有限链基可经三角替换升级为 Jordan 链基，齐次情形同时保持长度与次数。

#theorem[齐次 Jordan 型][设 $K$ 为域，$V$ 为有限维分次 $K$-向量空间，次数取自消去交换幺半群。若 $f$ 为 $d$ 次齐次幂零自同态，则 $f$ 有齐次 Jordan 链基。若第 $i$ 条链的头次数为 $a_i$、长度为 $l_i$，则各对 $(l_i,a_i)$ 构成的多重集与链基的选取无关，并且
$ op("dim")_K V_g = sum_i op("card") lr(\{ j in bb(N) | j < l_i and a_i + j d = g \}) $。]

#proof[由幂像的齐次分解逐层选取链头，先得到齐次预 Jordan 链基；再作保长、保次数的三角替换。按总次数收集各链向量，即得每个分次分量的基。]

忘掉头次数便恢复通常的 Jordan 分拆；零次齐次线性等价所给出的共轭保持这一次数型。

#definition[子空间格拉斯曼][设 $K$ 为除环，$V$ 为左 $K$-模，$k in bb(N)$。$"Gr"_K(k,V)$ 是 $V$ 中有限维 $k$ 维子空间所成的集合；点 $U$ 处泛商丛的纤维为 $V/U$。]

当 $op("dim")_K V=n$ 时，格拉斯曼簇的维数为 $k(n-k)$，且互补维数给出对偶。线性等价诱导格拉斯曼之间的双射，而 $"Gr"_K(1,V)$ 与 $V$ 的射影化自然同一。若 $K$ 为含 $q$ 个元素的有限除环，则
$ abs("Gr"_K(k,V)) = binom(n,k)_q $，
嵌套对 $(H,E)$ 的数目为 $binom(n,k)_q binom(k,h)_q$。Grassmann 图以交维数为 $k-1$ 定义相邻关系；在 $1<k<n-1$ 时，其极大团恰为所有含某个 $(k-1)$-平面的星形族，或所有含于某个 $(k+1)$-平面的顶族。

对非退化交替双线性型，Lagrangian 格拉斯曼由全部 Lagrangian 子空间组成，等距群在其上传递。保形映射满足 $omega_2(f u,f v)=c omega_1(u,v)$；一对横截 Lagrangian 子空间自然给出余对偶同构，并可构造适配的保形辛基。

最大 Plücker 子式对列置换交错，并对左乘按行列式缩放；Cauchy–Binet 公式给出其乘法展开。标准图册由一个最大子式为单位刻画，每个图中均有唯一的规范化代表。Plücker 坐标代数是多项式环模去泛 Plücker 理想，指标置换按排序符号作用。正交补给出互补维数格拉斯曼的对合以及带符号的余子式对偶，并保持开环面轨迹。

固定有序基 $b$ 及严格递增指标 $alpha$。Schubert 胞腔由行最简形的枢轴集合为 $alpha$ 的像定义，其维数为 $delta(alpha)=sum_i(alpha_i-i)$；Schubert 子簇 $Omega_alpha(b)$ 是所有满足 $beta<=alpha$ 的胞腔之并。Plücker 嵌入把一个平面送到其基向量外积的射影点，而 $Omega_alpha(b)$ 正是该嵌入与由相应外积张成的射影线性空间之交。胞腔是仿射空间，有限域上含 $q^(delta(alpha))$ 个点。

对正次数外向量 $z$，令 $op("Ann")(z)$ 为与其外积为零的向量所成子空间；非零 $z$ 可分解当且仅当其零化子空间维数等于外次数。在全格拉斯曼上，非零 $z$ 至少在 $q^(ell p)$ 个点上不楔零化，等号刻画可分解情形。相对于 $b,alpha$，若 $z$ 可分解，且在每个后随间隙的块端 $i$ 满足
$ op("dim")_K(op("Ann")(z) inter F_(alpha_i+1))=alpha_i-i $，
则称 $z$ 为 Schubert 可分解的。

#theorem[Schubert 超平面截口的精确上界][设 $K$ 为含 $q$ 个元素的有限域，$V$ 为 $m$ 维 $K$-向量空间，$alpha$ 为 $ell$ 个指标的严格递增序列。记 $cal(N)_z(Omega_alpha(b))$ 为 $Omega_alpha(b)$ 中不被 $z$ 楔零化的平面集合。若 $z$ 不楔零化整个 $Omega_alpha(b)$，则
$ abs(cal(N)_z(Omega_alpha(b))) >= q^(delta(alpha)) $。
若 $z$ 可分解，则等号成立当且仅当 $z$ 为 Schubert 可分解的。因此，Schubert 超平面截口的最大基数为
$ abs(Omega_alpha(b))-q^(delta(alpha)) $，
且该上界总能达到；在可分解截口中，达到上界者恰为 Schubert 可分解超平面。]

#proof[按行最简胞腔及指标块端归纳。限制到初始超平面后，纤维由商空间参数化，楔配对在每个仿射纤维上化为非零仿射函数；逐层计数给出下界，而各层同时取等号恰好等价于块端处的维数条件。]

例如在 $bb(F)_2$ 上，$Omega_((1,3)) subset "Gr"(2,4)$ 有 $19$ 个点，其最大超平面截口含 $19-2^3=11$ 个点。

== 霍奇结构、整格与若尔当分解

设 $W$ 为带共轭线性对合的复向量空间。权 $n$ 的纯霍奇结构由分解 $W=sum_(p in bb(Z)) H^{p,n-p}$ 给出，并诱导滤过 $F^p W=sum_(q>=p)H^{q,n-q}$。其支持集为 $S_H=lr(\{p in bb(Z) | H^{p,n-p}!=0\})$，Deligne 层定义为 $op("lev")(H)=op("max")_(p in S_H)abs(2p-n)$。每个分次有典范的复线性同构 $H^{p,n-p}tilde.eq F^p W/F^{p+1}W$；有限维时，相邻滤过维数之差等于相应霍奇数。

#theorem[霍奇层的刚性与函子性][非零结构的层为 $0$ 当且仅当 $n=2m$ 且 $H^{m,m}=W$；奇权 $n=2m+1$ 时，层至多为 $1$ 当且仅当 $S_H subset.eq lr(\{m,m+1\})$。层在 Tate 扭转与对偶下不变，直和取最大值，两个非零结构的张量积取和，单射态射不增层。]
#proof[分次同构把滤过维数化为霍奇数；其余结论由支持集以及态射、直和和张量积在分次上的作用直接得到。]

设 $R$ 为任意结合含幺环，$V$ 为左 $R$-模，$N$ 为幂零自同态。以 $w$ 为中心的单值化权滤过是递增滤过 $W_k$，满足 $N(W_k)subset.eq W_(k-2)$，且对每个 $r>=0$，$N^r:op("gr")^W_(w+r)V -> op("gr")^W_(w-r)V$ 为同构，其中 $op("gr")^W_k V=W_k/W_(k-1)$。

#theorem[单值化权滤过的存在唯一性][对每个幂零自同态 $N$ 和整数 $w$，满足上述条件的滤过存在且唯一。]
#proof[对幂零指数归纳，在核与像给出的子商上提升滤过；分次同构逐级决定各层，故唯一性随之得到。]

此外，$op("ker")N subset.eq W_w$；与 $N$ 交换的自同态稳定每一层，直和构造亦与该滤过相容。

设 $L$ 为非退化整格，记 $A_L=L^∨/L$。对子群 $H_i subset.eq A_(L_i)$ 及加法群同构 $gamma:H_1 -> H_2$，双线性反等距满足 $b_(L_2)(gamma x,gamma y)=-b_(L_1)(x,y)$；偶格上的二次反等距满足 $q_(L_2)(gamma x)=-q_(L_1)(x)$，并由极化自动推出双线性反等距。图子群 $Gamma_gamma=lr(\{(x,gamma x) | x in H_1\})$ 在 $(L_1 perp L_2)^∨$ 中的逆像定义部分粘合格 $L'$。

#theorem[部分判别式粘合][若 $gamma$ 为双线性反等距，则 $L'$ 非退化，两个因子嵌入均为本原嵌入；若两格为偶格且 $gamma$ 为二次反等距，则 $L'$ 为偶格。指数、判别式和符号差满足
$ [L':L_1 perp L_2]=abs(H_1), quad op("disc")(L') thin abs(H_1)^2=op("disc")(L_1)op("disc")(L_2), quad op("sig")(L')=op("sig")(L_1)+op("sig")(L_2). $]
#proof[图上的判别式配对是两项配对之和，反号条件使其各向同性；其余结论分别来自积分超格判别式、有限商及其实空间。]

在有限维实内积空间 $E$ 中，偶整根格是张成 $E$ 的整格 $L$，其内积均为整数、平方范数均为偶数，且由根 $Phi(L)=lr(\{alpha in L | norm(alpha)^2=2\})$ 生成。

#theorem[偶根格的 ADE 分解][根集 $Phi(L)$ 有限，并存在一组单根，同时构成 $E$ 的实基和 $L$ 的整基，相异单根的内积属于 $lr(\{0,-1\})$；此外，$L$ 正交分解为不可约的 $A$、$D$、$E$ 型根格。]
#proof[根在紧球中均匀分离，故为有限集。选取避开根超平面的正根系后，不可分解正根构成所述基，再按不可约分支得到 ADE 分类。]

设整数矩阵 $B$ 有非空有限个列，且这些列在 $bb(Q)$ 上线性无关。其 Gram 行列式为正，Minkowski 与 Bombieri–Vaaler 界分别给出非零 $z in bb(Z)^kappa$ 使
$ sum_i(B z)_i^2<=abs(kappa)op("det")(B^T B)^(1/abs(kappa)), quad op("max")_i abs((B z)_i)<=op("det")(B^T B)^(1/(2abs(kappa))). $
饱和列格有相应界。坐标自由地，张成 $E$ 的秩 $d$ 离散格含有原始非零向量 $v$，满足 $norm(v)<=sqrt(d)op("covol")(Lambda)^(1/d)$。饱和子格的正交投影仍离散，其秩为秩差、余体积为原格与子格余体积之商；在中间格的相应余体积下界假设下，Korkine–Zolotarev 定理给出投影补基。

作为粘合的例子，$D_5$ 的自旋类 $s$ 与偶秩一格 $chevron.l 12 chevron.r$ 的四阶类 $3g$ 满足 $q_(D_5)(s)=5/8$、$q_(chevron.l 12 chevron.r)(3g)=3/8$，故 $s arrow.r 3g$ 给出二次反等距。所得粘合格为偶正定格，秩为 $6$，判别式为 $3$，符号差为 $(6,0,0)$，并由单根的 Gram 矩阵识别为 $E_6$。

设 $R$ 为交换环，$M$ 为 $R$-模。加法若尔当–谢瓦莱分解是 $f=n+s$，其中 $n$ 幂零、$s$ 半单且二者可交换。

#theorem[加法与乘法若尔当–谢瓦莱分解][设 $K$ 为完美域，$V$ 有限维。每个自同态 $f$ 有唯一的 $n,s in K[f]$ 构成上述分解。若 $K$ 为任意域，只要最大广义特征空间张成 $V$，结论仍成立。对可逆自同态 $g$，加法分解与乘法分解 $g=s u$ 一一对应，其中 $s$ 半单、$u$ 幺幂且二者可交换。]
#proof[在广义特征空间上用多项式谱投影构造半单部分，再令幂零部分为两者之差；唯一性由广义特征空间分解得到。]

半单性在交织映射下沿满同态、商、直和、有限直积及有限维转置稳定，可交换的可分裂半单算子可同时对角化。分解与交织映射、可交换算子之和及张量运算相容，并在完美域之间与标量扩张相容；完美域上有限维代数的导子，其两个分量仍为导子。谱上，$f$ 的最大广义特征空间等于 $s$ 的相应特征空间，特征多项式和行列式不变；在约化交换环上，幂迹亦不变。

实若尔当块或为 $J_n(lambda)=lambda I_n+S_n$，其中 $S_n$ 为超对角移位；或以 $mat(delim: "(", a, b; -b, a)$ 为对角块，并在相邻块间置单位块。

#theorem[实若尔当正规形][每个实方阵都与由这些实若尔当块组成的分块对角矩阵实相似。]
#proof[复化后取若尔当形，将共轭特征链逐项配对并选取实基，即得所述分块。]

可逆时，在若尔当坐标中按块模长大于、等于、小于 $1$ 定义的三个投影之和为恒等；扩张谱块上 $M^(-k)x -> 0$。收缩块具有加权欧氏范数，当 $rho<1$ 时其精确压缩因子为 $(1+rho)/2$，其中实块取 $rho=abs(lambda)$，复块取 $rho=sqrt(a^2+b^2)$。

== 秩支撑、Kalman 分解与 Leonard 对

设 $R$ 为交换环，$A=(a_(i j))$ 为有限矩阵。其非零列支撑为
$ cal(S)(A)=lr(\{ j | exists i, a_(i j) != 0 \}) $
在域上，$op("rank")(A) <= abs(cal(S)(A))$，且满列秩矩阵的每一列均非零。每个矩阵都有秩为 $r=op("rank")(A)$ 的精确分解 $A=V W$，其中 $V$ 列满秩、$W$ 行满秩。若同行数的 $G_1,G_2$ 满足 $op("rank")(G_1)<op("rank")(G_2)$，则存在非零行向量 $w$，使 $w G_1=0$ 而 $w G_2 != 0$。

对 $m$ 维状态，设 $A,M$ 为 $m$ 阶方阵，$B$ 为 $m times k$ 矩阵，$G$ 为 $n times m$ 矩阵。定义
$ cal(C)(A,B)=mat(delim: "[", B, A B, dots.h, A^(m-1) B), quad cal(O)(M,G)=mat(delim: "[", G; G M; dots.v; G M^(m-1)) $
可控子空间是 $cal(C)(A,B)$ 的列空间，可观测子空间是 $cal(O)(M,G)$ 的行空间，不可观测子空间则是 $op("ker") cal(O)(M,G)$。在交换环上，前两者分别与无限时域的可达子模和不可观测子模一致。在域上，
$ op("dim")_K op("ker") cal(O)(M,G)+op("rank") cal(O)(M,G)=m $
故满可观测性等价于 $cal(O)(M,G)$ 的单射性；可控秩至多为 $m$，取等当且仅当可达子空间为整个状态空间。

#theorem[Kalman 可观测规范分解][设 $K$ 为域，令 $r=op("rank") cal(O)(M,G)$。则存在可逆矩阵 $P$，使
$ P M P^(-1)=mat(delim: "(", M_(11), 0; M_(21), M_(22)), quad G P^(-1)=mat(delim: "(", 0, G_2) $
其中第一块维数为 $m-r$，第二块维数为 $r$，且 $(M_(22),G_2)$ 是可观测商系统。等价地，该分解给出到可观测商空间的满行秩投影。]

#proof[不可观测子空间在 $M$ 下不变。取其一组基并扩充为状态空间基，不变性给出右上零块，而 $G$ 在该子空间上为零。秩—零化度定理确定两块维数，右下块与 $G_2$ 因而给出可观测商系统。]

以下设 $K$ 为任意域，$V$ 为 $d+1$ 维空间。称方阵不可约三对角，是指它为三对角矩阵且上下次对角元均非零。有序基 $b$ 称为 $(A,A^*)$ 的 Leonard 基，若 $A$ 在 $b$ 下为对角矩阵而 $A^*$ 不可约三对角；若另有基使 $A^*$ 对角而 $A$ 不可约三对角，则称 $(A,A^*)$ 为 Leonard 对。任一 Leonard 对的两个分量均为单谱，即特征多项式在 $K$ 上分裂且无重根。相应本原幂等元为
$ E_i=product_(j != i) frac(A-theta_j I, theta_i-theta_j) $
本原幂等元的一个排序由非零、两两正交、秩一且总和为恒等算子的 $E_i$ 组成，并满足 $A=sum_i theta_i E_i$，其中特征值序列单射。若还有
$ E_i A^* E_j=0 quad (abs(i-j)>1), quad E_i A^* E_j != 0 quad (abs(i-j)=1) $
则称其为标准排序；$A$ 与 $A^*$ 的两族标准排序共同组成 Leonard 系统。每个 Leonard 对均可扩充为这样的系统；标准排序除指标反转外唯一，故固定 Leonard 对至多关联四种系统。系统同构是指代数同构同时匹配两个算子及两族幂等元。

对标量 $beta,gamma,rho$，令
$ P_(beta,gamma,rho)(x,y)=x^2-beta x y+y^2-gamma(x+y)-rho $
并定义
$ U_(beta,gamma,rho)(X,Y)=X^2Y-beta X Y X+Y X^2-gamma(X Y+Y X)-rho Y. $
关系 $lr([A,U_(beta,gamma,rho)(A,A^*)])=0$ 及其交换 $A,A^*$ 后的关系称为配对三对角交换关系。若进一步有 $U_(beta,gamma,rho)(A,A^*)=gamma^* A^2+omega A+eta I$，并对交换后的算子作同样要求，则得到配对 Askey–Wilson 关系。

#theorem[三对角交换关系的存在唯一性][每个 Leonard 对都存在标量组 $(beta,gamma,gamma^*,rho,rho^*)$，使
$ lr([A,U_(beta,gamma,rho)(A,A^*)])=0, quad lr([A^*,U_(beta,gamma^*,rho^*)(A^*,A)])=0. $
若 $op("dim")_K V >= 4$，该标量组唯一。在关联 Leonard 系统中，这等价于对每个 $1<=i<=d$ 都有
$ P_(beta,gamma,rho)(theta_(i-1),theta_i)=0, quad P_(beta,gamma^*,rho^*)(theta_(i-1)^*,theta_i^*)=0. $]

#proof[本原幂等元夹心恒等式给出 $E_i U E_j=P_(beta,gamma,rho)(theta_i,theta_j)E_i A^*E_j$。三对角三元积的消失与相邻非零性将交换关系化为上述相邻特征值方程；标量递推给出存在性，而维数至少为四时，足够的相邻方程唯一确定全部系数。]

二维空间中确有不同标量组满足关系，故维数界是尖锐的。

给定 Leonard 系统及非零向量 $v_0 in E_0^*V$，令
$ tau_k(X)=product_(j<k)(X-theta_j). $
向量 $tau_k(A)v_0$ 构成一组分裂基。在该基下，$A$ 是对角元为 $theta_i$、下次对角元全为 $1$ 的下双对角矩阵，$A^*$ 是对角元为 $theta_i^*$ 的上双对角矩阵，其非零上对角元给出唯一的第一分裂序列 $phi$；将第二族指标反转所得系统的第一分裂序列记为 $phi$。于是得到参数阵列
$ cal(P)(Phi)=lr((theta;theta^*;phi;phi)). $
由迹定义的交数 $a_i=op("tr")(A E_i^*)$ 及非对角乘积的闭式给出 Terwilliger 的五项相容条件；满足这些条件的参数阵列称为可容许的。

#theorem[参数阵列分类][每个 Leonard 系统的参数阵列均可容许。反之，每个直径为 $d$ 的可容许参数阵列都能在 $K^(d+1)$ 上实现为一个显式 Leonard 系统。两个 Leonard 系统同构，当且仅当它们的参数阵列相同。]

#proof[在分裂基下将双对角表示代入标准排序条件，并使用交数与分裂多项式恒等式，即得可容许性。反向构造使用上升、下降分裂多项式之间的过渡矩阵；其上双对角 intertwining 恒等式保证所得算子满足两族标准排序条件。分裂序列的唯一性最终给出同构分类。]

当 $d>=3$ 时，参数阵列还确定基本不变量
$ beta=frac(theta_0-theta_3,theta_1-theta_2)-1, quad gamma=theta_0-beta theta_1+theta_2, $
$ rho=theta_0^2-beta theta_0 theta_1+theta_1^2-gamma(theta_0+theta_1), quad kappa=gamma^2+(2-beta)rho. $
它们满足
$ kappa=(theta_(i-1)-theta_(i+1))^2+(beta+2)(theta_i-theta_(i-1))(theta_i-theta_(i+1)). $
同一 Leonard 对所关联的各系统具有相同的 $beta$ 与 $kappa$。

== 线性独立性、线性映射与线性集

设 $K$ 为域，$I$ 为指标集，$n in bb(N)$。族 $L:I -> K^n$ 处于一般位置，是指任取 $n$ 个不同指标，相应向量均线性无关；等价地，每个 $n$ 元子族都是 $K^n$ 的基。少于 $n$ 个指标时条件为空真。该性质在重索引、非奇异坐标变换、逐项非零伸缩及域同态下保持；一维情形只要求各向量非零，二维情形则由任意两个不同向量的行列式非零刻画。

部分半线性映射由子模定义域及其上的半线性映射组成。其最大复合的定义域是 $lr(\{x in D_f | f(x) in D_g\})$，并满足结合律、扩张序单调性及单位元律。沿线性等价的推送保持定义域、核和图，在标量同态满射时保持值域，并给出部分映射的序同构。若 $A$ 为交换 $R$-代数，标量扩张给出 $A ⊗_R op("End")_R(M)$ 与 $op("End")_A(A ⊗_R M)$ 之间的 $A$-代数同构，只要 $M$ 有限生成投射。值域与标量扩张总可交换，核在平坦情形下可交换，而忠实平坦性反射零性、单射性和正合性。

#lemma[独立族的构造][在域 $K$ 上，若 $n >= 2$ 且 $I$ 至少有 $n$ 个元素，则矩曲线族 $i mapsto (1,t_i,t_i^2,dots,t_i^(n-1))$ 处于一般位置，当且仅当 $t:I -> K$ 为单射。另设可数除环 $K_0$ 作用于 $bb(R)$。对可数指标集 $I$ 及满足 $l_i<u_i$ 的区间族，存在 $K_0$-线性无关族 $v:I -> bb(R)$，使 $v_i in (l_i,u_i)$。]
#proof[任取 $n$ 个参数所得矩阵的行列式是范德蒙德行列式，其非零性恰由参数两两不同保证。区间情形逐项选取：可数族在可数除环上张成的子模仍可数，而非空开区间不可数。]

域塔中的抽取还可要求指标严格递增，使所选指标受维数线性控制，并同时给出所选量的乘积与和的估计。

设 $U,V$ 为任意 $K$-向量空间。有限族 $(T_i)_(i=1)^d$，其中 $T_i:U -> V$ 为线性映射，称为局部线性相关，如果对每个 $u in U$，向量族 $(T_i u)_(i=1)^d$ 均线性相关。

#theorem[Brešar–Meshulam–Šemrl 定理][对任意域 $K$、任意 $K$-向量空间 $U,V$ 及 $d >= 1$，若 $(T_i)_(i=1)^d$ 局部线性相关，则存在不全为零的 $alpha_i in K$，使 $S=sum_(i=1)^d alpha_i T_i$ 的值域有限维，且 $op("dim")_K op("range")(S) <= d-1$。]
#proof[逐点相关性可写成线性组合映射在每一点处核非零。证明分别处理有限域和一般域，从这些逐点核条件构造同一个非零线性组合，并控制其值域维数。]

在 $bb(Q)^3$ 上存在两个全局线性无关但局部线性相关的算子，其每个非零线性组合的秩均为 $1$。一般的 Hankel 位移族 $T_i u(j)=u(i+j)$ 则使每个非零组合的秩恰为 $d-1$，说明界是最佳的。

设 $E/F$ 为域扩张，$V$ 为 $E$-向量空间，$U$ 为其 $F$-子空间。相应的 $F$-线性集为 $L_U=lr(\{lr([u])_E | u in U, u != 0\})$；点 $P$ 的权为 $w_U(P)=op("dim")_F(U inter P|_F)$。其射影张成是 $U$ 的 $E$-张成的射影化，与射影子空间的交仍由相应交子模给出，而 $U$ 中两点之差所确定的仿射方向恰组成 $L_U$。将 $E$ 上的半双线性形式与域迹复合，在适当非退化条件下保持分离性、正交补及 Polverino 交维数恒等式。若所有点的权均不超过 $1$，则称 $L_U$ 散射；Blokhuis–Lavrauw 秩界给出 $2 op("dim")_F U <= lr([E:F]) op("dim")_E V$。在有限域上，若 $op("dim")_F U >= 2$ 且 $L_U$ 含有权为 $1$ 的点，则 $abs(L_U) >= abs(F)^(op("dim")_F U-1)+1$。

记 $sigma_q(m)=sum_(i=0)^(m-1)q^i$。射影 $k$-阻断集与每个向量维数为 $k$ 的射影子空间相交；Bose–Burton 定理给出 $abs(B) >= sigma_q(n-k+1)$。在射影平面中，Brouwer–Schrijver 定理给出仿射阻断集至少含 $2q-1$ 个点，而小极小阻断集与每条直线的交点数均模特征标同余于 $1$。

#theorem[Storme–Sziklai 方向定理][设有限域 $F$ 的特征为 $p$、阶为 $q$，$V$ 为 $n$ 维 $F$-向量空间，其中 $n >= 2$。设 $S subset V$ 满足 $abs(S)=q^(n-1)$，并以 $D$ 表示其仿射方向集。若 $ 2 abs(D) < (q+3)q^(n-2)+2 sigma_q(n-2) $，则每个已确定方向上的仿射直线与 $S$ 的交点数均被 $p$ 整除。若 $p^e$ 是整除所有这些交点数的最大素数幂且 $p^e>2$，则 $S$ 是某个阶为 $p^e$ 的子域上的仿射子空间。]
#proof[严格方向界先给出未确定方向，并使相应平行线与点集恰交于一点。通过仿射余集切片，问题化为平面 Rédei 多项式问题；Hasse–Schmidt 导数的整除性给出交点重数，而最大周期子模产生所需子域。]

$A G(3,3)$ 中的抛物柱面与 $A G(3,2)$ 中的双曲抛物面分别达到方向界的等号，却不满足交点数整除性，说明严格不等式不可放宽。四维素数域上的方向线性质在 $p=2$ 时成立，一般素数情形仍是一个猜想。

== 矩阵的结构、秩与谱

设 $R$ 为交换环。对 $m times n$ 矩阵 $A$ 和整数 $k$，其 $k$ 阶复合矩阵 $C_k(A)$ 以 $k$ 元行、列指标集为指标，$(I,J)$ 元为相应子式；它正是第 $k$ 外幂的坐标矩阵。行、列指标均按递增次序排列。

#theorem[Cauchy–Binet 公式][
若 $A$ 为 $m times n$ 矩阵，$B$ 为 $n times m$ 矩阵，并令 $A^I$、$B_I$ 分别表示取全部行与列 $I$、取行 $I$ 与全部列的子矩阵，则
$ op("det")(A B) = sum_(I subset.eq lr([n]), abs(I)=m) op("det")(A^I) op("det")(B_I) $。
当 $n<m$ 时右侧为空和，故乘积的行列式为零。
]
#proof[将行列式按置换展开，再按中间指标集分组；等价地，这是复合矩阵乘法性在最高阶的情形。]

以下设 $F$ 为域，以 $n-op("rank")A$ 为 $n$ 阶方阵 $A$ 的余核。

#theorem[伴随矩阵的秩三分律][
$ op("rank")(op("adj")A) = cases(n & "若" op("corank")A=0, 1 & "若" op("corank")A=1, 0 & "若" op("corank")A>=2) $。
]
#proof[满秩时 $op("adj")A=op("det")(A)A^(-1)$，故秩仍为 $n$。余核至少为二时，所有余维一子式均为零；余核为一时，伴随矩阵可写成两个非零零向量构成的外积，因而秩为一。]

余核为一时，伴随矩阵的列空间等于 $A$ 的右核；若 $A$ 对称，则存在非零核向量 $u$ 和非零标量 $c$，使 $op("adj")A=c u u^T$。

对域 $F$ 上的矩阵 $M$，在其顶端添加全 $1$ 行，记所得矩阵为 $M_1$，并定义仿射列秩 $r_a(M)=op("rank")M_1$。于是
$ op("rank")M <= r_a(M) <= op("rank")M+1 $，
且左端取等号当且仅当全一向量属于 $M$ 的行空间。有限集 $C$ 的仿射秩定义为
$ r_a(C)=op("dim")_F op("span")_F lr(\{ (c,1) | c in C \}) $；
一族向量仿射无关，当且仅当其齐次化族线性无关。

#theorem[Dieudonné 定理][
设 $K$ 是由奇异 $n$ 阶矩阵组成的非空仿射子空间，方向空间记为 $K_0$。则
$ op("dim")_F K_0 <= n^2-n $。
若达到等号且 $(abs(F),n)!=(2,2)$，则存在非零向量 $u$ 使 $A u=0$ 对所有 $A in K$ 成立，或存在非零向量 $v$ 使 $A^T v=0$ 对所有 $A in K$ 成立；此外 $K$ 含有零矩阵，因而是线性子空间。线性子空间情形中的极值分类对任意域均成立。
]
#proof[将仿射空间写成平移与方向空间之和，并利用行列式在其上恒为零；达到维数上界后，公共右核或公共左核必须非零。例外情形则由单独的二元域构造给出。]

该例外是真实的：在 $bb(F)_2$ 上，
$ lr(\{ mat(delim: "(", a, b; 1+b, 1+a) | a in bb(F)_2 and b in bb(F)_2 \}) $
是维数为二的严格仿射奇异矩阵平面。

设 $F$ 为带对合的有序域，$P,S$ 为厄米矩阵，令
$ H=mat(delim: "(", P, Y; Y^ast, S) $，
并以 $S^+$ 表示 Moore–Penrose 伪逆。

#theorem[Albert 广义 Schur 补判据][
矩阵 $H$ 半正定，当且仅当 $S$ 半正定、$(1-S S^+)Y^ast=0$，且广义 Schur 补 $P-Y S^+Y^ast$ 半正定。矩阵 $H$ 正定，当且仅当 $S$ 与 $P-Y S^+Y^ast$ 均正定。
]
#proof[半正定性自动给出值域吸收 $Y S^+S=Y$；单位三角剪切将 $H$ 合同变换为以 $S$ 和广义 Schur 补为对角块的分块对角矩阵。正定情形下 $S$ 可逆，判据退化为通常的 Schur 补判据。]

在实正定情形，分块 Cholesky 因子具有形式
$ L=mat(delim: "(", L_(11), 0; H_(21)(L_(11)^(-1))^T, L_(22)), quad L L^T=H $，
其中 $L_(22)$ 是右下 Schur 补的 Cholesky 因子。Šmul'jan 扩张定理则表明，半正定分块矩阵由方程 $A W=B$ 的可解性及残差 $C-W^ast A W$ 的半正定性刻画；秩保持时该残差必须为零。

设 $b_0,dots,b_(n-1)$ 为同阶复矩阵，块行循环矩阵 $C_b$ 的第 $(i,j)$ 块为 $b_(j-i)$，指标按模 $n$ 计算。令
$ omega_j=op("exp")(2 pi i j/n), quad hat(b)_j=sum_(k=0)^(n-1) omega_j^k b_k $。

#theorem[块循环矩阵的 Fourier 对角化][
存在由块 Fourier 向量组成的可逆矩阵 $U$，使得在适当重排指标后
$ U^(-1)C_b U=op("blockDiag")(hat(b)_0,dots,hat(b)_(n-1)) $，
并且
$ op("charpoly")(C_b)=product_(j=0)^(n-1) op("charpoly")(hat(b)_j) $。
]
#proof[循环移位在每个 Fourier 模态上按标量 $omega_j$ 作用，故块矩阵在这些模态下解耦。特征多项式公式随即由分块对角化得到。]

反循环矩阵由取负置换矩阵与行循环矩阵相乘得到，其行列式仅相差符号因子；当 $alpha!=0$ 时，$alpha$-循环矩阵也可由 Fourier 变换和主值根缩放对角化。若 $A,B$ 的特征多项式分别分裂为根 $lambda_i,mu_j$，则 Kronecker 和满足
$ op("det")(op("KronSum")(A,B))=product_i product_j (lambda_i+mu_j) $。

块下双对角矩阵的行列式等于对角块行列式之积，其逆由下降的非交换块乘积显式给出；边块对称的块加权图 Laplacian 半正定，而块 Gershgorin 定理将特征值限制在由对角块最小增益与非对角块行和确定的区域。分块 Khatri–Rao 乘积的 Gram 矩阵则按块分解为两个 Gram 矩阵的逐项乘积。

在符号、组合与整数情形，Bang 不等式给出对称矩阵的逐坐标符号控制。零一矩阵的二元秩等于最小单色矩形分割数，并在严格有序半环上等于最小零一分解内维数；隔离集给出其下界。Hadamard 矩阵具有线性的近似秩下界，而 Alon 的扰动单位矩阵定理给出对数秩下界。非奇异整数方阵的余核商为循环群，当且仅当其伴随矩阵元素的最大公因数为一；Bareiss 凝聚及模行列式约化给出整数线性系统的无分数判定。Brent 三线性方程则刻画了整数权双线性矩阵乘法方案在所有结合环上的精确性。

== 结构矩阵的行列式、秩与谱理论

设 $K$ 为交换环，所有矩阵指标均为有限集。给定有限线性有序集 $alpha$ 及分组 $r:I -> alpha$、$c:J -> alpha$，若 $c(j)<r(i)$ 就有 $M_(i j)=0$，称 $M$ 为上块三角矩阵；下块三角矩阵将不等号反向。对角纤维块 $M_a$ 是 $M$ 在 $r(i)=c(j)=a$ 上的限制。对 $a_0,dots,a_(N-1) in K$，行循环矩阵由 $(cal(C)(a))_(i j)=a_(j-i)$ 定义，其中指标按模 $N$ 计算，其代表多项式为 $p_a(X)=sum_(j=0)^(N-1)a_j X^j$。中心对称矩阵满足 $M_(i j)=M_(n-1-i,n-1-j)$。压缩子空间定义为 $cal(S)_(a,b)=lr(\{M | i>=a and j>=b => M_(i j)=0\})$。在复数域上，归一化离散 Fourier 矩阵满足 $(cal(F)_N)_(j k)=frac(1,sqrt(N))op("exp")(-frac(2pi upright("i")j k,N))$。若 $A$ 的指标写成 $(u,i)$ 与 $(u,j)$，其块迹由 $(op("tr")_b A)_(i j)=sum_u A_((u,i),(u,j))$ 给出；块迹保持迹、Hermite 性、对称性和半正定性，并与 Kronecker 夹乘相容。

#lemma[块三角分解与秩][
若 $M$ 是按 $r,c$ 分组的上块三角方阵，则
$ op("det") M=product_(a in alpha)op("det")M_a, $
且 $M$ 可逆当且仅当每个 $M_a$ 可逆。若 $K$ 为域，则
$ op("rank")M>=sum_(a in alpha)op("rank")M_a. $
对角纤维块具有满行秩或满列秩时，$M$ 相应具有该性质；下块三角情形相同。
]

余子式矩阵 $op("cof")(A)=op("adj")(A)^T$ 满足 $A op("cof")(A)^T=op("det")(A)1$。若 $C_k(A)$ 是余子式矩阵的前 $k$ 阶主子式，$T_k(A)$ 是 $A$ 的后 $n-k$ 阶主子式，则 Jacobi 恒等式给出
$ op("det")A op("det")C_k(A)=op("det")(A)^k op("det")T_k(A). $
特别地，当 $k>=1$ 时，$op("det")C_k(A)=op("det")(A)^(k-1)op("det")T_k(A)$。线性有序交换环上还有
$ abs(op("det")A)<=product_i sum_j abs(A_(i j)). $
若整数矩阵各行绝对值之和不超过 $k>=1$，则其在特征零域上的核有由至多 $n$ 个整向量组成的基，各坐标绝对值不超过 $k^(n-1)$。整数矩阵的临界群在两侧幺模变换下不变。

#proposition[中心对称的块约化][
令 $cal(J)_m$ 为 $m$ 阶反序矩阵。每个 $2m$ 阶中心对称矩阵均可写成
$ mat(delim: "(", B, C cal(J)_m; cal(J)_m C, cal(J)_m B cal(J)_m) $
的形式，并且
$ op("det")M=op("det")(B+C)op("det")(B-C). $
矩阵 $M$ 可逆当且仅当 $B+C$ 与 $B-C$ 均可逆。当 $2$ 可逆时，其逆仍取同一形式，参数为
$ D=frac(1,2)((B+C)^(-1)+(B-C)^(-1)), quad E=frac(1,2)((B+C)^(-1)-(B-C)^(-1)). $
投影 $P_+=(1+cal(J)_n)/2$ 与 $P_-=(1-cal(J)_n)/2$ 给出偶、奇反序分解，并与中心对称矩阵交换。实对称中心对称矩阵因而有由 $cal(J)_n v=v$ 或 $cal(J)_n v=-v$ 的向量组成的标准正交特征基；奇数阶情形另有相应的 Aitken 行列式分解。
]

#proposition[有界秩子空间][
压缩子空间 $cal(S)_(a,b)$ 中每个矩阵的秩至多为 $a+b$。域 $K$ 上，秩至多 $1$ 的方阵线性子空间在左、右乘可逆矩阵下等价于 $cal(S)_(1,0)$ 或 $cal(S)_(0,1)$ 的子空间。无限域上，秩至多 $2$ 的子空间服从 Atkinson–Lloyd 与 Eisenbud–Harris 的标准形分类。三阶斜对称矩阵空间维数为 $3$，其非零元素秩均为 $2$，且它不等价于 $cal(S)_(2,0)$、$cal(S)_(0,2)$ 或 $cal(S)_(1,1)$ 的子空间。
]

若 $x_i!=y_j$，记 Cauchy 矩阵 $Q(x,y)$ 的元素为 $(x_i-y_j)^(-1)$，则
$ op("det")Q=frac(product_(i<j)(x_j-x_i)(y_i-y_j),product_(i,j)(x_i-y_j)). $
逐项平方所得矩阵满足 Borchardt 恒等式 $op("det")Q^((2))=op("det")Q op("per")Q$。二项式 Vandermonde 矩阵右乘阶乘对角矩阵后化为下降阶乘求值矩阵，其方阵行列式乘以阶乘之积等于通常的 Vandermonde 行列式。Cayley 变换 $cal(T)_(z_0)(Z)=(Z+z_0 1)^(-1)(Z-z_0 1)$ 将适当可逆的斜自伴矩阵变为酉矩阵。Calogero–Perelomov 矩阵的非对角元为 $1+upright("i")op("cot")((r-s)pi/n)$，其特征值为 $2(r+1)-n-1$。

应用上，正定 $B,C$ 及 $c>0$ 满足加权 Gram–cogram 对偶
$ X^T C X<=c B arrow.l.r.double X B^(-1)X^T<=c C^(-1). $
增广 Gram 矩阵的 Schur 补等于正交残差范数的平方。Buckingham 定理把正单位缩放不变关系化为仅依赖无量纲 $Pi$ 群的关系；Chebyshev 加速 gossip 保持平均值并按谱隙几何收敛；列次随机矩阵的阻尼 Neumann 级数给出唯一的 PageRank 向量。厚化 zonotope 的体积由最大子式控制，坐标截断平行六面体可作基于奇异值分解的基约化。分块对角嵌入与循环移位的共轭还给出矩阵群中对角环面的中心型交定理，小阶酉群存在尖锐例外。

#theorem[循环矩阵的谱演算][
设 $N>0$，$omega=op("exp")(2pi upright("i")/N)$，并令 $lambda_j=p_a(omega^(-j))$。则
$ cal(C)(a)=cal(F)_N op("diag")(lambda)cal(F)_N^*, quad op("det")cal(C)(a)=product_(j=0)^(N-1)lambda_j. $
在任意域上，
$ op("rank")cal(C)(a)=N-op("deg")op("gcd")(p_a,X^N-1). $
复数域上还成立
$ op("exp")(t cal(C)(a))=cal(F)_N op("diag")(op("exp")(t lambda_j))cal(F)_N^*. $
列循环矩阵是行循环矩阵的转置，谱值相应取相反相位。以 Kronecker 离散 Fourier 变换作用于块指标，同一结论给出矩形块循环矩阵及循环块矩阵的块对角化；块 Toeplitz 矩阵及其伴随的乘法可由同一组频域块计算。
]

#proof[
循环移位在 Fourier 模上按标量乘法作用，故这些模构成特征向量；离散 Fourier 变换的酉性给出谱分解。$X^N-1$ 的因子分解给出行列式乘积及由最大公因式次数表示的秩公式。指数公式由谱泛函演算得到，块情形则对每个块指标应用同一论证。
]

由此，特征 $p$ 的域上，$p^s$ 阶循环矩阵可逆当且仅当其行和非零。若 $n,p$ 为不同素数且 $p$ 模 $n$ 生成乘法群，则 $p divides op("det")cal(C)(z)$ 当且仅当 $p divides sum_i z_i$，或所有 $z_i$ 模 $p$ 相等。实循环矩阵 Hurwitz 稳定当且仅当所有 Fourier 特征值的实部严格为负；复循环矩阵的 Moore–Penrose 伪逆仍为循环矩阵，并由同一谱公式显式给出。归一化离散 Fourier 矩阵的所有子式非零，当且仅当其阶 $N>=2$ 为素数。三相 Butson–Hadamard 矩阵的阶被 $3$ 整除，而阶大于 $4$ 的实循环 Hadamard 矩阵经 $1/sqrt(N)$ 归一化后不具有有限乘法阶。

#example[三阶循环矩阵][
取 $a=(0,1,1)$，则 $cal(C)(a)$ 是三阶循环图的邻接矩阵，谱值为 $2,-1,-1$。对任意 $t in bb(C)$，其矩阵指数仍为行循环矩阵，首行为
$ lr((frac(op("exp")(2t)+2op("exp")(-t),3), frac(op("exp")(2t)-op("exp")(-t),3), frac(op("exp")(2t)-op("exp")(-t),3))). $
]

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

== 矩阵的结构、分解与谱

设 $R$ 为交换环，$p(X)=sum_(i=0)^n p_i X^i$。其 $n$ 阶 Frobenius 友矩阵 $C(p)$ 在次对角线上取 $1$，最后一列为 $(-p_0,dots,-p_(n-1))^T$，其余元为 $0$。它在前 $n-1$ 个标准基向量上作前移，迹为 $-p_(n-1)$，并与环同态相容；$p_0$ 为单位时可显式写出逆矩阵。

#theorem[友矩阵定理][若 $p$ 首一、次数为 $n>=1$，则 $chi_(C(p))(X)=p(X)$，$e_0$ 为循环向量；在非平凡交换环上，$q(C(p))=0 arrow.l.r.double p divides q$，在域上其最小多项式即为 $p$。对任意 $beta in R[X]$，存在 $eta in R[X]$，使 $op("deg") eta<op("deg") p$ 且 $p divides beta eta-op("det") beta(C(p))$。若环的特征为零且 $p=Phi_m$（$m>=2$），则相应的一般线性群提升的阶恰为 $m$。]

#proof[沿末列作 Laplace 展开得到特征多项式的 Horner 递推；$e_0,C(p)e_0,dots,C(p)^(n-1)e_0$ 给出标准基，从而得到循环性与零化理想。古典伴随矩阵的第一列经循环向量提升为次数小于 $p$ 的多项式，给出整除式；分圆情形再由 $C(p)^m=1 arrow.l.r.double p divides X^m-1$ 及最小多项式得到精确阶。]

对域 $F$，令
$ c_F(m)=op("sup") lr(\{ op("dim")_F F[A_1,dots,A_m]/n | n>=1, A_i A_j=A_j A_i \}) $，
其中各 $A_i$ 两两交换。比值集合有上界时，任一交换组的生成代数维数与阶数之比均不超过 $c_F(m)$，且 $c_F(0)=c_F(1)=1$。下界假设要求在 $m>=4$ 时
$ binom(m-2,floor((m-2)/2))<=c_F(m) $。

实方阵 $A$ 称为双非负的，若其对称、半正定且逐元非负；称为完全正的，若存在逐元非负矩阵 $V$ 使 $A=V V^T$。完全正秩取这种分解的最小列数。两类矩阵对加法、非负数乘及主子矩阵封闭，且完全正蕴含双非负。

#theorem[Diananda 分解定理][在有限指标集 $I$ 上，每个双非负实矩阵均完全正，当且仅当 $abs(I)<=4$。]

#proof[四阶以内的情形可逐阶分解。五阶矩阵 $mat(delim: "(", 1,1,0,0,1; 1,2,1,0,0; 0,1,2,1,0; 0,0,1,2,1; 1,0,0,1,6)$ 双非负而非完全正，并可嵌入任意更大的有限指标集。]

对非空有限指标集 $V$，令 $J$ 为全一矩阵，$P=abs(V)^(-1)J$。正交分歧基 $R$ 满足列和为零、$R^T R=1$ 及 $R R^T=P$。若半正定矩阵 $S$ 的核为常向量，则 $R^T S R$ 正定并满足 Rayleigh 双边估计；Kronecker 提升保持半正定性。等行和矩阵构成闭子代数，其矩阵 $ell^infinity$ 共识半范数是行间 $ell^1$ 距离最大值的一半。若 $W$ 及其转置均保持全一向量，则 $W^t->P$ 当且仅当 $rho(W-P)<1$，最坏根收敛率等于其实谱半径；这是由 $(W-P)^t=W^t-P$ 得到的。不可约行或列随机矩阵在对角元为正时，以相应平稳分布加权的欧氏范数严格收缩。

在赋范域上，定义行优势余量
$ delta_i=abs(a_(i i))-sum_(j != i)abs(a_(i j)) $。
严格行或列占优矩阵可逆；若各余量至少为 $delta>0$，则
$ delta norm(x)_infinity<=norm(A x)_infinity $，且
$ norm(A^(-1)y)_infinity<=delta^(-1)norm(y)_infinity $。
弱占优且每行可沿非零非对角有向边到达严格占优行时仍可逆。Hermitian 且对角实部非负时，弱占优给出半正定，严格或可达严格占优给出正定；严格占优分块矩阵的 Schur 补仍严格行占优。

在域 $K$ 上，$A$ 可对角化当且仅当其最小多项式分裂且无重因子；有限域情形等价于 $A^abs(K)=A$。相似、多项式、幂及分块对角运算保持该性质。若复幂等矩阵的实部、虚部分别为 $A,B$，则 $A^2-B^2=A$、$A B+B A=B$，且 $B$ 将 $op("ker")(A-mu I)$ 映入 $op("ker")(A-(1-mu)I)$，在 $mu!=0,1$ 时给出同构。共轭置换不变矩阵满足 $overline(A_(i j))=A_(sigma(i),sigma(j))$，并保持实形式 $lr(\{v|overline(v_i)=v_(sigma(i))\})$；其上非零特征向量对应的特征值均为实数，特征多项式自共轭，孤立 Gershgorin 圆盘给出实谱及可对角化判据。复对称矩阵相似当且仅当复正交相似，并有 Gantmacher 块标准形；单谱时正交可对角化。Kostant 友矩阵与单位上对角双对角矩阵的 Lie 中心化子维数均为 $n$，交错块嵌入使维数加倍。

对整数矩阵 $A$，$Delta_k(A)$ 是全部 $k$ 阶子式行列式的非负最大公因数。它们形成整除链，在两侧幺模变换下不变，Cauchy–Binet 给出
$ Delta_k(A)Delta_k(B) divides Delta_k(A B) $。
Smith 标准形的不变因子由这些因子唯一确定，两个矩阵幺模等价当且仅当全部因子相同。临界群在幺模等价、重编号、叶扩张及分块直和下保持，并按 Smith 因子分解为循环群直积。CUR 骨架近似在所选子矩阵保持秩时精确，Hermitian Nyström 近似亦然；Khatri–Rao 乘积满足 Gram–Hadamard 恒等式。逐元 Jacobi 公式成立；余秩一时古典伴随矩阵分解为秩一外积，并存在连续互补伪逆。

互补特征对要求非零非负向量满足逐坐标不等式及互补等式。对非负矩阵，互补谱恰为所有非空主子矩阵 Perron 根的集合，因而有限，最大值为 Perron 根，且转置不改变互补谱。全循环永久式满足 Liu 容斥恒等式
$ abs(I)op("cyc")(M)=sum_(U in cal(P)(I) without \{emptyset\})abs(U)(-1)^(abs(U)-1)op("det")(M_U)op("perm")(M_(U^c)) $。
由零谱集经多重集并、Brauer 推移和 Guo 补偿生成的 $C$-可实现多重集，其每个实元素都是某非负实矩阵的谱。D-最优矩阵在同阶 $lr(\{plus.minus 1\})$ 矩阵中使行列式最大；Hadamard 不等式为 $(op("det")M)^2<=n^n$，等号恰对应 Hadamard 矩阵，交换两块阵列与 Whiteman 阵列的行列式均有显式公式。$d$-单调矩阵在每行先严格递增至对角元再严格递减，对称时列亦如此；$3times 3$ 对称矩阵的余正性与严格余正性各有有限符号判据。

复矩阵 $A$ 称为共轭对合矩阵，若 $A overline(A)=1$。可逆矩阵称为 $c$-可逆的，若存在可逆 $B$ 使 $B A B^(-1)=overline(A^(-1))$；若还可取 $B$ 为共轭对合矩阵，则称为强 $c$-可逆。

#theorem[共轭对合分解][可逆复矩阵 $A$ 是 $c$-可逆的，当且仅当它强 $c$-可逆，也当且仅当它是两个共轭对合矩阵之积。任意复方阵 $A$ 是四个共轭对合矩阵之积，当且仅当 $abs(op("det")A)=1$。]

#proof[必要性来自共轭对合矩阵的行列式模为 $1$。四因子情形使用 Sourour 的单位圆三角分解，每个具有互异单位圆对角元的三角矩阵可分解为两个共轭对合矩阵；两因子情形则由 Fitting 分解、Jordan 块在 $lambda arrow.r overline(lambda)^(-1)$ 下的重数对称及 Pascal 对合得到。]

例如，$mat(delim: "(", 2,1; 0,1/2)$ 的行列式为 $1$，故可分解为四个共轭对合矩阵。

== 矩阵分解、随机收缩与谱结构

除特别说明外，指标集有限。矩阵的列空间、行空间及左右零空间由张成与齐次方程定义，满足秩—零化度公式；初等变换刻画子式理想与核的线性等价，幺模变换保持整数矩阵的元素最大公因数。分解秩是使 $A=B C$ 的最小内维数，等价于最少的外积项数，在域上等于通常的秩。列指标有序时，列满秩矩阵有薄 $Q R_0$ 分解；交换环上方阵的 $L D U$ 分解存在且唯一，当且仅当各阶首项主子式均为单位，半无限情形有相应的 Gauss–Borel 分解。内逆、反射广义逆和 Moore–Penrose 逆由 $A G A=A$、$G A G=G$ 及厄米条件依次刻画；后者在带共轭的序域上唯一存在。域上方阵的 Drazin 指数是最小多项式零根的重数，并满足 Cline 公式和核—幂零分解。有限支撑矩阵在左 Noetherian 系数环上给出有限列支撑左理想的稳定化；复制矩阵给出对称半向量化，面分裂积与 Kronecker 积满足混合乘积律，分块多项式求值的非对角块是 Sylvester 差商。

设 $X$ 为非空有限集。对 $u:X -> bb(R)$，定义
$ op("span")(u)=max_(x in X)u(x)-min_(x in X)u(x). $
对实行随机矩阵 $P$ 及 $0 <= alpha < 1$，令
$ delta(P)=1-min_(x,y in X)sum_(z in X)min(P_(x,z),P_(y,z)), quad cal(R)_alpha(P)=(I-alpha P)^(-1)P. $

#theorem[随机收缩与 Seneta 谱界][设 $P$ 为实行随机矩阵，$0 <= alpha < 1$。则对任意 $u$ 与 $n$，
$ op("span")(P u) <= delta(P)op("span")(u), quad op("span")(cal(R)_alpha(P)^n u) <= frac(delta(P),1-alpha delta(P))^n op("span")(u). $
若 $mu$ 是 $P$ 的复特征值，且对应非常值特征向量，或 $mu != 1$，则 $norm(mu) <= delta(P)$；若 $1$ 的代数重数至少为 $2$，则 $1 <= delta(P)$。]

#proof[行重叠公式给出 Puterman 收缩；预解式由非负 Neumann 级数展开，再迭代同一估计。Seneta 谱界由比较特征向量坐标的最大与最小模及其代数重数形式得到。]

此外，$delta$ 在行随机矩阵集上为凸函数，且为零当且仅当各行相同；预解式的各次幂非负，其行和范数为 $(1-alpha)^(-n)$。固定向量核稳定化、仿射 Krylov 维数的折扣不变性及预解式的 Taylor 展开也成立。

设 $p=op("card")(alpha)$、$q=op("card")(beta)$。矩形双随机阵列是非负矩阵，其每行之和为 $q$、每列之和为 $p$；非零位置组成一个二部支撑图。

#theorem[双随机阵列的极值结构][对实双随机阵列 $A$，它是该凸集的极点，当且仅当其支撑二部图无环，也当且仅当它是具有同一支撑的唯一双随机阵列。对特征零半环上任何行和为 $q$、列和为 $p$ 的矩阵，即使不要求非负，也有
$ p+q-op("gcd")(p,q) <= op("card")(op("supp") A). $
在特征零有序半环上，西北角运输构造达到此下界。]

#proof[支撑图中的偶环给出沿环交替扰动的非平凡凸分解；无环时边际方程唯一确定各边。一般下界由边际约束逐次消元得到，西北角运输的前缀区间构造达到该界。]

设 $A$ 为 $n$ 阶实或复厄米矩阵，$(v_i,lambda_i)$ 为其标准正交特征基与特征值。删去第 $j$ 行和第 $j$ 列所得主子阵记为 $A_j$，其特征值记为 $mu_k^(j)$。

#theorem[特征向量—特征值恒等式][对任意指标 $i,j$，
$ norm(v_i(j))^2 product_(k != i)(lambda_i-lambda_k)=product_k(lambda_i-mu_k^(j)). $]

#proof[对 $z I-A$ 作酉谱分解，取其伴随矩阵的 $(j,j)$ 元，再令 $z=lambda_i$；谱分解中的其余项因特征值差而消失。]

单特征值时，该恒等式给出坐标模平方的商公式，并与 Cauchy 交错结合得到谱隙上下界。Hadamard 行列式不等式、Gram 行列式 Cauchy–Schwarz 不等式及其正定加权形式均成立；列满秩时，等号刻画列空间相同。厄米矩阵对的广义 Rayleigh 商在单位球面上达到最大值，秩一情形有显式极大向量。

令
$ D_i(A)=lr(\{ z in bb(C) | norm(z-a_(i,i)) <= sum_(j != i)abs(a_(i,j)) \}). $
矩阵的谱同时包含于行、列圆盘各自的并集。若两个不交闭集覆盖 Gershgorin 区域，则其中一个闭集内的特征根总数按代数重数等于中心落入其中的对角元数；同一连通分量的直径不超过其中圆盘半径之和的两倍。

对不可约非负矩阵，Frobenius–Wielandt 比较给出逐项模支配下的谱半径界，等号迫使对角酉共轭。几何对称化 $S(A)_(i,j)=sqrt(a_(i,j)a_(j,i))$ 满足 $rho(S(A)) <= rho(A)$，不可约时等号当且仅当两矩阵对角相似。公平分割的商特征多项式整除原特征多项式；支撑有向图的最短路路由还给出不可约行随机矩阵左平稳向量的坐标下界。

最后，$d+1$ 个 $d$ 阶矩阵的基本迹恒等式断言，按置换符号加权的循环迹乘积之和为零。广义 Gell-Mann 矩阵与单位阵组成矩阵空间的一组基，并满足完备性与二次 Casimir 恒等式。Ehlich–Wojtas 界给出奇数阶符号矩阵的行列式上界及达到上界所需的平方和条件；在特征不为二的无限域上，还存在所有子式均非零的正交矩阵。

== 矩阵的标准形、结构谱与乘积渐近

设指标集有限。对整数方阵 $A$，其整数格为 $L(A)=lr(\{A x | x in bb(Z)^iota\})$。称 $A$ 左整除 $M$，若 $M=A K$；右整除相仿。最大公左除子与非奇异矩阵的最小公右倍分别对应格之和与格之交，故满足贝祖恒等式。若 $A B=N I$ 且 $N != 0$，则 $A$ 模 $N$ 的像群同构于 $bb(Z)^iota/L(B)$，其指数为 $abs(op("det") A)$；每个整数格也都由某个方阵实现。

Fiedler–Markham 公式给出
$ op("rank")((M^{-1})_(A,B))+|V|=|A|+|B|+op("rank")(M_(B^c,A^c)) $，
因而逆矩阵子块与互补子块的零度相等。若 $V$ 分割为 $S,X,Z$ 且 $M_(Z,S)=0$，则相应逆矩阵块的秩恰为 $|X|$。群逆由 $M X M=M$、$X M X=X$、$M X=X M$ 刻画，在域上存在当且仅当 $op("rank")M=op("rank")(M^2)$。行 Gram 矩阵相等等价于右乘酉矩阵；Moore–Penrose 核投影 $I-A^+A$ 的像为 $op("ker")A$。逐项乘积还满足 $op("rank")(A ⊙ B) <= op("rank")A op("rank")B$。

#theorem[标准形与分解][每个整数矩阵可经左乘幺模矩阵化为行式 Hermite 标准形，且该标准形由整数行空间唯一确定。每个可逆实矩阵唯一写成 $Q=R op("diag")(d)Z$，其中 $R in O(n)$、$d_i>0$，而 $Z$ 为对角元全为 $1$ 的上三角矩阵。每个复方阵与 Jordan 块的直和相似。交换环上的半无限矩阵在有限支持乘法下具有唯一分解 $M=L_1^{-1}op("diag")(h)(L_2^{-1})^T$，其中 $L_1,L_2$ 为单位下三角矩阵且各 $h_i$ 为单位，当且仅当各阶首主子块的行列式均为单位。]

令 $C_(j k)=n^{-1/2}cos(2 pi j k/n)$、$S_(j k)=n^{-1/2}sin(2 pi j k/n)$，并令 $H^+=C+S$。对群 $G$ 及系数 $c$，群循环矩阵由 $G_c(tau,sigma)=c(tau^{-1}sigma)$ 定义。

#theorem[循环矩阵的谱分解][矩阵 $H^+$ 是对称正交对合。若 $a(-i)=a(i)$，则
$ H^+op("Circ")(a)H^+=op("diag")(sqrt(n)C a) $；
相应的单元中心 Hartley 矩阵 $H_n$ 满足
$ H_n^T op("Circ")(a)H_n=n op("diag")(sqrt(n)C a) $。
群循环矩阵的乘法对应群卷积；对任意一维特征标 $chi$，向量 $v_chi(sigma)=chi(sigma)$ 满足
$ G_c v_chi=(sum_(g in G)c(g)chi(g))v_chi $。]

#proof[整数标准形由欧几里得行变换得到，存在性来自主理想整环，唯一性来自行空间。Iwasawa 分解由列向量的 Gram–Schmidt 正交化给出，Jordan 形来自根空间分解。半无限情形把各阶截断的有限分解相容地拼接。Hartley 公式归结为单位根和的消去，群循环矩阵的结论则由卷积换元得到。]

Kac–Clement–Sylvester 矩阵 $K_n$ 在单项式基下表示微分算子 $D_n p=n X p+(1-X^2)p'$；多项式 $P_m=(1-X)^m(1+X)^(n-m)$ 满足 $D_n P_m=(n-2m)P_m$，故
$ op("charpoly")(K_n)=product_(m=0)^n(X-(n-2m)) $。
Kac–Murdock–Szegő 矩阵 $T_n(r)_(i j)=r^{abs(i-j)}$ 可由单位下双对角矩阵 $L_n$ 合同化为 $op("diag")(1,1-r^2,dots,1-r^2)$，从而在 $abs(r)<1$ 时正定。阶梯 Hermitian 空间的对角像由置换多面体控制，可约阶梯函数则产生非凸像。严格 $J$-压缩还保证行列式表示在多维环面上无零点，其二元逆命题即 Jackson–Woerdeman 猜想。

对实方阵，以对角元的绝对值及非对角元的负绝对值构造比较矩阵。非奇异 M-矩阵等价于可逆、Z 型且逆矩阵逐项非负；比较定理给出逆矩阵的反单调性。M-分裂 $A=M-N$ 满足 $rho(M^{-1}N)<1$，正对角 H-矩阵均为 P-矩阵。逆 M-矩阵的主子式全正，其 Perron 根在非负对角缩放下是凸函数。Kaykobad 定理断言对称、逐项非负且行对角占优的实矩阵完全正，并给出完全正秩的显式上界；Guo 补偿定理则允许同时增大一个 Perron 根和一个实特征值而保持非负逆谱可实现性。

#definition[联合谱半径][设 $S$ 是非空有界的实方阵族。其联合谱半径为
$ rho(S)=op("inf")_(k>=1)lr((op("sup")_(A_0,dots,A_(k-1) in S)norm(A_0 A_1 dots A_(k-1)))^(1/k)) $。
]

#theorem[联合谱半径的渐近判据][对紧矩阵族 $S$，$rho(S)<1$ 当且仅当所有反向乘积 $A_(t-1)dots A_0$ 均收敛于零；若 $rho(S)<delta$，则存在 $C>0$ 使这些乘积一致受 $C d e l t a^t$ 控制。联合谱半径与等价范数、相似变换及取凸包无关，并等于有限词乘积归一化 Perron 根的上确界。分块上三角族的联合谱半径等于各对角块联合谱半径的上确界。若 $beta>rho(S)$，则存在与欧氏范数等价、且对凸包中每个矩阵均以 $beta$ 压缩的 Lyapunov 范数。有限矩阵族的联合谱半径还连续依赖于矩阵元。]

#proof[次乘性给出 Fekete 下极限及范数无关性。Berger–Wang 有限词公式把下界与谱半径联系起来，紧性用于推出乘积不收敛的逆命题。凸包不变性来自矩阵乘法的多线性；Lyapunov 范数由各长度词作用上确界的加权平方级数构造。]

例如，两个二阶幂零矩阵单位 $E_(01)$、$E_(10)$ 的联合谱半径为 $1$，并由长度二的词达到；而族 $lr(\{c I_2 | 0<=c<1\})$ 的联合谱半径虽为 $1$，却没有有限词能够达到。Kac–Murdock–Szegő 矩阵在 $abs(r)=1$ 时退化，说明其正定性边界同样不可改进。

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

== 矩阵结构、谱理论与广义逆

复 Pauli 矩阵
$ sigma^x = mat(delim: "(", 0, 1; 1, 0), quad sigma^y = mat(delim: "(", 0, -i; i, 0), quad sigma^z = mat(delim: "(", 1, 0; 0, -1) $
构成无迹二阶复矩阵空间的一组基。对 $d in bb(C)^3$，令
$ sigma(d) = d_0 sigma^x + d_1 sigma^y + d_2 sigma^z $，
则
$ sigma(d)^2 = (d_0^2+d_1^2+d_2^2) I_2, quad op("det") sigma(d) = -(d_0^2+d_1^2+d_2^2) $。
关于副对角线对称的矩阵称为 persymmetric 矩阵；其负反对称变体在无 $2$-挠时必在副对角线上取零。若可逆矩阵 $eta$ 满足 $A^*eta=eta A$，则称 $A$ 关于 $eta$ 弱伪厄米；依次要求 $eta$ 厄米、正定，得到伪厄米与拟厄米矩阵。拟厄米矩阵的特征值在实数或复数域上均为实数，且无非平凡 Jordan 块。

行、列均有限支撑的矩阵构成含单位元的矩阵代数，有限支撑矩阵组成双边理想；有限指标情形即回到通常矩阵代数。Pascal 矩阵由带符号的对角共轭给出显式逆，Vandermonde 矩阵则分别以微分矩阵和广义上三角 Pascal 矩阵实现求导与节点的仿射变换。二次束
$ P(lambda) = lambda^2 L_2 + lambda L_1 + L_0 $
的第一伴随线性化为
$ cal(L)(lambda) = mat(delim: "(", lambda L_2+L_1, L_0; -I, lambda I) $。
无需假设 $L_2$ 可逆，其核向量恰为 $(lambda u,u)$，其中 $u$ 属于 $P(lambda)$ 的核，且两者行列式相同。任意域上的方阵相似于不可约多项式幂的伴随块直和；四阶矩阵的 Newton 迹不变量给出 Cayley–Hamilton 方程及幂约化。矩阵对的最小多项式控制 Krylov 轨道与 Hankel 矩阵的秩，而矩阵幂作用于向量的范数之 $t$ 次根具有不超过谱半径的极限。沿超滤子取归一化秩的零理想商，可得到矩阵超积，其可逆元可逐坐标提升。

对任意域 $K$ 及 $A in M_n(K)$，多项式束的次数给出
$ op("rank") A = op("sup") lr(\{ op("deg") op("det")(X A+B) | B in M_n(K) \}) $。
点—超平面关联矩阵 $H_(p,n)$ 的指标为 $bb(F)_p^n$，其 $(x,y)$ 元在 $sum_i x_i y_i=0$ 时为 $1$，否则为 $0$。

#theorem[点—超平面关联矩阵的秩][
若 $p$ 为素数且 $n>=1$，则
$ op("rank") H_(p,n) = binom(p+n-2, n-1)+1 $。
]

#theorem[Marcus 永久式优势][
若实矩阵 $A in M_n(bb(R))$ 半正定，则
$ op("per")(A) >= product_(i=1)^n A_(i i) $；
若 $A$ 正定，则 $op("per")(A)$ 为正。
]

永久式结论可由 Gram 分解及对称张量坐标的内积表示得到。设 $V$ 为实对称正定矩阵且 $b_i$ 均为正，则每个开象限中恰有一个 $y$ 满足
$ y_i (V y)_i = b_i $，
故全部解恰有 $2^n$ 个；这等价于用 $op("diag")(y)V o p("diag")(y)$ 将行和缩放为 $b$。若 $Delta_p(A)$ 表示前 $p$ 阶顺序主子式，定义
$ q_kappa(A) = product_(i=1)^m Delta_i(A)^(kappa_i-kappa_(i+1)), quad kappa_(m+1)=0 $。
正定矩阵的 $q_kappa(A)$ 为正，权具有可加性，常权 $(p,dots,p)$ 给出 $op("det")(A)^p$，并有相应的三角合同乘法公式。

#definition[Perron 数据][
设 $I$ 有限，$A$ 为以 $I$ 为指标的非负实矩阵。以正项为边定义有向图；正长度有向路给出可达，互达关系给出互通类。互通类 $J$ 上的主子矩阵记为 $A_J$，$A$ 的谱半径记为 $r(A)$。若 $J$ 为互通类且 $r(A_J)=r(A)$，则称 $J$ 为基本类。图强连通时称 $A$ 不可约；某个正整数次幂逐元严格为正时称 $A$ 本原。
]

#theorem[Perron–Frobenius 结构定理][
有限非负矩阵满足
$ r(A) = op("sup")_J r(A_J) $，
其中 $J$ 遍历全部互通类；若 $r(A)$ 为正，则存在基本类。若 $A$ 本原，则存在严格正的右、左特征向量 $v,w$，满足
$ A v=r(A)v, quad A^T w=r(A)w, quad w^T v=1 $。
令 $P=v w^T$，则存在 $rho in (0,1)$ 及正常数 $C$，使
$ norm_infinity((r(A)^(-1)A)^k-P) <= C rho^k $。
此外，若 $mu$ 是模等于 $r(A)$ 的复特征值，则存在 $N>=1$ 使 $(mu/r(A))^N=1$。
]

#proof[
对无出边的指标子集作块三角特征多项式分解，非零谱遂归结为互通类，再应用不可约情形的 Perron–Frobenius 定理。本原情形以秩一投影消去主特征值，并用 Gelfand 公式控制余项。周期谱的根单位性则由循环 Perron–Frobenius 理论得到。
]

由此得到严格 Collatz–Wielandt 界
$ op("min")_i (A x)_i/x_i <= r(A) <= op("max")_i (A x)_i/x_i $；
当各商不相等时两端均严格。 Perron 根的扰动导数为 $y^T B x/(y^T x)$，其中 $x,y$ 为正右、左 Perron 向量；实对称矩阵的 Perron 根等于其 $ell^2$ 算子范数。若非负矩阵 $B$ 的 Perron 根小于 $1$，则正部方程 $v=(y+B v)^+$ 有唯一解，且解关于 $y$ 单调并凸。严格正的双随机矩阵的幂指数收敛到均匀平均矩阵。

设 $A$ 为带对合有序域上的矩形矩阵，$A^+$ 为其 Moore–Penrose 逆，并置
$ P_R=A^+A, quad P_L=AA^+ $。

#theorem[Moore–Penrose 投影][
$P_R$ 与 $P_L$ 均为厄米幂等矩阵，且
$ op("range")P_R=op("range")A^*, quad op("ker")P_R=op("ker")A, quad op("range")P_L=op("range")A $，
以及
$ op("tr")P_R=op("tr")P_L=op("rank")A $。
满列秩时 $P_R=I$，满行秩时 $P_L=I$；在 Loewner 序下 $0<=P_L<=I$，且 $I-P_L$ 是与 $P_L$ 正交的半正定投影。
]

若竖直分块 $C_i$ 满足 $C_i C_j^*=0$ 对所有 $i!=j$ 成立，则其伪逆正是各 $C_i^+$ 的水平拼接，列分块有对偶结论。Greville 更新中，令 $d=T^+y$、$c=y-T d$，并取
$ b=cases((c^T c)^(-1)c & "若" c != 0, (1+d^T d)^(-1)(T^+)^T d & "若" c=0) $，
则把 $y$ 添为 $T$ 的末列后，伪逆为
$ mat(delim: "[", T^+-d b^T; b^T) $。
实伪逆及其互补投影均为 Borel 可测映射。

Fibonacci 矩阵 $mat(delim: "(", 1, 1; 1, 0)$ 是本原矩阵，其归一化幂指数收敛；置换矩阵 $mat(delim: "(", 0, 1; 1, 0)$ 不可约但非本原，其幂发生振荡。

== 矩阵结构、标准形与谱估计

设 $R$ 为交换环，指标集均有限。斜对称矩阵满足 $A^T=-A$，符号矩阵是对角元均属于 $lr(\{1,-1\})$ 的对角阵；实 Cayley 变换记为 $C(A)=(1-A)(1+A)^(-1)$。

#lemma[斜对称外代数][
对列向量 $a,b$ 令 $W(a,b)=a b^T-b a^T$。在域上，$W(a,b)=0$ 当且仅当 $a,b$ 线性相关；线性无关时其列空间由 $a,b$ 张成，故秩为 $2$。实欧氏情形中，若二者线性无关，则 Gram 面积 $Delta(a,b)=sqrt((a^T a)(b^T b)-(a^T b)^2)$ 给出特征值 $i Delta(a,b)$ 的非零特征向量。若 $2$ 在 $R$ 中可逆，则交替矩阵与交替二形式线性同构，且迹配对非退化。
]

记 $G(alpha,omega)=mat(delim: "(", alpha,-omega; omega,alpha)$。

#theorem[实标准形与群模型][
若 $A$ 为实斜对称矩阵，则 $op("det")(1+A)!=0$，且 $C(A)$ 正交并满足 $C(C(A))=A$。若 $S$ 正交且 $op("det")(1+S)!=0$，则 $C(S)$ 斜对称且 $C(C(S))=S$。任意实正交矩阵 $S$ 均存在符号矩阵 $Z$ 和斜对称矩阵 $A$，使 $S Z=C(A)$、$abs(A_(i j))<=1$，并在指标集非空时满足 $op("det")(S Z)=1$。实矩阵的复化可对角化，当且仅当其最小多项式无平方因子，也当且仅当相应实线性算子半单；此时它实相似于由一维实块和 $G(alpha_j,omega_j)$ 组成的块对角阵，并可取正频率。非中心元在 $"SL"(2,bb(R))$ 中按迹分为椭圆、双曲、抛物三类，其模型参数刻画共轭类；投影到 $"PSL"(2,bb(R))$ 后抛物类合并为两个。由 $mat(delim: "(", A,x; 0,1)$ 组成的齐次矩阵群 $"SE"(n,R)$ 同构于平移群与 $"SO"(n,R)$ 的半直积。
]

主理想整环上的矩阵可由两侧可逆矩阵化为矩形对角形；整数情形可取依次整除的正不变因子，原始行约化保持整数右核，且实数域上的行张成维数等于原秩。除法环上，无零行既约行阶梯形由其行空间唯一决定，并参数化各维子空间。Sourour 定理把阶至少为二的非标量可逆方阵分解为两个相似于指定非零对角上三角矩阵的因子；Rodman 定理则在特征不为二时，以相似于负矩阵刻画可逆矩阵分解为可逆交替矩阵与对称矩阵之积。替换列子式满足 Plücker 恒等式并给出边框子式判据。行循环矩阵代数同构于 $R[X]/(X^n-1)$；倒置保持行列式，中心对称矩阵类对乘法、逆与伴随矩阵封闭。

#theorem[分块消元与分解][
对 $M=mat(delim: "(", A,B; C,D)$ 及矩阵 $G$，令 $S_G=D-C G B$。若 $C G A=C$ 且 $A G B=B$，则单位三角剪切将 $M$ 化为以 $A$ 和 $S_G$ 为对角块的矩阵；交换环上有 $op("det") M=op("det") A op("det") S_G$，域上有 $op("rank") M=op("rank") A+op("rank") S_G$，对称情形具有相应的符号差可加性，另一主块情形由对称性得到。正定分块矩阵自动满足 $C=B^T$，其两个 Schur 补均正定，并满足
$ (A-B D^(-1) C)^(-1)=A^(-1)+A^(-1)B(D-C A^(-1)B)^(-1)C A^(-1) $。
Redheffer 星积由消去内部变量得到级联关系。实对称矩阵半正定，当且仅当它具有零主元归一化的规范 $L D L^T$ 分解，其秩等于非零主元数。星有序域上，Moore–Penrose 伪逆满足反序律，当且仅当 $[A^+A,B B^H]=0$ 且 $[B B^+,A^H A]=0$。
]

#proof[以 $G$ 构造上下单位三角剪切，左乘消去 $C$，右乘消去 $B$；两个吸收条件保证同时消元并给出分块分解。正定情形由二次型配方得到 Schur 补公式，Woodbury 公式随之成立。规范分解由逐次加边归纳得到，Redheffer 星积则直接消去内部结点变量；反序律的条件由两个投影与相应 Gram 矩阵的交换性验证。]

#theorem[谱原理与稳定性][
设实对称矩阵 $H$ 的特征值按降序排列，$Q$ 的列标准正交，则 Ky Fan 原理给出
$ sum_(j=n-c+1)^n lambda_j(H) <= op("tr")(Q^T H Q) <= sum_(j=1)^c lambda_j(H) $。
正、负谱部分给出 $H=H_+-H_-$，其中 $H_+=(H+sqrt(H^2))/2$；正谱平方能量具有变分刻画，其平方根关于 Frobenius 范数是一阶 Lipschitz 的。对复可逆矩阵 $g$，Benoist 公式为 $lim_(m -> infinity) root(m,sigma_i(g^m))=mu_i(g)$，其中两侧分别按奇异值和特征值模排序。限制可逆性定理保证列像均为单位向量的算子具有大小为 $d/norm(T)^2$ 的固定比例的列子集，使其 Gram 矩阵具有统一正下界。非负增益矩阵的谱半径严格小于 $gamma$，当且仅当存在正向量使其作用后逐分量严格小于 $gamma$ 倍；这给出加权块压缩及不动点结论。对称且行和为一的矩阵若分歧谱半径严格小于一，则有界扰动和消失步长下的迭代趋于一致。
]

矩阵的 spark 是非零核向量支集大小的下确界；行列刚性是使扰动后秩至多为 $r$、且每行每列非零元数均至多为 $t$ 的最小 $t$。正互反矩阵的元素严格为正并满足互逆关系；矩形行随机矩阵元素非负且每行和为一。

#theorem[稀疏、刚性与凸结构][
矩阵处于一般线性位置，当且仅当 $m+1<=op("spark")(A)$；支集至多为 $k$ 的向量由线性测量唯一确定，当且仅当 spark 严格大于 $2k$。对非零 $q$，字典 $[I_(q^2),F_(q^2)]$ 的 spark 为 $2q$；具有连续独立分布的实矩阵几乎必然处于一般线性位置，二元矩阵提升到特征零域保持严格的 spark 下界。Valiant 刚性在代数闭包扩张下不变，行列刚性对矩阵乘积次乘乘，并对 Kronecker 积满足相应界。正互反矩阵乘法一致，当且仅当存在正权向量 $w$ 使 $m_(i j)=w_i/w_j$；权向量在正数倍缩放意义下唯一，三阶情形只需一条传递等式。矩形行随机矩阵可按乘积权重分解为矩形置换矩阵的凸组合；在线性有序域上，这些置换矩阵恰为随机多面体的极点。
]

== 矩阵的结构、分解与谱性质

设 $I$ 为有限指标集，$R$ 为含幺环，$1$ 为全一列向量。行和、列和恒为 $1$ 的可逆矩阵分别组成 $op("RS")_I(R)$ 与 $op("CS")_I(R)$；逆转置给出二者的群同构。当 $I$ 非空且 $K$ 为域时，行和映射 $op("GL")_I(K) arrow.r.twohead K^I without \{0\}$ 满射。选择矩阵是对角元取 $0$ 或 $1$ 的对角矩阵，投影矩阵满足 $P^2=P$。上三角、常对角及上 Toeplitz 矩阵构成子环链 $V_n(R) subset D_n(R) subset T_n(R)$，其中 $V_n(R)$ 环同构于 $R[X]/(X^n)$。酉群可借恒等块嵌入更大的酉群。

#lemma[秩不等式][设 $K$ 为除环，并约定映射乘积表示复合。若 $g:V_1 -> V_2$、$f:V_2 -> V_3$ 为线性映射且 $V_2$ 有限维，则
$ op("rank") f+op("rank") g <= op("dim")_K V_2+op("rank")(f g) $
且等号成立当且仅当 $op("ker") f subset.eq op("range") g$。若 $h:V_1 -> V_2$、$g:V_2 -> V_3$、$f:V_3 -> V_4$ 且 $op("range") g$ 有限维，则
$ op("rank")(f g)+op("rank")(g h) <= op("rank") g+op("rank")(f g h) $
且等号成立当且仅当 $op("range") g inter op("ker") f subset.eq op("range")(g h)$。Frobenius 不等式的矩阵形式对交换整环同样成立。]
#proof[将 $f$ 限制到 $op("range") g$ 上并比较核与像的维数，即得 Sylvester 不等式及其等号条件。对三项复合反复应用同一核—像分解即可。]

#theorem[单位分解][设 $R$ 为含幺结合环，$I$ 为有限指标集且 $op("card")(I)>=2$。每个矩阵 $M$ 都可写成 $M=U_1+U_2+U_3$，其中各 $U_i$ 均可逆。若 $R$ 为域，则每个这样的矩阵还可写成两个可逆矩阵之和。]
#proof[一般环的情形利用上双对角矩阵与伴随移位单位的分解，再加入严格上、下三角的单位移位。域情形先用初等剪切化为对角矩阵，再将对角矩阵拆成两个循环移位修正。]

一维时维数条件是锐的：$4$ 不能在整数矩阵环中写成三个单位之和，而 $bb(F)_2$ 上的一阶单位矩阵不能写成两个单位之和。在 Bass 稳定范围一的交换环上，一般线性群具有三因子三角分解。满秩列基给出矩阵的精确分解，Cramer 公式把系数写成换列子式之比；两个基本系统可解时，Toeplitz 逆可由循环矩阵与上三角切片重构。树角矩阵在树的测地路径上满足 $A_(i j)A_(k k)=A_(i k)A_(k j)$；可逆且内点对角元非零时，其逆仍为弱树对角。特征零域上的上三角幂具有多项式—指数表示，幂秩差则决定幂零矩阵的 Jordan 分拆。

对交换环上的分块矩阵 $M=mat(delim: "(", A, B; B, A)$，取
$ P=mat(delim: "(", 1, 0; -1, 1), quad Q=mat(delim: "(", 1, 0; 1, 1) $
则
$ P M Q=mat(delim: "(", A+B, B; 0, A-B) $
故 $chi_M=chi_(A+B)chi_(A-B)$。对实对称矩阵 $A$，其特征值的第 $k$ 个初等对称多项式记为 $sigma_k(A)$；它等于所有 $k$ 阶主子式之和，并满足 $sigma_1(A)=op("tr")A$、$sigma_N(A)=op("det")A$。这些不变量对矩阵元连续，并可直接应用于二阶导数矩阵。

#theorem[Autonne–Takagi 分解][每个复对称矩阵 $A$ 都可写成
$ A=U op("diag")(s) U^top $
其中 $U$ 为酉矩阵，$s_i>=0$ 且按非增序排列。对角元 $s_i$ 恰为 $A$ 的奇异值，因而复对称矩阵的酉转置合同分类完全由奇异值决定。]
#proof[结合复二次型的极值与奇异值理论，逐维选取 Takagi 向量并压缩到其正交补。酉性保证所得向量可组成所需基底。]

其欧氏算子范数还等于闭单位球上复二次型模的上确界。另一方面，对严格正的实对称核 $K$ 和严格正的边际向量 $a$，存在唯一正向量 $v$，使 $op("diag")(v)K op("diag")(v)$ 的行和与列和均为 $a$。

#proposition[主子式与符号对角共轭][设 $R$ 为整环，$A,B$ 为有限指标集上的对称矩阵。二者各阶主子式全部相等，当且仅当存在 $epsilon_i in \{1,-1\}$，使得
$ B=op("diag")(epsilon)A op("diag")(epsilon). $]
#proof[符号对角共轭显然保持主子式。反方向先由一、二阶主子式得到相同的对角元及逐项平方，再沿无弦圈比较行列式差，使符号逐边传播。]

Metzler 矩阵的非对角元均非负；若严格正的非对角元所成有向图强连通，则称其为非对角不可约。

#theorem[对称非负与 Metzler 矩阵的主谱][若 $A$ 为不可约的非负实对称矩阵，则其 Perron 根是最大特征值，并存在严格正的欧氏单位特征向量，相应特征空间为一维。对非对角不可约的对称 Metzler 矩阵 $L$，同一结论对其主特征值成立；主特征值小于零时，对每个 $x$ 均有 $op("exp")(t L)x -> 0$，大于零时则沿主特征向量指数增长。]
#proof[将 Metzler 矩阵加上充分大的标量矩阵，得到不可约非负矩阵，再应用 Perron–Frobenius 理论并减去该平移。对称性给出左右特征向量的一致性及 Rayleigh 商描述，指数结论则来自谱分解。]

矩阵求逆在正定锥上按 Loewner 序是算子凸的，故逆迹的实部也是凸函数；此外
$ sum_i (op("Re") B_(i i))^(-1) <= op("Re") op("tr")(B^(-1)) $
且等号当且仅当 $B$ 为对角矩阵。实对称矩阵的符号差等于正、负特征值个数之差，并可由特征多项式系数的符号变差计算；BKR 矩矩阵则能从多项式符号差恢复符号条件的重数。若三对角矩阵的上下次对角元乘积均为正，则它可经正对角共轭对称化，相邻阶的首、尾主子矩阵特征根严格交错。

#corollary[路径三对角矩阵的谱][令 $T_n$ 为次对角线和超对角线均为 $1$ 的 $n$ 阶矩阵，则其特征值为
$ mu_k=2 op("cos")(((k+1)pi)/(n+1)), quad 0<=k<n. $
其特征多项式是重标度的第二类 Chebyshev 多项式，正弦向量构成正交特征基，因而各次幂均可由该谱分解显式写出。]
#proof[行列式的三项递推给出 Chebyshev 递推；代入正弦向量并使用离散正弦正交性即可得到对角化。]

== 矩阵结构、对角化与加速共识

设 $R$ 为交换环，$K$ 为域。
#definition[相似与合同对角化][对指标集 $iota$ 上的方阵族 $(M_j)_(j in iota)$，若存在可逆矩阵 $P$ 及对角元族 $d_j$，使 $P^(-1)M_j P="diag"(d_j)$ 对所有 $j$ 成立，称该族可同时相似对角化；若改为 $P^(upright("T"))M_j P="diag"(d_j)$，则称其可同时合同对角化。]
#theorem[同时对角化判据][在域 $K$ 上，方阵族可同时相似对角化，当且仅当每个成员均可对角化且两两交换；等价地，存在由所有成员的共同特征向量组成的基。若 $2$ 在 $K$ 中可逆，则每个对称矩阵均合同于对角矩阵；无限域上的有限对称族，其秩亏情形可按线性束的最大秩及公共核约化为非退化块。]
#proof[必要性来自对角矩阵的交换性；充分性逐个分解特征空间，并以交换性保证相容。合同情形由合同消元及公共核分离得到。]
相似对角化对分块直和逐块成立，在代数闭域上等价于相应自同态半单；在约化交换环上，可对角化的幂零矩阵必为零。代数闭域且特征不为二时，二阶情形由特征判别式判定，纯量矩阵除外。

令 $J_m$ 为反序置换矩阵。Cauchy 矩阵由 $C(x,y)_(i j)=(x_i+y_j)^(-1)$ 定义；块 Toeplitz 矩阵的各块只依赖块指标差，块循环矩阵只依赖其模 $N$ 的差；中心对称矩阵满足 $J_m C J_n=C$。
#theorem[结构矩阵的精确公式][若 $x_i+y_j != 0$，则
$ op("det") C(x,y) = frac(product_(i<j)(x_j-x_i)(y_j-y_i), product_(i,j)(x_i+y_j)) $。
若 $omega$ 是域中的本原 $N$ 次单位根，$F_(r j)=omega^(r j)$，且 $L(c)$ 是由 $c$ 生成的循环矩阵，则
$ L(c)F=F"diag"(lambda), quad lambda_j=sum_r c(-r)omega^(r j) $。
实中心对称矩阵
$ C=mat(delim: "(", A, J_m B J_m; B, J_m A J_m) $
经正交矩阵
$ Q=frac(1,sqrt(2))mat(delim: "(", I_m,I_m; J_m,-J_m) $
化为
$ Q^(upright("T")) C Q=mat(delim: "(", A+J_m B,0; 0,A-J_m B) $，
故其特征多项式分解为两个块特征多项式之积。]
#proof[Cauchy 公式由交替性和次数比较得到；Fourier 模态给出特征向量，本原性使 Vandermonde 矩阵可逆；反序置换则分离对称与反对称子空间。]
矩形差分 Cauchy 矩阵适当选取 $r$ 行并补以 $n-r$ 个标准基行，可得满秩方阵。$N$ 块 Toeplitz 矩阵可嵌入 $2N$ 块循环矩阵的左上块，乘法遂化为循环卷积。奇数阶中心对称矩阵正交约化为一个加边块与 $A-J_m B$ 的直和；非负时 Perron 根约化到加边块，非负三阶矩阵的谱全为实数。

对 $W subset.eq bb(R)^n$，称非零且支撑在 $W$ 中极小的向量为初等向量；若 $y_i != 0$ 时 $x_i y_i>0$，则称 $y$ 符合 $x$。令 $kappa(W)$ 为初等向量非零坐标比绝对值的上确界，并与 $1$ 取最大；矩阵情形定义为 $kappa(A)=kappa(op("ker")A)$。
#theorem[共形回路分解][每个 $z in W$ 都是至多 $n$ 个符合 $z$ 的初等向量之和，且这些向量可排列使其尾部支撑严格递减。]
#proof[每步减去一个同号初等向量的适当倍数并使支撑减小，迭代即得结论。]
同一支撑的初等向量互为非零倍数，$op("ker")A$ 的初等向量支撑至多 $m+1$；$kappa$ 对非零行缩放和列重复不变。若这些初等向量均可整数化，记相应最大整数失衡为 $bar(kappa)(A)$，则添入整数行 $d$ 后
$ kappa(mat(delim: "(", A; d)) <= 2(m+1)norm(d)_infinity bar(kappa)(A)^2 $。
任意矩阵均可由左右可逆矩阵化为秩标准形，等维子空间有公共补；只要域元数大于二或阶数不为一，每个方阵都是两个可逆矩阵之和。设 $bb(F)_q$ 上 $B$ 为 $m times n$ 矩阵、$S$ 为 $m times m$ 矩阵，且二者按列拼接后满行秩，则对均匀随机 $Z$，
$ op("Pr")(op("rank")(B+S Z)=m)>1-frac(q^m,q^n(q-1)) $；
若 $q>2$ 或 $m<n$，该概率大于 $1/2$，两个此类事件可由同一 $Z$ 同时实现。

对域上方阵 $A$，记 $A^D$ 为 Drazin 逆，$k=op("ind")(A)$ 为使 $op("rank")A^k=op("rank")A^(k+1)$ 的最小非负整数。
#theorem[核心—幂零分解][每个域上方阵均有 Drazin 逆；$op("range")A^k$ 与 $op("ker")A^k$ 互为补空间。令 $C_A=A A^D A$、$N_A=A-C_A$，则 $C_A$ 群可逆，$N_A$ 幂零，$C_A N_A=N_A C_A=0$，且 $A=C_A+N_A$ 是核心部分指标至多一、幂零部分与核心部分双向零化的唯一分解。]
#proof[Fitting 直和给出可逆核心块与幂零核块；它们上的投影唯一。]
在带星序的域上，以 $A^dagger$ 表示 Moore–Penrose 逆。若 $k<=m$，Greville 公式为
$ A^D=A^m(A^(2m+1))^dagger A^m $。
EP 矩阵等价于 $A$ 与 $A^*$ 的列空间相同，此时 $A^D=A^dagger$。Core–EP 条件 $A^dagger C_A=C_A A^dagger$ 与 $k$-EP 条件 $A^k A^dagger=A^dagger A^k$ 等价。令
$ E_A=A^D A^k(A^k)^dagger,quad D_A=A^D A A^dagger,quad M_A=A^dagger A A^D,quad P_A=A^dagger C_A A^dagger $，
它们分别是 Core–EP、DMP、MPD、CMP 逆，均由三方程或给定值域与零空间唯一刻画；Core–EP 时 $D_A=M_A=P_A=A^D$。

对 $n>0$ 个节点，令 $J=n^(-1)1 1^(upright("T"))$、$Pi=I-J$。行和列均为 $1$ 的实方阵称为平衡共识矩阵；其 Kronecker 提升保持共识分量，分歧分量的演化由 $W-J$ 控制。任意多项式满足
$ P(W)=Pi P(W-J)+P(1)J $，
故 $P(1)=1$ 保持平衡性。令 $r=sqrt(rho)$，$Q_t(X)=T_t(X/r)/T_t(1/r)$；当 $r=0$ 时取 $Q_0=1$、$Q_t=X$。Liu–Morse 多项式满足 $P_0=1$、$P_1=(1+eta)X-eta$ 及 $P_(t+2)=(1+eta)X P_(t+1)-eta P_t$。
#theorem[加速共识的收缩率][设 $W$ 为对称平衡共识矩阵，$rho=norm(W-J)^2<1$。则
$ norm(Q_t(W)-J)<=2(1-sqrt(1-sqrt(rho)))^t $。
若 $W$ 半正定，取 $eta=(1-sqrt(1-rho))/(1+sqrt(1-rho))$，则
$ norm(P_t(W)-J)<=((1-sqrt(eta))t+2)(sqrt(eta))^t $。
相应地，$T>=log(4/epsilon)/(2sqrt(1-sqrt(rho)))$ 或 $T>=op("max")(2/sqrt(1-sqrt(rho)),log(4/epsilon)/sqrt(1-sqrt(rho)))$ 分别保证两种协议的算子范数平方不超过 $epsilon$。]
#proof[谱定理把范数化为分歧子空间上的多项式最大值；Chebyshev 极小极大界与 Liu–Morse 的第二类 Chebyshev 闭式分别给出两项估计。]
在 $mat(delim: "(", 4/5,1/5;1/5,4/5)$ 上，Liu–Morse 一步把分歧范数从 $3/5$ 降至 $5/9$；而在 $mat(delim: "(", 1/100,99/100;99/100,1/100)$ 上，虽 $norm(W-J)=0.98$，Liu–Morse 一步却放大分歧，说明半正定条件不可删去。

== 矩阵的谱扰动、相关矩阵与 Hadamard 构造

以下矩阵的指标集均有限，标量取自实数域或复数域。记 $A^H$ 为共轭转置，定义
$ chevron.l A,B chevron.r_F = op("tr")(A^H B), quad norm(A)_F^2 = sum_(i,j) abs(A_(i j))^2. $
Frobenius 范数满足三角不等式、Cauchy–Schwarz 不等式及矩形乘法次可乘性；更强地，
$ norm(A B)_F <= norm(A)_"op" norm(B)_F, quad norm(A)_"op" <= norm(A)_F <= sqrt(op("rank") A) norm(A)_"op". $

若 $A$ 为厄米矩阵，将其特征值按降序记为 $lambda_i(A)$，其中 $0<=i<n$。非零向量的 Rayleigh 商为
$ R_A(x) = op("Re") chevron.l x,A x chevron.r / norm(x)^2. $
极值特征值给出尖锐上下界，并在单位特征向量上达到；Courant–Fischer 公式为
$ lambda_k(A) = op("sup")_(op("dim") U=k+1) op("inf")_(x in U, norm(x)=1) R_A(x). $
半正定性等价于最小特征值非负，算子范数等于最小、最大特征值绝对值之较大者。Ky Fan 迹上界
$ op("Re") op("tr")(V^H A V) <= sum_(i=0)^(k-1) lambda_i(A) $
可由等距矩阵达到，而等距压缩的特征值与原矩阵交错。Horn–Lidskii 定理称，$A+B$ 的降序特征值优超 $A$ 的降序特征值与 $B$ 的升序特征值逐项之和。严格凸函数的 Karamata 等号仅在两向量互为重排时成立；正坐标上的倒数函数给出相应不等式。Ruhe 迹不等式
$ op("Re") op("tr")(A B) >= sum_(i=0)^(n-1) lambda_i(A) lambda_(n-1-i)(B) $
的等号刻画相反次序的同时酉对角化。对半正定 $A$ 与正定 $C$，还有
$ sum_(i=0)^(n-1) (lambda_i(A)+lambda_i(C)^(-1))^(-1) <= op("Re") op("tr")((A+C^(-1))^(-1)), $
且等号当且仅当二者可按同一降序同时酉对角化。

#theorem[Weyl 扰动定理][设 $A,B$ 为同阶厄米矩阵，特征值均按降序排列，则对每个 $k$，
$ abs(lambda_k(A)-lambda_k(B)) <= norm(A-B)_"op". $]

#proof[取 $A$ 的前 $k+1$ 个特征向量张成的子空间与 $B$ 的后 $n-k$ 个特征向量张成的子空间；二者维数之和大于 $n$，故有非零交向量。分别应用两个子空间上的 Rayleigh 商下界和上界，再交换 $A,B$，即得绝对值估计。]

由此，有序特征值连续依赖于厄米矩阵；若 $B-A$ 半正定，则每个降序特征值不减，并且
$ abs(lambda_k(A)-lambda_k(B)) <= norm(A-B)_F. $

在任意域上，特征值的几何重数不超过代数重数，故有限个特征值的几何重数之和不超过矩阵阶数。实矩阵的复化与取特征多项式可交换，并保持实根的代数重数；非实根成共轭对，故其总数为偶数。对实二次型定义惯量三元组 $(n_+,n_-,n_0)$，分别记录正、负、零部分的维数。Sylvester 惯性定理给出合同不变性，谱定理则把它们识别为实对称矩阵正、负、零特征值的个数。沿连续路径，若每点均实对称且可逆，则惯量不变；若两端惯量不同，则中途必有奇异点。

对角元全为 $1$ 的实方阵称为标准化矩阵；半正定的标准化矩阵组成 $d$ 维椭圆体 $cal(E)_d$。其元素均满足 $abs(R_(i j))<=1$，且该集合凸、闭、有界。秩为 $k$ 的成员恰可写成 $R=A A^T$，其中 $A$ 的各行为单位向量且列满秩；单位行因子还可右乘正交矩阵压缩到 $k$ 列。在非空有限指标集上，对称矩阵的块不可约性等价于其非对角支撑图连通。若标准化对称矩阵 $X$ 满足
$ X^2=op("diag")(u)X, $
则 $op("diag")(u)-X$ 半正定；块不可约时，$u$ 必为常数 $gamma>=1$。

#theorem[椭圆体极值点的秩][若 $1<=k$，则 $cal(E)_d$ 存在秩为 $k$ 的极值点，当且仅当
$ k(k+1)/2<=d. $]

#proof[取秩分解 $R=A A^T$。扰动判据表明，极值性等价于仅有零对称矩阵 $D$ 使 $A D A^T$ 的对角元全为零；对称矩阵的维数计数给出必要性，上三角坐标构造给出充分性。]

非极值点可分解为两个秩更低的椭圆体成员之开线段中点，因而椭圆体等于其极值点的凸包；每个成员至多是 $d(d+1)/2+1$ 个极值点的凸组合。

阶为 $N$ 的实 Hadamard 矩阵是元素属于 $lr(\{1,-1\})$ 的方阵，并满足
$ H H^T=H^T H=N I_N. $
实矩阵与整数矩阵的存在性等价；阶大于 $2$ 时必有 $4 divides N$。Sylvester 构造给出所有二的幂阶，Kronecker 积使存在的阶在乘法下封闭。

#theorem[Paley–Williamson 构造][设 $bb(F)_q$ 为奇数阶有限域。若 $q=4m+3$，由二次特征构造的 Paley I 型加边矩阵是阶 $q+1$ 的 Hadamard 矩阵；若 $q=4m+1$，由满足 $S^2=q I_(q+1)$ 的对称会议矩阵构造的 Paley II 型矩阵是阶 $2(q+1)$ 的 Hadamard 矩阵。若 $A,B,C,D$ 是 $n$ 阶对称循环正负一矩阵，且
$ A^2+B^2+C^2+D^2=4n I_n, $
则相应的 Williamson 阵列是阶 $4n$ 的 Hadamard 矩阵。]

#proof[Paley I 型矩阵的正交性归结为非零平移的 Jacobsthal 恒等式
$ sum_(x in bb(F)_q) chi(x)chi(x+a)=-1. $
II 型构造则由会议矩阵恒等式及交叉项的抵消得到。Williamson 情形利用循环矩阵彼此交换以及平方和恒等式展开阵列乘积。]

以周期自相关表述的 Williamson 序列与上述循环矩阵四元组等价。Hadamard 猜想断言每个正的 $4$ 的倍数阶都存在 Hadamard 矩阵；在此猜想下，正阶恰为 $1$、$2$ 及 $4$ 的倍数。三维 Hadamard 立方体要求元素为正负一，且每一方向的任意两个不同平行二层彼此正交。二阶立方体可取
$ H(i,j,k)=(-1)^(i j+j k+k i), quad i,j,k in lr(\{0,1\}). $
所有二的幂阶均存在，而大于一的奇数阶不存在。真立方体的每个二层都是普通 Hadamard 矩阵，故其阶大于二时也必须被四整除。

== 矩阵结构、非负谱与张量分解

设 $K$ 为域。Jordan 块 $J_k(mu)$ 的对角元均为 $mu$，第一条上对角线均为 $1$。给定正块长 $s_b$ 和特征值 $lambda_b$，按偏移 $o_b=sum_(j<b)s_j$ 依次放置，得到块对角 Jordan 矩阵。直接计算给出
$ op("dim") op("ker")(J_k(lambda)-mu I_k)^d = cases(op("min")(d,k) & lambda=mu, 0 & lambda!=mu) $
块矩阵的相应核维数为
$ op("dim") op("ker")(J(s,lambda)-mu I_n)^d = sum_(lambda_b=mu) op("min")(d,s_b) $

#theorem[Jordan 标准形][设 $A in M_n(K)$。若其特征多项式分裂，则存在可逆矩阵 $S$、正块长及特征值，使 $S^(-1) A S=J(s,lambda)$。块数据在块置换意义下唯一；代数闭域上分裂条件自动成立。若 $A$ 为实矩阵且其复化特征根全为实数，则同一结论在 $bb(R)$ 上成立。]

#proof[对阶数作强归纳，在广义特征空间上取反向 Jordan 链，并利用特征多项式在补空间上的整除性完成分裂。核维数公式识别各块长，因而给出唯一性。实情形先复化；根全实保证实特征多项式分裂，再应用一般结论。]

在含幺环 $R$ 中，$x=e+n$ 称为幂零清洁元，其中 $e^2=e$ 且 $n$ 幂零；若还有 $e n=!=$，则称强幂零清洁；$x=1+n$ 称为幂幺元。幂零清洁环中 $2$ 幂零，所有元素均可写成幂等元与单位之和。幂零双边理想上的幂等元可以提升，商环保持幂零清洁性，而布尔商环推出强幂零清洁。对域 $K$，存在 $n>0$ 使 $M_n(K)$ 幂零清洁，当且仅当所有正阶矩阵环均如此，也当且仅当 $K$ 同构于 $bb(F)_2$；但 $M_2(bb(F)_2)$ 不强幂零清洁。交换幂零清洁环的每个有限阶矩阵环均幂零清洁；局部交换环的情形等价于极大理想等于幂零根且剩余域同构于 $bb(F)_2$。布尔环及模 $2^k$ 的剩余类环给出例子。

对实向量，$a ≺ b$ 当且仅当 $a$ 位于 $b$ 的置换轨道的凸包中，也当且仅当 $a=D b$，其中 $D$ 为非负且行列和均为一的双随机矩阵。强矩阵序由 $A=D B$ 定义；方向序要求对每个向量 $v$ 均有 $A v ≺ B v$；弱序由 $A=R B$ 定义，其中 $R$ 行随机。强序蕴含方向序，方向序蕴含弱序；双向强序等价于相差一个行置换，$(0,1)$ 矩阵上的强序也只允许行置换。

称复多重集 $Lambda$ 为 $n$ 阶非负谱，若它是某个非负实矩阵复化后的特征根多重集。非负谱共轭封闭，特征值之和为非负实数，并含有支配所有模的 Perron 根；Johnson 正规化还可令实现矩阵的各行和等于该根。若 $X$ 列满秩且 $M X=X Omega$，Rado 恒等式为
$ chi_(M+X C) chi_Omega = chi_M chi_(Omega+C X) $
Brauer 的秩一情形把扰动 $M+v q^T$ 中的特征值 $mu$ 改为 $mu+v^T q$。下标从零起，Perfect 矩阵
$ P_m(i,j)=cases(1 & i+j<m, -1 & i+j=m, 0 & i+j>m) $
对称且可逆。若 $d$ 非增、非负，$d_0>0$，且 $m>=2$ 时 $d_1<d_0$，则 $P_m op("diag")(d)P_m^(-1)$ 逐项严格正，各行和均为 $d_0$，特征多项式为 $product_(i<m)(t-d_i)$。

#theorem[Suleimanova 谱与对角实现][设
$ Sigma=lr(\{ z in bb(C) | op("Re") z<=0 and abs(op("Im") z)<=abs(op("Re") z) \}) $
并设共轭封闭的多重集 $S$ 的元素均属于 $Sigma$，且 $abs(S)+1=n$。把 $lambda_1 in bb(R)$ 加入 $S$ 所得多重集为非负谱，当且仅当
$ lambda_1+sum_(z in S)op("Re") z>=0 $
其中求和按重数计算。此时每个非负向量 $omega$，只要其坐标和等于右端，便可作为某个非负矩阵 $A$ 的对角线，并可令 $A_(i j)>=omega_j$。特别地，取 $lambda_1=-sum_(z in S)op("Re") z$ 与 $omega=0$，得到零对角的常行和实现。]

#proof[把实特征值与共轭对排成分块下三角的零行和矩阵，再作全一向量与平衡向量的秩一修正；扇形估计保证所得矩阵非负。随后应用 SJC 对角实现引理加入指定对角，必要性则由非负矩阵的迹非负得到。]

对列数相同的矩阵，Khatri–Rao 积满足 $(A ⊙ B)_c=a_c ⊗ b_c$ 及混合乘积律
$ (M_1 ⊗ M_2)(A ⊙ B)=(M_1 A) ⊙ (M_2 B) $
其 Gram 矩阵由两个因子 Gram 矩阵逐项相乘得到。幂约化矩阵满足 $R_k e_c=e_c ⊗ e_c$ 与 $R_k^T R_k=I_k$；按字典序排列的 Kronecker 积右乘高阶幂约化矩阵，恰好得到迭代 Khatri–Rao 积。逻辑矩阵均为列随机矩阵，乘法、Kronecker 积、半张量积及 Khatri–Rao 积保持列随机性，并保持概率单纯形。

对实或复有限阶张量，固定第 $k$ 模指标得到切片。不同切片在每个模上均正交称为全正交；各模切片能量按指标非增称为模有序。

#theorem[高阶奇异值分解][每个有限阶张量 $H$ 均存在酉模矩阵 $V_k$ 及全正交、模有序的核张量 $S$，使 $H$ 由 $S$ 经各模酉变换得到。若 $H_(k)$、$S_(k)$ 为模 $k$ 展开，且 $K_(k)$ 为其余模矩阵的 Kronecker 积，则 $H_(k)=V_k S_(k)K_(k)^T$。核切片范数的平方等于相应展开矩阵奇异值的平方，故模奇异值在所有分解中相同；酉变换与模置换保持该结构。]

#proof[逐模对展开矩阵作奇异值分解，并按奇异值降序选取酉矩阵，再用逆变换构造核张量。展开的混合乘积公式使核的切片 Gram 矩阵对角化，从而得到全正交性及奇异值识别；模置换只改变指标的排列。]

例如，三阶 $2 times 2 times 2$ 对角核经非平凡 Givens 旋转因子可给出高阶奇异值分解，而常值一张量并非全正交。

== 矩阵分解、偏转置与拉普拉斯谱理论

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对 $m times n$ 矩阵 $A$，以
$ sigma_0(A) >= sigma_1(A) >= dots.c >= sigma_(min(m,n)-1)(A) $
表示按非增次序排列的奇异值。存在酉矩阵 $U,V$，使 $A=U D V^H$，其中 $D$ 为以这些奇异值为对角元的矩形对角矩阵；有序奇异值由分解唯一确定。最大奇异值、奇异值之和及
$ (sum_k sigma_k(A)^p)^(1/p) $
分别定义谱范数、迹范数和 Schatten $p$-范数，$p=2$ 时即为 Frobenius 范数。保留前 $r$ 个奇异值的截断分解记作 $A_r$。

#theorem[奇异值扰动与最佳低秩逼近][
若相关指标有定义，则 Weyl 与 Ky Fan 不等式分别给出
$ sigma_(i+j)(A+B) <= sigma_i(A)+sigma_j(B) $，$ sigma_(i+j)(A B) <= sigma_i(A)sigma_j(B) $。
此外，
$ abs(sigma_k(A)-sigma_k(B)) <= norm(A-B)_("op") $，
$ sum_k (sigma_k(A)-sigma_k(B))^2 <= norm(A-B)_F^2 $，
且
$ abs(op("tr")(A^H B)) <= sum_k sigma_k(A)sigma_k(B) $。
在秩不超过 $r$ 的矩阵中，$A_r$ 同时使谱范数误差和平方 Frobenius 误差达到最小；前者的最小值为首个被舍弃的奇异值，后者的最小值为被舍弃奇异值的平方和。
]
#proof[
Courant–Fischer 极小极大刻画给出 Weyl、Ky Fan 及 Lipschitz 型估计，酉不变性与迹对偶性给出 von Neumann 和 Mirsky 不等式。截断分解与尾部奇异值所张成的空间正交，因而直接给出两种范数下的最佳逼近。
]

对子空间 $U,V$，以 $norm(P_U(1-P_V))_("op")$ 定义其 $sin Theta$ 距离；Sylvester 谱间隙估计结合 Hermitian 扩张给出 Davis–Kahan 与 Wedin 型子空间扰动界。

在阵列模型中，中心化均匀线阵的导向向量为
$ a_N(u)_n=N^(-1/2)e^(i pi (n-(N-1)/2)u) $。
几何多径矩阵写成
$ H=sum_k g_k a_(N_r)(u_(r,k))a_(N_t)(u_(t,k))^H $，
而单条路径可由增益的实部、虚部及两个有效角 $psi_r,psi_t$ 表示，其中空间坐标满足 $u=sin psi$。方向网格上的原子 $D_(i j)$ 给出匹配滤波证据
$ C_(i j)=op("tr")(D_(i j)^H H) $；接收、发射导数字典和一维匹配滤波足迹分别由逐项求导与相应内积得到。

设 $E,A$ 为 $n$ 阶矩阵，$B,C$ 为输入、输出矩阵，并定义传递函数
$ H(s)=C(s E-A)^(-1)B $。若
$ S^H E T=I $，$ S^H A T=op("diag")(Lambda) $，
则称 $(E,A)$ 被 $S,T$ 双正交对角化。

#theorem[矩阵束的极点—留数展开][
令 $c_k$ 为 $C T$ 的第 $k$ 列，$r_k$ 为 $S^H B$ 的第 $k$ 行。只要 $s$ 避开所有 $Lambda_k$，便有
$ H(s)=sum_k (s-Lambda_k)^(-1)c_k r_k $，
其中 $c_k r_k$ 表示秩一外积。若仿射束满足
$ S^H A_2T=I $，$ S^H A_1T=op("diag")(-Lambda) $，
则 $C(A_1+p A_2)^(-1)B$ 具有同一展开，极点仍为 $Lambda_k$。
]
#proof[
双正交关系把 $s E-A$ 化为 $T^(-1)(s I-op("diag")(Lambda))S^H$，故其逆可逐项分解。仿射情形只需将 $s I-op("diag")(Lambda)$ 换成 $p I-op("diag")(Lambda)$。
]

在正则点有
$ H'(s)=-C(s E-A)^(-1)E(s E-A)^(-1)B $。
低秩参数化 $A+p U V$ 满足
$ (A+p U V)^(-1)=A^(-1)-A^(-1)U(I+p V A^(-1)U)^(-1)V A^(-1) $；
若 $V A^(-1)U$ 可对角化为非零特征值 $d_i$，则相应传递函数具有常数直通项和极点 $-(d_i)^(-1)$。双正交分解下，Hurwitz、Schur 与余 Schur 稳定性分别等价于 $op("Re")(Lambda_k)<0$、$norm(Lambda_k)<1$ 与 $norm(Lambda_k)>1$；Hurwitz 束构成开集，并满足闭右半平面上的统一预解式衰减界。

对二分矩阵 $A$，左偏转置由
$ (A^tau)_(p,q)=A_((q_1,p_2),(p_1,q_2)) $
定义，右偏转置则逐块转置；二者均为对合线性等价。若 $A$ 与 $A^tau$ 均半正定，则称 $A$ 具有正偏转置。二分实排矩阵的秩称为二分 Schmidt 秩，它在右偏转置及可逆局部变换下保持不变。

对线性映射 $Phi:M_n(K) arrow.r M_k(K)$，$m$ 重块放大保持半正定性称为 $m$-正性，对所有 $m$ 成立时称为完全正性；对偏转置后的块放大作同样定义得到余正性。令 $J(Phi)$ 为 $Phi$ 作用于未归一化最大纠缠矩阵所得的 Choi 矩阵，则 Choi 判据断言：$Phi$ 完全正当且仅当 $J(Phi)$ 半正定；$Phi$ 完全 PPT 当且仅当 $J(Phi)$ 具有正偏转置。映射 $X arrow.r X+op("tr")(X)I$ 完全 PPT，而 $X arrow.r op("tr")(X)I-X$ 完全余正定、$1$-正但非 $2$-正。PPT 矩阵还满足右偏迹的秩不超过原矩阵的秩。最大纠缠矩阵本身半正定，但其偏转置不正，故半正定性不能推出正偏转置。

实方阵 $L$ 称为拉普拉斯矩阵，是指其非对角元非正且每行之和为零；相应有向图在 $L_(i j)<0$ 时含有弧 $i arrow.r j$。复方阵 $A$ 的幂收敛，当且仅当其特征值均位于闭单位圆、单位圆上的特征值只能是 $1$，并且
$ op("rank")((I-A)^2)=op("rank")(I-A) $；此时
$ A^infinity=I-(I-A)(I-A)^\# $。

#theorem[拉普拉斯谱、零空间与扇形定理][
设 $L$ 为 $n$ 阶实拉普拉斯矩阵，$Gamma$ 为其有向图。则存在 $alpha>0$ 及对角元严格为正的行随机矩阵 $P$，使 $L=alpha(I-P)$；$L$ 是奇异 $M$-矩阵，非零特征值的实部严格为正，且
$ op("rank")(L^2)=op("rank")(L) $，故零特征值半单。右核向量在每个汇强连通分量上常值，限制到这些分量给出
$ op("ker")L tilde.eq bb(R)^S $，其中 $S$ 为汇强连通分量集合。若 $d(Gamma)$ 表示入森林维数，则
$ op("dim")op("ker")L=d(Gamma) $，$ op("rank")(L)=n-d(Gamma) $，且零的代数重数也是 $d(Gamma)$。当 $n>=2$ 时，每个特征值 $mu$ 满足
$ abs(op("Im")(mu))sin(pi/n) <= op("Re")(mu)cos(pi/n) $，
等价地，$abs(op("arg")(mu))<=pi/2-pi/n$。
]
#proof[
分解 $L=alpha(I-P)$ 将问题化为行随机矩阵；正对角排除非平凡的单位圆特征值，而秩恒等式给出指标一，从而得到半单性。图上的离散极大值原理给出汇分量同构，森林展开给出入森林维数。扇形估计选取围绕原点的极小凸包多边形；在余弦非负且角度和为 $k d e l t a$ 时，切线不等式
$ cos x <= cos delta-sin delta(x-delta) $
及乘积界
$ product_r cos x_r <= (cos delta)^k $
给出所需估计，等号刚性迫使各角度均为 $delta$。行随机版本由 $L=alpha(I-P)$ 得到。
]

作为推论，实 $M$-矩阵的特征值实部非负，并满足同一辐角界；块不可约拉普拉斯矩阵中的等号情形由上述乘积刚性归结为正多边形构型。

== 置换型矩阵、支撑图案与矩阵幂和

设 $R$ 为交换环。称一个 $m times n$ 矩阵 $A$ 为置换型矩阵，如果任意两行只相差列指标的置换，即对任意 $i_1,i_2$ 存在置换 $sigma$ 使 $A_(i_2,j)=A_(i_1,sigma(j))$。方阵若同时属于正交群，则称为正交置换型矩阵。记 $L_n(R)$ 为全体 $n$ 阶置换矩阵的 $R$-线性张成；逐项乘积为零的两个矩阵称为 Hadamard 正交。置换型在行列置换、重新编号、逐项映射和数乘下保持，零矩阵、常矩阵和置换矩阵均是其例，而 $L_n(R)$ 对转置与乘法封闭。若 $1!=0$，图像两两不交的置换所对应的置换矩阵两两 Hadamard 正交，其任意线性组合仍为置换型。$L_n(R)$ 中矩阵的行和与列和均等于同一标量 $s$；若矩阵正交且 $n>=1$，则 $s^2=1$，在整环中 $s$ 为 $1$ 或 $-1$。

任意阶行循环矩阵均为置换型。令 $C_+(x,y)$ 为首行是 $(x,y,1-x-y)$ 的三阶行循环矩阵，并令 $f(x,y)=x^2+y^2-x-y+x y$。则 $C_+(x,y)$ 正交当且仅当 $f(x,y)=0$。定义
$ cal(X)_1(K)=lr(\{C_+(x,y) | x,y in K, f(x,y)=0\}) $，
其余三族由该集合取负及左乘交换 $1,2$ 的置换矩阵 $P_(12)$ 得到。

#theorem[三阶正交置换型矩阵的分类][
设 $K$ 为域。一个三阶矩阵是正交置换型矩阵，当且仅当它属于
$cal(X)_1(K)$、$-cal(X)_1(K)$、$P_(12)cal(X)_1(K)$ 或 $-P_(12)cal(X)_1(K)$。
]

#proof[
行循环性给出置换型，而逐行正交方程给出曲线方程 $f=0$。对一般矩阵，以首行为基准比较另外两行的置换，转置对塌缩将非循环配置化为含重复项的边界配置。剩余配置恰好由取负和左乘 $P_(12)$ 得到。
]

对元素均为 $0$ 或 $1$ 的自然数矩阵 $M$，其行重为 $sum_j M_(i j)$，两行的图案内积为 $sum_j M_(i j)M_(k j)$，列的情形由转置定义。若不同两行及不同两列的内积均不为 $1$，称 $M$ 为四角图案。对行集 $S$，令
$ T(S)=lr(\{j | sum_(i in S) M_(i j)>=2\}) $。
若每个无孤立行的 $S$ 均满足 $abs(S)<=abs(T(S))$，称 $M$ 行强四角；列强四角由转置定义，二者同时成立时称强四角。矩阵的非零图案在非零位置取 $1$，其余取 $0$；若它等于某个酉矩阵的非零图案，便称其支撑酉矩阵。强四角蕴含四角，相关性质在置换等价和分块直和下保持。若强四角图案的某行或某列重为 $1$，且交点为 $1$，则它置换等价于一个一阶单位块与较低阶强四角图案的直和。

#theorem[低阶图案的支撑刻画][
设 $M$ 为阶数不超过 $4$ 的 $(0,1)$-图案。下列条件等价：$M$ 支撑一个有理正交矩阵；$M$ 支撑一个实正交矩阵；$M$ 支撑一个复酉矩阵；$M$ 没有零行或零列，并且强四角。
]

#proof[
若图案支撑酉矩阵，则限制到重列上的各行非零且两两正交，由此得到行强四角不等式；转置给出列情形，可逆性排除零行和零列。反向利用权为 $1$ 的分块约化、置换等价及有限个不可约低阶图案的逐一构造；所得有理正交实现同时给出实正交和酉实现。
]

令 $P_(n,k)(R)$ 为由全体 $n$ 阶矩阵的 $k$ 次幂生成的加法幺半群。McLaughlin 序列
$ Y_n(t,delta)=sum_(r=0)^(floor(n/2)) binom(n-r,r)t^(n-2r)(-delta)^r $
满足 $Y_(n+2)=t Y_(n+1)-delta Y_n$，并给出二阶矩阵幂的显式表达；其迹由 Lucas 序列及 Girard–Waring 公式给出。Katre–Garge 判据表明，当 $n,k>=2$ 时，矩阵属于 $P_(n,k)(R)$ 当且仅当其迹属于由幂迹生成的加法子群，并有相应的加法幺半群及模 $k!R$ 版本。特别地，迹为零的矩阵都是 $k$ 次幂之和；若所有 $m$ 阶矩阵都是 $k$ 次幂之和，则对 $1<=m<=n$，所有 $n$ 阶矩阵亦然。

设 $p$ 为素数，$s in bb(N)$。Richman 的 Witt 幽灵子环 $W(p,s,R)$ 是第 $s$ 个幽灵分量的值域，并可写成
$ W(p,s,R)=lr(\{sum_(i=0)^s p^i x_i^(p^(s-i)) | x_0,dots,x_s in R\}) $。
素数幂迹定理断言，对任意方阵 $M$ 都有 $op("tr")(M^(p^s)) in W(p,s,R)$。另一方面，若 $k>=2$，且 $c in W(p,v_p(k),R)$ 对每个满足 $p divides k$ 的素数 $p$ 成立，则伴随矩阵构造给出 $k$ 阶矩阵 $A$ 使 $op("tr")(A^k)=c$。

#theorem[Richman 幂和判据][
设 $R$ 为交换环，$2<=k<=n$，且 $M$ 为 $n$ 阶矩阵。则 $M$ 是若干个 $k$ 次幂之和、$M$ 是至多七个 $k$ 次幂之和，以及对每个满足 $p divides k$ 的素数 $p$ 都有 $op("tr")(M) in W(p,v_p(k),R)$，三者等价。若 $k=p$ 为素数，则“七”可改为“五”，且最后一个条件化为 $op("tr")(M)=x_0^p+p x_1$，其中 $x_0,x_1 in R$。
]

#proof[
必要性由素数幂迹定理及迹的可加性得到。充分性先由 Katre–Garge 判据归约到迹，再用伴随矩阵构造实现幽灵子环中的元素，并以迹为零的矩阵和保幂的分块嵌入补足其余部分。素数指数情形利用一个整系数幺模矩阵的幂构造，将七项分解压缩为五项。
]

当 $2!=0$ 时，上述四族两两不交，三阶正交矩阵属于 $L_3(K)$ 当且仅当它是置换型矩阵，且三阶正交置换型矩阵对乘法封闭；四元域 $bb(F)_4$ 中则存在属于 $O_3(bb(F)_4) inter L_3(bb(F)_4)$ 但不置换型的矩阵，说明特征限制必要。除环 $K$ 上的 $n$ 阶 Grover 矩阵满足 $(G_n)_(i j)=frac(2,n)-delta_(i j)$；当 $n$ 在 $K$ 中可逆时，它是正交置换型矩阵，并属于置换张成。最后，对 $n=2,3,4$，由 $J_(n-1)$ 添一零行和一零列得到的图案强四角却不支撑酉矩阵，说明无零行或零列的条件不可省略。

== 矩阵结构、子式与随机链

设 $A$ 为交换环 $R$ 上的 $n$ 阶方阵。对有限指标集 $s$，$A[s]$ 表示同时保留 $s$ 中行列所得的方阵；若它可逆，定义主 Schur 补
$ A/s=A[s^c,s]-A[s^c,s]A[s]^{-1}A[s,s^c] $
主子矩阵的行列式即相应主子式，并保持对称性、厄米性、正半定性、正定性和对角性。若 $op("det") A[s]$ 为单位，则
$ op("det") A=op("det") A[s] op("det")(A/s) $
厄米矩阵的正半定性可由正定主块及其 Schur 补判定，正定矩阵的主 Schur 补仍正定。保序删除由严格递增嵌入的补集给出，并保持厄米性。

#definition[行列式因子与 Smith 不变量][对整数矩阵 $A$，令 $Delta_k(A)$ 为全部 $k$ 阶子式的规范最大公因数，$Delta_0(A)=1$；令 $r(A)=op("rank")(A_(bb(Q)))$，并在 $i<r(A)$ 时令 $d_i=frac(Delta_(i+1)(A),Delta_i(A))$，其余 $d_i$ 置零。]

#theorem[Smith 秩的交错与模判别][这些 $d_i$ 构成非负整除链，满足 $product_(i=0)^(k-1)d_i=Delta_k(A)$，并在转置和双侧幺模变换下不变。若 $B$ 由 $A$ 删去 $a$ 行、$b$ 列得到，则在域上对通常秩、在整数上对 $r$ 均有 $r(B)>=r(A)-a-b$。对素数 $p$，模 $p$ 的秩等于不被 $p$ 整除的非零 $d_i$ 的个数，故 $p$ 整除 $d_i$ 当且仅当模 $p$ 的秩不超过 $i$。]

#proof[Smith 对角形给出不变因子公式及模素数的计数。秩交错可逐次删去一行或一列，并由子式刻画秩得到。]

给定节点 $z_0,dots,z_(K-1)$，令
$ V_(L,K)(z)=(z_k^m)_(0<=m<L, 0<=k<K), quad v_M(w)=(w^m)_(0<=m<M) $
对长度为 $L$ 的信号 $y$ 和 $M<=L$，令其 Hankel 轨迹矩阵为
$ Y_(L,M)(y)=(y_(m+i))_(0<=m<M, 0<=i<L-M+1), quad G_(L,M)(y)=Y_(L,M)(y)Y_(L,M)(y)^H $
其中 $H$ 表示共轭转置。

#theorem[Vandermonde 满秩与空间平滑][若 $K<=L$ 且节点互异，则 $V_(L,K)(z)$ 列满秩；在实数域或复数域上，其 Gram 矩阵正定。若 $y=V_(L,K)(z)s$，其中 $K<=M$、$K<=L-M+1$ 且每个 $s_k!=0$，则 $G_(L,M)(y)$ 的列空间等于 $V_(M,K)(z)$ 的列空间，且其秩为 $K$。在复数域上，若 $K+1<=M$，且 $E_n$ 的列空间为 $V_(M,K)(z)$ 列空间的正交补，则 $E_n^H v_M(w)=0$ 当且仅当 $w$ 是某个节点。]

#proof[前 $K$ 行给出通常 Vandermonde 矩阵的转置，故得到满秩及 Gram 矩阵的正定性。代入 $y=V_(L,K)(z)s$ 可得平滑分解
$ Y_(L,M)(y)=V_(M,K)(z)op("diag")(s)V_(L-M+1,K)(z)^T $
两个满秩因子遂给出秩与列空间结论。最后应用 Vandermonde 列空间对转向量的刻画即可。]

取 $E_n$ 为标准正交噪声基并令 $P=E_n E_n^H$，定义
$ p_P(zeta)=sum_(m=0)^(M-1)sum_(n=0)^(M-1)P_(m n)zeta^(M-1-m+n) $
其次数不超过 $2(M-1)$；在单位圆上，其零点恰由节点给出，这给出根 MUSIC 方法。

序列空间上的前移算子满而非单射。令 $T_n$ 为超对角移位矩阵，则其 $k$ 次幂只把坐标上移 $k$ 步，故 $T_n^n=0$，且
$ (I+c T_n)^(-1)=sum_(k=0)^(n-1)(-c)^k T_n^k $
反转矩阵 $J_n$ 满足 $J_n^2=I$ 及 $J_n T_n J_n=T_n^T$。Kronecker 积的幂逐因子分裂，并在指数达到较短阶数时消失；同阶情形仍由同一截断级数求逆。

实反对称矩阵的奇数阶行列式为零，且其负平方正半定；复反厄米矩阵的特征值均为纯虚数。

#proposition[对称分解与 Cayley 变换][在特征不为二的域上，方阵唯一分解为对称与反对称部分，二者关于 Frobenius 内积正交；复方阵也唯一分解为厄米与反厄米部分。若 $K$ 反厄米，则
$ C(K)=(I-K)(I+K)^(-1) $
为酉矩阵且 $C(C(K))=K$。反之，若 $U$ 为酉矩阵且 $op("det")(I+U)!=0$，则 $C(U)$ 反厄米且 $C(C(U))=U$。]

#proof[分解及其唯一性由直接计算得到，正交性来自迹的反对称性。由 $K^H=-K$ 可直接验证酉性，逆变换公式给出对合及逆命题。]

交换环上，若有限矩阵族的每个非空且至多含 $n$ 个成员的子和均奇异，则任意子和也奇异。

#theorem[保秩一加法满射的结构][设 $F$ 为域，$n>=2$，且 $Psi:M_n(F)->M_n(F)$ 为满射加法映射。若 $op("rank")A<=1$ 蕴含 $op("rank")Psi(A)<=1$，则存在可逆矩阵 $P,Q$ 和域自同态 $sigma$，使 $Psi(A)=P A^sigma Q$，或 $Psi(A)=P(A^sigma)^T Q$，其中 $A^sigma$ 表示逐项施加 $sigma$。]

#proof[有限子集原理由对子集大小归纳并使用行列式的多线性得到。分类时，秩一矩阵的极大线性子空间恢复行或列结构，加法性给出域自同态，满射性保证两侧矩阵可逆。]

一阶情形存在反例，故条件 $n>=2$ 是必要的。

设 $iota$ 为有限非空状态集，且每个 $Q(t)$ 均为行随机矩阵。令 $Phi(t,t)=I$、$Phi(t+1,t)=Q(t)$，并以 $Phi(t_2+1,t_1)=Q(t_2)Phi(t_2,t_1)$ 定义后向积；它们满足半群分解。行随机矩阵及其后向积保持概率分布，并在上确界范数下不扩张。零一型行随机矩阵是行选择矩阵，并对乘积封闭。绝对概率序列是一列概率分布，满足
$ psi(t+1)^T Q(t)=psi(t)^T $
称链遍历，若对每个起始时刻，后向积收敛到全一向量与某个概率向量的秩一外积。记
$ op("span")(u)=op("max")_(i,j in iota)abs(u_i-u_j) $

#theorem[非齐次随机链的遍历与绝对概率][每个行随机链都有绝对概率序列。链遍历当且仅当对所有 $t_0,u$ 有 $op("span")(Phi(t,t_0)u)->0$；此时极限向量构成唯一的绝对概率序列。若存在 $K>=1$ 和 $epsilon>0$，使每个 $K$ 步后向积都有一列元素全不小于 $epsilon$，则链遍历。若链在每个长度为 $K$ 的窗口内强连通，且对角元及所有正元有统一正下界，则链遍历，且每条前向轨道趋于共识。]

#proof[概率单纯形的紧性给出绝对概率序列的存在性。正列使跨度半范数按 $1-epsilon$ 收缩；窗口强连通与统一正下界使有限步乘积出现统一正列。极限的唯一性则由对任意终端分布的拉回收敛推出。]

同一收缩估计还给出有界扰动的定量稳定性；若扰动趋于零，则轨道跨度趋于零。例如，本原矩阵生成的常值链遍历；二状态矩阵
$ Q_(p,q)=mat(delim: "(", p, 1-p; 1-q, q) $
在 $p,q in (0,1)$ 时的绝对概率向量为
$ (frac(1-q,2-p-q),frac(1-p,2-p-q)) $
周期为二的非对称三状态链仍遍历，而恒等链不遍历；正非对角元趋于零的链说明统一正下界不可省略。

== 多重线性映射与近向量空间

设 $R$ 为交换半环，$iota$ 为有限指标集，$M_i$ 为 $R$-模，并分别取有限基 $b_i$，其指标集为 $kappa_i$。记 $c_i(j)$ 为 $b_i$ 的第 $j$ 个坐标泛函。对多重指标 $p$，令 $e_p=(b_i(p_i))_i$，并定义坐标形式
$ epsilon_p(m)=product_(i in iota)c_i(p_i)(m_i) $。
记 $cal(L)(M,N)$ 为相应的多重线性映射模。

#theorem[坐标基与秩公式][这些坐标形式满足 $epsilon_p(e_q)=delta_(p q)$，并构成标量值多重线性形式的一组基。若 $N$ 为 $R$-模，则任意 $f in cal(L)(M,N)$ 由
$ f(m)=sum_p epsilon_p(m)f(e_p) $
唯一确定；特别地，$f$ 的坐标就是 $f(e_p)$。若 $R$ 满足强秩条件，且各 $M_i$ 与 $N$ 有限自由，则
$ op("dim")_R cal(L)(M,N)=(product_(i in iota)op("dim")_R M_i)op("dim")_R N $。]

#proof[在基元组上比较即可得到双正交性与展开式。张量积的泛性质把上述基对应到纯张量基，故维数相乘；标量形式情形取 $N=R$。]

一般映射的各变量可独立退化。记 $rho_i(f)$ 为第 $i$ 槽根，即所有单槽线性特化的核之交；若所有槽根均为零，称 $f$ 逐槽非退化。给定子模族 $W_i$，满足 $W_i subset.eq rho_i(f)$ 的映射组成余法向子模，而商族上的多重线性映射与该子模自然线性同构。逐槽根取商所得映射逐槽非退化；交替映射的各槽根相同，双线性情形则还原为左右分离性。

若 $A$ 为交换 $R$-代数，有限指标张量积的标量扩张满足
$ times.o.big_(i in iota)(A times.o_R M_i) arrow.l.r.double A times.o_R (times.o.big_(i in iota)M_i) $；
它把纯张量族 $(a_i times.o_R m_i)_i$ 映为 $(product_(i in iota)a_i) times.o_R t(m)$，其中 $t(m)$ 是 $m$ 的纯张量。因此，以具有相容 $R$-作用的 $A$-模 $N$ 为值域的 $R$-多重线性映射，等价于底变换各因子后的 $A$-多重线性映射；张量值域的底变换由单位纯张量上的取值唯一刻画。

对自同态族 $phi_i$，定义槽导子
$ D_phi f(m)=sum_(i in iota)f(m^(i)) $，
其中 $m^(i)$ 仅把第 $i$ 个分量换成 $phi_i(m_i)$。恒等自同态给出 $D_"id"f=op("card")(iota)f$。两个槽导子的交换子等于按相反次序逐槽复合所得导子之差，并对指标余积上的杯积满足 Leibniz 法则。

若 $u$ 为对称 $k$-重线性形式，记 $Delta_(x_i)$ 为沿 $x_i$ 的前向差分，则
$ k!u(x_1,dots,x_k)=Delta_(x_1)dots Delta_(x_k)u(0,dots,0) $。
特征零时除以 $k!$ 即从对角值恢复 $u$；无挠值域中，对角值相等便推出形式相等。

分拆秩一是跨越某个非平凡二分割的乘积形式，分拆秩是最少加项数。在域上且 $V$ 有限维时秩有限；$k=2$ 时它等于相伴线性映射的值域维数。若每个置换差 $alpha-alpha^sigma$ 的分拆秩至多 $d$，则称 $alpha$ 为 $d$-近似对称。

阶 $k$、维数 $n$ 的超矩阵 $A$ 可视为 $k$-重线性形式。对矩阵 $Z$，令
$ A_Z(m)=sum_l A(l)product_(j=1)^k Z_(l_j,m_j) $，
即各模同时作线性变换。令第 $i$ 个收缩多项式为对 $A$ 的 $k-1$ 次缩并，超行列式 $"Det"_k(A)$ 定义为这组多项式的 Macaulay 结式。

#theorem[超行列式的合同律与零点][设 $R$ 为交换环，$1<=n$，$2<=k$。对 $n times n$ 矩阵 $Z$，
$ "Det"_k(A_Z)=op("det")(Z)^(k(k-1)^(n-1))"Det"_k(A) $。
若底域 $K$ 为代数闭域，则 $"Det"_k(A)=0$ 当且仅当存在非零 $x$ 使 $A$ 对 $x$ 的收缩为零。阶为 $2$ 时，$"Det"_2(A)$ 就是通常的行列式。]

#proof[收缩多项式在合同下由多项式复合给出，Macaulay–Jouanolou 复合公式遂给出行列式幂。结式的零点刻画给出共同非零零点；二次情形则化为 Sylvester 结式与矩阵行列式。]

标量群是带零群，并指定中心元 $epsilon$ 使
$ lr(\{x in F | x^2=1\})=lr(\{1,epsilon\}) $；
符号共轭即将 $alpha$ 送到 $epsilon alpha$。左近域是加法交换群、带零群且乘法左分配；右分配元组成除环子环。

近向量空间是带标量作用的交换群，满足通常的结合、单位及向量加法分配等标量作用公理，而标量加法方向只要求准核中的向量可合并，其中
$ Q(V)=lr(\{v in V | forall alpha in F, forall beta in F, exists gamma in F, alpha v+beta v=gamma v\}) $。
对非零 $u in Q(V)$，唯一满足
$ (alpha +_u beta)u=alpha u+beta u $
的运算使标量成为诱导左近域。近子空间是标量不变的加法子群。

近向量空间同态由加法同态与标量群乘法同构组成，并保持准核；在像非零处保持诱导加法，核与像均为近子空间。称非零准核向量 $u,v$ 兼容，若存在非零 $lambda$ 使 $u+lambda v in Q(V)$；若任意两者兼容，则空间正则。

#theorem[正则分解与维数][每个左近向量空间都分解为按兼容类索引的极大正则近子空间的内部直和，且分解在指标置换意义下唯一。每个空间都有标量基，任意两基等势，其基数定义近维数。向量 $v$ 的元素维数是把它表成准核向量之和所需的最少项数，它等于 $op("span")_F{v}$ 的近维数，并在正则分解上可加。]

#proof[同一诱导加法的准核纤维是其分配除环子环上的模，非零伸缩给出纤维间的半线性同构。兼容类的生成空间给出直和分解，极大性由纤维刻画推出。标量基的存在来自极大独立扩张与交换性质，等势性由 Steinitz 交换论证得到；元素维数的结论则由一维直和的最小性得到。]

坐标空间 $F^{(I)}$ 正则，其准核由 $lambda k$ 组成，其中 $k$ 取遍坐标均为分配元的向量；标准基向量处的诱导加法还原 $F$ 的加法。Dickson 耦合以随元素变化的除环自同构扭曲乘法；九元例子不满足右分配律，其分配元恰为素子域。普通除环模是特例，此时准核为整个空间，近维数等于通常秩。

欧氏特例中，单位球面上线性函数的最大值为向量范数；实对称二次型的最大值为最大特征值。二阶实对称矩阵 $mat(delim: "(", a, b; b, d)$ 的最大特征值为
$ lambda_+=frac(a+d+sqrt((a-d)^2+4b^2),2) $；
而非零阶谐波 $c op("cos")(n theta)+s op("sin")(n theta)$ 的最大值为 $sqrt(c^2+s^2)$。

== 非交换矩阵与非负超矩阵

设 $R$ 为半环，指标集均有限。维数相容时，行—列乘法与列—行乘法分别由
$ (A B)_(i j) = sum_k a_(i k)b_(k j), quad (A "cr" B)_(j i) = sum_k a_(k i)b_(j k) $
给出。前者是通常的矩阵乘法；转置满足 $(A B)^T=A^T "cr" B^T$ 而不倒序，在反半环中二者互化时次序反转。双边可逆矩阵构成两种一般线性群，转置给出其群同构。

设 $D$ 为除环。$A$ 的右列空间是映射 $x -> A x$ 的像，视为反环 $D^("op")$ 上的模，其维数即 $A$ 的秩。秩—零化度公式成立，右列秩等于左行秩，并存在内维数等于秩的分解。方阵可逆当且仅当满秩，单侧逆自动成为双侧逆；删除一行至多使秩下降 $1$，同时删除一行一列至多下降 $2$，而非零主元消去恰使秩下降 $1$。

在含幺结合环上，删去 $A$ 的第 $p$ 行和第 $q$ 列得到 $A^(p q)$。若该子式可逆，则 Gelfand–Retakh 拟行列式为
$ abs(A)_(p q)=a_(p q)-r_p(A^(p q))^(-1)c_q. $
它与环同态相容，在交换情形下与 Laplace 展开一致。分块矩阵的 Schur 补给出保持因子次序的显式逆公式。

#definition[超矩阵的收缩与特征对][设 $V$ 为有限指标集。$r$ 阶超矩阵是函数 $cal(A):V^r -> R$；若其值在任意模置换下不变，则称其对称。其向量收缩与齐次型分别定义为
$ (cal(A)x^(r-1))_i = sum_(i_2,dots,i_r) cal(A)_(i i_2 dots i_r) product_(j=2)^r x_(i_j), quad cal(A)[x^r]=sum_i x_i(cal(A)x^(r-1))_i. $
非零向量 $x$ 与 $mu$ 构成 H-特征对，是指 $cal(A)x^(r-1)=mu(x_i^(r-1))_i$；Z-特征对则满足 $cal(A)x^(r-1)=mu x$。对实非负超矩阵，记
$ cal(S)_r^+=lr(\{x in bb(R)^V | x_i>=0, sum_i x_i^r=1\}), $
并以复 H-特征值模的上确界定义谱半径 $rho(cal(A))$。]

阶分别为 $r+1$ 与 $k+1$ 的超矩阵，其 Shao 乘积的阶为 $"rk"+1$；该乘积满足结合律并保持逐项非负性。Kronecker 积使 H-特征值相乘，在对称非负情形下也使谱半径相乘。对非负超矩阵，关联有向图在 $i$ 与 $j$ 之间有弧，是指某个正项以 $i$ 为首指标并以 $j$ 为某个尾指标；弱不可约性等价于该图强连通。

#theorem[Perron–Frobenius 变分定理][设 $V$ 非空有限，$r>=2$，且 $cal(A)$ 为实对称非负 $r$ 阶超矩阵，则
$ rho(cal(A))=op("max")_(x in cal(S)_r^+) cal(A)[x^r]. $
球面点 $x$ 达到该最大值，当且仅当它是属于 $rho(cal(A))$ 的 H-特征向量。若 $cal(A)$ 弱不可约，则严格正的单位球面 H-特征向量唯一；这一存在唯一性在不对称的非负弱不可约情形下仍然成立。]

#proof[非负 $ell_r$ 球面紧而齐次型连续，故极大值存在；一阶最优性给出 H-特征方程。复特征值的模均不超过该极大值。弱不可约性通过关联图的强连通性排除边界退化，并由 Collatz–Wielandt 比较给出严格正性与唯一性。]

#corollary[Collatz–Wielandt 公式][对任意非负 $r$ 阶超矩阵，不必假设对称，
$ rho(cal(A))=op("max")_(x>=0,x!=0)op("min")_(x_i>0) frac((cal(A)x^(r-1))_i,x_i^(r-1))=op("inf")_(x>0)op("max")_i frac((cal(A)x^(r-1))_i,x_i^(r-1)). $
因此谱半径关于超矩阵的逐项序单调。]

为刻画本原性，令 $M(cal(A))_(i j)=cal(A)_(i j dots j)$，并令 $T_(cal(A))(x)_i=((cal(A)x^(m-1))_i)^(1/(m-1))$。若某次正迭代把每个非零非负向量映入严格正象限，则称 $cal(A)$ 本原。对 $m>=2$，这等价于某个 Shao 幂本质正，也等价于该幂的主化矩阵逐项严格正。以第 $j$ 列最终严格正定义 $j$-本原性，则它等价于某个可达集 $S_k(cal(A),j)$ 等于 $V$。若 $cal(A)$ 本原，则
$ gamma(cal(A))<= (abs(V)-1)^2+1, quad gamma(cal(A))=op("max")_(j in V)gamma_j(cal(A)). $
二阶情形恢复矩阵的本原指数，三阶 Wielandt 超矩阵达到上述界；强本原性则蕴含本原性。

在交换环上，以收缩齐次多项式组的 Macaulay 结式定义超行列式，并置
$ Phi_(cal(A))(lambda)=op("det")(lambda cal(I)-cal(A)). $
在代数闭域上，其根恰为 H-特征值；二阶时恢复矩阵行列式与特征多项式。

#theorem[Shao–Qi–Hu 迹公式][设 $V$ 非空有限，$r>=2$，$cal(A)$ 为复 $r$ 阶超矩阵，$d>=1$。若谱矩按特征多项式的根及其重数定义为 $S_d(cal(A))=sum_(lambda in op("Roots")(Phi_(cal(A))))lambda^d$，则
$ S_d(cal(A))=(r-1)^(abs(V)-1)tau_(cal(A))(d), $
其中 $tau_(cal(A))(d)$ 是按根指标分组的尾部元组、弧与出度阶乘比以及闭游走数组成的组合迹和。]

#proof[将收缩多项式组变形为 $x_i^(r-1)-t F_i$，对变形结式的负对数应用 Morozov–Shakirov 微分迹公式。比较 $t^d$ 的系数，并利用结式与超行列式的坐标无关性，即得所述等式。]

最后，Z-张量是所有非对角项均非正的超矩阵。非奇异 M-张量可由正对角部分减去非负超矩阵得到；它等价于存在严格正向量 $x$ 使 $cal(A)x^(m-1)$ 逐坐标严格正。对严格正右端 $b$，方程 $cal(A)x^(m-1)=b$ 有唯一严格正解，且这一性质对主子张量封闭。

== 永久式及其多维推广

设 $R$ 为交换半环，$I$ 为有限指标集。对矩阵 $A=(a_(i j))$，以 $S_I$ 表示 $I$ 上的置换群。

#definition[矩阵永久式][
$ "per"(A) = sum_(sigma in S_I) product_(i in I) a_(i,sigma(i)) $.
]

永久式关于每一行、每一列均线性，故可沿任一行或列作 Laplace 展开；零行或零列使其为零。分别缩放各行或各列时，永久式乘以相应缩放因子之积。行列重排不改变永久式，块对角矩阵的永久式等于各对角块永久式之积。

对 $n>=1$，令 $cal(G)_n=lr(\{ delta in \{-1,1\}^n | delta_0=1 \})$。

#proposition[Glynn 公式][
在任意交换环上，
$ 2^(n-1) "per"(A) = sum_(delta in cal(G)_n) (product_(i=0)^(n-1) delta_i) product_(j=0)^(n-1) (sum_(i=0)^(n-1) delta_i a_(i j)) $.
若域的特征不为 $2$，则可除以 $2^(n-1)$。
]

#proof[展开右端各乘积后，置换对应的符号特征和为 $2^(n-1)$，其余函数对应的特征和因正负号抵消而为零。]

记 $A_p=(a_(i j)^p)$ 为逐项 $p$ 次幂；负指数情形要求所有矩阵元非零。

#theorem[Borchardt–Carlitz–Levine 恒等式][
设 $F$ 为无限域，$A$ 为秩至多 $2$ 且无零元的方阵，则
$ "det"(A_(-2)) = "det"(A_(-1)) "per"(A_(-1)) $.
特别地，若 $C=(c_(i j))$ 满足 $c_(i j)=a_i+b_j != 0$，则对任意域均有
$ "det"(C_(-2)) = "det"(C_(-1)) "per"(C_(-1)) $。
]

#proof[秩至多二的矩阵可分解为两个外积之和。代入后，结论化为关于参数的有理恒等式；先在通用参数上验证，再利用无限域上非零多项式不能有无限多个零点。]

#theorem[分块与 Kronecker 积不等式][
设 $A$ 为逐项非负方阵，$I_0,\ldots,I_(r-1)$ 为指标集的两两不交分块，则
$ product_(k=0)^(r-1) "per"(A[I_k,I_k]) <= "per"(A) $.
若 $A$、$B$ 分别为 $n_1$、$n_2$ 阶逐项非负矩阵，且系数位于线性严格有序交换半环中，则
$ "per"(A)^(n_2) "per"(B)^(n_1) <= "per"(A times.o B) <= (n_1 n_2)! "per"(A)^(n_2) "per"(B)^(n_1) $。
]

#proof[分块不等式只需保留保持每个指标块的置换。Kronecker 积的下界由花环置换给出；上界将一般置换按纤维分解，并用非负整数矩阵的 Hall–König 分解控制重数。]

所有子式均非负的矩阵还满足 Lieb 的互补子矩阵永久式下界；将上述分块取为单点，即得对角元乘积不超过永久式。

令 $B(T)=mat(delim: "(", T, T; T, T)$。若 $T$ 的秩至多 $1$，则
$ "per"(B(T)) = binom(2 n, n) "per"(T)^2 $；
对任意二阶矩阵还有
$ binom(4, 2) "per"(T)^2 - "per"(B(T)) = 2 "det"(T)^2 $。
由此猜想的秩二块永久式不等式为：对实矩阵 $T$，若 $"rank"(T)<=2$，则
$ "per"(B(T)) <= binom(2 n, n) "per"(T)^2 $；秩一情形及 $n=0,2$ 已获证明。

称方阵部分可分解，是指存在非空指标子集 $S,T$，其基数之和等于 $abs(I)$，且 $S times T$ 上全为零；否则称其完全不可分解。

#theorem[Hartfiel 判别][
设 $abs(I)>=2$。矩阵 $A$ 完全不可分解，当且仅当其二分支撑图连通，并且每个非零位置均落在一条全由非零元组成的置换对角线上。
]

#proof[连通性排除由零块造成的分离，全支撑则保证每个非零位置均可扩充为置换对角线；两者合起来恰与不存在规定大小的零块等价。]

永久式还有若干自然推广。记 $"inv"(sigma)$ 为置换的逆序数，则
$ "per"_q(A) = sum_(sigma in S_n) q^("inv"(sigma)) product_i a_(i,sigma(i)) $，
且 $q=1$ 时得到永久式，$q=-1$ 时得到行列式。对称矩阵的配对和定义为
$ "Haf"(W) = sum_nu product_(e in cal(P)(nu)) w_e $，
其中求和遍历完美匹配；奇阶矩阵的配对和为零。对 $d$ 维超矩阵，令 $cal(D)_(d,n)$ 为所有对角线的集合，其中每条对角线含 $n$ 个两两在每个坐标上均不同的多重指标，则
$ "per"(A) = sum_(D in cal(D)_(d,n)) product_(alpha in D) A(alpha) $。
它在 $d=2$ 时退化为矩阵永久式，并沿每个切片线性且具有 Laplace 展开。

多随机永久式猜想断言：若 $d>=2$、$n>=1$，且 $n$ 为奇数或 $d$ 为偶数，则每个实多随机超矩阵的永久式均为正；$d=2$ 与 $n=1$ 的情形已经成立。

#example[必要条件的尖锐性][
取 $T=mat(delim: "(", 1, 1, 1; 1, -1, 0; 1, 0, -1)$，则 $"rank"(T)=3$、$"per"(T)=-1$，但 $"per"(B(T))=24>20=binom(6,3) "per"(T)^2$，故秩二条件不可删去。另一方面，三维二阶的奇偶 $0$–$1$ 超矩阵是多随机的，却有零永久式，说明多随机猜想中的奇偶条件同样不可省略。
]

== 指标张量积的结构、秩与唯一分解

设 $R$ 为交换半环，$(M_i)_(i in iota)$ 为一族 $R$-模。

#definition[指标张量积与槽位运算][
记 $cal(T)=⨂_(i in iota) M_i$。对因子族 $x=(x_i)$，纯张量也称可分解张量，记为 $⨂_(i in iota)x_i$；常值族给出 $⨂_(i in iota)x$，$M$ 的 $k$ 次张量幂记为 $M^(⊗ k)$。第 $j$ 槽插入 $I_j$ 把 $M_j$ 与其余槽位张量积的二元张量积线性同构到 $cal(T)$。在各因子的代数对偶所成的张量积上，$C_(j,v)$ 表示以 $v in M_j$ 收缩第 $j$ 槽。全体槽位置换的不动张量构成对称子模；只允许块内置换时得到分块对称子模。
]

#definition[Segre 锥与张量秩][
纯张量的像称为仿射 Segre 锥 $Sigma_1$，因子全非零时得到去点锥 $Sigma_1^∘$。有限指标下，若 $h_i=mu_i g_i$ 且 $product_i mu_i=1$，称两组因子 Segre 缩放。张量 $T$ 的 CP 秩是写成纯张量之和所需的最少项数。若逐槽线性映射把 $T$ 送到 $T'$，称 $T'$ 可由 $T$ 限制得到。令 $D_s=sum_(a=1)^s ⨂_(i in iota)e_a$ 为对角单位张量；$T$ 的子秩是满足 $D_s$ 可由 $T$ 限制得到的 $s$ 的上确界。切片秩是单槽插入项之和的最少项数，分划秩则使用由非平凡指标子集分开的两个张量因子。对 $M^(⊗ m)$，Waring 秩是写成 $sum_a c_a u_a^(⊗ m)$ 的最少项数。有限向量族的 Kruskal 秩是使每个同基数子族均线性无关的最大整数；模态展平秩是对偶泛函收缩所得映射之像的维数。
]

#lemma[基本结构与对偶][
每个多重线性映射 $alpha:product_i M_i -> A$ 唯一提升为线性映射 $F_alpha:cal(T)->A$，并保持纯张量上的取值。若各坐标集有限，则
$ Phi:⨂_i(X_i -> R) -> (product_i X_i -> R), quad Phi(⨂_i f_i)(x)=product_i f_i(x_i) $
是线性同构。指标重排、子集插入、分块插入及逐因子同构均诱导线性同构；收缩满足
$ C_(j,v)(⨂_i f_i)=f_j(v)⨂_(i != j)f_i. $
有限指标的对偶分布由
$ chevron.l ⨂_i f_i,⨂_i x_i chevron.r=product_i f_i(x_i) $
给出。
]

由配对为零定义的两族零化算子构成反序 Galois 联系；各因子有限维时，两次零化恢复原来的子模。槽收缩的核只依赖所选射影直线，并在有限维情形与相应槽子空间互为零化。在域上，有限指标的纯张量非零当且仅当各因子非零；在满足强秩条件的交换环上，有限自由因子的张量积维数等于各因子维数之积。

#proposition[秩几何与不变量][
设 $K$ 为域。两个非零因子族给出同一纯张量，当且仅当它们 Segre 缩放。对有限非空指标、有限维因子及非零因子族 $h$，一阶 Segre 微分的像满足
$ op("dim")_K T_h Sigma_1^∘=1+sum_(j in iota)(op("dim")_K V_j-1). $
对坐标张量，令 $C_r$ 为子秩至少 $r$ 的轨迹。当指标数至少为 $2$ 且 $r$ 不超过各模态维数时，$C_r$ 是由主对角条件刻画的支撑空间在逐槽一般线性群作用下的轨道；域无限时，$C_r$ 对 Zariski 拓扑不可约。泛子秩是使 $C_r$ 稠密的最大整数。若坐标张量的支集是乘积偏序中的反链，则其坐标切片秩等于覆盖该支集所需的最少坐标切片数。
]

三阶坐标张量可视为矩阵切片族 $X$。令 $S_1(X)$ 为全部切片张成的矩阵空间；在域上且后两个模态非空时，$op("rk")(X)<=r$ 当且仅当 $S_1(X)$ 包含于 $r$ 个秩一矩阵的张成空间。单切片时张量秩就是矩阵秩。若第一模态非空且切片线性无关，则
$ op("card")(iota_0)+op("min")_(u != 0)op("rank")(sum_l u_l X_l)-1<=op("rk")(X). $

正半定形式给出另一组结构。设 $L_i$ 为实向量空间 $V_i$ 上的对称半正定双线性形式，则由
$ L(⨂_i v_i,⨂_i w_i)=product_i L_i(v_i,w_i) $
定义的张量形式仍对称半正定。若 $c_i>=0$ 且
$ abs(B_i(v,w))<=c_i sqrt(L_i(v,v))sqrt(M_i(w,w)), $
则诱导的张量配对满足系数为 $product_i c_i$ 的同型次乘性不等式；算子范数及上确界范数的变体同样成立，且上确界范数在纯张量上精确相乘。对称半正定形式的平方型 Cauchy–Schwarz 不等式在有序交换环上成立，实情形还给出半范数三角不等式。有限维实空间中存在对角元仅为 $0$ 或 $1$ 的正交基；每个子空间 $W$ 均有幂等的 $L$-正交投影，其像为 $W$，核为 $L$-正交补。

#theorem[Kruskal 唯一性定理][
设 $K$ 为域，$V_0,V_1,V_2$ 为 $K$-向量空间，$x_(a j) in V_j$。令 $k_j$ 为向量族 $(x_(a j))_a$ 的 Kruskal 秩。若
$ 2r+2<=k_0+k_1+k_2, $
则
$ T=sum_(a=1)^r ⨂_(j=0)^2 x_(a j) $
的 CP 秩为 $r$，且给出唯一张量秩分解。任何不超过 $r$ 项的竞争纯张量分解也恰有 $r$ 项；重排指标后，对每个 $a$，三个槽位分别相差非零标量，且三个标量之积为 $1$。
]

#proof[
在第三槽以对偶泛函收缩，得到二阶张量。对收缩像应用 Kruskal 置换引理及支撑估计，条件排除少于 $r$ 项的分解，并迫使三个模态的指标族分别对应。逐槽比较纯张量后只剩 Segre 缩放，故分解唯一。
]

二阶情形中，CP 秩等于由张量诱导的、从 $V_0$ 的对偶到 $V_1$ 的线性算子的秩，并满足 Sylvester 秩不等式；一般模态展平秩不超过 CP 秩。对称张量在特征为零或次数小于域特征时由极化得到有限 Waring 分解，且次数至少为 $1$ 时张量秩不超过 Waring 秩。坐标形式下，$k_j$ 是因子矩阵列族的 Kruskal 秩；Vandermonde 构造可达到最大 Kruskal 秩，而 Derksen 电路说明以普通矩阵秩替代它不能保证唯一性。例如在 $bb(Q)$ 上，$e_0⊗e_0+e_1⊗e_1$ 的二阶秩为 $2$，而 $e_0^(⊗2)+e_1^(⊗2)$ 有不同的二项 Waring 分解。

== 射影模的对偶基、迹理想与分解

设 $R$ 为半环，以下模均指左 $R$-模。以 $R^((I))$ 表示由指标集 $I$ 标记的有限支撑系数模。一族向量 $v_i in P$ 与线性映射 $rho:P -> R^((I))$ 称为 $P$ 的射影对偶基，如果
$ p = sum_(i in I) rho(p)_i v_i $
对每个 $p in P$ 成立，且和式仅有有限项非零。其坐标泛函为 $f_i(p)=rho(p)_i$，线性组合给出收缩 $pi:R^((I)) -> P$，满足 $pi rho=1_P$；反之，向量族与逐点有限支撑的坐标泛函只要满足该重构式便给出对偶基。对偶基沿线性同构、重指标、直积和分裂拉回传递，普通基是其特例。

转入环的情形，记 $J(R)$ 为 Jacobson 根。根性保证：若有限方阵 $A$ 的元素全属于 $J(R)$，则 $1-A$ 双侧可逆；若行向量 $r$ 满足 $r A=r$，则 $r=0$。元素 $x in P$ 称为幺模元，如果存在线性泛函 $phi:P -> R$ 使 $phi(x)=1$。

#theorem[对偶基刻画与射影 Nakayama 引理][模 $P$ 射影当且仅当它具有某个指标集上的射影对偶基；$P$ 有限生成且射影，当且仅当可取有限指标集。若 $I$ 有限，令 $G_(i j)=f_j(v_i)$，则 $G^2=G$，且 $P$ 与右乘 $G$ 在 $R^I$ 中的像典范同构。$G=1$ 当且仅当 $(v_i)$ 左线性无关，此时它构成 $P$ 的基；反之，每个幂等矩阵都在其右乘像上给出对偶基。设 $K subset.eq J(R)$ 为双边理想。若 $P$ 射影且 $K P=P$，则 $P=0$，无需有限生成假设；若 $N$ 为子模，商模射影且 $P=N+K P$，则 $N=P$。在局部环上，射影模中的 $x$ 为幺模元当且仅当 $x in.not J(R)P$。]

#proof[对偶基使 $P$ 成为自由模 $R^((I))$ 的直和项，反之则沿分裂嵌入拉回。Gram 矩阵是坐标映射与收缩之复合的坐标矩阵，故幂等。Nakayama 部分把 $K P=P$ 化为有限支撑的行向量方程，再用前述根性扰动；相对情形对商模应用即可，幺模判据则由坐标模根化及局部环的非单位元刻画得到。]

例如，$bb(Q)$ 作为二进局部环 $bb(Z)_((2))$ 上的模是平坦而非射影的，但 $J(bb(Z)_((2))) bb(Q)=bb(Q)$，说明射影性不可省。

对任意模 $M$，所有线性泛函取值生成的双边理想记为 $T(M)$，称为迹理想；其元素恰可写成
$ r = sum_(k=1)^n phi_k(m_k), $
其中 $phi_k in op("Hom")_R(M,R)$，$m_k in M$。对模 $N$，通用求值映射把由线性映射 $g:M -> N$ 及向量 $m in M$ 组成的有限支撑族送到各 $g(m)$ 之和。

#theorem[迹理想与生成元模][模 $M$ 为生成元模当且仅当 $T(M)=R$；也当且仅当 $R$ 是某个有限幂 $M^n$ 的线性收缩核，并当且仅当通用求值映射对每个 $N$ 满射。对环，这还等价于 $op("Hom")_R(M,-)$ 忠实。若 $P$ 射影，则 $T(P)P=P$、$T(P)^2=T(P)$，且 $T(P)=0$ 当且仅当 $P=0$。若 $R$ 交换且 $P$ 有限生成射影，则 $T(P)$ 有限生成，并存在唯一幂等元 $e$ 使 $T(P)=R e$；$e$ 在 $P$ 上作用为恒等，$1-e$ 零化 $P$，$op("Ann")_R(P)=R(1-e)$，且 $P$ 为生成元模当且仅当忠实。]

#proof[有限和表示直接给出满射求值和有限幂收缩核，反之这些性质也互相推出。射影对偶基给出迹理想的作用与幂等性；有限对偶基使迹理想有限生成。交换情形下，有限生成幂等理想由唯一幂等元生成，零化关系随之得到。]

各素数阶循环群组成的直和是忠实的 $bb(Z)$-模，其迹理想却为零，故忠实性一般不等价于生成元性质。在 $bb(Q) times bb(Q)$ 中，由 $(1,0)$ 生成的理想之迹理想就是自身，迹幂等元为 $(1,0)$，零化理想由 $(0,1)$ 生成，故它不忠实。

称有限生成模 $M$ 稳定自由，如果存在自然数 $m,n$ 使 $M times R^m tilde.eq R^n$。

#theorem[Kaplansky 分解与 Eilenberg 吸收][任意环上的射影模皆可分解为可数生成射影子模的直和；在局部环上，射影模均自由，故射影与自由等价。若 $P$ 有限生成射影，则
$ P times R^((bb(N))) tilde.eq R^((bb(N))). $
稳定自由性对有限直和与交换环上的标量扩张封闭。若 $R$ 交换且 $M times R^m tilde.eq R^n$，则在每个素理想 $frak(p)$ 处有 $op("rank")_(frak(p))(M)+m=n$，故 $M$ 的局部秩恒定。若 $phi:R^n -> R$ 为满射，则其核与 $R$ 的直和同构于 $R^n$，故核有限生成且稳定自由。]

#proof[局部环上先证射影模的每个有限子集包含于有限生成自由直和项，再逐个吸收可数多个生成元，并以超限递推完成分解。把额外的一个模放在第零位并将原序列后移，得到 Eilenberg 平移；结合 $P$ 的有限生成补模及 $P times Q tilde.eq R^n$ 即得可数吸收。满射泛函可由 $1$ 的原像分裂，局部化则保持有限直和与自由秩。]

交换环上，$n=2$ 时上述核同构于 $R$；若 $a x+b y=1$，则矩阵
$ mat(delim: "(", a, b; -y, x) $
的行列式为 $1$。前述 $bb(Q) times bb(Q)$-理想在两个素理想处的秩分别为 $1$ 和 $0$，故不稳定自由，却仍被可数自由模吸收；它也不自由，说明局部环假设不可省。

== 射影空间的几何、度量与散射子空间

设 $K$ 为除环，$V$ 为左 $K$-向量空间，$bb(P)_K V$ 表示非零一维子空间。保持并反射共线性的双射称共线变换，它与子空间格的序同构互相确定。至少含两个点的有限族称射影标架，若其非零代表 $v_i$ 张成 $V$，且
$ sum_i c_i v_i=0 arrow.l.r.double exists a in K, forall i, c_i=a . $
删去任一代表即得基。

#theorem[基本定理与标架刚性][设 $K,L$ 为除环。若 $op("rank")_K V>=3$，则子空间格序同构与共线变换均由半线性等价诱导，相应环同态互逆。同一空间、同一有限指标集上的两个标架由唯一的 $"PGL"_K(V)$ 元相互传送。]
#proof[固定一个一维子空间并将对应提升到向量；关联关系给出可加性与标量乘法，秩至少三保证提升一致。标架提升仅相差唯一整体单位。]

秩二时有理二维空间存在不由半线性等价诱导的格自同构；实数域上只需线性等价，二元域上则无秩限制。

在域 $K$ 的射影直线上，以
$ op("det")(u,v)=u_1v_2-u_2v_1, quad op("CR")(p_1,p_2,p_3,p_4)=frac(op("det")(v_1,v_3)op("det")(v_2,v_4),op("det")(v_1,v_4)op("det")(v_2,v_3)) . $
定义交比，分母为零时取无穷远点。交比与代表无关，并在 $"PGL"(2,K)$ 下不变；该群尖锐三重传递，四元组同轨当且仅当交比相等。置换给出非调和对称律；前三点互异时，调和共轭存在且唯一，特征非二时与前三点互异。

设 $K$ 为赋范域，$V$ 为赋范 $K$-空间。若每个非零向量均可数乘到范数一，称 $V$ 具有单位范数标量性。弦距 $d_"ch"(x,y)$ 是分别代表 $x,y$ 的单位向量对的 $norm(u-v)$ 的下确界。在实或复内积空间中，取单位代表 $u_x,u_y$，令
$ omega(x,y)=abs(chevron.l u_x thin u_y chevron.r), quad d_"ang"(x,y)=op("arccos") omega(x,y) . $
以 $delta(x,W)$ 表示 $x$ 到 $W$ 的射影化的弦距下确界。

#theorem[射影度量与堆积][若 $K$ 的闭有界集皆紧且 $V$ 具有单位范数标量性，则弦距是度量且至多为 $2$，超度量情形至多为 $1$。对核非平凡的非零连续线性泛函 $phi$ 和非零向量 $w$，
$ frac(norm(phi(w)),norm(w)norm(phi))<=delta(op("cl") w,op("ker") phi) . $
内积情形中角距也是度量，且
$ d_"ch"(x,y)=sqrt(2(1-omega(x,y)))=2op("sin")(d_"ang"(x,y)/2) . $
角距空间具有中点性质；至少含两点的有限单射族，其最大正开球堆积半径为最小两两角距的一半。]
#proof[适当性使下确界可取，范数与正交余项分解给出两项三角不等式。内积展开给出距离换算，相位对齐的单位代表给出中点。]

射影直线是二维子空间的射影化，直线扩散分割全部点；直线与超平面或者包含，或者恰交于一点，余维二子空间含于 $q+1$ 个超平面。有限域上扩散存在当且仅当向量维数为偶数；正则子切换保持扩散，直线平行性是直线集按扩散的分割，旗 Kneser 图在对偶下同构。若 $N(A)$ 是四维有限射影空间中与点集 $A$ 相交的直线数，则
$ 2N(A)<=2(q^2+q+1)+2abs(A)q^2+(q^2-2q) . $
其对偶形式给出直线含于平面族的相应界。

平面弧是任意三点不共线的点集，有限射影平面中至多有 $q+2$ 点。任意特征下，非退化三元二次型的射影零点集不含直线；有限域上它恰有 $q+1$ 点，不可约二次曲线截面恰为平面卵形。双曲二次曲面有 $(q+1)^2$ 点和 $2(q+1)$ 条直线，每点恰在两条直线上，并刻画阶为 $(q,1)$ 的射影广义四边形。六类经典极空间可统一构造，奇异子空间可扩充为生成元，等距群在生成元上传递。

设 $E/F$ 为有限域扩张，$h=[E:F]$。参数 $k$ 的伪弧是 $k h$ 维 $F$-空间中一族互异的 $h$ 维子空间，任取 $k$ 个即张成全空间；参数三且基数为 $q^h+1$ 者称伪卵形。德萨格扩散由 $E^k$ 中的一维 $E$-子空间限制为 $F$-子空间，再经 $F$-线性同构搬运而得。

#theorem[伪弧的德萨格扩张][从参数至少三的伪弧或德萨格扩散的一个成员作商投影，参数减一。奇特征参数三的伪弧若从某一成员的投影为德萨格扩散，且基数超过所有不落在非退化二次曲线内的平面弧的基数；二次扩域上的直线伪弧若有 $k+1$ 元子集，其全部 $k-2$ 元投影均为德萨格扩散，且指标数大于 $q+k$（奇数阶可取等号）；或偶特征、底域阶大于二且扩张次数为至少三的素数的伪卵形，若从每个成员的投影均为德萨格扩散，则整个族包含于一个德萨格扩散。]
#proof[商投影保持张成关系。坐标归一化与迹伴随把问题化为平面弧或二次关系；奇特征中作线性化，偶特征中补全缺失斜率。]

四元域及其十六元二次扩域给出尖锐反例：存在七元直线伪弧及四元子集，其四个单成员投影均为德萨格扩散，但整个伪弧不能嵌入德萨格扩散。

若 $U subset.eq E^3$ 与每条 $E$-直线的交在 $F$ 上至多一维，称 $U$ 为 $1$-散射。记 $q=abs(F)$、$m=[E:F]$。当 $q>=4,m>=5$，或 $m>=4$ 且模三余一，或 $m$ 为偶数且 $m>=4$ 时，存在 $m+2$ 维 $1$-散射子空间；偶次数时还可达到最大维数 $3m/2$。二元域上，当 $m$ 为奇数且不被三整除时，Frobenius 位移子空间给出显式例子。

== 射影空间的几何结构

设 $K$ 为除环，$V$ 为 $K$-模。$bb(P)_K(V)$ 的点是非零向量模去非零标量乘法所得的等价类；线性子空间的射影化称为射影子空间。两点的连接由其代表向量张成。对单射半线性映射 $f$，若标量同态满射，则定义子空间的拉回 $f^*$ 与推出 $f_*$。

设 $K$ 为域，$kappa$ 为指标类型，$p=(p_i)$ 为多元多项式族。定义
$ Z(p)=lr(\{ lr([v]) in bb(P)_K(K^kappa) | forall i, forall t in K, p_i(t v)=0 \}) $
齐次时只需检验一个非零代表。零轨迹只依赖生成理想，并满足幂、重指标、不交并及拉回的通常性质。次数 $d>0$ 的 Veronese 映射之像由二次关系截出；Segre 映射 $sigma(lr([v]),lr([w]))=lr([v times.o w])$ 是单射，像为纯张量类，有限多因子与矩阵版本分别由纯张量及二阶子式刻画。

部分 $(t-1)$-铺展是两两交为零的 $t$ 维子空间族；覆盖所有非零向量时称为铺展。在 $2t$ 维空间中，给定三个两两不交的 $t$ 维子空间 $U_1,U_2,U_3$，令
$ R_c=lr(\{ u_1+c u_2 | u_1 in U_1, u_2 in U_2, u_1+u_2 in U_3 \}) $
则 $lr(\{U_2\}) union lr(\{R_c | c in F\})$ 称为由三者生成的正则线。

二次型 $Q$ 的射影二次曲面由 $Q=0$ 的射影点组成。按其极形式定义极正交；部分卵形是其中不含两个不同极正交点的子集。记
$ q_(alpha,beta)(Z,T)=T^2-beta Z T-alpha Z^2, quad Q_4(x)=x_2^2-beta x_1 x_2-alpha x_1^2-x_0 x_3, quad Q_6(x)=x_0 x_5-lr((x_3^2-beta x_2 x_3-alpha x_2^2-x_1 x_4)) $

#lemma[射影子空间的基本性质][射影子空间格是完备模格。对上述 $f$，
$ f_*(L) subset.eq N <=> L subset.eq f^*(N) $
若 $L_0,M_0$ 是射影子空间 $L,M$ 的底层线性子空间，则有
$ op("dim")_K(L_0+M_0)+op("dim")_K(L_0 inter M_0)=op("dim")_K L_0+op("dim")_K M_0 $
若 $a!=c$ 且 $p!=b$ 同时位于 $a,b$ 的连接直线及 $c,d$ 的连接直线上，则 $a,c$ 的连接直线与 $b,d$ 的连接直线相交。余维一超平面与每条射影直线相交，即使环境空间无限维。]
#proof[模格性由线性子空间格遗传，Galois 关系由像与原像逐点验证。Grassmann 公式来自线性维数公式，Veblen–Young 关联在至多四维的包络空间中化为线性消元。超平面交点由商映射的核给出。]

对线性映射 $G$，在其投影定义域上，两点同像当且仅当
$ l_1+op("ker") G=l_2+op("ker") G $
核的补空间给出到值域射影空间的双射，满射时目标为整个射影空间。对偶空间中的两次零化恢复原子空间；有限维时，零化与余零化给出反序格同构。

二次曲面上的连接直线全在曲面内，当且仅当其端点极正交。特征非二时，非退化有限维型的正交群在曲面上传递；部分卵形等价于每条曲面直线至多与其交于一点。

#theorem[有限域中的铺展与正则线][设 $F$ 为含 $q$ 个元素的有限域，$V$ 为 $N$ 维空间。每个部分 $(t-1)$-铺展 $S$ 满足
$ abs(S)(q^t-1) <= q^N-1 $
等号成立当且仅当它是铺展。对 $t>=1$，铺展存在当且仅当 $t divides N$。若 $2<=t$、$op("dim")_F V=2t$，且 $U_1,U_2,U_3$ 是三个两两不交的 $t$ 维子空间，则它们包含于唯一正则线；任何二维子空间若与三个不同成员相交，便与所有成员相交。]
#proof[计数非零向量得到 packing 不等式及等号判据，而 $q^t-1$ 整除 $q^N-1$ 推出 $t divides N$。反向构造取 $F$ 的 $t$ 次扩张 $E$，将 $V$ 识别为 $E^(N/t)$，并取所有一维 $E$-子空间。正则线的参数化及横截线关联给出唯一性。]

#theorem[椭圆二次曲面][设 $X^2-beta X-alpha$ 不可约。则 $q_(alpha,beta)$ 各向异性，$Q_4$ 的整个射影二次曲面是极大卵形；在 $q$ 元有限域上其点数为 $q^2+1$。特征非二时，$Q_6$ 的 Witt 指数为 $2$，各向异性部分的秩为 $2$。任意域上，令 $P_infinity=lr([1:0:0:0:0:0])$，则 $Q_6$ 上不与 $P_infinity$ 极正交的点唯一写成
$ lr([Q_4(x):x_0:x_1:x_2:x_3:1]) $
且两个这样的点极正交当且仅当 $Q_4(x-y)=0$。]
#proof[不可约性使二元型各向异性，从而排除 $Q_4$ 中的射影直线；整个二次曲面随即成为极大卵形，有限域计数给出 $q^2+1$。六元型在特征非二时分解为两个双曲平面及二元各向异性部分。令末坐标为一即可得到仿射图及其极正交判据。]

Beutelspacher 构造在 $2r<=n$ 时给出大小至少 $q^(n-r)+1$ 的部分 $(r-1)$-铺展。图子空间 $S_A=lr(\{(u,A u) | u in F^n\})$ 与 $S_infinity=lr(\{(0,u) | u in F^n\})$ 满足
$ op("dim")_F(S_A inter S_B)=n-op("rank")(A-B) $
且任何与 $S_infinity$ 不交的 $n$ 维子空间都是唯一图子空间。若 $op("dim")_F V=N+1$、$n<=N$ 且
$ abs(S)<frac(q^(n+1)-1,q-1) $
则存在余维 $n$ 的射影子空间避开 $S$；该界在 $S$ 本身为 $n$ 维射影子空间时尖锐。Bose 定理还给出奇数阶有限域射影平面中平面弧至多 $q+1$ 点。

在由二次扩张模型化的 Desarguesian 铺展中，若铺展含两个坐标因子、对角线及一族图，则相应自同态全落在同一个二次域嵌入的像中。共享非标量自同态的两个二次域嵌入具有相同的像，双比条件给出进一步的刚性。

实射影直线同胚于 $bb(R)$ 的一点紧化。$"PGL"(2,bb(R))$ 的作用连续且尖锐三重传递，交比分类四点的轨道；$"PSL"(2,bb(R))$ 在两个圆周定向类上分别简单传递。商空间 $"SL"(2,bb(R))/"SO"(2)$ 同胚于 $cal(H)$ 与 $bb(D)$，而对正对角上三角群 $B$，有 $"SL"(2,bb(R))/B$ 同胚于实射影直线。

交换半域要么因 $1$ 有加法逆元而成为域，要么是零和自由的，极大加法热带幺半群给出了后一情形的例子。半模的非零向量模去单位数乘法给出相应的射影空间；半线性等价诱导共线变换，而在域的情形该构造与通常的射影空间典范等价。

== 二次型的结构、分类与表示

设 $R$ 为交换环，$M,N$ 为 $R$-模。二次映射 $Q:M arrow.r N$ 满足 $Q(r x)=r^2 Q(x)$，且其极形式 $B_Q(x,y)=Q(x+y)-Q(x)-Q(y)$ 是双线性的；其根由满足 $B_Q(x,y)=0$（对所有 $y$）及 $Q(x)=0$ 的向量组成。极形式非退化时称 $Q$ 极正则。对任意指标集 $I$ 和 $Q_i:M_i arrow.r P$，正交直和由 $Q(x)=sum_(i in I) Q_i(x_i)$ 给出，求和仅遍历有限支撑；等距同构可逐分量拼合。$2$ 可逆时非退化性逐分量判定，特征 $2$ 时则不然。

线性映射 $f$ 满足 $Q_2(f(x))=c Q_1(x)$ 时称为乘子 $c$ 的相似变换。满足 $Q(e x)=u Q(x)$ 的线性自同构 $e$ 与单位 $u$ 所成的对组成一般正交群，其乘子核是正交群。使 $u Q$ 与 $Q$ 等距的单位组成相似因子群；若它等于 $Q$ 所表示的单位值集合，则称 $Q$ 为圆型。特征不为 $2$ 时，$n$ 重 Pfister 型为圆型；各向同性 Pfister 型在 Witt 环中为零，并等距于双曲平面的直和，Pfister 邻型的各向同性与其母型等价。

#proposition[除平方的泛性质][记 $Gamma^2_R(M)$ 为除幂代数的二次齐次部分，$gamma_2$ 为泛除平方。对任意 $N$，与 $gamma_2$ 复合给出典范同构 $op("Hom")_R(Gamma^2_R(M),N) arrow.l.r.double op("Quad")_R(M,N)$。]

它还与二次齐次多项式律典范对应。序列 $Gamma^2_R(M) arrow.r M times.o_R M arrow.r.twohead Lambda^2_R(M) arrow.r 0$ 正合；首映射来自对角映射，次映射来自标准外积映射。若 $M$ 自由，则它分裂且首映射单射。$2$ 可逆时，不依赖特征的标量扩张与通常标量扩张一致。

#theorem[特征二的双曲分类][设 $K$ 为特征 $2$ 的域，且每个 $c in K$ 均使 $x^2+x=c$ 可解。若有限维二次型 $Q$ 的极形式非退化，则其维数为偶数，且 $Q$ 等距于维数一半个双曲平面 $H_K(x,y)=x y$ 的正交和。因此两个这样的二次型等距当且仅当维数相同。]

特征二中极形式必交替。在 $bb(F)_2$ 上，极非退化偶维型分为正、负两型，各向同性向量数区分它们；按根为零的非退化性还出现奇维标准型。一般有限维型由维数、极形式核的维数、其上的取值及由 Gauss 和符号定义的 Arf 不变量分类。在有限维极非退化空间中，对正交群元素 $g$，令 $D_Q(g)$ 为 $op("im")(g-1)$ 的维数模 $2$；则 $D_Q$ 是乘法同态，在非平凡空间上满射，其核指数为 $2$ 且包含换位子群。域至少含四个元素时，每个正交变换都是正交横截的乘积。完全域上的有限维极正则空间满足 Witt 延拓；特征不为 $2$ 时，有限维非退化空间中任意子空间间的等距同构可延拓为全空间等距自同构。极正则有限维空间还可分解为各向异性核与中性部分，并满足中性消去。

#theorem[Cassels–Pfister 表示定理][设 $K$ 为 $2$ 可逆的域，$V$ 为任意 $K$-向量空间，$Q$ 为其二次型。多项式 $p in K[X]$ 被 $Q$ 在 $K(X)$ 上的标量扩张表示，当且仅当它被 $Q$ 在 $K[X]$ 上的标量扩张表示；这里不要求 $V$ 有限维或 $Q$ 非退化。]

#proof[先证明纯超越扩张保持各向异性，并建立多项式向量特化与取值相容。对根为零的情形作代数反射下降；一般情形先分裂根，再递归降低次数。最后清除所得表示中的分母。]

因此，对有限多个权重 $w_i$，多项式在 $K(X)$ 中写成 $sum_i w_i r_i^2$，当且仅当它在 $K[X]$ 中写成 $sum_i w_i q_i^2$。Motzkin 多项式 $X_0^4 X_1^2+X_0^2 X_1^4-3 X_0^2 X_1^2+1$ 在整环上的二元有理函数域中是四平方和，却在任何非平凡严格有序交换环上不是多项式平方和。

实二次型满足 $abs(B_Q(u,v))<=2 sqrt(Q(u)) sqrt(Q(v))$；有限维时均连续，正定型控制任意二次型，两个正定型彼此一致可比。厄米半正定锥关于 $op("Re") op("tr")(X Y)$ 自对偶，其合同轨道恰由秩分类。实矩阵的二次型只依赖对称部；存在非零各向同性向量，当且仅当零属于对称部特征值的凸包。分裂 Klein 二次型 $x_0 x_3-x_1 x_2=0$ 经 Segre 映射等同于两条射影直线的乘积。有序域上的正、负惯性指数对基不变、在正交和下可加，有限维非退化时之和为维数。

称颜色矩阵 $M$ 为间插矩阵，若每行、每列颜色互异，且 $M_(i_1 j_1)=M_(i_2 j_2)$ 蕴含 $M_(i_1 j_2)=M_(i_2 j_1)$。相容符号取值于 $lr(\{1,-1\})$，并要求每个单色矩形四角的符号乘积为 $-1$；这种矩阵与整数系数平方和合成公式对应。

#theorem[Hurwitz–Radon 定理][设 $z_k(x,y)$ 为实双线性形式，记 $rho(n)$ 为 Hurwitz–Radon 数。对 $r,n>0$，存在恒等式 $(sum_(i=1)^r x_i^2)(sum_(j=1)^n y_j^2)=sum_(k=1)^n z_k(x,y)^2$，当且仅当 $r<=rho(n)$。特别地，$n$ 元平方和可自复合，当且仅当 $n in lr(\{1,2,4,8\})$。]

#theorem[十阶间插矩阵的唯一定理][每个颜色数不超过 $16$、带相容符号的 $10 times 10$ 间插矩阵，都可经行、列置换和颜色单射重标号化为典范 Yiu 矩阵；它必使用全部 $16$ 种颜色。]

即使不要求相容符号，每个颜色数不超过 $16$ 的 $10 times 10$ 间插矩阵仍可嵌入一个秩 $4$ 的二进矩阵，即由两个单射坐标映射的按位异或给出的矩阵；去掉符号条件或颜色数上界则均有反例。

== 量子信息中的态、演化、编码与局部算符

设 $H$ 为复内积空间，范数为 $1$ 的向量称为归一化态。对复线性算子 $A$ 令
$ E_psi(A) := op("Re") lr(chevron.l psi, A psi chevron.r), quad Delta_psi A := A-E_psi(A) I, $
并定义
$ op("Var")_psi(A) := norm((Delta_psi A) psi)^2, quad sigma_psi(A) := norm((Delta_psi A) psi). $
交换子与反交换子
$ lr([A,B])=A B-B A, quad lr(\{A,B\})=A B+B A $
满足 Jacobi 恒等式、Leibniz 规则及乘积分解；期望对算子加法与实数倍线性。

#lemma[方差与本征态][
若 $A$ 为厄米算子且 $psi$ 归一化，则
$ op("Var")_psi(A)=E_psi(A^2)-E_psi(A)^2. $
零方差、零标准差与 $A psi=E_psi(A)psi$ 等价，亦即 $psi$ 是具有实特征值的特征向量。
]
#proof[
将 $A psi$ 分解为期望方向与正交分量；厄米性使交叉项消失，零范数判据给出各等价条件。
]

对单位向量定义 Fubini–Study 角
$ theta_"FS"(psi,phi) := op("arccos") lr((norm(lr(chevron.l psi,phi chevron.r)))). $
它对独立的单位相位不变，零角刻画同一射线，并满足三角不等式。对有界算子定义不确定度
$ cal(U)_psi(A) := norm(A psi-lr(chevron.l psi,A psi chevron.r) psi). $

#theorem[量子速度极限][
设 $h>0$。若单位向量曲线 $psi(t)$ 在 $a<=t<=b$ 上可微，且射影切速度
$ norm(psi'(t)-lr(chevron.l psi(t),psi'(t) chevron.r) psi(t)) <= v, $
则 $theta_"FS"(psi(a),psi(b))<=v(b-a)$。若
$ psi'(t)=-frac(upright("i"),h)A(t)psi(t), $
且不确定度连续，则
$ theta_"FS"(psi(a),psi(b)) <= frac(1,h) integral_a^b cal(U)_(psi(t))(A(t)) dif t. $
特别地，一致界 $cal(U)_(psi(t))(A(t))<=E_"max"$ 给出 $theta_"FS"<=E_"max"(b-a)/h$。若 $g>0$、$norm(A(t))<=h g$ 且两端正交，则正交化时间满足 $tau>=pi/(2g)$。
]
#proof[
细分区间并对 Fubini–Study 角应用三角不等式；薛定谔演化下射影切速度等于不确定度除以 $h$，积分即得各估计。
]

正交归一的 $u,v$ 给出两能级 Rabi 测地线
$ gamma(t)=op("cos") lr((g t))u-upright("i")op("sin") lr((g t))v. $
它保持单位范数，角度按 $g$ 线性增长，并在 $pi/(2g)$ 时到达 $-upright("i")v$，从而使正交化下界取等。

结果可数的测量由满足
$ sum_x norm(M_x psi)^2=norm(psi)^2 $
的有界算子族组成，其 Born 概率为 $norm(M_x psi)^2$；投影测量中概率为 $1$ 当且仅当相应投影固定该态。本原 $d$ 次单位根给出两两交换的 $d$-挠酉族与投影测量之间的傅里叶谱双射，而加法同态的谱推前刻画算子方程的 Born 必然性。有限维密度算子是正半定且迹为 $1$ 的算子；Kraus 映射
$ Phi_K(rho)=sum_i K_i rho K_i^dagger $
在 $sum_i K_i^dagger K_i=I$ 时保持正性、迹和密度算子。若保迹通道把纯态的秩一投影映为纯态，则每个 Kraus 分量都把输入向量送到输出向量的标量倍。

#theorem[耗散演化与 Duhamel 公式][
对连续厄米矩阵 $H(t)$ 及矩阵族 $L_a$，令
$ cal(L)_(H,L)(rho)=-upright("i")lr([H,rho])+sum_a lr((L_a rho L_a^dagger-frac(1,2)lr(\{L_a^dagger L_a,rho\}))). $
初值问题 $rho'(t)=cal(L)_(H(t),L)(rho(t))$ 有唯一整体解，并保持迹、厄米性及前向正半定性。令
$ J(t)=-upright("i")H(t)-frac(1,2)sum_a L_a^dagger L_a, quad cal(J)_L(rho)=sum_a L_a rho L_a^dagger, $
并令 $U(t,s)$ 为满足 $U'(t,s)=J(t)U(t,s)$、$U(s,s)=I$ 的传播子，则该初值问题等价于
$ rho(t)=U(t,t_0)rho(t_0)U(t,t_0)^dagger+integral_(t_0)^t U(t,s)cal(J)_L(rho(s))U(t,s)^dagger dif s. $
]
#proof[
有限维线性方程给出整体唯一性；将生成元分裂为 $J$、$J^dagger$ 与跳跃项后，常数变易法给出 Duhamel 公式。
]

令 $cal(H)_n$ 为以 $n$ 比特串为指标的复欧氏空间，计算基记为 $e_x$。单比特 Pauli 矩阵及其逐点嵌入给出 $X_i,Y_i,Z_i$，受控、交换与扩散门给出多比特寄存器实现。若 $w(x)$ 为 Hamming 重量，则
$ D_k^n=binom(n,k)^(-1/2)sum_(w(x)=k)e_x. $
固定重量子空间由相应基向量张成，不同重量彼此正交。张量积保持范数乘法；有限维素数维空间不存在非平凡二分张量分解，而 $0<k<=a$、$b>0$ 时，$D_k^a times.o e_(0^b)$ 与 $D_k^(a+b)$ 不成比例。

有限有序指标集上的 Fock 空间以有限占据集为基，产生与湮灭算子满足
$ c_a^dagger c_b+c_b c_a^dagger=delta_(a b)I, quad c_a c_b+c_b c_a=0. $
正交归一 Slater 行列式的一体约化密度矩阵为
$ P_(b a)=sum_i v_i(b)overline(v_i(a)), $
二体 Wick 公式为
$ lr(chevron.l Psi,c_a^dagger c_b^dagger c_c c_d Psi chevron.r)=P_(d a)P_(c b)-P_(c a)P_(d b). $
每个迹为 $r$ 的厄米幂等矩阵均由某个 $r$ 粒子 Slater 行列式实现。Jordan–Wigner 变换在量子比特寄存器上实现这些反对易关系，并给出 $c_i^dagger c_i=(I+Z_i)/2$。截断玻色算子满足 $K_N=n_N^2-n_N$，其交换子除最高能级为 $-(N-1)$ 外均为 $1$；二能级截断中 $a_2-a_2^dagger=upright("i")Y$，截断 transmon 哈密顿量为 $H_"tr"=omega n_N-(xi/2)K_N$。

单、双比特 Pauli 群的阶分别为 $16$ 与 $64$。$n$ 比特 Clifford 群是 Pauli 群在酉群中的正规化子；Hadamard、受控 $Z$、CNOT、比特置换及 Pauli 四分之一转动均属于该群，而 $T$ 门不属于。与所有逐点 Pauli 生成元交换的矩阵只能是标量矩阵，由此射影 Clifford 群有限。稳定子态是 Clifford 轨道中的态，其 Pauli 稳定子群阶为 $2^n$；任意归一化纯态的稳定子群阶整除 $2^n$。相对 Clifford 群与单点 $T$ 门定义的 $T$-计数次可加，且为零当且仅当该酉算子属于 Clifford 群。QAOA 混合器满足
$ U_M(-beta) Z_i U_M(beta)=op("cos") lr((2 beta))Z_i+op("sin") lr((2 beta))Y_i, $
由此得到单层 Ising QAOA 的单点与两点期望闭式。

给定 $bb(F)_2^N$ 的线性码 $C_X,C_Z$，由 $X(C_X)$ 与 $Z(C_Z)$ 生成的群称为 CSS 稳定子群，其公共 $+1$ 特征空间称为码空间。

#theorem[CSS 码的逻辑基与维数][
若 $C_X subset.eq C_Z^perp$，则 CSS 稳定子彼此交换，码空间以 $C_Z^perp/C_X$ 为指标具有正交归一逻辑基，并且
$ op("dim")_(bb(C)) cal(C)(C_X,C_Z)=2^(N-op("dim")_(bb(F)_2) C_X-op("dim")_(bb(F)_2) C_Z). $
]
#proof[
逻辑陪集态支撑在 $C_Z^perp$ 上并在 $C_X$ 的陪集上取常值；不同陪集不相交，故这些态正交，计数陪集即得维数。
]

若酉矩阵 $U$ 的指定辅助主子块为 $alpha^(-1)A$，则称其为 $A$ 的 $(alpha,a_0)$ 块编码；后选择成功概率是投影后向量的范数平方，纯态保真度为 $norm(lr(chevron.l u,v chevron.r))^2$。

#theorem[块编码与多项式变换][
若 $B$ 为厄米收缩，且 $S=sqrt(I-B^2)$ 由连续函数演算定义，则
$ mat(delim: "(", B, S; S, -B) $
是酉矩阵；因此 $norm(A)<=alpha$ 时，它给出厄米矩阵 $A$ 的单辅助比特块编码。若制备酉矩阵给出非负权重 $w_j$ 且 $sum_j w_j=alpha$，则 LCU 电路块编码 $sum_j w_j U_j$；嵌套近似块编码的误差为 $sum_j w_j epsilon_j$。若实多项式 $f$ 的次数不超过 $d$、奇偶性与 $d$ 相同，并存在补多项式 $q$ 使
$ f(t)^2+(1-t^2)norm(q(t))^2=1 quad (t in lr([-1,1])), $
则存在相位序列，使 Hadamard 夹持的交替 QSVT 电路在指定扇区实现 $f(A)$；复多项式有相应版本。
]
#proof[
Halmos 扩张的酉性来自函数演算；LCU 的指定块由逐项展开得到，Householder 反射给出权重制备酉矩阵。QSVT 结论由单比特量子信号处理逐特征值提升，并应用连续函数演算得到。
]

在周期 $N$ 点链上，单点矩阵基诱导乘积基，循环平移给出代数自同构。以包含恒等元与无迹元的单点基定义周期支撑长度 $op("len")_b$、严格 $k$-局部子空间及交换子有界子空间；最近邻交换子至多使支撑长度增加一。迭代倍增算子与桥算子消去边界项，局部交换子单射性则使相邻交换子有界子空间之间的提升映射成为线性同构。

#theorem[局部守恒量的下降][
设最近邻相互作用满足局部交换子单射性，且长度为 $2$ 的交换子有界子空间是一维的。若 $3<=m$、$2m<=N$，
$ op("len")_b(Q)=m, quad op("len")_b(lr([Q,H]))<=m-1, $
则存在三局部算子 $R$ 使 $op("len")_b(lr([R,H]))<=2$。
]
#proof[
最近邻交换子只在外端产生新支撑；边界抵消与桥分解唯一地逐步缩短支撑，再由提升同构和 $m=3$ 的基例完成归纳。
]

因此，若不存在这样的三局部算子，就不存在满足 $3<=k$、$2k<=N$ 的 $k$-局部守恒量。各向异性自旋 $1/2$ 的 XYZ 相互作用给出了局部交换子单射性的具体见证。

== 有限维量子信息中的算子演算

设 $H$ 为有限维复希尔伯特空间，$d=op("dim")_bb(C) H$。$n$ 比特空间取 $cal(H)_n=ell^2(lr(\{0,1\}^n),bb(C))$，计算基记为 $e_x$，范数为一的向量称为纯态。单比特 Pauli 矩阵 $X,Y,Z$ 的张量积给出无相位 Pauli 串 $P_(x,z)$；纯态的秩一投影 $psi psi^dagger$ 是其密度算子。

#definition[量子态与测量][半正定算子 $rho$ 满足 $op("tr")(rho)=1$ 时称为密度算子。有限结果集 $iota$ 上的 POVM 是满足 $sum_(i in iota) A_i=I$ 的半正定算子族；若各 $A_i$ 是两两正交的投影，则称投影测量。Born 概率为 $p_rho(i)=op("tr")(rho A_i)$。]

#theorem[Pauli 基与群][在 $cal(H)_n$ 的矩阵代数上，归一化 Hilbert–Schmidt 内积及相应展开为
$ lr(chevron.l A,B chevron.r)_("HS")=2^(-n)op("tr")(A^dagger B), quad A=2^(-n)sum_(x,z)op("tr")(P_(x,z)A)P_(x,z). $
$4^n$ 个 Pauli 串构成正交归一基；系数全为实数当且仅当矩阵为 Hermitian，系数全为纯虚数当且仅当矩阵为斜 Hermitian。加入四次单位相位得到 Pauli 群，其阶及投影群的阶分别为
$ abs(cal(P)_n)=4^(n+1), quad abs(overline(cal(P))_n)=4^n, quad overline(cal(P))_n arrow.l.r.double bb(F)_2^(2n). $
其换位关系由 $bb(F)_2^(2n)$ 上的辛配对决定。]

#proof[由单比特乘法表与张量积得到迹正交性；正交性和维数计数给出基及展开，四次相位参数与辛配对给出群阶、投影群同构及换位律。]

Pauli、Hadamard、$S$、$T$ 及其嵌入、张量积和控制门均为酉门，且 $T^2=S$；在目标位以 Hadamard 共轭三比特多控制 $Z$ 门得到 Toffoli 门。矩阵作用与算子复合相容，酉作用保范数；秩一投影按 $M(psi psi^dagger)M^dagger=(M p s i)(M p s i)^dagger$ 变换，张量态与张量门相容，最大纠缠态 $2^(-n/2)sum_x e_x times.o e_x$ 归一化。

若 $A$ 为 Hermitian 矩阵，则 $U_A(t)=op("exp")(-i t A)$ 满足
$ U_A(t+s)=U_A(t)U_A(s), quad U_A(t)^dagger=U_A(-t), quad norm(U_A(t)psi)=norm(psi). $
谱范数满足次乘性及 $norm(U_A(t)-U_A(s))_2<=norm(A)_2abs(t-s)$，酉矩阵的模平方矩阵是双随机矩阵。斜 Hermitian 矩阵组成实 Lie 代数，切 Lie 子代数由指数轨道始终留在给定闭包中的元素组成。Lie–Trotter 公式及其交换子形式为
$ lim_(k->infinity)(op("exp")(t X/k)op("exp")(t Y/k))^k=op("exp")(t(X+Y)), $
$ lim_(k->infinity)(op("exp")(sqrt(t/k)X)op("exp")(sqrt(t/k)Y)op("exp")(-sqrt(t/k)X)op("exp")(-sqrt(t/k)Y))^k=op("exp")(t[X,Y]). $
Pauli 向量满足乘法恒等式及闭式指数公式；零平方和的例外情形退化为线性多项式，两段常值 Floquet 单值矩阵可显式写出且行列式为一。

正收缩满足 $T^2<=T$，而任意正算子满足 $T<=norm(T)I$。投影测量沿经典映射合并结果仍为投影测量，Born 分布相应推前。秩一测量信道 $cal(P)[rho]=sum_i P_i rho P_i$ 保持密度算子，并满足选择型 Procrustes 恒等式。互无偏基的内积模均为 $d^(-1/2)$，$d+1$ 个两两互无偏的基组成完全集；$bb(C)^2$ 的计算基、Hadamard 基和 $Y$ 基即为一例。限制到 $r$ 维子空间的秩一测量最优值定义比值 $R(n,r)$，有 $R(2,1)=R(2,2)=1$，其统一有界性仍是待证猜想。

完全正性要求所有有限块扩张均保持正性；Kraus 形式 $rho arrow.r sum_s L_s rho L_s^dagger$ 总是完全正的。量子信道是完全正且保迹的超算子，其 Hilbert–Schmidt 对偶保单位元当且仅当原映射保迹，并可拉回 POVM。退极化信道为 $Gamma_t(rho)=t rho+(1-t)op("tr")(rho)I/d$，在量子比特情形可取 $t in [-1/3,1]$。量子仪器是总和为信道的完全正超算子族，Lüders 仪器 $rho arrow.r A_i^(1/2)rho A_i^(1/2)$ 与原 POVM 相容。

对归一化态 $psi$ 和对称算子 $A,B$，记
$ "Cov"_psi(A,B)=frac(1,2)lr(chevron.l psi,(A B+B A)psi chevron.r)-lr(chevron.l psi,A p s i chevron.r)lr(chevron.l psi,B p s i chevron.r). $

#theorem[Robertson–Schrödinger 不等式][令 $"Var"_psi(A)="Cov"_psi(A,A)$，则
$ "Var"_psi(A)"Var"_psi(B)>="Cov"_psi(A,B)^2+frac(1,4)abs(lr(chevron.l psi,[A,B]psi chevron.r))^2, $
并且 $abs("Cov"_psi(A,B))<=sqrt("Var"_psi(A)"Var"_psi(B))$。]

#proof[将偏差向量的内积分解为对称协方差与交换子虚部，再应用 Cauchy–Schwarz 不等式。]

同址 Pauli 算子满足 $[Z_i,X_i]=2i Y_i$，从而给出相应的标准差不等式。一般 Ising 哈密顿量是 $sum_(i,j)J_(i j)Z_i Z_j+sum_i h_i Z_i+c I$；对角哈密顿量的期望是计算基概率的加权和，最小值在某个计算基态达到。QAOA 混合器为 $H_M=sum_i X_i$，相位酉算子、逐位 $X$ 旋转及深度 $p$ 电路均保持范数，且其能量满足 $F_p>=op("min")_x f(x)$。

#corollary[量子一次一密][对密钥 $K=((a_i,b_i))_i$，加密算子为 $E_K=times.o.big_(i=1)^n X^(b_i)Z^(a_i)$，解密算子为其伴随。均匀平均满足
$ 4^(-n)sum_K E_K rho E_K^dagger=op("tr")(rho)2^(-n)I. $
因此任意两个密度算子的均匀加密结果都等于最大混合态。]

Pauli 二阶矩恒等式为 $sum_(x,z)P_(x,z)times.o P_(x,z)=2^n cal(S)$，其中 $cal(S)$ 为交换算子；Bell 基 POVM 因而把 $P_(x,z)times.o P_(x,z)$ 的期望化为 $(op("Re")op("tr")(P_(x,z)rho))^2$。六个单比特稳定子态的经典阴影满足 $3^(-1)sum_s op("tr")(A rho_s)hat(rho)_s=A$，其张量积版本同样成立。Clifford 可制备态均为稳定子态；$W_2$ 是稳定子态，而 $n>=3$ 时 $W_n$ 的 Pauli 稳定子仅有 $I$ 与 $-Z^(times.o n)$，故它既非稳定子态，也非 Clifford 可制备态。

近似块编码由 $norm(A-alpha U_(a_0,a_0))_2<=epsilon$ 定义，稀疏预言机给出精确编码。量子信号处理在相应奇偶约束下以相位序列实现矩阵 $mat(delim: "(", p(t), -q(t)sqrt(1-t^2); overline(q)(t)sqrt(1-t^2), overline(p)(t))$。参数化电路的期望只依赖过去光锥中的参数，并满足 $abs(partial_i f_k(theta))<=2N_i$。正、负控制 $X$ 门以及量子位形的 SUM、DFT 均为酉算子；$k$ 位行波进位加法器正确存储 $(a+b) mod 2^k$，其 Toffoli 门数和 CX 门数分别为 $3k-2$ 与 $2k-1$。单热子空间在块局部算子下不变，完全图 XY 混合器保持该空间，其匹配分层的 Trotter 乘积按算子范数收敛。

== 量子通道、奇异值分解与自旋链动力学

设 $I,K$ 为有限指标集。矩阵 $A$ 的 Frobenius 范数满足
$ norm(A)_F^2 = sum_(i in I) sum_(j in K) abs(A_(i j))^2 = op("Re") op("tr")(A^dagger A) $。
对向量 $psi$，未归一化纯态矩阵由 $rho_psi(i,j)=psi_i overline(psi_j)$ 给出；它总是厄米且半正定，迹为 $norm(psi)^2$，归一化时即为密度矩阵。

#theorem[矩形奇异值分解与 Schmidt 分解][设 $bb(F)=bb(R)$ 或 $bb(C)$。任意矩阵 $A in M_(I,K)(bb(F))$ 均可写成
$ A=U D_sigma V^dagger $，
其中 $U,V$ 为适当阶数的正交矩阵或酉矩阵，$D_sigma$ 为矩形对角矩阵，$sigma_k>=0$，并且 $norm(A)_F^2=sum_k sigma_k^2$。特别地，每个归一化二分纯态都可表示为
$ psi(i,j)=sum_k sigma_k phi_k^A(i) phi_k^B(j) $，
其中两族向量分别标准正交，$sigma_k>=0$ 且 $sum_k sigma_k^2=1$。]

#proof[对 $A^dagger A$ 作谱分解，并在两侧补足正交基或酉基，即得矩形分解。将二分态的振幅排成矩阵并应用该分解，便得到 Schmidt 形式。]

若二分态振幅按行主序排成矩阵 $R$，右偏迹给出 $R R^dagger$；按列主序向量化时，左偏迹亦然。破坏性交换检验先从第二寄存器向第一寄存器逐位施加受控非门，再对第一寄存器施加 Hadamard 变换。记 $p(x,w)$ 为其对 $sigma times.o tau$ 作联合计算基测量的概率，其中 $x,w$ 为 $n$ 位串。

#corollary[破坏性交换检验][对任意两个 $n$ 量子比特密度矩阵 $sigma,tau$，测量概率非负且总和为一，并有
$ sum_x sum_w (-1)^(chevron.l x,w chevron.r) p(x,w)=op("tr")(sigma tau) $。]

#proof[密度矩阵与投影测量给出非负概率，酉性保证归一。将测量算子按计算基展开后，按奇偶符号求和即得所述迹恒等式。]

对有限指标集 $I,J$ 和线性超算子 $Phi:M_I(bb(C))->M_J(bb(C))$，其 Choi 矩阵由
$ (C_Phi)_((p,b),(q,c))=Phi(E_(p q))_(b c) $
确定，其中 $E_(p q)$ 为矩阵单位。这给出线性超算子与矩阵之间的线性同构；辅助系统上的恒等扩充与偏迹满足相应的交换关系。钻石范数即完全有界迹范数，定义为
$ norm(Phi)_"diamond"=op("sup")_(norm(X)_1<=1) norm((op("id")_I times.o Phi)(X))_1 $。
再令 $p(Phi)$ 为所有满足下列条件的 $alpha$ 的下确界：存在半正定矩阵 $P,Q$，使
$ C_Phi=P-Q, quad op("Tr")_J P<=alpha I_I, quad op("Tr")_J Q<=alpha I_I $。

#theorem[钻石范数的 Choi 半定规划][若 $Phi$ 将厄米矩阵映为厄米矩阵，则极化块态与可行分解的配对给出弱对偶。若上述规划严格可行，则
$ norm(Phi)_"diamond"=p(Phi) $，
且原问题达到最优值；其对偶可写成二分密度矩阵上的极大化，并由密度矩阵达到。]

#proof[将 Choi 分解与极化块态配对即得弱对偶。严格可行性触发有限维半定规划的强对偶，而有限维性保证相应最优值被取到。]

固定 $N,d$，以 $I_N,I_d$ 分别表示格点集与局部能级集。自旋链空间 $cal(H)_(N,d)$ 是以配置 $x:I_N->I_d$ 标记的计算基张成的有限维 Hilbert 空间，其算子代数记为 $cal(M)_(N,d)$。子集 $S$ 上的局部算子按其余格点上的恒等算子延拓；这种嵌入在 $d!=0$ 时保持算子范数。若算子在某集合外作用平凡，则称其支撑于该集合；支撑不相交的算子彼此交换。对格点子集 $omega$，令 $Phi_omega(A)$ 为先迹去 $omega$、再在该区域置入最大混合态所得的算子，并令 $cal(P)_omega=op("id")-Phi_omega$；二者均为连续线性超算子。

#proposition[偏迹旋转与支撑投影][当 $d!=0$ 时，$Phi_omega$ 是 $omega$ 上离散 Weyl–Heisenberg 酉群共轭的均匀平均，并且
$ norm(Phi_omega(A))<=norm(A), quad norm(cal(P)_omega(A))<=2norm(A) $。
此外，$Phi_omega(A)$ 支撑于 $omega^c$；$cal(P)_omega$ 消去与 $omega$ 不交的支撑，保持由 $omega$ 内算子产生的换位，满足嵌套关系，并与支撑在 $omega$ 内或外的酉共轭交换。]

#proof[在计算基上展开并利用 Weyl 算子的正交性，酉平均恰好保留在 $omega$ 上为恒等的分量。偏迹的收缩性与三角不等式给出范数界，其余性质由支撑条件直接验证。]

对连续自伴的 $H(r)$，令 $cal(L)_H(r)(B)=upright("i")lr([H(r),B])$。由 Dyson 级数定义时间有序传播子 $U_H$，满足
$ partial_t U_H(t)=-upright("i")H(t)U_H(t), quad U_H(0)=I $；
以 $V_H$ 表示反向传播子，再定义
$ alpha_H(t)(A)=U_H(t)^dagger A U_H(t), quad cal(U)_H(t,s)(B)=V_H(t)V_H(s)^dagger B V_H(s)V_H(t)^dagger $。

#proposition[时间传播子][令 $H_T(r)=H(T-r)$，则
$ V_(H_T)(T)=U_H(T)^dagger, quad alpha_H(T)(A)=cal(U)_(H_T)(T,0)(A) $。
若 $H=H_0+W$，其中 $H_0,W$ 连续自伴，则
$ cal(U)_H(t,s)(B)=cal(U)_(H_0)(t,s)(B)+integral_s^t cal(U)_(H_0)(t,r)cal(L)_W(r)cal(U)_H(r,s)(B) dif r $。
若闭实子空间在每个 $cal(L)_H(r)$ 下不变，则它在 $cal(U)_H(t,s)$ 下也不变；若 $H_0=H_1+H_2$ 将 $omega$ 与其补集解耦，则 $cal(P)_omega$ 与 $cal(U)_(H_0)(t,s)$ 交换。]

#proof[时间反演恒等式由反向 Dyson 级数作变量替换得到，Duhamel 公式则由传播子的积分方程展开。不变性与解耦情形分别由线性微分方程的唯一性和支撑投影的交换性推出。]

一维最近邻链由范数不超过 $J$ 的连续自伴键相互作用及局部场组成；局部场可由显式乘积酉变换精确移除。记 $cal(P)_k$ 为坐标不小于 $k$ 的格点所对应的支撑投影，并令
$ f_x(k,t)=norm(cal(P)_k(alpha_H(t)(A_x))) $，
其中 $A_x$ 支撑于单格点 $x$。

#theorem[最近邻 Lieb–Robinson 界][在该最近邻链条件下，若 $0<=x<=y<N$ 且 $t>=0$，则
$ norm(cal(P)_y(alpha_H(t)(A_x))) <= 2norm(A_x) frac((4J t)^(y-x),(y-x)!) <= 2norm(A_x)op("exp")(4 upright("e")J t-(y-x)) $。]

#proof[在固定终点的时间反转链上，移除局部场后只需估计跨越区域边界的键相互作用，由此得到局部积分不等式 $f_(x,T)(j+1,s)<=4J integral_0^s f_(x,T)(k,u) dif u$。嵌套积分归纳给出阶乘界，再应用 $u^m/m!<=op("exp")(upright("e")u-m)$ 得到指数界。]

同一方法还给出单格点可观测量与归一化态的线性响应换位子界。三格点量子比特链中，同一格点的 Pauli-$X$ 与 Pauli-$Z$ 嵌入不交换，而不同格点上的嵌入交换；四格点最近邻例在 $J=1$ 时具有非交换的 Pauli-$Z$ 局部场及严格为正的 Heisenberg 换位子范数。

== 四元数矩阵的表示、谱理论与标准形

记 $bb(H)$ 为实四元数除环，$overline(q)$ 与 $abs(q)^2=q o v e r l i n e(q)$ 分别表示共轭与约化范数平方；$Q^*$ 表示共轭转置。

#definition[坐标表示][每个四元数唯一写成 $q=z+w u p r i g h t("j")$，其中 $z,w in bb(C)$。若 $Q^(1),Q^(2)$ 是四元数矩阵 $Q$ 的两个右复坐标矩阵，$Q_1,Q_2,Q_3,Q_4$ 是其四个实坐标矩阵，则
$ chi_(m,n)(Q)=mat(delim: "(", Q^(1), Q^(2); -overline(Q^(2)), overline(Q^(1))) $
称为复伴随表示，而
$ Phi_R(Q)=mat(delim: "(", Q_1, -Q_2, -Q_3, -Q_4; Q_2, Q_1, -Q_4, Q_3; Q_3, Q_4, Q_1, -Q_2; Q_4, -Q_3, Q_2, Q_1) $
是四维块实表示。列向量按 $Phi_n(x)=(c_1(x),-overline(c_2(x)))$ 展开，并记
$ J_n=mat(delim: "(", 0, I_n; -I_n, 0). $
]

复向量空间 $V$ 上的四元数结构是满足 $cal(J)(cal(J)v)=-v$ 的共轭线性算子 $cal(J)$。Hermitian 型 $H$ 称为与 $cal(J)$ 相容，若 $H(cal(J)v,cal(J)w)=overline(H(v,w))$；此时令 $Omega(v,w)=H(cal(J)v,w)$。对 $A in M_n(bb(H))$，左、右特征对分别满足 $A x=mu x$ 与 $A y=y mu$，向量均非零，其谱记作 $sigma_L(A)$、$sigma_R(A)$。酉矩阵满足 $U^*U=UU^*=I$。规定 $q>=0$ 当且仅当 $q$ 是非负实数；正半定矩阵是使所有 $x^*H x>=0$ 的 Hermitian 矩阵。再定义
$ op("Sdet")(Q)=op("Re")(op("det")_(bb(C))chi_(n,n)(Q)), quad op("det")_D(Q)=sqrt(op("Sdet")(Q)). $

#lemma[基本表示与偶维性][$chi_(m,n)$ 与 $Phi_R$ 均为线性嵌入；方阵情形下保持乘法，$chi$ 保持共轭转置，而实数情形下 $Phi_R$ 把共轭转置送到转置。复块矩阵 $M$ 位于 $chi_(m,n)$ 的像中，当且仅当
$ M J_n=J_m overline(M). $
实表示的像由四元数左乘块关系刻画。Chevalley 的紧致辛群同构给出
$ op("U")_n(bb(H)) tilde.eq op("U")(2n,bb(C)) inter op("Sp")(2n,bb(C)). $
此外，
$ norm(chi_(m,n)(Q))_F^2=2thin norm(Q)_F^2, quad norm(Phi_R(Q))_F^2=4thin norm(Q)_F^2, quad norm(chi_(m,n)(A))_2=norm(A)_2, $
且 $op("rank")_(bb(R))Phi_R(Q)=4op("rank")_(bb(H))Q$。若有限维复空间 $V$ 带有四元数结构，则存在正定相容 Hermitian 型，相应的 $Omega$ 是非退化交替型；每个非零 $v$ 与 $cal(J)v$ 复线性无关，不存在 $cal(J)$-不变复直线，故 $op("dim")_(bb(C))V$ 为偶数，$op("dim")_(bb(R))V$ 被 $4$ 整除。若复线性算子 $f$ 与 $cal(J)$ 交换，则其特征多项式在逐项共轭下不变，$op("det")f$ 是非负实数，并在 $f$ 可逆时为正数。]

#theorem[谱分解、奇异值与 Study 行列式][每个 Hermitian 矩阵可酉对角化为实对角矩阵；每个斜 Hermitian 矩阵可酉对角化，其对角元为 $s_r upright("i")$，其中 $s_r>=0$。每个矩形四元数矩阵都有分解
$ A=U Sigma V^*, $
其中 $U,V$ 为四元数酉矩阵，$Sigma$ 为非负实数的矩形对角矩阵，且奇异值按非增序排列。复伴随矩阵的奇异值成对出现，每个四元数奇异值对应一对。正半定矩阵恰可写成 $B^*B$，并具有 Hermitian 正半定平方根。对任意方阵 $Q$，复行列式 $op("det")chi_(n,n)(Q)$ 为实数，且
$ 0<=op("Sdet")(Q), quad op("Sdet")(P Q)=op("Sdet")(P)op("Sdet")(Q), quad op("Sdet")(Q^*)=op("Sdet")(Q). $
若 $Q=mat(delim: "(", A, B; C, D)$ 且 $A$ 可逆，则
$ op("Sdet")(Q)=op("Sdet")(A)op("Sdet")(D-C A^(-1)B). $
矩阵 $Q$ 可逆当且仅当 $op("Sdet")(Q)>0$；酉矩阵的 Study 行列式为 $1$，并且 $op("det")Phi_R(Q)=op("Sdet")(Q)^2$。]

#proof[将复谱定理经 $chi$ 与 $Phi_n$ 拉回，并利用四元数酉群在单位球上的传递性归纳；对 $A^*A$ 作同一分解即得奇异值分解。辛现实条件迫使复行列式等于其共轭，分块消元给出 Schur 公式与非负性，乘法性则来自 $chi$ 的代数同态性质。]

#theorem[右谱与 Jordan 标准形][每个非空有限阶四元数方阵都有右特征值，并可取为虚部非负的复数。右谱在一般四元数相似下不变，并对四元数共轭封闭；由二次束定义的代数 $S$ 谱与右谱重合。Wiegmann 定理断言，每个方阵均可由可逆四元数矩阵相似化为嵌入的复块对角 Jordan 矩阵，其特征值位于闭上半平面。另一方面，Wood 定理保证每个非空有限阶方阵的左谱非空，但左谱一般不具有相似不变性。]

#proof[右特征对与 $chi(A)$ 的复特征对相对应，故存在性由复特征多项式得到。Brenner 酉上三角化后，将共轭线性 Jordan 链按 $cal(J)$ 成对即可得到 Wiegmann 标准形；连续右 Gram–Schmidt 收缩则用于排除左谱为空。]

作为推论，实多项式与自然数幂满足右谱映射，可逆矩阵的整数幂亦然；Hermitian 特征值连续依赖于矩阵，并满足 Cauchy 交错。截断奇异值分解给出
$ op("min")_(op("rank")_(bb(H))B<=k) norm(A-B)_F^2=sum_(r=k+1)^(op("min")(m,n))sigma_r^2, $
有谱间隙时截断唯一。四元数 Moore–Penrose 伪逆存在且唯一，可由倒置非零奇异值得到。

在 $bb(H)[bb(R)[epsilon]]$ 上取字典序后，Hermitian 对偶四元数矩阵仍可酉对角化，矩形矩阵仍有奇异值分解；Moore–Penrose 逆存在当且仅当每个非零奇异值的原始部分非零。对分裂四元数，实表示的像由与两个正交右乘算子交换来刻画，伪逆、CUR 分解及 Ben-Israel 迭代由此归约到实矩阵。

== 商模分裂与根系统的结构不变量

设 $R$ 为交换环。对子模 $U subset.eq V$，记商投影为 $pi_U : V -> V/U$。若 $r : V -> U$ 在包含映射上为恒等，称其为线性收缩；若 $s : V/U -> V$ 是商投影的右逆，称其为线性截面。

#lemma[商模的核、交与分裂][
若 $phi : V arrow.r.hook U$ 为单射且 $S subset.eq U$，则限制映射给出线性同构
$ phi^(-1)(S) tilde.eq S inter phi(V) $。
两者在相同宇宙中的基数秩相等，有限秩也相等；商投影与 $phi$ 的复合之核正是 $phi^(-1)(S)$。若 $K$ 含于线性映射 $psi$ 的核，则 $psi$ 在 $E/K$ 上诱导的映射为单射，当且仅当 $psi$ 的核含于 $K$。若 $E/K$ 为射影模，则商投影有线性截面；截面 $s$ 给出收缩
$ r(v) = v - s(pi_K(v)) $，
而线性收缩与补子模一一对应。
]
#proof[
单射限制的像正是所述交集，诱导映射的核是原核模对 $K$ 的商。射影提升给出截面，其余结论由显式公式得到。
]

欧氏模型中，根反射为
$ sigma_alpha(x) = x - frac(2 chevron.l alpha thin x chevron.r, norm(alpha)^2) alpha $。
有限约化根系是由非零向量组成的有限集，其中根的标量倍数只能是自身或其负元，并且对根反射封闭。正系给出开 Weyl 室，重数加权的谐性可化为有理恒等式。

#definition[根配对、权与 Kostant 分拆][
设 $P$ 为有限根配对，根指标集为 $iota$，权空间和余权空间为 $M,N$，根与余根记为 $alpha_i,beta_i$。固定基 $b$，其简单根指标集为 $I$，正根集为 $Phi^+$，Weyl 群为 $W$。权格 $Lambda_W(P)$ 是 $M$ 中使每个 $chevron.l x thin beta_i chevron.r$ 均为整数的权组成的 $bb(Z)$-子模，根格 $Lambda_R(P)$ 是根的整线性张成；基本权取为简单余根泛函的对偶基。对 $nu in M$，定义
$ cal(K)_q(nu) = sum_c q^(sum_(alpha in Phi^+) c_alpha) $，
其中 $c$ 遍历把 $nu$ 写成正根非负整数组合的 Kostant 分拆。若权与每个简单余根的配对均由自然数嵌入，则称其为支配整权；若与每个余根的配对只取 $-1,0,1$，则称其为微小权。
]

给定 $J subset.eq I$，令 $W_J$ 为 $J$ 中简单反射生成的子群，$W^J$ 为没有 $J$ 中左降的最小右陪集代表。记 $d_J$ 为 Levi 子系统外的正根数，$w_(L_J)$ 与 $w_0$ 分别为 Levi 子系统和全群的最长元，并定义 $kappa_J(w)=w_(L_J) w w_0$。相伴 Levi 简单集 $J'$ 由对径置换作用于 $J$ 得到。

#theorem[直和、子系统与抛物分解][
在 $2 != 0$ 的交换环上，正交直和的根系统性与晶体化性均逐因子成立；在整环上，约化性也逐因子成立。直和基的 Cartan 矩阵满足
$ C(b_1 plus.o b_2) = mat(delim: "(", C(b_1), 0; 0, C(b_2)), quad op("det") C(b_1 plus.o b_2) = op("det") C(b_1) op("det") C(b_2) $，
其 Weyl 群自然同构于两个因子 Weyl 群的直积；两个载体均非平凡时，直和可约。对特征零整环上的有限约化晶体化根配对，对称且加法封闭的指标集自动反射封闭。反射封闭且根、余根张成完美互补时得到子系统，其 Weyl 群单射嵌入原群；这种互补在特征零域或线性有序域的相应情形下自动成立。每个 $w in W$ 唯一分解为
$ w = u v, quad u in W_J, quad v in W^J, quad l(w) = l(u) + l(v) $。
映射 $kappa_J$ 是保持 $W^J$ 的对合，并满足
$ l(w) + l(kappa_J(w)) = d_J $；
此外，$W^J$ 与 $W^(J')$ 的最小代表之间有典范双射。
]
#proof[
直和断言由逐坐标计算得到。Bourbaki 闭包定理和限制配对处理子系统；抛物分解由约化字与左降集得到，最长元给出长度互补和相伴双射。
]

#theorem[权格与微小权][
对特征零整环上的有限约化晶体化根系，基本权满足
$ chevron.l omega_i thin beta_j chevron.r = delta_(i j) $，
并组成权空间的 $R$-基及权格的 $bb(Z)$-基。根格含于权格，Weyl 群保持权格，且连接指数满足
$ [Lambda_W(P) : Lambda_R(P)] = abs(op("det") C(b)) $。
微小权在取负、根反射及 Weyl 群作用下稳定，根格中唯一的微小权为零。不可约时，支配整权为微小权，当且仅当它为零，或与对偶系统最高根的相应配对为 $1$。若不可约类型为单线型且不是 $E_8$，则微小权加法生成整个权格；在 $E_8$ 中，零是唯一微小权，且存在非零权不能写成微小权的有限和。
]
#proof[
翻转根配对把余权格理论搬到权格，Cartan 矩阵的行列式给出连接指数。微小权生成结论由简单反射判据及各单线型的逐型核验得到，$E_8$ 的尖锐性则来自其根格与权格相等。
]

#theorem[Kostant 重数与 Macdonald 乘积公式][
设 $P$ 为有限晶体化根系，$b$ 为其基，并令 $rho$ 为正根半和。Lusztig 的 $q$-重数公式为
$ m_q(lambda, mu) = sum_(w in W) op("sgn")(w) cal(K)_q(w(lambda + rho) - rho - mu) $，
代入 $q=1$ 即得到通常的 Kostant 重数；$cal(K)_q(nu)$ 中 $q^k$ 的系数记录恰含 $k$ 个正根的分拆数。根高度分拆与 Coxeter 指数分拆互为共轭。若秩为 $r$，各指数记为 $m_i$，则
$ sum_(w in W) q^(l(w)) = product_(i=1)^r sum_(j=0)^(m_i) q^j $。
由此得到 Solomon–Macdonald 恒等式的清除分母形式与域形式。
]
#proof[
第一式是 Weyl 交替求和。经典型的高度分层计数与例外型指数表给出分拆共轭，再经基变换和根系同构转移到一般情形；Solomon 的因式分解给出乘积公式及其推论。
]

Tits 指数的外次数是图对称作用的阶，互素挠部分按中国剩余定理分裂；中心指数、Serre 挠素数、对偶 Coxeter 数与 Rost 阶构成相应的算术数据。

#theorem[坏素数与中心化子因子][
$A$ 型没有坏素数；$B,C,D$ 型的坏素数为 $2$；$E_6,E_7,F_4,G_2$ 型的坏素数为 $2,3$；$E_8$ 型的坏素数为 $2,3,5$。它们恰为整除某个未扭曲仿射标记的素数；标记在仿射节点取 $1$，在其余节点取最高根的展开系数，并给出扩展 Cartan 矩阵的零向量。每个坏素数及其平方自由乘积均整除 Weyl 群阶，而 Weyl 群素因子与坏素数完全相同的有效类型只有 $B_2,F_4,G_2$。Borel–de Siebenthal 中心化子因子关系成立，当且仅当两类型相等或二者落在显式闭子系统层级中；子因子的坏素数必为母因子的坏素数。$D_4$ 是 $B_4$ 的闭中心化子因子，但其对偶 $D_4$ 不是 $C_4$ 的闭中心化子因子。
]
#proof[
有限型列表和 Weyl 群阶公式可逐型核验，仿射零向量关系给出标记判据。显式图嵌入给出闭子系统分类，Springer 的坏素数单调性随即推出；对偶反例由 $B_4$ 与 $C_4$ 的直接比较得到。
]

例如，在有理 $A_2$ 中，$theta,-theta$ 反射封闭且加法封闭，却不是标准 Levi；两个基本权都是非零支配整微小权，连接指数为 $3$。两个 $A_1$ 的正交直和是晶体化、约化但可约的根系；而在 $E_8$ 中，第一简单根不能写成微小权的有限和。

== 结构化张量的运算、谱与正性

设 $R$ 为交换环，并记 $I_m=lr(\{0,dots,m-1\})$。阶为 $m$、维数为 $n$ 的立方张量是函数 $A:I_m^n -> R$，其值记为 $A_i$。若对每个模置换 $pi$ 都有 $A_(i_(pi(0)),dots,i_(pi(m-1)))=A_i$，则称 $A$ 对称；若多指标含两个不同坐标时 $A_i=0$，则称 $A$ 对角，对角元全为 $1$ 者称单位张量。模 $k$ 矩阵乘积把第 $k$ 个指标换成 $j$ 后求和：
$ (A times_k B)_(i_0,dots,i_(m-1)) = sum_(j in I_n) A_(i_0,dots,j,dots,i_(m-1)) B_(i_k j). $
矩形全模乘积为
$ (A times_0 E dots times_(m-1) E)_i = sum_(j in I_l^m) A_j product_(k=0)^(m-1) E_(i_k j_k), $
其中 $E$ 为 $n$ 乘 $l$ 矩阵；全模乘积保持对称性，并可按模依次计算。向量收缩与齐次型定义为
$ (A x^(m-1))_i = sum_(j in I_n^(m-1)) A_(i,j) product_(r=0)^(m-2) x_(j_r), quad A x^m = sum_(i in I_n^m) A_i product_(r=0)^(m-1) x_(i_r). $
再收缩 $m-2$ 个副本得到矩阵收缩 $A x^(m-2)$。正阶张量的一般乘积 $A dot B$ 的阶为 $(m-1)(k-1)+1$；二阶时它就是矩阵乘法，正阶时满足结合律。其第 $i$ 个切片多项式为
$ p_i^A = sum_(j in I_n^(m-1)) A_(i,j) product_(r=0)^(m-2) X_(j_r), $
并满足 $p_i^(A dot B)=p_i^A(p_1^B,dots,p_n^B)$。特别地，
$ A times_0 Q dots times_(m-1) Q = Q dot A dot Q^T. $

实张量的上述收缩均为多项式，因而光滑。若 $A$ 对称，则逐项求导并合并对称项可得
$ D_x(A x^m)(v)=m chevron.l A x^(m-1),v chevron.r, quad D_x(A x^(m-1))(v)=(m-1)(A x^(m-2))v, $
其中两式分别要求 $m>=1$ 与 $m>=2$。

在 $bb(R)^n$ 中记
$ S_2=lr(\{x | sum_i x_i^2=1\}), quad S_m=lr(\{x | sum_i x_i^m=1\}). $
$Z$-特征对满足 $x in S_2$ 及 $A x^(m-1)=lambda x$；$H$-特征对满足 $x!=0$ 及 $A x^(m-1)=lambda op("pow")_(m-1)(x)$，其中逐项幂的第 $i$ 个分量为 $x_i^(m-1)$。将实张量复化为 $A_C$ 后，以 $sum_i x_i^2=1$ 取代实球面条件得到 $E$-特征对；将右端换成逐项幂则得到复特征对。

#theorem[变分谱定理][设 $A$ 为实对称张量，$m>=1$ 且 $n>=1$。则最小、最大 $Z$-特征值均能取得，并且
$ lambda_"min"^Z(A)=op("min")_(x in S_2) A x^m, quad lambda_"max"^Z(A)=op("max")_(x in S_2) A x^m. $
若 $m$ 为不小于 $2$ 的偶数，则 $H$-谱的上下端点也在 $S_m$ 上取得。此时 $A$ 正定当且仅当 $lambda_"min"^Z(A)>0$，也当且仅当 $lambda_"min"^H(A)>0$；半正定对应于这两个最小值均非负。]

#proof[$S_2$ 紧，而偶数阶时 $S_m$ 也紧，故极值定理给出驻点。对约束函数求导并应用上述导数公式，分别得到 $Z$-与 $H$-特征方程。偶数阶时不等式 $sum_i x_i^m <= (sum_i x_i^2)^(m/2)$ 给出两类极值判据之间的联系。]

实 $Z$-特征对经复化后恰为 $E$-特征对，二阶时 $E$-特征对也就是复特征对。单位张量的 $H$-谱为 $lr(\{1\})$，而 $cal(I)_(4,2)$ 的最小 $Z$-特征值为 $1/2$，严格小于其最小 $H$-特征值 $1$。

对 $m>=2$、$n>=1$，以切片多项式的齐次结式定义张量行列式。

#theorem[结式行列式定理][定义
$ op("det")_T(A)=op("Res")(p_1^A,dots,p_n^A). $
当 $n=0$ 时取空积 $1$。若 $K$ 为代数闭域，则 $op("det")_T(A)=0$ 当且仅当存在非零向量 $x in K^n$ 使 $A x^(m-1)=0$。]

#proof[齐次结式的零点判据表明，结式为零当且仅当切片多项式有非零公共零点；这些多项式的值恰为向量收缩的分量。结式的乘法性与变量替换给出下述公式。]

二阶时该行列式与矩阵行列式一致；对角张量满足
$ op("det")_T(op("diag")(d))=product_(i in I_n) d_i^((m-1)^(n-1)). $
一般乘积满足
$ op("det")_T(A dot B)=op("det")_T(A)^((k-1)^(n-1)) op("det")_T(B)^((m-1)^n), $
而全模合同满足
$ op("det")_T(A times_0 Q dots times_(m-1) Q)=op("det")(Q)^(m(m-1)^(n-1)) op("det")_T(A). $
对称化
$ op("Sym")(A)_i=(m!)^(-1)sum_pi A_(i_(pi(0)),dots,i_(pi(m-1))) $
保持齐次型，且每个齐次型有唯一对称张量代表。

对实张量，正定、半正定分别要求 $x!=0 => A x^m>0$ 与 $A x^m>=0$；余正定只在非负象限要求 $A x^m>=0$，严格余正定再要求向量非零且不等式严格。$P$-张量与 $P_0$-张量分别要求
$ x!=0 => exists i, x_i(A x^(m-1))_i>0, $
以及
$ x!=0 => exists i, x_i!=0 and x_i(A x^(m-1))_i>=0. $
$Z$-张量的非对角元均非正。记 $s_i(A)$ 为第 $i$ 个模零行和，$r_i(A)$ 为该行非对角元的绝对值和；$B$-张量与 $B_0$-张量分别以严格和非严格不等式要求 $s_i(A)$ 支配每个非对角元除以 $n^(m-1)$ 所得的商。弱对角占优即 $r_i(A)<=A_(i,dots,i)$。

令 $T_m(v)_i=product_k v_(i_k)$。完全正张量是有限和 $sum_j T_m(v_j)$，其中 $v_j$ 逐坐标非负；若这些向量张成全空间，则称强完全正。比较张量在对角位置取绝对值、其余位置取负绝对值；比较张量为 $M$-张量者称 $H$-张量。拟严格对角占优是指存在正权尾缩放使张量严格对角占优。Nekrasov 行泛函 $Lambda_i(A)$ 由较小行指标递归定义，条件 $Lambda_i(A)<abs(A_(i,dots,i))$ 给出 Nekrasov 张量。

由此得到如下结构蕴含：正阶时半正定推出 $P_0$，$P$ 推出 $P_0$，对称时 $P$ 等价于正定；偶数阶对称 $B_0$-张量半正定且为 $P_0$-张量，偶数阶 $Z$ 型 $B$-张量为 $P$-张量。偶数阶可对角化正定张量的向量收缩严格单调且单射，其矩阵收缩恒半正定。强完全正张量的所有实 $H$-特征值均为正。阶数至少为 $2$ 时，非奇异 $H$-张量等价于拟严格对角占优；严格范数对角占优推出非奇异 $H$ 与 Nekrasov，Nekrasov 又推出非奇异 $H$；若阶数为偶数且对角元为正，则后两类张量均为 $P$-张量。

余正定性还可在非负 $ell_m$ 单位球面上由齐次型的最小值判定。正非对角对称的 $B_0$-张量可分解为弱对角占优 $Z$-张量与嵌套部分全一张量的正组合。完全正张量对逐项乘积及自然数幂封闭；若所有正分数次逐项幂均完全正，则张量无限可分。高阶逐项乘积不保持半正定性。三阶二维对称张量的余正定性由四个轨道系数 $a,b,c,d$ 及
$ Delta(a,b,c,d)=4a c^3+4b^3d+a^2d^2-6a b c d-3b^2c^2 $
判定；四阶二维的单位对角情形可归结为一元四次式的系数与判别式条件。

#theorem[张量 Gershgorin 圆盘定理][设 $A$ 为实张量且 $m>0$。每个复特征值 $lambda$ 均满足
$ lambda in union.big_(i in I_n) lr(\{z in bb(C) | abs(z-A_(i,dots,i))<=r_i(A)\}). $
因此每个实 $H$-特征值也落在某个相应圆盘中，且 $H$-谱半径不超过全部张量元绝对值之和。]

#proof[对复特征方程逐分量取绝对值，并选取达到最大模比的指标。由三角不等式，该分量给出 $abs(lambda-A_(i,dots,i))<=r_i(A)$；实特征值结论及绝对值和界为其直接推论。]

最后令 $Phi_A(x)=(norm(A x^(m-1))_2)^(-1)A x^(m-1)$。稳健特征向量是非零特征值的单位 $Z$-特征向量，并且球面上充分邻近点的幂迭代始终有定义，其与该向量的内积绝对值趋于 $1$。对由 $n$ 列正单纯形等角紧框架生成的张量，相应猜想断言：当 $n,m>=3$ 且 $(n,m)!=(3,4)$ 时，框架的列及其负向量恰为全部稳健特征向量。例外确实发生：阶数至少为 $3$ 的单位张量以每个标准基向量为稳健特征向量；而由 $bb(R)^2$ 中三列正单纯形框架 $W$ 生成的四阶张量 $F_W$ 满足
$ F_W x^4=frac(9,8)(sum_i x_i^2)^2, quad F_W x^3=frac(9,8)(sum_i x_i^2)x, $
却没有稳健特征向量。

== 子模的覆盖、线性关系与自同态的阶

设 $K$ 为环，$V$ 为左 $K$-模。真子模族 $cal(S)$ 称为 $V$ 的#emph[线性覆盖]，若 $union.big_(W in cal(S)) W=V$；其基数在 $bb(N) union \{infinity\}$ 中的下确界称为 $V$ 的线性覆盖数，记作 $lambda(V)$。空族与单元素族都不是覆盖，故任何覆盖至少有两个成员。覆盖性沿满射线性映射的拉回保持，并沿线性同构保持且反映，因而 $lambda$ 是线性同构不变量。

#definition[S-饱和子模][
设 $R$ 为交换环，$M$ 为 $R$-模，$S subset.eq R$ 为乘法子幺半群。子模 $N$ 称为 $S$-饱和，若 $s in S$ 且 $s m in N$ 蕴含 $m in N$；取 $S$ 为 $R$ 的非零因子集即得通常的饱和子模。$S$-饱和闭包是
$ op("Sat")_S(N)=lr(\{ m in M | exists s in S, s m in N \}). $
]

在交换环上，$N$ 为 $S$-饱和当且仅当商模 $M/N$ 的 $S$-挠子模为零；在整环上这就是 $M/N$ 无挠。若 $R$ 为主理想整环，$M$ 无挠且 $M/N$ 有限生成，则 $N$ 饱和当且仅当它有补子模。例如 $3bb(Z)$ 对 $2$ 的幂饱和，而 $2bb(Z)$ 的饱和闭包是整个 $bb(Z)$。

#definition[线性关系及其伴随][
$M times N$ 的子模 $L$ 称为从 $M$ 到 $N$ 的线性关系。记 $op("dom")(L)$、$op("ran")(L)$ 为它在第一、第二投影下的像，$op("ker")(L)=lr(\{ m | (m,0) in L \})$，$op("ind")(L)=lr(\{ n | (0,n) in L \})$；交换两个坐标得到转置关系 $L^top$。若 $E,F$ 为实或复内积空间，则 $L subset.eq E times F$ 的伴随为
$ L^*=lr(\{ (y,x) in F times E | forall (u,v) in L, chevron.l x,u chevron.r = chevron.l y,v chevron.r \}). $
]

$L$ 是某个线性映射的图，当且仅当 $op("dom")(L)=M$ 且 $op("ind")(L)=0$；它是线性等价的图，当且仅当定义域与值域均为全空间而核与不定部分均为零。商 $op("dom")(L)/op("ker")(L)$ 与 $op("ran")(L)/op("ind")(L)$ 之间有典范线性同构，转置关系给出的同构正是它的逆。伴随的核是值域的正交补，不定部分是定义域的正交补；有限维时 $op("dim")L+op("dim")L^*=op("dim")E+op("dim")F$，且 $(L^*)^*=L$。自伴关系满足 $L=L^*$，反自伴关系满足 $L$ 等于 $L^*$ 再把第二坐标取负；阻性关系要求 $L subset.eq L^*$ 且 $chevron.l v,u chevron.r<=0$，单调关系要求 $chevron.l v,u chevron.r$ 的实部非负。有限维时前两者的秩刻画与后两者的极大性刻画都可归结为上述维数公式。

#lemma[图与补][
对线性映射 $f:M->N$，其图 $Gamma_f$ 与竖直因子 ${0} times N$ 互补，沿 $Gamma_f$ 到竖直因子的投影为 $(m,n) arrow.r (0,n-f(m))$。子模 $G subset.eq M times N$ 与 ${0} times N$ 互补，当且仅当第一投影在 $G$ 上是双射；因此线性映射与这些补一一对应。两个图 $Gamma_f$ 与 $Gamma_g$ 不相交，当且仅当 $g-f$ 单射。
]
#proof[分解 $(m,n)=(m,f(m))+(0,n-f(m))$ 唯一；反向由第一投影在 $G$ 上的逆复合第二投影给出线性映射。]

#theorem[线性覆盖数][
设 $K$ 为域。若 $K$ 无限，则任何 $K$-向量空间都不是有限多个真子空间的并，从而 $lambda(V)=infinity$；秩不超过 $1$ 的空间亦然。若 $K$ 有限且 $op("rank")_K V>=2$，则
$ lambda(V)=abs(K)+1. $
]
#proof[取包含极小的有限覆盖 $cal(T)$ 及 $W_0 in cal(T)$，再取 $x in W_0$ 不属于其余成员、$y in.not W_0$。仿射直线 $y+c x$ 上的点两两不同，且各落入 $cal(T) without \{W_0\}$ 的某个成员：无限域上由鸽笼原理得 $y in W_0$ 的矛盾，有限域上得到 $abs(cal(T))>=abs(K)+1$。反向取到平面 $K^2$ 的满射投影，并拉回该平面中全部过原点的直线组成的覆盖。]

#theorem[有理标准形与自同态的阶][
设 $phi$ 为域 $K$ 上有限维空间 $V$ 的自同态。存在首一不可约多项式 $P_i$ 与正整数 $e_i$，使 $V$ 在 $X$ 作用于 $phi$ 下作为 $K[X]$-模同构于 $product.co_i K[X]/(P_i^(e_i))$，且 $(P_i,e_i)$ 组成的多重集唯一；又存在唯一的不变因子链 $f_1 divides dots.c divides f_r$，使 $V tilde.eq product_i K[X]/(f_i)$。两个方阵共轭当且仅当不变因子相同。自同态非退化，即 $V$ 为循环 $K[X]$-模，当且仅当其极小多项式等于特征多项式，此时它与特征多项式的友矩阵共轭。

若 $K$ 为特征 $p$ 的有限域，$P$ 首一不可约且 $P(0)!=0$，$alpha$ 为 $P$ 在某扩域中的根，则 $X$ 在 $K[X]/(P^e)$ 中的乘法阶为
$ op("ord")(X)=op("ord")(alpha) dot p^(ceil(op("log")_p e)), $
其中 $op("ord")(alpha)$ 整除 $abs(K)^(op("deg")P)-1$ 且与 $p$ 互素。每个正次数 $d$ 都存在本原不可约多项式，即 $X$ 在 $K[X]/(P)$ 中的阶达到 $abs(K)^d-1$ 者。于是 $V$ 的自同构 $sigma$ 的阶是各初等块上相应阶的最小公倍数，且严格小于 $abs(K)^(op("dim")V)$；在 $bb(F)_p$ 上，阶超过 $p^(op("dim")V)/2$ 的自同构只能是单个本原不可约块、$p>2$ 时线性多项式的平方块，或 $p=2$ 时次数大于 $1$ 的互素本原不可约块之积，此时各块多项式两两不同，$sigma$ 无非零不动点，且其中心化子群的指数等于 $sigma$ 的阶。
]
#proof[中国剩余定理把互素因子之积的商分解为各因子之商的直积，初等分解的存在性归结为循环分解，唯一性由不变因子链的整除结构得到。阶的公式由 $P^e divides X^k-1$ 的判别以及 $op("ord")(alpha)$ 与 $p$ 互素推出；块之间的最小公倍数与阶的上界随即由直积分解得到。]

#theorem[对称代数中代数无关性的 Jacobi 判别][
设 $K$ 为特征零的域，$M$ 为有限维 $K$-空间，$f_1,dots,f_n in op("Sym")_K(M)$。若 $f_1,dots,f_n$ 在 $K$ 上代数无关，则存在 $phi_1,dots,phi_n in M^*$ 与 $psi in M^*$，使
$ op("det")lr(( psi(partial_(phi_j) f_i) )_(i,j)) != 0. $
对任意域，代数无关族的基数不超过 $op("dim")_K M$。特征零不可省略：在 $bb(F)_2$ 上，$x^2$ 自身代数无关，而其 Jacobi 行列式恒为零。
]
#proof[整环上自由模的对称代数没有零因子，无限整环上每个非零元在某线性函数处的取值非零；把这一取值分离用于符号 Jacobi 行列式即得所需的函数，维数界则由超越次数不超过 $op("dim")_K M$ 得到。]

== 对称张量幂与辛群

设 $R$ 为交换环，$M$ 为 $R$-模。$n$ 次对称张量幂是把 $n$ 重张量幂 $M^(⊗ n)$ 按坐标置换关系取商得到的模，其元素由纯对称张量 $m_1 ⊙ dots ⊙ m_n$ 线性张成；符号 $⊙$ 满足交换律，故与因子次序无关。

#definition[对称张量幂][设 $iota$ 为有限指标集。对称张量幂 $op("Sym")_R(iota, M)$ 是 $R$-模，并具有如下泛性质：对每个 $R$-模 $N$，置换不变的多重线性映射 $M^iota → N$ 与线性映射 $op("Sym")_R(iota, M) → N$ 一一对应。当 $iota = {1, dots, n}$ 时记作 $op("Sym")^n_R M$。]

指标集之间的双射诱导线性同构 $op("Sym")_R(iota, M) ≃ op("Sym")_R(iota', M)$，且该同构与双射的选取无关；置换诱导恒等映射。空指标集时对称幂同构于 $R$，单点指标集时同构于 $M$；若 $M$ 为自由模，则对称幂仍为自由模。

#theorem[分次对称代数][乘法
$ op("Sym")^m_R M ⊗_R op("Sym")^n_R M → op("Sym")^(m+n)_R M $
使 $op("Sym")^bullet_R M$ 成为分次交换 $R$-代数，且有典范的代数同构
$ ⊕_n op("Sym")^n_R M ≃ op("Sym")_R(M) $。
若 $S$ 为交换 $R$-代数，则对每个 $n$ 有典范的 $S$-线性同构
$ op("Sym")^n_S (S ⊗_R M) ≃ S ⊗_R op("Sym")^n_R M $，
此处不需要 $M$ 自由或平坦。]

#proof[把每个对称幂等同于对称代数的 $n$ 次齐次子模，再搬运其乘法、基变换与商结构；齐次子模的刻画只用到商映射的构造，因而对任意交换半环均有效。]

对称幂还满足二项式分解
$ op("Sym")^n_R (M ⊕ N) ≃ ⊕_(i=0)^n op("Sym")^i_R M ⊗_R op("Sym")^(n-i)_R N $。
它对右正合序列同样相容：若 $U →^f M →^g P → 0$ 正合且指标集有限，记 $g$ 诱导的映射为 $op("Sym")^n(g)$，则
$ op("ker")(op("Sym")^n(g)) = op("im")(U ⊗_R op("Sym")^(n-1)_R M → op("Sym")^n_R M) $，
其中 $u ⊗ x$ 映到 $f(u) ⊙ x$；等价地，$op("Sym")^n_R M$ 对相应子模的商同构于 $op("Sym")^n_R P$。

纯对称幂 $x ↦ x^(⊙ n)$ 是 $M$ 到 $op("Sym")^n_R M$ 的齐次映射。特征自由的极化恒等式断言
$ sum_(S subset.eq iota) (-1)^(|S|) (sum_(i in iota without S) m_i)^(⊙ |iota|) = |iota|! · ⊙_(i in iota) m_i $，
故 $|iota|!$ 乘任意对称张量总落在纯对称幂张成的子模中。于是当 $n!$ 在 $R$ 中可逆时（特别地在 $bb(Q)$-代数上），纯对称幂张成 $op("Sym")^n_R M$，并决定其上的线性映射；特征 $2$ 时这一结论失效，标准基的混合张量 $e_0 ⊙ e_1$ 不在纯对称幂的张成中。对称化映射 $sigma : op("Sym")^n_R M → (M^(⊗ n))^(frak(S)_n)$ 与商限制 $kappa$ 满足 $kappa ∘ sigma = n! · "id"$ 及 $sigma ∘ kappa = n! · "id"$，因此 $n!$ 可逆时二者互为逆映射。

#theorem[典范对偶配对][对有限指标集 $iota$ 有典范的线性映射
$ Pi : op("Sym")_R(iota, M^*) → (op("Sym")_R(iota, M))^* $，
它在纯对称张量上由
$ Pi(⊙_i phi_i)(⊙_j v_j) = op("perm")(phi_i(v_j)) = sum_(sigma in frak(S)_iota) product_i phi_i (v_(sigma(i))) $
给出。若 $M$ 有基 $b$，则对 $n$ 重指标 $s$，$Pi(b^s)$ 是坐标泛函的 $mu!(s)$ 倍，其中
$ mu!(s) = product_(a in op("supp")(s)) (op("mult")_s (a))! $。
当 $n!$ 在 $R$ 中可逆且 $M$ 有限自由时，$Pi$ 是线性同构。]

#proof[逐因子求值得到张量幂上的配对，再验证它对置换不变，从而下降到对称幂；矩阵积和式在行置换下不变，而对基元求值时只有保持各重数的置换才有贡献，其数目恰为 $mu!(s)$。]

$mu!(s)$ 是保持 $s$ 的置换个数，它整除 $n!$。当 $n!$ 不可逆时，配对可能退化：在 $bb(Z)/2bb(Z)$ 上取 $M = bb(Z)/2bb(Z)$、$n=2$，配对恒为零；在 $bb(Z)$ 上取 $M = bb(Z)$、$n=2$，配对单射但不满射。

设 $K$ 为特征零的域，$V$ 为有限维 $K$-向量空间，$f$ 为其自同态。记 $z_beta = product_j j^(m_j) m_j!$，其中 $m_j$ 是分拆 $beta$ 中部分 $j$ 的重数，则循环指标公式给出
$ op("tr")(op("Sym")^k (f)) = sum_(beta tack.r k) z_beta^(-1) product_(m in beta) op("tr")(f^m) $。
若 $f$ 的特征值为 $lambda_1, dots, lambda_r$，则上式等于完全齐次对称多项式 $h_k (lambda_1, dots, lambda_r)$；这可由上三角化后对角元的 Schur 公式得到。

#definition[辛群][设 $R$ 为交换环，$g in bb(N)$。在 $R^(2g)$ 上取标准双线性型 $omega(u,v) = u^T J v$，其中 $J = mat(delim: "(", 0, I_g; -I_g, 0)$。辛群 $op("Sp")_(2g)(R)$ 是 $op("GL")_(2g)(R)$ 中满足 $A^T J A = J$ 的矩阵构成的群。更一般地，任意矩阵 $phi$ 给出保形式子群 $lr(\{ A | A^T phi A = phi \})$，而对理想 $I$，水平 $I$ 的主同余子群由保持 $phi$ 且模 $I$ 同余于单位矩阵的元素组成。]

标准型是交错的（任意特征下 $omega(u,u) = 0$）、反对称的，并且非退化；每个辛矩阵都保持它。保形式子群对环同态函子式地作用，主同余子群在保形式子群中正规，标准辛群的元素行列式均为 $1$。

#theorem[有限辛群的阶][设 $K$ 为有限域，$q = |K|$，则
$ |op("Sp")_(2g)(K)| = q^(g^2) product_(k=1)^g (q^(2k) - 1) $。
对素数 $p$ 与 $m >= 1$，
$ |op("Sp")_(2n)(bb(Z)/p^m bb(Z))| = p^((2m-1)n^2 + (m-1)n) product_(j=1)^n (p^(2j) - 1) $。
对任意 $d != 0$，中国剩余定理给出
$ op("Sp")_(2n)(bb(Z)/d bb(Z)) ≃ product_(p divides d) op("Sp")_(2n)(bb(Z)/p^(v_p(d)) bb(Z)) $。]

#proof[辛群在双曲对上传递，逐次取定一组标准基即可计数。素数幂情形对 $m$ 归纳：约化映射 $op("Sp")_(2n)(bb(Z)/p^(m+1)bb(Z)) → op("Sp")_(2n)(bb(Z)/p^m bb(Z))$ 满射，其核的阶为 $p^(2n^2+n)$。乘积分解则由环同构 $bb(Z)/d bb(Z) ≃ product_p bb(Z)/p^(v_p(d)) bb(Z)$ 逐项作用得到。]

特别地，$g=0$ 时辛群平凡，$|op("Sp")_2(bb(F)_q)| = q(q^2-1)$，而 $|op("Sp")_2(bb(Z)/4bb(Z))| = 48$。

#theorem[换位生成][对任意域 $K$（包括特征 $2$）与任意 $g$，$op("Sp")_(2g)(K)$ 由辛换位 $tau_(v,c)$ 生成。对任意交换欧几里得整环 $R$ 与任意秩 $m$，标准块对角辛群由初等辛矩阵 $E_(i,j)(a)$ 生成。]

#proof[在域上分三步：若 $omega(x,y) != 0$，则一个换位把 $x$ 送到 $y$；再用两个换位得到非零向量上的传递性，最后在固定 $x$ 的双曲伙伴上取得传递性，并对秩归纳。欧几里得整环的情形则对主元作欧几里得除法，把矩阵逐次约化为初等辛矩阵之积。]

初等辛矩阵满足 Steinberg 型换位关系，例如在适当的下标条件下
$ [E_(i,k)(a), E_(k,j)(b)] = E_(i,j)(a b) $。相对初等子群 $op("ESp")_(2m)(R,I)$ 是 $op("ESp")_(2m)(R)$ 中 $I$-初等辛矩阵的正规闭包，它含于水平 $I$ 的主同余子群，并可由单个根子群生成；在交换局部环上，初等辛子群就是整个标准辛群。首尾块稳定化 $A ↦ I_2 ⊥ A$ 是单射群同态，并保持上述各个子群。

== 张量代数、Shuffle 双代数与张量谱对偶

设 $R$ 为交换半环，$M$ 为 $R$-模。张量代数 $T_R(M)=plus.o.big_(n>=0)M^(times.o.big n)$ 由纯张量词线性张成。$R$-线性映射 $f:M->N$ 逐因子作用，诱导代数同态 $T_R(M)->T_R(N)$，线性同构诱导代数同构，并与各次分量投影相容。

#definition[词反转、分次对合与反极][
词反转 $op("rev")$ 固定每个生成元并颠倒乘法次序，是线性反自同构；分次对合 $tau$ 把每个生成元 $x$ 送到 $-x$，是代数自同构；带符号的反极是二者的复合 $S=tau compose op("rev")$，两种复合次序给出同一映射。三者均为对合，在长度为 $n$ 的纯张量词上分别颠倒因子次序、乘以 $(-1)^n$，以及同时作这两件事。取余乘法 $Delta(x)=x times.o 1+1 times.o x$ 与余单位 $epsilon(x)=0$，则每个生成元都是本原元，$T_R(M)$ 成为余交换双代数。
]

形式张量级数代数 $T((M))=product_(n>=0)M^(times.o.big n)$ 与截断代数 $T^((N))(M)$ 由限制到次数不超过 $N$ 的截断同态 $pi_N$ 以及过渡同态 $pi_(M',N)$ 相连。

#theorem[截断塔与张量代数的 Hopf 结构][
截断同态构成投射极限塔，$pi_(M',N) compose pi_N=pi_(M')$；两个形式级数相等当且仅当它们的所有有限截断相等。若 $R$ 为交换环，$T((M))$ 中元素可逆当且仅当其零次余单位在 $R$ 中可逆；余单位为 $1$ 时逆由递推 $b_0=1$、$b_(n+1)=-sum_(k=0)^n b_k times.o a_(n+1-k)$ 给出。同一假设下 $T_R(M)$ 是余交换 Hopf 代数，其反极恰为带符号词反转 $S$，而线性映射与线性同构分别诱导双代数同态与同构。
]
#proof[截断相容性由分量定义直接得到。逆级数的递推使各次系数满足卷积恒等式，逐次比较系数即可验证乘法逆；Hopf 情形只需在生成元上验证余乘法与余单位的相容性，再对词长归纳得到反极的卷积关系。]

取字母表 $iota$。第 $j$ 层坐标张量是长度为 $j$ 的词上的 $R$-值函数，$0,1,2$ 层分别等同于标量、向量与矩阵。截断坐标代数 $T^(<=k)$ 以长度不超过 $k$ 的词为标准基，其乘法由词的拼接给出。

#theorem[逐层 Tucker 合同与 Ree 关系群][
矩阵 $A$ 沿全部模同时作用给出第 $j$ 层的线性映射，在第 $1,2$ 层分别化为矩阵乘向量与双侧合同 $A M A^"T"$；它对矩阵乘法具有函子性，并逐层组装成截断坐标代数之间的代数同态，且与带符号词反转反极交换、保持反极可逆性。Ree shuffle 关系要求零次分量为 $1$ 且乘法系数等于词上的 shuffle 和。满足该关系的元素在乘法、逐层 Tucker 合同、标量同态与反极下封闭。交换环上 Ree 定理断言：满足 Ree 关系的截断张量均反极可逆，逆即其反极，从而它们构成截断代数单位群中的子群。
]
#proof[Tucker 作用由多线性展开给出，代数同态性与反极相容性逐层验证。Ree 关系由 shuffle 积与解连接余乘法的相容性刻画，封闭性随之而来；反极可逆性由交错前缀 shuffle 和的消去恒等式得到。]

#proposition[自由 Zinbiel 代数与 shuffle Hopf 代数][
约化张量词上的左半 shuffle 满足 $(x prec y) prec z=x prec (y prec z+z prec y)$，并使约化张量词成为 $M$ 上的自由 Zinbiel 代数：线性映射 $M->Z$ 与 Zinbiel 同态一一对应。将其对称化得到交换的 shuffle 乘法，配以解连接余乘法后成为交换双代数；$R$ 为交换环时它是交换 Hopf 代数，反极为带符号词反转，且对 shuffle 乘法是同态。相应地，斜本原元恰由单字母生成，长度不超过 $n$ 的部分与置换不变的对称部分都是子余代数。
]
#proof[半 shuffle 恒等式与泛性质由对词长的递归归纳得到。对称化后的乘法与解连接余乘法的相容性由 shuffle 与前后缀分解的双重求和交换次序给出；本原元与子余代数结论由逐次余乘法计算得到。]

#definition[$k$ 阶张量阵列与局部限制][
$k$ 阶张量阵列由各腿上的正维数与一张条目表组成。其上有 Kronecker 直和与积、腿的拼接与置换、对角阵列以及局部矩阵组的作用 $(L dot T)_j=sum_i T_i product_d L_d(j_d,i_d)$。若 $S=L dot T$，称 $S$ 是 $T$ 的限制，记作 $S prec.eq T$；用可逆局部矩阵组互相限制即局部同构。
]

#theorem[展平秩、退化与 Strassen 谱对偶][
对腿的子集 $U$，展平秩是沿 $U$ 展平所得矩阵的秩：它在限制下单调，对 Kronecker 直和相加，对 Kronecker 积相乘，对角阵列为 $q$。域上 $k>=2$ 时，限制使张量半环成为 Strassen 预序半环，其张量秩与渐近秩、渐近次秩分别由 Fekete 引理给出极限与上确界。渐近限制 $a$ 弱于 $b$ 当且仅当对所有谱点 $phi$ 有 $phi(a)<=phi(b)$，而渐近秩是 $phi(a)$ 的可达上确界。退化关系具有传递性，并与两种 Kronecker 运算相容；若 $S$ 以首次数 $a$ 退化为 $T$，则 $S^N$ 限制于 $binom(a N+k-1,k-1)$ 倍的 $T^N$，因而退化蕴含渐近限制。
]
#proof[展平秩的等式由直和与积的展平矩阵的块结构得到。渐近限制的对偶由预序半环上谱点的存在性与分离性得到，渐近秩的可达性再用紧性。退化部分逐次比较多项式系数，Bini 抽取来自 $N$ 次幂中次数的计数。
]

== 张量积：可分解性、对偶收缩与张量分解

设 $R$ 为交换环。称 $z in M times.o N$ 可分解，若存在 $m$、$n$ 使 $z=m times.o n$。

#definition[可分解张量、交替子模与切片子模][
$W times.o W$ 中由全体 $x times.o y-y times.o x$ 张成的子模记作 $cal(A)(W)$；当 $2$ 在 $R$ 中可逆时，它恰是反对称张量构成的子模。给定 $phi:P->M times.o V$ 与 $m_0 in M$，切片子模是
$ lr(\{v in V | m_0 times.o v in "im" phi\}) subset.eq V. $
]

#theorem[二维秩二分与辛对偶][
设 $K$ 为域，$V_0$、$V_1$ 为二维 $K$-向量空间，$chi in V_0 times.o V_1$ 非零。由交换同构与 $chi$ 诱导的收缩 $c_chi:V_1->V_0^*$ 是单射，当且仅当 $chi$ 不可分解；此时它必为双射。再取 $V_0$ 的有序基 $b_0$ 及其对偶基，辛对偶等价 $V_0 tilde.eq V_0^*$ 把 $b_0 0$ 送到 $b_0^* 1$、把 $b_0 1$ 送到 $-b_0^* 0$，与 $c_chi$ 复合即得 $V_0 tilde.eq V_1$。
]
#proof[按两组基把 $chi$ 写成 $2 times 2$ 系数矩阵，可分解性等价于该矩阵秩为 $1$，而 $c_chi$ 的核正是其零化方向；两侧维数相同，故单射即双射。交替子模的断言由 $2$ 的可逆性得到。]

沿双线性配对 $"ev":Omega->T->R$ 有收缩 $(N times.o Omega)->(T->N)$，把 $n times.o omega$ 送到 $X|->"ev"(omega,X) n$；给定 $phi:U->W times.o V$，纤维收缩 $U times.o V^*->W$ 对 $phi(u)$ 的右因子求值。$V$ 有限投射时它给出线性等价 $(U->W times.o V) tilde.eq (U times.o V^*->W)$；$S$、$W$、$T$ 皆有限投射时，对偶转置给出 $(S times.o W->T) tilde.eq (T^*->S^* times.o W^*)$ 及其四因子变体。域上，子空间张量积的成员关系可由四向的收缩零化条件刻画；非零 $m_0$ 的切片子模与相应子空间张量积典范同构。

#theorem[子空间张量积与张量幂][
设 $K$ 为域，$X subset.eq V$、$Y subset.eq W$ 为子空间。由包含诱导的 $X times.o Y->V times.o W$ 是到其像的线性等价，故子空间张量积的维数是两侧维数之积，并且
$ (A inter B) times.o (C inter D)=(A times.o C) inter (B times.o D). $
在 $n$ 次齐次张量幂中，由各因子落在 $W$ 中的纯张量张成的子模记作 $W^{times.o n}$。它对包含单调，并与任意指标族的交可交换。设 $J$ 有限，$n$ 不小于 $abs(J)$；若 $X^{times.o n}$ 含于诸 $U_j^{times.o n}$ 之和，则 $X=bot$ 或存在 $j$ 使 $X subset.eq U_j$。
]
#proof[单射性来自域上模的平坦性，纯张量生成随即给出交的等式与维数公式。幂的情形用归纳法逐因子分解；和的包含关系由取补空间并比较直和分解得到。]

#definition[坐标张量、模式展开与 Einstein 乘积][
设 $n_0,dots,n_(d-1)$ 为各模式维数，坐标张量是 $d$ 重指标格点 $[n_0] times dots times [n_(d-1)]$ 上的函数，秩一外积为 $theta |-> product_k u_k(theta_k)$。模式展开把指标格点按某个分拆分成行、列两组指标而得到矩阵；按列主序向量化则把 $d$ 阶张量等同于长度 $product_k n_k$ 的向量。Einstein 乘积 $X star_K Y$ 把 $X$ 的末尾 $K$ 块与 $Y$ 的起始 $K$ 块逐指标求和，转置交换这两块，单位张量在块对角线上取 $1$。
]

其余构造皆由此生成：有限支撑函数上的外张量积把两个基乘法表相乘，从而把乘法搬到张量积上；代数的坐标乘法正是由基乘法表给出的双线性映射，二次商代数 $R[X]/(X^2-q)$ 的幂基结构常数即为 $e_0 e_i=e_i$、$e_1^2=q e_0$。对每模式取矩阵 $U_k$ 的同时多线性收缩等于逐模式乘积的复合，并在模式展开下分解为 $U_k$ 乘以展开矩阵再乘以其余模式的 Kronecker 积之转置；各 $U_k$ 列正交时它保持 Frobenius 范数。加权重叠迹范数 $sum_k alpha_k norm(A_(lr([k])))_*$ 凸且绝对齐次，并控制 Frobenius 范数。第三模式 Fourier 变换把循环 $t$-乘积对角化，由此得到的 $t$-Gamma 拟范数在 $gamma->0$ 时收敛到各 Fourier 切片秩的平均，在 $gamma->infinity$ 时收敛到核范数与切片数之商；相应的标量近端迭代单调收敛到其不动点。

#theorem[截断 HOSVD、TT-SVD 与张量 SVD][
设 $A$ 为实 $d$ 阶坐标张量，目标多线性秩为 $r$。取各模式展开的前 $r_k$ 个左奇异向量为列正交因子，所得截断 HOSVD 满足
$ norm(A-"HOSVD"_r(A))^2 <= sum_k sum_(j>=r_k) sigma_j(A_(lr([k])))^2, $
且对任何模式秩均不超过 $r$ 的 $B$ 有 $norm(A-"HOSVD"_r(A))<=sqrt(d) norm(A-B)$。逐次截断的 TT-SVD 满足同一 $sqrt(d)$ 准最优界，其误差平方恰为各步截断残差平方之和，并在 $A$ 的 TT 秩已不超过 $r$ 时精确复原。在 Einstein 乘积下，每个实张量有分解 $X=U star_K S star_K V^top$，其中 $U$、$V$ 正交而 $S$ 为矩形对角，其秩 $k$ 截断是 Frobenius 范数下的最佳秩 $k$ 逼近。
]
#proof[模式展开上的正交投影给出精确的残差平方公式，逐模式相加并估计交叉项即得准最优界；TT 情形逐步正交分解，每步由矩阵的 Eckart–Young 定理控制。Einstein 乘积下的分解把张量按列主序展平后直接引用矩阵 SVD；循环 $t$-乘积的情形先作第三模式离散 Fourier 变换，再逐切片分解。]

#corollary[移位 W 态的 CP 秩][
设 $K$ 为域。移位 W 态在 Hamming 权为 $0$ 的指标上取值 $c$、权为 $1$ 的指标上取值 $1$、其余取 $0$。当 $d>0$ 时其 CP 秩恰为 $d$；阶为 $0$ 且 $c!=0$ 时秩为 $1$。
]
#proof[权为 $1$ 的 $d$ 个基外积给出长度 $d$ 的分解。下界用代入法：逐个模式代入适当切片，使每个秩一项至少贡献一个线性无关的方向。]

最后考虑偏迹。若 $N$ 有限投射，则有坐标无关的右偏迹 $"Tr"_N:"End"(M times.o N)->"End"(M)$，由 $f times.o g|->"Tr"_N(g) f$ 刻画，并满足迹对偶
$ "Tr"_M(S compose "Tr"_N(W))="Tr"_(M times.o N)((S times.o "id"_N) compose W). $
在 Hilbert 空间上，借助部分 ket 与部分 bra 的伴随对，它写成对标准正交基的求和，保持对称性、正性与全迹，并把二分密度算子送到约化密度算子。约化态相同的两个纯化在纯化因子上酉等价；两量子位 Bell 态对右量子位取偏迹得到 $1/2$ 倍恒等算子。

== 稀疏线性系统、矩阵迹与管张量

设 $R$ 为环，$I,J$ 为指标集。矩阵 $A=(a_(i j))$ 称为行薄的，若每一行只有有限多个非零元，列薄性由转置定义；列数有限时必行薄，且行薄性对行重排与列的单射重排封闭。行薄矩阵与向量 $x$ 的乘积按坐标定义为有限和 $(A x)_i=sum_(j in "supp"(A_i)) a_(i j) x_j$，它对 $x$ 线性，列数有限时即通常的矩阵乘法。方程组 $A x=b$ 稀疏可解指 $A$ 行薄且有解。

#theorem[Cowen–Emerson 紧性定理][
设 $K$ 为除环。行薄方程组 $A x=b$ 在 $K$ 上有整体解，当且仅当它的每个有限子方程组都有解；等价地，若整体无解，则已有某个有限子方程组无解。
]
#proof[充分性由有限子系统之解的相容极限给出，除环上的行消元保证极限满足每个方程。]

整数环上存在行薄方程组在每个有限子系统上可解却无整体解，故除环假设不可减弱。稀疏线性无关要求每个坐标上仅有有限多个成员非零，且稀疏线性组合为零时系数全零；它蕴含线性无关，反之不然。

设 $T:V->W$ 为 $R$-线性映射，$A$、$B$ 分别为 $V$、$W$ 的自同态，且 $B T=T A$，称 $T$ 交织 $A$ 与 $B$。此时 $A$ 限制在 $ker T$ 上，$B$ 限制在 $op("im")T$ 上并下降到商 $W/op("im")T$。记 $op("tr")_P$ 为有限生成投射模上的投射迹。

#theorem[Fowler–Guest 交织迹恒等式][
若 $T$ 交织 $A$ 与 $B$，则
$ op("tr")_P(ker T, A|_(ker T)) - op("tr")_P(W/op("im")T, overline(B)) = op("tr")_P(V,A)-op("tr")_P(W,B). $
模去 $ker T$ 中 $A$-不变的子模后，相对核满足同一恒等式；内积空间上余核可换成 $ker T^*$。
]
#proof[对短正合列 $0->ker T->V->op("im")T->0$ 与 $0->op("im")T->W->W/op("im")T->0$ 的投射迹可加性相加，再由交织关系把 $op("im")T$ 上的两个迹识别为同一迹。]

分块上三角自同态 $(v_1,v_2) |-> (A_1 v_1+C v_2, A_2 v_2)$ 的迹等于两个对角块迹之和；当 $1-A_1$ 可逆时，其 $1$-特征空间与 $ker(1-A_2)$ 同构。若 $A^n=1$ 且 $n$ 在域中非零，则 Reynolds 平均 $n^(-1)sum_(k<n)A^k$ 是到 $1$-特征空间的幂等投影，由此得到 Maxwell–Calladine 方程：核与余核的 $1$-特征空间维数之差等于 $A$、$B$ 的 $1$-特征空间维数之差。

设 $A$ 为交换环上行列式为 $1$ 的 $2 times 2$ 矩阵，$S_k$、$C_k$ 为重标 Chebyshev 多项式，则 $A^k=S_(k-1)(op("tr")A)A-S_(k-2)(op("tr")A)1$，$op("tr")(A^k)=C_k(op("tr")A)$，而混合迹 $op("tr")(A^l B^m)$ 可由 $op("tr")A$、$op("tr")B$、$op("tr")(A B)$ 展开。$S_n$ 正是三对角 Toeplitz 矩阵的行列式 $det T_n(x)=S_n(x)$。广义 Fibonacci 转移矩阵 $T_(n+2)=T_n^l T_(n+1)^m$ 的主迹 $x_n=op("tr")T_n$ 与辅助迹 $t_n=op("tr")(T_(n-2)T_(n-1))$ 满足耦合的 Kolář–Ali 递推，$m=l=1$ 时退化为 $x_(n+3)=x_(n+2)x_(n+1)-x_n$。

#theorem[Day–So 奇异值三角等号定理][
设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$norm(A)_1$ 为矩阵 $A$ 的奇异值之和。则 $norm(A+B)_1=norm(A)_1+norm(B)_1$ 当且仅当存在酉矩阵 $P$ 使 $P A$ 与 $P B$ 均为半正定；若 $A+B$ 为 Hermite 矩阵，可取 $P$ 同时为 Hermite 矩阵。
]
#proof[取酉矩阵 $P$ 使 $P(A+B)$ 半正定，三角不等式取等迫使 $P A$、$P B$ 的 Hermite 部分的迹同时达到各自的迹范数，故两者均半正定。]

半正定矩阵的迹范数等于其迹的实部，故 $A$ 半正定当且仅当 $"Re" op("tr")A=norm(A)_1$；对角元为零的半正定矩阵，其所在行与列全为零。若方阵每行之和均为 $r$，则全 $1$ 向量是特征向量，特征多项式含因子 $X-r$。对行和为 $r_1,r_2$ 的复正规矩阵 $M_1,M_2$，块矩阵 $mat(delim: "[", M_1, a J; b J, M_2)$（$J$ 为全 $1$ 矩阵）的特征值由 $M_1,M_2$ 各去掉一个 $r_i$ 后的特征值以及一个二次因子的根给出，其判别式为 $(r_1-r_2)^2+4 a b abs(I_1)abs(I_2)$；正规性不可去。

三阶管张量是形状为 $I_1 times I_2 times I_3$ 的数组 $X(i,j,k)$；固定 $k$ 得正面切片 $X(:,:,k)$，固定 $(i,j)$ 得管纤维 $X(i,j,:)$。模-$3$ 展开把张量排成 $I_3 times (I_1 I_2)$ 矩阵，模-$3$ 乘积即沿此展开左乘。记 $overline(X)=X times_3 F_(I_3)$，其中 $F_(I_3)$ 为未归一化的离散 Fourier 矩阵；管卷积 $A ast_t B$ 由 $overline(A ast_t B)(:,:,k)=overline(A)(:,:,k)overline(B)(:,:,k)$ 定义。

#theorem[管奇异值分解与 Eckart–Young 最优性][
每个实三阶张量（$I_3>0$）都有分解 $X=U ast_t S ast_t V^T$，其中 $U,V$ 正交，$S$ 逐片对角，Fourier 切片的对角元为非负奇异值。对可逆变换矩阵 $M$ 在变换域逐片作矩阵奇异值分解，得到 $ast_M$-分解；其秩 $k$ 截断在 $M$ 为正交矩阵的非零倍数时，使 Frobenius 误差在 $ast_M$-秩不超过 $k$ 的张量中最小。
]
#proof[对每个 Fourier 切片作矩阵奇异值分解，再由共轭对称性取逆变换回到实张量。Parseval 恒等式把误差平方化为各切片奇异值的平方和，逐片应用矩阵的 Eckart–Young 定理即可。]

$ast_M$-Moore–Penrose 伪逆由变换域逐片取矩阵伪逆得到；$M$ 正交时，$A^dagger ast_M B$ 是最小二乘问题的最优解，并满足勾股恒等式。模-$3$ 对数张量核范数定义为
$ norm(X)_("LTNN",epsilon)=abs(I_3)^(-1) sum_(k<I_3) sum_(j<min(I_1,I_2)) log(sigma_j(overline(X)(:,:,k))+epsilon), $
它在零张量处取最小值。其近端算子对每个 Fourier 切片的奇异值施加同一个标量映射，该映射是 $x |-> (1/2)(x-y)^2+tau log(x+epsilon)$ 在 $[0,infinity)$ 上的全局极小点，关于 $y$ 单调不减，因而给出该范数近端问题的全局最优解；标量情形来自 Hilbert 空间次微分的二次近端 Fermat 法则。

#theorem[时变共识的几何收敛][
设 $(W_k)_(k in bb(N))$ 为有限指标集 $I$ 上的实双随机矩阵序列，$Phi(k,s)=W_k W_(k-1) dots.c W_s$。若存在 $B>=1$ 与 $eta>0$，使每个长度为 $B$ 的滑动窗口内正权弧的并图强连通，且对角元与非对角正元均不小于 $eta$，则当 $k-s->infinity$ 时 $Phi(k,s)$ 的每个元素以几何速率收敛到 $abs(I)^(-1)$。
]
#proof[双随机性给出方差恒等式，一步作用使偏差平方和按权重对的两两差缩减；$B$ 步块内的强连通与统一正下界保证缩减比例一致，再按半群分裂律分块迭代。]

自环假设不可去：常值交换矩阵双随机且 $B=1$ 强连通，却不收敛。

== Jordan 标准形：存在性、唯一性与实形式

设 $R$ 为交换环，$n in bb(N)$。记 $N_r$ 为 $r times r$ 矩阵，其第一上对角线上的元全为 $1$，其余元全为 $0$；于是 $N_r$ 幂零，且在域上 $N_r^d$ 的秩为 $r-op("min")(r,d)$。

#definition[上 Jordan 块与 Jordan 矩阵][对 $mu in R$ 与 $r in bb(N)$，令
$ J_r(mu)=mu I_r+N_r $，
称为参数为 $mu$、大小为 $r$ 的上 Jordan 块。给定正整数 $r_1,dots,r_p$ 与 $mu_1,dots,mu_p$，$sum_i r_i=n$，把各 $J_(r_i)(mu_i)$ 沿对角线排成的 $n times n$ 分块对角矩阵称为 Jordan 矩阵。]

Jordan 块是上三角矩阵，其行列式为 $mu^r$，特征多项式为 $(X-mu)^r$；在域上，当 $r>0$ 时其极小多项式也是 $(X-mu)^r$。当 $mu$ 为单位时 $J_r(mu)$ 可逆，而当 $r>0$ 时可逆性等价于 $mu$ 为单位；在域上且 $mu!=0$ 时，其逆可写成截断的 Neumann 级数
$ mu^(-1) sum_(d=0)^(r-1)(-mu^(-1)N_r)^d $。
对任意 $m$ 有二项式展开 $(mu I_r+N_r)^m=sum_d binom(m,d) mu^(m-d)N_r^d$。若 $p$ 为多项式，则 $p(J_r(mu))$ 仍为上三角矩阵，对角元为 $p(mu)$，第一上对角元为 $p'(mu)$，此式在任意特征下成立；对角线以上的元一般由 Hasse 导数给出，特征零时为 $p$ 的各阶导数除以相应阶乘。

称两个方阵 $A,B$ 相似，若存在可逆矩阵 $P$ 使 $B=P^(-1)A P$。相似是等价关系，并对取幂、平移 $A mapsto A+c I$、多项式取值封闭；相似的矩阵有相同的迹、行列式、特征多项式、特征值与各次平移幂的核维数。在域 $K$ 上，$J_r(mu)-nu I_r$ 在 $mu!=nu$ 时可逆，而
$ op("dim") op("ker")(J_r(mu)-nu I_r)^d=cases(op("min")(d,r) & "若" mu=nu, 0 & "若" mu!=nu) $。
对 Jordan 矩阵，相应幂的核维数等于各块核维数之和；特别地，当各块大小为正时，$nu$ 的几何重数等于以 $nu$ 为参数的块的个数。

#lemma[单个 Jordan 块的刻画][设 $K$ 为域，$n>0$，$A$ 为 $n times n$ 矩阵。则 $A$ 与 $J_n(mu)$ 相似，当且仅当
$ (A-mu I_n)^n=0 $ 且 $ op("dim") op("ker")(A-mu I_n)=1 $。]

#proof[必要性由 $N_n^n=0$ 及 $N_n$ 的核是一维得出。反之，令 $N=A-mu I_n$，则 $N$ 幂零且核为一维；取 $v$ 使 $N^(n-1)v!=0$，向量 $v,N v,dots,N^(n-1)v$ 构成一组基，$N$ 在此基下即第一上对角线为 $1$ 的移位矩阵。]

#theorem[Jordan 标准形的存在性][设 $K$ 为域。若 $n times n$ 矩阵 $A$ 的特征多项式在 $K$ 上完全分裂（特别地，当 $K$ 代数闭时对任意 $A$ 成立），则 $A$ 与某个 Jordan 矩阵相似。]

#proof[由广义特征空间分解，向量空间分解为各特征值 $mu$ 的广义特征空间 $V_mu$ 的直和，且 $A-mu I$ 在 $V_mu$ 上幂零。在每个 $V_mu$ 上取 Jordan 基，即一串满足 $(A-mu I)v_(i+1)=v_i$ 的链；把各链按长度排成块并依特征值分组，便得到与 $A$ 相似的 Jordan 矩阵。]

把每个特征值对应的块大小按降序排成表，再对所有特征值取多重集，得到矩阵的 Segre 特征；Segre 特征相同的矩阵构成一个 Jordan 束，它是若干相似轨道的并。在代数闭域上，束中每个矩阵都共轭于替换标准形的特征值后所得的矩阵。

#theorem[唯一性与共轭完备性][设 $K$ 为域，$A,B$ 为特征多项式完全分裂的 $n times n$ 矩阵。则 $A$ 与 $B$ 相似，当且仅当对一切 $mu in K$ 与 $d in bb(N)$ 有
$ op("rank")(A-mu I_n)^d=op("rank")(B-mu I_n)^d $。
等价地，$A$ 与 $B$ 相似当且仅当二者具有相同的 Jordan 块多重集，即存在块指标之间的双射，同时保持块大小与特征值。]

#proof[相似变换保持各平移幂的秩，故条件必要。反之，对 Jordan 矩阵有 $op("rank")(J-mu I)^d=sum_(mu_i=mu)(r_i-op("min")(d,r_i))$（其余块的贡献为 $0$），于是核维数的二阶差分给出大小为 $d+1$ 的块的个数，从而秩相等决定了每个特征值处的块大小多重集；按块重排即得相似。]

由同一判据可知：一个完全分裂的线性变换半单，当且仅当它的全部 Jordan 块大小为 $1$，也当且仅当其极小多项式无重因子；在代数闭域上，$op("SL")(n,K)$ 与 $op("GL")(n,K)$ 的共轭轨道重合。

现在转向实矩阵。给定 $alpha,beta in R$，令
$ R(alpha,beta)=mat(delim: "(", alpha,-beta;beta,alpha) $，
它表示 $alpha+i beta$ 在 $bb(R)^2$ 上的作用；其迹为 $2 alpha$，行列式为 $alpha^2+beta^2$，且乘法遵循复数乘法。相应的大小为 $2s$ 的实 Jordan 块是以 $R(alpha,beta)$ 为对角块、以 $2 times 2$ 单位矩阵为第一上对角块的分块上双对角矩阵。把实 Jordan 块与上 Jordan 块沿对角线排成的矩阵称为实 Jordan 矩阵。

#theorem[实 Jordan 标准形][每个 $n times n$ 实矩阵都与某个实 Jordan 矩阵相似，其中各块大小为正，各共轭对的虚部参数 $beta$ 亦为正。两个这样的实 Jordan 矩阵相似，当且仅当存在块指标之间的双射，同时保持块大小、实特征值与参数 $alpha,beta$。]

#proof[把矩阵复化并在 $bb(C)$ 上取 Jordan 标准形，把属于共轭特征值对 $alpha plus.minus i beta$ 的两串块配对，每对实化给出大小为 $2s$ 的实 Jordan 块。唯一性由复化后的唯一性以及 $beta$ 与 $-beta$ 给出相似矩阵推出，并蕴含复相似向实相似的下降。]

实 Jordan 块的特征多项式为 $((X-alpha)^2+beta^2)^s$，实 Jordan 矩阵的特征多项式是各实块因子 $(X-lambda_i)^(r_i)$ 与各共轭对因子之积。

#remark[中心化子与换位子像][对 $m times n$ 矩阵 $M$，定义位置 $(i,j)$ 的臂长为 $j-i$（$n<=m$）或 $j-i-(n-m)$。则 $N_m M=M N_n$ 当且仅当 $M$ 在臂长相同的位置取相同的值，且臂长为负的位置为零；这类矩阵对加法、数乘、乘法与取负封闭。与分块对角幂零 Jordan 矩阵可交换的矩阵，恰为各子块都是这种矩阵的矩阵。更一般地，矩形算子 $Y mapsto Y J_r(mu)-J_m(lambda)Y$ 在 $lambda!=mu$ 时可逆，在 $lambda=mu$ 时其核由上 Toeplitz 型稀疏矩阵组成；此时最后一行（$r<=m$）或第一列（$m<=r$）上的稀疏子空间是换位子像的直和补，其维数等于中心化子的维数。]

== 全非负矩阵、切换谱半径与实对称分解

#definition[全非负矩阵][设 $R$ 为有序交换环，$iota$ 为有限指标集。$R$ 上的方阵 $A=(a_(i j))_(i,j in iota)$ 称为全非负的，如果对任意等势的行指标集 $I subset iota$ 与列指标集 $J subset iota$，子矩阵 $A[I,J]$ 的行列式均非负。特别地，每个元素与整个行列式都非负。]

系数 $c>=0$ 的相邻初等变换矩阵 $I+c E_(i j)$（$abs(i-j)=1$）全非负；在 $2 times 2$ 的情形，矩阵全非负当且仅当其全部元素与行列式非负。相邻性不可去掉：非相邻的初等变换矩阵一般不是全非负的，$3 times 3$ 的例子中相应子式等于 $-1$。

#theorem[封闭性与对角正性][设 $R$ 为有序交换环。全非负矩阵之积仍全非负，因而全非负矩阵的任意正整数次幂仍全非负。进一步设 $R$ 为严格有序整环，则行列式非零的全非负矩阵的每个对角元严格为正。]

#proof[乘积情形由 Cauchy–Binet 公式给出：$A B$ 的任一子行列式是 $A$ 的子行列式与 $B$ 的子行列式乘积之和。对角正性依赖零行传播：若第 $s_1$ 行在第 $t$ 列及其左侧全为零，而更靠后的第 $s_2$ 行在第 $t$ 列非零，则第 $s_1$ 行恒为零；于是某个对角元为零将迫使行列式为零。]

下面转向切换线性系统。设 $kappa$ 为切换字母表，$cal(S)={S_k}_(k in kappa)$ 为 $bb(R)^iota$ 上的实方阵族。对长度 $l$ 的有限字 $w$ 定义左序乘积 $P_w=S_(w_(l-1)) dots S_(w_0)$，$P_emptyset=I$，它对字的拼接满足乘法分解；对无限切换信号 $sigma$ 令 $Phi_sigma(n)=S_(sigma(n-1)) dots S_(sigma(0))$，则 $Phi_sigma$ 只依赖于信号的前 $n$ 项，并满足上同调恒等式。周期重复的信号是周期点，因而也是回归点。

#definition[联合谱半径与广义谱半径][设 $cal(S)$ 为实方阵族，$r(M)$ 记 $M$ 的实 Perron 根。令
$ M_n=sup_(abs(w)=n)norm(P_w), quad rho_n=sup_(abs(w)=n)r(P_w). $
Rota–Strang 联合谱半径与 Daubechies–Lagarias 广义谱半径分别定义为
$ rho(cal(S))=inf_(n>=1)M_n^(1/n), quad hat(rho)(cal(S))=sup_(n>=1)rho_n^(1/n). $]

序列 $M_n$ 次可乘，故 $M_n^(1/n)$ 收敛到 $rho(cal(S))$，且总有 $hat(rho)(cal(S))<=rho(cal(S))$。若每个模态的诱导算子范数都不超过 $1$，则族一致乘积有界；不可约族（没有真公共不变子空间）在 $rho(cal(S))=1$ 时存在 Barabanov–Elsner 极值范数。公共不变子空间给出块上三角分解，两种谱半径都是两个对角块族谱半径的最大值。周期信号的稳定性由周期矩阵的 Perron 根是否小于一所刻画，而绝对稳定性只需在回归信号上验证。

#theorem[Berger–Wang 公式][对任意有限非空实方阵族，等式 $hat(rho)(cal(S))=rho(cal(S))$ 成立；并且 $cal(S)$ 绝对稳定，即对一切切换信号 $sigma$ 都有 $Phi_sigma(n)->0$，当且仅当 $rho(cal(S))<1$。]

#proof[极值范数与不可约分解把一般信号约化为回归情形，再由乘积的紧性取极限。]

现在把切换乘积放到动力系统的框架中。设 $Omega$ 为第一可数空间，$T:Omega->Omega$ 连续，$A:Omega->M_iota(bb(R))$ 连续，定义矩阵上同调 $A(0,omega)=I$、$A(n+1,omega)=A(T^n omega)A(n,omega)$，它满足加法型上同调恒等式。点 $omega$ 的返回矩阵集由沿子列 $T^(m_k)omega->omega$ 的矩阵极限组成，在一致压缩条件 $norm(A(n,u))_v<=1$ 下它是紧的，而紧半群总含有幂等元。

#theorem[回归分裂与指数二分][设 $v$ 为 $bb(R)^iota$ 上的向量范数，且 $norm(A(n,u))_v<=1$。若 $omega$ 是 $T$ 的回归点，则其返回矩阵集是非空紧矩阵半群，因而含幂等元 $E$，且 $bb(R)^iota$ 按 $E$ 的像与核分解为稳定子空间与中心子空间的直和。若 $omega$ 弱 Birkhoff 回归，则或者存在 $C>0$ 与 $0<gamma<1$ 使 $norm(A(n,omega))_v<=C gamma^n$，或者出现非平凡的回归分裂。]

#proof[返回矩阵集对矩阵乘法封闭，紧性由算子范数球的紧性得到，幂等元由 Ellis–Numakura 定理给出；幂等元的像与核给出不变直和分解。]

共同弱二次 Lyapunov 矩阵给出另一类判据。若存在正定 $P$ 使 $P-S_k^top P S_k$ 对所有模态半正定，则 $cal(S)$ 一致乘积有界且 $hat(rho)(cal(S))<=1$；若这些差都正定，则 $cal(S)$ 绝对稳定。由 $P$ 诱导的二次范数所生成的算子范数等于 $norm(P^(1/2) A P^(-1/2))$，且不小于 $r(A)$；若该算子范数为 $1$ 而取等子空间 $A$-不变，则 $r(A)=1$。Vaidyanathan–Liu 幂严格化表明：若 $P-A^top P A$ 半正定且 $r(A)<1$，则 $P-(A^d)^top P A^d$ 正定，其中 $d$ 为状态维数，指数 $d$ 在每个维数上都是尖锐的。它与周期切换稳定性结合即给出 Dai–Huang–Xiao 猜想，该猜想在 $d>=4$ 时已被归约为谱有限性。

最后考虑实 Jordan 块的对称化。$n$ 阶反转矩阵 $J_n$ 在反对角线上取 $1$，它是对称的，行列式为 $(-1)^(n(n-1)/2)$，迹在 $n$ 为奇数时为 $1$、偶数时为 $0$，实 Sylvester 正惯性指数为 $floor((n+1)/2)$。存在对称的 Hankel 型 Jordan 因子 $H_n(lambda)$，使 $J_n H_n(lambda)$ 恰为特征值 $lambda$ 的上 Jordan 块；对复特征值对应的 $2l$ 阶实块，同样存在对称因子把 $mat(delim: "(", a, -b; b, a)$ 的分块 Jordan 矩阵对称化。

#theorem[实 Jordan 标准形与对称二因子分解][每个实方阵都与一个由实 Jordan 块与实复 Jordan 块组成的分块对角矩阵相似。该标准形的每个块都是两个实对称矩阵之积，左因子可逆；因而每个实方阵都可以写成两个实对称矩阵的乘积。]

#proof[标准形由实特征值与共轭特征值对的分块构造得到。每个块的对称因子由反转矩阵左乘对称 Hankel 因子给出，拼装后左因子仍可逆。]

== 射影直射变换与子空间格

设 $K$、$L$ 为除环，$V$、$W$ 分别为其上的向量空间。记 $bb(P)(K,V)$ 为 $V$ 中一维子空间所成的射影空间；对两点 $p,q in bb(P)(K,V)$，以 $ell(p,q)$ 记它们张成的射影直线，约定 $ell(p,p)={p}$。

#definition[直射变换][设 $T:bb(P)(K,V) -> bb(P)(L,W)$ 为双射。若对任意三点 $p,q,r in bb(P)(K,V)$ 都有
$ r in ell(p,q) <=> T r in ell(T p,T q) $，
则称 $T$ 为直射变换。]

恒等映射是直射变换，直射变换的逆以及两个直射变换的复合仍是直射变换。任何相对于除环同构 $sigma:K -> L$ 的半线性同构 $f:V -> W$ 都在射影空间上诱导一个直射变换；线性同构诱导的射影映射是其特例。

设 $T$ 为直射变换，$A$ 为 $V$ 的子空间，点集 $T(A)=lr(\{T p | p in A\})$ 仍为 $W$ 的子空间，且 $q in T(A)$ 当且仅当 $T^(-1) q in A$。这一对应给出子空间格之间的保序同构。

#proposition[诱导的子空间格同构][每个直射变换 $T:bb(P)(K,V) -> bb(P)(L,W)$ 都诱导保序同构
$ A mapsto T(A) : lr(\{V "的子空间"\}) arrow.l.r.double lr(\{W "的子空间"\}) $，
其逆由 $T^(-1)$ 给出。特别地，$T$ 把点集 $S$ 的射影张成映为 $T(S)$ 的射影张成，并把直线 $ell(p,q)$ 映为 $ell(T p,T q)$。]

#proof[关键是直线被映为直线：$T$ 既保持又反映共线关系，故 $T(ell(p,q))=ell(T p,T q)$。子空间恰为对其中的点封闭于取直线运算的集合，于是 $T(A)$ 是子空间，且包含关系被 $T$ 及其逆保持。]

由此可知，直射变换保持并反映射影无关性、$m$-一般位置、点集的共线性、子空间的有限维性以及有限维子空间的维数，并且保持向量空间秩的基数下界。

在域的情形，直射变换实际上只能来自半线性同构。

#theorem[射影几何基本定理][设 $K$、$L$ 为域，$V$ 为 $K$-向量空间且 $op("rank")_K V>=3$。则任意直射变换 $T:bb(P)(K,V) -> bb(P)(L,W)$ 都由半线性同构诱导：存在域同构 $sigma:K -> L$ 与 $sigma$-半线性同构 $f:V -> W$，使 $T$ 与 $f$ 在射影空间上诱导的映射逐点相同。]

#proof[取 Artin–Faure 的无坐标构造。先在 $bb(P)(K,V)$ 中固定一个射影标架，并把它在 $T$ 下的像对应的一组向量取作 $W$ 中的标架。再利用直线在 $T$ 下被保持这一事实，把任意点的坐标逐个由共线关系读出；秩至少为 $3$ 保证了有足够多的非共线点，用以验证由交比读出的标量对应 $sigma$ 是域同构，且所得映射 $f$ 对加法与数乘是 $sigma$-半线性的。按此构造，$f$ 在射影空间上逐点与 $T$ 一致。]

半线性同构与其诱导的射影映射之间只有标量倍与域自同构的差别。

#theorem[标量刚性][设 $K$、$L$ 为域，$op("rank")_K V>=2$。若半线性同构 $f_1,f_2:V -> W$（分别相对于域同构 $sigma_1,sigma_2$）诱导同一个射影映射，则 $sigma_1=sigma_2$，并且存在唯一的非零标量 $u in L$ 使 $f_2=u f_1$。若固定 $sigma_1=sigma_2=sigma$，则这一结论不需任何秩的假设。]

#proof[两映射诱导同一射影映射，说明对每个非零 $v$ 有 $f_2 v=u_v f_1 v$。取两个线性无关的向量并展开 $f_2(v_1+v_2)$，即可看出比例因子与 $v$ 无关；秩至少为 $2$ 时，同样的计算作用于另一组向量给出 $sigma_1=sigma_2$。唯一性由 $f_1$ 的满性得到。]

最后说明定理中维数条件的尖锐性。若 $op("rank")_K V<=2$，则过两个不同点的直线就是整个射影空间，因而任意双射都是直射变换。

#example[二维的反例][在 $bb(Q)^2$ 的射影空间上交换 $[1:0]$ 与 $[0:1]$ 而固定其余点，得到一个直射变换，它不由任何半线性同构诱导，故基本定理中 $op("rank")_K V>=3$ 不能减弱。另一方面，在 $bb(Q)^3$ 上由错切 $(x_0,x_1,x_2) mapsto (x_0+x_1,x_1,x_2)$ 诱导的射影映射是非恒等的直射变换，且相应于恒等域自同构，说明基本定理并非空真。]

== 半张量积与半双线性型

设 $R$ 为半环，$n_0, dots, n_(d-1)$ 为正整数。一个 $d$ 阶张量可看作函数 $cal(A) : product_s [n_s] -> R$。行主序（字典序）编码把多重指标 $i$ 映为 $sum_s i_s product_(t>s) n_t$。它给出张量空间与 $bb(R)^N$（$N = product_s n_s$）之间的线性同构，并诱导出逐行堆叠、逐列堆叠以及按模二分的一般矩阵化。逐列堆叠等于转置的逐行堆叠，插入长度为 $1$ 的哑模不改变编码，二分展开在模置换下由相应的 Kronecker 置换矩阵相联系。

#definition[左半张量积][设 $A in M_(m, n)(R)$，$B in M_(p, q)(R)$，$t = op("lcm")(n, p)$。定义 $A op("⋉") B = (A times.o I_(t/n))(B times.o I_(t/p))$，其中 $times.o$ 为 Kronecker 积，$I_k$ 为 $k$ 阶单位矩阵。]

#theorem[混合乘积恒等式][在任意半环上有
$ (A times.o I_k)(B times.o C) = (A B) times.o C, quad (A times.o B)(I_n times.o C) = A times.o (B C) $。
相应地，以全 $1$ 向量把向量扩充到公共维数所定义的半张量作用 $A op("⋉_v") x$ 满足 $(A op("⋉") B) op("⋉_v") x = A op("⋉_v") (B op("⋉_v") x)$。]

#proof[两条恒等式由 Kronecker 积对单位矩阵逐项验证得到。向量情形先把 $A op("⋉") B$ 展开为两个扩充矩阵的乘积，再用矩阵乘法的结合律。]

维数相同时，半张量积退化为通常的矩阵乘法与内积。把所有 $bb(R)^m$（$m >= 1$）并起来，赋予归一化的半张量内积，便得到一个跨维数的伪度量空间：同时用全 $1$ 向量扩充不改变内积，但存在维数不同的两个向量距离为零。

若 $V in bb(R)^N$ 可写成 $x_0 times.o dots.c times.o x_(d-1)$，则称它是 Kronecker 可分解的。在域上，非零可分解向量的分解在相差各因子同时乘以标量的意义下唯一，在交换整环上则由交比唯一确定。对非零向量取其首个非零分量的指标与相应的值，可以定义提取各模轴向纤维的投影算子；由头指标解码出的各模指标恰是各因子的头指标，头值是各因子头值之积。Kronecker 秩是表示为可分解项之和的最小项数，矩阵形式的 Kronecker 分解经一个洗牌置换化为向量形式。

#theorem[最佳秩一逼近与交替最小二乘][实 Segre 锥是闭集，故任意实张量在 Frobenius 范数下都有最佳秩一逼近。逐模更新的交替最小二乘每一步都不增大平方残差，循环扫描的平方残差单调收敛到某个 $L >= 0$，相继两步的秩一张量之差趋于零。对残差反复作贪心秩一消去，残差范数趋于零，并在任意给定的正误差下有限步终止。]

#proof[闭性保证连续目标函数在该锥上达到下确界。单模更新是在一条直线上的二次极小化，其下降量恰为秩一步差的平方范数，累加即得扫描的单调性与望远镜式下降。贪心消去时每一步的残差都与所取的秩一项正交，故残差的平方范数按几何级数衰减。]

#definition[ε-Hermitian 型][设 $sigma : R -> R$ 为环自同态，$B : M times M -> R$ 对第一变元 $sigma$-半线性、对第二变元线性。若存在 $epsilon in R$，使 $sigma(B(x, y)) = epsilon B(y, x)$ 对一切 $x, y$ 成立，则称 $B$ 是 $epsilon$-Hermitian 的；$epsilon = 1$ 的情形即 $sigma$-对称。]

当 $sigma$ 为对合时，$B$ 是 $epsilon$-Hermitian 的当且仅当它在任一基下的 Gram 矩阵 $G$ 满足 $sigma(G) = epsilon G^T$。把 $B$ 换成 $u B$（$u$ 为单位），新的参数是 $sigma(u) u^(-1) epsilon$；整环上非零型的参数必满足 $sigma(epsilon) epsilon = 1$。

#theorem[特征自由的极化与正交对角化][设 $R$ 为整环且 $sigma$ 不是恒等自同态。则两个 $sigma$-半线性型相等当且仅当它们在对角线上取值相同，并且非零型必有 $x$ 使 $B(x, x) != 0$；这些结论不依赖特征。特别地，任意域（可含特征 $2$）上的 $sigma$-对称型都能正交对角化。条件在特征 $2$ 中是必要的：$bb(F)_2$ 上的双曲型 $B(x, y) = x_0 y_1 + x_1 y_0$ 对称且非退化，却没有两两正交的基。]

#proof[极化恒等式由展开 $B(x+y, x+y)$ 并利用 $sigma$ 非恒等消去交叉项得到。正交对角化对维数归纳：取满足 $B(x, x) != 0$ 的 $x$，由 $R x$ 与其正交补的直和分解，再对补空间递归。]

半正定半线性型满足 $norm(B(x, y))^2 <= op("Re") B(x, x) op("Re") B(y, y)$，且 $B(x, x) = 0$ 当且仅当 $x$ 属于 $B$ 的核，等价地属于左根。非退化与正定在 $bb(R)$ 或 $bb(C)$ 上等价，正定型诱导的半范数 $x mapsto sqrt(op("Re") B(x, x))$ 分离点。有限维复空间上的 Hermitian 型有唯一确定的符号 $(r, s, t)$，限制到子空间所得的符号 $(a, b, c)$ 满足 $a <= r$、$b <= s$ 以及 $c <= op("min")(r-a, s-b) + t$。在带对合 $sigma$ 且 $sigma$ 非恒等的任意域上，Hermitian 型的 Witt 扩张定理成立：保型的单射可扩张为等距同构，等长的非零向量彼此共轭。有限域上 $sigma$-Hermitian 矩阵的二次型纤维计数只依赖秩：当 $n >= 1$ 且秩为 $k$ 时零纤维的大小是 $q^(2n-k-1)(q^k + (-1)^k (q-1))$，非零纤维的大小是 $q^(2n-k-1)(q^k - (-1)^k)$，其中 $q$ 为 $sigma$ 的不动域的大小。

最后，在正交模空间（带各向异性 Hermitian 型的除环右模，其闭子空间构成完备正交模格）中，格论方面有：完备、不可分解、原子且具覆盖性质、高度至少为 $4$ 的正交模格可实现为某个除环上的射影几何。若这样的空间含有无穷多个两两正交、等长的非零向量，则其除环只能是 $bb(R)$、$bb(C)$ 或实四元数代数，而空间本身同构于相应的平方可和序列空间。
#context metadata(counter(page).get().first()) <pages>
