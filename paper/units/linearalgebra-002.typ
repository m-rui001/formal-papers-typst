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
