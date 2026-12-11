== Witt 型李代数与张量场模的分类

#definition[Witt 代数的基本模型][
设 $K$ 为交换环，$n$ 为自然数，令
$ A=K[t_1,t_1^(-1),dots,t_n,t_n^(-1)] $。
称 $cal(W)_n=op("Der")_K(A)$ 为环面 Witt 代数。记 $t^r=product_(i=1)^n t_i^(r_i)$，$partial_i=frac(partial,partial t_i)$。对 $u in K^n$、$r in bb(Z)^n$，定义
$ D(u,r)=t^r sum_(i=1)^n u_i t_i partial_i $，
并记 $D^i(r)=D(e_i,r)$。令 $op("ev")_1:A arrow.r K$ 为在 $(1,dots,1)$ 处的取值，$frak(m)=op("ker")(op("ev")_1)$。

对有限指标集 $sigma$，令 $P=R[t_i | i in sigma]$，$O=R[[t_i | i in sigma]]$；$op("Der")_R(P)$ 与 $op("Der")_R(O)$ 分别称为多项式 Witt 代数和形式 Witt 代数。若各 $D(t_i)$ 中出现的单项式总次数均为 $k+1$，称 $D$ 属于齐次分量 $frak(g)_k$；若各 $D(t_i)$ 中次数小于 $j+1$ 的项均消失，称形式导子 $D$ 属于阶滤过 $cal(L)_j$。

设 $R$ 为交换环，$G$ 为交换群。对映射 $f:G arrow.r R$，在群代数 $R[G]$ 的基 $e_a$ 上定义
$ [e_a,e_b]=(f(b)-f(a))e_(a+b) $。
再设 $M$ 为 $R$-模，$p:G arrow.r op("Hom")_R(M,R)$ 为加法同态，记 $chevron.l v,a chevron.r=p(a)(v)$。在 $R[G] times.o_R M$ 上定义
$ [e_a times.o v,e_b times.o w]=e_(a+b) times.o (chevron.l v,b chevron.r w-chevron.l w,a chevron.r v) $。
二者分别称为 Witt 型代数和广义 Witt 代数；若 $p(a)=0 <=> a=0$，则称配对在 $G$ 上非退化。
]

#proposition[结构、滤过与 Jacobi 判据][
在环面模型中，$D^i(r)$ 构成 $cal(W)_n$ 的 $K$-基，而由 $D^i(0)$ 张成的 $frak(h)$ 是交换 Cartan 子代数。理想 $frak(m)$ 由 $t_i-1$ 生成，$K$ 为域时它是极大理想。对正整数 $k,l$，
$ [frak(m)^k cal(W)_n,frak(m)^l cal(W)_n] subset.eq frak(m)^(k+l-1)cal(W)_n $，
且
$ frak(m)cal(W)_n/frak(m)^2cal(W)_n tilde.eq op("gl")_n(K) $。
在特征零域上，$cal(W)_n$ 是完美李代数，并有
$ frak(m)^2cal(W)_n subset.eq [frak(m)cal(W)_n,frak(m)cal(W)_n] $。

在多项式模型中，每个导子唯一写成
$ D=sum_(i in sigma)D(t_i)partial_i $，
而 $t^alpha partial_i$ 构成基。齐次分量给出整数分次，且 $frak(g)_k=0$ 当 $k<-1$；此外 $frak(g)_0 tilde.eq op("gl")_sigma(R)$，平移子代数 $frak(g)_(-1)$ 与 $frak(g)_(>=0)$ 互补。Euler 导子 $omega=sum_(i in sigma)t_i partial_i$ 在 $frak(g)_k$ 上按标量 $k$ 作用。特征零域上多项式 Witt 代数是完美的，其一维模均平凡；$frak(g)_(>=0)$ 的导理想与直线 $R omega$ 互补。

多项式 Witt 代数自然嵌入形式 Witt 代数。阶滤过满足 $cal(L)_(-1)=op("Der")_R(O)$ 及
$ [cal(L)_i,cal(L)_j] subset.eq cal(L)_(i+j) $；
截取次数不超过 $N$ 的齐次分量后，所得多项式导子与原导子之差属于 $cal(L)_(N+1)$，齐次分量上的括号由有限卷积公式给出。

若 $f(0)=0$，Witt 型括号满足 Jacobi 恒等式，当且仅当
$ (f(a+b)-f(a)-f(b))(f(a)-f(b))=0 $
对所有 $a,b in G$ 成立；特别地，加法映射总给出李代数。广义 Witt 括号总满足 Jacobi 恒等式。在特征零域上，若 $M$ 的秩为一、$G$ 非平凡且配对非退化，则广义 Witt 代数同构于某个 Witt 型代数，其参数是像无限的注入加法映射。
]

多项式模型还给出两类自然表示。由乘法算子 $X_i$ 与导子 $D_i$ 生成的 Weyl 代数模去由 $X_i$ 生成的左理想后，所得余多项式模线性同构于 $P$；各 $D_i$ 的作用为单射，在特征零域上该模是简单模。给定 Weyl 模 $Q$ 与 $op("gl")_sigma(R)$-模 $M$，张量积 $Q times.o_R M$ 带有 Shen–Larsson 作用，例如
$ (t_a partial_b)(q times.o m)=(X_a D_b q) times.o m+q times.o(E_(a b)m) $。
该构造对 $M$ 具有函子性；当 $2$ 可逆时，二次 $op("gl")$ 算子恒等式还给出相应子模的 Weyl 封闭性。

称李代数是还原的，如果其根理想等于中心。

#lemma[不可约表示的还原性][
设 $K$ 为特征零代数闭域。有限维还原李代数是其中心与导理想的直和，且导理想半单。若 $L<=op("End")_K(V)$ 在有限维空间 $V$ 上不可约地作用，则 $L$ 还原，中心元均为数量算子，因而中心至多一维。若不要求 $L$ 有限维，而只要求它在有限维空间上不可约，则导理想以及包含导理想的子代数仍不可约；可解理想按数量作用，若它还包含于导理想，则其作用为零。最后，在任意特征的代数闭域上，一维李代数的不可约模自动是一维的。
]

#definition[半直积与 Larsson 张量场模][
把 $A$ 视为交换李代数，以 $cal(W)_n$ 在 $A$ 上的导子作用构造半直积，记为 $cal(S)_n$。元素 $t^0$ 是中心的，$H=K t^0+frak(h)$ 是交换 Cartan 子代数。对 $alpha in K^n$，定义权泛函
$ eta_alpha(c t^0+D(u,0))=c+sum_(i=1)^n u_i alpha_i $。
若一个 $cal(S)_n$-模中 $A$ 的李作用等于其结合模作用，则称该模与结合作用相容；若模是其 Cartan 权空间的直和，则称其为权模。

给定 $op("gl")_n(K)$-模 $M$ 与 $alpha in K^n$，令 $cal(F)^alpha(M)=M times.o_K A$。记 $E_(j i)$ 为矩阵单位，其作用由
$ t^r(v times.o t^m)=v times.o t^(m+r) $
及
$ D(u,r)(v times.o t^m)=sum_(i=1)^n u_i(m_i+alpha_i)(v times.o t^(m+r))+sum_(i=1)^n sum_(j=1)^n u_i r_j(E_(j i)v) times.o t^(m+r) $
确定。
]

由上述公式，$cal(F)^alpha(M)$ 的每个 $bb(Z)^n$-平移权空间均线性同构于 $M$；若 $K$ 是特征零域且 $M$ 不可约，则 $cal(F)^alpha(M)$ 是不可约的 $cal(S)_n$-模。一般地，$t^r$ 将权为 $eta_alpha$ 的向量映到权为 $eta_(alpha+r)$ 的向量，故各平移权空间维数相同。

对相容模 $V$，令
$ frak(m)V=op("span")_K lr(\{(t^r-1)v | r in bb(Z)^n, v in V\}) $。
若 $V$ 分解为平移权空间的内部直和，则商映射给出
$ V_(eta_alpha) tilde.eq V/frak(m)V $；
当 $V$ 不可约时，该商是不可约的 $frak(m)cal(W)_n$-模。特征零域上，每个有限维 $frak(m)cal(W)_n$-模都被某个 $frak(m)^(k_0+1)cal(W)_n$ 消去；在代数闭域上，$frak(m)^2cal(W)_n$ 消去每个有限维不可约模。一元情形中，令 $d_m=t^(m+1)partial_t$，则 $I(r)=(t^r-1)d_0$ 张成增广子代数，并满足
$ [I(r),I(s)]=(s-r)I(r+s)+r I(r)-s I(s) $；
有限阶消去由 $x_0=(t-1)d_(-1)$ 与 $y_k=(t-1)^(k+1)d_(-1)$ 的多项式交织关系得到。

#theorem[不可约权模的分类][
设 $K$ 为特征零代数闭域，$V$ 是与结合作用相容的不可约 $cal(S)_n$-权模，至少有一个非零 Cartan 权空间，且所有权空间均有限维。则存在 $alpha in K^n$ 以及唯一的占优整权 $mu in K^n$，使得
$ V tilde.eq cal(F)^alpha(L(mu)) $，
其中 $L(mu)$ 是最高权为 $mu$ 的不可约 $op("gl")_n(K)$-模。
]

#proof[
取一个非零权空间并记其权为 $eta_alpha$；权空间平移给出关于 $bb(Z)^n$ 的内部直和分解，而 $V/frak(m)V$ 同构于有限维空间 $V_(eta_alpha)$，并作为 $frak(m)cal(W)_n$-模不可约。有限阶消去于是给出 $frak(m)^2cal(W)_n$ 对该商的零作用，故其作用经由商代数 $op("gl")_n(K)$ 分解，并得到一个有限维不可约 $op("gl")_n(K)$-模，即可写成 $L(mu)$。以 $L(mu) times.o t^m$ 为各平移权空间构造 $cal(F)^alpha(L(mu)) arrow.r V$；不可约性给出满射，而各权空间维数相同给出单射。最后，任意两个张量场模之间的同构在增广商上诱导 $op("gl")_n(K)$-模同构，因而最高权 $mu$ 唯一。
]

#example[移位微分模][
设 $K$ 为域，$cal(W)$ 为以 $L_i$ 为基的无中心 Witt 代数。对 $lambda!=0$、$alpha in K$，在 $K[X]$ 上令
$ -L_i f=lambda^i(X-i alpha)f(X-i) $，
得到移位微分模 $Omega(lambda,alpha)$。其 Cartan 子代数为 $K L_0$，而 $-L_0$ 按 $X$ 乘法作用，故该模在包络代数 $U(K L_0)$ 上自由且秩为一；当 $alpha=0$ 时，$X K[X]$ 是其非零真子模。
]
