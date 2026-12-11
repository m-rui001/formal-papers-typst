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
