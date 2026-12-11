== 线性递推的结构、闭式与零点

#definition[常系数线性递推][
设 $R$ 为交换环。$d$ 阶递推 $E$ 由系数 $c_0, dots, c_(d-1) in R$ 给出：
$ u(n+d)=sum_(i=0)^(d-1)c_i u(n+i). $
其特征多项式为 $chi_E(X)=X^d-sum_(i=0)^(d-1)c_i X^i$。记前移算子 $S$ 满足 $(S u)(n)=u(n+1)$。满足某个此类递推的序列称为 C-有限序列。
]

伴随自同构 $T_E$ 是初值窗口的前移。记 $U_u(X)=sum_(n>=0)u(n)X^n$，并置 $Q_E(X)=1-sum_(i=0)^(d-1)c_i X^(d-i)$。对非自治关系 $U(n+k)=Theta(n) U(n)+Lambda(n)$，沿余数类 $j$ 展开 $s$ 步得
$ A_(j,s)=u(j) product_(t=0)^(s-1)Theta(k t+j)+sum_(l=0)^(s-1)Lambda(k l+j) product_(t=l+1)^(s-1)Theta(k t+j). $
当 $k>0$ 时，此式刻画全部解；常系数情形化为 $u(j) theta^s+lambda sum_(l=0)^(s-1)theta^l$，交替耦合的 $m$ 步系统可解耦为 $2m$ 步递推。在 $bb(N)$ 上，周期对差和最大公因数封闭，故有正周期的函数有唯一最小正周期，且它整除每个周期。

对双侧序列，令 $(L f)(n)=sum_(k=0)^d gamma_k(n)f(n-k)$。若 $gamma_0,gamma_d$ 处处非零，则任意连续 $d$ 个初值唯一确定双侧解，齐次解空间维数为 $d$。对 $d$ 个序列 $F_j$，以窗口矩阵 $(F_j(m+i))_(i,j)$ 的行列式定义 $C(F;m)$。

#lemma[Casoratian 演化][
若 $F_0,dots,F_(d-1)$ 是 $L f=0$ 的解且 $d>=1$，则
$ gamma_0(m+d)C(F;m+1)=(-1)^d gamma_d(m+d)C(F;m). $
在域上的非退化方程中，$C(F;m)!=0$ 当且仅当这些解线性无关。
]
#proof[将行列式按最后一行展开并代入递推式；非零判据来自初值窗口给出的线性同构。]

#theorem[代数结构与有理性][
解空间对前移不变且有限生成；$T_E$ 及其矩阵的特征多项式均为 $chi_E$，且 $op("det")(T_E)=(-1)^d chi_E(0)$，故 $T_E$ 可逆当且仅当 $chi_E(0)$ 为可逆元。若 $chi_E divides chi_F$，则 $E$ 的解也是 $F$ 的解。序列 $u$ 为 C-有限，当且仅当存在 $P,Q in R[X]$ 使 $Q(X)U_u(X)=P(X)$ 且 $Q(0)$ 可逆。C-有限序列对线性组合、逐项乘积、Cauchy 卷积、部分和及算术子序列封闭，并包含所有周期序列。域上，前移零化理想由归一化多项式 $mu_u$ 生成；$u$ 满足 $E$ 当且仅当 $mu_u divides chi_E$，最小递推的阶等于全部前移所张成空间的维数。除去零根瞬态后，还可选取正模数，使各余数类子序列满足同一个非退化递推。
]
#proof[初值窗口给出有限生成和伴随矩阵，Cayley–Hamilton 定理控制迭代及抽取；比较系数得到有理性。闭包由特征多项式乘积和生成函数运算推出，最小性则来自主理想结构。]

#theorem[指数多项式闭式][
设 $K$ 为特征零域，$chi_E$ 在 $K$ 上分裂。以 $m_0$ 记零根重数，以 $cal(R)_E$ 记非零根集合，以 $m_E(theta)$ 记根重数。则 $u$ 满足 $E$，当且仅当存在多项式 $P_theta$ 使 $op("deg")P_theta<m_E(theta)$，且对所有 $n>=m_0$，
$ u(n)=sum_(theta in cal(R)_E)P_theta(n)theta^n. $
]
#proof[在代数闭包中先用移位消去零根，再对移位算子作部分分式分解。]

根互异时，系数由 Vandermonde 矩阵唯一恢复。若 $chi_E(X)=product_(i=1)^d(X-alpha_i)$，则初值为 $0,dots,0,1$ 的基本解满足 Kalman 公式
$ v(n)=sum_(i=1)^d alpha_i^n/chi_E'(alpha_i). $
对非自治三项递推 $x(n+1)=b_n x(n)+a_n x(n-1)$，若最终有 $2norm(a_n)+2<=norm(b_n)$，则每个解或指数增长，或单调衰减；衰减分支至少按 $2^(-k)$ 衰减。若各 $a_n$ 均非零，两个线性无关解不能同时属于该分支。

称 $bb(N)$ 的子集为 Skolem 零集，如果它是有限集与有限多个正公差算术级数的并。

#theorem[Skolem–Mahler–Lech 定理][
特征零域上的每个 C-有限序列，其零点集都是 Skolem 零集。并且存在 $M>0$ 和 $N_0$，使每个模 $M$ 的余数类在 $N_0$ 之后要么全为零点，要么全非零点。
]
#proof[先在代数闭包中把序列写成指数多项式。Cassels 的 $p$ 进嵌入把有关有限生成域送入 $bb(Q)_p$，使非零根成为单位；按适当模数分拆后，每个切片由半径 $1$ 的受限幂级数插值。Strassmann 定理遂给出“有限零点或恒为零”的二分。]

特征零条件不可删：在 $bb(F)_2(X)$ 上，$u(n)=(X+1)^n+X^n+1$ 的零点集为 $lr(\{2^k | k in bb(N)\})$，不是 Skolem 零集。

称根 $alpha$ 为唯一单主导根，若它是单根且其余复根的模都严格小于 $abs(alpha)$。有理多项式的这种根必为实数。

#theorem[主导根渐近][
设 $u : bb(N) -> bb(Q)$ 的最小特征多项式有非零唯一单主导根 $alpha$，其余根的最大模为 $rho$。则
$ c=lim_(n->infinity)u(n)/alpha^n $
存在且非零；对每个 $q>rho/abs(alpha)$，存在 $C>0$，使所有 $n$ 均满足
$ abs(u(n)-c alpha^n)<=C(q abs(alpha))^n. $
此外，$u(n)$ 最终与 $c alpha^n$ 同号，并且对所有 $k$，$u(m+k)/(alpha^k u(m))$ 随 $m$ 一致趋于 $1$。
]
#proof[闭式中的唯一最大模项给出极限和误差界；最小多项式保证主导项系数不为零。]

对 $m>=2$ 及非增正系数 $a_0>=dots>=a_(m-1)>0$，定义
$ f_a(X)=X^m-sum_(j=0)^(m-1)a_j X^(m-1-j). $

#theorem[Wu–Zhang 根定位][
若 $sum_(j=0)^(m-1)a_j>1$，则 $f_a$ 有唯一正根 $alpha$，且 $op("max")(1,a_0)<alpha<a_0+1$；$alpha$ 为单根，其余复根均满足 $abs(z)<1$。若系数为整数且均至少为 $1$，则 $alpha$ 是 Pisot 数。
]
#proof[正根的存在唯一及区间由系数单调性和 $(X-1)f_a$ 的伸缩恒等式得到。对 $abs(z)=R$、$1<R<alpha$ 的圆周作 Rouché 比较并排除单位圆，再作重数分析即得其余结论。]

令 $U_0=0,U_1=1,V_0=2,V_1=p$，并令
$ U_(n+2)=p U_(n+1)-q U_n, quad V_(n+2)=p V_(n+1)-q V_n. $
这些 Lucas 序列满足 Cassini–Simson 恒等式、判别式恒等式、加法公式及倍数整除性，Girard–Waring 公式把 $V_k$ 表成 $p,q$ 的显式多项式。Horadam 序列 $W_0=a,W_1=b,W_(n+2)=s W_(n+1)+t W_n$ 按判别式 $s^2+4t$ 分为双曲、抛物和椭圆三种闭式；系数按奇偶交替的双周期 Fibonacci 序列可约化为 Horadam 序列。域上 $q!=0$ 时，Lucas 序列可延拓到全体整数指标，并保留 Binet 公式和加法律。金属序列 $U_n(k,-1),V_n(k,-1)$ 在 $k>=1$ 时给出方程 $Y^2-(k^2+4)X^2=±4$ 的全部整数解。特征多项式为 $X^4-eta X^3+zeta X^2-eta X+1$ 的对称四阶递推可分解为两个倒数二次因子；特征多项式为 $X^n-sum_(i=0)^(n-1)X^i$ 的 $n$-bonacci 序列则有唯一主导根及 Du–Dresden 最近整数公式，相应多阶 Fibonacci 矩阵的行列式为 $±1$。
