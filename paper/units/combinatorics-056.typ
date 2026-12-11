== 分拆、棋盘与 Fel 多项式的枚举理论

设 $A$ 为交换半环。

#definition[高斯 $q$-二项式系数][ 对 $n in bb(N)$ 与 $k in bb(Z)$，$binom(n,k)_q in A$ 在 $k<0$ 时取零，其余由 $binom(0,0)_q=1$ 及递推
$ binom(n+1,k)_q = q^(max(k,0)) binom(n,k)_q + binom(n,k-1)_q $
确定；对偶递推同样成立，且 $binom(n,n-k)_q=binom(n,k)_q$。把 $q$ 换成未定元 $X$ 得通用多项式 $binom(n,k)_X in bb(Z)[X]$，其系数非负，形式次数为 $k(n-k)$，关于该次数回文。 ]

它有直接的组合解释：设 $cal(W)_(n,k)$ 为恰含 $k$ 个零的 $n$ 位二进制字，$op("inv")(w)$ 为其逆序数，则 $sum_(w in cal(W)_(n,k)) q^(op("inv")(w))=binom(n,k)_q$；$[X^j]binom(n,k)_X$ 也等于满足 $sum_(x in S)x-binom(k,2)=j$ 的 $k$ 元子集 $S subset.eq lr(\{0,dots,n-1\})$ 的个数。此外有 $q$-Chu–Vandermonde 卷积
$ binom(m+n,r)_q = sum_(j=0)^r binom(m,r-j)_q binom(n,j)_q q^(j(m+j-r)) $
及其变体，对角特例给出 $binom(b+c,b)_q=sum_(k=0)^b binom(b,k)_q binom(c,k)_q q^(k^2)$。

#theorem[Sylvester 单峰性][ 对 $k<=n$，系数序列 $j mapsto [X^j]binom(n,k)_X$ 在 $0<=j<=k(n-k)$ 上单峰，$floor(k(n-k)/2)$ 是它的一个峰；更精确地，它是形式次数 $k(n-k)$ 处的 Lefschetz 多项式。$q$-多项式系数的情形同样成立。 ]

#proof[ 在 $k$ 元子集所张成的有理向量空间上按移位权和分解为权空间 $V_j$，并赋予 Proctor 的 $frak("sl")_2(bb(Q))$ 表示，其升算子把权提高 $1$。由 $[X,Y]=H$ 与 $[H,X]=2X$，中点以下的升算子 $V_j -> V_(j+1)$ 为单射，故低半部系数不减，回文性给出高半部。 ]

高斯多项式还有若干正性猜想（Bergeron、Zanello 与 Amdeberhan–Callan 的版本），其最小非平凡情形已被验证，且假设不可减弱。

棋盘是 $bb(N) times bb(N)$ 的有限子集，第一坐标为列，第二坐标为行；列高为 $b=(b_0,dots,b_(m-1))$ 的列棋盘在第 $i$ 列取前 $b_i$ 行。棋盘上的车放置要求棋子两两不同行且不同列，只要求不同列时称为列放置。一个车放置抵消它所在的格、同列上方与同行左方的格，未被抵消的格数为其权。由此定义 $q$-列数 $f_(k;q)(B)=sum_phi q^(op("wt")(phi))$ 与 Garsia–Remmel 的 $q$-车数 $r_(k;q)(B)$，取 $q=1$ 得列数 $f_k(B)$ 与车数 $r_k(B)$。

#theorem[列扩张递推][ 设列高列表 $b$ 的每一项均不超过 $h$，在 $b$ 之后添入高为 $h$ 的一列，记所得列表为 $b'$，并令 $lr([m])_q=1+q+dots+q^(m-1)$。则
$ f_(k+1;q)(b')=q^h f_(k+1;q)(b)+lr([h])_q f_(k;q)(b), quad r_(k+1;q)(b')=q^(h-k-1) r_(k+1;q)(b)+lr([h-k])_q r_(k;q)(b). $
取 $q=1$ 得 $f_(k+1)(b')=f_(k+1)(b)+h f_k(b)$ 与 $r_(k+1)(b')=r_(k+1)(b)+(h-k)r_k(b)$。 ]

列数与车数只依赖各列的格数，故两个列数相同的右对齐棋盘相差一个行置换，从而车等价。阶梯列高 $0,1,dots,n-1$ 的列数给出第一类无符号 Stirling 数，即 $f_(n-k)=c(n,k)$；加倍阶梯 $0,2,dots,2(n-1)$ 的车数给出无符号 Lah 数 $L(n,k)$。

偏序集称为 $(2+2)$-自由的，如果它不含两个互不相交的二元链之并。这等价于严格下闭集 $D(x)=lr(\{y | y<x\})$ 按包含关系全序。有限偏序集的量级是不同严格下闭集的个数，$x$ 的层 $lambda(x)$ 是严格包含于 $D(x)$ 的不同严格下闭集的个数。

#theorem[区间序的层刻画][ 有限偏序集是区间序，当且仅当它是 $(2+2)$-自由的；区间序指存在线性序 $L$ 及闭区间 $lr([a(x),b(x)])$，使 $x<y <=> b(x)<a(y)$。对有限 $(2+2)$-自由偏序集，严格下闭集与严格上闭集个数相同，并且存在上层 $mu(x)$，使 $x<y <=> mu(x)<lambda(y)$，故其 Fishburn 矩阵是上三角的。 ]

#proof[ 区间表示显然排除 $2+2$；反之，下闭集的全序给出以 $D(x)$ 为左端点、严格上闭集为右端点的区间表示。层的刻画则由 $x<y$ 时 $D(x)$ 严格含于 $D(y)$ 且严格上闭集反向严格包含得到。 ]

有限 $(2+2)$-自由偏序集中满足 $lambda(x)+mu(x)+1<=m$ 的元素个数称为既约大小 $s(P)$（$m$ 为量级），它是同构不变量。自对偶时 $abs(P)$ 加反对角元素个数等于 $2s(P)$，故 $abs(P)<=2s(P)$，既约大小为 $n$ 的自对偶区间序可由大小不超过 $2n$ 者代表。

设 $R$ 为交换 $bb(Q)$-代数。分指数级数 $E(X)=(exp X-1)/X=sum_(n>=0) X^n/(n+1)!$ 与伯努利级数互逆，其形式对数为 $sum_(n>=1) frac(B_n^+, n n!) X^n$。对有限组 $x=(x_i)_(i in I)$，Fel 生成级数是 $product_(i in I)E(x_i X)$，其 $X^n$ 系数的 $n!$ 倍记作 $T_n(x)$。

#theorem[Fel 子集和恒等式][ 对交换环上的有限组 $x=(x_i)_(i in I)$，令
$ S_n(x)=sum_(emptyset != s subset.eq I)(-1)^(abs(s)-1) lr(( sum_(i in s) x_i ))^n . $
则 $S_n(x)=0$ 对 $1<=n<abs(I)$ 成立，而对 $p>0$ 有
$ S_(abs(I)+p)(x)=(-1)^(abs(I)+1) frac((abs(I)+p)!, p!) lr(( product_(i in I) x_i )) T_p(x) . $
]

以独立变元 $sigma_1,sigma_2,dots$ 替换幂和，由 $exp(sum_(k>=1) frac(B_k^+, k k!) sigma_k X^k)$ 的系数得到普遍 Fel 多项式 $T_n(sigma)$，它是权为 $n$ 的加权齐次多项式，只含 $sigma_1$ 与下标不超过 $n$ 的偶数变元；代入 $sigma_k=sum_(i in I)x_i^k$ 即回到 $T_n(x)$。它们满足微分递推
$ T_(n+1)(sigma)=sum_(m=0)^n binom(n,m) frac(B_(m+1)^+, m+1) sigma_(m+1) T_(n-m)(sigma) $
及其对数导数形式；奇数指标的 $T_(2n+1)$ 由 Euler 锯齿数与偶数指标的 $T$ 展开，Bernoulli 哑元波多项式等于符号翻转后的 $T_n$。Ramanujan 形式 $q$-级数 $U_(2n)(q)=J(q)^(-1)sum_(k>=0)(-1)^k(2k+1)^(2n+1)q^(k(k+1)/2)$，其中 $J(q)=product_(j>=1)(1-q^j)^3$，来自多项式化身 $cal(U)_(2k) in bb(Q)[E_2,E_4,dots,E_(2k)]$：代入 Eisenstein 级数得 $U_(2k)(q)$，代入 $E_(2m)=sigma_(2m)$ 与 $theta=sigma_1$ 则得 $T_n$。

置换 $pi$ 的循环类长度即其最小周期，各循环长度之和为 $abs(Y)$。在笛卡尔平方 $pi times pi$ 中，每个循环落在唯一的面板 $C_1 times C_2$ 内，长度为 $"lcm"(abs(C_1),abs(C_2))$，该面板恰分解为 $"gcd"(abs(C_1),abs(C_2))$ 个循环；故长度为 $d$ 的倍数的循环数为 $beta_d(lambda)=sum_(a,b in lambda)[d divides "lcm"(a,b)]"gcd"(a,b)$，而 $beta(lambda)=beta_1(lambda)<=r^2$。

对循环类集合 $G$、整除其中各循环长度的模 $d$ 及横截面 $E$，其上可构造恰有 $d$ 块且被 $pi$ 循环置换的 frieze 划分，共 $d^(abs(G)-1)$ 个。由此得到 $pi$-稳定部分划分的精确刻画与计数：它由循环类上的部分划分与容许的模指派决定；逐块固定者与循环类上的部分划分一一对应，$k$ 块者有 $S(omega+1,k+1)$ 个（$omega$ 为轨道数），总数为 Bell 数 $B_(omega+1)$。循环型为 $lambda$ 的共轭类大小为 $r!/w(lambda)$，$w(lambda)$ 为其中心化子的阶。

最后考虑分拆函数 $p(n)$。Boltzmann 测度的特征函数
$ Z(t)^(-1)(e^(-(t-i theta));e^(-(t-i theta)))_infinity^(-1), quad Z(t)=product_(j>=1)(1-e^(-j t))^(-1) $
作 Fourier 反演，得到 $p(n)$ 的圆法积分表示。被积函数对 $theta$ 连续，且当 $norm(q)<=1/4$ 时 $norm((q;q)_infinity^(-1)-1)<=8norm(q)$；在副弧上，归一化被积函数的模有一致的指数衰减。

#theorem[Hardy–Ramanujan–Odlyzko 渐近公式][ 记 $p(n)$ 为 $n$ 的无限制分拆数，则
$ frac(p(n), frac(1, 4 n sqrt(3)) "exp"(pi sqrt(2n/3))) - 1 = O(n^(-1/2)) , $
特别地 $p(n) tilde.eq frac(1, 4 n sqrt(3)) "exp"(pi sqrt(2n/3))$（$n -> infinity$）。 ]

#proof[ 由圆法积分出发，在主弧上用 $Z(t)<=3 sqrt(t/(2pi)) "exp"(pi^2/(6t))$ 与 $q$-Pochhammer 倒数的定量误差估计把积分化为鞍点附近的 Gauss 型积分，副弧贡献由一致指数衰减控制。 ]
