== 分拆、Stirling 数与树的枚举

矩形分拆把整数分拆放进 $k times l$ 的矩形盒，是受限分拆计数的统一框架。

#definition[矩形分拆][设 $k, l, j in bb(N)$。若 $k$ 元组 $(lambda_0, dots, lambda_(k-1))$ 弱递减、各项不超过 $l$ 且 $sum_i lambda_i = j$，则称它为 $j$ 在 $k times l$ 矩形内的矩形分拆；把弱递减换成严格递减（允许末项为 $0$）得到严格矩形分拆，$2$-严格分拆则只要求除末项外严格递减。]

部分落在 $\{1, dots, m\}$ 中且至多 $ell$ 个的 $w$ 的分拆与矩形分拆一一对应。Ferrers 共轭给出 $p_(<=ell)(w; m) = p_(<=m)(w; ell)$，盒补给出 $p_(<=ell)(ell m - w; m) = p_(<=ell)(w; m)$；恰有 $ell$ 个互异部分的严格分拆经阶梯平移 $w mapsto w - ell(ell+1)/2$ 化为矩形分拆。因此受限分拆的生成多项式正是高斯 $q$-二项式系数：$sum_(w=0)^(ell m) p_(<=ell)(w; m) q^w = binom(m+ell, ell)_q$。

#theorem[Rothe 的 $q$-二项式定理][设 $A$ 为交换半环，$q, z in A$，$N in bb(N)$。则
$ product_(i=1)^N (1 + z q^i) = sum_(k=0)^N z^k binom(N, k)_q q^(k(k+1)/2) $.
]
#proof[把左端按所取因子展开为 $z^(|T|) q^(sum_(i in T) i)$ 的和，再依 $|T| = k$ 分组；$binom(N,k)_q$ 是 $\{1, dots, N\}$ 中 $k$ 个互异部分的生成函数，附加因子来自阶梯平移。令 $q = 1$ 即回到二项式定理。]

分拆的统计量方面，Dyson 的秩（最大部分减去部分数）在共轭下变号，crank 由 $1$ 的个数与大于该个数的部分数给出；Beck 的剩余秩统计量与剩余 crank 统计量满足共轭对偶，Dyson 的 Durfee 方块展开给出秩生成级数，Watson 的秩 Bailey 对相对 $(1, q)$ 成立。

集合分拆的计数由 Stirling 数控制。记 $S(n,k)$ 为第二类 Stirling 数，$c(n,k)$ 为无符号第一类 Stirling 数，$s(n,k) = (-1)^(n-k) c(n,k)$。$n$ 元集合分成 $k$ 个非空块的方式数为 $S(n,k)$，满射数为 $k! S(n,k)$，恰有 $k$ 个循环的置换数为 $c(n,k)$，于是 Bell 数 $B_n = sum_k S(n,k)$，并有 Dobiński 公式 $B_n = exp(-1) sum_(m=0)^infinity m^n / m!$。限制增长序列满足 $f(i) <= 1 + max_(j<i) f(j)$，它与集合分拆标准双射，块数为 $k$ 的序列恰有 $S(n,k)$ 个；按首次出现位置切成块段，还得到块段长度向量与段内尾部的双射。列的普通生成级数是有理的：$product_(j=1)^k (1 - j X) sum_(n=0)^infinity S(n,k) X^n = X^k$。

要求每块至少 $r$ 个元素得到 $r$-关联 Stirling 数 $S_r(n,k)$，在 $r = 0, 1$ 时退化为 $S(n,k)$；它满足 $S_r(k r, k) = (k r)! / ((r!)^k k!)$，关于 $r$ 单调不增，且各纤维都不小于 $r$ 的满射数为 $k! S_r(n,k)$。Broder 的第一类 $r$-Stirling 数 $c^r(n,m)$ 计数把指定的前 $r$ 个元素放入互异循环的置换，满足 $sum_k c^r(n,k) X^k = X^r product_(j=0)^(n-r-1) (X + r + j)$；第二类 $S^r(n,m)$ 的列生成级数满足 $product_(j=r)^m (1 - j X) sum_(k=0)^infinity S^r(k,m) X^k = X^m$。

升幂积与降幂积给出这两族数的多项式基：$X(X+1) dots (X+n-1) = sum_(k=0)^n c(n,k) X^k$，$X(X-1) dots (X-n+1) = sum_(k=0)^n s(n,k) X^k$，而 $X^n = sum_(k=0)^n S(n,k) X(X-1) dots (X-k+1)$。两族基之间的过渡矩阵是 Lah 数 $L(n,k)$，其中 $k! L(n,k) = n! binom(n-1, k-1)$。由此得到双向反演 $g(n) = sum_k S(n,k) f(k) arrow.l.r.double f(n) = sum_k s(n,k) g(k)$，以及 Chu–Vandermonde 卷积 $sum_(i=0)^n binom(n,i) S(i,a) S(n-i,b) = binom(a+b,a) S(n,a+b)$；第一类及其带符号形式有相应形式。第二列与第三列可由调和数表出：$c(n+1,2) = n! H_n$，$c(n+1,3) = 1/2 n! (H_n^2 - sum_(i=1)^n i^(-2))$。固定列时有 $S(n,r) tilde (r^n)/(r!)$（$n -> infinity$），定量界为 $abs(S(n,r) - r^n/r!) <= (r-1)^n/(r-1)!$；模 $2$ 的计算给出 $S(k+1+i, k+1)$ 与 $binom(k+2i, k)$ 模 $2$ 同余。

#theorem[Touchard 多项式的实根性][设 $P_n(X) = sum_(k=0)^n S(n,k) X^k$。则 $P_n in bb(R)[X]$ 完全分裂，且恰有 $n$ 个互异的非正实根。]
#proof[对 $n$ 归纳，利用微分递推 $P_(n+1) = X (P_n + P_n')$：若 $P_n$ 的根为 $r_0 < dots < r_(n-1) <= 0$，则 $P_n + P_n'$ 在每个相邻根之间变号而给出一个新根，再加上根 $X = 0$。]

由实根性，Newton 不等式给出系数的超对数凹性，例如 $(k+1) S(n-1,k-1) S(n-1,k+1) <= k S(n-1,k)^2$，特别地每一行 $S(n,k)$ 对数凹。$r$-Touchard 多项式 $T_(n,r)(X) = sum_(k=0)^n S^r(n+r, k+r) X^k$ 满足 Mező 位移 $T_(n,r)(X) = sum_(k=0)^n r^k binom(n,k) P_(n-k)(X)$。互补 Bell 数 $tilde(B)_n = sum_k (-1)^k S(n,k)$ 满足 $tilde(B)_2 = 0$，Wilf 猜想断言 $n != 2$ 时它不为零，已对 $n <= 5$ 验证。

同一套指数生成级数方法还给出 $sum_(n=0)^infinity s(n,k) X^n/n! = (log(1+X))^k/k!$ 与 $sum_(n=0)^infinity S(n,k) X^n/n! = (exp(X)-1)^k/k!$，以及 Simsek 数 $y_1(n,k;lambda) = 1/k! sum_(j=0)^k binom(k,j) j^n lambda^j$ 的反演 $sum_(l=0)^k (-1)^(k-l) binom(k,l) l! y_1(n,l;lambda) = lambda^k k^n$ 和生成函数 $k! sum_(n=0)^infinity y_1(n,k;lambda) X^n/n! = (lambda exp(X) + 1)^k$；截断退化 Stirling 数与二元 Fubini 多项式也各有指数生成函数，并在 $lambda -> 0$ 时退化为经典形式。

有序 $t$ 叉树或为空，或由一个内部结点带 $t$ 个有序子树组成；内部结点数 $v$ 与外部叶子数满足 $|L| = (t-1) v + 1$，内部边总数为 $v - 1$。按边的类型（指向第 $i$ 个孩子的边）作多变量生成级数，即可作 Lagrange–Bürmann 代入。

#theorem[Lagrange–Bürmann 边型枚举][设 $t >= 1$，$n >= 1$，$a_0, dots, a_(t-1) in bb(N)$ 且 $sum_i a_i = n - 1$。则恰有 $n$ 个内部结点且第 $i$ 类边恰有 $a_i$ 条的有序 $t$ 叉树共有
$ 1/n product_(i=0)^(t-1) binom(n, a_i) $
棵。]
#proof[令 $phi(X) = product_(i=0)^(t-1) (1 + y_i X)$，边型生成级数 $G$ 满足 $G = X phi(G)$。由 Lagrange–Bürmann 公式，$n [X^n] G = [X^(n-1)] phi(X)^n$；取 $y_0^(a_0) dots y_(t-1)^(a_(t-1))$ 的系数即得结论。]

#corollary[Raney–Fuss–Catalan 计数][恰有 $n$ 个内部结点的有序 $t$ 叉树共有 $binom(t n + 1, n)/(t n + 1)$ 棵。]

把全部边型相加即得此推论。Aigner 的递归矩阵 $a(n,k)$ 由 $a(0,k) = delta_(k,0)$ 与 $a(n+1,k) = a(n,k-1) + b_k a(n,k) + c_k a(n,k+1)$ 定义，其零列 $a(n,0)$ 是参数 $(b,c)$ 生成的 Catalan 型数列；记 $p_k = product_(i<k) c_i$，加法定理为 $sum_(k=0)^(min(m,n)) a(m,k) a(n,k) p_k = a(m+n,0)$。

#theorem[Aigner 的 Hankel 行列式公式][设 $R$ 为交换环，$H_N$ 为 $N times N$ 的 Hankel 矩阵，其 $(i,j)$ 元为 $a(i+j,0)$。则 $det H_N = product_(k=0)^(N-1) p_k$。]
#proof[递归矩阵的前 $N$ 行构成下三角且对角元全为 $1$ 的矩阵 $A_N$。加法定理给出 $H_N = A_N "diag"(p_0, dots, p_(N-1)) A_N^T$，取行列式即得。]

取 $b = c = 1$ 得 Motzkin 数 $M_n$。Riordan 数 $R_n$ 计数高度 $0$ 处没有水平步的 Motzkin 路，满足 $M_n = R_n + R_(n+1)$；其生成级数满足 $X(1+X) R(X)^2 + 1 = (1+X) R(X)$，并有递推 $(n+1) R_n = (n-1)(2 R_(n-1) + 3 R_(n-2))$（$n >= 2$）与中心三项式差公式 $R_n = T_n - [X^(n-1)](1+X+X^2)^n$。三项式三角形 $binom(n,k)_2 = [T^k](1+T+T^(-1))^n$（$|k| <= n$）满足三项递推、对称性 $binom(n,-k)_2 = binom(n,k)_2$ 与行和 $3^n$，中心列即中心三项式数 $T_n$。

$n$ 个结点的二叉树之间的 Tamari 旋转序由 Pallo 括号向量刻画：$t$ 可经旋转变为 $t'$ 当且仅当 $omega(t)$ 逐分量不超过 $omega(t')$，故该序是偏序并同构于括号向量的分量序，同一序可搬到 Dyck 字上。五边形 $bb(T)_3$ 不满足模律，因而不是模格。

Pascal 三角形中整数 $a$ 的内部出现次数 $N(a)$，即满足 $1 <= k < n$ 且 $binom(n,k) = a$ 的整数对 $(n,k)$ 的个数，满足 $N(a) <= 2 floor(log_2 a)$，且 $N(3003) = 8$；Singmaster 猜想断言 $N$ 有界，而 Singmaster–Lind 构造给出无穷多个至少出现六次的数，例如 $binom(F_(2i+2) F_(2i+3), F_(2i) F_(2i+3))$。Schröder 第四问题的数 $M_k$ 计数 $k$ 元集合的全分拆，满足 $M_0 = M_1 = 1$、$k M_(k-1) <= M_k$（$k >= 3$）与 $M_10 = 282137824$。$n$ 元有限集上的等价关系有 $B_n$ 个，自反关系有 $2^(n^2-n)$ 个，而细化给定等价关系的等价关系数等于各等价类上 Bell 数之积。
