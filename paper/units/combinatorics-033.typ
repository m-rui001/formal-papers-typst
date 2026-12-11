== 错排的枚举、解析表示与排列统计

设 $alpha$ 为有限集。置换 $sigma$ 称为 $alpha$ 上的错排，若对每个 $x in alpha$ 都有 $sigma(x) != x$；记 $cal(D)(alpha)$ 为错排全体，$d_n$ 为 $n$ 个元素集合上的错排个数。错排对求逆与共轭封闭，因而一个置换是否为错排只取决于它的循环类型。特别地，非空有限集上的错排的阶至少为 $2$，其符号为 $(-1)^(abs(alpha) + c(sigma))$，这里 $c(sigma)$ 是 $sigma$ 的互不相交循环的个数；$sigma$ 为错排当且仅当其不动点集为空，也当且仅当其支撑是整个 $alpha$。

#theorem[相遇数公式][
设 $n$ 为自然数，$0 <= p <= n$。$n$ 个元素上恰有 $p$ 个不动点的置换个数为 $ binom(n,p) d_(n-p) $。特别地，
$ d_n = n! sum_(k=0)^n (-1)^k / k! , quad sum_(p=0)^n binom(n,p) d_(n-p) = n! . $
]

#proof[
固定点集恰为给定集合 $s$ 的置换，限制到补集上就是补集上的一个错排；对 $s$ 计数即得第一式。把全部置换按不动点个数分拆便得第二式，容斥原理给出 $d_n$ 的交错和。
]

记 $e_p(n)$ 为恰有 $p$ 个不动点的置换数。由于非恒等置换不可能只留下一个元素不动，$e_(n-1)(n) = 0$。错排数的形式指数生成级数 $D(X) = sum_(n>=0) d_n / n! X^n$ 满足 $(1-X) D(X) = e^(-X)$ 与 $(1-X^2) D(X) D(-X) = 1$，而相遇数的生成级数为 $X^r / r! D(X)$；当 $abs(t) < 1$ 时相应的实级数收敛到 $e^(-t)/(1-t)$，从而 $e_r(m+r)/(m+r)! -> e^(-1)/r!$。相邻相遇数满足 $e_r(j) - (r+1) e_(r+1)(j) = (-1)^(j-r) binom(j,r)$，而交错卷积 $sum_(r=0)^k (-1)^r binom(k,r) d_r d_(k-r)$ 在 $k$ 为偶数时等于 $k!$，否则为零。

#theorem[积分表示与取整][
对每个自然数 $n$，
$ integral_(-1)^infinity e^(-t) t^n dif t = e d_n , quad abs(n! / e - d_n) < 1/(n+1) . $
因此当 $n >= 1$ 时 $d_n = op("round")(n!/e) = floor(n!/e + 1/2)$，并且 $floor(n!/e) = d_n - (1 + (-1)^n)/2$。
]

#proof[
分部积分给出左端积分的递推并把它化为 $e d_n$；误差 $n! / e - d_n$ 是单位区间上积分 $integral_0^1 e^t t^n dif t$ 的倍数，由 $1 < e^t < e$ 估计即得所需的界。
]

在 $n = 0$ 处取整公式失效：$d_0 = 1$ 而 $op("round")(1/e) = 0$。小次数的情形同样简单：二元集上唯一的错排是对换，三元集上的错排是两个互逆的 $3$-循环，四元集上有 $9$ 个错排，分为 $4$-循环与两个不相交对换之积两类。

#definition[排列统计与 Eulerian 数][
对 $sigma in S_n$，其超越数、弱超越数、亏缺数与下降数分别定义为
$ op("exc")(sigma) = abs(lr(\{ i | i < sigma(i) \})), quad op("wexc")(sigma) = abs(lr(\{ i | i <= sigma(i) \})), $
$ op("def")(sigma) = abs(lr(\{ i | sigma(i) < i \})), quad op("des")(sigma) = abs(lr(\{ i | i+1 < n and sigma(i+1) < sigma(i) \})) . $
Eulerian 数 $E(n,k)$ 是恰有 $k$ 个下降的置换个数。
]

每个位置恰属于超越、不动点、亏缺三者之一，故 $op("exc")(sigma) + op("fix")(sigma) + op("def")(sigma) = n$，且 $op("wexc")(sigma) = op("exc")(sigma) + op("fix")(sigma)$。于是 $sigma$ 为错排当且仅当弱超越数等于超越数，此时取逆把超越数变为 $n - op("exc")(sigma)$。

#theorem[MacMahon 等分布定理][
对任意 $n$ 与 $k$，恰有 $k$ 个超越数的置换个数等于恰有 $k$ 个下降的置换个数，即 $E(n,k)$。若
$ A_n(q,t) = sum_(sigma in S_n) q^(op("des")(sigma)) t^(n-1-op("des")(sigma)), quad cal(D)_n(q,t) = sum_(sigma in cal(D)_n) q^(op("exc")(sigma)) t^(n-op("exc")(sigma)), $
则对 $n >= 1$ 有
$ t A_n(q,t) = sum_(p=0)^n binom(n,p) t^p cal(D)_(n-p)(q,t) , $
且两个多项式各自关于 $q,t$ 对称。
]

#proof[
把置换按不动点集分拆，并利用保序的补集限制保持超越数不变，即得卷积式；对称性来自 $E(n, n-1-k) = E(n,k)$ 以及错排上取逆对超越数的互补性。
]

单变量多项式 $p_m(X) = sum_(k<m) E(m,k) X^k$ 满足 Worpitzky 恒等式 $sum_(k=0)^(m-1) E(m,k) binom(r+k, m) = r^m$ 与生成级数恒等式 $(1-X)^(m+1) sum_(r>=0) r^m X^r = X p_m(X)$，并满足微分递推 $p_(m+1)(X) = (1 + m X) p_m(X) + X(1-X) p_m'(X)$；它与齐次 Eulerian 多项式在 $(X,1)$ 处的取值一致。带参数 $lambda$ 的 Eulerian 多项式由同一递推的平移形式给出，在 $0 <= lambda <= 1$ 时系数非负；取 $lambda = 1$ 即回到 $p_m$。三参数推广 $E_(n,k)(alpha,beta;r)$ 的行和为 $beta^n n!$，并有相应的 Worpitzky 展开。

#theorem[单下降循环的计数][
设 $G_n$ 为 $n$ 个元素上至多有一个下降的 $n$-循环个数，则
$ n G_n = sum_(d divides n, thin d != n) mu(d) (2^(n/d) - 2) . $
特别地对素数 $p$ 有 $G_p = (2^p - 2)/p$，并且 $G_3 = 2$、$G_4 = 3$。
]

每个循环至少有一个下降，故至多一个下降即恰有一个；按唯一下降的位置分类后作 Möbius 反演即得上式。圆周下降数在循环置换的共轭下不变，且与线性下降数至多相差 $1$。细化 Eulerian 数 $A(d,i,j)$ 同时记录下降数与末位取值，满足行和 $sum_j A(d,i,j) = E(d,i)$、列和 $sum_i A(d,i,j) = (d-1)!$ 与中心对称 $A(d, d-1-i, d-1-j) = A(d,i,j)$；由它们组成的矩阵在 $d <= 4$ 时全非负，一般情形的全非负性仍是一个猜想。

按不动点数 $f$ 与 $2$-循环数 $t$ 对置换作联合分层时，恒有 $f + 2t <= abs(alpha)$，取等当且仅当该置换是对合。设 $K$ 为域，$abs(alpha) > 2$，$x : alpha -> K$ 单射，则对所有无不动点循环 $tau$ 求和的 $product_j (x(tau j) - x j)^(-1)$ 为零，这一消失经由循环覆盖分拆可推广到带符号的错排和。

最后考虑着色错排。给定着色 $c : beta -> iota$，满足 $c(sigma x) != c(x)$ 的置换称为 $c$-着色错排；多重集错排是按颜色重数 $k_i$ 给出的标准形式。其循环权枚举多项式由 Foata–Zeilberger 定理表示为清分母广义 Laguerre 多项式之积在 Pochhammer 线性泛函下的取值。它的次数不超过总数的一半，且当每种颜色的重数不超过总数的一半时达到该上界；特别地，多重集错排非空当且仅当没有一种颜色超过总数的一半。错排字谜的个数等于 $product_i k_i!$ 乘以零对角列联矩阵的逆阶乘权和，该权重以及错排字谜的个数在重数的优超关系下反单调。
