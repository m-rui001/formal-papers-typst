#import "/paper/lib/preamble.typ": *
#let unit-label = "数论"
#set document(title: "数论（1/3）——Number Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数论（1/3）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Number Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 2549 个模块的内容，分为 149 节，涵盖 Diophantine 逼近、类域 Hecke、Modular Forms、Explicit Prime Abundancy、算术函数、L Series、Diophantine 方程、Sieve、解析、q-级数、Exponential Sum、Multiple Zeta、L Functions、Langlands Trace、p-进数、Function Field，等 132 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Diophantine 逼近 159 个模块；类域 Hecke 139 个模块；Modular Forms 123 个模块；Explicit Prime Abundancy 117 个模块；算术函数 110 个模块；L Series 108 个模块；Diophantine 方程 96 个模块；Sieve 83 个模块；解析 77 个模块；q-级数 73 个模块；Exponential Sum 63 个模块；Multiple Zeta 55 个模块；L Functions 50 个模块；Langlands Trace 48 个模块；p-进数 41 个模块；Function Field 38 个模块。]
#pagebreak()
== 卡迈克尔数与 Korselt 判别法

#definition[卡迈克尔数与通用指数][
设 $n$ 为正整数。若 $n>1$，$n$ 不是素数，并且对每个满足 $op("gcd")(a,n)=1$ 的整数 $a$ 都有 $a^(n-1) equiv 1 quad (mod n)$，则称 $n$ 为卡迈克尔数，也称绝对 Fermat 伪素数。记 $U_n=(bb(Z)/(n bb(Z)))^times$。群 $U_n$ 的指数称为 Carmichael 通用指数，记作 $lambda(n)$；它是使所有 $u in U_n$ 都满足 $u^m=1$ 的最小正整数 $m$。以 $phi(n)$ 表示欧拉函数。
]

#theorem[四种等价刻画][
对正整数 $n$，下列条件等价：$n$ 是卡迈克尔数；$n>1$ 不是素数，且对商环 $bb(Z)/(n bb(Z))$ 中每个 $x$ 都有 $x^n=x$；$n>1$ 不是素数，且 $lambda(n) divides n-1$；$n>1$ 不是素数、无平方因子，并且对每个素因子 $p$ 都有 $p-1 divides n-1$。其中互素底数的 Fermat 同余也可写成对所有单位 $u in U_n$ 有 $u^(n-1)=1$；无限制的等式 $x^n=x$ 则等价于对所有自然数或所有整数 $a$ 都有 $a^n equiv a quad (mod n)$。
]

#proof[
若 $p^e parallel n$ 且 $e>=2$，则 $a=1+n/p$ 与 $n$ 互素；在模 $p^e$ 下作二项式展开，卡迈克尔条件将迫使 $p divides n-1$，这与 $p divides n$ 矛盾。排除平方因子后，可将 $bb(F)_p^times$ 的每个剩余类提升为 $n$ 的单位，再由 $bb(F)_p^times$ 的循环性得到 $p-1 divides n-1$。反过来，无平方因子与上述整除条件使中国剩余定理可将 $a^n equiv a$ 归约到每个素因子模下；单位情形随即给出 $lambda(n) divides n-1$，而对非单位则逐素因子验证。
]

#theorem[素因子结构][
设 $n$ 为卡迈克尔数。则 $n$ 是奇数、无平方因子，并且至少有三个互异素因子，因而等于其全部互异素因子之积。若 $p,q$ 为 $n$ 的素因子，则 $p-1 divides n/p-1$，且 $p divides.not (q-1)$。此外，
$ op("gcd")(n,lambda(n))=op("gcd")(n,phi(n))=1, $
并且 $8 divides phi(n)$，单位群 $U_n$ 不是循环群，$lambda(n)<phi(n)$。特别地，偶数、素数幂以及两个素数之积都不是卡迈克尔数。
]

#proof[
由 Korselt 判别法，$n$ 无平方因子；若 $2 divides n$，任一奇素因子 $q$ 将使偶数 $q-1$ 整除奇数 $n-1$，而两个互异素因子之积又会使较大素因子减一整除较小素因子减一，故 $n$ 必为奇数且至少含三个素因子。由 $n-1=p(n/p-1)+(p-1)$ 及 $op("gcd")(p,p-1)=1$ 得余因子整除关系；若 $p!=q$ 且 $p divides q-1$，则 $q-1 divides n/q-1$ 将导致 $p$ 同时整除 $n/q$ 与 $n/q-1$，矛盾。由于 $phi(n)=product_(r divides n)(r-1)$，上述禁整除关系给出 $op("gcd")(n,phi(n))=1$，再由 $lambda(n) divides phi(n)$ 得另一互素性。最后，至少三个奇素因子使 $8 divides phi(n)$；中国剩余定理把 $U_n$ 分解为至少三个偶数阶循环群之积，故它不是循环群，其指数严格小于群阶。
]

#theorem[三素因子判据与 Chernick 构造][
设 $p,q,r$ 是两两不同的素数。则 $p q r$ 是卡迈克尔数，当且仅当
$ p-1 divides q r-1, quad q-1 divides p r-1, quad r-1 divides p q-1. $
对每个正整数 $k$，若 $6k+1$、$12k+1$ 与 $18k+1$ 均为素数，则 $(6k+1)(12k+1)(18k+1)$ 是卡迈克尔数。特别地，$1729=7 times 13 times 19$ 是 $k=1$ 时的实例。
]

#proof[
在三素因子情形，模 $p-1$ 有 $p equiv 1$，故 $p-1 divides p q r-1$ 等价于 $p-1 divides q r-1$，其余两式同理。对 Chernick 构造，直接计算得 $(12k+1)(18k+1)-1=6k(36k+5)$、$(6k+1)(18k+1)-1=12k(9k+2)$ 以及 $(6k+1)(12k+1)-1=18k(4k+1)$，恰为三素因子判据所需的整除关系。
]

#theorem[最小卡迈克尔数][
整数 $561=3 times 11 times 17$ 是最小的卡迈克尔数，并且
$ lambda(561)=op("lcm")(2,10,16)=80, quad phi(561)=2 times 10 times 16=320. $
因此 $lambda(561) divides 560$，而 $phi(561) divides.not 560$。
]

#proof[
三个整除关系 $2 divides 560$、$10 divides 560$ 与 $16 divides 560$ 表明 $561$ 是卡迈克尔数，并给出所述指数与欧拉函数值。若 $m<561$ 也是卡迈克尔数，则它为奇数且无平方因子；四个素因子的最小可能乘积为 $3 times 5 times 7 times 11=1155$，故 $m=p q r$，其中 $p<q<r$。若 $p>=7$，则 $m>=7 times 11 times 13>561$；若 $p=5$，则只能有 $q=7$，但 $r-1 divides 34$ 不可能给出素数 $r>7$。若 $p=3$，则 $q=5$ 时 $r-1 divides 14$ 不可能，$q=7$ 时只能有 $r=11$，但 $6 divides.not 32$；$q=11$ 时得到唯一候选 $r=17$，即 $561$，而 $q>=13$ 时乘积已超过 $561$。
]

#example[Korselt 条件的锐性][
Korselt 判别法中的四个条件均不能删去。删去无平方因子条件时，$9$ 满足 $9>1$、不是素数且 $3-1 divides 8$，却不是卡迈克尔数；删去整除条件时，$15=3 times 5$ 无平方因子，但 $5-1 divides.not 14$，而 $105=3 times 5 times 7$ 给出具有三个互异奇素因子的同类反例。删去非素数条件时，素数 $7$ 满足其余条件；删去 $n>1$ 时，$1$ 不是素数、无平方因子，并空泛地满足素因子整除条件。
]

== 加法数论中的进位、表示与分拆

设 $b$ 为正整数，$n$ 为自然数。$bb(Z)^n$ 中的向量 $v$ 称为 $b$ 进数字向量，若对每个 $i$ 有 $0 <= v_i < b$；这样的向量全体记作 $D_b^n$。按高位在前的约定，位置赋值为
$ E(v) = sum_(i=0)^(n-1) v_i b^(n-1-i) . $
它取值非负，且在 $D_b^n$ 上单射。

#definition[进位规范化][
设 $b > 0$，$u in bb(Z)^n$。自右向左定义进位序列 $c_0 = 0$ 与
$ c_(m+1) = floor((u_(n-1-m) + c_m) / b) . $
位置 $i$ 的入位为 $c_(n-1-i)$，出位为 $c_(n-i)$。称 $v$ 为 $u$ 的进位规范化，其中
$ v_i = u_i + c_(n-1-i) - b c_(n-i) . $
]

#theorem[规范化的唯一性][
设 $b > 1$。对任意 $u in bb(Z)^n$，其进位规范化 $v$ 属于 $D_b^n$，且
$ E(v) = E(u) - c_n b^n . $
反之，若 $w in D_b^n$ 且 $E(w)$ 是 $E(u)$ 除以 $b^n$ 的余数，则 $w = v$。特别地，$E$ 给出 $D_b^n$ 与 $lr(\{0, 1, dots, b^n - 1\})$ 之间的双射。
]
#proof[欧几里得除法给出 $b c_(n-i) <= u_i + c_(n-1-i) < b c_(n-i) + b$，故 $v_i$ 落在数字范围内。把 $u_i + c_(n-1-i) = v_i + b c_(n-i)$ 乘以 $b^(n-1-i)$ 后求和，进位项相消。唯一性由 $E$ 在 $D_b^n$ 上的单射性得到。]

把固定基推广为混合基。称序列 $g$ 为 $cal(G)$-进序列，若 $g_0 = 1$、$g$ 严格递增且 $g_i divides g_(i+1)$；其商基 $q_i = g_(i+1) / g_i >= 2$。$n$ 的第 $i$ 位数字为
$ d_i(n) = floor(n / g_i) - q_i floor(n / g_(i+1)) . $
若 $m$ 是使 $n < g_m$ 成立的最小指标，则 $n = sum_(i<m) d_i(n) g_i$，最高位非零而 $i >= m$ 时各位数字为零；这一表示在满足 $c_i < q_i$ 且最高位非零的系数组中唯一。取 $g_i = b^i$ 回到通常的 $b$ 进制，取 $g_i = (i+1)!$ 得到阶乘进制。

设 $a : bb(N) -> bb(N)$，其有限子集和之集记作 $S(a)$。若 $S(a)$ 包含所有充分大的自然数，称 $a$ 完全；若 $S(a) = bb(N)$，称 $a$ 强完全。若对每个 $j < N$ 有 $a_j <= 1 + sum_(i<j) a_i$，则前 $N$ 项的子集和恰为 $lr([0, sum_(i<N) a_i])$。

#theorem[Brown 判别法][
设 $a$ 为单调不减且至少有一项为正的自然数序列。则 $a$ 强完全，当且仅当对每个 $j$ 有
$ a_j <= 1 + sum_(i<j) a_i . $
]
#proof[充分性由前缀区间的逐步扩张得到。必要性则取使不等式失效的 $j$，此时 $1 + sum_(i<j) a_i$ 落在 $a_j$ 与此前各项的子集和之间，无法表示。]

作为推论，首项为 $1$ 且 $a_(n+1) <= 2 a_n$ 的单调序列强完全，$2$ 的幂与斐波那契序列都是例子；$2, 3, 4, 8, 16, dots$ 则完全而不强完全。对实数 $alpha >= 0$，下取整缩放序列 $n mapsto floor(alpha s_n)$ 的强完全性由同样的不等式控制，相应的间隙函数
$ H_j(alpha) = 1 + sum_(i<j) floor(alpha s_i) - floor(alpha s_j) $
非负当且仅当其实数形式为正。

以斐波那契数 $F_k$ 为基的表示有多种形式。Chung–Graham 表示只用偶数下标 $F_(2r+2)$，数字取自 $lr(\{0, 1, 2\})$，并要求任意两个取值为 $2$ 的偶数下标之间夹着一个取值为 $0$ 的偶数下标；在此条件下每个自然数恰有一种表示。Brown 的 Lucas 表示则用 Lucas 数，要求相邻下标至少相差 $2$ 且 $0$ 与 $2$ 不同时出现；贪心算法给出唯一的这种表示。两者统一于正线性递推关系：设阶数为 $L$ 的递推系数非负且首末系数为正，$H$ 为由它们决定的、以 $H_1 = 1$ 开始的标准序列，它单调不减，并在 $2 <= L$ 或 $c_1 >= 2$ 时严格递增。合法分解是受相邻系数约束的有限系数列；此时每个自然数恰有一个合法分解，长度为 $n$ 的合法分解的赋值恰好遍历 $lr([H_n, H_(n+1)))$。斐波那契递推与 $H_(n+1) = B H_n$ 分别给出 Zeckendorf 表示与 $B$ 进制数字。

记 $phi$ 为黄金比。斐波那契后继移位可写成 $floor((n+1) phi) - 1$。Chung–Graham 双移位把每个 $F_(2r+2)$ 换成 $F_(2r+4)$，其闭式为 $floor(n phi^2) + 1$（$n > 0$）；它与两次后继移位之差为 $0$ 或 $1$，由 Zeckendorf 表示中最小下标的奇偶性决定。

广义 $m$ 边形数定义为 $p_m(x) = ((m - 2) x^2 - (m - 4) x) / 2$（$x in bb(Z)$），在非负整数上与通常的 $m$ 边形数一致。配方法给出判别：$8 p_3(x) + 1 = (2x + 1)^2$，$24 p_5(x) + 1 = (6x - 1)^2$。按 $0, 1, -1, 2, -2, dots$ 的次序枚举整数时，$p_m$ 在 $m > 4$ 时严格递增。

#theorem[Guy 下界][
设权 $a_0, dots, a_(ell-1)$ 为自然数。若加权和 $sum_(j<ell) a_j p_m(x_j)$ 能表示每个正整数，则
$ m - 4 <= sum_(j<ell) a_j . $
特别地，若 $ell$ 个无权的广义 $m$ 边形数是通用的，则 $m - 4 <= ell$。
]
#proof[关键在于 $p_m$ 在交替枚举下的单调性：把各项按取值排序后，权之和必须覆盖从 $0$ 到 $m-4$ 的全部缺口。]

斐波那契分拆函数 $R(n)$ 计数把 $n$ 写成互不相同的正斐波那契数之和的方式。每个自然数至少有一个这样的分拆，$R(F_m - 1) = 1$，而 Carlitz 定理给出 $R(F_m) = floor(m / 2)$。基本移位递推为 $R(F_j + t) = R(t) + R(F_(j-2) + t)$（$j >= 5$，$0 <= t < F_(j-3)$），迭代后得到同奇偶的移位公式。

#theorem[求和函数的增长阶][
记 $A(H) = sum_(n=0)^H R(n)$，$lambda = log 2 / log phi$。则 $1 < lambda < 2$，$phi^lambda = 2$，且对每个 $H >= 1$ 有
$ frac(1, 8) H^lambda <= A(H) <= 2 H^lambda . $
]
#proof[由 $phi^(n-2) <= F_n <= phi^(n-1)$ 得到 $F_m$ 的指数阶，再把下标集合的计数 $2^(m-2)$ 换算成 $H$ 的幂次。]

二进分拆函数 $b(n)$ 计数把 $n$ 分拆成 $2$ 的幂之和的方式，其生成级数 $B(X) = sum_n b(n) X^n$ 等于无穷乘积 $product_(k>=0) sum_(j>=0) X^(2^k j)$。

#theorem[Mahler 方程与超多项式增长][
在任意交换环的形式幂级数环中，$(1 - X) B(X) = B(X^2)$，且 $B(X)$ 与系数为 Thue–Morse 符号的级数 $product_(k>=0) (1 - X^(2^k))$ 互为乘法逆元。此外 $(m + 1) b(m) <= b(4m)$，故 $b$ 不是任何幂函数 $O(n^C)$。
]
#proof[删去或添上一个部件 $1$ 给出 $b(2n+1) = b(2n)$，把所有部件折半给出 Mahler 方程；两种分拆逐项配对后恰好抵消为 $1$。递推不等式迭代得 $4^(r(r-1)/2) <= b(4^r)$，从而排除多项式增长。]

最后考虑受约束的数字游走：给定性质 $P$ 与基 $b$，每步把 $n$ 换成 $b n + d$（$d < b$），并要求新旧整数都满足 $P$。有限分支树上的 König 引理表明，存在无穷游走当且仅当任意长度的有限游走都存在。若 $n$ 满足 $P$ 而所有一位延伸都不满足，则称 $n$ 为死端；沿无穷游走访问到的整数都不是死端。取 $P$ 为无平方因子，二进制下 $22$ 是最小的死端，因为 $44$ 与 $45$ 都含有平方因子；存在无穷无平方因子数字游走仍是猜想。

在完备赋范域上，当 $norm(q) < 1$ 时 Rogers–Ramanujan 恒等式
$ sum_(n>=0) q^(n^2) / (q;q)_n = 1 / ((q;q^5)_infinity (q^4;q^5)_infinity) , $
其推导基于 $q$-Pochhammer 符号按模 $5$ 的分裂。

== 阿代尔环上的测度与基本域

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$r_1$、$r_2$ 分别为实位点与复位点的个数。记阿代尔环 $bb(A)_K = K_infinity times bb(A)_K^f$，其中 $K_infinity$ 典范同胚于 Minkowski 混合空间 $bb(R)^(r_1) times bb(C)^(r_2)$。取 $cal(O)_K$ 的任意一组 $bb(Z)$-基 $b = (a_i)_(i in iota)$，它在混合空间中诱导一组 $bb(R)$-基，其 $bb(Z)$-张成恰为整数格点。

#definition[阿代尔基本域][
半开阿基米德基本平行多面体 $D_(K,infinity)(b) subset K_infinity$ 由在该基下坐标全部满足 $0 <= t < 1$ 的元素组成。阿代尔基本域是
$ D_K(b) = D_(K,infinity)(b) times hat(cal(O))_K, $
其中 $hat(cal(O))_K$ 是由处处整数的有限阿代尔构成的紧开子环。
]

把坐标条件换成 $0 <= t <= 1$ 得到闭包，换成 $0 < t < 1$ 得到内部；$D_K(b)$ 相对紧、有非空内部且 Borel 可测。由于 $K$ 在 $bb(A)_K$ 中离散，任意两个紧子集只与有限多个 $K$-平移相交。

#theorem[加法平移的基本域][
每个 $a in bb(A)_K$ 有唯一的 $xi in K$ 使 $a - xi in D_K(b)$，从而
$ bb(A)_K = union.big_(xi in K) (xi + D_K(b)) $
是不交并，$bb(A)_K / K$ 与 $D_K(b)$ 之间有典范双射。$D_K(b)$ 及其闭包都是 $K$ 的加法基本域，其边界是 Haar 零测集，且 $D_K(b)$ 的 Haar 测度与基 $b$ 的选取无关。
]
#proof[阿基米德分量按基展开后取坐标的整数部分，有限分量用 $K$ 中元素化入 $hat(cal(O))_K$；半开约定保证唯一性，其余断言由此与离散性推出。]

对 $K = bb(Q)$ 与标准基 $lr(\{1\})$，$D_(bb(Q))$ 的阿基米德部分是单位半开区间，有限部分是 $hat(bb(Z))$。

局部加法玉川测度 $nu_v$ 在实位点处为 Lebesgue 测度，在复位点处为 $2 dif x dif y$，在有限位点处为局部判别式因子
$ d_v = abs(op("disc")(cal(O)_(K_v) / bb(Z)_p))_p^(1/2) $
乘以使 $cal(O)_v$ 测度为 $1$ 的 Haar 测度；这些因子满足 $product_v d_v = abs(d_K)^(-1/2)$。乘性玉川测度由 $abs(x)_v^(-1) dif nu_v(x)$ 给出，在有限位点处有 $mu_v = frac(N(v), N(v) - 1) abs(x)_v^(-1) dif nu_v(x)$，故 $mu_v (cal(O)_v^times) = 1$。

#theorem[限制乘积 Haar 测度][
设 $(G_v)$ 为局部紧群族，$K_v subset G_v$ 为紧开子群，$mu_v$ 为 $G_v$ 上的 Haar 测度。则关于 $(K_v)$ 的限制乘积上存在唯一的 Haar 测度，使紧开子群 $product_v K_v$ 的测度为有限乘积 $product_v^f mu_v (K_v)$；若集合族 $(E_v)$ 在有限集 $S$ 之外与 $K_v$ 重合，则盒 $product_v E_v$ 的测度等于 $S$ 上各 $mu_v (E_v)$ 之积乘以其余的 $mu_v (K_v)$。
]
#proof[在有限集上取乘积测度并对 $S$ 取归纳极限；唯一性来自 Haar 测度在紧开子群上由其测度决定。]

数域的有限位点集可数，故有限伊代尔群、伊代尔群与范数一类群都第二可数，主伊代尔子群离散且可数。

#theorem[伊代尔群上的玉川测度][
令 $bb(I)_K$ 为伊代尔群，$mu = product.co_v mu_v$ 为局部乘性玉川测度的限制乘积。则 $K^times$ 在 $bb(I)_K$ 上的作用有可测基本域 $cal(F)_K$，使得对任意 $0 < a < b$，
$ mu (cal(F)_K inter lr(\{ x | a < norm(x) <= b \})) = V_K (log b - log a), $
其中 $V_K = frac(2^(r_1) (2 pi)^(r_2) h_K R_K, abs(d_K)^(1/2) w_K)$，$h_K$、$R_K$、$w_K$ 分别为类数、调整子与单位根个数。
]
#proof[阿基米德部分取单位群的基本域，有限部分取整单位，再按类群平移成不交并；体积由阿基米德部分的极坐标公式与有限部分的盒分解合并得到。]

在类群 $C_K = bb(I)_K / K^times$ 上，玉川测度由范数一子群 $C_K^1$ 上归一化的 Haar 测度与 $bb(R)_(>0)$ 上的 $dif t / t$ 拼成，沿短正合列 $1 -> C_K^1 -> C_K -> bb(R)_(>0) -> 1$ 有相应的积分分解；这一归一化唯一确定了 $bb(I)_K$ 上的全局玉川测度，并使其等于局部测度的限制乘积。

Hewitt–Ross 的 D-序列是拓扑群中递减的集合列 $(U_k)$，满足 $mu (U_(k+1)) >= C^(-1) mu (U_k)$ 且 $U_k U_k subset U_(k-1)$；若各 $U_k$ 可测且最终落入单位元的每个邻域，则称为 $D'$-序列。沿 $(U_k)$ 可定义测度与函数的两类极大函数，分别取上确界与上极限。二阶可数的局部紧 Hausdorff 群是 Polish 空间，其 Borel 集之积是解析集，于是这两类极大函数在 $sigma$-有限测度与可测集合列下都可测。

#definition[阿代尔曲线][
域 $K$ 上的阿代尔曲线由可测空间 $Omega$、其上的测度与一族实值绝对值 $abs(x)_omega$（$x in K$）组成，要求对每个 $x in K^times$，函数 $omega mapsto log abs(x)_omega$ 可测可积。对数高度为 $h(x) = integral_Omega log abs(x)_omega dif omega$，乘性高度为 $H(x) = exp(h(x))$。若对所有 $x in K^times$ 都有 $integral_Omega log abs(x)_omega dif omega = 0$，则称曲线是正常的。
]

Ostrowski 嵌入说明阿基米德绝对值形如 $abs(x) = norm(iota(x))^c$，其中 $0 < c <= 1$，并满足幂三角不等式；由此得到统一的差界 $abs(x - y)_omega <= 2^(c_omega) max(abs(x)_omega, abs(y)_omega)$。

#theorem[积分型 Liouville 不等式][
设 $X$ 为正常的阿代尔曲线，$alpha != beta$，$U subset Omega$ 可测，则
$ -h(2) - h(alpha) - h(beta) <= integral_U log abs(alpha - beta)_omega dif omega. $
若 $X$ 还满足 $h(2) <= log 2$，则右端的下界可换为 $-log 2 - h(alpha) - h(beta)$。
]
#proof[在 $U$ 上使用统一差界，在 $U$ 外用乘积公式抵消 $log abs(alpha - beta)_omega$ 的积分。]

数域连同其全体位点、以局部重数与局部次数之比为权重给出正常的阿代尔曲线，其对数高度即经典的绝对对数高度，并满足 Northcott 性质；$bb(Q)$ 上的有理函数域给出另一类例子，其中所有位点非阿基米德而常数的高度为零。把 $bb(Q)$ 的 $2$-进位点权重由 $1$ 改为 $10$ 所得的曲线仍满足 Northcott 性质，却不再正常。

对 $(n+1) times N$ 逼近矩阵 $(alpha, beta)$，可定义各列的高度尺度 $rho_j$ 与 $rho'_j$、相邻列之间的 h-间隙条件，以及按行分片的列控制条件。Dolce–Zucconi 的阿代尔 Dyson 逼近定理即在这一框架下陈述，并给出一致的单集合形式。

== 阿代尔上的 Fourier 分析与特殊代数整数

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$bb(A)_K$ 为其阿代尔环，后者同胚于无穷部分与有限部分之积 $K_infinity times bb(A)^f_K$。在每个有限位 $v$ 处取使 $cal(O)_v$ 测度为 $1$ 的加法 Haar 测度；在有限阿代尔上取使整阿代尔 $product_v cal(O)_v$ 测度为 $1$ 的测度并乘以 $abs(D_K)^(-1/2)$；在无穷部分取 $2^(r_2)$ 倍混合空间上的 Lebesgue 测度。三者合成整体加法 Tamagawa 测度 $mu_K$，使阿代尔模 $K$ 的基本域测度恰为 $1$。

#definition[标准特征与整体 Fourier 变换][设 $psi_K$ 是由 $bb(Q)$ 的标准加法特征经整体迹 $bb(A)_K -> bb(A)_bb(Q)$ 诱导的加法特征。对 $f : bb(A)_K -> bb(C)$ 定义 $ hat(f)(x) = integral f(y) psi_K(x y) dif mu_K(y) $。]

对按位可分解的函数，积分依无穷部分与有限部分分解，并带有常数 $2^(r_2) abs(D_K)^(-1/2)$；以伊代尔 $g$ 作乘法平移时，积分被 $norm(g)_K$ 除。有限阿代尔上的局部常值紧支函数是理想陪集示性函数的有限线性组合，其 Fourier 变换有显式闭式。整体 Schwartz–Bruhat 空间 $cal(S)(bb(A)_K)$ 是形如 $a |-> f_infinity(a_infinity) f_f(a_f)$ 的纯张量的复线性张成，其中 $f_infinity$ 为无穷混合空间上的 Schwartz 函数，$f_f$ 为有限阿代尔上的局部常值紧支函数；Fourier 变换保持它，并满足反演公式 $hat(hat(f))(x) = f(-x)$。

#theorem[阿代尔 Riemann–Roch][对 $f in cal(S)(bb(A)_K)$ 与伊代尔类 $c in C_K$，取 $c$ 的代表 $g$，令 $Phi_K(f)(c) = sum_(xi in K^times) f(xi g)$，则
$ Phi_K(f)(c) = norm(c)_K^(-1) Phi_K(hat(f))(c^(-1)) + norm(c)_K^(-1) hat(f)(0) - f(0) $。
若 $f(0) = hat(f)(0) = 0$，边界项消失；令 $g$ 遍历单位伊代尔并对 $K$ 求和，即得整体 Poisson 求和公式。]

#proof[对 $f$ 作 Fourier 变换后，利用乘法平移的换元公式把对 $K^times$ 的求和换成对偶的求和；$xi = 0$ 的一项给出两个边界项，其余各项按类的逆配对。]

#corollary[theta 函数的衰减][当 $norm(c)_K -> infinity$ 时，$Phi_K(f)(c)$ 被 $norm(c)_K^(-N)$ 控制，对任意 $N$ 成立；当 $norm(c)_K -> 0$ 时，$Phi_K(f)(c) - norm(c)_K^(-1) hat(f)(0) + f(0)$ 被 $norm(c)_K^N$ 控制。这些估计在有界张量族的凸平衡包上一致成立。]

连续单参数子群 $gamma : bb(R)_(>0) -> bb(I)_K$ 在每个有限位上恒为 $1$，故其轨迹落在无穷混合空间中并且光滑；它在 $1$ 处的导数是生成元，其带权迹 $c_gamma$ 满足 $norm(gamma(t))_K = t^(c_gamma)$。沿 $gamma$ 的方向导数 $partial_gamma$ 保持 $cal(S)(bb(A)_K)$，在 $0$ 处取零值，且 $hat(partial_gamma f)(0) = -c_gamma hat(f)(0)$；因此在 $0$ 处取零的函数、其 Fourier 变换在 $0$ 处取零的函数，以及二者之交，都被 $partial_gamma$ 保持。

代数整数方面，第一类 Dickson 多项式 $D_r(X,q)$ 由 $D_r(u+v,q) = u^r + v^r$（其中 $u v = q$）刻画，它是首一的 $r$ 次多项式，如 $D_2 = X^2 - 2q$、$D_3 = X^3 - 3q X$。设 $h in bb(Z)[X]$ 的形式次数为 $g$，其形式 Girard–Newton 幂和 $S_k(g,h)$ 在 $h$ 分裂时等于各根的 $k$ 次幂之和。配对 $T_r(q,g,h) = sum_k [X^k] D_r(X,q) S_k(g,h)$ 是形式 Frobenius 迹，$q^r + 1 - T_r$ 是形式点数，二者对多项式的乘积可加。

#definition[实 Weil 多项式与 Joukowsky 提升][首一的 $g$ 次整系数多项式 $h$ 称为实 $q$-Weil 多项式，若 $q > 0$ 且它的每个复根都是实数并落在 $[-2 sqrt(q), 2 sqrt(q)]$ 中。写 $h = sum_k h_k X^k$，定义 $Lambda_(q,g)(h) = sum_(k=0)^g h_k (X^2+q)^k X^(g-k)$。]

#theorem[Joukowsky–Weil 对应][$h$ 是亏格 $g$ 的实 $q$-Weil 多项式，当且仅当 $Lambda_(q,g)(h)$ 是亏格 $g$ 的 $q$-Weil 多项式，即首一、$2g$ 次、关于 $q$ 倒数对称，并且每个复根 $z$ 满足 $norm(z) = sqrt(q)$。此时下降算子唯一地还原 $h$。]

#proof[由恒等式 $Lambda_(q,g)(h)(z) = z^g h(z + q/z)$，实根 $x$ 与 $q/x$ 成对出现，故实根的重数为偶数；反之将复根按倒数配对即可读出 $h$。]

二次情形 $X^2 - a X + q$ 是 $q$-Weil 多项式当且仅当 $a^2 <= 4q$。亏格固定时 Newton 斜率多边形只有有限多个，亏格 $1$ 与 $2$ 的情形可完全分类。

Salem 数 $beta > 1$ 的其余共轭都在闭单位圆盘内且至少有一个在单位圆上。它是 Perron 数而不是 Pisot 数，次数至少为 $4$，并且是代数单位，其最小多项式自倒数。映射 $beta |-> beta + beta^(-1)$ 给出 Salem 数与实分裂的 Salem 迹多项式之间的对应。Kronecker 定理则断言：代数整数的全部共轭落在闭单位圆盘内，当且仅当它为零或为有限阶单位根。

对满足 $epsilon^2 = m epsilon - 1$（$m >= 3$）的二次 Pisot 单位，贪心 $epsilon$-展开的负指标数字流最终周期，周期 $P$ 使 $epsilon^P alpha - alpha$ 落在 $bb(Z)[epsilon]$ 中。全正多项式（首一、全实、根全为正）的根可由符号交错法分离，并可由 Sturm 序列可计算地判定；结合辅助函数 $x - sum_j c_j op("log") abs(P_j(x))$ 的下界，可得根的上界。

== 解析数论中的基本估计与未决猜想

设 $Lambda(n)$ 为 von Mangoldt 函数，并记 $ psi(x) = sum_(n <= x) Lambda(n) $、$ theta(x) = sum_(p <= x) op("log") p $。二者只差素数幂的贡献，故 $theta(x) <= psi(x)$。二进区间上的估计来自中心二项式系数的素因子分解：$n < p <= 2n$ 时的素数都整除 $binom(2n, n)$。

#lemma[二进 Chebyshev 估计][设 $2 <= N <= N_1 <= N_2 <= 2N$，则 $ sum_(N_1 <= p <= N_2) op("log") p <= 2 N op("log") 2 $，从而该区间中的素数个数不超过 $ 2 N op("log") 2 / op("log") N $。]

把求和限制在模 $4$ 的剩余类上，得到 $psi_1(x)$ 与 $psi_3(x)$。Chebyshev 的 $30$-进阶梯核给出 $psi$ 的显式上下界，对非主特征 $chi_4$ 的扭转和作除数差分则给出 $ abs(psi_1(y) - psi_3(y)) <= psi(y/7) + psi(y/11) + 4 op("log") y $，由此推出

#theorem[Erdős 的模 $4$ Bertrand 定理][对每个 $n >= 7$，区间 $n < p <= 2n$ 中既有同余于 $1$ 模 $4$ 的素数，也有同余于 $3$ 模 $4$ 的素数。]

阈值不可改进：$6 < p <= 12$ 中没有同余于 $1$ 模 $4$ 的素数，$3 < p <= 6$ 中没有同余于 $3$ 模 $4$ 的素数。

对模 $q$ 的 Dirichlet 特征 $chi$，定义扭转和 $ psi(x, chi) = sum_(n <= x) Lambda(n) chi(n) $。特征正交性把算术级数上的 Chebyshev 和表示为这些扭转和的平均；把 $chi$ 换成它的本原导出特征，至多改变 $2 op("log") q op("log") x$。

#theorem[Pólya–Vinogradov 不等式][设 $d >= 2$，$chi$ 为模 $d$ 的本原特征，则对任意整数 $A < B$，有 $ abs(sum_(A < n <= B) chi(n)) <= C sqrt(d) op("log") d $，其中 $C$ 为绝对常数；对数加权的形式同样成立。]

Vaughan 恒等式把 $Lambda$ 分解为两类可估计的卷积。记 $M_V$、$F_U$ 为 $mu$、$Lambda$ 在 $n <= V$、$n <= U$ 处的截断，$R_V$、$G_U$ 为相应的余项，$ a_(U,V) = M_V * F_U $，$ b_V = bold(1) * R_V $。

#theorem[Vaughan 恒等式][对任意实数 $U, V$，有 $ Lambda = F_U - a_(U,V) * bold(1) + M_V * op("log") + b_V * G_U $，且 $abs(a_(U,V)(d)) <= op("log") d$，$abs(b_V(m)) <= tau(m)$。]

Selberg 的第二个 von Mangoldt 函数 $Lambda_2 = mu * op("log")^2$ 满足 $Lambda_2(n) = (Lambda * Lambda)(n) + Lambda(n) op("log") n$；配合 $Lambda(n)/n$ 的 Mertens 型估计可得

#theorem[Selberg 渐近公式][设 $theta.alt(n) = (Lambda * Lambda)(n) / op("log") n$，则 $ sum_(n <= x) Lambda_2(n) = 2 x op("log") x + cal(O)(x) $，$ sum_(n <= x) (Lambda(n) + theta.alt(n)) = 2 x + cal(O)(x / op("log") x) $。]

解析工具方面，设 $f$ 为 $delta$-分离的实数列，Hilbert 算子 $ (T u)_m = sum_n (f(m) - f(n))^(-1) u_n $ 满足 Montgomery–Vaughan 不等式 $ sum_m (T u)_m^2 <= (pi^2 / delta^2) sum_n u_n^2 $，复数情形与双线性形式同样成立。把 $q$ 次幂按多项式系数展开后，同一不等式给出指数多项式的 $2q$ 次矩估计，应用于素数对数的线性组合即得素数 Dirichlet 多项式的矩界。锯齿函数的 Vaaler 逼近 $ abs(psi^*_J(x) - tilde(B)_1(x)) <= sigma_J(x) $（其中 $sigma_J >= 0$）导出一维 Erdős–Turán 偏差不等式，其常数可取为 $3$；结合截断指数和与加权 Abel 求和，便得到 Vinogradov 的素数指数和估计以及次弧上的消去。

#remark[两个未决猜想][Artin 猜想断言：每个非平方的 $q >= 2$ 都使 $q$ 为模 $p$ 原根的素数 $p <= x$ 的个数与 $x / op("log") x$ 成正比。Hardy–Littlewood 猜想 F 断言：若 $a > 0$、$op("gcd")(a, b, c) = 1$、$a + b$ 与 $c$ 至少一个为奇数，且判别式 $b^2 - 4 a c$ 不是平方，则 $a m^2 + b m + c$ 取无穷多个素数值。]

两者的假设都不可删去：完全平方数至多在一个素数处成为原根，而 $m^2 - 1$ 只在 $m = 2$ 时取素数。

同类的无条件结论还有半窗 $(n \/ 2, n]$ 中的素数：不用素数定理，由中心二项式分解可得该区间内的素数个数随 $n$ 趋于无穷，且 $n >= 29$ 时至少有四个。短区间下界则对指数敏感：非正指数与大于 $1$ 的指数都使下界 $c x^theta / op("log") x$ 失效，而指数 $1$ 的情形由素数定理给出。

另一类工具涉及测度与偏差。在 $[2, infinity)$ 上赋予对数测度 $dif t / t$，则闭区间 $[a, b]$ 的测度为 $op("log")(b / a)$，每个单位对数块 $[e^a, e^(a+1))$ 的测度为 $1$，有限对数测度的集合对包含关系与有限并封闭。借助单位区间上的振荡积分界 $abs(integral_a^(a+1) e^(i gamma u) dif u) <= min(1, 2 / abs(gamma))$，Gallagher 的精化把显式公式中临界线零点之和的控制化为截断高度在每个对数块上为常数时的有限对数测度陈述。

最后，设 $f$ 最终可微、单调递增且为正，若对数增长指数 $eta(f) in (0, 1]$ 与 $eta(f')$ 都存在，则把 $floor(f(1)), floor(f(2)), dots$ 的 $g$ 进制数字依次拼接所得的实数在每个底数 $g >= 2$ 下都正规；恒等函数与平方根函数都是这样的例子。零点密度方面，Carlson–Ingham 估计 $ N(sigma, T) <= C T^((3 - 4 sigma + 2 sigma^2) / (2 - sigma)) (op("log") T)^B $ 表明临界线右侧不存在完全由零点组成的竖直等差数列；短区间方面，$x$ 充分大时 $x < p <= x + x^(21/40)$ 中必有素数。Epstein–Hurwitz zeta 函数则借助单侧高斯 theta 级数的反演公式延拓到半整数极点之外。

== 算术半群、理想计数与四元圆法

设 $G$ 为交换幺半群，带有实值范数 $|dot|$ 与一个素元子集 $P$。若 $|1| = 1$ 且对每个 $p in P$ 有 $|p| > 1$，则每个非单位元都能唯一地写成素元的幂之积，这等价于把元素映到其素因子幂的分解映射为双射。记 $N_G(x)$ 与 $pi_G(x)$ 分别为范数不超过 $x$ 的元素个数与素元个数，$d_t$ 为范数恰为 $t$ 的素元个数。

#definition[算术半群与公理 A][
称这样的三元组为算术半群。若存在常数 $A_0 > 0$、$delta > 0$ 与 $0 <= eta < delta$，使
$ N_G(x) = A_0 x^delta + O(x^eta) quad (x -> infinity), $
则称 $G$ 满足指数为 $delta$ 的公理 A。
]

整数另有以 $b >= 1$ 为基的中心进制：每个整数 $x$ 有唯一的中心余数 $r in (-b/2, b/2]$ 及商 $(x - r)/b$。当 $b >= 3$ 时，由此递归展开中非零数字的个数记作 $d_b(x)$；若 $x = sum_j d_j b^j$ 是以中心数字写成的有限展开，则 $d_b(x)$ 恰为非零 $d_j$ 的个数，例如 $d_3(1) = 1$。

在算术半群上定义 von Mangoldt 函数：若 $g = p^k$（$p in P$，$k >= 1$）则 $Lambda_G(g) = log |p|$，否则为 $0$。置 $psi_G(x) = sum_(abs(g) <= x) Lambda_G(g)$，$theta_G(x) = sum_(abs(p) <= x) log |p|$。对每个 $g$，对它的全部因子求和 $Lambda_G$ 得到 $log |g|$。

#lemma[Abel 分部求和与 Chebyshev 恒等式][
设 $S$ 为有限集，$n: S -> bb(R)$ 为范数，$w: S -> bb(R)$ 为权，$g$ 在 $[a, b]$ 上可微且导数可积，则加权和可写成 $A(b) g(b) - integral_a^b A(t) g'(t) dif t$，其中 $A(t)$ 是范数不超过 $t$ 的部分和。此外
$ sum_(abs(g) <= x) log |g| = sum_(abs(a) <= x) Lambda_G(a) N_G(x / |a|). $
]

公理 A 保证级数 $zeta_G(s) = sum_(g in G) |g|^(-s)$ 在 $op("Re") s > delta$ 上绝对收敛，并且 $zeta_G(s) - (A_0 delta)/(s - delta)$ 可全纯延拓到 $op("Re") s > eta$；在收敛半平面内它等于指数形式的 Euler 乘积，故处处不为零。

#theorem[算术半群的素数定理][
若算术半群 $G$ 满足指数为 $delta$ 的公理 A，则
$ psi_G(x) tilde.eq theta_G(x) tilde.eq x^delta / delta, quad pi_G(x) tilde.eq x^delta / (delta log x). $
此外存在常数 $B_G$，使 $sum_(abs(p) <= x) |p|^(-delta) = log log x + B_G + O(1 / log x)$，并在 $x >= 2$ 上有 $pi_G(x) = O(x^delta / log x)$。
]

#proof[
对数导数的边界条件配合 Wiener–Ikehara 定理给出 $psi_G(x)/x^delta -> 1/delta$；高次素元幂的贡献由 $N_G(sqrt(x)) log x$ 控制，故 $psi_G - theta_G = o(x^delta)$。再对 $theta_G$ 作 Abel 分部求和即得 $pi_G$ 的估计，Mertens 型估计由同一恒等式与部分求和得到。
]

设 $D$ 为 Dedekind 整环，其非零理想对应的商环皆有限。记 $N(I)$ 为非零理想 $I$ 的绝对范数，$N_D(x)$ 与 $pi_D(x)$ 分别为范数不超过 $x$ 的非零理想与高度一素理想的个数。对素理想幂 $A = frak(p)^k$ 令 $Lambda_D(A) = log N(frak(p))$，其余理想取 $0$，并相应定义 $psi_D$ 与 $theta_D$；对 $I = B C$ 求和 $Lambda_D(B)$ 得到 $log N(I)$。若存在 $kappa > 0$、$rho > 0$ 与 $0 <= eta < rho$ 使 $N_D(x) = kappa x^rho + O(x^eta)$，则称 $D$ 满足指数为 $rho$ 的公理 A，此时极限 $kappa_D = lim_(x -> infinity) N_D(x)/x^rho$ 存在且为正。理想 zeta 函数 $zeta_D(w) = sum_(n >= 1) a_D(n) n^(-w)$ 在 $op("Re") w > rho$ 上绝对收敛并等于 $sum_(I != 0) N(I)^(-w)$，在 $w = rho$ 处有留数 $rho kappa_D$ 的单极点并可越过该直线延拓；其 Euler 乘积绝对收敛，故 $zeta_D$ 在 $op("Re") w > rho$ 上不为零。

#theorem[Dedekind 整环的素理想定理][
设 $D$ 满足指数为 $rho$ 的公理 A，则
$ psi_D(x) tilde.eq theta_D(x) tilde.eq x^rho / rho, quad pi_D(x) tilde.eq x^rho / (rho log x). $
此外对 $sigma > rho$ 与任意实数 $t$ 有 $1 <= norm(zeta_D(sigma)^3 zeta_D(sigma + i t)^4 zeta_D(sigma + 2 i t))$，且 $zeta_D$ 的延拓在直线 $op("Re") w = rho$ 上除 $w = rho$ 外不为零。
]

#proof[
把 $zeta_D$ 平移为在 $s = 1$ 处有单极点的 $L$ 级数并作 Abel 求和，得到 $-zeta_D' / zeta_D - 1/(w - rho)$ 连续到闭半平面的边界条件，由 Wiener–Ikehara 定理得 $psi_D(x)/x^rho -> 1/rho$。高次素理想幂的贡献为 $O(N_D(sqrt(x)) log x) = o(x^rho)$，故 $theta_D$ 有同一渐近，再经 Abel 分部求和得到 $pi_D$。
]

#corollary[Mertens 定理][
在上述假设下，
$ sum_(N(frak(p)) <= x) (log N(frak(p))) / N(frak(p))^rho = log x + O(1), quad sum_(N(frak(p)) <= x) N(frak(p))^(-rho) = log log x + C_(D, rho) + O(1 / log x). $
当 $rho < 1$ 时，级数 $sum_frak(p) N(frak(p))^(-1)$ 收敛，其尾部为 $O(X^(rho - 1) / log X)$。
]

有理整数环满足指数为 $1$ 的公理 A，常数为 $1$；数域 $K$ 的整数环满足指数为 $1$ 的公理 A，常数为 Dedekind zeta 函数在 $1$ 处的留数，二者由此重新给出通常的素数定理与 Mertens 定理。反之，域只有一个非零理想，$N_D$ 最终为常数，故不满足任何指数的公理 A。

最后考虑对角四元二次型 $sum_(j=0)^3 a_j x_j^2$，各 $a_j$ 为非零整数，符号任意。令
$ N_w(a, m, Y) = sum_(x in bb(Z)^4, sum_j a_j x_j^2 = m) exp(-(sum_j abs(a_j) x_j^2) / Y^2) $
为带 Gaussian 权的表示数，并令 $theta_b(Y, alpha) = sum_(n in bb(Z)) exp(-n^2 abs(b)/Y^2 + 2 pi i n^2 b alpha)$。Parseval 恒等式给出
$ N_w(a, m, Y) = integral_0^1 (product_(j=0)^3 theta_(a_j)(Y, alpha)) exp(-2 pi i m alpha) dif alpha. $
在有理点 $c/q + beta$ 处对每个因子作 Poisson 变换，展开中出现的对角四元 Kloosterman 和及其逆移位变体满足：任意 $epsilon > 0$ 时 $norm(S(q, a, h, m, 0)) = O(q^(5/2 + epsilon))$，$norm(S^*(q, a, h, m, u)) = O(q^(11/4 + epsilon))$，更精细的形式带有 $gcd(q, abs(m))$ 与各 $gcd(q, abs(a_j))$ 的因子。奇异级数 $frak(S)(a, m) = sum_(q >= 1) q^(-4) S(q, a, 0, m, 0)$ 绝对收敛且为实数，奇异积分 $I(a, m, Y)$ 亦为实数，并满足 $norm(I(a, m, Y)) <= (pi^2 / 2) Y^2 / product_j sqrt(abs(a_j))$；当符号平衡，即 $sum_j op("sgn")(a_j) = 0$ 时，
$ I(a, m, Y) = (pi^2 / 2) Y^2 exp(-abs(m) / Y^2) / product_j sqrt(abs(a_j)). $

#theorem[四元对角二次型的圆法渐近][
对任意 $epsilon > 0$ 与 $theta > 0$，存在常数 $C > 0$，使所有非零整数系数 $a_j$、$Y >= 1$ 与 $m != 0$ 的误差 $abs(N_w(a, m, Y) - op("Re")(I(a, m, Y) frak(S)(a, m)))$ 被 $C$ 乘以一个对 $Y$ 与 $abs(m)$ 只带任意小的幂次损失的量所控制。
]

#proof[
把单位区间按 Farey 分割分解为对称核心与两侧窄条，在有理点处对每个 theta 因子作 Poisson 变换，核心部分给出奇异积分与奇异级数；窄条与尾项由 Kloosterman 和的 Weil–Estermann 型界及带权除数和的界控制，四元的情形使奇异级数绝对收敛。
]

== 圆法中的 Farey 分割、指数和与大筛

记 $norm(beta)$ 为实数 $beta$ 到最近整数的距离，令 $e(alpha) = exp(2 pi i alpha)$。函数 $norm(beta)$ 连续、以 $1$ 为周期并满足三角不等式。记 $kappa(Y, beta)$ 为几何和的截断上界：当 $norm(beta) = 0$ 时等于 $Y$，否则等于 $min(Y, norm(beta)^(-1))$；它关于 $Y$ 单调。

#definition[三角多项式与优弧、劣弧][设 $c : bb(Z) -> bb(C)$，$M in bb(Z)$，$N in bb(N)$。称
$ S_c(M, N; alpha) = sum_(n = M+1)^(M+N) c_n e(n alpha) $
为系数 $c$ 的有限三角多项式，它是连续的 $1$-周期函数。对互素的 $a, q$ 与 $K > 0$，令
$ frak(M)(q, a; K) = lr(\{ alpha in [0, 1) | norm(alpha - a/q) <= (q K)^(-1) \}) $;
令 $frak(M)(Q, K)$ 为 $1 <= q <= Q$ 时所有既约分数对应的优弧之并，并令 $frak(m)(Q, K) = [0, 1) without frak(M)(Q, K)$。]

既约分数的间距满足 $norm(a/q - a'/q') >= (q q')^(-1)$，故当 $K > 2 Q$ 时各优弧两两不交；此时对每个 $alpha in frak(m)(Q, K)$，Dirichlet 逼近定理给出既约逼近 $a/q$，其中 $Q < q <= K$ 且 $abs(alpha - a/q) <= (q K)^(-1)$。

#theorem[Farey 分割][设 $f$ 为连续的 $1$-周期函数，$Q >= 1$。则 $integral_0^1 f(alpha) dif alpha$ 等于以既约分数 $a/q$（$1 <= q <= Q$）为心、以 $1/(q(q+q'))$ 为半径的各 Farey 弧上积分之和，其中 $q'$ 是 $a/q$ 的左邻 Farey 分数的分母。]

#proof[相邻 Farey 分数的间距为 $1/(q q')$，各弧不交且覆盖 $[0, 1]$。]

在每个弧的外侧窄条上，积分可按加性特征 $e(u a^(-1)/q)$ 展开，其中 $a^(-1)$ 为 $a$ 模 $q$ 的逆；展开系数一致有界，其关于 $u < q$ 的绝对值之和不超过 $2 + log q$。若 $abs(alpha - a/q) <= q^(-2)$，则沿等差数列的截断几何和可分块估计：对 $M >= 1$、$Y >= 0$ 有
$ sum_(m = 1)^M kappa(Y, m alpha) <= (3 M/q + 1)(2 Y + 4 q (1 + log q)) $,
而把 $Y$ 换成 $N/m$ 时得到双曲型估计
$ sum_(m = 1)^M kappa(N/m, m alpha) <= (20 N/q + 24 M + 14 q)(1 + log M)(1 + log q) $.

#lemma[线性指数和、Gauss 和与 Kloosterman 和的界][对整数 $A <= B$ 有
$ abs(sum_(k = A+1)^B e(k beta)) <= kappa(B - A, beta) $,
对 $K >= 1$ 有 $abs(sum_(k = 1)^K log k thin e(k beta)) <= log K thin kappa(K, beta)$。记
$ G(q, b, h) = sum_(r = 0)^(q-1) e((b r^2 + h r)/q) $,
则 $abs(G(q, b, h)) <= sqrt(2 q gcd(q, abs(b)))$，而当 $q$ 为奇数且与 $b$ 互素时 $abs(G(q, b, h))^2 = q$。若
$ K(q, chi, A, B) = sum_((a, q) = 1) chi(a) e((A a + B a^(-1))/q) $
为带乘法权 $chi$ 的扭曲 Kloosterman 和，则对素数 $p$ 有 $abs(K(p, chi, A, B)) <= 2 p^(3/4)$，对素数幂模 $p^s$（$s >= 2$）有 $abs(K(p^s, chi, A, B)) <= 4 (p^s)^(3/4)$。]

#proof[几何和的界由等比数列求和以及 $abs(e(beta) - 1) >= 4 norm(beta)$ 得到，对数权和由分部求和得到。Gauss 和的界将和平方后按差变量求和，再用加性特征的有限正交性。Kloosterman 和在素数模的情形用四次矩方法，在素数幂的情形用 Hensel 提升与稳定相。]

Gauss 和按中国剩余定理分解，并满足素数幂递推：若 $p$ 为奇素数且 $p divides.not b$，则 $G(p^(r+2), b, 0) = p G(p^r, b, 0)$；若 $b$ 为奇数且 $r >= 2$，则 $G(2^(r+2), b, 0) = 2 G(2^r, b, 0)$。设符号向量 $epsilon = (1, 1, -1, -1)$，四元 Kloosterman 型和定义为
$ S(q; D, h, m, u) = sum_((a, q) = 1) product_(j = 0)^3 G(q, epsilon_j a D_j^2, h_j) thin e((-m a + u a^(-1))/q) $;
它对中国剩余定理分解具有乘法性，当各 $D_j$ 无平方因子时由素数幂界得到带任意小幂次损失的整体界。

在圆法的解析输入中，位移 Gauss 权的 Poisson 求和占有核心地位：设 $w in bb(C)$ 且 $op("Re") w > 0$，$q >= 1$，$r in bb(Z)$，则
$ sum_(k in bb(Z)) exp(- pi w (q k + r)^2) = 1/(q sqrt(w)) sum_(h in bb(Z)) e(h r/q) thin integral exp(- pi t^2/w) e(h t/q) dif t $,
其右端是以 $e(h r/q)$ 加权的对偶 Gauss 和。另一方面，对 $Y > 0$ 与实数 $m$ 有 Lorentz 型 Fourier 积分
$ integral_(-infinity)^(infinity) exp(- 2 pi i m beta)/(Y^(-4) + 4 beta^2) dif beta = pi/2 thin Y^2 exp(- pi abs(m)/Y^2) $,
把积分截断到 $(-A, A)$（$A > 0$）所引起的误差不超过 $1/(2 A)$。四个平方根因子在符号向量 $(1, 1, -1, -1)$ 下两两配对成上述实 Lorentz 分母。

#theorem[大筛不等式][设 $(alpha_i)$ 为模 $1$ 的 $delta$-良间隔族，$0 < delta <= 1$，$F$ 为 $C^1$ 函数且 $F$ 与 $F'$ 的绝对值可积。则 Gallagher 的 Sobolev–Fourier 不等式断言 $sum_i abs(F(alpha_i))^2$ 不超过 $delta^(-1)$ 乘以 $abs(F)^2 + abs(F')^2$ 在全直线上的积分。取 $F$ 为三角多项式即得
$ sum_i abs(S_c(M, N; alpha_i))^2 <= (N + delta^(-1)) sum_(n = M+1)^(M+N) abs(c_n)^2 $;
对既约分数 $a/q$（$1 <= q <= Q$）求和时，相应上界为 $(N + Q^2) sum_(n = M+1)^(M+N) abs(c_n)^2$。以 $q/phi(q)$ 加权的本原 Dirichlet 特征和的平方平均，以及双线性型的色散界，由同一方法得到。]

#proof[周期余切与余割 Hilbert 不等式给出常数最优的 Sobolev 型估计，代入平滑截断的三角多项式或特征和即可。]

设 $A subset (M, M+N]$ 被 $omega$ 筛到 $Q$，即每个素数 $p <= Q$ 至多除去 $omega(p)$ 个剩余类。Montgomery 的算术大筛给出
$ abs(A) <= (Q^2 + pi N)/L(Q; omega), quad L(Q; omega) = sum_(1 <= q <= Q, mu(q) != 0) product_(p divides q) omega(p)/(p - omega(p)) $,
其基础是方阵模数上指数和平方和的局部下界。取 $A$ 为算术级数中的素数，并利用
$ sum_(1 <= q <= Q, mu(q) != 0, gcd(q, k) = 1) 1/phi(q) > phi(k)/k thin log(Q + 1) $,
即得显式的 Brun–Titchmarsh 上界。

四维 Selberg 筛是筛去含小素因子变量的工具。设 $cal(D)(z, M)$ 为不超过 $z$、无平方因子且与 $M$ 互素的正整数集合，给定局部密度 $g$ 后令
$ w(q) = product_(p divides q) g(p)/(1 - g(p)), quad G(z) = sum_(q in cal(D)(z, M)) w(q) $.
最优权 $lambda_d$ 支撑在 $cal(D)(z, M)$ 上，满足 $lambda_1 = 1$ 与 $abs(lambda_d) <= 1$，且
$ sum_(d_1, d_2 in cal(D)(z, M)) lambda_(d_1) lambda_(d_2) g([d_1, d_2]) = G(z)^(-1) $;
二次型按最大公因数分组后对角化，由此得到抽象的 Selberg $Lambda^2$ 筛上界。在与 $210 M_0$ 互素的无平方因子上，$G(z)$ 不小于 $c_0 (log z)^4$ 乘以一个仅依赖 $M_0$ 的正因子。对四元型 $x_0^2 + x_1^2 - x_2^2 - x_3^2 equiv m mod p$，当 $p$ 为奇素数且不整除 $m$ 时解数为 $p(p^2 - 1)$；至少一个坐标为零的解所占比例 $g_p(m)$ 在 $p >= 11$ 时满足 $0 < g_p(m) < 1$ 与 $g_p(m)/(1 - g_p(m)) >= 4/p$。

#theorem[素数平方的四元表示][存在绝对常数 $C > 0$，使对一切整数 $Y >= 4$ 与 $1 <= abs(m) <= 2 Y^2$，方程
$ p_1^2 + p_2^2 - p_3^2 - p_4^2 = m $
的素数解四元组个数有一致的上界。]

#proof[对 Gauss 权的四元型应用圆法，劣弧由 Kloosterman 型和的界控制，优弧给出带奇异级数的主项；奇异级数在高于一次的素数幂处消失，故可分解为有限素数乘积并有统一上界；最后用四维 Selberg 筛与局部密度的下界筛去含小素因子的变量。]

取 $m = 0$ 并作对称化，得到 Rieger 的四次矩界：满足 $p_1^2 + p_2^2 = p_3^2 + p_4^2$ 的素数四元组个数不超过 $C Y^2/(log Y)^2$。对严格递增的正整除序列，对角四元组的个数不超过 $2 K^2$，而非对角四元组上因子
$ product_(p divides abs(a_(k_2) + a_(l_2) - a_(k_1) - a_(l_1))) (1 + C/p) $
的平均为 $O(K^4)$。

#example[Gauss 圆问题][Jacobi 两平方定理给出 $r_2(n) = 4 sum_(d divides n) chi_4(d)$；于是对 $r >= 0$ 有
$ N(r) = 1 + 4 sum_(j = 0)^infinity (floor(r^2/(4 j + 1)) - floor(r^2/(4 j + 3))) $.]

== 解析数论中的若干基本估计

设 $iota$ 为有限指标集，$f : iota -> bb(R)$，$delta : iota -> bb(R)$ 为正函数。若对任意 $m != n$ 都有 $max(delta(m), delta(n)) <= abs(f(m) - f(n))$，则称 $f$ 被 $delta$ 最小间隔化。记核 $K_f(m, n) = (f(m) - f(n))^(-1)$（$m != n$），并约定对角项为零。

#theorem[加权 Montgomery–Vaughan 不等式][存在绝对常数 $C$，使对被 $delta$ 最小间隔化的 $f$ 及任意复值序列 $(z_n)_(n in iota)$ 有
$ norm(sum_(m in iota) sum_(n in iota) z_m overline(z_n) K_f(m, n)) <= C sum_(n in iota) frac(abs(z_n)^2, delta(n)) $。
双线性形式与实值形式有相应的变体；取 $delta(n)$ 为逐点最小间距便得到单射序列的通常形式，并可推出有限指数和在短区间上的 $L^2$ 均值估计。]

记 $e(t) = exp(2 pi i t)$。对 $k >= 1$ 定义 Weyl 和 $f_k(alpha; P) = sum_(m = 1)^P e(alpha m^k)$、完全模和 $S_k(q, a) = sum_(r = 1)^q e(a r^k / q)$ 与振荡积分 $v_k(beta; P) = integral_0^P e(beta gamma^k) dif gamma$。对整数相位作 $j$ 重前向差分，可将指数和的 $2^j$ 次幂化为 $2^j$ 个平移指数和之积的实部，这是下面估计的来源。

#lemma[Weyl 不等式][设 $k >= 2$，既约分数 $a/q$ 满足 $abs(alpha - a/q) <= q^(-2)$。则对任意 $epsilon > 0$ 存在只依赖于 $k$ 与 $epsilon$ 的常数 $C$，使
$ abs(f_k(alpha; P)) <= C P^(1 + epsilon) (q^(-1) + P^(-1) + q P^(-k))^(2^(1 - k)) $，
完全模和 $S_k(q, a)$ 满足同一形式的幂次节省。]

在主弧 $alpha = a/q + beta$ 上，Euler–Maclaurin 局部逼近给出 $f_k(a/q + beta; P) = q^(-1) S_k(q, a) v_k(beta; P) + O(q (1 + abs(beta) P^k))$，而 van der Corput 估计给出 $abs(v_k(beta; P)) <= min(P, 2 abs(beta)^(-1/k))$。

对 $s, k$ 与 $X >= 1$，以 $J_(s,k)(X)$ 记满足 $sum_(i = 1)^s x_i^j = sum_(i = 1)^s y_i^j$（$1 <= j <= k$）且全部坐标属于 $lr(\{1, ..., floor(X)\})$ 的整数解 $(x, y)$ 的个数。把所有坐标同时平移给出齐次解集之间的双射，非齐次计数不超过齐次计数，而对角解给出 $floor(X)^s <= J_(s,k)(X)$。

#theorem[Vinogradov 均值定理][设 $k >= 1$ 且 $s >= k(k+1)/2$。则对任意 $epsilon > 0$ 存在 $C > 0$，使对一切 $X >= 1$ 有
$ J_(s,k)(X) <= C X^(2s - k(k+1)/2 + epsilon) $。
带目标平移的计数与中心区间上的计数满足同样的界；而当 $s < k(k+1)/2$ 且 $epsilon < k(k+1)/2 - s$ 时，这样的统一界不成立。]

以 $R_(s,k)(N; P)$ 记 $N$ 在 $lr(\{1, ..., P\})^s$ 中表为 $s$ 个 $k$ 次幂之和的表示数；当 $N < P^k$ 时截断不改变表示数。用 Farey 分割把 $R_(s,k)(N; P)$ 表为 $integral_0^1 f_k(alpha; P)^s e(-N alpha) dif alpha$ 的主弧与次弧两部分，结合 Weyl 不等式与上述均值估计，可得 $k >= 2$ 且 $s >= 2k 2^k$ 时 $R_(s,k)(N; P)$ 关于 $N$ 的一致上界。

#corollary[Hilbert–Waring 定理][对每个 $k >= 1$ 存在最小的 $g(k) >= 1$，使每个自然数都是 $g(k)$ 个自然数的 $k$ 次幂之和。]

这是把上述一致上界与 Shnirel'man 的加法基定理相结合的结果。具体地，$g(1) = 1$，$g(2) = 4$；而 $k = 0$ 时零次幂恒为 $1$，有限项之和只能是项数本身，故结论不成立。

对绝对收敛的 Dirichlet 级数 $L(a, s) = sum_(n >= 1) a_n n^(-s)$，一次积分的 Cesàro–Perron 公式给出
$ sum_(n <= x) a_n (x - n) = frac(1, 2 pi) integral_(-infinity)^infinity L(a, c + i t) frac(x^(c + i t + 1), (c + i t)(c + i t + 1)) dif t $（$c > 0$），
在高度 $T$ 处截断的误差为 $O(x^(c+1) T^(-1) sum_(n >= 1) abs(a_n))$；当 $abs(a_n) <= M$ 时，步长为 $h$ 的差商在误差 $O(h + 1)$ 内还原未加权的部分和。

取 $c > 0$ 使 $zeta$ 在区域 $1 - c / (log(abs(op("Im") s) + 3) + 2) < op("Re") s$ 内无零点。该区域同胚于开右半平面，故 $log((s - 1) zeta(s))$ 在其上有全纯分支，由此定义复幂 $zeta(s)^w$，并有对 $abs(w) <= 1$ 一致的 Borel–Carathéodory 型增长估计。Hankel 围道恒等式 $frac(1, 2 pi i) integral_(cal(H)) e^u u^(-z) dif u = frac(1, Gamma(z))$ 给出这些幂的局部展开。称 $L(a, s)$ 具有性质 $P(w; c_0, delta, M)$，若在 $op("Re") s > 1$ 上有 $L(a, s) = zeta(s)^w G(s)$，且 $G$ 在区域 $1 - c_0 / (1 + max(0, log(abs(op("Im") s)))) <= op("Re") s$ 上全纯并满足相应的增长界。

#theorem[Selberg–Delange 定理][设 $abs(w) <= 1$，$L(a, s)$ 具有性质 $P(w; c_0, delta, M)$，且 $abs(a_n) <= M_a$。则对任意 $J$ 存在常数 $C > 0$，使对 $x >= 3$ 一致地有
$ sum_(n <= x) a_n = x (log x)^(w - 1) lr(( sum_(j = 0)^J frac(mu_j, (log x)^j) + O((log x)^(-J - 1)) )) $，
其中 $mu_j = kappa_j / Gamma(w - j)$，而 $kappa_j$ 是全纯函数 $G(s) ((s - 1) zeta(s))^w / s$ 在 $s = 1$ 处的第 $j$ 个 Taylor 系数。]

证明先把 Cesàro–Perron 积分的积分线移入无零点区域，用 Hankel 围道计算 $zeta(s)^w$ 的贡献并在 $s = 1$ 处展开 $G$，余项由 Taylor 估计控制，最后以差商还原未平滑的部分和。同一论证先给出 Cesàro 型渐近展开，其系数与上式系数由递推 $mu_(j + 1) = 2 mu^I_(j + 1) + (w - j - 1) mu^I_j$ 相联系。取 $G = 1$ 时，$w = 1$ 给出 $mu_0 = 1$，而 $w = 0$ 时 $mu_0 = 1 / Gamma(0) = 0$。

设 $chi$ 为模 $q$ 的本原非主特征。de la Vallée Poussin 型无零点区域、实特征的二次域实现以及 Siegel 关于实零点的下界相结合，给出经典的 $L(s, chi)$ 无零点区域：存在绝对常数 $c_0 > 0$，使零点都落在一条由 $q$ 与 $abs(op("Im") s)$ 的对数控制的边界之外；对 $q <= (log x)^A$ 由此得到多对数型的无零点带。

#theorem[Siegel–Walfisz 定理][对任意 $A > 0$ 存在常数 $c, C > 0$，使对 $x >= 2$、$1 <= q <= (log x)^A$ 及与 $q$ 互素的剩余类 $a$，有
$ abs(psi(x; q, a) - frac(x, phi(q))) <= C x exp(-c sqrt(log x)) $。]

同一估计对素数的对数加权和以及带非主特征扭曲的 Chebyshev 和成立。若 $a$ 与 $q$ 不互素，则相应的级数中至多出现整除 $q$ 的素数，渐近式失效，故互素条件不可省略。偶本原特征在 $s = 0$ 处有平凡零点，说明这类无零点结论不能延伸到虚轴上。

== 算术函数的卷积代数与渐近性质

#definition[算术函数与卷积][设 $R$ 为交换环。算术函数是满足 $f(0)=0$ 的函数 $f: bb(N) -> R$，其 Dirichlet 卷积为 $(f * g)(n) = sum_(d divides n) f(d) g(n/d)$。称 $f$ 为乘性的，若 $f(1)=1$ 且对互素的 $m,n$ 有 $f(m n)=f(m)f(n)$；去掉互素条件即得完全乘性函数。把乘法换成加法，即得加性函数与完全加性函数，后者只在非零自变量上要求等式，否则函数必恒为零。]

完全乘性函数等同于由 $bb(N)$ 到 $R$ 的保零幺半群同态，其值由素数决定；完全加性函数满足 $f(n) = sum_(p divides n) v_p(n) f(p)$，其中 $v_p(n)$ 是 $n$ 中素数 $p$ 的指数。恒等函数、$zeta$ 函数、Liouville 函数与各次幂函数都是完全乘性的，Möbius 函数则不是。乘性函数在卷积下构成单位群的子群，其逆仍为乘性函数；若 $f$ 完全乘性，其卷积逆是 $mu$ 与 $f$ 的逐点乘积。完全加性函数 $D$ 给出的逐点乘法是卷积代数上的导子，其形式对数导数把卷积乘积化为和；取 $D$ 为对数函数时，$zeta$ 的形式对数导数正是 von Mangoldt 函数。

#theorem[完全乘性的刻画][设 $f$ 为乘性算术函数。则下列条件等价：$f$ 完全乘性；对每个素数 $p$ 及 $k in bb(N)$ 有 $f(p^k)=f(p)^k$；逐点乘法 $g |-> f g$ 保持 Dirichlet 卷积；对每个素数 $p$，Bell 级数 $B_p(f)(X) = sum_(k>=0) f(p^k) X^k$ 满足 $(1-f(p)X) B_p(f)(X)=1$。]

#proof[素数幂上的等式由归纳得到。Bell 级数把卷积映为形式幂级数的乘法，故后两个条件都归结为 $f(p^k)$ 所满足的几何型递推。]

Cohen 的直接因子对推广了 Möbius 反演。称正整数集合对 $(P,Q)$ 为直接因子对，若二者对互素乘积及因子封闭，且每个正整数唯一地写成 $n=a b$，其中 $a in P$，$b in Q$。记 $1_P$ 为 $P$ 的示性函数，并令 $mu_P = 1_P * mu$。

#theorem[广义 Möbius 反演][对任意直接因子对 $(P,Q)$ 有 $mu_P * 1_Q = 1$。因此对交换环上的算术函数 $f,g$，有 $f = g * 1_Q$ 当且仅当 $g = f * mu_P$。]

#proof[由 $1_P * 1_Q = zeta$ 及 $zeta * mu = 1$ 得到正交关系，再对卷积等式作代数变形。]

除数函数 $tau(n)$ 的平均阶来自双曲方法。把格点 $x y <= t$ 按乘积分组，得到恒等式 $sum_(n<=t) tau(n) + floor(sqrt(t))^2 = 2 sum_(x<=floor(sqrt(t))) floor(t/x)$，再用调和数余项 $0 <= sum_(n<=N) 1/n - log N - gamma <= 1/N$ 估计误差。

#theorem[除数和的渐近][存在常数 $C>0$，使 $abs(sum_(n<=t) tau(n) - t log t - (2gamma-1)t) <= C sqrt(t)$，并且 $abs(sum_(n<=t) tau(n)/n - (log t)^2/2 - 2gamma log t) <= C$。同一方法适用于一般的卷积，并可推广到数域的理想算术函数；取有界权时可得 $sigma_1$ 的平均值 $pi^2 x^2/12$ 与 $phi$ 的平均值 $3 x^2/pi^2$，误差为 $O(x log x)$。]

#proof[在双曲线上把格点分成两块并交换求和次序，两块的主部分别给出两个对数项，余项由上述调和数估计控制。]

逐点估计给出另一幅图景：$Omega(n) <= log n / log 2$，而 $omega(n)$ 与 $log tau(n)$ 的正确阶都是 $log n / log log n$。称 $n$ 为高合数，若每个更小的正整数 $m$ 都满足 $tau(m)<tau(n)$。Wigert–Ramanujan 定理给出最大阶：对任意 $epsilon>0$，当 $n->infinity$ 时 $tau(n) <= 2^((1+epsilon) log n / log log n)$，且存在任意大的高合数 $h$ 使 $2^((1-epsilon) log h / log log h) <= tau(h)$。特别地 $log tau(n) = o(log n)$，从而 $tau(n) = n^(o(1))$。

Euler 函数及其推广共享乘性结构。Cai 的广义欧拉函数 $phi_e(n)$ 计数不超过 $floor(n/e)$ 且与 $n$ 互素的整数，满足 $phi_e(n) = sum_(d divides n) mu(n/d) floor(d/e)$，并在 $e=3,4,6$ 时有借助 Jacobi 符号的显式公式。Alder 函数 $A_2(n)$ 计数同时使 $r$ 与 $2r+1$ 与 $n$ 互素的剩余类，在素数幂上取值为 $2^(c-1)$（$p=2$）或 $(p-2)p^(c-1)$（$p$ 为奇素数）。Jordan 函数满足 $J_k * zeta = "pow"_k$，Dedekind 函数 $psi_k$ 与平方指示函数的卷积为 $sigma_k$，而 $J_k$ 与 $psi_k$ 的逐点乘积是 $J_(2k)$。Carmichael 函数 $lambda$ 是模 $n$ 的单位的公共指数，它在素数幂上的取值可显式写出，并满足 $lambda(lambda(n)) divides lambda(phi(n))$ 以及 $lambda(phi(n)) divides lambda(lambda(n)) phi(n)/lambda(n)$。迭代欧拉函数则逐次乘上素因子对应的 $1-1/p$，一旦超过 $1$ 便每步至少减半。

#theorem[Menon 恒等式及其推广][对正整数 $n$ 与交换环 $R$ 上的函数 $f$，有 $sum_(1<=a<=n, gcd(a,n)=1) f(gcd(a-1,n)) = sum_(d divides n) (phi(n)/phi(d)) (mu*f)(d)$。取 $f(d)=d$ 即得 $sum_(1<=a<=n, gcd(a,n)=1) gcd(a-1,n) = phi(n) tau(n)$。]

#proof[单位群按最大公因数作用在剩余类上，其轨道与 $n$ 的正因数一一对应；由轨道计数与 Burnside 引理得到各项的数目，再按 $d$ 分组求和。]

线性同余发生器 $x |-> a x + c$ 在模 $m$ 的剩余类上迭代。Hull–Dobell 定理断言它从每个种子出发都有满周期 $m$，当且仅当 $gcd(c,m)=1$，$a-1$ 被 $m$ 的每个素因子整除，且当 $4 divides m$ 时 $4 divides a-1$；此时一步迭代是双射，逆映射为 $y |-> a^(-1)(y-c)$。

概率方法给出更精细的分布。Erdős–Kac 定理断言，对任意实数 $t$，区间 $1<=n<=x$ 中满足 $omega(n)-log log x <= t sqrt(log log x)$ 的整数所占比例趋于标准正态分布函数 $Phi(t)$；同一方法还给出加权和 $sum_(p divides n, p>=3) log log p$ 以及 $omega(phi(n))$ 的高斯律，其中心与尺度分别为 $(log log x)^2/2$ 与 $(log log x)^(3/2)/sqrt(3)$。Littlewood 的振荡定理断言 Chebyshev 函数 $theta(x) = sum_(p<=x) log p$ 在两个方向上都以 $sqrt(x) log log log x$ 的量级偏离 $x$，而与素数定理等价的 $sum_(n<=N) mu(n)/n -> 0$ 则给出 Ramanujan 三角级数的收敛。

其余结构同样由乘法性刻画。固定长度的有序非平凡分解长度不超过 $Omega(n)$，达到该长度时恰为有序素数分解，其个数是素数指数的多项式系数。$k$-完全数满足 $sigma_1(n)=k n$；$k$-分层数允许把正因数分成 $k$ 个等和的块；实用数则要求其因数的子集和覆盖从 $0$ 到 $sigma_1(n)$ 的全部整数。$b$ 进制数字和在 $n<b$ 时等于 $n$，且 $n$ 与其数字和模 $b-1$ 同余。Euler 定理在模数无平方因子时无需互素假设：$m^(phi(n)+1) equiv m$ 模 $n$。Erdős 关于连续整数 $n-k$ 的素因子个数以及 $tau(n+k)$ 的一致上界的几个猜想，仍以未解决问题的形式给出。

== 算术函数的乘法结构与若干变体

设 $R$ 为交换环。取值于 $R$ 的算术函数在 Dirichlet 卷积 $(f * g)(n) = sum_(d divides n) f(d) g(n/d)$ 下构成交换环，其单位元 $delta$ 满足 $delta(1) = 1$ 而在其余处为 $0$。若 $h$ 完全乘法，则逐点乘 $f mapsto f dot h$ 是该环的自同态；对完全加法的权 $w$，$D_w : f mapsto f dot w$ 是环的导子，取 $w = log$ 时得到 $D_(log)(zeta) = Lambda * zeta$。乘法函数在 $f(1)=1$ 时有唯一的卷积逆，且逆仍为乘法函数。

移位素数幂函数 $phi^+(n) = product_(p divides n) (phi(p^(v_p(n))) + 1)$ 与 $sigma^+(n) = product_(p divides n) (sigma(p^(v_p(n))) + 1)$ 亦为乘法函数，对 $n > 1$ 有 $sigma(n) < sigma^+(n) < 2^(omega(n)) sigma(n)$。

#proposition[扭曲与 Möbius 反演][若 $h$ 完全乘法，则 $(f * g) dot h = (f dot h) * (g dot h)$；因而 $f * (zeta dot h) = g$ 当且仅当 $f = g * (mu dot h)$。]

#theorem[Piltz 因子函数][令 $d_k = zeta^(ast k)$，则 $d_k(n)$ 是乘积为 $n$ 的有序 $k$ 元组的个数。$d_k$ 为乘法函数，$d_(k+1)(p^alpha) = binom(alpha + k, k)$，且对 $k >= 1$、$x >= 1$ 有 $ sum_(n <= floor(x)) d_k(n) <= 3^(k-1) x (log(2x))^(k-1) $。]

与之平行，MacMahon 的非平凡因子函数 $c_L = (zeta - delta)^(ast L)$ 计数 $n$ 的长度为 $L$ 的有序非平凡因子分解，并满足
$ c_L(n) = sum_(k=0)^L (-1)^k binom(L, k) product_(p divides n) binom(v_p(n) + L - k - 1, v_p(n)) $。
Kalmár 函数 $f$ 是有序因子分解的总数，由 $f(1) = 1$ 与 $f(n) = sum_(m divides n, m < n) f(m)$ 唯一确定，且 $f(p^c) = 2^(c-1)$，在平方自由数上取有序 Bell 数。

#theorem[素因子和与素数分拆][设 $B(n) = sum_(p divides n) v_p(n) p$，$beta(n) = sum_(p divides n) p$。则 $B$ 完全加法，$beta$ 加法且 $beta(n) <= B(n) <= n$，其中 $B(n) = n$ 当且仅当 $n$ 为素数或 $n = 4$。记 $kappa(m)$ 为 $m$ 分拆成素数的方案数，则 $lr(\{ n >= 1 | B(n) = m \})$ 与这些分拆一一对应，并且 $ log kappa(m) tilde.eq 2 pi sqrt(m / (3 log m)) $。]

#theorem[Euler 函数的两类变体][Schemmel 函数 $S_k(n)$ 是模 $n$ 下使 $a, a+1, dots, a+k-1$ 均为单位的剩余类个数。它是乘法函数，$S_k(p^r) = p^(r-1)(p-k)$，故 $S_k(n) > 0$ 当且仅当 $n != 0$ 且 $n$ 的每个素因子都大于 $k$。Nagell 函数 $theta(n, k)$ 是模 $k$ 下使 $x$ 与 $n - x$ 均为单位的剩余类个数，它对模数互素乘法，$theta(n, p^e) = p^(e-1) cases(p - 1 & "若" p divides n, p - 2 & "否则") $；对 $k != 0$，$theta(n,k) = 0$ 当且仅当 $k$ 为偶数而 $n$ 为奇数。]

#theorem[无幂因子数的计数][设 $Q_k(X)$ 为不超过 $X$ 且不被任何素数的 $k$ 次幂整除的正整数个数，$k >= 2$。则 $ Q_k(X) = X / zeta(k) + O(X^(1/k)) $，从而这类数的密度为 $1/zeta(k)$；其示性函数的 Dirichlet 级数为 $ sum_(n >= 1) mu^((k))(n) n^(-s) = zeta(s)/zeta(k s) $（$s > 1$）。猜想余项可改进为 $O(x^(1/(2k) + epsilon))$。]

在倒数方向，$sigma_(-1)(n) = sum_(d divides n) 1/d = sigma_1(n)/n$ 是乘法函数，其各阶矩之和均不超过 $C_k N$。Euler 函数超乘法，即 $phi(a) phi(b) <= phi(a b)$，由此得到 Landau 界 $sum_(l=1)^N 1/phi(l) <= 4 log(e N)$。

Ramanujan 和由 Kluyver 公式 $c_n(m) = sum_(d divides op("gcd")(n, m)) d mu(n/d)$ 给出，它等于本原 $n$ 次单位根上的指数和，并满足 $ zeta(s) sum_(i >= 1) c_i(n)/i^s = sum_(d divides n) d^(1-s) $（$s > 1$）。级数 $sum_k mu(k)/k = 0$ 收敛当且仅当对每个 $m >= 1$ 有 $sum_n c_n(m)/n = 0$。

对加法函数，Turán–Kubilius 不等式给出 $ sum_(n <= N) norm(f(n) - A_f(N))^2 <= 118 N B_f(N) $，其中 $A_f$、$B_f$ 分别为素数幂上 $f(q)/q$ 与 $norm(f(q))^2/q$ 的和。Saffari 的渐近展开断言，对每个 $r$ 有 $ sum_(k <= n) omega(k) = n log log n + B n + sum_(j=1)^r c_j n/(log n)^j + O(n/(log n)^(r+1)) $。

在条件性结果方面，若 Riemann 假设不成立，则存在任意大的巨量过剩数违反 Robin 不等式。Bombieri–Vinogradov 定理给出 $pi(y; q, a)$ 对 $q <= sqrt(x)/(log x)^B$ 的一致逼近，并推出 Halberstam 的二阶矩估计 $ sum_(p <= T) (omega(p-1) - log log T)^2 <= C T log log T / log T $。

设 $b >= 2$，记 $P_b(n)$ 为 $n$ 的 $b$ 进制数位之积。则 $P_b(n) <= n$，且当 $n >= b$ 时严格小于 $n$；$P_b(n) = 0$ 当且仅当 $n$ 的某个数位为 $0$，其素因子都小于 $b$。反复迭代 $P_b$ 直至落入 $lr([0, b))$，所需步数称为 $b$ 进制乘性持久性，终值称为乘性数字根；后者是 $P_b$ 的不动点，且迭代过程在到达它之前的每一步都严格下降。

称 $n$ 为 $k$-近完全数，若存在由 $k$ 个真因子组成的集合 $S$ 使 $sigma_1(n) = 2n + sum_(d in S) d$；称 $n$ 为怪数，若它过剩而其过剩量不能表为互异真因子之和。在 $sigma_1(n) < 3n$ 的前提下，$n$ 为怪数当且仅当它过剩且对任何 $k$ 都不是 $k$-近完全数。$70$ 是最小的怪数，也是最小的原始怪数；若 $n$ 为怪数而 $p > sigma_1(n)$ 为素数，则 $n p$ 仍为怪数。

#theorem[真因子和与粗糙数][真因子和 $s(n) = sigma_1(n) - n$ 满足 $s(m p) = p s(m) + sigma_1(m)$（$p divides.not m$）与 $sum_(n <= x) s(n)/n <= x$。若集合 $A$ 的渐近密度为零，则其原像 $s^(-1)(A)$ 仍密度为零，这已对单点集 $A = lr(\{k\})$（$k != 1$）证明。素因子全大于 $w$ 的整数在 $lr([1, x])$ 中所占比例，当 $w$ 趋于无穷时趋于零。]

此外，当 $n$ 为正偶数时，$bb(Q)^times$ 模 $n$ 次幂子群的每个陪集有唯一的 $n$-无幂整数代表；$n = 2$ 时它就是平方自由部分。

尚未解决的问题包括：十进制乘性持久性是否至多为 $11$；原始怪数的无穷性（$70$ 是最小者）；支撑在 $r$ 次幂上的算术函数的 floor 和的余项；以及关于 $sigma_2$ 与 $sigma_0$ 的移位卷积恒等式。

== 算术函数的乘法结构、酉卷积与均值

设 $R$ 为含零的交换幺半群。取值于 $R$ 的算术函数 $f$ 称为强乘法的，如果它是乘法的，并且对任意素数 $p$ 与正整数 $k$ 都有 $f(p^k) = f(p)$。

#definition[强乘法函数与无平方因子核][
对非零整数 $n$，记 $"rad"(n) = product_(p divides n) p$ 为 $n$ 的无平方因子核，并约定 $"rad"(0) = 0$。把 $n$ 映到 $"rad"(n)$ 的算术函数本身是强乘法的。
]

#theorem[强乘法函数的刻画][
取值于含零交换幺半群的算术函数 $f$ 是强乘法的，当且仅当对每个非零 $n$ 有 $f(n) = product_(p divides n) f(p)$。等价地，$f$ 在非零整数上只通过 $"rad"(n)$ 依赖 $n$；两个强乘法函数相等当且仅当它们在所有素数上取值相同。强乘法性对逐点乘法、逐点自然数幂以及到任意半环的典范嵌入都封闭。
]
#proof[由唯一分解把 $n$ 写成互素素数幂之积，乘法性把 $f(n)$ 化为各素数幂取值之积，再去掉幂指数；反向只需验证素数幂处的取值。]

正实值乘法函数的对数部分和可以按素数幂展开：一般乘法函数得到线性素数项与高次素数幂修正项，而强乘法性使修正项全部消失。

#theorem[对数求和恒等式][
设 $f$ 为正实值强乘法算术函数，$n >= 1$。则
$ sum_(k=1)^n log f(k) = sum_(p <= n) floor(n / p) log f(p) $，
其中右端对不超过 $n$ 的素数求和。记前 $n$ 个值的几何均值为 $G_n(f)$，则 $n log G_n(f)$ 等于同一右端。
]
#proof[对每个 $k <= n$ 按 $f(k)$ 的素因子展开并交换求和次序；素数 $p$ 的贡献恰为 $floor(n/p)$ 个 $log f(p)$。]

与 Dirichlet 卷积平行的一套代数由酉因子给出。对 $n >= 1$，称 $d$ 为 $n$ 的酉因子，若 $d divides n$ 且 $d$ 与 $n / d$ 互素；记其集合为 $cal(D)^*(n)$。

#definition[酉卷积][
酉因子与 $n$ 的素因子集合的子集一一对应，因而其个数为 $2^(omega(n))$，而素数幂 $p^k$ 的酉因子只有 $1$ 与 $p^k$。两个算术函数的酉卷积定义为
$ (f ast_u g)(n) = sum_(d in cal(D)^*(n)) f(d) g(n / d) $。
]

在交换半环上酉卷积满足结合律与交换律，并保持乘法性；在无平方因子整数上它与 Dirichlet 卷积一致。酉 Möbius 函数 $mu^*(n) = (-1)^(omega(n))$ 是它的反演核：$g = f ast_u zeta$ 当且仅当 $f = g ast_u mu^*$。由此得到酉除数幂和 $sigma_k^*$ 在 $p^r$ 处取值 $p^(k r) + 1$，酉欧拉函数满足 $phi^* = "id" ast_u mu^*$，在 $p^r$ 处取值 $p^r - 1$，一般地 $phi^*(n) = product_(p divides n) (p^(v_p(n)) - 1)$。

因子个数本身满足经典的最佳阶上界。

#theorem[Wigert 上界][
记 $tau(n)$ 为 $n$ 的正因子个数。对任意 $epsilon > 0$，当 $n$ 充分大时有
$ tau(n) < 2^((1 + epsilon) log n / log log n) $。
同一估计对任意分解 $n = a b$ 的乘积 $tau(a) tau(b)$ 一致成立。
]
#proof[取阈值 $X$，按素数幂是否超过 $X$ 把因子计数拆成两部分：小素数部分用乘法结构估计，大素数部分用因子个数不超过 $2^(floor(X))$ 控制，再优化 $X$ 的选取。]

有限集合 $S$ 称为因子封闭的，若 $0 in.not S$ 且 $S$ 对整除关系向下封闭；初始区间与一个整数的全部因子集合都是因子封闭的。对因子封闭的 $S$，整除关联矩阵是上三角的，行列式为 $1$，由此得到公因子矩阵的分解。

#theorem[Smith–Mansion–Apostol 行列式公式][
设 $S$ 为因子封闭的有限集，$f$ 为取值于交换环的算术函数。则
$ det (f(op("gcd")(x, y)))_(x, y in S) = product_(d in S) (f ast mu)(d) $。
特别地，$det (op("gcd")(x, y)^k)_(x,y in S) = product_(d in S) J_k(d)$，而 $k = 1$ 时右端为 $product_(d in S) phi(d)$。最小公倍数矩阵有相应的公式，其第 $d$ 个因子为 $phi(d) product_(p divides d) (-p)$。
]
#proof[把 $f$ 写成 $f = (f ast mu) ast zeta$，于是公因子矩阵分解为整除关联矩阵的转置、对角阵与整除关联矩阵之积，取行列式即可。]

实指数除数幂和 $sigma_s(n) = sum_(d divides n) d^s$ 对每个实数 $s$ 都是乘法函数，并满足次乘法性 $sigma_s(m n) <= sigma_s(m) sigma_s(n)$ 与缩放下界 $m^s sigma_s(n) <= sigma_s(m n)$；当 $s > 1$ 时有 $sigma_(-s)(n) <= zeta(s)$。正整数 $s$ 称为平方满的，若其每个素因子的重数至少为 $2$；每个正整数唯一地分解为互素的平方满部分与无平方因子部分。若 $B(n)$ 与 $beta(n)$ 分别表示素因子按重数求和与不同素因子求和，则差 $B(n) - beta(n)$ 只依赖平方满部分，对平方满的 $s$ 有 $4 (B(s) - beta(s))^2 <= 9 s$，等号在 $s = 16$ 时成立。

正整数 $n$ 称为 Zumkeller 数，若其正因子可以分成和相等的两部分。区间覆盖论证表明每个小于 $2^k$ 的整数都是 $1, 2, dots, 2^(k-1)$ 的子集和，由此推出：若 $p$ 为奇素数且 $p <= 2^(k+1) - 1$，则 $2^k p$ 是 Zumkeller 数；与 Zumkeller 数 $n$ 互素的正整数 $w$ 使 $n w$ 仍为 Zumkeller 数。

均值方面，称复值算术函数 $f$ 有均值 $M$，若 $lim_(x -> infinity) (1/x) sum_(n <= x) f(n) = M$。若乘法函数 $f$ 满足 Wintner 的两个素数和条件，则 $sum_n abs((f ast mu)(n)) / n$ 收敛，且 $f$ 的均值等于该级数；无平方因子整数的示性函数均值为 $6 / pi^2$。欧拉函数的部分和满足 $sum_(n <= N) phi(n) = (3 / pi^2) N^2 + O(N log N)$，沿倍数 $Q n$ 的部分和则具有二次阶的上下界。

最后，设 $c$ 为素数上的实值权，强加性函数 $f(n) = sum_(p divides n) c(p)$ 是指只对不同素因子求和的函数。其截断 $f_y(n) = sum_(p divides n, p <= y) c(p)$ 与 $f$ 的差可由大素因子个数的对数界控制；离散 Slutsky 扰动与均值—尺度转移引理表明，若截断在 $1 <= n <= floor(x)$ 上服从标准正态极限律，且截断阈值增长慢于 $x$ 的任意正幂，则 $f$ 本身服从同一极限律。移位素数方面，由满足 $p - 1 divides n$ 的素数 $p$ 组成的集合的基数 $omega^*(n)$ 不超过 $tau(n)$，其二阶矩可由倒最小公倍数和给出上界。

== 除数链分拆、Cohen–Ramanujan 和与超丰数

设 $p$ 是 $n$ 的一个分拆，把它的部件按递减次序排成 $a_1 >= a_2 >= dots >= a_r$。若对每个 $i$ 都有 $a_(i+1) divides a_i$，则称 $p$ 为#emph[除数链分拆]；若部件两两不同，则称为#emph[互异除数链分拆]；互异除数链分拆若不含部件 $1$，则称为#emph[严格除数链分拆]。记 $f(n)$、$a(n)$、$b(n)$ 分别为 $n$ 的这三类分拆的个数，并记 $A(x) = sum_(1 <= n <= floor(x)) a(n)$，$B(x) = sum_(1 <= n <= floor(x)) b(n)$。单部件分拆总是除数链分拆，故 $f(n) >= 1$；对素数 $p$ 有 $b(p) = 1$。

#proposition[除数链分拆的递推][对每个 $n >= 1$，
$ f(n) = sum_(d divides n) f(n/d - 1), quad b(n) = sum_(d divides n, d > 1) b(n/d - 1), quad a(n) = sum_(d divides n) b(n/d - 1), $
并且 $a(n) = b(n) + b(n - 1)$，$A(x) = B(x) + B(x - 1) + 1$。]

#proof[按最小部件 $d$ 分类：把各部件除以 $d$ 得到最小部件为 $1$ 的链，再删去一个 $1$，即得 $n/d - 1$ 的除数链分拆；反之，在链上添加一个 $1$ 再乘以 $d$ 即还原。后两个等式按是否含有部件 $1$ 分类。]

特别地，$f$ 在 $n >= 1$ 上严格递增。解析上令 $F(z) = sum_(n >= 0) f(n) z^n$（$norm(z) < 1$）。把递推按 $d = 1$、$d = 2$ 与 $d >= 3$ 拆开，得到函数方程 $(1 - z) F(z) = 1 + z^2 F(z^2) + G(z)$，其中 $G(z) = sum_(d >= 0) z^(d+3) F(z^(d+3))$。又有精确分解 $z^2 F(z) = B(z) R(z)$，其中 $B$ 是二元分拆的生成函数；比值级数 $R$ 在主弧上一致收敛到一个两侧乘性 $2$-周期因子，而在次弧上的积分贡献相对主项可以忽略。控制 $f(n)$ 增长的主项是
$ M(x) = frac(("log" x - "log"("log" x))^2, 2 "log" 2) + lr(( -frac(1, 2) + frac(1 + "log"("log" 2), "log" 2) )) "log" x - frac("log"("log" 2), "log" 2) "log"("log" x). $

#theorem[Erdős–Loxton 渐近公式][存在连续的 $1$-周期函数 $V : bb(R) -> bb(R)$，使得
$ "log" f(n) = M(n) + V(frac("log" n - "log"("log" n), "log" 2)) + o(1) quad (n -> infinity). $]

#proof[用 Cauchy 公式在圆周 $norm(z) = exp(-t)$ 上提取系数：主弧上的周期因子给出 $V$，次弧积分由上述衰减估计控制；再取 $t$ 为 $n$ 的函数并作半步匹配，即得所需误差。]

无条件地有 $"log" f(n) - M(n) = O(("log"("log" n))^2)$，因而 $"log" f(n) tilde.eq ("log" n)^2 / (2 "log" 2)$。此外不存在非零的线性漂移：对任何 $c_1 != 0$ 与 $1$-周期函数 $V_0$，$"log" f(n)$ 不可能等于 $M(n) + c_1 ("log" n - "log"("log" n)) + V_0(("log" n - "log"("log" n)) / "log" 2) + o(1)$。对于互异链，Erdős–Loxton 的 $Omega$ 定理断言：对每个实数 $c$，都不存在 $epsilon > 0$ 使 $A(x) - c x^rho = O(x^(rho - epsilon))$，对 $B(x)$ 亦然，其中 $rho$ 是 Kalmár 常数。猜想 $b(n)$ 在合数上与 $n^(rho-1)$ 同阶、$a(n)$ 对所有 $n$ 与 $n^(rho-1)$ 同阶；但合数限制不能去掉，因为 $b(p) = 1$ 而 $p^(rho-1) -> infinity$。

设 $s >= 1$，记 $(m, n)_s$ 为同时整除 $m$ 与 $n$ 的最大 $s$ 次幂 $l^s$。它由 $l^s divides (m, n)_s <=> l^s divides m and l^s divides n$ 刻画，并满足 $(m^s, n^s)_s = op("gcd")(m, n)^s$ 与 $(m^s, n^s)_s [m^s, n^s] = m^s n^s$。Klee 的广义欧拉函数 $Phi_s(n)$ 是满足 $1 <= m <= n$ 且 $(m, n)_s = 1$ 的整数 $m$ 的个数，它满足 $sum_(d divides n) Phi_s(d^s) = n^s$、$Phi_s(r^s) = J_s(r)$ 以及 $Phi_s(n) = sum_(d^s divides n) mu(d) floor(n / d^s)$，并且是乘法函数。$s$ 次幂除数的个数 $tau_s(n)$ 同样是乘法函数，且 $tau_s(r^s) = sigma_0(r)$。

#definition[Cohen–Ramanujan 和][设 $s >= 1$，$r >= 1$，$n in bb(Z)$，并记 $e(x) = op("exp")(2 pi upright("i") x)$。定义
$ c_r^s(n) = sum_(1 <= h <= r^s, (h, r^s)_s = 1) e(frac(n h, r^s)) = sum_(d divides r, d^s divides n) mu(r / d) d^s. $]

#theorem[Cohen–Kluyver 恒等式][设 $s >= 1$，$r >= 1$，$n in bb(Z)$，则
$ sum_(d divides r) c_d^s(n) = cases(r^s & "若" r^s divides n, 0 & "否则"). $]

#proof[把指数和按 $s$ 次幂除数分组，再用 Möbius 函数反演；第二个和式表明该值是实整数。]

和 $c_r^s(n)$ 关于 $n$ 是偶函数并以 $r^s$ 为周期，$c_r^s(0) = Phi_s(r^s)$，$s = 1$ 时回到经典的 Ramanujan 和。它对互素的模数相乘；当 $r = p^k$ 时，若 $p^(k s) divides n$ 则取 $p^((k-1) s) (p^s - 1)$，若 $p^((k-1) s) divides n$ 而 $p^(k s) divides.not n$ 则取 $-p^((k-1) s)$，其余情形为 $0$。此外 $abs(c_r^s(n)) <= Phi_s(r^s)$，并且对 $d, t divides r$ 有正交关系 $sum_(m=1)^(r^s) c_d^s(m) c_t^s(m) = delta_(d, t) r^s Phi_s(d^s)$。

#theorem[关于模数的 Dirichlet 级数][设 $s >= 1$，$n >= 1$，$w in bb(C)$ 且 $op("Re")(w s) > 1$，则
$ sum_(r=1)^infinity frac(c_r^s(n), r^(w s)) = frac(sigma_(1 - w, s)(n), op("zeta")(w s)), quad sigma_(x, s)(n) = sum_(d^s divides n) d^(s x). $]

#proof[代入除数和表达式并交换求和次序，绝对收敛性由 $abs(c_r^s(n)) <= sigma_(1, s)(n)$ 保证。]

最后考虑超丰数。称正整数 $n$ 为超丰数，若存在 $epsilon > 0$ 使 $sigma_1(n) / n^epsilon >= sigma_1(m) / m^epsilon$ 对一切正整数 $m$ 成立，并记 $G(n) = sigma_1(n) / (n "log"("log" n))$。

#theorem[Robin 判别准则与 Wu 定理][黎曼猜想成立，当且仅当对每个整数 $n > 5040$ 有 $G(n) < e^gamma$；当且仅当该不等式对每个大于 $5040$ 的超丰数成立；也当且仅当它对 Wu 分类中第二类的每个 $n > 5040$ 成立。]

#proof[若黎曼猜想不成立，Robin 的振荡定理给出任意大的超丰数 $n$ 使 $G(n) > e^gamma$；反向则借助 Littlewood 关于 Chebyshev 函数 $theta(x)$ 的振荡定理，把问题归结到超丰数中的第二类。]

阈值 $5040$ 是精确的，因为该不等式在 $n = 5040$ 处不成立；无条件地，每个素数 $p >= 29$ 都满足 $G(p) < e^gamma$。Wu 分类中的第二类以及第一、二类的并都是无限集；从第三类中的每个 $N$ 出发，令 $q$ 为大于 $N$ 的最大素因子的最小素数，则相应的素数进入跃变 $M_1(q)$ 满足 $N < M_1(q)$。在黎曼猜想下，Ramanujan 的归一化量在充分大的超丰数上被夹在两个常数 $c_1$ 与 $c_2$ 之间，偏差可以任意小。

== 迭代单位群、有序分解与 Mertens 猜想的否证

设 $n$ 为正模数，$phi$ 为 Euler 函数。模 $n$ 的单位 $g$ 称为原根单位，如果它生成的循环子群是整个单位群；这等价于 $g$ 的乘法阶等于 $phi(n)$，因而单位群循环当且仅当原根单位存在。固定原根单位 $g$ 后，离散对数
$ "log"_g : (bb(Z) / n bb(Z))^times -> bb(Z) / phi(n) bb(Z) $
是群同构，它把原根单位恰好映成 $bb(Z) / phi(n) bb(Z)$ 的单位，并满足换底公式 $"log"_g x = "log"_g a * "log"_a x$。

#definition[第二单位与第三单位][
  设 $g_1$ 是模 $n$ 的原根单位。第二单位是全体原根单位所成的集合，其乘法由 $x * y = x^("log"_(g_1) y)$ 给出。若 $g_2$ 是模 $phi(n)$ 的原根单位，则第二单位中那些离散对数仍为模 $phi(n)$ 的原根单位的元素构成第三单位，其乘法由迭代的离散对数给出。
]

#theorem[迭代单位群的结构][
  第二单位群同构于 $(bb(Z) / phi(n) bb(Z))^times$，阶为 $phi(phi(n))$，单位元是 $g_1$；第三单位群同构于 $(bb(Z) / phi(phi(n)) bb(Z))^times$，阶为 $phi(phi(phi(n)))$，单位元是 $g_1$ 的 $g_2$ 次幂。二者循环当且仅当相应的剩余类单位群循环。
]
#proof[离散对数把第二、第三单位分别送到模 $phi(n)$ 与模 $phi(phi(n))$ 的单位群，并保持乘法；各项断言由这一同构及其迭代直接得到。]

特别地，对每个 $alpha > 0$，模 $3^alpha$ 的单位群以及模 $phi(phi(3^alpha))$ 的单位群都是循环群。

记 $f(n)$ 为 $n$ 的有序分解数，$rho$ 为方程 $zeta(rho) = 2$ 在 $rho > 1$ 中的唯一实解。函数 $s |-> zeta(s)$ 在 $(1, infinity)$ 上严格递减，故唯一性由两端的极限行为给出。

#theorem[Kalmár 渐近公式][
  对每个 $n$ 有 $f(n) <= n^rho$；当 $s$ 的实部大于 $rho$ 时，
  $ sum_(n >= 1) f(n) n^(-s) = 1 / (2 - zeta(s)) $，
  并且 $ sum_(n <= x) f(n) = C x^rho (1 + o(1))$，其中 $C = -1 / (rho zeta'(rho)) > 0$。此外 $121 / 70 < rho < 102 / 59$，且 $1.81655 <= -zeta'(rho) <= 1.81897$。
]
#proof[由有序分解的递推关系可得 Dirichlet 级数的恒等式，并由同一递推归纳出点态界；再对 $1 / (2 - zeta(s))$ 在唯一奇点 $rho$ 处作 Tauber 型分析，即得渐近式。]

设 $M(x) = sum_(n <= x) mu(n)$，$q(x) = M(x) / sqrt(x)$。Mertens 猜想断言对一切 $x > 1$ 有 $abs(M(x)) < sqrt(x)$，等价于 $abs(q(x)) < 1$。若某点满足 $1 + alpha <= abs(q(x))$，则平移之后偏离仍然保持：例如当 $n <= alpha sqrt(x)$ 时有 $1 < x - n$ 且 $1 <= abs(q(x - n))$，向前的类似结论及其定量强化一并成立。解析方面，若 $M(x) = O(x^theta)$，则 $zeta(s)$ 在实部大于 $theta$ 的半平面内除 $s = 1$ 外没有零点；特别地，Mertens 猜想推出 Riemann 假设，并推出所有非平凡零点都是单零点。

反例的存在性来自零点的振荡和。设 $rho$ 为上半平面的非平凡零点，其虚部为 $gamma$，记 $alpha = norm(rho zeta'(rho))^(-1)$、$psi = "arg"(rho zeta'(rho))$，并令
$ h_(T, k)(y) = 2 sum_(0 < gamma < T) alpha e^(-k gamma^2) cos(gamma y - psi). $
Pintz 的有效判据指出：若 $y in lr([e^7, e^50000])$ 且以 $T = 14000$、$k = 3 / (2 dot 10^6)$ 得到的和满足 $abs(h_P(y)) > 1 + e^(-40)$，则最小反例 $frak(x)$ 满足 $frak(x) < e^(y + sqrt(y))$；Saouter 与 te Riele 的改进把范围缩小到 $lr([e^7, e^100])$。

#theorem[Mertens 猜想不成立][
  Mertens 猜想为假。若 $frak(x)$ 为最小反例，则它在某个无平方因子整数 $N > 2500$ 处取得，且 $N < M(N)^2$。此外，对每个 $X$ 都存在 $x >= X$ 使 $q(x) >= 1.826054$，也存在 $x >= X$ 使 $q(x) <= -1.837625$。
]
#proof[在上述 $y$ 的区间内，高斯阻尼和的绝对值可验证超过 $1 + e^(-40)$，于是有效判据给出反例；Hurst 的渐近振荡界则由零点纵坐标的丢番图逼近与 Kronecker 定理得到。]

Minkowski 数定义为 $M(m) = product_(p <= m + 1) p^(e_p(m))$，其中
$ e_p(m) = sum_(i >= 0) floor(m / ((p - 1) p^i)) = floor(m / (p - 1)) + v_p(floor(m / (p - 1))!). $
因此 $M$ 关于 $m$ 单调且超乘法，素数 $p$ 整除 $M(m)$ 当且仅当 $p <= m + 1$；同一条 Legendre 估计 $v_p(N!) <= floor((N - 1) / (p - 1))$ 还给出花环积的阶乘整除性 $k! (d!)^k divides (k d)!$。集合上的最大公因数与最小公倍数同样由各素数的赋值逐个确定。

#definition[友好数与孤立数][
  记 $I(n) = sigma(n) / n$ 为充裕指标。两个不同的正整数 $m, n$ 称为友好对，若 $I(m) = I(n)$，这等价于 $sigma(m) n = sigma(n) m$；有伙伴的数称为友好数，没有伙伴的正整数称为孤立数。
]

友好关系是对称的，$0$ 与 $1$ 都不友好，而 $1$ 以及所有素数幂都是孤立数；更一般地，$"gcd"(n, sigma(n)) = 1$ 蕴含 $n$ 孤立。$(6, 28)$ 是一对友好数，公共充裕指标为 $2$。对 $n >= 2$ 有严格的 Euler 乘积上界 $I(n) < product_(p divides n) p / (p - 1)$。

最后考虑奇完全数。第三分圆多项式 $Phi_3(x) = x^2 + x + 1$ 恒为正且为奇数，$3 divides Phi_3(x)$ 当且仅当 $x equiv 1 mod 3$，而它的每个不等于 $3$ 的素因子 $q$ 都满足 $q equiv 1 mod 3$，故当 $x > 1$ 时 $Phi_3(x)$ 不是 $3$ 的幂。记 $T(x)$ 为 $Phi_3(x)$ 的不等于 $3$ 的素因子集合，定义迭代集合 $S_0(p) = lr(\{ p \})$ 与
$ S_(n+1)(p) = S_n(p) union union.big_(x in S_n(p)) T(x) $；
称素数 $p > 7$ 为好素数，若某个 $S_n(p)$ 中含有模 $7$ 余 $2$ 或 $4$ 的素数。Gallardo 与 Rahavandrainy 的猜想断言所有大于 $7$ 的素数都是好素数。

对素数 $p$ 与奇素数 $q$，记 $d$ 为 $p$ 模 $q$ 的乘法阶，$a_q(p) = v_q(p^d - 1)$。若 $p equiv 1 mod q$，则 $v_q(sigma(p^c)) = v_q(c + 1)$；否则 $q divides sigma(p^c)$ 当且仅当 $d divides c + 1$，而 $q^b parallel sigma(p^c)$ 的精确除尽判别由 $d divides c + 1$ 以及 $b$ 与 $a_q(p)$ 的大小关系给出。

#theorem[一致指数的素因子个数界][
  设 $n$ 为奇完全数，其 Euler 素因子之外的每个素因子都以同一偶指数 $2 beta$ 出现，且 $beta >= 2$，则 $n$ 至多有 $4 beta^2 + 2 beta + 3$ 个不同素因子。
]
#proof[若素数 $q equiv 1 mod p$，则对每个 $e$ 有 $sigma(q^(p^e - 1)) equiv p^e mod p^(e+1)$，由此可排除 $2 beta + 1 = p^e$ 的情形；把它与 $sigma$ 的素因子分解及 Euler 素因子的特殊指数相结合，即得所述计数界。]

== 幂数、实用数、准完全数与半本原根

设 $r >= 1$。正整数 $n$ 称为 $r$-无平方幂的，如果不存在素数 $p$ 使 $p^r divides n$；称 $n$ 为 $r$-幂满的，如果每个整除 $n$ 的素数 $p$ 都满足 $p^r divides n$。按素因数分解，这两种性质分别等价于每个指数 $v_p (n) < r$，以及每个指数 $v_p (n)$ 或为 $0$ 或至少为 $r$。于是 $2$-无平方幂数即无平方因子数，$2$-幂满数即通常所说的幂数。两者对指数单调：无平方幂性随 $r$ 增大而变弱，幂满性随 $r$ 增大而变强；两个 $r$-幂满数之积仍为 $r$-幂满数。这些概念可原样搬到整数上，并且只依赖于绝对值。

#definition[平方自由部分与幂部分][对正整数 $n$，令 $s (n)$ 为恰好以指数 $1$ 出现在 $n$ 中的素数之积，并令 $t (n) = n / s (n)$。则 $s (n)$ 无平方因子，$t (n)$ 为幂满数，$s (n) t (n) = n$ 且 $s (n)$ 与 $t (n)$ 互素。]

分解是唯一的：若 $a$ 无平方因子、$b$ 为幂满数、$a$ 与 $b$ 互素且 $a b = n$，则必有 $a = s (n)$、$b = t (n)$。特别地，$n$ 为幂数当且仅当 $s (n) = 1$。

#theorem[Golomb 表示][正整数 $n$ 为幂数，当且仅当存在正整数 $a, b$ 使 $b$ 无平方因子且 $n = a^2 b^3$；这样的 $(a, b)$ 唯一。]

#proof[对每个素数 $p$，把指数 $v_p (n) >= 2$ 写成 $2 x + 3 y$，其中 $y in lr(\{0, 1\})$；取 $a = product p^x$、$b = product p^y$ 即得存在性。唯一性来自 $b$ 恰由指数为奇数的素数组成。]

由这一表示可得幂数的稀疏性：不超过 $X$ 的幂数至多有 $3 sqrt(X)$ 个，其倒数和不超过 $4$，而超过 $Z >= 1$ 的幂数的倒数和至多为 $14 / sqrt(Z)$。Mazur 意义下的 $k$-幂数是正整数 $n$ 满足 $"rad" (n) <= n^(1/k)$；它对 $k$ 反向单调，对互素乘积封闭，且每个 $r$-幂满数都是 $r$-幂数，而大于 $1$ 的无平方因子数不是任何 $k > 1$ 的 $k$-幂数。

实用数的定义同样以因子为基础。称正整数 $n$ 为实用数，如果每个满足 $0 < m < n$ 的整数 $m$ 都可表示为 $n$ 的若干正因子之和。实用数必为正；大于 $1$ 的实用数必为偶数；若 $n$ 实用，则 $2 n$ 实用，从而每个 $2$ 的幂都是实用数。记 $A_p (n)$ 为 $n$ 中小于 $p$ 的素因子的完整素数幂之积。

#theorem[Stewart 判别法][设 $n >= 2$。则 $n$ 为实用数，当且仅当 $2 divides n$，且对 $n$ 的每个奇素因子 $p$ 都有 $p <= 1 + sigma_1 (A_p (n))$。]

#proof[关键步骤是子集和的扩张：若 $0$ 到 $sigma_1 (n)$ 的每个整数都是 $n$ 的因子子集和，而素数 $p$ 不整除 $n$ 且 $p <= 1 + sigma_1 (n)$，则对任意 $a$ 同样结论对 $n p^a$ 成立。按素因子大小归纳即得判别法及其逆向。]

由此得到乘法封闭性：若 $n$ 实用且 $1 <= m <= 1 + sigma_1 (n)$，则 $n m$ 实用；特别地实用数的任意正整数次幂仍实用。反过来，$10$ 不是实用数，因为 $4$ 不能由其因子子集和表示。

准完全数是正整数 $n$ 满足 $sigma_1 (n) = 2 n + 1$。其充裕度 $I (n) = sigma_1 (n) / n$ 等于 $2 + 1 / n$，故准完全数皆为过剩数，且 $n$ 与 $sigma_1 (n)$ 互素。

#theorem[Cattaneo 定理][每个准完全数都是奇数的平方；即存在奇数 $m > 1$ 使 $n = m^2$。]

#proof[先由模 $2$ 的分析排除偶数，再利用 $n$ 与 $sigma_1 (n)$ 互素推出每个素因子指数为偶数。模 $8$ 的递推 $sigma_1 (p^(2 a)) equiv 1 + a (p + 1)$ 进一步给出 $n equiv 1 mod 8$。]

因此准完全数不是任何整数的四次幂，其真因子皆为亏数，并且它至少有两个不同的素因子。结合欧拉乘积的逐因子估计与 $105 divides.not n$ 的排除，可得更强的下界：每个准完全数至少含四个不同素因子；若不被 $3$ 整除，则至少含八个；若与 $15$ 互素，则至少含十五个。

最后考虑模 $n$ 的单位群。单位 $h$ 称为半本原根，如果 $2 op("ord") (h) = phi (n)$；整数 $h$ 称为模 $n$ 的半本原根，如果它模 $n$ 的剩余类是一个半本原根。这只依赖于剩余类，且模 $n$ 存在半本原根时必有 $n >= 3$ 并使 $phi (n)$ 为偶数。当 $-1$ 不属于 $h$ 生成的循环子群时，$h$ 的幂与 $-1$ 生成的两个子群互为内直积补。

#theorem[Lee–Kwon–Shin 分解][若单位群同构于 $bb(Z) / 2 bb(Z) times bb(Z) / (phi (n) / 2) bb(Z)$，则存在半本原根 $h$，使 $-1$ 不属于 $h$ 生成的子群，并且每个单位唯一地写成 $(-1)^s h^e$，其中 $s in lr(\{0, 1\})$，$0 <= e < phi (n) / 2$。]

模 $2^k$ 的情形完全显式。对 $k >= 3$，单位 $3$ 与 $5$ 都是半本原根，其阶为 $2^(k-2)$；半本原根且不等于 $-1$ 的单位恰为 $3^i$ 或 $-3^i$（$i$ 为小于 $2^(k-2)$ 的奇数），也恰为模 $8$ 同余于 $3$ 或 $5$ 的单位。当 $k >= 4$ 时每个半本原根自动避开 $-1$，于是带符号离散对数 $u = (-1)^s h^e$ 存在且唯一。此外，$h^(2^(k-3)) = 2^(k-1) + 1$，且半本原根沿 $2^i divides 2^k$ 的约化保持不变。模 $8$ 时 $h = -1$ 是半本原根却不避开 $-1$，说明该条件不可省略。

== 有限域点计数、分圆整基、四元数迹与算术子群

设 $F$ 为有限域，$q = p^f$。Ax–Katz 定理的组合基础是 $q$-进整除指数
$ mu_"AK"(n, S, D) = cases(n - S & "若" D = 0, (n - S + D - 1) / D & "否则") $，
它由 $p$-进制数位和在模 $p^f - 1$ 下的循环移位恒等式与组合权重界控制。若 $X$ 是 $F$ 上的有限型概形，记 $N_n$ 为 $X$ 在 $n$ 次扩张上的有理点数，并令
$ Z(X/F, T) = exp(sum_(n >= 1) N_n / n T^n) $
为其 Hasse–Weil zeta 级数；闭点给出它的 Euler 乘积，次数为 $d$ 的闭点贡献局部因子 $sum_(m >= 0) T^(m d)$。

#theorem[Ax–Katz 同余定理][设 $f_1, dots, f_S in F[x_1, dots, x_n]$，则方程组 $f_1 = dots = f_S = 0$ 在 $F^n$ 中的解数被 $q^(mu_"AK"(n, S, D))$ 整除，其中 $S$ 与 $D$ 是由方程组决定的次数参数。]

#proof[把解数按 Teichmüller 特征展开为 Gauss 和之和，再用 Stickelberger 理想幂的界与组合权重界逐项估计 $q$-进赋值。]

单个多项式的 $q$-整除性、Warning 的整除性以及“若方程组有解则至少有 $q$ 个公共零点”都是它的推论；该定理另有仿射概形形式。

#theorem[对角超曲面的 Weil 界][设 $a_j in F^times$，$d_j >= 1$，并令 $g = gcd(d_0, q - 1)$。齐次仿射对角超曲面 $sum_j a_j x_j^(d_j) = 0$ 的解数有精确的 Gauss–Jacobi 公式，由此得到 Weil 的误差界；射影情形的界有只依赖于 $g$ 的有理闭式。特别地，若 $g = 1$，则射影解数等于 $sum_(i=0)^(m-2) q^i$。]

#proof[对幂纤维用乘法特征的正交关系把解数写成特征和，再用 Gauss 和的精确公式与阿基米德界估计。]

例如 $bb(F)_4$ 上的射影 Fermat 三次曲线 $X_0^3 + X_1^3 + X_2^3 = 0$ 有 $9$ 个有理点，并使该界取等。对奇异概形上的特征和，记 $delta(W)$ 为非正则轨迹的 Krull 维数（空时取 $-1$），并在射影空间中考虑由齐次多项式 $G_i$、$H$、$Z$ 截出的开轨迹与零次齐次比 $H(P)^e / Z(P)^d$。光滑二次曲线与割线的基例可精确求值并无条件满足 Rojas-León 界；反例表明非平凡特征与概形论的 $delta$ 都不能去掉。

设 $p$ 为奇素数，$zeta$ 为 $p$ 次本原单位根，$rho = zeta + zeta^(-1)$。由于 $overline(zeta) = zeta^(-1)$，复共轭固定 $bb(Q)(rho)$，而 $zeta$ 不属于该域。

#theorem[极大实分圆域的整基][设 $p$ 为奇素数，$rho = 2 cos(2 pi / p)$。则 $cal(O)_(bb(Q)(rho))$ 以 $bb(Z)$ 为整基 $1, rho, dots, rho^((p-3)/2)$，维数为 $(p-1)/2$。]

#proof[$rho = zeta + zeta^(-1)$ 是代数整数，且 $1, rho, dots, rho^((p-3)/2)$ 在 $bb(Q)$ 上线性无关；由判别式或局部计算可知它们生成整个整数环。]

例如 $p = 5$ 时 $rho^2 + rho - 1 = 0$，整基为 $1, rho$。

设 $R$ 为交换环。对 $X, Y in "SL"(2, R)$，Cayley–Hamilton 恒等式 $X^2 - op("tr")(X) X + I = 0$ 给出基本迹恒等式 $op("tr")(X Y) + op("tr")(X Y^(-1)) = op("tr")(X) op("tr")(Y)$ 以及 Fricke 恒等式
$ op("tr")([X, Y]) = op("tr")(X)^2 + op("tr")(Y)^2 + op("tr")(X Y)^2 - op("tr")(X) op("tr")(Y) op("tr")(X Y) - 2 $。

#proposition[四元数代数的忠实矩阵表示][设 $k$ 为特征不为 $2$ 的域，$a, b in k^times$，$L/k$ 为含有 $a$ 的平方根 $alpha$ 的域扩张。则存在 $k$-代数单同态 $rho : (a, b)_k -> M_2(L)$，使 $rho(bar(x)) = op("adj")(rho(x))$，$op("tr")(rho(x)) = op("trd")(x)$，$op("det")(rho(x)) = N(x)$。]

#proof[把 $i$ 送到以 $alpha$ 为特征值的矩阵，即得与共轭相容的表示；非退化性由 $a, b != 0$ 保证。]

对任意数域 $k$，总可取这样的二次扩张 $L/k$；在 $bb(R)$ 上，$(a, b)_bb(R)$ 同构于 Hamilton 四元数代数当且仅当 $a < 0$ 且 $b < 0$。

群 $G$ 称为虚拟交换的，若它含有有限指数的交换子群；此性质对子群与同构封闭。对 $k >= 1$，亚交换 Baumslag–Solitar 群 $"BS"(1, k)$ 是 $bb(Z)[1/k]$ 与 $bb(Z)$ 按乘以 $k$ 的作用构成的半直积，由 $a_k$、$b_k$ 生成并满足 $b_k a_k b_k^(-1) = a_k^k$。

#theorem[虚拟交换性的判据][$"BS"(1, k)$ 是虚拟交换群当且仅当 $k = 1$。]

#proof[$k = 1$ 时它就是交换群 $bb(Z)^2$。当 $k > 1$ 时，$b_k$ 的中心化子只有循环群 $chevron.l b_k chevron.r$，故任何有限指数子群都含有 $b_k$ 的某个正幂，而该幂与底子群 $bb(Z)[1/k]$ 不交换。]

特别地 $"BS"(1, 2)$ 是非平凡、有限生成、可解但非虚拟交换的群。

若环由有限集生成，则称其为有限生成环；这等价于它是有限型 $bb(Z)$-代数。有限生成环可数，而 $bb(Q)$ 作为环不是有限生成的；但 $bb(Q)$、代数数域与有理函数域都是有限生成域。

#proposition[环在整数环中的可解释性][每个交换环 $R$ 都可借助参数 $X$ 解释于多项式环 $R[X]$ 中；每个加法群为有限秩自由 $bb(Z)$-模的含幺结合环都可无参数、单射地解释于 $bb(Z)$ 中。特别地，代数数域的整数环可无参数单射地解释于 $bb(Z)$ 中。]

#proof[前者用常项求值解释 $R$。后者取 $bb(Z)$-基，用结构常数写出加法与乘法的图像公式，坐标映射给出单射解释。单射可解释性在结构的同构下不变。]

最后，设 $V$ 为实向量空间，$O^+(V)$ 为保时向的 Lorentz 群。子群 $Gamma <= O^+(V)$ 称为 Borel–Margulis 意义下的算术子群，若存在 $bb(Q)$-代数子群 $G <= "GL"(N, bb(R))$ 与实多项式同态 $pi : G -> O^+(V)$，使 $Gamma$ 与 $pi$ 下整矩阵群的像可公度。算术性在可公度与共轭下不变，并且算术子群的每个元素都有某个正幂，其在 $bb(R) times V$ 上的算子迹是代数整数。例如平移长度为 $op("arcosh")(3)$ 的测地 Lorentz 提升生成的循环群是算术的，而平移长度为 $log 2$ 的提升生成的离散余紧循环群不是算术的。

== Artin 原根猜想、渐近加性基与自守形式

设 $p$ 为素数，$a$ 为整数。若 $a$ 模 $p$ 的乘法阶等于 $p-1$，则称 $a$ 为模 $p$ 的原根。称整数 $a$ 为 Artin 原根基，如果使 $a$ 成为原根的素数有无穷多个；这等价于对每个界 $n$ 都存在素数 $p > n$，使 $a$ 模 $p$ 的阶为 $p-1$。原根性有若干等价的刻画：$a$ 模 $p$ 生成非零剩余类的乘法群，$a^(p-1) = 1$，并且对 $p-1$ 的每个素因子 $l$ 都有 $a^((p-1)/l) != 1$。

#theorem[Artin 原根猜想][若整数 $a != -1$ 且 $a$ 不是完全平方数，则 $a$ 是 Artin 原根基。]

两个排除条件都是必要的：$-1$ 模 $p$ 的阶为 $p-1$ 当且仅当 $p in {2,3}$，完全平方数模任一奇素数的阶都整除 $(p-1)/2$，故二者都不是原根基；在猜想成立的条件下，这两个条件反过来也刻画了全部原根基。猜想的局部障碍可由二次互反律给出：若 $q$ 为素数，$16 divides L$，$q divides L$，$b$ 与 $L$ 互素且 Jacobi 符号 $lr((q/b)) = 1$，则同余于 $b$ 模 $L$ 的素数中没有一个以 $q$ 为原根；例如同余于 $899$ 模 $1680$ 的素数不以 $3$、$5$、$7$ 中任何一个为原根。Heath-Brown 证明了：只要 $q_1, q_2, q_3$ 是互异素数，即可构造模数 $L$ 与剩余类 $b$，使三者中至少有一个是 Artin 原根基；特别地，至多两个素数不是原根基，并且存在无穷多对素数互为原根。对非零整数 $a$，阶倒数和
$ S_a (x) = sum_(p < x, p divides.not a) 1 / op("ord")_p (a) $
非负且关于 $x$ 单调，以 $O(x / log x)$ 为上界，并随 $x -> infinity$ 趋于无穷。

设 $A subset bb(N)$，记 $A(x) = abs(lr(\{ a in A : 1 <= a <= x \}))$，并以 $h A$ 表示 $A$ 的 $h$ 重和集。若 $bb(N) without h A$ 有限，则称 $A$ 为 $h$ 阶渐近加性基；若它的任何真子集都不是 $h$ 阶渐近加性基，则称它极小。对 $a in A$，本质和集 $E_h (A, a) = h A without h (A without {a})$ 由那些删去 $a$ 后无法表示的数组成。若此外存在 $c > 0$ 使 $A(x) < c x^(1/h)$ 对充分大的 $x$ 成立，则称该基是瘦的。

#proposition[极小性判别][设 $A$ 为 $h$ 阶渐近加性基。则 $A$ 极小当且仅当对每个 $a in A$，本质和集 $E_h (A, a)$ 无穷。若 $h >= 2$，且对每个 $a in A$ 存在 $c > 0$，使
$ c A(x)^(h-1) <= abs(E_h (A, a) inter lr([1, x])) $
对充分大的 $x$ 成立，则 $A$ 极小。]

自然数全体与每个上射线都是任意正阶的渐近加性基，但都不是极小的；偶数集合不是任何阶的渐近加性基。构造瘦基的经典方法是用数位支撑。记 $"supp"(n)$ 为正整数 $n$ 的二进制展开中非零位的指标集合，则 $n$ 由其支撑唯一确定，支撑互不相交的数相加时支撑取并。对 $g >= 2$ 与 $W subset bb(N)$，令 $A_g (W)$ 由所有形如 $sum_(f in F) a_f g^f$ 的数组成，其中 $F$ 遍历 $W$ 的非空有限子集且 $1 <= a_f <= g-1$；其元素恰为非零 $g$ 进制数字都落在 $W$ 中的正整数。若 $W(x) = theta x + O(1)$ 且 $theta > 0$，则 $A_g (W)(x) approx x^theta$。

#theorem[g 进分拆基定理][设 $g >= 2$，$h >= 1$，且 $W_1, dots, W_h$ 覆盖 $bb(N)$。则 $union.big_(i=1)^h A_g (W_i)$ 的 $h$ 重和集恰为 $lr(\{ n : n >= h \})$，因而是 $h$ 阶渐近加性基。若 $W_1, dots, W_h$ 两两不交且 $abs(W_i inter lr([1, m])) = m/h + O(1)$，则该基是瘦的。]

将一个数集反复作数位提升可得另一种构造：若 $A$ 对 $b a + 1$ 与 $b a + 2$ 封闭，且种子区间 $lr([M, b M + h - 1])$ 已含于 $h A$，则当 $h >= b - 1$ 时有 $lr([M, infinity)) subset h A$；每一步把 $n$ 换成 $(n-h)/b$，故所需步数为 $O(log (n/M))$。底数 $4$ 时 $h = 2$ 不再足够。另一类问题以渐近公式的形式出现：记 $G(N)$ 为和为 $N$ 的有序奇素数对的数目，
$ M(N) = frac(N, phi(N)) product_(p divides.not N) lr((1 - frac(1, (p-1)^2))) frac(N, (log N)^2) $。
Hardy–Littlewood 猜想断言 $G(2k) / M(2k) -> 1$；其中的 Euler 乘积对偶数 $N$ 收敛且为正，对奇数 $N$ 则因 $p = 2$ 的因子而为零。

转到上半平面 $bb(H)$ 上的自守问题。点对不变量
$ u(z, w) = frac(norm(z - w)^2, 4 op("Im") z op("Im") w) $
与双曲距离由 $2 u + 1 = op("cosh") d(z, w)$ 相联系。

#theorem[双曲轨道计数][不变量 $u$ 在 $"SL"(2, bb(R))$ 的作用下不变。设 $sqrt(3)/2 <= op("Im") z$ 且 $X >= 1$，则满足 $u(z, gamma z) <= X$ 的 $gamma in "SL"(2, bb(Z))$ 不超过 $256 op("Im") z X$ 个。于是对任意 $w$，Poincaré 级数 $sum_gamma (1 + u(w, gamma z))^(-s)$ 在 $s > 1$ 时收敛，并在 $s = 2$ 时有 $O(op("Im") z)$ 的界。]

Fuchsian 群的算术性按 Borel–Margulis 的方式定义，即它在与正时 Lorentz 群的标准同构下的像为算术子群；这一性质在换位化、共轭与有限指数扩张下不变。模群与 Sanov 子群都是算术的，而由单个双曲元生成的循环群不是，说明非初等性不可省去。

#theorem[算术 Fuchsian 群的换位化子][设 $Gamma$ 为 $op("PSL")(2, bb(R))$ 的离散、余有限、非初等算术子群。则 $Gamma$ 的换位化子与它的轴自同构群相同，二者在 $op("PSL")(2, bb(R))$ 中稠密，而 $Gamma$ 在轴自同构群中的指数为无穷。特别地，轴集相同的两个这类群彼此换位。]

自守形式一侧的局部数据由 Hecke 关系与 Satake 参数给出。设 $R$ 为交换环，$q in R$。二次关系 $H_q (T) = (T-q)(T+1) = 0$ 等价于 $T^2 = (q-1) T + q$；当 $q+1$ 可逆时，$u^(-1)(T+1)$ 与 $-u^(-1)(T-q)$ 是幂等、正交且和为 $1$ 的两个投影。完全齐次 Satake 多项式 $h_m (alpha, beta) = sum_(j=0)^m alpha^j beta^(m-j)$ 满足
$ (alpha - beta) h_m (alpha, beta) = alpha^(m+1) - beta^(m+1) $
以及相应的二阶递推；当 $alpha beta = 1$ 时它化为第二类 Chebyshev 多项式 $S_m (alpha + beta)$，且有 $abs(S_m (2 cos theta)) <= m + 1$。由此得到 Petersson–Kuznetsov 谱迹的界：非负权与温和参数下，$abs(sum_f w_f S_m (lambda_f)) <= (m+1) sum_f w_f$。三变量情形用形状为 $(k+l, k, 0)$ 的三次 Schur 多项式描述 $op("GL")_3$ 的局部 Hecke 特征值，它由 Jacobi 双交替式刻画，满足 Pieri 乘法规则，并在 $gamma = 0$ 时化为 $(alpha beta)^k h_l (alpha, beta)$；幂和则满足三项 Newton 递推。

#theorem[三次 Schur 多项式的维数与范数][对 $k, l in bb(N)$，有
$ 2 s_((k+l, k, 0)) (1, 1, 1) = (k+1)(l+1)(k+l+2) $；
若复数 $alpha, beta, gamma$ 满足 $norm(alpha), norm(beta), norm(gamma) <= B$，则
$ norm(s_((k+l, k, 0)) (alpha, beta, gamma)) <= frac((k+1)(l+1)(k+l+2), 2) B^(2k+l) $。]

作为具体例子，模 $5$、$8$、$40$ 的三个本原二次特征的乘积给出一个 $1600$ 级三次自偶 $L$ 函数：它在不整除 $1600$ 的素数处的 Satake 参数都是单位模且乘积为 $1$，其 Dirichlet 系数由这些参数的三次 Schur 多项式给出。

== Beatty 序列与 Bernoulli 型数

设 $r$ 为实数。自然数 Beatty 序列指 $m mapsto floor(m r)$（$m in bb(N)$），其正指标之像称为正 Beatty 集。对 $0 <= alpha < 1$，特征函数 $chi_alpha (n) = floor((n+1) alpha) - floor(n alpha)$ 只取 $0$ 与 $1$，并与下机械 Sturmian 字一致。对无理 $beta > 1$，有 $chi_(1/beta)(n) = 1$ 当且仅当 $n$ 是某个正指标 Beatty 项；区间 $[a, b)$ 内正指标 Beatty 项的个数由两端的累计计数之差给出。

#definition[正 Beatty 集与共轭对][
对实数 $r$ 记 $B(r) = lr(\{ floor(k r) | k in bb(N), k >= 1 \})$。称 $r, s > 1$ 构成 Hölder 共轭对，若 $r^(-1) + s^(-1) = 1$。
]

#theorem[Rayleigh 分划定理][
设 $(r, s)$ 为无理的 Hölder 共轭对。则 $B(r)$ 与 $B(s)$ 不交，且 $B(r) union B(s) = bb(N)_(>0)$；每个正整数恰以唯一的正指标出现在这两个序列之一中。
]
#proof[
对 $x > 0$，等式 $floor(m r) = x$ 等价于 $m = ceil(x / r)$，故 $x$ 至多出现一次。区间内 Beatty 项的精确计数与 $r^(-1) + s^(-1) = 1$ 相加即得覆盖。
]

若 $alpha > 1$ 无理，则 $N in B(alpha)$ 当且仅当 $N / alpha$ 的小数部分大于 $1 - 1/alpha$，且满足此条件的指标唯一，为 $floor((N+1)/alpha)$。

Fraenkel 给出一族互补参数：对自然数 $a$ 令 $alpha_a = (2 - a + sqrt(a^2+4)) / 2$、$beta_a = alpha_a + a$，则 $(alpha_a, beta_a)$ 是 Hölder 共轭对，$alpha_a$ 无理，且 $floor(m beta_a) = floor(m alpha_a) + a m$。$a = 1$ 时它们是黄金比 $phi$ 与 $phi^2$，即经典 Wythoff 对 $a(n) = floor(n phi)$、$b(n) = floor(n phi^2)$；它满足 $a(a(n)) = a(n) + n - 1$（$n >= 1$）与 $a(b(n)) = 2 a(n) + n$，交换两列的 Wythoff 变换是对合。Hofstadter 的嵌套递归序列 $G(0) = 0$、$G(n+1) = n + 1 - G(G(n))$ 的闭式为 $G(n) = floor((n+1)/phi)$，因而单调且相邻项之差至多为 $1$。

#theorem[Skolem–Bang 不交定理][
设 $alpha, beta > 1$ 无理。则 $B(alpha) inter B(beta) = emptyset$ 当且仅当存在正整数 $r, s$ 使 $r / alpha + s / beta = 1$。
]

包含关系也有相应的判别；例如 $B(phi^3) subset B(phi)$，但 $phi^3$ 不是 $phi$ 的整数倍。

当 $1/(k+1) < alpha < 1/k$ 时，每个自然数在正指标序列 $n mapsto floor(n alpha)$ 中的重数只能是 $k$ 或 $k+1$。Möbius 约化 $alpha mapsto alpha/(1 - k alpha)$ 保持无理性并把斜率送到大于 $1$ 的范围；迭代 $k$ 次得到约化斜率 $beta$ 后，重数为 $k+1$ 的值恰为 $B(beta)$ 的项，重数为 $k$ 的正整数恰为共轭斜率 $beta/(beta-1)$ 的项。按重数归并两个整数列的运算满足交换律与结合律，且单调序列由其纤维重数唯一确定。将 $m+1$ 份 $bb(N)$ 归并得到序列 $n mapsto floor(n/(m+1))$，而与 $k$ 份 $bb(N)$ 归并使每个值的重数增加 $k$。

以 Zeckendorf 表示 $n = sum_(k in Z(n)) F_k$ 定义后继移位 $sigma(n) = sum_(k in Z(n)) F_(k+1)$ 与前驱移位 $tau(n) = sum_(k in Z(n)) F_(k-1)$，则 $floor((n+1) phi) = sigma(n) + 1$、$floor((n+1) phi^(-1)) = tau(n)$，且恒有 $tau(sigma(m) + 1) = m + 1$。下 Wythoff 集由 Zeckendorf 表示的最小指标的奇偶性刻画。

#theorem[Frobenius–Euler 多项式][
设 $F$ 为域，$u != 1$。扭曲差分算子 $Delta_u P (X) = P(X+1) - u P(X)$ 是单射，故对每个 $n$ 存在唯一多项式 $H_n(u, X) in F[X]$ 满足 $Delta_u H_n(u, X) = (1 - u) X^n$。
]
#proof[
由 $H_0(u) = 1$ 及比较系数所得的递归式得到存在性，单射性给出唯一性。
]

这些多项式构成 Appell 序列：$H_n(u, X+y) = sum_(k=0)^n binom(n,k) y^(n-k) H_k(u, X)$，并满足求导与反射恒等式；$u = -1$ 时回到经典 Euler 多项式。指数生成级数满足 $cal(H)(u, x; X) = cal(H)(u; X) e^(x X)$ 与 $(e^X - u) cal(H)(u, x; X) = (1 - u) e^(x X)$。复核 $K(u, x, z) = (1-u)/(e^z - u) e^(x z)$ 在 $z = 0$ 处解析，其 Taylor 系数为 $H_n(u, x)$，并在 $norm(z) < log(1 + norm(1-u)/2)$ 内绝对收敛。

#theorem[Nörlund 高阶 Bernoulli 数][
高阶 Bernoulli 数由 $B_n^((0)) = delta_(n,0)$ 与 $B_n^((r+1)) = sum_(k=0)^n binom(n,k) B_k^((r)) B_(n-k)$ 递归定义。记其指数生成级数为 $cal(B)^((r))(X)$，则在任意交换 $bb(Q)$-代数中有 $cal(B)^((r))(X) = cal(B)(X)^r$ 与 $cal(B)^((r))(X) (e^X - 1)^r = X^r$。
]

特别地 $B_n^((1))$ 是经典 Bernoulli 数，$B_1^((r)) = -r/2$，且阶数可加。复级数在 $norm(z) < 2 pi$ 内绝对收敛到 $(z/(e^z - 1))^r$。带参数族 $d_i$ 的高阶 Nörlund–Bernoulli 多项式由 $e^(s X) product_i cal(B)(d_i X)$ 定义，满足 Appell 加法公式、反射律与乘法定理；完全退化 Bernoulli 数则由 $L_lambda (X) / (e_lambda^1 (X) - 1)$ 的形式展开定义。

#theorem[超调和数][
超调和数由 $H_0^((r)) = 0$、$H_n^((0)) = 1/n$（$n >= 1$）与 $H_n^((r+1)) = sum_(j=1)^n H_j^((r))$ 定义。则对 $r >= 1$ 有 $H_n^((r)) = binom(n+r-1, r-1) (H_(n+r-1) - H_(r-1))$，且当 $norm(z) < 1$ 时 $sum_(n=0)^infinity H_n^((r)) z^n = - log(1-z) / (1-z)^r$。
]

加权和满足 $sum_(k=1)^n k H_k^((r)) = n H_n^((r+1)) - H_(n-1)^((r+2))$。Euler 的解析调和函数 $H_z = psi(z+1) + gamma$ 在自然数处与调和数一致，并满足移位递推；定向奇调和数 $O_n$ 给出半整数恒等式 $H_(n-1/2) - H_(-1/2) = 2 O_n$。其 $q$-模拟满足 Conway–Guy 公式的 $q$-模拟，并在 $q -> 1$ 时回到经典值；复阶解析延拓关于阶参数是整函数。在 $p$-进情形，设 $p$ 为奇素数且 $norm(q - 1) < 1$，Kim 的费米子 $p$-进 $q$-积分给出矩公式 $integral_(bb(Z)_p) x^n dif mu_(-q)(x) = H_n(-q^(-1))$，且 $norm(H_n(-q^(-1))) <= 1$；相应的指数生成级数在 $p$-进指数函数的收敛半径内收敛到 $(1 - (-q)^(-1)) / (exp(t) - (-q)^(-1))$。

== 伯努利多项式及其推广

设 $R$ 为交换的 $bb(Q)$-代数。伯努利多项式 $B_n(X) in R[X]$ 由形式指数生成级数
$ sum_(n=0)^infinity B_n(x) frac(X^n, n!) = frac(X e^(x X), e^X - 1) $ 唯一确定；取 $x=0$ 得到伯努利数 $B_n$。在有理系数多项式上，前向差分算子 $Delta P(X)=P(X+1)-P(X)$ 的离散反差分由
$ Sigma(X^n)=frac(1, n+1)(B_(n+1)(X)-B_(n+1)(0)) $ 线性延拓而得，并记 $Sigma^+=Sigma+"id"$。

#definition[高阶与多参数族][对整数阶 $m$，Nörlund 数由 $lr((frac(X, e^X-1)))^m=sum_(n=0)^infinity B_n^((m))X^n/n!$ 定义；对自然数阶，相应多项式为 $B_n^((alpha))(X)=sum_(k=0)^n binom(n,k) thin B_k^((alpha))X^(n-k)$。若 $omega$ 是有限指标集上的可逆参数族，Bernoulli–Barnes 多项式由 $e^(x X) product_i frac(X, e^(omega_i X)-1)=sum_n B_n(x divides omega)X^n/n!$ 定义。Apostol–Bernoulli、Apostol–Euler、Frobenius–Euler 及 Carlitz 退化多项式，分别以 $X/(lambda e^X-1)$、$2/(lambda e^X+1)$、$(1-u)/(e^X-u)$ 与退化指数 $e_lambda^x(X)$ 取代上述核。]

这些族都是 Appell 序列：$B_n(x+y)=sum_k binom(n,k) thin B_k(x)y^(n-k)$，且 $B_(n+1)'(x)=(n+1) thin B_n(x)$。高阶情形满足阶数加法卷积
$ B_n^((alpha+beta))(x+y)=sum_k binom(n,k) thin B_k^((alpha))(x) thin B_(n-k)^((beta))(y) $，以及反射关系 $B_n^((alpha))(alpha-x)=(-1)^n thin B_n^((alpha))(x)$。下降阶乘由高阶多项式给出：$X^(underline(k))=B_k^((k+1))(X+1)$。

#theorem[求和与卷积恒等式][对 $P in bb(Q)[X]$，有
$ sum_(m=0)^(n-1)P(m)=(Sigma P)(n), quad sum_(m=0)^n P(m)=(Sigma^+P)(n) $。
特别地，$sum_(r=0)^(d-1)(z+r)^p=frac(B_(p+1)(d+z)-B_(p+1)(z), p+1)$。Bernoulli 多项式的 Dilcher 卷积为
$ sum_(j=0)^n binom(n,j) thin B_j(v) thin B_(n-j)(w)=n(v+w-1) thin B_(n-1)(v+w)-(n-1) thin B_n(v+w) $；
Euler 多项式满足 $E_n(X+1)+E_n(X)=2X^n$，其卷积为
$ sum_(j=0)^n binom(n,j) thin E_j(v) thin E_(n-j)(w)=2(1-v-w) thin E_n(v+w)+2E_(n+1)(v+w) $。
Genocchi 数满足 $G_n=2(1-2^n) thin B_n$ 及 $G_n(X+1)+G_n(X)=2n thin X^(n-1)$；多伯努利数则由 Stirling 数展开，并在 $k=1$ 时回到经典情形。]

把 $B_n$ 作为权序列时，可在任意交换的 $bb(Q)$-代数上定义线性赋值泛函 $cal(L)_B(X^n)=B_n$。Gessel 位移公式表明，对 $f in R[X]$ 与 $d in bb(N)$，
$ cal(L)_B(f(z+d+X))=cal(L)_B(f(z+X))+sum_(r=0)^(d-1)f'(z+r) $。
以两个周期参数 $alpha,beta$ 作二重 Bernoulli 多项式，其生成核为
$ Phi(t;gamma divides alpha,beta)=t^2 e^(-gamma t)/((1-e^(-alpha t))(1-e^(-beta t))) $；它关于周期对称，在正周期下恒正，关于 $t$ 光滑，且 $t=0$ 处的 $n$ 阶导数为 $(-1)^n thin B_n^((2))(gamma divides alpha,beta)/(alpha beta)$。该族满足齐次性、Appell 导数关系与补反射；奇数阶在中点处消失。

在特征零域上，$q$-括号满足 $[x+y]_q=[x]_q+q^x[y]_q$，并由此构造加权 $q$-Bernstein 算子；它们在单位区间上非负，组成单位分解，并在 $q=1$ 或权为零时退化为经典 Bernstein 多项式。广义 $(h,q)$-Genocchi 数由相应的 umbral 递推唯一确定，在 $q=1$ 时回到经典 Genocchi 数。

伯努利核 $g(x,z)=z e^(x z)/(e^z-1)$ 在 $z=0$ 处取可去值 $1$，在 $|z|<2pi$ 内全纯，系数估计给出 $|B_k(y)/k!|<=4/(2pi)^k$（$0<=y<=1$）。Euler 核 $2e^(x z)/(e^z+1)$ 在 $|z|<pi$ 内全纯，两者在原点处的逐阶导数分别恢复相应多项式。Howard 超几何核 $e^(x z)/{}_1F_1(1;N+1;z)$ 在 $|z|<2pi$ 内无零点且全纯；Bernoulli–Barnes 核在每个 $norm(omega_i s)<2pi$ 的邻域内全纯。周期伯努利函数满足 Raabe 乘法公式，并由此给出单位区间上的 Euler–Maclaurin 公式及积分余项。

#theorem[Fourier 展开与解析特殊值][当 $k>=2$ 时，$L_k(x,c)=B_k({x})$（$c in bb(Z)$），而 $k=1$ 的对称部分和逐点收敛到中点正则化的周期伯努利函数。实双曲级数给出 $sum_n E_n x^n/n!=1/op("cosh")(x)$（$|x|<1$），以及 $-op("tanh")(x)$ 的重标度偶伯努利展开。负整数处的 zeta 值为 $zeta(-1-2m)=-B_(2m+2)/(2m+2)$。]

#theorem[整性与分子整除][每个 Genocchi 数都是整数，且 $n$ 的奇数部分整除 $G_n$；同时 $E_n(0)=G_(n+1)/(n+1)$ 的既约分母只含不超过 $v_2(n+1)$ 的二幂。若素数 $q$ 满足 $(q-1) divides.not 2k$，则 $q^(v_q(2k))$ 整除 $B_(2k)$ 既约分子的绝对值。特别地，$gcd(p-1, abs(op("num")(B_(p-1))))$ 中素数 $q$ 的指数，在 $(q-1) divides.not (p-1)$ 时等于 $v_q(p-1)$，否则为零。]

#proof[求和公式由 $Sigma$ 的定义对单项式逐项验证，再由线性性推出；卷积恒等式比较形式生成级数的系数。解析陈述由核在原点附近的幂级数展开与 Cauchy 估计得到，算术结论则把形式级数恒等式与既约分数的素数赋值比较。]

Changhee 多项式由生成关系 $(2+X)cal(C)(x,X)=2(1+X)^x$ 确定，并满足差分方程 $"Ch"_n(X+1)+"Ch"_n(X)=2X^(underline(n))$。它们与 Euler 多项式通过第一、第二类 Stirling 数互相展开；其复生成核 $2(1+z)^x/(2+z)$ 在单位圆盘内收敛于相应 Taylor 级数。把 $X$ 替换为 $log(1+X)$ 或 $e^X-1$，可在 Changhee 与 Euler 生成级数之间往返。

退化参数趋于零时，Carlitz 多项式连续地回到相应的经典多项式；Apostol、Frobenius–Euler 与多伯努利族在参数取经典值时亦分别退化为 Bernoulli、Euler 或其平移形式。二重 Bernoulli 核还具有紧区间上的 Taylor 余项估计与大参数指数上界；Fourier 核积分则给出 $(m+c)^(-s)$ 的表示及周期 Bernoulli 函数的均值消没。

== Bhargava 阶乘、二元型与素数间隙

设 $R$ 为 Dedekind 整环，$S$ 为 $R$ 的子集，$frak(p)$ 为高度一素理想，$v_frak(p)$ 为相应的赋值。称序列 $a_0, a_1, dots$ 为 $S$ 的 $frak(p)$-排序，若每个 $a_n in S$，且对任意 $x in S$ 都有
$ v_frak(p)(product_(j<n)(x - a_j)) <= v_frak(p)(product_(j<n)(a_n - a_j)) $。
无限子集对每个高度一素理想都存在这样的排序。

#definition[Bhargava 赋值][对无限集 $S$ 与 $n in bb(N)$，令
$ nu_(S,frak(p))(n) = v_frak(p)(product_(j<n)(a_n - a_j)) $，
其中 $a$ 为任一 $frak(p)$-排序。此值与排序的选取无关，关于 $n$ 单调不减，且只有有限多个 $frak(p)$ 使其非零。]

#theorem[首一多项式的赋值上界][若 $S$ 无限，$P$ 为 $n$ 次首一多项式，则存在 $x in S$ 使 $P(x) != 0$ 且 $v_frak(p)(P(x)) <= nu_(S,frak(p))(n)$。]

#proof[贪心乘积 $product_(j<n)(X - a_j)$ 在 $S$ 上的取值都落在 $frak(p)^(nu_(S,frak(p))(n))$ 中；若 $P$ 的全部取值都落入更高次幂，以首一性比较两者之差即得矛盾。]

第 $n$ 个 Bhargava 阶乘理想为 $lr([n])!_(S,R) = product_frak(p) frak(p)^(nu_(S,frak(p))(n))$，局部递推上同调 $a_(S,frak(p))(n) = nu_(S,frak(p))(n) - nu_(S,frak(p))(n-1)$ 给出相应的递推理想。在仿射变换 $x mapsto a x + b$（$a != 0$）下有 $lr([n])!_(a S + b, R) = (a^n) lr([n])!_(S,R)$。对整数环，$lr([n])!_(bb(Z)) = n!$，而公差为 $a$ 的算术级数给出 $a^n n!$。

若 $R$ 的剩余类域都有限，记 $q_frak(p)$ 为 $R slash frak(p)$ 的元素个数，并令 $w_q(n) = sum_(j=1)^n floor(n / q^j)$。Pólya–Ostrowski 定理给出 $nu_(R,frak(p))(n) = w_(q_frak(p))(n)$。引入 Ostrowski 理想 $Pi_q(R) = product_(q_frak(p) = q) frak(p)$，则
$ lr([n])!_(R,R) = product_(q=2)^n Pi_q(R)^(w_q(n)) $。
全部阶乘理想均为主理想，当且仅当所有 $Pi_q(R)$（$q >= 2$）均为主理想；这些理想类生成的类群子群称为 Pólya–Ostrowski 群。对数域 $K$，令 $b_K(n) = log "Nm"(lr([n])!_(cal(O)_K) slash lr([n-1])!_(cal(O)_K))$，则 $b_K(n) = sum_(d divides n) Lambda_K(d)$，且
$ sum_(n >= 1) b_K(n) n^(-s) = zeta(s) lr((- frac(zeta_K'(s), zeta_K(s)))) quad (op("Re") s > 1) $。
右端在 $s = 1$ 处展开为 $(s-1)^(-2) + (gamma - gamma_K)(s-1)^(-1) + O(1)$，其中 $gamma_K$ 是 $K$ 的 Euler–Kronecker 常数，$gamma_bb(Q) = gamma$。

二元二次型 $f = (a, b, c)$ 的极化型 $B_f(u,v) = 2 a u_1 v_1 + b(u_1 v_2 + u_2 v_1) + 2 c u_2 v_2$ 给出它与二次映射、二元二次齐次多项式之间的典范线性同构，这些同构不要求 $2$ 可逆。加倍 Gram 矩阵的行列式等于 $-"disc"(f)$。$2 times 2$ 矩阵通过伴随矩阵作变量替换作用于二元二次型，使判别式乘以 $("det" M)^2$；限制到 $"SL"_2(R)$ 即通常的作用，而乘以 $("det" g)^(-1)$ 的扭转作用保持判别式。$"GL"_2(bb(Z))$ 的轨道恰好是 $"SL"_2(bb(Z))$ 的轨道与反射轨道的并。

对 $n$ 次齐次二元型 $F$，经典判别式满足 $D_n(c F) = c^(2(n-1)) D_n(F)$；若以可逆矩阵 $M$ 作线性变量替换，则判别式变为 $("det" M)^(n(n-1)) D_n(F)$。线性因子之积的判别式为 $product_(i<j)(a_i b_j - a_j b_i)^2$。基本区域 $cal(R)_F = lr(\{ (x, y) in bb(R)^2 | abs(F(x,y)) <= 1 \})$ 的面积记为 $A_F$，Bean 不变量 $Q_n(F) = abs(D_n(F))^(1/(n(n-1))) A_F$ 在数乘与 $"GL"_2(bb(R))$ 变换下不变。Mahler 定理断言，当 $n >= 3$ 且 $D_n(F) != 0$ 时 $A_F$ 有限，并等于 $integral_(-infinity)^(infinity) abs(F(x,1))^(-2/n) dif x$。

#theorem[Bean 极值型][对 $n >= 3$，令 $F_n^* = product_(k=1)^n (sin(k pi / n) X_0 - cos(k pi / n) X_1)$。则
$ D_n(F_n^*) = 2^(-n(n-1)) n^n, quad A_(F_n^*) = 2^(2 - 2/n) B(1/2 - 1/n, 1/2), $
故 $Q_n(F_n^*) = 2^(1 - 2/n) n^(1/(n-1)) B(1/2 - 1/n, 1/2)$，且当 $n -> infinity$ 时趋于 $2 pi$。Bean 猜想断言：在判别式非零的 $n$ 次齐次二元型中，$Q_n$ 的最大值由 $F_n^*$ 及其数乘与实线性变换取得。]

正定整二元二次型在 $"SL"_2(bb(Z))$ 下等价于唯一的约化型，构造性 Gauss 约化给出终止算法，并可显式读出主型本原表示的坐标。若判别式 $-D$ 只有一个本原约化型，则不整除 $D$ 的素数 $p$ 被主型表示，当且仅当 $-D$ 是模 $p$ 的平方；这对九个 Heegner 判别式均成立。判别式 $D > 0$ 非平方时，约化步骤是本原约化型有限集上的置换，两个约化型真等价当且仅当同属一个循环，而循环与二次序的窄 Picard 群一一对应。负判别式的本原约化型 $f = (a, b, c)$ 所给的 Picard 类满足平方等于 $1$，当且仅当 $b = 0$、$a = b$ 或 $a = c$。因此二次序的 Picard 群是初等 $2$-群，当且仅当每个本原约化型都满足这一条件；若此时共有 $2^k$ 个本原约化型，则该群同构于 $(bb(Z) slash 2 bb(Z))^k$。

#definition[素数可容许集][有限集 $H subset bb(N)$ 称为素数可容许的，若对每个素数 $p$，$H$ 模 $p$ 所占的剩余类少于 $p$ 个。]

这正是局部障碍：若 $H$ 不可容许，则对充分大的 $n$，$n + H$ 不能全为素数；反之，$n + H$ 中的素数个数不超过 $abs(H)$。映射 $n mapsto (n+2)!$ 的任意有限像总是素数可容许的。

#theorem[Maynard–Tao 素数簇定理][对每个 $m$，存在 $k >= m$，使每个基数不小于 $k$ 的素数可容许有限集 $H$ 都满足：存在任意大的 $n$，使 $n + H$ 含有至少 $m$ 个素数。]

这一结论是算术级数情形在模数 $1$、剩余类 $0$ 时的特例。

特别地，存在 $B$ 使任意长的区间中都含有长度为 $B$、含 $m$ 个素数的区间，从而相邻素数的间隙有界；还存在 $r$，使每个 $r$ 元自然数子集都含有两个元素，其差是两个素数之差。

在数域 $K$ 的整数环 $cal(O)_K$ 中，有限集 $H$ 称为理想可容许的，若模每个非零素理想 $P$ 所占的剩余类数严格小于 $P$ 的绝对范数；素数可容许的整数集在任意数域中都提升为理想可容许集，而非理想可容许集存在局部障碍：某个素理想整除每个平移 $alpha + H$ 中的至少一个元素。相异元素之差的绝对范数的最大值称为 $H$ 的范数直径。Sierpiński 定理断言：对任意间隙参数 $H$ 与界 $B$，存在素数 $q > B$，使闭区间 $lr([ q - H, q + H ])$ 中除 $q$ 外再无素数。

称 $k$-元组 $h_1, dots, h_k$ 为素数产生的，若有无穷多个 $n$ 使所有 $n + h_i$ 同时为素数。Tao–Ziegler 定理给出严格递增序列 $h_1 < h_2 < dots$，其每个初始段都是素数产生的；特别地，对每个 $k$ 都存在严格递增的素数产生 $k$-元组。

== 轴平行盒的括号覆盖与 Carmichael 数

设 $cal(C)_d$ 为单位立方体 $[0, 1]^d$ 中锚定于原点的半开盒族，即各坐标满足 $0 <= t_i < x_i$（$x in [0, 1]^d$）的盒；$cal(R)_d$ 为一般的轴平行半开盒族。对 $bb(R)^d$ 的子集族 $cal(F)$，一对集合 $A subset.eq B$ 称为 $cal(F)$ 中的 $delta$-括号，如果 $A, B in cal(F)$ 且体积差 $lambda^d(B) - lambda^d(A) <= delta$。若有限族 $cal(B)$ 的成员都是 $delta$-括号，并且每个 $C in cal(F)$ 都被某个 $(A, B) in cal(B)$ 夹住，即 $A subset.eq C subset.eq B$，则称 $cal(B)$ 为 $cal(F)$ 的 $delta$-括号覆盖。

#definition[括号数与覆盖数][记 $N_"br"(cal(F), delta)$ 为 $cal(F)$ 的 $delta$-括号覆盖的最小基数，不存在有限覆盖时取无穷大；记 $N(cal(F), delta)$ 为有限子族 $Gamma subset.eq cal(F)$（可并入空集）的最小基数，使得每个 $C in cal(F)$ 都被 $Gamma$ 中体积差不超过 $delta$ 的一对集合从内外两侧夹住。]

#theorem[括号数的双侧估计][对任意整数 $d >= 1$ 与实数 $delta > 0$，
$ delta^(-d) <= N_"br"(cal(C)_d, delta) <= frac(d^d, d!) (delta^(-1) + 1)^d . $]

#proof[下界来自盒体积的算术—几何平均不等式 $product_(i=1)^d (v_i^d - u_i^d) <= (V_v - V_u)^d$，一个 $delta$-括号所能覆盖的角点区域体积因此受 $delta^d$ 控制，覆盖的基数至少为 $delta^(-d)$。上界由坐标切片与维数归纳给出：每一步沿一个坐标方向把立方体切成 $O(d \/ delta)$ 个薄片，再在各薄片上递归地构造覆盖。]

把角点空间 $[0, 1]^d$ 上的括号覆盖与盒族 $cal(C)_d$ 的括号覆盖互相转换，基数不增，故两者的括号数恒等。非锚定盒族可由锚定盒族控制：
$ N_"br"(cal(C)_d, delta) <= N_"br"(cal(R)_d, delta) <= N_"br"(cal(C)_d, delta / 2)^2 , $
上界由逐坐标反射与两次覆盖配对得到。括号数与覆盖数之间有 $N(cal(F), delta) <= 2 N_"br"(cal(F), delta)$，以及 $2 N_"br"(cal(F), delta) <= (N(cal(F), delta) + 1)(N(cal(F), delta) + 2)$（设空集属于 $cal(F)$），其中的一次平移不可去除。给定上角点 $z$ 与 $0 <= delta <= V_z = product_i z_i$，体积最大的 $delta$-括号的下角点为 $(1 - delta / V_z)^(1/d) z$；当 $d >= 2$ 时它在所有含 $z$ 的 $delta$-括号中唯一达到最大体积，而在 $d = 1$ 时唯一性失效。

#lemma[加权对数黎曼和][对每个整数 $N >= 1$，
$ 1/2 <= sum_(h=1)^N "ln"(1 + 1/h) (h/N)^2 <= 1/2 + 1/(2N) . $]

#proof[把 $"ln"(1 + 1/h)$ 写成交错级数 $h^(-1) - h^(-2) sum_(k >= 0) (-1)^k h^(-k) / (k + 2)$，用 $1/h - 1/(2h^2) <= "ln"(1 + 1/h) <= 1/h$ 逐项估计，再与 $sum_h h^2$ 的显式值比较，余项之和不超过 $1/(2N)$。]

取 $N = 2^p$ 即得二进黎曼和，其误差不超过 $2^(-p-1)$；同一组估计还给出 $0.69314718 < "ln" 2 < 0.69314719$。

对 $[0, 1]^d$ 中的 $n$ 点配置 $P$，星偏差定义为 $d^*_infinity(P) = sup_(C in cal(C)_d) abs(lambda^d(C) - A(P, C) / n)$，其中 $A(P, C)$ 是落入 $C$ 的点数；记 $d^*_infinity(n, d)$ 为其最小值，$n^*_infinity(epsilon, d)$ 为使 $d^*_infinity(n, d) <= epsilon$ 成立的最小 $n$。括号覆盖给出夹逼：若 $A subset.eq C subset.eq B$，则 $C$ 的归一化局部偏差不超过两端点偏差与 $lambda^d(B) - lambda^d(A)$ 之和，因此一个 $delta$-括号覆盖把星偏差压到各端点偏差的最大值再加 $delta$。

#theorem[逆星偏差的界][存在绝对常数 $c, C > 0$ 与 $epsilon_0 > 0$，使对所有 $d >= 1$ 与 $0 < epsilon <= epsilon_0$，
$ c d epsilon^(-1) <= n^*_infinity(epsilon, d) <= C d epsilon^(-2) ; $
当 $d$ 固定时，存在 $C_d > 0$ 使 $n^*_infinity(epsilon, d) <= C_d epsilon^(-1) (1 + "ln" epsilon^(-1))^(d - 1)$。]

#proof[上界是 $d^*_infinity(n, d) <= C sqrt(d / n)$ 的等价形式，下界属于 Hinrichs 与 Steinerberger，固定维数的情形由 Hammersley 点集给出。概率证明则对指示函数用 Hoeffding 不等式：若一个 $(epsilon / 2)$-括号覆盖 $cal(B)$ 满足 $2 abs(cal(B)) e^(-n epsilon^2 / 2) <= 1$，则存在 $n$ 点配置使星偏差不超过 $epsilon$。]

整数 $m > 1$ 称为 Carmichael 数，如果它不是素数且对每个与 $m$ 互素的整数 $a$ 都有 $a^(m-1) equiv 1 ("mod" m)$。Korselt 判别法把这一条件化为：$m$ 无平方因子且每个素因子 $p$ 满足 $p - 1 divides m - 1$。Carmichael 的除子定理给出更强的 $p - 1 divides m / p - 1$，从而 $p^2 < m$；任意两个素因子还满足 $p divides.not q - 1$。

#theorem[Kellner–Sondow 数字和判别][记 $s_p(m)$ 为 $m$ 的 $p$ 进制数字和。整数 $m > 1$ 是 Carmichael 数，当且仅当 $m$ 无平方因子，且对每个素因子 $p$ 都有 $p <= s_p(m)$ 与 $s_p(m) equiv 1 ("mod" p - 1)$。]

#proof[数字和满足 $s_p(m) equiv m ("mod" p - 1)$，故第二个条件等价于 $p - 1 divides m - 1$；条件 $p <= s_p(m)$ 则排除了 $p^2$ 整除 $m$ 的情形，于是与 Korselt 判别法吻合。]

若进一步要求每个素因子 $p$ 满足 $s_p(m) = p$，则称 $m$ 为本原 Carmichael 数。$561$ 是最小的 Carmichael 数，但 $s_3(561) = 7 != 3$；$1729$ 则是本原的，因为 $s_7(1729) = 7$、$s_13(1729) = 13$、$s_19(1729) = 19$。

Carmichael 数的构造依赖有限阿贝尔群 $G$ 中的子集积。记 $D(G)$ 为 Davenport 常数，$Omega(n)$ 为 $n$ 的素因子个数，并定义 Baker–Schmidt 阈值
$ B_"BS"(G) = Omega(abs(G)) (ceil(frac("exp"(G)^2, 2) "ln"(2 abs(G))) + ceil("log"_2 (2 abs(G))) + 2) , $
其中 $"exp"(G)$ 为 $G$ 的指数。若 $G$ 中非单位元族 $(s_i)_(i in I)$ 满足 $abs(I) >= B_"BS"(G)$，则存在非平凡子群 $H$，其每个元素都可表为某个非空子集积；由此得到 $D(G) <= B_"BS"(G) + 1$。进一步，若 $D(G) <= r <= abs(P')$，则 $P'$ 中大小不超过 $r$ 且乘积为 $1$ 的非空子集至少有 $(abs(P') / r)^(r - D(G))$ 个。

最后考虑算术级数中的 Carmichael 数，记 $C_(a, M)(X)$ 为不超过 $X$ 且同余于 $a$ 模 $M$ 的 Carmichael 数个数。

#theorem[Matomäki 的二次剩余定理][对每个模数 $M >= 1$，存在 $X_0 >= 561$，使当 $X >= X_0$ 时，对每个满足 $"gcd"(a, M) = 1$ 且为模 $M$ 二次剩余的剩余类 $a$，都有 $C_(a, M)(X) >= X^(1/5)$。特别地，每个这样的剩余类含有无穷多个 Carmichael 数。]

#proof[证明以 Alford–Granville–Pomerance 的例外模数素数定理为输入：对 $0 < B < 5/12$，除去至多有限个例外除数，模数不超过 $x^B$ 的互素剩余类中的素数个数有对数级下界；配合二次剩余类的中国剩余定理粘合与上述子集积计数即得结论。互素性与 $M >= 1$ 的假设均不可去：模数为 $0$ 时计数恒为零，而 $M = 4$、$a = 0$ 时所有 Carmichael 数都是奇数。]

== 多项式的模分解与切博塔廖夫密度

设 $G$ 为群，$H <= G$ 为子群，记 $N_G(H)$ 为 $H$ 的正规化子。

#definition[共轭并][
$ U_G(H) = union.big_(g in G) g H g^(-1) = lr(\{ x in G | exists g in G, g x g^(-1) in H \}) . $
]

元素 $x$ 属于 $U_G(H)$ 当且仅当它的共轭类与 $H$ 相交。共轭并对子群包含单调，在共轭作用下不变，并且 $U_G(H) = H$ 当且仅当 $H$ 正规；平凡子群与全群的共轭并分别是 $lr(\{1\})$ 与 $G$。

#lemma[Jordan 计数不等式][设 $G$ 为有限群，$H <= G$。则
$ abs(U_G(H)) <= 1 + lr([G : N_G(H)]) (abs(H) - 1) , quad abs(U_G(H)) <= abs(G) - lr([G : H]) + 1 . $
]

把 $U_G(H)$ 按共轭类分解，每个与 $H$ 相交的共轭类至多由 $lr([G : N_G(H)])$ 个共轭子群贡献，后一界则由 $H$ 的陪集分解给出。当 $abs(H)$ 为素数时，不同的共轭子群只交于单位元，故第一个界取等。Jordan 定理断言 $U_G(H) = G$ 当且仅当 $H = G$；等价地，真子群 $H$ 的共轭并的补集至少含有 $lr([G : H]) - 1$ 个元素。特别地，若 $X subset G$ 与每个共轭类相交，则 $X$ 生成 $G$。在有限群中，$abs(U_G(H)) = abs(H)$ 当且仅当 $H$ 正规。

以下设 $K$ 为数域，$cal(O)_K$ 为其整数环，$frak(p)$ 遍历 $cal(O)_K$ 的非零素理想。对 $f in bb(Z)[X]$，以 $d_f(frak(p))$ 记 $f$ 模 $N(frak(p))$ 的因子次数多重集，并以 $bb(F)_p$ 记 $p$ 元域。

#definition[模分解素数集与模根素数集][设 $f in bb(Z)[X]$，$mu$ 为正整数的多重集。定义
$ cal(F)_f(mu) = lr(\{ frak(p) | d_f(frak(p)) = mu \}) , quad cal(R)_f = lr(\{ frak(p) | exists x in bb(F)_(N(frak(p))), (f mod N(frak(p)))(x) = 0 \}) . $
]

集合 $cal(F)_f(mu)$ 随 $mu$ 两两不交。记 $cal(M)_d$ 为和为 $d$ 的正整数多重集构成的有限集；若 $f$ 首一且 $d = op("deg")(f)$，则 $mu in.not cal(M)_d$ 时 $cal(F)_f(mu) = emptyset$，并且
$ cal(R)_f = union.sq.big_(mu in cal(M)_d, thin 1 in mu) cal(F)_f(mu) . $

设 $E / K$ 为数域的有限扩张。完全分裂素数集 $"Spl"(E/K)$ 由在 $E$ 中恰有 $lr([E : K])$ 个上方素理想的 $frak(p)$ 组成；次数一素数集（亦称 Bauer 素数集）$"Spl"_1(E/K)$ 由存在惯性次数为 1 的上方素理想的 $frak(p)$ 组成。二者沿塔 $K subset E_1 subset E_2$ 反向单调，并对 $K$-代数同构不变。若 $L / K$ 为有限伽罗瓦扩张，则去掉分歧素数后 $"Spl"_1(L/K) = "Spl"(L/K)$，即恒等元的 Frobenius 纤维，故二者只差有限多个素数。

设 $M / K$ 有限伽罗瓦，$G = "Gal"(M/K)$，$E$ 为中间域，$H = "Gal"(M/E)$。则 $"Spl"_1(E/K)$ 的自然密度为 $abs(U_G(H)) / abs(G)$，从而
$ 1 / lr([E : K]) <= abs(U_G(H)) / abs(G) <= 1 - (lr([E : K]) - 1) / lr([M : K]) . $
取到下界当且仅当 $E / K$ 正规；密度为 1 当且仅当 $E = K$，此时补集有限。若 $lr([E : K]) > 1$，则补集的自然密度至少为 $(lr([E : K]) - 1) / lr([M : K])$，特别地有无穷多素数没有次数一的上方素理想。

#theorem[Frobenius 多项式密度定理][设 $f in bb(Z)[X]$ 首一且 $op("disc")(f) != 0$，并设 $M$ 为 $bb(Q)$ 的有限伽罗瓦扩张，$f$ 在 $M$ 中分裂。则对每个正整数多重集 $mu$，$cal(F)_f(mu)$ 的自然密度与 Dirichlet 密度都等于 $G = "Gal"(M / bb(Q))$ 中在 $f$ 的根上作用时循环型为 $mu$ 的元素所占的比例。]

#proof[由 Dedekind 循环型定理，对不整除 $op("disc")(f)$ 且在 $M$ 中不分歧的素数 $p$，$f mod p$ 的因子次数多重集恰为算术 Frobenius 元在根集上的循环型；再对 $G$ 按循环型分类应用切博塔廖夫密度定理。]

特别地，$f$ 模 $p$ 完全分裂的素数密度为 $1 / abs(G)$；$f$ 模 $p$ 不可约的素数密度为 $G$ 中作用为 $d$-循环的元素比例，其中 $d = op("deg")(f) >= 2$；而 $cal(R)_f$ 的密度为 $G$ 中至少固定一个根的元素比例。

#theorem[Kronecker 根密度定理][设 $f in bb(Z)[X]$ 首一、$op("disc")(f) != 0$ 且在 $bb(Q)$ 上不可约，$d = op("deg")(f)$。则 $cal(R)_f$ 的密度 $delta$ 满足 $1 / d <= delta <= 1$，并且以下条件等价：其一，$d = 1$；其二，$f$ 有整数根；其三，$cal(R)_f$ 的自然密度为 1。同一刻画对 Dirichlet 密度也成立。]

#proof[Burnside 的加权公式给出 $sum_(mu in cal(M)_d) m_1(mu) op("dens")(cal(F)_f(mu)) = 1$，其中 $m_1(mu)$ 是 $mu$ 中 1 的重数；由 $m_1(mu) <= d$ 对含 1 的 $mu$ 求和即得下界，取等的分析则归结为 $d = 1$。]

若 $d > 1$，则 $cal(R)_f$ 的补集有正密度，特别地存在无穷多素数 $p$ 使 $f mod p$ 无根。不可约性假设不可去掉：Legendre–Steinitz 多项式
$ g = (X^2 + 1)(X^2 - 2)(X^2 + 2) $
首一、6 次且无有理根，但每个素数处 $g mod p$ 都有根，故 $cal(R)_g$ 的密度为 1。

上述结论可推广到非首一情形。设 $f = sum_(i=0)^d a_i X^i in bb(Z)[X]$，$d > 0$，$c = a_d != 0$，且 $f$ 在 $bb(Q)$ 上可分。其首一化为
$ f^(*) = X^d + sum_(i < d) a_i c^(d - 1 - i) X^i = c^(d - 1) f(X / c) , $
它与 $f$ 同次数，满足 $op("disc")(f^(*)) = c^((d - 1)(d - 2)) op("disc")(f)$；二者的分裂域与伽罗瓦群自然同构，根集由 $alpha arrow.r.bar c alpha$ 对应，循环型不变。除整除 $c$ 的素数外，$f mod p$ 有根当且仅当 $f^(*) mod p$ 有根，故 $cal(R)_f$ 与 $cal(R)_(f^(*))$ 只差有限多个素数，模根密度定理对 $f$ 同样成立。例如 $2X^2 + 1$ 的首一化为 $X^2 + 2$，其模根素数集的自然密度恰为 $1 / 2$。作为工具，若素数集 $S$ 对每个 $epsilon > 0$ 都被自然密度小于 $epsilon$ 的素数集覆盖至多除去有限集，则 $S$ 的自然密度为 0。

最后考虑扩张族。设 $k$ 为数域，$Omega$ 为包含 $k$ 的域。固定次数的扩张族 $cal(F)_k^d (Omega)$ 由 $Omega / k$ 的满足 $lr([K : k]) = d$ 的有限中间域组成；给定传递子群 $G <= S_d$，伽罗瓦闭包族 $cal(F)_k^(d, G)(Omega)$ 由正规闭包的伽罗瓦群在根上的作用同构于 $G$ 的那些 $K$ 组成。对子族 $S$，二进判别式窗口为
$ S(Q) = lr(\{ K in S | Q < abs(op("disc")(K)) <= 2Q \}) . $
由 Hermite 定理，$S(Q)$ 有限，且对 $S subset cal(F)_k^d (Omega)$ 与 $Q >= 1$ 有 $abs(S(Q)) <= C Q^(D(D+1))$，其中 $D = d lr([k : bb(Q)])$；相应的对数计数指数为 $alpha_S = liminf_(Q -> infinity) ("log" abs(S(Q))) / ("log" Q)$ 与 $beta_S = limsup_(Q -> infinity) ("log" abs(S(Q))) / ("log" Q)$。

相对次数一素数集 $cal(P)_(K/k)^(1)$ 由在 $cal(O)_k$ 之上分歧指数与惯性次数都等于 1 的 $cal(O)_K$ 的非零素理想组成，并记 $pi_(K/k)^(1)(x)$ 为其中范数不超过 $x$ 的素理想个数。

#theorem[扩张族中的素数计数下界][设 $d >= 2$，$S$ 为 $cal(F)_k^(d, G)(Omega)$（$G = S_d$，或 $d$ 为素数而 $G$ 传递），或 $S = cal(F)_k^d (Omega)$ 且 $d$ 为素数。则存在显式常数与有效阈值，使得对二进判别式窗口 $S(Q)$ 中的每个 $K$，当 $x$ 充分大时 $pi_(K/k)^(1)(x)$ 有一个有效的正下界，其形式与 $x$ 有关而对窗口内的 $K$ 一致；对称群与素数次数的特例给出相应的更精确形式。]

逐点的有效切博塔廖夫界通常随判别式指数增长，而这里的界在整个二进窗口上一致。当 $k = bb(Q)$ 且 $d = 1$ 时窗口为空（$abs(op("disc")(bb(Q))) = 1$），故该情形无条件成立，也说明 $d >= 2$ 的假设是必要的。

== 阿廷–赫克特征、类域对偶与阿廷 L 函数的分解

设 $L/K$ 为数域的有限阿贝尔扩张，$C_K$ 为 $K$ 的伊代尔类群。整体互反律给出满同态 $C_K arrow.r.twohead "Gal"(L/K)$，其核是开子群 $N_(L/K)(C_L)$。于是伽罗瓦群的每个复特征都可以沿此映射拉回，成为 $K$ 上的赫克特征。

#definition[阿廷–赫克特征][对特征 $chi : "Gal"(L/K) -> bb(C)^times$，令 $psi_chi$ 为 $chi$ 与阿廷互反映射的复合，即 $psi_chi(c) = chi("Art"_(L/K)(c))$。由于阿廷映射的核是开子群，$psi_chi$ 是 $K$ 上有限阶的赫克特征，并且 $chi |-> psi_chi$ 是群同态。]

#theorem[阿廷–赫克特征的刻画][$K$ 上的赫克特征 $psi$ 来自 $"Gal"(L/K)$ 的某个特征，当且仅当它在范数群 $N_(L/K)(C_L)$ 上平凡。等价地，沿 $L/K$ 的范数作基变换的同态，其核恰好是上述阿廷–赫克同态的像。]

#proof[阿廷映射的核就是范数群，故拉回的特征在该群上平凡；反之，若 $psi$ 在核上平凡，则它下降为商群上的特征，而阿廷映射给出该商群与伽罗瓦群的同构。]

取定 $L/K$ 的可容许模 $frak(m)$，同样可以把伽罗瓦特征拉回为模 $frak(m)$ 的射线类特征。互反律因此在特征群层面给出一族同构：射线类域、希尔伯特类域、狭希尔伯特类域以及整环的环类域的伽罗瓦特征群，分别同构于相应射线类群、理想类群、狭类群与皮卡群的特征群。这些对应在塔中相容：沿域扩张限制阿廷符号，与沿伽罗瓦群的限制同态膨胀特征，给出同一个赫克特征。

#theorem[导子与判别式][对每个特征 $chi$，$psi_chi$ 的赫克导子等于阿廷子扩张 $L^(op("ker") chi) / K$ 的类域导子，其有限素数支集恰为该扩张的分歧素数。进一步，$cal(O)_L$ 相对于 $cal(O)_K$ 的判别式等于所有 $chi$ 的有限导子之积；射线类域的相应公式同样成立。]

#proof[导子的局部刻画由惯性子群给出：素理想不在导子中，当且仅当对应惯性子群落在 $op("ker") chi$ 内。对所有特征求积即得判别式公式。]

每个 $chi$ 由此确定唯一的本原射线类特征，其权在 $L^(op("ker") chi)$ 上与 $chi$ 的伽罗瓦权完全一致，非本原的权则是它的限制。局部欧拉因子可按特征分解为 $product_(frak(P) | frak(p)) (1 - X^(f(frak(P) slash frak(p))))$，这是把分解从局部搬到全局的关键一步。

#theorem[高木–阿廷分解][当 $op("Re") s > 1$ 时，
$ zeta_L(s) = product_chi L(s, psi_chi) = zeta_K(s) product_(chi != 1) L(s, psi_chi) $。
该分解把 $zeta_L$ 亚纯延拓到半平面 $op("Re") s > 1 - 1 slash [K : bb(Q)]$；若 $chi != 1$，则 $L(s, psi_chi)$ 在 $op("Re") s >= 1$ 上不为零。在 $s = 1$ 处取留数，得到 $op("Res") zeta_L = op("Res") zeta_K product_(chi != 1) L(1, psi_chi)$，并由此得出 $L$ 与 $K$ 的类数–调节子比值公式。]

#proof[在每个素理想处比较欧拉因子再取乘积。非平凡特征的部分和消去以及欧拉因子在 $op("Re") s = 1$ 两侧的恒等式给出非零性，延拓与留数公式随之而来。]

#definition[布劳尔–西格尔比][数域 $K$ 的布劳尔–西格尔比定义为 $op("log")(h_K R_K) slash op("log") sqrt(abs(d_K))$，其中 $h_K$ 为类数，$R_K$ 为单位调节子，$d_K$ 为判别式。]

#theorem[布劳尔–西格尔定理][设 $(K_n)$ 为 $bb(Q)$ 上的伽罗瓦数域序列，满足 $abs(d_(K_n)) -> infinity$ 且 $[K_n : bb(Q)] slash op("log") abs(d_(K_n)) -> 0$。则布劳尔–西格尔比趋于 $1$，等价地 $op("log") op("Res") zeta_(K_n) slash op("log") abs(d_(K_n)) -> 0$；对每个 $epsilon > 0$，最终有 $abs(d_(K_n))^(1/2 - epsilon) <= h_(K_n) R_(K_n) <= abs(d_(K_n))^(1/2 + epsilon)$。]

#proof[由布劳尔诱导定理把特征化为子群上一维特征的诱导特征之和，问题归约为二次子域；结合实零点的唯一性与单性、留数的无条件上界以及西格尔–朗下界，即得所述极限。]

判别式增长的条件不可省略：常序列 $bb(Q)$ 的比值恒为 $0$。二次域的情形可以精确计算，例如 $bb(Q)(sqrt(5))$ 的比值为 $op("log") op("log") phi slash op("log") sqrt(5) < 0$，而 $bb(Q)(sqrt(-5))$ 的比值为 $op("log") 2 slash op("log") sqrt(20) > 0$。同一套方法给出西格尔对 $L(1, chi_D)$ 的下界与海尔布伦的有限性定理。

在算术一侧，复椭圆曲线的代数自同态可以提升为 $bb(C)$ 上的线性乘法 $z |-> lambda z$，因此具有虚二次乘法的椭圆曲线的 $j$ 不变量只有有限多个，并且都是代数数。在正特征中，Deuring 的存在定理保证给定弗罗贝尼乌斯迹与自同态判别式的椭圆曲线存在；当弗罗贝尼乌斯自同态不是整数时，自同态环是分式域 $bb(Q)(pi)$ 中的一个序。

设 $n >= 1$。水平 $6$ 的 Bruinier–Ono 形式是判别式为 $1 - 24n$、首项系数为正且被 $6$ 整除、中项系数模 $12$ 同余于 $1$ 的整系数二元二次型，其模 $Gamma_0(6)$ 的等价类组成有限集 $cal(Q)_n$。借助 $s = 2$ 的 Maass–Poincaré 级数、Atkin–Lehner 对合、Salié 和与 Dedekind $eta$ 函数的变换律，可以证明迹公式 $sum_(q in cal(Q)_n) cal(P)(tau_q) = (24n - 1) p(n)$，其中 $p(n)$ 为分拆数。形式幂级数中的雅可比四平方恒等式与尖点处的渐近估计是其中两个关键步骤。

== 函数域的整体理论：Adele、Idele 特征与类域论

设 $K$ 为有限域 $bb(F)_q$ 上的单变量代数函数域，$Omega_K$ 为其全体位点的集合。对每个位点 $P$，记 $K_P$ 为 $K$ 在 $P$ 处的完备化，$cal(O)_P$ 为其整数环，$v_P$ 为规范化赋值，$"deg" P$ 为 $P$ 的次数。

#definition[Adele 环与 Idele 群][
Adele 环 $bb(A)_K$ 是各 $K_P$ 关于 $cal(O)_P$ 的限制乘积，Idele 群为其单位群 $bb(I)_K = bb(A)_K^times$。对角嵌入给出 $K arrow.r.hook bb(A)_K$ 与 $K^times arrow.r.hook bb(I)_K$，后者的像称为主 Idele。
]

Idele $z$ 的次数为 $"deg" z = sum_P "deg" P dot v_P(z_P) in bb(Z)$。乘积公式说明主 Idele 的次数为零，故次数下降为 Idele 类群 $C_K = bb(I)_K / K^times$ 上的同态 $C_K -> bb(Z)$。其余的全局工具——$S$-Idele、$S$-单位、移动引理、弱逼近以及有限扩张 $L/K$ 的相对范数——均按位点逐项定义，范数满足塔性质。

#definition[Idelic Hecke 特征][
记 $bb(T)$ 为单位圆群。Idelic Hecke 特征是连续同态 $xi : bb(I)_K -> bb(T)$，它在 $K^times$ 上恒为 $1$。
]

记 $xi_P$ 为 $xi$ 与单点嵌入 $K_P^times arrow.r.hook bb(I)_K$ 的复合，即局部分量，$U_P^((m))$ 为局部单位群的第 $m$ 层。导数指数为 $c_P(xi) = op("inf") lr(\{ m in bb(N) | U_P^((m)) subset.eq "ker" xi_P \})$，而导数除子 $frak(m)(xi) = sum_P c_P(xi) dot P$ 的支集有限。给定 $K$ 的仿射 Dedekind 模型 $cal(O)$ 及其无穷位点集 $S_infinity$，令 $I(frak(f))$ 与 $P(frak(f))$ 分别为与 $frak(f)$ 互素的分式理想群及其主理想子群，则 $I(frak(f)) / P(frak(f))$ 有限。

Idelic 特征与理想特征一一对应：给定 $I(frak(f))$ 上的特征、模 $frak(f)$ 的 Dirichlet 特征与无穷位点处的局部特征，弱逼近保证存在唯一的 Idelic 特征与之相容；反之，Idelic 特征在 $I(frak(f))$ 上诱导理想特征，其有限分歧因子是模 $frak(f)$ 的 Dirichlet 特征。每个 $P(frak(f))$ 上的特征恰有 $op("Cl")(cal(O))$ 的阶那么多个到 $I(frak(f))$ 的延拓。形如 $x mapsto exp(-upright("i") t log q dot "deg" x)$（$t in bb(R)$）的特征称为范数扭曲；每个 Idelic Hecke 特征都可分解为有限阶特征与范数扭曲之积。

对有效除子 $D$ 令 $xi(D) = product_(P in "supp" D) xi(P)^(D(P))$，其中非分歧时 $xi(P) = xi_P(pi.alt_P)$，分歧时取 $0$；又令 $a_n(xi) = sum_(D >= 0, "deg" D = n) xi(D)$，于是有完全 L-级数 $Lambda_"ser"(u, xi) = sum_(n >= 0) a_n(xi) u^n$。

#theorem[Hecke L-多项式与 Weil 黎曼猜想][
设 $K$ 为几何函数域，$xi$ 为非范数扭曲的 Idelic Hecke 特征，并令 $N = 2g - 2 + "deg" frak(m)(xi) >= 0$。则完全 L-级数是多项式 $Lambda_"poly"(u, xi) = sum_(n=0)^N a_n(xi) u^n$，其次数恰为 $N$，且 $norm(a_N(xi)) = q^(N/2)$。若 $alpha$ 为其倒数根，即 $Lambda_"poly"(u, xi) = product_alpha (1 - alpha u)$，则 $norm(alpha) = sqrt(q)$，从而 $Lambda(s, xi) = Lambda_"poly"(q^(-s), xi)$ 的全部零点位于 $"Re"(s) = 1/2$；此外 $Lambda_"poly"(u, xi^(-1))$ 的系数与 $Lambda_"poly"(u, xi)$ 的系数互为共轭，并成立多项式函数方程。
]

#proof[
将 $xi$ 约化为有限阶特征后，局部 Gauss 和的正交性与除子上的 Riemann–Roch 型估计给出 $a_n(xi) = 0$（$n > N$）以及最高次系数的精确范数；倒数根的绝对值由 Hasse–Weil 定理经 Galois 扭曲化归到曲线情形得到。
]

Idele 类群的上同调给出整体类域构造。对 $K$ 的可分闭包与绝对 Galois 群 $G_K$，每个开子群对应一个水平，而下述互反律是整个构造的核心。

#theorem[整体 Artin 互反律][
设 $L/K$ 为有限阿贝尔 Galois 扩张，$H$ 为 $bb(I)_K$ 的开子群。则存在满同态 $theta : bb(I)_K -> "Gal"(L/K)$，其核恰为 $H$，且在每个在 $L$ 中非分歧的位点 $P$ 处，$theta$ 把单点嵌入的素元送到 $P$ 的 Frobenius 元。因此 $bb(I)_K / H tilde.eq "Gal"(L/K)$。
]

反之，对每个包含 $K^times$ 的开子群都存在相应的阿贝尔扩张，其中 Kummer 情形与 Artin–Schreier 情形分别处理。

#theorem[有效 Chebotarev 定理][
设 $L/K$ 为有限 Galois 扩张，$C$ 为 $"Gal"(L/K)$ 的共轭类，$S$ 为有限位点集。则 $K$ 的次数为 $n$、在 $L$ 中非分歧且 Frobenius 共轭类为 $C$ 的位点个数，其主项为共轭类在 $"Gal"(L/K)$ 中所占比例乘以 $q^n / n$，误差为 $O(q^(n/2))$ 量级。
]

#proof[
在常数域扩张中作纤维积 Galois 下降，把计数化归为 Hasse–Weil 定理对扭曲曲线的应用，再对次数小于 $n$ 的位点作归纳。
]

#corollary[Hecke 特征的素数定理][
设 $q >= 3$，$K$ 为几何函数域，$xi$ 为非范数扭曲的 Idelic Hecke 特征。则对每个 $N >= 1$，
$ norm(sum_("deg" P = N) xi(P)) <= (10g + 1 + "deg" frak(m)(xi)) q^(N/2) / N $。
]

最基本的情形是 $bb(F)_q(T)$：次数整除 $n$ 的首一不可约多项式的次数之和恰为 $q^n$，由此得到不可约多项式个数的定量估计。

== 模多项式、奇异模与素理想的类域分布

设 $cal(H)$ 为复上半平面，$j$ 为椭圆模函数。设 $m$ 为正整数，记 $C(m)$ 为上三角整矩阵
$ mat(delim: "(", a, b; 0, m/a) $ 的全体，其中 $a divides m$，$0 <= b < m/a$，且
$ op("gcd")(a, b, m/a) = 1 $。这些矩阵是本原的，即其四个元素的最大公因子为 $1$；$C(m)$ 恰为行列式为
$m$ 的本原整矩阵关于 $"SL"(2, bb(Z))$ 的陪集代表。每个 $M_t in C(m)$ 以分式线性变换把
$tau in cal(H)$ 送到 $frac(a tau + b, m/a)$。

#definition[模多项式][
对 $m > 0$，模多项式 $Phi_m$ 是 $bb(Z)[Y][X]$ 中满足
$ Phi_m(X, j(tau)) = product_(t in C(m)) (X - j(M_t dot tau)) quad (tau in cal(H)) $
的唯一多项式。
]

把 $j$ 的 $q$-展开代入上式，右端按 $C(m)$ 展开所得的各系数是权 $0$ 的模形式，故为有理数；又 $j$ 的展开系数
皆为整数，且 $C(m)$ 在分圆域的伽罗瓦作用下不变，于是这些系数落在 $bb(Z)$ 中。对角特化给出
$Phi_m(X, X)$；当 $m = p$ 为素数时，$-Phi_p(X, X)$ 是次数 $2p$ 的首一整系数多项式，其根均为代数整数。

#proposition[Kronecker 同余][
设 $p$ 为素数，则存在 $Q in bb(Z)[Y][X]$，使
$ Phi_p(X, Y) = (X^p - Y)(X - Y^p) + p Q(X, Y) $。
因此，若交换环 $R$ 中 $Phi_p(x, y) = 0$，且 $frak(P)$ 是包含 $p$ 的素理想，则
$ x^p - y in frak(P) $ 或 $ x - y^p in frak(P) $。
]

#proof[将 $Phi_p$ 的乘积表达式模 $p$ 化简，并利用 $j$ 在特征 $p$ 的 Frobenius 映射下的行为，即得所求分解；第二个断言由素理想的素性直接得到。]

设 $-n$ 为负二次判别式，$O_(-n)$ 为相应的虚二次序。判别式 $-n$ 的本原正定二次型 $q$ 的约化类给出
$cal(H)$ 中的点，其 $j$-不变量称为判别式 $-n$ 的奇异模；这些值的个数等于判别式 $-n$ 的本原约化型个数。
以全部奇异模为根的首一多项式称为 Hilbert 类多项式。

#theorem[复乘第一主定理与 Shimura 互反律][
设 $n > 0$ 且 $-n$ 模 $4$ 同余于 $0$ 或 $1$，$K = bb(Q)(sqrt(-n))$，$L$ 为 $K$ 上由全部判别式
$-n$ 的奇异模生成的域。则 $L$ 是序 $O_(-n)$ 的环类域，$"Gal"(L/K)$ 与 $op("Pic")(O_(-n))$ 同构，
且在此同构下，与导子互素的素理想 $frak(p)$ 的 Frobenius 元对应于理想类 $frak(p) inter O_(-n)$。
特别地，每个奇异模都是代数整数，Hilbert 类多项式有整系数。
]

#proof[关键在于 $Phi_m(j(q), j(q)) = 0$ 当且仅当 $m$ 可由判别式 $-n$ 的主范数型本原地表示。再结合次数一素理想上的 Chebotarev 定理、$Phi_p$ 在理想类作用下的关系以及阿贝尔群作用的符号刚性，即可确定 Artin 映射。]

#theorem[射线类中素理想的分布][
设 $K$ 为数域，$frak(m)$ 为模，$c$ 为射线类群 $op("Cl")_(frak(m))$ 中的一个类，$h_(frak(m))$ 为该群的阶。
记 $P(c)$ 为与 $frak(m)$ 互素且射线类为 $c$ 的高度一素理想的集合。则 $P(c)$ 的 Dirichlet 密度为
$frac(1, h_(frak(m)))$，对数加权计数满足 $theta(x) = frac(x, h_(frak(m))) + o(x)$，而未加权计数满足
$ pi(x) = frac(1, h_(frak(m))) op("Li")(x) + o(x / log x) $。
]

#proof[对每个理想类取 Hecke 的 theta–Mellin 核并对类求和，得到常数项为 $h_K 2^(r_1 + r_2 - 1) R_K / w_K$ 的模反演公式，由此得到完备 Dedekind zeta 函数的函数方程与亚纯延拓。射线类域的 Artin 映射把 $P(c)$ 送到相应的 Frobenius 素理想集，二者只差有限多个素理想；再利用射线类 $L$-函数在 $s = 1$ 处的非零性，其中实零点由 Siegel 型的无效下界控制，即得所求密度与渐近。]

#corollary[Hurwitz 类数恒等式][
对每个 $n >= 1$，有
$ sum_(t^2 <= 4n) H(4n - t^2) = 2 sigma_1(n) - sum_(a d = n) op("min")(a, d) $，
其中 $H$ 为 Kronecker–Hurwitz 类数。
]

把它与超奇异质量公式及同源火山的下降步骤结合，即得 Schoof 关于给定 Frobenius 迹（并可附加完整有理 $n$-挠条件）的有限域椭圆曲线同构类计数。在函数域上，相应的阿贝尔类域论同样成立，而 F. K. Schmidt 的次数一除子定理与 zeta 函数的幂和公式给出了函数域类域论所需的解析估计。

#example[类数为二与三的虚二次域][
负基本判别式 $-Delta$ 的类数为 $2$，当且仅当 $Delta$ 属于
$ lr(\{ 15, 20, 24, 35, 40, 51, 52, 88, 91, 115, 123, 148, 187, 232, 235, 267, 403, 427 \}) $；
类数为 $3$，当且仅当 $Delta$ 属于
$ lr(\{ 23, 31, 59, 83, 107, 139, 211, 283, 307, 331, 379, 499, 547, 643, 883, 907 \}) $。
以无平方因子的正整数 $d$ 表述，$bb(Q)(sqrt(-d))$ 的类数为 $2$ 的 $d$ 为
$ lr(\{ 5, 6, 10, 13, 15, 22, 35, 37, 51, 58, 91, 115, 123, 187, 235, 267, 403, 427 \}) $。
]

== 弱 Jacobi 形式与素于 p 的 CM 自同态的良约化

设 $bb(H)$ 为上半平面，$m in bb(N)$。权 $0$、指标 $m$ 的弱 Jacobi 形式是 $bb(H) times bb(C)$ 上的函数，它关于两个变量全纯，并按指标 $m$ 的乘子在模群的变换与椭圆平移下保持不变。

#definition[弱 Jacobi 形式][设 $phi : bb(H) times bb(C) -> bb(C)$，$m in bb(N)$。称 $phi$ 为权 $0$、指标 $m$ 的全纯弱 Jacobi 形式，如果对每个 $z in bb(C)$，函数 $tau mapsto phi(tau, z)$ 在 $bb(H)$ 上全纯，对每个 $tau in bb(H)$，函数 $z mapsto phi(tau, z)$ 在 $bb(C)$ 上全纯，并且对任意 $mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 及 $lambda, mu in bb(Z)$ 有
$ phi(frac(a tau + b, c tau + d), frac(z, c tau + d)) = e^(2 pi i m frac(c z^2, c tau + d)) phi(tau, z), $
$ phi(tau, z + lambda tau + mu) = e^(- 2 pi i m (lambda^2 tau + 2 lambda z)) phi(tau, z). $]

弱 Jacobi 形式由其 Fourier 系数唯一确定。其展开只要求 $n >= 0$ 的项出现，而不对 $n$ 与 $l$ 之间的关系作任何正性限制。

#definition[弱 Jacobi 展开][设 $c : bb(N) times bb(Z) -> bb(C)$。称 $c$ 为 $phi$ 的弱 Jacobi 展开，如果对每个 $n in bb(N)$，级数 $sum_(l in bb(Z)) c(n, l) e^(2 pi i l z)$ 收敛于某个函数 $f_n(z)$，并且对一切 $tau in bb(H)$、$z in bb(C)$ 有
$ phi(tau, z) = sum_(n >= 0) f_n(z) e^(2 pi i n tau). $]

#theorem[Fourier 展开的唯一性][设 $phi$ 为权 $0$、指标 $m$ 的全纯弱 Jacobi 形式。若 $c$ 与 $c'$ 都是 $phi$ 的弱 Jacobi 展开，则对一切 $n in bb(N)$ 与 $l in bb(Z)$ 有 $c(n, l) = c'(n, l)$。]

#proof[对每个固定的 $z$，$phi(tau, z)$ 关于 $q = e^(2 pi i tau)$ 的展开系数由 $phi$ 本身唯一确定，因而每个 $f_n$ 由 $phi$ 唯一确定；再对 $f_n$ 应用复指数级数展开的唯一性，即得系数相等。]

固定指标 $m$，权 $0$、指标 $m$ 的全纯弱 Jacobi 形式按逐点运算构成复向量空间 $J_m$。由展开的唯一性，$phi mapsto (c(n, l))$ 是从 $J_m$ 到函数空间 $bb(N) times bb(Z) -> bb(C)$ 的典范复线性映射，它是单射，于是关于形式的问题可以化为关于其系数的问题；反之，给定一组系数并验证相应的级数收敛且所得函数满足变换公式，即可得到一个弱 Jacobi 形式。

指标分别为 $m_1$ 与 $m_2$ 的两个弱 Jacobi 形式之积是指标为 $m_1 + m_2$ 的弱 Jacobi 形式，两个乘子相乘恰好给出指标之和的乘子，这一封闭性正是弱 Jacobi 形式区别于通常 Jacobi 形式之处：指数有界的系数在乘积下仍然指数有界，而无需正性条件。对有限支撑且指数有界的 Fourier 数据，相应的形式在乘积下封闭，其乘积的展开由两个因子的展开逐项相乘得到，
$ c_(12)(n, l) = sum_(n_1 + n_2 = n) sum_(l_1 + l_2 = l) c_1(n_1, l_1) c_2(n_2, l_2), $
其中所涉及的系数和都是有限和，因此乘积的系数可以直接由因子的系数算出。

#remark[系数刻画][由唯一性，弱 Jacobi 形式可以完全由其系数函数刻画：判断一个函数是否为弱 Jacobi 形式，等价于判断其系数是否满足上述收敛性以及由变换公式导出的系数关系。因此 $J_m$ 的结构可以在系数空间中描述。]

下面转向局部域上的约化。设 $K$ 为非阿基米德局部域，$cal(O)_K$ 为其整数环，剩余域为 $k_K$，剩余特征为 $p$。设 $W$ 是 $K$ 上的椭圆曲线，它在 $cal(O)_K$ 上有良约化，并带有自同态 $phi$，满足
$ phi^2 - b phi + c = 0, quad b^2 - 4c < 0, $
其中 $b, c in bb(Z)$，且 $c$ 在 $k_K$ 中的像非零。条件 $b^2 - 4c < 0$ 表明 $phi$ 是虚二次型的 CM 自同态，而 $c$ 为单位表明该自同态的次数素于剩余特征 $p$。

#proposition[素于 p 的 CM 自同态的约化][在上述假设下，存在剩余域的有限扩张 $k$，其上约化曲线 $W_k$ 带有自同态 $phi_k$，使得 $phi$ 沿约化变为 $phi_k$，并且 $phi_k$ 满足同一关系 $phi_k^2 - b phi_k + c = 0$。特别地，$phi_k$ 仍是素于 $p$ 的 CM 自同态。]

#proof[由于 $phi$ 的次数素于 $p$，其核是有限平展子群概形，可以按 Vélu 的公式整体延拓到整模型上，相应的商仍是具有良约化的椭圆曲线，而 $phi$ 沿商同源下降。取特殊纤维，并在必要时把剩余域扩大为使核与商均有定义的有限扩张，即得所需的自同态。]

== 阶不超过一的整函数的 Hadamard 分解

设 $f$ 是复平面上的整函数，满足 $f(0) != 0$，且其增长阶不超过 $1$：对每个 $epsilon.alt > 0$，当 $abs(z)$ 充分大时都有 $abs(f(z)) <= exp(abs(z)^(1 + epsilon.alt))$。记 $m(rho)$ 为 $f$ 在零点 $rho$ 处的重数；由于 $f(0) != 0$，所有零点都非零。零点序列的增长受到阶的约束：记 $n(r)$ 为模不超过 $r$ 的零点的个数（计重数），则 $n(r)$ 的增长至多略快于 $r$ 的一次幂。这说明直接取 $product (1 - z/rho)$ 一般不收敛，必须在每个因子上乘以指数修正项以消去展开中的一阶项；修正后的因子与 $1$ 的差是二阶的，于是只要零点序列满足平方可和条件，乘积就收敛。

#definition[亏格一的典型乘积][
对重数函数 $m : bb(C) -> bb(N)$，令
$ E_1(w) = (1 - w) e^w , $
并定义相应的典型乘积
$ P(z) = product_(rho != 0) E_1(z/rho)^(m(rho)) . $
因子 $E_1$ 在 $w = 1$ 处有一阶零点，而在 $w = 0$ 处与 $1$ 的差是 $w^2$ 阶的，因此它能在不破坏收敛性的前提下把各零点处的因子逐一装入乘积。]

#lemma[典型乘积的收敛性][
设 $f$ 为阶不超过 $1$ 的整函数，$m$ 为其零点重数函数。则 $sum_(rho) abs(rho)^(-2) < infinity$，且上述典型乘积在每个紧集上一致收敛，给出一个整函数 $P$：它的零点恰好是 $f$ 的零点，在 $rho$ 处的重数为 $m(rho)$，并且 $P(0) = 1$。]

#proof[阶不超过 $1$ 意味着零点计数函数满足 $n(r) = O(r^(1 + epsilon.alt))$，由此可得 $sum_(rho) abs(rho)^(-2) < infinity$。又因 $E_1(w) = 1 + O(w^2)$，乘积在紧集上一致收敛；每个因子只在一个点消失，而 $E_1(0) = 1$，故零点的位置与重数以及 $P(0) = 1$ 均如所述。]

#theorem[Hadamard 分解][
设 $f$ 为整函数，$f(0) != 0$，且阶不超过 $1$。则存在常数 $a, b in bb(C)$，使得
$ f(z) = e^(a z + b) product_(rho != 0) E_1(z/rho)^(m(rho)) , $
其中 $m(rho)$ 是 $f$ 在零点 $rho$ 处的重数，乘积在紧集上一致收敛。]

#proof[取 $P$ 为由 $f$ 的零点构造的典型乘积，则 $f / P$ 是无零点的整函数，因而可以写成 $e^g$。阶的估计与无零点整函数的对数模估计表明 $g$ 的增长至多是一次多项式，于是 $g(z) = a z + b$。]

#corollary[对数导数的部分分式展开][
在同一假设下，存在常数 $a in bb(C)$，使得
$ f'(z) / f(z) = a + sum_(rho) m(rho) lr(( 1/(z - rho) + 1/rho )) $
在避开零点的紧集上一致收敛。特别地，右端在每个零点 $rho$ 处的留数为 $m(rho)$。]

#proof[对分解取对数导数，并利用 $E_1'(w) / E_1(w) = 1/(w - 1) + 1$；乘积的一致收敛允许逐项求导，代入 $w = z/rho$ 即得上式。]

#remark[指数因子中的常数][由于 $P(0) = 1$，指数因子中的常数项由 $f(0)$ 决定，即 $e^b = f(0)$。]

典型乘积把整函数分解为两部分：指数因子承担增长，典型乘积承担全部零点，二者各自只由 $f$ 的整体增长与零点分布决定。对阶不超过 $1$ 的函数，亏格一的修正因子已经足够：它只在每个因子上增加一个 $e^(z/rho)$，就把展开中的一阶项消去，使收敛性由零点序列的平方可和条件保证。

对数导数的展开是这一分解在局部上最直接的体现：它把 $f$ 的全部零点连同其重数编码成一列简单的极点，函数在远离零点处的取值则由常数 $a$ 与这列极点共同决定。反过来，从这样的部分分式展开出发积分，也可以重新得到 Hadamard 分解，只是积分时常数项的取舍恰好对应于修正因子中的指数项。

== Hecke L 函数的解析理论：theta 核、函数方程与零点

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$D$ 为不同理想，$frak(m)$ 为模，$chi$ 为模 $frak(m)$ 的本原射线类特征，$frak(f)$ 为其导子的有限部分。特征 $chi$ 限制到商环 $cal(O)_K mod frak(f)$ 的单位群上给出乘法特征 $chi_f$：对每个真因子 $frak(f)' subset.eq frak(f)$，存在模 $frak(f)'$ 同余于 $1$ 的单位 $u$ 使 $chi_f(u) != 1$。此外 $chi_f(-1) = (-1)^(op("card")(frak(m)_infinity))$，即本原射线类特征在其导子的每个实位上都是奇的。

#definition[射线类 Gauss 和][
设 $y in frak(f)^(-1) D^(-1)$。加法特征 $x mapsto exp(2 pi i op("Tr")_(K slash bb(Q))(x y))$ 定义在 $cal(O)_K mod frak(f)$ 上；它是本原的，当且仅当 $(y) frak(f) D$ 是与 $frak(f)$ 互素的整理想，而这样的 $y$ 总存在。射线类 Gauss 和定义为
$ tau(chi, y) = sum_(x in (cal(O)_K mod frak(f))^times) chi_f(x) exp(2 pi i op("Tr")_(K slash bb(Q))(x y)) . $
]

#lemma[Gauss 和的乘法性质][
若 $y$ 对应的加法特征不是本原的，则 $tau(chi, y) = 0$。对任意 $b in cal(O)_K$，无论它是否与 $frak(f)$ 互素，都有 $tau(chi, b y) = chi_f(b)^(-1) tau(chi, y)$，并且共轭满足 $overline(tau(chi, y)) = (-1)^(op("card")(frak(m)_infinity)) tau(chi^(-1), y)$。于是对本原的 $y_0$ 有
$ norm(tau(chi, y_0))^2 = N(frak(f)), quad tau(chi, y_0) != 0, $
且对任意 $b in cal(O)_K$ 有有限傅里叶反演
$ chi_f(b mod frak(f)) = N(frak(f))^(-1) tau(chi, y_0) tau(chi^(-1), -b y_0). $
]

Gauss 和控制着 Hecke theta 级数的 Poisson 变换。给定无穷型 $(p, m, v)$，即各实位的奇偶性、各复位的角频率与实参数，无穷权 $W(y) = product_w y_w^((d_w) slash 2 - i mu_w v_w slash 2)$ 与调和多项式一起构成 Gauss 核。对与 $frak(f)$ 互素的整理想 $frak(a)$，相应的带权 theta 级数 $Theta_chi(frak(a), y)$ 绝对收敛，其径向伸缩常数为 $c_frak(a) = 4^(r_2) slash (abs(d_K) N(frak(f)) N(frak(a))^2)$，常数项当且仅当 $chi$ 的导子平凡时为 $1$。Hecke 的 Poisson 变换律把它与对偶格上的 Gauss 型有限和联系起来。按单位基本域求和得到的 Hecke 核 $K_chi(u)$ 在 $(0, infinity)$ 上连续，在无穷远处呈 广义指数衰减，并在 $u mapsto 1 slash u$ 下按典范根数 $W(chi)$ 变换。

#theorem[Hecke–Tate 解析延拓与函数方程][
设 $chi$ 为数域 $K$ 的本原射线类特征。完备 $L$ 函数
$ Lambda(s, chi) = (abs(d_K) N(frak(f)))^(s slash 2) Gamma_chi(s) L(s, chi) $
在半平面 $op("Re") s > 1$ 上等于 $chi$ 的 狄利克雷级数，并可亚纯延拓到整个复平面：当 $chi$ 非平凡时它全纯，当 $chi = 1$ 时仅在 $s = 0$ 与 $s = 1$ 处有单极点。它满足函数方程
$ Lambda(s, chi) = W(chi) Lambda(1 - s, chi^(-1)), quad norm(W(chi)) = 1, $
并且是阶不超过 $1$ 的亚纯函数。特别地，任意非平凡射线类特征的 $L$ 函数是整函数，Dedekind zeta 函数延拓到 $bb(C) without {1}$。
]

#proof[在 $op("Re") s > 1$ 上把 Hecke 核的 Mellin 变换按单位基本域展开为理想格上的求和，单位作用被无穷权吸收，各无穷位上的积分给出 $Gamma_chi(s)$。核在 $u mapsto 1 slash u$ 下的变换律给出函数方程，Gamma 因子的竖直方向界与 Poisson 求和给出的 Gauss 和估计保证所得函数具有有限阶。]

#corollary[Hadamard 分解与光滑显式公式][
阶不超过 $1$ 的非零整函数 $f$ 可写成 $f(z) = z^m exp(A + B z) product_(rho) E_1(z slash rho)$，其中 $m$ 为零点的阶，$E_1$ 为一阶 Weierstrass 因子；在两个非零点 $s_1$ 与 $s_2$ 处相减，对数导数之差化为关于全部零点的绝对收敛级数。应用于完备 $L$ 函数，有 $op("Re") B = - sum_(rho) m(rho) op("Re")(rho^(-1))$。再结合可容许轮廓权的双边 Laplace 变换的竖线反演与单极点处的竖直轮廓平移，即得任意射线类 Hecke $L$ 函数的光滑显式公式。
]

#theorem[无零点区域与例外零点的排斥][
对任意数域 $K$ 与模 $frak(m)$，存在经典的 Weiss 无零点区域，其中至多有一个实特征 $chi_1$ 的简单实零点 $beta_1 in (0, 1)$。若这样的 $beta_1$ 存在，则模 $frak(m)$ 的任意特征的其他零点都被推离直线 $op("Re") s = 1$，排斥量由 $min(1, (1 - beta_1) log M)$ 控制，其中 $M$ 为解析导子；同时成立与对数因子无关的零密度估计。
]

#proof[把对数导数的高阶导数展开与局部零点计数、Turán 幂和估计、Selberg 二进筛以及二次扩张上的约化结合起来，并对范数较小的素理想幂与较大的素数分别估计。]

与零密度估计合并，上述结论给出 Hecke–Tate 解析零点定理、显式公式与素理想定理。设 $L slash F$ 为数域的有限伽罗瓦扩张；由 Heilbronn 虚特征的配对恒等式，若 $zeta_L$ 在 $(0, 1)$ 内有单实零点，则存在次数至多为 $2$ 的中间域承载该零点，而一般地有 Aramata–Brauer 定理 $op("ord")_(beta_1) zeta_E <= op("ord")_(beta_1) zeta_L$。有效常数依赖于判别式塔界、二次数域的理想范数倒数和的估计以及 Gamma 函数的竖直方向界。

== Hecke L 函数的解析工具：theta 级数、零点计数与大筛

设 $K$ 为数域，$n = [K : bb(Q)]$，$r_1$、$r_2$ 分别为其实位与复位对的个数。记 $cal(M)_K$ 为由各无穷位坐标构成的实向量空间，每个实位贡献一个坐标，每个复位贡献两个实坐标，其上有标准内积 $chevron.l x, y chevron.r$。对正参数族 $y = (y_w)_w$，以 $g_y$ 记 $cal(M)_K$ 上的高斯函数。对实位的有限集 $S$，令
$ P_S (x) = product_(w in S) x_w, quad W_S (y) = product_(w in S) sqrt(y_w), quad g_(S, y) (x) = P_S (x) g_y (x), $
分别称为奇字称多项式、奇字称权与奇字称高斯函数。

#definition[带平移、扭曲与奇字称的 theta 级数][
设 $L subset.eq cal(M)_K$ 为格，$a, b in cal(M)_K$。定义
$ theta_S (L, a, b; y) = sum_(v in L) exp(2 pi i chevron.l b, v chevron.r) g_(S, y) (v + a). $
其常数项在 $S = emptyset$ 且 $a in L$ 时等于 $exp(-2 pi i chevron.l a, b chevron.r)$，否则等于 $0$。
]

#theorem[带平移与扭曲的 Poisson 求和][
记 $L^("dual")$ 为 $L$ 的对偶格，$N(y)$ 为 $y$ 的范数。则
$ theta_S (L, a, b; y) = "covol"(L)^(-1) (-i)^(|S|) (product_(w in S) y_w^(-1)) N(y)^(-1/2) exp(-2 pi i chevron.l a, b chevron.r) theta_S (L^("dual"), -b, a; y^(-1)). $
]

#proof[参数为 $1$ 的奇字称高斯函数是 Fourier 变换的特征函数，特征值为 $(-i)^(|S|)$；对平移后的格应用 Poisson 求和公式，并跟踪加性扭曲在对偶侧产生的相位以及参数由 $y$ 到 $y^(-1)$ 的缩放，即得所述等式。]

将该等式先乘以权 $W_S (y)$，因子 $product_(w in S) y_w^(-1)$ 便被吸收进对偶侧的 $W_S (y^(-1))$，只剩 $N(y)^(-1/2)$；把 $(a, b)$ 换成 $(-b, a)$ 的反射形式只把 $(-i)^(|S|)$ 换成 $i^(|S|)$。级数关于正参数连续，且它与常数项之差在范数为一的曲面的有界子集上一致地呈伸长指数衰减，因而对每个实数 $r$ 有 $O(u^r)$ 的界。单位的伸缩把参数 $y$ 换成伸缩后的参数，并给级数乘上符号因子 $product_(w in S) op("sgn")(w(u))$ 与相应的对偶相位。

#proposition[奇字称高斯函数的 Mellin–Gamma 积分][
设 $norm(x) != 0$ 且 $"Re" s > 0$。则
$ integral W_S (y) g_(S, y) (x) N(y)^(s/2) dif y / y $
等于符号因子 $product_(w in S) op("sgn")(x_w)$ 乘以一个显式的 Gamma 乘积；实位按是否属于 $S$ 分别贡献 $"Gamma"_(bb(R))(s)$ 与 $"Gamma"_(bb(R))(s+1)$，复位贡献 Deligne 的 $"Gamma"_(bb(C))(s)$，二者由 $"Gamma"_(bb(R))(2 s) = 2^(s-1) "Gamma"_(bb(C))(s)$ 互换。
]

以下转向 $L$ 函数。设 $frak(m)$ 为 $K$ 的模，$psi$ 为模 $frak(m)$ 的原始射线类特征，$Q$ 为其导子的范数。记 $L(s, psi)$ 为相应的 Hecke $L$ 函数，$Lambda(s, psi)$ 为其完备化。下面的结论都建立在 Hecke–Tate 解析延拓假设之上：$L(s, psi)$ 可解析延拓到全平面，在 $s = 0, 1$ 之外无极点，并满足函数方程。

#theorem[局部零点计数与高阶对数导数][
在上述假设下，$Lambda(s, psi)$ 在 $"Re" s >= 1$ 上不为零；在 $"Re" rho > 0$ 的正则点处，它与 $L(s, psi)$ 的零点阶相同。设 $M = Q T^n >= 2$，则 $n log(abs(t) + 4) <= 4 op("log") M$，且存在绝对常数 $C$，使 $abs(t) <= T$ 内零点的局部计数以及圆盘上 $abs(rho - s)^(-2)$ 之和均被 $C op("log") M$ 控制。又若 $w$ 为酉理想权，$"Re" s_0 > 1$，则对每个 $k in bb(N)$，$frac((-1)^k, k!) (- L' / L)^((k)) (s_0)$ 等于一个绝对收敛的素数幂级数。
]

借助 Cauchy 积分，上述局部估计把 $s_0 = 1 + eta + i gamma$（$0 < eta <= 1/100$，$abs(gamma) <= T$，并避开 $psi = 1$ 且 $abs(gamma) <= 32 eta$ 的情形）处的归一化高阶导数表为有限多个零点贡献之和，其误差由局部零点计数控制。删去不属于 $chi_0$ 导子的素理想所得的欧拉修正因子，其对数导数在 $"Re" s > 1$ 上的范数不超过 $log N(frak(m)_f)$。

#theorem[带状零点计数与 Weiss 零点自由区域][
在上述假设下，Lagarias–Odlyzko 意义下的带状零点计数成立；$L(s, psi)$ 在 $lr([-1/2, 0])$ 上不为零；在 $"Re" s = -1/2$ 上其对数导数有界；在 $s = 0$ 处的阶数有界；Hadamard 乘积可保留全部零点。此外存在常数 $c > 0$，使 $L(s, psi)$ 在曲线 $"Re" s > 1 - c / (log Q + log(abs(t) + 2))$ 的右侧没有零点。
]

最后是筛法一侧。梯形权在 $lr([u_1, u_4])$ 上分段线性、在 $lr([u_2, u_3])$ 上等于 $1$，其 Mellin 积分核
$ H(x) = integral_(u_1)^(u_4) psi(u) exp(-x exp(-u)) exp(-u) dif u $
在 $lr([exp(u_2), exp(u_3)/2])$ 上满足 $H(x) >= (10 x)^(-1)$，而该权的 Fourier 变换有 $O((R w tau^2)^(-1))$ 的衰减。非零理想 $frak(a)$ 满足 $N(frak(a)) <= z$ 的个数不超过 $C Q_0^6 z$，Selberg 比值满足 $rho_K / G(M^(A_0)) <= (log M)^(-1)$。

#theorem[素理想大筛][
设 $(chi_r, gamma_r)$ 为一族 $2 delta$-良分布的射线类特征与纵坐标，$abs(gamma_r) <= T$；设 $a$ 为支集在 $M^(A_1) < N(frak(p)) <= M^(A_2)$ 上的素理想系数。则存在一致的常数，使
$ sum_r abs(sum_(frak(p)) a(frak(p)) chi_r (frak(p)) N(frak(p))^(-1/2 - i gamma_r))^2 $
被一个只依赖于 $delta$、$M$、$T$ 与 $sum_(frak(p)) abs(a(frak(p)))^2$ 的量控制。
]

#proof[以 Fejér 单侧幂和引理与 Turán 第二主定理构造理想 Selberg 筛权，用梯形 Mellin 核估计筛权之和与比值，再把对数导数的逐项正性与带状零点计数结合起来。]

#corollary[无对数因子的零密度估计][
存在绝对常数 $0 < delta_1 < 1/2$、$C_1 > 0$ 与 $c_1 >= 1$，使对任意数域 $K$、任意模 $frak(m)$、任意射线类特征以及 $sigma >= 1 - delta_1$、$T >= 1$，$L(s, chi)$ 在 $"Re" s >= sigma$、$abs(t) <= T$ 内的零点个数被形如 $C_1 (Q T^n)^(c_1 (1 - sigma))$ 的量控制，界中不含对数因子。
]

作为应用，对二次数域的 Dedekind zeta 函数，Stark 的有效下界给出其实零点 $beta_1 in (0, 1)$ 离 $1$ 的距离的显式下界；对不是纯虚范数幂的酉 Hecke 特征，可得素理想上的消去估计。

== 类构造中的上同调计算、互反同构与类数一的分类

设 $G$ 为有限群，$A$ 为整系数 $G$-表示。对非齐次 $2$-上链 $f : G times G -> A$，令 $S_f(g) = sum_(gamma in G) f(gamma, g)$，称为 $f$ 在 $g$ 处的列和。若 $f$ 是 $2$-闭上链，则 $S_f(g)$ 是 $G$-不变量，且其模 $N A$ 的类只依赖于 $f$ 的上同调类与 $g$ 在 $G^("ab")$ 中的像，于是得到列和同态 $ H^2(G, A) -> "Hom"(G^("ab"), A^G / N A) $。在 $-2$ 次 Tate 上同调中，列和与杯积相容：$g$ 的阿贝尔化所给的 $-2$ 次类与 $f$ 所给的 $2$ 次类的 Tate 杯积，正是 $S_f(g)$ 在范数商中的类。公式沿增广理想与分裂模的短正合列作维数转移得到。

设 $F$ 为副有限群上的构造，并赋予类构造。记有限正规层 $L$ 的伽罗瓦群为 $G_L$，其顶端与底端的构造层取值为 $M_L$ 与 $M_0$。Nakayama 的次数 $-2$ 同构把 $G_L^("ab")$ 映到 $M_0 / N_L M_L$，它可以由基本类 $u_L in H^2(G_L, M_L)$ 的列和同态逐元素给出。只要 $G_L^("ab")$ 非平凡，该列和同态便非零。

基本类的因子组给出基本 Weil 扩张 $ 1 -> M_L -> W_L -> G_L -> 1 $。称扩张 $ 1 -> M_L -> E -> G_L -> 1 $ 为 $L$ 的 Weil 扩张，如果它诱导 $G_L$ 在 $M_L$ 上的标准作用，并其规范化因子组代表基本类；这一性质对取子群封闭。群转移 $E -> M_L$ 在阿贝尔化上下降为同构 $ E^("ab") tilde.equiv M_0 $，其逆即 Weil 互反同构；其要点是转移在 $M_L$ 上与范数重合，而 Artin 映射的满射性及核的范数刻画给出双射性。

#theorem[Weil 互反][设 $ 1 -> M_L -> E -> G_L -> 1 $ 为 $L$ 的 Weil 扩张。则 $E^("ab") tilde.equiv M_0$，并且 $m in M_L$ 属于 $E$ 的换位子群当且仅当 $N_L(m) = 0$。此外，该扩张分裂当且仅当 $L$ 的次数为 $1$。]

设 $T$ 为同一底子群上有限正规层的加细，$q : G_(L') arrow.r.twohead G_L$ 为其伽罗瓦满射，$N = ker q$。共轭作用使 $N^("ab")$ 成为 $G_L$-模，而 $ 1 -> N^("ab") -> G_(L') / [N, N] -> G_L -> 1 $ 是阿贝尔核扩张。上层 Artin 映射 $M_0 -> N^("ab")$ 是 $bb(Z)[G_L]$-模同态，它是满射，核为来自 $M_(L')$ 的范数像。Shafarevich 定理断言，把 $L$ 的基本类沿此映射推出，恰为该阿贝尔核扩张的上同调类；因而该扩张分裂当且仅当这一类为零。

在数域 $K$ 上，记 $H(K)$ 为 Hilbert 类域，$H_2(K) = H(H(K))$ 为第二 Hilbert 类域，窄情形类似。$H_2(K)$ 在 $K$ 上正规，且 $"Gal"(H_2(K) / K)$ 的换位子群等于 $"Gal"(H_2(K) / H(K))$，故 $H(K)$ 正是 $H_2(K) / K$ 的极大阿贝尔子扩张。

#theorem[主理想定理][理想类扩张映射 $op("Cl")(K) -> op("Cl")(H(K))$ 是平凡的；更一般地，若数域扩张 $L / K$ 含有 $H(K)$，则 $op("Cl")(K) -> op("Cl")(L)$ 平凡。等价地，$K$ 的每个整理想或分式理想扩张到 $H(K)$ 后都成为主理想。窄形式同样成立，且分式理想在 $H^+(K)$ 中可由全正生成元生成。]

其要点是对 $H_2(K) / K$ 的伽罗瓦群应用群转移，并比较其像与换位子群。例如 $bb(Q)(sqrt(-5))$ 的上核阶为 $2$。窄类群的扩张映射 $op("Cl")^+(K) -> op("Cl")^+(L)$ 由分式理想的扩张下降得到，它与类群的扩张映射相容，在塔中函子式地复合；用伊代尔类表述，它平凡当且仅当 $K$ 的每个 idele 类经扩张后都落在 $L$ 的窄射线类子群中。“在所有无穷位处非分歧”在域同构、共轭、任意合成以及代数扩张的正规闭包下保持不变。

#theorem[歧义类数公式][设 $K / k$ 为数域的二次扩张，$k$ 的类数为奇数。记 $t$ 为 $k$ 中在 $K$ 里分歧的有限素点与无穷位的总数，$E_k$ 为 $k$ 的单位群，$op("Cl")(K)^G$ 为歧义理想类群。则至少有一个位在 $K$ 中分歧，并且
$ abs(op("Cl")(K)^G) dot [E_k : E_k inter N_(K/k)(K^times)] = h(k) dot 2^(t-1) $。
每个歧义类唯一地分解为扩张类与 $2$-挠类之积，故 $abs(op("Cl")(K)^G) = h(k) dot 2^(op("rank")_2 op("Cl")(K))$，从而
$ 2^(op("rank")_2 op("Cl")(K)) dot [E_k : E_k inter N_(K/k)(K^times)] = 2^(t-1) $。]

#proof[对 $K / k$ 的分式理想运用 Hilbert 90 与 $2$-上同调的计算，再结合类群的提升与范数所给出的关系，即可得到歧义类的计数；$2$-秩公式由前一等式与歧义类群的分解直接推出。]

相平行地，Brauer 类的 Schur 指数定义为代表它的中心除代数的次数；它在 Brauer 等价与取对立代数下不变，每个 Brauer 类都有次数等于其指数的有限可分分裂域。若 $L / K$ 为有限扩张，则 $op("index")(x) divides [L : K] dot op("index")(x_L)$；若 $L$ 分裂 $x$，则 $op("index")(x) divides [L : K]$。Albert–Brauer 定理断言：$L$ 能作为 $K$-子代数嵌入中心除代数 $D$，当且仅当 $[L : K] dot op("index")(L times_K D) = "deg" D$；特别地，次数等于 $"deg" D$ 的域扩张能嵌入 $D$ 当且仅当它分裂 $D$。

最后考虑类数一的分类。每个次数为 $2$ 的全实数域都同构于 $bb(Q)(sqrt(d))$，其中 $d >= 2$ 无平方因子且唯一。Gauss 猜想断言使类数为 $1$ 的此类 $d$ 有无穷多个。$d = 2$ 是正例，而 $bb(Q)(sqrt(10))$ 中的理想 $(2, sqrt(10))$ 非主理想，故其类数不为 $1$。

虚二次情形已有完整分类。设 $Delta >= 1$ 且 $-Delta equiv 0$ 或 $1$ 模 $4$，记 $cal(O)_(-Delta)$ 为判别式 $-Delta$ 的虚二次序。其 Picard 群平凡，当且仅当判别式 $-Delta$ 的本原正定既约二次型只有主形式，也当且仅当其环类域等于 $bb(Q)(sqrt(-Delta))$。具有这一性质的 $Delta$ 恰为 $ 3, 4, 7, 8, 11, 12, 16, 19, 27, 28, 43, 67, 163 $。一般的类数则由有效下界控制：若 $-Delta = f^2 dot (-n)$，$-n$ 为负基本判别式，则 $h(-n) dot phi(f) <= 3 h(-Delta)$；基本判别式的类数则有形如 $h(-n) > c dot log n dot product_(p divides n, p != n) (1 - floor(2 sqrt(p)) / (p + 1))$ 的对数下界。

#theorem[有理 CM $j$-不变量的分类][$bb(Q)$ 上的椭圆曲线具有几何复乘法，当且仅当其 $j$-不变量属于集合
$ lr(\{ 0, 1728, -3375, 8000, -32768, 54000, 287496, -884736, -12288000, 16581375, -884736000, -147197952000, -262537412640768000 \}) $。
特别地，这样的有理 $j$-不变量恰有十三个。]

#proof[若 $E$ 有几何复乘法，则其 $j$-不变量是整数，且相应虚二次序的 Picard 数为 $1$，于是 $E$ 落在上述十三个序之中；反向的充分性由奇异模量的精确取值给出，这些值两两不同，相应的 Hilbert 类多项式都是线性的。]

== 考拉兹映射、极端丰数与算术级数中的素数簇

压缩考拉兹映射 $T : bb(N) -> bb(N)$ 把偶数 $n$ 送到 $n/2$，把奇数 $n$ 送到 $(3n+1)/2$。未加速的经典映射 $C$ 在奇数处取 $C(n) = 3n+1$；叙拉古映射一次除尽 $3n+1$ 中全部的 $2$ 的幂，即 $S(n) = (3n+1)/2^(nu_2(3n+1))$，其中 $nu_2$ 为 $2$-进赋值。

#definition[停止时间与奇偶计数][若存在 $k$ 使 $T^k(n) = 1$，称 $n$ 终止，并令 $sigma(n) = min lr(\{ k | T^k(n) = 1 \})$；否则令 $sigma(n) = 0$。令 $E(n_0,k)$ 与 $O(n_0,k)$ 分别为起点 $n_0$ 的前 $k$ 个轨道项中偶数与奇数的个数，则 $E(n_0,k)+O(n_0,k)=k$。]

停止时间满足 $sigma(2^k) = k$、$n <= 2^(sigma(n))$ 与 $sigma(n) = sigma(T(n)) + 1$（$n >= 2$）。考拉兹猜想断言每个正整数都终止；弱考拉兹猜想断言每个正的周期点最终进入周期 $1 arrow.r 2 arrow.r 1$。奇偶比例猜想则断言 $E(n_0,k)/k -> 1/2$。

#theorem[考拉兹猜想的等价表述][对每个 $n >= 1$，$n$ 在 $T$ 下终止，当且仅当它的经典轨道到达 $1$，也当且仅当（$n$ 为奇数时）它的叙拉古轨道到达 $1$。弱考拉兹猜想等价于 $1$ 是 $S$ 在奇数中唯一的周期点，且被考拉兹猜想蕴含。奇偶比例猜想与考拉兹猜想互相等价。]

#proof[奇数处有 $C^2(n) = T(n)$，而 $T$ 从奇数 $n$ 出发迭代 $nu_2(3n+1)$ 次即得 $S(n)$，故三条轨道互相包含。若 $m >= 10$ 在其轨道上取极小值，则 $T^k(m) <= (31/10)^(k_1) 2^(-k) m$，其中 $k_1$ 是前 $k$ 步中奇数步的个数。由 $(31/10)^3 < 2^5$ 得临界比例 $log 2/log(31/10) > 3/5$，轨道是否下降最终由奇数步比例是否低于该阈值决定，两个猜想由此互推。]

叙拉古轨道可由 $2$-进指数编码精确记录。

#lemma[叙拉古轨道的仿射恒等式][设 $a_k(n) = nu_2(3 S^k(n)+1)$，$A_k(n) = sum_(i<k) a_i(n)$，$B_k(n) = sum_(j<k) 3^(k-1-j) 2^(A_j(n))$。则对一切 $n$ 与 $k$ 有 $2^(A_k(n)) S^k(n) = 3^k n + B_k(n)$；若 $n$ 为奇数，还有 $S^k(n) + 1 <= (n+1)(3/2)^k$。]

#proof[对 $k$ 归纳，每步使用 $2^(a_k(n)) S^(k+1)(n) = 3 S^k(n) + 1$。]

反之，若指数序列 $a$ 满足 $A_k(a) -> infinity$，则级数 $Phi(a) = -sum_(j >= 0) 3^(-(j+1)) 2^(A_j(a))$ 在 $bb(Z)_2$ 中收敛，并满足 $3^k Phi(a) + B_k(a) equiv 0 (mod 2^(A_k(a)))$；取 $a = a(n)$ 时有 $Phi(a(n)) = n$，故指数编码在 $2$-进意义下决定起点。而 $0$ 是不动点，其偶数比例恒为 $1$。

对正整数 $n$ 记 $I(n) = sigma_1(n)/n$。给定参数 $epsilon > 0$，令 $F_epsilon(n) = I(n)/n^epsilon$。若 $n$ 使 $F_epsilon$ 在所有正整数上取最大值，称 $n$ 在参数 $epsilon$ 处极大；某个正参数下极大的正整数称为极端丰数。临界参数 $epsilon(p,a) = log((p^(a+1)-1)/(p^(a+1)-p))/log p$ 标志素数 $p$ 的指数由 $a-1$ 增至 $a$ 的转折点：它关于 $a$ 与 $p$ 均严格递减，关于 $a$ 趋于 $0$，且总是无理数。

#theorem[Alaoglu–Erdős 结构定理][正整数 $n$ 在参数 $epsilon > 0$ 处极大，当且仅当对每个素数 $p$，指数 $v_p(n)$ 由阈值条件 $epsilon < epsilon(p,a)$ 唯一确定；于是极大元的素数指数关于素数反单调。记 $cal(T)(epsilon)$ 为临界参数恰等于 $epsilon$ 的素数集合，则它至多含两个素数，而极大元集合由最小极大元 $N_0$ 乘以 $cal(T)(epsilon)$ 的子集得到，故其个数属于 $lr(\{1, 2, 4\})$。]

#proof[逐素数比较 $p^a$ 与 $p^(a+1)$ 的得分即可，指数的逐位最优性由 $F_epsilon$ 的乘法性拼合。临界参数的无理性与超越数论的一个六指数型引理排除了三个素数同时取同一临界值。]

在对数平面中，点 $(log n, -log I(n))$ 位于斜率 $-epsilon$ 的下支撑线上，当且仅当 $n$ 在参数 $epsilon$ 处极大；无并列素数时它是下凸包的暴露顶点。极端丰数有无穷多个，如 $720720$ 与 $367567200$。

令 $G(n) = I(n)/log log n$。每个 $n >= 2$ 的极端丰数按 $log n$ 与其最大素因子及后继素数的大小关系恰好落入三类之一；在第一类中沿素数倍增时 $G$ 严格下降，在第三类中则严格上升。

#theorem[Robin 不等式的归约][设 $N_0 >= 3$ 为极端丰数。若每个不小于 $N_0$ 的极端丰数 $N$ 都满足 $G(N) < c$，则每个整数 $n >= N_0$ 都满足 $G(n) < c$。特别地，$G(n) < e^gamma$ 对所有 $n > 5040$ 成立，当且仅当它对所有 $n > 5040$ 的极端丰数成立。]

#proof[对任意 $n >= N_0$，取同一参数下的极大元 $N <= n <= M$ 把 $n$ 夹住；函数 $t mapsto epsilon t - log log t$ 在 $(1,infinity)$ 上严格凸，故 $G(n) < max(G(N), G(M))$。$55440$ 与 $720720$ 之间没有极端丰数，且 $5040 < n <= 55440$ 时不等式已直接验证。]

把 zeta 函数上半平面的非平凡零点计重数按虚部不减排列为 $t_0 <= t_1 <= dots$，则 $frac(t_k, 2 pi (k+1)/log(k+1)) -> 1$，而零和尾项 $E_K = sum_(k >= 0) 2/(1/4 + t_(k+K)^2)$ 满足 $E_K / (frac((log K)^2, 2 pi^2 K)) -> 1$。记 $tau = 2 + gamma - log(4 pi)$。在黎曼猜想下有 $sum_(k >= 0) 2/(1/4+t_k^2) = tau$，且 $abs(sum_(k >= 0) 2 cos(t_k u)/(1/4+t_k^2)) <= tau$，从而 Ramanujan 的比较函数恒不小于 $e^gamma (2(sqrt(2)-1) - tau)$。

最后考虑算术级数中的素数簇。设 $cal(U)_W(R)$ 为不超过 $R$、无平方因子且与 $W$ 互素的整数集合。多维 Selberg 权支撑在坐标乘积小于 $R$ 的无平方 $W$-互素元组上，相应的除数和线性型可由 Möbius 反演精确对角化；交叉互素的二次型再经 gcd 矩阵统一对角化，给出 $S_1$ 的上界与 $S_2$ 的下界。基础估计是平方自由的倒数欧拉函数和
$ sum_(u in cal(U)_W(x)) frac(1, phi(u)) = frac(phi(W), W) log x + op("O")_W(1) $
以及它的二阶矩与平移变体。其余输入为 $W$-技巧的中国剩余定理模数提升、算术级数中素数的 Bombieri–Vinogradov 型均分，以及多块 Maynard 单纯形权的乘积测度集中与 Paley–Zygmund 论证。

#theorem[算术级数中的素数簇][对每个 $m$，存在 $k >= m$，使得对任意基数至少为 $k$ 的素数容许有限集 $H subset.eq bb(N)$ 以及任意模数 $q$ 的互素剩余类 $a mod q$，存在无穷多个 $n equiv a (mod q)$，使 $n + H$ 中至少有 $m$ 个素数。]

#proof[把 $n$ 限制在二进区间 $lr([N, 4N))$ 的一个剩余类上，用 $S_1$ 上界控制权的平方和，用 $S_2$ 下界与 Paley–Zygmund 不等式得到至少 $m$ 个坐标同时为素数的正密度；均分性允许模数取到平方根的对数幂次以下，$W$-技巧保证各平移不被小素数整除。$m = 0$ 的情形平凡，$m = 1$ 由算术级数中的素数定理给出。]

== Stern 二项序列、有理数树与临界线二阶矩

#definition[Stern 二项序列][设 $f : bb(N) -> bb(N)$ 满足 $f(0) = 0$、$f(1) = 1$，以及对一切 $n >= 1$ 有
$ f(2n) = f(n), quad f(2n+1) = f(n) + f(n+1) $.
称 $f$ 为 Stern 二项序列，其取值依次为 $0, 1, 1, 2, 1, 3, 2, 3, dots$。]

设 $M$ 为加法交换幺半群。从一对端点 $a, b$ 出发，反复在相邻两项之间插入它们的和，得到第 $n$ 个广义 Stern 行；由 $(0, 1)$ 出发所得第 $n$ 行的前 $2^n + 1$ 项恰为 $f(0), dots, f(2^n)$，而且每插入一步，前一行仍是新行的前缀。

#theorem[Stern 序列的基本性质][对一切 $k$ 与 $n <= 2^k$，
$ f(2^k + n) = f(2^k - n) + f(n) $.
此外 $f(2^k) = 1$，$f(n) > 0$ 当且仅当 $n >= 1$，并且 $op("gcd")(f(n), f(n+1)) = 1$。]

#proof[对 $n$ 作归纳，并按 $n$ 的奇偶性使用递归式即可得到反射加法恒等式；互素性同样由 $f(2n) = f(n)$ 与 $f(2n+1) = f(n) + f(n+1)$ 归纳得出。]

#theorem[Calkin–Wilf 树][从根 $(1, 1)$ 出发，令左子节点为 $(a, b) mapsto (a, a+b)$，右子节点为 $(a, b) mapsto (a+b, b)$。则二叉树的路径与互素的正整数对一一对应，相应的商 $a / b$ 不重复地给出全部正有理数。按广度优先次序编号，第 $k$ 个节点为 $(f(k), f(k+1))$，故 $k mapsto f(k) / f(k+1)$ 是正整数集到正有理数集的双射。]

#proof[逆映射由欧几里得减法给出：若 $a < b$ 则退回 $(a, b-a)$ 并加一个左步，若 $a > b$ 则退回 $(a-b, b)$ 并加一个右步；终止性由 $a+b$ 的严格下降保证。]

第 $k$ 层的 $2^k$ 个商之和为 $(3 dot 2^k - 1) / 2$，故其平均值趋于 $3 / 2$；把该层反序则恰好交换每个有序对的两个坐标。

#theorem[非负幺模矩阵的自由幺半群][令 $"SL"_2(bb(N)_0)$ 为行列式为 $1$ 的非负整数 $2 times 2$ 矩阵所成的幺半群。则
$ S = mat(delim: "(", 1, 0; 1, 1), quad T = mat(delim: "(", 1, 1; 0, 1) $
生成它，且生成是自由的：$S$、$T$ 上的自由幺半群同构于 $"SL"_2(bb(N)_0)$。]

#proof[每个非单位元恰以 $S$、$T$ 之一为左因子，且二者不会同时出现；沿此二分法递归即得分解的存在性与唯一性。]

上述生成元正是 Stern–Brocot 剪切矩阵 $L$ 与 $R$。它们满足 $L^m = mat(delim: "(", 1, m; 0, 1)$，行列式为 $1$，在特征 $p$ 的环中 $L^p = I$；把行向量 $(0, 1)$ 右乘 $n$ 位二进制字所对应的矩阵乘积，所得相邻两项恰为 $(f(k), f(k+1))$。以 Farey 括号 $((0, 1), (1, 0))$ 为根，在两端点之间取中项并按左右分支替换端点，即得 Stern–Brocot 树；其顶点与正有理数一一对应，所得图同构于二叉树，因而是树。经 $q mapsto q / (1+q)$ 搬运到单位区间后，各层的相邻两项互为 Farey 邻元。经典 Farey 序列 $cal(F)(n)$ 也可递归构造：在相邻两项分母之和不超过 $n$ 时插入中项，所得严格递增列表与按定义排序的 $n$ 阶 Farey 序列完全相同。

#definition[临界线二阶矩][记
$ M(T) = integral_0^T abs(zeta(1/2 + i t))^2 dif t, quad L(delta) = integral_0^infinity abs(zeta(1/2 + i t))^2 e^(-delta t) dif t, $
并令 $H(T) = T log T + (2 gamma - 1 - log(2 pi)) T$，$A(u) = u log u + (gamma - log(2 pi)) u$。]

在临界线上有初等线性界 $abs(zeta(1/2 + i t)) <= 6 (1 + abs(t))$，$M$ 在 $[0, infinity)$ 上严格递增；对 $delta > 0$ 上述 Laplace 积分收敛，$L$ 可微，其导数为 $- integral_0^infinity t abs(zeta(1/2 + i t))^2 e^(-delta t) dif t$，左右割线斜率分别给出它的下界与上界。

#theorem[Balasubramanian 定理][对每个 $delta > 0$，
$ M(T) = H(T) + O(T^(1/3 + delta)) quad (T -> infinity) $.]

#proof[用高斯–Mellin 截断把 $abs(zeta(1/2 + i t))^2$ 分解为对角项与非对角项：对角项经竖直围道移动给出 $log t + 2 gamma - log(2 pi)$，非对角项经分部积分与 van der Corput 估计得到次凸界，最后用高斯窗平滑并优化过渡尺度。]

特别地，$M(T) = H(T) + O(T^(1/2) log T)$，这就是 Hardy–Littlewood–Ingham 公式，并且 $M(T) tilde.eq T log T$。

#corollary[Good 的 Ω 定理][误差项 $E(T) = M(T) - H(T)$ 满足 $E(T) = Omega(T^(1/4))$：存在 $c > 0$，使 $abs(E(T)) >= c T^(1/4)$ 对任意大的 $T$ 成立。因此对任何 $theta < 1/4$，$E(T)$ 都不是 $O(T^theta)$。]

Laplace 侧的对应结论是 Kober–Atkinson 渐近式：存在实常数 $c_0$，使 $L(delta)$ 在 $delta -> 0^+$ 时以 $A(1/delta)$ 型的项为主项展开；对其求导可得
$ integral_0^infinity t abs(zeta(1/2 + i t))^2 e^(-delta t) dif t = frac(1 + gamma - log(2 pi delta), delta^2) + O(delta^(-1) log(1/delta)) $。
取容许的截断函数 $mu$（例如 $mu(y) = 8 y log y$）并令 $F_mu(x) = integral_0^(mu(x)) abs(zeta(1/2 + i t))^2 e^(-(2/x) t) dif t$，方程 $F_mu(2 phi_1(T)) = M(T)$ 唯一确定 Moser 的 Jacob 梯 $phi_1$。于是
$ M(T) = phi_1(T) log phi_1(T) + (gamma - log(2 pi)) phi_1(T) + c_0 + O(frac(log T, T)) $，
从而 $T - phi_1(T) tilde.eq (1 - gamma) frac(T, log T)$。其逆迭代 $phi_1^(-k)(T)$ 仍与 $T$ 渐近等价，而相邻两段上的积分满足 $integral_(phi_1^(-(r-1))(T))^(phi_1^(-r)(T)) abs(zeta(1/2 + i t))^2 dif t tilde.eq (1 - gamma) T$。

== 分圆整数环、循环陪集与高斯周期

设 $Phi_e(X)$ 为 $e$ 次分圆多项式，$phi(e)$ 为欧拉函数。

#definition[分圆整数环][设 $e >= 1$。分圆整数环定义为 $cal(O)_e = bb(Z)[X] slash (Phi_e(X))$，记 $zeta_e$ 为 $X$ 的像。则 $zeta_e$ 是本原 $e$ 次单位根，每个元素唯一地写成 $sum_(i < phi(e)) a_i zeta_e^i$（$a_i in bb(Z)$），因而 $1, zeta_e, dots, zeta_e^(phi(e)-1)$ 是 $cal(O)_e$ 作为自由 $bb(Z)$-模的基，其秩为 $phi(e)$。]

#theorem[自同构的刚性][对每个 $e >= 1$，对应 $u mapsto (zeta_e mapsto zeta_e^u)$ 给出群同构 $(bb(Z) slash e bb(Z))^times tilde.eq "Aut"(cal(O)_e)$。特别地，$cal(O)_e$ 的每个环自同态都是自同构，自同构群的阶为 $phi(e)$。若 $d divides e$，则 $zeta_e^(e/d)$ 是 $cal(O)_e$ 中的本原 $d$ 次单位根，由此得到的嵌入 $cal(O)_d arrow.r.hook cal(O)_e$ 沿整除链相容，并与复共轭及自同构作用交换。]

#proof[与 $e$ 互素的幂代换保持 $Phi_e$ 不变，故给出良定义的自同态；幂基的坐标刻画说明自同态由 $zeta_e$ 的像唯一确定，从而对应唯一的单位。整除链上的相容性由 $(zeta_e^(e/d))^(d/d') = zeta_e^(e/d')$ 直接得到。]

#definition[$l$-循环陪集][设 $n >= 1$，$l in bb(N)$，$gamma in bb(Z) slash n bb(Z)$，定义 $C_(l,n)(gamma) = lr(\{ gamma l^k : 0 <= k < n \})$，其中指数按模 $n$ 理解。当 $op("gcd")(l,n) = 1$ 时，它是循环子群 $lr(chevron.l l chevron.r)$ 作用下的轨道，任意两个这样的陪集或者相等或者不交。]

#theorem[有限域上的分圆分解][设 $F$ 为 $q$ 元有限域，$E slash F$ 为代数扩张，$alpha in E$ 为本原 $n$ 次单位根。则 $alpha^gamma$ 的 $F$-Frobenius 轨道是 $C_(q,n)(gamma)$ 在 $alpha^(-)$ 下的像，其极小多项式的次数等于 $abs(C_(q,n)(gamma))$。特别地，$Phi_n$ 在 $F$ 上不可约当且仅当 $q$ 模 $n$ 的乘法阶等于 $phi(n)$；模 $p^m - 1$ 而言，$p$ 的乘法阶恰为 $m$，而 $1 + p^i$ 的 $p$-循环陪集在模 $p^(2t+1) - 1$ 下的大小为 $2t + 1$（$0 <= i <= t$）。]

#proof[Frobenius 作用于单位根的幂指数即乘以 $q$，故轨道由指数的循环陪集参数化；极小多项式的次数等于轨道的基数。]

#theorem[高斯周期与循环子域][设 $r$ 为素数，$k divides r - 1$，$K = bb(Q)(zeta_r)$，$m$ 为模 $r$ 的原根，$sigma(zeta_r) = zeta_r^m$。令 $delta_k(r) = sum_(u in lr(chevron.l m^k chevron.r)) zeta_r^u$。则 $bb(Q)(delta_k(r)) = K^(lr(chevron.l sigma^k chevron.r))$，其 Galois 群是 $k$ 阶循环群，$[bb(Q)(delta_k(r)) : bb(Q)] = k$，且 $zeta_r$ 到该子域的相对迹就是 $delta_k(r)$。有理素数 $q != r$ 在其中完全分裂当且仅当 $r divides q^((r - 1)/k) - 1$。]

#proof[周期 $delta_k(r)$ 的稳定子恰为 $lr(chevron.l sigma^k chevron.r)$，由 Galois 对应得到不动域的刻画；分裂判据是 Frobenius 落在该子群中的条件。]

#theorem[实子域的余弦生成元][设 $m >= 3$，$zeta$ 为本原 $m$ 次单位根。则 $zeta + zeta^(-1)$ 的极小多项式次数为 $phi(m) / 2$，极大实子域 $bb(Q)(zeta + zeta^(-1))$ 的次数也是 $phi(m) / 2$，而 $zeta$ 不属于该实子域。记 $Psi_n$ 为 $2 op("cos")(2 pi / n)$ 在 $bb(Q)$ 上的极小多项式，则对任意非零复数 $z$ 有 $Psi_n(z + z^(-1)) = z^(-phi(n) / 2) Phi_n(z)$。]

#proof[映射 $z mapsto (z + z^(-1)) / 2$ 在本原单位根的 Galois 轨道上二对一，故实子域的次数减半；所述恒等式由 $Phi_n$ 的根成对出现得到。]

其余结果沿同一思路展开。分圆多项式的取值由默比乌斯反演控制：对 $a >= 1$ 有 $product_(d divides n) abs(Phi_d(a)) = a^n - 1$；若素数 $ell$ 整除 $Phi_n(a)$ 而不整除 $n$，则 $a$ 模 $ell$ 的乘法阶恰为 $n$，若 $ell divides n$ 且 $n >= 3$ 则 $v_ell(abs(Phi_n(a))) <= 1$；在阿基米德方面有 $(a - 1)^(phi(n)) < abs(Phi_n(a))$。Ramanujan 和同时具有算术形式 $c_m(r) = sum_(d divides op("gcd")(m,r)) d mu(m / d)$ 与指数和形式 $sum_(1 <= a <= m, op("gcd")(a,m) = 1) e^(2 pi i a r / m)$，取整数值，且 $sum_(d divides m) c_d(r)$ 在 $m divides r$ 时等于 $m$、否则为零。二次周期 $cal(R)_p(zeta) = sum_(x in R_p) zeta^x$ 满足 $cal(R)_p + cal(N)_p = -1$，其极小多项式为 $X^2 + X + (1 - (-1)^((p - 1) / 2) p) / 4$；模奇素数幂的单位二次剩余性由模 $p$ 的剩余性决定，且 $|R_(p^k)| = phi(p^k) / 2$。取值的 $ell$-进部分则由指数提升引理控制：若 $r$ 为素数，$t >= 2$，且 $r$（当 $r = 2$ 时改取 $4$）整除 $t - 1$，则 $v_r(t^f - 1) = v_r(t - 1) + v_r(f)$。若 $u = zeta + c zeta^(-1)$（$c in bb(Z)$）生成 $bb(Q)(zeta)$ 的真子域，则该子域的整数环恰为 $bb(Z)[u]$；特别地，分圆域的极大实子域是单生成的。在零点集方面，$n$ 项极小零和经旋转后可落入前 $n$ 个素数之积阶的挠部分。在范数方面，若 $z in bb(Q)(zeta_n)$ 满足 $norm(z)^2 = m in bb(Z)$，则与 $n$ 互素且 $v_p(m)$ 为奇数的素数 $p$ 不可能满足 $n divides p^k + 1$。三次分圆域的整数环同构于 Eisenstein 整环，其范数是欧几里得的，并由此得到三次互反律。

== 分圆多项式的高度、单位根和与本原素除数

设 $R$ 为交换环，$f(X) = sum_(m=0)^d a_m X^m in R[X]$。$f$ 的系数集是有限集 $lr(\{ a_m | 0 <= m <= d \})$。当 $R$ 有序时，系数集中的最大元与最小元分别称为最大系数与最小系数，二者之差称为系数直径。对整系数多项式，高度定义为 $H(f) = max_(0 <= m <= d) abs(a_m)$。于是 $n$ 次分圆多项式 $Phi_n(X) in bb(Z)[X]$ 有高度 $A(n) = H(Phi_n)$ 与直径 $D(n) = max_m a_m - min_m a_m$，这里 $a_m$ 是 $Phi_n$ 的系数。

#definition[三元容斥多项式][
设 $p, q, r$ 为正整数，$R$ 为交换环。令
$ Q_(lr(\{p,q,r\}))(X) = product_(d_p divides p, d_p > 1) product_(d_q divides q, d_q > 1) product_(d_r divides r, d_r > 1) Phi_(d_p d_q d_r)(X) in R[X]. $
]

#theorem[三元容斥恒等式][
若 $p, q, r >= 1$ 两两互素，则在任意交换环 $R$ 上
$ Q_(lr(\{p,q,r\}))(X)(X^(p q) - 1)(X^(q r) - 1)(X^(r p) - 1)(X - 1) = (X^(p q r) - 1)(X^p - 1)(X^q - 1)(X^r - 1), $
并且 $Q_(lr(\{p,q,r\}))(X)$ 的次数等于 $(p - 1)(q - 1)(r - 1)$。
]

#proof[将恒等式两端都分解为分圆多项式之积：右端的每个因子恰由一个三元组 $(d_p, d_q, d_r)$ 贡献，左端的四个因子则除去了 $d_p = 1$、$d_q = 1$、$d_r = 1$ 以及三者全为 $1$ 的情形，两相对照即得；次数由比较两端的次数得到。]

无论 $p, q, r$ 是否互素，$Q_(lr(\{p,q,r\}))(X)$ 的常数项恒为 $1$，且在 $bb(Z)$ 上是回文多项式。特别地，当 $p, q, r$ 为素数时，$Q_(lr(\{p,q,r\}))(X) = Phi_(p q r)(X)$；对两两互素的 $p, q, r$，其高度不超过 $2p$。对奇素数 $p$，令 $M(p) = max_(p < q < r, q, r "为素数") A(p q r)$，即三元分圆多项式高度的最大值。

#remark[Bachman–Bao–Wu 猜想][
设 $p$ 为奇素数。对任意满足 $1 <= h <= M(p)$ 的整数 $h$ 以及任意 $N$，存在素数 $q, r$，使得 $N < q < r$ 且 $A(p q r) = h$。
]

设 $m$ 为正整数，$K$ 为交换环，$zeta in K$。单位根和定义为 $cal(U)_m(zeta) = sum_(y in (bb(Z)/m bb(Z))^times) zeta^(tilde(y))$，其中 $tilde(y)$ 是 $y$ 在 $0$ 到 $m - 1$ 之间的代表元。把单位群分成高斯周期部分与其余部分，相应的和分别记为 $cal(R)_m$ 与 $cal(N)_m$，于是 $cal(U)_m = cal(R)_m + cal(N)_m$。对素数 $q$ 与 $k >= 1$，
$ cal(U)_(q^k)(zeta) = sum_(y=0)^(q^k - 1) zeta^y - sum_(z=0)^(q^(k-1) - 1) (zeta^q)^z, $
而对奇素数 $p$ 有 $cal(R)_(p^k)(zeta) = cal(R)_p(zeta) sum_(j=0)^(p^(k-1) - 1) (zeta^p)^j$，其取值的三分法与下述定理类似。

#theorem[素数幂单位根和的三分法][
设 $K$ 为整环，$q$ 为素数，$k >= 1$，$zeta in K$ 满足 $zeta^(q^k) = 1$。则 $cal(U)_(q^k)(zeta)$ 在 $zeta = 1$ 时等于 $phi(q^k)$，在 $zeta$ 的阶恰为 $q$ 时等于 $-q^(k-1)$，在其余情形等于 $0$。等价地，若 $zeta_0$ 是本原 $q^k$ 次单位根而 $u$ 为自然数，则 $cal(U)_(q^k)(zeta_0^u)$ 按 $q^k divides u$、$q^(k-1) divides u$ 而 $q^k divides.not u$、$q^(k-1) divides.not u$ 三种情形依次取上述三个值。
]

#proof[由素数幂公式，$cal(U)_(q^k)(zeta)$ 是两个几何级数之差；第一个级数在 $zeta != 1$ 时为零，第二个级数在 $zeta^q != 1$ 时为零，三种取值由此得出。]

中国剩余定理给出加法组合映射 $Psi_(m_1, m_2)(x, y) = m_2 tilde(x) + m_1 tilde(y) mod m_1 m_2$，它把模 $m_1$ 与模 $m_2$ 的单位群的直积一一对应到模 $m_1 m_2$ 的单位群。因此，若 $m_1, m_2$ 互素且 $alpha^(m_1 m_2) = 1$，则
$ cal(U)_(m_1 m_2)(alpha^u) = cal(U)_(m_1)(alpha^(u m_2)) cal(U)_(m_2)(alpha^(u m_1)), $
更一般的有限集合上的指数和也按同一方式分解。

#definition[Zsigmondy 素数][
设 $a >= 1$，$n > 0$，$p$ 为素数。称 $p$ 是 $(a, n)$ 的 Zsigmondy 素数，如果 $p divides a^n - 1$，而对所有 $0 < k < n$ 都有 $p divides.not a^k - 1$。
]

$p$ 是 $(a, n)$ 的 Zsigmondy 素数，当且仅当 $a$ 模 $p$ 的乘法阶为 $n$，也当且仅当 $a$ 模 $p$ 是本原 $n$ 次单位根。记 $Phi_n(a)$ 为分圆多项式在 $a$ 处的值。若 $a > 1$，$n > 1$，则 $Phi_n(a) > 1$。若素数 $p divides Phi_n(a)$，并写成 $n = p^e m$ 且 $p divides.not m$，则 $p$ 是 $(a, m)$ 的 Zsigmondy 素数。因此 $Phi_n(a)$ 的素因子中至多有一个不是 $(a, n)$ 的 Zsigmondy 素数；这样的素因子必整除 $n$，并且在 $Phi_n(a)$ 中只出现一次。反之，$(a, n)$ 的每个 Zsigmondy 素数都整除 $Phi_n(a)$。

#theorem[Zsigmondy 定理][
设 $a > 1$，$n > 1$。则 $(a, n)$ 有 Zsigmondy 素数，当且仅当既不出现 $n = 2$ 且 $a = 2^k - 1$（$k > 0$），也不出现 $(a, n) = (2, 6)$。
]

#proof[若 $Phi_n(a)$ 有不整除 $n$ 的素因子，则它是 $(a, n)$ 的 Zsigmondy 素数；其余情形只需分析 $Phi_n(a)$ 的唯一非本原素因子，逐一排除后剩下上述两类例外，它们由直接计算确认。]

当 $n = 2$ 时，$(a, 2)$ 的 Zsigmondy 素数恰是整除 $a + 1$ 的奇素数；对 $j >= 1$，$(2, 2^j)$ 的 Zsigmondy 素数恰是整除 $2^(2^(j-1)) + 1$ 的素数。作为定理的特例，$a >= 3$ 且 $n >= 3$ 时 $(a, n)$ 总有 Zsigmondy 素数。特别地，对 $m >= 2$ 且 $m != 6$，$2^m - 1$ 有 Zsigmondy 素数，这就是 Bang 定理。又若 $a > 1$，$n >= 1$，$(a, n) != (2, 3)$，并且当 $n = 1$ 时 $a$ 不是形如 $2^k - 1$（$k >= 2$）的数，则 $(a, 2n)$ 有 Zsigmondy 素数整除 $a^n + 1$。对素数幂底数，$(p^e, N)$（$p$ 为素数，$N > 1$）没有 Zsigmondy 素数，当且仅当 $e = 1$ 且或者 $N = 2$ 而 $p = 2^i - 1$（$i >= 2$），或者 $N = 6$ 而 $p = 2$；特别地指数 $e >= 2$ 时没有例外。

== 丢番图方程：判定问题、线性系统与具体解集

多项式方程组的可解性是数论中最基本的判定问题。设 $n in bb(N)$。

#definition[丢番图集][ 若存在 $m in bb(N)$ 与整系数多项式 $P in bb(Z)[X_1, dots, X_(n+m)]$，使得对每个 $v in bb(N)^n$ 都有
$ v in S <=> exists w in bb(N)^m, P(v, w) = 0, $
则称 $S subset.eq bb(N)^n$ 为丢番图集。把 $bb(N)$ 换成 $bb(Z)$、把见证换成整数元组，即得整数元组上的定义。]

这类集合对交、并、沿尾坐标的投影以及沿坐标映射的拉回都封闭；借助四平方定理，自然数情形与整数情形可以互相转化。指数函数的图像 $x^y = z$ 也是丢番图集，这是把递归论的陈述翻译成多项式方程的关键一步。

线性方程组的情形可以完全显式地处理。设 $R$ 为交换环，$A$ 为 $R$ 上的有限矩阵，$b$ 为右端向量。

#proposition[线性丢番图系统的可解性][ 单行方程 $a dot x = c$ 在 $R$ 上可解，当且仅当 $c$ 属于 $a$ 的各分量生成的理想；在 $bb(Z)$ 上这就是 $op("gcd")(a) divides c$。若存在行列式为单位的矩阵 $L, Q$ 使 $L A Q = op("diag")(d)$，则 $A x = b$ 可解当且仅当对每个指标 $i$ 都有 $d_i divides (L b)_i$。主理想整环上的方阵总可以如此对角化，整数方阵的非奇异情形给出 Smith 标准形判别，矩形整数系统另有 Hermite 标准形判别。]

解集是齐次方程组之核的仿射陪集，因此在整环上若 $op("det") A != 0$，解至多一个。在域 $K$ 上，$B x = v$ 可解当且仅当每个满足 $B^top y = 0$ 的 $y$ 都满足 $y dot v = 0$；把 $K$ 取为 $bb(Q)$，便得到整数系统无解的有理对偶障碍：若 $A^top y = 0$ 而 $y dot b != 0$，则整数方程组 $A x = b$ 无解。

要把量词压缩成存在量词，先把无量词算术公式中的乘法节点用三块辅助变量与加法等式展平，再用 Kronecker 替换把固定元数的方程组并成单个方程；二项式系数与阶乘都是丢番图函数，于是有界全称量词可以消去。

#theorem[DPRM 定理][ 子集 $S subset.eq bb(N)^n$ 是可计算枚举集，当且仅当它是丢番图集。特别地，希尔伯特第十问题不可判定：存在整系数多项式 $P$，使得判定 $exists w, P(e, w) = 0$ 是否成立是不可计算的。]

#proof[ 可计算枚举性给出由有界量词与指数关系组成的定义式；指数图定理把指数关系写成丢番图关系，有界全称量词消去与加法展平再把剩余的量词并入存在量词。反方向只需枚举可能的见证。]

在整数上，任意可计算枚举集都有只含 10 个未知量、并要求末位未知量非零的丢番图表示，故 10 个未知量的整数丢番图方程的可解性已经不可判定；而一个未知量的情形在 $bb(Z)$ 与高斯整数上都是可判定的。

具体方程的解集则常常可以完全分类。

#theorem[若干具体方程的解集][ 对巴舍–莫德尔曲线 $y^2 = x^3 + k$：$k = -1$ 时唯一整数解为 $(1, 0)$，$k = -2$ 时解为 $(3, plus.minus 5)$，$k = 7$ 时没有整数解，但模任意正整数 $q$ 都有解。方程 $x^m = y^2 + 1$（$m >= 2$）的自然数解只有 $(1, 0)$。方程 $x^y = y^x$ 的正有理数解为 $x = y$，或 $lr(( x, y )) = lr(( (1 + frac(1, n))^n, (1 + frac(1, n))^(n+1) ))$（$n >= 1$）及其交换；正整数解为 $x = y$ 与 $(2, 4)$、$(4, 2)$。连续系数三次 Thue 方程 $x u^3 - (x - 1) v^3 = 1$（$x >= 2$）在 $x >= 3$ 时只有解 $(1, 1)$，在 $x = 2$ 时另有 $(0, -1)$。最后，若 $n >= 4$ 且 $a, b$ 为互素非零整数，则 $a^2 + b^4 != c^n$。]

#proof[ 前两例依靠二次下降与素因子分解，第三例取对数后归结为 $op("log") t / t$ 的单调性；Thue 方程在相应的纯三次序中把解化为单位的轨道再作平方约化；最后一例归结为四次幂和的分类以及单位底数的情形。]

abc 猜想可以表述为根的例外集的有限性。记 $op("rad")(n)$ 为 $n$ 的不同素因子之积。

#proposition[abc 猜想与例外集][ 设 $epsilon > 0$，$cal(E)_epsilon (N)$ 为满足 $1 <= a, b, c <= N$、$a + b = c$、$op("gcd")(a, b) = 1$ 与 $op("rad")(a b c) < c^(1 - epsilon)$ 的三元组所成的有限集。abc 猜想等价于 $union.big_N cal(E)_epsilon (N)$ 对每个 $epsilon > 0$ 有限，也等价于 $abs(cal(E)_epsilon (N)) = O_epsilon (1)$。若对每个 $epsilon > 0$ 存在常数 $C_epsilon$ 使 $abs(cal(E)_epsilon (N)) <= C_epsilon N^(33/50)$，则 $abs(cal(E)_epsilon (N)) = o_epsilon (N^(2/3))$，特别地例外三元组在密度意义下可以忽略。]

这样的幂次节省界离不开 $epsilon > 0$：取 $epsilon = -1$ 时，所有 $(1, k, k + 1)$ 都落入例外集。若改用常数 1 并固定指数 $kappa$，Reyssat 的三元组 $2 + 3^10 dot 109 = 23^5$ 说明 $kappa <= 8/5$ 时断言不成立。

与加法结构相关的结果可归结如下。有限集 $S subset bb(N)$ 生成的加法子幺半群有 Frobenius 导体 $F(S)$，即最小的 $N_0$，使每个不小于 $N_0$ 且被 $op("gcd")(S)$ 整除的数都能写成 $S$ 的非负整数线性组合；$S = lr(\{ a, b \})$ 且 $a, b$ 互素时 $F(S) = (a - 1)(b - 1)$。若 $d(n)$ 是 $n$ 的非负表示个数，则 $product_i (1 - X^(a_i)) dot sum_(n >= 0) d(n) X^n = 1$，而互素 $a, b$ 的 $s$-Frobenius 数为 $(s + 1) a b - a - b$。平衡数由 $8 n^2 + 1$ 为完全平方刻画，并与 Pell 数满足 $2 B_n = P_(2n)$。此外，若 $a, b, alpha, beta$ 为非零整数且 $alpha != plus.minus beta$，则 $a alpha^t + b beta^t$ 取到完全幂的指标 $t$ 只有有限多个。

#remark[交集性与模可解性][ 设 $f in bb(Z)[X]$ 且 $op("deg") f >= 1$。若对每个具有正对称上密度的集合 $T subset bb(Z)$，$f$ 的值集都含有 $T - T$ 中的某个非零元素，则称 $f$ 为交集的。此时 $f$ 是交集的，当且仅当对每个 $m > 1$，同余式 $f(x) equiv 0 "mod" m$ 都有整数解。]

== 丢番图方程的分类、局部障碍与可定义性

完全幂是本节反复出现的基本对象。

#definition[完全幂][设 $M$ 为乘法幺半群。称 $x in M$ 为完全幂，若存在 $a in M$ 与整数 $n >= 2$ 使得 $x = a^n$；记其全体为 $cal(P)_M$。]

完全幂对取任意自然数次幂封闭，并在幺半群同态与乘法同构之下保持不变。在整数环与有理数域上，若 $u, v$ 互素且 $v >= 1$，则 $u/v$ 为完全幂当且仅当存在共同的指数 $n >= 2$ 使 $u$ 与 $v$ 同为整数 $n$ 次幂；只要求分子与分母各自为完全幂是不够的，例如 $4 = 2^2$ 与 $27 = 3^3$ 互素，而 $4/27$ 不是完全幂。

方程 $2^n + c = x^2$ 的分类依赖局部论证：小指数逐一验证，其余情形按指数的奇偶性与剩余类分类，再用相应素数的局部论证排除。

#theorem[Ramanujan–Nagell 型方程的分类][方程 $2^n - 7 = x^2$ 的自然数解恰为 $lr(\{ (3, 1), (4, 3), (5, 5), (7, 11), (15, 181) \})$；方程 $2^n + 17 = x^2$ 的自然数解恰为 $lr(\{ (3, 5), (5, 7), (6, 9), (9, 23) \})$；方程 $2^n - 31 = x^2$ 的自然数解恰为 $lr(\{ (5, 1), (8, 15) \})$。相应的整数解只需把 $x$ 换成 $plus.minus x$。]

四次与幂次型的 Pell 方程需要更精细的逼近工具。

#theorem[Ljunggren 四次定理与 Størmer 定理][方程 $x^2 + 1 = 2 y^4$ 的自然数解只有 $(1, 1)$ 与 $(239, 13)$。对每个奇数 $n >= 3$，方程 $x^2 + 1 = 2 y^n$ 的自然数解只有 $(1, 1)$。]

#proof[对函数 $(1-X)^(1/4)$ 构造对角 Jacobi 二项式 Padé 逼近，建立余项的精确公式与阿基米德上界，并证明相邻两个逼近的 Wronskian 行列式在 $bb(Z)[i]$ 上不为零；结合 $bb(Z)[i]$ 的唯一分解即可读出全部解。]

同一类方法给出 Lebesgue 定理：整数 $x, y$ 与 $n >= 2$ 满足 $x^2 + 1 = y^n$，当且仅当 $x = 0$ 且 $y = 1$，或者 $n$ 为偶数且 $y = -1$。对素数 $p >= 5$ 与奇数 $x$，方程 $x^2 + 2^(2a+1) = y^p$ 没有自然数解；两个假设都是精确的，因为 $5^2 + 2 = 3^3$ 而 $88^2 + 2^5 = 6^5$。在三次情形，$y^2 = x^3 - 432$ 的整数点只有 $(12, plus.minus 36)$，方程 $u^3 - 2v^3 = 1$ 的整数解只有 $(1, 0)$ 与 $(-1, -1)$；四次下降则给出 $x^4 - 3y^4 = z^2$ 在 $y != 0$ 时无解。

局部方法也是无解性证明的主要来源。模 $q$ 的一个解称为本原的，若其坐标在 $bb(Z)/q bb(Z)$ 中生成单位理想。

#theorem[局部障碍与 Hasse 原理的失效][设 $cal(F)$ 为有限个整系数齐次多项式构成的族。若存在 $q$ 使该族模 $q$ 没有本原公共解，则它没有非零有理公共零点。二次型 $X_1^2 + X_2^2 + X_3^2 - 7 X_4^2$ 模每个素数都有本原解，却模 $8$ 没有本原解，因而没有非零有理解。]

#proof[齐次性允许把有理解通分并约去公因子，从而得到模任意 $q$ 的本原解；模素数的可解性由 Chevalley–Warning 定理作用于三元限制得到，而模 $8$ 的排除是直接的奇偶性验证。]

Iskovskikh 的曲面 $Y^2 + Z^2 = (3 - X^2)(X^2 - 2)$ 有实点，并且模 $2$ 与模 $4$ 均可解，却没有整数点，这给出 Hasse 原理的一个反例。三次型 $X^3 + 2Y^3 + 4Z^3 = 0$ 同样没有非零有理解。

在平方与完全幂的间隙问题上，素数 $q < 100$、$q divides.not x$、$alpha >= 1$、$k >= 3$ 时，方程 $x^2 + q^alpha = y^k$ 的正整数解由一张含 $58$ 个四元组的有限表完全刻画；特别地，$x^2 + 7 = y^4$ 的唯一解是 $(3, 2)$。另一方面，四个平方不能构成非平凡的四项等差数列，这一结论可由平方差集的有限参数化得到。

#proposition[Sylvester–Znám 方程][正整数 $y_1, dots, y_n$ 满足 $sum_(i=1)^n frac(1, y_i) + frac(1, product_(i=1)^n y_i) = 1$，当且仅当 $product_(i=1)^n y_i = sum_(i=1)^n product_(j != i) y_j + 1$。解的各项两两互素；把 $1 + product_(i=1)^n y_i$ 添到任一解的末尾仍得到解，故每个长度都有解。但当 $1 <= n <= 7$ 时不存在各项都至少为 $3$ 的解，而长度 $13$ 时这样的解已经存在。]

用逐步余式判据归纳可以证明这一结论：前 $k$ 项的部分乘积与余式满足一个递推的整除关系，短长度的排除即由该判据逐项估计得到。

线性丢番图系统的非负解具有有限生成结构：齐次方程组 $A x = 0$ 的全部非负整数解，恰由有限个坐标极小解的非负整数线性组合给出，非齐次方程组的解则分解为极小解与齐次解之和。与之相对，当 $m, n >= 2$ 且 $max(m, n) >= 3$ 时，$a x^m - b y^n = c$（$a, b, c$ 非零）只有有限多个整数解，而 Pell 方程 $x^2 - d y^2 = 1$ 在 $d$ 非平方时有无穷多个正整数解。

最后是表示与可判定性。平方自由正整数的平方根在 $bb(Q)$ 上线性无关，这一事实使关系合并成为可能：$k$ 个平方条件、$r$ 个非负条件与一个整除条件可以合并为单个多项式方程。

#theorem[十个未知数的丢番图表示][对每个可计算枚举集 $S subset bb(N)$，存在整系数多项式 $P(a, z_1, dots, z_(10))$，使得 $a in S$ 当且仅当存在整数 $z_1, dots, z_(10)$ 使 $P(a, z_1, dots, z_(10)) = 0$。]

#proof[用 Pell 方程的生成函数把中心二项式系数与 $2^N$ 同时编码进同一个 Pell 指标，再经关系合并把任意带参数的丢番图方程压缩到十个未知数。]

由此得到：若数域 $K$ 至多有一个复位点，且 $S$ 为有限的非阿基米德位集合，则 $bb(Z)$ 在 $S$-整数环中可无参数正存在地定义，因而该环的正存在理论不可判定；反之，在特征零的代数闭域上 $bb(Z)$ 不可正存在地定义。

单位正方形的有理距离问题至今未决。要求正方形内一点到四个顶点的距离都是有理数，化为齐次整数坐标后，该性质在正方形的对称变换与正有理数伸缩下不变，并可约化为本原情形。

== 丢番图组、平衡数与三项埃及分数

#definition[环上的丢番图组][设 $R$ 为交换环，$n in R$。有限集 $S subset R$ 称为具有性质 $D(n)$ 的丢番图组，若 $S$ 的每个元素均非零，且对任意相异的 $a, b in S$，$a b + n$ 是 $R$ 中的平方；$|S| = m$ 时称 $S$ 为 $D(n)$-$m$-元组。]

在正整数上要求元素为正、在 $bb(Q)$ 上要求元素为正，即得通常的整数与有理丢番图组，整数情形经自然嵌入与有理情形完全对应。这类集合对取子集封闭；向 $S$ 添加新元素 $a$ 仍保持该性质，当且仅当 $a$ 非零且 $a b + n$ 对每个 $b in S$ 均为平方；以正整数 $k$ 缩放全部元素则把 $D(n)$ 变为 $D(k^2 n)$。

经典构造始于 Euler：若 $a b + n = r^2$，则 $c = a + b + 2 r$ 满足 $a c + n = (a + r)^2$ 与 $b c + n = (b + r)^2$，故任何 $D(n)$-二元组都可扩充为 $D(n)$-三元组。进一步，若 $a b + 1 = r^2$、$a c + 1 = s^2$、$b c + 1 = t^2$，则 $d = a + b + c + 2 a b c + 2 r s t$ 给出 $D(1)$-四元组。刻画四元组正则性的对称多项式为
$ Psi_n(x, y, z, w) = n^2 lr(( x^2 + y^2 + z^2 + w^2 - 2 (x y + x z + x w + y z + y w + z w) )) - 4 n x y z w - 4 n^3, $
它在四个变量上完全对称；$n != 0$ 时，称 $D(n)$-四元组为正则的，若该多项式在其四个元素上取零。记 $D_epsilon = n (a + b + c) + 2 a b c + 2 epsilon r s t$，其中 $epsilon^2 = 1$，则恒有平方补全 $a D_epsilon + n^2 = (a t + epsilon r s)^2$ 及其轮换，并且
$ (n w - n (a + b + c) - 2 a b c - 2 r s t)(n w - n (a + b + c) - 2 a b c + 2 r s t) = Psi_n(a, b, c, w). $

由此得到下降：对经典 $D(1)$-三元组 $0 < a < b < c$，$a b + 1 = r^2$，有 $a + b + 2 r <= c$；若严格不等，则共轭根 $d' = a + b + c + 2 a b c - 2 r s t$ 满足 $0 < d' < c$，且 $lr(\{ a, b, c, d' \})$ 是正则 $D(1)$-四元组。于是每个经典 $D(1)$-三元组都可由 Euler 正则三元组经有限次上替换得到。反过来，若 $x_1 < a < b < c$ 构成整数 $D(1)$-四元组，则有间隙界 $a + b + 2 r < c$，实际上 $4 a b < c$，故其最大的三元子集不是 Euler 正则的。

模障碍同样重要：若 $n$ 模 $4$ 余 $2$，则不存在 $D(n)$-四元组，$D(n)$-组的最大基数恰为 $3$，$n = 2$ 时由 $lr(\{ 1, 2, 7 \})$ 达到。整数 $n$ 是两个平方之差当且仅当它模 $4$ 不余 $2$；称环 $R$ 具有 Franušić–Jadrijević 性质，若仅有有限多个非零的 $n$ 使“存在 $D(n)$-四元组”与“$n$ 是两平方之差”不等价，有限环自动满足。在实二次环 $bb(Z)[sqrt(d)]$ 中，若 $d$ 模 $4$ 余 $2$，而 $n$ 的 $sqrt(d)$ 系数为奇数，或 $n$ 模 $(4, 4)$ 同余于 $(0, 2)$，则无 $D(n)$-四元组；若 $x^2 - d y^2 = -1$ 与 $x^2 - d y^2 = 6$ 均可解，则 $d$ 模 $48$ 余 $10$，且存在无穷多个 $D(4 m + 1, 4 k)$-四元组。在 $bb(Q)$ 上，Euler 的第五元为 $e = N / (a b c d - 1)^2$，其中
$ N = (a + b + c + d)(a b c d + 1) + 2 (a b c + a b d + a c d + b c d) + 2 r s t u v w; $
六个平方关系成立且 $a b c d != 1$ 时，$e > 0$ 且 $x e + 1$ 对每个 $x in lr(\{ a, b, c, d \})$ 均为有理数平方。整数 $D(n)$-四元组满足 $24 <= a b c d$，故每个整数 $D(1)$-四元组都可扩充为有理五元组，例如 $lr(\{ 1, 3, 8, 120, 777480 / 2879^2 \})$。

#definition[平衡数与平衡型序列][正整数 $B$ 称为平衡数，若存在 $N >= B$ 使 $sum_(j=1)^(B-1) j = sum_(k=B+1)^N k$。给定整数 $A$，序列 $(x_n)_(n >= 0)$ 与 $(y_n)_(n >= 0)$ 由 $x_0 = 0$、$x_1 = 1$、$y_0 = 2$、$y_1 = A$ 以及 $x_(n+2) = A x_(n+1) - x_n$、$y_(n+2) = A y_(n+1) - y_n$ 递归定义，分别称为平衡型序列及其伴随序列。]

平衡性等价于 $8 B^2 + 1$ 为完全平方，故 $1$、$6$、$35$ 是平衡数而 $2$ 不是。两族序列满足 Cassini 型恒等式 $x_(n+1)^2 - x_(n+2) x_n = 1$、Pell 恒等式 $(A^2 - 4) x_n^2 + 4 = y_n^2$、指标可加性 $x_(m+n+1) = x_(m+1) x_(n+1) - x_m x_n$ 以及伴随序列的乘积和公式 $y_m y_k = y_(m+k) + y_(abs(m - k))$；相邻项 $x_n$ 与 $x_(n+1)$ 互素。

#lemma[强整除性][对任意整数 $A$ 及 $m, n in bb(N)$，有 $op("gcd")(x_m, x_n) = abs(x_(op("gcd")(m, n)))$；特别地，$d divides n$ 蕴含 $x_d divides x_n$。当 $A >= 2$ 时，$(x_n)$ 非负且严格递增。]

当 $A >= 3$ 时，令 $gamma = (A + sqrt(A^2 - 4)) / 2$、$delta = (A - sqrt(A^2 - 4)) / 2$，则 $x_n = (gamma^n - delta^n) / sqrt(A^2 - 4)$，$y_n = gamma^n + delta^n$，且 $gamma^(n-1) <= x_n < gamma^n$。此时 $A^2 - 4$ 不是平方，故 $gamma$ 的正整数次幂皆为无理数；对整系数多项式 $P$，共轭乘积 $P(gamma) P(delta)$ 是整数，非零时其绝对值不小于 $1$，由此得到线性型下界 $1 / (2 Y) <= abs(c_1 gamma^d + c_2)$（$c_1 != 0$，$op("max")(abs(c_1), abs(c_2)) <= Y$）以及有理逼近下界 $1 / (2 q op("max")(abs(p), q)) <= abs(gamma^d - p / q)$。

#definition[三项埃及分数][设 $a, n$ 为正整数。若存在正整数 $x, y, z$ 使 $a / n = 1 / x + 1 / y + 1 / z$，则称 $a / n$ 可表为三项埃及分数。$a = 4$ 的情形即 Erdős–Straus 方程，此时总可设 $x <= y <= z$。]

两项情形有除数和判据：$a / b = 1 / y + 1 / z$ 在正整数中可解，当且仅当存在 $u divides b$、$v divides b$ 使 $a divides u + v$。三项表示的必要条件是 $a <= 3 n$；而 $1 / n = 1 / (2 n) + 1 / (3 n) + 1 / (6 n)$，$2 / n = 1 / n + 1 / (2 n) + 1 / (2 n)$，且当 $(a - 2) divides n$ 时 $a / n = 1 / (n / (a - 2)) + 1 / n + 1 / n$。

#theorem[Mordell 同余定理][若 $n >= 2$ 且 $n$ 模 $840$ 的余数不属于 $lr(\{ 1, 121, 169, 289, 361, 529 \})$，则 $4 / n$ 可表为三项埃及分数。因此 Erdős–Straus 猜想等价于：每个模 $840$ 落在该例外集合中的素数 $p$ 都使 $4 / p$ 可表。]

Erdős–Straus 猜想断言每个 $n >= 2$ 均有解。偶数 $n$ 有解 $(n / 2, n, n)$，模 $4$ 余 $3$ 的 $n$ 至少有两组解，$n = 2$ 时唯一解为 $(1, 2, 2)$，而 $n = 1$ 无解；猜想可约化到素数，进一步约化到模 $4$ 余 $1$ 的素数。按公因数条件，解分为 I 型 $op("gcd")(a, x) = op("gcd")(a, y) = 1$、$op("gcd")(a, z) = a$ 与 II 型 $op("gcd")(a, x) = 1$、$op("gcd")(a, y) = op("gcd")(a, z) = a$。

#theorem[素数解的二分与平方阻碍][素数 $p$ 的每个有序解必为 I 型或 II 型之一，两者互斥；完全平方数 $m^2$ 既无 I 型解也无 II 型解，尽管 $4$ 与 $9$ 确有普通解。]

模障碍方面：不被 $3$ 整除的奇数 $n$ 满足 $n^2 equiv 1 ("mod" 24)$；对正整数 $u$，Jacobi 符号 $J(-1 | 4 u - 1) = -1$，故 $-1$ 模 $4 u - 1$ 不是平方；对正整数 $d, n$，有 $J(n | 4 d n - 1) = 1$，而 $-n$ 模 $4 d n - 1$ 不是平方。

== 广义 Fibonacci 序列、回文数字与 Goormaghtigh 方程

#definition[$k$-广义 Fibonacci 序列与 Lucas 序列][设 $k >= 2$。自然数指标的 $k$-广义 Fibonacci 序列 $F_n^((k))$ 由 $F_n^((k)) = 0$（$n < k-1$）、$F_(k-1)^((k)) = 1$ 以及递推 $F_(n+k)^((k)) = sum_(i=0)^(k-1) F_(n+i)^((k))$ 唯一确定；把同一递推向负指标延拓，便得到双向序列。$k$-广义 Lucas 序列定义为 $L_n^((k)) = 2 F_(n+1)^((k)) - F_n^((k))$，它也满足 $k$ 项递推，初值为 $L_0^((k)) = 2$。]

初值段的形状特别简单：对 $0 <= m < k$ 有 $F_(k+m)^((k)) = 2^m$，对 $2 <= n <= k$ 有 $L_n^((k)) = 3 times 2^(n-2)$，而对 $n >= k+2$ 则有严格上界 $F_n^((k)) < 2^(n-2)$。

#proposition[增长估计与部分和恒等式][设 $k >= 2$。序列在 $n >= k-1$ 上严格递增，除 $n = k-2$ 外有 $F_(n+1)^((k)) <= 2 F_n^((k))$，并且对 $n >= k-1$ 有 $sum_(j=0)^n F_j^((k)) < F_(n+2)^((k))$。精确的部分和公式为
$ (k-1) sum_(j=0)^n F_j^((k)) + 1 + sum_(i=1)^(k-3) i F_(n+k-2-i)^((k)) = F_(n+k-1)^((k)) + F_n^((k)) . $]

#proof[前两条由递推式对相邻项作差并归纳得到；部分和公式对 $n$ 归纳，归纳步中把递推式代入右端即可。]

模 $2$ 的性状同样由递推完全决定：$L_n^((k))$ 为奇数当且仅当 $n mod (k+1) in \{1, 2\}$，即奇偶性以 $k+1$ 为周期。Cooper–Howard 的交错二项式展开给出 $F_n^((k)) = 2^(n-2) + sum_(j=1)^(floor((n+k)/(k+1)) - 1) C_(n,j)^((k)) 2^(n - j(k+1) - 2)$，其中 $C_(n,j)^((k))$ 是由二项式系数表出的整数；对 $L_n^((k))$ 也有类似的展开。把它逐项模 $2$ 的幂约化，即得 $L_(m(k+1))^((k)) equiv 2 (-1)^m quad (mod 2^(k-2))$ 及其变体 $L_(r+m(k+1))^((k)) equiv (-1)^m 2^(r-2) C_(m,r) quad (mod 2^(k+r-2))$，其中 $3 <= r <= k$。

递推的谱由特征多项式 $g_k(X) = X^k - sum_(i=0)^(k-1) X^i$ 刻画，它满足恒等式 $(X-1) g_k(X) = X^(k+1) - 2 X^k + 1$。

#theorem[主根、不可约性与判别式][设 $k >= 2$。$g_k$ 在 $(1, infinity)$ 内有唯一实根 $alpha_k$，且 $2k/(k+1) < alpha_k < 2$；$g_k$ 的其余复根的模都严格小于 $alpha_k$，并且没有复根落在单位圆上。因此 $alpha_k$ 是 Pisot 数，而 $g_k$ 是它在 $bb(Q)$ 上的最小多项式。判别式的绝对值为
$ Delta_k = (2^(k+1) k^k - (k+1)^(k+1)) / (k-1)^2 > 0 , $
其 $2$-进赋值为 $v_2(Delta_k) = 0$（$k$ 为偶数）或 $v_2(Delta_k) = k-1$（$k$ 为奇数）。]

#proof[实根的存在唯一性由介值定理与 $g_k$ 在 $(1, infinity)$ 上的单调性得到；关系 $alpha_k^k (2 - alpha_k) = 1$ 排除了单位圆上的根，并给出模的严格比较。判别式由结式算出，再按 $k$ 的奇偶性计算其 $2$-进赋值。]

#theorem[Binet 公式与比值渐近][记 $f_k(x) = (x-1) / (2 + (k+1)(x-2))$。对任意整数 $n$ 有
$ F_n^((k)) = sum_theta f_k(theta) theta^(n-1) , $
其中 $theta$ 遍历 $g_k$ 的全部复根，且主项系数满足 $f_k(alpha_k) > 0$。于是当 $n -> infinity$ 时 $F_(n+1)^((k)) / F_n^((k)) -> alpha_k$；此外对 $n >= 0$ 有 $alpha_k^(n-1) <= L_n^((k)) <= 2 alpha_k^n$。]

#proof[对生成函数作部分分式展开即得 Binet 公式。由于非主根的模严格小于 $alpha_k$，主项占优，比值收敛随之而来；$L_n^((k))$ 的两侧估计由主根的 Binet 项与其余根的贡献比较得到。]

三阶情形即 Tribonacci 序列，其主根 $rho = alpha_3$ 是 $X^3 - X^2 - X - 1$ 的唯一实根，可写成 Cardano 根式，并满足 $9/5 < 11/6 < rho$。它是三次 Pisot 数，两个共轭根的模为 $1/sqrt(rho)$。因此三阶递推的任意实解 $u_n$ 都满足 $abs(u_n - c rho^n) <= C rho^(-n/2)$，其中系数 $c$ 由初值显式给出；特别地 $u_n / rho^n -> c$。

#definition[回文表示与最小回文底][设 $b > 1$。正整数 $N$ 称为在底 $b$ 下是回文的，若它的 $b$ 进制数字串正读与反读相同。定义最小回文底 $b(N)$ 为使 $N$ 回文的最小底，并约定 $b(0) = 0$。]

任何 $N >= 3$ 在底 $N-1$ 下都是回文，其数字串为 $(1,1)$，故 $b(N) <= N-1$。偶数长度的回文数被 $b+1$ 整除，所以素数幂 $p^n$ 若有偶长回文表示，其底只能是 $p^x - 1$。K. Brown 的定理指出，$b(N) = N-1$ 迫使 $N in \{3, 4, 6\}$ 或 $N$ 为素数。若数字串形如 $alpha (binom(k,0), dots, binom(k,k))$，则它自动是回文，其值为 $alpha (1+b)^k$；反之，$2^n$ 的这类表示的底必为 $2^x - 1$。

#theorem[Goormaghtigh 方程与 Nagell–Ljunggren 方程][设 $2 <= y < x$，$m, n >= 3$。若 $sum_(i=0)^(m-1) x^i = sum_(j=0)^(n-1) y^j$，则必有 $m < n$；Goormaghtigh 猜想断言解只有 $(5, 2, 3, 5)$ 与 $(90, 2, 3, 13)$。当 $m = 3$ 且 $n$ 为奇数时，Yuan 定理给出同样的分类；对 $y = 2$ 的情形该分类无条件成立。又设 $x, y >= 2$，$n >= 3$，$q >= 2$，则 $(x^n - 1)/(x-1) = y^q$ 的解恰为 $(3, 11, 5, 2)$、$(7, 20, 4, 2)$ 与 $(18, 7, 3, 3)$。]

#proof[当 $m = 3$ 时，令 $X = 2x+1$ 可把方程化为二次型 $(y-1) X^2 + (3y+1) = 4 y^(2t+1)$，其中 $n = 2t+1$。在相应的二次域中作 Pell 轨道约化，再经 Hensel 下降得到 Lehmer 条件 $abs(U_(2t+1)(y-1, y)) = 1$；写出这些 Lehmer 数的显式多项式并估计其大小，即可排除余下的情形。Nagell–Ljunggren 情形归结为 Bugeaud–Mihăilescu 的分类。]

== Rosenberger 方程的解树与整数在代数整数环中的正存在可定义性

Rosenberger 的广义 Markov 方程 $s^2 + 3t^2 + 2u^2 = 6s t u$ 是经典 Markov 方程的带系数变形，其整数解构成一张曲面。本节先描述其中正互素解的组合结构，再转向丢番图可定义性：借助二次型的局部—整体判别与 Chebyshev–Pell 序列，可以在代数整数环中用无参数的正存在公式刻画整数。

#definition[$R_2$ 的正互素解][
三元组 $(s,t,u) in bb(Z)^3$ 称为方程 $s^2 + 3t^2 + 2u^2 = 6s t u$ 的正互素解，如果 $s,t,u > 0$，且 $s$ 与 $t$ 互素。
]

在任何正互素解中 $s$ 与 $t$ 都是奇数，而 $(1,1,1)$ 与 $(5,1,1)$ 都是解。方程关于每个变量都是二次的，因此带有三个 Vieta 对合
$ phi_1(s,t,u) = (6t u - s, t, u), quad phi_2(s,t,u) = (s, 2s u - t, u), quad phi_3(s,t,u) = (s, t, 3s t - u), $
它们保持解集与正互素条件不变。取线性高度 $h(s,t,u) = s + t + u$。变换 $phi_1$ 严格降低高度当且仅当 $3t^2 + 2u^2 < s^2$，另两个变换的下降条件由变量轮换给出；除 $(1,1,1)$ 外的每个解恰好满足其中一个下降条件。

#theorem[$R_2$ 解树][
以正互素解为顶点、以三个 Vieta 对合所连的相异三元组为边所成的图是一棵树：根 $(1,1,1)$ 的度为 $2$，其余顶点的度均为 $3$。
]

#proof[
每个非根顶点恰有一个高度更小的邻点，故沿高度下降的边不会成环；同时高度严格下降的步数有限，任意顶点都可下降到根，从而图连通。由度的计算即得所述结论。
]

可定义性部分的基础是任意数域上的二次型局部—整体原理。

#lemma[数域上的 Hasse–Minkowski 判别][
设 $K$ 为数域。三元、四元以及五元正则对角二次型若在 $K$ 的每个有限位与实位处均各向同性，则它在 $K$ 上各向同性。
]

#proof[
反复对秩作归纳：把四元与五元情形约化为两个二元型的和，再用二次型的 Hasse 范数定理与局部—整体约化步骤。
]

上述判别给出两个丢番图构件。其一，若 $a,b in K^times$ 的 Hilbert 符号恰在两个相异有限位处取 $-1$、在其余各处取 $+1$，则非零元 $c$ 能否表为 $a y_1^2 + b y_2^2 - a b y_3^2$ 完全由 $c$ 的局部符号条件决定；特别地，对任意两个相异有限位都可取非零代数整数 $a,b$ 使这一判别生效。其二，设 $w$ 为 $K$ 的实位，则存在非零的 $b in cal(O)_K$，它在 $w$ 处为正、在其余实位处为负，使得对 $x in K$ 有
$ sigma_w(x) > 0 arrow.l.r.double (x != 0) and (exists y_1,y_2,y_3,y_4 in K, x = y_1^2 + b y_2^2 + y_3^2 + y_4^2). $

在至多有一个复位置时，还需要逼近实位的单位。给定交换环中的 $a$，Chebyshev–Pell 序列 $(X_k(a),Y_k(a))$ 由 $X_0 = 1$、$Y_0 = 0$ 及
$ X_(k+1) = a X_k + (a^2 - 1) Y_k, quad Y_(k+1) = X_k + a Y_k $
归纳定义，使 $(a + sqrt(a^2 - 1))^k = X_k + Y_k sqrt(a^2 - 1)$。把它取在 $a$ 为基本单位的迹时，即得 Denef 的基本单位引理，用来把实位上的大小关系转写为环语言中的存在公式。

对无穷位 $w_0$（要求其余无穷位全为实位），把上述构件合并成一个统一的正存在谓词，其量词长度由显式阈值 $2^(10[K:bb(Q)] + 10)$ 控制；该谓词同时适用于全实域与恰有一个复位置的数域。

#theorem[整数在代数整数环中的正存在可定义性][
设 $K$ 为至多有一个复位置的数域，则子环 $bb(Z) subset cal(O)_K$ 在环语言中无参数正存在可定义。
]

#proof[
对 $[K:bb(Q)]$ 分三种情形：$K = bb(Q)$ 时 $bb(Z) = cal(O)_K$；虚二次域的情形由上述二次型判别直接构造；其余情形把 Chebyshev–Pell 序列、基本单位引理与实位正性的秩五二次型拼成统一谓词。
]

整数系数多元多项式的零点集在任何交换环中都无参数正存在可定义，非零代数整数之集亦然，因此可定义性可以在环的扩张间传递。

#corollary[向 $S$-整数的转移][
设 $K$ 为数域，$S$ 为 $K$ 的有限个有限位之集。若 $bb(Z)$ 在 $cal(O)_K$ 中无参数正存在可定义，则它在 $S$-整数环中同样无参数正存在可定义。
]

== 丢番图逼近：连分数、无理数度量与定量子空间定理

记 $norm(x) = op("min")_(n in bb(Z)) abs(x - n)$ 为实数到最近整数的距离。

#definition[无理数型与无理数度量函数][
对 $alpha in bb(R)$ 令
$ T(alpha) = lr(\{ delta in bb(R) | op("liminf")_(q -> infinity) q^delta norm(q alpha) = 0 \}) $。
若 $alpha$ 无理、$T(alpha)$ 有上界且 $op("sup") T(alpha) = t$，则称 $alpha$ 为型 $t$ 的无理数。又定义
$ psi_alpha (x) = op("min")_(1 <= q <= floor(x)) norm(q alpha) quad (x >= 1) $，
并在 $x < 1$ 时令其为零。
]

集合 $T(alpha)$ 非空且向下封闭，型若存在则唯一且不小于 $1$，并且型 $t$ 等价于无理数指数 $mu(alpha) = t + 1$。由 Roth 定理，每个代数无理数都是型 $1$，Lebesgue 几乎处处的实数也是型 $1$。度量函数满足 Dirichlet 界 $psi_alpha (x) <= 1/x$；若 $alpha$ 无理且 $q_n <= x < q_(n+1)$，则 $psi_alpha (x) = norm(q_n alpha)$，相邻平台之比为 $psi_alpha (q_(n-1)) / psi_alpha (q_n) = a_(n+1)$。Kan–Moshchevitin 不等式给出 $q_(n+1)(alpha) <= q_s(beta)$ 时 $psi_beta (q_(s-1)(beta)) < psi_alpha (q_(n-1)(alpha))$。连分数尾等价是等价关系；与黄金分割比、$sqrt(2)$ 尾等价的数分别落在 $bb(Q)(sqrt(5))$、$bb(Q)(sqrt(2))$ 中，二者彼此不尾等价。

无限正则连分数的 continuant 分子与分母 $p_n, q_n$ 满足二阶递推以及 Euler–Cassini 恒等式 $p_n q_(n+1) - p_(n+1) q_n = (-1)^(n+1)$，$q_n$ 严格递增并以 Fibonacci 数为下界。

#theorem[连分数实现、坏逼近数与 Hurwitz 界][
设 $a_0 in bb(Z)$，$a_k >= 1$。无限正则连分数 $[a_0; a_1, a_2, dots]$ 收敛到无理数 $xi$，其部分商为 $a_(k+1)$，第 $n$ 个收敛分数的分母为 $q_n$，且
$ mu(xi) = 2 + op("limsup")_(k -> infinity) frac(op("log") a_k, op("log") q_k) $。
特别地，$xi$ 坏逼近当且仅当其部分商有界，当且仅当 Markov–Lagrange 常数 $c(xi) = op("liminf")_(m -> infinity) (m+1) norm((m+1) xi)$ 为正；对一切实数 $xi$ 有 $c(xi) <= 1/sqrt(5)$，黄金分割比取等号。
]
#proof[Gauss 移位递推 $xi = a_0 + xi'^(-1)$ 依次读出整数部分与部分商，$q_n -> infinity$ 给出收敛，Euler–Cassini 恒等式给出无理性。收敛分数误差的双侧界 $frac(1, (a_(n+1) + 2) q_n^2) < abs(xi - p_n / q_n) <= frac(1, a_(n+1) q_n^2)$ 把三种刻画互相翻译，并给出指数公式。]

对任意常数 $C > sqrt(5)$，只有有限多个有理数 $r/s$ 满足 $abs(phi - r/s) < 1/(C s^2)$。

在有效计算方面，Dujella–Pethő 约化断言：若 $abs(u gamma - v + theta) < A B^(-w)$，$u <= M$，且 $epsilon := norm(q theta) - M norm(q gamma) > 0$，则
$ w < frac(op("log")(A q / epsilon), op("log") B) $；
取 $q$ 为 $gamma$ 的收敛分母即得实用版本，其逆否形式给出无解判据。Legendre 型下界把有限段连分数前缀转化为分母有界的有理逼近的显式下界，前缀可由有理区间上的递归检验器认证并在线性时间内算出 continuant 分母。

#theorem[Baker–Wüstholz 对数线性型下界][
设 $K$ 为次数 $d = [K : bb(Q)]$ 的数域，$sigma : K arrow.r bb(C)$ 为复嵌入，$alpha_1, dots, alpha_n in K^times$，$b_1, dots, b_n in bb(Z)$，并设 $Lambda = sum_(i=1)^n b_i op("log") sigma(alpha_i) != 0$，其中对数取主值。记 $h'(alpha) = op("max")(h(alpha), norm(op("log") sigma(alpha)) / d, 1/d)$ 与 $B = op("max")(e, op("max")_i abs(b_i))$，则
$ norm(Lambda) >= B^(- C(n, d) product_(i=1)^n h'(alpha_i)) $，
其中 $C(n, d) = 18 (n+1)! n^(n+1) (32 d)^(n+2) op("log")(2 n d)$。
]
#proof[应用降次数的对数线性型下界，再把常数整理成只依赖 $n$ 与 $d$ 的形式。]

该下界另有乘法形式与实嵌入形式，常数在扩张数域时单调不减。作为推论，数域单位方程 $alpha x + beta y = 1$ 只有有限多解，且解的指数有显式界。假设不可削弱：$b != 0$ 与 $alpha_i != 1$ 不足以保证 $Lambda != 0$。

#theorem[Cassels 非齐次转移原理][
设 $iota, kappa$ 为非空有限指标集，$A = (a_(i j))$ 为实矩阵，$0 < C < 1$，$X > 1$。若每个满足 $abs(x_j) < X$ 的非零整向量 $x in bb(Z)^kappa$ 都有某个 $i in iota$ 使 $C <= norm(sum_j a_(i j) x_j)$，则 Cassels 整数参数 $h = floor((X^abs(kappa) C^abs(iota))^(-1))$ 满足 $h >= 1$，并且对每个目标向量 $alpha in bb(R)^iota$ 都存在整数向量，使各线性型与 $alpha$ 相应坐标的距离同时由 $X, C$ 与 $A$ 控制。
]
#proof[核心是紧环面上的 Macbeath 和集定理 $op("min")(1, op("vol") K + op("vol") L) <= op("vol")(K + L)$ 及其迭代形式 $op("min")(1, h op("vol") K) <= op("vol")(h K)$；自然投影在单射可测集上保体积，最近整数距离与单位圆周上的商范数等距且次可加。齐次假设经 Dirichlet 型论证给出 $X^abs(kappa) C^abs(iota) <= 1$。]

零矩阵的例子说明齐次下界假设不可省略。

#theorem[管状邻域的截口与面积][
设 $f$ 在紧区间 $I = [a, b]$ 上连续，$eta >= 0$。图像的上确界范数 $eta$-管状邻域是图像与闭方块 $[-eta, eta]^2$ 的 Minkowski 和；横坐标 $s$ 处的竖直截口是闭区间，其长度等于 $f$ 在窗口 $I inter [s - eta, s + eta]$ 上的振幅加 $2 eta$，而面积等于截口长度在 $[a - eta, b + eta]$ 上的积分。
]
#proof[紧性保证距离剖面取到下确界，截口由连续函数在连通窗口上的像的最小值与最大值给出，面积公式即 Tonelli 定理。]

由此得到小尺度面积估计：指数 $beta in (0, 1)$ 的强一致振荡函数满足面积 $op("Theta")(eta^beta)$，$K$-Lipschitz 函数满足 $op("Theta")(eta)$。相应的振荡原理猜想断言：对紧区间上连续的单分形函数，若存在一致振荡指数，则存在 $alpha > 0$，使凡 $delta(Q) >= Q^(-alpha)$ 时，$delta(Q)/Q$-管状邻域内分母不超过 $Q$ 的有理点计数有一致上界。

几何数论的输入包括椭球格点的 Babai 上界与凸体锥切片体积不等式。

#theorem[Evertse–Schlickewei–Schmidt 定量定理][
设 $F$ 为特征零的域，$Gamma subset F^times$ 为秩至多 $r$ 的乘法子群，$n >= 2$，$a_1, dots, a_n in F^times$。则方程 $sum_(i=1)^n a_i x_i = 1$ 的非退化解（没有真子集上的部分和为零）$x in Gamma^n$ 的个数不超过 $op("exp")((6n)^(3n)(r+1))$。
]
#proof[先经 Zariski 特殊化归到数域，并按高度分为小、中、大三种情形。扭高度系统的核心工具是数域的 Minkowski 第二定理：$n = 2$ 时把它用于 $2 times 2$ 矩阵的对称幂并令次数趋于无穷，可消去依赖数域的常数而得到 Roy–Thunder 乘积上界，一般 $n$ 再由二维提升归纳。Evertse 的绝对三角化引理用单点向量平衡把扭高度集中到一个无限位上，外幂与 Plücker 对偶间隙约化再把它化为余维一的 Hasse 导数非零性。整系数多重齐次辅助多项式（乘积单纯形上的 Hoeffding 不等式与 Siegel 引理给出系数界）结合线性型 Roth 引理排除了长的稀疏高度立方体。大高度格由至多 $(1 + 32 n^2)^r$ 个各点处行列式为 $plus.minus 1$ 的线性型胞腔覆盖，代数几何方面的输入是整二项式基下的分次 Hilbert–Serre 多项式与有效分次 Bézout 分解。]

== 丢番图逼近的基本定理

线性型逼近的出发点是 Kronecker 的稠密性判别。设 $A$ 为实矩阵，其行指标集 $iota$ 与列指标集 $kappa$ 均有限。

#lemma[线性型 Kronecker 稠密性][ 加法子群 $bb(Z)^iota + A bb(Z)^kappa$ 在 $bb(R)^iota$ 中稠密，当且仅当不存在非零整向量 $r$ 使 $A^top r$ 的每个分量都是整数；等价地，不存在非零有理向量 $r$ 使 $A^top r$ 为有理向量。 ]

此时对任意 $theta in bb(R)^iota$ 与 $epsilon > 0$，都存在 $x in bb(Z)^iota$、$y in bb(Z)^kappa$ 使 $x + A y$ 与 $theta$ 按上确界范数的距离小于 $epsilon$。例如 $bb(Z) + sqrt(2) bb(Z)$ 在 $bb(R)$ 中稠密，而二阶投影矩阵则因存在整关系而不稠密。

#definition[丢番图型][ 设 $rho$ 为实数，$nu$ 为实数。若存在常数 $K > 0$，使对一切整数 $p$ 与非零整数 $q$ 都有 $ K / abs(q)^(2 + nu) <= abs(rho - p / q) $，则称 $rho$ 具有丢番图型 $nu$。$rho$ 的最小型指标定义为所有这类 $nu$ 的下确界。 ]

丢番图型关于 $nu$ 单调。由 Dirichlet 逼近定理，可实现的型必为非负，而型 $0$ 恰为坏逼近数；有理数没有丢番图型。型为 $nu$ 的数其无理性指数不超过 $2 + nu$，因而不是指数大于 $2 + nu$ 的 Liouville 数。对无理数，最小型指标等于无理性指数减去 $2$，故它取 $+infinity$ 当且仅当该数有理或为 Liouville 数。有理仿射变换与非退化有理 Möbius 变换都不改变最小型指标；几乎每个实数的最小型指标为 $0$，$sqrt(2)$ 即是一例。

#theorem[Roth 定理][ 设 $alpha$ 为实代数数，$epsilon > 0$。则满足 $ abs(alpha - p / q) <= q^(-(2 + epsilon)) $ 的互素整数对 $(p, q)$（$q > 0$）只有有限多个。 ]

证明思路是把高度形式的 Roth 定理转写为分母形式：既约分数的高度由其分母控制，故高度形式直接给出所需的有限性。等价地，存在 $c > 0$ 使 $ c q^(-(2 + epsilon)) <= abs(alpha - p / q) $ 对一切 $q > 0$ 成立。指数 $2$ 是最佳的：每个无理数都有无穷多个既约分数满足 $abs(alpha - p / q) < q^(-2)$。代数性也不可去：Liouville 数对任意实指数 $kappa$ 都有无穷多个逼近满足 $abs(x - p / q) <= q^(-kappa)$。二次代数数另有初等下界 $ c / q^2 <= abs(alpha - p / q) $，故其无理性指数恰为 $2$；例如对一切 $q > 0$ 有 $ 1 / ((2 sqrt(2) + 1) q^2) <= abs(sqrt(2) - p / q) $。

#theorem[Schmidt 子空间定理][ 设 $K$ 为数域，$F$ 为 $K$ 的代数扩张，$S$ 为 $K$ 的有限位集，$L_1, dots, L_n$ 为 $F$ 上线性无关的线性型，$n >= 2$。对任意 $epsilon > 0$，满足相应 $S$-进乘积不等式的点 $x in F^n$ 落在有限多个真子空间的并中。 ]

证明沿用 Bombieri–Gubler 的方案：先构造辅助多重齐次多项式，用离散单纯形上的集中不等式控制其指数集；再沿余因子超平面取 Hasse 导数，借助多重齐次 Roth 引理与 Northcott 有限性得到零权情形下超平面的有限性；继而以相继极小值之比的间隙作归纳，并经外幂下降得到参数形式，最后化为数域上的 $S$-进形式。由此可得 Ridout 定理、$S$-单位方程解的有限性以及 Thue–Mahler 方程解的有限性。维数条件 $n >= 2$、$epsilon > 0$、线性无关性与代数性都不可去，Pell 方程的解与 Liouville 数分别给出反例。

#theorem[Matveev 定理][ 设 $L$ 为数域，$sigma : L arrow.r.hook bb(C)$ 为复嵌入，$alpha_1, dots, alpha_n in L$ 非零，$b_1, dots, b_n in bb(Z)$，且 $Lambda = sum_(i=1)^n b_i log sigma(alpha_i) != 0$。记 $chi$ 为各 $log sigma(alpha_i)$ 在 $bb(R)$ 上生成的代数之维数，$D$ 为 $L$ 在 $sigma$ 下的既约次数，$A_i >= max(1, abs(log sigma(alpha_i)))$，$B >= max_i abs(b_i)$。则 $ log abs(Lambda) > - chi^(-1) (exp(1) n / 2)^chi 30^(n + 3) n^(3.5) D^2 log(exp(1) D) log(exp(1) B) product_(i=1)^n A_i $。 ]

实正底数时 $chi = 1$，此即 Bugeaud–Mignotte–Siksek 的形式；三个对数的情形另有更精细的常数。代数性假设不可去，单位圆上的一对超越数给出反例。

#theorem[Laurent–Mignotte–Nesterenko 定理][ 设 $E subset.eq bb(R)$ 为 $bb(Q)$ 的有限次扩张，$gamma_1, gamma_2 in E$ 为正且乘法无关，$b_1, b_2 in bb(Z)$ 不全为零。则 $log abs(b_1 log gamma_1 + b_2 log gamma_2)$ 有仅依赖于 $[E : bb(Q)]$ 与 $gamma_1, gamma_2$ 的高度的显式下界。 ]

证明用二元插值行列式：在提升三角形指数集 $cal(I)(M, q, c_0)$ 上取多项式，在加权菱形格点集 $Omega_T(a_1, a_2)$ 上作零点估计，再用 Chebyshev 基下的 Schwarz 界与乘积公式导出矛盾；系数之一为零的边界情形由 Liouville 高度不等式给出。把所得下界与上界 $abs(Lambda) <= C rho^(-x)$ 结合，即得 $x$ 的显式上界。

在特征零的域上，秩不超过 $r$ 的乘法子群中，非退化的 $n$ 元线性方程 $a_1 x_1 + dots + a_n x_n = 1$ 的解至多有 $exp((6 n)^(3 n) (r + 1))$ 个；取 $r = 0$ 即得 Mann 关于单位根的定理。

最后，Mahler 按 $w(xi) = limsup_(n -> infinity) w_n(xi) / n$ 把实数分成四类：$w(xi) = 0$ 恰为代数数，超越数满足 $w(xi) >= 1$；$U_1$ 数恰为 Liouville 数，其集合的 Hausdorff 维数与 Lebesgue 测度均为零。几何方面，无理线架恰确定 $2^n$ 个单形锥，每个锥中非零格点的凸包之边界为 Klein 帆；这些帆之并构成多维连分数，每个避开坐标超面的方向恰与它相交于一个正倍数。

== 丢番图逼近：同时逼近、主弧与 p 进线性形式

对实数 $x$，记 $norm(x)_bb(Z) = op("min")_(k in bb(Z)) abs(x - k)$ 为它到最近整数的距离。以下设 $I$ 为有限指标集。

#definition[同时逼近分母][设 $(alpha_i)_(i in I)$ 为一族实数，$(N_i)_(i in I)$ 为一族正整数。若存在正整数 $q$ 与整数族 $(l_i)_(i in I)$，使 $abs(q alpha_i - l_i) < 1/N_i$ 对每个 $i in I$ 成立，则称 $q$ 为 $alpha$ 关于 $N$ 的同时逼近分母。]

#theorem[同时 Dirichlet 逼近定理][对任意有限实数族 $(alpha_i)_(i in I)$ 与任意正整数 $N$，存在同时逼近分母 $q$，使 $1 <= q <= N^abs(I)$ 且 $abs(q alpha_i - l_i) < 1/N$。若各坐标分别给定 $N_i >= 1$，则可取 $q <= product_(i in I) N_i$ 并使 $abs(q alpha_i - l_i) < 1/N_i$；对有限集合族 $S_i subset.eq bb(R)$ 与正整数 $m_i$，同一 $q$ 可同时逼近每个 $S_i$ 中的全部元素，此时 $q <= product_i m_i^abs(S_i)$。]

#proof[把 $k alpha$（$0 <= k <= M$，$M = N^abs(I)$）的小数部分放入单位超立方体中 $M$ 个边长 $1/N$ 的半开小立方体，由鸽笼原理取两点之差；各坐标分别剖分、并对集合中元素作差，即得其余变体。]

圆法中的主弧估计依赖同一条鸽笼原理的加强形式。

#lemma[Vinogradov 自举引理][设 $alpha in bb(R)$，$delta_1, delta_2 > 0$，$L >= 1$。若 $lr(\{1, dots, L\})$ 中至少有 $delta_2 L$ 个整数 $n$ 满足 $norm(alpha n)_bb(Z) <= delta_1$，则存在 $1 <= q <= L$ 与整数 $k$，使 $abs(q alpha - k)$ 由 $delta_1$ 与 $delta_2$ 显式控制。]

#proof[在稠密子集上考察 $norm(alpha n)_bb(Z)$ 的取值，由鸽笼原理取两个充分接近的 $n$ 作差，再对所得的小分母重复这一过程，使满足条件的 $n$ 的密度逐步放大。]

特别地，对 $q >= 1$ 与 $epsilon >= 0$，集合 $lr(\{ theta in lr([0, 1]) | norm(q theta)_bb(Z) <= epsilon \})$ 的 Lebesgue 测度不超过 $2 epsilon$；对 $1 <= q <= Q$ 取并，测度不超过 $2 epsilon Q$。这两条估计在有理数表述与实数表述下各有对应版本。

几何一侧的工具是带权格。给定正权 $h = (h_j)$，加权嵌入 $x |-> (h_j x_j)_j$ 把 $bb(Z)^n$ 的子格 $Lambda$ 送入 $bb(R)^n$，其生成的实线性子空间与余体积分别记为 $op("span")(Lambda)$ 与 $op("covol")(Lambda)$；单位球的体积为 $omega_k = pi^(k/2) / Gamma(k/2 + 1)$。

#theorem[Minkowski 第一定理][设 $L subset.eq bb(R)^m$ 为满秩整格。则 $L$ 中存在非零本原向量 $v$，使 $norm(v) <= sqrt(m) op("covol")(L)^(1/m)$。]

#proof[对 $L$ 的基本平行多面体与中心对称凸体应用 Minkowski 定理，再除去所得向量的坐标公因子以保证本原性。]

Minkowski 第二定理给出短基，Korkine–Zolotarev 投影基则把饱和子格 $Lambda_1 <= Lambda_0$ 的余体积比控制为中间子格余体积的下界。加权 $ell_infinity$ 盒的单位立方切片体积 $V_Lambda$ 满足 Vaaler 下界 $2^r <= V_Lambda$，其中 $r$ 为 $Lambda$ 的秩；Prékopa–Leindler 不等式给出中心切片最大的比值界，球内格点数的上下界与 $t$ 重 Minkowski 和集的包含关系把这些体积估计转为计数估计。

p 进一侧的目标是乘性形式 $product_j alpha_j^(b_j) - 1$ 的赋值上界。设 $v$ 为数域 $K$ 的整数环 $cal(O)_K$ 的高度一素理想，$op("ord")_v$ 为相应的加法赋值。

#theorem[Yu 的 p 进线性形式界][设 $K$ 为次数 $d = [K : bb(Q)]$ 的数域，$v$ 位于有理素数 $p$ 之上，分歧指数为 $e$，剩余次数为 $f$。设 $alpha_1, dots, alpha_n in K^times$，$alpha_j != 1$，$b in bb(Z)^n without lr(\{0\})$，且 $product_(j=1)^n alpha_j^(b_j) != 1$。则
$ op("ord")_v(product_(j=1)^n alpha_j^(b_j) - 1) < C_"Yu"(n, d, e, f, p) log B(b) product_(j=1)^n h'_v(alpha_j), $
其中 $B(b) = op("max")(op("max")_j abs(b_j), 3)$，$h'_v(alpha) = op("max")(h(alpha), f log p / d, 1/d)$，而
$ C_"Yu"(n, d, e, f, p) = 16 (20 (n+1) d)^(2n+4) e p^f log(2 (n+1) d). $]

#proof[用 Siegel 引理在多重指标上构造整系数辅助函数，其单项式由 Feldman 多项式给出；在 $v$ 进完备化上展开指数级数并反复应用 Schwarz 引理作外推。若赋值过大，则辅助函数沿 $cal(G)_a times cal(G)_m^r$ 上的交换导子在多个平移点处高阶消失，由分次环上的重数估计与素理想平移的互异性得到矛盾。]

加法赋值与完备化上的赋值、$v$ 进指数与对数级数的收敛圆盘、形式幂级数的 Taylor 平移与零点 Schwarz 引理、以及对四种数值障碍情形的逐一排除，都是这一论证的组成部分；$e >= (p - 1) op("ord")_v$ 的情形与秩一最优子格情形由初等估计单独处理。

#corollary[Coates–Győry 的有效界][设 $S$ 为有限有理素数集，$s = abs(S)$，$P$ 为 $S$ 中最大的素数，$H = op("max")(log P, 1)$。存在显式常数 $C_0(S) >= 4$ 与
$ Z_"max"(S) = op("exp")(op("max")(4, 3 s log P, 4 C_0(S)^2 / log 2)), $
使得：若正整数 $a, b, c >= 1$ 满足 $a + b = c$、$op("gcd")(a, b, c) = 1$ 且 $a b c$ 的素因子全在 $S$ 中，则 $op("max")(a, b, c) <= Z_"max"(S)$；对 $S$-单位方程 $u + v = 1$ 的有理数解，有 $op("max")(h(u), h(v)) <= log Z_"max"(S)$。]

#proof[把 $a + b = c$ 化为 $S$-单位方程，对 $S$ 中每个素数应用 Yu 的界，再与阿基米德高度合并；常数 $C_0(S)$ 由 $H$、$s$、$P$ 与结构常数显式给出。]

另一方向上，Heath-Brown 关于实二次无理数的光滑有理逼近定理断言：对任意实二次无理数 $alpha$ 与任意 $epsilon > 0$，存在常数 $c, C > 0$，使对每个 $Q >= 1$ 存在分母为 $Q^epsilon$-光滑的有理数 $a/q$，其分母大小与逼近误差均由 $c$、$C$ 与 $Q$ 显式控制。取 $alpha = sqrt(2)$ 的具体实例说明该结论非空。

== 迭代导数、单位球体积比与二次丢番图逼近

设 $k$ 为交换环，$R$ 为交换 $k$-代数，$D_1, dots, D_t$ 为 $R$ 上两两交换的 $k$-导数。对多重指标 $alpha = (alpha_1, dots, alpha_t) in bb(N)^t$，记
$D^alpha$ 为依次作用 $D_1^(alpha_1), dots, D_t^(alpha_t)$ 所得的复合，
并约定 $D^0$ 为恒等映射；这是 $R$ 的 $k$-线性自同态。

#definition[多重迭代导数][若 $D_1, dots, D_t$ 两两交换，则 $D^alpha$ 是 $k$-线性映射，且满足多变元 Leibniz 法则：对任意 $x, y in R$，
$ D^alpha (x y) = sum_(beta <= alpha) binom(alpha, beta) D^beta x thin D^(alpha - beta) y $，
其中 $beta <= alpha$ 按分量比较，$binom(alpha, beta) = product_i binom(alpha_i, beta_i)$。]

在局部长度估计中，把上述导数作用在素理想 $p$ 局部化后的模上，可以得到长度下界：反复使用 Leibniz 法则并对局部化模的长度作归纳，可得某一族非零像的长度不小于相应的二项式系数；这一估计是 Kunrui Yu 的加权重数估计中局部长度一环的输入。

#lemma[局部长度下界][设 $p$ 为素理想，$M$ 为局部化后的有限长度模。若 $D^alpha M$ 的像不为零，且各迭代导数在 $M$ 上满足上述 Leibniz 关系，则其长度由 $D^alpha$ 的重数所给出的二项式系数控制；特别地，重数越大，所得长度下界越大。]

#proof[对迭代次数作归纳，将 $D^alpha$ 展开为 Leibniz 和式，再对局部化模的长度逐项比较即可；技术细节只是有限长度模上长度对短正合列的可加性。]

几何方面的输入是欧氏空间中的体积估计。记 $V_m$ 为 $bb(R)^m$ 中单位球的体积，则 $V_m$ 与单位立方体体积之比满足一个只依赖 $m$ 的显式下界，其平方形式以及 $sqrt(2 m \/ 3)$ 型的下界是同一估计的变体；另一方面，阶乘与相邻维数球体积之比满足相应的上界。配合 Hadamard 不等式，这些估计给出坐标切片余体积的控制：若一组向量线性无关，则由它们张成的平行多面体在正交补方向的切片体积不超过各向量欧氏范数之积。

#lemma[体积比与切片余体积][对每个维数 $m$，有 $2^m <= c_m V_m$，其中 $c_m$ 为由体积比给出的显式常数；并且对任意线性无关向量组 $v_1, dots, v_m$，相应坐标切片的余体积不超过 $product_i norm(v_i)$。]

#proof[第一个断言由球与内接、外接立方体的比较并对 $m$ 归纳得到；第二个断言是 Hadamard 不等式在切片上的直接应用。]

现在给出本节的主要结果。记 $norm(x)_(bb(Z)) = min_(k in bb(Z)) abs(x - k)$ 为到最近整数的距离。

#theorem[Zaharescu 的二次丢番图逼近定理][对任意 $epsilon > 0$，存在常数 $C > 0$，使得对一切实数 $xi$ 与一切整数 $N >= 1$，存在 $1 <= n <= N$ 满足
$ norm(n^2 xi)_(bb(Z)) <= C N^(-4\/7 + epsilon) $。
等价地，可以同时取到整数 $k$，使 $abs(n^2 xi - k) <= C N^(-4\/7 + epsilon)$。]

#proof[将 $xi$ 的连分数逼近与 $n^2$ 的分布结合：先由局部长度估计控制有理逼近的重数，再用单位球体积比与坐标切片余体积估计把所得格点计数转为体积下界，最后用抽屉原理选取 $n$。指数 $4\/7$ 来自这两步中重数与体积的平衡。]

当 $epsilon >= 4\/7$ 时，结论可以不用体积估计而直接得到，且常数可取为 $C = 1\/2$；$N = 1$ 的情形同样成立。这给出定理在无条件范围内的一个显式版本。

#corollary[显式情形与有理数特化][若 $epsilon >= 4\/7$，则对一切实数 $xi$ 与 $N >= 1$ 有 $min_(1 <= n <= N) norm(n^2 xi)_(bb(Z)) <= 1\/2$。又对任意 $epsilon > 0$ 存在 $C > 0$，使对一切整数 $p$ 与 $q >= 2$，存在 $n >= 1$ 满足 $n^2 < q$ 且
$ norm(n^2 p \/ q)_(bb(Z)) <= C q^(-2\/7 + epsilon) $。]

指数 $4\/7$ 不能再改进到超过 $1$ 的指数。

#remark[必要条件][若要求对一切实数 $xi$ 与 $N >= 1$ 一致地有 $min_(1 <= n <= N) norm(n^2 xi)_(bb(Z)) <= C N^(-theta)$，则必有 $theta <= 1$；而当 $N = 0$ 时区间 $1 <= n <= N$ 为空，无论常数如何都不存在逼近的见证。]

此外，对固定的 $eta > 0$，集合
$ lr(\{ xi in [0, 1] | exists n, 1 <= n <= N, norm(n^2 xi)_(bb(Z)) <= eta \}) $
的测度有只依赖 $N$ 与 $eta$ 的上界，这是定理证明中体积论证的度量形式。

== 丢番图逼近：最佳逼近、贪心埃及分数与位移向量

记 $norm(x)_bb(Z) = min_(p in bb(Z)) abs(x - p)$ 为实数到整数格点的距离。

#definition[最佳有理逼近][
设 $xi in bb(R)$，$p in bb(Z)$，$q in bb(N)$ 且 $q >= 1$。若对任意满足 $1 <= q' <= q$ 的 $q' in bb(N)$ 与任意 $p' in bb(Z)$，只要 $(p', q') != (p, q)$ 就有
$ abs(xi - p/q) < abs(xi - p'/q') , $
则称 $(p, q)$ 为 $xi$ 的第一类最佳逼近。若 $abs(q xi - p) < abs(q xi - p')$ 对一切 $p' != p$ 成立，并且对一切 $1 <= q' < q$ 与一切 $p' in bb(Z)$ 有 $abs(q xi - p) < abs(q' xi - p')$，则称 $(p, q)$ 为第二类最佳逼近。若对一切 $1 <= q' < q$ 有 $norm(q xi)_bb(Z) < norm(q' xi)_bb(Z)$，则称 $q$ 为 $xi$ 的最佳逼近分母。
]

第一类最佳逼近必为既约分数，其分子是 $q xi$ 的最近整数；有理数只有有限多个第一类最佳逼近。第二类最佳逼近同时是第一类最佳逼近；反之，若 $q$ 是最佳逼近分母，且 $q >= 2$ 或 $norm(xi)_bb(Z) < 1/2$，则以 $q xi$ 的最近整数为分子的数对是第二类最佳逼近。两类最佳逼近并不等价：$xi = sqrt(2)/2$ 时，$(1, 2)$ 是第一类最佳逼近，却不是第二类最佳逼近。

#theorem[Lagrange 定律][
设 $xi$ 的正则连分数在第 $k$ 步之前未终止，$(p_k, q_k)$ 为其第 $k$ 个渐近分数。则
$ p_k q_(k+1) - q_k p_(k+1) = (-1)^(k+1) , $
第 $k+1$ 个渐近分数的误差严格小于第 $k$ 个的误差，且对一切 $1 <= q < q_(k+1)$ 有 $abs(q_k xi - p_k) <= norm(q xi)_bb(Z)$。若 $xi$ 无理，则每个渐近分数都是第二类最佳逼近；反之，每个第二类最佳逼近都是渐近分数，$q$ 是最佳逼近分母当且仅当它是某个渐近分数的分母。相邻的两个第二类最佳逼近之间若没有其他最佳逼近分母，则其行列式的绝对值为 $1$。
]
#proof[由三项递推与行列式恒等式，对 $q < q_(k+1)$ 作归纳即得误差的最优性；反向刻画则把第二类最佳逼近与渐近分数的交错性相比较。]

在相邻渐近分数之间，中间分数形如 $(p_i + k p_(i+1))/(q_i + k q_(i+1))$，其中 $0 <= k <= a_(i+2)$，$a_(i+2)$ 为相应的部分商。Fatou–Khinchin–Lang 定理断言：若既约分数 $p/q$ 满足 $abs(xi - p/q) < 1/q^2$，则它或是渐近分数，或是相邻渐近分数的中间分数 $(p_k plus.minus p_(k-1))/(q_k plus.minus q_(k-1))$，或是第零个中间分数 $floor(xi) + 1$；严格不等式不可放宽。

设 $theta in (0, 1]$。贪心步 $G(theta) = floor(1/theta) + 1$ 是满足 $1/x < theta$ 的最小正整数 $x$，并且 $theta <= 1/(G(theta) - 1)$。令 $r_0 = theta$，$a_n = G(r_n)$，$r_(n+1) = r_n - 1/a_n$，于是
$ r_m = theta - sum_(i < m) 1/a_i . $

#theorem[贪心埃及分数展开][
对每个 $theta in (0, 1]$，有 $2 <= a_n$、$1/a_n < r_n <= 1/(a_n - 1)$ 与 $a_(n+1) >= a_n^2 - a_n + 1$，因而 $a_n >= n + 2$，级数 $sum_(n >= 0) 1/a_n$ 收敛且
$ sum_(n >= 0) 1/a_n = theta . $
反之，整数序列 $(c_n)_(n >= 0)$ 是某个 $theta in (0, 1]$ 的贪心分母序列，当且仅当 $c_0 >= 2$ 且对一切 $n$ 有 $c_(n+1) >= c_n^2 - c_n + 1$。
]
#proof[由 $1/a_n < r_n <= 1/(a_n - 1)$ 得 $r_(n+1) < r_n^2$，换算成分母即得二次增长，它保证级数收敛，而余项趋于零。反向则逐步用贪心步恢复每个分母。]

#proposition[最佳埃及下逼近][
设 $0 < p < q$ 且 $p divides q + 1$。则 $p/q$ 的贪心分母满足 $a_0 = (q + 1)/p$ 与 $a_(n+1) = q product_(i <= n) a_i + 1$，并且对每个 $m$，贪心和 $sum_(i < m) 1/a_i$ 是 $p/q$ 的唯一最佳 $m$ 项下逼近，即在一切小于 $p/q$ 的 $m$ 项单位分数和中最大，且任何达到同一和的非降正整数组必与 $(a_0, dots, a_(m-1))$ 相同。
]
#proof[关键是两项情形：若 $a_1(a_1 - 1) + 1 <= a_2$ 且 $1/a_1 + 1/a_2 <= 1/x_1 + 1/x_2 < 1/a_1 + 1/(a_2 - 1)$，则 $a_1 + 1 <= x_1 <= 2 a_1 - 1 <= x_2$；一般情形由此归纳。]

更一般地，若正数序列 $a$ 的每个前缀积都不超过非降正数序列 $x$ 的相应前缀积且 $x != a$，则 $sum_i 1/x_i < sum_i 1/a_i$；此处单调性不可省略。特别地，$theta = 1$ 的贪心分母构成 Sylvester 序列 $2, 3, 7, 43, dots$，它在所有满足上述二次增长条件的序列中逐项最小。

#definition[位移向量与 Dirichlet 谱][
设 $N$ 为 $bb(R)^d$ 上的半范数。对 $u in bb(R)^d$ 令 $"dist"_N (u) = inf_(p in bb(Z)^d) N(u - p)$，并令 $m_N (v, T) = min_(1 <= q <= T) "dist"_N (q v)$。若 $q_0 = 1$，分母 $q_n$ 严格递增，$q_(n+1)$ 是使 $"dist"_N (q v)$ 变小的最小分母，且误差 $N(q_n v - p_n)$ 严格递减，则称 $(q_n, p_n)$ 为 $v$ 的最佳逼近序列。短位移向量为 $alpha_n = q_n^(1/d)(q_n v - p_n)$，以 $q_(n+1)$ 取代 $q_n$ 则得长位移向量 $beta_n$。Dirichlet 谱 $bb(D)_(d, N)$ 是所有无理向量 $v$ 的上极限 $limsup_(n -> infinity) N(beta_n)$ 所成的集合。
]

对定半范数，每个非有理向量都存在最佳逼近序列，其分母唯一，分子最终唯一，并且 $N(alpha_n) < N(beta_n) <= gamma_N$，其中 $gamma_N$ 是使 $T^(1/d) "dist"_N (q v) <= gamma$ 对某个 $1 <= q <= T$ 恒成立的最小常数。渐近常数 $gamma_N^"asymp" = sup_v limsup_(T -> infinity) T^(1/d) m_N (v, T)$ 不超过 $gamma_N$，而谱含于 $[0, gamma_N^"asymp"]$。向量 $v$ 相对于 $N$ 坏逼近，当且仅当 $N(alpha_n)$ 一致地远离零。对 $bb(R)^2$ 上的对角二次半范数 $N(u) = sqrt(a u_1^2 + c u_2^2)$，有 $gamma_N^"asymp" <= (4 a c/3)^(1/4)$；取 $(a, c) = (1/100, 1)$ 时 $gamma_N^"asymp" < gamma_N$，说明两个常数确有区别。

最后考虑 $m$ 个实仿射形式在 $n$ 个整数变量中的逼近。设 $A in [0, 1)^(m times n)$，$gamma in [0, 1)^m$，$q in bb(Z)^n$，令 $norm(q) = max_j abs(q_j)$，$chevron.l y chevron.r = max_i norm(y_i)_bb(Z)$。记 $W_(m,n)^gamma (psi)$ 为使 $chevron.l A q - gamma chevron.r < psi(norm(q))$ 对无穷多个 $q$ 成立的矩阵 $A$ 的集合，记 $D_(m,n)^gamma (psi)$ 为使下述条件成立的 $A$ 的集合：对充分大的 $T$ 存在 $q$ 满足 $1 <= norm(q)^n <= T$ 且 $chevron.l A q - gamma chevron.r < psi(T)$。令
$ "Sing"_(m,n)^gamma (kappa) = inter.big_(epsilon > 0) D_(m,n)^gamma (epsilon T^(-kappa)) , $
并称 $union.big_(kappa > 1) "Sing"_(m,n)^0 (kappa)$ 为甚奇异矩阵集。对固定的 $A$，以 $W_(m,n,A)(psi)$ 记相应的移位纤维，并令 $V_(m,n)(psi)$ 为使 $mu_m (W_(m,n,A)(psi)) = 1$ 的矩阵集；发散速率类 $cal(D)_(m,n)$ 由非负非增的 $psi$ 组成，并要求 $sum_(q >= 1) q^(n-1) psi(q)^m$ 发散。

#theorem[非齐次逼近的测度与维数][
设 $m, n >= 1$，$gamma in [0, 1)^m$。
- 若 $sum_(q >= 1) q^(n-1) psi(q)^m < infinity$，则 $mu_(m n)(W_(m,n)^gamma (psi)) = 0$；特别地，$mu_(m n)("Sing"_(m,n)^gamma (1)) = 0$。
- 若 $m n > 1$，则齐次 $1$-奇异矩阵集与甚奇异矩阵集的 Hausdorff 维数相等，并由变分原理给出；此外有 $"dim"_H "Sing"_(m,1)^gamma (n kappa) + m(n - 1) <= "dim"_H "Sing"_(m,n)^gamma (kappa)$。
- Kurzweil 反定理：$inter.big_(psi in cal(D)_(m,n)) V_(m,n)(psi) subset op("Bad")^0 (m, n)$。
- 对无理数 $alpha$ 与 $tau > 0$，双侧均匀非齐次旋转集的 Hausdorff 维数不超过 $(1/tau + 1)/(w(alpha) + 1)$，其中 $w(alpha)$ 为同时逼近指数；若 $w(alpha) > 1$ 且 $0 < tau < 1/w(alpha)$，则单侧集合的 Hausdorff 维数为 $1$。
]
#proof[收敛情形用切片体积估计与 Borel–Cantelli 引理；维数结论来自多列块填充与变分原理；Kurzweil 的构造则对非坏逼近的 $A$ 逐步选取稀疏的分母，使覆盖纤维的测度为零。]

基例与尖锐性如下：$"Sing"_(1,1)^0 (1) = [0, 1) inter bb(Q)$，维数为零；几乎每个列向量属于 $"Sing"_(m,1)^gamma (0)$；对任意 $c > 1$，齐次 Dirichlet 性质 $D_(m,n)^0 (c T^(-1))$ 覆盖整个单位立方体。均匀旋转方面，$cal(U)_0 [alpha] = [0, 1)$，而有理参数给出 $cal(U)_tau [0] = {0}$，说明无理性假设不可去。Fibonacci 割投集建立在 Dirichlet 环 $bb(Z)[tau] = bb(Z) + tau bb(Z)$ 上，其中 $tau^2 = tau + 1$；典范嵌入把 $tau$ 送到黄金比，并给出准加法 $x tack.r y = phi^2 x - phi y$。

== 度量丢番图逼近与稀疏算子序列的避免集

设 $iota$ 为有限指标集，记 $n$ 为其元素个数，$psi : bb(N) -> bb(R)$。第 $q$ 层的共振加厚格点集定义为
$ cal(A)_iota(psi, q) = lr(\{ theta in bb(R)^iota : exists p in bb(Z)^iota, forall i in iota, abs(q theta_i - p_i) <= psi(q) \}) , $
同时 $psi$-可逼近集为其上极限 $cal(W)_iota(psi) = op("limsup")_(q -> infinity) cal(A)_iota(psi, q)$。向量 $theta$ 的同时丢番图指数 $omega(theta)$，是使 $theta$ 属于幂律速率 $psi(q) = q^{-tau}$ 所对应可逼近集的那些 $tau$ 的上确界。

#definition[稀疏序列与避免集][设 $E$ 与 $F$ 为实赋范空间。称有界线性算子序列 $(M_k)_(k >= 0)$，$M_k : E -> F$，为稀疏的，若 $norm(M_0) > 0$ 且存在 $r > 1$ 使 $r norm(M_k) <= norm(M_(k+1))$ 对一切 $k$ 成立；此时 $norm(M_k) >= r^k norm(M_0)$，因而范数严格递增且趋于无穷。给定子集序列 $Z_k subset F$，定义避免集
$ tilde(E)(M, Z) = lr(\{ x in E : op("inf")_(k >= 0) op("dist")(M_k x, Z_k) > 0 \}) , $
其中 $op("dist")$ 为点到集合的距离。]

#theorem[稀疏避免定理][设 $(M_k)$ 为从 $bb(R)^n$（$n >= 1$）到实赋范空间 $F$ 的有界线性算子的稀疏序列，$(Z_k)$ 为 $F$ 中一致 $rho$-分离的子集序列，$rho > 0$。则 $tilde(E)(M, Z)$ 非空，即存在 $x$ 与 $delta > 0$ 使 $op("dist")(M_k x, Z_k) >= delta$ 对一切 $k$ 成立。实矩阵序列的情形是它的特例。]

#proof[在坐标立方体上估计 $M_k$ 的坏集：沿达到算子范数的方向取一维仿射直线，伸缩比 $R$ 把落在目标集 $rho$-邻域内的参数测度压到与 $rho / R$ 成比例的常数以下，再用 Fubini 定理提升到立方体。逐层嵌套这些立方体可得坏集测度严格小于立方体体积，故其补集非空。]

两个假设都不可省：取 $M_k x = 2^k x_0$ 而 $Z_k = { m / (k+1) : m in bb(Z) }$，分离性随 $k$ 退化，结论不成立；取 $M_k = 0$ 而 $Z_k = bb(Z)$，则避免集为空。

#theorem[收敛的 Khintchine–Groshev 定理][若 $psi(q) >= 0$（$q >= 1$）且 $sum_(q=1)^infinity psi(q)^n < infinity$，则 $cal(W)_iota(psi)$ 的 Lebesgue 测度为零。]

#proof[第 $q$ 层共振集在单位立方体中的测度由 $psi(q)^n$ 的常数倍控制，级数收敛时由 Borel–Cantelli 引理即得。]

对幂律速率 $psi(q) = q^{-tau}$，这一结论与 Dirichlet 定理合起来给出二分：$tau <= 1/n$ 时每个向量都可逼近，$tau > 1/n$ 时可逼近集测度为零。特别地，对几乎处处的 $theta in bb(R)^iota$ 有 $omega(theta) = 1/n$。对线性形式，几乎处处的 $theta$ 与 $1$ 不满足任何非平凡整数线性关系，且齐次线性形式丢番图指数几乎处处等于 $n$。非齐次情形中，收敛的 Khintchine–Groshev 定理无需单调性：$sum_(q >= 1) q^(n-1) psi(q)^m < infinity$ 蕴含相应可逼近集测度为零；非平行整数向量对应的目标集两两独立，可逼近集在正整数伸缩下测度不变。

#theorem[Jarník–Besicovitch 维数上界][设 $tau > 1/n$。则对每个 $s > (n+1)/(tau+1)$，速率 $q^{-tau}$ 对应的同时可逼近集的 $s$ 维 Hausdorff 测度为零，从而其 Hausdorff 维数不超过 $(n+1)/(tau+1)$；同时丢番图指数为无穷的向量构成的集合维数为零。]

#proof[用第 $q$ 层共振集作覆盖，其直径与个数分别由 $q^{-(tau+1)}$ 与 $q^n$ 控制，$s$ 维 Hausdorff 测度的上界级数在 $s > (n+1)/(tau+1)$ 时收敛。]

一维时维数可以算准：$cal(J)(beta)$ 为满足 $abs(x - p/q) <= q^{-(2+beta)}$ 的既约分数 $p/q$ 有无穷多个的 $x$ 构成的集合，其 Hausdorff 维数恰为 $2/(2+beta)$，临界维数处的 Hausdorff 测度为无穷。只允许奇数分母所得的集合 $cal(J)_"odd"(beta)$ 维数不变，因为相邻收敛分母互素且不可能同时为偶数，故每个无理数有无穷多个奇分母收敛。Liouville 数构成的集合维数为零。

Kaufman 的测度如下构造。取块半长 $ell >= 2$，字母表由长度为 $2 ell$、数字取自 $lr(\{1, dots, 4 ell\})$ 且首末数字为 $2$ 的连分数数字块组成；块 $b$ 的权重取 $q_(2 ell)(b)^{-2}$，其中 $q_(2 ell)(b)$ 是相应连分数的分母。配分函数有统一正下界 $1/162$，故可在块路径空间上取乘积概率测度，再经连分数求值推前到实轴，得到支撑在 $[0,1]$ 中坏可逼近数的紧子集上的概率测度 $mu_ell$。

#theorem[Kaufman 测度的 Frostman 界][对每个 $rho' in (0,1)$，存在 $ell >= 2$，使每个有限块词 $u$ 的柱集概率不超过 $q(u)^{-2 rho'}$，其中 $q(u)$ 为 $u$ 的连分数分母；此时存在常数 $C_ell > 0$，使 $mu_ell([a, b]) <= C_ell (b - a)^(rho')$ 对一切 $a <= b$ 成立。]

#proof[在分母首次达到尺度 $R$ 的无前缀停止割上作自相似的积分分解；Möbius 柱参数化给出柱集像的直径由 $q(u)^{-2}$ 控制，对停止割求和即得区间界。]

最后考虑互素限制。互素共振集为 $cal(A)^op("cop")(psi, q) = lr(\{ x : exists a in bb(Z), op("gcd")(a, q) = 1, abs(q x - a) <= psi(q) \})$，其上极限记作 $cal(W)^op("cop")(psi)$。当 $0 <= psi(q) <= 1/2$ 时，第 $q$ 层集合在 $[0,1)$ 上的测度恰为 $2 phi(q) psi(q)/q$。

#theorem[Duffin–Schaeffer 二分律][设 $psi(q) >= 0$（$q >= 1$）。若 $sum_(q=1)^infinity phi(q) psi(q)/q < infinity$，则 $cal(W)^op("cop")(psi) inter [0, 1)$ 的 Lebesgue 测度为零；若该级数发散，则其测度为 $1$。]

#proof[收敛方向由第 $q$ 层测度的精确公式与 Borel–Cantelli 引理得到。发散方向用最大公约数图的迭代：在以 $phi(q) psi(q)/q$ 为顶点权的二部图上极大化障碍质量泛函，得到不可再改进的子图；对图外的素数 $p$，顶点质量集中在单一 $p$-进赋值上，否则单素数分裂的 $ell^{3/5}$ 耦合与二进块压缩可严格改进边质量。尾部素数倒数得分与 Mertens 筛界控制偏离集中赋值的顶点质量；结合中国剩余定理计数、基本引理筛给出的 Pollington–Vaughan 重叠上界与单分母的 Paley–Zygmund 下界，得到重叠层级上边质量的指数衰减，二阶矩方法遂给出满测度。]

作为对照，1941 年的经典发散定理在附加的部分和比较条件下成立，而去掉 $phi(q)/q$ 权重的相应陈述有反例。以素数倍数为分母的逼近集在指数 $2$ 处有满测度，经质量转移可得指数 $mu > 2$ 时的 Hausdorff 维数下界 $2/mu$。

== $theta$-展开、唯一基展开、数墙与射影 Hilbert 函数

设 $theta>0$。广义 Gauss 映射 $T_theta$ 在 $(0,theta]$ 上由 $T_theta(x)=1/x-theta floor(1/(theta x))$ 给出，在其外取 $0$；它保持 $[0,theta]$ 不变。对 $x in (0,theta]$，第 $n$ 个 $theta$-数字为 $d_n(x)=floor(1/(theta T_theta^(n-1) x))$，迭代落入 $0$ 后展开即终止。本节主要关心 $theta^2=1/m$（$m$ 为正整数）的情形：此时 $[0,theta]$ 中各点的数字至少为 $m$。

给定从 $1$ 开始编号的数字序列 $a$，令 $P_0=0$、$P_1=1$、$P_(n+2)=a_(n+2) theta P_(n+1)+P_n$，并以同一递推定义 $Q_n$。$n$ 阶柱集 $C_n(a)=lr(\{ x in [0,theta] | d_i(x)=a_i, 1<=i<=n \})$ 由 Möbius 映射 $psi_n(y)=frac(P_n+y P_(n-1), Q_n+y Q_(n-1))$ 的像描述，后者满足移位 $psi_(n+1)(y)=psi_n((a_(n+1) theta+y)^(-1))$。

#lemma[连续分式恒等式与柱集长度][
设 $theta>0$，$a_1,dots,a_n>=1$。则
$ P_n Q_(n-1)-P_(n-1)Q_n=(-1)^(n+1), quad Q_n>0. $
若 $theta^2=1/m$ 且 $a_i>=m$，则 $Q_(n-1)<=theta Q_n$ 且 $Q_n>=(m+1)^((n-1)/2)$；此时 $C_n(a)$ 的直径与 $Q_n^(-2)$ 同阶，删去第 $k$ 个数字后所得的 $Q_(n-1)$ 与原来的 $Q_n$ 之比夹在 $(a_k+m)theta/2$ 与 $(a_k+m)theta$ 之间。
]
#proof[行列式恒等式来自对步矩阵乘积取行列式；指数下界由相邻界迭代得到，柱集长度则由 $psi_n$ 的精确距离公式给出。]

编码 $w |-> lim_(n->infinity) psi_n(theta;w;0)$ 的值属于所有柱集且数字恰为 $w$，而 $[0,theta]$ 中每个非终止展开的点都由自身的数字序列这样重构。$[0,theta]$ 上密度为 $frac(1,log(1+theta^2)) frac(theta,1+theta x)$ 的概率测度 $gamma_theta$ 是 $T_theta$ 的不变测度；当 $theta^2=1/m$ 时，线性伸缩把 $m$-连分数的 Gauss 映射及其不变测度送到 $T_theta$ 与 $gamma_theta$，故该系统强混合。

#theorem[Jarník 型 Hausdorff 维数界][
设 $0<theta<1$，$theta^2=1/m$，$M>2m+1$，并令
$ X_M=lr(\{ x in [0,theta] | forall n>=1, m<=d_n(x)<=M \}). $
则
$ 1-frac(2(m+1),(M+1)log(m+1)) <= dim_H X_M <= 1-frac(m,(M+2)log(2M(M+1)/m)). $
特别地，$[0,theta]$ 中数字有界且都至少为 $m$ 的无理数全体的 Hausdorff 维数为 $1$。
]
#proof[上界由柱集直径的 $Q_n^(-2)$ 上界与 $Q_n$ 的指数下界经覆盖计数得到；下界用删去一个数字的敏感度界控制质量，构造 Cantor 子集。]

现在转向非整数基展开。固定字母表 $lr(\{0,1,dots,M\})$，对 $q>1$ 令 $pi_q(d)=sum_(n>=0) d_n q^(-(n+1))$；当 $1<q<=M+1$ 时它是到 $[0,M/(q-1)]$ 的满射。恰有一个 $q$-展开的实数构成唯一展开集 $U_(M,q)$；若 $1$ 恰有一个 $q$-展开，则称 $q$ 为唯一基，记 $q in cal(U)(M)$。贪心展开 $beta(q)$ 与修正的拟贪心展开 $alpha(q)$ 由字典序刻画：$alpha$ 无限，且每当 $alpha_n<M$ 时 $sigma^(n+1)alpha$ 字典序不超过 $alpha$，$beta$ 则要求严格小于。Parry 定理断言 $q |-> alpha(q)$ 是 $[1,M+1]$ 到拟贪心序列的严格递增双射，且 $alpha$ 在 $(1,M+1]$ 上左连续。

对有限字 $c$，以 $c^(+)$ 表示末位加一、$overline(c)$ 表示逐位反射 $d |-> M-d$，定义广义 Thue–Morse 代换 $g(c)=c^(+) overline(c^(+))$ 与极限序列 $Theta(t)=lim_(n->infinity) g^n(t)$。非空字 $t$ 称为可容许块，若 $overline(t^(+))$ 字典序小于 $t^(+)$ 且各真前缀满足相应的移位不等式。Komornik–Loreti 常数 $q'(M)$ 是 $cal(U)(M)$ 中最小的基，其拟贪心展开是某个可容许块的 $Theta(t)$。

#theorem[唯一基集合的闭包与连通分支][
设 $M>=1$。称 $q in (1,M+1]$ 为移位有界的，若 $q=M+1$，或对每个 $n>=1$，$overline(alpha(q))$ 字典序严格小于 $sigma^n alpha(q)$，而后者又严格小于 $alpha(q)$。则 $cal(U)(M)$ 的闭包恰为移位有界基的集合，并且
$ (1,M+1] without overline(cal(U)(M)) = (1,q'(M)) union.big_(t) (q_0(t),q_0^*(t)), $
其中 $t$ 遍历分量块，$q_0(t)$ 是使 $alpha(q)=t^infinity$ 的基，$q_0^*(t)$ 是使 $alpha(q)=Theta(t)$ 的唯一基。闭包没有内点。
]
#proof[由 $alpha$ 的左连续性与字典序刻画，移位有界基的集合是闭的且唯一基在其中稠密；分支端点由 $alpha$ 的严格单调性与 $Theta(t)$ 的移位不等式确定。]

#theorem[Komornik–Loreti 常数以下的零维数][
设 $1<r<M+1$，$1<rho$，$S$ 是基 $r$ 的符号唯一码集的子集。则
$ dim_H pi_rho(S) <= frac(log(M+1),log rho) dim_H pi_(M+1)(S). $
特别地，基 $M+1$ 下 $q'(M)$ 的符号唯一码集的投影的 Hausdorff 维数为 $0$，对每个 $1<r<q'(M)$，唯一展开集 $U_(M,r)$ 的 Hausdorff 维数也为 $0$。
]
#proof[比较界由 $pi_rho$ 与 $pi_(M+1)$ 在码集上的双 Lipschitz 型估计给出；零维数来自广义 Thue–Morse 级联结构，它在逐位反射与有限前缀移位下保持不变。]

数墙是另一类行列式结构。设 $R$ 为交换环，$S:bb(Z) -> R$ 为双向无穷序列；$(m+1)$ 阶 Toeplitz 方阵的 $(i,j)$ 元为 $S(n+j-i)$，数墙的 $(m,n)$ 元 $W(m,n)$ 是它的行列式，其中 $m=-1$ 时取 $1$、$m<=-2$ 时取 $0$。Desnanot–Jacobi 凝聚给出第一框约束
$ W(m,n)W(m-2,n)=W(m-1,n-1)W(m-1,n+1)-W(m-1,n)^2. $

#theorem[方窗定理与内框比][
设 $K$ 为域。一个 $l times l$ 的零方块称为窗，若其内框各元均非零。则含公共格的两个窗必相同，因而不同窗的内部不交；若零方块的边长有界，则充分靠右的每个零元都属于唯一窗。对每个窗，内框的四条边都是等比数列，公比由相邻内框元之比显式给出；对 $k<=l+1$ 有 $D_k=(-1)^(l k) B_k C_k / A_k$，外框各元则由这些公比唯一确定。
]
#proof[在最上方零点处取唯一的首一消去递推，其偏差在左右两侧不恒为零便给出窗的边长；伴随移位律给出内框的等比性，其余等式由同一递推逐格推出。]

沿对角线对齐的半墙就是 Hankel 行列式；Lunnon 判别准则用奇偶相消、菱形恒等式以及内外框关系四条公理刻画这类半墙。

最后考虑射影一侧。设 $K$ 为域，$I$ 是 $K[X_0,dots,X_(M-1)]$ 中的齐次理想，其 Hilbert 函数为 $H_I(t)=dim_K (S/I)_t$。若存在 $m,delta>=1$ 使 $m! H_I(t)/t^m -> delta$，则称 $I$ 的渐近 Hilbert 维数为 $m$、射影度为 $delta$；二者唯一。$bb(P)^(M-1)$ 的维数为 $M-1$、度为 $1$，$e$ 次超曲面的维数为 $M-2$、度为 $e$。

#proposition[Veronese 嵌入下的 Hilbert 函数][
设 $d>=1$，$I$ 为齐次理想。$d$ 次 Veronese 同态把 $K[Y_k]$ 送入 $K[X_0,dots,X_(M-1)]$，并把 $t$ 次齐次多项式满射地送到 $d t$ 次齐次多项式。设 $I^((d))$ 为 $I$ 沿该同态的原像理想，则它是齐次理想，
$ H_(I^((d)))(t)=H_I(d t), $
从而若 $I$ 的渐近维数与度为 $(m,delta)$，则 $I^((d))$ 的渐近维数与度为 $(m,d^m delta)$。拉回理想则保持 Hilbert 函数与素性。
]
#proof[Veronese 同态把 $d t$ 次齐次分量逐块分解为 $t$ 次 Veronese 单项式的多项式，故两个商在 $t$ 次分量上同构；度的缩放由把 $t$ 换成 $d t$ 直接得到。]

射影点的绝对乘性 Weil 高度 $H(p)=H_K(p)^(1/[K:bb(Q)])$ 至少为 $1$，在 $d$ 次 Veronese 嵌入下恰按 $d$ 次幂缩放，并在数域上满足 Northcott 有限性。

== 狄利克雷特征与偏差理论

设 $R$ 为含零的交换幺半群，$N >= 1$。模 $N$ 的 $R$-值狄利克雷特征是乘法幺半群 $bb(Z)/N bb(Z)$ 上的 $R$-值乘法特征，它由群同态 $(bb(Z)/N bb(Z))^times -> R^times$ 唯一确定，并在非可逆元处取零。特征 $chi$ 的导数 $f(chi)$ 是诱导出 $chi$ 的最小正模数；$f(chi) = N$ 时称 $chi$ 为本原的。记 $Q parallel N$ 表示 $Q divides N$ 且 $gcd(Q, N/Q) = 1$。此时中国剩余定理给出乘法同构 $cal(X)(R, N) tilde.eq cal(X)(R, Q) times cal(X)(R, N/Q)$，导数相应地相乘，故 $chi$ 本原当且仅当两个分量都本原；对互素的模 $m, n$ 亦然，并记中国剩余乘积为 $chi_1 chi_2$。

#theorem[本原特征的计数][每个模 $N$ 的特征有唯一的导数 $f(chi) divides N$ 和唯一的本原诱导特征 $chi^*$，于是当 $R$ 为整环时 $sum_(d divides N) psi_(upright("prim"))(R, d) = |cal(X)(R, N)|$。对 $R = bb(C)$ 作默比乌斯反演得 $psi_(upright("prim"))(bb(C), N) = sum_(d divides N) mu(d) phi(N/d)$，它是乘性函数；模 $N$ 上存在本原复特征当且仅当 $N mod 4 != 2$，例如模 $15$ 恰有 $3$ 个。]

拉马努金和 $c_N(a) = sum_(u in (bb(Z)/N bb(Z))^times) e^(2 pi i a u / N)$ 即主特征的平移高斯和。

#proposition[拉马努金和的除数和公式][对任意整数 $a$，记 $m = N / gcd(a, N)$，则 $c_N(a) = sum_(d divides gcd(a, N)) d mu(N / d) = mu(m) frac(phi(N), phi(m)) in bb(Z)$。]

由此得到三角界 $abs(c_N(a)) <= phi(N)$、对互素模的可乘性，以及正交关系 $sum_(d divides N) c_d(a) = N$（若 $N divides a$）或 $0$（否则）。在素数幂模 $p^k$ 下，它按 $p$ 进赋值分为 $phi(p^k)$、$-p^(k-1)$ 与 $0$ 三种取值。

对复特征 $chi$ 与整数 $a$，平移高斯和定义为 $g(chi, e_(N, a)) = sum_(x in bb(Z)/N bb(Z)) chi(x) e^(2 pi i a x / N)$。

#theorem[高斯和的约化][沿 $Q parallel N$，高斯和分解为两个分量高斯和的乘积，并带有交叉的特征值。若 $f(chi) divides.not N / gcd(a, N)$，则 $g(chi, e_(N, a)) = 0$；否则它可约化为导数模上的本原特征的扭曲高斯和。特别地，若 $chi$ 由本原特征 $chi^*$ 诱导，$f = f(chi)$，则 $g(chi) = mu(N / f) chi^*(N / f) g(chi^*)$，故 $g(chi) != 0$ 当且仅当 $N / f$ 无平方因子且与 $f$ 互素，此时 $abs(g(chi)) = sqrt(f)$。]

非主特征指数核 $K(L, N_0, k) = frac(1, phi(L)) sum_(psi != 1) psi(N_0) sum_u overline(psi(u)) e_L(k u)$ 在 $gcd(N_0, L) = 1$ 时等于 $e^(2 pi i k N_0 / L) - c_L(k) / phi(L)$，从而模长不超过 $2$，其余情形为零。复特征是二次的当且仅当 $chi^(-1) = chi$，也当且仅当其值全为实数；本原二次特征恰由基本判别式 $D$ 的克罗内克符号给出，且 $abs(D)$ 等于模数，其整体根数为 $1$。半区间互素和 $S(n) = sum_(1 <= a <= floor(n/2), gcd(a, n) = 1) a$ 在 $4 divides n$ 时满足 $8 S(n) = n phi(n)$，奇数情形带一个素因子乘积的修正项，由此可得 $L(2, chi_D)$ 的伯恩特特征和公式。

#definition[几何偏差][对 $bb(R)^d$ 中的 $N$ 点组 $cal(P)$ 与可测集 $B$，局部偏差为 $Delta(cal(P), B) = A(cal(P), B) - N lambda(B)$，其中 $A(cal(P), B)$ 是落在 $B$ 中的点数，$lambda$ 为勒贝格测度。$L_2$ 星偏差的平方是 $integral_([0,1]^d) Delta(cal(P), B_t)^2 dif t$，其中 $B_t$ 是各坐标从 $0$ 到 $t_i$ 的半开箱；把锚定箱换成一般轴平行箱或周期箱 $I(x, y)$，分别得到极端偏差与周期偏差。$L_infinity$ 偏差则取局部偏差绝对值的上确界。]

沃诺克公式把星偏差的平方表示为点对上的显式核之和，莱夫恒等式表明周期偏差的平方是星偏差平方在全部平移上的平均；$L_infinity$ 星偏差不超过极端偏差，而极端偏差不超过 $2^d$ 倍的星偏差。希克内尔的中心化 $L_2$ 偏差对坐标置换和关于 $1/2$ 的反射不变，并具有闭式核公式。

#theorem[爱尔特希–图兰–科克斯玛不等式][对每个维数 $d$ 存在常数 $C_d$（可取 $(d + 1) 2^d$），使任意 $N$ 点组的星、极端与周期 $L_infinity$ 偏差都被截断指数和 $sum_(h != 0, norm(h)_infinity <= K) abs(sum_(n=1)^N e^(2 pi i h dot x_n)) / product_(i=1)^d max(1, abs(h_i))$ 与一个 $N / K$ 型的项之和所控制。]

#corollary[科克斯玛–赫拉夫卡不等式][若 $f$ 在 $[0,1]^d$ 上的 Hardy–Krause 变差 $V_(upright("HK"))(f)$ 有限，则 $abs(frac(1, N) sum_(n=1)^N f(x_n) - integral_([0,1]^d) f dif x) <= V_(upright("HK"))(f) frac(D_N^*(cal(P)), N)$，且常数不可改进。]

下界方面，罗特用哈尔小波证明任何 $N$ 点组的 $L_2$ 偏差至少为 $c_d sqrt(log N)$；施密特用里斯乘积法得到平面情形 $D_N^*(cal(P)) >= c log N$，陈的结果把这类下界推广到支撑在 $[0,1]^2$ 内的绝对连续概率测度。上界方面，哈尔顿序列满足 $D_N <= C (log N)^d / N$，哈默斯利点集满足 $D_N^* <= C (log N)^(d-1)$；反过来，范阿登内–埃伦费斯特定理断言序列的 $N D_N^*$ 无界。闭箱测度偏差与半开箱的计数偏差在经验测度下相互控制，并且矩形偏差不超过 $2^d$ 倍的星偏差。对任意支撑在 $[0,1]^d$ 内的概率测度，存在 $N$ 点组使其星偏差不超过 $C (log N)^(d - 1/2) / N$，一维时可达 $1 / N$。一维旋转序列 $x_j = j alpha mod 1$ 均匀分布当且仅当 $alpha$ 为无理数，在连分数渐近分母 $q_k$ 处有 $D_(q_k)^* <= 2 / q_k$。

最后考虑 $[-1,1]^d$ 中由 $(2M+1)^d$ 个子立方体中心组成的正方体中心网格，其半空间偏差 $D_(d, M)(theta, t)$ 是落入半空间 $lr(chevron.l theta, x chevron.r) <= t$ 的点数与归一化体积之差。一维时恒有 $abs(D_(1, M)(theta, t)) <= 1/2$；二维时对一切阈值有 $integral_(norm(theta) = 1) abs(D_(2, M)(theta, t)) dif sigma_2(theta) <= 8 (log (2M+1)^2)^2$；但当 $d >= 3$ 时，该网格的球面 $L^1$ 偏差不可能被点数的多对数函数控制，而中心超平面处的积分恰为 $1/2$。

== 除数、合数序列与数值半群计数

本节汇集围绕整除关系的若干结果。称自然数 $m$ 为合数，若 $1 < m$ 且 $m$ 不是素数；整数的合数性作同样定义，并在整数中理解素性。自然数 $m$ 为合数，当且仅当存在 $a, b > 1$ 使 $m = a b$；特别地，若 $1 < d < m$ 且 $d divides m$，或素数 $p < m$ 整除 $m$，则 $m$ 为合数，而每个合数至少为 $4$。若存在 $n_0 >= 1$，使 $a_n$ 对一切 $n >= n_0$ 都是合数，则称序列 $(a_n)$ 最终无素数；这等价于它只取有限多个素数值并且最终严格大于 $1$。对 $t >= 1$ 与 $d >= 1$，序列 $n^t / d$ 最终无素数，当且仅当它只取有限多个素数值；若 $s divides t$，这一性质由 $n^s / d$ 传给 $n^t / d$。

有效的判别来自模幂的周期性。设 $B > 0$；若对一切 $n$ 有 $(n + B)^t equiv n^t (mod d)$，则称 $B$ 是 $(t, d)$ 的模幂周期。每个正模数都是自身的周期，周期性沿模数的因子与周期的正倍数传递；若对 $1 <= j <= t$ 均有 $d divides binom(t, j) B^j$，则 $B$ 是 $(t, d)$ 的周期。

#theorem[剩余类合成性判别][
设 $e >= 2$，$k >= 1$，$d >= 2$，$n >= 2 d$。若存在 $r$ 使 $n^(e k) mod d = r^e$ 且 $r^e < d$，则 $n^(e k) / d$ 是合数。特别地，若 $t >= 2$ 为偶数，则只需 $n^t mod d$ 是完全平方数。
]
#proof[
把余数条件改写为 $d divides n^(e k) - r^e$ 并作差分解，即得商 $n^(e k) / d$ 的一个非平凡因子；条件 $n >= 2 d$ 保证商本身大于 $1$，于是由因子刻画可知它是合数。
]

周期性把检验压缩到有限个剩余类：若 $B$ 是 $(t, d m)$ 的模幂周期，则 $n^t / d$ 模 $m$ 的余数只依赖于 $n mod B$。因此只要对每个剩余类 $r < B$ 验证上述判据，即可断定 $n^t / d$ 最终无素数；配合快速模幂以及完全平方数、完全立方数的判定，整个验证可以有效地完成。

另一条主线是平方自由分解。每个自然数 $n$ 唯一地写成 $n = b(n)^2 a(n)$，其中 $a(n)$ 无平方因子，并约定 $b(0) = 0$、$a(0) = 1$。按 $a(n)$ 对 $lr(\{1, dots, N\})$ 分组，则 $sqrt(n) = b(n) sqrt(a(n))$，而这些倍数族两两不交，其并恰为 $lr(\{sqrt(1), dots, sqrt(N)\})$。

称整数序列 $(C_n)$ 为强整除序列，若对 $n >= 1$ 有 $C_n != 0$，且对 $m, n >= 1$ 有 $op("gcd")(C_m, C_n) = abs(C_(op("gcd")(m, n)))$；此时 $m divides n$ 蕴含 $C_m divides C_n$。对自然数 $q$，以 $rho(q)$ 记使 $q divides C_j$ 成立的最小正指标 $j$，称为出现秩。

#theorem[强整除序列的整除结构][
设 $(C_n)$ 为强整除序列。若 $rho(m) > 0$，则对一切 $j > 0$ 有 $m divides C_j$ 当且仅当 $rho(m) divides j$；若 $d divides m$，则 $rho(d) divides rho(m)$。记 $lr([n])_C! = product_(j=1)^n C_j$，则对 $m <= n$ 有 $lr([m])_C! lr([n - m])_C! divides lr([n])_C!$，故广义二项式系数 $lr([n])_C! / (lr([m])_C! lr([n - m])_C!)$ 是非零整数；更一般地，$product_i lr([m_i])_C! divides lr([sum_i m_i])_C!$。
]

整性可由赋值公式 $v_p(lr([n])_C!) = sum_(k >= 0) floor(n / rho(p^(k+1)))$ 逐素数验证。Fibonacci 序列是典型的强整除序列，其中 $2$ 的出现秩为 $3$。

#theorem[除数函数的显式上界][
记 $op("tau")(x)$ 为自然数 $x$ 的正因数个数。对任意 $epsilon > 0$ 与任意 $x$ 有
$ op("tau")(x) <= lr((frac(2^epsilon, 2^epsilon - 1)))^(floor(2^(1 / epsilon)) + 1) x^epsilon $。
又存在显式阈值 $X_0 = ceil(op("exp")(op("exp")(400)))$，使 $x >= X_0$ 时
$ op("tau")(x) <= op("exp")(frac(4, 5) op("log") x / (op("log") op("log") x)) $，
而对一切 $x >= 3$ 有 $op("tau")(x) <= op("exp")(400 op("log") x / (op("log") op("log") x))$。
]

广义 Fermat 数 $F_n(a) = a^(2^n) + 1$ 满足 $F_(n+1)(a) = (F_n(a) - 1)^2 + 1$，并在 $a > 1$ 时严格递增。其因子具有刚性：每个大于 $2$ 的因子 $d$ 都与 $a$ 互素，且 $a$ 模 $d$ 的乘法阶恰为 $2^(n+1)$。与之相关的 Proth 判别断言：若 $P = k 2^n + 1$，其中 $k$ 为奇数且 $k < 2^n$，并存在 $a$ 使 $a^((P - 1) / 2) equiv -1 (mod P)$，则 $P$ 为素数；反之，当 $P$ 为素数且 Jacobi 符号为 $-1$ 时同一同余成立。条件 $k < 2^n$ 不可省去，因为 $91 = 45 dot 2 + 1$ 满足 $10^45 equiv -1 (mod 91)$，但 $91 = 7 dot 13$。

最后考虑数值半群。设 $S$ 的重数为 $m$，导数为 $c$，属为 $g$。对 $1 <= r < m$，Kunz 坐标 $d_r$ 是使 $(q + 1) m + r in S$ 成立的最小 $q$。它们满足 Selmer 属公式 $sum_(r=1)^(m-1) (d_r + 1) = g$ 以及次可加不等式：$r_1 + r_2 < m$ 时 $d_(r_1 + r_2) <= d_(r_1) + d_(r_2) + 1$，$r_1 + r_2 > m$ 时 $d_(r_1 + r_2 - m) <= d_(r_1) + d_(r_2) + 2$；重数与全部 Kunz 坐标唯一确定 $S$。

#theorem[Zhai 渐近属定理][
记 $N(g)$ 为属 $g$ 的数值半群个数，$phi$ 为黄金比。则
$ lim_(g -> infinity) N(g) / phi^g = frac(phi, sqrt(5)) lr((1 + sum_(M=0)^infinity w_M)) $，
其中 $w_M >= 0$ 是由深度三的有限配置给出的黄金比权重，级数收敛，极限常数为正。
]
#proof[
把 $c <= 3 m$ 的半群按 Frobenius 余数与有限配置作纤维枚举，得到 Fibonacci 数 $F_(g+1)$ 与由权重控制的修正项；权重级数可和，故由控制收敛得到极限。满足 $3 m < c$ 的半群个数至多 $306 (g + 1)^3 (323 / 200)^g = o(phi^g)$，而满足 $5 m < c$ 的至多 $6 (g + 1)^2 (8 / 5)^g$。
]

等差数列的最小公倍数 $L_(a, b, n) = op("lcm")(a, a + b, dots, a + n b)$ 也由整除性控制。Farhi 的 $p$-进引理断言：若 $a, b$ 互素且 $r <= n$，则 $product_(j = n - r)^n (a + j b) divides r! L_(a, b, n)$；由此得到无条件下界 $a (b + 1)^(n - 1) <= L_(a, b, n)$。设 $a, b$ 为互素正整数，并令 $M(b) = frac(1, phi.alt(b)) sum_(i=1, op("gcd")(i, b) = 1)^b frac(1, i)$，其中 $phi.alt$ 为 Euler 函数，则 Bateman–Kalb–Stenger 渐近给出 $lim_(n -> infinity) op("log") L_(a, b, n) / n = b M(b)$。

== 整点、同余数、格 zeta 函数与 Drinfeld 模

设 $R$ 为交换环，$W$ 为系数在 $R$ 中的 Weierstrass 曲线，其方程对 $x$ 为首一三次、对 $y$ 为首一二次。

#theorem[坐标整性与分母][设 $A$ 为交换 $R$-代数，$(x, y)$ 为 $W$ 在 $A$ 中的仿射解，则 $x$ 在 $R$ 上整当且仅当 $y$ 在 $R$ 上整。设 $R$ 为唯一分解整环，$K$ 为其分式域，$q in R$ 为素元，$(x, y)$ 为 $K$-解，则 $q$ 整除 $x$ 的既约分母当且仅当它整除 $y$ 的既约分母，且 $q$ 在两个分母中的重数 $m_x$、$m_y$ 满足 $3 m_x = 2 m_y$。]

#proof[把方程分别看成 $y$ 的首一二次式与 $x$ 的首一三次式，并使用整性的传递性；分母的陈述对每个素元赋值逐一比较即可。]

特别地，对 $bb(Z)$ 上的整模型与有理点 $(x, y)$，有 $op("den")(x)^3 = op("den")(y)^2$，故有唯一的正整数 $d$ 使 $op("den")(x) = d^2$、$op("den")(y) = d^3$。

设 $K$ 为带有 $R$-代数结构的域。相对整点集由两个坐标都落在 $R$ 的像中的非奇异仿射 $K$-点组成；当 $R$ 在 $K$ 中整闭时只需考察 $x$-坐标。整点集在取负与容许变量变换下不变；整点性沿整数倍下降，非整点的任何倍数都不是整点。

#theorem[非整有理挠点][设 $W$ 为 $bb(Z)$ 上的整 Weierstrass 模型，其在 $bb(Q)$ 上为椭圆曲线。则 $W$ 至多有一个非零的非整有理挠点。若这样的点存在，则它是二阶点，两个坐标的既约分母分别为 $4$ 与 $8$，并且 $a_1$ 为奇数；当 $a_1$ 为偶数时所有非零有理挠点都是整点。]

#proof[分母的平方与立方关系把非整挠点限制为二阶点；对其应用倍点公式并追踪分母的素因子，再由二阶点方程读出奇偶性条件。]

例如 $y^2 + x y + y = x^3 + 2 x^2 - 3 x - 1$ 的非整有理挠点只有 $(-1/4, -3/8)$。

正整数 $N$ 称为同余数，若它是三边均为正有理数的直角三角形的面积。同余性在乘以正平方后不变，故 $N$ 为同余数当且仅当其无平方因子部分为同余数。对无平方因子的 $N$，面积为 $N$ 的有理直角三角形的既约边表示与 Euclid 参数对 $(P, Q)$ 一一对应，其中 $P > Q > 0$ 互素且奇偶性相反，并存在 $D > 0$ 使 $P Q (P^2 - Q^2) = N D^2$。

相应的曲线 $E_N : y^2 = x^3 - N^2 x$ 的判别式为 $64 N^6$；在特征不为 $2$ 且 $N != 0$ 的域上它是椭圆曲线，二阶点恰为 $(0, 0)$、$(N, 0)$ 与 $(-N, 0)$。若 $P = (x, y)$ 且 $y != 0$，则 $2 P$ 的横坐标为 $lr(((x^2 + N^2) / (2 y))^2)$。

#theorem[Koblitz 判据][设 $N > 0$。则 $N$ 为同余数，当且仅当 $E_N(bb(Q))$ 含有非二阶的有理点。]

#proof[由三角形 $(alpha, beta, gamma)$ 出发取 $x = N (alpha + gamma) / beta$、$y = 2 N^2 (alpha + gamma) / beta^2$ 得到 $E_N$ 上 $y != 0$ 的点；反之由这样的点用倍点公式的平方恒等式还原三边。]

Fermat 定理断言 $1$ 不是同余数，故完全平方数都不是同余数。Fermat–Viète 倍化保持面积并严格增大斜边的既约分母，故每个同余数是无限多个有理直角三角形的面积。

设 $E$ 为有限维实内积空间，$L$ 为 $E$ 中离散且张成 $E$ 的 $bb(Z)$-子模。平面上的单位余体积格都同构于由一对实数参数化的格，参数遍历 $op("SL")(2, bb(Z))$ 模去反射的半基本域。若径向函数 $rho(r) = O(r^(-d - eta))$，$eta > 0$，则格点能量 $sum_(q in L, q != 0) rho(norm(q))$ 在秩不超过 $d$ 时收敛，并随格的整体缩放连续且严格递减。对可逆实矩阵 $A$、$r in bb(R)^n$ 及 $lambda, t > 0$，平移高斯函数在格 $A bb(Z)^n$ 上的和等于其 Fourier 变换在对偶格上的和，系数为 $(lambda / t)^n / abs(op("det") A)$。

格 theta 函数 $Theta_L(t) = sum_(q in L) exp(- pi norm(q)^2 t)$ 与 Epstein zeta 函数 $zeta_L(s) = sum_(q in L, q != 0) norm(q)^(-s)$ 由 Mellin 变换相联系：当 $s$ 大于 $E$ 的维数时，
$ pi^(-s/2) Gamma(s/2) zeta_L(s) = integral_0^infinity t^(s/2 - 1) (Theta_L(t) - 1) dif t . $
由此得到矩不等式 $zeta_L(beta) <= zeta_L(s)^(beta / s)$，其中 $s <= beta$；对平面单位余体积格，这个比值被只依赖于 $s$、$beta$ 的正常数上下夹住。

#theorem[Lorenz–Hardy 分解][当 $op("Re")(s) > 1$ 时，平方格的 Epstein zeta 函数可分解为
$ sum_((m, n) != (0, 0)) (m^2 + n^2)^(-s) = 4 zeta(s) beta(s) , $
其中 $beta(s)$ 是模 $4$ 的非主特征所对应的 Dirichlet $L$-函数。]

#proof[把 $m^2 + n^2$ 看成高斯整数的范数，按两平方和的除数计数展开级数，再与 $zeta(s) beta(s)$ 的级数卷积比较。]

Crandall–Hermite 导数多项式给出高斯函数、Crandall 函数与不完全 Bessel 函数的高阶偏导数。

设 $F$ 为 $q$ 元有限域，$K$ 为 $F$-代数并给定 $theta in K$。斜多项式环 $K lr([ tau ])$ 的乘法由 $tau x = x^q tau$ 决定，常数项映射 $partial$ 把 $sum_i a_i tau^i$ 送到 $a_0$。

#definition[Anderson $t$-模][维数为 $d$ 的 Anderson $t$-模是一个矩阵 $Phi_t in "Mat"_d(K lr([ tau ]))$，满足常数项条件 $partial Phi_t = theta I_d$；它诱导 $F[X]$ 到 $d$ 阶矩阵环的 $F$-代数同态，其 $tau$-次数是各矩阵元的 $tau$-次数的最大值。]

Drinfeld 模是 $d = 1$ 且 $tau$-次数为正的情形，Carlitz 模由 $C_t = theta + tau$ 给出。态射是满足 $M Phi_t = Psi_t M$ 的矩阵，基变换沿 $F$-代数同态函子地进行。从 $Phi$ 到 $Psi$ 的 $F$-线性双导子由它在 $X$ 处的取值唯一决定，故 $"Der"(Phi, Psi)$ 同构于矩阵空间 $"Mat"_(e times d)(K lr([ tau ]))$；形如 $U Phi_a - Psi_a U$ 的称为内双导子。扩张空间 $"Ext"^1_tau (Phi, Psi)$ 是双导子模内双导子的商；当 $Phi$ 与 $Psi$ 都无幂零时内双导子的常数项为零，由此得到对偶版本 $"Ext"^1_(0, tau)$。

#theorem[特征零的 Mordell–Lang 定理][设 $Omega$ 为特征零的代数闭域，$A$ 为其上的阿贝尔簇，$X$ 为 $A$ 的闭子概形，$Gamma <= A(Omega)$ 为有限秩子群。则 $X(Omega) inter Gamma$ 含于有限多个阿贝尔子簇的陪集 $x_i + B_i$ 之中，其中每个陪集都包含于 $X$。]

#proof[先处理有限生成的除法子群，再对阿贝尔子簇的维数作归纳，并结合 Faltings 的子簇定理。]

把 $X$ 中正维阿贝尔子簇的陪集称为特殊轨迹，则其外的 $X(Omega) inter Gamma$ 有限；取 $Gamma$ 为挠点群即得 Manin–Mumford 定理，数域上 $X(K)$ 在特殊轨迹之外有限。条件不能减弱：一维的几何单曲线 $y^2 + y = x^3 - x$ 有无限多有理点。

== 模一均匀分布与代数点的极限分布

设 $(m_i)_(i >= 0)$ 为满足 $m_i >= 2$ 的整数序列，记 $B_n = product_(i=0)^(n-1) m_i$。对满足 $0 <= d_j < m_j$ 的数字序列，康托尔级数 $sum_(j >= 0) frac(d_j, B_(j+1))$ 收敛且不超过 $1$，取最大数字时其和为 $1$。每个 $alpha in [0, 1]$ 都等于其标准数字的康托尔级数，且当 $alpha < 1$ 时这一展开在 $d_j < m_j - 1$ 无穷多次的展开中唯一。深度 $n$ 的柱区间 $[frac(j, B_n), frac(j+1, B_n))$（$0 <= j < B_n$）划分 $[0, 1)$，其下标与长度 $n$ 的混合进位数字前缀一一对应。

对实数 $theta$ 记 $norm(theta) = op("min")(\{theta\}, 1 - \{theta\})$ 为到最近整数的距离，并令 $e(theta) = exp(2 pi upright(i) theta)$；弦长恒等式 $abs(e(theta) - 1) = 2 sin(pi norm(theta))$ 给出 $abs(e(alpha) - e(beta)) <= 2 pi norm(alpha - beta)$。

#definition[模一均匀分布与良好分布][
设 $s : bb(N) -> bb(R)$。若对任意 $0 <= a < b <= 1$，
$ lim_(N -> infinity) frac(op("card") lr(\{ n | 1 <= n <= N, a <= \{s_n\} < b \}), N) = b - a, $
则称 $s$ 模一均匀分布。若把左端的计数换成平移子列 $n mapsto s_(n+m)$ 的相应比例，并要求其关于 $m$ 的上确界趋于 $0$，则称 $s$ 模一良好分布。
]

均匀分布在自然密度为零的指标集上改变取值、或作渐近模整数扰动（即 $norm(t_n - s_n) -> 0$）时保持不变。在二进块 $\{2^k + 1, dots, 2^k + k\}$ 上取 $0$、其余处取 $n sqrt(2)$ 的序列均匀分布却不良好分布。

#theorem[Weyl 判据与 Petersen 判据][
序列 $s$ 模一均匀分布当且仅当对每个整数 $h >= 1$，
$ lim_(N -> infinity) frac(1, N) sum_(n=1)^N e(h s_n) = 0. $
它模一良好分布当且仅当对每个 $h >= 1$，
$ lim_(N -> infinity) op("sup")_(m >= 0) abs(frac(1, N) sum_(n=1)^N e(h s_(n+m))) = 0. $
]
#proof[以有限个特征函数的线性组合逼近区间的示性函数，再用连续周期函数逼近；一致性部分对平移量取上确界后重复同一逼近.]

判据中的特征函数可换成连续 $1$-周期函数或 $[0, 1]$ 上的 Riemann 可积函数。均匀分布使每个单点的访问频率为 $0$，并使有限个区间的并的访问集具有等于其 Lebesgue 测度的自然密度；这不能推广到仅为有界 Lebesgue 可积的函数。

#theorem[Weyl–Lawton 定理][
设 $P(X) = sum_(l=0)^d alpha_l X^l in bb(R)[X]$。序列 $n mapsto P(n)$ 模一均匀分布（等价地，良好分布）当且仅当存在 $1 <= l <= d$ 使 $alpha_l$ 为无理数。特别地，$n mapsto n alpha + beta$ 良好分布当且仅当 $alpha$ 无理。
]
#proof[由 Weyl 判据与 van der Corput 差分不等式对次数归纳：差分 $P(n + r) - P(n)$ 的次数降低，而无理系数不会在差分中消失.]

二次情形有对一次项与常数项一致的定量版本：$op("sup")_(b, c in bb(R)) abs(frac(1, m) sum_(j=1)^m e(a j^2 + b j + c)) -> 0$ 当且仅当 $a$ 无理。多维情形中，$s : bb(N) -> bb(R)^k$ 模一均匀分布当且仅当对每个非零 $h in bb(Z)^k$ 有 $frac(1, N) sum_(n=1)^N e(chevron.l h, s_n chevron.r) -> 0$；多维 Kronecker–Weyl 定理断言 $n mapsto n theta + eta$ 均匀分布当且仅当 $1, theta_1, dots, theta_k$ 在 $bb(Q)$ 上线性无关，多项式轨道稠密当且仅当每个非平凡整系数组合含次数不低于 $1$ 的无理系数。

以调和权重 $frac(1, n)$ 代替均匀权重得到对数密度，对数均匀分布同样有 Weyl 判据，并等价于对数 Benford 性质。Buck 测度密度则用有限个算术级进的覆盖来定义，模数为 $d$ 的算术级进的密度为 $frac(1, d)$；满足 $d^*(A) + d^*(A^c) = 1$ 的集合是 Buck 可测的，其 Buck 密度等于自然密度，Buck 均匀分布蕴含 Weyl 意义下的均匀分布。
对 $a : bb(N) -> bb(R)$ 与 $s >= 0$，令
$ R_N(s; a) = frac(1, N) op("card") lr(\{ (m, n) | 1 <= m != n <= N, norm(a_n - a_m) <= frac(s, N) \}). $
若对每个 $s >= 0$ 有 $R_N(s; a) -> 2 s$，则称 $a$ 具有泊松型对相关；把 $norm(a_n - a_m)$ 换成 $norm(a_n - a_m - gamma)$ 得到带偏移 $gamma$ 的非齐次版本，它在 $gamma = 0$ 时与齐次版本一致，对 $gamma$ 以 $1$ 为周期且关于 $gamma mapsto -gamma$ 对称。若对几乎处处的 $alpha$，序列 $n mapsto alpha a_n$ 具有泊松型对相关，则称 $a$ 是度量泊松的。

#theorem[光滑检验函数判据与度量方差判据][
对 $g in C_c(bb(R))$ 令 $R_N(g; a) = frac(1, N) sum_(1 <= m != n <= N) sum_(l in bb(Z)) g(N (a_n - a_m + l))$。则 $a$ 具有泊松型对相关当且仅当对每个这样的 $g$ 有 $R_N(g; a) -> integral_(-infinity)^infinity g(u) dif u$。若对每个紧区间 $[a_0, b_0] subset.eq (0, infinity)$ 与每个实值偶光滑紧支函数 $g$，$R_N(g; alpha a) - integral g$ 的 $L^2$ 范数平方被 $C N^(-delta) (log(2 N))^p$（$delta > 0$）控制，则 $a$ 是度量泊松的。
]
#proof[用积分与 $2 s$ 相近的偶光滑函数从上下两侧夹逼 $[-s, s]$ 的示性函数，并沿稠密子列插值；度量部分用二阶矩方法.]

正规数与几何序列相接：若 $x$ 在底 $m$ 下正规，则 $k mapsto m^k x$ 模一均匀分布，反之该序列的均匀分布蕴含 $x$ 的简单正规性。

#theorem[Borel 正规数定理][
对每个整数底 $m > 1$，Lebesgue 几乎处处的实数在底 $m$ 下正规。更强地，若 $bb(R)$ 上的 Borel 概率测度 $mu$ 的 Fourier 变换满足 $norm(hat(mu)(u)) <= C abs(u)^(-sigma)$（$sigma > 0$，$abs(u) >= 1$），则 $mu$-几乎处处的实数是绝对正规的，且对每个整数 $r >= 2$，序列 $n mapsto r^n z$ 模一均匀分布。
]
#proof[对独立的均匀数字序列应用逐点遍历定理，再经贪心数字映射推回到 $[0, 1)$ 上的 Lebesgue 测度；Fourier 衰减情形由二阶矩判据给出.]

度量情形的另一侧面是二阶矩判据：若对每个 $h >= 1$ 有 $sum_(N >= 1) frac(1, N) integral_Omega abs(frac(1, N) sum_(n=1)^N e(h x_n(omega)))^2 dif mu < infinity$，则对 $mu$-几乎处处的 $omega$ 序列 $x(omega)$ 模一均匀分布；由此得到 Koksma 定理，即当 $alpha > 1$ 时 $n mapsto zeta alpha^n$ 对几乎处处的 $zeta$ 均匀分布。Mendès France 谱由使 $n mapsto s_n - n theta$ 不均匀分布的无理数 $theta in (0, 1)$ 组成，总是 Lebesgue 零测集，并在平移与渐近扰动下不变。

#theorem[Bilu 定理][
设 $(xi_n)$ 是 $(bb(C)^times)^iota$ 中的严格序列：每个 $xi_(n,i)$ 是非零代数数，且对每个非零 $a in bb(Z)^iota$，等式 $product_(i in iota) xi_(n,i)^(a_i) = 1$ 只对有限多个 $n$ 成立。若 $xi_n$ 的对数高度趋于 $0$，则对每个连续可观测量 $phi$，
$ lim_(n -> infinity) frac(1, op("card") G_n) sum_(z in G_n) phi(z) = integral_(bb(T)^iota) phi(e(theta)) dif theta, $
其中 $G_n$ 是 $xi_n$ 在 $bb(Q)$ 上的 Galois 轨道，$bb(T) = bb(R) / bb(Z)$，右端是单位多圆周上的 Haar 平均。
]
#proof[一维情形结合 Mahler 高度界、判别式界与 Jensen 圆周势公式，用三角多项式逼近；一般情形经 Laurent 单项式投影归结为一维.]

一维中，次数趋于无穷的非零代数数序列自动严格；幂对 $(alpha_n, alpha_n^(d_n))$ 在 $alpha_n$ 不是单位根且 $d_n -> infinity$ 时亦然。两个假设都是尖锐的；一维定量版本给出误差的显式界。

== 欧拉砖、完美长方体与素数欧拉乘积

#definition[欧拉砖与完美长方体][
设 $a, b, c$ 为正整数。若 $a^2+b^2$、$a^2+c^2$ 与 $b^2+c^2$ 都是整数的平方，则称 $(a, b, c)$ 为欧拉砖；若此外 $a^2+b^2+c^2$ 也是整数的平方，则称其为完美长方体。满足 $gcd(a, b, c) = 1$ 的欧拉砖称为本原的。
]

每个欧拉砖都是某个本原欧拉砖的正整数倍，完美长方体同样可以本原化，因此只需研究本原情形。

#theorem[本原欧拉砖的结构][
本原欧拉砖的三条棱中恰有一条是奇数，另外两条是偶数并且都被 $4$ 整除；任意欧拉砖的前两条棱互不相等。若 $(a, b, c)$ 是欧拉砖，则 $(b c, a c, a b)$ 也是欧拉砖。
]

#proof[奇偶性结论由模 $4$ 的剩余类逐一考察得到；对偶性则由 $a^2 b^2+a^2 c^2 = a^2(b^2+c^2)$ 之类的恒等式直接推出。]

参数族给出大量例子。Saunderson 的构造是：任取正整数勾股数 $(u, v, w)$，则 $(abs(u(4v^2-w^2)), abs(v(4u^2-w^2)), 4u v w)$ 是欧拉砖。Euler 的单参数族则断言，对每个整数 $n>1$，
$ (abs(n^6-15n^4+15n^2-1), abs(6n^5-20n^3+6n), 8n^5-8n) $
也是欧拉砖。完美长方体是否存在至今仍是未解决的问题。

若把整数性逐条考察，长方体可以作精细分类。一个长方体的七条长度是三条棱、三条面对角线与体对角线；若其中恰有六条是整数，则它恰属于下列三类之一：棱与面对角线都是整数而体对角线不是整数的体长方体；棱与体对角线是整数而恰有一条面对角线不是整数的面长方体；三条面对角线与体对角线都是整数而恰有一条棱不是整数的棱长方体。若七条长度全是整数，则三条面对角线与体对角线给出三个整数勾股数。

勾股数的乘法是构造欧拉砖的基本工具。复数 $x+y i$ 的矩阵表示 $mat(delim: "(", x, y; -y, x)$ 是环的单同态，其行列式为 $x^2+y^2$；对乘积与共轭取行列式便得到婆罗摩笈多–斐波那契恒等式
$ (a^2+b^2)(d^2+e^2) = (a e-b d)^2+(a d+b e)^2 $
及其加号变体。本原性在这一乘法下可以精确控制：若 $(a, b, c)$ 与 $(d, e, f)$ 是正本原勾股数且 $gcd(c, f)=1$，则 $(abs(a e-b d), a d+b e, c f)$ 仍是正本原勾股数。计数方面，斜边小于 $K$ 的正本原勾股数（直角边有序）的个数为 $K/pi+o(K)$，而按斜边平方倒数求和的级数收敛，其值介于 $0.0537$ 与 $0.06$ 之间。

#lemma[四次幂障碍][
不存在非零整数 $a, b, c$ 使 $a^4+b^4=c^2$，也不存在非零整数 $x, y, z$ 使 $x^4-y^4=z^2$。特别地，没有勾股数的两条直角边同时是非零平方数。
]

#proof[前两个断言都是费马无穷递降的推论：把平方数分解为两个互素平方数之和，再造出更小的同类分解。]

与此形成对照的是 Fauquembergue 恒等式：只要 $a^2+b^2=c^2$，就有 $(a b)^4+(a c)^4+(b c)^4=(c^4-a^2 b^2)^2$。

以下转向素数的欧拉乘积，未加说明时求和与求积中的 $p$ 均取遍素数。出发点是初等的调和下界：对每个正整数 $N$，
$ sum_(n=1)^N 1/n <= product_(p <= N) (1-1/p)^(-1) $，
因而该乘积随 $N$ 趋于无穷而发散到 $+infinity$。梅滕斯第一定理进一步断言 $sum_(p <= floor(x)) (log p)/p - log x$ 收敛于常数 $E = -gamma - sum_p (log p)/(p(p-1))$，且误差对任意 $A$ 为 $O((log x)^(-A))$；它来自勒让德恒等式，即把 $log(n!)$ 写成 $sum_(p <= n) floor(n/p) log p$ 加上高次素数幂的修正项。

#theorem[梅塞尔–梅滕斯公式][
记 $M_2(x) = sum_(p <= floor(x)) 1/p$。则极限 $B = lim_(x -> infinity) (M_2(x)-log log x)$ 存在，对每个实数 $x>=2$ 有
$ abs(M_2(x)-log log x-B) <= 15/log x $，
并且 $B = gamma + sum_p (log(1-1/p)+1/p)$。
]

#proof[把 $M_2(x)$ 与截断欧拉乘积取对数后的和式相比较，两者之差是素数对数亏损级数，其尾项可用 $sum_(p>x) 1/p^2 <= 4 log 4/(x log x)$ 控制，再结合调和级数的展开即得。]

由此可得区间估计：当 $2<=y<=z$ 时，
$ abs(sum_(y < p <= z) 1/p - log(log z/log y)) <= 30/log y $。

#theorem[梅滕斯乘积定理][
存在常数 $C>0$，使对一切实数 $x>=2$ 有
$ abs(product_(p <= floor(x)) (1-1/p) dot log x - e^(-gamma)) <= C/log x $。
更一般地，对任意实参数 $b>0$，记 $P_b(x) = product_(b < p <= floor(x)) (1-b/p)$，则 $P_b(x)(log x)^b$ 收敛于某个严格为正的常数 $c(b)^b$，误差仍为 $O(1/log x)$；而 $c(1)=e^(-gamma)$。
]

#proof[取对数后把 $log(1-b/p)$ 展开为 $-b/p$ 与可和的亏损项，再用梅塞尔–梅滕斯公式与 $log log x$ 的增长阶即得。]

乘积公式的若干推论同样精确。二次乘积满足 $product_(p <= x)(1-1/p^2) -> 6/pi^2$，误差不超过 $2/x$；由分解 $1+1/p=(1-1/p^2) dot p/(p-1)$ 得
$ product_(p <= x)(1+1/p) tilde (6 e^gamma/pi^2) log x $，
取对数即得欧拉常数的逼近 $log((pi^2/(6 log n)) product_(p < n)(1+1/p)) -> gamma$。在除数一侧，记 $omega(n)$ 为 $n$ 的不同素因子个数，则
$ sum_(n <= N) omega(n) = sum_(p <= N) floor(N/p) = N log log N + B N + O(N/log N) $，
故 $omega$ 的平均阶为 $log log N$。对任意素数集合 $P$，其支撑数集与补集的支撑数集给出正整数的唯一互素分解；沿此分解可得有限截断的欧拉乘积公式，而当 $q |-> norm(G(q) mu(q))$ 可和时，
$ sum_q G(q) mu(q) = product_p (1-G(p)) $
且右端无条件收敛。

#proposition[算术级数中的梅滕斯定理][
设 $a>=1$ 且 $gcd(a, b)=1$，其中 $phi(a)$ 为欧拉函数。记 $M(x; a, b) = sum_(p <= floor(x), p equiv b ("mod" a)) 1/p$，则 $M(x; a, b) - (1/phi(a)) log log x$ 收敛于常数 $M(a, b)$；相应地
$ product_(p <= floor(x), p equiv b ("mod" a)) (1-1/p) dot (log x)^(1/phi(a)) $
收敛于严格为正的常数 $C(a, b)$。
]

== 丰度指数、零点密度与素数的显式分布

设 $n$ 为正整数，$sigma_1(n) = sum_(d divides n) d$ 为除数和函数，并称
$I(n) = sigma_1(n) / n = sum_(d divides n) 1 / d$ 为 $n$ 的丰度指数。由
$(p - 1) sigma_1(p^a) = p^(a+1) - 1$ 得
$I(p^a) = frac(p, p - 1) (1 - p^(-(a+1)))$，于是 $I$ 在互素的整数上相乘，并且乘以大于 $1$ 的整数使它严格增大。记
$H(n) = product_(p divides n) frac(p, p - 1)$，则 $lim_(k -> infinity) I(n^k) = H(n)$；差
$S(n) = H(n) - 2$ 度量素因子在丰度指数中留下的余量。

#definition[本原非亏数][正整数 $n$ 称为本原非亏数，如果 $I(n) >= 2$，且 $n$ 的每个真因子 $d$ 都满足 $I(d) < 2$。]

每个非亏的正整数都被某个本原非亏数整除，最小的奇本原非亏数是 $945 = 3^3 dot 5 dot 7$。下面的引理把 Puchta 关于素因子大小的估计推广到带余量 $alpha$ 的情形。

#lemma[广义 Puchta 引理][设 $n$ 为本原非亏数，$alpha > 0$ 且 $alpha <= S(n)$，则存在素因子 $p divides n$，使 $p^(v_p(n) + 1)$ 严格小于一个只依赖于 $omega(n)$、$alpha$ 与 $n$ 的最大素因子的显式量。]

#proof[把 $I(n)$ 按素数幂分解并与 $H(n)$ 相减；若每个素因子上的截断误差都过小，则 $I(n)$ 将小于 $2 + alpha$，与 $n$ 非亏矛盾。]

$I(n) = 2$ 时称 $n$ 为完全数。Nielsen 的定理断言每个奇完全数至少有 $10$ 个不同素因子。由此，它的根基满足 $100280245065 <= "rad"(n) <= n$；若写成欧拉形式 $n = q^e m^2$，则平方部分 $m$ 至少有 $9$ 个不同素因子，且 $3234846615 <= m$。定理的两个假设都不可去：$28$ 是素因子少于 $10$ 个的完全数，而 $945$ 满足 $I(945) >= 2$ 却只有三个素因子。

解析部分以 Dirichlet 多项式与 zeta 函数的显式估计为基础。记 $d_r$ 为 $r$ 重除数函数，即 $d_0(n) = 1_(n = 1)$，$d_(r+1)(n) = sum_(d divides n) d_r(d)$；它满足 $d_r(a b) <= d_r(a) d_r(b)$ 与 $d_r(n) d_s(n) <= d_(r s)(n)$，而 Dirichlet 卷积的 $k$ 次幂给出相应的 Dirichlet 级数，其连续与离散均方估计都带显式常数。在 $s$ 的实部为正且 $s != 1$ 时，
$zeta(s) = frac(s, s - 1) - s integral_1^infinity lr(\{ t \}) t^(-(s+1)) dif t$，并有带显式余项的三阶 Euler–Maclaurin 公式。完全化的 $xi(s) = s(s - 1) Lambda_0(s) + 1$ 是阶不超过 $1$ 的整函数，具有亏格一的 Hadamard 分解
$xi(s) = op("exp")(a + b s) product_i (1 - s / rho_i) op("exp")(s / rho_i)$，而 $xi' / xi$ 在非平凡零点之外有对称的部分分式展开。

记 $N(T)$ 为虚部介于 $0$ 与 $T$ 之间的非平凡零点个数，$N(sigma, T)$ 为实部不小于 $sigma$、虚部绝对值不超过 $T$ 的零点个数，均计重数。Riemann–von Mangoldt 公式
$N(T) = frac(T, 2 pi) op("log") frac(T, 2 pi e) + frac(7, 8) + S(T) + O(1 / T)$
对 $T >= 10$ 有显式的 Backlund 型余项界。零点的贡献经由 Hann 窗光滑化：取
$phi_L(u) = (1 - cos(2 pi u / L)) / L$（$0 <= u <= L$），其 Laplace 变换
$Phi_L(s) = integral_0^L op("exp")(-s u) phi_L(u) dif u$ 是整函数并在竖直方向快速衰减。把
$x^s (- zeta' / zeta(s)) Phi_L(s) / s$ 沿矩形移到实部为 $-1/2$ 的直线上，并估计 $s = 1$、$s = 0$ 与各非平凡零点处的留数，即得光滑化的显式公式。

#theorem[零点密度估计][存在绝对常数 $C, B > 0$，使对 $T >= 3$ 与 $1/2 <= sigma <= 1$ 有
$N(sigma, T) <= C T^(frac(12, 5)(1 - sigma)) (op("log") T)^B$；又存在绝对常数 $C' > 0$，使
$N(sigma, T) <= C' T^(frac(3(1 - sigma), 2 - sigma)) (op("log") T)^7$。]

#proof[把零点按二进 Dirichlet 多项式的大值分组：一类由带权均方估计与 Halász–Montgomery 对偶控制，另一类由四次矩估计与零点分离得到。]

#theorem[素数定理与显式界][存在常数 $c, C > 0$，使对一切 $x >= 2$ 有
$abs(psi(x) - x) <= C x op("exp")(-c sqrt(op("log") x))$，且
$abs(sum_(p <= x) (1 - p / x) op("log") p - x / 2)$ 满足同一形式的界；无条件地，对 $x >= 750000$ 有
$theta.alt(x) >= x (1 - frac(1, 2 op("log") x))$，而光滑显式公式给出 $psi(x) / x$ 的显式上界。]

#proof[显式公式中的零点部分由零点密度估计与零点求和的 Abel 分部控制，$s = 1$ 处的留数给出主项。]

#corollary[短区间素数渐近][对每个 $theta in (7/12, 1]$ 与 $epsilon > 0$，存在 $X_0 >= 2$，使当 $x >= X_0$ 且 $x^theta <= y <= x$ 时，
$abs(theta.alt(x + y) - theta.alt(x) - y) <= epsilon y$。特别地，每个充分大的区间 $(x, x + x^theta]$ 中都有素数。]

#remark[定点验证][有限范围的结论由纯整数的定点计算核验：在尺度 $10^9$ 下，对数、指数、正弦与余弦以及 Riemann–Siegel 相位都有带误差界的求值器；借助三阶与十阶 Euler–Maclaurin 公式和四阶有理近似函数方程，可以判定 Hardy $Z$ 函数在 $13.5 <= t <= 2003$ 内的符号，并验证 Backlund 上边线上 zeta 的实部下界。]

== 奇完全数的显式素因子界

记 $sigma_1(n)$ 为正整数 $n$ 的正因数之和，$omega(n)$ 为其不同素因子的个数，$P^+(n)$ 为其最大素因子。

#definition[丰度指数][称 $I(n) = sigma_1(n) / n$ 为 $n$ 的丰度指数。$I(n) = 2$ 时称 $n$ 为完全数，$I(n) < 2$ 时称 $n$ 为亏数，$I(n) > 2$ 时称 $n$ 为过剩数。]

丰度指数把盈亏性化为一个不等式：$n$ 完全当且仅当 $I(n) = 2$，亏当且仅当 $sigma_1(n) < 2 n$。完全数的每个真因数皆亏；反之，若 $n$ 的因数 $d$ 满足 $I(d) >= 2$，则必有 $d = n$，故过剩数不整除完全数。又若奇数 $n$ 有至少 $k$ 个不同素因子，则前 $k$ 个奇素数之积不超过 $op("rad")(n)$，从而不超过 $n$。

#theorem[Euler 分解与 Servais 不等式][奇完全数 $n$ 可写成 $n = q^e m^2$，其中 $q$ 为素数，$m$ 为奇数，$op("gcd")(q,m) = 1$，$q equiv 1 mod 4$，$e equiv 1 mod 4$。若 $I(n) >= 2$，则 $n$ 的最小素因子不超过 $omega(n)$。]

#proof[奇完全数满足 $sigma_1(n) equiv 2 mod 4$，比较模 $4$ 的余数可知恰有一个素因子以奇数次幂出现，由此得到所述分解；同一论证适用于所有满足 $sigma_1(n) equiv 2 mod 4$ 的奇数。Servais 不等式则由 $I(n) <= product_(p | n) p / (p - 1)$ 与素数的递增性推出。]

最小的奇过剩数是 $945 = 3^3 dot 5 dot 7$，其丰度指数为 $128 / 63$；一般地，满足 $I(n) >= 2$ 的奇数必不小于 $945$。分解中的素数 $q$ 称为 $n$ 的 Euler 特殊素数；若 $n = q^e m^2$ 完全，则 $sigma_1(m^2) < 2 m^2$，且 $v_q(sigma_1(m^2)) = e$。

#theorem[Robin 界与第 n 个素数的上界][对一切 $n >= 3$，有 $omega(n) <= 138402 / 100000 dot op("log") n / op("log") op("log") n$；对一切 $n >= 6$，有 $p_(n-1) <= n (op("log") n + op("log") op("log") n)$。]

#proof[Robin 界由关于素数幂因子分解的四段初等估计得到，不使用零点自由区域或 zeta 函数的估计；第 $n$ 个素数的上界则把 $theta(x)$ 的显式下界经 Abel 求和换成 $pi(x)$ 的下界，有限区间再用可核验的素数证书处理。]

两个界可以合并：若 $omega(b) >= 6$，则 $omega(b) < op("log") b$，且 $p_(omega(b)-1) <= 157681 / 100000 dot op("log") b$。阈值是尖锐的：$n = 5$ 时素数上界失效，$n = 2$ 时 Robin 不等式的右端为负。反向的界同样有显式形式：对一切实数 $x >= 59$，有 $x / op("log") x dot (1 + 1 / (2 op("log") x)) <= pi(floor(x))$，而对一切 $n$ 有 $(n + 1) op("log")(n + 1) <= p_n$。由后一界还可估计素数平方倒数尾和 $M(q) = sum_(p >= q) 1 / p^2$ 与欧拉乘积尾 $E(q) = product_(p >= q) p^2 / (p^2 - 1)$：当 $q >= 3$ 为素数时，$op("log") E(q) <= M(q) + 4 / q^3 < (1 / (q op("log") q)) (1 + 2 op("log") op("log") q / op("log") q)$。

#theorem[Nielsen 界及其推论][若奇完全数 $n = q^e m^2$ 满足 $omega(n) >= 10$，则 $omega(m) >= 9$，$n >= 100280245065$，$m >= 3234846615$。]

#proof[前 $9$ 个素数之积已超过 $3234846615$，而 $q$ 与 $m$ 互素，故 $omega(m) >= 9$；对 $n$ 的估计同理并计入 $q$ 的贡献。]

当 $e = 5$ 时，$m$ 的素因子中还存在至少 $4$ 个，其素数幂的因数和不被 $q$ 整除。分解还带来若干整除限制：若完全数 $n$ 中素数 $p$ 的指数为 $2$，则 $p^2 + p + 1$ 的每个奇因数都整除 $n$；若 $p$ 以奇数次幂出现，则 $p + 1 divides 2 n$，且 $n$ 的最小素因子不超过 $(p + 1) / 2$。作为经典排除，$105 = 3 dot 5 dot 7$ 不整除任何奇完全数。

#theorem[最大与次大素因子][奇完全数 $n$ 的每个素因子 $r$ 满足 $r^3 < 3 n$。若 $p_k$、$p_(k-1)$ 分别为 $n$ 的最大与次大素因子，则 $(p_k p_(k-1))^4 < 4 n^2$，且 $p_(k-1)^5 < 2 n$。]

#proof[关键步骤是在 $e = 1$ 的情形证明 $q^2 < 3 m^2$，再利用形如 $q divides r^2 + r + 1$ 的整除关系把估计传到每个素因子；次大素因子的界由最大素因子的界与素数的递增性联合推出。]

对于更一般的原始非亏数，即自身非亏而每个素商皆亏的数，有 $P^+(n)^2 < 2 n$，且指数 $2$ 不能再改进：对任意 $alpha > 2$ 与常数 $C$，存在原始非亏数 $n$ 使 $C n < P^+(n)^alpha$。例如 $9765 = 3^2 dot 5 dot 7 dot 31$ 是奇原始非亏数，而 $2^a p$（$p$ 为 $2^a$ 与 $2^(a+1)$ 之间的素数）给出无穷多例。

上述显式界所用的解析输入同样可以给出带常数的形式。

#proposition[][zeta 函数的每个非平凡零点 $rho$，只要 $|op("Im") rho| >= 20$，就满足 $op("Re") rho < 1 - 1 / ((97 / 10) op("log") |op("Im") rho|)$。]

此外，Hardy 函数在临界线上的 1519 次变号与辐角原理给出的上界相结合，可以验证直到高度 $2002.5$ 为止黎曼假设成立。由此可得对任意 $A$ 的估计 $abs(psi(x) - x) <= C x / (op("log") x)^A$、极限 $theta(x) / x -> 1$，以及短区间 $(x, x + y]$（$x^(7/12) < y <= x$）上的渐近式 $pi(x + y) - pi(x) tilde.eq y / op("log") x$。

最后记 $H(n) = product_(p | n) p / (p - 1)$ 为 $n$ 的素因子处的欧拉乘积，$T(n) = sum_(p | n) 1 / p$。Suryanarayana 的比值引理给出奇完全数 $H(n) < 2.165439$；同时每个非亏数满足 $1 / 2 < T(n)$，而奇完全数满足 $T(n) < op("log") 2$，数值上不超过 $0.693148$。

== 黎曼 zeta 函数的显式零点自由区域与零点验证

设 $zeta(s)$ 为黎曼 zeta 函数，$xi(s)$ 为它的整完备化函数。本节的零点均指 $xi$ 的零点，也就是 $zeta$ 的非平凡零点。先交代所需的指数和与解析工具，再给出显式零点自由区域，最后叙述由数值证书支撑的零点验证及其算术推论。

#definition[Vinogradov 平均值][对正整数 $s, k, X$，记 $J_(s,k)(X)$ 为数组 $x, y in lr(\{0, dots, X-1\})^s$ 的个数，使得对每个 $1 <= j <= k$ 都有
$ sum_(i=1)^s x_i^j = sum_(i=1)^s y_i^j $]

借助离散 Fourier 正交性与 $p$-进 Vandermonde 提升，可以初等地证明：固定 $s, k$ 后，$J_(s,k)(X)$ 被 $X$ 的一个只依赖于 $s, k$ 的幂所控制，这就是 Linnik–Karatsuba–Vinogradov 平均值定理。它在指数和估计中的用场如下。

#lemma[指数和的三段估计][设 $N < M <= 2 N$，并记 $S(N, M; t) = sum_(N < n <= M) n^(-i t)$。当 $t <= N$ 时有 Kusmin–Landau 界；当 $t^(3/5) <= N <= t$ 时有 Weyl 差分与 Kusmin–Landau 界；当 $exp((log t)^(4/5)) <= N <= t^(3/5)$ 时有离散网格上的 Vinogradov 界。]

这些界与以下解析基础配合使用：zeta 函数与 Gamma 函数的定量 Euler–Maclaurin 延拓公式、Stirling 公式在竖直带内的上下界、zeta 函数在竖直带内的多项式增长，以及虚轴上的凸性界。另一个工具是 $xi$ 的有限 Blaschke 分解：$xi$ 的零点全部落在 $0 < op("Re") rho < 1$ 内，且 $xi(1/2) != 0$；在任意给定的圆盘上，$xi$ 的对数导数可写成有限个 Blaschke 因子的对数导数与一个在该圆盘上全纯的函数之和。零点检测则用截断 Möbius mollifier
$ M_(X_0)(s) = sum_(1 <= m <= X_0) mu(m) m^(-s) $
把 $Y^w Gamma(w) zeta(w+rho) M_(X_0)(w+rho)$ 的 Mellin 反演从 $op("Re") w = 2$ 移到 $op("Re") w = 1/2 - op("Re") rho$，对每个满足 $7/12 < op("Re") rho < 1$ 的零点给出二者择一的检测判据。

#definition[零点计数函数][对 $T > 0$，记 $N^+(T)$ 为满足 $0 < op("Im") rho <= T$ 的零点个数，$N(T)$ 为满足 $abs(op("Im") rho) <= T$ 的零点个数，重数均计入。零点集在每个有界高度内有限，故二者良定义；把 $rho$ 变为 $overline(rho)$ 的共轭对应是零点集上的对合，由它得到 $N(T) = 2 N^+(T)$。为了在后续估计中使用，还给出 $N^+(T)$ 的一个只含整数运算的显式上界。]

#theorem[显式零点自由区域][设 $rho = beta + i gamma$ 为非平凡零点，且 $abs(gamma) >= 2000$。则
$ 1 - beta >= frac(1, 7.46 log abs(gamma) - 10) $]

#proof[记 $L(s) = frac(zeta'(s), zeta(s))$，在 $s = rho$ 附近展开导数增强的对数导数 $- op("Re") L(s) + delta op("Re") L'(s)$，代入 mollifier 检测判据与上述指数和界，再对 $delta$ 与截断长度作显式优化，即得所述常数。]

数值方面，Hardy 函数 $Z(t)$ 由 $Z(t) = e^(i theta(t)) zeta(1/2 + i t)$ 定义，为实值函数，其零点恰为临界线上的零点。$Z(t)$ 的符号由显式平滑近似函数方程计算：该方程由平滑 Mellin 表示、有理核的 Mellin 反演与显式 Stirling 界得到，对 $6 <= A <= 16$ 与 $30 A <= t$ 成立，其相位也可换成初等的 $theta(t)$。经核检验的符号表配合连续性与介值定理，给出下面的验证结果。

#theorem[临界线零点的验证][Hardy 函数在开区间 $(27/2, 1158889/1000)$ 与 $(1158889/1000, 4005/2)$ 内分别有 779 个与 740 个互异零点；另有十六个分块证书在 $13 <= t <= 9019$ 上给出共 8985 个互异零点。正虚部不超过 671 的零点恰有 393 个，并且虚部绝对值不超过 671 的非平凡零点全部位于临界线上。]

#proof[符号表给出零点个数的下界，Backlund 的顶线界与 Riemann–von Mangoldt 零点计数公式给出上界，二者在所述高度内吻合，临界线外的零点因此被排除。]

最后，零点信息反过来给出素数分布的显式下界。窗口化 Perron 公式以紧支撑的 Hann 核代替围道移位，无条件地给出 $psi(x)$ 的显式下界；再把零点按二进区间分组求和，并使用显式零点自由区域以及高度 $4005/2$ 以下的已验证零点界，即得

#corollary[Chebyshev 函数的渐近下界][若 $log x >= 2000$，则
$ theta(x) >= x lr((1 - frac(19, 20 log x))) $]

== 黎曼 zeta 函数的显式界与零点计数

记 $xi(s) = s (s - 1) Lambda_0(s) + 1$ 为 zeta 函数的整函数完成，$gamma$ 为 Euler 常数，$L(s)$ 为 zeta 函数的对数导数。$xi$ 的零点恰好是 zeta 函数的非平凡零点。

#definition[相位函数与零点计数][
Riemann–Siegel 相位函数定义为 $theta(T) = "Im" log Gamma(1/4 + i T / 2) - (T / 2) log pi$。对 $sigma, T in bb(R)$，令 $N(sigma, T)$ 为矩形 $[sigma, 1] times [-T, T]$ 内 zeta 函数零点的总重数，令 $N(T)$ 为满足 $0 < "Im" rho <= T$ 的非平凡零点 $rho$ 的总重数。Hardy 函数定义为 $Z(t) = "Re"(e^(i theta(t)) zeta(1/2 + i t))$；它在 $(0, infinity)$ 上连续，且 $Z(t) = 0$ 当且仅当 $xi(1/2 + i t) = 0$。
]

#theorem[任意阶 Euler–Maclaurin 展开][
设 $"Re" s > 0$，$s != 1$，$r, N in bb(N)$，$N >= 1$。则
$ zeta(s) = sum_(n=1)^(N-1) n^(-s) + frac(N^(1-s), s - 1) + frac(1, 2) N^(-s) + sum_(k=1)^r frac(B_(2 k), (2 k)!) (s)_(2 k - 1) N^(-s-2 k+1) + R_r (s, N) $
其中 $(s)_m = product_(j=0)^(m-1) (s + j)$ 为升阶乘，$B_(2 k)$ 为 Bernoulli 数，余项 $R_r (s, N)$ 有由 Bernoulli 数与 $N^(-"Re" s - 2 r - 1)$ 控制的显式上界。
]
#proof[
把 Euler–Maclaurin 求和公式施于 $sum_(n < N) n^(-s)$，再对余项中的周期 Bernoulli 函数积分；被积函数的高阶导数有显式模长界，由此得到余项估计。
]

取 $r = 0$ 并令 $N -> infinity$，得半平面 $"Re" s > 0$ 上的延拓
$ zeta(s) = frac(1, s - 1) + s integral_1^infinity (1 - lr(\{ t \})) t^(-s-1) dif t $
它给出该半平面上的显式模长界；同一条展开在水平线 $"Im" s = 671$ 上给出导数界 $norm(L(sigma + 671 i)) <= 260$，$1/2 <= sigma <= 1$。结合函数方程可知 $xi$ 是阶不超过 $1$ 的整函数，因而其对数导数有精确的 Hadamard 部分分式展开。在 $s = 1$ 与 $s = 0$ 处求值，得
$ frac(upright("d") xi, upright("d") s) (1) = 1 + frac(gamma, 2) - frac(1, 2) log (4 pi) $，$ L_xi (0) = - (1 + frac(gamma, 2) - frac(1, 2) log (4 pi)) $，
其中 $L_xi$ 为 $xi$ 的对数导数。

#theorem[零点计数的显式界][
对一切 $T >= 10$，
$ abs(N(T) - (theta(T) / pi + 1)) <= 4 log T + 20 $，$ abs(N(T) - (frac(T, 2 pi) log frac(T, 2 pi) - frac(T, 2 pi) + frac(7, 8))) <= 4 log T + 21 $。
]
#proof[
沿 L 形路径应用辐角原理，把 $pi N(T)$ 表示为 $theta(T) + pi$ 与 $zeta(2 + i T)$ 的辐角之和；再用 Backlund 的辐角估计与 Stirling 公式即得两式。
]

#theorem[Vinogradov 型无零点区域][
存在常数 $c > 0$ 与 $0 < alpha < 1$，使得当 $sigma >= 1 - c / (log (abs(t) + 3))^alpha$ 时，$zeta(sigma + i t) != 0$。
]
#proof[
由 Weyl 与 Kusmin–Landau 的指数和估计以及离散格点上的 Vinogradov 估计，结合 Euler–Maclaurin 求和，得到带状区域 $1 - (log abs(t))^(-4/5) <= sigma <= 2$ 内 $zeta$ 的对数上界；再由 Jensen 零点计数与对数导数的局部部分分式展开推出结论。
]

在直线 $"Re" s = -1$ 上 zeta 函数不为零；在竖直带 $-1 <= sigma <= -1/2$ 上有 $norm(L(sigma + i t)) <= C log (abs(t) + 2)$。对每个 $T >= 2$，存在 $T' in [T, T + 1]$ 避开全部零点的纵坐标，使 $norm(L(sigma plus.minus i T')) <= C (log T)^2$ 对一切 $-1 <= sigma <= 3$ 成立。

#theorem[零点的配对倒数和][
对 $xi$ 的全部零点按重数求和，有
$ sum_rho lr(( frac(1, rho) + frac(1, 1 - rho) )) = 2 + gamma - log (4 pi) $，$ sum_rho "Re" frac(1, rho) = 1 + frac(gamma, 2) - frac(1, 2) log (4 pi) > 0 $。
]
#proof[
把 $xi$ 的对数导数的对称 Hadamard 部分分式展开在 $s = 0$ 与 $s = 1$ 处求值；实部的可和性来自零点关于直线 $"Re" s = 1/2$ 的对称性，而对称截断 $abs("Im" rho) <= T$ 的极限给出同一常数。
]

这一常数严格为正，因而立即推出临界带内至少存在一个非平凡零点。关于素数分布，在黎曼猜想成立的条件下有 $abs(psi(x) - x) <= C sqrt(x) (log x)^2$，$x >= 2$；无条件地，由截断 Perron 公式与矩形围道平移可得 $psi$ 及其短区间差 $psi(x_2) - psi(x_1)$ 的截断显式公式和定量误差界。记切比雪夫第一函数为 $theta.alt$，则对 $x >= 750000$ 有 $psi(x) - theta.alt(x) <= 2.2 sqrt(x)$。Ingham 的四次矩给出
$ integral_(-T)^T abs(zeta(1/2 + i t))^4 dif t <= C T (log T)^4 $，$T >= 2$，
它在二进壳层上的局部化形式给出零点的分离化归约与第二类基数界。

在临界线上，引入有理权 Mellin 核 $K_A (w) = frac(pi / A, sin (pi w / A)) e^(- i pi w / 4)$ 与零阶权 $f_A (y) = frac(1, 1 + e^(-A y))$。把 $Lambda(s + w) K_A (w)$ 的积分路径平移并计算留数，得到精确的平滑近似函数方程；$zeta(1/2 + i t)^2$ 另有高斯平滑分解及相应的加权 $L^2$ 界。Stirling 公式的余项核可分解为一阶二次相位与在 $w = 0$ 处消失的误差核，由此得到 $T = 9019$ 时的统一主项误差积分界。

数值部分在纯自然数的定点算术中实现：振幅与三角函数用尺度 $10^8$，角度与对数用尺度 $10^13$，$n^(-s)$ 的定点求值用尺度 $10^9$。阶 $10$ 的定点 Euler–Maclaurin 求值器配合一棵平衡二叉表，表项为 $lr((n, floor(10^9 / sqrt(n)), "round"(10^9 log n)))$；表项与求值结果都由可核验的检查器确认，单项误差界形如 $(51 T + 2700) / 10^9$。符号判定方面，阶 $4$ 的 Euler–Maclaurin 检查器覆盖 $t in [13, 400]$，有理核检查器适用于 $A in lr(\{ 6, 8, 10, 12, 14, 16 \})$、$30 A <= t <= 9019$、$1 <= N <= 128$；只要相位 $theta(t)$ 的近似误差小于 $pi/2 - 5/t$，即可判定 $Z(t) > 0$。

#theorem[有限高度的黎曼猜想][
$ N(9019) = 9000 $。若 $rho$ 为 zeta 函数的零点，且 $0 < "Re" rho$、$abs("Im" rho) <= 9019$，则 $"Re" rho = 1/2$。
]
#proof[
在 $T = 9019$ 的水平线上，检查器在 $[1/2, 2]$ 的 $16$ 个子区间上逐一验证 $"Re" zeta(sigma + 9019 i) > 0$，其可靠性由 Stirling 核界与主项误差积分界保证；再配合 $16$ 组变号证书与上面的显式零点计数界，即得零点总数并排除临界带内的其他零点。
]

== 素数分布的显式界与指数型丢番图方程

设 $p$ 遍历素数。Chebyshev 的两个加权和分别只计素数本身与把素数幂按重数计入，二者之差恰是真正素数幂的贡献。

#definition[Chebyshev 函数与差][
对实数 $x >= 0$，令
$ theta(x) = sum_(p <= x) op("log") p, quad psi(x) = sum_(p^k <= x) op("log") p, quad D(x) = psi(x) - theta(x) $，
并记 $pi(x)$ 为不超过 $x$ 的素数个数。
]

#theorem[Chebyshev 差的精确界][
函数 $D$ 在 $bb(R)$ 上单调不减；$D(x) = 0$ 当且仅当 $x < 4$，$D(x) > 0$ 当且仅当 $x >= 4$。对 $x >= 4$ 有
$ D(x) < frac(sqrt(x) (op("log") x)^2, 2 op("log") 2) $，
而对 $x >= 1$ 相应的非严格不等式成立，并在 $x = 1$ 处取等。
]
#proof[差 $D$ 是素数幂贡献的阶梯和，故单调；$4 = 2^2$ 是最小的真素数幂，给出零点的精确位置。把 $p^k <= x$ 的贡献按 $p <= sqrt(x)$ 分组，并用 $k <= op("log") x \/ op("log") 2$ 估计，即得所述上界。]

差函数还提供一座单调的桥：若 $theta(x) < theta(y)$，则 $pi(op("max")(floor(x), 0)) < pi(op("max")(floor(y), 0))$；特别地，区间 $(x, y]$ 中必有素数。

#theorem[素数分布的显式界][
对一切 $n in bb(N)$ 有 $op("lcm")(1, dots, n) <= 3^n$，从而对 $x >= 0$ 有 $psi(x) <= (op("log") 3) x$ 与 $theta(x) <= (op("log") 3) x$。对 $N >= 55$，
$ frac(N, op("log") N + 2) < pi(N), quad pi(N) + 1 < frac(N, op("log") N - 4) $；
对 $x > 1$ 有 $pi(floor(x)) <= frac(125506, 100000) frac(x, op("log") x)$，对 $n >= 6$ 有 $p_(n-1) <= n (op("log") n + op("log") op("log") n)$。
]
#proof[最小公倍数界由平滑的显式公式推出，两个 Chebyshev 界随之而来；Rosser 的双边界由对 $pi$ 的分段估计得到，第 $n$ 个素数的界则由 $pi$ 的上界反解。]

在短区间方面，对实数 $x >= 8$ 存在素数 $p$ 使 $x < p < frac(3, 2) x$；对 $x >= 33$ 存在素数 $p$ 使 $x < p <= frac(2, sqrt(3)) x$。两个阈值都是精确的：$x = 7$ 与 $x = 32$ 时相应区间内没有素数。取 $x = sqrt(m)$ 即得 $m > 4356$ 时存在素数 $p$ 满足 $3 p^2 <= m < 4 p^2$。Mertens 第一和满足：对 $n >= 2$，
$ sum_(p <= n) frac(op("log") p, p) <= op("log") n $，
其证明用到阶乘的素数赋值公式与 $theta(x) <= (op("log") 4) x$。素数幂的对数亏损常数
$ c = sum_p frac(op("log") p, p (p - 1)) $
收敛且为正，并有 $0.755366 < c < 0.755367$。

#theorem[Pocklington 素性判别][
设 $p >= 2$，$F > 0$ 整除 $p - 1$ 且 $p <= F^2$。若对 $F$ 的每个素因子 $q$ 都存在 $a$，使 $a^(p-1) equiv 1 quad (mod p)$ 且 $op("gcd")(a^((p-1) / q) - 1, p) = 1$，则 $p$ 是素数。
]
#proof[这些条件说明 $a$ 模 $p$ 的阶含有 $F$ 的全部素因子幂，于是 $p$ 的每个素因子都模 $F$ 同余于 $1$；结合 $p <= F^2$ 即可排除 $p$ 为合数。]

该判据可组织成递归证书：叶节点用不超过 $1000$ 的试除验证，内部节点记录 $F$、其素因子幂的见证以及相应的子证书。一个可计算的检查器一旦接受证书，目标数必为素数。例如 $641$ 用 $F = 2^7$ 一步验证，$17449$ 用两层证书分解 $17448 = 2^3 dot 3 dot 727$。条件 $p <= F^2$ 不可省：取 $p = 15$、$F = 2$、$a = 14$ 时其余条件全部成立。

现在转向指数型方程。令 $R_l(X) = frac(X^l - 1, X - 1)$ 为 $X$ 进制重复数。若 $X > 1$、$m > 0$ 且 $X^m + 1 divides X^n + 1$，则 $m divides n$ 且 $n / m$ 为奇数。若奇素数 $p$ 满足 $X equiv 1 quad (mod p)$，则 $v_p(R_l(X)) = v_p(l)$；当 $l$ 为奇素数且 $X not equiv 1 quad (mod l)$ 时，$R_l(X)$ 的每个素因子 $p$ 都满足 $p equiv 1 quad (mod 2 l)$，而 $X equiv 1 quad (mod l)$ 时有 $l parallel R_l(X)$。特别地，若 $l > 1$ 为奇数且 $R_l(X) = p^n$，则 $l$ 必为奇素数且 $p equiv 1 quad (mod 2 l)$。

#theorem[幂和方程的分类][
设 $X > 1$，$Y > 1$。若 $m > 2$ 为奇数而 $n > 1$ 为偶数，则 $R_m(X) = Y^n$ 当且仅当 $(X, Y, m, n) = (3, 11, 5, 2)$。若 $m, n > 1$，则 $X^m = Y^n + 1$ 当且仅当 $(X, Y, m, n) = (3, 2, 2, 3)$。若 $k > 2$，则 $2 z^k = y^2 + 1$ 的自然数解恰为 $(y, z) = (1, 1)$ 与 $(k, y, z) = (4, 239, 13)$。
]
#proof[第一与第三条经由负 Pell 方程 $u^2 + 1 = 2 v^2$ 的递推以及四次 Thue 方程的下降，把解归入有限个候选；偶指数情形的关键输入是 Fermat 的四次阻碍：非零整数 $x, y$ 满足 $abs(x) != abs(y)$ 时，$x^4 + y^4 != 2 z^2$。]

指数 $m$ 的奇性不可省，因为 $R_4(7) = 20^2$。三次与五次情形 $2 z^3 = y^2 + 1$、$2 z^5 = y^2 + 1$ 仅有解 $(1, 1)$。与平方和有关的方程则可借助高斯整数的幂和参数化：若 $x^2 + y^2 = z^m$、$z > 0$、$op("gcd")(x, y) = 1$ 且 $2 divides y$，则存在互素的 $c, d$ 使 $z = c^2 + d^2$，并由 $(c + i d)^m$ 的实部与虚部给出 $x, y$。作为应用，设 $p < q$ 为素数，$n > 3$ 为素数，$x, y, m > 0$，$op("gcd")(x, y) = 1$ 且 $y$ 不是两个相邻平方之和，则 $x^2 + p^(2 m) = 2 y^n$ 的 $n = 5$ 情形可完全解决。与之相关的两个 Cohn 结论是：奇数下标 $n$ 时 $F_n != 10 u^2$，而 $F_n = 2 v^2$ 当且仅当 $n = 3$、$v = 1$。Terai 关于本原毕达哥拉斯三元组的唯一性猜想则断言：对本原三元组 $(a, b, c)$ 且 $2 divides a$，方程 $x^2 + b^y = c^z$ 的正整数解只有 $(a, 2, 2)$。

#remark[两个公开猜想][
Yuan–Han 猜想断言：若 $k > 0$、$op("gcd")(a, b) = 1$ 且 $op("min")(a, b) > 3$，则 $(a k)^x + (b k)^y = ((a + b) k)^z$ 的正整数解只有 $(x, y, z) = (1, 1, 1)$。在 $k > 1$、$a, b > 2$ 的条件下，Sun–Tang 证明每个非平凡解满足 $y < z < x$ 或 $x < z < y$；条件是精确的，因为 $(2 dot 3)^3 + (3 dot 3) = (5 dot 3)^2$。Heath-Brown 猜想则断言存在 $A >= 2$ 与阈值 $L_0$，使得对 $l >= L_0$ 及与 $l$ 互素的 $b$，存在素数 $p equiv b quad (mod l)$ 且 $p < l (op("log") l)^A$；其对每个 $A > 2$ 的加强形式蕴含这一存在形式。
]

== 指数和的 van der Corput 方法与有限域特征和

记 $e(t)=exp(2 pi i t)$。估计指数和的第一步是把相位 $g$ 的各阶导数纳入统一的尺度控制：若 $g$ 在 $[B,B+h]$ 上光滑，且对每个 $j>=1$ 与 $x in [B,B+h]$ 有
$ c_1(j) A B^(1-j) <= abs(g^((j))(x)) <= c_2(j) A B^(1-j), $
其中 $c_1(j),c_2(j)>0$ 只依赖 $j$，则称 $g$ 具有光滑导数尺度。更具体地，若存在 $s>0$ 与符号 $sigma$（$sigma=1$ 或 $sigma=-1$），使每个 $g^((p+1))(x)$ 与
$ sigma (-1)^p (product_(i=0)^p (s+i)) A x^(-s-p-1) $
的相对误差不超过 $epsilon$，则称 $g$ 为 $s$-单项式相位。对数函数与分数幂 $x mapsto c x^theta$（$0<theta<1$）都是其例子，常函数则不是；单项式相位自动具有光滑导数尺度，并且可以只追踪有限阶导数。

#definition[指数对][
称 $(kappa,lambda) in [0,1/2] times [1/2,1]$ 为一个指数对，若对每个 $s>0$，存在 $0<epsilon<1/2$ 与常数 $C>0$，使任何满足 $1<=B$、$1<=h<=B$、$A>0$ 的 $s$-单项式相位 $g$ 都满足
$ abs(sum_(B<n<=B+h) e(g(n))) <= C (A^kappa B^(kappa s+lambda) + A^(-1) B^(1-s)). $
]

平凡对 $(0,1)$ 与 van der Corput 对 $(1/2,1/2)$ 都是指数对，后者的证明用到离散的 Kusmin–Landau 不等式与二阶导数判别法。指数对的威力在于它对两种过程封闭。

#theorem[A 过程与 B 过程][
设 $(kappa,lambda)$ 为指数对。则
$ A(kappa,lambda)=lr((frac(kappa,2 kappa+2), frac(kappa+lambda+1,2 kappa+2))) $
仍是指数对；若更有 $lambda>1/2$ 或 $kappa=1/2$，则
$ B(kappa,lambda)=lr((lambda-1/2, kappa+1/2)) $
也是指数对。
]

#proof[
A 过程是 Weyl 差分：把相位换成 $g(x+r)-g(x)$，它仍满足同类型的单项式条件而导数阶数增加一阶，再对差分参数用 Cauchy–Schwarz 不等式。B 过程先作截断的 Poisson 求和，再作定常相位变换：令 $x(y)$ 由 $g'(x(y))=-y$ 确定并令 $psi(y)=g(x(y))+y x(y)$，则 $psi'(y)=x(y)$ 且 $psi^((p+1))=x^((p))$，对偶相位仍为单项式相位，最后用 Abel 分部求和收尾。
]

由此得到一串显式的指数对：$A(1/2,1/2)=(1/6,2/3)$，$B A^2(1/2,1/2)=(2/7,4/7)$，$B A^2 B A^2(1/2,1/2)=(13/40,11/20)$，$B A B A^2 B A^2(1/2,1/2)=(11/53,33/53)$。Bourgain 的解耦结果给出更强的指数对 $(13/84+epsilon,55/84+epsilon)$，其中 $0<epsilon<=29/84$；两端都是锐的，$epsilon>29/84$ 时第一分量超过 $1/2$，$epsilon<=-13/84$ 时第一分量为负。与之平行，van der Corput 的高阶导数判别法指出：若 $f$ 在 $[N,2N]$ 上 $q+2$ 次可微且 $lambda<=|f^((q+2))|<=alpha lambda$，则指数和被一个只含 $N$、$alpha$、$lambda$ 的三项显式表达式控制，其常数可取为与 $q$ 无关的绝对常数；二次与三次相位分别是 $q=0$ 与 $q=1$ 的特例。

#theorem[Huxley–Nair Padé 逼近][
设 $1<=l<=r$。则存在整系数多项式
$ P_(r,l)(X)=sum_(j=0)^(l-1) binom(r-l+j,j) binom(2l-2-j,l-1-j) X^j, $
$ Q_(r,l)(X)=sum_(m=0)^(l-1) (-1)^m binom(r+l-1,m) binom(2l-2-m,l-1-m) X^m, $
二者的次数恰为 $l-1$，并且
$ X^(2l-1) divides P_(r,l)(X)(1-X)^r-Q_(r,l)(X). $
]

把 $P,Q$ 作 $l-1$ 次齐次化 $P^*(a,b)=b^(l-1)P(a/b)$ 后，步差多项式
$ P^*(a+b,d)Q^*(b,d-a)n_2-P^*(b,d-a)Q^*(a+b,d)n_1 $
的次数不超过 $2l-2$，而 $X^(2l-2)$ 的系数为 $op("lc")(P)op("lc")(Q)(n_2-n_1)$；故当 $n_1!=n_2$ 时它非零，相应的齐次比例方程在任何有限整数集上至多对 $2l-2$ 个 $b$ 成立。在实轴上还有定量误差 $abs(P_(r,l)(x)(1-x)^r-Q_(r,l)(x))<=C abs(x)^(2l-1)$（$abs(x)<=1$）。

#theorem[二次 Fresnel 积分的渐近][
对 $R>0$ 有
$ norm(integral_(-R)^R exp(i pi u^2) dif u - frac(1+i,sqrt(2))) <= frac(1,pi R)+frac(1,pi^2 R^3). $
特别地，当 $R->infinity$ 时该积分趋于 $(1+i)/sqrt(2)$；而对任意 $a<b$ 都有 $norm(integral_a^b exp(i pi u^2) dif u)<=3$。
]

#proof[
作代换 $y=sqrt(pi)u$ 化为未归一化的 Fresnel 尾函数，再用分部积分估计尾项；共轭情形与远离原点的尾积分同理。
]

在同时 Waring 问题中，相应的区域是 $bb(R)^n$ 中的比率锥
$ U(i_0,a,b)=lr({ s in bb(R)^n | s_0>i_0, a_k s_0^(k+2)<s_(k+1)<b_k s_0^(k+2) }). $
它是开集，当 $i_0>=0$ 且 $a_k>0$ 时其中每点坐标全正，并在加权伸缩 $s_n mapsto c^(n+1)s_n$（$c>=1$）下不变；$i_0>=0$ 时它非空当且仅当对所有 $k$ 有 $a_k<b_k$，此时存在显式的多项式映射把 $bb(R)^d_(>=0)$ 送入其中；Newton 幂和映射与对称幂和多项式相容，并把上述锥的成员关系保持到伸缩后的输入上。

现在转向有限域。设 $F$ 为 $q$ 元有限域，$chi$ 为乘法特征，$psi$ 为非平凡加性特征。若 $chi$ 的阶为 $e$，且 $f in F[X]$ 在代数闭包中不是 $e$ 次幂，则 Weil 的界给出
$ norm(sum_(x in F) chi(f(x)))<=(op("deg") f-1) sqrt(q); $
把 $f$ 换成加性相位 $g$（$op("char")F$ 不整除 $op("deg")g$）或混合权 $chi(f(x))psi(g(x))$，同样得到 $sqrt(q)$ 量级的界，Carlitz–Uchiyama 界是前者的多项式形式。对乘法子群 $G subset F^times$，Konyagin 的界用四阶矩正交性与差表示数控制 $norm(sum_(g in G) psi(g))^8$，并可平移到非零乘法平移的特征。

#theorem[Hua 的完全三次指数和界][
设 $S(q;u,v)=sum_(n=1)^q e((u n^3+v n)/q)$。若 $q>=1$ 且 $op("gcd")(q,abs(u))=1$，则对每个 $epsilon>0$ 有
$ norm(S(q;u,v))<=C_(epsilon/3)^3 q^(1/2+epsilon) op("gcd")(q,abs(v)). $
]

#proof[
中国剩余定理给出 $S(q_1 q_2;u,v)=S(q_1;u q_2^2,v) S(q_2;u q_1^2,v)$，故可化为素数幂模。素数模的情形由单变量 Laurent 多项式的 Bombieri–Weil 界给出 $norm(S(p;u,v))<=4sqrt(p)$（$p divides.not u$），素数幂情形用 Hua 的估计 $norm(S(p^l;u,v))<=8 p^(l/2) op("gcd")(p^l,v)$，再按素因子个数吸收 $epsilon$。
]

在函数域 $K/k$ 上，设 $x$ 的极点构成有限集 $S$，极点阶 $m_P$ 与特征互素。Artin–Schreier 覆盖 $E=K(y)$（$y^p-y=x$）的 zeta 多项式分解为
$ L_(E/k)(T)=L_(K/k)(T) product_(a in bb(F)_p^times) L(K,psi_a,T), $
其系数是关于避开 $S$ 的 $n$ 次有效除子的特征和；当 $n>2g(K)-2+sum_(P in S)(m_P+1)op("deg")P$ 时系数消失，由此得到 Bombieri–Weil 型的平方根界。乘法特征一侧则由 Kummer 覆盖承担。

#theorem[混合有理特征和的平方根界][
设 $psi_1,psi_2$ 为 $F^times$ 上的乘法特征。若 $psi_2!=1$，则
$ norm(sum_(x in F^times) psi_1(x) psi_2(x+x^(-1)))<=cases(sqrt(q) & "若" op("char")F=2, 2sqrt(q) & "否则"). $
若更有加性特征 $chi!=1$ 且 $u!=0$，则混合和 $sum_(x in F^times) psi_1(x)psi_2(x+x^(-1))chi(u x+v x^(-1))$ 在 $v=0$ 时不超过 $3sqrt(q)$，在 $v!=0$ 时不超过 $4sqrt(q)$；特征为 $2$ 时这两个界分别降为 $2sqrt(q)$ 与 $3sqrt(q)$。
]

#proof[
取 Kummer 覆盖 $K=F(X)[Y]/(Y^d-X^(c_1-c_2)(X^2+1)^(c_2))$，其中 $d$ 为 $eta$ 的阶，$psi_i=eta^(c_i)$。当 $d divides q-1$ 且 $op("gcd")(d,c_1,c_2)=1$ 时该多项式不可约且常数域恰为 $F$，于是特征和成为覆盖上适当除子的迹和，可用曲线的 Riemann 猜想；混合情形再叠加 Artin–Schreier 扩张。
]

同一类思想也体现在多项式环 $F[X]$ 上的形式 $L$-级数中。记 $cal(M)_n$ 为 $n$ 次首一多项式，权 $w$ 的级数为 $L_w(T)=sum_(n>=0)(sum_(g in cal(M)_n) w(g))T^n$；若 $w$ 完全乘法且 $w(1)=1$，则 $L_w$ 等于其不可约因子迹序列的对数导数展开，即一个形式 Euler 乘积。对混合权
$ w(g)=chi((-1)^(op("deg")g) product_(a in A) g(a)) e_p(-b g_(op("deg")g-1)), $
若 $chi!=1$ 且 $A$ 非空，则 $n>|A|$ 时第 $n$ 个系数为零，$b=0$ 时 $n=|A|$ 的系数亦为零；多个特征的情形与此相同。对更一般的权 $chi((-1)^(op("deg")h)h(0))psi(g(h))$，$n>op("deg")g$ 的系数消失；而对有理权 $psi_1(x)psi_2(x+x^(-1))chi(u x+v x^(-1))$，级数是次数至多 $4$ 的多项式，特征为 $2$ 时至多为 $3$。若 $P(0)=1$、$op("deg")P<=M$，且所有倒数根的模不超过 $B$，则 $norm([T^1]P)<=M B$。

最后，Karatsuba 的对角同余定理断言：若 $k>=1$，素数 $p>=9k^2$，$m>4k log k$，则对任意 $b_0,dots,b_(k-1) in bb(Z)/p bb(Z)$，方程组 $sum_(i=1)^m x_i^(j+1)=b_j$（$0<=j<k$）有解。在分圆类方面，设 $r$ 为 $F^times$ 的原根，$lambda divides q-1$，则 $C_gamma=r^gamma(F^times)^lambda$ 构成 $F^times$ 的分划。Buratti–Pasotti 的界指出：若 $t^2 lambda^(2t)<q$，则对互异的平移 $c_1,dots,c_t$ 与任意类指标，$lr({x in F | x-c_i in C_(gamma_i), 1<=i<=t})$ 非空；若更有 $t>=2$ 或 $lambda>=3$，其基数大于 $2lambda^(t-1)$。

== 有限域 Selberg 积分、二步幂零群与单项式指数和

设 $p$ 为素数，$R$ 为特征 $p$ 的交换环。对 $l >= 1$，一元多项式 $P in R[X]$ 在闭链 $[l]_p$ 上的积分定义为其 $x^(l p - 1)$ 项的系数，记作 $integral_([l]_p) P(x) dif x$。多变元时，对有限指标集 $sigma$ 与 $l : sigma -> bb(N)$，积分取各变量指数为 $l_i p - 1$ 的系数。它与系数环同态、变量置换相容，分离变量时化为乘积，而在变量次数不足 $l_i p - 1$ 时为零；类似 Stokes 公式的消失律 $integral_([l]_p) partial_i P dif x = 0$ 成立。

#definition[有限域 Selberg 积分][
对 $a, b, c in bb(N)$，$n$ 维 Selberg 主多项式为
$ Phi_n(x; a, b, c) = product_(i < j) (x_i - x_j)^(2 c) product_i x_i^a (1 - x_i)^b $。
它在闭链 $(l_1, dots, l_n)_p$ 上的积分记作 $S_n(l; a, b, c)$，单位闭链上的积分记作 $S_n(a, b, c)$。
]

模 $p$ 的阶乘运算是求值的基础：若 $a + b = p - 1$，则 $a! b! = (-1)^(a + 1)$，由此得到阶乘之比中单个因子 $p$ 的相消、连续剩余之积的阶乘商表示，以及平移的二项式系数同余。

#theorem[有限域 Selberg 积分的闭式][
设 $p$ 为素数，且 $p - 1 <= a + b + (n - 1) c$、$a + b + (2 n - 2) c < 2 p - 1$。则 $S_n(a, b, c)$ 在 $bb(F)_p$ 中由 $a!$、$b!$、$c!$ 及平移 $a + j c$、$b + j c$ 的阶乘之比显式给出；$n = 1$ 时它化为
$ S_1(a, b) = - frac(a! b!, (a + b + 1 - p)!) $。
]

#proof[
把主多项式展开为单项式之和，逐项用系数提取与 Beta 积分的闭式求值，再以 Wilson 型恒等式和阶乘相消化简。度数上界保证只有指数和落在 $n (p - 1)$ 附近的项有贡献。
]

条件不满足时积分消失；代换 $x_i arrow.r 1 - x_i$ 给出参数 $a$ 与 $b$ 的对称；闭链 $[2]_p$ 上的积分由 $x^p$ 的平移约化回 $[1]_p$。

#definition[二步幂零群][
群 $G$ 称为二步幂零的，如果换位子群 $[G, G]$ 含于中心 $Z(G)$。
]

这等价于三重换位子 $[[x, y], z] = 1$，等价于下中心列第二项平凡、上中心列第二项等于 $G$，也等价于 $G / Z(G)$ 交换。中心扩张判据表明，若 $N$ 为含于中心的正规子群且 $G / N$ 交换，则 $G$ 二步幂零。此性质沿满射同态遗传、沿单射同态拉回，并被群同构保持；幂零类等于 $2$ 当且仅当群非交换。换位子中心化，故换位子括号对左右乘与整数幂相容，归纳即得 Gauss–Malcev 幂公式 $(x y)^n = x^n y^n [y, x]^(binom(n, 2))$。

环 $R$ 上的 Heisenberg 群 $H(R)$ 由三元组 $(x, y, z)$ 组成，乘法为 $(x, y, z)(x', y', z') = (x + x', y + y', z + z' + x y')$。其中心与换位子群均等于竖直轴 $lr(\{ (0, 0, z) \})$，当 $R$ 非平凡时幂零类恰为 $2$。

#proposition[模 Heisenberg 群][
若 $m$ 与 $n$ 互素，则 $H(bb(Z) / (m n) bb(Z)) tilde.equiv H(bb(Z) / m bb(Z)) times H(bb(Z) / n bb(Z))$。又 $abs(H(bb(Z) / N bb(Z))) = N^3$，主同余子群 $Gamma(N) subset.eq H(bb(Z))$ 的指数为 $N^3$，且 $H(bb(Z)) / Gamma(N) tilde.equiv H(bb(Z) / N bb(Z))$。
]

整数幂有显式公式 $g^n = (n x, n y, n z + binom(n, 2) x y)$。在奇特征 $n$ 的环上每个元素满足 $g^n = 1$，故奇素数模下群的指数为 $p$；模 $2$ 时元素 $(1, 1, 0)$ 的阶为 $4$，群指数为 $4$。在带取整的有序环 $R$ 上，每个 $g in H(R)$ 唯一分解为 $gamma f$，其中 $gamma in H(bb(Z))$，$f in [0, 1)^3$；两个元素的小数部分相同当且仅当它们在同一左 $H(bb(Z))$-轨道中。沿轨道 $n arrow.r.bar (alpha, 1, beta)^n (0, 0, delta)$，小数部分的竖直坐标给出二次 Weyl 相位。

最后考虑单项式指数和。锯齿函数 $psi(x) = x - floor(x) - 1 / 2$ 是周期为 $1$ 的奇函数，绝对值不超过 $1 / 2$，并满足 $floor(u) - floor(v) = u - v - psi(u) + psi(v)$。Vaaler 的带限逼近以截断三角多项式 $psi_H^*$ 逼近 $psi$，误差由 Fejér 核
$ sigma_H(x) = frac(sin^2(pi (H + 1) x), 2 (H + 1)^2 sin^2(pi x)) $
控制，且 $sigma_H(x) <= frac(1, 8 (H + 1)^2 norm(x)^2)$；由此得到带权锯齿和的界，以及 $[0, 1)$ 上区间示性函数的加性分离与二进乘积的乘性分离。

对二进盒 $(M, 2M]^2 times (N, 2N]^2$，令 $S(alpha, beta, M, N, Delta)$ 为满足
$ abs((m_1 / M)^alpha (n_1 / N)^beta - (m_2 / M)^alpha (n_2 / N)^beta) <= Delta $
的四元组之集。

#theorem[Fouvry–Iwaniec 单项式间距界][
对任意 $alpha > 0$、$gamma > 0$，存在 $C > 0$，使对所有 $M, N >= 1$ 与 $Delta > 0$，
$ abs(S(alpha, -gamma, M, N, Delta)) <= C (M N op("log")(2 M N) + Delta M^2 N^2) $。
]

#proof[
用一维 Bombieri–Iwaniec 双重大筛控制双线性指数和，并以乘法区间分离处理余项。
]

当 $Delta >= op("max")(M, N)^(-1)$ 时有无对数因子的界，并可推出带 $(M N)^epsilon$ 损失的推论；$alpha = 0$ 时相应的对数界不成立。一维单项式间距满足 $abs(S_1(beta, M, Delta)) <= C (M + Delta M^2)$，小扰动下幂级数的变量分离亦成立。

若 $0 <= kappa <= 1 / 2$、$1 / 2 <= lambda <= 1$，且对每个 $s > 0$ 存在有限阶光滑条件使相应的 $s$-单项式相位指数和估计成立，则称 $(kappa, lambda)$ 为有限射流指数对。平凡对 $(0, 1)$ 与 van der Corput 对 $(1 / 2, 1 / 2)$ 都是有限射流指数对，而 $(-1, 1)$ 不是；每个有限射流指数对都是经典指数对，故有限射流猜想推出经典猜想。$A$ 过程给出 $lr((kappa / (2 kappa + 2), (kappa + lambda + 1) / (2 kappa + 2)))$，$B$ 过程在 $lambda > 1 / 2$ 或 $kappa = 1 / 2$ 时给出 $lr((lambda - 1 / 2, kappa + 1 / 2))$，凸插值与单调性亦成立。特别地，$A(1 / 2, 1 / 2) = (1 / 6, 2 / 3)$，$B A^2 (1 / 2, 1 / 2) = (2 / 7, 4 / 7)$。

#theorem[三线性单项式指数和估计][
设 $alpha, beta, gamma > 0$，$(kappa, lambda)$ 为有限射流指数对，$0 < epsilon <= 1 / 2$。则存在常数 $C > 0$，使二进盒 $(H, 2H] times (M, 2M] times (N, 2N]$ 上相位尺度为 $X M^beta N^gamma H^(-alpha)$、分母带扰动的倒数单项式三线性和 $S(alpha, beta, gamma; X, H, M, N, delta; a, b)$ 被 $C$ 乘以由 $H$、$M$、$N$、$X$ 与 $(kappa, lambda)$ 决定的幂次表达式控制。系数绝对值不超过 $1$ 时的平凡界为 $8 H M N$。
]

#proof[
扰动单项式差的有限射流引理给出统一的逼近阈值；用指数对的 $A$、$B$ 过程与变量分离估计各部分和，再作离散 Abel 分部求和。
]

对任意 $epsilon > 0$ 与 $X >= 1$ 有相应的推论。

== 规范高度、Farey 序列与丢番图有限性

设 $X$ 为集合，$T : X -> X$ 为自映射，$d > 1$。若 $h : X -> bb(R)$ 满足 $abs(h(T(x)) - d h(x))$ 在 $X$ 上一致有界，则称 $h$ 为 $(T, d)$-拟缩放高度，并令
$ hat(h)(x) = h(x) + sum_(k >= 0) frac(h(T^(k+1)(x)) - d h(T^k(x)), d^(k+1)) . $

#lemma[动力规范高度][
该级数对每个 $x$ 绝对收敛，且 $hat(h)(T^n(x)) = d^n hat(h)(x)$。归一化迭代 $h(T^n(x)) / d^n$ 在 $X$ 上一致收敛到 $hat(h)$，而 $hat(h)$ 是与 $h$ 相差有界函数的唯一 $d$-特征函数。$h$ 具有 Northcott 性质当且仅当 $hat(h)$ 具有 Northcott 性质，此时 $hat(h)(x) = 0$ 当且仅当 $x$ 是 $T$-前周期点。
]
#proof[有限部分和经望远镜相消给出 $h(T^n(x))$ 与 $d^n hat(h)(x)$ 之间的显式几何误差，余项由 $d > 1$ 控制；唯一性来自两个特征函数之差沿迭代既按 $d$ 缩放又有界。]

设 $G$ 为交换群，$h : G -> bb(R)$ 满足近似平行四边形律，即 $abs(h(x+y) + h(x-y) - 2 h(x) - 2 h(y))$ 在 $G^2$ 上有界。沿倍乘 $2$（缩放因子为 $4$）作动力平均得到 Néron–Tate 规范高度，其极化
$ chevron.l x, y chevron.r = frac(hat(h)(x+y) - hat(h)(x) - hat(h)(y), 2) $
是 $bb(Z)$-双线性型，满足 Cauchy–Schwarz 不等式，并下降到无挠商上。若 $h$ 下有界且具有 Northcott 性质，则 $hat(h)(x) = 0$ 当且仅当 $x$ 为挠元，此时有限生成群的无挠商的 Gram 矩阵正定。椭圆曲线上，这一高度与 Weierstrass 模型上的经典规范高度一致。

#definition[Farey 序列与地板三角形][
对 $Q in bb(N)$，$Q$ 阶 Farey 序列是
$ cal(F)(Q) = lr(\{ p/q in bb(Q) | 0 <= p/q <= 1, q <= Q, "gcd"(p, q) = 1 \}) , $
其去掉 $1$ 的半开版本记作 $cal(F)_0(Q)$，基数 $N(Q) = sum_(q=1)^Q phi(q)$。对实数 $x >= 0$，互素地板三角形为
$ cal(T)_N^*(x) = lr(\{ (a, q) in bb(N)^2 | 1 <= q <= N, 1 <= a <= floor(q x), "gcd"(a, q) = 1 \}) . $
当 $x in [0, 1]$ 时，其基数正是 $cal(F)(N)$ 中满足 $0 < r <= x$ 的分数个数。
]

#theorem[Farey 邻接与中项][
设 $p/q < p'/q'$ 为既约分数，$q, q' > 0$。若 $p' q - p q' = 1$，则 $p'/q' - p/q = 1/(q q')$，中项 $(p+p')/(q+q')$ 仍既约并与两端邻接；严格介于其间的有理数 $a/b$ 满足 $b >= q + q'$，等号仅在中项处取得。进而 $r, r' in cal(F)(Q)$ 相继当且仅当二者邻接且分母之和大于 $Q$。故相继分数的间隙不超过 $1/Q$，且对递增排列 $gamma_i = p_i/q_i$ 有
$ sum_(i=0)^(N(Q)-1) 1/(q_i q_(i+1)) = 1 . $
]
#proof[邻接条件即二阶行列式为 $1$，它同时给出间隙公式、中项的既约性与分母的最小性；分母之和超过 $Q$ 时，区间内不再有分母不超过 $Q$ 的既约分数，于是相继性成立。间隙公式把每一项写成 $gamma_(i+1) - gamma_i$，求和即伸缩为 $1$。]

标准二进区间与由 $((0,1),(1,1))$ 反复取中项得到的 Farey 区间逐层对应，二分与中项细分相容，而端点之间的保向仿射过渡映射唯一；邻接还等价于相应的 Ford 圆相切。

#theorem[Farey 分数的均匀分布][
对任意 $x in [0, 1]$，
$ abs(cal(T)_N^*(x)) = sum_(d=1)^N mu(d) sum_(m=1)^(floor(N/d)) floor(m x) . $
记 $A_N(x) = abs(cal(T)_N^*(x))$，$D_N(x) = A_N(x) - x A_N(1)$，则
$ D_N(x) = - sum_(d=1)^N mu(d) sum_(m=1)^(floor(N/d)) lr(\{ m x \}) , $
从而 $abs(D_N(x)) <= N H_N <= N (log N + 1)$，其中 $H_N$ 为调和数。于是 $A_N(x)/A_N(1)$ 在 $[0, 1]$ 上一致收敛到 $x$，$cal(F)(Q)$ 落在任意闭子区间 $[a, b]$ 中的比例趋于 $b - a$，并且
$ lim_(Q -> infinity) Q^(-2) sum_(q=1)^Q phi(q) = 3/pi^2 . $
]
#proof[对整除商变换 $G(n) = sum_(d=1)^n F(floor(n/d))$ 及其实伸缩变体作 Möbius 反演，并按最大公因数把地板三角形分层，即得计数公式；代入常值函数得 $sum_(d=1)^N mu(d) floor(N/d) = 1$。再将 $floor(m x) = m x - lr(\{ m x \})$ 代入，并逐项估计整数区间上的几何和。]

以每个 Farey 分数与其前后继的中项为切点，可把 $[0,1]$ 分成闭弧：这些闭弧覆盖 $[0,1]$，内部两两不交，长度之和为 $1$，因而区间可积函数在 $[0,1]$ 上的积分可按弧分解。由此得到 Dirichlet 的锐逼近：对任意 $x in bb(R)$ 与 $N >= 1$，存在分母 $q <= N$ 的有理数 $r$ 使 $abs(x-r) <= 1/(q(N+1)) < 1/q^2$；只需对 $x$ 的小数部分应用弧的半径界，再作整数平移。对长度为 $L$ 的子区间内的 Farey 计数有二次下界 $c_1(L) Q^2$，其中 $c_1(L) = min(L/64, L^2/784)$。类似地，模双曲线 $x y equiv c mod q$ 在矩形中的格点数与主项之差，借助 Estermann 的复合 Kloosterman 和估计有指数 $1/2 + epsilon$ 的幂次节省。

#theorem[Faltings 定理][
设 $K$ 为代数数域，$X$ 为 $K$ 上光滑、完备、几何整的曲线，其上同调亏格至少为 $2$。则 $X(K)$ 有限。
]
#proof[取带基点光滑完备曲线的 Albanese 簇，把 $X$ 嵌入其中，再应用阿贝尔簇的有限性定理；有限纤维态射与预浸入的拉回保持有理点的有限性。]

称域 $K$ 具有 Faltings–Mordell 性质，若其上每个亏格至少为 $2$ 的光滑完备几何整曲线只有有限多个 $K$-点。该性质沿任意域同态下降，故数域的子域满足它，有限域无条件满足它，而 $overline(bb(Q))$ 不满足。亏格为零的曲线只要有一个 $K$-点便与射影直线一一对应。常数域相同的有限可分函数域扩张 $F'/F$ 满足 $[F':F](g(F)-1) <= g(F')-1$，故亏格沿覆盖不减，亏格 $1$ 的分歧覆盖进入亏格至少为 $2$ 的情形。特征零时，代数闭包上 Galois 不变的阿贝尔子簇与闭子概形均可沿 Galois 扩张下降到原域。

#corollary[超椭圆曲线的仿射点有限性][
设 $K$ 为特征不为 $2$ 的域，$f in K[x]$ 无平方因子且 $op("deg") f >= 5$。若 $K$ 具有 Faltings–Mordell 性质（例如 $K$ 为数域），则
$ lr(\{ (x, y) in K^2 | y^2 = f(x) \}) $
有限；特别地，使 $f(x)$ 为平方的 $x in K$ 只有有限多个。
]
#proof[$y^2 = f(x)$ 的双图模型是亏格 $floor((op("deg") f - 1)/2) >= 2$ 的光滑完备几何整曲线，仿射点单射地映入其 $K$-点。次数的下界是锐的：$y^2 = x$ 有无穷多个仿射点。]

== Fibonacci 多项式及其亲缘序列

设 $R$ 为半环，$X$ 为不定元。

#definition[Fibonacci 多项式与 Lucas 多项式][
  Fibonacci 多项式 $(F_n(X))_(n in bb(N))$ 与 Lucas 多项式 $(L_n(X))_(n in bb(N))$ 是 $R[X]$ 中分别由

  $ F_0 = 0, quad F_1 = 1, quad F_(n+2) = X F_(n+1) + F_n $

  与

  $ L_0 = 2, quad L_1 = X, quad L_(n+2) = X L_(n+1) + L_n $

  递归确定的两列多项式。
]

两列序列满足同一三项递推，只是初值不同。在非平凡半环上，$F_(n+1)$ 与 $L_n$（$n >= 1$）首一且次数为 $n$，因而 $F_n$（$n >= 1$）非零。$F_(n+1)$ 有二项式展开

$ F_(n+1)(X) = sum_(i=0)^(floor(n/2)) binom(n-i, i) X^(n-2i), $

即 $X^(n-2i)$ 的系数为 $binom(n-i, i)$，其余系数为零。代入 $1$ 分别得到 Fibonacci 数与 Lucas 数；沿半环同态映系数以及在任意点求值都与递归相容。

在交换环上，$F_n(X)$ 正是以 $X$ 和 $-1$ 为参数的 Lucas 序列，并有伴随关系 $L_(n+1) = F_n + F_(n+2)$ 与 $2 F_(n+1) = X F_n + L_n$。形式导数满足 $L_n'(X) = n F_n(X)$ 和 $(X^2 + 4) F_n'(X) = n L_n(X) - X F_n(X)$。

#theorem[基本恒等式][
  设 $R$ 为交换环。对任意 $m, n in bb(N)$，

  $ F_(n+1)^2 - F_(n+2) F_n = (-1)^n, quad F_(m+n+1) = F_(m+1) F_(n+1) + F_m F_n. $

  特别地 $F_m divides F_(m k)$，故 $m divides n$ 时 $F_m divides F_n$；相邻两项 $F_n$ 与 $F_(n+1)$ 互素。若 $K$ 是域，$p in K[X]$ 不可约，$m_0 > 0$ 是使 $p divides F_(m_0)$ 成立的最小正整数，则 $p divides F_n$ 当且仅当 $m_0 divides n$。
]

#proof[前两式由递推分别对 $n$ 与 $m$ 归纳得到；整除性由加法公式反复使用得到，不可约情形再用相邻两项互素推出。]

把指标延拓到整数：$F_(-(n+1)) = (-1)^n F_(n+1)$，$L_(-(n+1)) = (-1)^(n+1) L_(n+1)$。此时三项递推与伴随关系对一切整数指标成立，并且

$ L_n(X)^2 - (X^2 + 4) F_n(X)^2 = 4 (-1)^n. $

在 $X = 1$ 处求值便得到 Fibonacci 数与 Lucas 数的相应范数恒等式。

在复数域上，$F_(n+1)(2 upright("i") X) = upright("i")^n U_n(X)$，$L_n(2 z) = 2 (-upright("i"))^n T_n(upright("i") z)$，其中 $T_n$ 与 $U_n$ 分别是第一类与第二类 Chebyshev 多项式。

#theorem[根的分布][
  对 $n >= 1$，复数 $z$ 是 $F_n$ 的根当且仅当

  $ z = 2 upright("i") cos(((k+1) pi)/n), quad 0 <= k <= n-2. $

  因此 $F_n$ 的根全为纯虚数，虚部落在 $[-2, 2]$ 内；所有 $F_n$（$n >= 1$）的根所成集合的闭包恰为线段 $2 upright("i") [-1, 1]$，而该线段上不属于任何 $F_n$ 的根的点也在其中稠密。
]

#proof[由 $U_(n-1)$ 的根为 $cos((k+1) pi / n)$ 得到第一个结论，再用有理角余弦值的稠密性。]

Fibonacci 多项式的解析性质可以由 Laplace 变换读出。对任意实多项式 $f(X) = sum_k c_k X^k$，积分 $integral_0^infinity e^(-t) f(t) dif t$ 收敛并等于 $sum_k k! c_k$；于是

$ integral_0^infinity e^(-t) F_n(t) dif t = sum_(i=0)^(floor((n-1)/2)) frac((n-i-1)!, i!), quad n >= 1. $

Chebyshev 多项式在 Lucas 数与 Fibonacci 数处也有特殊取值，例如 $T_n(3/2) = L_(2n)/2$、$U_n(3/2) = F_(2n+2)$、$U_n(7/2) = F_(4n+4)/3$，并有沿离散圆周求平均的预解式和的闭式。

特征 2 的情形格外简单。

#proposition[特征 2 下的平方恒等式][
  设 $R$ 为特征 2 的交换环。则 $F_(2n) = X F_n^2$，$F_(2^k) = X^(2^k - 1)$（$k >= 1$），且 $F_(2^k - 1)$ 与 $F_(2^k + 1)$ 都是稀疏多项式的平方，二者之积为 $(X^(2^k - 1) + 1)^2$。
]

事实上在任意交换环上都有 $F_(2n+1) = F_n^2 + F_(n+1)^2$；而在 $bb(F)_2$ 上，$F_(2^k - 1) F_(2^k + 1)$ 等于所有次数整除 $k$ 且不等于 $X$ 的首一不可约多项式之积的平方。称 $p$ 自共轭，若 $p(X+1) = p$；在非平凡的特征 2 交换环上没有奇数次数的自共轭多项式，而在 $bb(F)_2$ 上，$F_(2^k - 1)(X+1)$ 与 $F_(2^k - 1)(X)$（$k >= 4$）不互素。

同一递推还产生若干亲缘序列。Pell 多项式为 $P_n(X) = F_n(2X)$，其伴随的 Pell–Lucas 多项式由 $Q_0 = 2$、$Q_1 = 2X$ 与同一递推确定；在 $1$ 处求值得到 Pell 数与 Pell–Lucas 数。Jacobsthal 数由 $J_0 = 0$、$J_1 = 1$、$J_(n+2) = J_(n+1) + 2 J_n$ 确定，满足 $3 J_n = 2^n - (-1)^n$ 与 $J_(n+1) + J_n = 2^n$，并有指标分裂卷积与加权有限和等恒等式。Leonardo 多项式由 $cal(L)_0 = 1$、$cal(L)_1 = 2X - 1$、$cal(L)_(n+2) = X cal(L)_(n+1) + cal(L)_n + X$ 确定，且 $cal(L)_n = 2 F_(n+1) - 1$。三阶 Jacobsthal 数满足 $J_(n+3)^((3)) = J_(n+2)^((3)) + J_(n+1)^((3)) + 2 J_n^((3))$ 及 $J_(n+2)^((3)) + J_(n+1)^((3)) + J_n^((3)) = 2^(n+1)$，相应的多项式在含有 $X^2 + X + 1$ 的两个不同根的域上有 Binet 型闭式。

对双参数递推 $w_(n+2) = s w_(n+1) + t w_n$，设 $s, t in bb(R)$，$s > 0$，$s^2 + 4t > 0$，记特征根 $phi_(s,t) = (s + sqrt(s^2 + 4t)) / 2$，另一根为 $phi'_(s,t)$，并令 $q = phi'_(s,t) / phi_(s,t)$；此时 $abs(q) < 1$ 且 $q phi_(s,t)^2 = -t$。定义复指标的广义 Fibonacci 数

$ cal(F)_(s,t)(alpha) = (phi_(s,t)^alpha - phi'_(s,t)^alpha) / (phi_(s,t) - phi'_(s,t)), $

它在自然数指标上与 Lucas 序列 $U_n(s, -t)$ 一致。由此定义广义 Fibonomial 系数 $binom(alpha, k)_(s,t)$，以及 $(s, t)$-Catalan 数 $C_n = binom(2n, n)_(s,t) / U_(n+1)(s, -t)$。

#theorem[广义 Fibonomial 系数与 $q$-二项式][
  在上述记号下，对 $k <= n$ 有

  $ binom(n, k)_(s,t) = phi_(s,t)^(k(n-k)) binom(n, k)_q, quad C_n = binom(2n, n)_q phi_(s,t)^(2 binom(n, 2)) frac(1 - q, 1 - q^(n+1)). $
]

#proof[把 $cal(F)_(s,t)(alpha) = phi_(s,t)^(alpha - 1) (1 - q^alpha) / (1 - q)$ 代入阶乘商即可。]

这些量另有 $q$-Pochhammer 分解。特例 $(s, t) = (1, 1)$ 给出 $binom(4, 2)_(1,1) = 6$ 与 $C_2 = 3$，$(s, t) = (3, -2)$ 给出 $35$ 与 $5$；而取 $s^2 + 4t = 0$ 时根比不再严格小于 $1$，说明这一假设不可省。

#corollary[多步 Fibonacci 数的生成函数][
  设 $R$ 为交换环，$m >= 1$。$m$ 步 Fibonacci 数由 $F_0^((m)) = 0$、$F_1^((m)) = 1$ 及 $F_n^((m)) = sum_(j=1)^m F_(n-j)^((m))$（$n >= 2$）确定，其普通生成函数满足

  $ (1 - sum_(j=1)^m X^j) F^((m))(X) = X. $

  $m = 2$ 回到 Fibonacci 数，$m = 3, 4, 5$ 依次为 Tribonacci、Tetranacci、Pentanacci 数。
]

== 函数域算术：多项式环、完备化与特征 L 函数

设 $F$ 为 $q$ 元有限域，$A = F[T]$，其分式域为有理函数域 $F(T)$。以 $T^(-1)$ 为局部参数，无穷位处的完备化是洛朗级数域 $F_infinity = F((T^(-1)))$，其上的赋值给出绝对值 $abs(x)_infinity = q^(deg_infinity x)$。

#definition[多项式算术函数][对 $f in A$，令 $abs(f) = q^("deg" f)$（$f = 0$ 时取 $0$），称为多项式范数；再定义欧拉函数 $phi(f) = abs((A/(f))^times)$、范数型因子和 $D_1(f) = sum_(g | f, g "monic") abs(g)$ 与首一因子数 $tau(f)$。它们在非零元上对互素乘积满足乘法性，且 $phi(P^k) = abs(P)^k - abs(P)^(k-1)$。]

范数同时是商环的基数。高斯恒等式 $sum_(g | f, g "monic") phi(g) = abs(f)$ 与逐点不等式 $phi(f) D_1(f) <= abs(f)^2$ 是两个基本关系；把它们限制在次数为 $m$ 的多项式上求和，可得 $sum_("deg" f = m) phi(f) = (q-1) q^(2m-1)$ 一类的精确公式。

#theorem[素多项式定理][记 $pi_q(n)$ 为 $A$ 中次数为 $n$ 的首一不可约多项式的个数，$Lambda_q$ 为函数域的 von Mangoldt 函数。则对每个 $n >= 1$，
$ abs(pi_q(n) - q^n / n) <= 2 q^(n/2) / n $，
且 $sum_("deg" f = n) Lambda_q(f) = q^n$。]
#proof[把 $zeta_q(s) = (1 - q^(1-s))^(-1)$ 展开成按次数分层的 Dirichlet 级数，取对数导数后比较系数，再对 $n$ 作 Möbius 反演；误差项来自次数不超过 $n/2$ 的因子。]

幂剩余符号把这套算术与互反律联系起来。对 $d divides q-1$ 与首一不可约 $P$，记 $lr((frac(f, P)))_d in F$ 为 $d$ 次幂剩余符号，它在上、下两个变元上都是乘法的，并满足欧拉判别法：符号等于 $1$ 当且仅当 $f$ 模 $P$ 是 $d$ 次幂。符号可由 Sylvester 结式表示，这给出 Schmidt–Carlitz 公式。

#theorem[多项式互反律][设 $d divides q-1$，$A_1, B_1 in F[T]$ 首一。则
$ lr((frac(A_1, B_1)))_d = (-1)^(frac(q-1, d) "deg" A_1 "deg" B_1) lr((frac(B_1, A_1)))_d $。
取 $d = 2$ 即得 Dedekind–Artin 二次互反律。]
#proof[将两个符号都写成结式，再用结式在首一变元上的乘法性与行列式的转置不变性比较。]

Carlitz 模给出 $A$ 在任意交换 $F$-代数上的扭曲作用：$Phi(T)(x) = T x + x^q$。相应的泛 Carlitz 多项式 $C_a(Y) in A[Y]$ 是 $q$-线性化的，满足符号复合 $C_a (C_b (Y)) = C_(a b)(Y)$、$"deg" C_a = q^("deg" a)$，且形式导数为常数 $a$。若 $C_a$ 在域 $L$ 上完全分裂，则 $a$-挠点 $L[a]_C$ 作为 $A$-模同构于 $A/(a)$。

在解析一侧，$F_infinity^times$ 典范地分解为 $F^times times bb(Z) times U^((1))$，其中 $U^((1))$ 是常数项为 $1$ 的主单位群；每个级数唯一地写成 $w = [w] + {w}$，多项式部分 $[w]$ 是离 $w$ 最近的元。借助 $T^(-1)$ 项的系数定义无穷位处的留数，再模去 $F[T]$ 得到环面 $bb(T)_F = F((T^(-1)))/F[T]$，其上的加法特征 $e_F$ 给出首一 $n$ 次多项式层上的离散 Fourier 变换，并满足反演公式与 Parseval 恒等式。

Hayes 特征同时记录模 $M$ 的剩余类与前 $l$ 个次高次系数。相应的同余类幺半群在 $M != 0$ 时同构于 $F^l times A/(M)$，其上的复乘法特征分解为短区间特征与 Dirichlet 特征之积。

#theorem[Hayes 特征的黎曼假设][设 $M != 0$，$chi$ 为模 $(l, M)$ 的非平凡复 Hayes 特征，$L(T, chi) in bb(C)[T]$ 为其 $L$-多项式。则 $L(T, chi)$ 的每个零点的倒数都落在圆周 $abs(z) = sqrt(q)$ 上。]
#proof[由精确的 Euler 因子分解以及伴随的 idelic Hecke 特征上的 Weil 黎曼假设得到。]

转到整体函数域。设 $F'/k$ 为亏格 $g$ 的一元代数函数域，$k$ 为其精确常数域；记 $N_1$ 为有理位个数，$a_d$ 为次数为 $d$ 的位个数。

#theorem[Serre 改进的 Hasse–Weil 界][$ abs(N_1 - (q+1)) <= g floor(2 sqrt(q)) $。当上界取等时，$L$-多项式分裂为 $lr((1 + floor(2 sqrt(q)) T + q T^2))^g$。]
#proof[Frobenius 特征多项式是首一、$q$-回文的整系数 Weil 多项式；把它化归为实根位于 $[-2 sqrt(q), 2 sqrt(q)]$ 内的整系数多项式，再用算术—几何平均不等式估计其根之和。]

位计数由 $N_r = sum_(d divides r) d a_d$ 与 Möbius 反演互相确定；结合 Riemann–Roch 可得 $g >= 2$ 时 gonality 满足 $gamma <= g+1$，以及 $4 g^2 <= q$ 时必有有理位。

#theorem[Mason–Stothers 不等式][设 $k$ 完全且为精确常数域，$u + v = 1$，$u$ 为分离元，$S$ 为包含 $u$ 与 $v$ 的零点与极点的有限位集。则 $H(u) <= 2g - 2 + "deg" S$。]
#proof[对分离元 $u$ 的 Weil 微分 $dif u$ 的除子作局部赋值估计，再对 $S$-单位方程应用 Riemann–Roch。]

常数域扩张方面，$q$ 次 Frobenius 的不动域给出有限常数的 $bb(Z)_p$-塔 $F_infinity = union.big_n F_n$；若 $L_(F/k)(T) = product_(alpha)(1 - alpha T)$，则次数为 $r$ 的常数扩张的类数是 $product_(alpha)(1 - alpha^r)$，由此得到模 $p$ 的类数同余以及素于 $p$ 的挠子群的一致有界性。

最后，$F((T^(-1)))$ 上的丢番图逼近包含 Mahler 的奇偶下降法、$t$-进 Littlewood 猜想的函数域类比及其在多项式代入下的等变性 $inf_p(Theta(p)) = inf_T(Theta)^("deg" p)$；对多项式 Möbius 函数的指数和，有 Porritt–Bienvenu–Lê 的界 $norm(hat(mu)_(F,n)(xi)) <= 24^n q^(3n/4)$。
#context metadata(counter(page).get().first()) <pages>
