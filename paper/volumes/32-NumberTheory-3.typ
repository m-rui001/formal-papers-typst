#import "/paper/lib/preamble.typ": *
#let unit-label = "数论"
#set document(title: "数论（3/3）——Number Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数论（3/3）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Number Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[29 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 筛法与素数分布

筛法从 Selberg 的平方权出发。设 $P(z) = product_(p < z) p$，$h$ 为支撑在 $P(z)$ 的无平方因子上的实权，则严格 Selberg 分母是上界筛的主项。

#definition[Selberg 分母与筛维数][
  设 $P(z) = product_(p < z) p$。严格 Selberg 分母定义为
  $ V(z) = sum_(d | P(z), d < z) h(d) $。
  若存在有限素数集 $S$、常数 $C >= 0$、$theta > 1$ 与 $kappa >= 0$，使对一切素数 $p in.not S$ 有
  $ abs(g(p) - kappa / p) <= C / p^theta $，则称筛维数为 $kappa$。
]

#theorem[Selberg 上界筛][
  设 $cal(A)$ 为整数序列，对 $d | P(z)$ 记 $A_d = op("card") lr(\{ n in cal(A) : d | n \})$，并设
  $A_d = X g(d) + r_d$，$z > 1$。则
  $ op("card") lr(\{ n in cal(A) : op("gcd")(n, P(z)) = 1 \}) <= X / V(z) + sum_(d_1, d_2 <= z) abs(r_(op("lcm")(d_1, d_2))) $。
]

在维数 $kappa = 1, 2, 3$ 的模型下分别有 $V(z) >= c log z$、$c (log z)^2$、$c (log z)^3$，常数依赖于局部因子。由此得到二步素数的显式上界：若 $k >= 1$、$r != 0$，记 $pi_(k, r)(y)$ 为 $p$ 与 $k p + r$ 同为素数的 $p <= y$ 的个数，则对 $y >= 3$ 有
$ pi_(k, r)(y) <= 2^16 lr((2 k abs(r) / phi(2 k abs(r))))^2 y / (log y)^2 $，
因而其倒数和收敛。$k = 1$、$r = 2$ 是孪生素数，$k = 2$、$r = 1$ 是 Sophie Germain 素数。同一方法给出移位素数对 $pi_2(x, h) <= 2^16 x (log x)^(-2) product_(p | h) (1 + 1/p)$、算术级数中孪生素数的一致上界，以及常数渐近精确的 $(2 + epsilon.alt)$ 型 Brun–Titchmarsh 上界。

平方自由值的筛法依赖模 $p^2$ 的局部密度。对有限位移集 $H subset bb(Z)$，记 $nu_H(p) = op("card")(H mod p^2)$，局部密度为 $delta_H(p) = 1 - nu_H(p) / p^2$。对 $q$ 元组，局部同余计数 $rho_q(m) = op("card") lr(\{ v : lr([1, q]) -> bb(Z) / m bb(Z) | product_i v_i = 0 \})$ 满足中国剩余定理乘法性，并在 $m = p^2$ 时给出 $1 - rho_q(p^2) / p^(2 q) = (1 - 1/p)^q (1 + q/p)$。

#theorem[乘法盒中的平方自由元组筛][
  设 $q >= 1$、$lambda > 1$、$A_i >= 0$。当 $min_i A_i -> infinity$ 时，盒 $product_(i=1)^q (A_i, lambda A_i]$ 中使 $product_i u_i$ 无平方因子的整点个数与
  $ Delta_q product_(i=1)^q (lambda - 1) A_i $ 之比趋于 $1$，其中
  $ Delta_q = product_p (1 - 1/p)^q (1 + q/p) = sum_(t=1)^infinity mu(t) rho_q(t^2) / t^(2 q) > 0 $。
]

特别地 $Delta_1 = 6 / pi^2$，$Delta_2 = product_p (1 - 3/p^2 + 2/p^3)$，$Delta_3 = product_p (1 - 6/p^2 + 8/p^3 - 3/p^4)$。模 $a$ 的剩余类 $b$ 中无平方因子整数的自然密度，在 $op("gcd")(a, b)$ 无平方因子时等于
$ (6 / pi^2) / a product_(p | a) (1 - 1/p^2)^(-1) product_(p | a, p | b) (1 - 1/p) $，
否则为 $0$；例如奇数中为 $4 / pi^2$，$n equiv 2 mod 6$ 中为 $3 / (4 pi^2)$。二次多项式的大平方因子由 Brahmagupta–Pell 行列式恒等式
$ (r y_1 y_2 - x_1 x_2)^2 - r (x_2 y_1 - x_1 y_2)^2 = (r y_1^2 - x_1^2)(r y_2^2 - x_2^2) $
及间隙不等式 $y_1 < c (x_2 - x_1)$ 控制，结合模 $p^2$ 的根数估计可知 $2k^2 + 2k + 1$ 无穷多次取无平方因子值；而 $27k^3 - 1 = (3k - 1)(9k^2 + 3k + 1)$ 的两个因子互素，故它无平方因子当且仅当两个因子皆无平方因子。

短区间方面，Bertrand 假设给出指数 $1$ 的无条件情形，而更精细的结论如下。

#theorem[Baker–Harman–Pintz 短区间素数定理][
  存在常数 $c > 0$ 与 $X_0 >= 2$，使对一切实数 $x >= X_0$，半开区间 $(x - x^(21/40), x]$ 中至少有 $c x^(21/40) / log x$ 个素数。
]

该定理给出相邻素数间隙 $p_(n+1) - p_n = O(p_n^(21/40))$，且对一切 $theta >= 21/40$ 成立。指数不能改进为 $0$，因为存在任意长的无素数区间；常数 $c$ 也不能对所有 $x >= 2$ 一致取正。

Goldston–Yıldırım 方法把素数计数嵌入平方和。设 $chi$ 支集在 $[0, 1]$ 且 $chi(0) != 0$，令 $S_(R, chi)(n) = sum_(m | n) mu(m) chi(log m / log R)$，筛主元为 $(phi(W)/W) log R S_(R, chi)(W x + b)^2$。对素数限制的 von Mangoldt 函数有无条件逐点包络
$ Lambda'(W x + b) <= log(W N + b) / (chi(0)^2 log R) · nu_(b, W, R, chi)(x) $，
在 $N^kappa <= R$ 且 $W N + b <= N^2$ 时常数可取与尺度无关的 $2 / (kappa chi(0)^2)$。主元的 $K$ 次矩被 $C_K H^K (log R)^(a_K)$ 控制；结合单变量位移的筛 Dirichlet 级数的 Fourier–Laplace 恒等式与 zeta 比的一致逼近，得到两两不同位移下相关平均值与 $1$ 的偏差由只依赖位移个数的结构常数控制，并随 $R$ 的负幂衰减。相应地，短区间素数方差
$ V_(N, M_0, W, b) = 1/N sum_(n=1)^N lr((A_(W, b, M_0)(n) - 1))^2 $
可由筛主元控制，且对满足 $abs(g(n)) <= B$ 的权有 $abs(C_(N, M_0, W, b)(g)) <= B sqrt(V_(N, M_0, W, b))$。

算术级数中的素数分布由三组结果组成。Siegel–Walfisz 定理给出 $abs(theta(x; d, a) - x / phi(d)) <= C x (log x)^(-B)$，其指数节省率是绝对常数；Vaughan 恒等式与截断 Perron 积分给出大模数的 I 型与 II 型特征和估计，素数模的 Pólya–Vinogradov 不等式是尖锐的 $sqrt(p) log p$。

#definition[Elliott–Halberstam 假设][
  对 $theta in (0, 1)$，称水平 $theta$ 的 Elliott–Halberstam 假设成立，若对每个 $A > 0$ 存在 $C > 0$，使对一切 $x >= 2$ 有
  $ sum_(q <= x^theta) max_(op("gcd")(a, q) = 1) sup_(2 <= y <= x) abs(pi(y; q, a) - op("li")(y) / phi(q)) <= C x (log x)^(-A) $。
]

该假设关于 $theta$ 单调，且对 $theta >= 1$ 不成立。

#theorem[素数模的 Bombieri–Vinogradov 定理][
  对每个 $A > 0$ 存在 $B, C > 0$，使对一切 $x >= 2$ 与 $Q <= sqrt(x) / (log x)^B$，素数模 $p <= Q$ 上关于 $op("li")(y) / phi(p)$ 的误差平方平均不超过 $C x (log x)^(-A)$。
]

Baker–Harman 与 Mikawa 的平均 Brun–Titchmarsh 定理把两侧带状分布推进到 $Q = x^theta$、$theta < 17/32$。作为 Abel 求和的推论，对互素剩余类有 $sum_(p <= x, p equiv a mod d) 1/p = (log log x) / phi(d) + O((1 + log d) / phi(d))$，并且 $sum_(p <= x) nu_q(p - 1) / p$ 渐近于 $q (q - 1)^(-2) log log x$。

乘法性上界给出另一类估计。对有界次乘法函数 $f : bb(N) -> [0, 1]$、$f(1) = 1$，有 Halberstam–Richert 型界
$ sum_(n <= X) f(n) <= C X product_(p <= X) (1 - f(p)/p)^(-1) $；
取 $f(n) = u^(omega_K(n))$ 得指数矩界，从而对任意素数集 $K$，不超过 $x$ 且不被 $K$ 中任何素数整除的整数个数为 $x exp(-(1 - u) sum_(p in K, p <= x) 1/p)$ 的常数倍。同一框架给出 Turán–Kubilius 不等式的 $L^2$、$L^1$ 与例外集三种形式、模素数 $p$ 时不整除 $phi(n)$ 的整数个数不超过 $C N (log N)^(-1/(p-1))$，以及 Landau–Serre 界：在每个 $r equiv 2 mod 3$ 处赋值均为偶数的整数至多 $C N / sqrt(log N)$ 个，故其自然密度为 $0$。对移位素数，$P^+(p - 1) >= p^(1/100)$ 的素数占正比例，而指数 $alpha >= 1$ 时这样的素数不存在。

== 互素匹配与半素数筛

设 $n$ 为正整数，记奇数块 $O_n = lr(\{ 1, 3, dots, 2n - 1 \})$。给定整数 $a, b$，我们问是否存在 $n$ 元排列 $sigma$，使每个 $2i + 1$（$0 <= i < n$）都与 $a + b sigma(i)$ 互素。问题的核心是估计每个奇数 $2i+1$ 在任意 $n$ 个连续整数中的互素伙伴数。

#definition[区间互素伙伴数下界][设 $d >= 1$，记 $P$ 为 $d$ 的所有素因子之积，$omega(d)$ 为其个数。在任意 $n$ 个连续整数 $a, a + 1, dots, a + n - 1$ 中，与 $d$ 互素的数的个数至少为
$ L(n, d) = max(b_1 (n, d), b_2 (n, d)), quad b_1 (n, d) = n - sum_(p divides d) floor((n + p - 1) / p), quad b_2 (n, d) = frac(n phi(P), P) - (2^(omega(d)) - 2), $
其中 $d = 1$ 时约定 $b_2 (n, 1) = n$。]

在 $n$ 个连续整数中，$e$ 的倍数个数介于 $floor(n / e)$ 与 $floor((n + e - 1) / e)$ 之间；由此对 $d$ 的素因子作并集估计得 $b_1$，而 $b_2$ 来自容斥原理与欧拉函数公式。

#lemma[阈值匹配准则][设 $alpha, beta$ 为等势有限集，$abs(alpha) = n$，$R subset alpha times beta$。若函数 $ell(x)$ 不超过 $x$ 在 $R$ 下的伙伴数，且对每个 $m < n$ 至少有 $m + 1$ 个 $x in alpha$ 满足 $n - m <= ell(x)$，则存在双射 $f : alpha -> beta$ 使 $(x, f(x)) in R$ 对一切 $x$ 成立。]

#proof[将 $alpha$ 的元素按 $ell$ 从大到小排列并依次选取尚未使用的伙伴；阈值条件保证第 $m + 1$ 步时仍至少有一个可用伙伴，这正是霍尔条件的排序形式。]

#theorem[算术级数上的互素匹配][设 $n$ 为正整数，$a, b$ 为整数，且不存在奇素数 $p <= 2n - 1$ 同时整除 $a$ 与 $b$。则存在 $n$ 元排列 $sigma$，使 $op("gcd")(2i + 1, a + b sigma(i)) = 1$ 对一切 $0 <= i < n$ 成立。特别地，对任意整数 $a$ 存在排列使 $2i + 1$ 与 $a + sigma(i)$ 互素。]

#proof[由中国剩余定理，只需对每个整数平移 $A$ 证明步长为 $1$ 的情形，再拼出一般算术级数的匹配；于是归结为验证：对每个 $m < n$，至少有 $m + 1$ 个 $i$ 满足 $n - m <= L(n, 2i + 1)$。$n < 300$ 的情形逐一验证；$n >= 300$ 时按 $m$ 的范围分为四段：高阈值区 $n <= 2m$ 用初等估计，中阈值区 $n / 16 <= m < n / 2$ 分别以模数 $105$ 与 $3$ 作素数平方筛，小阈值区用素数计数的显式上界（Chebyshev 型估计与阿贝尔求和），余下的渐近区用平移的 Mertens 界与截断 Bonferroni 筛。]

#example[假设的必要性][取 $n = 2, a = b = 3$，则素数 $3 <= 2n - 1$ 同时整除 $a$ 与 $b$，此时 $lr(\{ 1, 3 \})$ 与 $lr(\{ 3, 6 \})$ 无法互素配对；反之取 $n = 2, a = 1, b = 3$，恒等排列给出互素对 $(1, 1)$ 与 $(3, 4)$。]

后半部分讨论平方自由半素数，即两个不同素数之积，以下称为 $E_2$-数。记 $q_0 < q_1 < dots$ 为它们的递增枚举，并定义 $rho$-簇间隙为 $lim inf_(j -> infinity) (q_(j + rho) - q_j)$。Sono 的下界函数 $beta_(N, eta)$ 是示性函数，其支撑由满足 $N^eta < p_1 <= N^(1/2) < p_2$ 的乘积 $p_1 p_2$ 组成，$0 < eta < 1/4$。

#definition[可容许组与 $W$-技巧][整数 $k$-元组 $h_1, dots, h_k$ 称为可容许的，若其各项互异，且对每个素数 $p$，$h_m$ 模 $p$ 的剩余类未占满全部 $p$ 类。置 $W = product_(p <= log log log N) p$；由中国剩余定理，存在 $nu_0$ 使每个 $nu_0 + h_m$ 都与 $W$ 互素。]

对截断尺度 $R = N^(theta/2 - delta)$ 与轮廓函数 $F$（定义在标准单纯形 $cal(R)_k$ 上），Maynard–Selberg 权 $w_n$ 由 $k$ 元除数系数给出。筛和定义为
$ S(N, rho) = sum_(N <= n < 2N, n equiv nu_0 mod W) lr(( sum_(m = 1)^k beta_(N, eta)(n + h_m) - rho )) w_n. $
其归一化因子为 $frac(2, theta - 2 delta) frac(phi(W)^k N (log R)^k, W^(k + 1))$。记 $I_k (F)$ 为 $F^2$ 在 $cal(R)_k$ 上的积分，$A_m$ 为沿第 $m$ 个坐标的纤维积分，$B_(m, xi)$ 为其仿射变换后的对应物，并由它们定义泛函 $J_k^(m)$、$L_(k, 0)^(m)$、$M_(k, 0)^(m)$。

#theorem[半素数筛的渐近公式][设 $h$ 为可容许 $k$-元组，$0 < 2 delta < theta$，$0 < eta < 1/4$。在素数分布的 Bombieri–Vinogradov 假设下，记 $theta' = theta - 2 delta$，则当 $N -> infinity$ 时，归一化的筛和趋于
$ frac(theta', 2) (1 - rho) I_k (F) + sum_(m = 1)^k lr(( - theta' L_(k, 0)^(m) (F) + frac((theta')^2, 4) log frac(1 - eta, eta) J_k^(m) (F) + M_(k, 0)^(m) (F) )). $
该假设对一切 $theta <= 1/2$ 无条件成立，故此时结论同样无条件成立。]

#proof[将 $S(N, rho)$ 精确分解为 $sum_m S_2^(m) - rho S_1$，再按除数分解把每个 $S_2^(m)$ 拆成 $S_(2, A)^(m) + 2 S_(2, A B)^(m) + S_(2, B)^(m)$。误差项由 Bombieri–Vinogradov 型分布估计控制，主项则经多维 Selberg 筛的双线性对角化化为黎曼–斯蒂尔杰斯积分，并归结为上述泛函；其中关键的解析输入是平方自由互素欧拉函数倒数和的一致估计 $sum_(u <= x, mu(u)^2 = 1, (u, W) = 1) 1 / phi(u) = frac(phi(W), W) log x + O(d(W)(1 + log W) + 1)$。]

#corollary[簇和的正性][若上述极限的系数严格为正，则对充分大的 $N$ 有 $S(N, rho) > 0$，即存在 $N <= n < 2N$ 使 $n + h_1, dots, n + h_k$ 中至少有 $rho + 1$ 个 $E_2$-数。]

反之，可容许性不可省去：相邻对 $(0, 1)$ 模 $2$ 占满两个剩余类，因而不存在 $nu_0$ 使 $nu_0$ 与 $nu_0 + 1$ 同时为奇数。

== 光滑数与 Dickman–de Bruijn 函数

设 $B$ 为正整数。若正整数 $m$ 的每个素因子都不超过 $B$，则称 $m$ 为 $B$-光滑的；记不超过 $X$ 的 $z$-光滑正整数所成的有限集为 $cal(S)(X, z)$，闭区间 $[Y, X]$ 上的相应集合记为 $cal(S)([Y, X], z)$。若 $m$ 的每个素数幂因子 $p^e$ 都不超过 $B_1$，则称 $m$ 为 $B_1$-幂光滑的；若 $e$ 的每个素因子都整除 $R$，则称 $e$ 为 $R$-根光滑的，并记 $[1, H]$ 中这类整数所成的集合为 $cal(E)(R, H)$。这些概念彼此相容：$m$ 为 $B$-光滑当且仅当 $m$ 的最大素因子不超过 $B$；当 $B_1 >= 1$ 时，$m$ 为 $B_1$-幂光滑当且仅当 $m$ 整除 $op("lcm")(1, dots, B_1)$；当 $R$ 与 $e$ 均非零时，$e$ 为 $R$-根光滑当且仅当 $op("rad")(e)$ 整除 $R$。每个非零整数唯一地分解为 $R$-根光滑部分与同 $R$ 互素部分的乘积，也唯一地写成无平方因子核与一个平方数之积。

对有限素数集 $P$、界 $H$ 与实指数 $s$，有限欧拉乘积给出

$ sum_(e in cal(E)_P (H)) e^(-s) <= product_(p in P) sum_(j=0)^H (p^(-s))^j, $

而当 $s > 0$ 时右端可换成 $product_(p divides R) (1 - p^(-s))^(-1)$；特别地，$cal(E)(R, H)$ 上的平方根倒数和被同一乘积在 $s = 1/2$ 处控制。更精细的解析估计依赖除数函数 $tau$ 的矩，这些估计都是无条件的：$tau$ 次乘，对每个自然数 $k$ 有 $sum_(n=1)^M tau(n)^k / n <= (log M + 1)^(2^k)$，并且对任意 $epsilon > 0$ 存在显式常数 $C_epsilon$ 使 $tau(n) <= C_epsilon n^epsilon$。结合 $d / phi(d) = product_(p divides d) p/(p - 1)$ 与平方自由除数的欧拉展开，可得二阶矩 $sum_(d=1)^M tau(d)^2 d / phi(d)^2 <= C (log (M + 2))^4$，以及 Chebyshev–Mertens 型上界 $sum_(p <= M) (log p)/p <= log M + 2$ 与 $sum_(p <= M) 1/p <= log log M + 6$。

#theorem[Rankin 鞍点界][
设 $X >= 0$，$z >= 0$，$sigma > 0$。则

$ abs(cal(S)(X, z)) <= X^sigma product_(p <= floor(z)) (1 - p^(-sigma))^(-1). $

取鞍点指数 $sigma(z, u) = 1 - log(u + 2)/log z$，则当 $z >= 3$、$u >= 0$ 且 $u + 2 <= z^(1/4)$ 时，

$ abs(cal(S)(z^u, z)) <= e^30 z^u (log z)^3 exp(-u log (u + 2) + 3u), $

区间上光滑数倒数和的相应变体同样成立。
]
#proof[
将光滑数按其素因子分解展开成欧拉乘积，并用 $n^sigma$ 控制 $n <= X$ 的贡献；代入鞍点指数后，$sigma >= 3/4$ 处的乘积由素数倒数和的 Mertens 上界控制。
]

#definition[Dickman–de Bruijn 函数][
函数 $rho : bb(R) -> bb(R)$ 在 $u <= 1$ 时取值 $1$，在 $u > 1$ 时满足时滞微分方程

$ u rho'(u) = -rho(u - 1), $

它由逐段递归定义的阶段函数拼接而成。等价地，对 $u >= 1$ 有

$ rho(u) = 1 - integral_1^u rho(t - 1)/t dif t. $
]

函数 $rho$ 在 $bb(R)$ 上连续、处处为正，并且是 $1$-Lipschitz 的；$u rho(u)$ 在 $[1, infinity)$ 上严格递减。其衰减是超指数的：$rho(u) <= exp(-u log u + 2u)$，$rho(u) <= 1/(floor(u)!)$，而对 $u >= 2$ 有双向界

$ c (e/(2 u log u))^u <= rho(u) <= C (e^3/(u log u))^u. $

与之对偶的 Buchstab 函数 $omega(u) = sigma(u - 1)/u$ 满足 $u sigma'(u) = sigma(u - 1)$ 与 $u omega'(u) = omega(u - 1) - omega(u)$，并由 de Bruijn 卷积恒等式 $integral_0^u rho(t) sigma(u - t) dif t = u$ 与 $rho$ 相联系。由此可得总积分 $integral_0^infinity rho(u) dif u = e^gamma$、Laplace 变换 $integral_0^infinity rho(u) e^(-s u) dif u = e^(-E_1(s))/s$（$s > 0$），以及 $omega(u)$ 以指数速率收敛于 $e^(-gamma)$。

#theorem[光滑数计数的 Dickman–de Bruijn 渐近][
对每个固定的 $u >= 1$，

$ lim_(x -> infinity) abs(cal(S)(x, x^(1/u)))/x = rho(u). $

更定量地，存在绝对常数 $C > 0$，使得对所有实数 $x >= y >= 2$ 一致地有

$ abs(abs(cal(S)(x, y)) - x rho(log x / log y)) <= C x / log y. $
]
#proof[
利用光滑整数的素数幂赋值恒等式展开 $sum log n$，再结合 $rho$ 的时滞方程与上述衰减界归纳控制误差。
]

在小素数范围 $2 <= y <= sqrt(log x)$ 内，Ennola 主项

$ M(x, y) = (log x)^(pi(y)) / (pi(y)! product_(p <= y) log p) $

给出更精确的估计 $M(x, y) <= abs(cal(S)(x, y)) <= M(x, y) (1 + theta.alt(y)/log x)^(pi(y))$，其中 $theta.alt(y)$ 为 Chebyshev 函数。其证明依赖加权格点单纯形 $Delta_(bb(N))(w, T) = lr(\{ a in bb(N)^r | sum_i a_i w_i <= T \})$ 的双向体积界

$ T^r/(r! product_i w_i) <= abs(Delta_(bb(N))(w, T)) <= (T + sum_i w_i)^r/(r! product_i w_i), $

以及 $cal(S)(x, y)$ 与权为 $log p$（$p <= y$）的单纯形之间的计数恒等式。

Størmer 数是指使 $n^2 + 1$ 具有不小于 $2n$ 的素因子的正整数 $n$，这等价于 $n^2 + 1$ 不是 $(2n - 1)$-光滑数。若连续乘积 $r(r+1)$ 为 $B$-光滑数，令 $x = 2r + 1$，$D$ 与 $y$ 分别为 $4r(r+1)$ 的无平方因子核与平方部分，则 $x^2 - D y^2 = 1$，而 $D$ 仍为 $B$-光滑数；这样的 $D$ 恰有 $2^(pi(B))$ 个。

#remark[猜想与无条件结果][
Erdős 的二分光滑移位素数猜想断言：对任意非零整数 $a$ 及 $delta, eta > 0$，当 $x$ 充分大时，区间 $(x, 2x]$ 内满足 $p - a > 0$ 且 $p - a$ 为 $x^delta$-光滑的素数个数至少为 $x^(1 - eta)$；其累积形式由二分形式推出，而在 $a = 0$ 时不成立。Pomerance 猜想断言：对 $c in (0, 1)$，不超过 $x$ 且 $p - 1$ 为 $x^c$-光滑的素数个数渐近于 $rho(1/c) pi(x)$。Erdős 第 824 题断言：满足 $1 <= a < b < x$、互素且 $sigma_1(a) = sigma_1(b)$ 的有序整数对的个数 $h(x)$ 对充分大的 $x$ 满足 $h(x) > x^(2 - epsilon)$，这等价于 $lim_(x -> infinity) log h(x)/log x = 2$。Everest–Harman 猜想断言 Størmer 数的渐近密度为 $log 2$。无条件地，在固定的互素剩余类中，不超过 $Y$ 且 $q - 1$ 为 $Y^(23/50)$-光滑的素数 $q$ 构成正比例。
]

== 有理同余、Pochhammer 超同余与两平方和

本节先建立有理数的模同余与上升阶乘的算术基础，由此导出 Wolstenholme、Lehmer 与 Morley 的素数幂同余；随后讨论分圆扩张上的扰动同余、$q$-同余的显微镜下降与二次 $p$-进扩张，最后给出两平方和表示数的精确公式与圆问题估计。

#definition[有理数的模同余][
设 $M >= 1$。称 $x in bb(Q)$ 为 $M$-整的，若其既约分母与 $M$ 互素。对 $M$-整的 $x, y$，若 $x - y$ 的既约分母与 $M$ 互素且其分子被 $M$ 整除，则称 $x$ 与 $y$ 模 $M$ 同余，记作 $x equiv y mod M$。
]

同余关系与等式相容，模 $M$ 的剩余类可由 $a / b |-> (a mod M) (b mod M)^(-1)$ 计算：两个 $M$-整有理数模 $M$ 同余当且仅当其余数相同。对素数 $p$ 与 $m >= 1$，$x equiv y mod p^m$ 当且仅当 $x = y$ 或 $v_p(x - y) >= m$。$p$-整有理数构成 $bb(Q)$ 的子环 $bb(Z)_(p)$，其单位恰为非零且分子不被 $p$ 整除的元素；若 $u$ 为单位且 $p divides x - u$，则 $x$ 仍为单位。

上升阶乘定义为 $(a)_n = product_(j=0)^(n-1) (a + j)$，负整数阶由 $(a)_(-k) = ((a - k)_k)^(-1)$ 延拓。常用的闭式为 $(1/2)_n = (2n)! / (4^n n!)$ 与 $(1/4)_n (3/4)_n = (1/2)_(2n) / 2^(2n)$；当 $Gamma(a) != 0$ 时还有 $(a)_n = Gamma(a + n) / Gamma(a)$。对奇素数 $p$，$n <= (p - 1)/2$ 时 $(1/2)_n / n!$ 的 $p$-进赋值为零，而 $(p + 1)/2 <= n < p$ 时恰为 $1$，故此时 $((1/2)_n / n!)^3 equiv 0 mod p^3$。

#lemma[Pochhammer 扰动同余][
设 $R$ 为交换环，$zeta in R$。若对任意 $u, v in R$ 都有 $product_(r < m) (u + v zeta^r) = u^m - (-v)^m$，则对任意 $a, b in R$ 与 $k in bb(N)$，
$ t^m divides product_(r < m) (a + b zeta^r t)_k - ((a)_k)^m. $
]
#proof[把左边按 $t$ 的幂次展开；$t^j$ 的系数是关于 $zeta^r$ 的对称和，由假设的恒等式对 $j < m$ 为零。]

其特例包括：任意交换环中的二阶同余 $t^2 divides (a + b t)_k (a - b t)_k - ((a)_k)^2$；在含 $i^2 = -1$ 的环中，四重乘积 $(a + b t)_k (a - b t)_k (a + b i t)_k (a - b i t)_k$ 与 $((a)_k)^4$ 之差被 $t^4$ 整除；在 $1 + zeta + zeta^2 + zeta^3 + zeta^4 = 0$ 的环中，相应的五重乘积与 $((a)_k)^5$ 之差被 $t^5$ 整除，并且 $(1 + 2 zeta + 2 zeta^2)(1 + 2 zeta + 2 zeta^3)(1 + 2 zeta^2 + 2 zeta^3) = 5$。

首一多项式 $f in bb(Z)[X]$ 给出单射 $bb(Z)_(p)[X] / (f) arrow.r.hook bb(Q)[X] / (f)$，因而商环中 $p^m$ 对 $q in bb(Z)_(p)$ 的整除性下降到 $bb(Z)_(p)$。取 $f = X^2 + 1$ 与 $f = "Phi"_5 = X^4 + X^3 + X^2 + X + 1$，得到特征零的域 $bb(Q)(i)$ 与 $bb(Q)(zeta_5)$；在 $bb(Z)_(p)[i]$ 与 $bb(Z)_(p)[zeta_5]$ 中，模 $p$ 接近单位的元素仍为单位。在 $bb(Q)(i)$ 中 $b != 0$ 蕴含 $a + b i != 0$；在 $bb(Q)(zeta_5)$ 中，$(a_1, a_2, a_3) != (0, 0, 0)$ 蕴含 $a_0 + a_1 zeta + a_2 zeta^2 + a_3 zeta^3 != 0$。

#theorem[Wolstenholme、Lehmer 与 Morley 同余][
设 $p$ 为素数，$n = (p - 1)/2$，$H_m = sum_(k=1)^m 1/k$，$Q_p(a) = (a^(p-1) - 1)/p$。若 $p >= 5$，则
$ H_(p-1) equiv 0 mod p^2, quad binom(2p - 1, p - 1) equiv 1 mod p^3, quad (-1)^n binom(p - 1, n) equiv 4^(p-1) mod p^3. $
若 $p > 2$，则
$ 2^(p-1) equiv 1 - (p/2) H_n + (p^2/8) H_n^2 mod p^3, quad Q_p(2) equiv -(1/2) H_n + (p/8) H_n^2 mod p^2, $
并且
$ 2^(12n) equiv 1 - 3 p H_n + (9/2) p^2 H_n^2 mod p^3. $
]
#proof[将 $product_(i in s) (1 + p a_i)$ 模 $p^2$ 与模 $p^3$ 展开为对称多项式，再把 $1/k$ 与 $1/(p - k)$ 配对；Morley 同余由中心二项式系数的对称乘积展开得到。]

在 $p = 3$ 时，Wolstenholme 与 Morley 同余对模 $3^2$ 成立而对模 $3^3$ 不成立。

#theorem[中心阶乘比超同余][
对素数 $p >= 5$ 与 $n = (p - 1)/2$，
$ (6n + 1)! / ((3n)! (n!)^3) equiv p (1 - 3 p H_n + (9/2) p^2 H_n^2) equiv p 2^(12n) mod p^4. $
]
#proof[将阶乘比按 $p$ 的倍数分块，用对称乘积展开得到模 $p^4$ 的调和数展开，再代入 Lehmer 的十二次幂同余。]

在有理函数域 $bb(Q)(q)$ 中，对 $P in bb(Z)[q]$，称 $R = A_1 / A_2$（$A_1, A_2 in bb(Z)[q]$，$A_2 != 0$）为 $P$-整的，若 $A_2$ 与 $P$ 互素；若还有 $P divides A_1$，则称 $R$ 模 $P$ 为零，并据此定义模 $P$ 同余。分圆多项式 $"Phi"_n(q)$ 与 $q$ 以及 $1 - q^k$（$n divides.not k$）互素。

#proposition[显微镜下降与 $q -> 1$ 特化][
设关于 $a$ 的 Laurent 多项式 $F in bb(Z)[q, q^(-1)][a, a^(-1)]$ 被 $(T - q^n)(1 - q^n T)$ 整除，$D in bb(Z)[q]$ 非零且与 $"Phi"_n(q)$ 互素，则 $F(1) / D(q)$ 模 $"Phi"_n(q)^2$ 为零。若 $n = p$ 为素数，$R equiv S mod "Phi"_p(q)^2$ 且 $R - S = N / D$，$op("gcd")(abs(D(1)), p) = 1$，则 $N(1) / D(1) equiv 0 mod p^2$。
]
#proof[整环上对称的 Laurent 多项式在单位 $u$ 与 $u^(-1)$ 处同时消失，当且仅当它被 $(T - u)(1 - u T)$ 整除；令 $T = 1$ 得 $(1 - u)^2$ 的整除性，再由 $"Phi"_p(1) = p$ 得到特化。]

设 $a, b in bb(Z)$，二次代数由 $omega^2 = a + b omega$ 定义，判别式为 $b^2 + 4a$。若 $b^2 + 4a$ 是模 $p$ 的非平方剩余，则该二次代数模 $p$ 为域并满足 Frobenius 恒等式，$bb(Q)_p$ 上相应的二次代数为非分歧二次扩张，其整数环同构于 $bb(Z)_p[omega]$。此时赋值是两个坐标赋值的最小值，元素为单位当且仅当两坐标不同时被 $p$ 整除。有理二次代数中的 $M$-整性与模 $M$ 同余按坐标定义，$p$-整元素可提升到 $bb(Z)_p[omega]$，且 $x equiv y mod p^r$ 当且仅当提升之差被 $p^r$ 整除。$a = -1$、$b = 0$ 时得到高斯整数环及其到 $bb(C)$ 的嵌入。

#theorem[两平方和的表示数][
自然数 $n$ 是两个平方之和，当且仅当每个满足 $p equiv 3 mod 4$ 的素因子在 $n$ 中以偶数指数出现。若 $n > 0$ 是两个平方之和，记 $r_2(n)$ 为满足 $a^2 + b^2 = n$ 的有序整数对 $(a, b)$ 的个数，则
$ r_2(n) = 4 product_(p | n, p equiv 1 mod 4) (v_p(n) + 1). $
]
#proof[对素数幂逐一计算表示数，并利用 $r_2(n) / 4$ 在互素正整数上的乘法性。]

圆问题方面，对 $x >= 0$ 有
$ abs(sum_(n=0)^(floor(x)) r_2(n) - pi x) <= pi (sqrt(2) sqrt(x) + 1/2), $
特别地误差为 $O(sqrt(x))$；此外存在常数 $C > 0$ 使 $sum_(n <= x) r_2(n)^2 <= C x log x$ 且 $sum_(1 <= n <= x) r_2(n) / n <= C log x$。若集合 $A$ 的计数函数在 $x$ 充分大时至少为 $c x / sqrt(log x)$，而 $B_k subset A inter [2^k, 2^(k+1))$ 的元素个数为 $o(2^k / sqrt(k))$，则 $union.big_k B_k$ 在 $A$ 中相对密度为零；可数个零相对密度集合可对角化为一个零相对密度集合。

== 超越数：线性型、指数值与快速收敛级数

#definition[代数对数与对数线性型][设 $cal(L)$ 为 $bb(C)$ 中由代数数的全部复对数生成的 $bb(Q)$-线性子空间。对正实数 $alpha_i$ 与整数 $b_i$，称 $Lambda(alpha, b) = sum_i b_i log alpha_i$ 为对数线性型。]

指数函数在零点附近的估计 $abs(e^x - 1) <= e^{abs(x)} - 1$，以及 $abs(x) <= 1/2$ 时的 $abs(e^x - 1) <= 2 abs(x)$，把线性型的大小与乘法逼近 $abs(product_i alpha_i^{b_i} - 1)$ 互相转换。配合舍入误差估计与格基约化（$n$ 个指数的绝对值不超过 $X$ 时，平方距离与舍入偏差分别由 $n X^2$ 与 $(1 + n X)/2$ 控制），可得到线性型的有效 Baker 下界。

#theorem[Baker 定理][设 $lambda_1, dots, lambda_n in cal(L)$ 在 $bb(Q)$ 上线性无关。则 $1, lambda_1, dots, lambda_n$ 在代数数域 $overline(bb(Q))$ 上线性无关；特别地，任何非零的代数系数线性组合 $beta_0 + sum_i beta_i lambda_i$ 都是超越数。]

#proof[对线性无关元的个数作归纳。取整系数辅助函数 $F(z_0, dots, z_m) = sum_u p_u z_0^{u_0} product_(j < m) e^{u_(j+1) z_(j+1)}$，由数域上的 Siegel 引理选取非零系数，使其各阶混合偏导在整数对角点 $(l, dots, l)$ 上为零；清分母后用 Schwarz 引理把这些零点外推到一长串整数点，再由 Liouville 型估计迫使所有代数值为零，与系数的非零性矛盾。]

#corollary[Gelfond–Schneider 判据][设 $lambda_1, lambda_2 in cal(L)$ 且 $lambda_1 != 0$。则 $lambda_1, lambda_2$ 在 $bb(Q)$ 上线性无关，当且仅当 $lambda_2 slash lambda_1$ 是超越数。]

由此得到一系列经典超越数：$e^pi$、$2^{sqrt(2)}$、$sqrt(2)^{sqrt(2)}$ 皆超越；对代数数 $alpha != 0, 1$，$log alpha$ 超越；对非零代数数 $x$，$sin x$、$cos x$、$sinh x$、$tanh x$、$arctan x$ 皆超越；对不同的素数 $p != q$，$log q slash log p$ 超越；对正代数数 $alpha != 1$，$log alpha slash pi$ 超越。

#theorem[六指数定理][设 $x_0, x_1$ 与 $y_0, y_1, y_2$ 分别是 $bb(Q)$-线性无关的复数，则六个数 $e^{x_j y_k}$（$0 <= j < 2$，$0 <= k < 3$）中至少有一个是超越数。]

于是对任意无理实数 $beta$，$2^beta$、$3^beta$、$5^beta$ 中至少有一个超越。维数不可减小：$log 2$ 与 $1$、$log 3 slash log 2$、$log 5 slash log 2$ 的三个指数分别为 $2, 3, 5$。

线性无关性另有两个判别法。Nesterenko 判别法：若 $0 < alpha < 1 < beta$，整数 $p_(n,i)$ 满足 $lim_(n -> infinity) (1/n) log abs(sum_i p_(n,i) theta_i) = log alpha$ 且最终有 $abs(p_(n,i)) <= beta^n$，则 $theta_1, dots, theta_N$ 在 $bb(Q)$ 上线性无关；下界条件不可省去，Pell 幂给出了取等的情形。Hančl 判别法：若 $d$ 个有理级数 $sum_n b_(i,n)/a_(i,n)$ 满足超双指数增长条件，且对充分大的 $n$ 有 $a_(i,n) divides a_(0,n)$，则 $1$ 与这 $d$ 个级数在 $bb(Q)$ 上线性无关；取 $a_(0,n) = 2^{2^n}$、$b_(0,n) = 1$ 即得级数 $sum_n 2^{-2^n}$ 的无理性。

在定量方面，若 $I_n = u_n/D_n + v_n alpha$ 满足 $abs(I_n) approx e^{-c_0 n}$、$abs(v_n) <= e^{(c_1 + delta) n}$、$D_n <= e^{(c_2 + delta) n}$ 且 $c_2 < c_0$，则 $alpha$ 的无理度不超过 $(c_0 + c_1)/(c_0 - c_2)$；整系数线性型的情形给出 $1 + b/a$。由 Roth 定理，代数无理数满足指数 $2$ 的界。

#theorem[Apéry 定理][$zeta(3)$ 是无理数。]

#proof[Beukers 的三重积分
$ I_n = integral_0^1 integral_0^1 integral_0^1 frac(x^n (1-x)^n y^n (1-y)^n w^n (1-w)^n, (1 - (1 - x y) w)^{n+1}) dif w dif y dif x $
可写成 $I_n = u_n/op("lcm")(1, dots, n)^3 + v_n zeta(3)$，其中 $u_n, v_n in bb(Z)$，并且 $0 < I_n <= (1/4)(sqrt(2) - 1)^{4(n-1)}$。又 $op("lcm")(1, dots, n)^3 <= e^{(3+delta) n}$，故 $I_n$ 趋于零的速度快于分母的增长，若 $zeta(3)$ 为有理数则迫使 $u_n = v_n = 0$，矛盾。]

Mahler 测度方面，首一复多项式的 Mahler 测度等于 $1$ 当且仅当它的全部根落在闭单位圆盘内；对代数数，这等价于其全部共轭落在闭单位圆盘内。又若 $P_1$ 本原，$P_1 divides P_2 = Q(X^r)$，$r$ 为素数且 $op("deg")(P_1)^2 < r$，则 $M(P_1)^r <= M(P_2)$。Mahler 测度对乘积可乘、对倒数多项式不变，首一多项式的测度至少为 $1$；常数项与根的模的乘积均不超过测度。此外，若一个 $b$ 进制数字序列具有指数 $t > 1$ 的重复前缀条件，且重复段长度趋于无穷、长度比有界，则它所表示的实数是超越数。多点重数估计所需的扇形 Nilsson 类、形式展开、局部微分算子与留数计算亦已建立。

#remark[猜想][弱 Schanuel 猜想断言：$cal(L)$ 中任何 $bb(Q)$-线性无关的有限组在 $bb(Q)$ 上代数无关；它推出 Baker 定理与 Hermite–Lindemann 定理。Lang–Rohrlich 猜想断言：对整数 $q > 2$，$pi$ 与 $Gamma(a/q)$（$1 <= a < q$，$op("gcd")(a, q) = 1$）生成的域的超越次数至少为 $1 + phi.alt(q)/2$；在 $q = 2$ 时 $Gamma(1/2)^2 = pi$ 说明这一界不可再提高。]

== Mahler 函数、周期调和级数与指数矩阵

设 $R$ 为交换环，$q$ 为非零自然数。对 $R$ 上的形式幂级数 $M$，第 $i$ 个 $q$-Mahler 位移把 $X$ 换成 $X^(q^i)$，即把 $M(X)$ 变为 $M(X^(q^i))$。这些位移与系数同态交换，保持常数项，并且位移的复合对应于指数相加。

#definition[Mahler 方程与次数][给定多项式 $p_0, dots.h, p_d$，称 $M$ 满足一个 $d$ 阶 $q$-Mahler 方程，若 $p_0 != 0$、$p_d != 0$ 且 $sum_(i=0)^d p_i(X) M(X^(q^i)) = 0$。使 $M$ 满足某个正阶方程的最小阶数称为它的 Mahler 次数。]

与方程相联系的特征多项式是 $chi_p(T) = sum_(i=0)^d p_i(1) T^(d-i)$。当 $R$ 为整环时，同一个非零级数所满足的两个一阶方程满足交叉相乘关系 $p_0 q_1 = q_0 p_1$，因而由约去公因式后的方程算出的有理数 $lambda_q(M) = - p_1(1)/p_0(1)$ 与方程的选取无关，并且它是 $chi_p$ 的根。常级数 $1$ 的次数为 $1$，特征值为 $1$；几何级数的特征值为 $q$；Mahler 的稀疏级数 $sum_(k>=0) X^(2^k)$ 在底数 $2$ 下的精确次数为 $2$。

#theorem[Mahler 乘积的函数方程][设 $q >= 2$，$P$ 为 $R$ 上的多项式且 $P(0) = 1$。形式无穷乘积 $F(X) = product_(j>=0) (1 + (P - P(0))(X^(q^j)))$ 良定，常数项为 $1$，并满足 $F(X) = P(X) F(X^q)$；因此 $F$ 是一阶 $q$-Mahler 的，整系数时其一阶特征值为 $P(1)$。]
#proof[第 $j$ 个因子的非零项次数至少为 $q^j > j$，故乘积按系数收敛。取出第一个因子，并把其余因子中的 $X^(q^j)$ 改写为 $(X^q)^(q^(j-1))$，即得函数方程。]

若 $P$ 的各项次数都小于 $q$，则 $F$ 的第 $n$ 个系数等于 $P$ 在 $n$ 的各位 $q$ 进制数字上的系数之积。特别地，对有限数字集 $A$ 含 $0$，取缺失数字多项式 $P_A = sum_(a in A) X^a$，则 $F$ 的第 $n$ 个系数为 $1$ 当且仅当 $n$ 的每个 $q$ 进制数字都落在 $A$ 中。在实或复单位圆盘内，这个形式乘积收敛为解析函数 $F(z) = product_(j>=0) P(z^(q^j))$，并满足同一函数方程。

#theorem[径向渐近][设 $q >= 2$，$P$ 为实系数多项式，满足 $P(0) = 1$ 且在 $[0,1]$ 上严格为正。则当 $z$ 从左侧趋于 $1$ 时，$F(z)$ 与 $(1 - z)^(- log_q P(1))$ 同阶。]
#proof[函数 $t |-> log P(t)$ 在 $[0,1]$ 上是 Lipschitz 的。把它按 $q$ 进尺度分块求和，可得两侧的显式界，主项由指数求和给出。]

正性假设不可省。多项式 $1 - 5X + 6X^2$ 满足 $P(0) = 1$、$P(1) = 2$，但在 $1/2$ 与 $1/3$ 处变号；底数 $2$ 时相应的乘积在一列趋于 $1$ 的点上为零，并在另一些区间上取负值，故任何正的下界都不成立。

现在转向周期调和级数。设 $f$ 是周期为 $q > 1$、在一个周期上均值为零的复值序列。把级数按长度为 $q$ 的块分组后，每块的大小为平方反比阶，故所得级数绝对收敛，从而有序部分和收敛。

#theorem[Fourier–对数求值与零或超越][若 $f$ 的周期为 $q > 1$、均值为零且取代数值，则有序级数 $sum_(n>=1) f(n)/n$ 或者为零，或者超越。]
#proof[利用单位圆上的恒等式 $sum_(n>=1) z^n/n = - log(1 - z)$（$abs(z) = 1$，$z != 1$），把级数写成 $1 - zeta_q$ 的各次幂处主值对数的线性组合；非零的代数系数线性组合给出超越数。]

消失的情形由 Okada 判据刻画。记 $J$ 为模 $q$ 的单位代表元集合，$L$ 为满足 $1 < op("gcd")(r, q) < q$ 的代表元，$A(r, a)$ 为由光滑数上的合同指示函数给出的有理数。则级数为零当且仅当对每个 $a in J$ 都有 $f(a) + sum_(r in L) f(r) A(r, a) + f(q)/phi(q) = 0$；并且当 $k$ 与 $q$ 互素时，该消失性在把 $f(n)$ 换成 $f(k n)$ 后保持不变。判据中的权可由 Ko–Sun 引理计算：若 $d divides n$ 且 $op("gcd")(r, d) = 1$，则区间 $1 <= t <= n/d$ 中使 $op("gcd")(r + t d, n) = 1$ 的 $t$ 恰有 $phi(n)/phi(d)$ 个。若 $f$ 在 $q$ 的真因子所对应的代表元上为零且不恒为零，则级数非零，从而超越。

在部分分式方面，设 $Q$ 为有理系数多项式，无平方因子、在有理数域上完全分裂且根全落在 $[-1, 0)$ 内。经 Lagrange 部分分式分解后，$P(n)/Q(n)$ 的级数化为周期调和级数与一个有限修正项之和；它收敛当且仅当分子为零或分子次数不超过分母次数减 $2$。于是当 $P$ 的系数为代数数且级数收敛时，其和或者为零，或者超越。

最后设 $E$ 为加性特征，记 $cal(L)_E$ 为使 $E(l)$ 为代数数的 $l$ 所成的有理线性子空间。

#definition[指数矩阵性质][称 $E$ 具有 $(r times c)$-指数矩阵性质，若对任意在有理数域上线性无关的 $x_1, dots.h, x_r$ 与 $y_1, dots.h, y_c$，至少有一个 $E(x_j y_k)$ 超越。$(2 times 3)$ 的情形即六指数性质，$(2 times 2)$ 的情形即四指数猜想。]

#theorem[Schanuel 猜想的推论][若 $E$ 满足 Schanuel 预维数不等式，则 $cal(L)_E$ 中的有理线性无关族代数无关，从而 $E$ 具有 Baker 的非齐次线性对数性质、Lindemann–Weierstrass 定理的相应结论，以及所有 $r, c >= 2$ 的指数矩阵性质。]
#proof[预维数不等式给出 $n$ 个线性无关数及其指数所生成域的超越次数下界。分别把该族取在 $cal(L)_E$ 中、取为代数数的线性无关族、或取为乘积矩阵，即得各项结论。]

作为特例，若复指数满足 Schanuel 猜想，则 $e$ 与 $pi$ 代数无关。反过来，$(1 times 2)$ 的指数矩阵性质无条件地失败：取 $x = log 2$，并取 $y$ 的两个分量为 $1$ 与 $log 3 / log 2$，则对应的两个指数分别为 $2$ 与 $3$。

== 二幂分圆域的单位与有理 $S$-单位方程

设 $n >= 1$，$K_n = bb(Q)(zeta_(2^n))$，其中 $zeta_(2^n)$ 是本原 $2^n$ 次单位根，$K_n^+$ 为复共轭的不动域，即最大实子域。则 $[K_n : bb(Q)] = 2^(n-1)$，而当 $n >= 2$ 时 $[K_n^+ : bb(Q)] = 2^(n-2)$；$K_n^+$ 没有复无穷位，其无穷位全为实的。

#definition[实分圆单位][对 $K_n^+$ 的每个单位 $a$，定义 $xi_a = zeta^(-floor(a/2)) (1 - zeta^a)/(1 - zeta)$。由这些单位与挠单位生成的子群记为 $C_n^+$。]

#theorem[Sinnott 类数公式][对每个 $n$，$K_n^+$ 的类数等于 $C_n^+$ 在整数环单位群中的指数。]
#proof[将单位群沿实嵌入对角化，再用 Dedekind 群行列式把调节子行列式化为 Dirichlet $L$ 函数在 $1$ 处的值，最后与圆单位的生成元计数比较。]

挠单位群在 $K_n$ 中由 $zeta_(2^n)$ 生成，在 $K_n^+$ 中由 $-1$ 生成。Kummer 分解给出 $K_n$ 的整数环单位群是 $chevron.l zeta_(2^n) chevron.r$ 与 $K_n^+$ 的单位群的直积（Hasse 单位指数等于 $1$）。圆单位的结构更为精确：当 $n >= 3$ 时，令 $d_j = 1 + zeta^j + zeta^(-j)$，则 $C_n^+ = chevron.l -1 chevron.r times.o D(n)$，其中 $D(n)$ 由奇数指标的 $d_(2l+1)$ 生成，且这些生成元乘法独立；因此 $D(n)$ 中的 $k$ 次幂子群指数恰为 $k^(2^(n-2)-1)$。

实子域的整数环有两组方便的整基。Chebyshev 基 $1, s_1, dots.h, s_(2^(n-2)-1)$（其中 $s_j = zeta^j + zeta^(-j)$）是幂基，由 $s_1$ 生成；当 $n >= 3$ 时，$1, s_1, dots.h, s_(2^(n-3)), r_1, dots.h, r_(2^(n-3)-1)$（其中 $r_j = s_j + s_(2^(n-2)-j)$）也构成整基。模 $2$ 的商环中，由 $2$ 与各 $r_j$ 生成的理想是平方为零的理想，这为局部单位的研究提供了基础。

#lemma[模 $2$ 判别与 Aleev 局部单位][整数环中一个元素模 $2$ 为零当且仅当它在上述任一整基下的系数全为偶数；它模 $2$ 同余于 $1$ 当且仅当常数系数为奇数而其余为偶数。存在单射群同态，把模 $2$ 同余于 $1$ 的实单位映入整群环的规范化单位群。]

在单变量多项式环上，Hasse–Schmidt Wronskian 的整除性是 Mason–Stothers 型不等式的核心。若 $q^a$ 整除 $g$，则第 $j$ 个 Hasse 导数被 $q^(a-j)$ 整除；逐列应用可得 Wronskian 的整体整除界，从而给出 $k$ 项的广义 Mason–Stothers 不等式：零和、整体互素且张成维数为 $k-1$ 的 $k$ 个多项式，其根数（无平方根的次数）至少为各次数之和减去 $binom(k-1, 2)$。在 $k = 3$ 时即经典的 Mason–Stothers 不等式；特征零的假设与维数条件都不可省。

#definition[异常单位与团][环 $R$ 中元素 $u$ 称为异常单位，若 $u$ 与 $1 - u$ 都是单位。子集 $C$ 称为异常团，若任意两个不同元素之差是单位。]

异常单位与二元单位方程 $x + y = 1$ 的非退化解一一对应。三个变换 $u |-> 1 - u$、$u |-> u^(-1)$、$u |-> 1 - u^(-1)$ 生成 $S_3$ 在异常单位上的作用。异常团对环同态保持不变且同态在其上单射；直积分解给出 $E(R times S) = E(R) times E(S)$。有限域 $bb(F)_q$ 中恰有 $q - 2$ 个异常单位，$bb(Z)/p^k bb(Z)$ 中恰有 $p^(k-1)(p - 2)$ 个。$bb(Z)$ 没有异常单位，而 $bb(Q)$ 中 ${0, 1, 1/2}$ 构成一个三元异常团。

在有理数情形，令 $U_S$ 为由有限素数集 $S$ 中的素数生成的 $bb(Q)^times$ 子群。有理 $S$-单位方程 $x + y = 1$ 的解与约化互素的整三元组 $u + v = w$ 一一对应，其中 $|u|, |v|, |w|$ 只含 $S$ 中的素因子。

#theorem[非调和对称与二进分类][交换与反演两个对合生成解集上的 $S_3$ 作用，其轨道至多六个元素，且每个轨道中有一个代表满足 $0 < x <= 1/2 <= y < 1$。两个坐标的乘性 Weil 高度相差不超过因子 $2$。当 $S = emptyset$ 时方程无解；当 $S = {2}$ 时恰有三个解 $(1/2, 1/2)$、$(2, -1)$、$(-1, 2)$。]

非退化解的有限性可以用消失子和解的分解来刻画。每个消失子集都可分拆为极小的非退化零和块；解在补集上给出一个非退化非齐次解。子群 $Gamma subset F^times$ 具有有限的 $m$ 项非退化解，当且仅当它具有有限的 $(m+1)$ 项非退化齐次比值。特征 $p > 0$ 的有理函数域中，由 $X$ 与 $1 - X$ 生成的子群给出无穷多非退化解 $(X^(p^r), (1 - X)^(p^r))$，说明有限性在正特征下失效。

与 $S$-单位方程相关的是高元 $a b c$ 型猜想的质量不变量。对整数 $n$ 元组 $a$，令 $M(a) = max_i abs(a_i)$，$q(a) = log M(a) / log op("rad")(product_i a_i)$，并令集合质量为使"质量超过阈值的元素有限"的阈值的下确界。

#theorem[$n$-猜想与 $a b c$ 猜想][Browkin–Brzeziński 的容许集 $A(n)$ 由零和、满足子集和条件且整体互素的 $n$ 元组构成。对每个 $n >= 3$，其集合质量至少为 $2n - 5$；当 $n < 3$ 时集合质量为零。在 $n = 3$ 时，$3$-猜想与 Ramaekers 猜想均等价于经典的 $a b c$ 猜想。]

在数域一侧，$S$-调节子可以用显式高度界控制。对次数为 $d$ 的数域，次数不超过 $d$ 且 Mahler 测度不超过 $2$ 的代数数个数有仅依赖于 $d$ 的显式上界，从而非挠代数数的对数 Weil 高度有仅依赖于 $d$ 的正下界。把 Hadamard 不等式应用于 $S$-对数嵌入格，得到 $S$-调节子不超过各基本单位相对高度之积的 $2^(r+abs(S))$ 倍；结合 Minkowski 第二定理可得存在一组基本单位，其高度之积被 $S$-调节子控制，最终给出仅依赖于 $d$ 与秩 $t = r + abs(S)$ 的显式下界 $c(d)^t / t!$。

二幂分圆域上还有一类显式的 Padé 逼近。对 $(1 - z)^(1/3)$，存在次数不超过 $r$ 的整系数多项式 $P_r, Q_r$，使得 $P_r(z) - (1 - z)^(1/3) Q_r(z)$ 在 $z = 0$ 处至少 $2r + 1$ 阶消失，且 Wronskian 为 $z^(2r+1)$ 的非零整数倍。由此得到阿基米德界 $abs(P_r(z) - (1 - z)^(1/3) Q_r(z)) <= C^r z^(2r+1)$（$0 <= z <= 1/2$），以及对 $p != 3$ 与 $p = 3$ 的相应非阿基米德界。

== 黎曼 zeta 函数的矩与导数矩

设 $zeta$ 为黎曼 zeta 函数，$zeta'$ 为其导数，$rho = 1/2 + i gamma$ 遍历其非平凡零点。本节包含两条平行的路线：Soundararajan 与 Harper 在黎曼猜想下对临界线大值集测度及二进矩的上界，以及 Kirila 在黎曼猜想下对零点处导数离散矩的尖上界。

#definition[][大值集与平滑素数权]

对 $T > 0$ 与 $V > 0$，令
$ S(T,V) = lr(\{ t in [T, 2T] | abs(zeta(1/2 + i t)) >= op("exp") V \}) $
为临界线上的大值集；它是可测集，且随阈值 $V$ 增大而单调缩小。对 $x > 1$ 与 $1 <= p <= x$，Harper 平滑权定义为
$ w(x,p) = p^(-1/op("log") x) op("log")(x/p)/op("log") x $，
它满足 $0 <= w(x,p) <= 1$，并在 $p < x$ 时严格为正；Soundararajan 采用指数 $0.492/op("log") x$ 的变体。相应的素数 Dirichlet 多项式为
$ A(x,t) = sum_(p <= x) p^(-(1/2 + lambda/op("log") x + i t)) op("log")(x/p)/op("log") x $。

#lemma[][层蛋糕恒等式与高斯型积分估计]

设 $(X, mu)$ 为测度空间，$f$ 为其上的可测函数，$s$ 为有限测度的可测集。则对 $k > 0$，
$ integral_s op("exp")(2k f) dif mu = 2k integral_0^infinity op("exp")(2k V) mu(lr(\{ x in s : f(x) >= V \})) dif V $，
且右端的指数加权尾测度关于 $V$ 可积；又对 $a > 0$、$k >= 0$ 与任意 $c < d$，积分 $integral_c^d V op("exp")(2k V - a V^2) dif V$ 可由配方与高斯积分的显式值给出统一上界。

#proof[第一式由重积分交换次序得到；在 $[T,2T]$ 上取 $f = op("log") abs(zeta(1/2 + i t))$ 即得所需的分解。]

Harper 的二进分块还需要两条组合与解析输入。其一是素数倒数的区间估计：对 $2 <= y <= z$，
$ abs(sum_(y < p <= z) 1/p - op("log")(op("log") z / op("log") y)) <= 30/op("log") y $，
特别地在 $z <= y^20$ 时该和不超过 $10$。其二是余弦 Taylor 系数的对角估计：令
$ c_r(a,k) = sum_(u,v <= r,\ u - v = k) (a/2)^(u+v)/(u! v!) $，
则对 $0 <= a$ 有
$ sum_(k=-r)^r c_r(a,k) c_r(a,k+s) <= a^s/s! op("exp")(a^2) $；
把 $op("cos")(t op("log") p)$ 与 $op("cos")(2t op("log") p)$ 耦合之后，相应系数的平方和不超过 $op("exp")(a^2 + a^2 b + b^2)$。将这两者与 Dirichlet 多项式的均值定理结合，即得 $[T,2T]$ 上截断指数多项式
$ E_r(x) = sum_(k=0)^r x^k/k! $
乘以素数 Dirichlet 多项式的多块 $L^2$ 矩不等式；截断指数本身满足 $op("exp")(2x) <= (1 + 2 op("exp")(-r/2))^2 E_r(x)^2$（$abs(x) <= r/8$），而略去该修正因子时估计在 $r=1$、$x=1/8$ 处即已失效。

另一条输入来自围道方法。截断平滑 Perron 核
$ P(u,c,H) = 1/(2 pi) integral_(-H)^H u^(c + i y)/(c + i y)^2 dif y $
在 $u > 0$、$c > 0$、$H > 0$ 时满足 $abs(P(u,c,H) - max(0, op("log") u)) <= u^c/H$。把它代入矩形围道并从 $op("Re") z = 3$ 平移到 $op("Re") z = -(2M+1)$，越过负偶数处的单零点，即得 $-zeta'/zeta$ 的平滑 Perron 显式公式。在左半平面的竖直线与水平线段上，$zeta'/zeta$ 有统一的对数型上界 $O(op("log")(abs(op("Im") z) + 2M + 4))$，而在黎曼猜想下对 $op("Re") z >= 3/4$ 有 $abs(zeta'/zeta (z)) <= C op("log")(abs(op("Im") z) + 2)$。由此得到两个结论：黎曼猜想下素数平方尾和 $sum_(min(sqrt(x), op("log") T) < p <= sqrt(x)) p^(-(1 + 2 i t))$ 在 $2 <= x <= T^2$、$t in [T,2T]$ 上一致有界；以及对 $op("log") abs(zeta(1/2+i t))$ 的 Soundararajan–Harper 条件上界，其输入是 $lambda >= 0.492$ 时的不等式 $op("exp")(-lambda) - lambda - lambda^2/2 <= 0$ 与黎曼猜想下 $zeta$ 在 $op("Re") s > 1/2$（$s != 1$）处无零点。

最后，把 Stirling 上界 $n! <= e sqrt(n) (n/e)^n$ 与 $sum_(n <= N) 1/sqrt(n) <= 2 sqrt(N)$ 用于 $A(x,t)$ 的二进均值，得到其水平集的 Markov 尾界。

#theorem[][条件上尾测度界]

假设黎曼猜想成立。则存在绝对常数 $b_1, b_2, b_3 > 0$ 与 $T_0$，使得对 $T >= T_0$ 与 $V >= 3$，记 $L_2 = op("log") op("log") T$、$L_3 = op("log") L_2$，大值集 $S(T,V)$ 的测度在
$ 10 sqrt(L_2) <= V <= L_2 $、$ L_2 < V <= L_2 L_3 / 2 $、$ L_2 L_3 / 2 < V <= 2 op("log") T / L_2 $
三个区域上分别被只含 $b_1, b_2, b_3$ 与 $L_2, L_3$ 的显式指数型表达式控制。

#proof[在每个区域中取 $x = T^(c/V)$ 或 $x = T^(c/V^2)$ 型的截断参数，把大值集用 $op("Re") A(x,t)$ 的水平集覆盖，再对素数 Dirichlet 多项式应用 Stirling–Markov 估计与并集界。]

#theorem[][条件二进矩上界]

假设黎曼猜想成立。则对任意 $k >= 1$ 与 $s > 0$，存在常数 $D_3 > 0$ 与 $T_0$，使得对 $T >= T_0$，
$ integral_T^(2T) abs(zeta(1/2 + i t))^(2k) dif t <= D_3 T (op("log") T)^(k^2 + s) $。

#proof[由层蛋糕恒等式把矩分解为四个区域，逐区代入上尾测度界与高斯型积分估计。]

现在转向零点处的导数。记 $N(T)$ 为 $0 < gamma <= T$ 的零点个数（按重数计），并定义离散导数矩
$ M_k(T) = sum_(0 < gamma <= T) m(rho) abs(zeta'(rho))^(2k) $，
其中 $m(rho)$ 为零点重数；归一化形式为 $M_k(T)/N(T)$。Kirila 的分解取二进块指数
$ alpha_j(T) = 20^(j-1)/(op("log") op("log") T)^2 $
并以 $J = 1 + op("sup") lr(\{ j >= 1 | alpha_j(T) <= 10^(-M) \})$ 为截断指标；相应的对数平滑权与二进实 Dirichlet 多项式
$ P_(l,j)(t) = sum_(T^(alpha_(l-1)) < n <= T^(alpha_l)) w_j(n)/sqrt(n) n^(-i t) $
满足 $w_j(n) <= 1$，且当 $j <= J$ 时块长之和 $sum_(l=1)^j alpha_l(T) ceil(8 dot 10^(j-l)) <= 360 dot 10^(-M)$。分析输入还包括不同素因子个数的界
$ omega(n) <= op("log") n/op("log") op("log") n dot (1 + C/op("log") op("log") n) $、
对数 Dirichlet 级数的界 $sum_n (op("log") n)^i/n^sigma <= C/(sigma-1)^(i+1)$ 以及带权双线性 Dirichlet 多项式的均值定理。

#theorem[][Gonek–Landau 一致显式公式]

无条件地，对 $x > 1$ 与 $T >= 2$ 一致地有
$ sum_(0 < gamma <= T) x^rho = - T/(2 pi) Lambda(x) + O(x op("log")(2 x T) op("log") op("log")(3x) + op("log") x min(T, x/chevron.l x chevron.r) + op("log")(2T) min(T, 1/op("log") x)) $，
其中 $chevron.l x chevron.r$ 是 $x$ 到不等于 $x$ 的最近素数幂的距离；对互异自然数 $a$、$b$（$b >= 1$）有 $1/b <= chevron.l a/b chevron.r$。

#proof[把平滑 Perron 公式与 $zeta'/zeta$ 的 Hadamard 部分分式展开结合，并对 $x$ 靠近素数幂的情形单独处理。]

在黎曼猜想下，该公式给出二进零点指数和 $sum_(T < gamma <= 2T) (a/b)^(i gamma)$ 的一致界；对角情形 $a = b$ 时它精确等于 $N(2T) - N(T)$，而无条件地在 $a = b = 1$ 处该和的增长阶为 $T op("log") T/(2 pi)$，故 $O(T)$ 的界不成立。配合 Steinhaus 多面体上的 Parseval 恒等式（二元情形把 $L^2$ 范数平方化为互素对上的系数平方和，一元情形即正交性）与除数加权的 von Mangoldt 倒数估计，即得零点上的二元与一元离散 Dirichlet 多项式均值不等式。

#theorem[][Kirila 的离散导数矩上界]

假设黎曼猜想成立。则对每个实数 $k > 0$，归一化离散导数矩满足
$ M_k(T)/N(T) <= C (op("log") T)^(k(k+2)) $
（$T$ 充分大）；相应地有零点处 $abs(zeta'(rho))^2$ 的逐点条件上界，其中素数平方截断可取到 $op("log")(T/(2 pi))$，且未归一化的八次矩满足 $M_4(T) = O(T (op("log") T)^25)$。

#proof[以 Gonek–Landau 显式公式把 $zeta'(rho)$ 的平滑 Dirichlet 多项式逼近代入，再对二进块应用离散均值不等式与块长之和的界。]

指数 $k(k+2)$ 是尖锐的：在竖直线 $op("Re") s = 2$ 上，$abs(zeta'(2 + i n))^(2k)$ 的离散平均一致有界，不会以 $op("log") T$ 的幂次增长；而 $k = 0$ 时无条件地有 $M_0(T)/N(T) = 1$。

== 二次整数环、圆锥 zeta 函数与 zeta 零点

设 $d$ 为整数，记 $bb(Z)[sqrt(d)] = bb(Z) + bb(Z) sqrt(d)$。对 $z = x + y sqrt(d)$，共轭为 $overline(z) = x - y sqrt(d)$，范数为 $N(z) = z overline(z) = x^2 - d y^2$。取 $d = -1$ 得高斯整数环 $bb(Z)[i]$；当 $d < 0$ 且 $d - 1$ 被 $4$ 整除时，由 $omega_d = (1 + sqrt(d)) / 2$ 生成的极大序 $bb(Z)[omega_d]$ 是 $bb(Q)(sqrt(d))$ 的整数环。

#definition[二次环的单位与不可约元][在判别式非正的二次环中，$z$ 是单位当且仅当 $N(z) = 1$；范数为素数的元素必为不可约元。]

高斯整数环中，每个元素都有以 $1 + i$ 为底的有限展开 $z = sum_(k=0)^n delta_(n-k) (1+i)^k$，数字取自 $lr(\{0, 1, -1, i, -i\})$，且任意两个相邻的非零数字之间全为零，后一个恰为前一个的 $-i$ 倍。赋值 $v_(1+i)$ 在非零乘积上可加。取最近整数的除法给出余数 $r = a - q b$，满足 $2 N(r) <= N(b)$ 与 $2 ell_infinity(r) <= ell_1(b)$，当 $1 + i$ 不整除 $b$ 时后一不等式严格成立。

#theorem[范数欧几里得整环][高斯整数环关于范数是欧几里得整环，其 Motzkin 函数满足 $phi(z) <= N(z)$。对 $d < 0$，$bb(Z)[sqrt(d)]$ 是唯一分解整环当且仅当 $d = -1$ 或 $d = -2$；极大序 $bb(Z)[omega_d]$ 在 $d in lr(\{-1, -2, -3, -7, -11\})$ 时是唯一分解整环。]

#proof[把商的两个坐标分别取最近整数，余数落在范数至多为 $N(b) / 2$ 的格点区域；唯一分解性由欧几里得除法得到，而非唯一分解的各情形由小素数的不可约性给出。]

记 $r_2(n)$ 为范数等于 $n$ 的高斯整数个数，$chi_4$ 为模 $4$ 的非主特征。

#theorem[Jacobi 两平方公式][对每个非零自然数 $n$，有 $r_2(n) = 4 sum_(d divides n) chi_4(d)$。]

#proof[在高斯整数环中作唯一分解：$1 + i$ 的分歧与因子 $2$ 的作用相抵，模 $4$ 余 $3$ 的素数贡献为零，模 $4$ 余 $1$ 的素数每升一次幂使表示数增加 $4$。]

高斯除数个数满足 $tau_(bb(Z)[i])(n) <= 4 tau(N(n))^2$，并有 $tau_(bb(Z)[i])(n) = O_(epsilon)(N(n)^epsilon)$。高斯素数计数函数满足 $pi_(bb(Z)[i])(x) tilde.eq 4 x / log x$（$x -> infinity$），在二进壳层上相应为 $2 x / log x$。艾森斯坦整数环是范数欧几里得整环，其中 $3 = - omega^2 (1 + omega)^2$ 分歧，模 $3$ 余 $2$ 的有理素数仍为素元，模 $3$ 余 $1$ 的素数分裂为共轭的一对；于是 $a^2 + a b + b^2 = n$ 有解当且仅当每个模 $3$ 余 $2$ 的素数在 $n$ 中以偶次幂出现，此时解数为 $6 product_(p equiv 1 thin (3)) (v_p(n) + 1)$。

实二次情形由符号 Pell 方程 $x^2 - d y^2 = 1$ 或 $x^2 - d y^2 = -1$（$d >= 2$ 非平方）刻画，它与 $bb(Z)[sqrt(d)]$ 的单位群一一对应。

#proposition[符号 Pell 方程的正解][设 $delta = x_1 + y_1 sqrt(d) > 1$ 是范数为 $1$ 或 $-1$ 的最小正单位，则 $delta >= 1 + sqrt(2)$，且 $(x, y)$ 为正解当且仅当 $x + y sqrt(d) = delta^k$（$k >= 1$）。]

#proof[对正解作基本域下降：乘以 $delta^(-1)$ 仍得解，直至落入一个有限区间；再用 $delta$ 与其共轭之积为 $1$ 或 $-1$ 得到阿基米德估计 $abs(2 x_k - delta^k) = delta^(-k)$。]

广义 Pell 方程 $x^2 - d y^2 = C$ 的正解由范数为 $1$ 的单位生成的轨道给出，基本域下降给出完整参数化，而轨道模任意整数是周期的。基本单位的对数 Weil 高为 $frac(1,2) log delta$；由 $m^2 - d n^2 = 4$ 或 $-4$ 的最小正解给出的调整子 $R_d$ 满足 $R_d > frac(1,2) log d - log 2$。

虚二次序的非唯一分解性由 Euler–Rabinowitsch 多项式 $e_d(k) = k^2 + k + (1 - d) / 4$ 刻画。若 $d < -3$ 且极大序是唯一分解整环，则凡满足 $e_d(k) < ((1 - d) / 4)^2$ 的 $k$ 都使 $e_d(k)$ 为素数；反之，若有素数 $0 < p < (1 - d) / 4$ 整除某个 $e_d(k)$，该序便不是唯一分解整环。由此，$d < -7$ 且 $d - 1$ 被 $8$ 整除时极大序不是唯一分解整环；九个 Heegner 数给出相应的素数生成区间，十八个类数为 $2$ 的判别式亦均非唯一分解整环。

Apéry 数 $A_n = sum_(k=0)^n binom(n, k)^2 binom(n+k, k)^2$ 恒为正，相邻比满足 $A_(n+1) <= 34 A_n$，故 $A_n <= 34^n$；该序列在 $bb(Q)$ 上不是超几何的。其生成函数 $F_A(z) = sum_(n>=0) A_n z^n$ 在 $abs(z) < 1 / 34$ 上实解析，并满足三阶 Picard–Fuchs 方程 $ (1 - 34 z + z^2) theta^3 F_A = (51 z - 3 z^2) theta^2 F_A + (27 z - 3 z^2) theta F_A + (5 z - z^2) F_A $，其中 $theta f(z) = z f'(z)$。由此得到 Chan–Zudilin 级数 $ sum_(n=0)^infinity A_n (8 n + 4 - sqrt(6)) (5 - 2 sqrt(6))^(2n+1) = frac(1, pi sqrt(2)) $。Almkvist–Guillera 的黄金比超几何级数各项为正且绝对收敛，其和猜想等于 $3 / pi^2$，而形式共轭级数发散。

Shintani 圆锥 zeta 函数由 Bernoulli 核 $phi_-(u) = u / (e^u - 1)$ 与 $phi_+(u) = phi_-(u) + u$ 的乘积经 Mellin 变换得到。

#theorem[Shintani 圆锥 zeta 函数][对 $alpha, beta > 0$，二重 Dirichlet 级数 $Z(s; alpha, beta) = sum_(p=1)^infinity sum_(q=0)^infinity ((p + q alpha)(p + q beta))^(-s)$ 在 $s$ 的实部大于 $1$ 时收敛，并可解析延拓到去掉 $1$、$1/2$、$-1/2$ 的半平面 $lr(\{ s | Re s > -3/2 \})$；在 $s = -1$ 处它取由 $alpha, beta$ 的有理系数三次式给出的闭值。]

#proof[对圆锥核在原点附近作任意阶 Bernoulli 展开，用小参数下的一致余项界与大参数下的指数衰减作 Mellin 正则化；$s = -1$ 处的值由前几阶系数直接算出。]

与之相配，模 $4m$ 的二次同余解数 $N_D(m)$ 对互素的自变量可乘，且当 $D$ 为基本判别式时 $sum_(d divides n) chi_D(d) = sum_(g^2 divides n) N_D(n / g^2)$。对正的非平方判别式，Zagier 约化形式构成有限集，其上的有限伸缩和在 $s = -1$ 处给出相应恒等式，并给出同一除数和按约化形式的分解。

最后考虑 zeta 函数的零点。记 $N(T)$ 为虚部在 $(0, T]$ 内的零点个数，按重数计，并令 $L(T) = log T / (2 pi)$。

#theorem[Riemann–von Mangoldt 公式][对 $T >= 10$，有 $N(T) = frac(T, 2 pi) log frac(T, 2 pi e) + frac(7, 8) + S(T) + R(T)$，其中 $S(T)$ 是沿临界线的右连续辐角函数，$abs(R(T)) < frac(5, pi T)$，且 $abs(S(T)) <= 4 log T + 20$。]

#proof[把 $N(T)$ 写成 $theta(T) / pi + 1 + S(T)$，再用 Stirling 公式把光滑主项的余项估计到 $O(T^(-1))$；$S(T)$ 的界由对数导数的水平积分得到。]

零点关于 $s arrow.r 1 - overline(s)$ 的对称性保持重数，并在同一高度上把临界线外的零点两两配对。设 $P(T)$ 为同高度零点的配对计数，则 $N^*(T) + N^*_(beta != 1/2)(T) <= P(T)$ 且 $2 N(T) - P(T) <= N_(s,0)(T)$；若 $P(T) tilde.eq T L(T)$，则几乎所有零点都是简单的且落在临界线上。Montgomery–Vaughan 的加权 Hilbert 不等式给出收敛 Dirichlet 级数在短区间上的均方估计；在黎曼猜想下，它进一步给出 $psi(u) = u + O(u^(1/2) log^2 (2 u))$ 以及二阶 von Mangoldt 和的相应渐近。

== 伯努利多项式的对偶恒等式与托德分母

设 $R$ 为交换 $bb(Q)$-代数。记 $B_n(x)$ 为伯努利多项式，$B_n = B_n(0)$ 为伯努利数，$E_n(x)$ 为欧拉多项式，$E_n = E_n(0)$ 为欧拉数。影子求值给出两类 $R$-线性泛函：均匀影子泛函 $cal(L)_U$ 满足 $cal(L)_U(Q') = Q(1) - Q(0)$，其中 $Q in R[X]$；以 $z in R$ 为中心的欧拉影子泛函 $cal(L)_(E, z)$ 由 $cal(L)_(E, z)(X^n) = E_n(z)$ 唯一确定，特别地把常数多项式 $c$ 映为 $c$。把 $cal(L)_U$ 作用于 $X^k (1-X)^ell$ 得 Beta 型求值
$ cal(L)_U(X^k (1-X)^ell) = frac(1, ((k+ell+1) binom(k+ell, k))) $；
展开 $(1-X)^ell$ 后，它等价于组合恒等式
$ sum_(j=0)^ell binom(ell, j) frac((-1)^j, k+j+1) = frac(1, ((k+ell+1) binom(k+ell, k))) $。

伯努利多项式在整数位移下的行为由前向差分控制。

#lemma[整位移恒等式][对任意 $n in bb(N)$ 与 $x in R$，有 $B_n(1+x) = B_n(x) + n x^(n-1)$；更一般地，对 $d in bb(N)$，
$ B_n(x+d) - B_n(x) = n sum_(k=0)^(d-1) (x+k)^(n-1) $。]

迭代前向差分即得一般位移公式。再结合由生成函数得到的反射对称 $B_n(1-x) = (-1)^n B_n(x)$，可以推出半值公式 $B_n(1/2) = (2/2^n - 1) B_n$，以及 $r in bb(Z)$ 时带符号的整位移公式：此时 $B_n(x+r) - B_n(x)$ 仍是 $n$ 乘以相应整数区间上 $(x+k)^(n-1)$ 的和。

#theorem[Sun 对偶恒等式][设 $x, y, z in R$ 满足 $x+y+z=1$。则对任意 $k, ell in bb(N)$，存在一条系数只依赖于 $k, ell$ 的有理系数组合恒等式，把 $x, y, z$ 三点处的伯努利多项式的乘积之和与另一个伯努利多项式的值联系起来；取对称中点即得该恒等式的中点对称特例。]

#proof[将伯努利多项式的生成函数作三重乘积并比较 $t$ 的幂次，再用整位移恒等式整理，即得所需恒等式；中点特例只是代入 $x + y = 1$。]

双侧 Faulhaber 公式是整位移恒等式的求和形式，它允许位移参数取负整数。

#theorem[双侧 Faulhaber 公式][对任意 $N in bb(Z)$、$m in bb(N)$ 与 $w in R$，成立双侧伯努利–Faulhaber 多项式恒等式，把整数区间两侧的幂和与伯努利多项式的值联系起来。其幂和特例断言：当 $m, n in bb(N)$ 且 $n >= 1$ 时，对称幂和 $sum_(j=0)^n j^m (n-j)^m$ 可写成伯努利多项式的闭式。]

#proof[对整位移恒等式在整数区间上逐项累加并作望远镜消去，再按 $N$ 的符号分两种情形整理，即得双侧公式。]

在欧拉一侧，中点型的二项式和 $sum_(k=0)^m binom(m, k) E_(m+k)(0)$ 可用经典欧拉数 $E_(2k)$ 表示；相应的半整数特例把伯努利数除以 $2$ 的幂所得的和与欧拉数联系起来。例如 $m = 2$、$n = 5$ 时，对称幂和为 $1^2 4^2 + 2^2 3^2 + 3^2 2^2 + 4^2 1^2 = 104$；双侧恒等式在 $N = -2$、$m = 2$、$w = 3/5$ 处两边同为 $-416723/500000$。

下面转向整除性。整数二项式系数可延拓到负整数上指标。

#definition[广义二项式系数与多指标][对 $r in bb(Z)$ 与 $k in bb(N)$，定义广义二项式系数 $binom(r, k)$。对多重指标 $bold(m) = (m_1, dots, m_n)$，记其总次数为 $abs(bold(m)) = sum_i m_i$，并记多指标单项式为 $bold(x)^(bold(m)) = product_i x_i^(m_i)$。]

广义二项式系数满足递推 $(k+1) binom(r, k+1) = (r-k) binom(r, k)$ 与取负公式 $binom(-r, k) = (-1)^k binom(r+k-1, k)$；当 $r < k$（$r in bb(N)$）时它为零，在特征零的域上则由下降阶乘公式 $binom(r, k) = frac(1, k!) product_(i=0)^(k-1) (r-i)$ 给出。例如 $binom(-3, 2) = 6$ 而 $binom(2, 3) = 0$。

#theorem[von Staudt–Clausen 定理][对任意素数 $p$ 与 $k >= 1$，有
$ p divides "den"(B_(2k)) <=> (p-1) divides 2k $。
因此 $B_(2k)$ 的分母无平方因子，并且等于所有满足 $(p-1) divides 2k$ 的素数 $p$ 之积。]

特别地，每个偶数指标的伯努利数 $B_(2k)$ 都不为零，其分母被 $2$ 整除，而每个非零伯努利数的分子都是奇数。托德系数是伯努利数的有理组合，其分母的公倍数由上述素数整除条件控制。

#theorem[托德分母的稳定化][记 $d_(N, n)$ 为使所有 $n$ 维、权为 $N$ 的多指标托德系数 $upright("td")(bold(r))$ 同时为整数的最小正整数，并置
$ T_N = product_(p <= N+1) p^(floor(N/(p-1))) $。
则对 $m <= n$ 有 $d_(N, m) divides d_(N, n)$，恒有 $d_(N, n) divides T_N$；当 $N <= n$ 时 $d_(N, n) = T_N$，特别地 $d_(n, n) = T_n$。]

#proof[对每个素数比较托德系数的 $p$-进赋值并应用 von Staudt–Clausen 定理，即得整除性与上界；稳定化由上界与反向估计同时成立得到。]

整性判别是：$d_(N, n) divides d$ 当且仅当对每个权为 $N$ 的多指标 $bold(r)$ 都有 $d dot.c upright("td")(bold(r)) in bb(Z)$。关于 $2$ 的幂，当 $k <= N$ 且 $k <= n$ 时有 $2^k d_(N-k, n-k) divides d_(N, n)$，唯一例外是 $n = k = 1$ 而 $N >= 3$ 为奇数，此时 $d_(3, 1) = 1$（因为 $B_3 = 0$）。每个非零多指标托德系数的分子都是奇数。数值上，$d_(2, 2) = 12$、$d_(6, 6) = 60480$、$d_(8, 8) = 3628800$、$d_(10, 10) = 479001600$，以及
$ d_(12, 3) = 2^12 3^6 5^3 7^2 11 13 = 2615348736000 $；
因此 $6$ 不足以清去二维、权为 $2$ 的全部托德分母。

== 循环三次 Thue 方程与 2 的幂 Lebesgue–Nagell 方程

设 $theta$ 满足 $theta^3 - 3 theta - 1 = 0$，并令 $cal(O) = bb(Z)[theta] = bb(Z)[t]\/(t^3 - 3 t - 1)$ 为相应的循环三次整环。多项式 $t^3 - 3 t - 1$ 的三个根 $theta, theta', theta''$ 互为共轭，其和为零、两两之积之和为 $-3$、之积为 $1$； Galois 群由根的轮换生成，阶为 $3$。元素 $x - y theta$ 的范数是它的三个共轭之积，展开后恰为
$ x^3 - 3 x y^2 - y^3 $ .
因此 $x^3 - 3 x y^2 - y^3 = 1$ 等价于 $x - y theta$ 为 $cal(O)$ 中的单位，这是一个三次域中的范数方程，称为循环三次 Thue 方程。

#theorem[Ljunggren–Tzanakis 三次 Thue 方程][整数对 $(x, y) in bb(Z)^2$ 满足 $x^3 - 3 x y^2 - y^3 = 1$，当且仅当
$ (x, y) in lr(\{ (1, 0), (0, -1), (-1, 1), (2, 1), (-3, 2), (1, -3) \}) $ .]

#proof[把方程看作 $cal(O)$ 中范数等于 $1$ 的条件后，问题化为确定这样的元素。先由共轭嵌入给出解的绝对值界，再把界内的候选归并为有限类逐一验证，即得全部解。]

这一结果给出两个二次–三次方程的完整解集。代入 $x = 2 u + 1$ 可把 $x^2 + 3 = 4 y^3$ 化为 $u^2 + u + 1 = v^3$（取 $v = y$），而方程 $u^2 - u + 1 = v^3$ 的解由 $u arrow.r -u$ 得到；所以只需解出其中一个方程。

#corollary[二次–三次方程的解集][方程 $u^2 + u + 1 = v^3$ 的全部整数解为
$ (u, v) in lr(\{ (-19, 7), (-1, 1), (0, 1), (18, 7) \}) $ ；
方程 $x^2 + 3 = 4 y^3$ 的全部整数解为
$ (x, y) in lr(\{ (1, 1), (-1, 1), (37, 7), (-37, 7) \}) $ .]

#proof[由上一定理分别导出两个方程的解，再经上述代换互相转换；$u^2 - u + 1 = v^3$ 的情形由 $u arrow.r -u$ 的对称性得到。]

另一类问题是 2 的幂 Lebesgue–Nagell 方程 $x^2 + 2^k = y^n$，其中 $x, k, y, n$ 为自然数，并要求 $x >= 1$、$n >= 3$ 与 $op("gcd")(x, 2^k) = 1$；以及 Pell 幂方程 $x^2 + 1 = 2 y^n$。两者的共同特征是左端为平方加上一个形状固定的项，指数只出现在右端，因而处理方式随指数的形状而变：指数为合数时，先取它的素因子或平方因子，把方程约化为素指数情形或偶指数情形，再分别求解。先记录一个不含 $2$ 的幂的经典起点，它说明平方加一不可能是高次幂。

#theorem[Lebesgue 不可能定理][对自然数 $x, y, n$，若 $x >= 1$ 且 $n >= 2$，则 $x^2 + 1 != y^n$。]

#proof[偶指数情形由平方差分解直接排除，一般情形归结为素指数情形，并利用 $x^2 + 1$ 的因子分解排除其余可能。]

对 2 的幂情形，完整的结论如下。

#theorem[2 的幂 Lebesgue–Nagell 方程的完整分类][设 $x, k, y, n$ 为自然数，$x >= 1$，$n >= 3$，且 $op("gcd")(x, 2^k) = 1$。则 $x^2 + 2^k = y^n$ 成立当且仅当
$ (x, k, y, n) in lr(\{ (5, 1, 3, 3), (11, 2, 5, 3), (7, 5, 3, 4) \}) $ .]

#proof[证明按指数 $n$ 的形状分情形：$n$ 为偶数时由平方差分解得到唯一解；$n = 3$ 时化为有限个三次方程逐一求解；其余情形归结为素指数 $p >= 5$，再按 $k$ 的奇偶分别处理。合并各情形即得结论。]

分类的证明按指数 $n$ 的形状分成三种情形，每种情形各有独立的结论。偶指数情形 $x^2 + 2^k = y^(2 m)$（$m >= 2$）只有 $(x, k, y, m) = (7, 5, 3, 2)$ 一个解；三次情形 $x^2 + 2^k = y^3$ 只有 $(x, k, y) = (5, 1, 3)$ 与 $(11, 2, 5)$。当 $p equiv 1 mod 4$ 为素数、$a >= 1$ 且 $x$ 为奇数时，$x^2 + 2^(2 a) = y^p$ 无解；素指数 $p >= 5$ 的其余情形由奇数位移与偶数位移（$p equiv 3 mod 4$）的相应定理及其变体给出。若只考虑偶数位移，即 $x$ 为奇数、$a >= 1$、$n >= 3$ 的方程 $x^2 + 2^(2 a) = y^n$，则唯一的解是 $(x, a, y, n) = (11, 1, 5, 3)$。

#theorem[Pell 幂方程的完整分类][设 $x, y, n$ 为自然数，$n >= 3$。则 $x^2 + 1 = 2 y^n$ 成立当且仅当 $(x, y) = (1, 1)$，或 $(x, y, n) = (239, 13, 4)$。]

#proof[$n = 3$ 时只有平凡解；$n = 4$ 时由四次 Pell 幂定理得到 $(1, 1)$ 与 $(239, 13)$；$n$ 含有素因子 $p >= 5$ 时，由相应的素指数定理排除。]

Pell 幂方程的各项情形各有独立结论：$n = 3$ 时 $x^2 + 1 = 2 y^3$ 只有 $(x, y) = (1, 1)$；$n = 4$ 时 $x^2 + 1 = 2 y^4$ 的解是 $(1, 1)$ 与 $(239, 13)$；对素数 $p >= 5$，方程 $x^2 + 1 = 2 y^p$ 仅有 $x = y = 1$。特别地，$x = y = 1$ 出现在每个指数上，而 $239^2 + 1 = 2 dot 13^4$ 是唯一非平凡的解。

#remark[条件的必要性][上述分类中的三个限制不可减弱：$(x, k, y, n) = (0, 0, 1, 3)$ 说明 $x >= 1$ 不可去掉；$(2, 2, 2, 3)$ 说明 $op("gcd")(x, 2^k) = 1$ 不可去掉；$(3, 4, 5, 2)$ 说明 $n >= 3$ 不能减弱为 $n >= 2$。同样，$(x, y, n) = (7, 5, 2)$ 满足 $7^2 + 1 = 2 dot 5^2$，故 Pell 幂方程中 $n >= 3$ 也是必要的。]

== 指数和的估计：差分、特征和与稳相法

记 $e(t) = op("exp")(2 pi i t)$，并记 $norm(t)$ 为 $t$ 到最近整数的距离。设 $F$ 为有限域，$abs(F)$ 为其元素个数。对自然数 $n$，$n$ 次幂子群 $P_n = lr(\{ u^n | u in F^* \})$ 是 $F^*$ 的子群，它在 $F$ 中的像仍记作 $P_n$。总有 $abs(P_n) = (abs(F) - 1) / gcd(abs(F) - 1, n)$；当 $n$ 整除 $abs(F) - 1$ 时，$abs(P_n) = (abs(F) - 1) / n$，且每个 $g in P_n$ 在 $F$ 中恰有 $n$ 个 $n$ 次根。若 $K$ 是 $F$ 的子域，则 $abs(K) - 1$ 整除 $abs(F) - 1$，而 $P_n inter K$ 的基数可精确表出，其表达式中出现 $n$ 与 $(abs(F) - 1) / (abs(K) - 1)$ 的最大公因子。

#theorem[幂 Gauss 和的分解][
设 $psi$ 为 $F$ 上的加法特征，$n$ 为 $abs(F) - 1$ 的正因子。则
$ sum_(x in F) psi(x^n) = 1 + n sum_(g in P_n) psi(g) $，
从而 $ norm(sum_(x in F) psi(x^n)) <= 1 + n norm(sum_(g in P_n) psi(g)) $。
当 $psi$ 非平凡时，把这一分解与 $P_n$ 上加法能量的估计相结合，可得 Konyagin 型的界。
]

差分法不限于有限域。对复数列 $xi$ 与位移 $h$，记 $Delta_h xi (m) = xi(m+h) - xi(m)$。

#theorem[Weyl–van der Corput 差分不等式][
设复数列 $xi(m)$ 支撑在 $(a, a+M] inter bb(Z)$ 上，$H >= 1$。则
$ abs(sum_(a < m <= a + M) xi(m))^2 <= (M + H) / H sum_(abs(h) < H) abs(sum_(a < m <= a + M - h) xi(m+h) overline(xi(m))) $。
分离 $h = 0$ 的对角项并把 $h$ 与 $-h$ 配对，即得实部折叠形式；该不等式也可直接用于自然数区间而不需要任何支撑条件。
]

#proof[
按位移把平方展开为 $xi(m+h) overline(xi(m))$ 的双重和，再用 Cauchy–Schwarz 不等式控制每个位移对应的和。
]

迭代这一不等式即可处理多项式相位。沿位移组 $(h_1, dots, h_r)$ 作 $r$ 次前向差分后，次数不超过 $d$ 的多项式的主项变为 $d! / (d - r)!$ 与 $product_i h_i$ 及 $d$ 次项系数之积；当 $r = d$ 时所得函数是常数 $d! (product_i h_i) P_d$。差分后的和式落在收缩的整数区间上，其长度仍不超过原区间的长度，最终归约为线性指数和，其精确界为
$ B(N, t) = cases(N & "若" norm(t) = 0, min(N, 1 / (2 norm(t))) & "否则") $。
对互素有理逼近，可在每个长度为 $q$ 的块上估计 $norm(alpha j)$ 的倒数和。

#theorem[Montgomery–Weyl 不等式][
设 $P$ 为次数不超过 $d$（$d >= 2$）的实系数多项式，$P_d$ 为其 $d$ 次项系数。若互素整数 $p, q$ 满足 $q >= 1$ 且 $abs(P_d - p / q) <= 1 / q^2$，则对任意 $epsilon > 0$ 存在只依赖于 $d$ 与 $epsilon$ 的常数 $C$，使得
$ norm(sum_(0 <= j < N) e(P(j))) <= C N^(1 + epsilon) (1 / q + 1 / N + q / N^d)^(1 / 2^(d - 1)) $。
]
把位移元组按坐标乘积分组，每个纤维的个数由因子数函数控制，上界为 $tau(m)^(r-1)$，于是对位移求和的权重可用 $tau$ 的幂级数控制；由此得到上述不等式及其对 $N <= q <= N^(d-1)$ 与小弧情形的特例。

有限域上的特征和由曲线的 Riemann 假设控制。

#theorem[有限域上的 Weil 型界][
设 $F$ 为特征不为 $2$ 的有限域，$chi$ 为其二次特征，$f$ 为正次数多项式。若 $f$ 的首一化不是平方，则
$ abs(sum_(x in F) chi(f(x))) <= (op("deg") f - 1) sqrt(abs(F)) $；
舍去这一条件时结论不成立。
设 $F = bb(F)_q$ 的特征为素数 $p$，$psi$ 为非平凡加法特征，$d = op("deg") f >= 1$。若 $f$ 不能写成 $g^p - g + c$（$g in F[X]$，$c in F$），则
$ norm(sum_(xi in F) psi(f(xi))) <= (d - 1) sqrt(q) $，
特别地在 $p$ 不整除 $d$ 时成立。对有理函数 $f / g$，只要它在代数闭包上不能写成 $H^p - H$ 的形式，就有由相应 Artin–Schreier 曲线的亏格给出的同类界。
]

乘法特征的情形来自 Kummer 覆盖。设 $p$ 为素数，$chi$ 为 $bb(Z) / p bb(Z)$ 上的非平凡乘法特征，$A$ 为非空有限子集，指数 $e(a)$ 不全被 $op("ord")(chi)$ 整除，则
$ norm(sum_(x) product_(a in A) chi((x - a)^(e(a)))) <= (abs(A) - 1) sqrt(p) $；
若再乘上加法因子 $e(b x)$，则界为 $abs(A) sqrt(p)$，并且在 $A = lr(\{ 0 \})$、$b = 1$ 时取等。一族移位特征 $chi_a$ 的情形相同，只需其中有一个非平凡；限制在不完全区间或单位步长等差数列上时，界只多出对数项。证明的关键是加权混合 $L$-级数的 Lagrange 插值多项式性：当 $1 <= e(a) < op("ord")(chi)$ 时，其第 $n$ 次系数在 $n >= abs(A)$ 时为零，而 $b = 0$ 时在 $n >= abs(A) - 1$ 时即为零，迹和则分解为非分歧处的主项与分歧处的单位圆特征值。

#proposition[振荡积分：van der Corput 界与稳相法][
设 $phi$ 为 $[a, b]$ 上的 $C^2$ 相位。若 $abs(phi''(t)) >= lambda_2 > 0$，则
$ abs(integral_a^b e(phi(t)) dif t) <= 4 / sqrt(pi lambda_2) $，
凹相位有相应的共轭形式；若 $phi'$ 的绝对值有正下界且单调，则由分部积分得到由该下界与端点控制的界。若 $phi$ 严格凸且 $phi'(a) < m < phi'(b)$，则存在唯一的 $x_m in (a, b)$ 满足 $phi'(x_m) = m$。
]

若 $phi$ 为 $C^5$ 且在 $(a, b)$ 内有驻点 $c$，则积分的主项是 $c$ 处二次型的 Gauss 积分，误差由只依赖曲率比的显式常数控制；单项式相位时该常数只依赖指数。对凸的 $C^2$ 相位，Euler–Maclaurin 公式与 Vaaler 的三角逼近给出整数端点的截断 Poisson 求和公式，带单调权或取在半直线上的情形同样处理。具体相位包括 Landau–Gamma 相位 $phi_(d, A, y)(t) = (t op("log")(y / A) - d t op("log")(t / (2 pi e))) / (2 pi)$，其鞍点为 $2 pi (y / A)^(1/d)$，在左非驻点区、鞍点区与右尾区分别给出界；实幂相位 $alpha x^theta$（$theta > 1$ 非整数）与倒数相位 $theta / (x + 1)$ 也有相应的 van der Corput 界。称 $(kappa, lambda)$ 为一个指数对，若它给出 $L^kappa$ 型的指数和估计；指数对对凸组合封闭，而 $(0, 1)$ 与 $(1 / 2, 1 / 2)$ 之间的凸组合表明比值 $lambda / kappa$ 可任意逼近任意 $r >= 1$。与 Vaaler 的锯齿逼近相结合，即得锯齿函数和的界。最后，Bernstein 不等式与基数不超过 $300 N$ 的 Dirichlet 网格把三角多项式的上确界化为有限个点上的取值。

== 同余单尖点群的散射行列式与超 Kloosterman 和的界

设 $Gamma <= "GL"_2(bb(R))$ 为离散子群。若 $infinity$ 的稳定化子含有抛物元，则称 $infinity$ 为 $Gamma$ 的尖点；若 $Gamma$ 在其全体尖点上传递，则称 $Gamma$ 为单尖点群。群 $Gamma$ 中下行为 $(c, d)$（$0 <= d < c$）的元素个数记作 $cal(A)_Gamma(c)$，称为底行重数，由此得到底行 Dirichlet 级数
$ H_Gamma(s) = sum_(c > 0) cal(A)_Gamma(c) c^(-2 s) . $
对 $cal(S)cal(L)$ 本身有 $cal(A)_(cal(S)cal(L))(n) = phi(n)$。

#definition[单位宽余有限单尖点群][
称 $Gamma$ 为单位宽的余有限单尖点 Fuchsian 群，若 $Gamma$ 离散，其行列式为 $1$ 的射影像在 $"PSL"_2(bb(R))$ 中余有限，$infinity$ 是其唯一尖点，且尖点宽度为 $1$。
]

若 $Gamma$ 的亏格为 $g$、尖点数为 $k$、椭圆锥点阶为 $m_1, dots, m_ell$，则 Gauss–Bonnet 公式给出双曲面积 $2 pi (2 g - 2 + k + sum_i (1 - 1/m_i))$；单尖点情形即 $2 pi (2 g - 1 + sum_i (1 - 1/m_i))$，并要求 $m_i >= 2$ 且面积为正。相应的 Selberg 几何—抛物迹核由面积项与各椭圆锥点项组成，它在实极点 $2 s in bb(Z) without {1}$ 之外处处连续，其沿矩形 $lr([1/2, A] times [-T, T])$（$1 < A < 3/2$）边界的围道积分是 $T$ 的连续函数。给定单调递增趋于无穷的离散 Laplace 特征值序列 $lambda_0 = 0 < lambda_1$，记小特征值个数 $n(lambda) = op("card") lr(\{ k in bb(N) | lambda_k < 1/4 \})$，重数 $m_(1/4)(lambda) = op("card") lr(\{ k in bb(N) | lambda_k = 1/4 \})$，以及尖点谱计数 $cal(N)(lambda, T) = op("card") lr(\{ k in bb(N) | lambda_k > 1/4, sqrt(lambda_k - 1/4) <= T \})$。对亚纯函数 $phi$，用 $Q_A(phi, T)$ 与 $Q(phi, T)$ 记带状区域与上半平面中的零点个数，用 $d_"real"(phi, A)$ 记区间 $(1/2, A) without {1}$ 上的实除子。Eisenstein 散射行列式是指这样的亚纯函数：处处具有有限阶，在 $Re(s) > 1$ 上全纯且不为零，在 $s = 1$ 有单极点，在 $Re(s) > 1/2$ 的非实点全纯。

现固定 $N >= 1$，设 $Gamma_0(N) <= Gamma <= cal(N)_N$，其中 $cal(N)_N$ 是 $Gamma_0(N)$ 在 $"GL"_2(bb(R))$ 中的正规化子里行列式为 $1$ 的部分。

#proposition[同余单尖点群的结构][
若 $Gamma$ 是位于 $Gamma_0(N)$ 与其正规化子之间的余有限单尖点群，则 $N = h^2 Q$，其中 $h divides 24$，$Q$ 无平方因子。此外 $Gamma$ 的底行重数与 $cal(N)_N$ 的底行重数相同，并由无平方因子除子参数给出双射；尖点稳定化子满足 $"Stab"_Gamma(infinity) <= Gamma_0(N)$，尖点标号与射影指数之比确定 $Gamma$ 的单尖点双曲符号。
]

#theorem[同余散射行列式][
设 $N = h^2 Q$，$h divides 24$，$Q$ 无平方因子，令
$ H_(h, Q)(s) = h^s product_(p divides Q) (p^s + 1) dot Xi(2 s) / (s (2 s - 1)) , $
其中 $Xi$ 是 zeta 函数的整完备化。则 $phi_(h, Q)(s) = H_(h, Q)(1 - s) / H_(h, Q)(s)$ 是层 $N$ 的余有限单尖点同余群的 Eisenstein 散射行列式；它满足 $phi_(h, Q)(z) phi_(h, Q)(1 - z) = 1$，其实散射除子恒为零，并且在 $Re(s) > 1$ 上等于带 Gamma 权重的底行 Dirichlet 级数。
]
#proof[显式乘积由 $Xi$ 的函数方程与底行 Dirichlet 级数的 Euler 乘积逐项比较得到；零点与极点由一般矩形辐角原理在边界上正则且无零点的半矩形上计数，函数方程与除子的结论随之而来。]

为处理迹公式中的正则化，需要 Barnes 双伽马函数。局部可和的整函数无穷乘积仍是整函数，其零点由各因子的零点刻画，对数导数可逐项求导，亚纯阶在尾部因子非零处等于某个有限前缀的阶。以 Weierstrass 因子
$ E_k(z) = (1 + z/(k+1))^(k+1) exp(-z + z^2 / (2(k+1))) $
作无穷乘积并乘上指数型因子，即得 Barnes 双伽马函数 $G(u)$。

#lemma[Barnes 双伽马函数][
有分解 $G(u) = u dot G_0(u)$，其中 $G_0$ 在 $Re(u) > -1$ 上整且无零点；$G$ 的零点恰为 $0, -1, -2, dots$；并且
$ G'(u)/G(u) + G'(1 + u)/G(1 + u) = log(2 pi) + 1 - 2 u + (2 u - 1) psi(u) .
$]

最后考虑有限域上的超 Kloosterman 和。设 $E$ 为有限域，$psi$ 为其非平凡复加性特征，$a in E^times$，定义
$ "Kl"_n(psi; a) = sum_(u_1 dots u_n = 1) psi(a (u_1 + dots + u_n)) , $
其中求和遍历 $(E^times)^n$；加权形式在 $a$ 为单位时等同于适当参数的超 Kloosterman 和。

#theorem[Deligne 界][
对任意有限域 $E$、非平凡复加性特征 $psi$、$n >= 1$ 与 $a in E^times$，有 $norm("Kl"_n(psi; a)) <= n |E|^((n - 1)/2)$。若 $M_n(E, psi)$ 是该范数关于 $a$ 的最大值，则当 $|E| >= 3$ 时还有 $sqrt(3)/2 |E|^((n - 1)/2) < M_n(E, psi) <= n |E|^((n - 1)/2)$。素数模数与无平方因子合数模数 $q$ 另有相应形式，后者的界为 $n^(omega(q)) q^((n - 1)/2)$。
]
#proof[维数 $1$ 时和式只有一项；维数 $2$ 归结为 Weil 界；一般情形由 $p$ 进 Dwork 上同调、Borel–Dwork 有理性与张量积的微分纯性推出。]

这些假设是尖锐的：平凡特征、维数 $0$ 或退化参数 $a = 0$ 都给出反例。中国剩余定理给出互素模数下的扭曲乘法性，沿迹映射提升特征则把界搬到有限扩张上，而不完全模逆和的 Pólya–Vinogradov 型界是同一原理的另一种应用。

== Volkenborn 积分与 Mahler 展开

设 $p$ 为素数（不排除 $p=2$），$E$ 为完备的超度量赋范 $bb(Q)_p$-向量空间。连续映射 $f:bb(Z)_p->E$ 称为 $C^1$ 的，如果差商 $frac(f(x)-f(y),x-y)$ 可以连续地延拓到对角线 $x=y$；记延拓为 $Phi(x,y)$，并称 $f'(x)=Phi(x,x)$ 为 $f$ 在 $x$ 处的 $p$-进导数。

#definition[Volkenborn 积分][对 $f:bb(Z)_p->E$ 与自然数 $N$，令
$ S_N(f) = p^(-N) sum_(k=0)^(p^N-1) f(k) $
并称之为 $f$ 的第 $N$ 个 Volkenborn 部分平均。若 $S_N(f)$ 在 $E$ 中收敛，则称其极限为 $f$ 在 $bb(Z)_p$ 上的 Volkenborn 积分，记作
$ integral_(bb(Z)_p) f(x) dif x. $]

未归一化的和总是消失：若 $E$ 是超度量赋范 $bb(Z)_p$-模，或更一般地是赋范 $bb(Q)_p$-向量空间，而 $g:bb(Z)_p->E$ 连续，则
$ lim_(N->infinity) sum_(k=0)^(p^N-1) g(k) = 0. $
这是超度量不等式与连续函数在紧集 $bb(Z)_p$ 上一致性的直接推论，也是部分平均得以收敛的原因。

#theorem[可积性与范数界][设 $f in C^1(bb(Z)_p,E)$。则部分平均 $S_N(f)$ 构成 Cauchy 列，因而 Volkenborn 积分存在；若 $Phi$ 是差商的任一连续延拓，则
$ norm(integral_(bb(Z)_p) f(x) dif x) <= max(norm(f(0)), p norm(Phi)). $
此外，对任意正整数 $d$（不必与 $p$ 互素），仍有
$ frac(1, d p^N) sum_(k=0)^(d p^N-1) f(k) -> integral_(bb(Z)_p) f(x) dif x. $]

#proof[把相邻两级部分平均之差按 $p$ 个子块展开，用差商的连续性逐块估计，超度量性使余项随 $N$ 趋于零；范数界由部分平均的显式估计取极限得到，分块收敛则由同一估计对 $d$ 个子块求和得出。]

积分与连续 $bb(Q)_p$-线性映射交换，因而也与任意赋范 $bb(Q)_p$-代数的结构映射交换。$C^1$ 函数项级数可以逐项积分并逐项求导，仿射复合 $x |-> f(a+c x)$ 仍属于 $C^1(bb(Z)_p,E)$，平移所引起的积分偏差则由逐点形式的平移亏损律给出。

#theorem[Mahler 矩][对每个自然数 $n$，
$ integral_(bb(Z)_p) binom(x,n) dif x = frac((-1)^n, n+1). $
特别地，设 $K$ 为 $bb(Q)_p$ 的赋范域扩张，$B_k$ 为 Witt–Carlitz–Bernoulli 数，$B_k(y)$ 为其平移，则
$ integral_(bb(Z)_p) x^k dif x = B_k, quad integral_(bb(Z)_p) (y+x)^k dif x = B_k(y). $]

#proof[把 $x^k$ 与 $(y+x)^k$ 展开成下降阶乘（即 Mahler 二项式函数）的线性组合，再用上一公式逐项积分。]

记 $x_(n)=x(x-1)dots.c(x-n+1)$。在任意交换环上有对角型的 Chu–Vandermonde 展开
$ x_(n) x_(m) = sum_(k=0)^m binom(n,k) binom(m,k) k! x_(n+m-k), $
于是 $integral_(bb(Z)_p) x_(n) x_(m) dif x$ 展开为相应的交错对角和。对多个变量可递归地定义迭代 Volkenborn 积分：先对最后一个变量积分，再对余下变量积分；它对乘积函数有分解性质，对有限个乘积的线性组合有线性性，并给出 $integral_(bb(Z)_p) dots.c integral_(bb(Z)_p) (y+x_1+dots.c+x_r)^k dif x_r dots.c dif x_1$ 的递推公式。

#definition[Mahler 原函数][对连续 $f:bb(Z)_p->E$，令
$ F_f(x) = sum_(n=0)^infinity binom(x,n+1) Delta^n f(0), $
其中 $Delta$ 为前向差分。在自然数 $m$ 处有有限和求值 $F_f(m)=sum_(k<m) f(k)$。]

#theorem[Schikhof 定理][设 $f in C^1(bb(Z)_p,E)$。则 $F_f$ 在 $0$ 处的逐点 $p$-进导数存在且等于 Volkenborn 积分；等价地，
$ integral_(bb(Z)_p) f(x) dif x = sum_(n=0)^infinity frac((-1)^n, n+1) Delta^n f(0), $
并且通项 $frac(Delta^n f(0),n+1)$ 随 $n$ 趋于零。]

#proof[逐项求导并代入 $binom(x,n+1)$ 在 $0$ 处的 $p$-进导数的显式公式；$C^1$ 条件保证所得交错级数的可和性以及通项的消失。]

由于自然数在 $bb(Z)_p$ 中稠密，有限和求值表明 $F_f$ 是由 $f$ 唯一确定的连续函数，其 Mahler 展开中的系数正是差分 $Delta^n f(0)$。

#theorem[二项式指数的积分与导数][设 $K$ 为 $bb(Q)_p$ 的赋范域扩张，$v in K$ 且 $norm(v)<1$，对 $x in bb(Z)_p$ 令
$ (1+v)^x = sum_(n=0)^infinity binom(x,n) v^n. $
则 $x |-> (1+v)^x$ 属于 $C^1(bb(Z)_p,K)$，其 $p$-进导数为 $op("log")(1+v)(1+v)^x$，且
$ integral_(bb(Z)_p) (1+v)^x dif x = sum_(n=0)^infinity frac((-1)^n, n+1) v^n = frac(op("log")(1+v), v) quad (v != 0). $]

#proof[级数在 $norm(v)<1$ 时绝对收敛，逐项积分并代入 Mahler 矩公式即可；导数公式由二项式函数在 $0$ 处的导数与 $op("log")(1+v)$ 的级数展开比较得到。]

该指数函数满足连续性、加法定律 $(1+v)^(x+y)=(1+v)^x (1+v)^y$、移位律 $(1+v)^(x+1)=(1+v)(1+v)^x$ 以及底数乘法律 $(1+u)^x (1+w)^x=(1+u+w+u w)^x$。条件 $norm(v)<1$ 不可放宽：在 $bb(Q)_3$ 中取 $v=1$ 与 $x=-1$，定义级数的通项已不可和。

#remark[范数的角色][以上各处对 $E$ 的完备性与超度量性的要求都是本质的：完备性用于保证 Cauchy 列有极限，超度量性则使未归一化的 $p$-幂和消失，并给出不含常数因子的范数界。取 $p=2$ 时无需另作处理，全部论证沿用同一套估计。]

== 伪装距离与乘法函数的均值

设 $f, g : bb(N) -> bb(C)$ 为算术函数。对实数 $t$，阿基米德扭曲是 $n mapsto n^(i t)$；给定模 $q$ 的狄利克雷特征 $chi$，扭曲特征是 $n mapsto chi(n) n^(i t)$。两者在 $0$ 处取零，并且都是完全乘法函数。把特征由模 $d$ 提升到模 $q$（$d divides q$），或换成它的本原特征，在与 $q$ 互素的整数上不改变扭曲。

#definition[伪装距离][对 $y <= x$，令
$ bb(D)^2(f, g; y, x) = sum_(y < p <= x) frac(1 - op("Re")(f(p) overline(g(p))), p), quad bb(D)(f, g; y, x) = sqrt(bb(D)^2(f, g; y, x)). $
若级数 $sum_p frac(1 - op("Re")(f(p) overline(g(p))), p)$ 收敛，则称 $f$ 对 $g$ 是伪装的。]

平方距离关于区间的分割可加。若 $f$ 与 $g$ 在素数上模不超过 $1$，则 $f$ 对 $g$ 伪装当且仅当 $bb(D)^2(f, g; 0, x)$ 关于 $x$ 有界，此时尾段 $bb(D)(f, g; y, x)$ 在 $y -> infinity$ 时关于 $x$ 一致趋于 $0$；伪装关系在这一函数类中是传递的。距离对扭曲的层次变化也不敏感：改变特征的模至多使平方距离变动 $sum_(p divides q) 1/p$，换成原特征至多使其增大一倍。这一关系并非平凡：常值函数 $1$ 对自身伪装，却不对 $-1$ 伪装，因为 $sum_p 2/p = infinity$；若 $f$ 伪装于素数上模不超过 $1$ 的 $g$，则 $sum_(n >= 1) norm(f(n)) = infinity$。

#lemma[三角不等式][设 $f, g, h$ 在素数上模不超过 $1$，则对任意 $y <= x$ 有
$ bb(D)(f, h; y, x) <= bb(D)(f, g; y, x) + bb(D)(g, h; y, x). $
对逐点乘积也有 $bb(D)(f_1 f_2, g_1 g_2; y, x) <= bb(D)(f_1, g_1; y, x) + bb(D)(f_2, g_2; y, x)$，特别地 $bb(D)(1, g^k; y, x) <= k bb(D)(1, g; y, x)$。]

#proof[在单位圆盘上逐点验证 $sqrt(1 - op("Re")(u overline(w))) <= sqrt(1 - op("Re")(u overline(v))) + sqrt(1 - op("Re")(v overline(w)))$，再对素数求和；乘积情形用逐点不等式 $sqrt(1 - op("Re")(u v)) <= sqrt(1 - op("Re")(u)) + sqrt(1 - op("Re")(v))$。]

以上估计依赖若干无条件解析输入：Montgomery–Vaughan 的小弧指数和界、Hall–Tenenbaum 关于零均值周期有界变差函数的素数和估计、zeta 函数在 $1 <= sigma <= 2$ 上的次对数竖直界 $norm(zeta(sigma + i t)) <= C (log abs(t))^(4/5)$，以及完全乘法函数的双侧欧拉乘积桥，它把 $L(f, 1 + 1/log x + i t)$ 与截断素数和 $sum_(p <= x) op("Re")(f(p) p^(-i t))/p$ 相互控制。

#theorem[排斥性][存在绝对常数 $C > 0$。设 $R, B > 0$ 且 $a > 0$。若 $bb(D)(1, n^(i t); x) <= R$ 且 $abs(t) <= B x^a$，则当 $x$ 充分大时 $abs(t) <= C / log x$；在固定模 $Q$ 下，若 $bb(D)(1, chi(n) n^(i tau); x) <= R$ 且 $abs(tau) <= B x^a$，则当 $x$ 充分大时 $chi$ 是主特征且 $abs(tau) <= C / log x$。]

#proof[欧拉乘积给出平方距离的下界，小参数时又有二次上界 $bb(D)^2(1, n^(i tau); x) <= C (tau log x)^2$；与 $L$ 函数的竖直界及大参数时的定量排斥相结合，即得所述结论。]

两个本原特征扭曲之间的有界距离同样具有排斥性：模不超过 $M$、参数至多多项式增长的两个扭曲若距离一致有界，则它们在 $x$ 充分大时不能彼此不同。由此可以把沿尺度序列的逼近稳定下来。

#theorem[Klurman 收敛定理][设 $f$ 在素数上模不超过 $1$，$b >= 1$。若存在严格递增且趋于无穷的序列 $x_n >= 2$，满足 $x_(n+1) <= x_n^b$，以及本原特征 $chi_n$ 与实数 $t_n$，使 $bb(D)(f, chi_n(n) n^(i t_n); x_n)$ 关于 $n$ 有界，则存在本原特征 $chi$ 与实数 $t$，使 $f$ 对 $chi(n) n^(i t)$ 是伪装的。]

#proof[对相邻尺度反复使用排斥性：平方距离的区间可加性与尺度单调性保证第 $n$ 步的扭曲与第 $n+1$ 步的扭曲在公共区间上接近，于是模与参数最终稳定，极限扭曲给出所需的伪装关系。]

#remark[][去掉 $x_n -> infinity$ 的假设时结论失效，例如取 $x_n = 3 - 1/(n+2)$ 与一个完全乘法的幂指示函数。]

均值估计是上述理论的主要应用。映射 $t mapsto bb(D)^2(f, n^(i t); x)$ 连续，因而在紧区间上取到最小值。

#theorem[Halász–Montgomery–Tenenbaum 不等式][存在绝对常数 $C > 0$，使对每个在素数上模不超过 $1$ 的完全乘法函数 $f$、$x >= 3$ 与 $T >= 1$，记
$ M = inf_(abs(t) <= T) bb(D)^2(f, n^(i t); x), $
则 $frac(norm(sum_(n <= x) f(n)), x)$ 不超过 $C$ 乘以 $M$ 的一个显式函数，该函数在 $M -> infinity$ 时指数衰减。]

#proof[先用 Montgomery 的素数平均不等式把均值化为部分和的加权平均，再用 Fejér 平均的距离单调性把截断由 $x$ 换成 $e^V$，最后以 Mellin–Plancherel 恒等式和二进分解的 $L^2$ 估计控制尾项。]

同一框架还给出非负乘法函数的 Hall–Tenenbaum 上界、扭曲平均的比较以及距离关于尺度的单调性。对数加权的情形更为精确。

#corollary[对数均值的精确界][存在绝对常数 $C > 0$，使对每个在素数上模不超过 $1$ 的乘法函数 $f$ 与 $x >= 3$，
$ frac(1, log x) norm(sum_(n <= x) f(n)/n) <= C exp(- bb(D)^2(f, 1; x)/2). $
特别地，若 $bb(D)^2(f, 1; x) -> infinity$，则该对数均值趋于 $0$；常数 $C$ 不能取为 $1$，常值函数 $f equiv 1$ 即说明这一点。]

== 黎曼–西格尔相位、近似函数方程与 Nyman–Beurling 判别

设 $theta(t) = op("Im") log Gamma(frac(1, 4) + frac(i t, 2)) - frac(t, 2) log pi$ 为黎曼–西格尔相位，$Z(t) = e^(i theta(t)) zeta(frac(1, 2) + i t)$ 为 Hardy 的 $Z$-函数。记函数方程的对称乘子
$ chi(s) = 2^s pi^(s - 1) sin(frac(pi s, 2)) Gamma(1 - s) $，
则 $zeta(s) = chi(s) zeta(1 - s)$，在临界线上有 $chi(frac(1, 2) + i t) = e^(-2 i theta(t))$，且 $chi'(frac(1, 2) + i t) = -2 theta'(t) chi(frac(1, 2) + i t)$。

#lemma[相位的导数及其渐近展开][
相位 $theta$ 在 $bb(R)$ 上光滑，其导数连续，并且
$ theta'(t) = frac(1, 2) op("Re") psi(frac(1, 4) + frac(i t, 2)) - frac(1, 2) log pi $，
其中 $psi$ 为双伽马函数。对每个 $r >= 0$，当 $t -> infinity$ 时
$ theta'(t) = frac(1, 2) log frac(t, 2 pi) + sum_(j=1)^r c_j t^(-2 j) + O(t^(-(2 r + 1))) $，
其中 $c_j = frac((1 - 2^(1 - 2 j)) (-1)^j B_(2 j), 4 j)$ 恒为负。又存在常数 $C$，使在带域 $frac(1, 4) <= op("Re") s <= frac(3, 4)$、$op("Im") s >= 4$ 上有
$ norm(chi(s)) <= C (op("Im") s)^(frac(1, 2) - op("Re") s) $。
]
#proof[把双伽马函数的任意阶 Euler–Maclaurin 展开限制到虚轴，再用反射公式与倍元公式改写成 $psi(1/4 + i t/2)$ 的实部，逐项比较即得；乘子的界是 Stirling 公式的推论。]

临界带内的估计由 van der Corput 型振荡积分界驱动：若权函数 $g$ 的绝对值不超过 $M$、全变差不超过 $V$，则当一阶导数单调且绝对值不小于 $lambda$ 时，积分被 $(M + V)/lambda$ 控制，当二阶导数绝对值不小于 $m$ 时被 $(M + V)/sqrt(m)$ 控制。将它们与二阶 Euler–Maclaurin 表示及 Fourier 正弦积分展开结合，得到

#theorem[未光滑的近似函数方程][
余项
$ R_N(s) = zeta(s) - sum_(n=1)^N n^(-s) - chi(s) sum_(n=1)^N n^(-(1 - s)) $
在临界带 $0 < op("Re") s < 1$ 内全纯。存在绝对常数 $C$、$T_0$，使当 $frac(1, 4) <= op("Re") s <= frac(3, 4)$、$t = op("Im") s >= T_0$ 且 $abs(N - sqrt(t / (2 pi))) <= frac(3, 2)$ 时，$norm(R_N(s))$ 与 $norm(R_N'(frac(1, 2) + i t))$ 都有 $t$ 的负幂次界。
]
#proof[把余项写成周期 Bernoulli 函数给出的积分并用函数方程对偶，再以两类 van der Corput 估计控制振荡积分；导数的界由 Cauchy 积分公式在半径为常数的圆上得到。]

沿临界线求导即得 Moser 的导数近似：对 $T >= T_0$ 与 $t in [T, T + sqrt(T)]$，记 $P = sqrt(T/(2 pi))$，则 $Z'(t)$ 等于以 $n^(-1/2)$ 与相位导数加权的正弦和这一主项，加上 $op("Re") R_N'(frac(1, 2) + i t)$ 型的余项。主项中的加权 Dirichlet 多项式服从 $O(T^(1/6) log^2 T)$ 型估计，其来源是相位改写 $n^(-i t) = e^(-frac(i t, 2 pi) log n)$ 与二进指数和的 $(1/6, 2/3)$ 型 van der Corput 界。

现在转向 Hardy 空间一侧。设 $H^2(bb(D))$ 为单位圆盘上的 Hardy 空间，$e_n(z) = z^n$ 为其标准正交基。幂膨胀 $T_n f(z) = f(z^n)$ 是等距算子；Noor 的加权复合算子 $W_n$ 由半共轭关系 $T_n (I - S) = (I - S) W_n$ 刻画，其中 $S$ 为移位算子。向量 $1 - z$ 在半群 ${W_n}$ 下完备，而对任何非零 $f$，$W_1 f, dots, W_N f$ 线性无关。

#definition[Noor 的对数函数与子空间][
对 $k >= 1$，
$ h_k(z) = frac(1, 1 - z) log frac(1 - z^k, k (1 - z)) $
属于 $H^2(bb(D))$，其第 $n$ 个 Taylor 系数为 $H_n - H_(floor(n/k)) - log k$，其中 $H_n$ 为调和数。记 $cal(N)$ 为 $lr(\{ h_k : k >= 2 \})$ 的线性张成，$overline(cal(N))$ 为其闭包。
]

在临界线上 Mellin 测度就是 Lebesgue 测度，因此 $H^2(bb(D))$ 等距地实现为 $L^2((0, infinity))$ 中由 Haar 阶梯函数张成的闭子空间：$e_n$ 对应区间 $(0, 1/n]$ 上乘以 $n^(1/2)$ 的特征函数，而 $h_k$ 对应阶梯函数
$ rho_k(x) = floor(x^(-1)) - k floor((k x)^(-1)) $。
它的 Mellin 变换在整个右半平面收敛，且当 $op("Re") s > 0$、$s != 1$ 时
$ cal(M) rho_k (s) = frac(1 - k^(1 - s), s) zeta(s) $。
对 $op("Re") s > frac(1, 2)$、$s != 1$ 记 $g_s in H^2(bb(D))$ 为相应的检验向量，则有配对恒等式
$ chevron.l g_s, h_k chevron.r = -frac(1 - k^(1 - s), 1 - s) zeta(s) $。

#theorem[Báez-Duarte–Bagchi–Noor 完备性定理][
黎曼猜想成立，当且仅当 $overline(cal(N)) = H^2(bb(D))$；也当且仅当 $overline(cal(N))$ 中存在非零的 $cal(W)$-循环向量。
]
#proof[若 $zeta(s) = 0$，配对恒等式表明 $g_s$ 与所有 $h_k$ 正交，稠密性便迫使 $g_s = 0$，矛盾，故稠密性推出临界带右半无零点。反向由 Mellin 实现与阶梯函数族在 $L^2$ 中的逼近性质给出；循环向量与稠密性的等价则来自半群的乘性结构。]

另一方面，对每个 $q >= 2$，$lr(\{ h_(q^(m + 1)) : m >= 0 \})$ 的闭线性张成是 $H^2(bb(D))$ 的真子空间，二进情形 $q = 2$ 尤为如此。

最后设
$ E(t) = integral_0^t abs(zeta(frac(1, 2) + i u))^2 dif u - M(t) $
为临界线二次矩的余项，并定义复 Laplace 变换
$ cal(L)(delta, alpha) = integral_0^infinity E(t) e^(-(delta + i alpha) t) dif t $，其中 $delta > 0$。

#proposition[余项的 Laplace 能量估计][
对每个 $delta > 0$，函数 $E(t)^2 e^(-2 delta t)$ 在 $(0, infinity)$ 上可积，且对任意 $a <= b$ 有
$ integral_a^b norm(cal(L)(delta, alpha))^2 e^(-alpha^2) dif alpha <= 2 pi integral_0^infinity E(t)^2 e^(-2 delta t) dif t $。
若进一步 $E(T) = o(T^(1/4))$，则当 $delta -> 0^+$ 时右端为 $o(delta^(-3/2))$，并且
$ integral_(sqrt(delta))^((3/2) sqrt(delta)) norm(cal(L)(delta, alpha))^2 dif alpha = o(delta^(-3/2)) $。
]

借助参数 $w(z) = 2 pi i (e^(-i z) - 1)$，$cal(L)$ 在 $z = delta + i alpha$ 处的值可与 $Gamma(s) zeta(s)^2 e^(-s log w(z))$ 沿 $op("Re") s = -frac(1, 2)$ 的竖直 Mellin 积分相比，误差为 $O(log(1/delta))$，对 $0 < delta < frac(1, 16)$、$delta <= alpha <= frac(1, 2)$ 一致。该竖直积分又由函数方程与 Gamma 函数的 Mellin 反演化成 Voronoi 型指数级数
$ i frac(4 pi^2, w) sum_(m, n >= 1) e^(-4 pi^2 m n / w) $，
误差为 $O(norm(w)^(1/2))$；由此存在常数 $c > 0$ 与 $delta_0 > 0$，使当 $delta < delta_0$ 且 $sqrt(delta) <= alpha <= frac(3, 2) sqrt(delta)$ 时，该竖直积分的模不小于 $c delta^(-1/2)$。

== 分圆 $q$-同余与艾森斯坦整数

设 $R$ 为交换环，以 $X$ 记不定元。为了在分圆多项式模下讨论 $q$-二项式系数，先固定有理函数层面的同余概念。

#definition[有理 $q$-同余][设 $P in R[X]$，$f, g in R(X)$。称 $f$ 在 $P$ 处是局部的，如果 $f = frac(A_1, A_2)$，其中 $A_1, A_2 in R[X]$，$A_2 != 0$ 且 $A_2$ 与 $P$ 互素。若 $f - g$ 是 $P$-局部的，并且可以写成 $frac(A_1, A_2)$ 使 $P divides A_1$，则称 $f$ 与 $g$ 模 $P$ 同余。]

在 $R = bb(Z)$ 的情形，这一概念与分圆多项式 $Phi_n(X)$ 配合良好。对 $n > 0$，有 $Phi_n(X) divides 1 - X^m$ 当且仅当 $n divides m$；因此模 $Phi_n(X)$ 时指数可按 $n$ 约化，即对任意 $z, m in bb(Z)$ 有 $X^(z + m n) equiv X^z$。又当 $k < n$ 时，$q$-Pochhammer 多项式 $(X; X)_k in bb(Z)[X]$ 与 $Phi_n(X)$ 互素，于是 $q$-二项式系数 $binom(n, k)_X$ 作为 $bb(Z)(X)$ 中的元素在模 $Phi_n(X)$ 下有良好定义。与不可约多项式相关的互素性判别、$bb(Z)[X]$ 上模 $Phi_n(X)^2$ 的两种二阶截断，以及 Tauraso 的反射整除性，都是这一框架的直接应用。计算中反复使用特征自由的 $q$-Chu–Vandermonde 恒等式
$ binom(m + n, k)_q = sum_(j = 0)^k q^((m - j)(k - j)) binom(m, j)_q binom(n, k - j)_q $
与 Schur 的有限五边形多项式恒等式。

#theorem[$q$-Lucas 同余与 Straub 超同余][对任意 $n > 0$ 与 $a, b in bb(N)$，有
$ binom(a n, b n)_X equiv binom(a, b) quad ("mod" Phi_n(X)) $
并且 Straub 的 $q$-Wolstenholme–Ljunggren 超同余把这一同余提升到模 $Phi_n(X)^3$，其右端由 $binom(a, b)$ 加上关于 $X^n - 1$ 的显式修正项给出。]

#proof[把 $binom(a n, b n)_X$ 按 $q$-Chu–Vandermonde 恒等式展开，再用指数模 $Phi_n(X)$ 的约化以及 $(X; X)_k$ 与 $Phi_n(X)$ 的互素性，可得模 $Phi_n(X)$ 的 $q$-Lucas 同余。保留展开到 $X^n - 1$ 的三阶项并利用分圆根和的递推，即得模 $Phi_n(X)^3$ 的修正项。]

#corollary[中心特化与经典同余][对任意 $n > 0$，
$ binom(2 n, n)_X equiv 1 + X^(n^2) - frac(n^2 - 1, 12) (X^n - 1)^2 quad ("mod" Phi_n(X)^3) $
且模 $Phi_n(X)^2$ 有 $binom(2 n, n)_X equiv 2 - n (1 - X^n)$。]

特别地，对任意奇素数 $p$ 有 Andrews 的 $q$-Babbage 同余 $[p]_X^2 divides binom(2 p - 1, p - 1)_X - X^(p(p - 1)/2)$。在 $X = 1$ 处特化，$bb(Z)(X)$ 上的有理同余化为有理数模 $M$ 的同余，由此得到经典的 Ljunggren–Wolstenholme 定理：对素数 $p >= 5$ 与任意 $a, b in bb(N)$，有 $p^3 divides binom(a p, b p) - binom(a, b)$；以及 Babbage 同余 $p^2 divides binom(2 p - 1, p - 1) - 1$。这些界是精确的：在 $(n, a, b) = (2, 3, 1)$ 处，模 $Phi_2(X)^3$ 的同余不再成立于模 $Phi_2(X)^4$；而在 $p = 3$ 处 $3^3$ 不整除 $binom(6, 3) - binom(2, 1)$。

另一半内容是艾森斯坦整数环 $bb(Z)[omega]$ 的算术与几何，其中 $omega = -frac(1, 2) + frac(sqrt(3), 2) i$ 满足 $omega^2 + omega + 1 = 0$。代数范数 $N(z) = z overline(z)$ 把 $bb(Z)[omega]$ 映入 $bb(N)$，且没有任何元素的范数模 $3$ 同余于 $2$。格的几何由面积刻画：两个艾森斯坦整数在 $bb(C)$ 中张成的平行四边形的定向面积等于 $frac(sqrt(3), 2)$ 乘以相应的 $2 times 2$ 行列式，因而顶点全部落在格中的多边形，其定向面积必属于 $frac(sqrt(3), 4) bb(Z)$。借助把 $bb(Z)[omega]$ 与另一种生成元表述等同的显式 $bb(Z)$-代数同构，可以构造逐次取最近整数的欧几里得除法。

#theorem[艾森斯坦整数的算术][环 $bb(Z)[omega]$ 是范数欧几里得整环，因而是唯一分解整环。其单位群为 $lr(\{ 1, -1, omega, -omega, 1 + omega, -(1 + omega) \})$，且 $z$ 是单位当且仅当 $N(z) = 1$。有理素数 $p$ 的分裂行为如下：$3 = (1 - omega)(1 - overline(omega))$ 分歧；$p equiv 1 ("mod" 3)$ 时存在素元 $pi in bb(Z)[omega]$ 使 $N(pi) = p$；$p equiv 2 ("mod" 3)$ 时 $p$ 在 $bb(Z)[omega]$ 中仍不可约，并且对非零的 $z$，$N(z)$ 的 $p$-进赋值恒为偶数。]

#proof[范数欧几里得性来自把商取为最近格点后余项范数的严格下降。单位由范数为 $1$ 的元素给出，而范数为有理素数的元素必为素元；结合范数模 $3$ 的限制与素元分解，即得分歧、惰性与分裂三种情形。]

#definition[艾森斯坦格多边形与可实现三角形][平面多边形称为艾森斯坦格多边形，如果它的每个顶点在上述嵌入下都属于 $bb(Z)[omega]$。非退化三角形称为艾森斯坦可实现的，如果存在一个仿射等距等价把它映入 $bb(C)$，使三个顶点都落在 $bb(Z)[omega]$ 中；这等价于存在一个把三个顶点送入该格的等距映射。]

#theorem[等周格多边形与 Aebi–Cairns 可实现性定理][若一个简单艾森斯坦格多边形的周长等于它所围区域的面积，则每条边长都是 $sqrt(3)$ 的正整数倍。又非退化欧氏三角形可等距嵌入 $bb(Z)[omega] subset bb(C)$ 且三个顶点都在格中，当且仅当它三边长的平方都是整数并且面积属于 $frac(sqrt(3), 4) bb(Z)$。]

#proof[前一结论把周长与面积都用格向量展开，所得等式迫使每条边长的平方为 $3$ 的整数倍。后一结论中必要性来自格中距离平方的整性与面积属于 $frac(sqrt(3), 4) bb(Z)$；充分性则通过构造格中的三个顶点并用等距映射把它们与原三角形对齐。]

#example[可实现性的正反例][顶点对应于 $0, 1, 1 + omega$ 的单位正三角形是艾森斯坦可实现的。相反，边长为 $3, 4, 5$ 的直角三角形虽然三边长的平方都是整数，却不可实现，因为它的面积 $6$ 不属于 $frac(sqrt(3), 4) bb(Z)$。]

== 线性丢番图方程的非负整数解数

设 $a_1, dots, a_n$ 为正整数，$b$ 为整数。方程 $sum_(i=1)^n a_i x_i = b$ 的非负整数解的个数记作 $d(b; a_1, dots, a_n)$，称为该方程的解数。

#definition[线性解数与盒约束解数][
  设 $a_1, dots, a_n$ 为正整数，$b in bb(Z)$。线性解数是集合
  $ lr(\{ x in bb(N)^n | sum_(i=1)^n a_i x_i = b \}) $
  的基数，记作 $d(b; a_1, dots, a_n)$；给定上界 $u_1, dots, u_n in bb(N)$，盒约束解数 $d_u (b; a_1, dots, a_n)$ 是其中还满足 $x_i < u_i$ 的解的个数。
]

若 $b < 0$，则 $d(b; a) = 0$；而 $d(0; a) = 1$，因为此时只有零解。每个线性解集都是有限集，盒约束解集自然更是如此；当 $b > sum_(i=1)^n a_i (u_i - 1)$ 时 $d_u (b; a) = 0$。

当系数全为 $1$ 时，隔板法给出 $d(b; 1, dots, 1) = binom(b + n - 1, n - 1)$（$b >= 0$），其余情形为 $0$。对一般系数，容斥原理给出
$ d_u (b; a) = sum_(S subset.eq lr(\{1, dots, n\})) (-1)^(abs(S)) d(b - sum_(i in S) a_i u_i; a) $，
即盒约束解数是若干平移后的线性解数的交错和。另一条途径是把每个 $x_i$ 写成 $u_i y_i + t_i$（$0 <= t_i < u_i$），从而得到分块分解
$ d(b; a) = sum_(t_1 < u_1) dots sum_(t_n < u_n) d(b - sum_(i=1)^n a_i t_i; u_1 a_1, dots, u_n a_n) $。
系数互素时，周期 $op("lcm")(a_1, dots, a_n)$ 的余数类上的盒约束解数之和也给出相应的显式表达式。

解数还满足关于最后一个系数的递推：若 $b >= 0$，则
$ d(b; a_1, dots, a_n) = sum_(j=0)^(floor(b / a_n)) d(b - j a_n; a_1, dots, a_(n-1)) $，
对任意整数目标也有相应的带符号变体。三元情形中，要求 $x_i >= 1$ 的解数等于 $d(b - a_1 - a_2 - a_3; a_1, a_2, a_3)$。论证中反复用到分数部分的恒等式，例如 $op("frac")(x / b) = (x mod b) / b$、$floor(floor(x / b) / c) = floor(x / (b c))$，以及 $op("frac")(i a / b)$ 以 $b / op("gcd")(a, b)$ 为周期。

#proposition[Binner 化简][
  设 $a, b, c > 0$ 且 $op("gcd")(op("gcd")(a, b), c) = 1$。令
  $ g_1 = op("gcd")(b, c), quad g_2 = op("gcd")(a, c), quad g_3 = op("gcd")(a, b) $，
  $ A = a / (g_2 g_3), quad B = b / (g_3 g_1), quad C = c / (g_1 g_2) $。
  则 $A, B, C$ 为正整数且两两互素，并且存在由 $n$ 显式确定的整数 $N$，使 $d(n; a, b, c) = d(N; A, B, C)$。
]

#proof[
  三个最大公因数两两互素，故约化后的系数两两互素。取 $a, b, c$ 分别模 $g_1, g_2, g_3$ 的逆元作变量替换，可得两个解集之间的显式双射；位移后的右端项被 $g_1 g_2 g_3$ 整除。
]

于是任何三元解数都可化为两两互素权的情形。退化情形可直接读出：没有权时解数在 $b = 0$ 处为 $1$、其余为 $0$；只有一个权 $a > 0$ 时，解数为 $1$ 当且仅当 $b >= 0$ 且 $a divides b$。此外，对正整数 $m$，有 $d(b; m a_1, dots, m a_n) = d(b / m; a_1, dots, a_n)$（当 $m divides b$），否则为 $0$；权的逐点相等自然不改变解数。

若权的个数为 $k + 1$ 且全为 $1$，则解数即弱合成数 $binom(b + k, k)$，隔板法公式是它的特例。

记 $B_m (X) = 1/(m!) product_(j=0)^(m-1) (X - j) in bb(Q)[X]$，则 $B_m (k) = binom(k, m)$（$k in bb(N)$），且 $op("deg") B_m = m$。

#theorem[余数类准多项式][
  设 $a_1, dots, a_n$ 为正整数，$M = op("lcm")(a_1, dots, a_n)$，$r < M$。则存在唯一的多项式 $Q_(a, r) in bb(Q)[X]$，使对每个 $q in bb(N)$ 有
  $ d(q M + r; a) = Q_(a, r)(q) $。
  并且 $op("deg") Q_(a, r) <= n - 1$，$Q_(a, r)(0) = d(r; a)$；若 $op("gcd")(a_1, dots, a_n) = 1$，则 $op("deg") Q_(a, r) = n - 1$，首项系数为 $M^(n-1) / ((product_(i=1)^n a_i) (n - 1)!)$。
]

#proof[
  将 $d(q M + r; a)$ 按分块分解写成盒约束解数与 $B_(n-1)(q + c)$ 的有限和，即得多项式 $Q_(a, r)$。唯一性来自多项式在无穷多个点取值相同。
]

#theorem[Schur 渐近定理][
  设 $n >= 1$，$a_1, dots, a_n$ 为正整数且 $op("gcd")(a_1, dots, a_n) = 1$。则当 $b -> infinity$ 时
  $ d(b; a) / b^(n-1) -> 1 / ((product_(i=1)^n a_i) (n - 1)!) $；
  当 $n >= 2$ 时有
  $ d(b; a) = b^(n-1) / ((product_(i=1)^n a_i) (n - 1)!) + O_a (b^(n-2)) $。
  特别地，对充分大的 $b$ 有 $d(b; a) > 0$。
]

#proof[
  写 $b = q M + r$，代入准多项式并除以 $b^(n-1)$，由次数与首项系数即得极限；误差项由低次项给出。
]

二元情形有封闭公式。若 $op("gcd")(a, b) divides.not n$，则无需任何正性假设即有 $d(n; a, b) = 0$。

#theorem[Popoviciu 定理][
  设 $a, b > 0$，$delta = op("gcd")(a, b)$，且 $delta divides n$。令 $a' = a / delta$，$b' = b / delta$，$n' = n / delta$，并取 $beta b' equiv 1 mod a'$，$alpha a' equiv 1 mod b'$。则
  $ d(n; a, b) = n' / (a' b') - op("frac")(beta n' / a') - op("frac")(alpha n' / b') + 1 $。
]

#proof[
  将方程模 $b'$ 化简可定出 $x_1$ 的一个剩余类，再数出其中落在 $0 <= x_1 <= n' / a'$ 内的代表元，余数部分和的公式给出所述表达式。
]

例如 $d(5; 2, 3) = 1$，$d(3; 2, 4) = 0$，$d(30; 6, 10, 15) = 3$；又 $a = (2, 3)$ 时余数 $1$ 上的准多项式为 $X$，其余余数上为 $X + 1$，故 $d(6 q + 1; 2, 3) = q$。

生成函数是另一条主线。形式幂级数 $sum_(n >= 0) d(n; a) X^n$ 等于 $product_(i=1)^n (1 - X^(a_i))^(-1)$，它在形式幂级数环中可逆；添入一个权 $c$ 相当于乘以 $1 - X^c$，由此得到递推 $d(n + c; a, c) = d(n + c; a) + d(n; a, c)$。在 Laurent 级数环中，$X^z sum_(n >= 0) d(n; a) X^n$ 的常数项为 $d(-z; a)$。

#theorem[留数公式][
  设 $a_1, dots, a_n$ 为正整数。函数 $f(z) = product_(i=1)^n (1 - z^(a_i))^(-1)$ 在 $0$ 处解析，其 $n$ 阶导数为 $n! d(n; a)$，并且
  $ op("Res")_(z = 0) frac(z^(-n-1), product_(i=1)^n (1 - z^(a_i))) = d(n; a) $。
  更一般地，对任意整数 $k$ 有
  $ op("Res")_(z = 0) frac(z^(k - 1), product_(i=1)^n (1 - z^(a_i))) = d(-k; a) $。
]

#proof[
  形式 Taylor 展开给出 $f$ 的系数正是 $d(n; a)$，形式留数的定义即给出恒等式；由解析函数在 $0$ 处的展开便得到复留数公式。
]

== 多项式 Dirichlet 特征与局部二次型

设 $F$ 为域，$Q in F[X]$ 为非零多项式。商环 $F[X]/(Q)$ 中的类 $f + (Q)$ 可逆当且仅当 $f$ 与 $Q$ 互素。若 $F$ 有限，则 $F[X]/(Q)$ 是有限环，其元素个数为 $abs(F)^(op("deg") Q)$，取 $1, X, dots, X^(op("deg") Q - 1)$ 为基即可。记其单位群的阶为 $phi(Q)$，则 $0 < phi(Q) <= abs(F)^(op("deg") Q)$；$P$ 不可约时 $phi(P) = abs(F)^(op("deg") P) - 1$，$Q$ 无平方因子时 $(abs(F) - 1)^(op("deg") Q) <= phi(Q)$。对每个整除 $Q$ 的 $D$，约化诱导的同态 $(F[X]/(Q))^times -> (F[X]/(D))^times$ 是满射，故模数减小时单位可以逐级提升。

#definition[多项式 Dirichlet 特征][模 $Q$ 的复 Dirichlet 特征是乘法特征 $chi : (F[X]/(Q))^times -> bb(C)^times$。把它延拓到 $F[X]$：当 $f$ 与 $Q$ 互素时令 $chi(f) = chi(f + (Q))$，当 $f$ 与 $Q$ 不互素时令 $chi(f) = 0$。]

延拓后的取值只依赖于 $f$ 除以 $Q$ 的余式。$F$ 有限时，在与 $Q$ 互素处有 $abs(chi(f)) = 1$ 且 $overline(chi(f)) = chi^(-1)(f)$；主特征在互素处取 $1$，其余处取 $0$。任何特征在 $Q$ 的一个完全剩余系上求和都为零，而模 $Q$ 的特征共有 $phi(Q)$ 个，并且列正交关系成立：$sum_(chi) chi(f) overline(chi(g))$ 在 $f$、$g$ 均与 $Q$ 互素且模 $Q$ 同余时等于 $phi(Q)$，否则为零。

称 $chi$ 在无穷处为偶，如果它对每个非零常数 $c$ 都满足 $chi(c) = 1$；否则称它在无穷处为奇。把 $chi$ 限制在常数上得到 $F^times$ 的特征，所以当 $F^times$ 有限时，奇特征满足 $sum_(c in F^times) chi(c) = 0$。若 $D divides Q$，模 $D$ 的特征 $psi$ 可沿约化映射提升为模 $Q$ 的特征 $op("ind")_D^Q psi$，且提升是单射。若 $chi$ 不能由任何次数严格小于 $Q$ 的首一真因子 $D$ 提升而来，则称 $chi$ 为本原的；模不可约多项式 $P$ 时，本原性等价于 $chi$ 不是主特征。

#theorem[奇本原特征的密度][设 $F$ 为有限域，$q = abs(F)$，$Q$ 为次数 $d >= 1$ 的首一无平方因子多项式，记 $cal(X)_"odd"^"prim"(Q)$ 为模 $Q$ 的奇本原特征之集。则

$ (q - 1)(phi(Q) - abs(cal(X)_"odd"^"prim"(Q))) <= (d + 1) phi(Q) $,

特别地

$ 1 - frac(d + 1, q - 1) <= frac(abs(cal(X)_"odd"^"prim"(Q)), phi(Q)) $.

当 $q >= d + 3$ 时该集合非空。]

#proof[先数出无穷处偶的特征：模 $Q$ 的特征限制到 $F^times$ 上，其核恰由偶特征组成，故偶特征共 $phi(Q)/(q - 1)$ 个。剩下的奇特征中，非本原者由 $Q$ 的首一真因子提升而来，而首一无平方因子多项式的真因子个数由次数 $d$ 控制，对这些模数求和即得所述不等式。]

模 $X$ 时奇本原特征恰有 $q - 2$ 个；在 $bb(F)_2$ 上所有特征在无穷处都是偶的，故不存在奇特征；在 $bb(F)_5$ 上模 $X$ 恰有 $3$ 个奇本原特征。

在 $F[X]$ 中，首一不可约多项式是标准化的素因子。对非零的 $f$，分别以 $Omega(f)$ 与 $omega(f)$ 记计重数与不计重数的不可约因子个数。

#definition[多项式 Möbius 函数与 Liouville 函数][令 $mu(0) = 0$；若 $f$ 有平方因子则 $mu(f) = 0$，否则 $mu(f) = (-1)^(Omega(f))$。又令 $lambda(0) = 0$，并对 $f != 0$ 令 $lambda(f) = (-1)^(Omega(f))$。]

#proposition[除子反演与次数切片][对任意非零 $f in F[X]$，$mu$ 对 $f$ 的所有首一因子求和，在 $op("deg") f = 0$ 时等于 $1$，否则等于 $0$。若 $F$ 有限，则按次数对首一多项式求和时，次数为 $0$ 的和是 $1$，次数为 $1$ 的和是 $-abs(F)$，次数 $n >= 2$ 的和是 $0$；若只保留与次数为 $d$ 的首一 $Q$ 互素的多项式，则该和的绝对值不超过 $(n + 1)^d abs(F)$。]

最后转向局部域上的二次型。设 $L$ 为非阿基米德局部域，$cal(O)_L$ 为其整数环，$frak(m)_L$ 为极大理想，$k_L = cal(O)_L / frak(m)_L$ 为剩余域。给定单位 $u_1, dots, u_r$，把权重模 $frak(m)_L$ 约化，即得 $k_L$ 上的对角二次型 $sum_i overline(u_i) x_i^2$，其性质只依赖于权重的剩余类。

#theorem[局部各向异性型的秩][在非阿基米德局部域上，各向异性二次型的秩只取 $0$ 至 $4$ 之间的值，并可按剩余域的特征分类；奇次扩张下各向同性的保持由 Springer 定理给出。]

#definition[平方和长度][设 $R$ 为交换半环，$a in R$。令 $ell(a)$ 为使得 $a$ 能写成 $m$ 个平方之和的最小正整数 $m$；若不存在这样的 $m$，则令 $ell(a) = infinity$。]

在 $bb(Z)/3bb(Z)$、$bb(Z)/5bb(Z)$ 与 $bb(Z)$ 上，这一长度都可以具体算出。

== Atkin–Lehner 分裂、强重数一与解析导数

设 $N >= 1$ 与 $k >= 2$ 为整数，记 $S_k (Gamma_1(N))$ 为权 $k$、级 $N$ 的经典尖点形式空间，并赋予 Petersson 内积。

#definition[旧子空间与新子空间][
旧子空间 $S_k^"old" (Gamma_1(N))$ 是由所有真因子级 $M | N$、$M != N$ 的尖点形式把 $q$ 换成 $q^d$（$d$ 取遍 $N/M$ 的正因子）后张成的子空间，新子空间 $S_k^"new" (Gamma_1(N))$ 是它的 Petersson 正交补。更一般地，可以只让满足某个层级条件 $P$ 的级参与提升，所得子空间记作 $S_k^"old" (Gamma_1(N); P)$；按 $N$ 的除数筛选所得的一族子空间也属于这一类。
]

按条件索引的旧子空间随条件的加强而增大；只要条件排除了最高级 $N$，所得子空间就包含于整个旧子空间，而新子空间与每个这样的真子空间正交。

#theorem[Atkin–Lehner 分裂][
旧子空间与新子空间的交为零，二者张成 $S_k (Gamma_1(N))$ 且相互 Petersson 正交，因此每个尖点形式唯一地分解为旧部分与新部分之和。
]
#proof[
对旧空间按因子级逐层作 Petersson 投影，并利用不同级的尖点形式在 Hecke 算子作用下的正交性，即可把任一尖点形式从旧空间中完全分离出来；正交性同时给出分解的唯一性。
]

特别地，$N = 1$ 时旧子空间为零而新子空间是整个尖点形式空间；在任意级上没有新形式落在旧子空间中，同级同权的不同新形式彼此正交，新子空间的维数等于归一化新形式的个数。

#theorem[离开级的强重数一][
设 $f$ 与 $g$ 是权 $k$、级 $N$、特征标相同的归一化新形式。若存在有限素数集 $S$，使对所有满足 $p divides.not N$ 且 $p in.not S$ 的素数 $p$ 都有 $a_p (f) = a_p (g)$，则 $f = g$。更一般地，若 $f$ 与 $g$ 权相同而级分别为 $N$ 与 $M$，特征标在模 $"lcm"(N, M)$ 意义下一致，并且在 $p divides.not N M$、$p in.not S$ 处特征值相同，则仍有 $f = g$。
]
#proof[
好素数处的 Hecke 算子除去有限个素数后仍生成整个 Hecke 代数在尖点形式空间上的作用，而新形式对应的共同特征空间是一维的，故在余下的素数上特征值相同即迫使两个特征形式相同。
]

一旦两个特征形式相同，它们在坏素数处的 Hecke 特征值与全部 $q$-展开系数也随之相同。同一论证给出新子空间内的重数一：落在新子空间中、在好素数上与新形式 $f$ 有相同 Hecke 作用的尖点形式必为 $f$ 的标量倍。反过来，级 $N$ 的每个 Hecke 特征形式都来自某个因子级 $M | N$ 的新形式，并在 $p divides.not N$ 处与之有相同的特征值。Atkin–Lehner 下降还表明，新形式的 $q$-展开不可能完全支撑在 $N$ 的某个非平凡因子 $l$ 的倍数上。

权 $k >= 2$ 的新形式的系数域是数域，其 $q$-展开系数都是代数整数；若系数域恰为 $bb(Q)$，则所有正指标的系数以及所有好素数处的 Hecke 特征值都是有理整数。

#definition[Iwaniec–Kowalski 解析导数][
对复参数 $s$，无穷远因子定义为 $A(s) = (norm(s) + 3)(norm(s + 1) + 3)$。权 $k$、级 $N$ 的新形式 $f$ 的解析导数是 $A(s)$ 与各素数幂局部因子 $c_p (s)$ 的乘积 $q(f, s) = A(s) product_p c_p (s)$，中心点 $s = 1$ 处的值记作 $q(f)$。
]

#theorem[解析导数的正性与乘法性][
对任意新形式 $f$ 有 $q(f) > 0$ 且 $q(f) >= 9 N$；素数幂局部因子的乘积分解对每个复参数 $s$ 成立，无穷远因子满足 $A(s) >= 9$、$A(1) = 20$、$A(0) = 12$。若 $N = c M$，则解析导数随局部因子乘法地缩放；特别地，同权新形式的中心解析导数之比等于其级之比，因而对固定权，中心解析导数随级单调。权 $2$ 时有精确公式 $q(f) = 20 N$。
]
#proof[
下界来自每个局部因子的正性以及 $A(s) >= 9$；权 $2$ 时把 $s = 1$ 代入并逐个计算素数幂局部因子，即得 $q(f) = 20 N$。
]

#theorem[经典新形式与有理 Hilbert 新形式][
设 $f_"cl"$ 是权 $2$、级 $N$ 的经典新形式，$f_"hilb"$ 是级为理想 $frak(n) = (N)$ 的有理 Hilbert 新形式。若二者在某个有限集之外的所有好素数处 Hecke 特征值相同，则它们的系数域之间有包含关系，且有理性能从 Hilbert 新形式传到经典新形式：若 $f_"hilb"$ 的系数域为 $bb(Q)$，则 $f_"cl"$ 的系数域也是 $bb(Q)$，从而其系数与好素数特征值都是有理整数。级与特征标相同的两个经典新形式若都与同一个有理 Hilbert 新形式匹配，则二者相等。
]

设 $frak(n)$ 是有理椭圆曲线的导数理想，$p$ 为素数，记 $frak(n)_p$ 为降级后的级，$frak(m)_p$ 为降级除子，则 $"Nm"(frak(n)_p) dot "Nm"(frak(m)_p) = "Nm"(frak(n))$，并且 $"Nm"(frak(n)_p)$ 与 $"Nm"(frak(m)_p)$ 互素，$"Nm"(frak(m)_p)$ 无平方因子。若 $f_"orig"$ 与 $f_"low"$ 分别是导数级 $N = "Nm"(frak(n))$ 与降级后级上的权 $2$ 经典新形式，则 $frac(q(f_"low"), q(f_"orig")) = frac("Nm"(frak(n)_p), "Nm"(frak(n)))$。

此外，若经典新形式在好素数 $v$ 处的特征值是整数 $m$，并与一个剩余模的有理 Hilbert 新形式匹配，则相应的整除关系可搬到经典新形式上，即 $p divides abs(m - a_v (W))$，其中 $W$ 是在 $v$ 处具有好约化的椭圆曲线。级 $1$ 的消失见证以及 $j = 0$ 的有理椭圆曲线上的非空性见证表明，上述比较与分解的假设都不是空泛的。

== 准周期、规范化 zeta 函数与对模参数的微分

设 $tau$ 属于上半平面 $cal(H)$，并记 $Lambda_tau = bb(Z) tau + bb(Z)$ 为规范化的周期格。对一般周期格 $L$，Weierstrass zeta 函数 $zeta_L$ 在平移一个格点 $omega in L$ 时只改变一个与 $z$ 无关的常数，这个常数记作 $eta_L(omega)$，即 $zeta_L(z + omega) = zeta_L(z) + eta_L(omega)$。取 $omega = 1$，便得到与模参数相伴的准周期 $eta_1(tau) = eta_(Lambda_tau)(1)$。把 $zeta_(Lambda_tau)$ 中与 $z$ 成正比的线性部分扣除并适当归一化，就得到沿周期 $1$ 真正周期的函数。

#definition[规范化的拟周期函数][
对 $z in.not Lambda_tau$，令
$ zeta_1(tau, z) = (-2 pi upright("i"))^(-1) lr(( zeta_(Lambda_tau)(z) - eta_1(tau) z )) $
]

由定义立刻得到，$zeta_1(tau, dot)$ 关于 $z$ 是奇函数，在原点取值为零，并且满足 $zeta_1(tau, z + 1) = zeta_1(tau, z)$ 与 $zeta_1(tau, z + tau) = zeta_1(tau, z) + 1$：它沿周期 $1$ 是周期的，沿周期 $tau$ 则只改变 $1$。在格点之外，它关于 $z$ 全纯，其导数为
$ zeta_1'(tau, z) = (2 pi upright("i"))^(-1) lr(( cal(P)_(Lambda_tau)(z) + eta_1(tau) )) $
其中 $cal(P)_L$ 是 Weierstrass 椭圆函数。

#lemma[准周期的显式公式][
设 $E_2$ 是权 $2$ 的 Eisenstein 级数，则
$ eta_1(tau) = -frac((2 pi upright("i"))^2, 12) E_2(tau) $
特别地，$eta_1$ 是上半平面上的全纯函数。
]
#proof[把拟周期按格点逐行求和，化为余切函数的部分分式展开，再与 $E_2$ 的 Fourier 展开比较；全纯性由该级数在紧集上的一致收敛得到。]

在原点附近，Weierstrass 椭圆函数及其导数有只含偶次幂的 Laurent 展开，其系数由格 Eisenstein 级数给出。

#theorem[Laurent 展开与余项估计][
设 $L$ 是周期格，$r > 0$ 使得圆盘 $abs(z) < r$ 不含 $L$ 的非零点。则在 $abs(z) < r$ 上
$ cal(P)_L(z) - frac(1, z^2) = sum_(n=0)^infinity (2n+3) G_(2n+4)(L) z^(2n+2) $
其中 $G_k(L)$ 是格 Eisenstein 级数；逐项求导即得 $cal(P)'_L$ 的相应展开。又对任意 $r_0 < r$，存在常数 $C$，使得当 $abs(z) <= r_0$ 时
$ abs(zeta_L(z) - frac(1, z)) <= C abs(z)^3 $
$zeta_1(tau, dot)$ 在 $z = 0$ 附近有同样形状的展开与余项估计。此外，在格点之外有
$ cal(P)''_L(z) = 6 cal(P)_L(z)^2 - frac(g_2(L), 2) $
]
#proof[将 $cal(P)_L$ 的部分分式展开按 $abs(omega)$ 的负幂逐项展开，并利用绝对收敛交换求和次序；余项估计由圆盘内非零格点的最小模控制。]

#remark[极点的形状][
展开表明 $cal(P)_L$ 在原点只有主部为 $frac(1, z^2)$ 的二阶极点，而 $zeta_L$ 在原点只有留数为 $1$ 的一阶极点；余项估计说明，在略小的闭圆盘上，$zeta_L(z) - frac(1, z)$ 被 $abs(z)^3$ 的常数倍控制，因此奇点在局部完全由主部决定。
]

以下用点表示关于模参数 $tau$ 的复导数，并始终把 $z$ 看作固定参数。格 Eisenstein 级数 $G_n(tau) = G_n(Lambda_tau)$ 在 $n >= 3$ 时是 $tau$ 的全纯函数，其导数可由定义级数逐项求导得到；当 $n$ 为奇数时 $dot(G)_n = 0$。不变量 $g_2(tau)$、$g_3(tau)$，准周期 $eta_1(tau)$，以及 $z$ 固定时的 $cal(P)_(Lambda_tau)(z)$ 与 $zeta_1(tau, z)$，在格点之外同样关于 $tau$ 复可微。把这些导数用 $E_2$、$E_4$、$E_6$ 表示，就得到 Ramanujan 型的微分公式；其中 $dot(g)_2$ 也可以写成 $E_4$ 的规范化导数。

#theorem[关于模参数的 Ramanujan 公式][
在上半平面上有
$ dot(g)_2(tau) = 2 pi upright("i") thin frac(4 pi^4, 9) lr(( E_2(tau) E_4(tau) - E_6(tau) )) $
$ dot(g)_3(tau) = 2 pi upright("i") thin frac(4 pi^6, 27) lr(( E_2(tau) E_6(tau) - E_4(tau)^2 )) $
$ dot(eta)_1(tau) = 2 pi upright("i") thin frac(-(2 pi upright("i"))^2, 144) lr(( E_2(tau)^2 - E_4(tau) )) $
]
#proof[将 $g_2$、$g_3$ 与 $eta_1$ 分别用 Eisenstein 级数表示，再代入 $E_2$、$E_4$、$E_6$ 之间的 Ramanujan 微分关系整理即得。]

关于 $tau$ 求导之后，所得函数在 $z$ 方向仍保留周期与奇偶结构，但由于格本身随 $tau$ 变化，平移公式中出现了新的修正项。

#proposition[对模参数求导后的平移公式][
集合 $Omega = lr(\{ (z, tau) in bb(C) times cal(H) | z in.not Lambda_tau \})$ 是 $bb(C) times bb(C)$ 中的开集，映射 $(z, tau) mapsto cal(P)_(Lambda_tau)(z)$ 与 $(z, tau) mapsto zeta_1(tau, z)$ 在其上全纯。固定 $tau$，则
$ dot(cal(P))(z + 1, tau) = dot(cal(P))(z, tau) $，$ dot(cal(P))(z + tau, tau) = dot(cal(P))(z, tau) - cal(P)'_(Lambda_tau)(z) $
$ dot(zeta)_1(tau, z + tau) - dot(zeta)_1(tau, z) = -zeta_1'(tau, z) $
并且
$ frac(partial, partial z) dot(zeta)_1(tau, z) = (2 pi upright("i"))^(-1) lr(( dot(cal(P))(z, tau) + dot(eta)_1(tau) )) $
此外，$dot(cal(P))(dot, tau)$ 关于 $z$ 是偶函数，$dot(zeta)_1(tau, dot)$ 是奇函数，二者在 $z = 0$ 处都为零，并且 $lim_(z -> 0) dot(zeta)_1(tau, z) = 0$。
]
#proof[对关于 $z$ 的平移公式与求导公式再关于 $tau$ 求导，并注意平移量 $tau$ 本身依赖于 $tau$；联合全纯性由格点在局部的一致分离得到。]

因此，$zeta_1$ 不仅在 $z$ 方向具有干净的周期与拟周期行为，而且在模参数方向可微，其导数仍由 Weierstrass 椭圆函数与 Ramanujan 公式控制。

== 平方自由半素数与线性型的同时取值

设 $C$ 为非负整数。记 $E_2(C)$ 为所有形如 $m = p_1 p_2$ 的自然数构成的集合，其中 $p_1$、$p_2$ 是互不相同的素数，并且都大于 $C$。于是 $E_2(C)$ 恰由两个素因子都超过 $C$ 的平方自由半素数组成。

#definition[平方自由半素数与精确商][集合 $E_2(C)$ 中的每个数恰有四个正因子，并且与任何素因子均不超过 $C$ 的非零整数互素；特别地，若 $P$ 是非零整数 $k$ 的最大素因子，则 $E_2(P)$ 中的每个数都与 $k$ 互素。设 $r$、$m$ 为自然数。称 $r$ 是 $m$ 的一个精确 $E_2(C)$-商，如果 $r divides m$ 且 $m / r in E_2(C)$。当 $r != 0$ 时，这等价于有理数商 $m / r$ 落在 $E_2(C)$ 的自然数嵌入像中。]

精确商的条件不可用自然数的取整除法代替：虽然 $19 / 3 = 6 in E_2(1)$，但 $3$ 并不是 $19$ 的精确 $E_2(1)$-商。

#definition[可容许线性型组][设 $g$ 为正整数，$a_i$、$b_i$ 为整数。称线性型组 $L_i(n) = a_i n + b_i$（$i = 1, dots, g$）是可容许的，如果对每个素数 $p$，模 $p$ 的剩余类中使某个 $L_i(n)$ 被 $p$ 整除的剩余类个数 $rho_(a, b)(p)$ 严格小于 $p$。]

记 $E(a, b) = product_(i < j) (a_i b_j - a_j b_i)$，称为该线性型组的判别式；它不为零当且仅当任意两个线性型不成比例。判别式与可容许性在平移 $b_i arrow.r b_i + a_i k$ 下都保持不变。若 $p > g$ 且没有线性型模 $p$ 恒为零，则 $rho_(a, b)(p) < p$ 自动成立；而要验证 $rho_(a, b)(m) < m$，只需找出一个模 $m$ 的剩余类 $n$，使 $m$ 不整除 $product_i L_i(n)$。

#theorem[单个线性型中的平方自由半素数][设 $a > 0$，$b$ 为整数且 $op("gcd")(a, b) = 1$。则对每个 $C$，存在无穷多个正整数 $x$ 使 $a x + b in E_2(C)$。]

#proof[本原性排除了算术级数中的局部障碍，结论由筛法与半素数在算术级数中的分布得到。]

#theorem[可容许三元组的同时取值][设 $L_i(n) = a_i n + b_i$（$i = 1, 2, 3$）为可容许的整系数线性型组，其中 $a_i > 0$，且判别式 $E(a, b) != 0$。则对每个 $C$，存在无穷多个正整数 $n$，使 $L_1(n)$、$L_2(n)$、$L_3(n)$ 中至少有两个同时属于 $E_2(C)$。更一般地，对任意 $g >= 3$ 和满足同样条件的可容许 $g$ 元组，也有无穷多个 $n$ 使其中至少两个线性型同时属于 $E_2(C)$。]

#proof[可容许性排除了小素数的局部障碍，判别式非零保证各线性型不成比例；结合筛法给出的半素数分布，即得同时取值。截距为任意整数的情形由平移不变性化归到截距非负的情形。]

#corollary[平方自由半素数的有界间隙][对每个 $C$，存在无穷多个 $m in E_2(C)$，使得存在 $m' in E_2(C)$ 满足 $m < m'$ 且 $m' - m <= 6$。]

#proof[经典三元组 $n + 1$、$n + 3$、$n + 7$ 的判别式非零，并且对所有素数可容许，应用上一定理，并注意这三个数两两之差不超过 $6$。]

#theorem[同时精确商][设 $L_i(x) = a_i x + b_i$（$i = 1, 2, 3$）为可容许的整系数线性型组，$a_i > 0$，且 $E(a, b) != 0$。设正整数 $r_1$、$r_2$、$r_3$ 两两互素，并满足 $op("gcd")(r_i, a_i) = 1$ 与 $op("gcd")(r_i, abs(a_i b_j - a_j b_i)) = 1$。则对每个 $C$，存在无穷多个正整数 $x$，使每个 $r_i$ 都是 $L_i(x)$ 的精确 $E_2(C)$-商。]

#proof[先用中国剩余定理把整除条件 $r_i divides L_i(x)$ 化为一个平移后的线性型组，再利用平移下判别式与可容许性的不变性归结为同时取值定理。]

当截距都等于 $1$ 时，无须假设三个斜率两两不同。若两个斜率相等，即 $a_i = a_j$，而 $r_i$、$r_j$ 都与 $abs(a_i - a_j)$ 互素，则只能有 $r_i = r_j = 1$。上述假设均不可减弱：三元组 $a = (2, 2, 2)$、$b = (2, 4, 6)$ 的判别式非零，但在 $p = 2$ 处不可容许，其三个线性型从不同时取 $E_2(2)$ 中的值；三元组 $a = (1, 7, 13)$、$r = (2, 3, 5)$ 的斜率两两不同、模数两两互素且每个 $r_i$ 与每个 $a_j$ 互素，但斜率之差与模数不互素，同时精确商的结论不再成立。

== Zaremba 猜想与小分母的最优界

设 $q in bb(Q)$，其正则连分数展开为 $q = floor(q) + [0; a_1, dots, a_r]$，其中每个 $a_i >= 1$。定义 $q$ 的最大部分商为 $M(q) = max_i a_i$，当 $q$ 为整数时约定 $M(q) = 0$。这个数值等于展开的部分分母序列的最大值，因而与展开的具体取法无关。Zaremba 猜想所问的是：给定分母 $q$，能否找到与 $q$ 互素的分子 $a$，使 $a / q$ 的全部部分商都不超过某个绝对常数。

#lemma[最大部分商的初等性质][整数恰好是满足 $M(q) = 0$ 的有理数，而每个非整数有理数都满足 $M(q) >= 2$。若 $0 < r < 1$，则 $M(1 - r) <= M(r) + 1$；特别地，对 $1 <= a < q$ 有 $M((q - a) / q) <= M(a / q) + 1$。若既约分数 $a / q$ 满足 $2 <= a$ 且 $2 a < q$，则其正则连分数尾部存在以 $M(a / q)$ 为界的折叠表示。全部由 1 组成的简单连分数恰好给出相邻 Fibonacci 数之比。]
#proof[前两条由正则连分数的首项与尾项结构直接得到；补数界来自 $1 - r$ 与 $r$ 的展开之间的逐项比较；折叠表示由对分子施行 Euclid 算法的归纳得到。]

#definition[Zaremba 猜想][设 $k$ 为正整数。称界 $k$ 处的 Zaremba 猜想成立，如果对每个 $q >= 2$，存在整数 $a$ 满足 $1 <= a < q$、$op("gcd")(a, q) = 1$ 且 $M(a / q) <= k$。若这样的 $k$ 存在，则称 Zaremba 猜想成立。类似地，称界 $k$ 处的素数版成立，如果上述结论对所有充分大的素数 $p$ 成立。]

界 $k$ 处的猜想关于 $k$ 单调，任一具体实例都推出全局猜想；反之，全局情形在 $k$ 处成立即给出素数版在 $k$ 处成立，阈值可取 $2$。

#proposition[小分母的最优性][界 $k$ 处的 Zaremba 猜想对每个 $k <= 4$ 都不成立，因此任何有效的全局常数都必须满足 $k >= 5$。素数版对每个 $k <= 1$ 都不成立。]
#proof[反例来自小分母：$q = 6$ 已否定 $k <= 4$，而 $q = 54$ 时与 $54$ 互素的每个分子都满足 $M(a / 54) >= 5$，等号由 $17 / 54 = [0; 3, 5, 1, 2]$ 等取到。素数版则由非整数有理数的最大部分商至少为 2 立即得到。]

对素数幂分母，Niederreiter 得到了无条件的界。其证明基于折叠归纳：若一段指数区间 $[n_0, 2 n_0)$ 内的每个指数都已有以 $(E, M)$ 为界的折叠尾部，则可把该尾部拼接到更大的指数上，从而得到全部指数的同一界。

#theorem[Niederreiter 的素数幂界][对每个 $n >= 1$，存在奇数 $1 <= a < 2^n$ 使 $M(a / 2^n) <= 3$；存在与 $3^n$ 互素的 $1 <= a < 3^n$ 使 $M(a / 3^n) <= 3$；存在与 $5^n$ 互素的 $1 <= a < 5^n$ 使 $M(a / 5^n) <= 4$。前两个界分别在 $2^2 = 4$ 与 $3^2 = 9$ 处达到最优。]

若允许上界随分母增长，则对实数 $B$ 记 $Z(q, B)$ 表示存在 $1 <= a < q$ 满足 $op("gcd")(a, q) = 1$ 且 $M(a / q) <= B$。该性质关于 $B$ 单调；取 $a = 1$ 给出平凡界 $Z(q, q)$，而 $B < 2$ 时它对任何 $q$ 都不成立。由于 $q >= 3$ 时 $log q > 1$ 且 $log (log q) > 0$，尺度 $log q / log (log q)$ 为正且大于 1。

#theorem[Moshchevitin–Murphy–Shkredov 定理][存在绝对常数 $C > 0$ 与阈值 $P_0, Q_0 >= 3$，使得在下列情形中都存在与 $q$ 互素的 $1 <= a < q$ 满足 $M(a / q) <= C log q / log (log q)$：$q$ 的所有素因子都不小于 $P_0$；$q$ 无平方因子且 $q >= Q_0$；$q = p^n$ 是固定素数 $p$ 的充分大的幂。]
#proof[这是 Bourgain–Kontorovich 方法给出的结论，此处只整理它的推论。]

#corollary[一致的 Korobov 界][存在绝对常数 $C > 0$，使每个素数幂 $q = p^n >= 3$ 以及每个无平方因子整数 $q >= 3$ 都存在与 $q$ 互素的分子 $a$ 满足 $M(a / q) <= C log q / log (log q)$。特别地，每个奇素数 $p$ 都满足这一界。]
#proof[大素因子情形由定理直接给出；对其余有限多个小素数，用 Niederreiter 型的素数幂基例处理（$p = 2, 3, 5$ 时常数可取 $4$），再由有限阈值吸收引理合并为一个常数。]

若 Zaremba 猜想成立，则有限阈值吸收引理把它与上述定理合并，给出对所有 $q >= 3$ 的一致界。反过来，常数与分母的下限都不能任意取：$q = 2$ 时 $log (log 2) < 0$ 而最大部分商至少为 2，故该尺度在 $q = 2$ 处失效；并且对任意 $C$ 都存在素数 $p$，使分子 $a = 1$（其最大部分商等于 $p$）违反该界，因此分子必须允许自由选取。

== Kloosterman zeta 级数的亚凸延拓与指数的最优性

设 $N$ 为正整数，$a : bb(N) -> bb(C)$ 为复数列。Kloosterman zeta 级数定义为
$ Z(s; N, a) = sum_(j=0)^infinity ((j+1) N)^(-2 s) a(j+1) $，
其 $M$ 阶部分和记作 $Z_M(s; N, a)$。令 $A(j) = sum_(m=0)^(j-1) a(m+1)$，与之相伴的 Abel 差分级数为
$ Z_"Abel"(s; N, a) = N^(-2 s) sum_(j=0)^infinity A(j+1) ((j+1)^(-2 s) - (j+2)^(-2 s)) $。

#definition[线性模增长与亚凸相消][称 $a$ 具有线性模增长，若存在 $B >= 0$ 使 $norm(a(j)) <= B j$ 对一切 $j >= 1$ 成立。称 $a$ 具有亚凸 Kloosterman 相消，若存在 $delta in (0, 3/2)$ 与 $C > 0$，使 $norm(sum_(j=0)^(M-1) a(j+1)) <= C M^(3/2 - delta)$ 对一切 $M$ 成立。]

这些条件在实际的 Kloosterman 序列上成立。设 $h divides op("gcd")(N, 24)$，定义 $Gamma_0(N)$ 的级扭曲乘子 $psi_(N,h,c)(d) = e_(N h)(-c d)$；当 $op("gcd")(abs(d), N) = 1$ 时有 $d^2 equiv 1 mod h$。再令
$ a_(k,N,h)(j) = S_(eta^(-3))(k, j N; psi_(N,h,j N)) $。

#lemma[$eta^(-3)$ 乘子 Kloosterman 和的界][若乘子 $psi$ 在模 $c$ 的既约剩余系上满足 $norm(psi(d)) <= 1$，则 $norm(S_(eta^(-3))(k, c; psi)) <= phi(c)$，特别地不超过 $c$。]
#proof[把和式按既约剩余系展开，逐项用乘子的模不超过一来估计；按模数本身估计则得到第二个界。]

于是 $norm(a_(k,N,h)(j)) <= N j$，即该序列具有线性模增长，且常数与频率 $k$ 无关。

#theorem[亚凸 Abel 延拓][设 $N > 0$，且 $a$ 具有线性模增长与亚凸 Kloosterman 相消，相消指数为 $delta$。则 $Z(s; N, a)$ 在 $op("Re") s > 1$ 上绝对收敛并全纯；$Z_"Abel"(s; N, a)$ 在 $op("Re") s > 3/4 - delta/2$ 上绝对收敛并全纯，且部分和 $Z_M(s; N, a)$ 在该区域上收敛到 $Z_"Abel"(s; N, a)$，两者在 $op("Re") s > 1$ 上相等。因此存在 $sigma_0 < 3/4$ 与 $op("Re") s > sigma_0$ 上的全纯函数 $F$，使 $F$ 在 $op("Re") s > 1$ 上等于 $Z$，并且 $lim_(M -> infinity) Z_M(3/4; N, a) = F(3/4)$。]
#proof[线性模增长给出 $op("Re") s > 1$ 上的绝对收敛。对部分和作 Abel 分部求和，相消界把部分和的贡献压缩为相邻幂之差，从而把收敛区域推进到 $op("Re") s > 3/4 - delta/2$；在 $op("Re") s > 1$ 上两种表示由绝对收敛的级数重排给出相等。]

若序列族 $a_k$ 一致地满足 $norm(a_k(j)) <= B (1 + abs(k))^(A_0) j$ 以及带因子 $(1 + abs(k))^A$ 的相消界，则上述延拓对 $k$ 一致：全纯函数 $F_k$、阈值 $sigma_0 < 3/4$ 与常数可以统一选取。

延拓中的阈值是精确的。

#theorem[阈值的精确性][取 $N = 1$。序列 $a(j) = j$ 具有线性模增长，但不具有亚凸相消，其部分和在 $s = 3/4$ 处发散，故不能越过 $3/4$ 延拓；序列 $a(j) = j^2$ 不具有线性模增长。另一方面，对每个 $k in bb(Z)$，$a_k^"exp"(j) = 2^abs(k) (-1)^j$ 具有亚凸相消并在 $N = 1$ 时逐点可延拓，但该族不满足多项式一致的模增长、相消与延拓；而 $a_k^"poly"(j) = (k+1)(-1)^j$ 同时满足这三项一致条件。]
#proof[无相消时部分和的实部主项增长过快，交错序列的部分和则有界；指数权使模增长随 $k$ 指数增长，而多项式权只带来多项式依赖。]

指数 $(k-1)/2$ 在超 Kloosterman 和的界中同样是最优的。设 $E$ 为有限域，$psi$ 为其上的加性特征，记
$ M_k(E, psi) = op("max")_(a in E^times) norm("Kl"_k(psi; a)) $。

#theorem[Plancherel 最优性][设 $abs(E) >= 3$，$k >= 1$，且 $psi != 1$。则
$ sqrt(((abs(E) - 2) abs(E)^k + 1) / (abs(E) - 1)^2) <= M_k(E, psi) $，
并且 $ (sqrt(3) / 2) abs(E)^((k - 1)/2) < M_k(E, psi) $。Deligne 界 $norm("Kl"_k(psi; a)) <= k abs(E)^((k - 1)/2)$ 对一切 $a in E^times$ 成立，当且仅当它对最大模 $M_k(E, psi)$ 成立。进一步，对任意 $k >= 1$、$theta < (k - 1)/2$ 与 $C in bb(R)$，存在素数 $p$ 使 $M_k(bb(F)_p, psi_p) > C p^theta$。]
#proof[对 $a$ 求和并用特征的正交性得到均方根下界，再与初等代数不等式比较得到严格形式；在素域上令 $p$ 增大，严格下界即排除了任何低于 $(k-1)/2$ 的指数。]

最后考虑合数模数与不完全和。

#theorem[平方自由模数的 Weil 界与不完全逆和][对素数 $p$ 有 $norm(S(u, v; p)) <= 2 sqrt(p) sqrt(op("gcd")(abs(u), abs(v), p))$。若 $c$ 平方自由，且每个素因子 $p divides c$ 都满足 $k = 2$ 的 Deligne 界，则模 $c$ 的 Kloosterman 和满足相应的 Weil 型界。又设素数 $p$ 满足 $k = 2$ 的 Deligne 界，$p divides.not a$，则不完全模逆和 $sum_x psi_p(a x^(-1))$，其中 $x$ 遍历区间 $[M+1, M+H]$ 中不被 $p$ 整除的整数，可写成该区间的离散 Fourier 系数与 Kloosterman 和 $S(a, h; p)$ 的线性组合，从而满足 Pólya–Vinogradov 型界。]
#proof[素数情形由非退化 Weil 界与退化情形合并得到；合数情形用中国剩余定理分解，并配以平方逆扭曲。Fourier 展开后逐项代入 Weil 界，再用区间 Fourier 系数的几何级数估计求和。]

#example[模 $3$ 的见证][在 $bb(F)_3$ 上，$k = 2$ 时 Deligne 界成立，这激活了 $c = 3$ 的合数 Weil 界与 $p = 3$ 的 Pólya–Vinogradov 界；而 $k = 0$ 时 $"Kl"_0(psi_3; 1) = 1 > 0$，Deligne 界不成立。]

== 截断五边形级数、theta 函数与多重和恒等式

#definition[记号][设 $R$ 为交换环。对 $t, q in R$ 与 $n in bb(N)$ 记 $(t; q)_n = product_(i=0)^(n-1) (1 - t q^i)$；在 $norm(q) < 1$ 的完备赋范域中再记 $(t; q)_infinity = product_(i=0)^infinity (1 - t q^i)$。对 $w != 0$ 定义乘法 Jacobi theta 函数 $theta_q(w) = (w; q)_infinity (q w^(-1); q)_infinity$，并简记 $[a; q]_infinity = theta_q(a)$。高斯 $q$-二项式系数 $binom(n, k)_q$ 对整数 $n, k$ 约定为：$n < 0$ 或 $n < k$ 时取零，其余情形取通常的 $q$-二项式系数。]

乘法 theta 函数满足反演 $theta_q(w^(-1)) = -w^(-1) theta_q(w)$ 与反射 $theta_q(q / w) = theta_q(w)$，并对任意 $k in bb(Z)$ 满足拟周期性 $theta_q(q^k w) = (-1)^k q^(-k(k-1)/2) w^(-k) theta_q(w)$；当 $norm(q) < 1$ 时其零点恰为 $q$ 的整数次幂。基的分解 $theta_q(w) = theta_(q^2)(w) theta_(q^2)(q w)$ 与变元平方恒等式 $theta_(q^2)(w^2) = theta_q(w) theta_q(-w)$ 给出各种奇偶剖分。

#theorem[Jacobi 三重积][设 $norm(q) < 1$ 且 $z != 0$，则
$ (q; q)_infinity theta_q(z) = sum_(n in bb(Z)) (-1)^n q^(n(n-1)/2) z^n . $
等价地，对 $norm(a b) < 1$ 与 $a, b != 0$，Ramanujan 的一般 theta 函数
$ f(a, b) = sum_(k in bb(Z)) a^(k(k+1)/2) b^(k(k-1)/2) $
等于 $(-a; a b)_infinity (-b; a b)_infinity (a b; a b)_infinity$。]

#proof[前一等式中取基 $a b$、变元 $z = -a$ 即得后一形式；双边级数在 $norm(a b) < 1$ 时绝对收敛，故逐项整理合法。]

theta 函数还满足加法公式 $f(a, a b^2) f(b, a^2 b) = f(a, b) psi(a b)$。在 $x = -1$ 处对 Watson 五重积求导，得到 $frac(dif, dif x) lr(|_(x = -1)) cal(Q)(x; q) = (q; q)_infinity^3 (q; q^2)_infinity^2$，其 theta 形式为
$ sum_(k in bb(Z)) (6 k + 1) q^(k(3 k + 1)/2) = phi(-q)^2 (q; q)_infinity 。 $

取 $phi(q) = f(q, q)$、$psi(q) = f(q, q^3)$，便得到 Gauss 恒等式 $(q; q)_infinity psi(q) = (q^2; q^2)_infinity^2$ 与五次恒等式 $phi(q) (q; q)_infinity^2 (q^4; q^4)_infinity^2 = (q^2; q^2)_infinity^5$。在形式 Laurent 级数中，Watson 五重积恒等式
$ (q; q)_infinity [-z; q]_infinity (q z^2; q^2)_infinity (q z^(-2); q^2)_infinity = sum_(n in bb(Z)) (-1)^n q^(n(3n-1)/2) (z^(3n) + z^(1 - 3n)) $
对任意交换环成立；同一框架还给出 Schröter 公式、Weierstrass 三项恒等式与 Warnaar 的四参数 theta 恒等式。设 $0 < norm(q) < 1$、$omega != 0$、$N >= 1$，若全纯函数 $f: bb(C)^times -> bb(C)$ 不恒为零且满足 $f(x) = omega (-x)^N f(q x)$，则它可分解为 $f(x) = Theta_0 product_(i=1)^N theta_q(x / z_i)$，其中 $Theta_0 != 0$、$z_i != 0$；当各 $z_i$ 的 $q$-轨道互不相交时，相应零点都是单零点。

#definition[广义截断五边形级数][设 $K$ 为域，$r, j in bb(N)$，$t, q in K$。定义截断多项式
$ P_r(t, q; j) = 1 - t q^((r+1) j) sum_(s=0)^(r-1) q^((j+1) s) (t q^(r j); q)_s ， $
并在 $(q; q)_j != 0$ 时定义
$ T_r(t, q; j) = (-1)^j q^((2 r + 1) binom(j, 2) + r j) t^j frac((t; q)_(r j), (q; q)_j) P_r(t, q; j) 。 $]

截断多项式满足 $P_0(t, q; j) = 1$ 与 $P_r(t, q; 0) = (t; q)_r$，其结构由多基分解 $product_(i=0)^(r-1) (t q^i; q^r)_j = (t; q)_(r j)$ 支配。在 $r = 1$ 时有 Kolitsch–Yao 型桥接：若对所有 $j < k$ 有 $(q; q)_j != 0$，则
$ (t; q)_k sum_(j=0)^(k-1) frac((-1)^j q^(k j + binom(j, 2)) t^j, (q; q)_j) = sum_(j=0)^(k-1) T_1(t, q; j) 。 $
尾级数 $U_r(t, q; k) = sum_(j=0)^infinity q^(k j) (t; q)_(r k + j)$ 在 $k >= 1$、$norm(q) < 1$ 时绝对收敛，并满足耦合递推
$ (1 - q^k) U_r(t, q; k) + t q^(2 r k + r + k) U_r(t, q; k + 1) = (t; q)_(r k) P_r(t, q; k) 。 $

#theorem[广义截断五边形定理][设 $r >= 1$、$norm(q) < 1$，$t$ 任意。则级数 $sum_(j=0)^infinity T_r(t, q; j)$ 绝对收敛，且
$ sum_(j=0)^infinity T_r(t, q; j) = (t; q)_infinity 。 $
若此外 $k >= 1$ 且 $norm(t q^(r k)) < 1$，则有限截断公式
$ frac(sum_(j=0)^(k-1) T_r(t, q; j), (t; q)_infinity) = 1 + (-1)^(k-1) sum_(n=0)^infinity R_(r, k)(t, q; n) $
成立，其中 $R_(r, k)(t, q; 0) = 0$，而对 $n >= 1$，
$ R_(r, k)(t, q; n) = frac(q^(binom(k, 2) + r k n) t^n, (q; q)_n) binom(n - 1, k - 1)_q 。 $]

#proof[余项级数与尾级数 $U_r(t, q; k)$ 满足乘积公式，结合两族尾级数的耦合递推即得有限形式；再令 $k -> infinity$，由控制收敛得到极限等式。条件 $norm(t q^(r k)) < 1$ 不可省去：在 $r = 2$、$k = 1$、$q = 1/2$、$t = (1/2)^(-5/2)$ 时余项级数发散。]

#theorem[Warnaar 多重和变换][设 $norm(q) < 1$ 且 $q != 0$，整数 $a_0 >= a_1 >= dots >= a_k$ 与整数 $b$ 满足 $a_k + b >= 0$。则对 $m in bb(N)^(k+1)$ 求和的左端多重和等于 $(q; q)_infinity^(-1)$ 乘以右端多重和：左端一般项含因子 $q^(sum_i m_i (m_i - a_i))$ 与 $(q; q)_(m_0)^(-1)$，右端一般项由 $q$-二项式系数给出，最后一个上指标为 $max(a_k + b, 0)$，且只有有限多个非零项。]

#proof[先在域上对有限截断证明单变量的代数变换，再利用 $norm(q) < 1$ 时 $1 - q^(n+1)$ 非零以及 $q$-二项式系数的一致有界性取极限。]

#corollary[$A_2$ 型 Andrews–Gordon 恒等式][对任意 $k >= 1$ 与 $norm(q) < 1$（包括 $q = 0$），模数为 $3 k + 4$ 的正号 $A_2$ 型 Andrews–Gordon 多重和恒等式成立；对 $k >= 2$，模数为 $3 k + 8$ 的负号恒等式成立。负号情形的基例为：对任意 $s, n in bb(N)$ 与 $norm(q) < 1$，
$ (q; q)_infinity sum_(m=0)^infinity frac(q^(m^2 + m n + n^2 + s m), (q; q)_m (q; q)_(m + n + s)) = q^(n^2) 。 $]

整数指标的 $q$-二项式系数满足反射对称 $binom(n, n - k)_q = binom(n, k)_q$、递推 $binom(n + 1, k)_q = q^(max(k, 0)) binom(n, k)_q + binom(n, k - 1)_q$ 及其对偶形式，并在 $norm(q) < 1$ 时有极限 $lim_(L -> infinity) binom(L, j)_q = (q; q)_j^(-1)$ 与 $lim_(L -> infinity) binom(2 L + a, L - j)_q = (q; q)_infinity^(-1)$。

记 $E(X) = (X; X)_infinity$、$E_k = E(X^k)$。则在任意交换环上有 $phi(-X) = phi(X^4) - 2 X psi(X^8)$、$phi(X)^2 = phi(X^2)^2 + 4 X psi(X^4)^2$，以及 Hirschhorn 的剖分
$ E_3 E_1^(-1) = E_4 E_6 E_16 E_24^2 (E_2^2 E_8 E_12 E_48)^(-1) + X E_6 E_8^2 E_48 (E_2^2 E_16 E_24)^(-1) ， $
而 $E^(-2)$、$E^(-8)$、$E_3^3 E_1^(-1)$ 与 $E_1 (E_3^3)^(-1)$ 的剖分形式相同。设 $p$ 为素数、$j >= 1$、$m != 0$，并记 $P_m(X) = P(X^m)$，其中 $P$ 为五边形级数，则在模 $p^j$ 的形式幂级数环中有 $P_m^(p^j k) = P_(p m)^(p^(j-1) k)$；模 $4$ 时等式 $P^4 = P_4$ 不成立，说明指数不能随意降低。

Winquist 恒等式把四重 theta 乘积除以 $(q; q)_infinity^2$ 后表示为四个 $chevron.l a^3; q^3 chevron.r_infinity$ 型乘积的交错和，并满足反对称性 $W(b, a; q) = -(b / a) W(a, b; q)$；其形式 Laurent 级数在代入 $q$ 后绝对收敛到上述解析乘积。同一形式框架下的弱 Bailey 引理给出 Durfee 平方恒等式 $E(X) sum_(n=0)^infinity frac(X^(n^2), (X; X)_n^2) = 1$。最后，对 $s in bb(N)$ 与 $norm(q) < 1$ 有 Lambert 级数恒等式
$ sum_(k >= 1) frac(k^s q^k, 1 - q^k) = sum_(n >= 1) sigma_s(n) q^n ， $
以及带交错号与只取奇数指标的变体。

#example[具体取值][在 $bb(C)$ 上取 $q = 1/2$、$a = 1$、$j = 1$，则 $lim_(L -> infinity) binom(2 L + 1, L - 1)_(1/2) = (1/2; 1/2)_infinity^(-1) != 0$；而 $binom(4, 2)_2 = 35$。]

== 黎曼 ξ 函数与紧双曲曲面的 Selberg ζ 函数

#definition[黎曼 ξ 函数][
设 $zeta$ 为黎曼 ζ 函数。定义
$ xi(s) = frac(1, 2) s (s - 1) pi^(-s/2) Gamma(s/2) zeta(s) , quad Xi(tau) = xi(1/2 + i tau) . $
]

ξ 是整函数，满足函数方程 $xi(1-s) = xi(s)$，因而 Ξ 是偶函数。它还满足反射对称 $xi(overline(s)) = overline(xi(s))$，在实轴上取实值；Ξ 取实值则对应于 ξ 在临界线 $"Re"(s) = 1/2$ 上取实值。又 $xi(0) = 1/2$，且对称中心处 $xi(1/2) > 0$。在开临界带 $0 < "Re"(s) < 1$ 内，ξ 的零点恰为 ζ 的零点，而且 ξ 的全部零点都落在该带内。

ξ 沿竖直方向指数衰减：对任意竖直带 $a <= "Re"(s) <= b$ 和任意 $delta < pi/4$，存在 $C > 0$ 使
$ abs(xi(s)) <= C e^(-delta abs("Im"(s))) . $
于是 ξ 沿每条竖直线可积，乘以至多按 $e^(delta abs(t))$（$delta < pi/4$）增长或多项式增长的函数后仍可积；特别地，$x > 0$ 时 $s -> x^(-s) xi(s)$ 沿竖直线可积。由此可以移动竖直积分线：若函数在闭带 $a <= "Re"(z) <= b$ 上连续、在开带内全纯且沿两条边可积，则两条竖直线上的积分相等；若带内只有一个单极点，则两积分之差为 $2 pi i$ 乘以该点留数。取被积函数 $xi(z)/(z-w)$，得沿 $"Re"(s) = b$ 与 $"Re"(s) = a$ 的两条积分线之差等于 $xi(w)$，其中 $a < "Re"(w) < b$。特别地，ξ 自身的竖直积分与竖直线的选取无关。

Riemann 的 Φ 核由高斯级数给出：
$ Phi(x) = 2 sum_(n=0)^infinity (2 pi^2 (n+1)^4 x^4 - 3 pi (n+1)^2 x^2) e^(-pi (n+1)^2 x^2) , quad x > 0 . $
它在正半轴上严格为正，满足模变换 $Phi(1/x) = x Phi(x)$，并在两端高斯型衰减：对任意 $delta < pi$，$Phi(x)$ 在无穷远处被 $C e^(-delta x^2)$ 控制，在原点附近被 $C e^(-delta / x^2)$ 控制。因此其 Mellin 变换在全平面收敛，且
$ integral_0^infinity x^(s-1) Phi(x) dif x = xi(s) , quad s in bb(C) ; $
折叠后即 $xi(s) = integral_1^infinity (x^(s-1) + x^(-s)) Phi(x) dif x$，而 $integral_0^infinity Phi(x) dif x = 1/2$。反演给出竖直线上的 Bromwich 公式 $frac(1, 2 pi i) integral_((c)) x^(-s) xi(s) dif s = Phi(x)$，以及中心化函数的余弦表示
$ Xi(t) = 2 integral_0^infinity e^(u/2) Phi(e^u) op("cos")(t u) dif u . $

#theorem[临界线上的零点][
对任意实数 $T$，存在 $t > T$ 使 $Xi(t) = 0$；等价地，黎曼 ζ 函数在临界线上有无穷多个零点。
]
#proof[
由 Ξ 的余弦积分表示与反演公式出发，利用 Φ 的严格正性和高斯型衰减比较积分的两段；若 Ξ 在某处之后不再变号，则所得的核无法保持正性。
]

正临界线零点的纵坐标构成闭的局部有限集（$t = 0$ 不是零点），故可按严格递增次序排成 $tau_0 < tau_1 < tau_2 < dots$，且 $tau_n -> infinity$；这一枚举是完备的。Ξ 的实零点同时也是 Hardy 的 Z 函数的零点。

以下设 $Gamma$ 为 $"PSL"(2, bb(R))$ 的余紧无挠 Fuchs 子群。它在上半平面 $bb(H)$ 上作用自由，商 $Gamma without bb(H)$ 是亏格 $g >= 2$ 的紧双曲曲面，其 Euler 示性数为偶数，Gauss–Bonnet 公式给出余体积 $4 pi (g-1)$。双曲闭球的面积不超过 $6 e^R$，以 $i$ 为中心的 Dirichlet 域是紧的基本域，于是轨道计数有统一指数界 $lr(\{ gamma in Gamma | d(z, gamma w) <= R \})$ 的基数不超过 $C e^R$。因此对 $sigma > 1$，轨道和 $sum_gamma e^(-sigma d(z, gamma w))$ 收敛。每个非单位元共轭于一个具有正平移长度的伸缩元，并可唯一写成其本原根的正整数次幂；于是非单位共轭类与本原闭测地线及正整数之间有典范双射，且 $sum_P N(P)^(-sigma)$ 对 $sigma > 1$ 收敛。

#definition[双曲 Green 核][
对 $s > 1$，记 $G_s(rho)$ 为上半平面 $bb(H)$ 上只依赖于双曲距离 $rho$ 的自由 Green 核，即自由预解核。
]

沿水平线的积分可以精确算出：
$ integral_(-infinity)^infinity G_s(d(i, x + i y)) dif x = frac(sqrt(y) e^(-(s-1/2) abs(op("log") y)), 2s-1) , $
全平面积分 $integral_(bb(H)) G_s(d(z, w)) dif mu(w) = 1/(s(s-1))$，而 Fourier–Mellin 变换为
$ integral_(bb(H)) G_s(d(i, w)) ("Im" w)^(1/2 + i t) dif mu(w) = frac(1, t^2 + (s-1/2)^2) . $
此外，$s(s-1)$ 乘以球外的积分在 $s -> infinity$ 时趋于零，而对平移长度为 $ell$ 的伸缩元的轨道积分等于 $frac(ell_0, 2 op("sinh")(ell/2)) frac(e^(-(s-1/2) ell), 2s-1)$。径向积分公式 $integral_(bb(H)) f(d(i, w)) dif mu(w) = 2 pi integral_1^infinity f(op("arccosh") u) dif u$ 及其变体给出 horocyclic 变换的唯一性：若连续函数的该变换恒为零，则它本身恒为零。

#theorem[预解恒等式][
设 $s, a > 1$，$s != a$，$z, w in bb(H)$，则
$ integral_(bb(H)) G_s(d(z, zeta)) G_a(d(zeta, w)) dif mu(zeta) = frac(G_s(d(z, w)) - G_a(d(z, w)), a(a-1) - s(s-1)) . $
]
#proof[
利用两点传递性把积分化为只依赖 $d(z, w)$ 的径向卷积，再用 horocyclic 变换把卷积化为两个预解因子之积，反演即得。
]

对这样的 $Gamma$，令 $F$ 为 Dirichlet 基本域，自守 Green 核为 $K_s(z, w) = sum_(gamma in Gamma) G_s(d(z, gamma w))$。它对称，关于 $w$ 在 $F$ 上有统一的 $L^2$ 界，且总质量仍为 $1/(s(s-1))$。由 $R_s f(z) = integral_F K_s(z, w) f(w) dif mu(w)$ 定义 $L^2(F)$ 上的预解算子；它是自伴的 Hilbert–Schmidt 算子，算子范数不超过 $1/(s(s-1))$，核为零，并满足 $R_s - R_a = (a(a-1) - s(s-1)) R_s R_a$。由紧自伴单射算子的谱定理，离散 Laplace 算子在 $L^2(F)$ 上有谱分解。预解的迹按谱分解求和后，可几何地展开为 $Gamma$ 的轨道积分之和；与 Selberg Euler 乘积的对数导数（按本原闭测地线与绕数求和）比较，即得 $s > 1$ 上的 Selberg 预解迹公式。

#theorem[Selberg ζ 函数][
余紧无挠 Fuchs 群 $Gamma$ 的 Selberg ζ 函数 $Z_Gamma$ 可延拓为整函数；在 $"Re"(s) > 1$ 上它等于其 Euler 乘积，且对数导数有按本原闭测地线与绕数求和的精确展开；$s = 1$ 是它的单零点；并且它满足函数方程。
]
#proof[
从 $s > 1$ 上的预解迹公式与离散 Laplace 算子的谱数据出发，构造一个整函数候选，在右半平面上与 Euler 乘积比对，再利用轨道积分的解析延拓得到函数方程。
]

== 黎曼 zeta 函数在水平直线上的光滑近似函数方程

设 $t>0$，并记 $X(t)=sqrt(t/(2 pi))$。本节在水平带 $1/2<=sigma<=B$ 上给出 zeta 函数实部的显式光滑近似函数方程：先建立 Gamma 商核在水平直线上的显式 Stirling 估计，再把它转成轮廓积分的误差包络，最后利用和式关于 $sigma$ 的单调性把逐点估计化为有限个网格点上的验证。整个叙述对参数 $A$（控制光滑有理权的宽度）与 $B$（控制水平带的右端）是一致的。

#definition[Gamma 商核与对数余项][设 $t>0$。对 $z,w in bb(C)$，定义规范化的 Gamma 商核
  $ H_t(z,w) = frac(Gamma(z+w), Gamma(z)) exp(- i frac(pi,4) w) X(t)^{-w}, quad X(t) = sqrt(frac(t, 2 pi)), $
  以及它的对数余项
  $ R_t(z,w) = log Gamma(lr((z+w)/2)) - log Gamma(z/2) - frac(w,2) log lr((frac(t,2) i)). $
  记 $K_A$ 为与参数 $A$ 相应的有理权核，它在垂直直线上的取值由 $H_t$ 的规范因子给出。]

对核的估计全部归结为对 $R_t$ 的估计。

#lemma[核的带状估计与 Stirling 近似][若 $t>0$，且 $(z+w)/2$ 与 $z/2$ 均位于切开的复平面内，则 $H_t(z,w)=exp(R_t(z,w))$。设 $A>=6$ 且 $1/2<=a<=A-1/2$，则
  $ norm(K_A(a+i v))<=frac(12,5) $
  对一切实数 $v$ 成立，而在 $abs(v)>=A/pi$ 时有指数衰减
  $ norm(K_A(a+i v)) <= 3 frac(pi, A) exp(- frac(pi, A) abs(v)). $
  对 $H_t$ 本身，在垂直带 $a_0<=op("Re") z<=b_0$ 上有一致的多项式增长界，在中段 $abs(v)<=t/2$ 上有更精细的指数界；相应的 $R_t$ 在 $abs(v)<=t/5$ 上满足二次余项估计。又设 $B>=1$：当 $t>=max(4 B, 32)$ 且 $-B<=x<=B$ 时，$norm(Gamma(x+i t))$ 有一致的下界；当 $0<=sigma<=B$ 且 $t>=max(4 B, C_chi(B))$ 时，函数方程的前置因子
  $ frac(overline(Gamma(1-overline(s))), Gamma(s)), quad s = sigma + i t, $
  可由显式 Stirling 公式一致地近似，而极点项 $norm((K_A(-s)-K_A(1-s))/Gamma(s))$ 在 $t>=max(4 B, max(32, A/pi))$ 时亦有一致界。]

#theorem[水平直线上的光滑近似函数方程][设 $1<=B$，$6<=A$，$B+2<=A$，$8 A^2<=t$，且 $1<=N<=t/(2 pi)$。记
  $ S_N(sigma) = sum_(k=1)^N k^{-sigma} w_A(log(X(t)/k)) c_k(t), $
  其中 $w_A$ 是光滑的有理权，$c_k(t)$ 是第 $k$ 项中的余弦振荡因子。则对一切 $1/2<=sigma<=B$，
  $ abs(op("Re") zeta(sigma+i t) - S_N(sigma)) <= E(t,A,B,N), $
  其中 $E(t,A,B,N)$ 是由直线 $op("Re") w=a$ 上的主余项积分界与直线 $op("Re") w=A-1$ 上的尾项积分界显式组合而成的误差包络。]

#proof[把积分表示的轮廓移到直线 $op("Re") w=a$ 与 $op("Re") w=A-1$ 上。水平直线上的显式 Stirling 公式给出前置因子的一致近似，$Gamma$ 模的下界与核的带状估计控制被积函数，极点项由有理权核在 $-s$ 与 $1-s$ 处的差给出另一显式界；二次余项估计处理中段 $abs(v)<=t/5$，多项式增长界处理两端。求和按 $X(t)$ 截断到前 $N$ 项，两条直线上的积分界合并为 $E(t,A,B,N)$。]

误差包络由两部分组成。直线 $op("Re") w=a$ 上的主余项界以 $R=sqrt(t)/3$ 为截断半径、以 $c=pi/A$ 为衰减率，其主项形如 $frac(1+frac(3,2) q_max, pi t/2)$ 乘以核的常数因子，其中 $q_max$ 由 $R^2/2$、$a_1 R$ 与 $a_0$ 的一次组合除以 $t/2$ 给出；直线 $op("Re") w=A-1$ 上的尾项界形如 $frac(12,5) frac(A, pi^2) exp(delta_1)$ 再加上一个由极点项贡献的 $4/pi$ 阶项，其中 $delta_1$ 是由 $A$ 与 $B$ 的一次、二次组合除以 $t$ 得到的指数小量。两者都是参数的显式初等函数，不含未定的隐含常数，因而可以直接用于数值验证。

和式 $S_N(sigma)$ 关于 $sigma$ 具有单调性，因而只需在区间端点处求值即可得到整段上的下界。

#proposition[单调端点下界][设 $t>0$，$N<=t/(2 pi)$，且 $a<=sigma<=b$。由和式在 $a$ 与 $b$ 两端处的项显式组合而成的量 $L(t,A,N,a,b)$ 满足
  $ L(t,A,N,a,b) <= S_N(sigma). $]

#corollary[一致网格的正性归约][设在区间 $[sigma_1,sigma_2]$ 上有 $abs(op("Re") zeta(sigma+i t)-S_N(sigma))<=E$，并把该区间等分为 $K$ 个子区间。若在每个子区间 $[a_j,b_j]$ 上都有 $E<L(t,A,N,a_j,b_j)$，则对一切 $sigma in [sigma_1,sigma_2]$ 均有 $op("Re") zeta(sigma+i t)>0$。特别地，取 $E=E(t,A,B,N)$ 即得适用于上述显式误差包络的版本。]

#remark[定点求值与零点隔离的验证][上述估计所需的核求值可以在纯整数的有符号定点表示（以 $10^9$ 为单位）下进行，其结果与基于整数环的求值器一致；求和时把实部与虚部的正负部分分别累加，以避免有符号进位。配合交错符号网格与倒数纵坐标和的通用验证子，这些估计可用于 Turing 方法的零点隔离以及 Backlund 技巧的认证。]

== 有理数域上的 Linnik 定理：盒样条光滑核与显式公式的围道估计

设 $delta > 0$。对函数 $g$ 与 $u in bb(R)$，一步归一化盒卷积定义为
$ (T_delta g)(u) = delta^(-1) integral_(u-delta)^u g(t) dif t. $
令 $B_(delta,1)$ 为区间 $[0,delta]$ 上的示性函数乘以 $delta^(-1)$，并递归地令
$ B_(delta,k+2) = T_delta B_(delta,k+1). $
于是 $B_(delta,k)$ 是步宽为 $delta$ 的 $k$ 重归一化盒样条。

#definition[固定支撑的盒样条权][
  对正整数 $ell$，令 $delta_ell = 1/(2 ell)$，并置
  $ w_ell (u) = B_(delta_ell, ell)(u - 1/2), quad u in bb(R). $
]

由构造，$B_(delta,k)$ 处处非负，并且当 $k >= 1$ 时在 $[0,k delta]$ 之外为零。因此 $w_ell$ 处处非负、支撑于 $[1/2,1]$，且满足 $w_ell(u) <= 2 ell$；当 $ell >= 2$ 时它在 $bb(R)$ 上连续，并且总是 Lebesgue 可积的。记其双边 Laplace 变换为
$ F_ell(z) = integral_(-infinity)^infinity w_ell(u) e^(-z u) dif u. $
由 $ell$ 重卷积的结构可得闭式：当 $z != 0$ 时
$ F_ell(z) = e^(-z/2) lr(( frac(1 - e^(-z/(2 ell)), z/(2 ell)) ))^ell, $
而 $F_ell(0) = 1$，这与 $integral w_ell(u) dif u = 1$ 一致。当 $sigma$ 与 $x$ 为实数时，$F_ell(-sigma log x)$ 的虚部为零。此外，当 $ell >= 3$ 时，$w_ell$ 是可容许的围道权：其变换在所需的带状区域内全纯，并沿竖直线具有足以使围道积分绝对收敛的衰减。

#theorem[主项与 Siegel 零点][
  设 $ell >= 2$。若 $x >= e^(2 ell)$，则
  $ (ell / log x)^ell x <= op("Re") F_ell(-log x), $
  而对任意 $x > 1$ 该实部均为正。又若 $0 < beta_1 < 1$ 且 $c <= 1$，则
  $ (1/4) min(1, (1-beta_1) log x) op("Re") F_ell(-log x) <= op("Re") F_ell(-log x) - c op("Re") F_ell(-beta_1 log x). $
]

#proof[
  把闭式代入 $z = -log x$，并利用 $x >= e^(2 ell)$ 时 $x^(1/(2 ell)) >= 2$，即得主项下界，正性则由 $w_ell$ 非负与 $x^u$ 为正直接得到。零点差估计将 $F_ell(-beta_1 log x)$ 与 $F_ell(-log x)$ 的闭式相除后逐因子估计，被减项相对于主项的损失由因子 $min(1, (1-beta_1) log x)$ 控制。
]

同一族闭式还给出沿竖直方向的估计。若 $ell >= 1$、$x > 1$ 且 $op("Re") s >= 0$，则
$ abs(F_ell(-s log x)) <= x^(op("Re") s). $
若进一步 $ell >= 2$、$x >= e^(2 ell)$ 且 $s != 0$，则
$ abs(F_ell(-s log x)) <= 4^ell norm(s)^(-ell) x^(-(1-op("Re") s)) op("Re") F_ell(-log x). $
特别地，在竖线 $op("Re") s = -1/2$ 上有
$ abs(F_ell(-(-1/2 + i t) log x)) <= x^(-1/4) (4 ell / log x)^ell norm(-1/2 + i t)^(-ell). $

下面转到有理模一侧。设 $d$ 为正整数，记 $frak(m)_d$ 为有限部分为 $d$ 的有理模，$phi$ 为欧拉函数。

#proposition[有理模的导子与射线类群][
  $frak(m)_d$ 的有限部分的绝对范数为 $d$，它在 $bb(Q)$ 上的解析导子也等于 $d$。模 $frak(m)_d$ 的射线类群与射线类特征的个数都等于 $phi(d)$；由 $frak(m)_d$ 诱导的每个本原特征的导子范数不超过 $d$，且特征在任意类上的取值模长为 $1$。
]

设 $L(s, chi)$ 为射线类 Hecke L-函数。它在每个 $rho != 1$ 处解析，其在 $rho$ 处的零点重数等于它在该点的非负解析阶；特别地，若 $beta_1 < 1$ 是单实零点，则该解析阶为 $1$。若 $chi$ 是二次射线类特征而 $L(s,chi)$ 有实零点 $beta < 1$，则 $1-beta$ 具有显式的正下界。

记 $a_chi(n)$ 为模 $frak(m)_d$ 的对数导数系数。若 $p > d$ 为素数，则 $a_chi(p) = chi(frak(p)) log p$，其中 $frak(p)$ 是 $p$ 上方的素理想。一般地有 $norm(a_chi(n)) <= log n$，并且对非素的 $n$，除 $n$ 为素数的高次幂外均有 $a_chi(n) = 0$。特征的正交关系可以用来检测素数 $p > d$ 是否落在给定的剩余类 $a mod d$ 中。

#theorem[显式公式中的围道估计][
  假设不超过 $x$ 的素数中没有属于剩余类 $a mod d$ 的，则光滑化的特征和由高次素数幂的贡献控制。在显式公式中，沿竖线 $op("Re") s = -1/2$ 的积分之和以及 $s = 0$ 处零点阶的贡献之和都有显式上界；这两个上界与高次素数幂一侧的界一起，相对于 $d^(-5/2) op("Re") F_ell(-log x)$ 都给出幂次节省。
]

#proof[
  对数导数系数把素数贡献与高次素数幂贡献分开：素数贡献由正交关系与“无素数”的假设消去，剩下的部分用 $norm(a_chi(n)) <= log n$ 估计。竖线积分用上面的左竖线界逐特征求和，$s = 0$ 处的项用零点重数与解析阶的对应关系处理；两者的界都含有 $d$ 的负幂，足以压过 $F_ell(-log x)$ 中的 $x$ 因子。
]

以上估计合起来给出了 $bb(Q)$ 上 Linnik 定理所需的全部解析输入。

== Steinhaus 随机乘法函数的一阶矩与 Dirichlet Sidon 常数

设 $bb(T)^bb(N)$ 为可数重圆环面，即满足 $abs(z_k) = 1$ 的序列 $z = (z_k)_(k >= 0)$ 所成的紧交换群，赋以归一化 Haar 概率测度 $mu$。记 $p_0 = 2, p_1 = 3, dots$ 为素数的严格递增枚举，$v_(p_k)(n)$ 为 $n$ 的素因子指数，并约定 $0$ 与 $1$ 的指数向量为零；又记 $Omega(n) = sum_k v_(p_k)(n)$ 为计重数的素因子总数。

#definition[Steinhaus 特征、一阶矩与 Dirichlet Sidon 常数][
对正整数 $n$，令
$ chi_n(z) = product_(k >= 0) z_k^(v_(p_k)(n)) $，
则 $chi_n$ 是 $bb(T)^bb(N)$ 上的特征。对有限集 $J subset bb(N)_+$，定义其一阶绝对矩为
$ M_1(J) = integral_(bb(T)^bb(N)) norm(sum_(n in J) chi_n(z)) dif mu(z) $，
并记 $M_1(x) = M_1(lr(\{ n in bb(N)_+ mid n <= x \}))$。同一谱的 Sidon 常数记作
$ "Sid"_"Dir"(J) = sup lr(\{ sum_(n in J) abs(c_n) mid norm(sum_(n in J) c_n chi_n)_(L^infinity(mu)) <= 1 \}) $。
]

与 $Omega$ 有关的自然有限集是齐次素因子壳层
$ N_Omega(m, x) = lr(\{ n in bb(N)_+ mid n <= x and Omega(n) = m \}) $。
若 $J$ 中各数的素因子的指标均小于 $r$，则到前 $r$ 个素数坐标的投影把 $mu$ 推前为 $bb(T)^r$ 上的 Haar 概率测度，从而 $M_1(J)$ 与 $"Sid"_"Dir"(J)$ 都可在 $r$ 维多面环面上计算；这样的 $r$ 对任意有限集 $J$ 都存在，例如取 $r = pi(max J)$。

#lemma[Parseval 恒等式与初等界][
对任意非空有限集 $J subset bb(N)_+$，有
$ integral_(bb(T)^bb(N)) norm(sum_(n in J) chi_n(z))^2 dif mu(z) = abs(J) $，
因而 $1 <= M_1(J) <= sqrt(abs(J))$。若对每个 $n in J$ 都有 $Omega(n) <= m$，则
$ 2^(-m slash 2) sqrt(abs(J)) <= M_1(J) <= sqrt(abs(J)) $。
]

#proof[特征 $chi_n$ 两两正交，故平方矩等于系数的平方和之和，即 $abs(J)$；上界由 Cauchy–Schwarz 不等式得到，下界由 $J$ 中任一特征的模恒为 $1$ 得到。第二组界是圆周上 $L^1$ 范数的超收缩不等式对 $m$ 个坐标的乘积形式。]

例如 $M_1(lr(\{1, 2\})) = 4 slash pi$。壳层 $N_Omega(0, x)$ 恒为 $lr(\{1\})$，而 $N_Omega(1, x)$ 恰由不超过 $x$ 的素数组成。

#theorem[壳层的计数渐近][
对每个固定的整数 $m >= 1$，
$ abs(N_Omega(m, x)) tilde.eq frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) $。
更一般地，对任意 $delta in (0, 2)$，存在 $x_0 >= 16$ 与只依赖于 $delta$ 的常数 $0 < c_1 <= c_2$，使得当 $x >= x_0$ 且 $1 <= m <= (2 - delta) log log x$ 时，
$ c_1 frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) <= abs(N_Omega(m, x)) <= c_2 frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) $。
]

#proof[固定 $m$ 的情形是 Landau 定理，其证明用到无平方因子数的比较以及非平方因子均被某个 $p^2$ 整除这一事实所给出的上界。一致界是 Selberg 的 Sathe–Selberg 估计：一方面由素数定理得到 $m = 1$ 的两侧 Chebyshev 界，另一方面在 $m <= 2 L$ 的范围内 Poisson 权 $L^m slash m!$ 支配 $sqrt(L)$，再作归纳。]

#theorem[齐次壳层上的一阶矩下界][
存在绝对常数 $c > 0$，使得对一切实数 $x >= 16$ 与整数 $1 <= m <= frac(log log x, 2 e)$，有
$ c sqrt(abs(N_Omega(m, x))) <= M_1(N_Omega(m, x)) <= sqrt(abs(N_Omega(m, x))) $。
特别地，在同一范围内 $M_1(N_Omega(m, x))$ 与 $sqrt(frac(x, log x) frac((log log x)^(m - 1), (m - 1)!))$ 同阶，常数与 $m, x$ 无关。
]

#proof[下界是 Bondarenko–Seip 的估计。把素数坐标按 $sqrt(x)$ 分为光滑部分与粗糙部分，在粗糙坐标上用超收缩不等式，在光滑坐标上用 Parseval 正交性与四阶矩的乘积正交性；关键的算术输入是倒数和的上界 $sum_(b in N_Omega(k, x)) 1 slash b <= C (log log x)^k slash k!$（及其 Abel 求和得到的下界），粗糙壳层的 Rankin–Mertens Euler 乘积上界，以及成对能量 $sum_(v, w) 1 slash max(v, w)^2$ 的一致有界性。上界仍由 Cauchy–Schwarz 不等式给出，计数部分则用上一条定理。]

#theorem[整区间一阶矩的阶][
存在绝对常数 $0 < c <= C$，使得对一切实数 $x >= 16$，
$ c frac(sqrt(x), (log log x)^(1 slash 4)) <= M_1(x) <= C frac(sqrt(x), (log log x)^(1 slash 4)) $。
因此 $lim_(x -> infinity) M_1(x) slash sqrt(x) = 0$，即随机乘法函数在整区间上具有优于平方根的抵消。
]

#proof[这是 Harper 的结果。小 $x$ 时把分母换成 $"max"(1, log log x)$ 即可使两端对一切 $x >= 2$ 成立；上界所需的素因子分解与超收缩估计和齐次情形同源，下界则由各壳层的贡献叠加得到。]

#theorem[Dirichlet Sidon 常数的阶][
对任意非空有限集 $J subset bb(N)_+$，有 $1 <= "Sid"_"Dir"(J) <= sqrt(abs(J))$，且 $"Sid"_"Dir"(N_Omega(1, x)) = 1$。对整区间，对任意 $epsilon > 0$，当 $x$ 充分大时
$ frac(sqrt(x), exp((1 slash sqrt(2) + epsilon) sqrt(log x log log x))) <= "Sid"_"Dir"(lr(\{1, dots, floor(x)\})) <= frac(sqrt(x), exp((1 slash sqrt(2) - epsilon) sqrt(log x log log x))) $，
等价地，该 Sidon 常数等于 $sqrt(x) exp(-(1 slash sqrt(2) + o(1)) sqrt(log x log log x))$。对每个固定的 $m >= 1$，存在只依赖于 $m$ 的常数 $0 < c_m <= C_m$ 与 $x_0 >= 3$，使得当 $x >= x_0$ 时
$ c_m frac(x^((m - 1) slash (2 m)), (log x)^((m - 1) slash 2)) <= "Sid"_"Dir"(N_Omega(m, x)) <= C_m frac(x^((m - 1) slash (2 m)), (log x)^((m - 1) slash 2)) $。
]

#proof[整区间的上界把指数向量按前 $r_0 = pi(floor(sqrt(x)))$ 个素数坐标与其余坐标分裂，对低素数坐标作 Haar 平均以提取切片，再把 $k$ 次齐次切片支集嵌入 $k$ 重粗糙壳层，并用 Bohnenblust–Hille 不等式与 Parseval 估计控制系数和；下界是在光滑壳层上应用 Kahane–Salem–Zygmund 构造。固定 $m$ 的两端估计是 Balasubramanian–Calado–Queffélec 的齐次结果，其下界归结为按坐标分块的 Fourier 投影与拼接的 Weissler–Sidon 切片估计。]
#context metadata(counter(page).get().first()) <pages>
