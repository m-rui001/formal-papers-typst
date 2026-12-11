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
