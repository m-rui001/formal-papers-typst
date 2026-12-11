== 随机指派问题与 Mézard–Parisi 空腔方程

设 $iota$ 为有限指标集，$w : iota times iota -> bb(R)$ 为权函数。完全二部图上的每个完美匹配由一个双射 $sigma in frak(S)_iota$ 给出。

#definition[匹配代价与最小指派代价][
称 $C_w(sigma) = sum_(i in iota) w(i, sigma(i))$ 为双射 $sigma$ 所对应完美匹配的总权；称
$ c(w) = op("min")_(sigma in frak(S)_iota) C_w(sigma) $
为 $w$ 的最小指派代价。
]

记 $cal(B)_iota$ 为 $iota times iota$ 上双随机矩阵全体所成的 Birkhoff 多面体。

#theorem[Birkhoff–von Neumann 松弛与弱对偶][
$ c(w) = op("inf")_(M in cal(B)_iota) sum_(i, j in iota) w(i, j) M_(i, j) $，并且该下确界可由某个双随机矩阵取到。又若势函数 $u, v : iota -> bb(R)$ 满足 $u(i) + v(j) <= w(i, j)$ 对一切 $i, j in iota$ 成立，则 $c(w) >= sum_i u(i) + sum_j v(j)$。
]

#proof[
置换矩阵是双随机矩阵的极点，其凸包恰为 $cal(B)_iota$。线性函数在紧多面体上取到最小值，而它在极点上的最小值就是 $c(w)$。弱对偶不等式只需把 $u(i) + v(j) <= w(i, j)$ 逐项乘以 $M_(i, j)$ 并利用行和、列和均为 $1$。
]

特别地，任何双随机矩阵给出的随机化匹配，其期望代价都不小于 $c(w)$；当权函数本身来自随机阵列时，这给出最小指派代价的一个下界。

现设 $(Omega, P)$ 为概率空间，$X_(i, j) : Omega -> bb(R)$ 为一族随机变量。若它们的共同分布 $mu$ 是支撑在 $[0, infinity)$ 上的概率测度，且诸 $X_(i, j)$ 相互独立，则称 $(X_(i, j))$ 为以 $mu$ 为共同分布的独立同分布非负阵列。

#theorem[尾偏差概率的典范化][
设 $mu$ 为 $bb(R)$ 上的概率测度，$mu^(iota times iota)$ 为坐标空间 $iota times iota -> bb(R)$ 上的乘积测度。若 $(X_(i, j))$ 是以 $mu$ 为共同分布的独立同分布非负阵列，则它将 $P$ 推前为 $mu^(iota times iota)$；特别地，重新标度后的最小指派代价的尾偏差概率在 $(Omega, P)$ 上与在典范乘积空间上相等。
]

#proof[
独立同分布性正是乘积测度的刻画，故推前测度由各坐标的分布唯一确定；尾偏差概率只依赖于联合分布。
]

称支撑在 $[0, infinity)$ 上的概率测度 $mu$ 具有指数为 $d > 0$ 的幂律下尾，若
$ op("lim")_(x -> 0^+) mu((-infinity, x]) / x^d = 1 $。
形状参数为 $d$ 的单位尺度 Weibull 分布具有指数 $d$ 的幂律下尾；单位速率指数分布与 $(0, 1]$ 上的均匀分布都具有指数 $1$ 的幂律下尾。下尾指数刻画了权值在零附近的疏密：$d$ 越小，小权值出现的机会越大，最优匹配越倾向于选取许多很小的边。它也正是空腔方程中核函数 $y -> d (x + y)^(d - 1)$ 的来源。

对 $d, lambda in bb(R)$ 与 $f : bb(R) -> bb(R)$，定义截断空腔算子
$ (T_(d, lambda) f)(x) = op("exp")(-integral_(-x)^lambda (d (x + y)^(d - 1) f(y))_+ dif y) $
与全直线空腔算子
$ (T_d f)(x) = op("exp")(-integral_(-x)^infinity (d (x + y)^(d - 1) f(y))_+ dif y) $，
其中积分发散时约定算子取值为 $0$。在 $[-lambda, lambda]$ 上几乎处处强可测、取值于 $[0, 1]$ 且满足 $f(x) = (T_(d, lambda) f)(x)$ 的函数称为截断空腔解；取值于 $[0, 1]$ 且在全直线上满足 $f(x) = (T_d f)(x)$ 的函数称为全直线空腔解。在 $d = 1$、$lambda = frac(2, 3) op("log") 2$ 时，光滑的 logistic 剖面 $x -> frac(3, 2) / (1 + op("exp")(3 x / 2))$ 是截断空腔方程的解；在 $d = 1$ 时，$x -> (1 + op("exp") x)^(-1)$ 是全直线空腔方程的解。

#theorem[全直线空腔解的尾部衰减与熵][
设 $d >= 1$，$f$ 为全直线空腔方程的解。则对一切 $x >= 0$，
$ f(x) <= op("exp")(-(d f(0) / 2^d) x^d) $，
特别地 $op("lim")_(x -> +infinity) f(x) = 0$；并且 $x -> -f(x) op("log") f(x)$ 在 $bb(R)$ 上可积，故熵泛函
$ cal(E)(f) = d integral_(bb(R)) (-f(x) op("log") f(x)) dif x $
有定义。
]

#proof[
在不动点方程中用 $f <= 1$ 估计核并作迭代，可得关于 $x^d$ 的指数型上界，右端随 $x$ 增大而趋于零，由此得到边界极限与可积性；可积性亦可由解的取值范围与尾部估计直接推出。
]

对截断空腔解，函数 $x -> -f(x) op("log") f(x)$ 在 $[-lambda, lambda]$ 上同样自动可积，相应的截断熵为 $d integral_(-lambda)^lambda (-f(x) op("log") f(x)) dif x$。

#example[$d = 1$ 的显式解][
取 $d = 1$，则 $f(x) = (1 + op("exp") x)^(-1)$ 是全直线空腔解。由 $f(0) = 1 / 2$ 与尾部估计，它满足 $f(x) <= op("exp")(-x / 4)$，因而其熵泛函有限。
]
