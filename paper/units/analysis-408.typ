== 特殊函数的积分表示与渐近估计

对 $a, alpha, beta > 0$，函数 $x^beta op("exp")(-a x^alpha)$ 在 $[0, infinity)$ 上有唯一极大点，由此得到一类可反复使用的吸收不等式。

#theorem[指数多项式的最优界][
设 $a, alpha, beta > 0$。对一切 $x >= 0$，
$ x^beta op("exp")(-a x^alpha) <= lr(( beta / (a alpha upright("e")) ))^(beta / alpha) $，
等号当且仅当 $x = lr(( beta / (a alpha) ))^(1 / alpha)$。
]
#proof[对 $x > 0$ 取对数求导，驻点唯一且为极大点，而 $x = 0$ 处函数值为零。取 $beta = 1$、$alpha = 1$ 即得线性情形 $x op("exp")(-a x) <= 1/(a upright("e"))$。]

#definition[广义 Dawson 积分][
对 $lambda, p, x in bb(R)$，令
$ F(lambda, p, x) = op("exp")(-lambda x^p) integral_0^x op("exp")(lambda u^p) dif u $，
并称 $D(x) = F(1, 2, x)$ 为经典 Dawson 积分。
]

当 $lambda > 0$、$p > 0$、$x > 0$ 时 $F$ 取正值，并在 $(0, infinity)$ 上满足一阶线性方程 $F' = 1 - lambda p x^(p-1) F$；$D$ 为奇函数，$p = 1$ 时 $F$ 有初等闭式。

#theorem[广义 Dawson 积分的阈值渐近][
设 $lambda > 0$。若 $p > 1$，则
$ lim_(x -> infinity) x^(p - 1) F(lambda, p, x) = 1 / (lambda p) $，
从而 $F(lambda, p, x) -> 0$；若 $p = 1$，则 $F -> 1 / lambda$；若 $0 < p < 1$，则 $F -> infinity$。
]
#proof[将积分改写为 $x op("exp")(-lambda x^p) integral_0^1 op("exp")(lambda x^p v^p) dif v$，再对端点 $v = 1$ 附近的贡献作 Laplace 型展开；次临界情形由单调性比较得到。]

其离散类比 $S_n(lambda, p) = sum_(k=1)^n 1/k op("exp")(-lambda ((op("log")(n + 1))^p - (op("log")(k + 1))^p))$ 在 $lambda > 0$、$p > 0$ 时同样以 $p > 1$ 为趋于零的阈值。记 $K(z) = integral_0^1 op("exp")(-z(1 - u^2)) dif u$，则 $D(x) = x K(x^2)$，且对一切 $z in bb(R)$ 有
$ op("exp")(-z^2) <= K(z^2) <= 1 $ 及 $1/(2(1 + z^2)) <= K(z^2)$；复 Dawson 积分 $op("exp")(-z^2) sqrt(pi)/2 op("erfi")(z)$ 是整函数并满足同一微分方程。

记 $Gamma(a, x) = integral_x^infinity t^(a - 1) op("exp")(-t) dif t$ 为上不完全 Gamma 函数。

#theorem[对角不完全 Gamma 函数与 Ramanujan 函数的三项渐近][
当 $x -> infinity$ 时，
$ upright("e")^x x^(-x) Gamma(x + 1, x) = sqrt(pi x / 2) + 2/3 + sqrt(2 pi)/(24 sqrt(x)) + O(1/x) $。
若 $Q(n) = sum_(k=1)^n n!/(n^k (n - k)!)$，则 $Q(n) = upright("e")^n n^(-n) Gamma(n + 1, n) - 1$，因而
$ Q(n) = sqrt(pi n / 2) - 1/3 + sqrt(2 pi)/(24 sqrt(n)) + O(1/n) $。
]
#proof[由平移后的 Laplace 表示 $upright("e")^x x^(-x) Gamma(x + 1, x) = x integral_0^infinity (1 + u)^x op("exp")(-x u) dif u$ 在 $u = 0$ 附近展开被积函数，并估计 $u -> infinity$ 处的尾部；$Q$ 的表示由逐项积分得到。]

误差函数一侧，$op("erfc")(x) = 2/sqrt(pi) integral_x^infinity op("exp")(-t^2) dif t$ 在 $x > 0$ 处有任意阶的分部积分渐近展开，其 $M$ 项部分和的误差严格小于首个被略去项的模；而 $op("log")(op("erfc")(x)/2)$ 在 $bb(R)$ 上严格凹。

设 $psi = Gamma'/Gamma$ 为 digamma 函数。它在 $(0, infinity)$ 上凹，并满足严格半步不等式 $1/(2z) < psi(z + 1/2) - psi(z)$。

#theorem[Gauss 乘法公式][
设 $m$ 为正整数，$z in bb(C)$ 且 $m z in.not -bb(N)$，则
$ sum_(j=0)^(m-1) psi(z + j/m) = m (psi(m z) - op("log") m) $。
]
#proof[把 $psi(m z) - psi(z)$ 写成 $m$ 个步长为 $1/m$ 的差分之和，并与 $x -> infinity$ 时的渐近 $psi(x + s) - op("log") x -> 0$ 比较；$m = 2$ 即 Legendre 倍元公式。]

函数 $g(k) = op("log") k - psi(k)$ 在 $(0, infinity)$ 上严格递减并双射到 $(0, infinity)$，且 $1/k - op("log")(1 + 1/k) <= g(k) <= 1/k$；其逆给出 Gamma 族形状参数的极大似然估计。高阶反射公式
$ psi^{(m)}(x) + (-1)^(m + 1) psi^{(m)}(1 - x) = -pi^(m + 1) op("cot")^{(m)}(pi x) $
则把余切的各阶导数与多伽马函数联系起来，并给出 Bernoulli 数在有理点处的取值。

归一化 Fresnel 积分 $C(z), S(z)$ 在 $z -> infinity$ 时满足
$ abs(C(z) - 1/2 - op("sin")(pi z^2 / 2)/(pi z)) <= 2/(pi^2 z^3) $，
且 Cornu 螺线永不经过点 $(1/2, 1/2)$。相应地，尾积分 $integral_a^infinity op("exp")(i y^2) dif y$ 与 $-op("exp")(i a^2)/(2 i a)$ 之差的模不超过 $1/(2a^3)$，由此定义的过渡函数 $cal(F)(x) = 2 sqrt(x) abs(integral_(sqrt(x))^infinity op("exp")(i y^2) dif y)$ 在 $(0, infinity)$ 上为正并满足 $abs(cal(F)(x) - 1) <= 1/x$。

Fabius 函数由三条规律刻画：在 $(-infinity, 0]$ 上为零，在 $[0, 1]$ 上满足 $f(1 - x) = 1 - f(x)$，并在 $bb(R)$ 上满足时滞微分方程 $f'(x) = 2 f(2x)$。

#theorem[Fabius 函数的存在唯一性][
存在唯一的函数 $f : bb(R) -> bb(R)$ 满足上述三条规律；它是光滑的，在 $[0, 1]$ 上单调，并满足
$ f(x) = integral_0^(2x) f(u) dif u $。
]
#proof[在连续函数空间上取适当的压缩映射得到 $[0, 2]$ 上的光滑解，再由归一化的各阶导数逐级作二进延拓；唯一性由 $[0, 1]$ 上初值为零的解的逐步比较得到。]

由 Gamma 函数定义广义二项式系数 $binom(a, b)_Gamma = Gamma(a + 1)/(Gamma(b + 1) Gamma(a - b + 1))$ 与广义下降阶乘 $Gamma(t + 1)/Gamma(t + 1 - alpha)$，则前者在自然下标处退化为通常的二项式系数并满足 Pascal 恒等式，后者满足 $t^(-alpha) Gamma(t + 1)/Gamma(t + 1 - alpha) -> 1$（$t -> infinity$）。在分数阶一侧，任意阶的 Riemann–Liouville 导数由 $n$ 次普通求导作用于 $n - nu$ 阶积分给出，并满足幂函数求导法则；阶数 $alpha > 2$ 的分数二项式和的下界猜想目前仅在 $k = 1$ 时得到证明。

其余特殊函数亦由积分或级数表示刻画。Debye 函数 $cal(D)(w) = integral_0^w u/(op("exp")(u) - 1) dif u$ 在 $abs(w) < 2 pi$ 内有 Bernoulli 幂级数展开，并给出 $op("Li")_2(z) = cal(D)(-op("log")(1 - z))$；$(1, 1)$ 型 Fox–Wright 级数在 $beta - alpha > -1$ 时是整函数，临界情形失去绝对收敛；Fox $H$ 函数由 Mellin–Barnes 竖直围道定义，其最简特例为 $op("exp")(-z)$。三次根情形的椭圆积分可化为 Legendre 三类不完全椭圆积分，参数形式的第三类完全积分满足参数反射变换。Euler 树级数在 $abs(x) < upright("e")^(-1)$ 时求和为 $op("exp")(-alpha W(-x))$，并在端点 $x = upright("e")^(-1)$、$alpha >= 0$ 时求和为 $op("exp")(alpha)$。
