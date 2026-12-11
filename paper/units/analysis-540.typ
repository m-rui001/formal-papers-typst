== Mittag-Leffler 函数的大参数渐近与全局估计

设 $0 < alpha < 2$，$beta in bb(C)$。双参数 Mittag-Leffler 函数是分数阶微积分中最常出现的特殊函数之一，它在无穷远处的行为由一个指数主项与一串代数余项构成。以下固定 $z^(1/alpha)$ 的主值支，并记 $op("arg") z$ 为辐角；此时 $op("Re")(z^(1/alpha)) = norm(z)^(1/alpha) cos(op("arg") z / alpha)$，故当 $abs(op("arg") z) < pi alpha / 2$ 时指数主项沿正实轴方向增长。

#definition[Mittag-Leffler 函数][
对 $0 < alpha < 2$ 与 $beta in bb(C)$，定义
$ E_(alpha, beta)(z) = sum_(k=0)^infinity frac(z^k, Gamma(alpha k + beta)), quad z in bb(C), $
其中 $Gamma$ 为 Euler Gamma 函数。
]

指数主项为 $alpha^(-1) z^((1-beta)/alpha) exp(z^(1/alpha))$。只要辐角与扇形边界保持正距离，指数项与代数余项之间的分离在整个扇形内是一致的。

#theorem[正向扇形内的指数渐近][
设 $0 < alpha < 2$，$beta in bb(C)$。对任意满足 $0 < r < min(pi, pi alpha / 2)$ 的角 $r$，存在常数 $C > 0$，使得当 $abs(op("arg") z) <= pi alpha / 2 - r$ 且 $norm(z) >= 1$ 时，
$ norm(E_(alpha, beta)(z) - frac(1, alpha) z^((1-beta)/alpha) exp(z^(1/alpha))) <= C norm(z)^(-1). $
]

#proof[
把幂级数写成沿 Hankel 围道的积分表示，再将积分路径变形到鞍点两侧的下降路径。鞍点处的贡献给出指数主项，路径其余部分以及端点处的积分给出按 $z$ 的负幂衰减的余项；在扇形内这些贡献可被一致地控制。
]

代数余项按 $z$ 的负幂展开，其首项系数为 $Gamma(beta - alpha)^(-1)$。当 $beta = alpha$ 时这一项消失，余项从 $z^(-2)$ 阶开始，于是扇形估计可以改进为二次余项。角条件 $r > 0$ 是本质的：只有与扇形边界保持正距离，围道变形时经过的奇点才远离鞍点，估计中的常数才不会随辐角趋于边界而失控。反之，在指数因子衰减或振荡的其余方向上，函数不再由指数主项支配，而仅以代数速率增长或衰减，这正是下面全局估计中出现 $(1 + norm(z))^(-1)$ 型余项的原因。

#theorem[$E_(alpha, alpha)$ 的二次余项估计][
设 $0 < alpha < 1$。对任意满足 $0 < r < pi alpha / 2$ 的角 $r$，存在常数 $C > 0$，使得当 $abs(op("arg") z) <= pi alpha / 2 - r$ 且 $norm(z) >= 1$ 时，
$ norm(E_(alpha, alpha)(z) - frac(1, alpha) z^((1-alpha)/alpha) exp(z^(1/alpha))) <= C norm(z)^(-2). $
]

#proof[
沿用指数渐近的围道积分表示。此时代数展开的首项恒为零，余项的第一个非零项为 $z^(-2)$ 量级，因而在扇形内得到更强的余项界。
]

扇形估计只在辐角受限的区域内有效。将它与函数在其余方向上的代数估计拼接起来，可以得到在整个复平面上一致成立的上界。

#theorem[$E_(alpha, alpha)$ 的全局上界][
设 $0 < alpha < 1$。存在常数 $C > 0$，使得对一切 $z in bb(C)$ 都有
$ norm(E_(alpha, alpha)(z)) <= C lr(( norm(z)^((1-alpha)/alpha) exp(op("Re")(z^(1/alpha))) + (1 + norm(z))^(-1) )). $
]

#proof[
把复平面按辐角分成正向扇形与其余部分：前者应用二次余项估计并对指数因子取模，后者使用代数部分的上界；两种情形在单位圆盘内由函数的连续性合并为同一常数。
]

#remark[][
三个上界陈述中的常数 $C$ 均依赖于参数 $alpha$、$beta$ 以及所选角 $r$，但与 $z$ 无关。扇形估计给出的是主项加上绝对误差的精确渐近，全局上界则只控制函数的模：在指数因子衰减的方向上，上界中的第一项不再占主导，估计退化为代数型的界。
]

沿正实轴，指数因子恒为正且余项相对主项可忽略，于是扇形估计直接给出渐近等价。

#corollary[正实轴上的渐近等价][
设 $0 < alpha < 2$，$beta in bb(R)$。则
$ lim_(x -> +infinity) frac(E_(alpha, beta)(x), frac(1, alpha) x^((1-beta)/alpha) exp(x^(1/alpha))) = 1. $
特别地，当 $0 < alpha < 1$ 且 $beta = alpha$ 时，主项化为 $alpha^(-1) x^((1-alpha)/alpha) exp(x^(1/alpha))$，相应结论为其特例；此时也可直接由二次余项估计得到同一极限。实参数条件 $beta in bb(R)$ 保证 $x^((1-beta)/alpha)$ 在正实轴上取实值。
]

#proof[
固定一个容许角 $r$，正实轴整个落在正向扇形内。对 $z = x$ 应用扇形估计，用 $norm(x)^(-1)$ 除以主项的模；由于主项含有指数因子，该比值随 $x -> +infinity$ 趋于零。
]
