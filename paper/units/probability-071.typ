== 次指数密度与次指数分布

设 $f$ 是 $bb(R)$ 上关于 Lebesgue 测度的概率密度，即 Borel 可测、逐点非负、可积且积分等于 $1$。若 $f$ 在 $(-infinity, 0)$ 上恒为零，则称它为正半轴上的概率密度。以 $f$ 为密度的 Borel 测度记作 $mu_f$，其上尾概率为 $overline(F)_mu (x) = mu(lr((x, infinity)))$，对 $mu_f$ 它等于 $integral_x^infinity f(t) dif t$。两个概率密度的卷积 $(f star g)(x) = integral f(x - y) g(y) dif y$ 仍是概率密度，并且 $mu_f * mu_g = mu_(f star g)$；正半轴上的密度对卷积同样封闭。指数矩记作 $hat(f)(gamma) = integral e^(gamma x) f(x) dif x$。

#definition[尾类与次指数性][
设 $gamma >= 0$。非负 Borel 可测函数 $h$ 属于 $cal(L)_gamma$，若对每个 $y in bb(R)$，
$ frac(h(x - y), h(x)) -> e^(gamma y) quad (x -> infinity), $
且该收敛在每个半直线 $(-infinity, y']$ 上关于 $y$ 一致；$cal(L) = cal(L)_0$ 中的函数称为长尾函数。给定尺度函数 $alpha$，满足 $alpha(x) -> infinity$ 且最终 $alpha(x) < x / 2$，若
$ sup_(abs(y) <= alpha(x)) abs(frac(f(x - y), f(x)) - 1) -> 0, $
则称 $f$ 为 $alpha$-不敏感的。概率密度 $f$ 称为 $gamma$-次指数的，记作 $f in cal(S)_gamma$，若 $f in cal(L)_gamma$、$hat(f)(gamma) < infinity$ 且
$ frac((f star f)(x), 2 hat(f)(gamma) f(x)) -> 1; $
$cal(S) = cal(S)_0$。类似地，概率测度 $mu$ 称为 $gamma$-次指数的，若 $overline(F)_mu in cal(L)_gamma$、$integral e^(gamma x) dif mu < infinity$，且 $overline(F)_(mu * mu)(x)$ 与 $2 hat(mu)(gamma) overline(F)_mu (x)$ 之比趋于 $1$，其中 $hat(mu)(gamma)$ 为 $mu$ 的指数矩。
]

非负函数 $h$ 称为几乎递减的，记作 $h in cal(D)$，若存在 $x_0 > 0$ 与 $K > 0$，使 $x > x_0$、$y > 0$ 时 $h(x + y) <= K h(x)$。若 $h$ 非负，且存在 $x_0 > 0$ 使 $h$ 在 $[x_0, infinity)$ 上有界并严格为正，同时 $sup_(t >= x) h(t) / h(x) -> 1$ 且 $inf_(x_0 <= t <= x) h(t) / h(x) -> 1$，则称 $h$ 渐近于某个非增函数，记作 $h in cal(A)$。有 $cal(A) subset.eq cal(D)$，而在正半轴上单调递减的函数同时属于这两个类。正数倍与尾等价都保持上述各类的成员资格。

#theorem[长尾函数的结构][
若 $f in cal(L)$，则 $f(x - y) / f(x) -> 1$ 在每个紧区间 $[-M, M]$ 上关于 $y$ 一致，并且存在尺度函数 $alpha$ 使 $f$ 为 $alpha$-不敏感的；两个长尾函数总可取共同的尺度。此外，对任意 $delta > 0$，存在 $x_0$ 与 $C > 0$，使 $x >= x_0$、$u >= 0$ 时
$ C^(-1) e^(-delta u) f(x) <= f(x + u) <= C e^(delta u) f(x). $
特别地，$e^(-delta x) f(x) -> 0$；可积的长尾函数在正无穷处趋于零，长尾概率密度最终有界。
]

#proof[在半直线上一致的收敛可在每个紧区间上直接得到；不敏感尺度可分段构造，并在每一段上取足够大的常数。由于比值对平移量一致地趋于 $1$，把 $u$ 分成若干段累乘即得指数增长与衰减界，再取 $u = x$ 便得到慢于指数的衰减。]

#theorem[卷积的普适下界与封闭性][
设 $f, g in cal(L)$ 为概率密度，则对任意 $epsilon > 0$，当 $x$ 充分大时
$ 1 - epsilon <= frac((f star g)(x), f(x) + g(x)), $
且 $f star g in cal(L)$。更一般地，若非负可测函数 $f$ 为 $alpha$-不敏感，$g$ 为概率密度且卷积被积函数最终可积，则
$ frac(1, f(x)) integral_(-alpha(x))^(alpha(x)) f(x - y) g(y) dif y -> 1, $
从而 $liminf_(x -> infinity) frac((f star g)(x), f(x)) >= 1$。
]

#proof[由 $alpha$-不敏感性，$f(x - y)$ 在 $abs(y) <= alpha(x)$ 上与 $f(x)$ 一致，故中段积分渐近于 $f(x)$ 乘以 $g$ 的相应质量，而两端积分由可积性控制。把 $g$ 的积分区域分成中段与尾部即得两个下界，长尾性于是传给卷积。]

同样地，若 $f, g in cal(L)_gamma$ 是具有有限 $gamma$-指数矩的概率密度，则 $f star g in cal(L)_gamma$。

#theorem[指数倾斜与密度—测度等价][
设 $gamma >= 0$，$f$ 为概率密度且 $hat(f)(-gamma) < infinity$，令
$ f_gamma (x) = frac(e^(-gamma x) f(x), hat(f)(-gamma)) $
为 Esscher 指数倾斜。则 $f_gamma$ 是概率密度，$hat(f_gamma)(gamma) = hat(f)(-gamma)^(-1)$，并且
$ f_gamma in cal(L)_gamma arrow.l.r.double f in cal(L), quad f_gamma in cal(S)_gamma arrow.l.r.double f in cal(S). $
倾斜与卷积交换：$(f_gamma star g_gamma)(x) = (f star g)_gamma (x)$。若 $gamma > 0$、$f in cal(L)_gamma$ 且 $hat(f)(gamma) < infinity$，则
$ frac(overline(F)_(mu_f)(x), f(x)) -> frac(1, gamma), $
从而 $mu_f in cal(S)_gamma arrow.l.r.double f in cal(S)_gamma$。
]

#proof[倾斜只是乘以指数因子再归一化，故 $cal(L)$ 与 $cal(L)_gamma$ 的定义互相转化；在卷积式中把指数因子按 $x - y$ 与 $y$ 拆分即得交换性。当 $gamma > 0$ 时，由 $cal(L)_gamma$ 的比值渐近对尾积分作控制收敛，得到上尾概率与密度的比例常数 $1 / gamma$，两个次指数条件由此相互转化。]

#theorem[积分刻画与尾等价封闭][
设 $f in cal(L)$ 是 $alpha$-不敏感的概率密度。在正半轴上，$f in cal(S)$ 当且仅当
$ frac(1, f(x)) integral_(alpha(x))^(x - alpha(x)) f(x - y) f(y) dif y -> 0. $
在 $bb(R)$ 上，还须要求负尾一侧的归一化积分趋于零；若 $f in cal(D)$，这一条件自动成立。又设 $f in cal(S) inter cal(D)$ 为 $bb(R)$ 上的概率密度，$g$ 为概率密度且 $g(x) / f(x) -> c$，其中 $c in lr((0, infinity))$，则 $g in cal(S)$；在正半轴上无需 $cal(D)$ 假设。若 $h in cal(D)$ 在正半轴上等于 $c h^+$，其中 $h^+$ 是正半轴上的次指数密度，则 $h in cal(S)$。
]

#proof[把卷积积分按 $y$ 所在的区域分解，两端区域由可积性与几乎递减性控制，中段由假设消失，于是 $(f star f)(x)$ 渐近于 $2 f(x)$。尾等价情形只需把 $g$ 的卷积分解与 $f$ 的分解逐项比较，正半轴情形再用相应的三区域分解。]

正尺度伸缩 $x mapsto lambda^(-1) f(x / lambda)$（$lambda > 0$）保持概率密度性、长尾性与几乎递减性。

#example[Weibull 密度的次指数性][
形状 $k > 0$、尺度 $lambda > 0$ 的 Weibull 密度在正半轴上为
$ w_(k, lambda)(x) = frac(k, lambda) (x / lambda)^(k - 1) e^(-(x / lambda)^k), $
并在 $x <= 0$ 处取零。若 $0 < k < 1$，则 $w_(k, lambda) in cal(A) subset.eq cal(D)$，且 $w_(k, lambda) in cal(S)$，相应的 Weibull 分布为次指数测度。若 $k >= 1$，则 $w_(k, lambda) in.not cal(L)$，从而 $w_(k, lambda) in.not cal(S)$。因此 $w_(k, lambda) in cal(L)$ 当且仅当 $k < 1$。
]

作为对照，指数密度 $r e^(-r x)$（$r > 0$）属于 $cal(L)_r$ 但不属于 $cal(L)$，而 Pareto 密度属于 $cal(L) inter cal(A)$，因而也属于 $cal(D)$。
