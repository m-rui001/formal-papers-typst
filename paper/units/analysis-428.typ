== 半整数环面勒让德函数与双曲正切演算

设 $chi > 1$。对每个整数 $n$，半整数环面勒让德函数（第二类）由周期积分
$ frak(Q)_(n - 1/2)(chi) = integral_(-pi)^pi frac(cos(n theta), sqrt(8 (chi - cos theta))) dif theta $
给出。它也有等价的复指数积分表示；当 $chi = 1 + delta^2$、$delta != 0$ 时，它与未归一化的余弦积分 $integral_(-pi)^pi frac(cos(n theta), sqrt(delta^2 + (1 - cos theta))) dif theta$ 只差一个与 $n$、$delta$ 无关的常数因子。实际估计中还要用到它的导数伴随组合以及两种控制函数。

#definition[伴随组合与模态控制函数][
令
$ frak(R)_n(chi) = frac(2 abs(n) - 1, chi + 1) (chi frak(Q)_(n - 1/2)(chi) - frak(Q)_(abs(n) - 3/2)(chi)) $，
并定义 $frak(P)_n(chi) = frak(Q)_(n - 1/2)(chi) + abs(frak(R)_n(chi))$。对 $C_1 >= 1$ 再令
$ frak(H)_n(C_1, chi) = sup_(kappa in lr([1, C_1])) frak(P)_n(1 + kappa (chi - 1)) $。
]

指标 $n$ 只通过 $abs(n)$ 进入上述各量：$frak(Q)_(-n - 1/2) = frak(Q)_(n - 1/2)$，而 $frak(R)$、$frak(P)$、$frak(H)$ 对 $n$ 均为偶函数。在零点附近作代数分解，可把 $frak(R)_n(1 + delta^2)$ 写成 $delta^2 frak(Q)_(n - 1/2)$ 与一阶差分 $frak(Q)_(abs(n) - 1/2) - frak(Q)_(abs(n) - 3/2)$ 的线性组合；特别地零模满足相消恒等式
$ frak(Q)_(-1/2)(chi) + frak(R)_0(chi) = frac(frak(Q)_(-1/2)(chi) + frak(Q)_(1/2)(chi), chi + 1) $，
这正是 $n = 0$ 时带符号组合可积的来源。

#proposition[基本分析性质][
对一切 $n in bb(Z)$ 与 $chi > 1$，有 $frak(Q)_(n - 1/2)(chi) > 0$；函数 $chi mapsto frak(Q)_(n - 1/2)(chi)$ 在 $(1, infinity)$ 上任意阶光滑，并在每个 $[c, infinity)$（$c > 1$）上局部 Lipschitz 连续。它满足三项递推
$ (2n - 3) frak(Q)_(n - 5/2)(chi) = 4 (n - 1) chi frak(Q)_(n - 3/2)(chi) - (2n - 1) frak(Q)_(n - 1/2)(chi) $
与微分关系
$ frac(upright("d"), upright("d") chi) frak(Q)_(n - 1/2)(chi) = frac(frak(R)_n(chi), 2 (chi - 1)) $。
对每个 $C_1 >= 1$，$chi mapsto frak(H)_n(C_1, chi)$ 在 $(1, infinity)$ 上连续，$frak(P)_n$ 亦然，二者均严格为正；定义 $frak(H)_n$ 的像集有上界，故上确界可由最小上界的刻画来使用；$frak(H)_n(1, chi) = frak(P)_n(chi)$，且当 $kappa in lr([1, C_1])$ 时 $frak(P)_n(1 + kappa (chi - 1)) <= frak(H)_n(C_1, chi)$。
]

#proof[
偶性由积分表示中 $theta |-> -theta$ 的替换得到；光滑性、局部 Lipschitz 界与正性来自对被积函数及其各阶导数的一致估计。递推关系与导数公式由分部积分得到，把导数公式与 $frak(R)_n$ 的定义比较即得最后一式。
]

#lemma[周期分部积分][
对 $n != 0$ 与 $delta > 0$，把 $2 sqrt(2) frak(Q)_(n - 1/2)(1 + delta^2)$ 写成余弦积分并分部积分，可将它以及一阶差分 $n (frak(Q)_(n - 1/2) - frak(Q)_(n - 3/2))$ 表示为带因子 $abs(n)^(-1)$ 的正弦型积分。反复迭代任意多次，并在每一步使用
$ integral_(-pi)^pi frac(dif y, (delta^2 + (1 - cos y))^(3/2)) <= frac(2 (pi^2 / 2)^(3/2), delta^2) $，
即得任意阶的模态衰减界。
]

初等的积分估计给出对一切 $n in bb(Z)$、$delta > 0$ 的一致界 $frak(Q)_(n - 1/2)(1 + delta^2) <= pi / (sqrt(2) delta)$；零模则满足 $frak(Q)_(-1/2)(1 + delta^2) <= frak(Q)_(1/2)(1 + delta^2) + pi$，故可与高阶模态用同一尺度控制。结合周期分部积分，可得如下三区域估计。

#theorem[三区域渐近估计][
存在常数 $C > 0$，使对一切 $n != 0$、$delta > 0$ 有
$ frak(Q)_(n - 1/2)(1 + delta^2) <= frac(C, (abs(n) delta)^2) $；
当 $delta >= 1$ 时有 $frak(Q)_(n - 1/2)(1 + delta^2) <= frac(C, abs(n)^3 delta^3)$，且对 $C_1 >= 1$ 一致地有 $frak(H)_n(C_1, 1 + delta^2) <= frac(C, abs(n)^2 delta^3)$；当 $abs(n) delta <= 1/2$ 时有
$ frak(Q)_(n - 1/2)(1 + delta^2) <= C log frac(1, abs(n) delta) $。
此外，对任意 $A in bb(R)$，存在 $C_A > 0$，使 $delta >= 1$ 时
$ abs(frak(R)_n(1 + delta^2)) <= frac(C_A, abs(n)^A delta^3) $，
而 $frak(Q)$ 与 $frak(P)_n$ 也有同型的任意阶模态衰减。
]

#proof[
大间隔情形由周期分部积分引理给出，其中的边界项因被积函数以 $2 pi$ 为周期而消失；对正弦型振荡积分取任意阶迭代，即得关于 $abs(n)$ 的任意阶衰减。小间隔情形利用 $1 - cos y approx y^2$ 把积分拆成局部部分与可积的尾部，局部部分给出对数增长。$frak(H)_n$ 的界由 $frak(P)_n$ 关于 $kappa$ 的单调性比较得到，并依赖 $C_1 >= 1$ 上的一致性。
]

#corollary[半直线可积性][
设 $n != 0$、$C_1 >= 1$。则 $s mapsto frak(H)_n(C_1, 1 + s^2)$ 在 $(0, infinity)$ 上可积，且存在与 $n$、$C_1$ 无关的 $C > 0$ 使
$ integral_0^infinity frak(H)_n(C_1, 1 + s^2) dif s <= frac(C, abs(n)) $；
特别地 $integral_0^infinity frak(P)_n(1 + s^2) dif s <= frac(C, abs(n))$。带符号的组合 $s mapsto frak(Q)_(n - 1/2)(1 + s^2) + frak(R)_n(1 + s^2)$ 对一切 $n in bb(Z)$ 可积，其中 $n = 0$ 的情形依赖零模相消；该组合的半直线积分也有一致的上界。此外，两个控制函数的半直线积分之间存在单调性比较：$integral_0^infinity frak(P)_n(1 + s^2) dif s <= integral_0^infinity frak(H)_n(C_1, 1 + s^2) dif s$。
]

这些假设是尖锐的：$frak(Q)_(-1/2)(1 + delta^2) >= frac(log(1 + 1 / delta), 2 sqrt(2))$，故 $delta -> 0^+$ 时 $frak(Q)_(-1/2)$ 发散；$s mapsto frak(Q)_(-1/2)(1 + s^2)$ 在无穷远处只以 $Theta(1 / s)$ 的量级衰减，因而不可积，$frak(P)_0$ 同样不可积。

最后汇集一组双曲函数的实分析性质，它们在逐点估计中反复出现。

#theorem[双曲正切与双曲正割][
对一切实数 $x$ 有 $op("tanh")^2 x + op("sech")^2 x = 1$，$exp(- abs(x)) <= op("sech") x <= 2 exp(- abs(x))$，$abs(op("tanh") x) <= abs(x)$。$op("tanh")$ 的值域为 $(-1, 1)$，且 $op("tanh")$ 与 $op("sech")$ 分别为 $1$-Lipschitz 与 $1/2$-Lipschitz。函数 $x mapsto log(op("cosh") x)$ 为偶函数、严格凸、$1$-Lipschitz，并满足 $log(op("cosh") x) <= x^2 / 2$。
]

#proof[
各项估计由有理指数表示 $op("tanh") x = (exp(2 x) - 1) / (exp(2 x) + 1)$ 与勾股恒等式直接得到；严格凸性与二次上界来自二阶导数 $op("sech")^2 x <= 1$。此外 $integral_a^b op("sech")^2 x dif x = op("tanh") b - op("tanh") a$，$integral_a^b op("tanh") x dif x = log(op("cosh") b) - log(op("cosh") a)$。$op("tanh")$ 在零点处的导数为 $1$，二阶导数为 $-2 op("tanh") x op("sech")^2 x$；对 $x >= 0$ 有 $x - x^3 / 3 <= op("tanh") x$，对 $x <= 0$ 有 $op("tanh") x <= x - x^3 / 3$，且 $x -> 0$ 时 $op("tanh") x / x -> 1$；$op("sech")$ 在 $[0, infinity)$ 上严格递减。
]
