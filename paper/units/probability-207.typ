== 鞅变换的弱型 (1, 1) 不等式与分数次矩不等式

设 $(Omega, cal(F), mu)$ 为有限测度空间，$(cal(F)_k)_(k in bb(N))$ 为其上的离散滤流。设 $X = (X_k)$ 为实值适应可积过程，$H = (H_k)$ 为可预测过程，即 $H_(k+1)$ 关于 $cal(F)_k$ 可测。鞅变换定义为
$ (H bullet X)_0 = 0， (H bullet X)_(k+1) = (H bullet X)_k + H_(k+1) (X_(k+1) - X_k) $，
并记其运行上确界为 $ (H bullet X)^*_m = max_(0 <= k <= m) abs((H bullet X)_k) $。本节讨论乘子满足 $abs(H_(k+1)) <= 1$ 时的最优弱型估计，以及由它导出的 $0 < p < 1$ 的分数次矩估计。

#definition[Burkholder 的 Bellman 函数][
在 $bb(R)^2$ 上定义
$ U(x, y) = cases(y^2 - x^2 & "若" abs(x) + abs(y) <= 1, 1 - 2 abs(x) & "否则") $。
与之相伴的水平支撑斜率为
$ p(x, y, a) = cases(2 a y - 2 x & "若" abs(x) + abs(y) <= 1, - 2 op("sgn")(x) & "否则") $，
其中 $op("sgn")(0) = 1$。
]

Bellman 函数刻画了弱型估计中的障碍：它在单位菱形内取抛物型表达式 $y^2 - x^2$，在菱形外退化为只依赖 $abs(x)$ 的线性函数。下面的三条性质是证明的骨架。

#lemma[Bellman 函数的初值与线性下界][
对一切 $x in bb(R)$ 有 $U(x, 0) <= 0$；对一切 $x, y in bb(R)$ 有 $- 2 abs(x) <= U(x, y)$，并且
$ bb(1)_(lr(\{ abs(y) >= 1 \})) - 2 abs(x) <= U(x, y) $。
此外，只要 $abs(a) <= 1$，就有 $abs(p(x, y, a)) <= 2$。
]

#proof[
三条下界与初值估计都只需按 $abs(x) + abs(y) <= 1$ 是否成立分两种情形直接计算；斜率界在菱形内由 $abs(2 a y - 2 x) <= 2 (abs(x) + abs(y)) <= 2$ 得到，在菱形外则显然。
]

关键的一步是如下的初等凹性不等式，它把 Bellman 函数与鞅变换的增量对应起来。

#lemma[Bellman 凹性不等式][
对任意 $x, y, d, a in bb(R)$，若 $abs(a) <= 1$，则
$ U(x + d, y + a d) <= U(x, y) + p(x, y, a) d $。
]

#proof[
按点 $(x, y)$ 与 $(x + d, y + a d)$ 是否落在单位菱形内分四种情形讨论；菱形内的情形由 $y^2 - x^2$ 的凹性与 $abs(a) <= 1$ 给出，跨越边界的两种情形利用函数在边界上的连续性，其余情形由对称性得到。
]

#theorem[Burkholder 的最优弱型 (1, 1) 极大不等式][
设 $X$ 为有限测度空间上的实值鞅，$H$ 为可预测乘子且 $abs(H_(k+1)) <= 1$ 几乎处处成立。则对任意 $lambda > 0$ 与任意 $m in bb(N)$，
$ lambda mu(lr(\{ (H bullet X)^*_m > lambda \})) <= 2 integral abs(X_m) dif mu $。
常数 $2$ 是最优的。
]

#proof[
对任意 $lambda > 0$，对截断后的过程反复使用 Bellman 凹性不等式并沿滤流取条件期望，可得障碍下界 $bb(1)_(lr(\{ abs(y) >= 1 \})) <= U(x, y) + 2 abs(x)$ 的随机对应形式；再由初值估计 $U(x, 0) <= 0$ 消去 Bellman 项，即得所述不等式。
]

常数 $2$ 的最优性由两点取值的概率空间上的中心化鞅与取值于 $lr(\{ -1, 1 \})$ 的确定性乘子给出：对任意 $C < 2$，总可以构造这样的例子使弱型不等式在常数 $C$ 下失效。

由弱型估计可通过 Cavalieri 公式（即 $abs(z)^p = p integral_0^infinity t^(p - 1) bb(1)_(lr(\{ abs(z) > t \})) dif t$）得到分数次矩估计。记
$ K_p = frac(2^p, 1 - p)， quad 0 < p < 1 $；
它对 $p < 1$ 严格为正。

#corollary[分数次 $L^p$ 极大矩不等式][
设 $0 < p < 1$。在有限测度空间上，对任意实值鞅 $X$ 与满足 $abs(H_(k+1)) <= 1$ 的可预测乘子 $H$，有
$ integral ((H bullet X)^*_m)^p dif mu <= K_p lr((integral abs(X_m) dif mu))^p $。
特别地，在概率空间上 $bb(E)[((H bullet X)^*_m)^p] <= K_p (bb(E) abs(X_m))^p$。
]

#proof[
对层饼公式中的每一层应用弱型 (1, 1) 估计并积分，积分 $integral_0^infinity t^(p - 2) dif t$ 在 $p < 1$ 时收敛，其值给出因子 $(1 - p)^(-1)$。
]

上述论证还可以局部化到某个确定性时刻 $s$ 之后。令 $cal(F)'_l = cal(F)_(s + l)$，并把过程平移为 $Y_l = X_(s + l) - X_s$，乘子平移为 $H'_(l + 1) = H_(s + l + 1)$，则逐轨道恒有
$ (H' bullet Y)_l = (H bullet X)_(s + l) - (H bullet X)_s $。
把 $X$ 限制在 $cal(F)_s$ 可测事件 $A$ 上并在 $mu|_A$ 下考察时，$Y$ 仍是关于平移滤流的鞅。因此可以在任意滤流上（无需原子性或有限分割假设）得到条件形式。

#theorem[时刻 $s$ 之后的条件分数次极大不等式][
设 $0 < p < 1$，$s <= m$，并设 $A$ 为 $cal(F)_s$ 可测事件。则在任意滤流上几乎处处有
$ bb(E)[ max_(0 <= l <= m - s) abs((H bullet X)_(s + l) - (H bullet X)_s)^p | cal(F)_s ] <= K_p (bb(E)[abs(X_m) | cal(F)_s])^p $。
结合 $abs(X_s) <= bb(E)[abs(X_m) | cal(F)_s]$，可得对整体上确界 $(H bullet X)^*_m$ 的相应估计，其常数仍只依赖 $p$。
]

#proof[
在 $mu|_A$ 下对平移后的鞅 $Y$ 与乘子 $H'$ 应用分数次矩不等式，再用逐轨道恒等式换回原过程；由于 $A$ 可取遍 $cal(F)_s$ 可测事件，集合积分形式等价于条件期望形式。
]

最后，鞅性假设不可去除：在两点空间上取适应可积过程 $X_0 = X_2 = 0$、$X_1 = 1$ 及恒等于 $1$ 的乘子，则 $integral abs(X_2) dif mu = 0$ 而 $(H bullet X)^*_2 = 1$。另一方面，公平硬币游走配以单位乘子给出严格为正的超水平集测度，说明弱型估计的内容并非空泛。
