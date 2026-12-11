== Hölder 延拓域、空间填充曲线与平面双 Lipschitz 延拓

设 $X$ 为度量空间，距离记为 $d$。给定 $alpha in bb(R)$、$f : X -> bb(R)$ 与 $s subset X$，全局 $alpha$-Hölder 半范数是差商的上确界 $norm(f)_(alpha, s) = op("sup")_(x, y in s, x != y) abs(f(x) - f(y)) / d(x, y)^alpha$；差商有界时称 $f$ 在 $s$ 上全局 $alpha$-Hölder。局部半范数 $norm(f)_(upright("loc"), alpha, D)$ 只对满足 $d(x, y) < d(x, partial D) / 2$ 的点对取上确界。全局条件蕴含局部条件，且局部半范数不超过全局半范数；它又等价于存在常数 $C >= 0$，使 $abs(f(x) - f(y)) <= C d(x, y)^alpha$ 对一切点对成立。连续的有界变差曲线的弧长参数化 $tilde(gamma) : lr([0, L]) -> X$ 是 $1$-Lipschitz 的，两端是曲线的起止点，值域落在曲线的迹内。借此可定义密度沿曲线的积分 $integral_gamma rho dif s = integral_0^L rho(tilde(gamma)(s)) dif s$；它对曲线拼接可加，对时间反转不变。对连续正权 $w$，以该积分对连接曲线的下确界定义加权距离 $d_w(x, y)$，则当 $op("Lip") f <= C w$ 时有 $abs(f(x) - f(y)) <= C d_w(x, y)$；在赋范空间上，局部 Lipschitz 常数恰为 Fréchet 导数的算子范数。

#definition[$"Lip"_alpha$-延拓域][
设 $D subset X$ 开、连通且边界非空。若存在 $M > 0$，使每个在 $D$ 上局部 $alpha$-Hölder 的实值函数都在 $D$ 上全局 $alpha$-Hölder，且 $norm(f)_(alpha, D) <= M norm(f)_(upright("loc"), alpha, D)$，则称 $D$ 为 $"Lip"_alpha$-延拓域。若对任意 $x, y in D$ 存在包含于 $D$ 的可求长曲线 $gamma$ 连接二者，且以 $z mapsto d(z, partial D)$ 的幂为密度的弧长积分不超过 $C_D d(x, y)^alpha$，则称 $D$ 满足常数 $C_D$ 的 Gehring–Martio 曲线条件。
]

#theorem[Gehring–Martio 准则][
设 $E$ 为实赋范空间，$D subset E$ 开、连通且边界非空，$0 < alpha < 1$。则 $D$ 是 $"Lip"_alpha$-延拓域，当且仅当 $D$ 满足某个常数 $C_D >= 0$ 的 Gehring–Martio 曲线条件。
]
#proof[
从局部到整体时，把函数的差商沿连接两点的曲线分解为局部差商之和，再用边界距离控制曲线的弧长；反向则对局部 Hölder 函数逐点选取连接曲线，并用弧长参数化估计积分。赋范空间中开连通集内任意两点可由有界变差连续曲线连接，故两种条件都有意义。
]

作为推论，若 $E$ 有限维且 $D$ 满足上述曲线条件，则导数范数被 $C d(z, partial D)^(alpha - 1)$ 控制的函数在 $D$ 上全局 $alpha$-Hölder，其半范数由 $C$ 与 $C_D$ 控制；在 $"Lip"_alpha$-延拓域上结论同样成立。实直线上的正例是开半直线 $(0, infinity)$，它以常数 $1/alpha$ 满足曲线条件，因而是 $"Lip"_alpha$-延拓域。反例是不连通开集 $(0, 1) union (2, 3)$：在其上局部恒为零的指标函数 $bold(1)_((2, 3))$ 局部半范数为零而全局半范数为正，故该集合对任何指数都不是延拓域。

#lemma[Pasch–Hausdorff 包络][
设 $S subset X$ 非空，$f : X -> bb(R)$，$L >= 0$。下包络 $f_(L, S, 1)(x) = op("inf")_(y in S) (f(y) + L d(x, y))$ 是 $L$-Lipschitz 的，并且是 $f$ 的所有 $L$-Lipschitz 小函数中逐点最大的；与上包络取平均得到的 $f_(L, S)$ 是 $f$ 在 $S$ 上的一致最佳 $L$-Lipschitz 逼近，误差满足 $norm(f_(L, S) - f)_S = norm(f_(L, S, 2) - f_(L, S, 1))_S / 2$。
]

在实直线上，若 $S subset bb(R)$ 且 $f$ 单调有界，则包络可化为单侧变换 $g_(L, S, 1)(x) = op("inf")_(y in S, y <= x) (f(y) - L y)$，并有 $f_(L, S, 1)(x) = g_(L, S, 1)(x) + L x$，上下包络之差等于 $op("sup")_(y, z in S, y <= z) (f(z) - f(y) - L (z - y))$。一致范数与 Lipschitz 半范数对逐点取下确界封闭。

Hilbert 曲线的构造从二进制反射 Gray 码开始：$g(k)$ 由 $k$ 与 $floor(k / 2)$ 按位异或得到，其逆为前缀异或，相邻码字的 Hamming 距离恒为 $1$。对每个子立方体取入点 $e(q)$、出点 $f(q)$ 与内部走向 $delta(q)$，再用坐标的循环置换与二进位平移给出保持 Hamming 距离的子立方体标架。所得离散曲线把 $2^(d n)$ 个指标依次映到边长为 $2^n$ 的格点立方体，相邻像的 $ell^1$ 距离为 $1$；当 $m <= n$ 时，$m$ 级的每个二进子立方体恰是一段连续指标块的像。

#theorem[连续 Hilbert 曲线][
设 $s_(d, n)$ 是第 $n$ 级二进近似，它把参数映到相应子立方体的中心。则 $s_(d, n)$ 在 $bb(R)$ 上一致收敛到连续曲线 $s_d : bb(R) -> bb(R)^d$；$s_d$ 把 $lr([0, 1])$ 映满 $lr([0, 1])^d$，并把每个长度为 $2^(- d n)$ 的参数区间映满对应的闭二进子立方体。它在 $lr([0, 1])$ 上是 $1/d$-Hölder 的；$d = 1$ 时它是恒等映射，$d >= 2$ 时它在 $lr([0, 1])$ 上处处不可微。
]
#proof[
嵌套的二进子立方体给出逐级的直径估计，由此得到一致 Cauchy 性；Hölder 估计来自相邻子立方体的格点距离与参数区间长度之比。满射性则由离散曲线是双射及子立方体嵌套得到。
]

指数 $1/d$ 是最优的：当 $alpha > 1/d$ 时，不存在从 $lr([0, 1])$ 映满 $lr([0, 1])^d$ 的 $alpha$-Hölder 映射。

#theorem[平面上的双 Lipschitz 延拓][
设 $L >= 1$。单位圆周上对称 $L$-双 Lipschitz 的映射 $f : bb(R)^2 -> bb(R)^2$ 可延拓为闭单位圆盘上的对称 $L$-双 Lipschitz 映射；实直线上的对称 $L$-双 Lipschitz 映射可延拓为整个平面上的双 Lipschitz 映射。又存在普适常数 $C > 0$，使单位圆周上单射且 $L$-Lipschitz 的映射可延拓为闭单位圆盘上单射且 $C L$-Lipschitz 的映射。
]

证明的基例是等距延拓、各向异性线性映射以及竖直剪切 $(x_0, x_1) mapsto (x_0, x_1 + g(x_0))$，后者在 $g$ 为 $K$-Lipschitz 时给出双 Lipschitz 双射；一般情形借助圆盘上连续单射映射的 Jordan 域同胚与半平面反射得到。经平移与缩放可得任意圆周的情形，正方形边界与四边形的相应延拓、以及把平面双 Lipschitz 曲线拉直并保持其两侧连通分支的结论也随之推出。

#example[假设的必要性][
在单位圆周与原点的并集上，把原点映到 $(2, 0)$ 而其余点不动的映射保持距离关系，却不能延拓为闭单位圆盘上的双 Lipschitz 映射。常值零映射在单位圆周上是 $1$-Lipschitz 的，却不存在单射的 Lipschitz 延拓；因此普适延拓常数必须满足 $C >= 1$，而圆周上单射的 $L$-Lipschitz 映射必有 $L > 0$。
]
