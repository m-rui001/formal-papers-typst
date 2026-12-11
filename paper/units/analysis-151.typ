== 拟双曲度量与 Gromov 双曲域

设 $X$ 为伪度量空间。固定基点 $w in X$，令
$ (x, y)_w = frac(1, 2) (d(w, x) + d(w, y) - d(x, y)) $。
若 $delta >= 0$ 且对一切 $x, y, z in X$ 都有
$ min((x, y)_w, (y, z)_w) - delta <= (x, z)_w $，
则称 $X$ 是 $delta$-双曲的；存在这样的 $delta$ 时，称 $X$ 为 Gromov 双曲空间。

#theorem[四点条件][
伪度量空间 $X$ 是 $delta$-双曲的，当且仅当 $delta >= 0$ 且对任意四点有
$ d(x_1, x_3) + d(x_2, x_4) <= max(d(x_1, x_2) + d(x_3, x_4), d(x_1, x_4) + d(x_2, x_3)) + 2 delta $。
此外，Gromov 乘积不等式只需在一个基点处成立，即可推出整个空间是 $delta$-双曲的。
]

映射 $f : X -> Y$ 称为 $(lambda, C)$-粗相似，是指 $lambda > 0$，$C >= 0$，且
$ abs(d_Y(f(x_1), f(x_2)) - lambda d_X(x_1, x_2)) <= C $。
粗相似可以复合，复合后的常数由两个常数相加相乘得到。若 $Y$ 是 $delta$-双曲的，则 $X$ 是 $((delta + 2C) / lambda)$-双曲的。等距、$C$-粗等距与子空间都是其特例。直径不超过 $D$ 的空间是 $D$-双曲的，超度量空间与实直线是 $0$-双曲的，欧氏平面则对任何常数都不是双曲的。

在测地空间中，双曲性可以用测地三角形的薄性来刻画。若三角形的每条边都含于另两条边的 $delta$-邻域，则称它是 Rips $delta$-瘦的；若它与一棵三叉树相距不超过 $delta$，则称它是三脚 $delta$-薄的。

#theorem[薄三角刻画][
测地空间是 Gromov 双曲的，当且仅当存在 $delta$ 使每个测地三角形是 Rips $delta$-瘦的，当且仅当存在 $delta$ 使每个测地三角形是三脚 $delta$-薄的。Gromov $delta$-双曲空间是三脚 $4 delta$-薄的，而三脚 $delta$-薄空间是 Rips $delta$-瘦的。
]
#proof[
把测地线段上各点到端点的距离与 Gromov 乘积比较，可由双曲性得到三脚薄性；反之，由三脚比较点把三角形压到树上，再读出乘积不等式。
]

#definition[边界距离、距离比与拟双曲度量][
设 $E$ 为实赋范空间，$s subset.neq E$ 为开集。点 $x in s$ 到补集的距离记为
$ delta_s(x) = op("inf")_(y in s^c) norm(x - y) $。
距离比度量为
$ j_s(x, y) = log(1 + frac(norm(x - y), min(delta_s(x), delta_s(y)))) $。
曲线 $gamma$ 的拟双曲长度为
$ k_s(gamma) = integral_a^b frac(norm(gamma'(t)), delta_s(gamma(t))) dif t $，
拟双曲距离 $k_s(x, y)$ 是连接 $x, y$ 的曲线的拟双曲长度的下确界。
]

#theorem[Gehring–Palka 下界与共形不变性][
函数 $delta_s$ 是 $1$-Lipschitz 的，$j_s$ 满足三角不等式。设 $s$ 开连通，则 $k_s$ 是 $s$ 上的度量，并且
$ j_s(x, y) <= k_s(x, y) $。
若 $f : s -> t$ 是实赋范空间之间的 $C^1$ 共形微分同胚，则 $k_t(f(x), f(y)) = k_s(x, y)$。
]
#proof[
沿曲线对 $log delta_s$ 求变差即得下界；共形映射把长度元与边界距离按同一比例伸缩，故拟双曲长度不变。
]

若域中任意两点都能用长度至多为 $A norm(x - y)$、且途中始终与边界保持相称距离的曲线连接，则称它为 $A$-一致域。沿这类曲线，拟双曲长度有上界，于是拟双曲距离与距离比度量互相控制。有界开一致域是 John 域，开球是 $1$-John 域；半直线是一致域却不是 John 域，无限带状域不是一致域。边界距离比在带基点的 Gromov–Hausdorff 意义下收敛时，相应的拟双曲域也收敛。

#theorem[双曲模型][
设 $E$ 为实内积空间。上半空间
$ bb(H)(E) = lr(\{ (x, t) in E times bb(R) | t > 0 \}) $
赋予双曲度量后是 $(log 8)$-双曲的；单位球 $B_E(0, 1)$ 是 $(frac(1, 2) log 8)$-双曲的。在 $bb(H)(E)$ 上，双曲度量与距离比度量相差不超过因子 $2$。
]

去掉一点后的空间 $X without lr(\{p\})$ 上的距离比度量是 $(log 3)$-双曲的。但上半平面 $bb(H)(bb(R))$ 上的距离比度量对任何 $delta$ 都不是 $delta$-双曲的，尽管它与双曲度量双 Lipschitz 等价；双点穿孔的欧氏平面同样不是双曲的。

#theorem[Martin–Osgood 共形定理][
设 $E$ 为维数至少为 $2$ 的有限维实内积空间，$Omega, Omega' subset.neq E$ 为开连通真子集，$f : Omega -> Omega'$ 是满射的拟双曲等距。则 $f$ 是 $C^3$ 的并且处处共形。
]
#proof[
拟双曲等距给出局部的双 Lipschitz 畸变估计，故 $f$ 局部 Lipschitz；又拟双曲距离在无穷小处由密度 $delta_Omega^(-1)$ 决定，由此推出 $f$ 是 $C^1$ 的且导数是相似线性映射，导数局部 Lipschitz；最后由共形映射的正则性提升得到 $C^3$。
]

平面情形下，这样的 $f$ 是全纯或反全纯的；维数至少为 $3$ 时，它是相似变换或反相似变换的限制。仿射相似与复反演 $z arrow.r z^(-1)$ 都保持拟双曲距离；去掉真性假设时结论不成立。

最后考虑平均域。设 $mu$ 为 $E$ 上的测度，$nu = w dif mu$，其中 $w$ 是 Muckenhoupt 权。若对每个局部可积函数 $u$，它与域平均之差的 $L^s$ 范数可以由各球上的平均控制，则称 $Omega$ 是 $L^s(nu)$-平均域。

#theorem[平均域的拟双曲刻画][
设 $Omega subset.neq E$ 为有界连通开域，$1 <= s$。则 $Omega$ 是 $L^s(nu)$-平均域，当且仅当对某个基点 $x_0 in Omega$，函数 $x arrow.r k_Omega(x, x_0)$ 的 $s$ 次幂在 $Omega$ 上关于 $nu$ 可积。
]

有界开凸域对所有 $s >= 1$ 都是平均域，开球是其特例；指数具有单调性，即 $L^s$ 平均域也是 $L^t$ 平均域，只要 $1 <= t <= s$；有限个相交的平均域之并若连通，仍是平均域。平面三次尖点域 $lr(\{ (x, y) | 0 < x < 1, abs(y) < x^3 \})$ 有界、开且连通，却不是 $L^2$ 平均域，说明凸性不可去。
