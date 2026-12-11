== 单位圆盘上的函数论：Blaschke 乘积、圆盘代数与共形几何

记 $bb(D)$ 为开单位圆盘，$bb(T)$ 为单位圆周。设 $A$ 是 $bb(D)$ 内的有限多重集，$u$ 是模等于 $1$ 的复数。

#definition[有限 Blaschke 乘积][
  有限 Blaschke 乘积是 $B_(u,A)(z) = u product_(a in A) frac(z - a, 1 - overline(a) z)$，它在 $bb(D)$ 上全纯，并在 $bb(T)$ 上取模为 $1$ 的值。
]

它可以写成两个互素多项式之商 $P_(u,A) / Q_A$，其中 $P_(u,A)(X) = u product_(a in A) (X - a)$，$Q_A(X) = product_(a in A) (1 - overline(a) X)$。于是方程 $B_(u,A)(z) = w$ 等价于 $P_(u,A) - w Q_A$ 在 $z$ 处为零，后者的次数恰为 $A$ 的基数。由对数导数公式 $B'_(u,A) = B_(u,A) Lambda_A$ 可知临界点集有限，其基数不超过 $2 abs(A) - 2$，并且关于圆反演 $b mapsto 1 / overline(b)$ 对称；在无极点的圆盘内，当 $norm(z)$ 大于每个零点的模时，$op("Re")(z B'_(u,A)(z) / B_(u,A)(z)) > 0$。在边界上，平均相位函数
$ beta_(u,A)(t) = frac(op("arg") u + sum_(a in A) beta_a (t), abs(A)), quad beta_a (t) = t - 2 op("arg")(1 - overline(a) e^(i t)) $
是 $bb(R)$ 上的严格递增满射，因而把每个纤维 $lr(\{ z in bb(T) | B_(u,A)(z) = e^(i t) \})$ 参数化为 $abs(A)$ 个光滑逆分支。反过来，在半径大于 $1$ 的圆盘上全纯的非零函数，都可分解为有限 Blaschke 乘积与一个无零点因子之积。

在闭圆盘 $overline(bb(D))$ 上连续、在 $bb(D)$ 内全纯的函数，按上确界范数构成圆盘代数 $A(bb(D))$。它是 $C(overline(bb(D)), bb(C))$ 的闭子代数，因而是交换 Banach 代数；多项式在其中按范数稠密，而限制到 $bb(D)$ 给出到有界全纯函数代数的等距嵌入。每个 Gelfand 特征都是闭圆盘上某点处的求值；一个元素可逆当且仅当它在闭圆盘上无零点，可逆对则对应于没有公共零点。

#theorem[Fisher 闭凸包定理][
  圆盘代数 $A(bb(D))$ 的闭单位球等于非常值首一有限 Blaschke 乘积的凸包的闭包。
]
#proof[先用单个 Blaschke 因子的有限等权平均逼近任意模为 $1$ 的常数，再对闭单位球中的函数作同样的凸组合逼近；范数严格大于 $1$ 的元素显然不属于该闭凸包。]

#theorem[线性等距的边界表示][
  设 $S : A(bb(D)) -> A(bb(D))$ 是 $bb(C)$-线性等距，不假定满射。则存在闭集 $K subset.eq bb(T)$ 以及连续映射 $rho, phi : K -> bb(T)$，使 $S$ 由函数在 $K$ 上的边界取值经 $rho$ 与 $phi$ 表示出来。
]
#proof[单位圆周上每点处的求值泛函是对偶闭单位球的实极点，上述表示即由此得到；算子范数为 $1$ 但非等距的算子不具有这种表示。]

设 $D subset.eq bb(C)$，$z in D$。若存在全纯双射 $f : bb(D) -> D$ 且 $f(0) = z$，则定义共形半径 $r_D (z) = norm(f'(0))$；这样的 $f$ 在复合单位圆盘旋转的意义下唯一，故定义与选取无关。当 $D$ 开、单连通且 $D != bb(C)$ 时这样的 $f$ 存在，此时 $r_D (z) > 0$；圆盘 $B(z, r)$ 在其中心处的共形半径为 $r$，单位圆盘在 $z$ 处为 $1 - norm(z)^2$。共形半径对区域单调，并对全纯双射满足 $r_(g(D)) (g z) = norm(g'(z)) r_D (z)$。

#theorem[Koebe 四分之一定理][
  对任意 $z in bb(C)$ 与 $D subset.eq bb(C)$，有 $frac(1, 4) r_D (z) <= op("dist")(z, D^c)$，从而 $B(z, r_D (z) / 4) subset.eq D$；若存在以 $z$ 为中心的共形映射，则反向地有 $op("dist")(z, D^c) <= r_D (z)$。
]
#proof[把 $D$ 拉回单位圆盘，再对单叶函数应用 Schwarz 引理与 Koebe 覆盖定理；Koebe 函数说明常数 $1/4$ 不能再改进。]

单连通真区域 $Omega$ 上的共形 Green 函数由
$ g_Omega (z, w) = - op("log") frac(norm(phi(z) - phi(w)), norm(1 - overline(phi(w)) phi(z))) $
给出，其中 $phi : Omega -> bb(D)$ 是任意全纯双射。它与 $phi$ 的选取无关，关于两个变量对称且非负，并满足共形不变性与区域单调性；$g_(bb(D)) (0, z) = op("log")(1 / norm(z))$。对对称角域 $lr(\{ w != 0 | - pi / (2 alpha) < op("arg") w < pi / (2 alpha) \})$（$alpha >= 1/2$）有显式公式
$ g_S (z_1, z_2) = op("log") frac(norm(z_1^alpha + overline(z_2^alpha)), norm(z_1^alpha - z_2^alpha)) $。

#theorem[Borel–Carathéodory 不等式][
  设 $R > 0$，$f$ 在 $B(0, R)$ 上全纯，且在其上 $op("Re") f <= M$，其中 $M$ 为任意实数。则对 $norm(z) < R$ 有
  $ norm(f(z) - f(0)) <= frac(2 (M - op("Re") f(0)) norm(z), R - norm(z)) $，
  从而 $norm(f(z)) <= frac(2 M norm(z), R - norm(z)) + frac(R + norm(z), R - norm(z)) norm(f(0))$。
]
#proof[把 $f - f(0)$ 乘以适当的相位后在圆盘上对实部应用最大值原理；常数函数说明 $M <= 0$ 时等号可以成立。]

#theorem[多项式增长的 Carlson 定理][
  设 $f$ 在闭右半平面上连续、在开右半平面上全纯，并满足 $norm(f(z)) <= C (1 + norm(z))^M$。若 $f$ 在所有正整数处为零，则 $f$ 恒为零。
]
#proof[取有限右半平面 Blaschke 乘积 $product_(k=1)^N frac(z - k, z + k)$，它在虚轴上模为 $1$，在右半平面内模不超过 $1$；在右半圆盘上对二者之积应用最大模原理，再令 $N -> infinity$。指数型函数 $op("sin")(pi z)$ 说明多项式增长条件不能换成指数型增长。]

#theorem[Casorati–Weierstrass 定理][
  若 $f$ 是超越整函数，则对任意 $R in bb(R)$，集合 $f lr(\{ z in bb(C) | norm(z) > R \})$ 在 $bb(C)$ 中稠密。
]
#proof[若像不稠密，则存在 $a$ 与 $epsilon > 0$，使 $f$ 在某圆盘外部避开 $B(a, epsilon)$；于是 $1 / (f - a)$ 在无穷远附近有界并可延拓到无穷远点，从而 $f$ 为有理函数，与超越性矛盾。]

同一批结果还给出若干经典结论。Boutroux–Cartan 引理断言：给定 $n$ 个复数与 $H > 0$，存在至多 $n$ 个半径之和不超过 $2 e H$ 的闭圆盘覆盖这些点，在其外部有 $H^n < product_i norm(w - z_i)$；对分解为 $P(w) = c product_i (w - z_i)$ 的多项式即 $abs(c) H^n < norm(P(w))$。Walsh–Sewell–Tamrazov 定理说明：若 $sigma$ 在闭单位圆盘上连续、在其内部全纯，并在边界点附近的单位圆弧上具有连续的方向导数，则 $sigma$ 在该边界点处具有实心导数。处处非零的连续曲线在紧区间上存在连续的辐角提升，闭曲线的绕数等于提升的增量除以 $2 pi$，由此得到圆盘上的辐角原理与零点存在性。此外，实参数多项式族的根可以连续地选取，而在多维系数空间上存在单值性障碍。
