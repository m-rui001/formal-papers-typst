== 亚纯函数的值分布：Schwarzian 导数、第二基本定理与唯一性

设 $f$ 为复平面上的亚纯函数。对 $a in bb(C) union \{infinity\}$，以 $N(r, a; f)$ 记 $f$ 的 $a$-点按重数计数的积分计数函数，以 $overline(N)(r, a; f)$ 记不计重数的精简计数函数，以 $m(r, a; f)$ 记邻近函数，并令 $T(r, f) = m(r, infinity; f) + N(r, infinity; f)$。相对 $T(r, f)$ 可忽略的量记作 $S(r, f)$。对 $p in bb(N)$，以 $N_p(r, a; f)$ 记把每个 $a$-点的重数截断为 $min(m, p)$ 所得的截断计数函数；更一般地，可以只保留重数满足给定性质的 $a$-点，得到过滤计数函数及其精简形式。

#definition[亏量][
设 $f$ 亚纯，$a in bb(C) union \{infinity\}$，$p in bb(N)$。则
$ delta(a, f) = 1 - limsup_(r -> infinity) frac(N(r, a; f), T(r, f)), quad delta_p(a, f) = 1 - limsup_(r -> infinity) frac(N_p(r, a; f), T(r, f)), quad Theta(a, f) = 1 - limsup_(r -> infinity) frac(overline(N)(r, a; f), T(r, f)) $
依次称为经典亏量、截断亏量与分歧亏量。
]

截断只减小计数，故 $delta(a, f) <= delta_p(a, f)$，且 $delta_p$ 关于 $p$ 反单调；相应地有渐近估计 $N_p(r, a; f) <= (1 - delta_p(a, f) + epsilon) T(r, f)$。

Schwarzian 导数 $S_f = frac(f''', f') - frac(3, 2) (frac(f'', f'))^2$ 保持亚纯性，并且由函数在离散集之外的值唯一确定。

#lemma[Schwarzian 导数的局部二择性][
设 $f$ 在点 $z$ 处亚纯。则 $S_f$ 在 $z$ 处或正则，或恰有二阶极点；特别地，其在 $z$ 处的阶不小于 $-2$。二阶极点恰好出现在 $f'$ 的零点或 $f$ 的重极点处，而在 $f$ 的单极点处 $S_f$ 正则。
]
#proof[在 $f'(z) != 0$ 的解析点处表达式本身解析；在解析临界点或重极点处，$f'' / f'$ 的一阶极点占主导而给出二阶极点；单极点处各主部相消。]

因此，对 $bb(C)$ 上的亚纯函数，$S_f$ 的每个极点都是二阶的，且
$ N(r, infinity; S_f) <= 2 N(r, 0; f') + N(r, infinity; f) $。
指数函数 $w mapsto e^(c w)$（$c != 0$）的 Schwarzian 导数恒为 $-c^2 / 2$；正弦函数与 Weierstrass 椭圆函数的情形有显式公式，后者的半周期值是三次式 $4 w^3 - g_2 w - g_3$ 的三个互异根，并满足平移恒等式。

计数函数的对数凸性是 Cartan 的经典结果：若 $D$ 为非负的局部有限支撑除子，则 $t mapsto N(e^t, D)$ 在 $[0, infinity)$ 上凸，从而 $t mapsto T(e^t, f)$ 也是凸的。由此得到增长二分：亚纯函数或满足 $T(r, f) = O(log r)$，或为超越的。对任意非常数亚纯函数及任意 $k in bb(N)$，有 $m(r, f^((k)) / f) = S(r, f)$。

#theorem[分歧第二基本定理][
设 $f$ 为非常数亚纯函数，$A subset bb(C)$ 为非空有限集。则存在小误差项 $S(r, f)$，使得当 $r -> infinity$ 时
$ (op("card")(A) - 1) T(r, f) <= overline(N)(r, infinity; f) + sum_(a in A) overline(N)(r, a; f) + S(r, f) $。
另有带显式常数、对一切 $r >= 1$ 成立的定量形式。
]
#proof[把 $f$ 在各目标值与极点处的重数分歧用精简计数函数表达，再对各目标值应用对数导数引理；凸性保证余项可估计。]

在整函数情形，极点项消失，于是得到 Picard 小定理：非常数整函数的值域或为全平面，或为去掉一个点的平面。进一步，非常数整函数至多有两个全分歧值；指数函数只有一个全分歧值 $0$，正弦函数恰有两个，即 $1$ 与 $-1$，说明上界是精确的。若整函数的阶不超过 $1$，且有两个互异的可取全分歧值 $a != b$，则它必为正弦型：
$ f(z) = frac(a - b, 2) sin(c z + d) + frac(a + b, 2), quad c != 0 $。
对超越整函数还有两值估计与 Clunie 的一致径向带下界：存在严格递增趋于无穷的半径序列，使未积分计数函数在每个环带上一致地大。

#theorem[高阶导数零点的 Yamanoi 定理][
设 $f$ 为超越亚纯函数，$k in bb(N)$，$A subset bb(C)$ 有限，$epsilon > 0$。则存在零对数密度的集合 $E subset (e, infinity)$，使得对一切 $r > e$ 且 $r in.not E$，
$ k overline(N)(r, infinity; f) + sum_(a in A) (N(r, a; f) - overline(N)(r, a; f)) <= N(r, 0; f^((k + 1))) + epsilon T(r, f) $。
]
#proof[对 $f$ 及其各阶导数反复应用第二基本定理，并把重数分歧项逐阶累加；零对数密度的例外集来自对数导数引理的积分估计。]

取 $A = \{0\}$ 即得零点情形，并推出 Gol'dberg 关于重数至少为 $2$ 的界；超越性不可省略，$z mapsto z^(-1)$ 与三次多项式均给出反例。

对超越的次正规亚纯函数，位移后的对数导数引理同样成立：$m(r, f(z + c) / f(z)) = S(r, f)$，且位移前后的邻近函数、极点计数函数与特征函数之差都是小误差项；其证明从 Poisson 核差在圆周上的平均值估计出发。有理函数给出增长的基准：其特征函数为 $O(log r)$，且临界点有限；超越亚纯函数在有理函数域上代数无关，二元 Valiron–Mohon'ko 定理把有理组合 $P(f) / Q(f)$ 的特征函数归结为 $f$ 的特征函数。零点的收敛指数不超过 Nevanlinna 阶，并在平移下不变；零阶且除子平凡的亚纯函数必为常数。几何方面，对到 $n$ 维复射影空间的整曲线，以球面积 $A(t, f)$ 定义特征函数 $T(r, f) = integral_1^r frac(A(t, f), t) dif t$，并有 Green–Jensen 型的圆周平均表示。

在分担理论中，Lahiri 的加权分担把重数 $m$ 截断为 $min(m, k + 1)$；Banerjee 的加权分担不等式用公共单点与重数不等的点的精简计数函数控制两侧的精简计数函数。Yi 的辅助函数
$ H = (frac(F'', F') - 2 frac(F', F - 1)) - (frac(G'', G') - 2 frac(G', G - 1)) $
的零点包含 $F, G$ 的公共单 $1$-点，其极点由 $F, G$ 的重零点与重数不等的公共 $1$-点控制；若 $H$ 恒为零，则 $F$ 是 $G$ 的非退化莫比乌斯变换。

#theorem[Fang 的一值唯一性定理][
设 $f, g$ 为不恒为常数的亚纯函数，并以计重数方式分担 $1$。若
$ delta_2(0, f) + delta_2(0, g) + delta_2(infinity, f) + delta_2(infinity, g) > 3 $，
则在离散集之外有 $f g = 1$ 或 $f = g$。
]
#proof[对辅助函数 $H$ 的极点计数与零点计数分别估计，再结合截断亏量的假设排除例外情形。]

条件中的界是精确的：$e^z$ 与 $2 - e^z$ 以计重数方式分担 $1$，其截断亏量之和等于 $3$，但两种结论均不成立。$e^z$ 与 $e^(-z)$ 以计重数方式分担 $0, 1, -1, infinity$，是四值定理的基准例子。
