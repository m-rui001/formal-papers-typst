== 复变特殊函数：主值反函数、多对数函数与不完全伽马函数

本节中 $bb(C)$ 上的对数与平方根均取主值，并记割线平面 $Omega = bb(C) without (-infinity, 0]$。

#definition[主值反双曲余弦与反正弦][
对满足 $z - 1 in Omega$ 的 $z$ 令
$ op("arcosh") z = op("Log") lr(( z + sqrt(z - 1) sqrt(z + 1) )) $
对任意 $w in bb(C)$ 令
$ op("arcsin") w = -i op("Log") lr(( i w + sqrt(1 - w^2) )) $
]

#theorem[右逆性质与取值范围][
对每个 $z in bb(C)$，$op("arcosh") z$ 的实部非负、虚部属于 $(-pi, pi]$，且 $op("cosh")(op("arcosh") z) = z$。在开单位圆盘 $norm(w) < 1$ 上，$op("sin")(op("arcsin") w) = w$，$op("arcsin")$ 为奇函数并与共轭交换，其导数为 $1 / sqrt(1 - w^2)$。
]

#proof[在支割线之外，两个平方根的辐角之和落在主值范围内，故对数的自变量不为零；把 $op("arcosh") z$ 代入双曲余弦的指数表达式并利用平方根的平方关系即可消去。对反正弦，先注意 $1 - w^2$ 的实部为正，再对数求导并与 $w = 0$ 处的值比较。]

在实轴上，$op("arcosh")$ 在 $(1, infinity)$ 上与实反双曲余弦一致，在 $(-1, 1)$ 上等于 $i op("arccos") x$；$op("arcsin")$ 在 $(-1, 1)$ 上与实反正弦一致，沿虚轴化为 $-i op("arsinh") t$。正切的主值反函数定义在双割线平面 $bb(C) without lr((i [1, infinity) union i (-infinity, -1]))$ 上，在其上全纯且导数为 $(1 + z^2)^(-1)$，并在支割线上失去奇性；它有积分表示 $op("arctan")(z / w) = w integral_0^1 z / (w^2 + (s z)^2) dif s$，其中 $abs(op("Im") z) < op("Re") w$。

#definition[多对数函数][
对 $s in bb(C)$ 与 $norm(w) < 1$ 令
$ op("Li")_s (w) = sum_(n=0)^infinity w^(n+1) / (n+1)^s $
主值二对数与三对数由其幂级数出发，经积分表示延拓到 $1 - z in Omega$。
]

#lemma[微分关系][
在 $1 - z in Omega$ 上 $z frac(upright("d"), upright("d") z) op("Li")_2 (z) = -op("Log")(1 - z)$，$z frac(upright("d"), upright("d") z) op("Li")_3 (z) = op("Li")_2 (z)$；在开单位圆盘上 $w frac(upright("d"), upright("d") w) op("Li")_s (w) = op("Li")_(s-1) (w)$。
]

#theorem[Euler 恒等式][
若 $-z in Omega$，则
$ op("Li")_2 (z) + op("Li")_2 (z^(-1)) = - pi^2 / 6 - 1/2 op("Log")(-z)^2 $
若 $z in Omega$ 且 $1 - z in Omega$，则
$ op("Li")_2 (z) + op("Li")_2 (1 - z) = pi^2 / 6 - op("Log") z op("Log")(1 - z) $
并且 $op("Li")_3 (z) - op("Li")_3 (z^(-1)) = - 1/6 op("Log")(-z)^3 - pi^2 / 6 op("Log")(-z)$。
]

#proof[各式两端在相应的单连通域上全纯，求导后由微分关系化为同一表达式，再在 $z = -1$ 或 $z = 1/2$ 处比较常数。]

实值的 Bloch–Wigner 函数 $D(z) = op("Im") op("Li")_2 (z) + op("arg")(1 - z) op("log") norm(z)$ 在整个 $bb(C)$ 上连续，并满足 $D(overline(z)) = -D(z)$、$D(z^(-1)) = -D(z)$ 与 $D(1 - z) = -D(z)$；$D(i)$ 等于 Catalan 常数。

#definition[复不完全伽马函数][
对 $z in Omega$ 令
$ Gamma(a, z) = integral_0^infinity (z + t)^(a - 1) e^(-(z + t)) dif t $
并记 $Q(a, z) = Gamma(a, z) / Gamma(a)$。
]

#theorem[递推、导数与 Tricomi 分解][
对任意 $a in bb(C)$ 与 $z in Omega$，有 $Gamma(a + 1, z) = a Gamma(a, z) + z^a e^(-z)$，$frac(upright("d"), upright("d") z) Gamma(a, z) = -z^(a - 1) e^(-z)$，以及 $Q(a, z) = 1 - z^a gamma^*(a, z)$。
]

#proof[导数公式由积分号下求导得到，递推由一次分部积分给出；Tricomi 分解把积分拆成 $(0, 1)$ 与 $(1, infinity)$ 两段，第二段经平移化为完全伽马函数。]

借助 Prym 分解，$Gamma(a, e^w)$ 可延拓为 $w$ 的整函数；沿对数曲面绕行一周时，它变为自身的 $e^(2 pi i a)$ 倍与 $Gamma(a)$ 的一个线性组合。在非负整数阶，$Gamma(n + 1, z)$ 化为指数函数的部分和 $n! e^(-z) sum_(k=0)^n z^k / k!$。

#corollary[余误差函数的估计][
若 $x > 0$ 且 $y in bb(R)$，则
$ norm(op("erfc")(x + i y)) < e^(y^2 - x^2) / (x sqrt(pi)) sqrt(1 + y^2 / x^2) $
]

#lemma[余切的高阶导数][
存在整系数多项式 $P_m$，使得 $P_0 (X) = X$、$P_(m+1) (X) = -(1 + X^2) P'_m (X)$，并且当 $op("sin") z != 0$ 时 $op("cot")^((m)) z = P_m (op("cot") z)$。对 $k >= 1$，$z mapsto pi op("cot")(pi z)$ 的 $k$ 阶导数在 $bb(C) without bb(Z)$ 上可展开为沿整数平移的绝对收敛部分分式级数。
]

#proof[递推由 $op("cot")' z = -(1 + op("cot")^2 z)$ 与链式法则逐次得到；部分分式展开则由对 $w$ 的对称部分和取极限并逐项求导得出。]

Lambert $W$ 函数的分支域 $D_z$ 覆盖整个 $bb(C)$，而 $w mapsto w e^w$ 在每个 $D_z$ 上单射，因此其逆 $W_z$ 在 $u != 0$ 时满足 $W_z (u) e^(W_z (u)) = u$，并在 $D_z$ 上反过来满足 $W_z (w e^w) = w$；于是方程 $w e^w = u$ 的全部复解由各分支参数化。Macdonald 函数 $K_nu$ 的 Schläfli 积分恰在 $op("Re") z > 0$ 时可积，并在该半平面上全纯，满足递推 $K_(nu+1) (z) - K_(nu-1) (z) = (2 nu / z) K_nu (z)$ 与连接公式 $2 op("sin")(pi nu) K_nu (z) = pi (I_(-nu) (z) - I_nu (z))$。复高斯矩 $G_n (a, kappa, gamma) = integral_bb(R) x^n e^(-a x^2 + kappa x + gamma) dif x$ 在 $op("Re") a > 0$ 时有闭式，并可写成复标度 Hermite 多项式在 $kappa / (2 sqrt(a))$ 处的取值乘以零阶矩。

其余函数族呈现同样的结构：$op("erfi")$ 与 $op("erfc")$ 是整函数并有高斯型积分表示；非谐 sinc 型无穷乘积在节点序列与整数的有界扰动下局部一致收敛为整函数，其零点恰为各节点；Coulson 积分给出 $integral_0^infinity op("Log")(1 + a^2 x^2) / x^2 dif x = pi abs(a)$，并可推广到有限乘积与逐点严格比较。合流超几何函数与合流 Heun 函数则由收敛的 Frobenius 幂级数定义，分别满足相邻关系与相应的二阶线性微分方程。
