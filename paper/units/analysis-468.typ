== 加性谱函数与乘性泛函的刻画

设 $A$ 为含单位元的复 Banach 代数，不假定 $norm(1) = 1$，并记 $sigma(x)$ 为元素 $x in A$ 在 $bb(C)$ 上的谱。本节讨论这样一类映射：它们不带任何线性性、连续性或乘性假设，仅凭一个把差送进谱中的条件，就被迫使成为代数同态。

#definition[加性谱函数][
设 $F : A -> bb(C)$。若 $F(0) = 0$，并且对任意 $x, y in A$ 都有
$ F(x) - F(y) in sigma(x - y), $
则称 $F$ 为 $A$ 上的加性谱函数。
]

加性谱函数的条件表面上很弱，却已经决定了 $F$ 的取值范围与正则性。

#lemma[基本性质][
设 $F$ 为 $A$ 上的加性谱函数。则对每个 $x in A$ 有 $F(x) in sigma(x)$；对任意 $c in bb(C)$ 有 $F(c dot 1) = c$，特别地 $F(1) = 1$；并且
$ F(x + c dot 1) = F(x) + c. $
此外 $F$ 是 $1$-Lipschitz 的：
$ norm(F(x) - F(y)) <= norm(x - y), $
因而 $F$ 连续。
]
#proof[
前两条分别由定义取 $y = 0$ 与取 $x = c dot 1$ 得到。对 $x + c dot 1$ 与 $x$ 应用谱条件，并注意 $sigma(c dot 1) = lr(\{ c \})$，即得标量平移公式。最后，$F(x) - F(y)$ 是 $x - y$ 的谱值，而谱值满足谱半径不超过范数，故有 Lipschitz 估计。
]

实线性情形是整套论证的原型，此时谱条件足以推出乘性。

#lemma[实线性谱泛函][
设 $L : A -> bb(C)$ 是实线性映射，且对每个 $a in A$ 有 $L(a) in sigma(a)$。则存在含单位元的 $bb(C)$-代数同态 $psi : A -> bb(C)$，使 $L$ 与 $psi$ 重合。
]
#proof[
谱条件作用于标量元素给出 $L(1) = 1$ 以及 $L$ 在实标量上恒等。关键在于对 $a + z b$ 形的一参数族反复使用谱条件：它把 $L$ 沿每条复直线的取值限制在相应的谱中，足以排除非乘性的可能，于是 $L$ 保持乘法并且与复数乘法相容。
]

以下两个分析事实是主定理证明中用到的工具。

#proposition[可分性与可测性][
复赋范代数中由两个元素生成的含单位元的闭子代数是可分的。又设 $g : Omega times bb(R) -> bb(C)$ 联合可测，且对每个 $omega in Omega$，函数 $t mapsto g(omega, t)$ 连续；则使 $t mapsto g(omega, t)$ 在 $0$ 处实可微的 $omega in Omega$ 构成可测集。
]
#proof[
可分性来自两个元素生成的含单位元子代数是复多项式的像、再取闭包这一事实。可测性则由实可微性可用差商沿有理数列的极限来刻画得到。
]

#proposition[Lipschitz 型 Morera 判别法][
设 $h : bb(C) -> bb(C)$ 是全局 Lipschitz 函数，并且在正方形 $(0, 1) times (0, 1)$ 上几乎处处满足 Cauchy–Riemann 方程。则 $h$ 在该正方形上复可微。
]
#proof[
Lipschitz 连续性使 $h$ 沿几乎所有水平线与竖直线绝对连续，于是 Cauchy–Riemann 方程可以沿这些直线积分。由 Green 公式型的论证得到 $h$ 沿三角形回路的积分为零，再应用通常的 Morera 定理。
]

现在可以陈述本节的主要结果。

#theorem[Kowalski–Słodkowski 定理][
设 $A$ 为含单位元的复 Banach 代数，$F : A -> bb(C)$ 满足 $F(0) = 0$，且对任意 $x, y in A$，复数 $F(x) - F(y)$ 落在 $x - y$ 的谱中；等价地，对任意 $x, y$，
$ (F(x) - F(y)) dot 1 - (x - y) $
均不可逆。则 $F$ 是含单位元的 $bb(C)$-代数同态；特别地，$F$ 可加、复齐次并且保持乘法。
]
#proof[
由基本性质，$F$ 是 $1$-Lipschitz 的。固定 $a, b in A$，并把 $F$ 限制到由 $a, b$ 生成的闭子代数上；该子代数可分，而限制仍是加性谱函数。函数 $z mapsto F(a + z b)$ 是 Lipschitz 的，借助可测性与可微性引理可知它几乎处处满足 Cauchy–Riemann 方程，Lipschitz 型 Morera 判别法于是给出它的全纯性。又
$ (F(a + z b) - F(a)) / z in sigma(b) quad (z != 0), $
故这个商是取值于有界集 $sigma(b)$ 的整函数，只能是常数；比较 $a = 0$ 与一般情形即得可加性与复齐次性。$F$ 既是复线性的，谱条件 $F(x) in sigma(x)$ 便推出乘性。
]

作为最简单的例子，$A = bb(C)$ 时加性谱函数只能是恒等映射，因为此时 $sigma(z) = lr(\{ z \})$。因此，谱条件实际上排除了除代数同态之外的一切可能。
