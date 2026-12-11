== 丢番图逼近的基本定理

线性型逼近的出发点是 Kronecker 的稠密性判别。设 $A$ 为实矩阵，其行指标集 $iota$ 与列指标集 $kappa$ 均有限。

#lemma[线性型 Kronecker 稠密性][ 加法子群 $bb(Z)^iota + A bb(Z)^kappa$ 在 $bb(R)^iota$ 中稠密，当且仅当不存在非零整向量 $r$ 使 $A^top r$ 的每个分量都是整数；等价地，不存在非零有理向量 $r$ 使 $A^top r$ 为有理向量。 ]

此时对任意 $theta in bb(R)^iota$ 与 $epsilon > 0$，都存在 $x in bb(Z)^iota$、$y in bb(Z)^kappa$ 使 $x + A y$ 与 $theta$ 按上确界范数的距离小于 $epsilon$。例如 $bb(Z) + sqrt(2) bb(Z)$ 在 $bb(R)$ 中稠密，而二阶投影矩阵则因存在整关系而不稠密。

#definition[丢番图型][ 设 $rho$ 为实数，$nu$ 为实数。若存在常数 $K > 0$，使对一切整数 $p$ 与非零整数 $q$ 都有 $ K / abs(q)^(2 + nu) <= abs(rho - p / q) $，则称 $rho$ 具有丢番图型 $nu$。$rho$ 的最小型指标定义为所有这类 $nu$ 的下确界。 ]

丢番图型关于 $nu$ 单调。由 Dirichlet 逼近定理，可实现的型必为非负，而型 $0$ 恰为坏逼近数；有理数没有丢番图型。型为 $nu$ 的数其无理性指数不超过 $2 + nu$，因而不是指数大于 $2 + nu$ 的 Liouville 数。对无理数，最小型指标等于无理性指数减去 $2$，故它取 $+infinity$ 当且仅当该数有理或为 Liouville 数。有理仿射变换与非退化有理 Möbius 变换都不改变最小型指标；几乎每个实数的最小型指标为 $0$，$sqrt(2)$ 即是一例。

#theorem[Roth 定理][ 设 $alpha$ 为实代数数，$epsilon > 0$。则满足 $ abs(alpha - p / q) <= q^(-(2 + epsilon)) $ 的互素整数对 $(p, q)$（$q > 0$）只有有限多个。 ]

证明思路是把高度形式的 Roth 定理转写为分母形式：既约分数的高度由其分母控制，故高度形式直接给出所需的有限性。等价地，存在 $c > 0$ 使 $ c q^(-(2 + epsilon)) <= abs(alpha - p / q) $ 对一切 $q > 0$ 成立。指数 $2$ 是最佳的：每个无理数都有无穷多个既约分数满足 $abs(alpha - p / q) < q^(-2)$。代数性也不可去：Liouville 数对任意实指数 $kappa$ 都有无穷多个逼近满足 $abs(x - p / q) <= q^(-kappa)$。二次代数数另有初等下界 $ c / q^2 <= abs(alpha - p / q) $，故其无理性指数恰为 $2$；例如对一切 $q > 0$ 有 $ 1 / ((2 sqrt(2) + 1) q^2) <= abs(sqrt(2) - p / q) $。

#theorem[Schmidt 子空间定理][ 设 $K$ 为数域，$F$ 为 $K$ 的代数扩张，$S$ 为 $K$ 的有限位集，$L_1, dots, L_n$ 为 $F$ 上线性无关的线性型，$n >= 2$。对任意 $epsilon > 0$，满足相应 $S$-进乘积不等式的点 $x in F^n$ 落在有限多个真子空间的并中。 ]

证明沿用 Bombieri–Gubler 的方案：先构造辅助多重齐次多项式，用离散单纯形上的集中不等式控制其指数集；再沿余因子超平面取 Hasse 导数，借助多重齐次 Roth 引理与 Northcott 有限性得到零权情形下超平面的有限性；继而以相继极小值之比的间隙作归纳，并经外幂下降得到参数形式，最后化为数域上的 $S$-进形式。由此可得 Ridout 定理、$S$-单位方程解的有限性以及 Thue–Mahler 方程解的有限性。维数条件 $n >= 2$、$epsilon > 0$、线性无关性与代数性都不可去，Pell 方程的解与 Liouville 数分别给出反例。

#theorem[Matveev 定理][ 设 $L$ 为数域，$sigma : L arrow.r.hook bb(C)$ 为复嵌入，$alpha_1, dots, alpha_n in L$ 非零，$b_1, dots, b_n in bb(Z)$，且 $Lambda = sum_(i=1)^n b_i log sigma(alpha_i) != 0$。记 $chi$ 为各 $log sigma(alpha_i)$ 在 $bb(R)$ 上生成的代数之维数，$D$ 为 $L$ 在 $sigma$ 下的既约次数，$A_i >= max(1, abs(log sigma(alpha_i)))$，$B >= max_i abs(b_i)$。则 $ log abs(Lambda) > - chi^(-1) (exp(1) n / 2)^chi 30^(n + 3) n^(3.5) D^2 log(exp(1) D) log(exp(1) B) product_(i=1)^n A_i $。 ]

实正底数时 $chi = 1$，此即 Bugeaud–Mignotte–Siksek 的形式；三个对数的情形另有更精细的常数。代数性假设不可去，单位圆上的一对超越数给出反例。

#theorem[Laurent–Mignotte–Nesterenko 定理][ 设 $E subset.eq bb(R)$ 为 $bb(Q)$ 的有限次扩张，$gamma_1, gamma_2 in E$ 为正且乘法无关，$b_1, b_2 in bb(Z)$ 不全为零。则 $log abs(b_1 log gamma_1 + b_2 log gamma_2)$ 有仅依赖于 $[E : bb(Q)]$ 与 $gamma_1, gamma_2$ 的高度的显式下界。 ]

证明用二元插值行列式：在提升三角形指数集 $cal(I)(M, q, c_0)$ 上取多项式，在加权菱形格点集 $Omega_T(a_1, a_2)$ 上作零点估计，再用 Chebyshev 基下的 Schwarz 界与乘积公式导出矛盾；系数之一为零的边界情形由 Liouville 高度不等式给出。把所得下界与上界 $abs(Lambda) <= C rho^(-x)$ 结合，即得 $x$ 的显式上界。

在特征零的域上，秩不超过 $r$ 的乘法子群中，非退化的 $n$ 元线性方程 $a_1 x_1 + dots + a_n x_n = 1$ 的解至多有 $exp((6 n)^(3 n) (r + 1))$ 个；取 $r = 0$ 即得 Mann 关于单位根的定理。

最后，Mahler 按 $w(xi) = limsup_(n -> infinity) w_n(xi) / n$ 把实数分成四类：$w(xi) = 0$ 恰为代数数，超越数满足 $w(xi) >= 1$；$U_1$ 数恰为 Liouville 数，其集合的 Hausdorff 维数与 Lebesgue 测度均为零。几何方面，无理线架恰确定 $2^n$ 个单形锥，每个锥中非零格点的凸包之边界为 Klein 帆；这些帆之并构成多维连分数，每个避开坐标超面的方向恰与它相交于一个正倍数。
