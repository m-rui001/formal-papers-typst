== 内类型、B-凸性与黎曼和极限集

设 $E$ 为实或复赋范空间。对有限族 $x_1, dots, x_n in E$，其最小符号和范数定义为
$ m(x) = min_(epsilon in lr(\{ -1, 1 \})^n) norm(sum_(i=1)^n epsilon_i x_i) $。
它总由某个符号选择取到，并且由下界刻画：$c <= m(x)$ 当且仅当对一切符号选择都有 $c <= norm(sum_i epsilon_i x_i)$。

#definition[内类型与 B-凸性][若存在 $C > 0$，使每个有限族都满足 $ m(x) <= C lr(( sum_(i=1)^n norm(x_i)^p )^(1/p)) $，则称 $E$ 具有常数 $C$ 的内类型 $p$；存在某个 $p > 1$ 时称为非平凡内类型。若 $ell^1(bb(N))$ 不能有限表示于 $E$，则称 $E$ 为 B-凸的。]

内类型关于指数单调：若 $0 < q <= p$，常数不变；它沿线性等距嵌入保持，并沿拓扑线性同构保持（常数乘以同构及其逆的范数）。每个赋范空间都有常数 1 的内类型 1，Rademacher 型 $p$ 蕴含同一常数的内类型 $p$，而内积空间具有常数 1 的内类型 2。

#theorem[Pisier 定理][实赋范空间 $E$ 是 B-凸的，当且仅当它具有非平凡内类型，也当且仅当它具有某个 $p in (1, 2]$ 的 Rademacher 型。]

#proof[型 $p$ 蕴含内类型 $p$；若 $E$ 具有内类型 $p > 1$，则 $ell^1_n$ 到 $E$ 的嵌入必承受随 $n$ 增长的畸变，从而 $ell^1$ 不能有限表示于 $E$。反向则在非 B-凸空间中归纳抽取有限余维子空间，使其包含与 $ell^1$ 块几乎等距同构的子空间。]

B-凸性也有直接的符号消去刻画：存在 $k >= 2$ 与 $epsilon > 0$，使闭单位球中任意 $k$ 个向量都能选出符号，使符号和的范数一致地小于 $k$。B-凸性与非平凡内类型在有限余维子空间上不变，其证明用到 Mazur 的 $epsilon$-正交性：给定有限维子空间 $Y$、子空间 $Z$ 与 $epsilon > 0$，存在有限余维的 $G subset Z$，使得对一切 $y in Y$、$z in G$ 有 $(1 - epsilon) norm(y) <= norm(y + z)$；当 $epsilon < 1$ 时这种关系定量拟对称，且 $G inter Y = emptyset$。

#theorem[Artstein–Kadets 凸化][若 $E$ 具有常数 $C$ 的 Rademacher 型 $p in (1, 2]$，则任意有界非空集合族 $A_1, dots, A_n$ 的 Minkowski 平均的半径随 $n$ 以由 $p$ 决定的幂次衰减；特别地，每个 B-凸实赋范空间都有这样的指数与常数。]

#proof[把 Minkowski 平均中的元素写成带符号的凸组合，型不等式给出对符号选择的控制，再对集合族取上确界。]

在 $ell^1(bb(N))$ 中取 $A_i = lr(\{ 0, e_i \})$，其 Minkowski 平均的半径不随 $n$ 衰减，故 B-凸性假设不可去。

#definition[黎曼和极限集][设 $f : [0, 1] -> E$。带标分割 $P$ 由分点 $0 = t_0 < t_1 < dots < t_n = 1$ 与标点 $xi_i in [t_i, t_(i+1)]$ 组成，其网格为 $max_i (t_(i+1) - t_i)$，黎曼和为 $S(f, P) = sum_(i=0)^(n-1) (t_(i+1) - t_i) f(xi_i)$。定义 $I(f)$ 为一切黎曼和序列 $S(f, P_k)$ 的极限所成的集合，其中网格趋于零。]

集合 $I(f)$ 总是闭的；若 $norm(f(t)) <= M$ 在 $[0, 1]$ 上成立，则 $I(f)$ 含于半径 $M$ 的闭球。

#theorem[Kadets 定理][设 $f$ 在 $[0, 1]$ 上有界并取值于实赋范空间 $E$。若 $E$ 具有非平凡内类型，或 $f$ 的像完全有界，则 $I(f)$ 是凸集；若 $E$ 是可分实 Banach 空间，则 $I(f)$ 非空，并且关于其中某点 $x_0 in I(f)$ 星形。]

#proof[可分情形中，沿稠密序列归纳构造可数可测分割的细化序列，取逐段常值可测逼近的逐点极限得到可积函数 $g$，其 Bochner 积分给出 $I(f)$ 中的点 $x_0$。对 $x in I(f)$，把 $f$ 与 $g$ 的取值按比例混合，并用在有限族上选取符号的内类型估计控制混合后的黎曼和误差，即得线段 $[x_0, x]$ 落在 $I(f)$ 中；完全有界的情形用有限 $epsilon$-网代替内类型。]

连续函数空间提供了度量逼近性质的典型例子。设 $K$ 为紧拓扑空间，不必分离。对有限集 $s subset K$ 与从属于它的连续单位分解 $lr((rho_k)_(k in s))$，算子 $T_s f = sum_(k in s) f(k) rho_k$ 是 $C(K)$ 上的压缩有限秩算子，其秩不超过 $abs(s)$；当 $s$ 在 $K$ 中越来越密时 $T_s f$ 一致收敛于 $f$，故 $C(K)$ 具有度量逼近性质，从而也具有有界逼近性质。另一方面，对偶闭单位球在弱星拓扑下紧，点值嵌入 $E arrow.r.hook C(B_(E^*))$ 是线性等距的，而 $C(B_(E^*))$ 具有度量逼近性质与 Grothendieck 逼近性质，因此每个赋范空间都等距嵌入一个具有度量逼近性质的 Banach 空间。

最后转向单位圆盘上的函数空间。记圆周积分平均为
$ M_p(r, f) = lr(( frac(1, 2 pi) integral_0^(2 pi) norm(f(r e^(i theta)))^p dif theta )^(1/p)) $；
若 $f$ 在单位圆盘 $bb(D)$ 上全纯且 $M_p(r, f)$ 对 $r in [0, 1)$ 有界，则记 $f in H^p$。若 $Theta$ 全纯、模不超过 1，且径向极限的模几乎处处为 1，则称 $Theta$ 为内函数。Blaschke 乘积由满足 $sum_k (1 - norm(z_k)) < infinity$ 的零点列 $lr((z_k)) subset bb(D)$ 给出，即 $B(z) = c product_k (norm(z_k))/z_k (z_k - z)/(1 - overline(z_k) z)$，其中 $abs(c) = 1$，而 $z_k = 0$ 时相应因子取为 $z$。Stolz 区域定义为 $Gamma_eta(e^(i theta)) = lr(\{ z in bb(D) | norm(z - e^(i theta)) <= eta (1 - norm(z)) \})$。

#theorem[假设的尖锐性][原子奇异内函数 $S(z) = exp((z + 1)/(z - 1))$ 是内函数，但不是 Blaschke 乘积，而当 $0 < p < 1/2$ 时 $S' in H^p$；故导数的 Hardy 正则性定理中的条件 $p > 1/2$ 不可放宽。又对任意避开原点的零点列、$eta <= 1$ 与 $p > 0$，Stolz 角零点积分 $integral_0^(2 pi) lr(( sum_(z_k in Gamma_eta(e^(i theta))) 1/(1 - norm(z_k)) )^(p)) dif theta$ 恒为零。此外存在圆盘上的全纯压缩函数 $g$，使 $g in B_(3/4)^(2, 2)$ 而 $g in.not B_(3/2)^(1, 1)$，说明 Besov 重标度中的内函数条件不可去掉。]
