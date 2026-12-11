== 实插值、复插值与算子插值

实插值理论从相容对出发。设 $X_0$、$X_1$ 是同一拓扑线性空间 $V$ 中的两个赋范空间，其嵌入在 $V$ 中线性连续；和空间 $X_0 + X_1$ 赋予范数 $inf lr(\{ norm(x_0)_(X_0) + norm(x_1)_(X_1) : x_0 + x_1 = u \})$，交空间 $X_0 inter X_1$ 赋予范数 $max lr(\{ norm(x)_(X_0), norm(x)_(X_1) \})$。

#definition[Peetre 泛函与实插值空间][
对相容对 $(X_0, X_1)$、$u in X_0 + X_1$、$x in X_0 inter X_1$ 与 $t > 0$，令
$ K(t, u) = inf lr(\{ norm(x_0)_(X_0) + t norm(x_1)_(X_1) : x_0 + x_1 = u \}) $，
$ J(t, x) = max lr(\{ norm(x)_(X_0), t norm(x)_(X_1) \}) $。
对 $0 < theta < 1$ 与 $1 <= q <= infinity$，实插值空间 $(X_0, X_1)_(theta, q)$ 是使
$ integral_0^(infinity) (t^(-theta) K(t, u))^q dif t / t $
有限的元素全体。
]

#lemma[$J$-泛函与二进刻画][
固定 $x in X_0 inter X_1$，映射 $t |-> J(t, x)$ 在 $[0, infinity)$ 上凸，并且
$ inf_(t > 0) t^(-theta) J(t, x) = norm(x)_(X_0)^(1 - theta) norm(x)_(X_1)^theta $。
对 $q != 0$，$u in (X_0, X_1)_(theta, q)$ 当且仅当二进序列 $(2^(-m theta) K(2^m, u))_(m in bb(Z))$ 属于 $ell^q(bb(Z))$，且两种范数彼此等价。
]

#theorem[Peetre 的 $J$-方法与 $K$-方法的等价][
设 $0 < theta < 1$，$1 <= q <= infinity$。若 $u in X_0 + X_1$ 可写成交空间中元素的双边级数 $u = sum_(m in bb(Z)) v_m$，令
$ norm(u)_(theta, q; J) = inf_v norm lr(( 2^(-m theta) J(2^m, v_m) )_(m in bb(Z)))_(ell^q(bb(Z))) $，
其中下确界取遍所有这样的表示。则 $J$-方法空间 $(X_0, X_1)_(theta, q; J)$ 与 $(X_0, X_1)_(theta, q)$ 作为线性空间相等，范数等价。
]
#proof[一个方向由估计 $K(t, u) <= min lr(\{ 1, t / s \}) J(s, x)$ 对分解逐项求和得到；另一个方向依赖 Peetre 的分解引理：当 $K(t, u) -> 0$（$t -> 0^+$）且 $t^(-1) K(t, u) -> 0$（$t -> infinity$）时，可把 $u$ 分解为满足 $J(2^m, v_m) <= c K(2^m, u)$ 的双边级数。]

#theorem[Lions–Peetre 类与重申定理][
称中间空间 $X$（带嵌入 $iota : X arrow.r.hook X_0 + X_1$）属于类 $cal(C)_K(theta)$，若存在常数 $M$ 使 $t^(-theta) K(t, iota x) <= M norm(x)$ 对一切 $t > 0$ 与 $x in X$ 成立；属于类 $cal(C)_J(theta)$，若交空间的嵌入可以提升为 $j : X_0 inter X_1 -> X$ 且 $norm(j u) <= M t^(-theta) J(t, u)$；同时满足两者时记作 $cal(C)(theta)$。则 $(X_0, X_1)_(theta, q)$ 属于 $cal(C)(theta)$，而 $cal(C)_K(theta)$ 与 $cal(C)_J(theta)$ 分别由 $(X_0, X_1)_(theta, infinity)$ 与 $(X_0, X_1)_(theta, 1)$ 极值刻画。若 $Y_i$ 属于 $cal(C)(theta_i)$（$theta_0 != theta_1$），则对 $0 < eta < 1$ 有线性同胚
$ (Y_0, Y_1)_(eta, q) tilde.eq (X_0, X_1)_((1 - eta) theta_0 + eta theta_1, q) $。
]
#proof[关键是乘法律变量 $t |-> t^lambda$ 下 Haar 测度的伸缩公式与 Hardy 型不等式，它们把两个 $K$-估计与 $J$-估计分别合成为插值参数的凸组合；对实插值尺度自身取 $Y_i = (X_0, X_1)_(theta_i, q_i)$ 即得通常的重申定理。]

实方法在具体空间上可以精确计算。对有限维序列空间对 $(ell^(p_0)_m, ell^(p_1)_m)$，$K$-泛函与共轭指数下的对偶范数互相控制，即
$ abs(lr(chevron.l w, y chevron.r)) <= max lr(\{ norm(w)_(q_0), norm(w)_(q_1) / t \}) K(t, y) $，
而 $(ell^2_m, ell^(infinity)_m)$ 与 $(ell^1_m, ell^2_m)$ 两种情形有 Holmstedt 型的双向显式公式。对带权 Hilbert 谱尺度，二次泛函 $K_2 (t, u)^2 = inf lr(\{ norm(x_0)^2 + t^2 norm(x_1)^2 : x_0 + x_1 = u \})$ 逐坐标对角化并可写出极小元，配合 Mellin 积分得到 $(H^(s_0)(lambda), H^(s_1)(lambda))_(theta, 2)$ 与 $H^((1 - theta) s_0 + theta s_1)(lambda)$ 的范数等价，其常数只依赖 $theta$；二元乘积尺度上的交叉情形同样成立。对拟赋范交换群，Peetre–Sparr 逼近尺度与二次 $K_2$-尺度之间有精确的 Tonelli 对偶，由此得到 Bernstein–Jackson 型双向不等式与算子插值。

#theorem[带状 Poisson 表示与复方法到实方法的嵌入][
设 $X_0$、$X_1$ 是相容的复 Banach 空间对，$0 < theta < 1$。若 $F$ 在竖带 $0 <= op("Re") z <= 1$ 上连续有界、在内部全纯且取值于 $X_0 + X_1$，边界值 $g_0 (t) = F(i t) in X_0$、$g_1 (t) = F(1 + i t) in X_1$，则
$ F(theta) = integral_(-infinity)^(infinity) P_0 (theta, t) g_0 (t) dif t + integral_(-infinity)^(infinity) P_1 (theta, t) g_1 (t) dif t $，
其中 $P_0$、$P_1$ 是竖带的 Poisson 核，满足总质量恒等式 $integral_(-infinity)^(infinity) (P_0 (theta, t) + P_1 (theta, t)) dif t = 1$ 与指数衰减 $P_0 (theta, t) <= (sin(pi theta))^(-1) e^(-pi abs(t))$。于是对 $x in X_0 inter X_1$ 有乘法不等式 $norm(x)_([X_0, X_1]_theta) <= norm(x)_(X_0)^(1 - theta) norm(x)_(X_1)^theta$，并且复插值空间连续地嵌入实插值空间 $[X_0, X_1]_theta arrow.r.hook (X_0, X_1)_(theta, infinity)$。
]
#proof[Poisson 核的正性、总质量恒等式与指数衰减保证积分收敛并给出表示；取常值带状函数并对 $s > 0$ 估计 $s^(-theta) K(s, F(theta))$，即得 $J$-泛函界与乘法不等式；对数形式的 Poisson 不等式给出同一结论的次调和证明。]

#theorem[Stein 复插值定理][
设 $(alpha, mu)$、$(beta, nu)$ 为测度空间，$(T_z)$ 是竖带 $0 <= op("Re") z <= 1$ 上的一族线性算子，关于 $z$ 弱解析，算子范数沿竖直方向至多指数增长，并在两条边界上分别满足 $L^(p_0) -> L^(q_0)$ 与 $L^(p_1) -> L^(q_1)$ 的界 $M_0$、$M_1$。则对 $0 < theta < 1$、$1 / p = (1 - theta) / p_0 + theta / p_1$ 与 $1 / q = (1 - theta) / q_0 + theta / q_1$，有
$ norm(T_theta f)_(L^q) <= M_0^(1 - theta) M_1^theta norm(f)_(L^p) $。
]
#proof[先用高斯阻尼因子吸收竖直方向的指数增长，得到带阻尼的 Hadamard 三线定理；再对简单函数取双线性配对并用 Hölder 不等式逐层估计，最后令阻尼尺度趋于零得到精确的几何平均常数。竖直方向的指数增长假设不可去除。]

复方法的主要应用是算子插值，Riesz–Thorin 定理是上述结果的特例：它对 Hilbert 空间值函数、Bochner 序列空间（含加权情形）以及有限集上的离散 $ell^p$ 空间都成立，并给出精确的几何平均常数。混合范数空间 $L^q(nu_1; L^r(nu_2))$ 满足 Minkowski 与 Hölder 不等式，在 $1 < q, r < infinity$ 时与迭代空间等距同构，其对偶由共轭指数的混合范数空间实现。对多重线性情形，Blei 的块混合范数不等式用所有 $m$ 元坐标块上混合范数的几何平均控制各向同性的 $ell^(p_d)$ 范数，其中 $p_d = frac(2 d, d + 1)$。当端点只有受限弱型时，Stein–Weiss 与 Hunt 的离对角插值把两个受限弱型端点插值为 Lorentz 空间之间的界，并在 $p <= q$ 时给出强型 $L^p -> L^q$ 估计。
