== Bargmann–Fock 空间的采样与插值

设 $alpha > 0$。平面高斯测度 $mu_alpha$ 是 $bb(C)$ 上以 $(alpha / pi) e^(-alpha norm(z)^2)$ 为密度的概率测度。它对可积整函数满足平均值恒等式，而单项式矩为 $integral overline(z)^m z^n dif mu_alpha(z) = n! / alpha^n$（当 $m = n$），其余情形为零。

#definition[Bargmann–Fock 空间][
$cal(F)_alpha^2(bb(C))$ 是 $L^2(bb(C), mu_alpha)$ 中可由整函数代表的元素所成的复线性子空间，其内积与范数取自 $L^2$。
]

归一化单项式 $e_n(z) = sqrt(alpha^n / n!) z^n$ 构成 $cal(F)_alpha^2(bb(C))$ 的标准正交基，于是 $norm(f)^2 = sum_(n=0)^infinity norm(f^((n))(0))^2 / (alpha^n n!)$。再生核为 $K_z(zeta) = e^(alpha overline(z) zeta)$，其归一化记作 $tilde(k)_z$；点值估计 $norm(f(z)) <= e^(alpha / 2 norm(z)^2) norm(f)$ 是最佳的，因此空间中每个函数的增长阶不超过 $2$。

框架理论是采样与插值的算子语言。设 $H$ 为希尔伯特空间，$v = (v_i)_(i in I)$ 为 $H$ 中一族向量。若对每个 $x in H$ 有
$ A norm(x)^2 <= sum_(i in I) norm(lr(chevron.l v_i, x chevron.r))^2 <= B norm(x)^2 $
（$0 < A <= B$），则称 $v$ 为 $(A,B)$-框架；只要求上界时称为 $B$-Bessel 族；若改为对一切有限支撑系数 $c$ 比较 $norm(sum_i c_i v_i)^2$ 与 $sum_i norm(c_i)^2$，则称 $(A,B)$-Riesz 序列。Bessel 族给出有界分析算子 $T_v : H -> ell^2(I)$ 及其伴随（综合算子），框架算子 $S_v = T_v^* T_v$ 是拓扑线性同构，典则对偶族 $tilde(v)_i = S_v^(-1) v_i$ 给出无条件展开，且其系数在一切综合表示中 $ell^2$-范数最小。综合算子满射当且仅当该族是框架，而对一切 $ell^2$ 系数的级数无条件收敛当且仅当该族是 Bessel 族。两个框架的完备张量积仍是框架，反之亦然；Riesz 序列、紧框架与 Parseval 框架按乘积界封闭。这些性质在连续线性同构与指标重排下不变，综合算子有非平凡核的框架即为过完备框架。

#theorem[采样与插值的框架刻画][
设 $H$ 是集合 $X$ 上的标量再生核希尔伯特空间，再生核 $k_x$ 在 $Lambda subset X$ 上不取零，并记 $tilde(k)_x = k_x / norm(k_x)$。称 $Lambda$ 为 $(A,B)$-采样集，若对每个 $f in H$ 有
$ A norm(f)^2 <= sum_(x in Lambda) norm(f(x))^2 / norm(k_x)^2 <= B norm(f)^2 $；
称 $Lambda$ 为 $M$-插值集，若每个 $c in ell^2(Lambda)$ 都可由某个 $f in H$ 实现为 $f(x) / norm(k_x) = c_x$ 且 $norm(f) <= M norm(c)$。则 $Lambda$ 为 $(A,B)$-采样集当且仅当 $(tilde(k)_x)_(x in Lambda)$ 为 $(A,B)$-框架；若该族为 $B$-Bessel 族且 $M^(-2) <= B$，则 $Lambda$ 为 $M$-插值集当且仅当 $(tilde(k)_x)$ 为 $(M^(-2), B)$-Riesz 序列。
]
#proof[采样不等式正是归一化核的框架不等式；插值一侧是综合算子的满射性，而它对偶于矩映射 $c |-> (lr(chevron.l v_i, x chevron.r))_i$ 的满射性，其界由伴随的范数给出。]

#definition[平面 Beurling 密度][
对 $Lambda subset bb(C)$ 与 $r > 0$，分别以 $n_("min")(Lambda, r)$ 与 $n_("max")(Lambda, r)$ 记闭圆盘 $overline(B)(z, r)$ 与 $Lambda$ 相交点数的下确界与上确界，并定义
$ D^(-)(Lambda) = liminf_(r -> infinity) n_("min")(Lambda, r) / (pi r^2), quad D^(+)(Lambda) = limsup_(r -> infinity) n_("max")(Lambda, r) / (pi r^2) $。
]

两个密度在平移、有限增减与有界位移下不变，满足 $D^(-)(a Lambda) = norm(a)^(-2) D^(-)(Lambda)$，并对包含关系单调。若每个半径 $r$ 的闭圆盘至多含 $Lambda$ 的 $K$ 个点，则贪心着色把 $Lambda$ 分成 $K$ 个两两距离严格大于 $r$ 的子集；有限个一致离散集之并恰好是某个尺度上圆盘计数一致的集合。非退化格 $bb(Z) omega_1 + bb(Z) omega_2$ 一致离散且有有界圆盘计数，其下密度为 $norm(op("Im")(overline(omega_1) omega_2))^(-1)$，即余体积的倒数；高斯格 $a(bb(Z) + i bb(Z))$ 的分离常数为 $norm(a)$，覆盖半径不超过 $2 norm(a)$，密度为 $norm(a)^(-2)$。

#theorem[采样定理的必要性][
设 $Lambda subset bb(C)$ 是 $cal(F)_alpha^2(bb(C))$ 的 $(A,B)$-采样集。则 $Lambda$ 是有限个一致离散集之并，并且含有一致离散子集 $Lambda' subset Lambda$ 使 $alpha / pi < D^(-)(Lambda')$；特别地 $alpha / pi < D^(-)(Lambda)$。
]
#proof[采样集必有有界圆盘计数，并可稀疏化为仍为采样集的一致离散子集。零点密度估计表明，非零函数零点集的任一子集其下密度不超过 $alpha / pi$，故下密度严格超临界的集合是唯一性集。采样性关于权参数是开条件：把 $alpha$ 略增大后 $Lambda'$ 仍为采样集，结合唯一性即得严格不等式。]

#theorem[采样定理的充分性][
设 $Lambda subset bb(C)$ 有有界圆盘计数，并含有一致离散子集 $Lambda' subset Lambda$ 满足 $alpha / pi < D^(-)(Lambda')$，则 $Lambda$ 是 $cal(F)_alpha^2(bb(C))$ 的采样集。特别地，一致离散且 $alpha / pi < D^(-)(Lambda)$ 的集合，以及满足上述条件的有限个一致离散集之并，都是采样集。
]
#proof[取 $a > 0$ 使 $alpha / pi < (a^2)^(-1) < D^(-)(Lambda')$，由有界位移注入把方格 $a(bb(Z) + i bb(Z))$ 嵌入 $Lambda'$。构造截断的扰动 Weierstrass 生成函数：界内的方格零点换成扰动点，其余保留方格 sigma 函数的因子分解，高斯加权模的双侧对数估计给出与扰动和截断无关的常数。再用留数写出 Lagrange 插值系数并控制其 $ell^2$ 范数，即得归一化核族的框架不等式，最后由采样与框架的等价性得出结论。]

#corollary[格与临界密度][
对高斯格 $a(bb(Z) + i bb(Z))$，$norm(a)^2 < pi / alpha$ 时它是采样集，$pi / alpha < norm(a)^2$ 时它是插值集；一般格的情形由余体积条件给出。同时为采样集与插值集的集合满足 $D^(-)(Lambda) = D^(+)(Lambda) = alpha / pi$，而归一化核族成为 Riesz 基当且仅当这两种性质同时成立。对格而言，唯一性集条件等价于 $alpha / pi <= D^(-)(Lambda)$，即 $alpha$ 与余体积之积不超过 $pi$。
]

Fock–Carleson 测度的三种刻画（嵌入有界、Berezin 变换有界、任一固定半径上的圆盘质量一致有界）是上述框架语言在测度上的翻版，并给出归一化核族的 Bessel 性判别。插值集必一致离散：若 $Lambda$ 为 $M$-插值集，则相异两点满足 $norm(x - y) >= sqrt((1 / alpha) log(M^2 / (M^2 - 1)))$，特别地 $M > 1$。最后，酉的 Bargmann 变换把 $L^2(bb(R))$ 的重标 Hermite 函数送到上述单项式，并把平移与调制送到 Weyl 平移；Weyl 平移与伸缩分别给出采样集与插值集在平移下的不变性及在尺度变换下的协变性。空间对权参数单调，且逐点乘积满足 $cal(F)_alpha^2 dot cal(F)_beta^2 subset cal(F)_(alpha + beta)^2$。
