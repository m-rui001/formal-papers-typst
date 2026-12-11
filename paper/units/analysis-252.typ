== 单调无条件基、Gähler n-范数与正单位球面上的等距延拓

#definition[单调无条件基][设 $b = (b_i)_(i in bb(N))$ 是赋范空间 $X$ 的无条件 Schauder 基，记 $P_n$ 为前 $n$ 个坐标的投影，$P_A$ 为有限坐标集 $A$ 的投影。称 $b$ 单调，如果对每个 $n$ 有 $norm(P_n) <= 1$。]

单调性等价于对每个 $x in X$ 数列 $norm(P_n x)$ 单调不减，而非空初始段投影的范数恰为 $1$。记抑制常数 $K(b) = sup_A norm(id_X - P_A)$，其中 $A$ 取遍有限坐标集；任何无条件基都满足 $K(b) >= 1$。

#theorem[内积空间中的单调基][实内积空间上的单调无条件基两两正交；特别地，每个有限坐标投影都是压缩，且 $K(b) = 1$。]

#proof[实内积空间上的有界幂等算子 $P$ 若满足 $norm(P) <= 1$，则 $P x$ 与 $y - P y$ 正交，于是 $norm(x)^2 = norm(P x)^2 + norm(x - P x)^2$。把 $P$ 取为两个坐标的投影即得两两正交，再取为初始段投影即得结论。]

$ell^p(bb(N), bb(R))$（$1 <= p < infinity$）的标准单位向量基单调，抑制常数为 $1$；单调性不可去，在容许此类基的实 Banach 空间中总能找到抑制常数任意大的无条件基。设 $p > 1$ 并记 $p^* = max(p, frac(p, p - 1))$。Choi 的三项渐近近似为 $frac(p^*, 2) + alpha_1 + frac(alpha_2, p^*)$，其中 $alpha_1 = frac(1, 2) log frac(1 + e^(-2), 2)$ 严格介于 $-frac(1,2)$ 与 $0$ 之间，$alpha_2 = alpha_1^2 + frac(1, 2) - 3 q + 2 q^2$ 严格介于 $0$ 与 $frac(1,2)$ 之间，$q = frac(e^(-2), 1 + e^(-2))$。该近似严格小于 Burkholder 中点界 $frac(p^*, 2)$，并在 $p$ 与其共轭指数处取相同的值。

#definition[Gähler n-范数][设 $X$ 是实向量空间，$n >= 2$。$X^n$ 上的实值函数 $N$ 称为 $n$-范数，如果它置换不变、对每个坐标齐次且次可加，并且 $N(v) = 0$ 恰在 $v$ 线性相关时成立。]

由此可得非负性与剪切不变性：给某一坐标加上其余坐标的线性组合不改变 $N$ 的值。固定辅助 $(n-1)$-元组 $mu$ 时，$x mapsto N(x, mu_1, dots, mu_(n-1))$ 是 $X$ 上的半范数；当 $mu$ 线性无关时，其零点集恰为 $mu$ 的张成空间。Gähler 球 $B_alpha (a; v) = lr(\{ x in X | N(a - x, v_1 - x, dots, v_(n-1) - x) < alpha \})$ 与相应辅助半范数的球重合。

#theorem[n-赋范空间][设实向量空间 $X$ 含有 $n$ 个线性无关向量并赋有 $n$-范数 $N$。由全体辅助半范数生成的拓扑使 $X$ 成为局部凸 Hausdorff 拓扑向量空间，该拓扑也由全体 Gähler 球生成。]

#proof[线性相关的元组所对应的辅助半范数恒为零，故只需考虑线性无关的元组；Steinitz 交换论证保证每个非零向量都能扩充为线性无关的 $n$-元组，于是辅助半范数分离点。]

序列 $x_k -> zeta$ 当且仅当对每个固定的 $mu$ 有 $N(x_k - zeta, mu) -> 0$；若要求对 $mu$ 一致，则收敛退化为最终为常值列。称多重线性映射 $f : X^n -> bb(R)$ 是有界的，如果 $abs(f(v)) <= norm(f) N(v)$；这样的 $f$ 自动交替，且 $norm(f) = sup_(N(v) != 0) frac(abs(f(v)), N(v))$，等价的 $n$-范数在对偶空间之间诱导连续线性同构。任意实赋范空间 $E$ 上有 Gähler 典范 2-范数 $N(x_1, x_2) = sup_(norm(phi_1), norm(phi_2) <= 1) abs(phi_1 x_1 phi_2 x_2 - phi_1 x_2 phi_2 x_1)$，其 $(2,2)$-对偶与反对称连续双线性形式构成的闭子空间连续线性同构，范数满足 $frac(1,2) norm(B) <= norm(f) <= norm(B)$。在实内积空间中，Gram 行列式的平方根 $N(v) = sqrt(op("det") (lr(chevron.l v_i, v_j chevron.r))_(i j))$ 给出 $n$-范数，Hadamard 不等式给出上界 $product_i norm(v_i)$，两两正交时取等，并且其辅助半范数诱导原范数拓扑。

#theorem[Bartle–Graves 定理][设 $E, F$ 是 $bb(R)$ 或 $bb(C)$ 上的 Banach 空间，$f : E -> F$ 是满射连续线性算子。则存在连续映射 $s : F -> E$ 使 $f(s(y)) = y$；若 $Y$ 是 $E$ 的闭子空间，则 $E$ 同胚于 $Y times (E / Y)$。]

#proof[满射连续线性映射是开映射，对开映射逐点选取原像并保持连续性即得 $s$；映射 $x mapsto (x - s(f x), f x)$ 给出所需的同胚。]

设 $V$ 是实赋范偏序向量空间，其序对加法平移不变且对数乘单调，$e in V$。称 $(V, e)$ 为序单位空间，如果 $e$ 是序单位且 $norm(v) = inf lr(\{ r > 0 | -r e <= v <= r e \})$。此时正锥闭，范数在正锥上单调，非平凡时 $norm(e) = 1$，正单位球 $lr(\{ u | 0 <= u, norm(u) <= 1 \})$ 就是序区间 $[0, e]$。实直线与含单位元 $C^*$-代数的自伴部分是例子；对任意实赋范空间 $X$，$bb(R) times X$ 赋以 $ell^1$ 范数后也是序单位空间。绝对序单位空间还带有绝对值运算，在 $C^*$-代数中，非负元 $a, b$ 绝对 $infinity$-正交当且仅当 $a b = 0$。

有限族 $(f_j)_(j in iota) subset X^*$ 称为 $X$ 的 Parseval $p$-框架（$1 <= p < infinity$），如果对每个 $x$ 有 $norm(x)^p = sum_j abs(f_j x)^p$。对 $x != 0$ 令 $w_j = abs(f_j (x / norm(x)))^p$，则 $p$-Shannon 熵 $S_f(x) = - sum_j w_j log w_j$ 满足 $0 <= S_f(x) <= log abs(iota)$，而 $alpha$ 阶 Rényi 熵 $frac(1, 1 - alpha) log sum_j w_j^alpha$ 在 $alpha -> 1$ 时趋于 $S_f(x)$；对偶框架的相应结论同样成立。有限 $p$-正交规范基（$1 < p < infinity$）的坐标泛函构成 Parseval $p$-框架，而容许这种基的空间必有限维且完备。

有序赋范空间 $E$ 的正单位球面是 $S^+(E) = lr(\{ x in E | norm(x) = 1 and 0 <= x \})$。复线性等距序同构限制到正单位球面上同时是相位等距与范数可加映射，而范数可加性正是延拓问题的关键。

#theorem[Tingley 型延拓][设 $1 <= p <= infinity$。复 $L^p$ 空间正单位球面之间的每个满射等距都唯一延拓为全空间上的复线性等距序同构；实 $L^p$ 空间（$1 <= p <= infinity$）以及 $1 < p < infinity$ 时的满射范数可加映射也具有同样的延拓性质。]

#proof[$1 < p < infinity$ 时严格凸性把球面上的范数可加性转成正锥上的可加与正齐次延拓，再由格结构得到线性等距；$p = 1$ 依靠不交可加性，$p = infinity$ 经 Gelfand 变换化为紧 Hausdorff 空间上连续函数的情形，此时球面等距由底空间的唯一同胚诱导。]

在 $L^infinity$ 上，复线性等距序同构自动是交换 $C^*$-代数的对合同构。
