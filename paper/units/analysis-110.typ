== 压缩映射、径向截断与迭代收敛

设 $iota$ 为指标集，$(E_i)_(i in iota)$ 为一族完备赋范交换群（特别地，实或复 Banach 空间）。称一族映射 $F_i : E_i times RR -> E_i$ 满足二次压缩条件，如果存在常数 $C_0, a_0, b_0, L_0 > 0$，使得当 $norm(x) <= b_0$、$abs(a) <= a_0$ 时有
$ norm(F_i(x, a)) <= C_0 (abs(a) + norm(x)^2) $，
同时 $F_i$ 关于状态局部 Lipschitz（其系数随 $norm(x) + norm(x')$ 线性增长），关于参数为 $L_0$-Lipschitz。置
$ r_1 = min(b_0, frac(1, 4 C_0)) $，$ a_1 = min(a_0, frac(r_1, 2 C_0), frac(1, 4 C_0)) $。

#theorem[参数压缩不动点定理][若 $(F_i)$ 满足二次压缩条件，则对每个 $i$ 与每个 $abs(a) <= a_1$，$F_i(dot, a)$ 把闭球 $overline(B)(0, r_1)$ 映入自身，且限制在该球上是压缩常数为 $frac(3, 4)$ 的压缩映射；特别地，它在该球中有唯一不动点 $x_i(a)$，并且
$ norm(x_i(a)) <= frac(4, 3) C_0 abs(a) $。
对 $abs(a), abs(a') <= a_1$，相应的两个不动点满足
$ norm(x_i(a) - x_i(a')) <= 4 L_0 abs(a - a') $。]

#proof[由 $r_1 <= frac(1, 4 C_0)$ 与 $a_1 <= frac(r_1, 2 C_0)$，对 $norm(x) <= r_1$ 有 $norm(F_i(x, a)) <= C_0 a_1 + C_0 r_1^2 <= frac(3, 4) r_1$，闭球的不变性与 $frac(3, 4)$ 的压缩估计由同一不等式的差商形式得到。再用压缩映射原理得存在唯一性；把 $x = F_i(x, a)$ 代入并迭代一次即得线性振幅界，两个不动点相减后利用参数的 Lipschitz 性即得后一估计。]

例如实直线上的 $F(x, a) = a + x^2$ 以 $C_0 = a_0 = b_0 = L_0 = 1$ 满足全部条件，此时 $r_1 = frac(1, 4)$、$a_1 = frac(1, 8)$；而当 $a > frac(1, 4)$ 时方程 $a + x^2 = x$ 无实解，在 $a = 0$ 时 $x = 0$ 与 $x = 1$ 都是 $lr([-1, 1])$ 内的不动点，说明参数的小性与闭球的限制都不可去掉。

下面转向用于数值验证的定量版本。设 $E$ 为实 Banach 空间，$T : E -> E$ 在闭球 $overline(B)(overline(x), r)$ 上 Fréchet 可微，并设
$ norm(T(overline(x)) - overline(x)) <= Y $，$ norm(D T(overline(x))) <= Z_1 $，$ norm(D T(z) - D T(overline(x))) <= Z_2 norm(z - overline(x)) $。
二次半径多项式定义为
$ p(r) = Y + (Z_1 - 1) r + frac(1, 2) Z_2 r^2 $。

#theorem[半径多项式压缩定理][在上述假设下，若 $p(r) <= 0$，则 $T$ 把 $overline(B)(overline(x), r)$ 映入自身；若此外 $Z_1 + Z_2 r < 1$，则 $T$ 在该球上以 $Z_1 + Z_2 r$ 为压缩常数，从而在该球中有唯一不动点。]

#proof[二阶 Taylor 余项给出 $norm(T(z) - overline(x)) <= Y + Z_1 r + frac(1, 2) Z_2 r^2 <= r$，故闭球自映；对两点作同样的中值型估计得 Lipschitz 常数 $Z_1 + Z_2 r$，压缩映射原理给出唯一性。]

将其用于 Newton 型算子 $T(x) = x - A(F(x))$，其中 $A$ 是导数的近似逆。若 $A$ 单射，则 $T$ 的不动点恰为 $F$ 的零点；$A$ 的单射性可由 Neumann 级数给出的满射性（$norm("id" - A compose B) < 1$ 蕴含 $A$ 满射）与“有限维投影加尾部”的分块单射性自动得到，于是得到球内唯一零点定理。例如取 $F(x) = x^2 - 2$、$overline(x) = frac(3, 2)$、$r = frac(1, 4)$、$Y = frac(1, 12)$、$Z_1 = 0$、$Z_2 = frac(2, 3)$，则 $p(frac(1, 4)) = - frac(7, 48) <= 0$，从而 $lr([frac(5, 4), frac(7, 4)])$ 中有唯一零点；反之 $x^2 + 1$ 在 $overline(B)(0, frac(1, 2))$ 上的半径多项式取正值，故无零点。此外，若非扩张映射 $S$ 保持区域 $D$ 及 $D$ 上 $F$ 的零点并固定 $overline(x)$，则该唯一零点 $tilde(x)$ 满足 $S(tilde(x)) = tilde(x)$。

设 $E$ 为实赋范空间，$R >= 0$。称连续映射 $V : E -> E$ 满足 Schaefer 先验界，如果凡是满足 $u = theta V(u)$ 且 $theta in lr([0, 1])$ 的 $u$ 都满足 $norm(u) <= R$；这等价于解集 $lr(\{ u in E | exists theta in (0, 1), u = theta V(u) \})$ 在 $E$ 中有界。

#theorem[局部化 Leray–Schauder–Schaefer 定理][若 $V$ 满足 Schaefer 先验界，并把闭球 $overline(B)(0, R + 1)$ 映入某个紧集，则 $V$ 有不动点 $u$，且 $norm(u) <= R$。]

#proof[用径向收缩 $w mapsto min(1, frac(R + 1, norm(w))) w$ 截断 $V$，得到把 $overline(B)(0, R + 1)$ 映入自身且像相对紧的连续映射，由闭球上的 Schauder 不动点定理得到不动点 $u$。若 $norm(u) = R + 1$，则 $u = theta V(u)$ 且 $theta < 1$，与先验界矛盾，故 $norm(u) <= R$，此时截断映射与 $V$ 重合。]

在实直线上紧性条件自动满足：只要 $V$ 连续且满足先验界，即可在 $overline(B)(0, R)$ 中得到不动点。

再看一致凸性提供的迭代工具。$E$ 一致凸当且仅当对每个 $0 < epsilon <= 2$ 存在 $delta > 0$，使单位闭球中满足 $norm(s - t) >= epsilon$ 的 $s, t$ 都有 $norm(frac(s + t, 2)) <= 1 - delta$。

#lemma[Schu 引理][设 $E$ 一致凸，$0 < p <= q_n <= r < 1$，且 $"limsup" norm(s_n) <= g$、$"limsup" norm(t_n) <= g$。若 $norm((1 - q_n) s_n + q_n t_n) -> g$，则 $norm(s_n - t_n) -> 0$。]

#proof[对凸组合的范数作一致凸的中点型估计；若差范数不趋于零，则可抽出与 $q_n in lr([p, r])$ 相容的分离子列，使凸组合的范数严格小于 $g$ 某个固定量，与假设矛盾。]

#theorem[Xu 不等式][设 $E$ 为一致凸实赋范空间，$p > 1$，$r > 0$。则存在 $lr([0, infinity))$ 上连续、严格递增的凸函数 $g$，$g(0) = 0$，使对任意 $norm(x), norm(y) <= r$ 及 $0 <= t <= 1$ 有
$ norm((1 - t) x + t y)^p <= (1 - t) norm(x)^p + t norm(y)^p - g(W_p(t)) norm(x - y)^p $，
其中 $W_p(t) = t (1 - t)^p + t^p (1 - t)$ 满足 $2^(1 - p) min(t, 1 - t) <= W_p(t) <= 2 min(t, 1 - t)$。反之，对每个 $p > 1$ 与 $r > 0$ 存在这样的 $g$ 即刻画 $E$ 的一致凸性。]

实直线上 $p = 2$ 时有精确恒等式 $abs(t s + (1 - t) u)^2 = t abs(s)^2 + (1 - t) abs(u)^2 - W_2(t) abs(s - u)^2$；而在赋上确界范数的 $RR^2$ 上，该不等式对任何 $p > 1$ 都失效，可见一致凸性不可去。

最后考虑一维迭代。称 $h : RR -> RR$ 在 $s$ 上是 $L$-下 Lipschitz 的，如果对 $s$ 中 $y < x$ 有 $- L (x - y) <= h(x) - h(y)$；这等价于 $x mapsto h(x) + L x$ 在 $s$ 上单调。Krasnoselskii 平均算子为 $T_t(x) = (1 - t) x + t h(x)$。

#theorem[Hillam 定理][设 $h$ 在 $lr([a, b])$ 上连续且自映，并在该区间上 $L$-下 Lipschitz，$L >= 0$。则对 $0 < t <= frac(1, 1 + L)$ 与任意 $x_0 in lr([a, b])$，迭代 $x_(n + 1) = T_t(x_n)$ 收敛于 $h$ 在该区间中的一个不动点。]

#proof[由 $t (1 + L) <= 1$ 知 $T_t$ 在区间上单调，故迭代序列单调且有界，从而收敛；连续性给出极限为不动点。]

这一结论对单侧区间 $lr([a, c])$（在 $[a, c]$ 上 $x < h(x)$（$x != c$）且 $h(c) = c$）及其镜像同样成立，并给出实直线上的单调或振荡二分。若 $h$ 在 $lr([a, c])$ 上可微、二阶导数在开区间上存在、$h(c) = 0$、$h$ 在 $[a, c)$ 上不为零且 $h(x) h''(x) >= 0$，则 Newton 迭代从任意初值单调收敛于 $c$。例如 $h(x) = 1 - x^2$ 在 $lr([0, 1])$ 上是 $2$-Lipschitz 的自映但不是压缩映射，其 Picard 迭代在 $0$ 与 $1$ 之间振荡，而 $t = frac(1, 3)$ 的 Krasnoselskii 迭代收敛。

设 $B$ 为 $E$ 上的内积型双线性形式，$w_0, dots, w_m$ 为残差窗口。单纯形约束的 Anderson 混合在概率单纯形上极小化 $norm(sum_j alpha_j w_j)_B$；极小值总存在，并由一阶变分不等式刻画。深度为 $1$ 时，无约束的尾权有闭式 $alpha_1 = frac(B(w_0, w_0 - w_1), norm(w_0 - w_1)_B^2)$（分母为零时取 $0$）且唯一；单纯形约束的尾权只需把它截断到 $lr([0, 1])$。这些权可组织成动态深度 $m_k <= min(k, m)$ 的尾部轨道，在 $k >= N$ 之后成立的移位尾部递推把根的 $R$-线性收敛率传递到尾部。
