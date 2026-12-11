== 循环群上的离散 Cauchy 核与环形度量

设 $N >= 1$，记 $G = bb(Z) slash N bb(Z)$，并把 $u in G$ 的最小非负代表元记作 $overline(u)$。在 $G$ 上取离散拓扑与计数测度。$0$ 到 $u$ 的环形距离是 $op("min")(overline(u), N - overline(u))$，它给出 $G$ 上的实值距离
$ d(x, y) = op("min")(overline(x - y), N - overline(x - y)) $.

#definition[环形度量测度空间][距离 $d$ 满足三角不等式，故 $(G, d)$ 是度量空间（拟度量常数 $K = 1$）。配上计数测度后，它成为加倍的拟度量测度空间，加倍常数对每个 $N >= 1$ 都可一致地取为 $3$。]

加倍性来自计数测度：在环形度量下，球的大小只依赖于半径，而把半径加倍至多把一个球扩大为三个同样大的球，故常数 $3$ 对所有 $N$ 一致成立。这种空间是离散 Calderón–Zygmund 理论最自然的模型之一：平移不变性使卷积算子可以在 Fourier 侧逐频率地研究。

标准加法特征标 $"chi"(u) = op("exp")(2 pi i u / N)$ 把 $G$ 嵌入单位圆周，它与 $1$ 的偏差由环形距离精确控制。

#lemma[特征标的偏差][对每个 $u in G$ 有
$ norm(1 - "chi"(u)) = 2 op("sin")(frac(pi d(u, 0), N)) $,
从而
$ frac(4 d(u, 0), N) <= norm(1 - "chi"(u)) <= frac(2 pi d(u, 0), N) $.
此外对每个自然数 $k$ 有 $norm(1 - "chi"(k u)) <= k norm(1 - "chi"(u))$。]

#proof[第一个等式是弦长公式，上下界分别由 $op("sin") t >= 2 t slash pi$（$0 <= t <= pi slash 2$）与 $op("sin") t <= t$ 得到；最后一个不等式把 $1 - "chi"(k u)$ 分解为 $k$ 个因子 $1 - "chi"(u)$ 的伸缩和。]

上述偏差的平方倒数在远离原点的点上一致可和：若 $M >= 1$，则
$ sum_(d(u, 0) > M) d(u, 0)^(-2) <= 2 slash M $,
这是把满足 $d(u, 0) = j$ 的点成对计数后对 $j$ 作望远镜求和的结果。

#definition[离散 Cauchy 核][单极点核 $K : G -> bb(C)$ 在 $u = 0$ 处取 $0$，在 $u != 0$ 处取
$ K(u) = frac(1, N (1 - "chi"(u))) = frac(1, N (1 - op("exp")(2 pi i u slash N))) $.]

#theorem[Cauchy 核的谱][核 $K$ 自伴，即 $overline(K(-u)) = K(u)$。其离散 Fourier 变换可以精确算出：
$ cal(F) K (k) = frac(N - 1 - 2 overline(k), 2 N) $,
因而对所有 $k in G$ 都有 $norm(cal(F) K (k)) <= 1 slash 2$。]

#proof[自伴性由 $"chi"(-u) = overline("chi"(u))$ 得到。Fourier 系数的计算归结为有限几何级数求和：把 $1 slash (1 - "zeta")$ 写成 $(1 - overline("zeta")) slash norm(1 - "zeta")^2$，再与特征标的正交关系结合，即得所述公式；谱界则由 $0 <= overline(k) <= N - 1$ 推出。]

核 $K$ 在 $u = 0$ 处的奇性是人为截断的：当 $u$ 的代表元远小于 $N$ 时，由 $1 - op("exp")(2 pi i t) approx -2 pi i t$ 可见 $K(u)$ 与经典的核 $(2 pi i u)^(-1)$ 同阶，因此它是 Cauchy 核 $1 slash z$ 在循环群上的离散对应物。自伴性则说明它在对径方向上取值对称。

对标量核 $K$ 与取值于复向量空间 $E$ 的函数 $f$，定义循环卷积
$ (K * f)(x) = sum_(y in G) K(x - y) f(y) $.
卷积定理给出 $cal(F)(K * f)(k) = cal(F) K (k) cal(F) f (k)$。于是只要 $norm(cal(F) K (k)) <= C$ 对一切 $k$ 成立，Plancherel 等式就给出
$ sum_(x in G) norm((K * f)(x))^2 <= C^2 sum_(x in G) norm(f(x))^2 $.

#theorem[$L^2$ 有界性][设 $E$ 为复 Hilbert 空间，$f : G -> E$。则卷积算子 $T_K f = K * f$ 是 $ell^2(G; E)$ 上的连续线性算子，算子范数不超过 $1 slash 2$，其伴随是核 $u mapsto overline(K(-u))$ 的卷积算子。特别地，Cauchy 卷积算子 $C_N$ 自伴，且 $norm(C_N) <= 1 slash 2$。]

#proof[由卷积定理，$T_K$ 在 Fourier 侧是逐频率乘以 $cal(F) K (k)$，其范数即 $op("sup")_k norm(cal(F) K (k))$；伴随的核由 $overline(K(-u))$ 给出，自伴性则来自核 $K$ 本身的自伴性。]

#proposition[离散 Hörmander 条件][设 $r > 0$。若 $d(m, 0) < r$ 且 $d(u, 0) >= 2 r$，则逐点有
$ norm(K(u - m) - K(u)) <= frac(pi, 4) frac(d(m, 0), d(u, 0)^2) $,
并且
$ sum_(d(u, 0) >= 2 r) norm(K(u - m) - K(u)) <= pi slash 4 $.
常数 $pi slash 4$ 与 $N$ 及 $E$ 无关，因此算子值核 $(x, y) mapsto K(x - y) "id"_E$ 是指标 $alpha = 2$ 的离支撑 Calderón–Zygmund 核。]

#proof[把差写成 $frac("chi"(u - m) - "chi"(u), N (1 - "chi"(u - m)) (1 - "chi"(u)))$，再用特征标偏差的双边估计与环形距离的三角不等式；求和界则由上面的望远镜求和界给出。]

把核换成算子值函数 $K(x - y) "id"_E$，就得到取值于 $E$ 的函数上的卷积算子；上述逐点估计与求和估计对 $K$ 是标量的情形已经证明，因而对一切复 Hilbert 空间 $E$ 一致成立。指标 $alpha = 2$ 反映核在原点处按距离平方衰减，而常数不依赖于 $N$ 表明这一族算子在 $N -> infinity$ 时是一致有界的。

最后考虑频率区间上的投影。把低频部分与高频部分分开，是离散调和分析中的基本操作；在这里它可以由 Cauchy 卷积算子显式地表示出来。

#definition[频率区间投影][对 $0 <= a <= b < N$，令
$ P_(a, b) f = cal(F)^(-1)(k mapsto cases(cal(F) f (k) & "若" a <= overline(k) <= b, 0 & "否则")) $.]

#corollary[区间投影的恒等式][对 $0 <= a <= b < N$ 有
$ P_(a, b) f = frac(b - a + 1, N) f + M_a C_N M_(-a) f - M_(b + 1) C_N M_(-(b + 1)) f $,
其中 $M_a$ 是频率 $a$ 处的调制算子，$C_N$ 是 Cauchy 卷积算子。也就是说，区间投影是恒等算子的倍数与两个共轭形式的 Cauchy 卷积之差。]
