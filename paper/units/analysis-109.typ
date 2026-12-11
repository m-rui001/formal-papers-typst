== 非线性压缩、平均算子与加速迭代的不动点理论

压缩条件不必是线性的：只需用一个比较函数控制距离的收缩。

#definition[Boyd–Wong 规范][
设 $phi : bb(R) -> bb(R)$。若对每个 $t > 0$ 有 $phi(t) < t$，且 $phi$ 在 $[t, infinity)$ 上于 $t$ 处上半连续，则称 $phi$ 为 Boyd–Wong 规范。自映射 $T : X -> X$ 称为关于 $phi$ 的非线性压缩，若对任意 $x, y in X$ 有 $d(T x, T y) <= phi(d(x, y))$。
]

线性函数 $t mapsto c t$（$c < 1$）与次线性函数 $t mapsto c t / (1 + a t)$（$c <= 1$，$a > 0$）都是规范，非负规范乘以 $[0, 1]$ 中的数仍是规范；严格次恒等且在 $(0, infinity)$ 上上半连续的函数也都是规范。

#theorem[Boyd–Wong 不动点定理][
设 $(X, d)$ 为完备非空度量空间，$phi$ 为 Boyd–Wong 规范，$T$ 为关于 $phi$ 的非线性压缩，则 $T$ 有唯一不动点，且每条 Picard 轨道 $T^n (x_0)$ 都收敛于它。闭的非空前向不变子集上同样成立。
]

#proof[
由上半连续性，在每个 $t > 0$ 处存在 $eta < t$，使充分接近 $t$ 的 $s >= t$ 满足 $phi(s) <= eta$，迭代因而成为 Cauchy 列；唯一性由 $phi(t) < t$ 直接得到。
]

完备性与右上半连续性都不可去：$(0, 1]$ 上的 $x mapsto x / 2$ 没有不动点，仅假定 $phi(t) < t$ 时也有反例。映射 $g(s) = s / (1 + abs(s))$ 满足 $abs(g(s) - g(t)) <= abs(s - t) / (1 + abs(s - t) / 2)$，却不是任何常数 $k < 1$ 的 Lipschitz 压缩。

Daftardar–Jafari 分解把方程 $c = f + L(c) + N(c)$ 展开为 $c_0 = f$ 与 $c_(m+1) = L(c_m) + G_m$，$G_m$ 是 $N$ 的非线性增量。无需可加性即有 $sum_(i <= n) G_i = N(S_(n+1))$；当 $L$ 可加时，$S_(n+1)$ 恰为第 $n$ 个 Picard 迭代。若该映射是常数 $kappa < 1$ 的压缩，则级数收敛于唯一解，并有 $d(S_(n+1), c^*) <= kappa^n / (1 - kappa) d(f, T(f))$。

Krasnoselskii 平均算子 $T_t (x) = (1 - t) x + t T(x)$ 满足 $(T_t)_s = T_(s t)$，且当 $t != 0$ 时与 $T$ 有相同的不动点。非扩张、拟非扩张、$k$-严格伪压缩、$k$-半压缩与渐近正则构成一个层级；实内积空间中，$T$ 为 $k$-严格伪压缩当且仅当 $T_(1-k)$ 非扩张。Picard、Mann、Ishikawa 与混合迭代都可写成平均算子的迭代，凸不变集对这些格式封闭；当 $T$ 是常数 $q < 1$ 的压缩时，混合迭代的收缩因子 $q (1 - lambda (1 - q))$ 严格小于 Picard、Mann 与 Ishikawa 的相应因子。

对 $P(u) + z = u$，若 $P$ 在非空闭集上是常数 $K < 1$ 的 Lipschitz 映射，则解唯一且关于 $z$ 满足 $(1 - K)^(-1)$-Lipschitz 估计。

#theorem[Krasnosel'skii 和算子定理][
设 $E$ 为实 Banach 空间，$C subset E$ 为非空闭凸集，$P$ 在 $C$ 上是常数 $K < 1$ 的 Lipschitz 映射，$Q$ 在 $C$ 上连续且 $overline(Q(C))$ 紧，并且对所有 $x, y in C$ 有 $P(x) + Q(y) in C$，则 $P + Q$ 在 $C$ 中有不动点。
]

#proof[
由闭性，$P(x) + y$ 对每个 $y in overline(Q(C))$ 仍是 $C$ 上的严格压缩，其唯一解连续依赖于 $y$；于是 $y mapsto P(y) + Q(y)$ 的解算子与 $Q$ 复合后是 $C$ 上的紧自映射，应用 Schauder 不动点定理即可。
]

闭球特例与各项必要性反例都已给出。同一框架还给出 Krasnoselskii–Zabreiko 定理：若 $F$ 连续、把有界集映为相对紧集，并在余有界集上与有界线性算子 $A$ 渐近线性，而 $1$ 不是 $A$ 的特征值，则 $F$ 有不动点。Karakostas 定理则处理耦合算子 $z mapsto F(z, J z)$：当 $F$ 关于第一变元等度压缩时，参数化解算子连续，再由紧性得到不动点。

#theorem[Granas–Dugundji 非线性择一][
设 $E$ 为实赋范空间，$K subset E$ 为闭凸集，$U subset K$ 在 $K$ 中相对开且 $0 in U$。若 $T : E -> E$ 在 $overline(U)$ 上连续，把 $overline(U)$ 映入 $K$，并把有界集映为相对紧集，则或者 $T$ 在 $overline(U)$ 中有不动点，或者存在 $x in partial_K U$ 与 $lambda in (0, 1)$ 使 $x = lambda T x$。
]

关键工具是以内点为中心的 Minkowski 规范收缩：它把闭凸邻域外的点沿射线送到边界上，从而把问题化为闭凸邻域上的 Leray–Schauder 定理，即边界非逃逸条件下连续映射有不动点；射线解集与边界的分离由 Urysohn 型截断完成。原点属于 $U$ 与 $U$ 的有界性都不可去。

设 $E$ 为实向量空间，$B$ 为其上的对称正定双线性型，$norm(x)_B = sqrt(B(x, x))$。对 $u = G(u)$，残差为 $w(u) = G(u) - u$；在权重和为 $1$ 的约束下极小化 $norm(sum_j alpha_j w_j)_B$ 称为 Anderson 最小二乘问题，它总有解。相邻差坐标 $theta_j = sum_(r <= j) alpha_r$ 给出与单位和权重的双射，并满足 $sum_(j=0)^m alpha_j w_j = w_m - sum_(j < m) theta_j (w_(j+1) - w_j)$；深度为 $1$ 时还有勾股型增益恒等式。

#theorem[Anderson 加速的局部线性收敛][
设 $G$ 在闭球 $overline(B)(u^*, r)$ 上是常数 $c < 1$ 的压缩，其 Fréchet 导数在该球上 $a$-Lipschitz，且 $G(u^*) = u^*$。则存在只依赖于 $r, c, a$ 及权重界的 $delta > 0$，使从 $overline(B)(u^*, delta)$ 内出发、每步取 Anderson 最小二乘权且无阻尼的深度 $m$ 轨道，其残差以线性速率趋于 $0$；深度为 $1$ 的情形与单纯形约束的变体同样成立。
]

#proof[
在 $u^*$ 处作多点 Taylor 展开，单位和条件使一阶项相消，剩余的二次缺陷由导数的 Lipschitz 常数控制；压缩性则把残差范数按几何速率压低。
]

非扩张映射的收敛理论由弱闭原理统一：一致凸空间中 $I - T$ 在闭凸集上弱序列闭，故近似不动点列的弱聚点仍是不动点，由此得到 Opial 定理与 Reich 的弱收敛定理；Hilbert 空间中，线性压缩的平均迭代强收敛于初始点在不动点子空间上的正交投影。

#theorem[Browder–Göhde–Kirk 不动点定理][
设 $E$ 为一致凸实 Banach 空间，$C subset E$ 为非空有界闭凸集，$T : E -> E$ 把 $C$ 映入自身且在 $C$ 上非扩张，则 $T$ 在 $C$ 中有不动点。
]

#proof[
取 $C$ 中一条有界 Picard 轨道，一致凸性保证它在 $C$ 中的渐近中心唯一存在，而非扩张性迫使该中心是不动点。
]

其余结论沿用同一思路：Kohlberg–Neyman 定理给出 $norm(T^n y) / n$ 趋于最小位移；Elsner–Koltracht–Neumann 定理保证旁压缩序列收敛于公共不动点；Goebel–Kirk 定理把存在性推广到渐近非扩张映射；锥上的压缩与扩张定理、Birkhoff–Kellogg 特征值定理、锥壳定理、Mawhin 延拓定理与 Precup 定理则分别处理锥、开集与序结构。
