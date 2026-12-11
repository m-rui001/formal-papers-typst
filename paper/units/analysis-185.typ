== 区间演算与不变子空间

记 $I(bb(R))$ 为非空紧实区间的全体，元素写作 $X = [a, b]$（$a <= b$）。

#definition[区间运算与优势序][对 $X = [a, b]$ 与 $Y = [c, d]$，数乘、Minkowski 和与 Moore 乘积分别由 $r dot X = [op("min")(r a, r b), op("max")(r a, r b)]$、$X + Y = [a + c, b + d]$ 以及包住一切乘积 $x y$ 的最小区间给出，而两种差（Markov 差与广义 Hukuhara 差）在此重合为
$ cal(D)(X, Y) = [op("min")(a - c, b - d), op("max")(a - c, b - d)] . $
优势序 $X <=_I Y$ 指 $a <= c$ 且 $b <= d$；严格优势与强严格优势分别要求至少一个或两个不等式严格。该序不是全序。]

令 $norm(X)_I = op("max")(abs(a), abs(b))$，$d_I (X, Y) = norm(cal(D)(X, Y))_I$。端点映射 $X |-> (a, b)$ 把 $I(bb(R))$ 等距地嵌入 $bb(R)^2$ 中的闭锥，闭球紧，故 $I(bb(R))$ 完备且恰当；$d_I$ 正是 $X$ 与 $Y$ 视为紧子集时的 Hausdorff 距离。用中心 $c(X) = (a + b) / 2$ 与宽度 $w(X) = (b - a) / 2$ 表示，则
$ norm(X)_I = abs(c(X)) + w(X), quad d_I (X, Y) = abs(c(X) - c(Y)) + abs(w(X) - w(Y)) . $
因此收敛等价于中心与宽度同时收敛。Ishibuchi–Tanaka 序 $X <=_(c w) Y$ 要求 $c(X) <= c(Y)$ 且 $w(X) <= w(Y)$；它同样不是全序，且与优势序互不蕴涵。

#theorem[区间扩张的基本定理][设 $e$ 是由变量、常数与四则运算构成的表达式，$X$ 是使每个除数子式在 $X$ 上都不含 $0$ 的区间盒。则联合扩张 $union.big_(x in X) \{e(x)\}$ 包含于 $e$ 的自然区间扩张；若 $e$ 中没有重复出现的变量，则二者相等。]

#proof[每个基本运算的区间扩张都包住精确值域，故包含关系对表达式的结构归纳即得。变量不重复时每一步的输入值域彼此独立，区间扩张因而逐步精确。]

重复变量造成的损失是实质性的：$e(x) = x - x$ 在 $[0, 1]$ 上的自然扩张为 $[-1, 1]$，而联合扩张只是 $\{0\}$。同一结论对向量值映射成立：区间盒上任何包含单调的区间扩张都是该映射的区间包络。区间盒等于其 $2^d$ 个顶点的凸包，区间矩阵乘积的宽度则由行和范数与列和范数控制。

一维 Markov 微积分把导数定义在 $cal(D)$ 之上：若 $y -> x$、$y != x$ 时 $(y - x)^(-1) dot cal(D)(f(y), f(x))$ 趋于 $F$，则称 $F$ 为 $f$ 在 $x$ 处的 Markov 导数；这等价于余项满足 $cal(D)(cal(D)(f(x + h), f(x)), h dot F) = abs(h) dot E(h)$ 且 $E(h) -> 0$。

#theorem[Markov 中值包含定理][设 $p < q$，区间值函数 $f$ 在 $[p, q]$ 上连续并在 $(p, q)$ 上处处有 Markov 导数 $f'(xi)$。则
$ cal(D)(f(q), f(p)) subset union.big_(xi in (p, q)) (q - p) dot f'(xi) . $]

#proof[把 Markov 差写成两个端点函数之差，对端点分别应用通常的中值定理，再用区间运算包住所得值域。]

在 $bb(R)^n$ 上，沿坐标方向的一维 Markov 导数给出区间偏导数与区间梯度；若 $F$ 在凸集上满足 Markov–Fréchet 可微条件，则 $cal(D)(F(v), F(u))$ 包含于线段上各点处 $sum_i (v_i - u_i) dot partial_i F$ 的并。另一条路线是广义 Hukuhara 微积分：区间值映射区间凸当且仅当其两个端点函数都凸，此时它在内部广义 Hukuhara 连续，并沿每个方向有单侧方向导数。

#proposition[次微分与最优性][设 $T$ 在凸集 $S$ 上区间凸，$h dot G$ 为向量与区间元组的配对。则广义 Hukuhara 次微分 $partial_(g H) T(x_0)$ 是闭的区间凸集；若 $x_0$ 为内点且 $T$ 在此 Fréchet 广义 Hukuhara 可微，则它是单点集 $\{nabla_(g H) T(x_0)\}$。此外，$T(x_0) <=_I T(x)$ 对一切 $x in S$ 成立当且仅当 $0 in partial_(g H) T(x_0)$。]

#proof[闭性与区间凸性直接由定义中的优势不等式族得到；可微时把任意次梯度与梯度逐方向比较即得唯一性，Fermat 条件则是把定义中的线性下界取成零。]

设 $H$ 为复 Hilbert 空间，$T in cal(B)(H)$；子空间 $E$ 称为在 $T$ 下双不变，若 $T E subset.eq E$ 且 $T^* E subset.eq E$。对酉算子，这等价于 $T E = E$。

#theorem[Wiener 双不变子空间定理][设 $alpha$ 为紧 Hausdorff 空间，$mu$ 为其上的有限弱正则 Borel 测度，$cal(A) subset.eq C(alpha, bb(C))$ 为含常数函数、对取共轭封闭且稠密的子代数。则闭子空间 $E subset.eq L_mu^2 (alpha)$ 在 $cal(A)$ 的所有乘法算子下不变，当且仅当存在可测集 $sigma$，使 $E$ 恰由在 $sigma$ 外几乎处处为零的函数组成；$sigma$ 在零测集意义下唯一。]

#proof[指示函数乘法算子的值域刻画给出充分性；必要性先用稠密性把不变性延拓到整个连续函数代数，再由 $E$ 中函数的支持集构造 $sigma$。]

特例取 $alpha = bb(T)$、$cal(A)$ 为三角多项式代数：闭子空间 $E$ 满足 $M_z E = E$ 当且仅当 $E$ 是某个可测集 $sigma$ 的指示乘法算子的值域。

#theorem[Scott Brown 定理][设 $H$ 为无限维复 Hilbert 空间，$cal(R)$ 为 $cal(B)(H)$ 的含单位元交换子代数。则存在非零向量 $x, y in H$，使 $abs(lr(chevron.l y, R x chevron.r)) <= norm(R)_e$ 对一切 $R in cal(R)$ 成立，其中 $norm(R)_e$ 为本质范数。]

#proof[由自反性，闭单位球在弱拓扑下紧，而紧算子在闭球的像上弱收敛蕴含范数收敛。对换位子代数构造取值于范数球的连续自映射，由 Tychonoff 不动点定理取不动点，再以有限秩扰动逼近即得所需的向量对。]

局部化代数给出另一条路线：若含单位元的算子代数强紧，且其伴随代数传递、局部化并弱星算子闭，则它在无限维复 Banach 空间上有非平凡的闭不变子空间。在可分无限维复 Hilbert 空间上，若 $U$ 是 Rota 意义下的泛算子，则不变子空间问题成立当且仅当 $U$ 的每个极小不变子空间都是一维的；满射且核无限维的算子以及闭值域、核无限维而伴随核有限维的算子都是泛算子。若 $X T - T X$ 的值域有限，则 $ker T$ 在 $X$ 下几乎不变，其最小亏格不超过该值域的维数。
