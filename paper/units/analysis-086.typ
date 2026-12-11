== 广义凸性：$p$-凸、伪连续、Schur 凸与偶凸

设 $E$ 为实线性空间，$p > 0$。对 $x, y in E$，开 $p$-凸线段定义为 $(x, y)_p = lr(\{ t x + (1 - t^p)^(1/p) y | t in (0, 1) \})$。

#definition[$p$-凸集与 $p$-凸函数][称 $s subset E$ 为 $p$-凸的，若对任意 $x, y in s$ 及满足 $a, b >= 0$、$a^p + b^p = 1$ 的 $a, b$，都有 $a x + b y in s$。设 $s$ 为 $p$-凸集；称 $f : E -> bb(R)$ 在 $s$ 上 $p$-凸，若对上述 $x, y, a, b$ 恒有 $f(a x + b y) <= a f(x) + b f(y)$。]

$p = 1$ 时这就是通常的凸集与凸函数。一般地，$s$ 为 $p$-凸当且仅当对一切 $x, y in s$ 有 $[x, y]_p subset s$。含原点的 $p$-凸集对指数单调：若 $0 < p_1 <= p$，则 $p$-凸蕴含 $p_1$-凸。$p$-凸的正锥对加法封闭，且当 $0 < p <= 1$ 时它就是通常的凸锥。$p$-凸性对闭包与内部封闭；若内部非空，则 $op("cl")(op("int") s) = op("cl") s$ 且 $op("int")(op("cl") s) = op("int") s$，其依据是内部线段引理：$x in op("int") s$、$y in op("cl") s$ 时 $[x, y)_p subset op("int") s$。实直线上的开射线与开区间、含原点的开球与闭球都是 $p$-凸的；而当 $0 < p < 1/2$ 时，远离原点的小球不再是 $p$-凸的。

$f$ 在 $s$ 上 $p$-凸当且仅当其上镜图 $lr(\{ (x, r) in E times bb(R) | x in s, f(x) <= r \})$ 是 $E times bb(R)$ 中的 $p$-凸集。$p$-凸函数对非负数乘、和以及逐点取最大封闭，实线性泛函与半范数都是 $p$-凸的。若 $0 < p < 1$ 且 $0 in s$，则 $f(0) <= 0$；非负的 $p$-凸函数若在内点处取到全局最大值，则它恒为零。在开球上有上界的 $p$-凸函数也有下界，在闭区间 $[a, b]$ 上它有界，且 $f(x) <= op("max")(op("max")(f(a), f(b)), 0)$。

#lemma[区间 Jensen 不等式][设 $(V, rho)$ 为概率空间，$I subset bb(R)$ 为任意凸集（不必闭），$g$ 在 $I$ 上凸，$delta$ 可积且几乎处处取值于 $I$。则 $integral delta dif rho in I$，并且
$ g(integral delta dif rho) <= integral g(delta) dif rho $
；$g$ 严格凸时等号成立当且仅当 $delta$ 几乎处处为常数。]

#proof[凸函数在其定义域的每个内点处都有仿射支撑，而可积函数的平均值仍落在 $I$ 中，于是对逐点不等式积分即可，端点处不需要连续性假设。]

凹函数的对应不等式以及由二阶导数下界 $alpha$ 得到的 Taylor 型下界 $f(x) >= f(t) + f'(t)(x - t) + frac(alpha, 2)(x - t)^2$ 同样成立。作为应用，对非负可测函数 $X$ 与 $0 < q <= p$ 有幂平均不等式
$ (integral X^q dif rho)^(1/q) <= (integral X^p dif rho)^(1/p) $
，且当 $q < p$ 时等号成立当且仅当 $X$ 几乎处处为常数。

设 $E$ 为一致凸的实半赋范空间，以 $delta_E$ 记其凸性模。对 $R > 0$、$x, y in overline(B)(0, R)$ 与 $lambda in [0, 1]$，平方范数满足定量不等式
$ norm(lambda x + (1 - lambda) y)^2 <= lambda norm(x)^2 + (1 - lambda) norm(y)^2 - frac(1, 32) delta_E(min(2, norm(x - y) / R))^2 norm(x - y)^2 $
；这是把中点亏损估计转移到整条线段上再作用于平方范数所得。特别地，平方范数在闭球上一致凸，因而严格凸；上确界范数平面则不是一致凸的。

#theorem[Schu 引理][设 $E$ 为一致凸的实半赋范空间，$0 < b <= c < 1$，$0 <= a$，且 $t_n in [b, c]$。若 $norm(x_n)$ 与 $norm(y_n)$ 的上极限均不超过 $a$，而 $norm(t_n x_n + (1 - t_n) y_n) -> a$，则 $norm(x_n - y_n) -> 0$。]

#proof[对每个 $n$ 把闭球二次不等式用于 $x_n, y_n$，所得右端的亏损项当 $n -> infinity$ 时趋于零，而其系数由 $t_n$ 与 $norm(x_n - y_n)$ 控制，故差趋于零。]

范数恒不超过 $a$ 的 Dotson 引理、常权情形与对称权情形都是它的特例。权不能趋于零，范数的收敛不能换成上极限，去掉一致凸性后结论也不成立。

设 $X$ 为拓扑空间。称 $f : X -> bb(R)$ 上伪连续，若对任意 $x, y in X$ 且 $f(x) < f(y)$，存在 $x$ 的邻域 $V$ 使 $f(x') < f(y)$ 对一切 $x' in V$ 成立；$-f$ 上伪连续时称 $f$ 下伪连续，两者兼得时称 $f$ 伪连续。上伪连续等价于每个集 $lr(\{ x | f(x) < f(y) \})$ 为开集；上半连续函数上伪连续，连续函数下伪连续，这些性质对取负、连续前置复合与严格单调的后置复合封闭。在连通空间上，$f$ 伪连续当且仅当它可写成 $f = h compose u$，其中 $u$ 连续而 $h$ 严格递增；因而总存在与 $f$ 序等价的连续函数。伪连续性严格弱于半连续性：$x <= 0$ 时取 $x$、否则取 $x + 1$ 的跳跃函数是伪连续的。

#theorem[Minty 最优性判据][设 $E$ 为实 Hilbert 空间，$X subset E$ 凸，$f$ 连续且在 $E$ 上半严格拟凸。对 $x_0 in X$，$x_0$ 是 $f$ 在 $X$ 上的极小点，当且仅当对任意 $y in X$ 与任意属于修正水平集法锥的 $y^*$ 都有 $lr(chevron.l y^*, y - x_0 chevron.r) >= 0$。]

#proof[必要性直接由极小性得到；充分性则对水平集作分离，把与 $y$ 相关的法锥元素与拟凸性结合起来推出 $f(y) >= f(x_0)$。]

修正水平集取严格下水平集的非空邻域部分，其法锥夹在水平集法锥与严格水平集法锥之间，并在半严格拟凸时与前者相等。定理中的连续性可减弱为伪连续性，这正是上述表示定理的用处所在。

设 $Omega subset bb(R)^n$ 置换不变。若 $x, y in Omega$ 且 $x$ 被 $y$ 控制，则称 $phi$ 在 $Omega$ 上 Schur 凸，当 $phi(x) <= phi(y)$。若 $g$ 在包含所有坐标的区间上凸，则可分和 $sum_i g(x_i)$ 是 Schur 凸的；置换不变的凸函数也是 Schur 凸的。

#theorem[Marshall–Olkin–Schur–Ostrowski 判据][设 $Omega subset bb(R)^n$ 凸、置换不变且内部非空，$phi$ 在 $Omega$ 上连续、在 $op("int") Omega$ 上 Fréchet 可微。则 $phi$ 在 $Omega$ 上 Schur 凸，当且仅当 $phi$ 置换不变且对一切 $x in op("int") Omega$ 与 $i, j$ 有 $(x_i - x_j)(partial_i phi(x) - partial_j phi(x)) >= 0$。]

#proof[必要性沿初等的 Robin Hood 转移求导得到；充分性则利用此类转移生成控制关系，再用连续性过渡到边界。]

Schur 凹的判据只需把不等号反向；$n = 2$ 时条件化为 $(x_1 - x_0)(partial_1 phi - partial_0 phi) >= 0$ 与置换不变性。

最后设 $E$ 为实拓扑线性空间。称 $C subset E$ 偶凸（Fenchel），若每个 $x_0 in.not C$ 都被某个连续线性泛函 $x^*$ 严格分离，即 $x^*(x - x_0) < 0$ 对一切 $x in C$ 成立；等价地，$C$ 是包含它的全部开半空间之交。开凸集、局部凸空间中的闭凸集、任意交与乘积都保持这一性质，而开上半平面并上负半轴是凸而非偶凸的例子。取扩张实值函数 $f$，令广义耦合 $c(x, (x^*, y^*, alpha))$ 在 $y^*(x) < alpha$ 时等于 $x^*(x)$、否则等于 $+infinity$，并定义 $c$-共轭 $f^c(w) = sup_x (c(x, w) - f(x))$ 及其转置 $c'$-共轭。两者构成反序的 Galois 对应，并满足 Fenchel–Young 不等式。

#theorem[偶凸 Fenchel–Moreau 定理][设 $f : E -> overline(bb(R))$ 处处不等于 $-infinity$。则 $f$ 偶凸当且仅当 $(f^c)^(c') = f$；对偶地，每个 $c'$-初等函数的逐点上确界 $g$ 都满足 $(g^(c'))^c = g$。]

#proof[只需证明分离引理：偶凸函数在任一点下方可由一个 $c$-初等函数严格逼近，于是双共轭在每点都达到原值。]

经典的 Fenchel 共轭无法区分开半直线与闭半直线的示性函数，而广义共轭在边界对偶点处取值不同，从而能分辨二者。
