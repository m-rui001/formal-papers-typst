== 扫掠空间、相互作用势与预星形函数

设 $X$ 为拓扑空间，$W$ 为 $X$ 上取值于 $[0, infinity]$ 的下半连续函数构成的凸锥。函数 $f$ 的下半连续正则化 $hat(f)(x) = lim inf_(z -> x) f(z)$ 不超过 $f$、下半连续，并保持下半连续函数及其逐点最小值。相对于 $W$，$f$ 在 $A subset X$ 上的约化为
$ R_f^A(x) = inf \{ v(x) | v in W, v "在" A "上不小于" f \} $，
其下半连续正则化 $hat(R)_f^A$ 称为 $f$ 在 $A$ 上的扫掠。对 $u in W$ 有 $R_u^A <= u$，且在 $A$ 上取等号。

#definition[扫掠空间][设 $X$ 为拓扑空间，$W$ 为 $X$ 上非负扩充实值下半连续函数的凸锥。若 $W$ 满足扫掠公理，特别是对任意 $u in W$ 与 $A subset X$ 均有 $hat(R)_u^A in W$，并满足相应的分离与连续性条件，则称 $(X, W)$ 为扫掠空间。]

在扫掠空间中，$W$ 对单调有向族的上确界和逐点最小值封闭，约化次可加并对非负数乘齐次。$W$ 中处处有限且连续的势在无穷远处被某个处处严格正的连续势控制；这类势对加法、数乘与逐点最小值封闭，并且在 $A$ 上有限的锥元素上约化精确可加。

#theorem[扫掠测度][设 $(X, W)$ 为局部紧 Hausdorff 扫掠空间。对任意 $A subset X$ 与 $x in X$，存在正则 Borel 测度 $mu_x^A$，使得对每个连续实值势 $p$ 有 $ integral p dif mu_x^A = R_p^A(x) $，且这样的正则 Borel 测度唯一。此外，对 $u in W$ 有 $ integral u dif mu_x^A <= R_u^A(x) $，对开集 $V$ 有 $mu_x^(V^c)(V) = 0$。]

#proof[在每个紧集上连续实值势之差在连续函数中稠密，故相应泛函可延拓到连续函数空间，再由 Riesz 表示定理得到测度；唯一性由稠密性推出。]

借助扫掠测度，函数 $h$ 称为在开集 $U$ 上调和，如果它在 $U$ 上连续、有限，且对每个满足 $overline(V) subset U$ 的相对紧开集 $V$ 及 $x in V$ 有 $h(x) = integral h dif mu_x^(V^c)$；把等号换成不等号即得次调和。两类函数对加法与非负数乘封闭，可测调和函数之差的绝对值次调和。控制原理断言：若 $L$ 紧，$u in W$，$f$ 在 $L^c$ 上连续、次调和，在 $L$ 上不超过 $u$ 且在无穷远处消失，则 $f <= u$ 处处成立；核势在电荷支集之外调和，加权势核算子是紧算子。

对 $bb(R)^d$ 中的有限点集 $X$ 与径向函数 $V$，成对簇能量为
$ E_V(X) = frac(1, 2) sum_(x in X) sum_(y in X without \{x\}) V(norm(x - y)) $。
它按点集的不交分解拆成簇内能量与簇间相互作用，并在等距变换下不变。平衡归一化的 Lennard–Jones 势 $V_"LJ"(r) = r^(-12) - 2 r^(-6)$、Morse 势 $V_a(r) = e^(-2 a (r - 1)) - 2 e^(-a (r - 1))$ 与 Mie 势 $V_(p, q)(r) = frac(q, p - q) r^(-p) - frac(p, p - q) r^(-q)$ 都以 $-1$ 为下界，并在短距离处具有排斥核。若存在 $B >= 0$ 使 $-B abs(X) <= E_V(X)$ 对一切有限点集成立，则称 $V$ 是 Ruelle 稳定的。

#theorem[Fisher–Ruelle 稳定性与基态极限][设 $V$ 在 $(0, r_0]$ 上有排斥核 $c_1 r^(-p)$，有整体下界 $-M_0$，且在远处满足 $V(r) >= -c_2 r^(-q)$，其中 $0 < q < p$ 且 $d < q$，则 $V$ 在 $bb(R)^d$ 上 Ruelle 稳定。特别地，$0 < q < p$ 且 $d < q$ 时单位归一化的 Mie 势稳定，Lennard–Jones 势在 $d <= 5$ 时稳定。]

#proof[把空间分成边长适当的立方格，格内能量由整体下界控制，格间能量按 $r^(-q)$ 的可积性求和。]

记 $N$ 粒子基态能量为 $E^*(N) = inf \{ E_V(X) | abs(X) = N \}$。对在某个截断半径之外非正的稳定势，基态能量次可加，于是 Fekete 引理给出极限 $lim_(N -> infinity) frac(-E^*(N), N) = sup_(N >= 1) frac(-E^*(N), N)$。负的常数势与软核 Morse 势在正维数下都不稳定。

对有限个点源 $S_i$（位于实内积空间 $E$ 中）与实权 $w_i$，平方反比点源势
$ U(x) = sum_i frac(w_i, norm(x - S_i)^2) $
在源点之外光滑。

#theorem[点源势的调和性与极值原理][若 $op("dim") E = 4$，则 $U$ 在源点之外调和；若 $op("dim") E <= 4$ 且所有权非负，则 $U$ 在与源点不相交的集合上次调和；若 $op("dim") E >= 4$ 且所有权严格为正，则 $U$ 在源点之外没有局部极小点。]

#proof[逐项计算得 $Delta norm(x - S_i)^(-2) = (8 - 2 op("dim") E) norm(x - S_i)^(-4)$，再求和；极值结论由 $U$ 在任何非空开集上非常值以及次调和与超调和函数的极值原理得到。]

在 $bb(R)^3$ 中，牛顿球势可精确求出：
$ integral_(B_R(0)) frac(dif x, norm(x - y)) = cases(2 pi (R^2 - frac(1, 3) norm(y)^2) & "若" norm(y) <= R, frac(4 pi R^3, 3 norm(y)) & "若" norm(y) > R) $，
由此得到球壳控制 $ integral_(B_(2 R)(0) without B_R(0)) frac(dif x, norm(x - y)) <= 6 pi R^2 $。对径向相干态窗 $g_ell$，卷积势 $integral frac(g_ell(x)^2, norm(x - y)) dif x$ 在 $norm(y) >= ell$ 时等于 $1 / norm(y)$，一般情形不超过它；库仑能在与概率密度的卷积下单调。

电阻形式从离散 Laplace 矩阵出发：非对角元非负、核恰为常数向量的对称矩阵 $D$ 给出零层能量 $E_0[u] = frac(1, 2) sum_(p, q) D_(p q) (u(p) - u(q))^2$。配合压缩映射族与重整化权，逐层极小化给出调和结构，其极限满足自相似恒等式并给出 Kigami 意义下的电阻形式。谱指数是方程 $sum_i (sqrt(r_i mu_i))^(d_S) = 1$ 的唯一正根，区间 $[0, 1]$ 上的 $H^1$ 配以能量 $cal(E)(u, v) = integral_0^1 u'(t) v'(t) dif t$ 在二进迭代函数系与权 $r = (1 / 2, 1 / 2)$ 下给出谱指数为 $1$ 的强回归自相似电阻形式。

#definition[星形函数与预星形函数][设 $f$ 在单位圆盘上全纯且 $f(0) = 0$、$f'(0) = 1$。若对圆盘内所有 $z$ 有 $alpha < op("Re")(1 + z f''(z) / f'(z))$，则称 $f$ 为 $alpha$ 阶星形函数，记作 $f in cal(S)_alpha$。记 Hadamard 系数乘积为 $dot.o$，若 $Delta^(2(1 - alpha)) f in cal(S)_alpha$，其中 $Delta^a f = (z (1 - z)^(-a)) dot.o f$，则称 $f$ 为 $alpha$ 阶预星形的，记作 $f in cal(R)_alpha$。]

在裂缝平面 $Lambda = bb(C) without [1, infinity)$ 上，若对所有 $t in [0, 1]$ 与满足 $norm(gamma + t) <= 1$ 的 $gamma != 0$，函数 $z |-> gamma^(-1) f(frac(gamma z, 1 - t z))$ 都是 $alpha$ 阶预星形的，则称 $f$ 泛预星形。同一平面上的 Stieltjes 类 $cal(T)$ 由 $g(z) = integral_0^1 frac(dif rho(t), 1 - z t)$ 给出，其中 $rho$ 为 $[0, 1]$ 上的概率测度；它恰好由在 $Lambda$ 上全纯、$g(0) = 1$ 且 Taylor 系数完全单调的函数组成，其元素在单位圆盘上满足 $op("Re") g(z) > 1 / 2$。

#theorem[Ruscheweyh 卷积乘子定理][设 $f in cal(R)_alpha$，$g in cal(S)_alpha$，$h$ 在单位圆盘上全纯且实部为正。则 $(f dot.o g)(z) / z != 0$，且 $ 0 < op("Re") frac((f dot.o (g h))(z), (f dot.o g)(z)) $ 对圆盘内所有 $z$ 成立。]

#proof[对 $g$ 作 Herglotz 指数表示，用圆周上有限支撑的测度逼近，再由两极点合并引理与 Jack 引理逐次合并单极点核。]

作为推论，$cal(R)_alpha dot.o cal(S)_alpha subset cal(S)_alpha$，$cal(R)_alpha$ 对 Hadamard 积封闭，且当 $alpha <= alpha' < 1$ 时 $cal(R)_alpha subset cal(R)_(alpha')$。
