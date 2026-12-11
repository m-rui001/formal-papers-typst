== 实八元数的自同构、指数映射与切片正则函数

设 $bb(O)$ 为四元数代数经 Cayley–Dickson 倍增得到的实八元数代数，它是含单位元的八维实非结合除代数，范数满足 $norm(x y) = norm(x) norm(y)$。其虚部 $op("Im") bb(O)$ 是与 $1$ 正交的七维实子空间，自然同构于 $bb(R)^7$，内积记作 $chevron.l a, b chevron.r$。对虚部元素 $a, b$，由它们生成的虚部四元数子代数记作 $Q(a, b) = op("span")_(bb(R)) \{a, b, a times b\}$；结合子在 $op("span")_(bb(R)) \{1, a, b, a times b\}$ 上恒为零。

#definition[虚部上的叉积、结合子与自同构群][
虚部上带有七维叉积 $a times b$ 与结合子 $[a, b, c] = (a b) c - a (b c)$，二者均落在虚部中。实代数自同构群记作 $G_2 = op("Aut")_(bb(R))(bb(O))$；每个自同构自动保持范数，因而其限制是虚部上的线性等距。
]

固定 $a, b$，把 $x$ 送到 $[a, b, x]$ 的算子是虚部上的连续线性自同态，其平方为到 $Q(a, b)$ 的正交投影的非正实数倍；在 $Q(a, b)$ 的正交补上有 $norm([a, b, x]) = 2 norm(a times b) norm(x)$。

#proposition[结合子范数恒等式][
对任意虚部元素 $a, b, c$，有 $norm([a, b, c]) = 2 norm(a times b) op("dist")(c, Q(a, b))$。若记 $I_4(a, b, c) = chevron.l a times b, c chevron.r$、$I_5(a, b, c) = norm([a, b, c])$，并以 $Delta_3(a, b, c)$ 记三元组的 Gram 行列式，则 $I_4(a, b, c)^2 + frac(1, 4) I_5(a, b, c)^2 = Delta_3(a, b, c)$，特别地 $Delta_3 >= 0$。当 $a times b != 0$ 时，$[a, b, c] = 0$ 当且仅当 $c in Q(a, b)$。
]

据此定义扭转角：当 $Delta_3(a, b, c) > 0$ 时令 $psi(a, b, c) = op("arccos")(I_4(a, b, c) / sqrt(Delta_3(a, b, c))) in [0, pi]$，否则令 $psi(a, b, c) = 0$。于是恒有 $I_4 = sqrt(Delta_3) cos psi$；在 $Delta_3 > 0$ 时，$psi in \{0, pi\}$ 刻画结合子为零，$psi = pi / 2$ 刻画 $I_4 = 0$。

#theorem[$G_2$ 的传递性与完备性][
$G_2$ 在 Cayley 三元组上传递：若标准正交的虚部三元组 $(u, v, ell)$ 与 $(u', v', ell')$ 分别满足 $ell perp u times v$ 与 $ell' perp u' times v'$，则存在自同构把前者送到后者。若两个虚部三元组的 Gram 矩阵与扭转角相同，则同样存在这样的自同构；特别地，在 $(S^6)^3$ 上只需三个内积与扭转角相同。此外，由 $chevron.l b, c chevron.r$、$chevron.l a, c chevron.r$、$chevron.l a, b chevron.r$、$I_4$、$I_5$ 构成的不变量映射在非结合三元组处 Fréchet 可微，其微分限制到 $(S^6)^3$ 的切空间上秩为 $4$。
]
#proof[倍增公式给出把标准基送到任一 Cayley 三元组的显式自同构；对一般三元组先作 Gram–Schmidt 正交化，再用结合子范数恒等式比较扭转角，即可化归为正交情形。秩的计算只需在一条 $G_2$ 轨道上取代表点直接求导。]

同一构造还表明：若两对虚部元素范数分别相等且内积相等，则存在自同构把一对送到另一对，因而 $G_2$ 在虚部球面上传递。扭转角被每个自同构保持。标准三元组 $(bb(i), bb(j), ell)$ 满足 $I_4 = 0$、$I_5 = 2$、$Delta_3 = 1$、$psi = pi / 2$，而四元数三元组 $(bb(i), bb(j), bb(i) times bb(j))$ 满足 $I_4 = 1$、$I_5 = 0$、$psi = 0$。

#theorem[八元数的指数映射][
以左迭代幂 $x^0 = 1$、$x^(n+1) = x^n x$ 定义 $exp(x) = sum_(n=0)^infinity frac(1, n!) x^n$。若 $x = s dot 1 + v$，其中 $s in bb(R)$ 而 $v$ 为虚部元素，则 $exp(x) = e^s (cos norm(v) dot 1 + frac(sin norm(v), norm(v)) v)$，特别地 $norm(exp(x)) = e^s$。
]

把 $x$ 嵌入由虚单位 $U$ 确定的复切片 $iota_U (z) = op("Re")(z) dot 1 + op("Im")(z) dot U$，即可由复指数的经典公式推出上式，并得到切片等变性 $exp(iota_U (z)) = iota_U (exp_(bb(C)) (z))$。不动点 $exp(s dot 1 + v) = s dot 1 + v$ 当且仅当 $v != 0$ 且复数 $s + i norm(v)$ 为复指数的不动点。

记 $bb(S)_bb(O) = lr(\{ U in op("Im") bb(O) | norm(U) = 1 \})$ 为虚单位球面，此时切片嵌入是实线性等距。对 $p in bb(O)$，过 $p$ 的轴向球面为 $[p] = lr(\{ q in bb(O) | op("Re")(q) = op("Re")(p), norm(q) = norm(p) \})$；若 $p in U$ 总蕴含 $[p] subset U$，则称 $U$ 轴对称。共轭不变开集 $D subset bb(C)$ 的圆化为 $Omega_D = lr(\{ iota_U (z) | U in bb(S)_bb(O), z in D \})$。满足 $F_1 (bar(z)) = F_1 (z)$ 与 $F_2 (bar(z)) = - F_2 (z)$ 的映射对称为茎对，它诱导左切片函数 $cal(I)(F_1, F_2)(x) = F_1 (z_x) + I_x F_2 (z_x)$；若 $F_1, F_2$ 实 Fréchet 可微并满足相应的 Cauchy–Riemann 条件，则称全纯茎对。称 $f$ 沿虚单位 $I$ 在 $z$ 处有左切片导数 $b$，若 $f(iota_I (w))$ 在 $z$ 处实 Fréchet 可微且导数把 $h$ 送到 $iota_I (h) b$；若对每个虚单位 $I$ 及 $z in iota_I^(-1)(U)$ 这样的 $b$ 都存在，则称 $f$ 在 $U$ 上左切片正则。

#theorem[表示公式、刚性原理与系数估计][
设 $U$ 为轴对称切片域。在 $U$ 上，左切片正则等价于由某个全纯茎对诱导；此时成立表示公式，即函数在任一点的值由它在过该点的切片上的取值线性表示。沿标准虚单位 $bb(i)$ 的切片导数处处存在，当且仅当 $f$ 在该切片上的四个坐标投影全纯。全 $bb(O)$ 上有界的左切片正则函数必为常数；若两个左切片正则函数在 $U$ 的实轴部分上相等，则它们在 $U$ 上相等。在单位球 $bb(B) = lr(\{ x in bb(O) | norm(x) < 1 \})$ 上，$f$ 等于收敛的右系数幂级数 $sum_(k=0)^infinity x^k a_k$，系数由 $f$ 唯一确定；若在 $bb(B)$ 上 $norm(f(x)) <= 1$，则对 $k >= 1$ 有 $norm(a_k) <= 1 - norm(a_0)^2$，并且对 $norm(x) <= frac(1, 3)$ 有 $sum_(k=0)^infinity norm(x^k a_k) <= 1$，半径 $frac(1, 3)$ 是最佳的。
]

证明思路是把函数限制到复切片上，利用坐标投影与分裂引理化归为全纯函数，再由经典的复分析结论逐条推出；系数估计与最佳性则由切片 Möbius 极值族给出，其半空间变体同样成立。作为对照，八元数共轭在任何非空子集上都不是左切片正则的。
