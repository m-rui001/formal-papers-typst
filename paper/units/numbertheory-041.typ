== 丢番图逼近：同时逼近、主弧与 p 进线性形式

对实数 $x$，记 $norm(x)_bb(Z) = op("min")_(k in bb(Z)) abs(x - k)$ 为它到最近整数的距离。以下设 $I$ 为有限指标集。

#definition[同时逼近分母][设 $(alpha_i)_(i in I)$ 为一族实数，$(N_i)_(i in I)$ 为一族正整数。若存在正整数 $q$ 与整数族 $(l_i)_(i in I)$，使 $abs(q alpha_i - l_i) < 1/N_i$ 对每个 $i in I$ 成立，则称 $q$ 为 $alpha$ 关于 $N$ 的同时逼近分母。]

#theorem[同时 Dirichlet 逼近定理][对任意有限实数族 $(alpha_i)_(i in I)$ 与任意正整数 $N$，存在同时逼近分母 $q$，使 $1 <= q <= N^abs(I)$ 且 $abs(q alpha_i - l_i) < 1/N$。若各坐标分别给定 $N_i >= 1$，则可取 $q <= product_(i in I) N_i$ 并使 $abs(q alpha_i - l_i) < 1/N_i$；对有限集合族 $S_i subset.eq bb(R)$ 与正整数 $m_i$，同一 $q$ 可同时逼近每个 $S_i$ 中的全部元素，此时 $q <= product_i m_i^abs(S_i)$。]

#proof[把 $k alpha$（$0 <= k <= M$，$M = N^abs(I)$）的小数部分放入单位超立方体中 $M$ 个边长 $1/N$ 的半开小立方体，由鸽笼原理取两点之差；各坐标分别剖分、并对集合中元素作差，即得其余变体。]

圆法中的主弧估计依赖同一条鸽笼原理的加强形式。

#lemma[Vinogradov 自举引理][设 $alpha in bb(R)$，$delta_1, delta_2 > 0$，$L >= 1$。若 $lr(\{1, dots, L\})$ 中至少有 $delta_2 L$ 个整数 $n$ 满足 $norm(alpha n)_bb(Z) <= delta_1$，则存在 $1 <= q <= L$ 与整数 $k$，使 $abs(q alpha - k)$ 由 $delta_1$ 与 $delta_2$ 显式控制。]

#proof[在稠密子集上考察 $norm(alpha n)_bb(Z)$ 的取值，由鸽笼原理取两个充分接近的 $n$ 作差，再对所得的小分母重复这一过程，使满足条件的 $n$ 的密度逐步放大。]

特别地，对 $q >= 1$ 与 $epsilon >= 0$，集合 $lr(\{ theta in lr([0, 1]) | norm(q theta)_bb(Z) <= epsilon \})$ 的 Lebesgue 测度不超过 $2 epsilon$；对 $1 <= q <= Q$ 取并，测度不超过 $2 epsilon Q$。这两条估计在有理数表述与实数表述下各有对应版本。

几何一侧的工具是带权格。给定正权 $h = (h_j)$，加权嵌入 $x |-> (h_j x_j)_j$ 把 $bb(Z)^n$ 的子格 $Lambda$ 送入 $bb(R)^n$，其生成的实线性子空间与余体积分别记为 $op("span")(Lambda)$ 与 $op("covol")(Lambda)$；单位球的体积为 $omega_k = pi^(k/2) / Gamma(k/2 + 1)$。

#theorem[Minkowski 第一定理][设 $L subset.eq bb(R)^m$ 为满秩整格。则 $L$ 中存在非零本原向量 $v$，使 $norm(v) <= sqrt(m) op("covol")(L)^(1/m)$。]

#proof[对 $L$ 的基本平行多面体与中心对称凸体应用 Minkowski 定理，再除去所得向量的坐标公因子以保证本原性。]

Minkowski 第二定理给出短基，Korkine–Zolotarev 投影基则把饱和子格 $Lambda_1 <= Lambda_0$ 的余体积比控制为中间子格余体积的下界。加权 $ell_infinity$ 盒的单位立方切片体积 $V_Lambda$ 满足 Vaaler 下界 $2^r <= V_Lambda$，其中 $r$ 为 $Lambda$ 的秩；Prékopa–Leindler 不等式给出中心切片最大的比值界，球内格点数的上下界与 $t$ 重 Minkowski 和集的包含关系把这些体积估计转为计数估计。

p 进一侧的目标是乘性形式 $product_j alpha_j^(b_j) - 1$ 的赋值上界。设 $v$ 为数域 $K$ 的整数环 $cal(O)_K$ 的高度一素理想，$op("ord")_v$ 为相应的加法赋值。

#theorem[Yu 的 p 进线性形式界][设 $K$ 为次数 $d = [K : bb(Q)]$ 的数域，$v$ 位于有理素数 $p$ 之上，分歧指数为 $e$，剩余次数为 $f$。设 $alpha_1, dots, alpha_n in K^times$，$alpha_j != 1$，$b in bb(Z)^n without lr(\{0\})$，且 $product_(j=1)^n alpha_j^(b_j) != 1$。则
$ op("ord")_v(product_(j=1)^n alpha_j^(b_j) - 1) < C_"Yu"(n, d, e, f, p) log B(b) product_(j=1)^n h'_v(alpha_j), $
其中 $B(b) = op("max")(op("max")_j abs(b_j), 3)$，$h'_v(alpha) = op("max")(h(alpha), f log p / d, 1/d)$，而
$ C_"Yu"(n, d, e, f, p) = 16 (20 (n+1) d)^(2n+4) e p^f log(2 (n+1) d). $]

#proof[用 Siegel 引理在多重指标上构造整系数辅助函数，其单项式由 Feldman 多项式给出；在 $v$ 进完备化上展开指数级数并反复应用 Schwarz 引理作外推。若赋值过大，则辅助函数沿 $cal(G)_a times cal(G)_m^r$ 上的交换导子在多个平移点处高阶消失，由分次环上的重数估计与素理想平移的互异性得到矛盾。]

加法赋值与完备化上的赋值、$v$ 进指数与对数级数的收敛圆盘、形式幂级数的 Taylor 平移与零点 Schwarz 引理、以及对四种数值障碍情形的逐一排除，都是这一论证的组成部分；$e >= (p - 1) op("ord")_v$ 的情形与秩一最优子格情形由初等估计单独处理。

#corollary[Coates–Győry 的有效界][设 $S$ 为有限有理素数集，$s = abs(S)$，$P$ 为 $S$ 中最大的素数，$H = op("max")(log P, 1)$。存在显式常数 $C_0(S) >= 4$ 与
$ Z_"max"(S) = op("exp")(op("max")(4, 3 s log P, 4 C_0(S)^2 / log 2)), $
使得：若正整数 $a, b, c >= 1$ 满足 $a + b = c$、$op("gcd")(a, b, c) = 1$ 且 $a b c$ 的素因子全在 $S$ 中，则 $op("max")(a, b, c) <= Z_"max"(S)$；对 $S$-单位方程 $u + v = 1$ 的有理数解，有 $op("max")(h(u), h(v)) <= log Z_"max"(S)$。]

#proof[把 $a + b = c$ 化为 $S$-单位方程，对 $S$ 中每个素数应用 Yu 的界，再与阿基米德高度合并；常数 $C_0(S)$ 由 $H$、$s$、$P$ 与结构常数显式给出。]

另一方向上，Heath-Brown 关于实二次无理数的光滑有理逼近定理断言：对任意实二次无理数 $alpha$ 与任意 $epsilon > 0$，存在常数 $c, C > 0$，使对每个 $Q >= 1$ 存在分母为 $Q^epsilon$-光滑的有理数 $a/q$，其分母大小与逼近误差均由 $c$、$C$ 与 $Q$ 显式控制。取 $alpha = sqrt(2)$ 的具体实例说明该结论非空。
