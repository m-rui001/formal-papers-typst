== 向量色数、锥对偶与平移结合方案

设 $G$ 为顶点集 $V$ 有限的简单图。向量着色把每个顶点送到实内积空间中的单位向量，并要求相邻顶点的向量张开得足够大。

#definition[向量着色与向量色数][设 $E$ 为实内积空间，$kappa >= 2$。图 $G$ 的向量 $kappa$-着色是映射 $x : V -> E$，使 $norm(x(v)) = 1$ 对所有 $v in V$ 成立，且对任意相邻顶点 $u, v$ 有 $lr(chevron.l x(u), x(v) chevron.r) <= -1 / (kappa - 1)$。若要求相邻顶点处恒取等号，则称严格向量 $kappa$-着色。$G$ 的向量色数 $chi_"vec"(G)$ 是存在向量 $kappa$-着色的 $kappa >= 2$ 的下确界；把着色换成严格向量着色即得严格向量色数 $chi_"svec"(G)$。]

定义虽允许任意内积空间，但内积结构完全由 Gram 矩阵决定：任何有限向量族都可在 $bb(R)^(abs(V))$ 中实现为具有相同两两内积的向量族，故两种色数只需在维数不超过 $abs(V)$ 的欧氏空间中考虑。由此 $2 <= chi_"vec"(G) <= chi_"svec"(G)$，并且由紧性，$chi_"vec"(G)$ 被 $bb(R)^(abs(V))$ 中某个单位向量着色达到。

#theorem[Karger–Motwani–Sudan 对偶][设 $G$ 为非空有限简单图，$overline(G)$ 为其补图。则
$ chi_"svec"(G) = op("max")(2, theta(overline(G))), quad chi_"vec"(G) = op("max")(2, theta'(overline(G))), $
其中 $theta$ 与 $theta'$ 分别为 Lovász 函数与 Schrijver 函数。]

#proof[向量着色等价于一个半正定规划的可行性，锥对偶把严格向量着色的最优值与补图的 Lovász 函数配成一对；Schrijver 函数是附加非负约束的相应变形，同一论证给出第二个等式。]

若 $G$ 至少含一条边，则上式中的 $op("max")$ 可以略去，得到 $chi_"svec"(G) = theta(overline(G))$ 与 $chi_"vec"(G) = theta'(overline(G))$，特别地 $chi_"vec"(G) <= theta(overline(G))$；达到这些值的着色同样可在 $bb(R)^(abs(V))$ 中取到。对补图应用同一结论，即得 $chi_"svec"(overline(G)) = op("max")(2, theta(G))$。

平移结合方案由有限加法阿贝尔群 $G$ 上的类映射给出。设 $c : G -> I$ 为满射，满足 $c(g) = i_0$ 当且仅当 $g = 0$，且 $c(-g) = c(g)$；又设 $psi : G times G -> bb(C)$ 为对称的可加双特征。有限群上的可加双特征自动取单位根值，因而满足 $overline(psi(a, b)) = psi(-a, b)$。

#theorem[平移结合方案的构造][在上述条件下，由 $c$ 的纤维定义的关系 $R_i = lr(\{ (x, y) in G times G | c(x - y) = i \})$ 构成 $G$ 上的结合方案。若双特征非退化且其特征标恰好按类划分，则所得方案形式自对偶。以保持类的自同构群代替双特征，也可得到同样的构造。]

方案的结构参数在很大程度上由特征矩阵决定：若两个结合方案的关系指标集相同且交数相同，则其价数、点数、交叉矩阵与交换性均相同；若第一特征矩阵相同，则价数、点数、重数、第二特征矩阵与交叉矩阵也逐一相同。特别地，交数相同时，本原幂等元基的存在性与形式自对偶性都从一个方案传递到另一个。

高斯 $q$-二项式系数 $binom(n, k)_b$ 满足吸收恒等式 $(b^r - 1) binom(m, r)_b = (b^m - 1) binom(m - 1, r - 1)_b$、三项恒等式 $binom(n - j, k - j)_b binom(n, j)_b = binom(n, k)_b binom(k, j)_b$ 及其对称变体，以及高斯的乘积展开
$ product_(i=0)^(r-1) (c - b^i) = sum_(j=0)^r (-1)^(r-j) b^(binom(r-j, 2)) binom(r, j)_b c^j. $
取 $c = 1$ 并反转求和指标得到两个交错和恒等式，它们合起来给出高斯 $q$-二项式反演。在实数上，当 $b >= 0$ 时 $binom(n, k)_b >= 0$，而 $k <= n$ 时严格为正。

#definition[Delsarte–Goethals 矩阵][设 $R$ 为交换环。对 $n, k, r in bb(N)$ 令
$ P^(n)_(k, r)(b, c) = sum_(j=0)^r (-1)^(r-j) b^(binom(r-j, 2)) binom(n-j, r-j)_b binom(n-k, j)_b c^j. $
则 $P^(n)_(k, 0) = 1$，$P^(n)_(0, r) = binom(n, r)_b product_(i=0)^(r-1) (c - b^i)$，并且环同态保持这些元素。]

这一矩阵的 $q$-二项式加权列和恒等式给出形式自对偶方案上的加权 MacWilliams 恒等式：对任意 $s <= n$ 与 $Y subset.eq X$，$a(Y) Q$ 的各分量按 $binom(n - l, s)_b$ 加权后的实部之和，等于内分布在 $P^(n)$ 相应列下的线性组合。

#theorem[Delsarte–Goethals Singleton 界][设形式自对偶的结合方案以 $P^(n)(b, c)$ 为第一特征矩阵，其中 $b >= 0$，$c > 0$。若 $Y subset.eq X$ 的最小距离为 $d$（$1 <= d <= n$），则 $abs(Y) <= c^(n - d + 1)$。若等号成立，则对 $1 <= l <= n - d + 1$ 有 $(a(Y) Q)_l = 0$，并且对每个 $i <= n - d$，$a_(n-i)(Y)$ 由一个交错 $q$-二项式和显式给出。]

#proof[在加权 MacWilliams 恒等式中取 $s = n - d + 1$，最小距离使权小于 $d$ 的内分布分量消失，再利用 $q$-二项式系数的非负性舍去多余项即得上界；等号迫使相应各项为零，最后作 $q$-二项式反演得到内分布。]
