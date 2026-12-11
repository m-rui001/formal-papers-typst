== 集合分离、斜 Bollobás 系与加权交

设 $U$ 为键的全集，$beta$ 为有限非空的值域。有限函数族 $cal(H) subset.eq U -> beta$ 称为 $2$-通用散列族，若对任意不同的 $x, y in U$，满足 $h(x) = h(y)$ 的 $h in cal(H)$ 至多有 $|cal(H)| / |beta|$ 个；等价地，在 $cal(H)$ 中均匀选取 $h$ 时，任一对不同键的碰撞概率不超过 $1 / |beta|$。这一性质在键集与值域分别沿双射共轭时保持。若 $|U| >= 2$ 且 $|beta| >= 2$，则单个常值函数不能构成通用散列族。

#theorem[Carter--Wegman 线性散列族][设 $K$ 为有限域，$n, k$ 为正整数。由全体 $k times n$ 矩阵 $M$ 给出的线性映射 $x arrow.r M x$ 所组成的族 $cal(H)_(n, k)$ 是 $2$-通用散列族；对不同的 $x, y in K^n$，恰有 $|K|^(k (n - 1))$ 个映射使 $x$ 与 $y$ 碰撞，碰撞概率恰为 $1 / |K|^k$。]

#proof[条件 $M x = M y$ 等价于 $M(x - y) = 0$，即 $M$ 的核含有给定的非零向量，这样的矩阵共有 $|K|^(k (n - 1))$ 个；而不同的矩阵给出不同的映射，故 $cal(H)_(n, k)$ 的基数为 $|K|^(k n)$。取 $K$ 为二元域即得布尔向量之间的通用散列族，因而当 $k < n$ 时存在把 $K^n$ 压缩进严格更小的 $K^k$ 的通用散列族。]

设 $E$ 为有限地集。算子 $phi$ 把 $E$ 的子集映为 $E$ 的子集并满足 $X subset.eq phi X$，若还有 $X subset.eq Y subset.eq phi X$ 时 $phi X = phi Y$，则称 $(E, phi)$ 为违背子空间。其补算子 $nu X = E without phi X$ 满足 $X inter nu X = emptyset$，且由 $X subset.eq Y$ 与 $Y inter nu X = emptyset$ 可推出 $nu X = nu Y$；反之亦然。违背算子幂等，在 $phi X = phi Y$ 时有 $phi(X union Y) = phi X$，在 $X subset.eq Y subset.eq Z$ 且 $phi X = phi Z$ 时有 $phi Y = phi X$；闭包算子都是违背算子。

#proposition[补对偶][令 $c(X) = E without phi(E without X)$。则 $(E, phi)$ 为违背子空间当且仅当 $c$ 满足 $c X subset.eq X$ 且 $c X subset.eq Y subset.eq X$ 时 $c X = c Y$。此外，$A$ 与 $X$ 在 $phi$ 下同跨度当且仅当 $E without A$ 与 $E without X$ 在 $c$ 下同跨度，取补给出两个跨度等价类之间的双射。]

#proof[两组公理在取补下逐条互相转化；同跨度的等式 $phi A = phi X$ 与 $c(E without A) = c(E without X)$ 只是同一等式的两种写法。]

#definition[斜 Bollobás 系][设 $iota$ 为预序指标集。有限子集对族 $(A_i, B_i)_(i in iota)$ 称为有序斜 Bollobás 系，若对每个 $i$ 有 $A_i inter B_i = emptyset$，而当 $i < j$ 时 $A_i inter B_j != emptyset$。把有限集换成向量空间的子空间、把不交换成交为零子空间，即得子空间版本。]

对称情形要求对一切 $i != j$ 都有 $A_i inter B_j != emptyset$，即 Bollobás 系；在线性序指标上，有序斜系自动是斜交叉不交族。有序斜系在严格保序的指标映射下拉回、同时交换 $A$ 与 $B$ 并沿严格反序映射拉回、沿单射前推以及保持对角不交的扩大之下都保持不变。以有限集 $S$ 为支集的坐标子空间把集合论的两类系分别翻译成子空间的两类系。

#theorem[斜 Bollobás 定理][设 $a, b$ 为非负整数，指标集为 $lr({1, dots, m})$。若 $(A_i, B_i)$ 是有序斜 Bollobás 系且 $|A_i| <= a$、$|B_i| <= b$，则 $m <= binom(a + b, a)$。对任意域上的斜 Bollobás 子空间系，同样维数界给出同一上界；对称的 Bollobás 子空间系亦然，此时指标集自动有限。若地集被不交的块 $X_1, dots, X_r$ 覆盖，且 $|A_i inter X_k| <= a_k$、$|B_i inter X_k| <= b_k$，则 $m <= product_(k = 1)^r binom(a_k + b_k, a_k)$。]

#proof[取各 $A_i$、$B_i$ 的基的外积 $u_i$、$v_i$，则 $u_i v_i != 0$ 而 $i < j$ 时 $u_i v_j = 0$；上三角配对判据断言这样的 $u_i$ 线性无关，于是 $m$ 不超过承载它们的线性空间——某个外幂空间，或分块情形下各块外幂的张量积——的维数。在四元集上取全部六对互补的二元子集，或在四维空间中取相应的坐标平面，等号成立。]

把每一对换成 $d$ 个两两独立的子空间，并要求 $i < j$ 时存在 $p < q$ 使 $A_(i p) inter A_(j q) != 0$，即得斜 Bollobás 元组系；其个数不超过 $frac((a_1 + dots + a_d)!, a_1! dots a_d!)$，也不超过 $d^(op("dim") V)$，两个界在坐标直线上都有取等号的例子。弱元组系只要求存在 $p != q$ 使相应交非零。

下面转向加权交。对 $t + 2 r <= n$，令 $cal(F)_(t, r)$ 为满足 $|A inter lr([t + 2 r])| >= t + r$ 的子集 $A subset.eq lr([n])$ 所成的族，它是 $t$-交族。其 $p$-偏乘积测度为
$ mu_p(t, r) = sum_(k = t + r)^(t + 2 r) binom(t + 2 r, k) p^k (1 - p)^(t + 2 r - k) $，
与 $n$ 无关。记 $M_n(t, p) = max_(0 <= r <= floor((n - t) / 2)) mu_p(t, r)$，$n < t$ 时取 $0$。

#theorem[加权完全交定理][对任意 $p in [0, 1]$ 和有限地集上的任意 $t$-交族 $cal(F)$，有 $mu_p(cal(F)) <= M_n(t, p)$。当 $1 <= t <= n$ 且 $p >= 1 / 2$ 时，$M_n(t, p) = mu_p(t, floor((n - t) / 2))$；当 $p = 1 / s$、$s >= 3$ 时，只要 $n$ 足够大，最优指标为 $max(0, ceil((t - s + 1) / (s - 2)))$，此后 $M_n(t, 1 / s)$ 不再随 $n$ 变化。]

在四元集上，$cal(F)_(2, 1)$ 是 $2$-交族而非 $3$-交族，并在 $p = 1 / 2$ 时取到 $M_4(2, 1 / 2) = 5 / 16$。

最后考虑集合分离。子集对 $(A, B)$ 称为 $V$ 的集合分离，若 $A union B = V$，其阶为 $|A inter B|$。若 $(C, D)$ 也是分离，则上角 $(A union C, B inter D)$ 仍是分离，且有限分隔子满足次模不等式
$ |A inter B| + |C inter D| >= |(A union C) inter (B inter D)| + |A inter B inter C inter D| $。
在交换两方、取上角与下角之下封闭的分离族称为分离宇宙；有限地集上，族中每个元素都位于某个极大元之下，无穷地集上则不然。

#theorem[轮廓的交叉计数][设 $cal(U)$ 为分离宇宙，$P$ 为其中由阶小于 $k$ 的分离组成的 $k$-轮廓：它对每个阶小于 $k$ 的分离恰好取一个定向，并在不与交换对重合时向下封闭。若 $(A, B)$ 与 $(C, D)$ 是 $P$ 的两个不同的极大元，则它们的分隔子落在右侧 $B, D$ 中的部分严格多于落在左侧 $A, C$ 中的部分。]

不含 $B subset.eq A$ 这类定向的轮廓称为正则轮廓；正则性等价于 $P$ 含有 $cal(U)$ 中所有阶小于 $k$ 的小分离。图与超图的 $k$-缠结都是其分离宇宙中的正则 $k$-轮廓，因而上述计数不等式可直接特化。一个两元集上的非正则 $2$-轮廓不能由任何非负整数顶点权决定，说明正则性不可省。有限图上的每个 $k$-缠结是否都能由某个顶点子集按多数表决决定，仍是一个未解决的问题；完全图的缠结总能这样决定。
