== Krawtchouk 多项式与标号树

设 $R$ 为交换环，取 $lambda, p, q in R$ 且 $p + q = 1$。取值于 $lr(\{0, lambda\})$、权重为 $p, q$ 的两点变量，其均值与方差为 $mu = lambda p$ 与 $sigma^2 = lambda^2 p q$，并满足二次恒等式 $(X - mu)^2 = lambda (q - p)(X - mu) + sigma^2$。

#definition[Krawtchouk 多项式][
对 $n, j, N in bb(N)$ 令
$ k_n(j, N) = lambda^n sum_(i=0)^n binom(N - j, n - i) binom(j, i) (-1)^i p^i q^(n - i) $。
当 $j <= N$ 时有生成函数展开
$ (1 + lambda q v)^(N - j)(1 - lambda p v)^j = sum_(n=0)^N v^n k_n(j, N) $。
]

比较生成函数即得两条 Pascal 型递推 $k_(n+1)(j, N+1) = k_(n+1)(j, N) + lambda q k_n(j, N)$、$k_(n+1)(j+1, N+1) = k_(n+1)(j, N) - lambda p k_n(j, N)$，以及鞅型递推 $k_n(j, N) = p k_n(j, N+1) + q k_n(j+1, N+1)$。齐次双变量恒等式、沿样本轨道的产品表示以及 $2 times 2$ 相邻子方阵上的无除法平方恒等式，都是同一生成函数的直接推论。

#theorem[正交性与矩阵反演][
设 $Phi^(N)_(i j) = k_i(j, N)$，$B = op("diag")(binom(N, i) p^(N - i) q^i)$，$Gamma = op("diag")(binom(N, i)(lambda^2 p q)^i)$，则 $Phi B Phi^T = Gamma$；等价地，在二项内积下 $chevron.l k_i, k_m chevron.r = delta_(i m) binom(N, i)(lambda^2 p q)^i$。再令 $P = op("diag")((lambda p)^(N - j))$、$P' = op("diag")((lambda p)^j)$，则 $Phi P Phi = lambda^N P'$。在域上且 $lambda, p != 0$ 时有 $Phi^(-1) = lambda^(-N) P Phi P'^(-1)$，在特征零的域上它与正交性给出的 $B Phi^T Gamma^(-1)$ 相等。
]

二进制情形 $lambda = 2$、$p = q = 1/2$ 给出编码理论中的 $K_j(i; n)$。它满足 MacWilliams 互反 $binom(n, i) K_j(i; n) = binom(n, j) K_i(j; n)$、三项递推 $(j+1) K_(j+1)(i; n) = (n - 2 i) K_j(i; n) - (n - j + 1) K_(j-1)(i; n)$ 与对合 $K^2 = 2^n I$；边界取值与两个反射对称性由生成函数直接读出。当 $2 j != n$ 且 $1 <= i <= n - 1$ 时有 Dumer–Kapralova 界 $abs(K_j(i; n)) <= abs(K_j(1; n))$，并由此得到整矩阵在特征不为 $2$ 的域上非奇异，以及删去首行或首列后的线性无关性。

现在转向标号树。设 $V$ 为有限顶点集，$n = abs(V)$。删去度为 $1$ 的顶点与反向的粘叶操作给出双射：$u_0$ 有唯一邻点 $w$ 的树，与 $V without lr(\{u_0\})$ 上的树一一对应；对其求和即得 Moon 公式。

#theorem[Moon 公式与 Cayley 公式][
设 $f : V -> bb(N)$ 且 $sum_(v in V) f(v) = n - 2$。则各顶点度为 $f(v) + 1$ 的标号树共有 $ (n - 2)! / product_(v in V) f(v)! $ 棵。特别地，$V$ 上标号树的总数为 $n^(n-2)$。
]

由计数与对称性还可得：含给定边 $lr(\{i, j\})$ 的标号树有 $2 n^(n-3)$ 棵，同时含 $lr(\{i, j\})$ 与 $lr(\{i, k\})$ 的有 $3 n^(n-4)$ 棵，同时含两条不交边的有 $4 n^(n-4)$ 棵。

#definition[根森林][
$V$ 上的根森林是一个无环简单图 $F$ 连同根集 $R subset V$，使 $F$ 的每个连通分支恰含 $R$ 的一个顶点。向 $F$ 添加一个与 $R$ 中所有顶点相邻的虚根即得 $V union.sq lr(\{*\})$ 上的树，反之亦然，故二者一一对应。树取定根 $r$ 后，每个非根顶点有唯一父顶点，其迭代给出到 $r$ 的唯一路径。
]

#theorem[根森林的 Prüfer 编码][
设 $abs(V) = m$。边用 $X$ 标记、根用 $Y$ 标记的根森林，与长度为 $m$、末项取自 $Y$ 的广义 Prüfer 序列一一对应，故共有 $(m abs(X) + abs(Y))^(m-1) abs(Y)$ 个。特别地，根森林总数为 $(m+1)^(m-1)$，带一个指定根的树有 $m^(m-1)$ 棵，而经典 Prüfer 双射用长度 $m - 2$ 的序列编码无根标号树。
]

固定根集时，根森林的数目由推广的 Cayley–Takács 公式给出；Meir–Moon 公式则断言：在 $s$ 个顶点的均匀随机标号树中，两点距离为 $ell$ 的概率是 $frac(ell + 1, s^ell) frac((s - 2)!, (s - ell - 1)!)$。

钩长 $h(u)$ 是 $u$ 的后代集合的基数，森林深度为 $sum_(u in.not R) h(u) = sum_u (h(u) - 1)$，亦等于各顶点到其所在分支之根的距离之和。在线性序下可定义主指标与逆序指标，并存在保持根、钩长与标记的显式同构把 $("maj", "comaj")$ 变为 $("inv", "coinv")$。对根森林的钩长倒数求和得到升阶乘公式 $sum_F z^(c(F)) product_v h_F(v)^(-1) = product_(j=0)^(n-1) (z + j)$，其中 $c(F)$ 为分支数；取 $z = 1$ 得 $n!$，而对所有树与所有根求和则得 $(n-1)!$。

在线性序顶点集上，若树以最小元为根且每个非根顶点都大于其父顶点，则称其为递增树。递增树与取值为 $u < v$ 的父映射一一对应，故 $n$ 个顶点上共有 $(n-1)!$ 棵；其子度之和为 $n-1$，而 $n+1$ 个顶点上顶点 $k$ 的平均子度为 $H_n - H_k$。

最后，对有根树按出度计数：出度函数为 $f$（$sum_v f(v) = n - 1$）的根树有 $n! / product_v f(v)!$ 棵，按出度计数序列归并后则得到相应的整除性陈述。以根的子结点分解为基础，Edmonds 的规范嵌套表标记判定两棵有根树是否同构，并刻画同一自同构轨道；根树自同构群的阶为各子树自同构群阶之积乘以各类同构子树的置换数之积。
