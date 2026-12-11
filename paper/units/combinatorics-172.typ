== 正则性与可靠性

设 $G$ 是有限顶点集 $V$ 上的简单图。对不交的顶点集 $A, B$，记 $d_G(A, B)$ 为二者之间的边密度。

#definition[$epsilon$-均匀对][若对任意 $A' subset.eq A$、$B' subset.eq B$ 均有 $abs(d_G(A', B') - d_G(A, B)) <= epsilon$，则称 $(A, B)$ 为 $G$ 的 $epsilon$-均匀对。]

#lemma[切片引理][若 $(A, B)$ 是 $epsilon$-均匀对，$epsilon <= alpha$，且 $A' subset.eq A$、$B' subset.eq B$ 满足 $abs(A') >= alpha abs(A)$ 与 $abs(B') >= alpha abs(B)$，则 $d_G(A', B')$ 与 $d_G(A, B)$ 相差不到 $epsilon$，并且 $(A', B')$ 是 $max(epsilon / alpha, 2 epsilon)$-均匀对。]

#proof[把 $A'$、$B'$ 在 $A$、$B$ 中的补集代入均匀性的定义，再用 $abs(A') >= alpha abs(A)$ 控制误差。]

对 $V$ 的一个划分 $P$，定义其带权能量为
$ E(P) = sum_(A in P) sum_(B in P, A != B) frac(abs(A) abs(B), abs(V)^2) d_G(A, B)^2 + sum_(A in P) frac(abs(A)^2, abs(V)^2) d_G(A, A)^2 $，
它正交地分解为非对角项与对角项。任意划分都满足 $E(P) >= d_G(V, V)^2$，而单点划分与平凡划分之间的能量差不超过 $1 / 4$；若 $Q$ 是 $P$ 的加细且能量差至多 $epsilon$，则两者的割偏差相差不超过 $sqrt(epsilon) abs(V)^2$。

#theorem[$q$-团计数与移除][设 $q >= 2$ 且 $delta > 0$。存在只依赖于 $q$ 与 $delta$ 的 $epsilon_0 > 0$，使当 $epsilon <= epsilon_0$ 时，若两两不交的顶点集 $V_1, dots, V_q$ 中任意两个不同成员构成 $epsilon$-均匀对且边密度至少为 $delta$，则其中的 $q$-团数与独立选取给出的预期 $product_i abs(V_i) delta^(binom(q, 2))$ 相差一个相对 $delta$ 的小量。特别地，存在只依赖于 $q$ 与 $epsilon$ 的常数 $eta > 0$，使 $q$-团少于 $eta abs(V)^q$ 个的图删去占比小于 $epsilon$ 的边后即成为无 $q$-团的图。]

#proof[对 $q$ 归纳，把 $q$-团按最后一个顶点集切片，并用切片引理和低度例外点的估计控制误差。移除引理先取正则划分，删去不规则对与低密度对上的边，再对约化图应用计数引理。]

对任意模式图 $H$ 与顶点类族 $P_u$，类不必等大也不必两两不交，只要沿 $H$ 的每条边对应的顶点类对是 $epsilon$-均匀的，则规范多部拷贝数与独立性预期 $product_u abs(P_u) product_(u w in E(H)) d_G(P_u, P_w)$ 相差一个小量。Komlós–Simonovits 关键引理则断言：在沿约化图的边 $epsilon$-$delta$-正则的等大顶点类上，纤维大小有界的同态可以提升为 $G$ 中的嵌入，并保有有序与完全多部的变体。

称不交的 $epsilon$-均匀对 $(s, t)$ 为强均匀的，若其每个顶点在另一侧至少有密度的十分之一的邻居；剔除两侧的低度顶点后至少保留 $1 - 2 epsilon$ 的比例，并可在其中嵌入长度只依赖于 $epsilon$ 与密度的奇数长路径。二色 Szemerédi 正则性引理给出同时适用于两张图的划分，其部分数有一个只依赖于 $epsilon$ 与 $l$ 的显式上界。几乎完全的图也有刚性结论：若 $K$ 在 $s$ 个顶点上至多缺少 $epsilon s^2$ 条边，则度数明显偏离 $s$ 的顶点至多 $sqrt(epsilon) s$ 个。

最后是 Diestel 形式的正则性引理与超正则对。称等大的不交顶点集对 $(X, Y)$ 为平衡 $epsilon$-超正则的，若它是 $(epsilon, 1)$-正则的，且每个顶点在另一侧的邻居数至少为 $(d_G(X, Y) - epsilon) abs(X)$。Diestel 正则性引理给出一个垃圾集与若干两两不交的部分，使不满足 $(epsilon, 1)$-正则性的部分对不超过 $epsilon abs(V)^2$ 对。在密度大于 $4 epsilon$ 的 $(epsilon, 1)$-正则对中可以取出等大的超正则子对；Alon–Rödl–Ruciński 定理进一步断言，超正则对含有 $k = ceil((d_G(X, Y) - 2 epsilon) abs(X))$ 的生成 $k$-正则二部子图，而这样的二部图总是区间边可染的。

#definition[可靠性多项式][设 $G$ 是边集有限的拟图，对 $F subset.eq E(G)$ 记 $G_F$ 为边集是 $F$ 的生成子图。全端可靠性多项式为
$ R(G; q) = sum_(F subset.eq E(G)) [G_F "连通"] (1 - q)^abs(F) q^(abs(E(G)) - abs(F)) in bb(Z)[q] $，
其中求和只取使 $G_F$ 连通的 $F$。给定端点 $u, v$，若 $G_F$ 恰有两个连通分支且 $u$、$v$ 分处两个分支，则称 $F$ 为分裂边集；分裂可靠性多项式 $S(G; u, v; q)$ 是对所有分裂边集按同一权求和。两者在拟图同构下不变，并可在任意交换环中取值。]

删去任意若干个环不改变 $R$。对连通的 $G$ 有 $R(G; 0) = 1$；若 $G$ 无环且至少有一条边，则 $R(G; 1) = 0$。在实数区间 $[0, 1)$ 上恒有 $R(G; q) > 0$。树 $T$ 的全端可靠性是 $(1 - q)^abs(E(T))$，$K_2$ 的分裂可靠性是 $q$，三点路对两端点的分裂可靠性是 $2 q (1 - q)$。

#theorem[删边–收缩递推与实根定位][对任意边 $e in E(G)$ 有
$ R(G; q) = q R(G without e; q) + (1 - q) R(G / e; q) $，
对连接 $u$、$v$ 的一束 $m$ 条平行边 $B$ 则有 $R(G; q) = q^m R(G without B; q) + (1 - q^m) R(G / B; q)$。若 $G$ 连通，则对每个实数 $q > 1$ 有 $(-1)^(abs(V(G)) - 1) R(G; q) > 0$，从而 $R$ 的实根只能落在 $[-1, 0) union \{1\}$ 中。对连通简单图还有 $(-1)^(abs(E(G)) + 1 - abs(V(G))) R(G; -1) > 0$，特别地 $R(G; -1) != 0$。]

#proof[按 $e$ 是否失效把连通的生成边子集分成两类，分别给出删边图与收缩图的贡献。符号结论与实根定位则对边数归纳，并用到连通图的顶点数不超过非环边数加一。]

#theorem[边代换公式][设 $G$ 至少有一个顶点，$H$ 是带两个不同端点 $u$、$v$ 的有限边拟图，$G[H(u, v)]$ 表示把 $G$ 的每条边换成 $H$ 的一份拷贝，并把 $u$、$v$ 分别粘到该边的两个端点上。则 $G[H(u, v)]$ 连通当且仅当 $G$ 与 $H$ 都连通，且
$ R(G[H(u, v)]; q) = sum_(F subset.eq E(G)) [G_F "连通"] R(H; q)^abs(F) S(H; u, v; q)^(abs(E(G)) - abs(F)) $。
在域上，若 $R(H; q) + S(H; u, v; q) != 0$，则
$ R(G[H(u, v)]; q) = (R(H; q) + S(H; u, v; q))^abs(E(G)) R(G; S(H; u, v; q) / (R(H; q) + S(H; u, v; q))) $。]

#proof[把 $G$ 中连通的生成边子集 $F$ 与每条被代换的边内部的选择配对：属于 $F$ 的边必须整体连通，故贡献 $R(H; q)$，其余的边只需分离两端点，故贡献 $S(H; u, v; q)$。有理形式由对 $G$ 的边数归纳得到。]

取 $G = C_m$ 得到圈小工具公式
$ R(C_m[H(u, v)]; q) = R(H; q)^(m - 1) (R(H; q) + m S(H; u, v; q)) $。
另一个特例是把每条边细分为三点路：对 $q != -1$ 有
$ R(G[P_3]; q) = (1 - q^2)^abs(E(G)) R(G; 2 q / (1 + q)) $。
记 $Z_"multi"$ 与 $Z_"simple"$ 分别为连通有限边拟图与连通有限简单图的可靠性根集。细分给出 Möbius 变换 $q_0 |-> q_0 / (2 - q_0)$，它把 $Z_"multi"$ 映入 $Z_"simple"$；而 $-1 in Z_"multi"$ 却不在 $Z_"simple"$ 中。
