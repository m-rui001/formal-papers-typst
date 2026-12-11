== 组合 Alexander 对偶与复射影空间

设 $I$ 为指标集。$I$ 的幂集中向下封闭的子集族称为下集，即满足 $T subset.eq S$ 且 $S in cal(F)$ 时必有 $T in cal(F)$ 的族 $cal(F)$。对两个下集 $cal(F) subset.eq cal(P)(I)$ 与 $cal(G) subset.eq cal(P)(J)$，其并（join）是由 $S subset.eq I union.sq J$ 且 $S$ 在 $I$、$J$ 上的限制分别属于 $cal(F)$、$cal(G)$ 的集合组成的下集，记作 $cal(F) ast cal(G)$。

#definition[下集的组合 Alexander 对偶][对下集 $cal(F) subset.eq cal(P)(I)$，定义
$ cal(F)^* = lr(\{ S subset.eq I | I without S in.not cal(F) \}) . $
]

#proposition[Alexander 对偶的基本性质][对偶运算满足 $(cal(F)^*)^* = cal(F)$，并给出下集族到其对偶偏序集的反序同构。若 $I$、$J$ 不相交，则并的对偶等于两个对偶的余并；在右侧并上顶元（作锥）与取对偶可交换。]

设 $K$ 为顶点集 $I$ 上的单纯复形，其面为 $I$ 的非空有限子集并对取子集封闭。

#definition[面理想与复形的 Alexander 对偶][$K$ 的面理想是下集
$ cal(J)(K) = lr(\{ S subset.eq I | S "的每个非空有限子集都是" K "的面" \}) . $
$K$ 的 Alexander 对偶复形 $K^*$ 以满足 $sigma in cal(J)(K)^*$ 的非空有限子集 $sigma$ 为面。]

并的构造与面理想相容：两个复形的并的面理想等于各自面理想的并。

#theorem[][设 $I$ 为非空有限集。则 $sigma in K^*$ 当且仅当 $sigma$ 非空、$sigma != I$ 且 $I without sigma$ 不是 $K$ 的面；若 $I in.not K$，则 $cal(J)(K^*) = cal(J)(K)^*$；并且 $K^(**) = K$ 当且仅当 $I in.not K$。]

#proof[前两条由面理想与对偶的定义直接验证；对合性只需注意 $I$ 本身是否为面。]

例如，全单形的边界的 Alexander 对偶是空复形，其面理想由除 $I$ 以外的所有子集组成。在三个顶点上，三个孤立点组成的复形与自身的对偶相等，而全单形的边界则与自身的对偶不同；因此自对偶与否依赖于具体的复形。

下面转向复射影空间。把 $bb(C)^(n+1)$ 的单位球面按单位圆的作用取商，得到 $bb(C)P^n$，其点记为 $p,q$。

#definition[Hermitian 重叠、射影正交与两种距离][对 $p,q in bb(C)P^n$，取单位球面上的代表 $v,w$，令
$ kappa(p,q) = norm(lr(chevron.l v, w chevron.r)), $
称为 $p$ 与 $q$ 的 Hermitian 重叠模；它与代表的选取无关。若 $kappa(p,q) = 0$，称 $p$ 与 $q$ 射影正交。弦距离与 Fubini–Study 距离分别定义为
$ d_"ch"(p,q) = sqrt(1 - kappa(p,q)^2), quad d_"FS"(p,q) = op("arccos")(kappa(p,q)). $]

由 Cauchy–Schwarz 不等式，$kappa(p,q) = 1$ 当且仅当 $p = q$；而点 $p$ 存在射影正交的点当且仅当 $n > 0$。对单位向量 $u,v,w$ 的三向量 Hermitian 不等式
$ norm(lr(chevron.l u, v chevron.r)) norm(lr(chevron.l v, w chevron.r)) - sqrt(1 - norm(lr(chevron.l u, v chevron.r))^2) sqrt(1 - norm(lr(chevron.l v, w chevron.r))^2) <= norm(lr(chevron.l u, w chevron.r)) $
给出这两种距离的三角不等式。

#theorem[Fubini–Study 距离与弦距离][$d_"FS"$ 与 $d_"ch"$ 都是 $bb(C)P^n$ 上的度量，它们诱导的拓扑与球面商拓扑一致，并且酉群 $U(n+1)$ 的作用是等距作用。此外有
$ d_"ch"(p,q) <= d_"FS"(p,q), quad 2/pi dot d_"FS"(p,q) <= d_"ch"(p,q), $
第一个不等式的等号仅在 $p = q$ 时成立，第二个不等式的等号仅在 $p = q$ 或 $p perp q$ 时成立。]

#proof[三角不等式由上面的三向量不等式经射影化得到，两个不等式是 $arccos$ 与 $sqrt(1-x^2)$ 在 $[0,1]$ 上的初等比较；拓扑的相容性通过开球刻画。]

记 $P_p$ 为到 $p$ 的重言直线的正交投影。则 $op("tr")(P_p P_q) = kappa(p,q)^2$，$P_p - P_q$ 的 Frobenius 范数的平方等于 $2 d_"ch"(p,q)^2$，而其算子范数恰为 $d_"ch"(p,q)$。因此 $p mapsto P_p$ 把弦距离空间等距地嵌入到 $bb(C)^(n+1)$ 的自同态空间。

#theorem[Hopf 映射与 $bb(C)P^1$ 的球面模型][二次映射
$ (z_0, z_1) mapsto (2 op("Re")(overline(z_0) z_1), 2 op("Im")(overline(z_0) z_1), abs(z_1)^2 - abs(z_0)^2) $
把单位球面 $S^3$ 映到 $S^2$，它在单位圆的作用下不变，因而下降为同胚 $bb(C)P^1 tilde.eq S^2$。在分别以北极、南极为中心的球极投影下，相应的点分别对应仿射坐标 $z_1/z_0$ 与 $overline(z_0/z_1)$。]

#proof[范数恒等式说明像落在 $S^2$ 上；下降映射连续且双射，而定义域紧、值域分离，故为同胚。]

最后考虑射影化的整体结构与实轨迹。

#theorem[射影化与重言线丛][径向投影 $bb(C)^(n+1) without \{0\} -> bb(C)P^n$ 是开商映射，并且 $bb(C)P^n$ 同胚于 $bb(P)(bb(C)^(n+1))$，也同胚于秩一 Grassmann 流形 $"Gr"_1(bb(C)^(n+1))$。以 $p$ 的代表所张成的一维子空间 $L_p$ 为纤维得到重言线丛 $gamma^1$，以 $L_p$ 的正交补为纤维得到其正交补丛 $gamma^(1,perp)$；二者之直和同胚于平凡丛 $bb(C)P^n times bb(C)^(n+1)$，而 $S^(2n+1)$ 同胚于 $gamma^1$ 的单位球丛。Hopf 投影存在连续全局截面当且仅当 $n = 0$，等价地，重言线丛存在处处非零的连续全局截面当且仅当 $n = 0$。]

线性等距嵌入 $bb(C)^(m+1) -> bb(C)^(n+1)$ 诱导映射 $bb(C)P^m -> bb(C)P^n$；当 $m <= n$ 时取坐标补零的标准嵌入，它是闭嵌入，其像为坐标超平面 $H_(n+1)$，并给出同胚 $bb(C)P^n tilde.eq H_(n+1)$。第 $k$ 个坐标超平面 $H_k$ 是第 $k$ 个仿射开集的补，其补集经仿射坐标图同胚于 $bb(C)^n$。复共轭给出对合同胚 $tau_n$；实射影空间 $bb(R)P^n$ 经坐标包含闭嵌入为 $tau_n$ 的不动点集，该不动点集等于整个空间当且仅当 $n = 0$。特殊酉群 $"SU"(n+1)$ 在 $bb(C)P^n$ 上传递作用，而 $U(n+1)$ 的作用核恰为数量矩阵 $c dot 1$，其中 $abs(c) = 1$。
