== Schwartz 拓扑阿贝尔群与 Banaszczyk 核阿贝尔群

设 $G$ 为加法交换群，$U$ 为 $G$ 的子集。对自然数 $n$，令 $U$ 的第 $n$ 重倍数收缩集为
$ U_((n)) = lr(\{ x in G | forall k in bb(N), 1 <= k <= n => k dot x in U \}) . $
它由那些前 $n$ 个正倍数仍全部留在 $U$ 中的点组成，是刻画拓扑群的 Schwartz 性与核性时反复出现的基本工具。

#lemma[倍数收缩集的基本性质][
设 $G, H$ 为加法交换群，$U, V subset.eq G$，$W subset.eq H$，$f : G -> H$ 为加法同态。则：
1. 若 $U subset.eq V$，则 $U_((n)) subset.eq V_((n))$；若 $m <= n$，则 $U_((n)) subset.eq U_((m))$；
2. $(U inter V)_((n)) = U_((n)) inter V_((n))$；
3. $f^(-1)(W)_((n)) = f^(-1)(W_((n)))$；
4. 对子集族 $(U_i)_(i in I)$，有 $(times.o.big_(i in I) U_i)_((n)) = times.o.big_(i in I) (U_i)_((n))$，特别地对两个集合的直积成立；
5. 若 $0 in U$，则对每个 $n$ 有 $0 in U_((n))$。
]

收缩集与交、直积以及同态原像相容，这些相容性是下文各种稳定性论证的共同来源。特别地，上述各性质在把 $G$ 换成直积群或子群时仍然适用，因此局部性质可以逐分量验证。

#definition[Schwartz 拓扑群][
设 $G$ 为拓扑阿贝尔群。称 $G$ 为 Schwartz 拓扑群，若对每个零邻域 $U$，存在零邻域 $V$，使得对每个自然数 $n$，存在有限集 $F subset.eq G$ 满足
$ V subset.eq F + U_((n)) . $
把 $n$ 限制为正整数得到等价的条件。
]

直观上，这要求存在一个固定的零邻域 $V$，它对每个重数 $n$ 都能被有限多个第 $n$ 重收缩集的平移覆盖；重数越大，收缩集越小，条件因而越苛刻。

核性的向量空间版本由 Kolmogorov 直径界描述：设 $E$ 为实向量空间，$X, Y subset.eq E$，$k$ 为自然数，$r$ 为实数，称 $X$ 相对 $Y$ 满足 $k$ 阶直径界，若对每个 $epsilon > 0$，存在维数小于 $k$ 的有限维子空间 $L subset.eq E$，使 $X subset.eq L + (r + epsilon) dot Y$。

#definition[Banaszczyk 核阿贝尔群][
设 $G$ 为拓扑阿贝尔群。称 $G$ 为 Banaszczyk 核阿贝尔群，若对每个零邻域 $U$、每个 $c > 0$ 与每个自然数 $n$，存在有限集 $F subset.eq G$ 使
$ U subset.eq F + c dot U_((n)) . $
]

与 Schwartz 条件相比，这里不再需要缩小邻域，而是要求以任意小的比例 $c$ 和任意大的重数，用有限多个收缩集的平移覆盖整个零邻域；局部凸空间的核性正是通过 Kolmogorov 直径界与这一条件相衔接。

#theorem[Schwartz 群与核群的稳定性][
每个 Banaszczyk 核阿贝尔群都是 Schwartz 拓扑群。Schwartz 拓扑群与核阿贝尔群的任意加法子群仍分别是 Schwartz 拓扑群与核阿贝尔群；更一般地，任何拓扑嵌入 Schwartz 拓扑群（核阿贝尔群）的拓扑阿贝尔群仍是 Schwartz 拓扑群（核阿贝尔群）。两个 Schwartz 拓扑群的直积是 Schwartz 拓扑群。每个离散阿贝尔群既是 Schwartz 拓扑群，也是核阿贝尔群。实数域上的 Schwartz 局部凸空间是 Schwartz 拓扑群，实数域上的核局部凸空间是核阿贝尔群。Schwartz 性质在连续加法同构下保持，并可沿连续加法等价反向传递。
]

#proof[在核性条件中取 $c = 1$ 并令 $V = U$，即得 Schwartz 条件。嵌入情形把零邻域、收缩集与有限集沿嵌入拉回，这用到收缩集与同态原像相容；直积情形在两个分量上分别取邻域与有限集再作直积。离散情形取零邻域为单点集。局部凸空间情形分别由 Schwartz 局部凸空间的定义与 Kolmogorov 直径界给出，同构情形是收缩集与加法同态相容性的直接推论。]

#example[正例与反例][
实数直线 $bb(R)$ 是 Banaszczyk 核阿贝尔群，因而也是 Schwartz 拓扑群；离散的两元群 $bb(Z) slash 2 bb(Z)$ 同样既是核阿贝尔群又是 Schwartz 拓扑群。平方可和实数列空间 $ell^2$ 不是 Schwartz 拓扑群，也不是 Banaszczyk 核阿贝尔群。
]
