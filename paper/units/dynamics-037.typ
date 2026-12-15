== 格点密度的上 Banach 密度与 Furstenberg 对应

设 $N >= 1$，并令 $F_n=[-n,n]^N subset.eq bb(Z)^N$ 为边长 $2n+1$ 的对称整数方体，于是 $|F_n|=(2n+1)^N$。对 $E subset.eq bb(Z)^N$，记 $E$ 在中心为 $a$ 的平移方体 $F_n+a$ 中的密度为
$ delta_E(n,a)=frac(|E inter (F_n+a)|, |F_n|). $

#definition[多重上 Banach 密度][
对序列 $a:bb(N)->bb(Z)^N$，定义沿该中心序列的上密度
$ overline(delta)_E(a)=limsup_(n->infinity) delta_E(n,a_n), $
并称
$ d^*(E)=sup_(a:bb(N)->bb(Z)^N) overline(delta)_E(a) $
为 $E$ 在 $bb(Z)^N$ 中的上 Banach 密度。
]

#theorem[基本性质与笛卡尔幂下界][
上 Banach 密度满足 $0 <= d^*(E) <= 1$，并对集合包含单调。空集与全集分别给出 $0$ 与 $1$，且
$ d^*(b+E)=d^*(E-b)=d^*(E), quad d^*(-E)=d^*(E) $
对一切 $b in bb(Z)^N$ 成立；当 $N>=1$ 时，有限集的上 Banach 密度为零，中心取 $a_n=0$ 时的上密度也不超过 $d^*(E)$。此外，若 $E_0 subset.eq bb(Z)$，记其 $N$ 重笛卡尔幂为 $E_0^N$，则
$ d^*(E_0)^N <= d^*(E_0^N). $
]

下面用半开区间重述一维情形。对 $S subset.eq bb(N)$，记 $[k,k+n)=\{k,dots,k+n-1\}$，并令
$ M_S(n)=max_(k in bb(N)) abs(S inter [k,k+n)), quad
 M_S^bb(Z)(n)=max_(k in bb(Z)) abs(S inter [k,k+n)). $

#definition[区间上 Banach 密度][
分别定义 $S subset.eq bb(N)$ 与 $S subset.eq bb(Z)$ 的区间上 Banach 密度为
$ d_bb(N)^*(S)=inf_(n>=1) frac(M_S(n), n), quad
 d_bb(Z)^*(S)=inf_(n>=1) frac(M_S^bb(Z)(n), n). $
]

#theorem[一维 Fekete 收敛与相容性][
对任意 $S subset.eq bb(N)$，有次可加性
$ M_S(m+n) <= M_S(m)+M_S(n), $
从而 Fekete 收敛成立：
$ lim_(n->infinity) frac(M_S(n), n)=d_bb(N)^*(S). $
若只允许起点 $k>=1$，极限仍相同；对 $S subset.eq bb(Z)$，$M_S^bb(Z)(n)/n$ 也有同一极限 $d_bb(Z)^*(S)$，且该密度在平移与反射下不变。自然嵌入 $bb(N) -> bb(Z)$ 保持上 Banach 密度，而一维对称方体窗口给出的密度恰与双侧区间密度一致。若
$ overline(d)(S)=limsup_(n->infinity) frac(|S inter [0,n)|, n) $
为上自然密度，则 $overline(d)(S) <= d_bb(N)^*(S)$。
]

#proof[
关键是把长度为 $m+n$ 的区间拆成长度 $m$ 与 $n$ 的两段，任一窗口中的元素数不超过相应两个最大计数之和，从而得到次可加性；非负次可加序列由 Fekete 引理知其比值极限等于下确界。正起点与任意起点的最大计数至多相差 $1$，故极限不变；$bb(Z)$ 情形同理。嵌入 $bb(N) subset bb(Z)$ 时，起点为负的窗口只能截取 $[0,n)$ 的一部分，因此不增大最大计数；一维对称方体与双侧区间的等价性由方体窗口的对称性直接得到。上自然密度只沿固定序列 $[0,n)$ 取值，自然不超过所有窗口的上确界。
]

#example[稀疏集与多项式值集][
偶数集 $2bb(N)$ 的上 Banach 密度为 $1/2$，平方数集与任意次数至少为 $2$ 的非负整系数多项式值集的上 Banach 密度均为零；更一般地，这类多项式的任意子集像仍有零上 Banach 密度。另一方面，稀疏块集
$ union.big_(m in bb(N)) [4^m, 4^m+m) $
的上自然密度为零，而上 Banach 密度为一，故上自然密度与上 Banach 密度可以严格分离。
]

最后说明动力系统对应。设紧空间 $X$ 带 $bb(Z)^N$ 作用 $(a,x)->T_a x$，并对 $U subset.eq X$、$x in X$ 定义命中集
$ U_x=lr(\{a in bb(Z)^N | T_a x in U\}). $
对称方体 $F_n$ 具有 Følner 性质：对每个固定 $a in bb(Z)^N$，平移后与 $F_n$ 的对称差同 $|F_n|$ 之比趋于零。

#theorem[Furstenberg 对应原理][
对任意 $E subset.eq bb(Z)^N$，令 $X$ 为二值移位空间 $\{0,1\}^(bb(Z)^N)$ 中 $1_E$ 的轨道闭包，$x_0=1_E$，并令
$ V=lr(\{omega in X | omega(0)=1\}). $
则 $X$ 是紧第二可数 Hausdorff 空间，$x_0$ 的轨道稠密，$V$ 为闭开集，且 $(V)_(x_0)=E$。存在 $bb(Z)^N$ 不变的遍历 Borel 概率测度 $mu$ 使
$ mu(V)=d^*(E). $
]

#proof[
沿使方体密度逼近 $d^*(E)$ 的中心取轨道经验测度；对称方体的 Følner 性质保证任一弱极限都是不变概率测度，而 $V$ 的闭开性使其质量恰在极限中保留。密轨道条件给出任一不变测度在 $V$ 上的质量不超过 $V_(x_0)=E$ 的上 Banach 密度，故得到等号。最后对不变测度作遍历分解，并选取使 $V$ 的质量不减的遍历分量，即得遍历性。
]
