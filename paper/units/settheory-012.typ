== 拓扑 Ramsey 空间与抽象 Ellentuck 定理

#definition[拓扑 Ramsey 空间与基本集合][
设 $R$ 为非空预序拓扑空间，$cal(A)$ 为预序集，并给定有限逼近 $r_n:R -> cal(A)$。若该结构满足公理 A.1—A.4，其拓扑与把 $cal(A)$ 视为离散空间所得的乘积拓扑相容，且 $R$ 按各坐标 $r_n(A)$ 映入 $bb(N) -> cal(A)$ 后的像为闭集，则称 $R$ 为拓扑 Ramsey 空间。每个 $a in cal(A)$ 有唯一长度 $|a|$。若存在 $B in R$ 及 $n <= m$，使 $a=r_n(B)$、$b=r_m(B)$，则称 $a$ 是 $b$ 的初始段。

对 $B in R$ 定义
$ [B]=lr(\{A in R | A <= B\}), quad [a,B]=lr(\{A in R | A <= B and exists n, r_n(A)=a\}), quad [n,B]=[r_n(B),B]. $
近似 $a$ 在 $B$ 中的深度是满足 $a <= r_k(B)$ 的最小自然数 $k$；若不存在这样的 $k$，则深度取 $infinity$。由所有非空基本集合 $[a,B]$ 生成的拓扑记作 $tau_E$，称为 Ellentuck 拓扑。
]

#definition[融合、严格有限化与抽象 Baire 性质][
称序列 $(A_n)$ 为融合序列，如果对每个 $n$ 都有 $A_(n+1) in [n,A_n]$。更一般地，给定严格递增的自然数序列 $(n_k)$，若 $Y_(k+1) in [n_k,Y_k]$ 对所有 $k$ 成立，则称 $(Y_k)$ 为沿 $(n_k)$ 的一般融合序列。

若 $a$ 是 $b$ 的初始段且 $a != b$，则称 $a$ 是 $b$ 的真初始段。严格有限化公理 A.2(3) 要求：若 $a$ 是 $b$ 的真初始段且 $b <= c$，则存在 $c$ 的真初始段 $d$ 使 $a <= d$。第 $n$ 近似像定义为
$ I_n(a,A)=lr(\{r_n(D) | D in [a,A]\}). $
称 $X subset R$ 具有抽象 Baire 性质，如果每个非空 $[a,A]$ 都含有非空基本集合 $[c,C]$，使得 $[c,C] subset.eq [a,A]$，并且 $[c,C] subset.eq X$ 或 $[c,C] inter X=emptyset$。
]

#proposition[基本拓扑、融合与深度][
度量柱集既开又闭，$R$ 为 Hausdorff 且全不连通；锥 $[B]$ 以及基本集合 $[a,B]$、$[n,B]$ 在度量拓扑中均为闭集。对每个 $B$，集合
$ lr(\{a in cal(A) | exists m, a <= r_m(B)\}) $
自动可数，因此每个锥和基本集合都是波兰空间及标准 Borel 空间；若 $cal(A)$ 可数，则 $R$ 本身是波兰空间。非空基本集合构成 $tau_E$ 的基，$tau_E$ 细于度量拓扑，每个 $[a,B]$ 在其中既开又闭，近似像则给出 Ellentuck 邻域的等价刻画。

每条融合序列都有唯一极限 $L$，满足 $L <= A_k$ 且 $L in [n,A_n]$；一般融合序列也有唯一极限，并属于所有相应的 $[n_k,Y_k]$。若 $C in [L]$，则存在无穷多个 $n$ 及 $s in cal(A)$，使
$ op("depth")_(A_n)(s)=n, quad C in [s,A_n]. $
在严格有限化下，任意 $m in bb(N)$ 的有界深度集合
$ lr(\{c in cal(A) | op("depth")_A(c) <= m\}) $
是有限的，并且 $|a| <= op("depth")_B(a)$、$op("depth")_B(r_n(B))=n$；沿有限深度的真初始段，深度严格增加。
]

#proof[
公理的有限延拓与乘积闭性给出可数近似及波兰结构，Ellentuck 部分则由基本集合的生成定义直接验证。融合极限由闭基本集套的交确定，覆盖性质通过逐层选取深度恰为 $n$ 的近似得到。严格有限化反复截取真初始段，从而给出长度—深度界、严格单调性及有界深度集合的有限性。
]

#definition[完全 Ramsey 集与 Ramsey 零集][
设 $X subset R$。若 $[a,B] subset.eq X$，则称 $B$ 接受 $a$；若 $op("depth")_B(a)=k$ 时没有 $A in [k,B]$ 接受 $a$，则称 $B$ 拒绝 $a$。接受或拒绝 $a$ 统称为判定 $a$。

称 $X$ 完全 Ramsey，如果对任意 $a in cal(A)$、$B in R$ 及有限深度 $op("depth")_B(a)=k$，存在 $A in [k,B]$，使 $[a,A] subset.eq X$ 或 $[a,A] inter X=emptyset$。若总可选择 $A$ 使 $[a,A] inter X=emptyset$，则称 $X$ 为 Ramsey 零集。
]

#lemma[判定融合与拒绝传播][
若 $op("depth")_(B_0)(a_0)=k_0$，则存在 $A in [k_0,B_0]$，它判定所有满足 $a_0$ 为其初始段且 $[b,A]$ 非空的 $b$。若 $A_0$ 判定所有这样的延拓并拒绝 $a_0$，则存在 $D in [k_0,A_0]$，使对所有 $C in [a_0,D]$ 及 $m >= |a_0|$，$A_0$ 都拒绝 $r_m(C)$。因此，对每个满足 $[b,D]$ 非空的相应延拓 $b$，$A_0$ 均拒绝且不接受 $b$。
]

#theorem[抽象 Ellentuck 定理][
对任意 $X subset R$，以下性质等价：$X$ 完全 Ramsey；$X$ 具有抽象 Baire 性质；$X$ 在 Ellentuck 拓扑 $tau_E$ 中具有 Baire 性质。类似地，$X$ 为 Ramsey 零集，当且仅当它在 $tau_E$ 中无处稠密，也当且仅当它在 $tau_E$ 中贫乏。

此外，$(R,tau_E)$ 是 Baire 空间；完全 Ramsey 集对补集和可数并封闭，Ramsey 零集对可数并封闭。每个度量开集以及每个度量 Borel 集都是完全 Ramsey 集。
]

#proof[
对给定的有限深度基本集合，将所有相关延拓逐层编码并反复细化，得到同时判定所有非空延拓的判定融合。若出现拒绝，则用公理 A.4 沿融合传播拒绝，并把不能齐次化的部分控制在 Ramsey 零集内；若出现接受，则直接得到包含于 $X$ 或与 $X$ 不交的基本集合。反向由抽象 Baire 性质逐层判定，而 Ellentuck 拓扑的 Baire 性及可数闭包把 Baire 可测性化为同一局部条件。对有限颜色的各原像应用这一结论即得着色情形。
]

#corollary[有限 Borel 着色][
设 $c:R -> lr(\{0,dots,k-1\})$ 为度量 Borel 着色。若 $op("depth")_A(s)=n$，则存在 $B in [n,A]$ 及颜色 $i$，使 $c$ 在 $[s,B]$ 上恒等于 $i$。若仅已知 $s <= r_n(A)$，则可取 $d <= n$ 使 $op("depth")_A(s)=d$，并找到 $B in [d,A]$ 使 $c$ 在 $[s,B]$ 上常值。同一结论也适用于锥上由有限个 Baire 可测部分组成的划分。
]

#example[典型空间与深度尖锐性][
取 $R=[bb(N)]^infinity$，预序为包含关系，$r_n(A)$ 为 $A$ 的前 $n$ 个元素组成的有限集。此时 $[A]$ 是 $A$ 的所有无限子集组成的集合，而 $[s,A]$ 由所有以 $s$ 为初始段的无限子集 $X subset A$ 组成；该空间满足严格有限化。

令 $s=lr(\{0\})$，并定义度量可测着色
$ c(X)=cases(0 & "若" 1 in X, 1 & "否则"). $
不存在 $B in [2,bb(N)]$ 使 $c$ 在 $[s,B]$ 上常值。这里 $s$ 的深度小于 $2$，说明着色结论必须按精确深度细化，不能把 $[op("depth")_A(s),A]$ 任意替换为更深的 $[n,A]$。

此外，在二元离散空间上取相等预序，并令第 $0$ 层近似为空、第 $k+1$ 层近似为 $(k,b)$，便得到一个有限承载的拓扑 Ramsey 空间；两个元素的锥彼此不交，给出了非平凡性的有限见证。
]
