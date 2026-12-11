== 几何测度：规范 Hausdorff 测度、填充测度与赢集

设 $X$ 为 Borel 度量空间，$mu$ 为其上的测度。

#definition[规范函数与规范 Hausdorff 测度][
设 $f : bb(R) -> bb(R)$ 在 $(0, infinity)$ 上单调、连续、严格为正，且 $lim_(r -> 0^+) f(r) = 0$，则称 $f$ 为规范函数；幂函数 $r |-> r^s$（$s > 0$）与 $r |-> exp(-1 slash r)$ 都是规范函数。若存在 $c > 1$ 与 $r_0 > 0$，使 $f(2 r) <= c f(r)$ 对一切 $0 < r <= r_0$ 成立，则称 $f$ 为倍增的。令 $w_f$ 在 $0$ 与 $infinity$ 处取 $0$ 与 $infinity$、在有限正数 $d$ 处取 $f(d)$，以 $w_f("diam" U)$ 为权的 Carathéodory 度量覆盖测度记作 $cal(H)^f$，称为规范 Hausdorff 测度。幂规范是倍增的，而 $r |-> exp(-1 slash r)$ 不是。
]

#theorem[规范测度的比较][
设 $f, g$ 为规范函数。若对充分小的 $r > 0$ 有 $f(r) <= c g(r)$，则 $cal(H)^f <= c cal(H)^g$；若 $f(r) slash g(r) -> 0$，则每个 $cal(H)^g$-有限集都是 $cal(H)^f$-零集；若 $f(r) slash g(r) -> L$，其中 $0 < L < infinity$，则 $cal(H)^f = L cal(H)^g$。若 $r |-> f(r) slash g(r)$ 单调，则极限 $L$ 存在，$cal(H)^g$-零集仍为 $cal(H)^f$-零集，$cal(H)^g$-满测集仍为 $cal(H)^f$-满测集。
]
#proof[覆盖权之比逐项控制两种测度；单调比值情形下极限存在由单调性给出，零集与满测集的转移则由前两条取极限得到。]

测度在一点处的局部增长由点态维数刻画。对 $X$ 上的测度 $mu$ 与点 $x$，令
$ underline(d)_mu(x) = liminf_(r -> 0^+) frac(log mu(B(x, r)), log r) , quad overline(d)_mu(x) = limsup_(r -> 0^+) frac(log mu(B(x, r)), log r) , $
其中零测度球取 $infinity$、无穷测度球取 $0$。它对测度的次序反向、对正有限数乘不变，把开球换成闭球不改变其值，并在双 Lipschitz 映射下不变。

#theorem[质量分布原理][
设 $E subset X$ 且 $mu(E) > 0$。若对每个 $x in E$ 都有 $s <= underline(d)_mu(x)$，则 $s <= "dim"_H E$；特别地，若每个 $x in E$ 处最终有 $mu(B(x, r)) <= C r^s$，则 $cal(H)^s(E) > 0$。对规范 Hausdorff 测度，若 $mu$ 在 $E$ 上无原子，且对充分小的集合 $U$ 有 $mu(E inter U) <= c w_f("diam" U)$，则 $mu(E) <= c cal(H)^f(E)$；闭球形式给出同样的结论。
]
#proof[在 $E$ 的一个可测子集上点态估计变为一致，再用球的 Vitali 型覆盖把质量分摊到直径幂上。]

填充测度沿相反方向构造：令 $P^s_delta(E)$ 为一切有限个两两不交、球心在 $E$ 中、半径不超过 $delta$ 的闭球族上 $sum_i (2 r_i)^s$ 的上确界，并令 $P^s_0(E) = inf_(delta > 0) P^s_delta(E)$。它对闭包不变且次可加，却不满足可数可加性：$bb(Q) inter [0, 1]$ 的每个单点预测度为零，而 $P^1_0(bb(Q) inter [0, 1]) >= 1$。按可数覆盖正规化即得 Tricot–Sullivan 填充外测度 $cal(P)^s$，它是度量外测度；相应的填充维数 $"dim"_P$ 对可数并取上确界，在 Lipschitz 映射下不增，并满足
$ "dim"_H E <= "dim"_P E <= overline("dim")_B E . $
Olsen 的多重分形测度以 $mu(overline(B)(x, r))^q (2 r)^t$ 为权，在 $q = 0$ 时退化为经典维数。

#theorem[Hausdorff 测度的上集密度定理][
设 $X$ 为 Borel 度量空间，$t >= 0$，$E subset X$ 且 $cal(H)^t(E) < infinity$。对 $cal(H)^t|_E$-几乎处处的 $x in E$，由包含 $x$ 的子集 $U subset E$ 给出的上 $t$-维集密度不超过 $1$。在 $bb(R)$ 上把 $U$ 限制为闭区间时，同一上界成立，并且 $cal(H)^t|_E$ 的上闭区间密度几乎处处等于 $1$。
]
#proof[若某点处密度超过 $1$，则可用一列直径趋于零的小集盖住 $E$ 的正测度部分，并使直径的 $t$ 次幂之和任意小，与有限性矛盾。]

#theorem[Kirchheim 的球测度公式与度量 Rademacher 定理][
设 $E$ 为 $n$ 维实赋范空间，$s subset E$ 有界，则 $s$ 的 Haar 外测度不超过半径为 $"diam" s / 2$ 的闭球的 Haar 外测度；特别地，半径 $r$ 的闭球的 Hausdorff 测度为 $(2 r)^n$。设 $f : E -> X$ 为 Lipschitz 映射，$X$ 为伪度量空间，则 $f$ 几乎处处度量可微：存在半范数 $N$ 使
$ abs("dist"(f(y), f(z)) - N(y - z)) = o(norm(y - x) + norm(z - x)) , $
且这样的 $N$ 唯一；$f$ 的像中度量导数退化的部分是零测集。
]
#proof[等径不等式由凸性论证给出；度量可微性由方向导数的紧性得到，退化轨迹的零测性则由覆盖论证推出。]

赢集给出典型的满维集合。Schmidt 的 $(alpha, beta)$-对策在完备度量空间上进行：双方交替取闭球，每次所取的球包含于前一个球，半径按比例 $alpha$ 与 $beta$ 缩小；若 $alpha beta < 1$，合法对局确定唯一的极限点。若 Alice 有策略使极限点总落在 $S$ 中，称 $S$ 为 $(alpha, beta)$-赢集；$alpha$-赢集稠密且对可数交封闭。McMullen 的绝对对策与超平面绝对对策给出更强的赢集，并可转移到 Schmidt 赢集；在完备 Ahlfors $s$-正则空间中，Schmidt 赢集满维。

$O(n)$ 的归一化 Haar 概率测度推前到 $k$-维正交投影的 Grassmann 流形上，得到唯一的 $O(n)$-不变概率测度，它也是标准高斯矩阵列空间投影的推前测度；$U(n + 1)$ 的 Haar 测度推前则给出复射影空间上的 Fubini–Study 测度。Grassmann 测度下的 Beta 分布、小球反集中与负矩估计给出投影定理。

#theorem[Marstrand 投影定理][
设 $A subset bb(R)^n$ 为解析集。若 $"dim"_H A <= m <= n$，则对几乎每个 $m$-维正交投影 $P$ 有 $"dim"_H (P(A)) = "dim"_H A$；若 $m < "dim"_H A$，则几乎每个投影的像具有正的 $m$ 维 Hausdorff 测度。
]

#theorem[Beresnevich–Velani 质量转移原理][
设 $g$ 为倍增规范函数，$mu$ 在局部紧集 $K subset X$ 上关于 $g$ 规范 Ahlfors 正则，$f$ 为规范函数且 $r |-> f(r) slash g(r)$ 单调趋于 $infinity$。若对每个 $z in K$ 与 $rho > 0$，$mu$-几乎处处的 $x in B(z, rho) inter K$ 都属于 $limsup_i B(x_i, g^(-1)(f(r_i)))$，则
$ cal(H)^f(K inter limsup_i B(x_i, r_i)) = cal(H)^f(K) , $
其中 $g^(-1)(y) = sup lr(\{ t > 0 | g(t) <= y \})$ 是 $g$ 的广义逆。
]
#proof[在变换后的球上作加权 Cantor 树分枝，用有限层质量估计得到 $cal(H)^f$ 的下界，再以 Vitali 填充传回原来的球。]

另一类正则性是局部均匀性：称 $mu$ 局部 $k$-均匀，若对其支撑中每个 $x$ 与 $0 < r <= 1$ 都有 $mu(B(x, r)) = omega_k r^k$，$omega_k$ 为 $k$ 维单位球体积。Kowalski–Preiss 猜想断言，$bb(R)^(n + 1)$ 中局部 $n$-均匀测度的支撑在每个连通分支上局部落在某个次数不超过 $2$ 的非零多项式的零点集内，仿射超平面满足该结论。Bate 定理指出：若 $S subset X$ 纯 $n$-不可求长、$cal(H)^n(S) < infinity$ 且其上几乎处处下球密度为正，则把 $S$ 映成 $cal(H)^n$-零集的 $1$-Lipschitz 映射 $X -> bb(R)^m$ 构成残差且稠密的集合。Gołąb 定理说明，一维 Hausdorff 测度在紧连续统的 Hausdorff 度量极限下下半连续。
