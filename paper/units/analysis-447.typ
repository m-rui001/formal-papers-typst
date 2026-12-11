== 环面上的 Sobolev 空间与全正矩阵

设 $bb(T)^d = (bb(R) slash bb(Z))^d$ 赋归一化 Haar 概率测度，对 $k in bb(Z)^d$ 记 $w(k) = 1 + sum_i k_i^2$，并以 $hat(f)(k)$ 表示 $f$ 的第 $k$ 个 Fourier 系数。

#definition[实阶周期 Sobolev 空间][
设 $s in bb(R)$。称 $f in L^2(bb(T)^d)$ 属于 $H^s(bb(T)^d)$，若
$ sum_(k in bb(Z)^d) w(k)^s abs(hat(f)(k))^2 < infinity . $
该级数给出 $H^s(bb(T)^d)$ 上的 Hilbert 空间范数。当 $s_1 <= s_2$ 时有连续的压缩嵌入 $H^(s_2) arrow.r.hook H^(s_1)$，且有限频率截断在 $H^s$ 中稠密。
]

#theorem[Sobolev 嵌入及其尖锐性][
设 $k$ 为非负整数。若 $s > d/2 + k$，则 $H^s(bb(T)^d)$ 连续地嵌入 $C^k(bb(T)^d)$：每个元素几乎处处等于一个具有 $C^k$ 周期提升的函数，且各阶导数被 $H^s$ 范数一致控制。临界阶 $s = d/2 + k$ 上嵌入失效。此外，光滑函数恰好是所有阶 Sobolev 空间的交：$ C^infinity(bb(T)^d) = inter.big_(s in bb(R)) H^s(bb(T)^d) $。
]
#proof[关键在于格点上逆权的可和性：当 $r > d/2$ 时 $sum_k w(k)^(-r)$ 收敛。对 Fourier 级数及其 $k$ 阶导数逐项使用 Cauchy–Schwarz 不等式，即得绝对一致收敛与导数界。临界情形由对数型频率截断给出反例。]

在尺度化的环面 $bb(T)_L^d = (bb(R) slash L bb(Z))^d$ 上，符号为 $sigma$ 的 Fourier 乘子把第 $k$ 个模乘以 $sigma(k)$；若 $abs(sigma(k)) <= C w(k)^((s_1 - s_2)/2)$，它便给出连续映射 $H^(s_1) -> H^(s_2)$。特别地，坐标偏导 $partial_i$ 与周期 Laplace 算子 $Delta$ 分别把 $H^(m+1)$、$H^(m+2)$ 连续地映到 $H^m$，并有 $ norm(u)_(H^1)^2 = norm(u)_(L^2)^2 + sum_i norm(partial_i u)_(L^2)^2 $。

设 $K_epsilon$ 是支集在 $(-epsilon, epsilon)$ 内、积分为 $1$ 的光滑偶核，$J_epsilon$ 为相应的周期 Friedrichs 磨光。则 $J_epsilon$ 在每个 $H^s$ 中强收敛于恒等映射，并与求导交换；对 $1$-周期的 $C^1$ 函数 $a$ 与 $f in L^2([0,1])$，换位子 $ K_epsilon' * (a f) - a (K_epsilon' * f) - a' (K_epsilon * f) $ 在 $L^2([0,1])$ 中趋于零。

#definition[全正矩阵与符号变化][
设 $A$ 为 $m times n$ 实矩阵。若所有行、列指标严格递增的 $r times r$ 子式均为正，则称 $A$ 全正；若这些子式均非负，则称 $A$ 全非负；只对不超过某阶 $r_0$ 的子式作要求时，相应地称为 $r_0$ 阶全正或全非负。以 $r$ 元递增指标集为指标的矩阵 $A_([r])$，其元素为相应的 $r$ 阶子式，称为 $r$ 阶复合矩阵。向量 $u$ 的符号变化数 $S(u)$ 是去掉零分量后相邻分量异号的次数，并约定 $S(0) = -1$。
]

#theorem[Fekete 判别与 Whitney 稠密性][
实矩阵全正当且仅当它的所有连续子式均为正。全非负矩阵构成闭集，且恰为全正矩阵的闭包；逐阶版本同样成立。
]
#proof[必要性直接来自定义。充分性对子式阶数归纳，其核心是三项 Plücker 型恒等式以及下三角矩阵的分解。闭性由行列式的连续性得到，而稠密性由高斯磨光核给出的全正矩阵与乘积封闭性得到。]

#theorem[变差缩减与符号一致性][
对实矩阵 $A$ 与非零向量 $x$，记 $S^-$、$S^+$ 分别为严格与弱符号变化数。则 $A$ 全正当且仅当对每个非零 $x$ 都有 $S^-(A x) <= S^+(x)$，且等号成立时 $A x$ 的首、末非零分量与 $x$ 的首、末非零分量同号；全非负矩阵有相应的非严格刻画。又若 $1 <= m < n$ 且 $n times m$ 矩阵 $X$ 列满秩，则 $X$ 是 $(m-1)$-变差有界的当且仅当 $X$ 是 $m$ 阶符号一致的；严格 $m$ 阶符号一致的矩阵总是 $(m-1)$-变差有界的。
]
#proof[充分性沿 $x$ 的符号块对列作聚合，所得矩阵仍全正，再对阶数归纳。必要性则取交错符号向量并考察相应子式的符号。符号一致性与变差有界的等价性由同一论证配合秩条件得到。]

若 $A$ 是 $n times n$ 实振荡矩阵，即 $A$ 全非负且某个正整数幂全正，则 $A$ 有 $n$ 个互不相同、严格为正且严格递减的实特征值，并可实对角化。有限个单位双对角阵与正对角阵之积（其中上、下因子各至少一个）的每个复合矩阵均本原，因而这样的矩阵是振荡矩阵。全非负矩阵还满足 Koteljanskii 不等式：$ op("det") A[I union J] op("det") A[I inter J] <= op("det") A[I] op("det") A[J] $，其特例是 Hadamard 不等式 $ op("det") A <= product_i A_(i i) $。典型例子包括核矩阵 $(exp(x_i y_j))$、Vandermonde 矩阵与 Cauchy 矩阵，它们在节点严格递增时全正；下三角 Pascal 矩阵则全非负。
