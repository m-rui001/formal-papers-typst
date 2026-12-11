== 自由局部凸空间、Alexiewicz 范数与 Asplund 空间

设 $eta$ 为实直线上的有限支撑函数，以下称为有限脉冲分布。固定阻尼参数 $alpha$（非负实数或 $infinity$），令阻尼核 $k_alpha (d) = exp(- alpha d)$，$alpha = infinity$ 时取 $d = 0$ 处的示性函数，并定义因果部分和 $S_alpha (eta, t) = sum_(s in "supp" eta, s <= t) eta(s) k_alpha (t - s)$。

#definition[指数阻尼的 Alexiewicz 范数][
$ norm(eta)_alpha = max_(t in "supp" eta) abs(S_alpha (eta, t)) $，$eta = 0$ 时取 $0$。
]

对一切 $t$ 有逐点界 $abs(S_alpha (eta, t)) <= norm(eta)_alpha$，且最大值可在任何包含支撑的非空有限集上取到；滞后小于最小脉冲间距时范数保持稳定。取所有区间上截断部分和的最大值得到双侧差异范数 $D_alpha (eta)$，它满足 $norm(eta)_alpha <= D_alpha (eta) <= 2 norm(eta)_alpha$。分布 $eta$ 还线性单射地嵌入为符号测度 $sum_t eta(t) delta_t$，其在 $(-infinity, t]$ 上的取值正是 $S_0 (eta, t)$。

下双对角差分矩阵给出了未阻尼单位球的一个刻画，并给出全变差界 $2N - 1$。对整数值分布，带符号前缀截断给出范数恰为 $1$ 的一层，剥离后范数减 $1$，迭代即得单位范数分解。在支撑或给定格点上取部分和平方和的平方根，则得到欧氏型的 leaky 范数。把序列 $u$ 视为整数时刻上的脉冲，即得离散 Alexiewicz 范数 $max_n abs(sum_(k <= n) u_k beta^(n - k))$；把部分和换成阻尼积分原语 $integral_0^t k_alpha (t - s) f(s) dif s$，便得到积分型的 Alexiewicz 范数与差异。

设 $X$ 为拓扑空间。其上有限支撑实值函数构成的向量空间赋予使典范映射 $delta : X -> L(X)$、$x |-> delta_x$ 连续的最细局部凸实拓扑，所得的 $L(X)$ 称为自由局部凸空间。

#theorem[自由局部凸空间的泛性质][
设 $E$ 为实局部凸空间。每个连续映射 $f : X -> E$ 唯一地延拓为连续线性映射 $L(X) -> E$，从而 $C(X, E)$ 与连续线性映射空间 $"Hom"_c (L(X), E)$ 自然同构。
]

映射 $delta$ 单射，其像的线性张成为全空间。若 $X$ 完全正则，则 $delta$ 是拓扑嵌入；若 $X$ 是 Tychonoff 空间，则 $L(X)$ 是 Hausdorff 的且 $delta$ 是闭嵌入。连续映射诱导函子作用，同胚诱导拓扑线性同构，满射诱导满射，而商映射诱导商映射。增广泛函的核 $L_0 (X)$ 是闭超平面，且任取基点有 $L(X) tilde.equiv L_0 (X) times bb(R)$。

对伪度量 $d$，Arens–Eells 半范数在 $L_0 (X)$ 上取所有表示的代价下确界。

#theorem[Kantorovich–Rubinstein 对偶][
$L_0 (X)$ 中元素 $v$ 的 Arens–Eells 半范数等于 $abs(lr(chevron.l f, v chevron.r))$ 在所有 $d$-非扩张函数 $f : X -> bb(R)$ 上的上确界；固定基点时可只取在该点为零的函数。
]

整数 Arens–Eells 半范数与实的一致。$L_0 (X)$ 的拓扑由全体连续伪度量的 Arens–Eells 半范数生成，自由阿贝尔拓扑群 $A(X)$ 典范地拓扑嵌入 $L(X)$，在 Tychonoff 情形下是闭嵌入。空间 $L(X)$ 完备当且仅当 $L_0 (X)$ 完备；离散空间时它总是完备的。典范映射 $L(X) -> L(beta X)$ 有稠密像，在伪紧空间上是拓扑嵌入，故非紧伪紧空间给出不完备的自由局部凸空间。若 $j : Y -> X$ 是嵌入且 $Y$ 上每个连续伪度量可延拓到 $X$，则 $L(Y) -> L(X)$ 与 $A(Y) -> A(X)$ 都是拓扑嵌入；仿紧 Hausdorff 空间的闭子集与 Tychonoff 空间的紧子集满足此条件。此外 $L(X_1 union.sq X_2) tilde.equiv L(X_1) times L(X_2)$。

设 $E, F$ 为实拓扑向量空间。称 $f : E -> F$ 在 $x_0$ 处有有界 Fréchet 导数 $f'$，若对每个有界集 $B$ 与 $F$ 的零邻域 $V$，当 $t -> 0$ 且 $t != 0$ 时，差 $t^(-1) (f(x_0 + t x) - f(x_0)) - f'(x)$ 对 $x in B$ 一致地落入 $V$。这种导数是 Gâteaux 导数，且在 Hausdorff 情形唯一；可微性是局部性质，并沿开满射、界覆盖的连续线性映射下降。

#definition[Asplund 空间][
若 $E$ 上每个非空开凸集上的连续凸函数的有界 Fréchet 可微点集稠密，则称 $E$ 为 Asplund 空间；把有界 Fréchet 可微性换成 Gâteaux 可微性，得到弱 Asplund 空间。
]

Sharp 定理断言每个可分 Baire 实拓扑向量空间都是弱 Asplund 空间。在局部凸空间中，各可微性类可由全局连续凸函数的稠密可微点集刻画；借助渐近半范数，即连续、全局凸、偶且满足 $lambda^(-1) f(lambda x) -> g(x)$ 的函数，弱 Asplund 性质等价于每个渐近半范数在稠密 $G_delta$ 集上 Gâteaux 可微。凸性条件不可去。

#theorem[Namioka–Phelps 定理][
实 Banach 空间是 Asplund 空间，当且仅当它的每个可分子空间的强对偶都可分；此时每个连续半范数在稠密 $G_delta$ 集上 Fréchet 可微。
]

赋范空间上 Fréchet 可微性空间与 Asplund 空间重合，且凸函数的 Fréchet 可微点集自动是 $G_delta$ 集。开映射因子定理保证弱 Asplund 的完全可伪度量空间的开线性商仍为弱 Asplund；任意多个 Asplund Banach 空间的笛卡尔积仍为 Asplund 空间。空间 $ell^1 (bb(N))$ 是弱 Asplund 空间但不是 Asplund 空间。

对 Tychonoff 空间 $X$ 与 $bb(K) = bb(R)$ 或 $bb(C)$，$L(X)$ 典范同构于 $C_p (X, bb(K))$ 的强对偶。称子集 $s subset X$ 函数有界，若每个连续实函数在 $s$ 上有界。$C_p (X, bb(K))$ 总是拟桶式的。

#theorem[Buchwalter–Schmets 定理][
设 $X$ 为 Tychonoff 空间。$C_p (X, bb(K))$ 是桶式空间，当且仅当 $X$ 的每个函数有界子集都是有限集。
]
