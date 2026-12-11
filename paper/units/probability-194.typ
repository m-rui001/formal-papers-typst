== 规范维纳空间、等距正态过程与多重指标 Hermite 基

取配置空间 $Omega = bb(N) -> bb(R)$，其上赋予标准正态测度 $gamma$ 的可数重乘积 $mu = product.co_(k in bb(N)) gamma$。对 $N in bb(N)$，令 $r_N : Omega -> bb(R)^N$ 为取前 $N$ 个坐标的映射，则 $mu$ 沿 $r_N$ 的推前测度恰为 $N$ 重标准正态乘积测度 $gamma^N$。于是各坐标在 $mu$ 下相互独立且均服从标准正态分布，这就是维纳空间的序列模型。

#definition[切 Hilbert 空间与坐标正态族][
  切 Hilbert 空间取为 $cal(H) = L^2(bb(R))$，即关于 Lebesgue 测度平方可积的实函数空间，内积记作 $lr(chevron.l f, g chevron.r)$。对每个 $k in bb(N)$，坐标函数 $X_k (omega) = omega_k$ 属于 $L^2(mu)$，并且族 $(X_k)_(k in bb(N))$ 在 $L^2(mu)$ 中标准正交。
]

设 $(h_k)_(k in bb(N))$ 为 $cal(H)$ 中的 Hermite 函数标准正交基。存在线性等距 $T : cal(H) -> L^2(mu)$，使 $T h_k = X_k$ 对每个 $k$ 成立；换言之，$cal(H)$ 与 $L^2(mu)$ 通过 Hermite 函数与坐标正态族相互等同。此等距把切空间中的任意元素 $h$ 送到其形式展开所对应的坐标级数平方可积极限，从而把抽象的等距正态过程与具体的坐标序列模型联系起来。

#theorem[规范等距正态过程][
  存在线性映射 $W : cal(H) -> (Omega -> bb(R))$，使 $h |-> W(h)$ 是 $Omega$ 上的等距正态高斯过程：对任意 $h_1, dots, h_n in cal(H)$，随机向量 $(W(h_1), dots, W(h_n))$ 服从均值为零、协方差为 $lr(chevron.l h_i, h_j chevron.r)$ 的联合正态分布。由 $W$ 诱导的 $L^2$-等距 $cal(H) -> L^2(mu)$ 与上述 $T$ 重合。
]

#proof[
  取 $cal(H)$ 的一组向量基，为每个基向量选取其 $T$-像的可测代表，再线性延拓得到处处有定义的线性映射 $W$。有限维分布由 Gram 矩阵决定，故 $W$ 是等距正态过程；由构造，其诱导的 $L^2$-等距就是 $T$。
]

过程的联合分布完全由 Gram 矩阵决定。

#theorem[Gram 矩阵决定联合分布][
  设 $(g_i)_(i in I)$ 与 $(g'_i)_(i in I)$ 是 $cal(H)$ 中的两族元素，若对一切 $i, j in I$ 有 $lr(chevron.l g_i, g_j chevron.r) = lr(chevron.l g'_i, g'_j chevron.r)$，则随机族 $(W(g_i))_(i in I)$ 与 $(W(g'_i))_(i in I)$ 在 $mu$ 下同分布。
]

#proof[
  两族的有限维分布均为协方差由同一 Gram 矩阵给出的中心化联合正态分布，因而有限维分布相同，再由柱集测度的唯一性得到整体同分布。
]

特别地，若 $e : I -> cal(H)$ 是有限标准正交族，则 $omega |-> (W(e_i)(omega))_(i in I)$ 把 $mu$ 推前为乘积标准正态测度 $gamma^I$。

#proposition[线性等距不变性][
  设 $U : cal(H) -> cal(H)$ 为线性等距。则对任意指标族 $(g_i)_(i in I)$，随机族 $(W(U g_i))_(i in I)$ 与 $(W(g_i))_(i in I)$ 同分布；特别地，整个过程 $(W(h))_(h in cal(H))$ 的分布在 $U$ 下不变。
]

#proof[
  线性等距保持内积，故两族的 Gram 矩阵相同，应用上一条定理即可。
]

#definition[多重指标 Hermite 多项式][
  设 $alpha = (alpha_k)_(k in bb(N))$ 是仅有限多个分量非零的自然数指标，记其支撑为 $S(alpha) = lr(\{ k in bb(N) | alpha_k != 0 \})$。定义
  $ H_alpha (omega) = product_(k in S(alpha)) frac(H_(alpha_k)(omega_k), sqrt((alpha_k)!)) , $
  其中 $H_n$ 为 $n$ 次 Hermite 多项式；归一化因子取为 $sqrt((alpha_k)!)$ 的倒数。
]

#theorem[多重指标 Hermite 基][
  族 $(H_alpha)_(alpha)$ 在 $L^2(mu)$ 中标准正交，且其线性张成在 $L^2(mu)$ 中的正交补为零；因此它构成 $L^2(mu)$ 的一组以多重指标为下标的 Hilbert 基。
]

#proof[
  各坐标相互独立，故不同指标对应的多项式正交，而同一指标的平方积分由单变量 Hermite 多项式的归一化正交性化为 $1$。完备性则由每个坐标上的多项式在单变量 $L^2$ 中稠密、结合可数乘积结构得到。
]

作为基的向量 $H_alpha$ 的几乎处处代表可以取为上述处处有定义的多项式函数本身。

上述构造给出了经典维纳空间的一种无泛函分析负担的模型：配置空间只是实数序列，测度是可数乘积测度，过程则由 Hermite 函数基与坐标函数之间的等距实现。有限维投影 $r_N$ 的推前测度为标准正态乘积测度，因此关于 $W$ 的有限维结论可以先在有限重乘积空间上验证，再通过可数乘积结构推广。
