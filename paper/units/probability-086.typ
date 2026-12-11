== 独立随机变量级数的收敛与无限卷积

设 $(Omega, cal(F), P)$ 为概率空间，$E$ 为有限维实内积空间（必要时取 $E = bb(R)^d$），$(X_k)_(k in bb(N))$ 为取值于 $E$ 的随机向量，其分布记为 $eta_k$，部分和记为 $S_n = sum_(k<n) X_k$。对 $epsilon > 0$ 与 $k in bb(N)$，严格预退出事件
$ lr({ omega in Omega | forall j <= k, norm(S_j(omega)) < epsilon }) $
记录部分和直至时刻 $k$ 始终留在半径 $epsilon$ 的球内，它与其非严格变体都关于 $k$ 递减。开球截断映射把球内的点保持不变、球外的点映为 $0$，闭球截断则把闭球外的全部质量移到原点。

#definition[无限卷积][
设 $(eta_k)_(k in bb(N))$ 为 $E$ 上的概率测度序列。其第 $n$ 个顺序卷积为 $eta_0 * ... * eta_(n-1)$，$n = 0$ 时取 $delta_0$。若该序列依弱拓扑收敛于概率测度 $mu$，则称 $mu$ 为 $(eta_k)$ 的无限卷积。若独立随机向量 $X_k$ 的分布为 $eta_k$，则 $S_n$ 的分布恰为第 $n$ 个顺序卷积，其特征函数为各 $eta_k$ 特征函数之积。弱拓扑为 Hausdorff 时极限唯一，沿连续线性映射推送保持这种收敛。
]

分部求和给出 Cesàro 平均 $A_L = frac(1, L) sum_(l=1)^L a_l$、Fejér 平均 $F_L = frac(1, L) sum_(l=1)^L frac(L - l, L) a_l$ 与 Riesz 平均之间的精确关系 $A_L - F_L = frac(1, 2) R_L$；于是在实半赋范空间中，收敛序列的 Cesàro 平均收敛到同一极限，而 Cesàro 平均、Riesz 平均与 Fejér 平均的收敛性彼此等价，极限只差常数因子。对任意复序列与任意移位参数 $L >= 1$，van der Corput 基本不等式用长度为 $L$ 的移位相关和与范数平方和控制部分和的模平方，不需要任何有界性假设。对单位模复数的部分积 $T_N$，Robbins 恒等式给出二阶矩的精确表达式，取期望后不需独立性即得
$ bb(E) abs(T_N)^2 = frac(1, N) + frac(2, N^2) sum_(n=1)^N sum_(k=1)^(n-1) op("Re") bb(E)[product_(j=k)^(n-1) W_j] $；
独立时右端由各 $abs(bb(E) W_j)$ 控制，若 $abs(bb(E) W_j) <= A < 1$，则 $bb(E) abs(T_N)^2 <= frac(1 + A, (1 - A) N)$。

#lemma[Kolmogorov 极大不等式][
设 $X_0, ..., X_(N-1)$ 相互独立、零均值且平方可积。则对任意 $epsilon > 0$，
$ P(op("max")_(k<N) norm(S_k) >= epsilon) <= frac(1, epsilon^2) sum_(k<N) bb(E) norm(X_k)^2 $。
同一结论对任意区间 $[n, n+M]$ 上的部分和成立，并可写成乘积形式与比值形式。
]
#proof[在首次越界时刻截断前缀，可使截断后的增量条件均值为零，于是各截断前缀在 $L^2$ 中两两正交；对范数平方积分并用 Markov 不等式即得。]

Ottaviani 极大不等式则不需要矩条件：只要各尾和满足 $P(norm(sum_(i=k)^(N-1) X_i) >= alpha) <= c$，最大部分和的尾概率就由 $c$ 与单个部分和的尾概率控制，其对称形式取 $beta = alpha$。

#theorem[Khinchin–Kolmogorov 单级数定理][
设 $(X_k)_(k in bb(N))$ 相互独立、零均值且平方可积。若 $sum_k bb(E) norm(X_k)^2 < infinity$，则部分和 $S_n$ 几乎必然收敛。反之，若 $(X_k)$ 几乎必然一致有界、中心化且部分和几乎必然收敛，则 $sum_k bb(E) norm(X_k)^2 < infinity$。
]
#proof[正向由极大不等式与 Borel–Cantelli 引理得到：尾部方差的可和性使 $P(op("max")_(n <= k <= m) norm(S_k - S_n) >= epsilon)$ 可和，故部分和几乎必然为 Cauchy 列。反向对停时前缀应用正交性，并结合有界性估计。]

#theorem[Kolmogorov 三级数定理][
设 $(X_k)$ 为 $bb(R)^d$ 上相互独立的随机向量，$B$ 为 $0$ 的任意有界 Borel 邻域，并令
$ tilde(X)_k = cases(X_k & "若" X_k in B, 0 & "否则") $。
则 $S_n$ 几乎必然收敛当且仅当以下三条同时成立：$sum_k P(X_k in.not B) < infinity$；$sum_k bb(E) tilde(X)_k$ 在 $bb(R)^d$ 中收敛；$sum_k op("Var")(tilde(X)_k) < infinity$。
]
#proof[充分性：越界事件只发生有限多次，故截断变量与原变量几乎处处相同，其中心化部分满足单级数定理的条件。必要性：取独立副本作对称化，由预退出事件与零一律推出越界概率可和，再用极大不等式及其逆估计得到截断均值级数收敛与截断方差可和。]

测度层面的对应结论是 Jessen–Wintner 定理。记测度均值 $bb(E)(eta) = integral x dif eta(x)$、方差 $V(eta) = integral norm(x - bb(E)(eta))^2 dif eta(x)$，在 Hilbert 空间上有 $V(eta) = integral norm(x)^2 dif eta(x) - norm(bb(E)(eta))^2$。对 $r > 0$ 令闭球截断 $eta_(k,r) = eta_k|_(overline(B)_r) + eta_k(overline(B)_r^c) delta_0$，其中 $overline(B)_r = lr({ x | norm(x) <= r })$。则 $(eta_k)$ 的无限卷积存在当且仅当 $sum_k eta_k(overline(B)_r^c) < infinity$、$sum_k bb(E)(eta_(k,r))$ 收敛且 $sum_k V(eta_(k,r)) < infinity$。结合 Lévy 等价定理——顺序卷积依弱拓扑收敛等价于任一具有分布 $eta_k$ 的独立序列的部分和几乎必然收敛——即得分布层面的完整判据。尾部分解 $mu = eta_0 * ... * eta_(k-1) * mu_"tail"$ 说明无限卷积由有限卷积与尾部卷积合成。

#corollary[Kolmogorov 方差判据强律][
设 $(X_k)_(k>=1)$ 相互独立且平方可积。若 $sum_(k>=1) op("Var")(X_k)/k^2 < infinity$，则
$ frac(1, n) sum_(l=1)^n (X_l - bb(E) X_l) -> 0 $
几乎必然。以单调递增的权重序列 $b_k$ 替代 $k$ 时有相应的加权形式。
]
#proof[令 $Y_k = X_k/k$，则 $sum_k bb(E) Y_k^2 < infinity$，由单级数定理知 $sum_k Y_k$ 几乎必然收敛，再用分部求和（Kronecker 引理）即得。]

上述判据是实质性的：在 Rademacher 乘积空间上取 $X_k(omega) = k omega_k$，得到独立、中心化、平方可积的序列，而相应的方差级数发散。同理，调和缩放的 Rademacher 部分和几乎必然收敛，未缩放者发散；几何点质量 $delta_(2^(-k) v)$ 的无限卷积为 $delta_(2 v)$，常值点质量 $delta_v$（$v != 0$）则不具有无限卷积。

最后考虑行内独立、跨行不作任何假设的三角阵列 $(X_(n,i))_(i<k_n)$ 及其行平均。若各行变量中心化且 $(2 + delta)$ 阶矩一致有界（$delta > 0$），则行平均几乎必然趋于 $0$；一致有界的情形由 Hoeffding 尾界给出同样的强律，行长的超对数增长 $k_n slash op("log") n -> infinity$ 或严格递增即足够。同一框架下，一维与多维的行经验分布函数一致收敛到行平均分布函数，其中一维情形通过分位数网格控制上确界。样本量条件是对数级的：取 $k_n = floor(op("log")_2 (n + 2)) + 1$ 与独立 Rademacher 变量，行平均几乎必然不收敛；而同一阵列取 $k_n = n + 1$ 时行平均几乎必然趋于 $0$。
