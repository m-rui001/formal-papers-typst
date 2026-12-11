== 多重检验、协方差校准与低次似然比

设 $iota$ 为有限假设指标集，$cal(X)$ 为可测空间，$(H_i)_(i in iota)$ 为零假设族，其中每个 $H_i$ 是 $cal(X)$ 上概率测度的集合。给定测度 $mu$，真零假设集为 $H_0(mu) = lr(\{ i in iota | mu in H_i \})$，其补集为真备择集。对选择集 $S subset.eq iota$，错误发现数为 $abs(S inter H_0(mu))$，错误未发现数为 $abs(H_0(mu)^c without S)$；二者分别除以 $op("max")(abs(S), 1)$ 与 $op("max")(abs(H_0(mu)^c), 1)$ 得错误发现比例与错误未发现比例，它们关于 $mu$ 的积分即错误发现率与错误未发现率，二者之和为联合检验风险。

#definition[同时置信包络与相干性][
设 $V$ 为 $iota$ 的子集到 $bb(N)$ 的函数。若对每个 $mu in cal(F)$，事件
$ lr(\{ x | forall S subset.eq iota, V_x(S) >= abs(S inter H_0(mu)) \}) $
可测且其 $mu$-测度至少为 $1 - alpha$，则称 $x mapsto V_x$ 为族 $cal(F)$ 上水平 $alpha$ 的同时错误发现置信包络。称 $V$ 为相干包络，若它是次可加插值算子
$ S mapsto op("min")_(U subset.eq iota) lr(( V(U) + V(S without U) )) $
的不动点。
]

在归一化 $V(emptyset) = 0$ 下，相干性等价于单调性与次可加性，也等价于对不交的 $S_1, S_2$ 有 $V(S_1) <= V(S_1 union S_2) <= V(S_1) + V(S_2)$。插值算子逐点不增且不幂等，但迭代至多 $sum_S V(S)$ 次即稳定为 $V$ 的最大相干下界。由二值局部检验族经闭检验得到的包络——对每个 $A$ 先取局部检验在 $A$ 的所有超集上的最小值，再取使该最小值为零的 $A subset.eq S$ 的最大基数——总是相干的，并在真零假设集上的局部检验水平为 $alpha$ 时给出水平 $alpha$ 的同时覆盖。

图形化检验把局部水平与转移系数编码为活跃集上的有向加权图。

#theorem[图形化检验的正则性与加权子图不变性][
设检验图在活跃集 $A$ 上具有局部水平 $alpha_l >= 0$ 与转移系数 $g_(l k) >= 0$，满足 $sum_(l in A) alpha_l <= alpha$ 且每行转移系数之和不超过 $1$。拒绝活跃节点 $j$ 后，对 $l, k in A without \{j\}$，$l != k$，令
$ alpha_l' = alpha_l + alpha_j g_(j l), quad g_(l k)' = frac(g_(l k) + g_(l j) g_(j k), 1 - g_(l j) g_(j l)) $。
则更新后的图仍为同一水平 $alpha$ 的正则检验图。对非负权重 $w$ 与活跃集 $I$，取
$ alpha_l = frac(w_l, sum_(r in I) w_r) alpha, quad g_(l k) = frac(w_k, sum_(r in I without \{l\}) w_r) $
所得的加权 Bonferroni 图是正则的，且拒绝 $j in I$ 后恰为活跃集 $I without \{j\}$ 上的同一加权图。
]

参考族由指标集 $kappa$、区域 $R_k subset.eq iota$ 与阈值 $zeta_k in bb(N)$ 组成；与它相容的零配置是满足 $abs(A inter R_k) <= zeta_k$（对一切 $k in kappa$）的集合 $A$。相应的最优包络为 $V^*(S) = op("max")_A abs(S inter A)$，其中 $A$ 取遍相容零配置。数据依赖的参考族 $(R_x, zeta_x)$ 的联合错误率是事件“存在 $k$ 使 $R_x(k)$ 中的错误发现数超过 $zeta_x(k)$”的概率对 $mu in cal(F)$ 的上确界。

#theorem[参考族包络的对偶与森林等式][
对任意参考族与任意选择集 $S$，定义
$ V^star(S) = op("min")_(Q subset.eq kappa) lr(( sum_(k in Q) op("min")(zeta_k, abs(S inter R_k)) + abs(S without union.big_(k in Q) R_k) )) $。
则 $V^*(S) <= V^star(S)$，且最小值可在每个成员都满足 $zeta_k < abs(S inter R_k)$ 的子集 $Q$ 上取到，此时和式中的 $op("min")(zeta_k, abs(S inter R_k))$ 可换成 $zeta_k$。若参考族具有森林结构，即任意两个区域或不相交或相互包含，则对一切 $S$ 有 $V^*(S) = V^star(S)$。若数据依赖参考族的联合错误率不超过 $alpha$，则 $x mapsto V^*(R_x, zeta_x)$ 是水平 $alpha$ 的同时置信包络。
]

线性步进程序由非减阈值 $tau_k$ 与 $p$ 值向量给出：拒绝计数 $K$ 是满足 $abs(lr(\{ i | p_i <= tau_k \})) >= k$ 的最大 $k$，拒绝集 $lr(\{ i | p_i <= tau_K \})$ 的基数恰为 $K$。Benjamini–Hochberg 程序取 $tau_k = alpha k / abs(iota)$，单步 Bonferroni 程序取阈值 $alpha / abs(iota)$；后者在真零假设的 $p$ 值边际超均匀时控制族错误率，且其拒绝集总是包含于步进程序的拒绝集。Romano–Wolf 逐步下降程序依临界值映射逐步放宽阈值，用于控制至少 $k$ 个错误发现的概率。

#theorem[步进程序与 e 值的误差控制][
记 $m = abs(iota)$，$I_0 = H_0(mu)$，$alpha in lr([0, 1])$，$S$ 为 Benjamini–Hochberg 拒绝集。若 $I_0$ 中各 $p$ 值超均匀，且每个 $P_i$（$i in I_0$）与其余坐标独立，则
$ bb(E)[ abs(S inter I_0) / op("max")(abs(S), 1) ] <= frac(alpha abs(I_0), m) $，
当零假设边缘分布为 $lr([0, 1])$ 上均匀分布时取等号。若 $p$ 值族在 $I_0$ 上满足正回归依赖，则同一上界仍然成立。对任意依赖结构，若 $e_i >= 0$ 且 $bb(E)[e_i] <= 1$（$i in I_0$），则阈值取 $m / (alpha k)$ 的 e-BH 程序的错误发现率不超过 $alpha abs(I_0) / m$；闭 e-BH 拒绝集包含 e-BH 拒绝集并同样控制错误发现率，闭算术平均程序的拒绝集控制族错误率。
]

多元统计部分围绕协方差矩阵的估计与校准。线性收缩 $(1 - lambda) S + lambda T$ 保持对称性与半正定性，当目标 $T$ 正定时只要 $lambda > 0$ 即得正定矩阵；Ledoit–Wolf 方法通过极小化 Frobenius 风险给出收缩系数的非渐近界。对独立的矩阵正态观测 $X_i tilde.eq cal("MN")(M_i, U, V_i)$，合并散度矩阵为 $sum_i (X_i - M_i) V_i^(-1) (X_i - M_i)^top$，负对数似然 $N op("log") op("det") U + op("tr")(U^(-1) S)$ 由矩阵对数行列式不等式在正定锥上唯一地取到全局极小 $N^(-1) S$；散度矩阵奇异时似然在该锥上无界。

#theorem[Mahalanobis 形式与 Hotelling 统计量的精确校准][
设 $S$ 为 $p$ 阶正定矩阵，$mu in bb(R)^p$，$d_S^2(x, mu) = chevron.l x - mu, S^(-1)(x - mu) chevron.r$。它在可逆仿射变换下不变：同时令 $x mapsto L x + b$、$mu mapsto L mu + b$、$S mapsto L S L^top$，其值不变。若 $X$ 服从位置 $mu$、尺度 $S$、自由度 $nu > 2$ 的多元 $t$ 分布，则 $d_S^2(X, mu)$ 经只依赖于 $p$ 与 $nu$ 的线性缩放后服从 Fisher–Snedecor 分布；取 $S = frac(nu - 2, nu) V$ 时其协方差矩阵恰为 $V$。特别地，若 $Z tilde.eq cal(N)_p(0, S)$ 与 $W tilde.eq cal(W)_p(nu, S)$ 独立且 $1 <= p <= nu$，则 $frac(nu - p + 1, p) chevron.l Z, W^(-1) Z chevron.r$ 服从自由度为 $(p, nu - p + 1)$ 的 Fisher–Snedecor 分布。
]

固定设计的多元高斯线性回归中，最小二乘系数为 $hat(M) = Y X^top (X X^top)^(-1)$，残差协方差估计为 $frac(1, D) Y (I_D - X^top (X X^top)^(-1) X) Y^top$；在设计矩阵行满秩且 $d + p <= D$ 时，预测统计量精确服从自由度为 $(p, D - (d + p) + 1)$ 的 Fisher–Snedecor 分布。切片逆回归在条件期望为仿射的线性条件下，用各切片条件均值的张成空间恢复中心子空间。成分数据方面，开单纯形上的 Aitchison 扰动与数乘经中心化对数比变换分别化为逐坐标加法与数乘，加性对数比变换给出线性化坐标。双向二维主成分分析则用 Ky Fan 前缀和不等式同时控制左右两个方向上的投影散度。

低次方法把上述变分原理用于有限概率空间：设 $mu, nu$ 为有限空间 $Omega$ 上的概率测度，$L^2(mu)$ 内积为 $chevron.l f, g chevron.r_mu = bb(E)_mu[f g]$；对线性子空间 $V$，记 $L_V$ 为似然比 $dif nu / dif mu$ 在 $V$ 上的正交投影。

#theorem[低次似然比的变分刻画与噪声收缩][
若 $1 in V$ 且 $mu, nu$ 为概率测度，则
$ norm(L_V)_mu = op("max") lr(\{ bb(E)_nu[f] | f in V, norm(f)_mu = 1 \}) $，
且右端的最大值恰由归一化后的 $L_V$ 取得。对 Erdős–Rényi 零模型与度至多 $D$ 的边多项式子空间，Walsh 字符 $chi_S$ 给出
$ norm(L_(<= D))^2_(H_0) = sum_(abs(S) <= D) (bb(E)_(H_1)[chi_S])^2 >= 1 $。
若以概率 $delta$ 独立重采样每条边，则 $bb(E)_(T_delta nu)[chi_S] = (1 - delta)^(abs(S)) bb(E)_nu[chi_S]$，从而噪声后的低次似然比范数平方不增，低次硬度在重采样下保持。
]

Hopkins 的低次猜想断言：若度数为多项式阶的低次似然比范数一致有界，则零模型与备择之间不存在多项式时间的强检测器；其平稳情形，即备择取零模型本身时，范数恒为 $1$，这一结论无条件成立。
