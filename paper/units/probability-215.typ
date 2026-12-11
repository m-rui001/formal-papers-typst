== 随机逼近的方差缩减与双时间尺度迭代

本节在实内积空间中讨论随机逼近的三类方差缩减机制：有限总体上的无放回小批量抽样、周期重置的 SPIDER 递推以及带动量的 STORM 递推，最后把它们与双时间尺度迭代的跟踪分析结合起来。

#definition[小批量平均与无放回方差][设 $E$ 为实内积空间，$S$ 为有限总体，$v : S -> E$。对 $B subset.eq S$，令
$ bar(v)_B = frac(1, abs(B)) sum_(r in B) v_r $。
当 $1 <= b <= abs(S)$ 时，定义无放回均匀小批量方差为
$ V_b (S, v) = frac(1, binom(abs(S), b)) sum_(abs(B) = b) norm(bar(v)_B - bar(v)_S)^2 $。
]

#theorem[有限总体上的方差恒等式与上界][设 $abs(S) >= 2$，$1 <= b <= abs(S)$。则 $V_b (S, v)$ 等于总体离差平方和
$ sum_(r in S) norm(v_r - bar(v)_S)^2 = sum_(r in S) norm(v_r)^2 - abs(S) norm(bar(v)_S)^2 $
乘以一个只依赖于 $b$ 与 $abs(S)$ 的显式因子。特别地，若对所有 $r in S$ 有 $norm(v_r) <= M$，则
$ V_b (S, v) <= frac(M^2, b) $。
]

#proof[对每个 $B$ 展开平方并交换求和次序，利用等势子集之间元素两两对称的计数恒等式即可得到精确公式；范数有界时把离差平方和控制在 $M^2$ 的倍数以内，除以 $b$ 后即得所述上界。]

同样的结论适用于逐分量 Lipschitz 的算子族：若对每个 $r in S$ 有 $norm(g_r (x) - g_r (y)) <= L norm(x - y)$，则相应的小批量方差由 $L^2$ 与输入差的均方控制。空集、单点与常值向量族的情形，以及平均对向量族的加性与实数齐次性，均由定义直接得到。

设 $q >= 1$ 为刷新周期，记刷新指标 $s_q (k) = k - k mod q$，它是不超过 $k$ 的最后一个刷新时刻。

#lemma[周期重置的窗口表示][若序列 $e_k, xi_k$ 满足 $e_k = 0$（当 $k mod q = 0$）以及 $e_(k+1) = e_k + xi_(k+1)$（当 $(k+1) mod q != 0$），则
$ e_k = sum_(s_q (k) < j <= k) xi_j $。
又若 $a_j >= 0$ 且 $sum_j a_j < infinity$，则
$ sum_k sum_(s_q (k) < j <= k) a_j <= q sum_j a_j $。
]

#proof[第一式对窗口长度归纳；第二式只需注意每个指标至多落入 $q$ 个相邻的刷新窗口。]

#theorem[SPIDER 误差的平方可和与几乎必然收敛][设在概率空间上，$e_k$ 在刷新步取零，非刷新步上的增量 $xi_(k+1)$ 构成关于滤子的平方可积鞅差，且 $sum_j bb(E) norm(xi_j)^2 < infinity$。则
$ bb(E) norm(e_k)^2 = sum_(s_q (k) < j <= k) bb(E) norm(xi_j)^2 $，
从而 $sum_k norm(e_k)^2 < infinity$ 几乎必然成立，因而 $e_k -> 0$ 几乎必然。
]

#proof[鞅差的正交性使窗口内增量的平方范数积分相加，得到二阶矩恒等式；再由窗口的双计数界知 $sum_k bb(E) norm(e_k)^2$ 有限，应用单调收敛即得几乎必然平方可和，而窗口表示又给出 $e_k$ 为可和级数的尾和。]

若非刷新步上有 $bb(E) norm(xi_j)^2 <= L^2 bb(E) norm(Delta_j)^2$ 且右端可和，则同样的平方可和与几乎必然收敛成立。

STORM 的分析以独立新息为出发点：若 $X$ 关于 $m$ 可测而新息 $Z$ 与 $m$ 独立，则 $phi (X, Z)$ 的条件二阶矩被可积函数 $M(X)$ 控制；把条件期望从估计量中减去只会减小条件方差。

#theorem[STORM 的一步收缩与有限时域误差界][设 $0 <= beta <= 1$，$e_t$ 关于 $m$ 强可测且平方可积，$delta_1, delta_2$ 的条件期望都为零，且 $e_(t+1)$ 是 $e_t$、$delta_1$、$delta_2$ 的线性组合，其系数由 $beta$ 给出。则 $bb(E)[norm(e_(t+1))^2 | m]$ 不超过当前误差的二阶矩按 $beta$ 的平方系数收缩后的量，加上两个增量条件二阶矩的加权和。若逐步期望收缩成立且权 $eta_t$ 逐样本非增，则加权误差和由初始误差与累积噪声控制。
]

#proof[在条件期望下展开平方，交叉项由增量的中心性消失；再对逐步不等式按 $t$ 求和并利用权的单调性作望远镜相消。]

在独立均匀随机停止时刻 $tau$ 处，Cauchy–Schwarz 不等式给出 $bb(E) norm("grad" f (x_tau)) <= frac(1, sqrt(T)) bb(E) sqrt(sum_(t < T) norm("grad" f (x_t))^2)$，这是把有限时域界转成梯度范数界的标准手段。去掉 $delta_2$ 的中心化条件后，一步收缩不再成立；对 $0 < p <= 1$ 的凹幂 Jensen 不等式在 $p > 1$ 时也失效。

最后考虑两条时间尺度耦合的迭代。

#definition[耦合的双时间尺度迭代][设 $E$ 为实向量空间，$F : E times S times bb(R) -> E$，$M_n : E -> E$，$f : E -> bb(R)$，$Gamma : bb(R) -> bb(R)$，步长序列为 $a_n$ 与 $a'_n$。给定初值 $(x_0, lambda_0)$，令
$ x_(n+1) = x_n + a_n (F(x_n, Y_n, lambda_n) - x_n + M_(n+1) (x_n)) $，
而慢变量 $lambda_(n+1)$ 以步长 $a'_n$ 更新，其漂移由 $f(x_n)$ 与 $Gamma(lambda_n)$ 给出。
]

#theorem[快时间尺度迭代的有界性与跟踪误差][若 $0 <= a_k <= 1$，$0 <= alpha < 1$，且 $norm(F(x_k, Y_k, lambda_k) + M_(k+1) (x_k)) <= K + alpha norm(x_k)$，则
$ norm(x_n) <= product_(k = N)^(n-1) (1 - (1 - alpha) a_k) norm(x_N) + frac(K, 1 - alpha) $。
设 $x^* (lambda)$ 为平均算子 $x mapsto sum_i pi (w, i) F(x, i, lambda)$ 的公共不动点，$z_n$ 为从 $x_(n_0)$ 出发的确定性比较轨道，则 $norm(z_n - x^* (lambda_n))$ 以 $exp(-(1 - alpha) (C_n - C_(n_0)))$ 的速率衰减，其中 $C_n = sum_(k < n) a_k$，余项正比于 $lambda$ 的漂移量。若 $Gamma$ 为 $1$-Lipschitz 且有不动点 $beta$，$f(x^* (beta)) = 0$，且 $f(x^* (lambda))$ 在 $beta$ 两侧具有线性斜率界，则慢变量的误差同样由该漂移量线性控制。
]

#proof[第一步把递推代入范数并对线性增长条件作归纳，乘积因子由步长不超过 $1$ 保证非负。跟踪界则是对比较轨道与不动点之差应用同一收缩估计，再用 $x^*$ 关于 $lambda$ 的 Lipschitz 稳定性控制漂移带来的扰动；慢变量部分把该扰动代入斜率界即可。]
