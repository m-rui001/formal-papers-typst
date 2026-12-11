== 序贯分析：停时、e 过程与变点检测

设 $Omega$ 为样本空间，$cal(F) = (cal(F)_n)_(n in bb(N))$ 为离散时间滤流，$P$ 为其上的概率测度。取值于 $bb(N) union \{infinity\}$ 的随机时间 $tau$ 称为停时，若对每个 $n$ 事件 $lr(\{ tau <= n \})$ 属于 $cal(F)_n$；过程 $X$ 在 $tau$ 处的取值记为 $X_tau$。

#definition[e 变量、检验超鞅与 e 过程][
可积随机变量 $E$ 称为 $P$ 下的 e 变量，若 $E >= 0$ 几乎处处成立且 $integral E dif P <= 1$。适应过程 $M$ 称为检验超鞅，若它是非负超鞅且 $integral M_0 dif P <= 1$；若 $M$ 同时是鞅，则称检验鞅。适应过程 $(E_n)$ 称为 e 过程，若它几乎处处非负，且对任意停时 $tau$，$tau < infinity$ 处的停止值 $E_tau$ 仍为 e 变量。
]

有界停时下的可选停止给出 $bb(E)[M_tau] <= bb(E)[M_0]$，对鞅则取等号；对无界停时，Fatou 型可选停止定理表明非负超鞅的停止值仍可积且期望不增。

#theorem[Ville 最大不等式][
设 $M$ 为非负超鞅且 $bb(E)[M_0] < infinity$，则对任意 $epsilon > 0$，
$ P lr(\{ omega : exists n in bb(N), M_n (omega) >= epsilon \}) <= bb(E)[M_0] / epsilon. $
特别地，若 $bb(E)[M_0] <= 1$，则对任意 $alpha > 0$，事件 $lr(\{ exists n, M_n >= 1 / alpha \})$ 的概率不超过 $alpha$。该界对全部时刻同时成立，因而在任意数据依赖的停时处仍然有效。
]

p 变量是几乎处处取值于 $[0, 1]$ 且对一切 $0 <= alpha <= 1$ 满足 $P(p <= alpha) <= alpha$ 的随机变量；任意统计量 $f$ 的分布函数值与上尾生存函数值都是 p 变量。$p$ 到 $e$ 的校准子是 $[0, 1]$ 上单调不增且 $integral_0^1 g(u) dif u <= 1$ 的函数 $g$；其倒数形式是单调不减且 $integral_0^1 gamma(u)^(-1) dif u <= 1$ 的轮廓校准子 $gamma$。

#theorem[p 到 e 的校准][
设 $p$ 为 $P$ 下的 p 变量。若 $g$ 为校准子，则 $integral g(p) dif P <= 1$，从而 $g(p)$ 是 e 变量；对轮廓校准子同样有 $integral gamma(p)^(-1) dif P <= 1$。若还要求 $g(0) = infinity$、在 $(0, 1]$ 上左连续且积分为 $1$，则称 $g$ 可容许，可容许性等价于在所有校准子中逐点极大。幂校准子 $g(u) = kappa u^(kappa - 1)$（$0 < kappa <= 1$）可容许，Shafer 的平方根校准子是其 $kappa = 1 / 2$ 的特例，Vovk–Wang 的不完全伽马校准子亦然；朴素倒数 $1 / u$ 则不是校准子。
]

随机参数集序列 $(C_n)$ 称为时间一致的 $(1 - alpha)$ 置信序列，若每个事件 $lr(\{ theta in C_n \})$ 关于 $cal(F)_n$ 可测，且对每个 $theta$ 有 $P_theta lr(\{ exists n, theta in.not C_n \}) <= alpha$。

#theorem[e 过程反演与随时有效置信序列][
设对每个 $theta in Theta$，$E^theta$ 是 $P_theta$ 下的 e 过程，$0 < alpha < 1$，并令 $C_n = lr(\{ theta : E^theta_n < 1 / alpha \})$。则 $(C_n)$ 是时间一致的 $(1 - alpha)$ 置信序列，且对任意停时 $tau$ 有 $P_theta lr(\{ tau < infinity, theta in.not C_tau \}) <= alpha$。两类典型的 e 过程由可预测下注财富过程 $K_(n+1) = K_n (1 + lambda_n (X_n - mu_0))$（初值 $K_0 = 1$）与次高斯指数倾斜过程 $M_n = op("exp")(lambda S_n - c lambda^2 n / 2)$ 给出；以 $inter.big_(k <= n) C_k$ 取代 $C_n$ 可得单调收紧的置信序列，而累计失效率不变。
]

设 $S_n = sum_(k < n) X_k$ 为增量序列的部分和。

#theorem[Wald 恒等式][
若 $bb(E)[X_k | cal(F)_k] = mu$、$bb(E)[abs(X_k) | cal(F)_k] <= C$ 且 $bb(E)[tau] < infinity$，则 $S_tau$ 可积，$bb(E)[S_tau] = mu bb(E)[tau]$ 且 $bb(E)[abs(S_tau)] <= C bb(E)[tau]$。若增量为零均值平方可积、$bb(E)[X_k^2 | cal(F)_k] = sigma^2$ 且 $bb(E)[tau] < infinity$，则 $bb(E)[S_tau^2] = sigma^2 bb(E)[tau]$；对独立同分布的一般均值情形，相应地有 $bb(E)[(S_tau - tau mu)^2] = bb(V)[X_0] bb(E)[tau]$。
]

变点检测中，设 $Z_n$ 为对数似然比增量，$L_n = op("exp")(Z_n)$。Page 的加性累积和过程由 $W_0 = 0$、$W_(n+1) = op("max")(W_n + Z_n, 0)$ 递推，告警时间为 $tau_"CUSUM"(h) = op("inf") lr(\{ n : W_n >= h \})$；乘性形式为 $C_(n+1) = op("max")(C_n L_n, 1)$，二者由 $op("exp")(W_n) = C_n$ 相联系。带初值的 Shiryaev–Roberts 过程为 $R_0(r) = r$、$R_(n+1)(r) = (1 + R_n(r)) L_n$，告警时间为 $tau_"SR"(r, B) = op("inf") lr(\{ n : R_n(r) >= B \})$。过程 $W_n$ 等于后缀和的最大值，也等于 $S_n - op("min")_(k <= n) S_k$；$C_n$ 与 $R_n(r)$ 有相应的后缀乘积展开式，且 $C_n <= 1 + R_n(0)$。

#theorem[变点检测的运行长度与延迟界][
若变化前 $bb(E)_0[L_n | cal(F)_n] <= 1$，则 $R_n(r) - (r + n)$ 是超鞅，故 $bb(E)_0[tau_"SR"(r, B)] >= B - r$，相应地 $bb(E)_0[tau_"CUSUM"(h)] >= op("exp")(h)$。若变化后 $bb(E)_1[Z_n | cal(F)_n] >= mu > 0$ 且 $Z_n <= M$，则 $bb(E)_1[tau_"CUSUM"(h)] <= (h + M) / mu$；对独立同分布增量，Lorden 的越界不等式给出 $bb(E)_1[tau_"CUSUM"^+(b)] / b -> 1 / mu$（$b -> infinity$）。Wald 的序贯概率比检验在阈值 $A < B$ 下满足 $P_0("拒绝") <= 1 / B$ 与 $P_1("接受") <= A$，并在非退化的独立同分布情形下几乎必然终止且各阶矩有限；二元 KL 散度的事件数据处理不等式则给出期望样本量的信息下界。
]

其余序贯模型在这一框架下展开。两阶段正态估计中，第一阶段的合并加权样本方差与样本均值独立且服从卡方分布，由此确定的置信区间同时有效，无差异区排序的保证成立，而固定样本量的不可能性结果说明两阶段是必要的。多臂老虎机中，样本均值的集中不等式给出 UCB1 的对数阶伪遗憾界与次优臂拉取次数界。线性模型中，岭精度矩阵 $V_t = eta I + sigma^(-2) sum_(s < t) x_s x_s^"T"$ 满足椭圆势引理 $sum_(t < T) op("min")(1, x_t^"T" V_t^(-1) x_t / sigma^2) <= 2 d op("log")(1 + T B^2 / (eta sigma^2 d))$。条件密度的极大似然估计在适应抽样与独立同分布抽样下均有 $O(op("log")(abs(cal(G)) / delta) / N)$ 阶的累积平方 Hellinger 误差与 $L^1$ 误差；逆二项抽样给出优势比与对数优势比的无偏估计量及其方差界，对称三元 Dirichlet 模型下的 Krichevsky–Trofimov 预测子则给出序贯预测概率。
