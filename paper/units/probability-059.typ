== 伽马中位数、高斯混合与广义 Sibuya 分布

设 $alpha > 0$，$r > 0$，记形状为 $alpha$、率为 $r$ 的伽马分布的中位数为 $m_(alpha, r)$。Lyon 的对称分位数对数比函数
$ Lambda(d) = log frac(e^d (d - 1) + 1, e^d - 1 - d) $
是奇函数，$Lambda(0) = 0$，在 $(0, infinity)$ 上严格为正且严格凹，并满足 $Lambda(d) < min(log(1 + d), d / 3)$ 与 $Lambda'(d) < 1 / 3$。割线斜率 $d mapsto Lambda(d) / d$ 在 $(0, infinity)$ 上严格递减，在 $0^+$ 处趋于 $1 / 3$，在 $+infinity$ 处趋于 $0$。令 $u(d) = d / (e^d - 1)$，$v(d) = d e^d / (e^d - 1)$，二者给出伽马众数两侧的等熵点。

#theorem[伽马中位数的 Chen–Rubin 界与 Berg–Pedersen 导数不等式][设 $alpha > 0$，$r > 0$。则
$ frac(alpha - 1 / 3, r) < m_(alpha, r) < frac(alpha, r) $。
映射 $alpha mapsto m_(alpha, 1)$ 在 $(0, infinity)$ 上可微且严格递增，并满足 $0 < m'_(alpha, 1) < 1$，从而 $alpha mapsto m_(alpha, 1) - alpha$ 严格递减。此外 $m_(1, 1) = log 2$，且 $lim_(alpha -> infinity) (alpha - m_(alpha, 1)) = 1 / 3$。]

#proof[以 $phi(w) = w - 1 - log w$ 为熵剖面，配对累积分布和 $P(alpha, x v(d)) + P(alpha, x u(d))$ 在 $d > 0$ 时严格小于 $1$，由此定出中位数所在的区间；形状导数界由中位数所满足的隐式方程求导得到。]

设 $m >= 1$ 为整数，$lambda in (0, m]$。截断多项式
$ H_(m, lambda)(u) = sum_(r=0)^(m-1) frac((-lambda)_r, r!) u^r = sum_(r=0)^(m-1) (-1)^r binom(lambda, r) u^r $
满足 $H'_(m, lambda)(u) = -lambda H_(m-1, lambda-1)(u)$，并在 $u = 1$ 处等于 $(-1)^(m-1) binom(lambda - 1, m - 1)$；当 $1 - lambda$ 不是非正整数时，它也等于 $frac(Gamma(m - lambda), Gamma(1 - lambda) Gamma(m))$。广义 Sibuya 质量函数由 $psi_(m, lambda)(0) = 0$ 与
$ psi_(m, lambda)(t + 1) = frac(lambda (m - lambda)_t, (m)_(t + 1)) $
给出，其中 $(a)_t$ 为升阶 Pochhammer 符号；$lambda = m$ 时它退化为点质量 $delta_1$，$m = 1$ 时回到经典 Sibuya 分布。

#theorem[广义 Sibuya 分布的生存函数、母函数与尾部][设 $m >= 1$，$0 < lambda <= m$。则 $psi_(m, lambda)$ 是 $bb(N)$ 上概率测度的质量函数，其生存概率为 $Phi_(m, lambda)(t) = frac((m - lambda)_t, (m)_t)$。若 $m - 1 < lambda <= m$ 且 $abs(z) <= 1$，则
$ z^(m-1) sum_(t=0)^infinity psi_(m, lambda)(t) z^t = frac(H_(m, lambda)(z) - (1 - z)^lambda, H_(m, lambda)(1)) $。
当 $lambda < m$ 时 $psi_(m, lambda)(t) tilde.eq frac(lambda Gamma(m), Gamma(m - lambda)) t^(-lambda - 1)$（$t -> infinity$），而当 $lambda > 1$ 时均值为 $frac(m - 1, lambda - 1)$。]

#proof[生存概率由部分和的望远镜求和得到；母函数恒等式把 $H_(m, lambda)$ 按 $(1 - u)$ 的展开与二项级数逐项比较；尾部渐近由伽马函数表示与比值渐近给出。]

设 $nu$ 为 $bb(R)$ 上的概率测度。中心高斯的尺度混合定义为 $mu_nu = integral t, cal(N)(0, t^2) dif nu(t)$，即先按 $nu$ 取尺度 $t$，再取方差为 $t^2$ 的中心高斯。它关于取负对称，特征函数为 $xi mapsto integral t, exp(- t^2 xi^2 / 2) dif nu(t)$。若 $nu$ 几乎必然为正，则 $mu_nu$ 关于 Lebesgue 测度绝对连续，且 $mu_nu$ 为高斯分布当且仅当 $nu$ 为点质量。其 $p$ 阶绝对矩有限当且仅当 $nu$ 的 $p$ 阶矩有限，并可精确写出；独立同分布坐标的线性组合仍是尺度混合，混合尺度为 $sqrt(sum_i a_i^2 Y_i^2)$ 的分布，其中 $Y_i$ 独立同分布于 $nu$。对称广义伽马投影律 $X_q$（$q > 1$）的密度正比于 $abs(t)^((2 - q) / (q - 1)) exp(- abs(t)^(q / (q - 1)))$，当 $q > 2$ 时它是高斯尺度混合，但不是高斯分布。作为特例，Andrews–Mallows 表示断言：对每个 $b > 0$，中心 Laplace 分布是以 $sqrt(W)$ 为混合尺度的高斯尺度混合，其中 $W$ 服从率为 $1 / (2 b^2)$ 的指数分布；这只需把指数密度代入尺度混合的密度公式并在 $(0, infinity)$ 上计算积分。

设 $iota$ 为有限指标集。均值为 $m$、协方差为 $C$ 的正则复高斯密度在 $iota -> bb(C)$ 上连续、全局有界，并在余紧滤子下消失。取单纯形权重 $p$，有限混合测度 $sum_k p_k "CN"(m_k, C_k)$ 的密度为 $z mapsto sum_k p_k p_(m_k, C_k)(z)$；当每个正权重分量的协方差正定时，该密度积分为 $1$。在欧氏空间上，连续非负、在无穷远处消失的概率密度可由正定有限多元高斯混合密度一致逼近；反之，可由有限高斯混合一致逼近的连续概率密度必在余紧滤子下消失，此条件不可省去。

设 $C$、$S$ 为 Hermite 正定矩阵，$mu$ 为先验均值，$y$ 为观测。共轭后验的协方差为 $C (C + S)^(-1) S = (C^(-1) + S^(-1))^(-1)$，后验均值为 $mu + C (C + S)^(-1) (y - mu)$。先验密度与噪声似然之积逐点分解为边缘密度（均值 $mu$、协方差 $C + S$）与该后验密度之积；对潜变量积分即得边缘复高斯密度，按边缘密度归一化后的积分则给出条件期望。这些恒等式由精度的可加性与高斯密度的显式配方逐项比较得到。

设 $X$ 为实赋范空间。有限内正则 Borel 测度集中在某个可分闭线性子空间上；由此，任意实 Banach 空间上的内正则高斯测度具有各阶有限矩（$p != infinity$），恒等映射 Bochner 可积，Cameron–Martin 空间可分。相应的典型 Borel Radon $i$ 重乘积测度可由任何承载该测度的可分闭线性子空间上的乘积测度推得，并满足 Tonelli 与 Fubini 拆分以及混合矩的可积性；$X$ 可分时它与通常的乘积测度一致。此外，对有限测度、实 Banach 空间 $E$ 与 $1 <= p < infinity$，条件期望 $mu[f | cal(F)_n]$ 在 $L^p(mu, E)$ 中收敛到 $mu[f | union.big_(k) cal(F)_k]$。

#theorem[精确高斯 $gamma$-radonifying 定理][设 $gamma$ 为实 Banach 空间 $X$ 上的中心内正则高斯测度，$L : X -> Y$ 为有界线性算子。则 $L$ 与 Cameron–Martin 嵌入的复合是 $gamma$-radonifying 的，其范数平方等于 $integral h, norm(L h)^2 dif gamma(h)$；特别地，典范嵌入自身的范数平方为 $integral h, norm(h)^2 dif gamma(h)$。]

#proof[先在承载 $gamma$ 的可分闭线性子空间上把算子化为可数正交分解，再用各阶矩有限性控制尾部。]

最后设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度。其 Gini 平均差为 $G(mu) = integral abs(x - y) dif (mu times.o mu)$，Gini 指数为 $G(mu) / (2 integral x dif mu(x))$。对平方可积的随机变量 $X$、$Y$ 有 $bb(E) abs(X - Y) <= sqrt(op("Var")[X - Y]) + abs(bb(E) X - bb(E) Y)$；$n$ 元组情形有 Vila–Balakrishnan–Saulo 上界，等均值等方差时化为 Schmid–Semeniuk 界，其右端由 $sqrt(2) sigma_0$ 与两两相关系数给出。若 $mu$ 一阶矩有限、$Q_mu$ 为其分位数函数，则 $G(mu) = 2 integral_0^1 (2 u - 1) Q_mu(u) dif u$；若 $mu$ 平方可积，则 $G(mu) <= frac(2, sqrt(3)) sqrt(op("Var")[mu])$，等号在 $(0, 1)$ 上的均匀分布处取到，此时 Gini 平均差与 Gini 指数均为 $1 / 3$。分位数表示来自两样本期望最大值的表示与 $abs(x - y) = 2 max(x, y) - x - y$，方差界则是 Barry 的 $L^p$ 界在 $p = 2$ 时的特例。
