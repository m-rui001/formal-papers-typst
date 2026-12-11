== 鞅的矩不等式、漂移估计与自归一化集中

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_n)_(n in bb(N))$ 为离散时间滤流。适应过程 $(X_n)$ 称为鞅差序列，若每个 $X_n$ 可积且 $bb(E)[X_n | cal(F)_(n-1)] = 0$ 几乎处处成立。

#definition[平方可积鞅与强正交][过程 $(M_n)$ 称为平方可积鞅，若它是鞅且每个 $M_n in L^2(P)$。两个平方可积鞅 $M, N$ 称为强正交，若 $M_n N_n - M_0 N_0$ 仍是鞅；使 $M_n N_n - A_n$ 成为鞅的强适应可积过程 $A$（在起点几乎处处为零）称为它们的协变差括号。平方可积鞅的二阶矩关于时间单调，强正交性与协变差括号为零等价。]

#lemma[von Bahr–Esseen 逐项不等式][对 $1 < p <= 2$ 与实数 $a, b$，
$ abs(a + b)^p <= abs(a)^p + p op("sgn")(a) abs(a)^(p-1) b + 2^(2-p) abs(b)^p . $
在实内积空间中，相应形式为
$ norm(a + b)^p <= norm(a)^p + p norm(a)^(p-2) lr(chevron.l a, b chevron.r) + 2 norm(b)^p . $
指数上界 $p <= 2$ 与常数 $2$ 都是最优的。]

#theorem[鞅差序列的 $L^p$ 矩不等式][设 $(X_n)$ 为实值鞅差序列，$1 < p <= 2$，则
$ integral abs(sum_(k<n) X_k)^p dif P <= 2^(2-p) sum_(k<n) integral abs(X_k)^p dif P . $
对取值于实内积空间的鞅差序列，常数换为 $2$，条件形式与带适应权的加权和满足同一估计，互相独立的中心化随机变量之和亦然。在希尔伯特空间中，只假设增量可积时，部分和的 $L^p$ 范数（$1 <= p <= 2$）由增量平方和的 $p/2$ 次幂控制，常数为 $2 sqrt(2)$。
#proof[对步数归纳，把逐项不等式用于 $S_(n+1) = S_n + X_(n+1)$ 并取条件期望；条件中心化使线性项消失，内积空间情形再用内积的双线性性。]]

#theorem[极大不等式][设 $mu$ 为有限测度，$(cal(G)_k)$ 为离散滤流。对 $p >= 1$ 与几乎处处非负的 $X_0, dots, X_(N-1)$，若其和的 $p$ 次幂可积，则
$ integral (sum_(k<N) bb(E)[X_k | cal(G)_k])^p dif mu <= C_p integral (sum_(k<N) X_k)^p dif mu , $
其中 $C_p$ 只依赖于 $p$。对 $r > 1$、$X in L^(2r)(mu; E)$ 与共轭指数的非负权 $h$，成立加权 Fefferman–Stein 极大不等式，其右端为 $X$ 的相应加权范数，常数只依赖于 $r$；对有限族 $(X_i)_(i in s)$ 有 $ell^2$ 值的版本。若 $M$ 为几乎处处连续的实值鞅且 $M_T in L^2$，则
$ integral (sup_(t_0 <= t <= T) abs(M_t))^2 dif P <= 4 integral M_T^2 dif P . $
#proof[前两式分别由对偶化与 Fefferman–Stein 的加权对偶方法得到；连续时间情形由二阶矩的时间单调性与离散逼近取极限。]]

#theorem[负漂移过程的矩界与指数矩界][设 $(X_n)$ 为非负适应过程，$p > 2$，$X_0 in L^p$，增量属于 $L^p$，且在 $\{ X_n > beta \}$ 上几乎处处有
$ bb(E)[X_(n+1) - X_n | cal(F)_n] <= -alpha , quad bb(E)[abs(X_(n+1) - X_n)^p | cal(F)_n] <= theta . $
则对每个 $0 < r < p - 1$，存在只依赖于这些参数的常数 $M$ 使 $sup_n integral X_n^r dif P <= M$；若初值几乎处处有界，常数还依赖于该界，而不加初值界时这样的统一常数不存在。若增量满足 $abs(Z_(j+1) - Z_j) <= c$ 且在 $\{ Z_j > lambda \}$ 上条件漂移不超过 $-beta$，则取 $eta = beta / (c^2 + c beta / 3)$、$rho = 1 - eta beta / 2$、$D = (e^(eta c) - rho) e^(eta lambda) / (1 - rho)$，有
$ integral e^(eta Z_k) dif P <= D + (integral e^(eta Z_(k_0)) dif P - D) rho^(k - k_0) . $
#proof[第一个结论由确定性的幂次增量估计（余项由增量绝对值的 $s$ 次幂控制）与负漂移条件递推得到。指数情形用 Bernstein 型估计 $e^u <= 1 + u + u^2 / (2 (1 - u/3))$ 控制一步条件指数矩，再沿滤流展开。]]

#theorem[混合方法与自归一化集中][设 $(M_n(theta))_(theta in Theta)$ 为非负上鞅族，$h$ 为参数空间上的概率测度，则混合过程 $overline(M)_n = integral M_n(theta) dif h(theta)$ 仍是非负上鞅，且 $integral overline(M)_0 dif P <= 1$。对过程 $(A_n), (B_n)$ 与 $L > 0$ 令
$ overline(M)_n = sqrt(L / (L + B_n^2)) e^(A_n^2 / (2 (L + B_n^2))) , $
则对任意 $0 < delta <= 1$，事件
$ \{ exists n, sqrt(2 (L + B_n^2) "log"((1/delta) sqrt((L + B_n^2) / L))) <= abs(A_n) \} $
的概率至多为 $delta$。向量值情形以正则化 Gram 矩阵过程 $V_n = V + sum_(s<n) X_s X_s^(upright("T"))$ 与噪声加权和构造 Laplace 混合过程，得到自归一化范数的时间一致界。
#proof[混合过程的上鞅性质由 Tonelli 定理与逐参数的条件期望不等式积分得到；尾界由混合过程的 Ville 型不等式与高斯混合的 Laplace 恒等式推出。]]

几乎必然收敛的工具是 Kronecker 引理与 Van Ryzin 引理：前者把加权部分和的收敛转成归一化部分和趋于零，后者在条件期望之和可和时给出非负可积序列几乎处处可和，两者结合得到带权鞅序列的几乎必然极限。条件 Hoeffding 引理给出有界增量的条件指数矩上界，由此得到多步条件 Azuma–Hoeffding 不等式、Shamir–Spencer 型的概率化版本，以及停时复值鞅差的次高斯集中；对条件中心化还有截断的 $L^2$ 不等式。

对非负平方可积上鞅，若增量有上界 $B$ 且在首达时之前条件方差不低于 $sigma^2$，则首达时满足 $P(N < tau) <= 4 k / (sigma sqrt(N))$，其中 $k$ 为初值，$N > 4 B^2 / (3 sigma^2)$。强正交性在 $L^2$ 收敛下封闭，向量随机积分保持强正交，因而互相强正交的驱动鞅族生成的稳定子空间满足勾股恒等式，且分块分解在几乎处处意义下唯一。以条件二阶矩为单位的噪声、矩阵值条件期望的提出性质，以及把正线性映射提升为可测状态场的分割方法，为上述估计提供技术支撑。各种假设的必要性都有有限概率空间上的实例：去掉条件中心化、条件次高斯性或指数上界 $p <= 2$，相应不等式均告失效。
