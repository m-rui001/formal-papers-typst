== 自归一化过程与集值鞅

设 $X_1, X_2, dots$ 是实随机变量序列，$S_n = sum_(j<n) X_j$ 为部分和，$V_n = sqrt(sum_(j<n) X_j^2)$ 为自归一化尺度。自归一化方法研究 $S_n / V_n$ 这类不含未知方差的量，其代价是尺度本身也随机。

#definition[截断矩核与截断尺度][
截断三阶矩核定义为 $F(z) = z^2 min(abs(z), 1)$。对 $2 <= p <= 3$ 有 $F(z) <= abs(z)^p$，且对任意 $a > 0$ 有
$ min(a^2, a^3) F(z) <= F(a z) <= max(a^2, a^3) F(z). $
设 $X$ 是随机变量，$sigma^2 = integral_Omega X^2 dif P > 0$。$p$ 阶 Lyapunov 比与截断误差尺度分别定义为
$ beta_(n,p) = frac(integral_Omega abs(X)^p dif P, n^((p-2)/2) sigma^p), quad R_n(x) = n integral_Omega F(frac((1+x) X, sigma sqrt(n))) dif P. $
]

函数 $x |-> R_n(x)$ 在 $x >= 0$ 上连续且严格递增，满足 $R_n(x) <= beta_(n,p) (1+x)^p$，且 $x -> infinity$ 时 $R_n(x)/(1+x)^2 -> 1$；相邻点之间有常数倍的双向比较。三阶绝对矩有限时，$sqrt(n) R_n(0) -> integral_Omega abs(X)^3 dif P / sigma^3$。Cauchy–Schwarz 删除引理说明：若某个非空前缀和达到 $t sqrt(sum_i x_i^2)$，则删去至多 $t^2$ 个指标并保序重排后，仍有非空前缀和达到该阈值。

设 $(cal(F)_i)$ 是滤子，$X_i$ 是 $bb(R)^d$ 值的适应协变量，$eta_i$ 关于 $cal(F)_(i+1)$ 可测，且对每个 $r$ 有 $bb(E)[e^(r eta_i) | cal(F)_i] <= e^(sigma^2 r^2 / 2)$，即条件 $sigma$-次高斯。记
$ V_n = V + sum_(i<n) X_i X_i^T, quad S_n = sum_(i<n) eta_i X_i, quad norm(v)_(V^(-1))^2 = chevron.l v, V^(-1) v chevron.r. $
有界噪声给出 Hoeffding 判据。指数过程 $exp(chevron.l z, S_n chevron.r - sigma^2 sum_(i<n) chevron.l z, X_i chevron.r^2 / 2)$，以及 $V$ 正定、$sigma > 0$ 时的高斯混合过程 $sqrt(det V / det V_n) exp(norm(S_n)_(V_n^(-1))^2 / (2 sigma^2))$，都是上鞅。

#theorem[自归一化鞅集中不等式][
设 $V$ 正定，$sigma > 0$，$0 < delta < 1$。则以至少 $1-delta$ 的概率，对所有 $n$ 同时有 $norm(S_n)_(V_n^(-1))$ 不超过由 $sigma$、$delta$ 与对数行列式比 $log(det V_n / det V)$ 给出的显式阈值。
]
#proof[
对指数上鞅与高斯混合过程作混合论证，再用测度变换得到平方范数的尾界；严格阈值的形式对任意 $sigma$ 成立。
]

#proposition[椭圆势引理][
设 $V$ 正定，且每步的杠杆分数满足 $norm(X_i)_(V_i^(-1))^2 <= C$。则
$ sum_(i<n) norm(X_i)_(V_i^(-1))^2 <= frac(C, log(1+C)) log(frac(det V_n, det V)). $
对岭设计 $V_t = lambda I + sum_(k<t) x_k x_k^T$，$lambda > 0$，有未平方形式
$ sum_(t<T) min(1, norm(x_t)_(V_t^(-1))) <= sqrt(2 T log(frac(det V_T, lambda^d))). $
]
#proof[
秩一更新公式 $det(A + x x^T) = det A (1 + norm(x)_(A^(-1))^2)$ 把行列式比写成逐项乘积，再用 $u <= frac(C, log(1+C)) log(1+u)$（$0 <= u <= C$）逐项估计。
]

椭圆势引理与行列式–迹估计给出岭估计 $hat(theta)_n = V_n^(-1) sum_(k<n) y_k x_k$ 的误差分解
$ norm(theta - hat(theta)_n)_(V_n) <= sqrt(lambda) norm(theta) + norm(sum_(k<n) eta_k x_k)_(V_n^(-1)), $
从而得到时间一致的置信椭球及其有限时域版本。独立、中心化且有界的增量 $Z_1, dots, Z_m$（$abs(Z_i) <= M$）满足指数倾斜二阶矩估计
$ integral_Omega (sum_i Z_i)^2 e^(s sum_i Z_i) dif P <= (e^2 v + e^4 s^2 v^2) e^(e s^2 v), quad v = sum_i bb(E)[Z_i^2], $
其中 $s M <= 1$；由此得到尾界，三阶绝对矩有限时补全不等式给出样本量下界。

下面转向集值情形。

#definition[集值随机变量与选择集][
设 $E$ 是拓扑实向量空间。记 $cal(K)(E)$、$cal(K)_c(E)$、$cal(K)_(b c)(E)$ 分别为非空闭、非空闭凸、非空有界闭凸子集族，并定义集范数 $norm(C) = sup lr(\{ norm(x) | x in C \})$。对应 $F : Omega -> cal(P)(E)$ 称为闭命中可测的，若每个闭集的原像可测；称为 Effros 可测的，若每个开集的原像可测。对子 $sigma$-代数 $cal(A)$ 与指数 $p$，$L^p$ 选择集 $S_F^p(cal(A))$ 由 $L^p(Omega, P; E)$ 中几乎处处落入 $F$ 的函数组成。
]

在伪度量空间中闭命中可测蕴含 Effros 可测，纤维紧时反向成立；完备 $s$-有限测度与 Polish 空间上两者对闭值对应一致。若 $E$ 完备且纤维几乎处处闭，则 $S_F^p(cal(A))$ 在 $L^p$ 中闭，纤维几乎处处凸时它也凸；它总是 $cal(A)$-可分解的，即沿可测集逐片拼接后仍留在其中。可积有界随机闭集的选择集非空，分解闭包把任意子集变成可分解集。

#theorem[Hiai–Umegaki 分解性定理][
设 $(Omega, m_Omega, P)$ 是有限测度空间，$E$ 是可分实 Banach 空间，$1 <= p < infinity$，$cal(A) <= m_Omega$。则非空范数闭集 $M subset L^p(Omega, P; E)$ 形如某个 $cal(A)$-随机闭集的选择集 $S_F^p(cal(A))$，当且仅当 $M$ 是 $cal(A)$-可分解的；此时 $F$ 几乎处处唯一。
]
#proof[
必要性来自沿可测集逐片拼接保持选择性质。充分性取 $M$ 的可数稠密子族作 Castaing 表示，再取逐点闭包，并用分解包刻画所得对应的选择集。
]

Castaing 表示定理进一步给出：逐点强可测的 $L^p$ 选择在每个纤维中稠密，其分解包生成整个选择集。

弱紧性是集值条件期望的关键。逐点配对给出 $L^2(Omega, mu; E^*)$ 到 $L^2(Omega, mu; E)$ 的连续对偶的线性等距；在 $sigma$-有限测度、$E$ 及其对偶可分时它是满射，故可分自反空间上的 $L^2$ 空间自反。Assani–Klei 定理说明：有限测度空间上，取值于可分自反 Banach 空间的 $L^1$-可积有界随机闭集，其可积选择集弱紧；这对 $cal(A)$-可测选择与条件期望的像同样成立，且后者的像范数闭。

集值期望取 Aumann 积分的闭包。集值条件期望 $bb(E)_P[F | cal(A)]$ 由
$ S_(bb(E)_P[F | cal(A)])^1(cal(A)) = overline(lr(\{ bb(E)_P[f | cal(A)] | f in S_F^1(m_Omega) \})) $
确定：它是 $cal(A)$-随机闭集，几乎处处唯一，$F$ 几乎处处凸时纤维非空闭凸；可分自反空间中闭包可以省去，直接得到 $L^1$ 与 $L^p$ 选择公式。Molchanov 的单点判别准则说明 Aumann 积分何时退化为单点，初值为单点的集值鞅也相应退化。

可分自反空间中，Tychonoff 选择定理保证 $L^p$-可积有界的闭凸值集值下鞅含有鞅选择；Kisielewicz 稠密性定理说明 $L^2$-鞅选择在全部 $L^2$ 选择中稠密。

#theorem[集值鞅的随机积分表示][
设 $H$ 是可分实 Hilbert 空间，$B$ 是与滤子独立的 Brownian 运动族。对由 $H$ 中初值与平方可积适应过程组成的非空集 $cal(G)$，广义集值 Itô 积分 $integral_Theta^t cal(G) dif B$ 是 $cal(F)_t$-随机闭集，其 $L^2$ 选择集等于随机积分像的分解闭包。任何 $L^2$-可积有界的闭凸值集值鞅都几乎处处等于这种积分，初值为零时退化为 $integral_0^t G dif B$；集值下鞅以扩展积分的形式成立。
]
#proof[
选择集的刻画由 Itô 等距与分解闭包的定义得到。表示部分先用 Tychonoff 选择与 Kisielewicz 稠密性取出稠密的鞅选择族，再用随机积分表示逐个写成积分，最后取逐点闭包。
]
