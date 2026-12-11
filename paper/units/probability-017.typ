== 格点局部极限定理与 Edgeworth 展开

记 $phi(x) = (2 pi)^(-1/2) e^(-x^2/2)$ 为标准正态密度。由整数特征在 $[-pi, pi]$ 上的正交性，整数值随机变量的点质量可由特征函数在该区间上的积分反演。

#definition[格点分布与最大跨度][设 $\mu$ 为 $bb(R)$ 上的 Borel 测度，$a, h in bb(R)$。若 $h > 0$ 且 $\mu$ 集中在格点集 $lr(\{ a + k h | k in bb(Z) \})$ 上，则称 $\mu$ 是平移为 $a$、跨度为 $h$ 的格点分布。若 $\mu$ 是平移为 $a'$、跨度为 $h'$ 的格点分布时总有 $h' <= h$，则称 $h$ 为 $\mu$ 的最大跨度。]

格点性在正仿射变换、中心化与 $n^(-1/2)$ 缩放、以及具有共同跨度的独立和之下保持。特征函数满足对偶周期相移
$ hat(mu)(t + 2 pi/h) = e^(2 pi i a/h) hat(mu)(t) $，
故 $abs(hat(mu))$ 以 $2 pi/h$ 为周期。若 $h$ 是最大跨度，则对 $0 < abs(t) < 2 pi/h$ 有 $abs(hat(mu)(t)) < 1$，并在每个紧集 $epsilon <= abs(t) <= M$（$M < 2 pi/h$）上一致小于 $1$。两个相邻格点具有正质量，或三个正质量格点的下标差互素，就足以保证最大跨度。若 $abs(x)^m$ 关于 $\mu$ 可积，则 $hat(mu)$ 为 $C^m$，且 $abs(hat(mu)^((r))(u)) <= integral abs(x)^r dif mu$（$r <= m$）。在格点上，以 $(i (a' + k delta))^m$ 乘点质量，等价于把 $e^(-i u (a' + k delta))$ 换成特征函数的 $m$ 阶导数来积分，此即格点上的分部积分。

累积量 $kappa_n(\mu)$ 由各阶矩按对数 Leibniz 递推定义：$kappa_0 = 0$，$kappa_1 = m_1$，$kappa_2 = m_2 - m_1^2$，$kappa_3 = m_3 - 3 m_2 m_1 + 2 m_1^3$；当矩母函数在 $0$ 的邻域内有限时，它与通常的累积量一致。若概率测度 $\mu$ 满足 $abs(x)^s in L^1(\mu)$，则主值对数特征函数在 $0$ 处为 $C^s$，其 $j$ 阶导数在 $0$ 处等于 $i^j kappa_j$，从而
$ log hat(mu)(t) = sum_(j=1)^s kappa_j/j! (i t)^j + o(abs(t)^s) $。

#definition[Edgeworth 多项式与近似密度][设 $(gamma_r)_(r>=2)$ 为实数序列，$P_ell(X)$ 为形式幂级数 $exp(sum_(r>=2) gamma_r/r! X^r)$ 的 $ell$ 次齐次分量。设 $"He"_d$ 为概率论 Hermite 多项式，$Q_ell(x) = sum_d c_d "He"_d(x)$，其中 $P_ell(X) = sum_d c_d X^d$。阶 $s$、样本量 $n$ 的 Edgeworth 近似密度与近似特征函数分别为
$ f_(s,n)(x) = phi(x) (1 + sum_(ell=1)^(s-2) Q_ell(x) n^(-ell/2)) $
与
$ hat(f)_(s,n)(u) = e^(-u^2/2) (1 + sum_(ell=1)^(s-2) P_ell(i u) n^(-ell/2)) $。]

这里 $P_0 = 1$，$P_1 = (gamma_3/6) X^3$，$P_ell$ 的次数不超过 $3 ell$，$ell >= 1$ 时 $P_ell(0) = 0$，且出现的单项式 $X^d$ 满足 $ell + d$ 为偶数；相应地 $Q_1(x) = (gamma_3/6)(x^3 - 3 x)$。所依据的是 Hermite–Gaussian 恒等式
$ integral "He"_j(x) phi(x) e^(i u x) dif x = (i u)^j e^(-u^2/2) $，$ integral x^r phi(x) e^(i t x) dif x = i^r "He"_r(t) e^(-t^2/2) $，
以及 $e^(-u^2/2)$ 的 $m$ 阶导数等于 $(-1)^m "He"_m(u) e^(-u^2/2)$。于是 $f_(s,n)$ 与 $hat(f)_(s,n)$ 互为 Fourier 变换，二者及其各阶导数（多项式加权）可积，并有 $m$ 次分部积分
$ (i x)^m f_(s,n)(x) = (2 pi)^(-1) integral e^(-i u x) hat(f)_(s,n)^((m))(u) dif u $。
复合指数的高阶导数由完全指数 Bell 多项式给出：若 $g$ 在 $u$ 处为 $C^m$，则 $e^g$ 的 $m$ 阶导数等于 $B_m(g'(u), dots, g^((m))(u)) e^(g(u))$，且 $abs(B_m) <= m! (1 + B)^m$。

#theorem[格点局部中心极限定理][设 $(Omega, P)$ 为概率空间，$S_n : Omega -> bb(Z)$ 可测，$m in bb(R)$，$v > 0$。若中心化并重标度后的特征函数逐点收敛于 $e^(-v t^2/2)$，且在远离原点的区域上一致收缩，则
$ lim_(n -> infinity) sup_(x in bb(Z)) abs( sqrt(n) P(S_n = x) - (2 pi v)^(-1/2) e^(-(x - n m)^2/(2 n v)) ) = 0 $。
参数 $m$ 与 $v$ 由这一性质唯一确定；$m = 0$ 时即为中心化的情形。]

证明的思路是把点质量的反演积分与高斯密度的 Fourier 表示相减，内区用原点处的 Taylor 展开控制，外区与尾部用一致次单位收缩控制。独立同分布整数值随机变量具有有限三阶绝对矩且在两个相邻整数上有正质量（跨度为 $1$ 的充分条件）时满足上述假设，Petrov 的定理则给出加权卷积的相应结论。常值零序列显然不满足该定理；公平 $\pm 1$ 随机游走虽有界且方差为正，却因 $S_n$ 与 $n$ 恒同奇偶而失败。懒惰对称随机游走（步长 $-1, 0, 1$，概率 $1/4, 1/2, 1/4$）与公平 Bernoulli 游走（均值 $1/2$、方差 $1/4$）分别满足中心化与带漂移的版本。

#theorem[格点 Edgeworth 局部中心极限定理][设独立同分布随机变量序列的共同分布是中心化、单位方差的最大跨度格点分布，$delta$ 为标准化后的跨度，且 $abs(x)^s$ 可积，$s >= 2$。记 $x_(n,k)$ 为标准化后第 $k$ 个格点的位置。则
$ n^((s-1)/2) sup_(k in bb(Z)) (1 + abs(x_(n,k))^s) abs( sqrt(n) P(S_n = x_(n,k)) - delta f_(s,n)(x_(n,k)) ) -> 0 $。]

证明的思路是：在内区 $[-epsilon_0 sqrt(n), epsilon_0 sqrt(n)]$ 上把特征函数的 $n$ 次幂及其各阶导数与截断累积量指数作 $L^1$ 比较，外区与尾部用次单位区域的导数界和指数衰减处理，再经 Fourier 反演与格点分部积分转回点质量。Rademacher 分布（平移 $-1$、最大跨度 $2$、前四阶累积量 $0, 1, 0, -2$）给出 $s = 3$ 的实例，其偏差一致为 $o(n^(-1))$。

#theorem[鞍点 Edgeworth 展开][设格点剖面 $\mu_w : bb(Z) -> bb(R)$ 的累积量调制双边 Laplace 变换在水平带 $beta_1 < "Re" z < beta_2$ 上以多项式速率局部一致收敛，极限幅值为 $W_oo$，极限累积量生成函数为 $phi.alt$。设 $K subset (beta_1, beta_2)$ 为紧区间，$r in bb(N)$。则当 $w -> infinity$ 时
$ sup_(k in bb(Z), beta in K) abs( mu_w(k) - W_oo(beta) e^(-x(k, beta)^2/2)/(sigma(beta) sqrt(2 pi w)) (1 + sum_(j=1)^r G_j(x(k, beta); beta) w^(-j/2)) ) = o(w^(-r/2)) $，
其中 $sigma(beta) = sqrt("Re" phi.alt'' (beta))$，$x(k, beta) = (k - w "Re" phi.alt' (beta))/(sigma(beta) sqrt(w))$。]

鞍点多项式 $P_j(Z; beta)$ 由重标度鞍点被积函数的第 $j$ 个 Taylor 系数给出，次数不超过 $3 j$，$W_oo(beta) != 0$ 时 $P_0 = 1$；$G_j$ 由把 $P_j$ 中的 $Z^m$ 换成 $"He"_m$ 得到。证明的思路是把点质量写成双边 Laplace 变换的 Fourier 反演，在鞍点处作 Taylor 展开，用复圆盘上的 Cauchy 余项估计控制误差，并把多项式型的 Gaussian Fourier 积分整体求值。取 $phi.alt = exp$ 与未归一化的 Poisson 剖面 $\mu_w(k) = w^k/k!$（$k >= 0$，其余为 $0$），其双边 Laplace 变换恰为 $exp(w e^z)$；在任意有界区间上该剖面满足全部假设，给出任意阶展开的非退化实例。此外，均匀取值于 $lr(\{0, 1, dots, n-1\})$（$n >= 2$）的 $D$ 个独立同分布变量之和满足带漂移的局部极限定理，均值为 $(n-1)/2$、方差为 $(n^2-1)/12$；特别地
$ sqrt(D) n^(-D) abs(lr(\{ x in lr(\{0, dots, n-1\})^D | sum_(i=1)^D x_i = floor((n-1) D/2) \})) -> (pi (n^2-1)/6)^(-1/2) $。

#proposition[有界鞅差序列的 $L^4$ 归约][设 $(\xi_j)_(j<m)$ 是关于滤子的 $epsilon$-有界鞅差序列，$epsilon > 0$。则其和与标准正态分布的 Kolmogorov–Smirnov 距离，不超过某个具有确定性单位可预测二次变差的 $epsilon$-有界鞅差序列的相应距离，再加上由四阶矩控制的显式误差项。]

归约所用的工具是高斯分布的扰动不等式：尺度比较 $abs(Phi(s x) - Phi(x)) <= 2 abs(s - 1)$，乘法与加法的 Kolmogorov–Smirnov 扰动界，以及在 $L^2$ 扰动中取阈值 $delta = (integral U^2 dif P)^(1/3)$ 得到的优化界；四阶矩误差由显式的 Burkholder–Rosenthal 型不等式控制。
