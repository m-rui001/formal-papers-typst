== 熵的精细结构与紧群上的定量熵跳

设 $X$ 为有限集，$p$ 为其上的概率分布。以 $H(p)$、$H_infinity(p)$ 与 $H_2(p) = -log_2 sum_(x in X) p(x)^2$ 分别记 Shannon 熵、最小熵与二阶 Rényi 熵，三者满足 $H_infinity(p) <= H_2(p) <= H(p)$。对有限集上的联合分布，平均最小熵定义为
$ tilde(H)_infinity(A | B) = -log_2 bb(E)_(b ~ B) [2^(-H_infinity(A | B = b))] $。
离散熵的其余部分沿用标准结构：条件熵满足链式法则与强次可加性，条件互信息非负，且为零当且仅当条件独立；互信息沿可测映射单调不增，$q$ 元估计误差由 Fano 不等式控制。二元 Tsallis 熵在 $[0,1]$ 上严格凹，关于阶单调不增，并在 Shannon 极限处连续。熵对全变差距离连续，且条件熵的连续性模不依赖于条件字母表的大小；代入型估计给出 $binom(n,k) <= 2^(n h_2(k/n)) <= (n+1) binom(n,k)$。

#lemma[平均最小熵的链式法则][设 $B$ 取值于有限集 $beta$，则
$ tilde(H)_infinity(A, B | C) - log_2 abs(beta) <= tilde(H)_infinity(A | B, C) <= tilde(H)_infinity(A | B) $，
且 $tilde(H)_infinity(A | C) <= tilde(H)_infinity(A, B | C)$。此外，若 $D_2(p parallel q) <= t$，其中 $t > 1$，$alpha > 2$，则存在事件 $E$ 满足 $p(E) >= 1 - 1/alpha$，且限制在 $E$ 上的条件分布的最小熵至少为 $H_infinity(q) - 2 alpha t$。]
#proof[证明只需对条件取值逐项展开定义，并比较碰撞概率的期望界。]

在一般测度空间上，设 $m$ 为参考测度，$mu$ 为 Borel 测度，微分熵定义为 $h_m(mu) = -"Ent"_m(mu)$，取值于 $[-infinity, +infinity]$。它对独立乘积可加，在仿射伸缩下变为 $h(mu) + log abs(a)$，并对保测同构不变。对协方差正定的 $d$ 维 Gaussian 分布，$h = frac(1,2)(d log(2 pi e) + log det S)$；对圆对称复 Gaussian 分布，$h = d log(pi e) + log det C$。de Bruijn 恒等式把熵沿热噪声流的导数与 Fisher 信息联系起来，Stam 不等式给出熵幂的乘积下界。Markov 核 $kappa$ 的条件微分熵是纤维熵的积分；对加性独立噪声信道 $Y = X + N$，互信息等于输出测度与噪声测度的微分熵之差，Gaussian 输入时化为 $frac(1,2) log(1 + S/N)$。

#definition[归一化 Haar 微分熵与熵跳函数][设 $G$ 为紧 Hausdorff 拓扑群，$mu_G$ 为其归一化 Haar 概率测度。对 Borel 概率测度 $P$ 令 $h_G(P) = -D(P parallel mu_G)$；对 Markov 核 $kappa : Z -> G$ 与输入测度 $mu$ 令 $h_G(kappa | mu) = -D(mu times.o kappa parallel mu times.o mu_G)$。又令
$ psi(x) = cases(0 & x > 0, frac(-(x^5) - 4 x^6, 16 + 8 x^4) & -1/8 <= x <= 0, frac(1, 1048704) & x < -1/8) $。]

该熵恒非正，$h_G(P) = 0$ 当且仅当 $P = mu_G$，且对左平移不变；卷积不减少熵，即 $h_G(P_1) <= h_G(P_1 * P_2)$。函数 $psi$ 非负，在 $(-infinity, 0]$ 上单调不增，对负自变量严格为正，并满足 $psi(x) >= min(-x, 1/8)^5 / 33$ 与 $psi(x) <= -x/2$。在连通紧交换群上，把非负函数重排为圆周上的对称递减函数不改变其分布与相对熵，并使卷积在集合上的积分优超，从而把问题化归到圆周。

#theorem[连通紧交换群上的定量熵跳][设 $G$ 为连通、紧、第二可数的交换拓扑群，$P_1, P_2$ 为对 $mu_G$ 相对熵有限的 Borel 概率测度。则卷积熵增
$ h_G(P_1 * P_2) - frac(h_G(P_1) + h_G(P_2), 2) $
有仅依赖于 $G$ 的定量下界；特别地，
$ psi(h_G(P)) <= h_G(P * P) - h_G(P) $。]
#proof[把两个因子重排到圆周上，由卷积优超不等式得到熵的重排不等式；小相对熵情形用 Hellinger–Young 界，大相对熵情形用圆周上对称递减密度的定量熵跳界，两段拼接即得所述下界。]

#corollary[密度的反向 Pinsker 不等式][设 $mu$ 为概率测度，$f >= 0$，$integral f dif mu = 1$，$f (log f)^2$ 可积且 $d_(upright("TV"))(f mu, mu) < 1$。则
$ D(f mu parallel mu) <= frac(1 + sqrt(V(f)), 1 - d_(upright("TV"))(f mu, mu)) $，
其中 $V(f) = integral f (log f)^2 dif mu - (integral f log f dif mu)^2$ 是对数密度的方差。圆周上支撑在四分之一周期球内的密度满足 Shannon–Stam 熵幂不等式。]

#example[假设的必要性][在非平凡有限群上，$h_G(delta_0) = -log abs(G)$ 有限而 $delta_0 * delta_0 = delta_0$，熵跳不为正，说明连通性不可去。在圆周 $bb(R)/bb(Z)$ 上，单点测度对 Haar 测度的相对熵为无穷，熵为 $-infinity$，且与自身卷积不变，说明有限相对熵的假设同样必要；而半径 $r <= 1/2$ 的闭球上的均匀分布满足 $h_(bb(T))(upright("Unif")(B(0, r))) = log(2r)$。]

离散信道的容量是互信息对输入分布的上确界；对弱对称信道，均匀输入达到容量，且 $C(W) = (H(u_X W) - H(W(x_0)))/log 2$。有限星座在复 Gaussian 噪声下的条件熵有 Jensen 型闭式上界。代入型经验熵估计量具有 $O(1/n)$ 的负偏差，Miller–Madow 修正后余项为 $O(n^(-2))$。累积熵与 Kerridge 不准确度可由次序统计量的间距和表示，经验累积熵在两两独立的样本下几乎必然收敛。交叉熵损失与 softmax 复合后的梯度为 $-(y - sigma(z))$。
