== 弱最优传输、重心凸序对偶与非平衡传输

设 $(X, Sigma_X)$ 与 $(Y, Sigma_Y)$ 为可测空间。弱最优传输以弱费用泛函 $C(x, p)$ 代替经典的点对点费用，其中 $p$ 是 $Y$ 上的测度，而 $C$ 取值于 $[0, infinity]$。

#definition[弱传输费用][对 $X$ 上的测度 $mu$ 与 $Y$ 上的测度 $nu$，令
$ cal(V)_C (mu, nu) = inf_kappa integral_X C(x, kappa_x) dif mu(x), $
其中下确界取遍所有把 $mu$ 推前为 $nu$ 的马尔可夫核 $kappa : X arrow.r Y$。若不存在这样的核（例如 $mu(X) != nu(Y)$），则该费用等于 $infinity$。]

给定势函数 $psi : Y arrow.r bb(R)$，其弱 $C$-变换为
$ psi^C (x) = inf_p lr(( C(x, p) - integral_Y psi dif p )), $
其中 $p$ 取遍使 $psi$ 可积的概率测度。逐点对偶容许性可以完全刻画：实数 $r$ 满足 $r <= psi^C (x)$ 当且仅当对每个概率测度 $p$ 都有
$ ( r + integral_Y psi dif p )_+ <= C(x, p). $
费用泛函的逐点控制保持弱传输费用的相应不等式。可测映射 $T : X arrow.r Y$ 的 Dirac 核给出上界 $cal(V)_C (mu, nu) <= integral_X C(x, delta_(T(x))) dif mu(x)$，其中 $nu$ 是 $mu$ 在 $T$ 下的像；若 $C(x, delta_x) = 0$ 对 $mu$-几乎处处的 $x$ 成立，则 $cal(V)_C (mu, mu) = 0$。当 $Y$ 为非空标准 Borel 空间且 $mu$ 有限时，$cal(V)_C$ 也可写成对耦合取下确界的形式。

对乘积可测的费用 $c : X times Y arrow.r [0, infinity]$，取线性泛函 $C_c (x, p) = integral_Y c(x, y) dif p(y)$。此时经典 Kantorovich 费用满足 $cal(T)_c (mu, nu) <= cal(V)_(C_c) (mu, nu)$；若 $Y$ 非空标准 Borel 且 $mu$ 有限，则等号成立。

#theorem[弱 Kantorovich 对偶不等式][设 $phi in L^1 (mu)$、$psi in L^1 (nu)$，且对每个 $x$ 与每个概率测度 $p$ 都有 $phi(x) + integral_Y psi dif p <= C(x, p)$，等价地 $phi(x) <= psi^C (x)$。则
$ integral_X phi dif mu + integral_Y psi dif nu <= cal(V)_C (mu, nu). $]

#proof[把逐点假设用于任一容许核 $kappa$ 的取值 $kappa_x$，对 $mu$ 积分，再用 Fubini 定理与 $psi$ 的可积性。]

设 $E$ 为实赋范空间。对非负函数 $theta : E arrow.r [0, infinity]$，重心弱费用定义为 $B_theta (x, p) = theta (x - integral_E y dif p(y))$，若恒等函数对 $p$ 不可积则取 $infinity$。测度 $nu$ 的中心化马尔可夫膨胀是指一对 $(eta, delta)$，其中 $eta$ 是 $E$ 上的概率测度，$delta$ 是马尔可夫核，使 $delta$ 把 $eta$ 推前为 $nu$，且 $integral_E y dif delta_x (y) = x$ 对 $eta$-几乎处处的 $x$ 成立。

#theorem[重心投影定理][设 $E$ 为可分实 Banach 空间，$mu$ 为 Borel 概率测度，$nu$ 为使恒等函数可积的 Borel 测度。则
$ cal(V)_(B_theta) (mu, nu) = inf_((eta, delta) in cal(D)(nu)) integral_E integral_E theta(x - y) dif delta_x (y) dif mu(x). $]

#proof[一个方向由对每个核作重心分解得到；反向依赖可分性下可测选择的存在性。]

条件 Jensen 不等式把重心弱费用与同一凸函数给出的经典 Kantorovich 费用联系起来。取 $theta(z) = norm(z)^2$ 时，可分实 Hilbert 空间上的条件方差分解把 $integral integral norm(x - y)^2 dif delta_x (y) dif mu(x)$ 拆成重心偏差项与核内方差项之和。

#theorem[Dobrushin 最大耦合][设 $mu$、$nu$ 为 $X$ 上质量相等的有限测度，离散 Hamming 费用 $h$ 在 $X times X$ 的对角线上取 $0$、其余取 $1$。存在耦合 $pi$ 使
$ 2 integral h dif pi = norm(mu - nu)_("TV"), $
并且 $pi$ 对费用 $h$ 是最优的。]

#proof[由 Jordan 分解的格运算，$mu$ 与 $nu$ 的交 $mu and nu$ 等于 $mu$ 减去 $mu - nu$ 的正部；据此构造的耦合与全变差的逐点公式吻合。]

若费用 $c$ 在对角线上为零且有有限上界 $M$，则等质量有限测度满足 $2 cal(T)_c (mu, nu) <= M norm(mu - nu)_("TV")$；在距离可测的扩张伪度量空间上，若对角线的直径有界 $D$，则 $2 W_1 (mu, nu) <= D norm(mu - nu)_("TV")$。

#definition[非平衡传输费用][称 $pi$ 为 $(mu, nu)$ 的次耦合，若它的两个边缘分别被 $mu$ 与 $nu$ 控制。给定费用 $c$ 与惩罚系数 $lambda$，令
$ U_(c, lambda) (mu, nu) = inf_pi lr(( integral c dif pi + lambda lr(( (mu(X) - pi(X times Y)) + (nu(Y) - pi(X times Y)) )) )), $
其中下确界取遍所有次耦合 $pi$。]

#theorem[截断费用恒等式][设 $c$ 可测，$mu$、$nu$ 为质量相等的有限测度。则对每个 $lambda in [0, infinity]$，
$ U_(c, lambda) (mu, nu) = cal(T)_(min(c, 2 lambda)) (mu, nu). $]

#proof[把次耦合缺失的质量沿对角线补回成平衡耦合，再逐点比较两侧的费用。]

等质量时，$U_(c, lambda)$ 也等于部分传输费用加 $2 lambda epsilon$ 对 $epsilon <= mu(X)$ 取下确界；若 $c(x, x) = 0$，则 $U_(c, lambda) (mu, nu) <= lambda norm(mu - nu)_("TV")$。在标准 Borel 扩张伪度量空间上它满足三角不等式；当 $0 < lambda < infinity$ 时，它在概率测度上度量弱收敛；在 Polish 度量空间上，$U_(d, lambda) (mu, nu) = 0$ 当且仅当 $mu = nu$。质量不等时它与经典费用可以相差悬殊：实直线上存在 $cal(T)_d = infinity$ 而 $U_(d, 1) = 1$ 的情形。

对可测非负权函数 $f$ 与符号测度 $eta$，加权 $f$-变差范数定义为
$ norm(eta)_f = sup_g abs(integral g dif eta), $
其中 $g$ 取遍满足 $abs(g) <= f$ 的可测函数。由 Hahn–Jordan 分解，它等于 $integral_E f dif abs(eta)$，在 $f$ 可积时即为通常的 Bochner 积分。把它用于 $eta = mu - nu$ 得到有限测度间的加权 $f$-变差距离；它满足三角不等式，权取常数 $1$ 时退化为全变差距离。

一般 $L^p$-Wasserstein 距离对每个 $p in (0, infinity)$ 定义为
$ W_p (mu, nu) = lr(( inf_(pi in cal(P)(mu, nu)) integral d(x, y)^p dif pi ))^(1 / max(p, 1)). $
当 $p >= 1$ 且距离联合可测时，它与通常的 $L^p$-Wasserstein 距离一致；当 $p <= 1$ 时，它就是费用 $d^p$ 的原始传输费用。借助 Dobrushin 最大耦合可得，若 $mu$、$nu$ 等质量且 $d(x, x_0)^p$ 对 $abs(mu - nu)$ 可积，则
$ W_p (mu, nu)^(max(p, 1)) <= 2^(max(p, 1) - 1) integral d(x, x_0)^p dif abs(mu - nu) (x). $
常数在 $p >= 1$ 时是精确的：实直线上取 $delta_1$、$delta_(-1)$ 与 $x_0 = 0$，两侧都等于 $2^p$。若 $d(x, x_0)^p <= c f(x)$，右端可换成 $2^(max(p, 1) - 1) c norm(mu - nu)_f$。反向地，对非负 $L$-Lipschitz 函数 $phi$ 有
$ lr(( integral phi^p dif mu ))^(1 / max(p, 1)) <= lr(( integral phi^p dif nu ))^(1 / max(p, 1)) + L^(min(p, 1)) W_p (mu, nu). $

这些比较把全变差收敛提升为带矩的收敛。若 $0 <= p < tilde(p)$，截断 $R >= 1$，且 $tilde(p)$ 阶矩有限，则权为 $1 + d(x, x_0)^p$ 的变差距离被 $2 R^p norm(mu - nu)_("TV")$ 与一个尾项之和控制。若全变差以 $C exp(- c t)$ 指数衰减，且 $tilde(p)$ 阶矩关于时间一致有界，则该变差距离也指数衰减，速率可取任意小于 $c (1 - p / tilde(p))$ 的常数；对初值一致的情形，结论对初值一致成立。
