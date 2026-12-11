== 高斯测度的 Ehrhard–Borell 不等式、协方差表示与极值渐近

设 $phi$ 与 $Phi$ 分别为标准正态分布的密度与分布函数，$Q(u) = 1 - Phi(u)$ 为其上尾。分位数函数 $Phi^(-1)$ 在 $(0,1)$ 上连续可微，导数为 $1 / phi(Phi^(-1)(p))$，并且 $Phi^(-1)(Q(x)) = -x$；当 $p -> 0^+$ 时 $Phi^(-1)(p) -> -infinity$。把它延拓到整条实轴：$p <= 0$ 时取 $-infinity$，$p >= 1$ 时取 $+infinity$，得到取值于扩充实数的严格递增函数，仍记作 $Phi^(-1)$。

#definition[高斯热流][设 $E$ 为 $d$ 维欧氏空间，$Z$ 为 $E$ 上的标准高斯向量。对 $t in [0,1]$ 与函数 $f : E -> bb(R)$，定义
$ (P_t f)(x) = bb(E)[f(x + sqrt(1 - t) Z)] . $
$t = 0$ 时它是高斯卷积，$t = 1$ 时退化为 $f$。若 $f$ 连续且取值于 $(0,1)$，则 $(t, x) -> (P_t f)(x)$ 联合连续并保持严格介于 $0$ 与 $1$ 之间；对 $t < 1$ 还有反向热方程 $partial_t u + frac(1, 2) Delta u = 0$。]

#theorem[Ehrhard–Borell 不等式][设 $E$ 为有限维实内积空间，$mu$ 为 $E$ 上中心化（可以退化）的高斯测度，$A, B, C subset E$ 非空且 $mu$-可测，$t in [0, 1]$，并设 $t thin A + (1 - t) thin B subset C$。则
$ t thin Phi^(-1)(mu(A)) + (1 - t) thin Phi^(-1)(mu(B)) <= Phi^(-1)(mu(C)) . $]
#proof[先设 $A, B$ 紧。此时 $P_t$ 给出反向热方程的解，对距离函数障碍的逼近应用抛物极值原理，并用分位数的导数公式比较边界值，即得紧集情形。一般可测集与退化测度分别由紧集逼近和向低维子空间的投影得到。]

由此立得平移分位数的凹性：若 $K$ 凸且 $mu(v + K) in (0,1)$ 对一切 $v$ 成立，则 $v -> Phi^(-1)(mu(v + K))$ 是凹函数；特别地，对凸的中心对称集 $K$ 有 $mu(v + K) <= mu(K)$。半直线使不等式取等，而当 $t in.not [0, 1]$ 时不等式不再成立。

#theorem[高斯协方差表示][设 $S$ 为半正定矩阵，$mu$ 为均值向量。对 $alpha in [-1, 1]$，以 $mat(delim: "(", S, alpha S; alpha S, S)$ 为协方差、以 $(mu, mu)$ 为均值的联合高斯律，其两个边缘都是均值为 $mu$、协方差为 $S$ 的高斯律；$alpha = 0$ 时两块独立，$alpha = 1$ 时两块几乎处处相等。对梯度有界的可微函数 $f, g$，$op("Cov")(f(X), g(X))$ 可沿此插值族写成积分；当 $S$ 正定时，Lipschitz 函数同样成立。标准高斯测度下的等价形式是
$ op("Cov")(f, g) = integral_0^infinity bb(E)[lr(chevron.l nabla f(X), nabla (P_t g)(X) chevron.r)] dif t . $]

插值族的特征函数关于 $alpha$ 有显式表达式，对它求导并积分，便把 $alpha = 1$ 的完全相关情形与 $alpha = 0$ 的独立情形连接起来；Lipschitz 情形由对称截断逼近得到。

同一协方差加权梯度范数给出集中不等式。记 $L_S(f)^2 = sup_x norm(S^(1/2) nabla f(x))^2$，则对协方差为 $S$ 的高斯向量 $X$ 与 Lipschitz 函数 $f$ 有 $op("Var")(f(X)) <= L_S(f)^2$，并且对 $x > 0$，
$ P(f(X) - bb(E)[f(X)] >= x) <= (bb(E)[(f(X) - bb(E)[f(X)])^+] / x) exp(- x^2 / (2 L_S(f)^2)) <= (sqrt(pi) / (2 sqrt(2) x)) L_S(f) exp(- x^2 / (2 L_S(f)^2)) . $
这里 $L_S(f)^2 <= lambda_"max"(S) thin sup_x norm(nabla f(x))^2$；对坐标最大函数则有 $L_S^2 = max_i S_(i i)$。其证明是先用 Poincaré 不等式控制中心化正部的一阶矩，再对 Laplace 变换作一阶估计。

#theorem[Banaszczyk 向量平衡定理][设 $E$ 为有限维实内积空间，$K subset E$ 闭、凸且关于原点对称，$gamma$ 为标准高斯测度。若 $gamma(K) >= 3/4$，则对任意有限向量族都存在符号选择，使全部和落入 $K$ 的一个固定倍数膨胀；若 $gamma(K) >= 1 - 1/(4(n+1))$，则可以要求所有前缀和同时落入该膨胀。]
#proof[关键是凸步算子 $K * u = ((K - u) inter (K + u)) + [-2, 2] thin u$。它保持凸性、原点对称性与闭性，并且当 $norm(u)$ 足够小时保持高斯测度不低于阈值；对向量族归纳地选取符号即得结论。]

#theorem[Pickands 常数与方差峰尾部渐近][对 $0 < alpha <= 2$，令
$ cal(H)_alpha (S) = bb(E)[op("sup")_(t in [0, S]) exp(sqrt(2) B_alpha (t) - t^alpha)] , $
其中 $B_alpha$ 为 Hurst 指数为 $alpha/2$ 的双边分数布朗运动。则 $cal(H)_alpha = lim_(S -> infinity) cal(H)_alpha (S) / S$ 存在且严格为正，并且 $cal(H)_2 (S) = 1 + S / sqrt(pi)$，$cal(H)_2 = 1 / sqrt(pi)$。
设 $X_t$ 为中心化、几乎必然连续的高斯过程，在 $(a, b)$ 内一点 $t_0$ 达到唯一的单位方差峰，方差在该点附近按幂律衰减。则存在由局部幂律参数决定的常数 $C > 0$，使 $P(op("sup")_(t in [a, b]) X_t >= u)$ 与 $cal(H)_alpha C thin u^(2/alpha - 2/beta) Q(u)$ 渐近等价（$u -> infinity$）。]
#proof[以 $lambda = A^(-1/alpha)$ 重整化时间，把峰邻域化为单位方差过程；内区用 Riemann 和与 Gamma–Laplace 积分 $integral_0^infinity exp(-B x^beta) dif x = Gamma(1/beta + 1) / B^(1/beta)$ 估计，外区用领口尾界与 Borell–TIS 的超指数小性，相邻短区间则用 Slepian 比较与短区间 Pickands 界给出上下界。]

作为极值问题的另一侧，负漂移高斯随机游走的全时上确界有显式矩母函数。设增量为 $cal(N)(-mu delta, delta)$，$mu, delta > 0$，$M_infinity$ 为全过程上确界，则对 $theta < 2 mu$，
$ bb(E)[e^(theta M_infinity)] = exp(sum_(k=0)^infinity (1/(k+1)) bb(E)[e^(theta max(S_(k+1), 0)) - 1]) , $
而级数的连续对应物满足 $integral_0^infinity g(theta, mu, t) / t dif t = log(2 mu / (2 mu - theta))$。小步长时，$sqrt(delta)$ 阶的修正由常数 $c = - "Re" upright("zeta")(1/2) / sqrt(pi) > 0$ 决定：$log bb(E)[e^(theta M_infinity)]$ 与 $log(2 mu / (2 mu - theta))$ 之差除以 $sqrt(delta)$ 趋于 $- theta c / sqrt(2)$。
