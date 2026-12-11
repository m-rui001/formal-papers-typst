== 定向渗流、PAC–Bayes 泛化界与抛物型随机偏微分方程

本节讨论定向渗流、PAC–Bayes 泛化不等式与抛物型随机偏微分方程的分析基础。

#definition[定向渗流的格点与事件][设
$ cal(L) = lr(\{ (x, n) in bb(Z) times bb(N) | x + n in 2 bb(Z) \}) $
为旋转的偶时空格点，从 $(x, n)$ 到 $(x plus.minus 1, n + 1)$ 的一步称为定向步。给定开闭配置 $eta$，定向点路径是除起点外所经点均开的定向步序列，$z$ 的前向簇 $C(z)$ 由从 $z$ 可达的点组成。在参数为 $p$ 的齐次 Bernoulli 乘积测度下，记 $tilde(theta)(p)$ 为 $C(0, 0)$ 无限的概率，临界概率 $tilde(p)_c$ 为使 $tilde(theta)(p) = 0$ 的 $p$ 的上确界。对有限区域 $R$，竖直穿越事件 $cal(C)_v (R)$ 指存在落在 $R$ 内、自最下到最上时间层的定向点路径，水平穿越事件 $cal(C)_h^(plus.minus) (R)$ 类似定义。]

格点 $cal(L)$ 通过 $(a, b) mapsto (a - b, a + b)$ 与第一象限对应，两者的存活概率满足 $theta_(op)(p) = p tilde(theta)(p)$，故临界概率相同，且 $1/2 <= tilde(p)_c < 1$。穿越事件递增且在有限区域时柱可测，其概率在时空平移下不变，空间反射互换左右穿越。

#theorem[临界盒穿越与带缺陷的键渗流][存在 $epsilon in (0, 1/2]$，使得在临界参数 $tilde(p)_c$ 下，一族尺寸趋于无穷、底宽与高度成固定比例的平行四边形盒 $R$ 满足
$ bb(P)(cal(C)_v (R)) >= epsilon, quad bb(P)(cal(C)_h^(plus.minus) (R)) >= epsilon. $
逐点不小于临界参数的点密度剖面给出同样的下界。又存在 $c in (0, 1)$，使对 $p >= 1 - c$ 与 $theta in (0, c]$，在各时间层独立服从几何分布的缺陷环境 $zeta$ 下，从原点出发的定向键渗流以正的淬火概率存活。]

#proof[盒穿越下界由临界点处的重整化拼接得到，对偶性联系竖直与水平穿越。带缺陷的结论先在无缺陷环境中建立严格正的存活概率，再借助缺陷的独立性与几何尾的指数衰减把它吸收进 $p$ 接近 $1$ 的余量。]

两处条件都不可省：若 $p < 1/2$，则对任意缺陷环境淬火存活概率为零；若 $p$ 严格低于临界值，则 $n times 3n$ 盒的竖直穿越概率随 $n$ 衰减。

设 $cal(H)$ 为假设空间，带先验概率测度 $P$；损失 $L : cal(H) times alpha -> [0, 1]$ 联合可测，样本 $z_1, dots, z_N$ 独立同分布。Donsker–Varadhan 变分公式给出 $bb(E)_Q f <= op("KL")(Q, P) + log bb(E)_P exp(f)$，与损失的指数矩上界结合即得下述不等式。

#theorem[PAC–Bayes 泛化不等式][对任意 $lambda > 0$ 与 $delta in (0, 1]$，以至少 $1 - delta$ 的概率，对 $cal(H)$ 上一切概率测度 $Q$ 同时有
$ bb(E)_Q bb(E)_z [L(h, z)] <= 1/N sum_(i=1)^N bb(E)_Q [L(h, z_i)] + (op("KL")(Q, P) + log(1/delta))/(lambda N) + lambda/(8 N). $
其变体包括以相对熵 $op("kl")(hat(R), R)$ 控制泛化间隙的 Maurer 界（要求 $N >= 8$），以及用凸比较函数 $Phi_a (p) = -log(1 - p(1 - exp(-a)))/a$ 表述的 Catoni 界。]

#proof[先对固定后验用指数矩的 Markov 不等式与变分公式得到所述概率的界，再经外测度延拓使其对一切后验同时成立；Maurer 界与 Catoni 界分别来自二项相对熵的矩母函数上界与凸比较函数的 Galois 对应。]

Maurer 凸支配引理是共同工具：独立同分布、取值于 $[0, 1]$、均值为 $p$ 的 $X_1, dots, X_m$ 对 $[0, 1]^m$ 上的连续凸函数 $f$ 满足 $bb(E) f(X_1, dots, X_m) <= bb(E) f(B_1, dots, B_m)$，$B_i$ 为参数 $p$ 的 Bernoulli 变量；取 $f$ 为指数型相对熵函数得 $bb(E) exp(m op("kl")(bar(X) parallel p)) <= 2 sqrt(m)$，$m = 1$ 时等号成立。

#proposition[样本二次型的下尾集中][设 $X_1, dots, X_n$ 独立同分布，取值于 $bb(R)^d$，四阶矩有限，并且对一切方向满足 $bb(E) lr(chevron.l X_1, v chevron.r)^4 <= c (bb(E) lr(chevron.l X_1, v chevron.r)^2)^2$。则存在只依赖 $c$ 的常数 $C, k > 0$，使经验二次型低于其期望的 $1 - eta$ 倍的概率被 $C exp(-k eta^2 n)$ 控制，且对方向一致。半正定矩阵二次型与秩一外积的经验平均有依赖秩 $min(n, d)$ 的版本。]

#proof[对截断后的对称化方向平方用高斯 PAC–Bayes 变分界，再对截断阈值作层蛋糕积分；秩一情形先作到 $min(n, d)$ 维子空间的等距约化，再对 Rademacher 和应用尾界。]

指数阶最优：由两个尖峰向量支撑的分布说明下尾概率不能以更好的常数改进。

#definition[Dalang 谱条件][设 $mu$ 为 $s$-有限谱测度，$psi : E -> bb(R)$ 为非负可测的耗散符号。有限时域的抛物谱能量为
$ cal(D)_(mu, psi)(t) = integral_0^t integral_E exp(-2 psi(xi) r) dif mu(xi) dif r, $
预解谱积分为 $cal(R)_(mu, psi) = integral_E (1 + psi(xi))^(-1) dif mu(xi)$；称 $(mu, psi)$ 满足 Dalang 条件，若 $cal(R)_(mu, psi) < infinity$。]

该条件与 $cal(D)_(mu, psi)(t) < infinity$ 等价（$t > 0$）。对一维线性随机热方程，Green 函数的点态方差有精确值 $integral_0^t integral_(bb(R)) G_(t-r)(x - z)^2 dif z dif r = sqrt(t/(2 pi))$，空间增量能量满足一致界 $integral_0^t integral_(bb(R)) (G_(t-r)(x - z) - G_(t-r)(y - z))^2 dif z dif r <= 9/(4 sqrt(2 pi)) abs(x - y)$，时间增量能量有显式闭式；代入中心化高斯增量的 Kolmogorov 判据即得样本轨道的正则性。白噪声的维数二分性体现为 $d = 1$ 与 $d >= 2$ 的差别。

#theorem[弱奇异温和解与抛物 Anderson 间歇性][设 $E$ 为完备实赋范空间，$cal(M)$ 为 $C([0, T], E)$ 上奇异指数 $gamma in [0, 1)$、Lipschitz 常数为 $L$ 的弱奇异抛物 Volterra 型温和算子，即
$ norm(cal(M) u (t) - cal(M) v (t)) <= L integral_0^t (t - r)^(-gamma) norm(u(r) - v(r)) dif r. $
则 $cal(M)$ 有唯一不动点 $u^* in C([0, T], E)$。又设 $m$ 为更新方程 $m(t) = c + kappa integral_0^t m(r)/sqrt(8 pi (t - r)) dif r$（$c, kappa >= 0$，$t >= 0$）的非负连续解，则 $m(t) >= c exp(kappa^2 t/8)$，且对每个 $beta > kappa^2/8$ 有 $m(t) <= C_beta exp(beta t)$。]

#proof[Bielecki 指数重标度 $u mapsto e^(-beta t) u(t)$ 把温和算子变成压缩映射，压缩常数被 $L beta^(gamma - 1) Gamma(1 - gamma)$ 控制，取 $beta$ 充分大即得唯一不动点。间歇性下界由核恒等式 $integral_s^t (8 pi (t - r))^(-1/2) (8 pi (r - s))^(-1/2) dif r = 1/8$ 的两步 Volterra 迭代给出，上界由反向迭代得到。]

其余工具可概括如下。热核的 Laplace 演算给出逐点控制 $abs(Delta K_t (x)) <= C_d t^(-1) K_(2 t)(x)$、空间 Fourier 变换 $cal(F)(Delta K_t)(xi) = -4 pi^2 norm(xi)^2 exp(-4 pi^2 t norm(xi)^2)$，以及相应截断算子的 $L^2$ 范数不超过 $4$。Bessel 势核由热核从属公式定义，非负、偶且 $L^1$ 质量为 $1$，其卷积算子在每个 $L^p$ 上是压缩；实值 Bessel 势空间与 $L^2$ 等距同构，并在 $2 s > op("dim") E$ 时连续嵌入 $C_0(E)$。概率方面，柱状 Wiener 积分满足 Itô 等距，连续鞅的 Burkholder–Davis–Gundy 不等式与可选停止成立，Walsh 积分具有 $L^2$ 等距、矩估计与独立白噪声族的解耦引理。
