== 高斯展开、有限总体抽样与矩阵指数分布

设 $gamma$ 为标准正态测度，$H_d$ 为概率论 Hermite 多项式，$h_d = H_d slash sqrt(d!)$。这族多项式在 $L^2(gamma)$ 中标准正交，满足奇偶性 $h_d(-x) = (-1)^d h_d(x)$ 以及平移指数生成恒等式
$ integral h_d(x) e^(t x - t^2 slash 2) dif gamma(x) = t^d slash sqrt(d!) $。

#definition[高斯 Hermite 系数][对 $f in L^2(gamma)$ 与 $k in bb(N)$，令
$ c_k(f) = integral f(x) H_k(x) dif gamma(x) $。]

#theorem[Hermite 展开的范数与协方差][对每个 $q > 1$，
$ liminf_(d -> infinity) norm(h_d)_(L^q(gamma))^(1 slash d) >= sqrt(q - 1) $；
若 $norm(h_d)_(L^q(gamma)) <= (q - 1)^(d slash 2)$ 最终成立（例如 $q >= 2$ 时由高斯超压缩性给出），则该下极限是极限并等于 $sqrt(q - 1)$。此外有 Parseval 恒等式
$ sum_(k = 0)^infinity c_k(f)^2 slash k! = integral f(x)^2 dif gamma(x) $，
并且对相关系数为 $rho$ 的标准二元高斯对 $(U, Y)$，
$ "Cov"(f(U), g(Y)) = sum_(k = 1)^infinity rho^k c_k(f) c_k(g) slash k! $。]

#proof[用 Hölder 不等式把 $h_d$ 与指数倾斜 $e^(t x - t^2 slash 2)$ 配对，取 $t = sqrt((q - 1) d)$ 并代入初等 Stirling 上界 $d! <= e d (d slash e)^d$，得到 $norm(h_d)_(L^q(gamma)) >= (q - 1)^(d slash 2) slash sqrt(e d)$，开 $d$ 次方即得所求下界。协方差展开由二元高斯的生成函数逐项积分得到。]

由此得到 Gebelein 不等式 $abs("Cov"(f(U), g(Y))) <= abs(rho) norm(f)_(L^2(gamma)) norm(g)_(L^2(gamma))$；若 $f$ 或 $g$ 为偶函数，则界改进为 $rho^2$ 倍，并由 $x^2 - 1$ 取等。区间示性函数的系数有闭式
$ c_(k+1)(1_([a, b])) = H_k(a) phi(a) - H_k(b) phi(b) $。

设 $H$ 为可分完备实 Hilbert 空间。

#theorem[Hilbert 空间上的高斯测度][若 $mu$ 是 $H$ 上具有有限二阶矩的 Borel 测度，则其中心化协方差双线性型由一个有界自伴正算子 $C_mu$ 表示，$C_mu$ 属于迹类且
$ op("tr")(C_mu) = integral norm(z - m)^2 dif mu(z) $，其中 $m$ 为 $mu$ 的均值。反之，给定 $m in H$ 与正迹类算子 $C$，存在唯一的高斯 Borel 概率测度以 $m$ 为均值、以 $C$ 为中心化协方差算子；当 $C$ 单射时，该测度的拓扑支撑是整个 $H$。]

#proof[迹类性由 Bessel 型的核范数界得到；存在唯一性由特征函数 $hat(mu)(t) = exp(i lr(chevron.l t, m chevron.r) - lr(chevron.l C_mu t, t chevron.r) slash 2)$ 决定。]

协方差算子的特征向量给出 Karhunen–Loève 展开，其部分和在均方意义下收敛；对应于正交特征向量的中心化投影相互独立。

#theorem[超几何分布的反集中与二项逼近][从含 $K$ 个标记个体的 $N$ 个个体中不放回抽取 $n$ 个，所得超几何律的点质量在众数 $floor(((K + 1)(n + 1)) slash (N + 2))$ 处最大；在平衡范围 $N slash 4 <= n <= 3 N slash 4$、$sqrt(N) <= K <= N slash 2$ 内，每个单点的质量不超过 $40 slash N^(1 slash 4)$。记 $p = K slash N$，则超几何计数与二项计数的全变差距离为 $(n - 1) slash (N - 1)$ 量级，并且两者的中心化计数都是方差代理为 $n slash 4$ 的次高斯变量：
$ P(abs(X - n p) >= n eta) <= 2 e^(-2 n eta^2) $。]

#proof[单峰性来自相邻点质量之比的单调性，反集中界由众数处的初等估计给出；全变差界用交换性论证，Hoeffding 界由矩母函数的比较推出。]

联合下降阶乘矩由 Vandermonde 卷积给出闭式 $bb(E)[(X)_a (n - X)_b] = frac((K)_a (N - K)_b (n)_(a + b), (N)_(a + b))$。对含 $m$ 个球、$k$ 种颜色的罐子，不放回与有放回抽取 $r$ 次所得分布律之间的全变差距离不超过 $(k - 1) r slash m$。

#definition[矩阵指数表示][设 $alpha, t in bb(R)^n$，$T$ 为 $n$ 阶实矩阵。若 $T$ 的特征值实部皆为负，函数 $x |-> alpha^T e^(x T) t$ 在 $(0, infinity)$ 上非负且积分为 $1$，则称 $(alpha, T, t)$ 为一个矩阵指数表示，其密度在 $x > 0$ 处取 $alpha^T e^(x T) t$，在 $x <= 0$ 处取 $0$。]

#theorem[矩阵指数分布的最小阶][矩阵指数表示的 Laplace 变换是有理函数
$ integral_0^infinity e^(-theta x) alpha^T e^(x T) t dif x = alpha^T (theta I - T)^(-1) t = P(theta) slash Q(theta) $，
其中 $Q(theta) = op("det")(theta I - T)$；若 $P$ 与 $Q$ 互素，则最小表示阶至少为 $op("deg") Q$。对阻尼振荡密度
$ e^(-x) (c_0 + sum_(l = 1)^L (c_l cos(l omega x) + d_l sin(l omega x))) $，
当 $omega > 0$、$c_0 != 0$ 且各 $(c_l, d_l) != (0, 0)$ 时，其最小表示阶恰为 $2 L + 1$。]

#proof[有理性由预解式恒等式与伴随矩阵公式给出；下界来自既约分母必须整除任何表示的特征多项式；阻尼振荡情形中极点的个数为 $2 L + 1$，从而达到该下界。]

相型分布是出口向量取 $-T bold(1)$ 的特例，并被矩阵指数分布严格包含：密度 $frac(5, 3) e^(-x) cos^2 x$ 是 3 阶矩阵指数分布，却不是任何相型分布。此外形状为 $alpha$ 的 Gamma 分布的平方变异系数等于 $1 slash alpha$。

三参数广义逆高斯分布的密度与 $x^(q - 1) e^(-(a x + b slash x) slash 2)$ 成比例，归一化常数为 $2 (b slash a)^(q slash 2) K_q(sqrt(a b))$。当 $a, b > 0$ 时任意实幂都可积，且
$ bb(E)[X^s] = (b slash a)^(s slash 2) K_(q + s)(sqrt(a b)) slash K_q(sqrt(a b)) $；
取倒数把参数 $(q, a, b)$ 变为 $(-q, b, a)$。其密度在 $frac(q - 1 + sqrt((q - 1)^2 + a b), a)$ 处取得唯一严格极大值。当 $q > 0$ 且 $b -> 0^+$ 时，该族弱收敛到形状为 $q$、速率为 $a slash 2$ 的 Gamma 分布。矩阵变体在正定锥上以行列式幂代替幂函数，并满足同样的求逆对偶。

在对称群上，Kendall $tau$ 距离即逆序数。以 $e^(-theta d_tau(sigma, pi_0))$ 为权重的 Mallows 分布的配分函数有乘积分解
$ psi_J(theta) = product_(j = 1)^J sum_(k = 0)^(j - 1) e^(-k theta) $，
由此得到平均距离的闭式；独立同分布样本的平均距离满足中心极限定理
$ sqrt(n slash v_J(theta)) (bar(D)_n - kappa_J(theta)) arrow.r cal(N)(0, 1) $。

其余分布族的主要结果如下。Hoyt 分布是两个独立中心高斯变量的欧氏模长，其四阶矩为 $2 + cos^2(2 phi)$，在 $phi = pi slash 4$ 时退化为 Rayleigh 分布。Kou 双指数分布是上下两个指数律的混合，均值为 $u slash eta_1 - (1 - u) slash eta_2$。Kummer–Beta 分布在变换 $x |-> 1 - x$ 下交换形状参数并反转倾斜。对数卡方分布是卡方律取对数后的像，矩母函数为 $2^t Gamma(nu slash 2 + t) slash Gamma(nu slash 2)$。广义 Marcum $Q$ 函数有 Bessel 积分表示与小参数渐近。逆 Wishart 分布的迹矩与二阶矩分别在 $p + 1 < nu$ 与 $p + 3 < nu$ 时可积，且阈值精确。Johnson $S_B$ 分布在上界趋于无穷时弱收敛到平移对数正态分布。
