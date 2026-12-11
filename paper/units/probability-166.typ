== Stein 方法：正态方程、零偏差与交换对

设 $gamma$ 为标准正态分布。对 $gamma$-可积的 $h$，记 $overline(h) = integral h dif gamma$。正态 Stein 算子为 $cal(A) f(x) = f'(x) - x f(x)$，其典则解为
$ f_h(x) = e^{x^2/2} integral_(-infinity)^x (h(u) - overline(h)) e^{-u^2/2} dif u . $
它满足 $cal(A) f_h = h - overline(h)$；当 $h$ 连续时 $f_h in C^1(bb(R))$，且该方程的有界解唯一。由尾部平衡与 Mills 比估计：若 $h$ 为 $L$-Lipschitz 函数，则 $norm(f_h)_infinity <= L$，$norm(f_h')_infinity <= sqrt(2/pi) L$，并且 $f_h'$ 是 $2L$-Lipschitz 的。对半直线示性函数，相应解在阈值处不可微，导数有严格小于 $1$ 的一致界，并满足 Chen–Shao 型指数衰减。

#theorem[正态分布的 Stein 刻画][设 $mu$ 为 $bb(R)$ 上的 Borel 测度，恒等函数关于 $mu$ 可积，$m in bb(R)$，$v >= 0$。若对每个有界且导数有界的 $C^1$ 函数 $f$ 都有
$ integral (v f'(x) - (x - m) f(x)) dif mu = 0, $
则 $mu$ 是均值为 $m$、方差为 $v$ 的正态分布；当 $v = 0$ 时 $mu$ 为点质量 $delta_m$。]

#proof[分部积分给出正态分布满足该恒等式。反之，代入典则解即对一切有界光滑的 $h$ 得到 $integral h dif mu = integral h dif N(m, v)$，再由分离性推出 $mu = N(m, v)$。对称 Rademacher 分布不满足 $v = 1$ 的恒等式。]

设 $p$ 为具有有限二阶矩的概率密度。尾积分 $T_p(beta)(x) = integral_x^infinity (beta(y) - integral beta p) p(y) dif y$ 关于 $beta$ 线性，取 $beta$ 为恒等函数时非负；$tau_p = T_p("id")/p$ 即 Stein 核。有界 $C^1$ 函数 $phi$ 满足分部积分
$ integral phi'(x) tau_p(x) p(x) dif x = integral phi(x)(x - mu) p(x) dif x, $
取 $phi$ 为恒等函数即得方差恒等式。高斯密度的 Stein 核恒为方差 $v$，$tau$ 在 $x mapsto a x + b$ 下变为 $a^2 tau$；若 $(q p)' = -(x - mu) p$ 且在无穷远消失，则 $tau_p = q$。该恒等式可推广到导数有界的线性增长检验函数。

设 $mu$ 为中心化、二阶矩有限且方差 $v > 0$ 的 Borel 概率测度。$mu^*$ 称为 $mu$ 的零偏差分布，若对每个导数有界的 $C^1$ 函数 $f$ 有
$ integral x f(x) dif mu = v integral f'(x) dif mu^* . $
这样的 $mu^*$ 存在且唯一，密度为 $p^*(y) = (integral_y^infinity x dif mu)/v$，且 $integral |y|^m dif mu^* = (integral |x|^(m+2) dif mu)/((m+1) v)$。非退化中心高斯分布恰为其不动点，对称 Rademacher 分布的零偏差变换是 $[-1, 1]$ 上的均匀分布。该变换对伸缩等变，且与独立和相容：独立中心化测度有限卷积的零偏差分布，是以各分量方差为权的零偏差分布的混合。

#theorem[零偏差的 Wasserstein 界][若 $mu$ 为中心化、二阶矩有限的 Borel 概率测度，方差 $v > 0$，则 $W_1(mu, N(0, v)) <= 2 W_1(mu, mu^*)$。三阶绝对矩有限的独立中心化随机变量之和（方差 $sigma^2$）与 $N(0, sigma^2)$ 的 $W_1$ 距离由三阶绝对矩之和显式控制，独立同分布时为 $O(n^(-1/2))$。]

#proof[把典则解代入零偏差恒等式并与高斯恒等式相减，再取 $1$-Lipschitz 检验函数的上确界；独立和的结论由混合分解与伸缩等变性得到。]

#definition[线性 Stein 交换对][设 $(W, W')$ 可交换，$W$ 关于子 $sigma$-代数 $cal(F)$ 可测，$lambda > 0$，且 $bb(E)(W' - W | cal(F)) = -lambda W$，则称 $(W, W')$ 为 $lambda$-线性 Stein 交换对。]

此时一阶矩为零，$bb(E)(W' - W)^2 = 2 lambda bb(E) W^2$，且对有界可测的 $f$ 有
$ bb(E)(W f(W)) = 1/(2 lambda) bb(E)((W' - W)(f(W') - f(W))) . $
线性关系近似成立时恒等式多出余项 $R$ 的贡献。标准正态下的对偶对 $(x, -x)$ 是速率为 $2$ 的例子，对角对则不是。

#theorem[交换对的正态逼近][设 $(W, W')$ 为 $lambda$-线性 Stein 交换对且 $W in L^3$。则 $cal(L)(W)$ 与标准正态的 $W_1$ 距离由 $lambda^(-1) bb(E)|W' - W|^3$ 及条件方差 $V = (2 lambda)^(-1) bb(E)((W' - W)^2 | cal(F))$ 与 $1$ 的偏差显式控制；近似线性情形与 Kolmogorov–Smirnov 距离有相应的修正界。]

#proof[将典则解代入交换对恒等式，用解的一阶与二阶正则性界估计各项，条件方差的波动由 Cauchy–Schwarz 不等式控制。]

局部依赖结构把上述界用于独立和。设 $(xi_i)$ 为中心化随机变量，$A_i$ 为其邻域，使 $xi_i$ 与邻域外的部分和独立，则二阶矩分解为 $bb(E)(sum_i xi_i)^2 = sum_i bb(E)(xi_i sum_(j in A_i) xi_j)$，而 Chen–Goldstein–Shao 的 $W_1$ 界以三阶绝对矩与邻域大小控制误差，单位模独立中心化变量的标准化和误差为 $(sqrt(n))^(-1)$；Kolmogorov–Wasserstein 转移不等式再把 $W_1$ 界转为分布函数的一致界。

组合情形中，设 $a = (a_(i j))$ 为 $n times n$ 双中心化矩阵，即每行每列之和为零，$pi$ 为均匀随机置换，$W(pi) = sum_i a_(i, pi(i))$。则 $bb(E) W = 0$，且在 $sum_(i, j) a_(i j)^2 = n - 1$ 时方差为 $1$。Bolthausen 的条件交换恒等式为
$ bb(E)(W f(W)) = 1/n sum_(i, j) a_(i j) bb(E)(f(W(pi^(i j))) - f(W(pi))), $
其中 $pi^(i j)$ 把 $pi(i)$ 换成 $j$；换位对满足速率为 $2/n$ 的线性回归关系。

#theorem[Bolthausen 组合中心极限定理][设 $n >= 2$，$a$ 为双中心化实矩阵，$sigma > 0$，且 $1/(n-1) sum_(i, j) a_(i j)^2 = sigma^2$。则 $W(pi)$ 与 $N(0, sigma^2)$ 的 Kolmogorov–Smirnov 距离由最大行和、列和 $Lambda$ 与 $n$、$sigma$ 的显式量控制，当 $n -> infinity$ 时趋于零。]

#proof[对换位增量作条件交换展开，分离对角二次型与离对角双线性项；后者用子矩阵条件化与 $L^1$ 矩界控制，截断条件方差的方差有统一上界。]

Poisson 情形中，Chen–Stein 算子为 $cal(A)_r g(k) = r g(k+1) - k g(k)$，其典则解 $g_h$ 满足 $cal(A)_r g_h = h - bb(E)(h)$，期望取参数 $r$ 的 Poisson 分布；反之，满足该恒等式的概率测度必为此分布，均值为 $p$ 的 Bernoulli 分布即不满足，映射 $k mapsto k + 1$ 则给出离散 size-bias 耦合。生灭过程给出统一的离散框架：若 $pi$ 满足细致平衡 $b_k pi_k = (k+1) pi_(k+1)$，则 Mills 比 $M_k^(-) = F_(k-1)/(k pi_k)$、$M_k^(+) = Q_k/(k pi_k)$ 满足 $b_k M_(k+1)^(-) - k M_k^(-) = 1$，且对 $[0, 1]$ 值函数 $h$ 有逐点界 $abs(g_h(k)) <= M_k^(-) M_k^(+)/(M_k^(-) + M_k^(+))$，并在示性函数上取到；Brown–Xia 单调性 $M_(k+1)^(-) >= M_k^(-)$、$M_(k+1)^(+) <= M_k^(+)$ 等价于 $F_k/F_(k-1) >= b_k/k >= Q_(k+1)/Q_k$。

总变差距离对乘积、独立和与混合具有次可加性与凸性，去相关望远镜不等式把联合分布与其边际乘积的差距控制为前缀去相关项之和。应用到至多命中一次的独立计数向量，得到 Barbour 多元 Le Cam 不等式：和与坐标独立的 Poisson 乘积的总变差距离不超过 $2 sum_j p_(j, "tot")^2$；Barbour–Holst–Janson 单调耦合界给出有限个示性变量之和的 Poisson 逼近界。

多元情形中，均值 $m$、半正定协方差 $S$ 的高斯向量 $X$ 满足 $bb(E)((X - m) f(X)) = S bb(E)(nabla f(X))$，退化情形亦然，二阶 Bonnet–Price 恒等式把二阶矩与 Hessian 联系起来。对称势 $V$ 的密度方法给出密度 $Z_V^(-1) exp(-V)$ 与算子 $f' - V' f$，下 Mills 比满足 $m' = 1 + V' m$，半直线示性解的 Kolmogorov 包络为 $F_V(z)(1 - F_V(z))/p_V(z)$。
