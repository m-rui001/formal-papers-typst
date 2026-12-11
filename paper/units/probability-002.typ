== 反集中不等式与 Arak 逼近

设 $(Omega, P)$ 为概率空间，以下记 $bb(P)$ 为概率。对 $bb(R)^d$ 上的有限测度 $F$，写 $Q(F, tau)$ 为半径 $tau/2$ 的闭球所获质量的上确界。覆盖论证给出 $Q(F, mu) <= (1 + floor(mu / lambda)) Q(F, lambda)$，在 $bb(R)^d$ 中则为 $Q(F, mu) <= (1 + floor(sqrt(d) mu / lambda))^d Q(F, lambda)$。Fourier 一侧的基本工具是 Esseen 不等式
$ Q(F, tau) <= (4 op("max")(1, sqrt(d)))^d tau^d integral_(norm(t) <= 1/tau) norm(hat(F)(t)) dif t $，
当特征函数的实部处处非负时还有反向界；一维小球形式为 $ bb(P)(abs(Z - x) <= delta) <= 8 delta integral_(-delta^(-1))^(delta^(-1)) norm(hat(F)(t)) dif t $。

#definition[浓度函数][
实值随机变量 $X$ 在尺度 $r >= 0$ 处的 Lévy 浓度函数定义为
$ Q(X, r) = op("sup")_(x in bb(R)) bb(P)(abs(X - x) <= r) $。
向量情形把绝对值换成欧氏范数。区间形式 $Q_L(X) = op("sup")_a bb(P)(X in [a, a + L])$ 恒等于 $Q(X, L/2)$。浓度函数在与独立随机变量作卷积时不增，因而对独立和取子集不会使其增大。
]

#theorem[Kolmogorov–Rogozin–Kesten–Petrov 不等式][
设 $(X_j)_(j in s)$ 为相互独立的实值随机变量，$L > 0$，$0 < l_j <= L$。则
$ Q_L(sum_(j in s) X_j) sqrt(sum_(j in s) l_j^2 (1 - Q_(l_j)(X_j))) <= C sum_(j in s) l_j $，
其中 $C$ 为绝对常数；令所有 $l_j = L$ 即得单尺度形式。若每个 $X_j$ 的点浓度满足 $Q(X_j, 0) <= p < 1$ 且 $s$ 有 $m$ 个元素，则和的点浓度不超过 $C p / sqrt(m)$；若每个 $X_j$ 都无原子，则其和也无原子。
]

#proof[
对每个 $X_j$ 使用 Esseen 型的 Fourier 界，再由卷积的 $L^2$ 估计与 Cauchy–Schwarz 不等式合并各项的贡献。
]

Poisson–二项分布是独立事件计数的典型模型，其点质量可用 Fourier 方法精确估计。

#theorem[Poisson–二项分布的反集中][
设成功概率为 $(p_i)_(i in iota)$，方差 $v = sum_i p_i (1 - p_i)$，$sigma = sqrt(v)$。若 $sigma > 0$，则每个点质量满足 $ bb(P)({k}) <= (sqrt(pi) / (2 sqrt(2))) sigma^(-1) $；进一步，对任意 $epsilon.alt > 0$ 存在与参数无关的阈值 $sigma_0 > 0$，使 $sigma >= sigma_0$ 时有 $sigma bb(P)({k}) <= 1 + epsilon.alt$。同一结论适用于相互独立事件的发生次数。
]

#proof[
由整数 Fourier 特征的正交性作反演，精确计算 Bernoulli 因子 $(1 - p) + p e^(2 pi i theta)$ 的模并在半周期上积分。
]

这类分布还是对数凹的：$bb(P)({k}) bb(P)({k+2}) <= bb(P)({k+1})^2$。若所有 $p_j in (0, 1)$，均值 $D = sum_j p_j$ 是整数且 $1 <= D < abs(iota)$，则 $D$ 是全局众数，并有 $bb(P)({D}) >= (3/4) / (4 sigma + 1)$。对 $v > 0$ 还有一阶差分界 $abs(bb(P)({D+1}) - bb(P)({D-1})) / 2 <= 1 / (pi v)$ 与曲率缺陷界 $bb(P)({D})^2 - bb(P)({D-1}) bb(P)({D+1}) <= 6 / v^2$。

#theorem[Rademacher 和的小球不等式][
设 $epsilon_i$ 独立且均匀地取 $plus.minus 1$。若 $q$ 为奇素数，$1 <= abs(I) <= q$，且 $v_i in bb(F)_q^times$，则对任意 $x in bb(F)_q$ 有
$ bb(P)(sum_(i in I) epsilon_i v_i = x) <= 6 / sqrt(abs(I)) $。
在 $bb(C)$ 上，若对所有 $j in S$ 有 $norm(c_j) >= R > 0$，则对任意 $zeta$ 有
$ bb(P)(norm(sum_(j in S) epsilon_j c_j - zeta) <= R) <= (2 sqrt(2)) / sqrt(abs(S) + 1) $。
实系数情形可由 Sperner 计数得到直径小于 $2r$ 的集合上的界；若随机平移 $Z$ 只依赖于 $S$ 之外的坐标，则上述小球界对 $norm(sum_(j in S) epsilon_j c_j - Z) <= R$ 仍然成立。
]

#proof[
有限域情形用离散 Fourier 变换与 Littlewood–Offord 型的区间计数；复情形把单位球分解为若干小圆盘并对每个圆盘应用实情形的计数。
]

转到欧氏空间。对 $v in bb(R)^n$，记 $norm(w)_(bb(Z)^n)$ 为 $w$ 到整数格 $bb(Z)^n$ 的欧氏距离。Rudelson–Vershynin 的最小公分母为
$ D_(alpha, gamma)(v) = op("inf") { t > 0 : norm(t v)_(bb(Z)^n) < op("min")(gamma norm(t v)_2, sqrt(alpha n)) } $；
Dirichlet 鸽巢原理保证定义集非空，且对非零 $v$ 有 $D_(alpha, gamma)(v) >= 1 / (2 norm(v)_infinity)$。与之配套的是独立变量的多尺度小球张量化：若 $bb(P)(abs(X_i) <= epsilon) <= K epsilon$ 对所有 $epsilon >= epsilon_0$ 成立，则 $bb(P)(sum_i X_i^2 <= epsilon^2 n)$ 随 $n$ 指数衰减。对数凹测度满足 Bobkov–Chistyakov 界 $ mu([x, x + t]) <= t / sqrt(op("Var")(mu) + t^2 / 12) $，且独立和对数凹边际仍是对数凹的。

#theorem[逆 Littlewood–Offord 定理][
设 $X$ 为 $bb(R)^n$ 中各分量独立同分布的次高斯随机向量。若对某个 $v$ 小球概率 $bb(P)(norm(sum_j a_j X_j - v) <= sqrt(n))$ 很小，则存在维数只依赖于次高斯参数与小球指数的子空间 $V$，使绝大多数 $a_j$ 落在 $V$ 的常数邻域内。若对称化律非退化，即在环带 $C_1 < abs(x) < C_2$ 上有正质量，则存在秩有界的真对称广义等差数列 $P$，使至少 $n - n^epsilon.alt$ 个 $a_j$ 落在 $P$ 的像的 $tau$-邻域内。
]

#proof[
先由特征函数的指数倾斜估计与环面距离的二次次可加性控制小球概率，再用水平集抽取与 Fejér 填充把集合的体积增长转化为广义等差数列的逼近。
]

最后叙述 Arak 逼近。对称广义等差数列（GAP）由秩 $r$、生成元 $g_1, dots, g_r$ 与正实数维数 $L_1, dots, L_r$ 给出，其像为 $lr(\{ sum_j nu_j g_j : abs(nu_j) <= floor(L_j) \})$；$t$-膨胀把 $L_j$ 换成 $t L_j$，尺寸增长不超过 $ceil(2t)^r$ 倍。凸 GAP 类 $cal(K)_(r,m)$ 由 $bb(Z)^r$ 中对称闭凸体的像构成，Arak 尾部泛函为 $beta_(r,m)(W, tau) = op("inf")_(K in cal(K)_(r,m)) W(bb(R) without [K]_tau)$；对 GAP 投影作同样构造得到 $gamma_(r,s)$。

#theorem[Arak 不等式与结构定理][
设 $Pi(alpha, W) = e(alpha W)$ 为 $bb(R)$ 上强度 $alpha$、跳跃分布 $W$ 的复合 Poisson 分布。则 $exp(-alpha) <= Q(Pi(alpha, W), tau) <= 1$，且 $abs(op("log") Q(Pi(alpha, W), tau)) <= alpha$。Arak 不等式表明 $Q(Pi(alpha, W), tau)$ 随 $alpha beta_(r,m)(W, tau)$ 指数衰减，指数中的亏损项只依赖于 $r$ 与 $m$。此外，若 $L = abs(op("log") Q(Pi(alpha, W), delta)) + 1$，则存在秩与尺寸由 $L$ 显式控制的单位立方体型 GAP，其 $delta$-邻域承载 $W$ 的绝大部分质量。对独立同分布实随机变量的加权和 $F_a$，记 $p(delta)$ 为对称化律的尾部概率，则有约化 $Q(F_a, tau) <= C_d Q(H^(p(tau / kappa)), kappa)$，其中 $H^b$ 为相应的伴随对称复合 Poisson 分布。
]

#proof[
先用对称化把加权和的浓度函数约化到伴随复合 Poisson 分布，再用 Esseen–Jensen–Fubini 估计与 Fejér 填充把 Fourier 水平集转化为 GAP 的体积增长，最后以 John 型包含定理和真秩约化控制 GAP 的形状。
]

John 型定理保证：给定 $bb(R)^r$ 中有界对称凸体 $V$ 与格 $Lambda$，存在对称 GAP $P$ 及 $t > 0$ 使 $P subset V inter Lambda subset P^t$；而在无挠交换群中，每个对称 GAP 都含于秩不增的 $s$-真对称 GAP 中。由此得到 $gamma_(r,s)(W, tau) <= beta_(r,m)(W, tau)$，其中 $m$ 由 $s$ 与 $r$ 显式给出。
