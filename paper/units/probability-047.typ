== 仿射扩散的预解式、朗之万–福克–普朗克方程与混沌传播

设 $a, c in bb(R)$，$sigma > 0$，$lambda > 0$。一维仿射系数扩散在 $(0, infinity)$ 上的生成元为
$ cal(L)^0 psi(u) = frac(1, 2) sigma^2 u^2 psi''(u) + (a u + c) psi'(u) $，
相应的预解方程是 $cal(L)^0 psi - lambda psi = 0$。它的特征二次式
$ Q(rho) = frac(1, 2) sigma^2 rho^2 + (a - frac(1, 2) sigma^2) rho - lambda $
有一正一负两个实根 $rho_+$、$rho_-$。基本解由 Kummer 型积分构造：$(0,1)$ 上的 Beta 型积分
$ integral_0^1 s^(p-1) (1-s)^q exp(epsilon x s) dif s $
与 $(0, infinity)$ 上的 Gamma 型积分
$ integral_0^infinity (1+t)^(p-1) t^q exp(-x(1+t)) dif t $
分别在 $p > 0$、$q > -1$ 与 $p > 0$、$q > -1$、$x > 0$ 时可积，并满足 Kummer 微分恒等式；倒数变换 $psi(u) = u^(-p) w(kappa / u)$ 把标准 Kummer 方程化为上述预解方程。记 $kappa = 2 abs(c) / sigma^2$，按 $c$ 的符号取上述积分之一并乘以适当的幂，得到一对基本解 $psi_"up"$ 与 $psi_"down"$。

记 $cal(W)$ 为其 Wronskian。速度权与对称 Green 核为
$ m(v) = frac(2, sigma^2 v^2 abs(cal(W)(v))) $ 与
$ G_lambda(u, v) = m(v) psi_"up"(min(u, v)) psi_"down"(max(u, v)) $，
预解算子定义为 $ K_lambda[f](u) = integral_0^infinity G_lambda(u, v) f(v) dif v $。

#theorem[基本解组][
$psi_"up"$ 与 $psi_"down"$ 是预解方程的 $C^2$ 严格正解，分别严格递增与严格递减。Wronskian 处处为负，并满足 Liouville 公式
$ cal(W)(v) = C_cal(W) v^(-2a/sigma^2) exp(2c/(sigma^2 v)) $，$C_cal(W) < 0$。
方程的每个 $C^2$ 解都是二者的线性组合。若 $c > 0$，则在 $(0,1)$ 上有界的解必与 $psi_"up"$ 成比例。在无穷远处 $psi_"down"(v) / v^(rho_-)$ 趋于正常数且 $psi_"down"(v) -> 0$；在原点附近，$c < 0$ 时 $psi_"up"(u)$ 渐近于 $C u^beta exp(-kappa/u)$ 而 $psi_"down"(0+)$ 是有限正数，$c >= 0$ 时 $psi_"down"(u) -> infinity$。
]
#proof[
$c = 0$ 时方程是 Euler–Cauchy 方程，结论直接可见。$c != 0$ 时，对 Kummer 积分求导并代入方程即得解的恒等式，Wronskian 的形状由 Liouville 公式给出，单调性则来自被积函数的正性；线性张成是二阶线性方程的通解理论。
]

#theorem[预解算子的正则性与反演][
$G_lambda$ 在 $(0, infinity)^2$ 上严格为正；对有界可测函数 $f$，$v$ 的函数 $G_lambda(u, v) f(v)$ 在 $(0, infinity)$ 上可积，并且 $abs(K_lambda[f](u)) <= M/lambda$，其中 $M$ 是 $abs(f)$ 的上界。若 $f$ 有界连续，则 $K_lambda[f]$ 属于 $C^2(0, infinity)$ 且
$ (cal(L)^0 - lambda) K_lambda[f](u) = -f(u) $；
在 $f$ 的孤立间断点 $b$ 处，$K_lambda[f]''$ 的左右极限之差由 $f(b^+) - f(b^-)$ 显式给出。常值输入有闭式：$c >= 0$ 时 $K_lambda[1] = 1/lambda$，$c < 0$ 时
$ K_lambda[1](u) = frac(1, lambda)(1 - psi_"down"(u)/psi_"down"(0+)) $，
且此时 $K_lambda[f](u) -> 0$（$u -> 0^+$）。
]
#proof[
在 $v = u$ 处把积分分成两段并对 $u$ 求导，可得 $K_lambda[f]$ 的一阶与二阶导数公式。代入 $cal(L)^0$ 后两端由基本解所满足的方程相消，只剩下 Green 核在 $v = u$ 处导数跳跃所产生的 $-f(u)$；闭式则由 $K_lambda[1]$ 所满足的方程连同边界渐近行为确定。
]

#theorem[预解式的概率表示][
设 $W$ 为布朗运动，$Y$ 是随机微分方程 $dif Y_t = (a Y_t + c) dif t + sigma Y_t dif W_t$、$Y_0 = u > 0$ 的解，其中 $ E_t = exp((a - sigma^2/2) t + sigma W_t) $，$ Y_t = E_t (u + c integral_0^t E_s^(-1) dif s) $。
记 $tau$ 为 $Y$ 首次到达 $(-infinity, 0]$ 的时刻。则对 $(0, infinity)$ 上的有界 Borel 函数 $f$，
$ K_lambda[f](u) = bb(E)[integral_0^tau exp(-lambda t) f(Y_t) dif t] $。
特别地，当 $c < 0$ 时，$bb(P)(tau > T) = 1 - psi_"down"(u)/psi_"down"(0+)$，其中 $T$ 是独立的参数为 $lambda$ 的指数随机变量。
]
#proof[
对指数因子应用 Itô 公式即可验证 $Y$ 的方程。折现占有积分作为 $u$ 的函数满足同一预解方程，并在无穷远处有界，故与 $K_lambda[f]$ 重合；取 $f = 1$ 并对指数时刻作条件化即得存活概率的公式。
]

朗之万方程的福克–普朗克算子与后向算子分别为
$ cal(L)(p) = op("div")(p nabla Psi) + frac(v, 2) Delta p $ 与
$ cal(L)^*(f) = -lr(chevron.l nabla Psi, nabla f chevron.r) + frac(v, 2) Delta f $，
其中 $Psi in C^2(bb(R)^d)$，$v > 0$；二者对势函数与扩散系数的参数是线性的。

#theorem[福克–普朗克方程的刚性][
非归一化 Gibbs 密度 $exp(-2 Psi / v)$ 属于 $cal(L)$ 的核；$cal(L)$ 与 $cal(L)^*$ 互为形式伴随，并在共轭 $p = exp(-2 Psi / v) q$ 下化为加权散度形式 $frac(v, 2) op("div")(exp(-2 Psi / v) nabla q)$。若 $p in C^1(bb(R)^d)$ 非负且可积，$u in C^2(bb(R)^d)$ 的梯度至多线性增长，并且 $op("div")(p nabla u) = 0$，则在 $p$ 严格正的稠密集上 $nabla u = 0$；若 $p$ 处处严格正，则 $p$ 唯一确定 $Psi$（相差常数）。此外，若非负的时空连续函数 $p(x, t)$ 满足演化方程 $partial_t p = cal(L)(p)$ 且初值非零，则 $p$ 在 $(0, T] times bb(R)^d$ 上严格正。
]
#proof[
加权散度形式把 $op("div")(p nabla u) = 0$ 化为截断后取极限的能量恒等式，从而梯度恒为零；稳态的唯一性随即由势函数梯度的线性增长条件得到。抛物严格正性是强极值原理的结论。
]

设 $E$ 为有限维实内积空间。对有限测度 $P$、$v in E$ 与 $s in bb(R)$，指数–二次–线性倾斜由
$ Z_(v,s) = integral_E exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2) dif P(x) $，
$ dif P_(v,s) = Z_(v,s)^(-1) exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2) dif P $
定义。Ornstein–Uhlenbeck 平滑信道为 $U = sqrt(1 - sigma^2) X + sigma Z$，其中 $Z$ 为独立的标准高斯元；其平滑密度是
$ p_sigma(u) = integral_E (2 pi sigma^2)^(-d/2) exp(-norm(u - sqrt(1 - sigma^2) x)^2/(2 sigma^2)) dif P(x) $，
而给定 $U = u$ 时 $X$ 的正则条件分布是参数为 $v(u) = frac(sqrt(1 - sigma^2), sigma^2) u$、$s = frac(1 - sigma^2, sigma^2)$ 的倾斜测度 $P_(v(u), s)$。

#theorem[Tweedie 公式][
若 $s > 0$，则对每个 $k in bb(N)$，函数 $norm(x)^k exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2)$ 关于 $P$ 可积，因而 $P_(v,s)$ 是具有各阶有限矩的概率测度；设 $P$ 为概率测度，$0 < sigma <= 1$，则 $p_sigma$ 处处可微，且
$ nabla log p_sigma(u) = -frac(u, sigma^2) + frac(sqrt(1 - sigma^2), sigma^2) integral_E x dif P_(v(u), s)(x) $。
标准高斯测度在正向平滑下不变，此时 $nabla log p_sigma(u) = -u$。
]
#proof[
高斯核的梯度有全局界，故可在积分号下求导；核的指数分解把导数化为反向核下的期望。
]

最后考虑可交换随机元族，其联合分布在任意指标置换下不变；点–边联合可交换与排除某一指标的可交换性分别适用于带交互的数组与单点标记。有限总体上均匀抽样的碰撞概率有 $r^2/n$ 型的界，条件 Slutsky 引理则把边缘收敛提升为联合收敛。

#theorem[混沌传播][
设三角阵列 $(X^n_1, dots, X^n_(m_n))$ 取值于波兰 Borel 空间，且每个 $X^n$ 可交换，$m_n -> infinity$。若单个二元组 $(X^n_(j_1), X^n_(j_2))$ 依分布收敛到 $eta times.o eta$，其中 $eta$ 为确定性概率测度，则对每个固定的 $r$，前 $r$ 个分量的联合分布收敛到 $eta^(times.o r)$，并且经验测度 $frac(1, m_n) sum_(j < m_n) delta_(X^n_j)$ 依分布收敛到 $eta$；反之，经验测度依分布收敛到 $eta$ 也推出同样的有限维收敛。若单个非排除边缘的分布族相对紧，则经验测度的分布族也相对紧。
]
#proof[
由可交换性，任意固定个分量的联合分布由二元边缘决定；再用碰撞界把经验测度的积分与确定性前缀的积分比较，并以条件 Slutsky 引理提升为有限维收敛。
]
