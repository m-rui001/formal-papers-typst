== 振荡积分的渐近与 Fox–Wright 特殊函数

#definition[振荡积分与非驻相算子][设 $E$ 为 $k$ 维实内积空间，$U subset E$ 为开集，$Phi : U -> bb(R)$ 为实相位函数，$a : E -> V$ 为取值于复向量空间 $V$ 的光滑紧支函数。振荡积分定义为
$ I_Phi(a) = integral_E e^(i Phi(y)) a(y) dif y. $
在 $nabla Phi != 0$ 的区域上令 $X_Phi = nabla Phi / norm(nabla Phi)^2$，并定义非驻相算子 $T_Phi u = op("div")(u X_Phi)$；反复分部积分就是把振幅换成 $T_Phi^m u$。]

若 $W subset U$ 上 $nabla Phi != 0$ 且 $norm(D^j Phi) <= B$（$1 <= j <= m+n+1$），则 $X_Phi$ 的 $i$ 阶导数由 $norm(nabla Phi)^(-1-i)$ 乘以只依赖 $i$ 与 $B$ 的常数控制，从而 $T_Phi^m u$ 的 $n$ 阶导数由 $rho^(-(m+n+1))$ 与 $u$ 的至多 $n$ 阶导数控制，其中 $rho(y) <= norm(nabla Phi(y))$。这些界只需有限阶正则性；配合 $k < 2M$ 时向量场 $X_Phi$ 的 $M$ 次外幂的积分估计，即可把逐点界积分成一致界。

#theorem[驻相上界与部分秩衰减][设 $phi in C^(k+2)(U)$，$p in U$，且 Hessian $D(nabla phi)(p)$ 的秩至少为 $k >= 1$。则存在 $k$ 维子空间 $W$、常数 $c_0 > 0$ 以及只依赖高阶导数界、$c_0$、邻域半径与振幅界的常数 $C$，使得对所有 $x = (x', x_N) in E times bb(R)$ 与支集在 $p$ 的固定邻域内的光滑振幅 $a$，
$ norm(integral_E e^(i (chevron.l x', y chevron.r + x_N phi(y))) a(y) dif y) <= C (1 + norm(x))^(-k/2). $
特别地，当 $D(nabla phi)(p)$ 非退化时取 $W = E$。]

#proof[在尺度 $delta = norm(x)^(-1/2)$ 处用光滑球截断把积分分为 $p$ 的邻域与其余部分。邻域内沿 $W$ 作二次型逼近并利用压缩 Hessian 的下界，其余部分用 $T_Phi$ 的迭代分部积分；线性倾斜下的梯度下界由三阶导数界在 $p$ 的邻域内保持。零相位 $phi = 0$ 不给出任何衰减，说明 Hessian 的非退化性不可省去，而 $phi(y) = norm(y)^2/2$ 上的非负紧支振幅说明界不空。]

Stein–Tomas 插值核所需的解析构件是竖直线上的 Gamma 界 $ norm(Gamma(1 + i s))^(-1) <= exp(pi abs(s) / 2) $ 与右半平面上的 Laplace–Gamma 恒等式 $ integral_0^infinity e^(-w u) u^(i s) dif u = Gamma(1 + i s) w^(-(1+i s)) $（$op("Re") w > 0$）。对可积核 $K$，卷积算子在 $L^2$ 上有界且 $norm(K *) <= integral norm(K)$；由 Plancherel 定理，更精确的界是 $norm(K *) <= sup_xi abs(hat(K)(xi))$，而 $L^1 -> L^infinity$ 的界由核的一致逐点界给出。

#theorem[Sokhotski–Plemelj 估计][设 $a : bb(R) -> bb(C)$ 满足 $norm(a(lambda + t) - a(lambda)) <= omega(abs(t))$，其中 $omega(t)/t$ 在 $(0, rho)$ 上可积。则对称 Cauchy 主值存在，且
$ norm(op("p.v.") integral_(lambda - rho)^(lambda + rho) a(tau)/(tau - lambda) dif tau) <= 2 integral_0^rho omega(t)/t dif t. $
对 $epsilon > 0$ 与 $s = 1$ 或 $s = -1$，正则化积分 $integral_(lambda - rho)^(lambda + rho) a(tau)/(tau - lambda - s epsilon i) dif tau$ 一致地由 $2 pi integral_0^rho omega(t)/t dif t$ 控制，并当 $epsilon -> 0^+$ 时收敛到该主值与 $s i pi a(lambda)$ 之和；对称实核 $a(tau)(tau - lambda)/((tau - lambda)^2 + epsilon^2)$ 的积分则收敛到主值本身。]

#proof[把 $a(tau)$ 写成 $a(lambda) + (a(tau) - a(lambda))$；常值部分的主值与正则化积分可以显式算出，差商 $(a(tau) - a(lambda))/(tau - lambda)$ 的可积性由 Dini 条件给出，误差界随即由三角不等式得到。Hölder 连续函数满足所需的模条件，从而得到纯 $O(epsilon^b)$ 的误差界；Heaviside 阶跃函数在原点既无对称主值，也不满足 Dini 条件。]

对支集在 $[-rho, rho]$ 内的 $C^1$ 振幅 $b$，振荡主值 $op("p.v.") integral b(u) e^(i lambda u)/u dif u$ 存在，且被 $2(pi + 5)$ 一致地控制，与 $lambda$ 和 $rho$ 无关。

#definition[Wright 函数与单通道 Fox 函数][对 $lambda > -1$ 与 $mu in bb(C)$，定义
$ W_(lambda, mu)(z) = sum_(n=0)^infinity z^n / (n! Gamma(lambda n + mu)), quad M_beta(z) = W_(-beta, 1-beta)(-z) quad (beta < 1). $
对实参数 $a_1, b_1$ 与 $0 < A_1 < B_1$，单通道 Fox 函数定义为 Mellin–Barnes 积分
$ H_(1,1)^(1,0)(x mid (a_1, A_1); (b_1, B_1)) = 1/(2 pi i) integral_(c - i infinity)^(c + i infinity) Gamma(b_1 + B_1 s)/Gamma(a_1 + A_1 s) x^(-s) dif s, quad c > -b_1/B_1. $]

当 $lambda > -1$ 时 $W_(lambda, mu)$ 是整函数，满足 $frac(upright("d"), upright("d") z) W_(lambda, mu)(z) = W_(lambda, lambda + mu)(z)$ 与三项递推 $lambda z W_(lambda, lambda + mu)(z) + (mu - 1) W_(lambda, mu)(z) = W_(lambda, mu - 1)(z)$；$M_(1/2)(z) = pi^(-1/2) e^(-z^2/4)$，$M_(1/3)(x) = 3^(2/3) op("Ai")(3^(-1/3) x)$，而 $lambda = -1$ 时级数可以发散。更一般的广义 Wright 超几何函数以 Gamma 乘积之比为系数；在平衡条件 $Delta = sum_j beta_j - sum_i alpha_i > -1$（$alpha_i >= 0$）下它是整函数，当 $Delta = -1$ 时收敛圆盘半径为 $rho = product_i alpha_i^(-alpha_i) product_j beta_j^(beta_j)$，在圆周上还需参数超出量满足 $op("Re") mu > 1/2$，而 $Delta < -1$ 时级数在每个 $z != 0$ 处发散。

#theorem[扇形解析性与留数级数][设 $0 < A_1 < B_1$。则 $H_(1,1)^(1,0)$ 在扇形 $abs(op("arg") z) < pi (B_1 - A_1)/2$ 内解析，在 $(0, infinity)$ 上实解析，其值与 $c$ 的选取无关；Mellin 变换在 $op("Re") z > -b_1/B_1$ 上收敛并等于 $Gamma(b_1 + B_1 z)/Gamma(a_1 + A_1 z)$。对 $x > 0$ 还有
$ H_(1,1)^(1,0)(x mid (a_1, A_1); (b_1, B_1)) = B_1^(-1) x^(b_1/B_1) W_(-A_1/B_1, a_1 - A_1 b_1/B_1)(-x^(1/B_1)). $]

#proof[Gamma 比在竖直线上按 $exp(-pi abs(t)(B_1 - A_1)/2)$ 衰减，故积分收敛并可在竖直带内移动围道；把围道推向左侧，对 $Gamma(b_1 + B_1 s)$ 的单极点取留数即得 Wright 级数。]

#corollary[闭式与 Meijer 函数约化][取 $B_1 = 1$，$b_1 = 0$，$a_1 = 1 - beta$，得 $H_(1,1)^(1,0)(x mid (1 - beta, beta); (0, 1)) = M_beta(x)$，特别地 $H_(1,1)^(1,0)(x mid (1/2, 1/2); (0, 1)) = pi^(-1/2) e^(-x^2/4)$。步长全为 1 的 Fox 函数就是 Meijer 函数，且
$ G_(1,1)^(1,1)(z mid 1 - A; 0) = Gamma(A)(1 + z)^(-A), quad G_(0,2)^(2,0)(z mid -; b_1, b_2) = 2 z^((b_1 + b_2)/2) K_(b_1 - b_2)(2 sqrt(z)). $]

Prudnikov 的 Mellin 卷积恒等式进一步把 $G_(1,3)^(3,1)$ 与 $G_(2,4)^(3,2)$ 写成 $G_(0,2)^(2,0)$ 与幂核 $(1 + gamma)^(-A)$ 的积分，由此得到严格正性、单调递减性、小变量极限以及形如 $Gamma(nu) Gamma(A - 1)/alpha$ 的全局上界。

在负斜率一侧，$q_alpha(x) = x^(-1/alpha) g_alpha(x^(-1/alpha))$（$0 < alpha < 1$）与幂拉伸 Beta 核 $b_(alpha, mu)(t) = (alpha Gamma(mu))^(-1)(1 - t^(1/alpha))^(mu - 1)$（$0 < t < 1$）的 Mellin 变换分别为 $Gamma(z)/Gamma(alpha z)$ 与 $Gamma(alpha z)/Gamma(alpha z + mu)$；二者的 Mellin 卷积在 $(0, infinity)$ 上连续且严格正，取 $mu = 1 - alpha$ 时积分为 1。其单侧 Laplace 变换给出 Mittag-Leffler 函数，Schneider 定理断言：当 $0 < alpha <= 1$ 且 $alpha <= beta$ 时，$E_(alpha, beta)(-s)$ 作为 $s > 0$ 的函数完全单调。该条件是精确的，因为 $E_(2,1)(-pi^2) = cos pi = -1 < 0$。
