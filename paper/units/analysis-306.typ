== 环面热核、格林函数与若干偏微分方程模型

设 $bb(T)^n = bb(R)^n / bb(Z)^n$ 为单位平坦环面。欧氏热核 $H_t$ 关于格点 $bb(Z)^n$ 周期化，得到环面热核
$ p_t(z) = sum_(m in bb(Z)^n) H_t(tilde(z) + m) , $
其中 $tilde(z) in [0,1)^n$ 是 $z$ 的代表元；其空间梯度 $nabla p_t$ 由逐项求导得到。

#definition[均值零格林核][
$ G_n(z) = integral_0^infinity (p_t(z) - 1) dif t , quad nabla G_n(z) = integral_0^infinity nabla p_t(z) dif t . $
]

被积函数在 $(0, infinity) times bb(T)^n$ 上联合可积，故 $G_n$ 与 $nabla G_n$ 均属于 $L^1(bb(T)^n)$，分别满足 $G_n(-z) = G_n(z)$ 与 $nabla G_n(-z) = - nabla G_n(z)$，并在远离原点的集合上一致有界。

#theorem[环面上的表示公式][
设 $u in C^infinity(bb(T)^n)$，$F = - Delta u$。则对每个 $z in bb(T)^n$，
$ u(z) - integral_(bb(T)^n) u = integral_(bb(T)^n) G_n(z - y) F(y) dif y , quad nabla u(z) = integral_(bb(T)^n) F(y) nabla G_n(z - y) dif y . $
]

#proof[
热半群作用于 $u$ 时满足 $frac(d, dif t) integral p_t(z - y) u(y) dif y = - integral p_t(z - y) F(y) dif y$。对 $t in (0, infinity)$ 积分，左端给出 $u(z) - integral u$，右端给出与 $G_n$ 的卷积；梯度公式同理由 $nabla p_t$ 的相应恒等式得到。
]

Poisson 求和给出 $p_t$ 的 Fourier 展开
$ p_t(z) = sum_(k in bb(Z)^n) e^(-4 pi^2 t norm(k)^2) e^(2 pi i lr(chevron.l k, z chevron.r)) , $
该级数在 $C(bb(T)^n)$ 中一致收敛。当 $t -> infinity$ 时 $p_t$ 一致指数趋于 $1$，且始终有 $integral abs(p_t - 1) <= 2$。一维情形下，$p_t$ 具有实余弦展开与 Jacobi 三重乘积分解，并在 $[0, 1/2]$ 上严格递减；经 $2 pi$ 周期重标度后，相应的 Gauss 格点和在 $[0, pi]$ 上严格递减，而在整个周期 $(0, 2 pi)$ 上不再单调。

一维粘性 Burgers 方程 $partial_t u - nu partial_(x x) u + u partial_x u = 0$（$nu > 0$）经 Cole–Hopf 变换 $u = - 2 nu partial_x phi / phi$ 化为热方程 $partial_t phi = nu partial_(x x) phi$：其残差可逐点分解为 $phi$ 的热方程残差及其空间导数。Dirichlet 正弦基 $phi_k(x) = sqrt(2) sin((k + 1) pi x)$ 在 $L^2([0,1])$ 与 $H^1([0,1])$ 中正交，对流三元组积分的非零值由指标的选择定则给出。

#theorem[Wood 的精确解][
对任意 $alpha > 1$、$nu > 0$ 及时间区间 $I subset [0, infinity)$，
$ u_(alpha, nu)(x, t) = frac(2 nu pi e^(-nu pi^2 t) sin(pi x), alpha + e^(-nu pi^2 t) cos(pi x)) $
是 $[0,1] times I$ 上带齐次 Dirichlet 边界条件的经典解。
]

#proof[
势函数 $phi_(alpha, nu)(x, t) = alpha + e^(-nu pi^2 t) cos(pi x)$ 处处严格为正且满足热方程，代入 Cole–Hopf 定理即得；边界条件由 $sin(pi x)$ 在两端为零得到。
]

正则性在边界条件混合处会发生失效。

#theorem[平面 Zaremba 奇性][
在开上半单位圆盘 $Omega_+ = lr(\{ x in bb(R)^2 | norm(x) < 1 and x_2 > 0 \})$ 上，$u_(1/2)(x) = sqrt((norm(x) + x_1)/2)$ 光滑且调和，在平边界的左半段为零、在右半段法向导数为零；它给出非零的弱调和元 $u in W^(1,2)(Omega_+)$，而该元不存在 $W^(2,2)(Omega_+)$ 提升。
]

#proof[
由 $norm(nabla u_(1/2))^2 = frac(1, 4) norm(x)^(-1)$ 与 $norm(D^2 u_(1/2))^2 = frac(1, 16) norm(x)^(-3)$，结合径向可积性判据 $norm(x)^s in L^1(Omega_+)$ 当且仅当 $s > -2$，可知二阶导数的平方不可积。
]

变分一侧的结果与此互补。星形区域上的径向压缩把 $u in W^(1,2)_0(Omega)$ 映为 $x |-> tilde(u)(x_0 + s^(-1)(x - x_0))$，据此得到带 Gauss 权的 Rellich 不等式，无需 $H^2$ 正则性；对任意有界开集 $Omega subset bb(R)^2$ 与其闭包邻域上的 $C^3$ 浸入，存在常数 $C_S > 0$，使 $(W^(1,2)_0(Omega))^2$ 中向量场的协变导数的 $L^2$ 范数被其普通导数控制。光滑二进单位分解 $psi_(j, a)$ 从属于扩张网格立方体，相应的局部化算子 $V_psi f = - (G_d star (psi dot Delta f))$ 在 $psi$ 的支集之外调和并在无穷远衰减，有限分解 $sum_a V_(psi_(j,a)) f = f$ 成立；其多极系数在 $2 d R < norm(t - c)$ 时给出无条件收敛的远场 Taylor 展开，并按阶数的阶乘衰减。

可积系统由矩阵零曲率方程 $M_t + [M, N] = N_x$ 刻画。若可逆基本矩阵满足 $Phi_x = M Phi$ 与 $Phi_t = N Phi$，则混合偏导的 Schwarz 兼容性给出零曲率；将 $N$ 平移 $c(t) dot 1$ 不改变这一条件。取 $M = mat(delim: "(", 0, 1; q, r)$ 与迹为零的 $N$，零曲率等价于演化方程
$ q_t = - frac(1, 2) B_(x x x) + frac(r^2, 2) B_x + 2 q B_x + q_x B . $

#theorem[Zakharov–Shabat 零曲率表示][
设 $u$ 对空间变量二阶连续可微。聚焦三次非线性 Schrödinger 方程 $i partial_t u + partial_(x x) u + 2 abs(u)^2 u = 0$ 成立，当且仅当 Lax 对
$ cal(L) = mat(delim: "(", - i lambda, i u; i overline(u), i lambda) , quad cal(V) = mat(delim: "(", - 2 i lambda^2 + i abs(u)^2, 2 i lambda u - u_x; 2 i lambda overline(u) + overline(u)_x, 2 i lambda^2 - i abs(u)^2) $
满足 $cal(L)_t - cal(V)_x + [cal(L), cal(V)] = 0$。
]

#proof[
曲率矩阵的对角元恒为零，非对角元与 $lambda$ 无关，其 $(1,2)$ 元恰为 $i partial_t u + partial_(x x) u + 2 abs(u)^2 u$。
]

同一谱参数下的两个 Lax 特征函数经配对 $lr(chevron.l a, b chevron.r)_+ = a_0 b_0 + overline(a_1 b_1)$ 给出平方特征函数的对称性；周期问题的单值矩阵之迹沿时间守恒。背景平移后的方程与线性化方程通过相位规范 $u |-> e^(i omega t) u$ 互相转化。

流体方程方面，三维稳态不可压 Euler 流的 Bernoulli 函数 $B = p + frac(1, 2) norm(u)^2$ 满足 $nabla B = u times op("curl") u$；若 $B(x) = Phi(p(x))$ 且 $Phi'(p(x)) != 0$，则流线与涡线均与等压面相切。紧支光滑解满足维里恒等式
$ integral_(bb(R)^3) (norm(u)^2 + 3 p) dif x = 0 . $
对无外力的定常 Navier–Stokes 方程，零场与线性 Couette 剪切流 $(x_2, 0, 0)$ 都是弱解；Couette 流不属于 $dot(H)^1(bb(R)^3)$，说明 Liouville 猜想中有限齐次能量的假设不可省略。对 $C^2$ 向量场有 $op("curl") op("curl") u = nabla op("div") u - Delta u$。

#theorem[Turing 失稳的判别][
设 $M$ 为反应项的 Jacobi 矩阵，$d > 0$ 为两个物种扩散系数之比。线性化反应扩散系统存在指数增长的余弦模解，当且仅当 $op("tr") M < 0$、$op("det") M > 0$、$d M_(11) + M_(22) > 0$ 且 $4 d op("det") M < (d M_(11) + M_(22))^2$。
]

#proof[
代入 $e^(mu t) cos lr(chevron.l xi, x chevron.r) w$ 得色散方程 $mu^2 - alpha(kappa) mu + beta(kappa) = 0$，其中 $alpha(kappa) = op("tr") M - kappa (1 + d)$，$beta(kappa) = d kappa^2 - (d M_(11) + M_(22)) kappa + op("det") M$。在 Hurwitz 稳定的假设下，$mu$ 有正实部当且仅当某个 $kappa >= 0$ 使 $beta(kappa) < 0$，这等价于所述的二次式条件。
]

失稳带由临界波数 $k_1 < k_2$ 界定，$d = 1$ 时永不出现 Turing 失稳；平面反应的平衡点在 $op("tr") M > 0$ 且 $op("det") M > 0$ 时不稳定。
