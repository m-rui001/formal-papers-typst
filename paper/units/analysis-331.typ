== 交通流模型、时变波动方程、环面椭圆算子与双分量 Degasperis–Procesi 方程组

#definition[钟形严格凹通量][设 $rho_"max" > 0$。区间 $[0, rho_"max"]$ 上的实函数 $f$ 称为钟形严格凹通量，如果 $f$ 在该区间上 Lipschitz 且严格凹，并且 $f(0) = f(rho_"max") = 0$。]

严格凹性与两端为零迫使 $f$ 在内部为正且只有一个峰。

#theorem[临界密度与对称化对合][设 $f$ 为钟形严格凹通量。则 $f$ 在 $[0, rho_"max"]$ 上有唯一极大点 $sigma$，并在 $[0, sigma]$ 上严格递增、在 $[sigma, rho_"max"]$ 上严格递减；因而对每个 $gamma in [0, f(sigma)]$，方程 $f(rho) = gamma$ 在这两段上各有唯一解，记作 $f_L^(-1)(gamma)$ 与 $f_R^(-1)(gamma)$。令
$ tau(rho) = cases(f_R^(-1)(f(rho)) & "若" rho <= sigma, f_L^(-1)(f(rho)) & "若" rho > sigma), $
则 $tau$ 是 $[0, rho_"max"]$ 上唯一满足 $f(tau(rho)) = f(rho)$ 的对合。]

入口道路的需求容量与出口道路的供给容量分别由 $D(rho) = cases(f(rho) & "若" rho <= sigma, f(sigma) & "否则")$ 与 $S(rho) = cases(f(sigma) & "若" rho <= sigma, f(rho) & "否则")$ 给出；给定初始密度与流量，入口处的波可容许边界状态按同一分支规则取为该密度本身或 $f_R^(-1)(gamma)$。

#example[Greenshields 通量][$f(rho) = u_"max" rho (1 - rho / rho_"max")$ 是钟形严格凹通量，其临界密度为 $rho_"max" / 2$，对称化对合为 $rho arrow.r.bar rho_"max" - rho$。]

设波速 $a : [0, infinity) -> (0, infinity)$ 为 $C^1$ 函数。在 $t < 0$ 上令 $tilde(a)(t) = a(0) exp(a'(0) t / a(0))$，则 $tilde(a)$ 是全直线上的 $C^1$ 函数，且在 $[0, infinity)$ 上与 $a$ 的导数一致。对实值函数 $g$ 记角频率 Fourier 变换 $hat(g)(xi) = integral_(-infinity)^infinity e^(- i x xi) g(x) dif x$；它与标准归一化变换只差常数因子，实值性表现为 Hermite 对称性，而对光滑紧支函数，它及其各阶导数按任意幂次快速衰减。固定 $xi$，考虑非自治频率方程
$ partial_t^2 w + tilde(a)(t)^2 xi^2 w = 0, quad w(0) = hat(u_0)(xi), quad partial_t w(0) = hat(u_1)(xi). $
它在整条实轴上有唯一解 $w(t, xi)$，且 $(t, xi) arrow.r.bar w(t, xi)$ 联合连续；初始能量尺度 $(norm(hat(u_1)(xi))^2 + tilde(a)(0)^2 xi^2 norm(hat(u_0)(xi))^2)^(1/2)$ 控制 $norm(partial_t w)$ 与 $norm(partial_t^2 w)$ 在任意紧区间上的上界，于是 $abs(xi)^k w$、$abs(xi)^k partial_t w$ 与 $abs(xi)^k partial_t^2 w$ 被某个 $L^1 inter L^2$ 函数一致控制。

#theorem[时变波速的波动方程][设 $u_0, u_1$ 为光滑紧支实值函数，令
$ u(t, x) = 1 / (2 pi) integral_(-infinity)^infinity e^(i x xi) w(t, xi) dif xi. $
则 $u in C^2(bb(R)^2)$，满足 $partial_t^2 u - tilde(a)(t)^2 partial_x^2 u = 0$，且 $u(0, x) = u_0(x)$、$partial_t u(0, x) = u_1(x)$；对每个 $k$，$x arrow.r.bar partial_x^k u(t, x)$ 属于 $L^2(bb(R))$ 并关于 $t$ 连续。]

#proof[快速衰减控制使反演积分及其对 $t$ 的两阶导数可以逐项求导，频率方程逐点成立即给出波动方程；初值由 Fourier 反演得到，而 $L^2$ 结论来自 Parseval 恒等式与紧区间上的一致控制。]

在 $bb(R)^N$ 上记 $D_j = - i partial_(x_j)$、$D^alpha = product_j D_j^(alpha_j)$，并考虑 $2 pi bb(Z)^N$-周期函数，其基本区域为 $(-pi, pi)^N$。Fourier 特征 $e^(i sum_j n_j x_j)$ 是 $D^alpha$ 的特征函数，特征值为 $n^alpha$；分部积分把导数转移到 Fourier 系数上，而 $D_j$、$D^alpha$ 都保持周期性并在 $L^2$ 中形式自伴。设 $m > 0$，算子 $A(D) = sum_(abs(alpha) = m) a_alpha D^alpha$ 的符号为 $A(xi) = sum_(abs(alpha) = m) a_alpha xi^alpha$；若存在 $c, C > 0$ 使
$ c abs(xi)^m <= A(xi) <= C abs(xi)^m quad (xi in bb(R)^N), $
则称 $A$ 为齐次椭圆算子。在正维数时此类算子的阶必为偶数，$-Delta = sum_j D_j^2$ 与 $sum_j D_j^(2k)$ 是其基本例子。以 Fourier 系数 $hat(g)(n)$ 定义环面 Sobolev 空间 $H^s(bb(T)^N)$ 与算子幂的定义域，则对 $tau >= 0$，
$ g in D(hat(A)^tau) arrow.l.r.double sum_(n in bb(Z)^N) A(n)^(2 tau) abs(hat(g)(n))^2 < infinity arrow.l.r.double g in H^(tau m)(bb(T)^N). $

#theorem[椭圆预解式的紧性][若 $abs(alpha) / m + N / (2m) < tau$，则 $D^alpha (hat(A) + I)^(-tau) : L^2(bb(T)^N) -> C(bb(T)^N)$ 是紧算子，其范数不超过 $((2 pi)^(-N) sum_(n in bb(Z)^N) abs(n^alpha)^2 (A(n) + 1)^(-2 tau))^(1/2)$。相应地，若 $k + N / 2 < s$，则 $H^s$ 中的函数是 $C^k$ 的且可逐项求导；一维时在临界指数 $tau = N / (2m)$ 处权不再可和，故该条件不可减弱。]

最后考虑双分量 Degasperis–Procesi 方程组。设 $m = u - u_(x x)$，其动量形式为
$ partial_t m + 3 m u_x + m_x u + rho rho_x = 0, quad partial_t rho + u rho_x + 2 u_x rho = 0. $
借助 Helmholtz 预解式 $(1 - partial_x^2)^(-1)$，它等价于非局部双曲形式
$ partial_t u + u u_x = F(u) + E(rho), quad partial_t rho + u rho_x + 2 u_x rho = 0, $
其中 $F(u) = - (3/2) partial_x (1 - partial_x^2)^(-1)(u^2)$，$E(rho) = - (1/2) partial_x (1 - partial_x^2)^(-1)(rho^2)$。两种表述的解在任意时间集上互相等价，且都对时间集的缩小稳定；任何非零初始密度都迫使速度场随时间演化，故常值对 $(0, rho_0)$ 不是解。在 $H^k(bb(R))$（$k >= 1$）中逐点乘法构成 Banach 代数，并且 $norm(u)_(L^infinity) <= norm(u)_(H^k)$，例如 $norm(u v)_(H^2) <= 5 norm(u)_(H^2) norm(v)_(H^2)$。预解式有物理空间核 $G(x) = (1/2) exp(-abs(x))$，其负导数核为 $(1/2) op("sgn")(x) exp(-abs(x))$，因而 $norm((1 - partial_x^2)^(-1) g)_(L^infinity) <= norm(g)_(L^infinity)$。结合一维 Gagliardo–Nirenberg 估计可得温和界
$ norm(F(u))_(H^3) <= 60 norm(u)_(W^(1, infinity)) norm(u)_(H^3), quad norm(E(rho))_(H^3) <= 30 norm(rho)_(L^infinity) norm(rho)_(H^2). $

#theorem[局部适定性与延拓准则][对任意初值 $(u_0, rho_0) in H^3(bb(R)) times H^2(bb(R))$，存在 $T > 0$ 与唯一的强解 $(u, rho) in C([0, T]; H^3(bb(R)) times H^2(bb(R)))$。若解定义在 $[0, T)$ 上且 $norm(u(t))_(W^(1, infinity)) + norm(rho(t))_(L^infinity)$ 一致有界，则它可延拓到 $[0, T]$。若 $norm(u_0)_(W^(1, infinity)) + norm(rho_0)_(L^infinity) <= 1 / 48$，则解在 $[0, 1]$ 上整体存在且唯一。]

#proof[先以频率截断作 Galerkin 逼近，并在球内加径向截断使向量场全局 Lipschitz，由非自治流得到局部解；一阶退出时间论证表明在以初值为中心的小区间内径向截断不起作用，于是得到未修改的 Galerkin 方程。沿解的 $H^3 times H^2$ 能量由温和估计给出二次增长，结合 Grönwall 型不等式得到一致能量界，再令截断半径趋于无穷取极限。唯一性来自 $H^1 times L^2$ 差能量估计：交叉项由分部积分的反对称性消去，非局部项由 Helmholtz 预解式的二阶导数恒等式控制。延拓准则与 $[0, 1]$ 上的整体结果分别由积分形式的先验界与沿拉格朗日特征线的 Riccati 型自举给出。]
