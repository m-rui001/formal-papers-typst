== 分数阶微积分的算子、边值问题与方程理论

设 $E$ 为实赋范空间，$a in bb(R)$ 为锚点。分数阶导数大致分为两类：由差商极限给出的局部型算子，以及由带核积分给出的记忆型算子。

#definition[局部型分数阶导数][设 $alpha in bb(R)$，$f : bb(R) -> E$，$t in bb(R)$。若
$ lim_(epsilon -> 0) frac(f(t + epsilon t^(1 - alpha)) - f(t), epsilon) $
存在，则称此极限为 $f$ 在 $t$ 处的 $alpha$ 阶一致型导数，记作 $T^alpha f(t)$。更一般地，给定核 $F(t, alpha)$ 与 $H(epsilon, beta)$，以差商 $epsilon^(-1) (H(epsilon, beta) f(t + epsilon F(t, alpha)) - f(t))$ 代替上式，所得极限称为仿射增量导数。取 $F(t, alpha) = t^(1 - alpha)$ 回到一致型导数，取 $F = 1$ 回到经典导数。]

#theorem[正半轴上的等价与运算法则][设 $t > 0$。则 $f$ 在 $t$ 处有 $alpha$ 阶一致型导数 $d$，当且仅当 $f$ 在 $t$ 处有经典导数 $t^(alpha - 1) d$；特别地，$T^alpha f(t) = t^(1 - alpha) f'(t)$，一致型可微性与经典可微性在 $(0, infinity)$ 上重合。算子 $T^alpha$ 对线性组合是线性的，并满足 Leibniz 乘积法则、商法则与链式法则：若 $g$ 在 $t$ 处有 $alpha$ 阶一致型导数 $d_g$，$f$ 在 $g(t)$ 处有经典导数 $d_f$，则复合函数在 $t$ 处的 $alpha$ 阶一致型导数为 $d_g d_f$。]

#proof[令 $h = epsilon t^(1 - alpha)$，差商即化为经典差商，两种极限由此互相转化；各运算法则由经典法则复合因子 $t^(1 - alpha)$ 得到。]

在行波坐标 $xi(x, t) = x^beta / beta + omega t^alpha / alpha$ 下，局部型导数把偏微分算子化为常微分算子：$alpha$ 阶时间一致型导数作用于 $U(xi)$ 得 $omega U'(xi)$，逐次作用 $n$ 次得 $omega^n U^((n))(xi)$。Mingarelli 路径导数与 Katugampola 导数是正半轴上与一致型导数等价的变体，核加权导数在核非零处与经典导数等价，$n$ 阶后向差商则给出经典 $n$ 阶导数的逼近。

#definition[Caputo–Fabrizio 导数与 Losada–Nieto 积分][设 $0 < alpha < 1$，$M(alpha) != 0$，$u in C^1([a, b]; E)$。令
$ ({}^"CF" D_a^alpha u)(t) = frac(M(alpha), 1 - alpha) integral_a^t e^(-frac(alpha, 1 - alpha)(t - s)) u'(s) dif s , $
$ ({}^"CF" I_a^alpha g)(t) = frac(1 - alpha, M(alpha)) g(t) + frac(alpha, M(alpha)) integral_a^t g(s) dif s . $
前者称为左端 Caputo–Fabrizio 导数，后者称为 Losada–Nieto 积分。]

#theorem[Caputo–Fabrizio 微积分基本定理与方程等价][设 $0 < alpha < 1$，$M(alpha) != 0$，$a < b$，$u in C^1([a, b]; E)$。则
$ ({}^"CF" I_a^alpha ({}^"CF" D_a^alpha u))(t) = u(t) - u(a) . $
反之，若 $g in C^1([a, b]; E)$ 且 $g(a) = 0$，则 $v(t) = u_0 + ({}^"CF" I_a^alpha g)(t)$ 满足 ${}^"CF" D_a^alpha v = g$。此外，对在 $[a, b]$ 上连续、在 $(a, b)$ 上可微的 $g$，等式 ${}^"CF" D_a^alpha u = g$ 在 $[a, b]$ 上成立，当且仅当 $g(a) = 0$ 且 $g$ 满足一阶常微分方程 $g'(s) = frac(M(alpha), 1 - alpha) u'(s) - frac(alpha, 1 - alpha) g(s)$。]

#proof[分部积分把指数核积分化为 $u(t) - u(a)$ 型的表达式，代入即得两个方向的逆关系；方程等价性则由对该积分求导并解出 $u'$ 得到。]

高阶 Caputo–Fabrizio 导数由指数平滑算子作用于 $m$ 阶导数定义，在整数阶处退化为经典导数，并在阶数趋于 $1$ 时收敛到一阶导数。

#theorem[Dirichlet Green 核与 Lyapunov 不等式][设 $a < b$，$phi$ 在 $[0, b - a]$ 上单调且凹，$phi(0) = 0$，$phi(b - a) > 0$。核
$ G_phi(t, u) = cases(frac(phi(t - a) phi(b - u), phi(b - a)) - phi(t - u) & "若" u <= t, frac(phi(t - a) phi(b - u), phi(b - a)) & "否则") $
在 $[a, b]^2$ 上非负，且对每个 $u$ 有 $op("sup")_(t in [a, b]) G_phi(t, u) = G_phi(u, u)$，对角线上的最大值在 $(a + b) / 2$ 处取得；若 $phi$ 严格单调，则该最大值唯一。由这类核的积分表示可得严格 Lyapunov 型不等式。特别地，对两点 Dirichlet 边值问题的非平凡解，经典二阶情形满足 $4 / (b - a) < integral_a^b abs(q(u)) dif u$，Riemann–Liouville 情形满足 $Gamma(alpha) (4 / (b - a))^(alpha - 1) < integral_a^b abs(q(u)) dif u$，Caputo 情形满足 $frac(Gamma(alpha) alpha^alpha, ((alpha - 1)(b - a))^(alpha - 1)) < integral_a^b abs(q(u)) dif u$。]

非负性由凹性给出的割线不等式得到，极值位置由对角线上的差商比较确定；Lyapunov 不等式则由 Green 表示与核的上确界范数估计推出。Caputo–Fabrizio 的两点 Dirichlet 核是同一构造在 $1 < alpha <= 2$ 时的对应物，其对角线跃度为 $2 - alpha$，并在 $alpha = 2$ 时与幂函数轮廓的 Green 核重合。

#theorem[Caputo 方程的解、唯一性与稳定性][设 $0 < alpha < 1$，$E$ 为有限维实赋范空间，$f$ 在 $Omega subset E$ 上局部 Lipschitz。则自治初值问题
$ ({}^C D_(a^+)^alpha x)(t) = f(x(t)), quad x(a) = x_0 $
在紧区间上的 Caputo 解与 Volterra 积分方程 $x(t) = x_0 + (I_(a^+)^alpha f(x))(t)$ 的解重合，因而解唯一；在 $f$ 于闭球上有界且 Lipschitz 的条件下，局部解由压缩映射得到，并在先验范数界下延拓到 $[a, infinity)$。若 $f$ 在平衡点 $x_e$ 处可微，且 Jacobi 矩阵的特征值全部满足 $abs(op("arg") z) > frac(pi alpha, 2)$，则 $x_e$ 局部渐近稳定，线性化系统按代数速率衰减；若存在特征值落在 $abs(op("arg") z) < frac(pi alpha, 2)$ 内，则 $x_e$ 不稳定。]

#proof[解的等价性由绝对连续曲线上的右逆关系得到，唯一性来自弱奇异核的 Grönwall 估计；存在性用加权 Picard 迭代，稳定性与不稳定性分别由 Mittag-Leffler 函数的扇形衰减估计及其线性化反例给出。]

记忆型算子的其余部分构成同一图景的变体。Riemann–Liouville 积分在非奇异区段 $alpha + beta >= 1$ 上满足半群律，并与高阶 Caputo 导数互为右逆；当 $alpha < n$、$nu > n - 1$ 时有幂函数公式 ${}^C D_(a^+)^alpha (t - a)^nu = frac(Gamma(nu + 1), Gamma(nu + 1 - alpha)) (x - a)^(nu - alpha)$，次数低于 $n$ 的多项式被其零化。Mbodje 扩散表示把分数阶积分与指数缓变积分写成一族带权一阶常微分方程的输出，其预解式恒等式在割平面 $bb(C) without (-infinity, 0]$ 上全纯。Hadamard 导数经对数–指数变换化为 Riemann–Liouville 情形；Atangana–Baleanu 导数以非奇异 Mittag-Leffler 核为记忆核，满足分部积分、最大值原理与 Grönwall 型估计；单参数 Mittag-Leffler 函数在负半轴上具有有理界与二阶余项界。
