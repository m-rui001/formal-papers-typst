== Air 函数、Bessel 函数与超几何级数

Air 函数由微分方程 $w''(z) = z w(z)$ 刻画。记 $"Ai"$ 与 $"Bi"$ 为其第一、第二类标准解，二者在整个复平面上全纯并满足 Schwarz 反射原理，在实轴上取实值。

#theorem[Air 方程的解空间][在实轴上有 Wronskian 恒等式
$ "Ai"(x) "Bi"'(x) - "Ai"'(x) "Bi"(x) = pi^(-1) $。
于是 $"Ai"$ 与 $"Bi"$ 线性无关且没有公共零点；二次可微函数 $y : bb(R) -> bb(R)$ 满足 $y''(x) = x y(x)$，当且仅当存在唯一的一对实数 $c_1, c_2$ 使 $y = c_1 "Ai" + c_2 "Bi"$。]

#proof[由处处收敛的 Maclaurin 级数逐项微分得到微分方程；Wronskian 的常值性是二阶线性方程的 Abel–Liouville 恒等式，再代入 $"Ai"(0) = 3^(-2/3) / Gamma(2/3)$ 与 $"Ai"'(0) = -3^(-1/3) / Gamma(1/3)$ 定出常数。]

正半轴上 Air 函数由修正 Bessel 函数表示为 $"Ai"(x) = frac(1, pi) sqrt(x/3) K_(1/3)(frac(2, 3) x^(3/2))$（$x > 0$），负半轴上则由 $J_(-1/3)$ 与 $J_(1/3)$ 线性表出。由此可知 $"Ai"$ 在 $[0, infinity)$ 上严格正且严格递减，并且对任意 $gamma > 0$ 存在常数 $C$ 使 $abs("Ai"(t)) <= C e^(-gamma t)$（$t >= 0$）；负半轴上 $"Ai"$ 无限次变号，它与其导数的零点严格交错。积分方面，$"Ai"$ 在实轴上一致有界，
$ integral_(-infinity)^(infinity) "Ai"(x) dif x = 1 $，
且对 $s > 0$ 有 $ integral_(-infinity)^(infinity) e^(s x) "Ai"(x) dif x = e^(s^3/3) $。

#theorem[Bessel 函数的表示与恒等式][第一类 Bessel 函数 $J_nu$ 满足微分方程
$ z^2 J_nu''(z) + z J_nu'(z) + (z^2 - nu^2) J_nu(z) = 0 $；
整数阶时在实轴上有 Bessel 积分表示 $J_n(x) = frac(1, pi) integral_0^pi cos(x sin theta - n theta) dif theta$、Neumann 恒等式 $sum_(n in bb(Z)) J_n(x)^2 = 1$ 与 Jacobi–Anger 展开 $sum_(n in bb(Z)) J_n(z) e^(i n theta) = e^(i z sin theta)$；当 $nu > -1/2$、$x > 0$ 时还有 Poisson 积分表示与界 $abs(J_nu(x)) <= (x/2)^nu / Gamma(nu + 1)$。]

#proof[微分方程由幂级数逐项微分得到；生成函数 $exp(frac(z, 2)(t - t^(-1))) = sum_(n in bb(Z)) J_n(z) t^n$ 分别按 $t$ 与角度参数展开，即给出 Jacobi–Anger 展开与 Neumann 恒等式。]

渐近方面，存在常数 $C$ 使 $abs(J_nu(x)) <= C x^(-1/2)$（$x >= 1$），且 $x^(-nu) J_nu(x) -> (2^nu Gamma(nu + 1))^(-1)$（$x -> 0^+$）；修正 Bessel 函数满足 $e^z K_mu(z) -> 0$（$z -> infinity$）与 $K_0(z) + log(z/2) -> -gamma$（$z -> 0^+$）。在负半轴上，Air 函数有振荡渐近
$ abs("Ai"(-x) - pi^(-1/2) x^(-1/4) cos(frac(2, 3) x^(3/2) - frac(pi, 4))) <= C x^(-7/4) $（$x >= 1$）。
这些估计表明 $"Ai"$ 与其导数不可能同时为零。

各向同性随机场中出现的零阶 Bessel 相关核为 $K_(i j) = J_0(omega (t_i - t_j))$，其中 $omega$ 为频率参数。由 Jacobi–Anger 展开可知矩阵 $(K_(i j))$ 实对称、对角元恒为 $1$、元素绝对值不超过 $1$，并且半正定：它是函数 $theta mapsto e^(i omega t_i sin theta)$ 的 Gram 矩阵。两个时刻重合时该矩阵奇异，说明结论不能加强为正定。

二元超几何级数中，Appell 的 $F_2$ 由二重级数定义，在 $norm(x) + norm(y) < 1$ 上绝对收敛，并可逐次求和化为 Gauss 超几何函数；上参数为负整数时级数截断为有限和。

#theorem[Horn 收敛定理][若 $c_1, c_2 in.not -bb(N)$ 且 $sqrt(abs(xi_1)) + sqrt(abs(xi_2)) < 1$，则定义 $F_4(a_1, a_2; c_1, c_2; xi_1, xi_2)$ 的二重级数绝对收敛；反之，对 $xi_1, xi_2 >= 0$，若点严格位于闭区域 $sqrt(xi_1) + sqrt(xi_2) <= 1$ 之外，则该级数发散。]

#proof[收敛性由通项的 Gamma 商表示与二项型系数估计得到；发散性取参数全为 $1$ 的特例，由比值判别法给出。]

#theorem[Barnes 第一引理][设复数 $a, b, c, d$ 的实部均为正，则
$ integral_(-infinity)^(infinity) Gamma(a + i x) Gamma(b + i x) Gamma(c - i x) Gamma(d - i x) dif x = 2 pi frac(Gamma(a + c) Gamma(a + d) Gamma(b + c) Gamma(b + d), Gamma(a + b + c + d)) $。]

#proof[将四个 Gamma 因子写成 Mellin 积分并交换积分次序，对竖直方向应用 Mellin–Parseval 对偶，最后用 Euler 的第二类 Beta 积分求值。]

反正切的高阶导数是有理函数：存在次数为 $m - 1$ 的多项式 $P_m$，使 $frac(upright("d")^m, upright("d") t^m) op("arctan") t = frac(P_m(t), (1 + t^2)^m)$（$m >= 1$），并有界 $abs(frac(upright("d")^m, upright("d") t^m) op("arctan") t) <= frac((m - 1)!, (sqrt(1 + t^2))^m)$；对 $t mapsto (1 + t^2)^(-1)$ 的 $n$ 阶导数有统一界 $n!$，偶数阶时在原点取等。其积分函数 $"Ti"_2(x) = integral_0^x frac(op("arctan") t, t) dif t$ 为奇函数，满足 $"Ti"_2(1) = G_"Cat"$ 以及反演关系 $"Ti"_2(r) - "Ti"_2(r^(-1)) = frac(pi, 2) log r$（$r > 0$）。

BBP 型级数 $sum_(k >= 0) b^(-k) sum_(j = 1)^n frac(A_j, (k n + j)^d)$ 在 $abs(b) > 1$ 时绝对收敛，并对系数向量线性；取底数 $16$ 与适当系数即得 $pi$ 的 Bailey–Borwein–Plouffe 公式。

实 Barnes $G$ 函数满足 $G(z + 1) = Gamma(z) G(z)$ 与 $G(1) = 1$，在 $(0, infinity)$ 上为正，零点恰为非正整数，且 $G(n + 1) = product_(k = 0)^(n - 1) k!$；$log G(z + 1)$ 的渐近展开以 $zeta'(-1)$ 为常数项。特殊值如 $log frac(G(3/4), G(1/4)) = frac(3, 4) log Gamma(1/4) - frac(1, 4) log Gamma(3/4) + frac(G_"Cat", 2 pi)$，而 $log G(1/3)$ 可用 Gieseking 常数 $3 Lambda(pi/3)$ 表出。

反正弦平方在 $[-1, 1]$ 上有 Maclaurin 展开
$ op("arcsin")^2 x = sum_(n = 0)^(infinity) frac(2^(2 n + 1), (n + 1)^2 binom(2 n + 2, n + 1)) x^(2 n + 2) $，
其系数满足两项递推 $(2 n + 4)(2 n + 3) c_(n + 1) = 4 (n + 1)^2 c_n$；在 $x = 1/2$ 处取值给出 $sum_(n = 0)^(infinity) frac(1, (n + 1)^2 binom(2 n + 2, n + 1)) = pi^2 / 18$。反正切整数幂的 Milgram 级数为
$ op("arctan")^p x = frac(p!, 2^p) sum_(n = 0)^(infinity) frac((-1)^n t_n(p - 1), n + p / 2) x^(2 n + p) $（$abs(x) < 1$，$p >= 1$），
其中常数 $t_k(n)$ 由递推 $t_k(0) = 1$、$t_k(n + 1) = sum_(m = 0)^k frac(t_m(n), m + (n + 1)/2)$ 确定；该级数在端点 $x = plus.minus 1$ 仍收敛，在 $abs(x) > 1$ 发散。

设 $Q(n, x)$ 为整数形状参数 $n >= 1$ 的正则化上不完全 Gamma 函数，$eta_n = (n!)^(-1/n)$。

#theorem[Alzer 双侧不等式][对任意整数 $n >= 1$ 与 $x >= 0$，
$ 1 - (1 - e^(-x))^n <= Q(n, x) <= 1 - (1 - e^(-eta_n x))^n $。]

#proof[在 Poisson 上尾和上分别比较被求和的各项，用 $eta_n^n = (n!)^(-1)$ 与 $eta_n < 1$（$n >= 2$）控制指数因子的伸缩；$n = 1$ 时两端都等于 $e^(-x)$。]

下不完全 Gamma 函数的幂级数延拓为 $gamma(s, x) = x^s sum_(k = 0)^(infinity) frac((-x)^k, k! (s + k))$（$x > 0$，$s$ 避开非正整数），它满足递推 $gamma(s + 1, x) = s gamma(s, x) - x^s e^(-x)$、导数公式 $frac(upright("d"), upright("d") x) gamma(s, x) = x^(s - 1) e^(-x)$ 以及补余关系 $gamma(s, x) + Gamma(s, x) = Gamma(s)$。

截断的对称 Beta 核的 Fourier 变换由 Bessel 函数给出：当 $a, beta, lambda > 0$ 时，
$ integral_(-a)^a (a^2 - x^2)^(beta - 1) e^(i lambda x) dif x = sqrt(pi) Gamma(beta) (frac(2 a, lambda))^(beta - 1/2) J_(beta - 1/2)(a lambda) $。
反双曲函数中，$op("arcosh") x = log(x + sqrt(x^2 - 1))$ 是 $cosh$ 从 $[0, infinity)$ 到 $[1, infinity)$ 的保序同胚的逆，$op("arcoth") x = op("artanh") x^(-1)$（$abs(x) > 1$）；比值函数 $q(x) = x / op("arsinh") x$（在 $0$ 处取 $1$）为偶函数，在 $[0, infinity)$ 上连续且严格递增，并满足 $q(x) >= 1$。
