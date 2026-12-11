== Gevrey 渐近、Borel 求和与 de Bruijn 共轭

设 $E$ 为实赋范空间。形式系数列 $(c_k)_(k in bb(N))$ 称为 Gevrey 阶 $s$ 的，若存在 $C, A > 0$ 使 $norm(c_k) <= C A^k (k!)^s$。函数 $f : bb(R) -> E$ 在 $U subset.eq bb(R)$ 上具有系数 $(c_k)$ 的阶 $s$ Gevrey 渐近展开，指存在 $C, A > 0$，使对一切 $N in bb(N)$ 与 $x in U$ 都有
$ norm(f(x) - sum_(k < N) x^k c_k) <= C A^N (N!)^s abs(x)^N . $
阶 $0$ 正是带显式收敛半径的解析情形：此时级数在 $abs(x) < A^(-1)$ 上收敛到 $f(x)$。非零阶则允许展开发散；对每个 $a > 0$，函数 $e^(-a/x)$ 在 $(0, infinity)$ 上具有系数全为零的阶 $1$ 展开，却没有系数全为零的阶 $0$ 展开。阶 $s >= 0$ 时，Gevrey 系数列与 Gevrey 展开对 Cauchy 乘积封闭。

任意形式系数列都能光滑地实现。

#theorem[Borel–Ritt 光滑实现][设 $E$ 为实赋范空间。对任意形式系数列 $(c_k)$，存在 $(0, infinity)$ 上的 $C^infinity$ 函数 $f$，它在 $0^+$ 处具有以 $(c_k)$ 为系数的各阶 Poincaré 渐近展开。]

#proof[取在 $[1, infinity)$ 上为零、在 $(-infinity, 1/2]$ 上等于 $1$ 的截断函数 $theta$，令
$ f(x) = sum_k theta(mu_k x) x^k c_k , quad mu_k = 2^k (sum_(j <= k) norm(c_j) + 1) . $
在每个 $(delta, infinity)$ 上该级数局部有限，故 $f$ 光滑；对固定的 $N$，当 $x$ 充分小时所有 $k <= N$ 的截断因子都等于 $1$，而 $k > N$ 的余项被 $x^N$ 的任意高次幂控制。]

设 $norm(c_k) <= C A^k k!$（$A > 0$）。形式 Borel 变换 $cal(B)c(xi) = sum_k xi^k c_k / k!$ 在 $abs(xi) < A^(-1)$ 上绝对收敛，并满足 $norm(cal(B)c(xi)) <= C / (1 - A abs(xi))$；若 $B$ 在 $(0, infinity)$ 上强可测且 $norm(B(xi)) <= M e^(sigma xi)$，则 $e^(-xi/x) B(xi)$ 可积。

#theorem[Borel–Laplace 求和与扇形拼接][在上述假设下，若 $B$ 在 $(0, R)$ 上等于 $cal(B)c$（$0 < R <= A^(-1)$），则
$ (cal(L)B)(x) = x^(-1) integral_0^infinity e^(-xi / x) B(xi) dif xi $
在 $x -> 0^+$ 时具有以 $(c_k)$ 为系数的各阶 Poincaré 展开。复情形中，沿方向 $theta$ 的和
$ (cal(L)_theta B)(z) = frac(e^(i theta), z) integral_0^infinity e^(-t e^(i theta) / z) B(t e^(i theta)) dif t $
在 $lr(\{ z in bb(C) | sigma < "Re"(z^(-1)) \})$ 上全纯；若 $B$ 在某个闭扇形的邻域上全纯且沿扇形指数增长，则相邻方向的和在重叠区域上相等，从而拼接成该扇形上的一个全纯函数。]

#proof[逐项积分并利用 $integral_0^infinity e^(-xi / x) xi^k dif xi = k! x^(k+1)$，余项由 $B$ 的指数界估计。复情形对积分号下求导并用控制收敛定理；拼接由全纯函数在连通重叠区域上的恒等定理给出。]

由此得到经典的 Borel 可和性：每个收敛级数都 Borel 可和且和与通常和一致，对固定的 Borel 变换和唯一；绝对收敛级数绝对 Borel 可和。方向 $1$-可和性要求形式 Borel 变换有正收敛半径，且在除有限个单位方向外都能沿射线解析延拓并保持指数增长；$1$-可和必为 Gevrey-$1$。Euler 级数 $c_k = (-1)^k k!$ 的 Borel 变换为 $(1 + xi)^(-1)$，故它沿一切非负实轴方向可和，在负实轴方向因极点而不可和；$c_k = (k!)^2$ 在任何方向都不可和。零收敛半径的级数不可能是某个在穿孔圆盘上有界全纯函数的各阶 Poincaré 展开，这就是 Stokes 现象的最简单形式。

记 Borel 圆盘 $D_(theta, R) = lr(\{ z in bb(C) | z != 0 and R^(-1) < "Re"(e^(i theta) / z) \})$，射线管 $T_(theta, epsilon) = lr(\{ xi in bb(C) | exists t >= 0, norm(xi - t e^(i theta)) < epsilon \})$。

#theorem[Nevanlinna–Sokal 定理][设 $E$ 为复 Banach 空间，$R > 0$。若 $f$ 在 $D_(theta, R)$ 上全纯并具有一致阶 $1$ Gevrey 展开 $(c_n)$，则存在 $epsilon > 0$ 与 $T_(theta, epsilon)$ 上的全纯函数 $phi$，它在原点附近展开为 $sum_n c_(n+1) xi^n / n!$，满足 $norm(phi(xi)) <= K e^((2/R) norm(xi))$，并且对 $z in D_(theta, R/2)$ 有 $f(z) = c_0 + cal(L)_theta phi (z)$。反之，若 $phi$ 在某个射线管上全纯且指数型小于 $R^(-1)$，则 $cal(L)_theta phi$ 在 $D_(theta, R)$ 上全纯并具有一致阶 $1$ Gevrey 展开。展开系数为零的一致阶 $1$ Gevrey 全纯函数恒为零。]

#proof[正向在垂直直线 $"Re" u = sigma > R^(-1)$ 上用 Cauchy 型积分定义 Borel 变换的各阶导数 $B_n$：Cauchy 定理给出 $B_n(0) = c_(n+1)$，Gevrey 界给出 $B_n$ 的范数估计与 $B_n' = e^(i theta) B_(n+1)$，从而所得级数在射线管上全纯并具有所需的指数增长，Laplace 反演由逐项积分得到。反向同样是逐项积分与余项估计。唯一性：展开为零时 Borel 变换在原点附近恒为零，沿射线解析延拓后仍恒为零，再由 Laplace 反演得 $f = 0$。]

假设不能减弱：$e^(-1/z)$ 在 $D_(0, R)$ 上并不具有零的一致阶 $1$ 展开。Stokes 现象的局部几何由奇点量刻画：复函数 $chi$ 的 Dingle Stokes 线是 $chi(z)$ 取非负实数的轨迹，两个奇点量 $chi_1, chi_2$ 的高阶 Stokes 线由 $chi_1(z) != 0$ 且 $chi_2(z) = (1 + t) chi_1(z)$（$t >= 0$）刻画。

#lemma[Berry 的 Stokes 光滑化][对 $a > 0$ 与 $b in bb(R)$，
$ integral_(-infinity)^infinity e^(-a x^2) frac(sin(b x), x) dif x = pi op("erf")(frac(b, 2 sqrt(a))) . $
特别地，对 $c, delta > 0$，当 $s -> +infinity$ 时
$ integral_(-infinity)^infinity e^(-c s x^2 / 2) frac(sin(c delta s x), x) dif x -> pi , $
而在 $delta = 0$ 时该积分恒为零。]

#proof[把 $sin(b x) / x$ 写成 $integral_0^b cos(t x) dif t$，用 Fubini 定理交换积分次序，再代入高斯 Fourier 积分 $integral_(-infinity)^infinity e^(-a x^2) cos(t x) dif x = sqrt(pi / a) e^(-t^2 / (4 a))$；极限由误差函数在无穷远处趋于 $1$ 得到。]

在阶乘发散的一侧，尺度由移位阶乘函数给出。

#proposition[阶乘发散级数的形式演算][设 $alpha > 0$，$beta in bb(R)$。移位阶乘尺度 $Gamma^alpha_beta (z) = alpha^(z + beta) Gamma(z + beta)$ 满足 $Gamma^alpha_beta (z + 1) = alpha (z + beta) Gamma^alpha_beta (z)$，且 $phi_k (n) = Gamma^alpha_beta (n - k)$ 在 $n -> infinity$ 时构成渐近尺度。以它为尺度的渐近展开系数唯一，由此定义渐近导数 $cal(A)^alpha_beta$。具有这种展开的级数对加法、Cauchy 乘积、解析后复合与乘法求逆封闭，$cal(A)^alpha_beta$ 满足 Leibniz 法则、链式法则与倒数法则，并与形式求导相容：
$ cal(A)^alpha_(beta + 2)(f') = alpha^(-1) cal(A)^alpha_beta f - beta X cal(A)^alpha_beta f + X^2 (cal(A)^alpha_beta f)' . $
将 $beta$ 下移整数 $k$ 等价于要求 $cal(A)^alpha_beta f$ 的前 $k$ 个系数为零。]

几何有界的级数具有零展开，多项式与形式指数级数亦然；级数 $sum_(n >= 1) (n - 1)! x^n$ 属于此类，而 $sum_n (n!)^2 x^n$ 不属于任何此类空间。

最后考虑缓变函数的共轭。设 $L, M$ 在 $+infinity$ 处缓变。

#theorem[de Bruijn 共轭的唯一性与稳定性][若 $L(x) M(x L(x)) -> 1$ 且 $M(x) L(x M(x)) -> 1$（$x -> +infinity$），则称 $M$ 为 $L$ 的 de Bruijn 共轭。该关系对称，$x M(x)$ 是 $x L(x)$ 的渐近逆。若 $L_1 tilde.eq L_2$，则它们各自的 Borel 可测共轭渐近等价；共轭在两侧分别按渐近等价稳定，并对缩放 $(c L, c^(-1) M)$（$c > 0$）不变。Borel 可测的共轭满足 $x^epsilon M(x) -> +infinity$（$epsilon > 0$），而两个共轭极限中只需验证其中一个。]

#proof[把共轭关系与缓变性反复代入，并利用缓变函数的多项式增长界比较两边的比值；缩放稳定性与单侧判据直接由定义得到。]

常值对 $(c, c^(-1))$ 与 $(op("log") x, 1 / op("log") x)$ 都是共轭对，而指数函数没有 de Bruijn 共轭。
