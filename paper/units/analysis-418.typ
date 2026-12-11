== Hilfer 分数阶微积分与 Hölder 微分超越性

设 $E$ 为实赋范空间，$a < b$。对 $alpha > 0$，左端 Riemann–Liouville 分数阶积分由
$ (I_(a^+)^alpha f)(x) = frac(1, Gamma(alpha)) integral_a^x (x - t)^(alpha - 1) f(t) dif t, quad a <= x <= b $
给出。权空间在分数阶积分的算子理论中起基本作用。

#definition[幂权连续空间][
对 $mu in bb(R)$，$C_mu([a, b]; E)$ 由满足如下条件的函数 $f$ 组成：存在 $[a, b]$ 上的连续函数 $g$，使 $g(x) = (x - a)^mu f(x)$ 对一切 $x in (a, b]$ 成立。其范数为
$ norm(f)_(C_mu[a, b]) = sup_(x in (a, b]) norm((x - a)^mu f(x)). $
]

当 $E$ 完备时，$C_mu([a, b]; E)$ 关于此范数是 Banach 空间；当 $a < b$ 时，$f$ 在 $[a, b]$ 上连续当且仅当 $f in C_0([a, b]; E)$ 且 $lim_(x -> a^+) f(x) = f(a)$。相应地可定义加权 $C_mu^n$ 空间，其范数为各低阶导数的 $C_0$ 范数与最高阶导数的 $C_mu$ 范数之和。

#theorem[加权空间上的分数阶积分][
设 $E$ 为实 Banach 空间，$alpha > 0$，$mu < 1$。则 $I_(a^+)^alpha$ 把 $C_mu([a, b]; E)$ 映入自身，并且
$ norm(I_(a^+)^alpha f)_(C_mu[a, b]) <= frac(Gamma(1 - mu), Gamma(1 - mu + alpha)) (b - a)^alpha norm(f)_(C_mu[a, b]). $
此外，对 $alpha, beta > 0$ 有 $I_(a^+)^alpha I_(a^+)^beta f = I_(a^+)^(alpha + beta) f$；若 $mu <= alpha$，则 $I_(a^+)^alpha f$ 连续地延拓到 $[a, b]$；若 $0 < alpha < 1$，则 $I_(a^+)^alpha$ 在 $C_mu([a, b]; E)$ 上单射。
]

#proof[把 $I_(a^+)^alpha f$ 写成 Beta 核的积分，利用 $t |-> (t - a)^(mu - 1) (x - t)^(alpha - 1)$ 在 $[a, x]$ 上的可积性交换积分次序，即得范数估计与半群律。]

对 $0 < alpha < 1$，Caputo 导数为 ${}^C D_(a^+)^alpha f = I_(a^+)^(1 - alpha) f'$；对绝对连续函数有右逆关系 $I_(a^+)^alpha {}^C D_(a^+)^alpha f = f - f(a)$，而阶数降低时核的可积性单调变好。分数阶 L'Hôpital 法则断言：在适当的权空间条件下，两个函数的 Caputo 导数之比趋于 $L$，则函数本身之比也趋于 $L$。作为非线性比较的工具，Bihari 原函数 $B(r) = r_0 + integral_(r_0)^r omega(s) dif s$ 在 $(0, infinity)$ 上的反函数非负、在像集上严格单调，并在 $omega$ 线性增长时取遍 $[0, infinity)$。

#definition[Hilfer 分数阶导数][
对 $0 < alpha < 1$ 与 $0 <= beta <= 1$，令 $gamma(alpha, beta) = alpha + beta(1 - alpha)$，并定义
$ D_(a^+)^(alpha, beta) f = tilde(I)_(a^+)^(beta(1 - alpha)) frac(upright("d"), upright("d") x) tilde(I)_(a^+)^((1 - beta)(1 - alpha)) f, $
其中零阶的 $tilde(I)$ 取恒等算子。于是 $beta = 0$ 给出 Riemann–Liouville 导数，$beta = 1$ 给出 Caputo 导数。
]

记 $C_(1 - gamma)^(alpha, beta)([a, b]; E)$ 为使 $y$ 与 $D_(a^+)^(alpha, beta) y$ 同属 $C_(1 - gamma)([a, b]; E)$ 的函数类，它包含使 $y$ 与 $D_(a^+)^gamma y$ 属于该权空间的函数类。

#theorem[Hilfer 型初值问题与 Volterra 方程的等价性][
设 $0 < alpha < 1$，$0 <= beta <= 1$，且 $y$ 与 $t |-> f(t, y(t))$ 属于 $C_(1 - gamma)([a, b]; E)$。则 $y$ 在 $(a, b)$ 上满足 $D_(a^+)^(alpha, beta) y(x) = f(x, y(x))$ 且 $lim_(x -> a^+) (tilde(I)_(a^+)^(1 - gamma) y)(x) = y_a$，当且仅当
$ y(x) = frac((x - a)^(gamma - 1), Gamma(gamma)) y_a + (I_(a^+)^alpha (t |-> f(t, y(t))))(x), quad x in (a, b]. $
]

#proof[把定义中的复合积分展开，并使用恒等式 $1 - gamma = (1 - beta)(1 - alpha)$；反向则把 $tilde(I)_(a^+)^(1 - gamma)$ 作用于方程后求导，边界项由右极限条件确定。]

更一般地，设尺度函数 $psi in C^1([a, b])$ 满足 $psi'(t) > 0$；此时 $psi$ 严格递增且有连续反函数。相应地
$ (I_(a^+)^(mu; psi) f)(x) = frac(1, Gamma(mu)) integral_a^x psi'(t) (psi(x) - psi(t))^(mu - 1) f(t) dif t, $
而 $C_(gamma; psi)([a, b]; E)$ 以 $(psi(x) - psi(a))^gamma$ 为权。换元 $u = psi(t)$ 给出共轭关系
$ (I_(a^+)^(mu; psi) f)(x) = (I_(psi(a)^+)^mu (f compose psi^(-1)))(psi(x)), $
并把加权空间、范数、算子界与半群律逐一化归为线性尺度的情形；算子范数界中的 $(b - a)^mu$ 相应换成 $(psi(b) - psi(a))^mu$。Mittag–Leffler 函数满足 $c I_(a^+)^(mu; psi)(s |-> E_mu(c (psi(s) - psi(a))^mu))(x) = E_mu(c (psi(x) - psi(a))^mu) - 1$。

高阶情形取 $xi_n(mu, nu) = mu + nu(n - mu)$ 与尺度导数 $delta_psi f = psi'^(-1) f'$，并定义
$ cal(D)_(a^+)^(mu, nu; psi, n) f = tilde(I)_(a^+)^(nu(n - mu); psi) delta_psi^n tilde(I)_(a^+)^((1 - nu)(n - mu); psi) f. $
该导数湮灭全部奇异模态 $(psi(x) - psi(a))^(xi_n - k)$，$1 <= k <= n$。

#theorem[高阶 $psi$-Hilfer 分数阶微积分基本定理][
设 $n >= 1$，$n - 1 < mu < n$，$0 <= nu <= 1$，$xi = xi_n(mu, nu)$。若 $f$ 及其 $psi$-Hilfer 导数属于适当的 $psi$-加权空间，则
$ f(x) = sum_(k=1)^n c_k (psi(x) - psi(a))^(xi - k) + (I_(a^+)^(mu; psi) cal(D)_(a^+)^(mu, nu; psi, n) f)(x), $
其中系数 $c_k$ 由 $f$ 的分数阶积分在端点 $a$ 处的右极限唯一确定。
]

#proof[对 $tilde(I)_(a^+)^(n - xi; psi) f$ 逐阶应用加权一阶微积分基本定理，每一步产生一个奇异边界项，再用尺度导数与 $psi$-分数阶积分的共轭关系化归到线性尺度的情形。]

反向地，当 $nu = 0$ 且权指数小于 $1$ 时有 $cal(D)_(a^+)^(mu, 0; psi, n) I_(a^+)^(mu; psi) f = f$；对 $nu > 0$ 需附加边界消失条件，例如 $f in C^1([a, b]; E)$。取 $nu = 1$ 即得 $psi$-Caputo 的分数阶 Taylor 展开。

最后考虑复平面上的微分代数性。

#definition[微分代数函数][
设 $U subset bb(C)$。称 $f: bb(C) -> bb(C)$ 在 $U$ 上关于 $bb(C)(z)$ 微分代数，若存在 $n$ 与非零多项式 $P in bb(C)[X, Y_0, ..., Y_n]$，使
$ P(z, f(z), f'(z), ..., f^((n))(z)) = 0 quad (z in U); $
若对每个非零多项式都存在 $z in U$ 使该式不成立，则称 $f$ 在 $U$ 上微分超越。
]

微分代数性对取子集封闭，在开集上只依赖于函数在该集上的取值，并可等价地以多项式环或有理函数环为系数来刻画。形如 $frac(P(z), H(z)) e^(Q(z))$ 的函数在任意子集上微分代数。对连通开集上的全纯函数，与依赖于第二个变量的二元多项式复合以及取倒数都保持微分代数性与微分超越性，对数导数亦保持超越性。

#theorem[Hölder 定理][
digamma 函数 $Gamma'/Gamma$、Euler $Gamma$ 函数及其倒数在右半平面 $lr(\{ z in bb(C) | op("Re") z > 0 \})$ 上关于 $bb(C)(z)$ 微分超越；特别地，$Gamma$ 在整个复平面上微分超越。
]

#proof[反设右半平面上存在非零多项式关系；把全纯函数芽嵌入形式 Taylor 级数环，在其中沿 Gamma 函数的递推关系以及代数复合、求逆与对数导数的转移定理反复传递这一关系，最终得到一个非零多项式在该半平面上恒等于零的矛盾。]
