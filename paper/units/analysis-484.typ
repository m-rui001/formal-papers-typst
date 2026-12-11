== 分数阶微积分的一般理论

设 $E$ 为实赋范空间，$Gamma$ 为 Euler Gamma 函数。经典的左端 Riemann–Liouville 积分把核 $(x - s)^(alpha - 1) / Gamma(alpha)$ 与函数作卷积；更一般的做法是把该核换成满足卷积恒等式的任意函数对。

#definition[Sonin 核偶][设 $L > 0$，$M$ 与 $K$ 属于加权空间 $C_(-1)(0, L]$，即存在 $p > -1$ 及 $[0, L]$ 上的连续函数 $m$ 使 $M(x) = x^p m(x)$。若对一切 $x in (0, L]$ 有
$ (M * K)(x) = integral_0^x M(x - tau) K(tau) dif tau = 1 $，
则称 $(M, K)$ 为 $(0, L]$ 上的 Sonin 核偶。]

由核 $M$ 定义的左、右一般分数阶积分为
$ (I_(a^+)^((M)) f)(x) = integral_a^x M(x - u) f(u) dif u ， (I_(b^-)^((M)) f)(x) = integral_x^b M(u - x) f(u) dif u $。
Riemann–Liouville 型导数由 $D_(a^+)^((K)) f = (I_(a^+)^((K)) f)'$ 给出，Caputo 型导数则把 $f'$ 放进积分号：$D_(a^+)^((K), *) f (x) = integral_a^x K(x - u) f'(u) dif u$。

#theorem[一般分数阶微积分的基本定理][设 $(M, K)$ 为 $(0, b - a]$ 上的 Sonin 核偶，$f in C_(-1)(a, b]$。则对 $x in (a, b)$ 有
$ (D_(a^+)^((K)) I_(a^+)^((M)) f)(x) = f(x) $，
而当 $f in C^1_(-1)(a, b]$ 时
$ (I_(a^+)^((M)) D_(a^+)^((K), *) f)(x) = f(x) - f(a) $。
右端算子满足相应的公式。]

#proof[在积分号下交换积分次序，卷积恒等式 $M * K = 1$ 使内层积分化为恒等算子；Caputo 型公式多出的项来自对 $f'$ 的分部积分。]

一般积分对核的卷积封闭：$I^((M_1)) I^((M_2)) = I^((M_1 * M_2))$，左右两端皆然。取幂函数核 $h_alpha (lambda x) = (lambda x)^(alpha - 1) / Gamma(alpha)$，则 $(h_alpha (lambda x), lambda h_(1 - alpha)(lambda x))$ 是核偶，由此回到经典的 Riemann–Liouville 积分；核偶在变换 $(M, K) arrow.r (lambda^(-1) K, lambda M)$ 下不变。

若把线性尺度换成严格递增的连续可微函数 $psi$，则左端 $psi$-Riemann–Liouville 积分为
$ (I_(a^+)^(alpha, psi) f)(x) = 1 / Gamma(alpha) integral_a^x (psi(x) - psi(t))^(alpha - 1) psi'(t) f(t) dif t $。

#theorem[尺度共轭与半群性质][设 $psi$ 在 $[a, b]$ 上连续可微且 $psi' > 0$。则对 $x in [a, b]$ 与 $F : bb(R) -> E$，
$ (I_(a^+)^(alpha, psi)(F compose psi))(x) = (I_(psi(a)^+)^alpha F)(psi(x)) $。
若 $E$ 为 Banach 空间且 $f$ 在 $[a, b]$ 上连续，则 $alpha, beta > 0$ 时
$ I_(a^+)^(alpha, psi) I_(a^+)^(beta, psi) f = I_(a^+)^(alpha + beta, psi) f $。]

#proof[作变量替换 $u = psi(t)$，积分化为以 $psi(a)$ 为锚点的经典积分；半群律随即由经典情形的 Beta 函数计算得到。]

相应的 Caputo 型 $psi$-导数把 $psi'^(-1) f'$ 放在积分号下，当 $0 < alpha < 1$ 时满足 Volterra 反演 $I_(a^+)^(alpha, psi) D_(a^+)^(alpha, psi, *) f = f - f(a)$，并可展开为带分数阶积分余项的 $psi$-Taylor 公式。若阶 $alpha(t, s)$ 依赖于两个变量，则积分核为 $(t - s)^(alpha(t, s) - 1) / Gamma(alpha(t, s))$；当 $alpha(t, dot)$ 在 $[a, t]$ 上连续且严格为正、$f$ 连续时积分存在，常阶情形退化为经典积分。

加权共形导数从另一角度推广一阶导数：
$ T_psi f (t) = lim_(epsilon -> 0) (f(t + epsilon psi(t)) - f(t)) / epsilon $。
当 $psi(t) != 0$ 时，它与经典可微性等价，且 $T_psi f (t) = psi(t) f'(t)$；若局部微分同胚 $phi$ 满足 $phi'(t) = psi(t)^(-1)$，则 $T_psi f = (f compose phi^(-1))' compose phi$，即共形导数只是时间重参数化后的普通导数，逐次迭代亦然，在端点处需改取右极限。

Prabhakar 核 $e_(rho, mu)^gamma (omega; x) = x^(mu - 1) E_(rho, mu)^gamma (omega x^rho)$ 给出另一族重要核；它在正参数下非负，在正半轴上光滑，并满足 $dif^n / dif x^n e_(rho, mu)^gamma = e_(rho, mu - n)^gamma$。

#theorem[Prabhakar 核的 Laplace 变换][设 $"Re"(rho) > 0$，$"Re"(mu) > 0$，$"Re"(s) > 0$ 且 $abs(omega s^(-rho)) < 1$，则
$ integral_0^infinity e^(- s x) e_(rho, mu)^gamma (omega; x) dif x = s^(-mu) (1 - omega s^(-rho))^(-gamma) $。]

#proof[将 Prabhakar 函数展开为幂级数，逐项积分并使用 $integral_0^infinity e^(- s x) x^(mu - 1) dif x = Gamma(mu) s^(-mu)$，再按几何级数求和。]

以它为核的积分算子 $E_(rho, mu, omega, a+)^gamma f (x) = integral_a^x e_(rho, mu)^gamma (omega; x - u) f(u) dif u$ 满足半群律 $E_(rho, mu, omega, a+)^gamma E_(rho, nu, omega, a+)^sigma = E_(rho, mu + nu, omega, a+)^(gamma + sigma)$，其导数算子在开区间上与它互为逆；在 $sigma = -gamma$ 时它退化为 Riemann–Liouville 积分。

在核中乘上阻尼因子 $e^(- rho (t - s))$ 即得缓变型积分 $I_(a^+)^(alpha, rho)$。

#proposition[指数规范的共轭][设 $rho in bb(R)$，$alpha > 0$。则
$ (I_(a^+)^(alpha, rho) v)(t) = e^(- rho t) (I_(a^+)^alpha w)(t) $，其中 $w(s) = e^(rho s) v(s)$；
且对 $C^1$ 函数，缓变型的 Caputo 型导数满足同样的共轭关系。]

#proof[被积函数中 $e^(- rho (t - s)) e^(rho s) = e^(- rho t)$ 可提出积分号，导数情形再对规范变换后的函数使用经典结论。]

由 Volterra 迭代得到的预解核给出缓变型分数阶 Gronwall 不等式，其 Mittag–Leffler 型的界要求 $rho >= 0$。

在全直线上，Weyl 积分 $D_+^nu f (x) = Gamma(-nu)^(-1) integral_0^infinity t^(-nu - 1) f(x - t) dif t$（$"Re"(nu) < 0$）给出复阶微分积分：$e^(c x)$ 是特征函数，Schwartz 函数上 Weyl 型与 Caputo 型导数重合，并满足半群律。

#theorem[Weyl 微分积分的 Fourier 乘子公式][设 $f in L^1(bb(R))$ 且 $D_+^nu f in L^1(bb(R))$。则对一切 $lambda != 0$，
$ hat(D_+^nu f)(lambda) = (i lambda)^nu hat(f)(lambda) $，
其中 $hat(f)(lambda) = integral_bb(R) e^(- i lambda x) f(x) dif x$。]

#proof[先在 Schwartz 空间上把 $D_+^nu$ 写成平移不变的卷积并计算核的 Fourier 变换，再以 $L^1$ 逼近推广到可积函数。]

在 $L^2$ 框架下，记 $H_alpha(0, T; E) = I_(0^+)^alpha (L^2(0, T; E))$，其逆算子记作 $partial_t^alpha$。当 $alpha > 1 / 2$ 时，$H_alpha$ 中的函数有连续代表且在 $0$ 处取零；$v in H_(1 + sigma)$ 当且仅当 $v'$ 属于 $H_sigma$。Mittag–Leffler 核 $t^(alpha - 1) E_(alpha, alpha)(- lambda t^alpha)$ 在 $(0, T)$ 上的 $L^1$ 范数关于 $lambda$ 与 $T$ 一致有界。此外，带权广义非奇异核算子可化为第二类 Volterra 方程，并在 $H^1(a, b)$ 上满足无边界项的分部积分公式。
