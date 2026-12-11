== 特殊函数：Krätzel 函数、Kilbas–Saigo 函数、连带 Legendre 函数与 Meijer G 函数

Krätzel 函数由一个带幂指数核的广义积分定义，它把修正 Bessel 函数与拉伸指数的 Laplace 积分纳入同一框架。

#definition[Krätzel 函数][设 $rho in bb(R)$，$nu in bb(C)$，$x in bb(R)$。定义
$ Z_rho^nu(x) = integral_0^infinity y^(nu-1) exp(-(y^rho + x/y)) dif y . $
当 $nu$ 为实数时上式取实值，称为实 Krätzel 函数；称参数 $(rho, nu, x)$ 可积，是指被积函数在 $(0, infinity)$ 上可积。]

当 $x > 0$ 时，可积性有精确刻画：可积当且仅当 $rho > 0$ 或 $nu < 0$；若 $rho <= 0$ 且 $nu >= 0$，积分发散。可积时实 Krätzel 函数严格为正，并且关于 $x$ 严格递减。作代换 $y = t^(-1)$ 可得倒数变量的积分表示。特殊值包括：当 $rho != 0$ 且 $nu / rho > 0$ 时 $Z_rho^nu(0) = abs(rho)^(-1) Gamma(nu/rho)$；当 $rho = 0$、$nu < 0$ 时 $Z_0^nu(x) = x^nu e^(-1) Gamma(-nu)$；当 $rho = -1$、$-1 < x$、$nu < 0$ 时 $Z_(-1)^nu(x) = (1+x)^nu Gamma(-nu)$。取 $rho = 1$ 时它化为 Macdonald 修正 Bessel 函数 $K_nu$：$Z_1^nu(x) = 2 x^(nu/2) K_nu(2 sqrt(x))$。在可积域内可在积分号下求导，得 $frac(dif, dif x) Z_rho^nu(x) = -Z_rho^(nu-1)(x)$，因而 $Z_rho^nu$ 在 $(0, infinity)$ 上连续。

#theorem[Krätzel 函数的 Mellin 变换][设 $rho != 0$，$s > 0$，且 $(nu+s)/rho > 0$，则
$ integral_0^infinity x^(s-1) Z_rho^nu(x) dif x = abs(rho)^(-1) Gamma(s) Gamma((nu+s)/rho) . $
反过来，$x^(s-1) Z_rho^nu(x)$ 在 $(0, infinity)$ 上可积，当且仅当 $s > 0$ 且 $(nu+s)/rho > 0$。]

#proof[由 Tonelli 定理交换积分次序，内层关于 $x$ 的积分给出 $y^s Gamma(s)$，剩下的积分经代换 $y^rho = u$ 化为 $abs(rho)^(-1) Gamma((nu+s)/rho)$。被积函数非负，故同一计算同时给出可积性的充要条件。]

作为应用，当 $beta > 0$、$c != 0$、$t > 0$，且 $c < 0$ 或 $p > 0$ 时，拉伸指数的 Laplace 积分可写成 $integral_0^infinity x^(p-1) exp(-(beta x)^c - t x) dif x = beta^(-p) Z_(-c)^(-p)(t/beta)$。

Kilbas–Saigo 函数是 Mittag–Leffler 函数的三参数推广，其系数由 Gamma 函数之比的乘积给出。

#definition[Kilbas–Saigo 函数][设 $alpha, m, l in bb(C)$，令
$ c_n(alpha, m, l) = product_(j=0)^(n-1) frac(Gamma(alpha (j m + l) + 1), Gamma(alpha (j m + l + 1) + 1)), quad c_0(alpha, m, l) = 1, $
并定义 $ E_(alpha, m, l)(z) = sum_(n=0)^infinity c_n(alpha, m, l) z^n $；参数全为实数时，取该级数的实部。]

当 $alpha > 0$、$m > 0$ 且 $l$ 为实数时，级数的绝对值级数对每个半径收敛，因此 $E_(alpha, m, l)$ 是整函数，可逐项求导任意次，并在任意点处有整体 Taylor 展开。特例有 $E_(1,1,0)(z) = e^z$、$E_(1,m,m-1)(z) = e^(z/m)$，而 $E_(alpha,1,0)$ 正是 Mittag–Leffler 函数 $E_alpha$。

另一类常见的特殊函数是神经网络中的激活函数：$sigma(x) = (1+e^(-x))^(-1)$ 为 logistic sigmoid，$beta^(-1) log(1+e^(beta x))$ 为带温度参数的 softplus，$max(x,0)$ 为线性整流单元，$cases(x & "若" x >= 0, alpha x & "否则")$ 为带负斜率的渗漏整流单元，而 $x sigma(x)$ 为 Swish 函数。

连带 Legendre 函数在右半平面上由正则化 Gauss 超几何函数 $F$ 给出。

#definition[第一类连带 Legendre 函数][对 $nu, mu, z in bb(C)$，$"Re" z > 0$，$z != 1$，定义
$ P_nu^mu(z) = lr((frac(z+1, z-1)))^(mu/2) lr((frac(z+1, 2)))^nu F(-nu, -nu-mu; 1-mu; frac(z-1, z+1)) . $
在 $(1, infinity)$ 上取实部，得到实的第一类连带 Legendre 函数。]

固定 $mu$ 与 $z$ 时它关于次数 $nu$ 是整函数，固定次数与阶时关于 $z$ 在 $"Re" z > 1$ 上解析，实函数则在 $(1, infinity)$ 上光滑。基本的对称性与取值有 $P_(-nu-1)^mu(z) = P_nu^mu(z)$、$P_0^mu(z) = Gamma(1-mu)^(-1) lr((frac(z+1, z-1)))^(mu/2)$，以及当整数 $p < m$ 时 $P_p^m = 0$。对整数次与阶成立 Rodrigues 公式 $P_p^m(x) = (x^2-1)^(m/2) frac(dif^m, dif x^m) P_p(x)$ 与负阶对称 $P_p^(-m) = frac((p-m)!, (p+m)!) P_p^m$。一般的升阶算子与三项递推分别为
$ P_nu^(mu+1)(x) = sqrt(x^2-1) frac(dif, dif x) P_nu^mu(x) - frac(mu x, sqrt(x^2-1)) P_nu^mu(x) , $
$ (nu-mu+1) P_(nu+1)^mu(z) - (2nu+1) z P_nu^mu(z) + (nu+mu) P_(nu-1)^mu(z) = 0 . $
关于次数的导数有 Szmytkowski 公式：当 $m >= p+1$ 时，$lr([frac(partial, partial nu) P_nu^m(z)])_(nu=p) = (-1)^(p+m+1) (p+m)! (m-p-1)! P_p^(-m)(z)$；当 $0 <= m <= p$ 时，导数是 $P_p^m(x) log frac(x+1, 2)$ 与涉及双伽马函数 $psi$ 的项及一个有限和的组合，其 $m = 0$ 与 $m = p$ 的情形可化为单重和。两种情形下，次数与自变量的混合偏导可交换。

以连带 Legendre 函数为系数，可以展开环向的幂律核。记 Neumann 因子 $epsilon_n$ 在 $n = 0$ 时取 $1$、其余取 $2$，则对 $eta > 0$ 与避开负整数的 $nu$，核 $(cosh eta - cos psi)^nu$ 展开为余弦级数，其第 $n$ 项由 $epsilon_n cos(n psi)$ 与在 $cosh eta$ 处取值的连带 Legendre 函数相乘得到。其项由与 $nu$、$psi$ 无关的几何级数控制，故可对 $nu$ 逐项求导；$nu = -1$ 给出 $(cosh eta - cos psi)^(-1)$ 的展开，对 $nu$ 求导给出对数核的展开，正整数次幂则只有有限项。绝对可和的余弦级数的系数由其和唯一确定。

Meijer G 函数由 Mellin–Barnes 竖直围道积分定义，是统一上述各类积分的通用记号。

#definition[Meijer G 函数][设 $0 <= m <= q$，$0 <= n <= p$，$a_1, dots, a_p$ 与 $b_1, dots, b_q$ 为复参数，$sigma in bb(R)$。定义
$ G_(p,q)^(m,n)(z | a ; b) = frac(1, 2 pi upright(i)) integral_(sigma - upright(i) infinity)^(sigma + upright(i) infinity) frac(product_(j=1)^m Gamma(b_j - s) product_(i=1)^n Gamma(1 - a_i + s), product_(j=m+1)^q Gamma(1 - b_j + s) product_(i=n+1)^p Gamma(a_i - s)) z^s dif s . $
]

#theorem[Meijer G 函数的典型化简][对 $z > 0$ 与实参数有
$ G_(0,2)^(2,0)(z | - ; b_0, b_1) = 2 z^((b_0+b_1)/2) K_(b_0-b_1)(2 sqrt(z)), quad G_(1,2)^(1,1)(z | 1 ; alpha, 0) = gamma(alpha, z) , $
其中 $gamma(alpha, z)$ 为下不完全 Gamma 函数；特别地 $G_(0,2)^(2,0)(z | - ; 1/2, 0) = sqrt(pi) e^(-2 sqrt(z))$，$G_(1,2)^(1,1)(z | 1 ; 1, 0) = 1 - e^(-z)$。]

#proof[沿竖直线用 Stirling 估计控制 Gamma 商在无穷远处的衰减，再把围道向左或向右平移并累加所越过的简单极点处的留数，所得超几何级数与已知的 Bessel 函数及不完全 Gamma 函数的展开逐项比较。]

Meijer G 函数在保持分块的参数置换下不变，并满足幂次平移恒等式 $G_(p,q)^(m,n)(z | a+c ; b+c) = z^c G_(p,q)^(m,n)(z | a ; b)$；最简单的情形是 $G_(0,1)^(1,0)(z | - ; b_0) = z^(b_0) e^(-z)$。其 Mellin 变换为 Gamma 乘积，由此得到 Erdélyi–Kober 型的截断幂积分
$ integral_0^T t^alpha G_(0,2)^(2,0)(t | - ; b_0, b_1) dif t = T^(1+alpha) G_(1,3)^(2,1)(T | -alpha ; b_0, b_1, -1-alpha) , $
以及 $G_(0,2)^(2,0)$ 与 $G_(1,3)^(2,1)$ 的 Mellin 卷积等于一个 $G_(3,3)^(2,3)$；收敛带之外极点分离失效，卷积积分不可积。幂加权下不完全 Gamma 函数的 Laplace 变换由 $G_(2,2)^(1,2)$ 给出，其 $alpha = 1$ 的情形化为 $log(1+z)$；另一族指数–Beta 型的 Mellin–Barnes 积分则可沿任意允许的竖直线化为 $(0, infinity)$ 上的正常积分。留数展开的一般形式有两种：向左平移围道得到 Slater 展开，把 $G_(p,p)^(p,0)(u)$ 在 $0 < u < 1$ 上表为有限个 ${}_p F_(p-1)$ 之和；向右平移则给出 $G_(4,4)^(4,1)$ 的右围道留数展开。同一套围道平移工具还可证明广义超几何函数 ${}_p F_q$ 的 Barnes–Mellin 积分表示，以及 Gamma–对数积分的 Mellin–Barnes 表示。
