== 特殊函数：贝塞尔函数、欧拉积分与多重对数

第一类贝塞尔函数 $J_nu$ 由整因子给出：$J_nu(r) = (r/2)^nu Phi_nu(r^2)$，其中 $Phi_nu$ 是由正则化超几何级数给出的实解析整函数。于是 $J_nu$ 在正半轴上光滑，$sqrt(r) J_nu(r)$ 满足 Liouville 标准形方程，并在每个长为 $sqrt(2) pi$ 的区间上由 Sturm–Picone 比较发生振荡。第二类贝塞尔函数 $Y_nu$ 在正半轴上同样光滑，与 $J_nu$ 满足 Lommel 关系 $J_nu(x) Y_(nu+1)(x) - J_(nu+1)(x) Y_nu(x) = -2/(pi x)$，且满足同一 Bessel 方程。记 $D$ 为对自变量的求导。

#definition[正零点与规范整因子][
对 $nu > -1$，把 $J_nu$ 的正零点递增排列为 $j_(nu,1) < j_(nu,2) < dots$。规范整函数 $F_nu(w) = "Gamma"(nu+1) Phi_nu(w)$ 满足 $F_nu(0) = 1$ 与
$ w D^2 F_nu(w) + (nu+1) D F_nu(w) + frac(1, 4) F_nu(w) = 0 $。
]

#theorem[零点的交错、界与渐近][
设 $nu > -1$。正零点皆为单零点，$j_(nu,m) -> infinity$，且相邻阶的零点严格交错：$j_(nu,m) < j_(nu+1,m) < j_(nu,m+1)$。记 $beta_(nu,m) = (m + nu/2 - 1/4) pi$，则存在 $C >= 0$ 使 $abs(j_(nu,m) - beta_(nu,m)) <= C/m$，特别地 $j_(nu,m)/(m pi) -> 1$ 且相邻零点间距趋于 $pi$。此外
$ sqrt((m - 1/4)^2 + nu^2) <= j_(nu,m), quad j_(nu,1)^2 < 2 (nu+1)(nu+3), quad j_(nu,m+1) - j_(nu,m) >= pi quad (nu >= 1/2) $。
]

#proof[
比较定理给出零点的存在性、间隔下界以及 $j_(nu,m) -> infinity$；升降阶递推给出交错；首零点的上界来自加权 Rayleigh 商与 Picone 微分不等式；渐近式由相位展开得到。
]

零点理论进一步给出精确的乘法结构。

#theorem[Hadamard 乘积与 Rayleigh 和][
设 $nu > -1$。$F_nu$ 的增长阶不超过 $1/2$，其零点恰为 $j_(nu,k+1)^2$（$k >= 0$）且全为单零点，并且
$ F_nu(w) = product_(k=0)^infinity lr(( 1 - frac(w, j_(nu,k+1)^2) )) $。
在零点之外 $frac(D F_nu, F_nu)(w) = - sum_(k=0)^infinity frac(1, j_(nu,k+1)^2 - w)$。若 $sigma_n(nu) = sum_(k=0)^infinity j_(nu,k+1)^(-2n)$，则 $sigma_1(nu) = frac(1, 4(nu+1))$，$sigma_2(nu) = frac(1, 16 (nu+1)^2 (nu+2))$，且对 $n >= 2$ 有
$ sigma_n(nu) = frac(1, n + nu) sum_(m=1)^(n-1) sigma_m(nu) sigma_(n-m)(nu) $。
]

#proof[
增长阶估计保证零点平方的倒数幂级数收敛，于是 Hadamard 因子分解给出零亏格乘积；对数求导后比较原点处的幂级数系数，即得各 Rayleigh 和及其递推。
]

令 $g_nu(t) = 2^(-nu) Phi_nu(t^2)$，它是 $bb(R)$ 上的光滑函数，在正半轴上等于 $t^(-nu) J_nu(t)$。分部积分给出径向能量恒等式
$ integral_0^s (D g_nu(t))^2 t^(2nu+1) dif t = integral_0^s J_nu(t)^2 t dif t - s J_nu(s) J_(nu+1)(s) $。
由于 $J_nu$ 在 $(0, j_(nu,1))$ 上为正而 $J_(nu+1)$ 在 $[0, j_(nu,1)]$ 上非负，得到 Filonov–Bessel 不等式 $integral_0^s (D g_nu(t))^2 t^(2nu+1) dif t <= integral_0^s J_nu(t)^2 t dif t$（$0 <= s <= j_(nu,1)$），并在 $s = j_(nu,1)$ 取等；越过首零点后该不等式失效。特别地 $2 < j_(0,1) < 5/2$，且 $j_(0,1)$ 是所有自然数阶正零点中的最小者。

#theorem[Watson 最速下降积分与 Kapteyn 界][
设 $0 < rho <= 1$，并令
$ Psi(theta.alt, rho) = log frac(theta.alt + sqrt(theta.alt^2 - rho^2 (sin theta.alt)^2), rho sin theta.alt) - frac(cos theta.alt, sin theta.alt) sqrt(theta.alt^2 - rho^2 (sin theta.alt)^2) $，
$ Psi_0(rho) = "arcosh"(rho^(-1)) - sqrt(1 - rho^2) $。
则对整数 $n >= 1$ 有
$ J_n(n rho) = frac(1, pi) integral_0^pi exp(-n Psi(theta.alt, rho)) dif theta.alt $；
对任意整数 $n != 0$ 与 $abs(x) <= abs(n)$ 有 $abs(J_n(x)) <= exp(-abs(n) Psi_0(abs(x)/abs(n)))$。
]

#proof[
指数 $Psi$ 关于 $theta.alt$ 严格递增、关于 $rho$ 严格递减，且当 $theta.alt -> 0^+$ 时趋于 $Psi_0(rho)$。把 $J_n$ 的积分表示写成鞍点形式即得第一式，再对被积函数逐点估计得到 Kapteyn 界。
]

于是 $J_n(n rho) < exp(-n Psi_0(rho))$，并且 $J_n(n rho) < 1/2$ 对 $n >= 1$、$0 < rho <= 1$ 一致成立；固定 $x$ 时 $abs(J_n(x)) -> 0$（$abs(n) -> infinity$）。此外，对 $mu >= -1/2$ 与 $x > 0$ 有 $abs(J_mu(x)) <= (x/2)^mu / "Gamma"(mu+1)$；存在绝对常数 $C$ 使 $abs(J_nu(x)) <= C nu^(-1/3)$（$nu >= 1$）以及 $abs(J_nu(x)) <= C (x^2 - nu^2)^(-1/4)$（$1 <= nu < x$）。Sonin–Pólya 型估计给出 $abs(Y_nu(x)) <= C x^(-1/2)$（$x >= 1$）与 $c x^(-1) <= J_nu(x)^2 + Y_nu(x)^2 <= C x^(-1)$。乘积与卷积方面有 Watson 乘积公式
$ J_alpha(z) J_beta(z) = frac(2, pi) integral_0^(pi/2) J_(alpha+beta)(2 z cos theta) cos((alpha - beta) theta) dif theta $
与 Kapteyn 卷积 $integral_0^t J_1(tau) sin(t - tau) dif tau = sin t - t J_0(t)$。线性相位圆积分给出 $frac(1, 2 pi) integral_(-pi)^pi exp(a cos x + b sin x) dif x = I_0(sqrt(a^2 + b^2))$；移位 Bessel–Fourier 级数绝对收敛，在 $xi = 0$ 时化为 Jacobi–Anger 恒等式 $sum_(n in bb(Z)) e^(i n alpha) i^(-abs(n)) J_(abs(n))(z) = exp(-i z cos alpha)$。

#theorem[Cauchy–Beta 积分与 Borwein 积分][
若 $op("Re")(s_1 + s_2) < -1$，则
$ integral_(-infinity)^infinity (1 + i t)^(s_1) (1 - i t)^(s_2) dif t = frac(pi 2^(s_1 + s_2 + 2) "Gamma"(-s_1 - s_2 - 1), "Gamma"(-s_1) "Gamma"(-s_2)) $。
对 $op("Re") a > -1$ 有
$ integral_(-pi/2)^(pi/2) (cos theta)^a e^(i b theta) dif theta = frac(pi 2^(-a) "Gamma"(a + 1), "Gamma"((a + b)/2 + 1) "Gamma"((a - b)/2 + 1)) $。
又设 $a_1, dots, a_n > 0$，对 $sigma in lr(\{ plus.minus 1 \})^n$ 记 $lambda_sigma = sum_(j=1)^n sigma_j a_j$、$epsilon_sigma = product_(j=1)^n sigma_j$，则
$ lim_(R -> infinity) integral_(-R)^R product_(j=1)^n "sinc"(a_j x) dif x = frac(pi, 2^(n-1) (n-1)! product_(j=1)^n a_j) sum_(lambda_sigma > 0) epsilon_sigma lambda_sigma^(n-1) $。
]

#proof[
Cauchy–Beta 积分由标准代换归结为 Beta 函数。Borwein 积分先把正弦乘积展开为带符号的指数和，再用半圆围道把留数集中到原点；低于 $n-1$ 次的带符号幂和因翻转任一坐标而消失。
]

相应的秩一 Cauchy–Beta 核 $c(z, nu) = frac(pi 2^(2 - 2z) "Gamma"(2z - 1), "Gamma"(z + nu) "Gamma"(z - nu))$ 在 $op("Re") z > 1/2$ 时具有全直线积分表示与 $(0, 1)$ 上的 Mellin–Chebyshev 表示，$nu = 0$ 时由 Legendre 倍元公式化为 $sqrt(pi) "Gamma"(z - 1/2)/"Gamma"(z)$。欧拉 Beta 函数则由无穷乘积给出：
$ B(x, y) = frac(x + y, x y) product_(k=1)^infinity frac(1 + (x + y)/k, (1 + x/k)(1 + y/k)) $，
其中参数不取非正整数且 $x + y != 0$；倍元公式与去点乘积是其特例。其参数导数由双伽马函数表示：$frac(partial, partial x) log B(x, y) = psi(x) - psi(x + y)$，$psi^((1))(x) > 1/x$，且 $psi(2x) = frac(1, 2) (psi(x) + psi(x + 1/2)) + log 2$。对数矩积分 $integral_0^1 t^(p-1) log(1 - t) dif t = -frac(psi(p + 1) + gamma, p)$ 及其二次、移位变体同样由 $psi$ 与 $psi^((1))$ 给出。

#corollary[多重对数、Clausen 函数与 Catalan 常数][
实权多对数在 $y < 1$ 时由 $op("Li")_s(y) = frac(y, "Gamma"(s)) integral_0^infinity frac(x^(s-1), e^x - y) dif x$ 给出，在 $(-1, 1)$ 上等于 Dirichlet 级数 $sum_(n=0)^infinity y^(n+1)/(n+1)^s$；当 $s > 1$ 时 $op("Li")_s(1) = zeta(s)$，且 $y D op("Li")_s(y) = op("Li")_(s-1)(y)$。多重 Clausen 函数按权的奇偶取 $op("Li")_s(e^(i theta))$ 的虚部或实部。二阶 Clausen 函数满足 $op("Cl")_2(pi/2) = G$，其中 $G = sum_(n=0)^infinity frac((-1)^n, (2n+1)^2)$，并且
$ sum_(j=0)^(m-1) op("Cl")_2(theta + frac(2 pi j, m)) = frac(1, m) op("Cl")_2(m theta) $。
]

Catalan 常数还满足 $psi^((1))(1/4) - psi^((1))(3/4) = 16 G$ 与 $integral_0^1 frac(- log x, x^2 + 1) dif x = integral_0^1 frac(arctan x, x) dif x = G$。其余专题沿同一精神展开：Chebyshev 多项式满足无除法导数递推 $n frac(d, dif x) T_(n+2) - (n+2) frac(d, dif x) T_n = 2 n (n+2) T_(n+1)$，单位圆盘上的 Herglotz–Schwarz 矩恒等式把边界数据 $T_k$ 映为 $i zeta^k$；规范中心二项式系数 $c_m = binom(2m, m)/4^m$ 严格递减，满足 Wallis 界 $frac(1, 2 sqrt(m)) <= c_m <= frac(1, sqrt(2m+1))$，而 $sum_(m=0)^infinity abs(binom(1/2, m)) = 2$；左 Caputo 分数阶导数在 $0 < alpha < 1$ 时满足 Alikhanov–Luchko 极值不等式，阶数趋于整数 $m$ 时收敛到 $m$ 阶导数；双合流 Heun 级数在 $alpha + n + 1 != 0$ 时为整函数并解
$ z D^2 H + (1 + alpha - beta z - 2 z^2) D H + lr(( (gamma - alpha - 2) z - frac(delta + (1 + alpha) beta, 2) )) H = 0 $，
在 $beta = delta = 0$ 时退化为 Kummer 函数；以 2 为底的迭代指数塔与其迭代对数在阈值之上互为反函数。
