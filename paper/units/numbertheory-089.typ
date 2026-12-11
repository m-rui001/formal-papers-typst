== 半整权模形式、Jacobi Θ 函数与 Appell–Lerch 级数

Jacobi Θ 函数把模形式、无穷乘积与格点高斯和连在一起。设 $tau$ 位于上半平面，$z in bb(C)$，令
$ theta(z, tau) = sum_(n in bb(Z)) e^(2 pi i n z + pi i n^2 tau) . $
实变量情形取 $x > 0$，记
$ theta_3 (x) = sum_(n in bb(Z)) e^(- pi n^2 x) , quad theta_4 (x) = sum_(n in bb(Z)) (-1)^n e^(- pi n^2 x) , quad theta_2 (x) = sum_(n in bb(Z)) e^(- pi (n + 1/2)^2 x) , $
并令 $psi(x) = sum_(n >= 0) e^(- pi (n+1)^2 x)$，于是 $theta_3 (x) = 1 + 2 psi(x)$。

#theorem[Jacobi 三重积][
设 $abs(x) < 1$、$y != 0$，则
$ product_(m = 0)^infinity (1 - x^(2(m+1)))(1 + x^(2m+1) y^2)(1 + x^(2m+1) y^(-2)) = sum_(n in bb(Z)) x^(n^2) y^(2n) . $
在上半平面上取 $x = e^(pi i tau)$、$y = e^(pi i z)$，即得 $theta$ 的无穷乘积展开；再取特殊值便分别得到 Euler 五边形数定理 $sum_(n in bb(Z)) (-1)^n q^(n(3n-1)/2) = product_(n >= 1) (1 - q^n)$ 与 Gauss 三角数恒等式。
]
#proof[
把 $theta$ 平移到其零点处，用四分之一周期倍元恒等式 $theta(1/4, tau) = theta(1/2, 4 tau)$ 定出比例常数，余下的等式由比较 Fourier 系数得到。
]

#theorem[零点轨迹与单零点][
设 $op("Im") tau > 0$。则 $theta(z, tau) = 0$ 当且仅当 $z + (1 + tau)/2 in bb(Z) tau + bb(Z)$，并且每个零点都是单零点；特别地 $theta'(-(1+tau)/2, tau) != 0$。
]
#proof[
逐项积分给出 $integral_0^1 theta(x, tau) dif x = 1$，故 $theta$ 不恒为零；由平移后的乘积展开读出零点，再在零点处求导验明导数非零。
]

四个带半整数特征的 Θ 函数 $theta_(a b) (tau, z)$（$a, b in lr(\{0, 1\})$）由 $theta$ 经平移与乘以指数因子得到。它们满足 $2$-同源公式
$ theta_(00)(tau, z) theta_(01)(tau, z) = frac(eta(tau)^2, eta(2 tau)) theta_(01)(2 tau, 2 z) $
以及模变换 $theta_(00)(tau + 1, z) = theta_(01)(tau, z)$、$theta_(00)(-1/tau, z/tau) = (-i tau)^(1/2) e^(pi i z^2 / tau) theta_(00)(tau, z)$。三重积还给出 $theta_(11)'(tau, 0) = - 2 pi eta(tau)^3$，而对数导数在竖直带内可展开为余切项与一个绝对收敛的 Fourier 级数，并满足 Jacobi–Weierstrass 四项加法公式。

#definition[半整权尖点形式][
设 $N, k$ 为正整数，$f$ 为上半平面上的全纯函数。若对每个 $gamma = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 有
$ f(gamma z) = j(gamma, z)^(2k+1) f(z) , quad j(gamma, z) = frac(c, d) epsilon_d^(-1) (c z + d)^(1/2) , $
其中 Kronecker 符号 $op("Kron")(c, d)$ 与 $epsilon_d$ 按 $d$ 模 $4$ 的剩余类取值（余 $1$ 时 $epsilon_d = 1$，余 $3$ 时 $epsilon_d = i$，$d$ 为偶数时 $epsilon_d = 0$），并且 $f$ 在 $Gamma_0 (4N)$ 的每个尖点处消失，则称 $f$ 为权 $k + 1/2$、级 $4N$ 的尖点形式。在任一尖点处它都有以 $e^(2 pi i z/(8N))$ 为变量的展开，且常数项为零。
]

#theorem[Fourier 系数的估计][
设 $f$ 为权 $k + 1/2$、级 $4N$ 的尖点形式，$a_n (f)$ 为其在尖点 $infinity$ 处的第 $n$ 个 Fourier 系数。则存在常数 $A, C > 0$，使得对一切 $z$ 与 $M >= 1$ 有
$ abs(f(z)) <= frac(A, (op("Im") z)^(k/2 + 1/4)) , quad sum_(n <= M) abs(a_n (f))^2 <= C M^(k + 1/2) , quad abs(a_n (f)) <= C n^(k/2 + 1/4) . $
]
#proof[
尖点处的展开绝对收敛且常数项为零，由 Petersson 内积的平方可积性得到平均平方界，再经部分求和推出单个系数的界。
]

#theorem[Poisson 求和与四元恒等式][
对 $x > 0$ 有 $theta_3 (1/x) = sqrt(x) theta_3 (x)$ 与 $theta_2 (x)^4 + theta_4 (x)^4 = theta_3 (x)^4$。更一般地，令 $theta (X; Y) = sum_(n in bb(Z)) e^(- pi n^2 X) cos(2 pi n Y)$，则
$ theta (X; Y) = X^(-1/2) sum_(n in bb(Z)) e^(- pi (n - Y)^2 / X) > 0 , $
并且 $partial_Y theta (X; Y)$ 在 $sin(2 pi Y) > 0$ 时为负。
]
#proof[
第一个等式是 Poisson 求和公式，右端的正性由此直接可见；四元恒等式由三重积取特殊值得到，导数的符号则由两端分别用 Fourier 展开与 Poisson 展开作界得到。
]

实 Θ 函数与 $zeta$ 函数由 Mellin 变换相连：当 $op("Re") s > 1$ 时
$ integral_0^infinity x^(s/2 - 1) psi(x) dif x = Lambda(s) = pi^(-s/2) Gamma(s/2) zeta(s) , $
而折叠积分 $integral_1^infinity (x^(s/2 - 1) + x^((1-s)/2 - 1)) psi(x) dif x$ 给出 $Lambda_0$ 的整函数表示。算术–几何平均恒等式 $"AGM"(theta_3 (x)^2, theta_4 (x)^2) = 1$ 给出双纽线值 $theta_3 (1) = frac(Gamma(1/4), sqrt(2) pi^(3/4))$，以及 $sum_(n in bb(Z)) n^2 e^(- pi n^2) = frac(theta_3 (1), 4 pi)$。

#theorem[格 Θ 函数的极小性][
对 $alpha > 0$ 与上半平面中的 $z$，令
$ theta(alpha; z) = sum_((m, n) in bb(Z)^2) e^(- pi alpha abs(m z + n)^2 / op("Im") z) , quad z_0 = frac(1, 2) + i frac(sqrt(3), 2) . $
则 $theta(alpha; z_0) <= theta(alpha; z)$，且等号成立当且仅当 $z$ 或 $- overline(z)$ 落在 $z_0$ 的模群轨道中。
]
#proof[
把格 Θ 函数按一个周期方向求和化为 Jacobi Θ 级数，再利用 $theta_3$ 的严格递减性以及基本域上水平、竖直方向的单调性；六角点由对称性是唯一的临界点。
]

Appell–Lerch 型 mock Θ 级数由
$ Phi_1 (tau, z_1, z_2, t; m, s) = e^(- 2 pi i m t) sum_(j in bb(Z)) frac(e^(2 pi i (m j (z_1 + z_2) + s z_1) + 2 pi i (m j^2 + s j) tau), 1 - e^(2 pi i (z_1 + j tau))) $
及其伴随级数之差给出。把分母换成平方得到高阶版本，它与前者由差分恒等式相连。这些级数在避开格点极点的区域上具有整数平移、变量交换与反号对称性，并满足模 $T$ 与 $S$ 变换；Zwegers 的非全纯修正给出模完备化，在 $m = 1$ 且 $s$ 为整数时修正项消失，完备化化为 Dedekind $eta$ 函数与 Jacobi Θ 函数的商。

形式幂级数一侧，令 $f_m (X) = product_(n >= 1) (1 - X^(m n))$。Frobenius 同余给出模 $p$ 时的 $f(X)^p = f(X^p)$ 与模 $p^k$ 时的 $f_m^(p^k) = f_(m p)^(p^(k-1))$。$eta$ 商的 $2$-剖分形如
$ frac(1, f_1^2) = frac(f_8^5, f_2^5 f_(16)^2) + 2 X frac(f_4^2 f_(16)^2, f_2^5 f_8) , $
其余各次幂的剖分形式相同，并由此得到 Ramanujan 恒等式 $phi(X)^2 = phi(X^2)^2 + 4 X Psi(X^4)^2$。超 Virasoro 真空特征式的奇数阶矩由椭圆对称性消失，其二阶矩在尖点 $1/2$ 处有乘积型恒等式，而对数导数给出系数的递推 $n a_n = sum_(d = 1)^n c_A (d) a_(n - d)$，其中 $a_n$ 为相应级数的第 $n$ 项系数，$c_A (d)$ 由 $d$ 的按奇偶分组的除数和给出。
