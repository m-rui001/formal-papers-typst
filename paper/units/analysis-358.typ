== Radon 变换、切片对偶与反演

设 $omega$ 为 $bb(R)^n$ 中的单位向量，$H_omega = (bb(R) omega)^perp$ 为与它垂直的超平面。映射 $(s, y) mapsto s omega + y$ 是 $bb(R) times H_omega$ 到 $bb(R)^n$ 的线性等距同构，并保持 Lebesgue 测度，故可积函数满足切片分解
$ integral_(bb(R)^n) f(x) dif x = integral_(bb(R)) integral_(H_omega) f(s omega + y) dif y dif s . $

#definition[超平面 Radon 变换][对可积函数 $f : bb(R)^n -> bb(C)$，令
$ R f(omega, s) = integral_(H_omega) f(s omega + y) dif y, quad omega in bb(S)^(n-1), quad s in bb(R). $
这是 $f$ 在超平面 $lr(\{ x | chevron.l x, omega chevron.r = s \})$ 上关于 $(n-1)$ 维 Lebesgue 测度的积分。]

记 $cal(F) f(xi) = integral_(bb(R)^n) f(x) e^(-i chevron.l x, xi chevron.r) dif x$。切片分解立即给出如下基本对偶。

#theorem[投影切片定理][若 $f in L^1(bb(R)^n)$，则对每个单位向量 $omega$ 与每个 $eta in bb(R)$，
$ cal(F)(s mapsto R f(omega, s))(eta) = cal(F) f(eta omega). $]
#proof[将 $cal(F) f(eta omega)$ 按 $bb(R) times H_omega$ 的切片分解展开，再对 $y$ 作平移即得。]

若一个 $L^1(bb(R))$ 函数在有界区间外几乎处处为零，则其 Fourier 变换在任一非空开区间上消失即恒为零；结合 $L^1$ Fourier 变换的唯一性可知，$R f$ 在所有方向上恒为零时 $f$ 几乎处处为零。

在平面中，记 $omega(theta) = (cos theta, sin theta)$，$omega^perp(theta) = (-sin theta, cos theta)$，并以 $gamma_(theta, p)(s) = p omega(theta) + s omega^perp(theta)$ 参数化法向角为 $theta$、有向距离为 $p$ 的直线。平面 Radon 变换为 $cal(R) f(theta, p) = integral_(bb(R)) f(gamma_(theta, p)(s)) dif s$，其中 $s$ 是弧长参数。它满足对径对称 $cal(R) f(theta + pi, -p) = cal(R) f(theta, p)$；若 $g$ 与旋转平移 $T_(x_0, y_0, phi)$ 复合，则 Radon 变换在 $(theta, p)$ 处的值等于 $cal(R) g(theta - phi, p - x_0 cos theta - y_0 sin theta)$。若 $f(x, y) = g(x^2 + y^2)$，则 $cal(R) f(theta, p) = cal(A) g(p)$，其中 $cal(A) g(p) = integral_(bb(R)) g(p^2 + s^2) dif s$ 是 Abel 投影。

奇核 $K(r, s) = (r^2 - s^2)^(-1/2)$ 是这些径向积分的来源：代换 $s = r sin theta$ 给出
$ integral_0^r s^m K(r, s) dif s = r^m integral_0^(pi/2) (sin theta)^m dif theta, $
特别地 $integral_0^r K(r, s) dif s = pi / 2$，且 $s mapsto K(r, s)$ 在 $[0, r]$ 上可积。在 $bb(R)^n$ 中反复使用 Euler Beta 积分，可把迭代的 Abel–Funk 核化为 $(t^2 - s^2)^(n-3)$ 的常数倍，这是奇数维反演公式的出发点。

#example[椭圆、矩形与圆盘][设 $a, b > 0$，$E_(a, b) = lr(\{ (x, y) | x^2 / a^2 + y^2 / b^2 <= 1 \})$，$D_(a, b)(theta) = b^2 sin^2 theta + a^2 cos^2 theta$。则
$ cal(R) bold(1)_(E_(a, b))(theta, t) = cases(2 a b sqrt(D_(a, b)(theta) - t^2) / D_(a, b)(theta) & "若" t^2 <= D_(a, b)(theta), 0 & "否则") $
圆 $b = a$ 时它化为 $2 sqrt(a^2 - t^2)$。对中心矩形 $Q_(a, b) = lr(\{ (x, y) | abs(x) <= a and abs(y) <= b \})$，直线与之相交当且仅当 $abs(p) <= a abs(cos theta) + b abs(sin theta)$，此时 Radon 变换等于两个半平面约束所给交区间的长度；开单位圆盘的弦剖面为 $2 sqrt(1 - s^2)$。对径向 Gaussian $f_a(x, y) = e^(-a(x^2 + y^2))$（$a > 0$），有 $cal(R) f_a(theta, p) = sqrt(pi / a) e^(-a p^2)$，从而 $f_a(x, y) = (a / pi) cal(R) f_a(0, x) cal(R) f_a(0, y)$。]

一般情形是仿射 $d$-平面 $xi = sigma + x''$ 的 Radon 变换 $cal(R)_d f(xi) = integral_sigma f(y + x'') dif y$，其中方向子空间 $sigma$ 为 $d$ 维，$x'' in sigma^perp$。它对线性等距、平移与伸缩协变，当 $d = n - 1$ 时即超平面 Radon 变换。Grassmann 流形 $G(n, d)$ 上赋 $O(n)$ 不变概率测度，对偶变换为
$ cal(R)_d^* phi(x) = integral_(G(n, d)) phi(sigma + "proj"_(sigma^perp) x) dif sigma . $

#theorem[$d$-平面正规算子][设 $0 < d < n$，$f$ 为 $bb(R)^n$ 上连续紧支函数。则
$ cal(R)_d^* cal(R)_d f(x) = (omega_(d-1) / omega_(n-1)) integral_(bb(R)^n) f(x - y) norm(y)^(-(n - d)) dif y, $
其中 $omega_k$ 是 $bb(R)^(k+1)$ 中单位球的体积。特别地，若 $f in C_c^infinity$，则 $cal(R)_d^* cal(R)_d f in C^infinity$；若 $cal(R)_d f$ 在所有与集合 $U$ 相交的仿射 $d$-平面上为零，则 $cal(R)_d^* cal(R)_d f$ 在 $U$ 上为零；$cal(R)_d f$ 在所有仿射 $d$-平面上为零时 $f$ 恒为零。]
#proof[把 $cal(R)_d^* cal(R)_d f(x)$ 写成在 $G(n, d)$ 与 $sigma$ 上的二重积分并交换积分次序，再用 $O(n)$ 不变概率测度的唯一性把内层积分化为 $norm(y)^(-(n - d))$ 的常数倍。]

#corollary[平面正规算子与圆盘上的 $L^2$ 估计][在 $bb(R)^2$ 上有 $cal(R)^* cal(R) f = 4 pi (-Delta)^(-1/2) f$，其中右端是核为 $norm(x - y)^(-1)$ 的 Riesz 位势，径向 Gaussian 满足其全部假设。限制到开单位圆盘 $bb(D)$，$cal(R)_bb(D)$ 是从 $L^2(bb(D))$ 到 $L^2(bb(S)^1 times bb(R), mu)$ 的有界线性算子，其中 $mu$ 是球面测度与 $(1 - s^2)^(-1/2) dif s$ 的乘积，其范数不超过 $sqrt(4 pi)$。]

球谐函数给出切片公式的另一形式。设 $Y$ 为 $bb(S)^(n-1)$ 上 $l$ 次球谐函数，$f_(l, Y)(r) = integral_(bb(S)^(n-1)) f(r theta) Y(theta) dif sigma(theta)$ 为径向投影系数；则紧支连续函数 $f$ 的 Radon 变换在方向 $omega$ 处的切片是 $Y(omega)$ 与一个只含 $f_(l, Y)$ 及归一化 Gegenbauer 多项式 $P_l^((n))$ 的径向积分之积。这些多项式满足统一的 Rodrigues 公式 $(1 - x^2)^((n-3)/2) P_l^((n))(x) = K (dif^l)/(dif x^l) (1 - x^2)^(l + (n-3)/2)$（$K != 0$）与 $P_l^((n))(1) = 1$；若所有球谐径向系数都为零，则连续函数恒为零。相应的球面 Funk–Hecke 带状乘子是 Legendre 矩 $cal(F)_n(psi) = integral_(-1)^1 psi(t) P_n(t) dif t$，偶数次数时它对奇函数取零。

滤波反投影所需的角向展开依赖第一类 Bessel 函数：Jacobi–Anger 积分 $integral_(-pi)^pi e^(i n theta) e^(i x cos theta) dif theta = 2 pi i^n J_n(x)$ 给出 $abs(J_n(x)) <= 1$；$J_0$ 的正零点可排成严格递增序列 $j_(0, 1) < j_(0, 2) < dots$，全为单零点且趋于无穷，每个区间 $[a, a + pi]$（$a > 0$）至少含一个零点。

最后，对集合 $K subset bb(R)^n$ 的截面体积 $A_K(xi, t) = "vol"_(n-1)(lr(\{ y in H_xi | t xi + y in K \}))$，当 $K$ 紧且 $norm(xi) = 1$ 时有矩恒等式
$ integral_(bb(R)) A_K(xi, t) t^k dif t = integral_K chevron.l x, xi chevron.r^k dif x . $
奇数维时单位球的截面体积在 $[-1, 1]$ 上是 $n - 1$ 次多项式，一般维数下其平方是 $2(n-1)$ 次多项式，仿射椭球的情形阶数为 $2$。
