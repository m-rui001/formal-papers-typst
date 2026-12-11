== 离散 Bessel 函数、双伽马函数与椭圆特殊函数

设 $n,t in bb(N)$，$c in bb(C)$。离散 Bessel 函数由有限三项式和给出。

#definition[离散 Bessel 函数][当 $n <= t$ 时令
$ I_n^c(t) = sum_(ell = 0)^floor((t-n)/2) frac(t!, ell! (t-2ell-n)! (n+ell)!) lr((c/2))^(2ell+n), quad J_n^c(t) = sum_(ell = 0)^floor((t-n)/2) (-1)^ell frac(t!, ell! (t-2ell-n)! (n+ell)!) lr((c/2))^(2ell+n), $
而当 $t < n$ 时二者均取 $0$。]

在光锥 $n <= t$ 之外两函数恒为零，而在对角线上 $I_n^c(n) = (c/2)^n$。参数反号给出 $I_n^{-c}(t) = (-1)^n I_n^c(t)$，Wick 旋转给出 $J_n^c(t) = (-i)^n I_n^{i c}(t)$，单位参数时有 $I_n^1(k) = 2^{-k} binom(2k, k-n)$（$n <= k$）。对实参数 $c >= 0$，$I_n^c(t)$ 非负，在光锥内且 $c > 0$ 时严格为正。

积分表示来自余弦幂的 Fourier 矩：
$ frac(1, 2pi) integral_{-pi}^{pi} (1 + alpha cos u)^k e^{i n u} dif u = I_n^alpha(k). $
由此得到整体包络估计 $norm(I_n^alpha(k)) <= (1 + norm(alpha))^k$ 与 $abs(J_n^c(t)) <= (sqrt(1+c^2))^t$。相邻阶与相邻时刻满足递推 $I_n^c(k+1) = I_n^c(k) + frac(c, 2)(I_{n-1}^c(k) + I_{n+1}^c(k))$（$n >= 1$）以及 $c(t+1)(J_{m-1}^c(t) + J_{m+1}^c(t)) = 2m J_m^c(t+1)$（$m >= 1$），由它们可推出四步差分约化与 $I$、$J$ 之间的连接恒等式。

#theorem[大时间平稳相位渐近][设 $c > 0$，并令 $theta = op("arccos")((1+c^2)^{-1/2}) in (0, pi/2)$。存在只依赖于 $c$ 的常数 $C > 0$，使得 $J_m^c(t)$ 与其平稳相位主项之差被 $C t^{-3/2} (1+c^2)^{t/2}$ 对 $m,t$ 一致控制。]

#proof[把 $J_m^c(t)$ 写成 $lr((1 + i c cos u))^t$ 的 Fourier 系数，在驻点 $u = plus.minus theta$ 附近用复高斯与四次相位逼近被积函数，在其外部用指数衰减估计控制余项。]

同一展开表明，四步差 $J_{2n}^c(t) - J_{2n+4}^c(t)$ 的主项相消，故在 $sqrt(t)(1+c^2)^{-t/2}$ 的归一化下当 $t -> infinity$ 时趋于 $0$。

#definition[Zamolodchikov 积分表示][设 $b > 0$，$Q = b + b^{-1}$。对 $0 < op("Re") z$ 令
$ op("log") Gamma_b(z) = integral_0^infinity frac(1, t) lr(( frac(e^{-z t} - e^{-Q t/2}, (1 - e^{-b t})(1 - e^{-t/b})) - frac(1, 2)(Q/2 - z)^2 e^{-t} + frac(z - Q/2, t) )) dif t. $
]

被积函数在 $(0, infinity)$ 上可积，故 $op("log") Gamma_b$ 在右半平面全纯，实参数时取实部即得实值版本。平移方程
$ op("log") Gamma_b(z) - op("log") Gamma_b(z+b) = log Gamma(b z) - frac(1, 2) log(2pi) + (1/2 - b z) log b $
给出 $Gamma_b(z) = Gamma_b(z+b) D_b(z)$，其中 $D_b(z) = (2pi)^{-1/2} Gamma(b z) b^{1/2 - b z}$。借此把 $Gamma_b$ 延拓为整个复平面上的亚纯函数，并有 $Gamma_{b^{-1}}(z) = Gamma_b(z)$，$Gamma_b(Q/2) = 1$，以及 $z Gamma_b(z) -> Gamma_b(Q)/(2pi)$（$z -> 0$）。

#theorem[双正弦函数与 Upsilon 函数][设 $b > 0$，$Q = b + b^{-1}$。令 $S_b(z) = Gamma_b(z) / Gamma_b(Q - z)$，$Upsilon_b(z) = (Gamma_b(z) Gamma_b(Q - z))^{-1}$。则 $Upsilon_b(Q - z) = Upsilon_b(z)$，$Upsilon_{b^{-1}}(z) = Upsilon_b(z)$，$Upsilon_b(Q/2) = 1$，且当 $b z in.not -bb(N)$ 时
$ Upsilon_b(z+b) = frac(Gamma(b z), Gamma(1 - b z)) b^{1 - 2 b z} Upsilon_b(z). $]

#proof[反射与对偶由 $Gamma_b$ 的对应恒等式直接得到；平移方程是把 $Gamma_b$ 的平移关系分别用于 $z$ 与 $Q - z$ 后相除。]

在带状域 $0 < op("Re") z < Q$ 内，$Upsilon_b(z)$ 等于其双曲正弦型被积函数之指数积分，并在实轴上严格为正；其零点落在格 $lr(\{-(m b + n b^{-1}) | m,n in bb(N)\})$ 上，而 $Upsilon_b'(0) = 2pi / Gamma_b(Q)^2$。当 $a/b$ 无理时，平移格 $lr(\{x_0 + m a - n b | m,n in bb(N)\})$ 在实轴上稠密；结合单调函数在稠密子集上与连续函数相等即处处相等这一延拓原理，可把许多等式从格点推广到整个区间。

#definition[修正 Jacobi theta 函数与椭圆阶乘][设 $norm(p) < 1$，令 $theta_p(a) = (a; p)_infinity (p/a; p)_infinity$。对 $k in bb(N)$ 定义 $(a; q, p)_k = product_(j=0)^(k-1) theta_p(a q^j)$。]

theta 函数满足反演 $theta_p(a^{-1}) = -a^{-1} theta_p(a)$、反射 $theta_p(p/a) = theta_p(a)$ 与整数平移律 $theta_p(p^k a) = (-1)^k p^{-k(k-1)/2} a^{-k} theta_p(a)$，其零点恰为 $p$ 的整数次幂，并满足 Weierstrass 三项加法公式。椭圆阶乘相应地满足加法律 $(a; q, p)_(m+n) = (a; q, p)_m (a q^m; q, p)_n$、反演律与精确的消失判据；$p = 0$ 时它退化为经典有限 $q$-Pochhammer 符号。借助未归一化的 Euler 裂项恒等式，可对 theta 商作统一的望远镜求和。

以此为基础，椭圆数 $[z]_{a,b;q,p}$ 与椭圆权 $W_{a,b;q,p}(k)$ 由 theta 乘积之比定义，满足基本加法递推与几何和 $sum_(k=0)^(n-1) W_{a,b;q,p}(k) = [n]_{a,b;q,p}$，并有二次差分关系。令 $p = 0$ 得 $a,b;q$-数，再令 $b -> 0$ 或 $a -> infinity$ 分别得到 $a;q$-数与 $(b;q)$-数，最终回到经典 $q$-数。

#theorem[椭圆函数的 theta 乘积刻画][设 $tau$ 满足 $op("Im") tau > 0$，$p = e^{2 pi i tau}$。复平面上以 $1$ 与 $tau$ 为周期的每个亚纯函数 $f$ 都可写成
$ f(x) = c frac(product_(i=1)^r theta_p(a_i e^{2 pi i x}), product_(i=1)^r theta_p(b_i e^{2 pi i x})), $
其中 $c in bb(C)$，$a_i, b_i != 0$ 且 $product_i a_i = product_i b_i$。]

#proof[取 $a_i$、$b_i$ 为 $f$ 的零点与极点在周期格下的代表，所得 theta 商与 $f$ 有相同的零点与极点；两者之商为双周期整函数，因而为常数。]

经 $x mapsto sigma x$ 换元即得一般加法格上的刻画，在乘法坐标 $q = e^{2 pi i sigma}$ 下则给出 Rosengren 的形式。

最后考虑 Legendre 曲线 $y^2 = x(x-1)(x-lambda)$。在割线平面 $bb(C) without [0, infinity)$ 上，第一类与第二类周期为
$ omega_1(lambda) = 2 integral_0^1 frac(dif t, sqrt(t(1-t)) sqrt(1 - t lambda)), quad Phi_1(lambda) = 2 lambda integral_0^1 frac(t dif t, sqrt(t(1-t)) sqrt(1 - t lambda)), $
而 $omega_2$、$Phi_2$ 由虚闭链上相应的积分给出。这些积分绝对可积，可逐项求导，并满足 Picard–Fuchs 方程。

#theorem[整体 Legendre 关系][在 $bb(C) without [0, infinity)$ 上恒有
$ omega_1(lambda) Phi_2(lambda) - omega_2(lambda) Phi_1(lambda) = 8 pi i. $]

#proof[Wronskian 沿 Picard–Fuchs 方程的演化表明该组合为常数；代入 $lambda = -1$ 处的精确值 $omega_1(-1) = Gamma(1/4) sqrt(pi) / Gamma(3/4)$ 与 $Phi_1(-1) = -4 Gamma(3/4) sqrt(pi) / Gamma(1/4)$ 即定出常数。]

周期之比由此给出线性无关判据。同一 Euler 方程技巧还给出 Clausen 平方公式：令 $H(z) = sum_(n=0)^infinity binom(2n, n)^3 (z/64)^n$，$theta = z dif/(dif z)$，则 $H$ 满足三阶正则奇点 Euler 方程
$ (1-z) theta^3 H = z lr((frac(3,2) theta^2 H + frac(3,4) theta H + frac(1,8) H)), $
并由二阶方程解的唯一性推出 $H(4x(1-x)) = lr([{}_2F_1(1/2, 1/2; 1; x)])^2$（$(1-sqrt(2))/2 < x < 1/2$）。于是 $H(4k^2(1-k^2)) = (2/pi)^2 K(k)^2$ 对 $k^2 < 1/2$ 成立，而当 $1/2 < k^2 < 1$ 时左端应换成互补模 $sqrt(1-k^2)$，这说明阈值是精确的。

完全椭圆积分还满足 2、3、5 阶模变换。2 阶情形体现为 Landen 变换，例如在奇异模 $k_2 = sqrt(2) - 1$ 处 $K(sqrt(1-k_2^2)) = sqrt(2) K(k_2)$；3 阶的 Jacobi 变换为
$ K lr((sqrt(frac(u(2+u)^3, (1+2u)^3)))) = (1+2u) K lr((sqrt(frac(u^3(2+u), 1+2u)))) quad (0 < u < 1), $
并有 $E$ 的对应形式；5 阶变换则在 $X_0(10)$ 上由有理根式参数给出。借助这些变换，$K(k) E(k)$ 在 $k_2$、$k_(15)$、$k_(5/3)$ 等奇异模处可化为 $K$ 的平方与 $pi$ 的闭式组合，并满足 Ramanujan–Guillera 型的乘子恒等式。
