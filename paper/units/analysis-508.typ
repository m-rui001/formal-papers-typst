== 指数积分、Ferrers 函数与指数 Takagi 函数

记 $gamma$ 为 Euler–Mascheroni 常数，并令
$ S(x) = sum_(n=0)^infinity frac((-1)^n x^(n+1), (n+1)(n+1)!) $。
这一整函数是全部指数积分的共同核心。

#definition[实指数积分][
对 $x > 0$，指数积分为 $ E_1(x) = integral_x^infinity frac(e^(-t), t) dif t $；
对 $x != 0$，Cauchy 主值指数积分为 $ "Ei"(x) = gamma + log abs(x) + S(x) $（在 $x = 0$ 处补定义为 $0$）；
主值对数积分为 $ "li"(x) = "Ei"(log x) $（$x > 0$，$x != 1$）；
互补指数积分为 $ "Ein"(x) = -S(-x) = integral_0^x frac(1 - e^(-t), t) dif t $。
]

对 $x > 0$ 有 $ E_1(x) = -gamma - log x + "Ein"(x) $，$ E_1'(x) = -frac(e^(-x), x) $，并且 $ 0 < E_1(x) <= frac(e^(-x), x) $；函数 $"Ei"$ 在 $x != 0$ 处的导数为 $frac(e^x, x)$，且 $"Ei"(-x) = -E_1(x)$。函数 $"li"$ 的导数为 $frac(1, log x)$，故它在 $(1, infinity)$ 上严格递增、在 $(0, 1)$ 上严格递减，并满足 $ frac("li"(x) log x, x) -> 1 $（$x -> infinity$）。Ramanujan 的加速级数给出
$ "li"(x) = gamma + log(log x) + sqrt(x) sum_(n=0)^infinity frac((-1)^n (log x)^(n+1), (n+1)! 2^n) sum_(k=0)^floor(n/2) frac(1, 2k+1) quad (x > 1) $，
同一级数也给出 $S$ 在全实轴上的表示。Euler–Gompertz 常数 $ delta = e E_1(1) = integral_0^infinity frac(e^(-t), 1+t) dif t $ 满足 $0 < delta < 1$。主值对数积分在 $(0, 1) union (1, infinity)$ 上有唯一零点，即 Ramanujan–Soldner 常数 $mu approx 1.4513$，并且对 $x > 1$ 有 $ "li"(x) = integral_mu^x frac(dif u, log u) $。DeTemple 的中点估计给出，对 $k >= 1$ 有
$ frac(1, 24(k+1)^2) < H_k - log lr((k + frac(1, 2))) - gamma < frac(1, 24 k^2) $，
从而 $0.577215 < gamma < 0.577216$。

在复平面上取主值对数。割平面 $bb(C) without (-infinity, 0]$ 上的指数积分 $ E_1(z) = -gamma - log z + S(z) $ 全纯，导数为 $-frac(e^(-z), z)$，沿割线上缘有 $ E_1(-x) = -"Ei"(x) - i pi $（$x > 0$），而在右半平面上它等于 $integral_1^infinity t^(-1) e^(-z t) dif t$。更一般地，对 $nu in bb(C)$ 与 $z != 0$ 令 $ E_nu(z) = z^(nu-1) Gamma(1-nu, z) $；对实参数 $a > 0$ 与任意复阶 $z$，令 $ E_z(a) = integral_1^infinity t^(-z) e^(-a t) dif t $，其定义积分绝对收敛，并在 $z = 1$ 时回到 $E_1(a)$。

#theorem[复阶指数积分的递推与 Kummer 表示][
对一切 $nu in bb(C)$ 与 $z != 0$ 有
$ z E_nu(z) + nu E_(nu+1)(z) = e^(-z) $；
对 $a > 0$，函数 $z mapsto E_z(a)$ 为整函数，满足 $ z E_(z+1)(a) + a E_z(a) = e^(-a) $ 与 Schwarz 反射 $overline(E_z(a)) = E_(bar(z))(a)$；若 $z$ 不是正整数，则
$ E_z(a) = Gamma(1-z) a^(z-1) - frac(e^(-a), 1-z) M(1, 2-z, a) $。
]

#proof[
递推关系由定义积分的分部积分得到；Kummer 表示则把 $integral_1^infinity$ 拆成 $integral_0^infinity$ 与 $integral_0^1$ 两段，前者由 Gamma 函数的 Laplace 表示给出 $Gamma(1-z) a^(z-1)$，后者经变量替换后识别为合流超几何函数 $M(1, 2-z, a)$。关于阶的全纯性与反射对称性由被积函数对 $z$ 的全纯性及积分号下求导得到。
]

当 $op("Re") z >= 0$ 时有 $ abs(E_z(a)) <= frac(e^(-a), a) $，在竖直线 $z = sigma + i tau$ 上还有 $E_z(a) = O((1 + abs(tau))^(-1))$。不完全 Gamma 函数 $Gamma(a, x) = integral_x^infinity t^(a-1) e^(-t) dif t$ 关于形状参数可微，并且
$ frac(partial, partial a) Gamma(a, x)|_(a=s) - log x Gamma(s, x) = integral_x^infinity log frac(t, x) t^(s-1) e^(-t) dif t >= 0 $。
当 $s = j >= 1$ 为整数时，此余项恰为 $ G_j(x) - Gamma(j)(log x + gamma - H_(j-1)) $，其中 $ G_j(x) = sum_(i=0)^infinity frac((-1)^i x^(j+i), i! (j+i)^2) $；在 $0 <= x <= 1$ 上，截断 $n$ 项后的余项绝对值不超过 $frac(x^(j+n), n! (j+n)^2)$，而当 $x -> infinity$ 时该余项为 $O(x^(j-1) e^(-x))$。特别地，$ frac(partial, partial a) Gamma(a, x)|_(a=1) - log x Gamma(1, x) = E_1(x) $。这些函数同时给出 Laplace 变换的闭式，例如
$ integral_0^infinity frac(e^(-mu x), x + beta) dif x = e^(beta mu) E_1(beta mu) $，
$ integral_0^infinity log(a + b x) e^(-mu x) dif x = frac(log a + e^(a mu / b) E_1(a mu / b), mu) $
（$mu, beta, a, b > 0$）。

设割平面为 $bb(C) without [1, infinity)$。正则化 Gauss 超几何函数在单位圆盘内由幂级数定义，并唯一地解析延拓到整个割平面，记作 $F_("cut")$。当 $op("Re") b > 0$ 且 $op("Re")(c-b) > 0$ 时，延拓由 Euler 的 Beta 积分表示给出：
$ F_("cut")(a, b; c; z) = frac(1, Gamma(b) Gamma(c-b)) integral_0^1 t^(b-1) (1-t)^(c-b-1) (1 - t z)^(-a) dif t $。
它满足 Gauss 方程
$ z(1-z) f''(z) + (c - (a+b+1) z) f'(z) - a b f(z) = 0 $
以及导数递推 $ f'(z) = a b F_("cut")(a+1, b+1; c+1; z) $。在单位圆上，若 $abs(w) = 1$、$w != 1$ 且 $op("Re")(c-a-b) > -1$，其部分和收敛到 $F_("cut")(a, b; c; w)$；这一条件是精确的，在 $a = b = c = 1$、$w = -1$ 处部分和发散。

#definition[Ferrers 函数][
在双割平面 $bb(C) without ((-infinity, -1] union [1, infinity))$ 上，第一类 Ferrers 函数定义为
$ "P"_(nu)^(mu)(x) = lr((frac(1+x, 1-x)))^(mu/2) F_("cut")(nu+1, -nu; 1-mu; frac(1-x, 2)) $。
]

它关于 $x$ 解析，关于次数 $nu$ 为整函数，并满足连带 Legendre 方程
$ (1-x^2) frac(d^2, dif x^2) "P"_(nu)^(mu)(x) - 2x frac(d, dif x) "P"_(nu)^(mu)(x) + lr((nu(nu+1) - frac(mu^2, 1-x^2))) "P"_(nu)^(mu)(x) = 0 $；
在 $x = 0$ 处有 $ "P"_(nu)^(mu)(0) = frac(sqrt(pi) 2^mu, Gamma(frac(1-nu-mu, 2)) Gamma(frac(2+nu-mu, 2))) $，而 $mu = 0$ 时它退化为 Legendre 函数。Gauss 的第二求和定理给出 $ F_("cut")(a, 1-a; c; 1/2) = frac(sqrt(pi) 2^(1-c), Gamma(frac(c+a, 2)) Gamma(frac(c+1-a, 2))) $，Kummer 在 $z = -1$ 处的求和公式则把 $F_("cut")(a, b; 1+a-b; -1)$ 表示为三个 Gamma 值之商（$1 + a/2$ 不是非正整数时）。

最后设 $d_bb(Z)(x)$ 为 $x$ 到最近整数的距离。对 $abs(r) < 1$，
$ Psi_r(x) = sum_(n=0)^infinity r^n d_bb(Z)(2^n x) $
在 $bb(R)$ 上一致收敛，所得函数连续、以 $1$ 为周期且关于 $1/2$ 对称，满足自相似方程 $ Psi_r(x) = d_bb(Z)(x) + r Psi_r(2x) $，并且是该方程的唯一有界解。尾项有几何估计 $ abs(Psi_r(x) - sum_(n<N) r^n d_bb(Z)(2^n x)) <= frac(abs(r)^N, 2(1-abs(r))) $，在二进点处级数实际上是有限的；此外 $ integral_0^1 Psi_r(t) dif t = frac(1, 4(1-r)) $，而 $r = 1/4$ 时它在 $[0, 1]$ 上等于抛物线 $2x(1-x)$。取参数 $r = 2^(-q)$ 即得经典 Takagi 函数 $T_q$（相差因子 $2$），$r = 1/2$ 时为经典 Takagi 曲线。其正则性随参数分为两个区域：$abs(r) < 1/2$ 时 $Psi_r$ 全局 Lipschitz，Lipschitz 常数为 $(1 - 2abs(r))^(-1)$，图像映射为双 Lipschitz；$1/2 < r < 1$ 时它是 $alpha$-Hölder 连续的，其中 $alpha = -frac(log r, log 2)$。

#theorem[指数 Takagi 图像的盒维数][
设 $0 <= r < 1$，$G_r$ 为 $Psi_r$ 在 $[0, 1]$ 上的图像。则 $G_r$ 的上、下盒计数维数相等，且
$ dim_B G_r = cases(1 & "若" 0 <= r <= 1/2, 2 + frac(log r, log 2) & "若" 1/2 < r < 1) $。
又 $1 <= dim_H G_r <= dim_B G_r$，故 $0 <= r <= 1/2$ 时 $dim_H G_r = 1$。
]

#proof[
把 $Psi_r$ 的增量分解为前 $m$ 项的线性增量与尾项的振荡：前 $m$ 项的斜率由 $sum_(n<m) (2 abs(r))^n$ 控制，尾项由几何级数控制为 $abs(r)^m/(1-abs(r))$。当 $abs(r) < 1/2$ 时令 $m -> infinity$ 得全局 Lipschitz 性，图像的盒维数为 $1$；当 $1/2 < r < 1$ 时，尺度 $2^(-m)$ 上所需方格数与 $2^m (2r)^m$ 同阶，给出维数 $2 + log r / log 2$。临界情形 $r = 1/2$ 由二进中点处的二阶差分恒等式 $r^(m-1)/2$ 直接计数，仍得维数 $1$。
]
