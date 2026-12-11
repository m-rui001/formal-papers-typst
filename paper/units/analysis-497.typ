== 单位圆盘上的 Zernike 多项式与球带超球多项式

设 $P_k^((alpha, beta))$ 为 Jacobi 多项式。对 $n, m in bb(N)$，若 $m <= n$ 且 $n - m$ 为偶数，则径向 Zernike 多项式为
$ R_n^m (X) = X^m P_((n - m) / 2)^((0, m)) (2 X^2 - 1) $，
其余情形约定 $R_n^m = 0$。它满足边界归一化 $R_n^m (1) = 1$，在 $m > 0$ 时于原点消失，次数恰为 $n$；例如 $R_0^0 = 1$，$R_4^0 (X) = 6 X^4 - 6 X^2 + 1$。在权 $rho$ 下，径向多项式在 $[0, 1]$ 上正交：对 $n != n'$ 有
$ integral_0^1 R_n^m (rho) R_(n')^m (rho) rho dif rho = 0 $，
而当指标有效时
$ integral_0^1 (R_n^m (rho))^2 rho dif rho = frac(1, 2 (n + 1)) $。

#definition[Zernike 模][对 $m in bb(Z)$，令角向模 $Theta_m (theta) = cos(abs(m) theta)$（$m >= 0$），$Theta_m (theta) = sin(abs(m) theta)$（$m < 0$），并令
$ c_(n,m) = cases(sqrt(n + 1) & m = 0, sqrt(2 (n + 1)) & m != 0) $。
称指标 $(n, m)$ 有效，若 $abs(m) <= n$ 且 $n - abs(m)$ 为偶数。有效指标处的极坐标模为
$ Z_n^m (rho, theta) = c_(n,m) R_n^(abs(m)) (rho) Theta_m (theta) $，
无效指标处取零。直角坐标模为 $Z_n^m (x) = Z_n^m (norm(x), op("arg")(x_0 + i x_1))$，它是 $x_0, x_1$ 的多项式并在全平面上连续；复模为
$ V_n^m (x) = sqrt(n + 1) R_n^m (norm(x)) e^(i m op("arg")(x_0 + i x_1)) $，$m in bb(N)$。]

#theorem[单位圆盘上的正交归一性][设 $B$ 为单位圆盘。角向模在 $[- pi, pi]$ 上两两正交，其平方范数在 $m = 0$ 时为 $2 pi$，其余情形为 $pi$。对有效指标 $(n, m)$ 与 $(n', m')$，
$ frac(1, pi) integral_B Z_n^m (x) Z_(n')^(m') (x) dif x = cases(1 & (n, m) = (n', m'), 0 & "否则") $，
$ frac(1, pi) integral_B V_n^m (x) overline(V_(n')^(m') (x)) dif x = cases(1 & (n, m) = (n', m'), 0 & "否则") $。
指标不同时的相应积分为零，这一结论对无效指标也无条件成立。]

#proof[在极坐标下积分分离为径向部分与角向部分，前者由 Jacobi 多项式的正交关系给出，后者由三角函数的正交性给出；无效指标的模恒为零，故无需附加条件。]

#corollary[波前展开的均值与均方误差][设 $S$ 为有限个有效指标，$W = sum_((n, m) in S) a_(n,m) Z_n^m$。若 $(n, m) != (0, 0)$，则 $integral_B Z_n^m (x) dif x = 0$；因此当 $(0, 0) in S$ 时归一化光瞳平均为 $a_(0,0)$，否则为零，并且
$ frac(1, pi) integral_B W (x)^2 dif x = sum_((n, m) in S) a_(n,m)^2 $。
特别地，对 $W = 3 Z_2^0 + 4 Z_4^0$，均值为零，均方误差为 $25$，均方根误差为 $5$；扣除活塞项后，误差方差等于非活塞系数平方和。]

径向多项式在 $[0, 1]$ 上一致有界：$abs(R_n^m (r)) <= 1$。于是在闭单位圆盘上有 $abs(Z_n^m (x)) <= c_(n,m)$，轴对称情形为 $sqrt(n + 1)$，复模以 $sqrt(n + 1)$ 为界。这些界是精确的：$R_2^0 (r) = 2 r^2 - 1$ 在 $r = 0$ 与 $r = 1$ 处取到 $1$，而在区间外的 $r = 2$ 处取值为 $7$。

#theorem[Zernike–Hankel 变换][设 $m <= n$ 且 $n - m$ 为偶数。对 $a > 0$，
$ integral_0^1 R_n^m (r) J_m (a r) r dif r = (-1)^((n - m) / 2) frac(J_(n + 1) (a), a) $，
其中 $J_k$ 为第一类 Bessel 函数。于是对非零频率 $xi$ 与偶数 $n$，
$ integral_B Z_n^0 (x) e^(- 2 pi i lr(chevron.l xi, x chevron.r)) dif x = (-1)^(n / 2) sqrt(n + 1) frac(J_(n + 1) (2 pi norm(xi)), norm(xi)) $，
一般复模的公式只多出相位因子 $(-i)^m (-1)^((n - m) / 2)$；在半径为 $R$ 的孔径上，$Z_n^0 (R^(-1) x)$ 的变换多出一个 $R$ 的因子。]

#proof[把二维积分写成极坐标并对角向变量使用 Bessel 函数的积分表示，即化为上述径向变换；后者由 Jacobi 多项式与 Bessel 函数之间的已知变换关系给出。]

作为推论，任意实模的二维 Fourier 变换的模被 $c_(n,m)$ 与 $abs(J_(n + 1) (2 pi norm(xi))) / norm(xi)$ 之积控制，另有一个只含阶乘的粗界；在有界频率球 $norm(xi) <= F$ 上，对任意指数 $p$ 存在常数 $C > 0$，使该积分的模被 $C n^(-p)$ 控制。

#theorem[完备性与 Parseval 恒等式][设 $mu = pi^(-1) dif x$ 为单位圆盘上的归一化概率测度。有效指标全体对应的 Zernike 模在 $L^2 (mu)$ 中构成标准正交基：若 $f in L^2 (mu)$ 与每个有效模正交，则 $f = 0$ 几乎处处；每个 $f$ 都等于
$ sum_((n, m)) lr(chevron.l Z_n^m, f chevron.r) Z_n^m $
的无条件 $L^2$ 收敛和，并且
$ sum_((n, m)) abs(lr(chevron.l Z_n^m, f chevron.r))^2 = norm(f)^2 $。
同一结论对限制在单位圆盘上的 Lebesgue 测度也成立。]

#proof[正交性来自极坐标分离；完备性归结为与全部 Zernike 模正交的函数必为零，这由径向 Jacobi 系与角向三角系的完备性得到，标准正交性与正交补为零合起来即给出 Hilbert 基。]

最后把这些构造放到高维球面上。记 Jacobi 权的概率归一化常数为
$ 2^(- (alpha + beta + 1)) frac(Gamma(alpha + beta + 2), Gamma(alpha + 1) Gamma(beta + 1)) $，
Gegenbauer 权的相应常数为 $frac(Gamma(lambda + 1), Gamma(1 / 2) Gamma(lambda + 1 / 2))$，并以 $h_n (alpha, beta)$ 记 Jacobi 多项式关于概率归一化权的平方 $L^2$ 范数。

#theorem[球带超球多项式与 Jacobi–Cesàro 核][令 $Z_0^b = 1$，且当 $n > 0$ 时
$ Z_n^b = frac(P_n^((b - 1 / 2, b - 1 / 2)) (1), h_n (b - 1 / 2, b - 1 / 2)) P_n^((b - 1 / 2, b - 1 / 2)) $。
则对 $b > 0$ 有 $Z_n^b = frac(n + b, b) C_n^b$，其中 $C_n^b$ 为 Gegenbauer 多项式；而 $Z_(n + 1)^0 = 2 T_(n + 1)$，其中 $T_k$ 为第一类 Chebyshev 多项式。当 $lambda >= 0$、$sigma > 0$ 时，$Z_m^lambda (t)$ 可写成 Jacobi–Gegenbauer 核的二重积分表示，该表示在 $sigma -> 0^+$ 时有奇性的边界极限。以 $h_k$ 归一化的 Jacobi Cesàro $(C, delta)$ 核在 $-1 < alpha$、$-1 < beta$ 时于零次非负，一次核在 $beta >= - 1 / 2$、$beta <= alpha$ 且 $alpha + beta + 2 <= delta$ 时在 $[-1, 1] times [-1, 1]$ 上非负；这两条界都是精确的。同一组多项式给出对一切维数 $d >= 2$ 统一的球面加法定理。]

#proof[前两条由 Jacobi 多项式与 Gegenbauer、Chebyshev 多项式之间的已知比例关系直接得到；二重积分表示由指标提升的递推关系逐次积分得到，非负性则由 Gasper 的核非负判别给出，其精确性由具体的反例取值验证。]
