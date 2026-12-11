== 单位圆盘上的单叶函数类与系数估计

记 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。全纯函数 $f$ 若满足 $f(0) = 0$ 与 $f'(0) = 1$，则称它属于归一化解析类 $cal(A)$；若 $f$ 还在 $bb(D)$ 上单射，则称它为归一化单叶函数，全体记作 $cal(S)$。把 $bb(D)$ 映入自身并保持原点的全纯映射称为 Schwarz 映射。若存在 Schwarz 映射 $omega$ 使 $f = g compose omega$ 在 $bb(D)$ 上成立，则称 $f$ 从属于 $g$，记作 $f prec g$。当 $g$ 单叶时，从属可由像集刻画：$f prec g$ 当且仅当 $f(0) = g(0)$ 且 $f(bb(D)) subset.eq g(bb(D))$；特别地，从属于归一化单叶函数的全纯函数恰为那些满足 $f(0) = 0$ 且像集含于 $g(bb(D))$ 的函数。

记 $cal(P)$ 为满足 $p(0) = 1$ 且 $op("Re") p(z) > 0$ 的全纯函数类。Noshiro–Warschawski 判别法断言：若 $U subset bb(C)$ 实凸且 $op("Re") f'(z) > 0$ 在 $U$ 上成立，则对 $U$ 中任意相异两点 $z_1, z_2$ 都有 $op("Re") frac(f(z_2) - f(z_1), z_2 - z_1) > 0$；特别地，导数属于 $cal(P)$ 的归一化解析函数必单叶。类 $cal(P)$ 由 Herglotz 变换刻画：每个 $p in cal(P)$ 都在 $bb(D)$ 上与某个概率测度 $mu$ 的变换重合，即
$ p(z) = integral_(abs(zeta) = 1) frac(1 + z overline(zeta), 1 - z overline(zeta)) dif mu(zeta) $，
其第 $n$ 个 Taylor 系数等于 $mu$ 的第 $n$ 个共轭三角矩的两倍。

#theorem[Fekete–Szegő 不等式][设 $p in cal(P)$，$nu in bb(C)$，则
$ abs(frac(p''(0), 2) - nu p'(0)^2) <= 2 op("max")(1, abs(2 nu - 1)) $。
等价的矩形式是：对单位圆周上任意概率测度 $mu$ 与 $gamma in bb(C)$，有
$ abs(m_2 - gamma m_1^2) <= op("max")(1, abs(gamma - 1)) $，
其中 $m_k$ 是 $mu$ 的第 $k$ 个共轭矩。两个界都是最佳的。]

#definition[典型实函数][设 $f$ 在 $bb(D)$ 上全纯。若 $f$ 在区间 $(-1, 1)$ 上取实值，且对每个非实点 $z in bb(D)$ 都有 $op("Im") f(z) dot.op op("Im") z > 0$，则称 $f$ 为典型实函数。]

典型实函数关于共轭对称：全纯且在 $(-1,1)$ 上取实值的函数必满足 $f(overline(z)) = overline(f(z))$，故典型实函数在原点的各阶导数皆为实数，而在 $(-1,1)$ 上取实值的复多项式具有实系数。典型实函数类对逐点加法与正实数数乘封闭；归一化单叶函数只要与共轭可交换，或在 $(-1,1)$ 上取实值，即为典型实函数。恒等映射是典型实的，非单叶的 $z + z^3$ 也是典型实的。把右半圆盘映入右半平面的奇全纯函数与典型实函数之间有等价刻画；连续到闭圆盘时，典型实函数在上半圆周上虚部非负。

对 $f in cal(A)$，把 $f(z)/z$ 在原点处按连续性补为 $1$。若 $f(z)/z$ 在 $bb(D)$ 上无零点且 $op("Re") frac(z f'(z), f(z)) > alpha$，则称 $f$ 为 $alpha$ 阶星形函数。给定 $Phi in cal(P)$，条件 $frac(z f'(z), f(z)) prec Phi$ 定义 Ma–Minda 星形类 $cal(S)^*(Phi)$，其中的函数都是 0 阶星形的，因而单叶且导数不为零；Koebe 函数属于由核 $(1 + z)/(1 - z)$ 决定的类。若把实部条件加强为辐角条件 $abs(op("arg")(1 + z f''(z)/f'(z))) < pi alpha$ 与 $abs(op("arg")(z f'(z)/f(z))) < pi alpha$，并要求相应的导数无零点，则得到 $alpha$ 阶强凸类 $cal(K)_alpha$ 与强星形类 $cal(S)^*_alpha$。当 $alpha = 1$ 时它们分别退化为凸函数类与 0 阶星形类；当 $alpha <= 1$ 时两类的元素都单叶，且像集分别为实凸集与关于原点的星形集。对 $0 < alpha <= 1$，两类由 Carathéodory 幂刻画：分别存在 $p in cal(P)$ 使 $1 + z f''(z)/f'(z) = p(z)^alpha$ 或 $z f'(z)/f(z) = p(z)^alpha$；反之每个 $p in cal(P)$ 都给出这样的解，其显式形式为 $f(z) = z op("exp")(integral_0^z frac(p(t)^alpha - 1, t) dif t)$，前几个 Taylor 系数可由 $p$ 的系数递推算出。

#theorem[强星形类的系数估计][设 $0 < alpha <= 1$，$f(z) = z + a_2 z^2 + a_3 z^3 + dots$ 属于 $cal(S)^*_alpha$。则 $abs(a_3 - a_2^2) <= alpha$，二阶对数 Hankel 行列式不超过 $alpha^2/4$，并且
$ abs(a_2 a_3 - a_4) <= cases(frac(2 alpha, 3) & "若" alpha <= alpha_0, frac(2 alpha (2 alpha + 1), 9) sqrt(frac(2(2 alpha + 1), (1 - alpha)(5 alpha + 2))) & "若" alpha_0 < alpha < frac(2 + sqrt(34), 10), frac(2 alpha (10 alpha^2 - 1), 9) & "若" frac(2 + sqrt(34), 10) <= alpha <= 1) $，
其中 $alpha_0 approx 0.559376$ 是 $16 alpha^3 + 69 alpha^2 - 15 alpha - 16 = 0$ 在 $(0, 1)$ 内的唯一根。三段界都是最佳的，极值函数分别由核 $(1 + z^3)/(1 - z^3)$、Chebyshev–Carathéodory 核与 $(1 + z)/(1 - z)$ 生成。]

#corollary[高阶系数][在同样的假设下，$abs(a_4)$ 的精确上界在 $alpha <= sqrt(2/17)$ 时为 $2 alpha/3$，否则为 $frac(2 alpha (1 + 17 alpha^2), 9)$。设 $alpha_1 approx 0.35016$ 与 $alpha_2 approx 0.44264$ 分别是 $228 alpha^4 - 194 alpha^3 + 2 alpha^2 + 39 alpha - 9 = 0$ 与 $76 alpha^3 - 60 alpha^2 + 32 alpha - 9 = 0$ 在 $(0, 1]$ 内的唯一根，则当 $0 < alpha <= alpha_1$ 时 $abs(a_5) <= alpha/2$，且该界由核 $(1 + z^4)/(1 - z^4)$ 生成的四重对称函数达到；当 $alpha_2 <= alpha <= 1$ 时 $abs(a_5)$ 的精确上界由非对称极值函数达到。]

Goodman 的一致凸类 $cal("UCV")$ 由条件 $abs(z f''(z)/f'(z)) < op("Re")(1 + z f''(z)/f'(z))$ 定义。Rønning 的 Alexander 型对偶表明，$f in cal("UCV")$ 当且仅当 $z f'(z)$ 是抛物星形函数；抛物星形函数是 $1/2$ 阶星形的，故一致凸函数是 $1/2$ 阶凸的，从而单叶，并且 $abs(a_2) <= 1/2$，抛物星形情形则为 $abs(a_2) <= 1$。相应的系数判别法为：若 $sum_(n >= 0) (n + 2)(2 n + 3) abs(a_(n + 2)) <= 1$，则 $f in cal("UCV")$；把权重换成 $2 n + 3$ 即得抛物星形的判别法。Singh 的 Bazilevič 子类 $cal(B)_1(theta.alt, rho)$ 要求存在 0 阶星形函数 $g$，使由 $z f'(z)/f(z)$、$f(z)/z$ 与 $f(z)/g(z)$ 的 $theta.alt$ 次幂组合成的函数属于 $rho$ 阶 Carathéodory 类；取 $g$ 为恒等映射得到 $cal(B)_2(theta.alt, rho)$，且 $cal(B)_2(theta.alt, rho) subset.eq cal(B)_1(theta.alt, rho)$。边界情形给出 $cal(B)_2(0, rho) = cal(S)^*(rho)$ 与 $cal(B)_2(1, 0) = cal(R)$，后者即 Noshiro–Warschawski 类。当 $theta.alt > 0$ 时，$cal(B)_1(theta.alt, 0)$ 中的函数都单叶，而主值幂的单值性给出二分：或者 $theta.alt$ 为正整数，或者 $f(z)/z$ 把 $bb(D)$ 映入一个割线平面。把星形与凸条件中的实部下界换成上界 $alpha$，得到上星形类 $cal(M)(alpha)$ 与上凸类 $cal(N)(alpha)$ 及其含参数 $lambda$ 的插值类，Alexander 对偶对这些类同样成立；当 $alpha <= 3/2$ 时 $cal(N)(alpha)$ 中的函数单叶，而 $cal(M)^*(1/10, 4/3)$ 与 $cal(N)(999/1000, 4/3)$ 含有非单叶函数，说明条件 $(2 alpha - 1)(1 + lambda) <= 2$ 是精确的。

在一般开集 $G subset bb(C)$ 上，若 $g$ 单叶且像集实凸，而 $op("Re")(f'(z)/g'(z)) > 0$，则 $f$ 是近凸的。取 $G = lr(\{ z | op("Re") z < 1 \})$ 与 $g(z) = -op("log")(1 - z)$，其像为水平带状域 $abs(op("Im") w) < pi/2$，便得到 Wirths 定理：若实数列 $a_n$ 完全单调且 $a_0 > 0$，则由 $a_n$ 构造的 Hausdorff 测度 $rho$ 所给出的函数 $f(z) = z integral_0^1 frac(dif rho(x), 1 - x z)$ 在半平面 $op("Re") z < 1$ 上全纯且单叶；条件 $a_0 > 0$ 不可去掉。圆周 $L^2$ 恒等式与面积公式 $integral_(abs(z) < r) abs(f'(z))^2 dif A = pi sum_(n >= 0) n abs(a_n)^2 r^(2 n)$ 把系数与积分量联系起来，Schwarz 映射的系数平方和不超过 $1$。对复合 $G compose omega$ 的三阶系数与对数系数 $gamma_1, gamma_2, gamma_3$ 有显式公式；若 $g$ 是 $f$ 在原点附近的全纯反函数，则其第五个系数为 $b_5 = 14 a_2^4 - 21 a_2^2 a_3 + 3 a_3^2 + 6 a_2 a_4 - a_5$。

#theorem[Littlewood 从属定理与 Bohr 现象][设 $f prec g$，$g$ 在 $bb(D)$ 上全纯，则对任意 $p >= 0$ 与 $0 <= r < 1$ 有
$ integral_0^(2 pi) abs(f(r e^(i theta)))^p dif theta <= integral_0^(2 pi) abs(g(r e^(i theta)))^p dif theta $；
若 $f$ 与 $g$ 都连续到闭圆盘，则该不等式在 $r = 1$ 时仍成立。取 $p = 2$ 得到系数平方和的加权比较，对非负递减的权则有 Goluzin 的加权从属不等式。特别地，若 $f$ 全纯且在 $bb(D)$ 上 $abs(f) <= 1$，则对 $0 <= r <= 1/3$ 有 $sum_(n >= 0) abs(a_n) r^n <= 1$，而半径 $1/3$ 是最佳的。]
