== 拉普拉斯变换：积分、反演与唯一性

设 $f$ 为 $(0, infinity)$ 上的函数，$s$ 为实数或复数。其单侧拉普拉斯变换定义为
$ cal(L)[f](s) = integral_0^infinity e^(-s t) f(t) dif t $，
只要右端积分收敛。若 $f$ 可测且 $abs(f(t)) <= C e^(sigma t)$，则变换在 $op("Re")(s) > sigma$ 时存在，端点处 $t^(-1/2)$ 型的奇异性不破坏这一判据。变换对加法与数乘是线性的，并在几乎处处相等下不变。

初等变换来自分部积分与欧拉积分：$cal(L)[t^alpha](s) = Gamma(alpha + 1) / s^(alpha + 1)$（$alpha > -1$，$s > 0$），正弦与余弦的变换分别为 $omega / (s^2 + omega^2)$ 与 $s / (s^2 + omega^2)$。求导对应于 $cal(L)[f'](s) = s cal(L)[f](s) - f(0)$，二阶导数的情形类似，在零初值下化为 $s^2 cal(L)[f](s)$；指数平移满足 $cal(L)[e^(-alpha t) f(t)](s) = cal(L)[f](s + alpha)$。由此得到带阻尼的三角函数 $e^(-a t) t^m sin(k t)$ 与 $e^(-a t) t^m cos(k t)$（$m <= 2$）的闭式变换，以及误差函数核、反高斯核、一维反应扩散单层热核、Robin 核与 Dirichlet 边界通量核的变换，后两者的短时展开分别为 $O(t)$ 与 $O(t^(3/2))$。正则化贝塞尔核 $J_1(a t) / t$ 在原点取值 $a / 2$，以 $(1 + a t)^(-3/2)$ 衰减，其变换为 $(-s + sqrt(s^2 + a^2)) / a$。

因果卷积 $integral_0^t f(t - tau) g(tau) dif tau$ 的变换等于两个变换之积；在 $abs(g) <= M$ 时它被 $M integral_0^t abs(f(tau)) dif tau$ 控制。把 $c delta_0 + f(tau) dif tau$ 视为 $[0, infinity)$ 上的原子加密度核，其乘法可交换、结合，全变差范数次乘性，而变换把卷积变为乘积。二阶阻尼线性方程 $q'' + alpha q' + lambda q = u$ 在零初值下的频域解为 $cal(L)[u](s) / (s^2 + alpha s + lambda)$，有限个模态的叠加给出传递函数 $sum_n c_n b_n / (s^2 + alpha s + lambda_n)$。

#theorem[阿贝尔极限][设 $f$ 在 $(0, infinity)$ 上可测且有界，$lim_(t -> infinity) f(t) = L$，则
$ lim_(mu -> 0^+) mu integral_0^infinity e^(-mu t) f(t) dif t = L $。]
#proof[把积分分成 $[0, T]$ 与 $[T, infinity)$ 两段：后一段用极限假设与指数核的显式积分估计，前一段用有界性估计；所需的逐项求导与求和交换由非负项的 Tonelli 定理及二项式卷积恒等式保证。]

唯一性有两类。其一是 Lerch 型：若连续函数 $f$ 使 $e^(-s_0 t) f(t)$ 可积，且变换在等差数列 $s_0 + c k$ 上为零，则 $f$ 恒为零；证明是作指数换元，把问题化为多项式矩为零，再用支集紧的二次型检验函数。其二是 Müntz–Szász 型。

#theorem[Müntz–Szász 唯一性][设 $h in L^1(0, infinity)$ 的拉普拉斯变换沿正数列 $(lambda_k)$ 为零，且 $sum_k lambda_k / (1 + lambda_k^2) = infinity$，或有正下界且 $sum_k 1 / lambda_k = infinity$，则 $h$ 几乎处处为零。等价地，幂系 $(t^(lambda_k))$ 在 $L^1(0, 1)$ 中完备。]
#proof[先对有界且在闭右半平面连续、开右半平面全纯的函数建立 Blaschke 型唯一性，再把 $L^1$ 函数的拉普拉斯变换代入；两个发散条件由 $lambda / (1 + lambda^2)$ 与 $1 / lambda$ 的比较互相转化。]

发散条件不可省去：缺项数列 $lambda_k = 2^(k + 1) - 1$ 给出反例。对非负函数，下述定理说明解析延拓会强制积分本身收敛。

#theorem[Landau–Pringsheim 定理][设 $g >= 0$ 于 $[t_0, infinity)$ 上几乎处处成立，其拉普拉斯积分在 $lambda > omega_0$ 时收敛，并与一个沿正实轴越过收敛横坐标解析延拓的函数 $F$ 重合，则对一切 $op("Re")(z) > omega_0$，积分 $integral_(t_0)^infinity e^(-z t) g(t) dif t$ 收敛且等于 $F(z)$。系数最终非负的幂级数有相应的离散版本：级数在收敛半径所确定的整个圆盘上绝对收敛。]

#definition[半平面衰减与 Bromwich 积分][设 $sigma_0 in bb(R)$，$m in bb(N)$。称 $F$ 满足 $m$ 阶半平面衰减，若它在 $lr(\{ z | op("Re")(z) > sigma_0 \})$ 上全纯，且对每个 $sigma_1 > sigma_0$ 存在常数 $C$ 使 $norm(F(z)) <= C (1 + norm(z))^(-m-2)$。此时对 $sigma > sigma_0$ 定义
$ cal(B)_sigma(F)(t) = 1 / (2 pi i) integral_(sigma - i infinity)^(sigma + i infinity) e^(z t) F(z) dif z $。]

#theorem[Bromwich 反演][若 $F$ 满足零阶半平面衰减且 $sigma > sigma_0$，则 $cal(B)_sigma(F)$ 与 $sigma$ 无关，在 $t <= 0$ 时为零，在 $bb(R)$ 上连续，并且对每个 $op("Re")(z) > sigma_0$ 有 $cal(L)[cal(B)_sigma(F)](z) = F(z)$。若 $F(overline(z)) = overline(F(z))$，则该反演取实值。]
#proof[横坐标无关性来自两条竖直线之间的柯西变形，因果消失由向左半平面闭合围道得到；连续性与反演公式则由二次衰减下的绝对收敛与积分交换给出。]

若衰减阶为 $m$，则反演属于 $C^m$，各阶时间导数可移到积分号下；逐阶衰减时它光滑。带参数的版本给出一致的竖直衰减条件，保证关于 $(t, x)$ 的联合 $C^m$ 正则性。乘以 $e^(-z tau)$（$tau >= 0$）保持衰减条件并把反演平移到 $t - tau$。例如 $F(z) = (z + s_0 + 1)^(-7)$ 的反演在 $t > 0$ 时等于 $t^6 / 6! e^(-(s_0 + 1) t)$，而在 $t <= 0$ 时为零；$(z + 1)^(-1)$ 说明二次衰减不可减弱，$e^(-c_0 t) norm(cal(B)_(c_0)(F)(t)) -> 0$ 则是竖直线上的 Riemann–Lebesgue 型衰减。

沿竖直线的归一化积分在缩放 $z -> N z$ 下变为原来的 $1 / N$，并可在可积控制下与无穷级数交换。阻尼的 Laplace–Riesz 核 $x^(s - 1) e^(-a x) / Gamma(s)$（$x > 0$，其余处为零）在 $op("Re")(s) > 1$ 时连续，满足 $integral_bb(R) f_(a, s)(x) dif x = a^(-s)$，其拉普拉斯变换为 $(a + b)^(-s)$，Mellin 变换为 $Gamma(s + z - 1) / (Gamma(s) a^(s + z - 1))$。在奇点一侧，$1 / Gamma(s)$ 有对数极坐标的 Hankel 表示并给出扇形区域上的反演；对 $0 < alpha < 1$，$s^alpha$ 在割缝扇形上实部有正下界，竖直积分可变形到虚轴并得到 $O(t^(-(1 + 2 alpha)))$ 的衰减估计。

#theorem[Doetsch 奇点转移][若 $cal(L)[f]$ 在以实奇点 $s_0$ 为顶点的钝角 Hankel 扇形上全纯，且 $t^(1 - beta) e^(-s_0 t) f(t) -> A / Gamma(beta)$，则 $cal(L)[f](s) - A (s - s_0)^(-beta)$ 在该扇形上全纯。]
#proof[在扇形内对拉普拉斯积分作阿贝尔型的渐近分析，再用钝角扇形上的解析延拓；$f(t) = 1 + cos t$ 说明张角条件不可减弱为直角。]

最后，$e^(-l s^alpha)$（$0 < alpha < 1$）的 Bromwich 反演是单侧稳定从属密度，它满足时空缩放律，并等于 $l alpha t^(-alpha - 1) M_alpha(l t^(-alpha))$，其中 $M_alpha$ 为 Mainardi 的 M-Wright 函数，半阶时化为 $pi^(-1/2) e^(-z^2/4)$。核 $e^(-l_1 s^alpha) / (1 - sigma e^(-l_2 s^alpha))$（$abs(sigma) <= 1$）的反演由稳定密度的级数给出，在非负情形下非负并满足短时的有理指数型 $L^1$ 估计。Euler 二项式加速则给出权 $binom(M, k) 2^(-M)$ 的凸组合，故保持极限；对交错部分和 $S_b(n) = sum_(j=0)^n (-1)^j b_j$ 有
$ abs(cal(E)(S_b, M_1, M_2) - L) <= 2^(-M_1) abs((Delta^(M_1) b)(M_2 + 1)) $。
