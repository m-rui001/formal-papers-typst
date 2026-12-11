== 双曲函数、椭圆积分与不完全伽马函数

双曲余切、正割与余割分别定义为 $\op("coth") x = cosh x / sinh x$、$\op("sech") x = (cosh x)^(-1)$ 与 $\op("csch") x = (sinh x)^(-1)$，并在分母为零处取零值。它们的奇偶性、毕达哥拉斯型恒等式 $\op("coth")^2 x - 1 = 1 / sinh^2 x$ 与 $1 - tanh^2 x = \op("sech")^2 x$，以及导数公式 $- 1 / sinh^2 x$、$- \op("sech") x tanh x$ 均按通常方式成立。正割还满足 $\op("sech")'' = \op("sech") - 2 \op("sech")^3$，因而 $u = 2 \op("sech")^2$ 是孤立子方程 $u''' + 6 u u' = 4 u'$ 的解。基数双曲正弦 $\op("sinhc") x = sinh x / x$（在原点取 $1$）是偶函数且不小于 $1$，其积分 $\op("Shi")(x) = integral_0^x \op("sinhc") t dif t$ 为奇函数，导数即 $\op("sinhc") x$，二者都有处处收敛的麦克劳林级数。

#definition[指数弦符号与正则化双曲符号][令 $psi_1(u) = (1 - e^(-2 u)) / u$（$u != 0$），$psi_1(0) = 2$；令 $psi_2(u) = u op("coth") u$（$u != 0$），$psi_2(0) = 1$。则 $psi_1(u) = 2 integral_0^1 e^(-2 a u) dif a$ 对一切实数 $u$ 成立，$psi_2$ 为偶函数。]

两个符号都在全实轴上实解析，并且 $psi_1(u) > 0$、$psi_2(u) >= 1$（$u != 0$ 时严格）；它们由恒等式 $psi_1(u) psi_2(u) = 1 + e^(-2 u)$ 相联系，且 $psi_2(u) - abs(u) > 0$ 在正半轴上趋于 $0$。复平面上 $z op("coth") z$ 在 $z = 0$ 处的奇点可去，但在 $plus.minus i pi$ 处有单极点，因此不存在在半径大于 $pi$ 的圆盘上收敛到它的幂级数。

#theorem[双曲函数与正切的部分分式展开][对 $x != 0$，
$ op("coth") x - 1 / x = sum_(n=0)^infinity (2 x) / (x^2 + (n + 1)^2 pi^2) $，$ op("csch") x - 1 / x = sum_(n=0)^infinity (2 x (-1)^(n+1)) / (x^2 + (n + 1)^2 pi^2) $；对 $cos x != 0$，
$ tan x = sum_(m=0)^infinity (8 x) / ((2 m + 1)^2 pi^2 - 4 x^2) $。正割的相应展开必须把相邻两项配对后才绝对收敛。]

#proof[由双曲正弦与余弦的无穷乘积比较极点与渐近行为即得；正割的通项不趋于零，故只能按配对次序求和。]

与这些核相关的定积分可精确求出：$a > 0$ 时 $integral_(-infinity)^infinity op("sech")(a x) dif x = pi / a$，$alpha in (-pi, pi)$ 时 $integral_(-infinity)^infinity (2 sin alpha) / (cosh (2 x) + cos alpha) dif x = 2 alpha$，相应的傅里叶变换由留数计算给出显式表达式，并带有指数衰减的有限截断尾界。

#theorem[参数形式完全椭圆积分与虚模数变换][对 $s < 1$ 与 $s <= 1$ 分别令
$ cal(K)(s) = integral_0^(pi / 2) (1 - s sin^2 theta)^(-1 / 2) dif theta $，$ cal(E)(s) = integral_0^(pi / 2) (1 - s sin^2 theta)^(1 / 2) dif theta $。则当 $s <= 0$ 时
$ cal(K)(s) = K(sqrt(-s) / sqrt(1 - s)) / sqrt(1 - s) $，$ cal(E)(s) = sqrt(1 - s) E(sqrt(-s) / sqrt(1 - s)) $。]

#proof[对第二类积分作代换，把虚模数 $i c$ 化为实模数 $c / sqrt(1 + c^2)$；第一类情形同理。]

在 $s in [0, 1)$ 上这两个积分与勒让德积分 $K(sqrt(s))$、$E(sqrt(s))$ 一致。$cal(K)$ 在 $(-infinity, 1)$ 上严格递增，$s < 0$ 时小于 $pi / 2$；二次与四次正弦矩可分别写成 $cal(K) - cal(E)$ 与 $cal(K)$、$cal(E)$ 的显式组合。对 $m < 1$，不完全积分 $F(phi | m)$ 关于振幅严格递增并给出实轴的序同构，其逆为振幅 $op("am")(u | m)$，由此得到雅可比函数 $op("sn") = sin op("am")$、$op("dn") = sqrt(1 - m op("sn")^2)$，满足 $op("sn")' = op("cn") op("dn")$、$op("dn")' = - m op("sn") op("cn")$；当 $m -> 1$ 时它们退化为 $tanh u$、$op("sech") u$。对称四次矩 $integral_0^1 t^m / sqrt(1 - t^2 + (gamma / 2)(1 - t^4)) dif t$ 在 $gamma > -1$ 时收敛，并可化为参数 $- gamma / (2 + gamma)$ 处的 $cal(K)$ 与 $cal(E)$ 的闭式；在临界值 $gamma = -1$ 处被积函数不可积。

不完全伽马函数对 $alpha > 0$、$x >= 0$ 有交错级数 $gamma(alpha, x) = sum_(j=0)^infinity (-1)^j x^(alpha + j) / (j! (alpha + j))$，以及双边界 $x^alpha / alpha - x^(alpha + 1) / (alpha + 1) <= gamma(alpha, x) <= x^alpha / alpha$；正则化函数 $P(alpha, x)$ 在 $x -> 0$ 时与 $x^alpha / Gamma(alpha + 1)$ 等价。上不完全伽马函数满足统一尾界 $Gamma(a, x) <= max(a, 1) x^(a - 1) e^(-x)$（$max(a, 1) <= x$），并由此控制伸展指数尾积分。复形状参数的情形满足互补关系 $gamma(s, x) + Gamma(s, x) = Gamma(s)$（$op("Re") s > 0$）、递推 $Gamma(s + 1, x) = s Gamma(s, x) + x^s e^(-x)$，整数阶时退化为有限和；不完全波赫默符号 $[c; x]_nu = Gamma(c + nu, x) / Gamma(c)$ 在 $nu$ 为自然数时与通常的上升阶乘分解。把伽马因子换成完全或不完全伽马函数，即得经典与不完全 Fox–Wright 函数，其收敛指标 $Delta = sum_j beta_j - sum_i alpha_i$ 大于 $-1$ 时为整函数。

#theorem[不完全伽马分位数的单调性][固定 $u in (0, 1)$，记 $x_s$ 为方程 $P(s, x_s) = u$ 的唯一解。则 $s |-> x_s$ 在 $(0, infinity)$ 上严格递增；对任意 $a > 0$，$s |-> P(s + a, x_s)$ 严格递增，而 $s |-> Q(s + a, x_s)$ 严格递减。]

#proof[由 $P$ 关于形状参数与自变量的严格单调性，比较 $P(s + a, x)$ 在阈值 $x_s$ 处两侧的取值即可。]

其余专题各自成类。Kaniadakis 变形给出 $exp_kappa(x) = exp(a r s i n h(kappa x) / kappa)$ 与 $ln_kappa(x) = (x^kappa - x^(-kappa)) / (2 kappa)$，在 $kappa -> 0$ 时回到通常的指数与对数，并诱导出相应的变形加法与变形积分。$k$-伽马函数 $Gamma_k(x) = k^(x / k - 1) Gamma(x / k)$ 满足 $Gamma_k(x + k) = x Gamma_k(x)$。一般 Heun 方程在 $z = 0$ 处的 Frobenius 级数在显式正半径内解析并满足该方程，沿负实轴可延拓为光滑解，且由一阶初值唯一确定。闭区间截断映射 $x |-> max(a, min(b, x))$ 单调、幂等且为 $1$-利普希茨映射。迭代对数及其乘积构成的比较核在充分大的半轴上光滑、严格递增且平方根倒数不可积。主值反正割在 $z = 1$ 处有平方根分支奇点，在 $abs(z - 1) < 1$ 上有半角反正切表示，并可展开为 Puiseux–Laurent 级数。各向同性谐振子的乘积厄米函数给出特征值 $omega (sum_mu nu_mu + D / 2)$。逆中心二项式级数满足 $sum_(n=1)^infinity u^n / (n^2 binom(2 n, n)) = theta^2 / 2$，其中 $u = 4 sin^2(theta / 2)$。

#proposition[双曲比核的正性阈值][设 $0 < alpha < 1$，$0 <= l_1 < l_2$，并令 $K_alpha$ 为 $sinh(l_1 s^alpha) / sinh(l_2 s^alpha)$ 的逆拉普拉斯核。则 $K_alpha$ 在实轴上处处非负当且仅当 $alpha <= 1 / 2$，且此时 $integral_0^infinity K_alpha(t) dif t = l_1 / l_2$。]

#proof[当 $alpha = 1 / 2$ 时该核是周期热核的空间导数，故非负；$alpha < 1 / 2$ 的情形由 Bochner 从属得到；$alpha > 1 / 2$ 时核在正半轴上取负值。]
