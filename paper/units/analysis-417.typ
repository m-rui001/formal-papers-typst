== Gamma 函数的无穷乘积、对数矩与广义三角函数

Euler 极限公式与反射公式给出 Gamma 函数的一族无穷乘积分解。设 $iota$ 为有限指标集，$u, v : iota -> bb(C)$ 满足 $sum_(i in iota) u_i = sum_(i in iota) v_i$，并设对一切 $i$ 与 $m in bb(N)$ 有 $u_i + m + 1 != 0$ 及 $v_i + m + 1 != 0$。

#theorem[平衡 Euler–Gamma 乘积][
  在上述条件下，
  $ product_(m = 0)^infinity (product_(i in iota) (1 + u_i / (m + 1))) / (product_(i in iota) (1 + v_i / (m + 1))) = (product_(i in iota) op("Gamma")(1 + v_i)) / (product_(i in iota) op("Gamma")(1 + u_i)) $
  且左端的无穷乘积无条件收敛。
]
#proof[对有限截断应用 Euler 极限公式的有限逼近恒等式；平衡条件使指数修正因子相消，而通项与 $1$ 的偏差为 $O(m^(-2))$，故乘积无条件收敛。]

取 $n >= 2$，并利用分解 $T^n + x^n = product_(j = 0)^(n - 1) (T - x zeta_j)$，其中 $zeta_j = exp(i pi (2 j + 1) / n)$ 是 $-1$ 的 $n$ 次根且 $sum_j zeta_j = 0$，便得到 Dieckmann 的 $n$ 次幂乘积恒等式：$product_(m = 0)^infinity (1 + (x / (m + 1 + b))^n)$ 等于由 $op("Gamma")(1 + b)^n$、$b^n + x^n$ 与各 $op("Gamma")(1 + b - x zeta_j)$ 组成的表达式。同理，当 $r^2 = a^2 - b$、$s^2 = a^2 - b + z$ 时，分母为 $m^2 + 2 a m + b$ 的二次倒数多项式乘积等于在 $1 + a plus.minus r$ 与 $1 + a plus.minus s$ 处的四个 $op("Gamma")$ 值之商。反射公式给出 $op("Gamma")(1/2 + z) op("Gamma")(1/2 - z) = pi / cos(pi z)$ 与 $op("Gamma")(1 + z) op("Gamma")(1 - z) = pi z / sin(pi z)$，其双曲形式为
$ sinh(pi z) / (pi z) = product_(m = 1)^infinity (1 + z^2 / m^2), quad cosh(pi z) = product_(k = 0)^infinity (1 + 4 z^2 / (2 k + 1)^2) $
及其奇分母与实变量变体；竖直方向上有 $norm(op("Gamma")(a + 1 + i x))^2 = op("Gamma")(a + 1)^2 product_(m = 0)^infinity (1 + x^2 / (m + 1 + a)^2)^(-1)$。

Gamma 函数的高阶导数可表示为积分的对数矩。

#theorem[高阶导数的对数矩表示][
  对每个 $m in bb(N)$ 与 $s > 0$，核 $t |-> t^(s - 1) (log t)^m e^(-t)$ 在 $(0, infinity)$ 上 Lebesgue 可积，且
  $ op("Gamma")^((m))(s) = integral_0^infinity t^(s - 1) (log t)^m e^(-t) dif t $
]
#proof[在积分号下对指数参数求导，并由对数幂核的可积性验证求导的合法性。]

记 $psi = op("Gamma")' / op("Gamma")$。在 $s = 1$ 处求值得到 $integral_0^infinity log t e^(-t) dif t = -gamma$、$integral_0^infinity (log t)^2 e^(-t) dif t = gamma^2 + pi^2 / 6$、$integral_0^infinity (log t)^3 e^(-t) dif t = -(gamma^3 + gamma pi^2 / 2 + 2 op("zeta")(3))$，以及 $psi^((2))(1) = -2 op("zeta")(3)$；前三阶导数分别由 $psi$、$psi^((1))$、$psi^((2))$ 组合而成。由此得到 Apéry 常数的界 $1 < op("zeta")(3) < 65 / 54$ 与 $6 op("zeta")(3) < pi^2$，其中有理上界由拆出前三项并用望远镜级数控制余项得到。

实 Gamma 函数在正半轴上有唯一临界点 $alpha$，它也是 $psi$ 的唯一正零点，满足 $1 < alpha < 2$，且 $psi(x) > 0$ 当且仅当 $x > alpha$。对复变量取开象限 $Q = lr(\{ z in bb(C) | alpha < op("Re") z and 0 < op("Im") z \})$，其上 $op("Gamma")$ 不取零值。Gauss 级数给出 $op("Re") psi(x + i y) - psi(x)$ 的正项级数表示，因而 $op("Re") psi(x + i y) >= psi(x)$，并在 $x >= alpha$、$y != 0$ 时严格为正；在上半平面还有 $op("Im") psi(x + i y) > 0$ 与 $op("Im") psi(x + i y) <= y / (x^2 + y^2) + (pi / 2 - op("arctan")(x / y))$，特别地 $op("Gamma")$ 在开右半平面内无零点。固定 $x > 0$ 时，$y |-> norm(op("Gamma")(x + i y))$ 在 $[0, infinity)$ 上严格递减；固定 $y != 0$ 时，$x |-> norm(op("Gamma")(x + i y))$ 在 $[alpha, infinity)$ 上严格递增。

#theorem[右半平面的 Stirling 界][
  设 $op("Re") z > 0$。则
  $ abs(log norm(op("Gamma")(z)) - ((op("Re") z - 1 / 2) log norm(z) - op("Im") z op("arg")(z) - op("Re") z + log(2 pi) / 2)) <= 2 / norm(z) $
  并且对任意 $d$ 有 $norm(op("Gamma")(x + i y)) y^d -> 0$（$y -> infinity$），对任意 $c$ 有 $norm(op("Gamma")(x + i y)) / e^(c x) -> infinity$（$x -> infinity$）。
]
#proof[由对数 Gamma 函数的积分表示得到余项估计，再分别令虚部或实部趋于无穷。]

下面转向两参数广义三角函数。

#definition[广义半周期与广义反正弦][
  设 $p, q > 0$。当 $1 < p$ 时令 $pi_(p,q) = 2 / q B(1 - 1 / p, 1 / q)$，当 $p <= 1$ 时令 $pi_(p,q) = infinity$；对 $y in bb(R)$ 定义
  $ op("arcsin")_(p,q)(y) = integral_0^y (1 - abs(s)^q)^(-1 / p) dif s $
]

当 $1 < p$ 时，$op("arcsin")_(p,q)$ 是 $[-1, 1]$ 到 $[-pi_(p,q) / 2, pi_(p,q) / 2]$ 的双射。广义正弦 $sin_(p,q)$ 是它在 $[-1, 1]$ 上逆函数的延拓（$1 < p$ 时按周期作三角波式延拓），广义余弦为 $cos_(p,q) = (sin_(p,q))'$，广义正切为两者之商，它在开半周期上连续、奇且严格递增。对偶参数 $r = p q / (p q + p - q)$ 满足 $1 / p + 1 / r = 1 + 1 / q$；以 $r$ 替换 $p$ 并把被积函数换成 $(1 + abs(s)^q)^(-1 / p)$，即得广义双曲正弦、反双曲正弦与双曲余弦，并在开对偶半周期上有 $cosh_(p,q)(x)^p - abs(sinh_(p,q)(x))^q = 1$。周期常数满足对偶恒等式 $q pi_(p,q) = p^* pi_(q^*, p^*)$（$p^* = p / (p - 1)$）与 Legendre 型恒等式 $pi_(2,q) = 2^(2 / q - 1) pi_(q^*, q)$。此外有反射恒等式，把 $sin_(p,q)$ 在 $z in [0, 2]$ 上的取值表示为参数对 $(q^*, p^*)$ 的广义余弦的幂，$cos_(p,q)$ 在 $[0, 1]$ 上同理，其证明归结为 Beta 函数的 Euler 反射公式。

#theorem[参数重标度的倍角公式][
  设 $1 < q$，且 $x in [0, pi_(q^*, q) / 4)$。则
  $ sin_(2,q)(2^(2 / q) x) = 2^(2 / q) sin_(q^*, q)(x) cos_(q^*, q)(x)^(q^* - 1), quad cos_(2,q)(2^(2 / q) x) = cos_(q^*, q)(x)^(q^*) - sin_(q^*, q)(x)^q $
  且 $sin_(q^*, q)(pi_(q^*, q) / 4)^q = 1 / 2$。
]
#proof[在四分之一周期上把两侧化为广义反正弦的积分表示，并利用 Beta 函数的加倍公式作变量替换。]

#example[Fermat 三次曲线的加法公式][
  取 $(p, q) = (3 / 2, 3)$，并令 $S(t) = sin_(3 / 2, 3)(t)$、$R(t) = cos_(3 / 2, 3)(t)^(1 / 2)$。则在 $[0, pi_(3 / 2, 3) / 2)$ 上有 $S(t)^3 + R(t)^3 = 1$ 与 $R' = -S^2$；由 $R$ 所满足的闭微分方程推出 Dixon 加法公式：当 $u != v$ 时，$S(u + v)$ 由 $S(u)$、$S(v)$、$R(u)$、$R(v)$ 的有理式给出，$u = v$ 时得到倍角公式。
]

同一方法给出参数 $(4 / 3, 4)$ 与 $(2, 4)$（Fagnano 双纽线正弦）的倍角公式，其中 $sin_(4 / 3, 4)(pi_(4 / 3, 4) / 4) = 2^(-1 / 4)$。借助共轭反射对称性把 $(3 / 2, 3)$ 的结果搬到 $(2, 3)$，即得三次情形在整个半周期上的加法与倍角公式。特殊化方面，$sin_(p,p)$ 退化为单参数广义正弦，$sin_(1,2) = tanh$，$sin_(2,2)$、$cos_(2,2)$、$tan_(2,2)$ 为通常的三角函数，而 $sinh_(1,2)(x) = tan x$、$cosh_(1,2)(x) = 1 / cos^2 x$。
