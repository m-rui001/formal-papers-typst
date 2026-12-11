== 指数和的估计：差分、特征和与稳相法

记 $e(t) = op("exp")(2 pi i t)$，并记 $norm(t)$ 为 $t$ 到最近整数的距离。设 $F$ 为有限域，$abs(F)$ 为其元素个数。对自然数 $n$，$n$ 次幂子群 $P_n = lr(\{ u^n | u in F^* \})$ 是 $F^*$ 的子群，它在 $F$ 中的像仍记作 $P_n$。总有 $abs(P_n) = (abs(F) - 1) / gcd(abs(F) - 1, n)$；当 $n$ 整除 $abs(F) - 1$ 时，$abs(P_n) = (abs(F) - 1) / n$，且每个 $g in P_n$ 在 $F$ 中恰有 $n$ 个 $n$ 次根。若 $K$ 是 $F$ 的子域，则 $abs(K) - 1$ 整除 $abs(F) - 1$，而 $P_n inter K$ 的基数可精确表出，其表达式中出现 $n$ 与 $(abs(F) - 1) / (abs(K) - 1)$ 的最大公因子。

#theorem[幂 Gauss 和的分解][
设 $psi$ 为 $F$ 上的加法特征，$n$ 为 $abs(F) - 1$ 的正因子。则
$ sum_(x in F) psi(x^n) = 1 + n sum_(g in P_n) psi(g) $，
从而 $ norm(sum_(x in F) psi(x^n)) <= 1 + n norm(sum_(g in P_n) psi(g)) $。
当 $psi$ 非平凡时，把这一分解与 $P_n$ 上加法能量的估计相结合，可得 Konyagin 型的界。
]

差分法不限于有限域。对复数列 $xi$ 与位移 $h$，记 $Delta_h xi (m) = xi(m+h) - xi(m)$。

#theorem[Weyl–van der Corput 差分不等式][
设复数列 $xi(m)$ 支撑在 $(a, a+M] inter bb(Z)$ 上，$H >= 1$。则
$ abs(sum_(a < m <= a + M) xi(m))^2 <= (M + H) / H sum_(abs(h) < H) abs(sum_(a < m <= a + M - h) xi(m+h) overline(xi(m))) $。
分离 $h = 0$ 的对角项并把 $h$ 与 $-h$ 配对，即得实部折叠形式；该不等式也可直接用于自然数区间而不需要任何支撑条件。
]

#proof[
按位移把平方展开为 $xi(m+h) overline(xi(m))$ 的双重和，再用 Cauchy–Schwarz 不等式控制每个位移对应的和。
]

迭代这一不等式即可处理多项式相位。沿位移组 $(h_1, dots, h_r)$ 作 $r$ 次前向差分后，次数不超过 $d$ 的多项式的主项变为 $d! / (d - r)!$ 与 $product_i h_i$ 及 $d$ 次项系数之积；当 $r = d$ 时所得函数是常数 $d! (product_i h_i) P_d$。差分后的和式落在收缩的整数区间上，其长度仍不超过原区间的长度，最终归约为线性指数和，其精确界为
$ B(N, t) = cases(N & "若" norm(t) = 0, min(N, 1 / (2 norm(t))) & "否则") $。
对互素有理逼近，可在每个长度为 $q$ 的块上估计 $norm(alpha j)$ 的倒数和。

#theorem[Montgomery–Weyl 不等式][
设 $P$ 为次数不超过 $d$（$d >= 2$）的实系数多项式，$P_d$ 为其 $d$ 次项系数。若互素整数 $p, q$ 满足 $q >= 1$ 且 $abs(P_d - p / q) <= 1 / q^2$，则对任意 $epsilon > 0$ 存在只依赖于 $d$ 与 $epsilon$ 的常数 $C$，使得
$ norm(sum_(0 <= j < N) e(P(j))) <= C N^(1 + epsilon) (1 / q + 1 / N + q / N^d)^(1 / 2^(d - 1)) $。
]
把位移元组按坐标乘积分组，每个纤维的个数由因子数函数控制，上界为 $tau(m)^(r-1)$，于是对位移求和的权重可用 $tau$ 的幂级数控制；由此得到上述不等式及其对 $N <= q <= N^(d-1)$ 与小弧情形的特例。

有限域上的特征和由曲线的 Riemann 假设控制。

#theorem[有限域上的 Weil 型界][
设 $F$ 为特征不为 $2$ 的有限域，$chi$ 为其二次特征，$f$ 为正次数多项式。若 $f$ 的首一化不是平方，则
$ abs(sum_(x in F) chi(f(x))) <= (op("deg") f - 1) sqrt(abs(F)) $；
舍去这一条件时结论不成立。
设 $F = bb(F)_q$ 的特征为素数 $p$，$psi$ 为非平凡加法特征，$d = op("deg") f >= 1$。若 $f$ 不能写成 $g^p - g + c$（$g in F[X]$，$c in F$），则
$ norm(sum_(xi in F) psi(f(xi))) <= (d - 1) sqrt(q) $，
特别地在 $p$ 不整除 $d$ 时成立。对有理函数 $f / g$，只要它在代数闭包上不能写成 $H^p - H$ 的形式，就有由相应 Artin–Schreier 曲线的亏格给出的同类界。
]

乘法特征的情形来自 Kummer 覆盖。设 $p$ 为素数，$chi$ 为 $bb(Z) / p bb(Z)$ 上的非平凡乘法特征，$A$ 为非空有限子集，指数 $e(a)$ 不全被 $op("ord")(chi)$ 整除，则
$ norm(sum_(x) product_(a in A) chi((x - a)^(e(a)))) <= (abs(A) - 1) sqrt(p) $；
若再乘上加法因子 $e(b x)$，则界为 $abs(A) sqrt(p)$，并且在 $A = lr(\{ 0 \})$、$b = 1$ 时取等。一族移位特征 $chi_a$ 的情形相同，只需其中有一个非平凡；限制在不完全区间或单位步长等差数列上时，界只多出对数项。证明的关键是加权混合 $L$-级数的 Lagrange 插值多项式性：当 $1 <= e(a) < op("ord")(chi)$ 时，其第 $n$ 次系数在 $n >= abs(A)$ 时为零，而 $b = 0$ 时在 $n >= abs(A) - 1$ 时即为零，迹和则分解为非分歧处的主项与分歧处的单位圆特征值。

#proposition[振荡积分：van der Corput 界与稳相法][
设 $phi$ 为 $[a, b]$ 上的 $C^2$ 相位。若 $abs(phi''(t)) >= lambda_2 > 0$，则
$ abs(integral_a^b e(phi(t)) dif t) <= 4 / sqrt(pi lambda_2) $，
凹相位有相应的共轭形式；若 $phi'$ 的绝对值有正下界且单调，则由分部积分得到由该下界与端点控制的界。若 $phi$ 严格凸且 $phi'(a) < m < phi'(b)$，则存在唯一的 $x_m in (a, b)$ 满足 $phi'(x_m) = m$。
]

若 $phi$ 为 $C^5$ 且在 $(a, b)$ 内有驻点 $c$，则积分的主项是 $c$ 处二次型的 Gauss 积分，误差由只依赖曲率比的显式常数控制；单项式相位时该常数只依赖指数。对凸的 $C^2$ 相位，Euler–Maclaurin 公式与 Vaaler 的三角逼近给出整数端点的截断 Poisson 求和公式，带单调权或取在半直线上的情形同样处理。具体相位包括 Landau–Gamma 相位 $phi_(d, A, y)(t) = (t op("log")(y / A) - d t op("log")(t / (2 pi e))) / (2 pi)$，其鞍点为 $2 pi (y / A)^(1/d)$，在左非驻点区、鞍点区与右尾区分别给出界；实幂相位 $alpha x^theta$（$theta > 1$ 非整数）与倒数相位 $theta / (x + 1)$ 也有相应的 van der Corput 界。称 $(kappa, lambda)$ 为一个指数对，若它给出 $L^kappa$ 型的指数和估计；指数对对凸组合封闭，而 $(0, 1)$ 与 $(1 / 2, 1 / 2)$ 之间的凸组合表明比值 $lambda / kappa$ 可任意逼近任意 $r >= 1$。与 Vaaler 的锯齿逼近相结合，即得锯齿函数和的界。最后，Bernstein 不等式与基数不超过 $300 N$ 的 Dirichlet 网格把三角多项式的上确界化为有限个点上的取值。
