== 广义超几何函数

记 $(a)_n = a (a+1) dots (a+n-1)$ 为升阶乘。设 $a_1, dots, a_p$ 与 $b_1, dots, b_q$ 为复数，且每个下参数都不是非正整数。

#definition[广义超几何级数][
${}_p F_q (a_1, dots, a_p; b_1, dots, b_q; z) = sum_(n=0)^infinity frac(product_i (a_i)_n, product_j (b_j)_n n!) z^n . $
当 $p <= q + 1$ 时，该级数在单位圆盘内收敛并定义全纯函数，其 $k$ 阶导数仍是参数各加 $k$ 的同类级数。若 $p = q + 1$ 且平衡余量 $sum_j b_j - sum_i a_i$ 的实部为正，则级数在 $z = 1$ 处绝对收敛，并等于沿半径趋于 $1$ 时的径向极限。]

高斯函数是这一族的核心。

#theorem[高斯函数的基本性质][设 $abs(z) < 1$，且 $c$ 不是非正整数。则 $y = {}_2 F_1 (a, b; c; z)$ 满足
$ z (1 - z) y'' + (c - (a + b + 1) z) y' - a b y = 0 , $
其导数为 $frac(a b, c) _2 F_1 (a + 1, b + 1; c + 1; z)$。当 $0 < a < c$ 时有 Euler 积分表示
${}_2 F_1 (a, b; c; z) = frac(Gamma(c), Gamma(a) Gamma(c - a)) integral_0^1 t^(a - 1) (1 - t)^(c - a - 1) (1 - z t)^(-b) dif t , $
并且有 Euler 变换 ${}_2 F_1 (a, b; c; z) = (1 - z)^(c - a - b) _2 F_1 (c - a, c - b; c; z)$。在 $z = 1$ 处，Chu–Vandermonde 求和给出 ${}_2 F_1 (-m, b; c; 1) = frac((c - b)_m, (c)_m)$。]

#proof[将级数代入方程并比较系数，即得微分方程与导数公式；积分表示由 Euler Beta 积分逐项积分得到，Euler 变换与求和公式则归结为升阶乘的二项恒等式。]

参数相差整数的函数由连续关系线性地联系起来，由此可得一阶导数的恒等式与双线性 Wronskian 恒等式。二次变换把 ${}_2 F_1 (a, b; 2 b; 4 r / (1 + r)^2)$ 化为自变量 $r^2$ 处的超几何函数，其收敛条件 $abs(4 r / (1 + r)^2) < 1$ 等价于 $-3 + 2 sqrt(2) < r < 1$，且这一条件不可改进。模变换给出特殊参数下的代数对应，例如对 $0 <= p < 1$，
${}_2 F_1 (1/2, 1/2; 1; frac(p (2 + p)^3, (1 + 2 p)^3)) = (1 + 2 p) _2 F_1 (1/2, 1/2; 1; frac(p^3 (2 + p), 1 + 2 p)) , $
二次、四次与六次的类似变换及其复数形式同样成立。

#theorem[合流函数的性质][设 $b$ 不是非正整数。则 $M(a, b, z) = {}_1 F_1 (a; b; z)$ 为整函数，满足 Kummer 方程 $z y'' + (b - z) y' - a y = 0$，并满足变换 $M(a, b, z) = e^z M(b - a, b, -z)$ 与 $M(b, b, z) = e^z$。当 $0 < a < b$ 时有 Euler 积分表示，且对一切实 $z$ 有 $M(a, b, z) > 0$；当 $u -> infinity$ 时，
$ u^a M(a, b, -u) -> frac(Gamma(b), Gamma(b - a)) , $
并存在常数 $c, C > 0$ 使 $c (1 + u)^(-a) <= M(a, b, -u) <= C (1 + u)^(-a)$ 对一切 $u >= 0$ 成立。]

微分方程与变换由级数直接验证；积分表示给出正性，负半轴上的渐近则由积分表示中的 Laplace 方法得到。

Kummer 函数关于参数也可逐项求导。设 $0 < a$，$0 < c_1 < c_2$，$x > 0$，则商 $u mapsto M(u, c_1, x) / M(u, c_2, x)$ 关于 $u$ 严格递增；类似地，固定 $0 < a_1 < a_2$ 时，商 $v mapsto M(a_1, v, x) / M(a_2, v, x)$ 关于 $v$ 严格递增。证明的关键是升阶乘的交叉比不等式：当 $0 <= u <= v$ 且 $m <= n$ 时，$(u)_n (v)_m <= (u)_m (v)_n$。Tricomi 函数 $U(a, b, x)$ 是方程的第二个解：当 $a > 0$，$x > 0$ 时 $U(a, b, x) > 0$，$U(a, a + 1, x) = x^(-a)$，其导数为 $-a U(a + 1, b + 1, x)$，并且 $x^a U(a, b, x) -> 1$。

#theorem[正零点的个数][设 $b > 0$。则 $z arrow.r.bar M(a, b, z)$ 的正零点皆为单根，其个数恰为 $ceil(-a)$。按大小排列的第 $m$ 个正零点 $z_m (a, b)$ 关于 $(a, b)$ 光滑，关于 $a$ 严格递增，第一个正零点关于 $b$ 严格递增；并且当 $a -> -(m - 1)^-$ 时 $z_m -> infinity$，当 $a -> - infinity$ 时 $z_m -> 0$。]

#proof[Kummer 方程可写成自伴形式 $(t^b e^(-t) y')' = a t^(b - 1) e^(-t) y$。由 Green 恒等式与 Sturm 振荡理论得到零点的存在性、计数与单性，参数方向的单调性则由零点处的参数 Wronskian 恒等式推出。]

取无上参数的情形得到超贝塞尔函数。归一化超贝塞尔函数 ${}_0 F_m (; sigma_1 + 1, dots, sigma_m + 1; -(x / (m + 1))^(m + 1))$ 是整函数，$m = 0$ 时退化为 $e^(-x)$，$m = 1$ 时化为第一类贝塞尔函数。记 $mu_k (sigma) = product_j (sigma_j + k)^(-1)$，$x_1$ 为其第一个正零点，则当 $sigma_j > -1$ 时
$ (m + 1) mu_1 (sigma)^(-1 / (m + 1)) < x_1 < (m + 1) (mu_1 (sigma) - mu_2 (sigma))^(-1 / (m + 1)) . $
当 $x -> infinity$ 时，其主项是幂函数、指数因子 $e^(x cos(pi / (m + 1)))$ 与一个余弦的乘积，余弦相位的常数项为 $-m / 2 - sum_j sigma_j$；这一展开也由 Mellin–Barnes 围道表示得到。

实参数的 ${}_1 F_2 (a; b_1, b_2; x)$ 在 $a >= 0$、$b_1, b_2 > 0$、$x >= 0$ 时为正，且关于 $x$ 严格递增；${}_2 F_2$ 有 Euler Beta 积分表示。更高阶的 ${}_1 F_2$ 与 ${}_2 F_2$ 具有类似的整性与渐近，例如 ${}_2 F_2 (a_1, a_2; b_1, b_2; z) tilde.eq frac(Gamma(b_1) Gamma(b_2), Gamma(a_1) Gamma(a_2)) z^(a_1 + a_2 - b_1 - b_2) e^z$。加权核 $g(x) = x^beta ({}_1 F_2 (1; (beta + 1)/2, (beta + 2)/2; k^2 x^2 / 4) - 1)$ 满足 $g'' = k^2 g + k^2 x^beta$，并在 $-1 < beta < 0$ 时有 Volterra 积分表示。多变量的 Humbert 函数 $Psi_2$、$Phi_1$、$Phi_3$ 与 Lauricella 函数 $Phi_2^((n))$、$Psi_2^((n))$、$F_D$ 在各自区域内绝对收敛，满足 Euler 型积分表示与合流极限。终止级数方面，Karlsson–Minton 求和、Slater 反演公式、Karp–Prilepkina 求和与 Liu 的 ${}_7 F_6$ 到 ${}_4 F_3$ 变换给出单位幅角处的精确值。
