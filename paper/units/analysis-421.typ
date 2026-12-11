== 超几何函数的求和、变换与解析延拓

设 $R$ 为整环。上升 Pochhammer 符号由一个整系数多项式给出。

#definition[上升 Pochhammer 符号][
  对 $a in R$ 与 $n in bb(N)$，令
  $ (a)_n = product_(k=0)^(n-1) (a + k) $，
  并约定 $(a)_0 = 1$。
]

若 $a + m != 0$ 对所有 $m < n$ 成立，则 $(a)_n != 0$；特别地，当 $a$ 位于右半平面时，$(a)_n$ 对每个 $n$ 都非零。若复数 $a$ 避开非正整数，则
$ (a)_n = frac(Gamma(a + n), Gamma(a)) $，
并且 $Gamma(a + n) = Gamma(a) (a)_n$。指标还可以延拓到整数与复数：此时 $(a)_(-m) = (-1)^m / (1 - a)_m$，$(a)_z = frac(Gamma(a + z), Gamma(a))$，加法律 $(a)_(z + w) = (a)_z (a + z)_w$ 成立。

#theorem[乘法公式][
  设 $K$ 为特征零域，$k >= 1$，$b in K$，$n in bb(N)$。则
  $ product_(j=0)^(k-1) ((b + j) / k)_n = frac((b)_(k n), k^(k n)) $。
]

#proof[将右端的乘积按 $k$ 的剩余类分组，并重新编号。]

当 $k = 2$ 时这就是倍元公式 $(a)_(2 n) = 4^n (a / 2)_n ((a + 1) / 2)_n$，取 $a = 1$ 得 $(2 n)! = 4^n n! (1 / 2)_n$。右半平面内的范数估计 $norm((a)_j) >= op("Re")(a) (j - 1)!$ 与 $norm((a)_n) / n! <= (1 + n)^(norm(a))$ 及其平移形式，用来控制超几何级数的系数。

记 Gauss 超几何函数为
$ F(a, b; c; z) = sum_(n=0)^infinity frac((a)_n (b)_n, (c)_n n!) z^n $。

#theorem[Gauss 求和定理][
  设 $a, b, c in bb(C)$，$c + n != 0$ 对所有 $n in bb(N)$ 成立，且 $0 < op("Re")(c - a - b)$。则
  $ F(a, b; c; 1) = frac(Gamma(c) Gamma(c - a - b), Gamma(c - a) Gamma(c - b)) $。
]

#proof[由 Gamma 商公式，系数与 $frac(Gamma(c), Gamma(a) Gamma(b)) n^(a + b - c - 1)$ 渐近等价，故级数绝对收敛；代入 Euler 积分表示逐项积分，再用 Beta 积分求值。]

#theorem[Pfaff 变换与 Euler 变换][
  在单位圆盘内，设 $c + n != 0$ 对所有 $n in bb(N)$ 成立。则
  $ F(a, b; c; z) = (1 - z)^(-a) F(a, c - b; c; z / (z - 1)) = (1 - z)^(c - a - b) F(c - a, c - b; c; z) $。
]

#proof[对系数作二项式重排，或在 Euler 积分表示中作自变量的线性代换。]

Möbius 对合 $z mapsto z / (z - 1)$ 把割平面 $bb(C) without [1, infinity)$ 映入自身。借助它与 Euler–Beta 积分递推，$F$ 可延拓为割平面上的单值全纯函数；延拓在单位圆盘上与幂级数一致，并由解析延拓的唯一性确定，上参数可任意置换，终止情形在整个割平面上等于有限和。实轴上则在 $(-infinity, 1)$ 上用 Pfaff 变换拼接，得到实解析函数；当 $0 < a < c$ 时有
$ F(a, b; c; x) = frac(Gamma(c), Gamma(a) Gamma(c - a)) integral_0^1 t^(a - 1) (1 - t)^(c - a - 1) (1 - x t)^(-b) dif t $。
Kummer 的二次变换与 Goursat 的三次变换给出另外两类自变量变换，其适用区域由相应有理映射的像落在单位圆盘内确定。例如 $u F(1 / 2, 1; 3 / 2; -u^2) = op("arctan")(u)$，且当 $m > 1$、$R -> infinity$ 时
$ integral_R^infinity (r^2 + v^2)^(-m / 2) dif v tilde.eq frac(1, (m - 1) R^(m - 1)) $。
对称半整数族 $F(1 / 2 - m, 1 / 2 + m; 1; z)$ 在 $z = 1$ 处具有对数支点。

Gauss 方程 $z (1 - z) y'' + (c - (a + b + 1) z) y' - a b y = 0$ 在 $0$ 处的解析解由初值唯一确定：若 $c$ 避开非正整数且 $y(0) = 0$，则 $y$ 在 $0$ 的邻域内恒为零，进而在含 $0$ 的连通开集上恒为零。

#theorem[Frobenius 解组][
  设 $c$ 与 $2 - c$ 都避开非正整数。在去掉负实轴的单位圆盘上，
  $ y_1(z) = F(a, b; c; z) $ 与 $ y_2(z) = z^(1 - c) F(a - c + 1, b - c + 1; 2 - c; z) $
  都是 Gauss 方程的解，加权 Wronskian
  $ z^c (1 - z)^(a + b + 1 - c) (y_1 y_2' - y_1' y_2) $
  为常数；当 $c != 1$ 时该常数非零，因而两解线性无关。
]

合流情形平行地展开。Tricomi 函数在 $0 < a$ 时由 Laplace 积分
$ U(a, b, x) = frac(1, Gamma(a)) integral_0^infinity e^(-x t) t^(a - 1) (1 + t)^(b - a - 1) dif t $
给出；用三种旋转的 Laplace 积分可把它延拓到割平面 $bb(C) without (-infinity, 0]$，再由三项递推把参数延拓到任意复数。特例包括 $U(a, a + 1, x) = x^(-a)$，$U(1 / 2, 1 / 2, x) = sqrt(pi) e^x op("erfc")(sqrt(x))$，以及 $U(1, b, x) = e^x x^(1 - b) Gamma(b - 1, x)$，其中 $Gamma(s, x)$ 为上不完全 Gamma 函数。

#theorem[合流函数的微分方程][
  在割平面上 $U$ 满足 Kummer 方程 $z U'' + (b - z) U' - a U = 0$ 及递推 $U(a, b, z) = z U(a + 1, b + 1, z) - (b - a - 1) U(a + 1, b, z)$。Whittaker 函数
  $ W_(kappa, mu)(z) = e^(-z / 2) z^(mu + 1 / 2) U(mu - kappa + 1 / 2, 1 + 2 mu, z) $
  满足 $y'' + (-1 / 4 + kappa / z + (1 / 4 - mu^2) / z^2) y = 0$，并与 $M_(kappa, mu)$ 构成线性无关的解基。
]

抛物柱函数 $D_nu(z)$ 由偶解 $e^(-z^2 / 4) M(-nu / 2, 1 / 2, z^2 / 2)$ 与奇解 $z e^(-z^2 / 4) M((1 - nu) / 2, 3 / 2, z^2 / 2)$ 组合而成，满足 $y'' + (nu + 1 / 2 - z^2 / 4) y = 0$；它与 $D_(-nu-1)(i z)$ 的 Wronskian 为常数 $exp(-i pi (nu + 1) / 2)$，经仿射变换后给出二次势方程 $Y'' + (C_1 + C_2 (z - a) + C_3 (z - a)^2) Y = 0$ 的解。

终止级数与多重级数方面，Dougall 的 ${}_5F_4(1)$ 求和、Whipple 的 ${}_7F_6(1)$ 变换、Thomae 的终止 ${}_3F_2(1)$ 变换、Dixon 定理与 Prudnikov 公式给出闭式，Jacobi 多项式则可写成 Pfaff 变换后的 $F$。de Branges–Wilson 积分从由成对 Gamma 因子组成的正则化被积函数出发，用矩形围道的留数展开把实轴积分化为下半平面的留数级数，再由两个正则化 Dougall 求和归结为乘积公式；所得恒等式先在平衡的下半平面域上成立，再沿复仿射线段解析延拓。
