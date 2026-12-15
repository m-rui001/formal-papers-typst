#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（8/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（8/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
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

== 雅可比椭圆函数、不完全椭圆积分与不完全贝塔函数

设 $k in bb(R)$ 且 $k^2 < 1$，记 $K(k)$ 为第一类完全椭圆积分，$k_1' = sqrt(1 - k_1^2)$ 为模 $k_1$ 的余模，$q(k) = exp(-pi K(k') / K(k))$ 为椭圆 nome。第一类不完全椭圆积分的三角形式为 $ F(phi, k) = integral_0^phi frac(dif theta, sqrt(1 - k^2 sin^2 theta)) $；在 $k^2 sin^2 theta < 1$ 的区间上它关于振幅严格递增，在正振幅处取正值，半角代换则把 $integral_0^phi dif theta / sqrt(cos theta)$ 化为模 $sqrt(2)$ 的同类积分。实雅可比椭圆函数 $"sn"(u, k)$、$"cn"(u, k)$、$"dn"(u, k)$ 满足 $"sn"^2 + "cn"^2 = 1$、$"dn"^2 + k^2 "sn"^2 = 1$ 以及 $frac(dif, dif u) "sn" = "cn" "dn"$、$frac(dif, dif u) "dn" = -k^2 "sn" "cn"$。它们的零点与符号由周期完全决定：$"sn"(u, k) = 0$ 当且仅当 $u = 2 n K(k)$，$"sn"$ 在 $[-K, K]$ 上严格递增并把 $(0, K)$ 双射到 $(0, 1)$，$"cn"$ 在 $(-K, K)$ 上为正；有序对 $("sn", "cn")$ 在两点取值相同当且仅当两点之差属于 $4 K(k) bb(Z)$，并在一个基本周期内跑遍单位圆。

#definition[Glaisher 附属函数][
Glaisher 记号下的九个商函数与倒数函数由 $"sn"$、$"cn"$、$"dn"$ 生成，例如 $"ns" = 1 / "sn"$、$"sc" = "sn" / "cn"$、$"cd" = "cn" / "dn"$、$"ds" = "dn" / "sn"$，其余由交换分子与分母得到。
]

#theorem[四分之一周期平移与和差公式][
$ "sn"(u + K, k) = frac("cn"(u, k), "dn"(u, k)) $，$ "cn"(u - K, k) = frac(k' "sn"(u, k), "dn"(u, k)) $；对任意实数 $y, delta$，记 $B(k, delta) = frac(k^2 "sn"(delta, k)^2, "dn"(delta, k)^2)$，则
$ "sn"(y + delta, k) + "sn"(y - delta, k) = frac(2 "sn"(y, k) "cn"(delta, k), "dn"(delta, k) (1 + B(k, delta) "cn"(y, k)^2)) $
且公共分母 $1 + B(k, delta) "cn"(y, k)^2$ 严格为正。
]
#proof[把加法定理分别代入 $u + K$ 与 $u - K$，再用 $"sn"(K) = 1$、$"cn"(K) = 0$、$"dn"(K) = k'$ 化简；和差公式由加法定理相加减后通分得到。]

$"cn"$、$"dn"$ 的和差公式、减法公式、双线性乘积恒等式以及半角公式 $"sn"(u / 2, k)^2 = frac(1 - "cn"(u, k), 1 + "dn"(u, k))$ 及其变体均由同一加法定理给出。把 $u$ 换成 $n u$ 反复迭代，便得到倍元公式。

#theorem[倍元公式][
对每个 $n in bb(N)$ 存在多项式 $P_n, Q_n, S_n in bb(R)[X]$，使
$ "cn"(n u, k) = frac(P_n("cn"(u, k)), Q_n("cn"(u, k))) $，$ "sn"(n u, k) "dn"(n u, k) = frac("sn"(u, k) "dn"(u, k) S_n("cn"(u, k)), Q_n("cn"(u, k))^2) $，
且 $Q_n("cn"(u, k)) > 0$。
]
#proof[对 $n$ 归纳，每一步用加法定理把 $"sn"(u) "dn"(u)$ 表成 $"cn"(u)$ 的代数函数；分母的正性来自 $1 - k^2 (1 - "cn"(u, k)^2)^2 > 0$ 及其高次推广。]

例如 $P_2 = k^2 X^4 + 2 (1 - k^2) X^2 + k^2 - 1$，$Q_2 = 1 - k^2 (1 - X^2)^2$；在双纽线情形 $k^2 = 1 / 2$ 下倍角公式进一步化简，因为 $1 + 2 "cn"^2 - "cn"^4$ 恒为正。

Landen 变换用模的代数变换改变周期。下降变换把 $k_1$ 送到 $(1 - k_1') / (1 + k_1')$，上升变换把 $k$ 送到 $2 sqrt(k) / (1 + k)$，并有
$ K(frac(1 - k_1', 1 + k_1')) = frac(1 + k_1', 2) K(k_1) $，$ K(frac(2 sqrt(k), 1 + k)) = (1 + k) K(k) $。
当 $0 < k_1 < 1$ 时下降变换使 nome 平方。函数关系由
$ "sn"((1 + k_1') u, k) = frac((1 + k_1') "sn"(u, k_1) "cn"(u, k_1), "dn"(u, k_1)) $
给出，振幅的和与差则分别由 $"am"((1 + k_1') u, k)$ 与 $arcsin(k "sn"((1 + k_1') u, k))$ 表达。Glaisher 附属函数满足二次恒等式与一阶方程，例如 $(frac(dif, dif u) "ds")^2 = ("ds"^2 - (1 - k^2)) ("ds"^2 + k^2)$；$"sn"$、$"cn"$、$"sd"$、$"ds"$ 各自满足 Duffing 型二阶方程，在 $k^2 = 1 / 2$ 时退化为三次方程。

#theorem[复雅可比椭圆函数][
由 theta 函数乘积之商定义的 $"sn"(z, k)$、$"cn"(z, k)$、$"dn"(z, k)$ 在实轴上与实函数一致，在 $k = 0$ 时化为 $sin z$、$cos z$、$1$。当 $0 < k^2 < 1$ 时它们在 $bb(C)$ 上亚纯，极点恰好是 $2 m K + (2 n + 1) K' i$，并在极点之外满足加法定理与两条勾股型恒等式。
]
#proof[theta 函数的零点给出极点格；实轴上的一致性由 theta 乘积取实值得到，复恒等式则由解析延拓从实轴推到全平面。]

在极点之外，三条函数在两点取值同时相同当且仅当两点之差属于周期格 $4 K bb(Z) + 4 K' i bb(Z)$；若 $z_1 + z_2 + z_3 + z_4 = 0$，则 $bb(C)^3$ 中的四点 $("cn"(z_j, k), "sn"(z_j, k), "dn"(z_j, k))$ 共面。以 theta 函数实现时，模 $k(tau) = theta_(10)(tau, 0)^2 / theta_(00)(tau, 0)^2$ 在 $S(tau) = -1 / tau$ 与 $T(tau) = tau + 1$ 下分别变为 $k'(tau)$ 与 $i k(tau) / k'(tau)$，相应地 $"sn"(z, k(-1 / tau)) = -i "sc"(i z, k(tau))$，$"sn"(k'(tau) z, k(tau + 1)) = k'(tau) "sd"(z, k(tau))$。

作为对实函数的整体延拓，对任意实模 $k$ 可定义 $"sn"$、$"cn"$、$"dn"$：$k^2 = 1$ 时取 $tanh u$ 与 $1 / cosh u$，$k^2 > 1$ 时用倒数模 $k^(-1)$ 归约，此时仍有 $"sn"^2 + "cn"^2 = 1$、$"dn"^2 + k^2 "sn"^2 = 1$ 与 $abs("sn") <= 1$。当 $k^2 != 1$ 时，$"cn" "sn"$、$"sn" "dn"$、$"dn" "cn"$、$"sn"^2$ 与 $1$ 在任一非退化紧区间上线性无关；在 $k^2 = 1$ 时 $"cn" = "dn"$，此时仅 $tanh / cosh$、$tanh^2$ 与 $1$ 构成无关组。

#definition[不完全贝塔函数][
对实数 $a, b, z$，亚纯不完全贝塔函数定义为
$ B_z(a, b) = z^a sum_(j = 0)^infinity frac((1 - b)_j, j! (a + j)) z^j $，
其中 $(c)_j$ 为 Pochhammer 符号；其第一参数缩放伴随为 $tilde(B)_z(a, b) = z^a {}_2F_1(a, 1 - b; a + 1; z)$。
]

#theorem[不完全贝塔函数的积分表示、导数与反射][
设 $a + n != 0$ 对一切 $n in bb(N)$ 成立。若 $0 < a$ 且 $0 <= z < 1$，则对任意实数 $b$ 有 $ B_z(a, b) = integral_0^z t^(a - 1) (1 - t)^(b - 1) dif t $；在 $(0, 1)$ 上 $ frac(dif, dif z) B_z(a, b) = z^(a - 1) (1 - z)^(b - 1) $；若 $b$ 不是整数，则 $ B_z(a, b) + B_(1 - z)(b, a) = frac(Gamma(a) Gamma(b), Gamma(a + b)) $。
]
#proof[把二项式级数逐项积分并与欧拉积分比较，导数公式由定义级数逐项求导得到，反射恒等式则由两个积分在代换 $t |-> 1 - t$ 下拼接而成。]

同一展开还给出递推 $(a + b) B_z(a + 1, b) + z^a (1 - z)^b = a B_z(a, b)$ 与缩放关系 $a B_z(a, b) = tilde(B)_z(a, b)$；例如 $B_(1/2)(1, -1/2) = 2 sqrt(2) - 2$。与之平行，正则化 Kummer 合流超几何函数 $ tilde(M)(a; b; x) = sum_(n = 0)^infinity frac((a)_n, n! Gamma(b + n)) x^n $ 对一切实参数绝对收敛，并在 Gamma 函数的非正整数极点处保持解析；它满足 Kummer 变换 $tilde(M)(a; b; x) = e^x tilde(M)(b - a; b; -x)$ 与求导公式 $frac(dif, dif x) tilde(M)(a; b; x) = a tilde(M)(a + 1; b + 1; x)$。当 $a > 0$ 时，指数型生成级数给出 $ sum_(n = 0)^infinity frac(x^n, n!) (1 - a - n)_k = (-1)^k Gamma(a) tilde(M)(a; a - k; x) $，而未正则化的 $M(a; a - k; x)$ 在 $k -> infinity$ 时趋于 $1$。

最后一组对象来自自旋玻璃模型。Ising 超立方体 $cal(Q)_N = \{ -1, 1 \}^N$ 上有单点自旋翻转 $F_j$ 与归一化重叠 $ r_N(sigma, tau) = frac(1, N) sum_(j = 1)^N sigma_j tau_j $；对严格递增的 $p$ 元组 $1 <= j_1 < dots < j_p <= N$ 取中心化高斯耦合便得到 $p$-自旋哈密顿量，经典随机能量模型与量子随机能量模型的压力在热力学极限下都有确定的极限。

== 特殊函数：Krätzel 函数、Kilbas–Saigo 函数、连带 Legendre 函数与 Meijer G 函数

Krätzel 函数由一个带幂指数核的广义积分定义，它把修正 Bessel 函数与拉伸指数的 Laplace 积分纳入同一框架。

#definition[Krätzel 函数][设 $rho in bb(R)$，$nu in bb(C)$，$x in bb(R)$。定义
$ Z_rho^nu(x) = integral_0^infinity y^(nu-1) exp(-(y^rho + x/y)) dif y . $
当 $nu$ 为实数时上式取实值，称为实 Krätzel 函数；称参数 $(rho, nu, x)$ 可积，是指被积函数在 $(0, infinity)$ 上可积。]

当 $x > 0$ 时，可积性有精确刻画：可积当且仅当 $rho > 0$ 或 $nu < 0$；若 $rho <= 0$ 且 $nu >= 0$，积分发散。可积时实 Krätzel 函数严格为正，并且关于 $x$ 严格递减。作代换 $y = t^(-1)$ 可得倒数变量的积分表示。特殊值包括：当 $rho != 0$ 且 $nu / rho > 0$ 时 $Z_rho^nu(0) = abs(rho)^(-1) Gamma(nu/rho)$；当 $rho = 0$、$nu < 0$ 时 $Z_0^nu(x) = x^nu e^(-1) Gamma(-nu)$；当 $rho = -1$、$-1 < x$、$nu < 0$ 时 $Z_(-1)^nu(x) = (1+x)^nu Gamma(-nu)$。取 $rho = 1$ 时它化为 Macdonald 修正 Bessel 函数 $K_nu$：$Z_1^nu(x) = 2 x^(nu/2) K_nu(2 sqrt(x))$。在可积域内可在积分号下求导，得 $frac(dif, dif x) Z_rho^nu(x) = -Z_rho^(nu-1)(x)$，因而 $Z_rho^nu$ 在 $(0, infinity)$ 上连续。

#theorem[Krätzel 函数的 Mellin 变换][设 $rho != 0$，$s > 0$，且 $(nu+s)/rho > 0$，则
$ integral_0^infinity x^(s-1) Z_rho^nu(x) dif x = abs(rho)^(-1) Gamma(s) Gamma((nu+s)/rho) . $
反过来，$x^(s-1) Z_rho^nu(x)$ 在 $(0, infinity)$ 上可积，当且仅当 $s > 0$ 且 $(nu+s)/rho > 0$。]

#proof[由 Tonelli 定理交换积分次序，内层关于 $x$ 的积分给出 $y^s Gamma(s)$，剩下的积分经代换 $y^rho = u$ 化为 $abs(rho)^(-1) Gamma((nu+s)/rho)$。被积函数非负，故同一计算同时给出可积性的充要条件。]

作为应用，当 $beta > 0$、$c != 0$、$t > 0$，且 $c < 0$ 或 $p > 0$ 时，拉伸指数的 Laplace 积分可写成 $integral_0^infinity x^(p-1) exp(-(beta x)^c - t x) dif x = beta^(-p) Z_(-c)^(-p)(t/beta)$。

Kilbas–Saigo 函数是 Mittag–Leffler 函数的三参数推广，其系数由 Gamma 函数之比的乘积给出。

#definition[Kilbas–Saigo 函数][设 $alpha, m, l in bb(C)$，令
$ c_n(alpha, m, l) = product_(j=0)^(n-1) frac(Gamma(alpha (j m + l) + 1), Gamma(alpha (j m + l + 1) + 1)), quad c_0(alpha, m, l) = 1, $
并定义 $ E_(alpha, m, l)(z) = sum_(n=0)^infinity c_n(alpha, m, l) z^n $；参数全为实数时，取该级数的实部。]

当 $alpha > 0$、$m > 0$ 且 $l$ 为实数时，级数的绝对值级数对每个半径收敛，因此 $E_(alpha, m, l)$ 是整函数，可逐项求导任意次，并在任意点处有整体 Taylor 展开。特例有 $E_(1,1,0)(z) = e^z$、$E_(1,m,m-1)(z) = e^(z/m)$，而 $E_(alpha,1,0)$ 正是 Mittag–Leffler 函数 $E_alpha$。

另一类常见的特殊函数是神经网络中的激活函数：$sigma(x) = (1+e^(-x))^(-1)$ 为 logistic sigmoid，$beta^(-1) log(1+e^(beta x))$ 为带温度参数的 softplus，$max(x,0)$ 为线性整流单元，$cases(x & "若" x >= 0, alpha x & "否则")$ 为带负斜率的渗漏整流单元，而 $x sigma(x)$ 为 Swish 函数。

连带 Legendre 函数在右半平面上由正则化 Gauss 超几何函数 $F$ 给出。

#definition[第一类连带 Legendre 函数][对 $nu, mu, z in bb(C)$，$"Re" z > 0$，$z != 1$，定义
$ P_nu^mu(z) = lr((frac(z+1, z-1)))^(mu/2) lr((frac(z+1, 2)))^nu F(-nu, -nu-mu; 1-mu; frac(z-1, z+1)) . $
在 $(1, infinity)$ 上取实部，得到实的第一类连带 Legendre 函数。]

固定 $mu$ 与 $z$ 时它关于次数 $nu$ 是整函数，固定次数与阶时关于 $z$ 在 $"Re" z > 1$ 上解析，实函数则在 $(1, infinity)$ 上光滑。基本的对称性与取值有 $P_(-nu-1)^mu(z) = P_nu^mu(z)$、$P_0^mu(z) = Gamma(1-mu)^(-1) lr((frac(z+1, z-1)))^(mu/2)$，以及当整数 $p < m$ 时 $P_p^m = 0$。对整数次与阶成立 Rodrigues 公式 $P_p^m(x) = (x^2-1)^(m/2) frac(dif^m, dif x^m) P_p(x)$ 与负阶对称 $P_p^(-m) = frac((p-m)!, (p+m)!) P_p^m$。一般的升阶算子与三项递推分别为
$ P_nu^(mu+1)(x) = sqrt(x^2-1) frac(dif, dif x) P_nu^mu(x) - frac(mu x, sqrt(x^2-1)) P_nu^mu(x) , $
$ (nu-mu+1) P_(nu+1)^mu(z) - (2nu+1) z P_nu^mu(z) + (nu+mu) P_(nu-1)^mu(z) = 0 . $
关于次数的导数有 Szmytkowski 公式：当 $m >= p+1$ 时，$lr([frac(partial, partial nu) P_nu^m(z)])_(nu=p) = (-1)^(p+m+1) (p+m)! (m-p-1)! P_p^(-m)(z)$；当 $0 <= m <= p$ 时，导数是 $P_p^m(x) log frac(x+1, 2)$ 与涉及双伽马函数 $psi$ 的项及一个有限和的组合，其 $m = 0$ 与 $m = p$ 的情形可化为单重和。两种情形下，次数与自变量的混合偏导可交换。

以连带 Legendre 函数为系数，可以展开环向的幂律核。记 Neumann 因子 $epsilon_n$ 在 $n = 0$ 时取 $1$、其余取 $2$，则对 $eta > 0$ 与避开负整数的 $nu$，核 $(cosh eta - cos psi)^nu$ 展开为余弦级数，其第 $n$ 项由 $epsilon_n cos(n psi)$ 与在 $cosh eta$ 处取值的连带 Legendre 函数相乘得到。其项由与 $nu$、$psi$ 无关的几何级数控制，故可对 $nu$ 逐项求导；$nu = -1$ 给出 $(cosh eta - cos psi)^(-1)$ 的展开，对 $nu$ 求导给出对数核的展开，正整数次幂则只有有限项。绝对可和的余弦级数的系数由其和唯一确定。

Meijer G 函数由 Mellin–Barnes 竖直围道积分定义，是统一上述各类积分的通用记号。

#definition[Meijer G 函数][设 $0 <= m <= q$，$0 <= n <= p$，$a_1, dots, a_p$ 与 $b_1, dots, b_q$ 为复参数，$sigma in bb(R)$。定义
$ G_(p,q)^(m,n)(z | a ; b) = frac(1, 2 pi upright(i)) integral_(sigma - upright(i) infinity)^(sigma + upright(i) infinity) frac(product_(j=1)^m Gamma(b_j - s) product_(i=1)^n Gamma(1 - a_i + s), product_(j=m+1)^q Gamma(1 - b_j + s) product_(i=n+1)^p Gamma(a_i - s)) z^s dif s . $
]

#theorem[Meijer G 函数的典型化简][对 $z > 0$ 与实参数有
$ G_(0,2)^(2,0)(z | - ; b_0, b_1) = 2 z^((b_0+b_1)/2) K_(b_0-b_1)(2 sqrt(z)), quad G_(1,2)^(1,1)(z | 1 ; alpha, 0) = gamma(alpha, z) , $
其中 $gamma(alpha, z)$ 为下不完全 Gamma 函数；特别地 $G_(0,2)^(2,0)(z | - ; 1/2, 0) = sqrt(pi) e^(-2 sqrt(z))$，$G_(1,2)^(1,1)(z | 1 ; 1, 0) = 1 - e^(-z)$。]

#proof[沿竖直线用 Stirling 估计控制 Gamma 商在无穷远处的衰减，再把围道向左或向右平移并累加所越过的简单极点处的留数，所得超几何级数与已知的 Bessel 函数及不完全 Gamma 函数的展开逐项比较。]

Meijer G 函数在保持分块的参数置换下不变，并满足幂次平移恒等式 $G_(p,q)^(m,n)(z | a+c ; b+c) = z^c G_(p,q)^(m,n)(z | a ; b)$；最简单的情形是 $G_(0,1)^(1,0)(z | - ; b_0) = z^(b_0) e^(-z)$。其 Mellin 变换为 Gamma 乘积，由此得到 Erdélyi–Kober 型的截断幂积分
$ integral_0^T t^alpha G_(0,2)^(2,0)(t | - ; b_0, b_1) dif t = T^(1+alpha) G_(1,3)^(2,1)(T | -alpha ; b_0, b_1, -1-alpha) , $
以及 $G_(0,2)^(2,0)$ 与 $G_(1,3)^(2,1)$ 的 Mellin 卷积等于一个 $G_(3,3)^(2,3)$；收敛带之外极点分离失效，卷积积分不可积。幂加权下不完全 Gamma 函数的 Laplace 变换由 $G_(2,2)^(1,2)$ 给出，其 $alpha = 1$ 的情形化为 $log(1+z)$；另一族指数–Beta 型的 Mellin–Barnes 积分则可沿任意允许的竖直线化为 $(0, infinity)$ 上的正常积分。留数展开的一般形式有两种：向左平移围道得到 Slater 展开，把 $G_(p,p)^(p,0)(u)$ 在 $0 < u < 1$ 上表为有限个 ${}_p F_(p-1)$ 之和；向右平移则给出 $G_(4,4)^(4,1)$ 的右围道留数展开。同一套围道平移工具还可证明广义超几何函数 ${}_p F_q$ 的 Barnes–Mellin 积分表示，以及 Gamma–对数积分的 Mellin–Barnes 表示。

== 修正 Bessel 函数

第一类修正 Bessel 函数由超几何级数给出：对 $nu in bb(C)$ 与 $z in bb(C)$，$I_nu(z)$ 等于 $(z/2)^nu$ 乘以参数为 $nu+1$ 的零阶正则化超几何函数在 $(z/2)^2$ 处的值。整数阶时 $I_n$ 是整函数，满足 $I_n(-z) = (-1)^n I_n(z)$ 与 $I_(-n)(z) = I_n(z)$，并有 $I_n(z) = (-i)^n J_n(i z)$；一般阶时它在去掉负实轴的裂缝平面上全纯，沿正实轴与实函数 $I_nu(x)$ 一致。整数阶实函数在 $bb(R)$ 上光滑。第二类修正 Bessel 函数又称 Macdonald 函数，由 Schläfli 双曲积分给出。

#definition[Macdonald 函数][
对 $nu, x in bb(R)$，令
$ K_nu(x) = integral_0^infinity e^(-x cosh t) cosh(nu t) dif t . $
]

#theorem[可积域与基本性质][
对每个 $nu in bb(R)$，上述积分的被积函数在 $(0, infinity)$ 上可积当且仅当 $x > 0$。此时 $K_nu(x) > 0$ 且 $K_(-nu)(x) = K_nu(x)$；对 $0 < x <= y$ 有 $K_nu(y) <= K_nu(x)$，对 $0 <= mu <= nu$ 有 $K_mu(x) <= K_nu(x)$。此外 $K_nu$ 在 $(0, infinity)$ 上光滑且完全单调。
]
#proof[
$x > 0$ 时被积函数受 $e^(-x cosh t)$ 的双指数衰减控制，而 $x <= 0$ 时它在 $(0, infinity)$ 上不趋于零。其余断言由积分号下的比较得到，完全单调性则来自 Basset–Macdonald 表示中指数核的各阶导数符号。
]

两类函数都满足修正 Bessel 微分方程
$ z^2 y''(z) + z y'(z) - (z^2 + nu^2) y(z) = 0 , $
并由相邻阶递推相联系：
$ 2 nu I_nu(z) = z (I_(nu-1)(z) - I_(nu+1)(z)) , quad K_(nu+1)(x) - K_(nu-1)(x) = (2 nu)/x K_nu(x) . $
相应地 $I_nu'(z) = (I_(nu-1)(z) + I_(nu+1)(z))/2$，$K_nu'(x) = -(K_(nu-1)(x) + K_(nu+1)(x))/2$。实阶、实自变量时二者由 Macdonald 联络公式
$ 2 sin(pi nu) K_nu(x) = pi (I_(-nu)(x) - I_nu(x)) $
相联系，其 Wronskian 为 $I_nu(x) K_nu'(x) - I_nu'(x) K_nu(x) = -1/x$；由此可得严格的 Turán 型不等式 $K_nu(x)^2 < K_(nu-1)(x) K_(nu+1)(x)$。整数阶时 $I_n$ 由 Laurent 生成级数刻画：对 $t != 0$，
$ sum_(n in bb(Z)) I_n(z) t^n = exp(z (t + t^(-1))/2) . $

#theorem[积分表示][
设 $-1/2 < nu$。对任意 $z in bb(C)$ 有 Poisson 表示
$ I_nu(z) = (z/2)^nu / (Gamma(nu + 1/2) sqrt(pi)) integral_(-1)^1 e^(z s) (1 - s^2)^(nu - 1/2) dif s ; $
对 $x > 0$ 有 Basset–Macdonald 表示
$ K_nu(x) = 1/2 integral_0^infinity u^(nu - 1) e^(-(x/2)(u + u^(-1))) dif u ; $
整数阶时还有 Parseval 表示
$ I_n(z) = 1/pi integral_0^pi e^(z cos theta) cos(n theta) dif theta . $
]

#theorem[渐近与估计][
对任意 $nu in bb(R)$，当 $x -> infinity$ 时
$ K_nu(x) tilde.eq sqrt(pi/(2x)) e^(-x) , quad I_nu(x) tilde.eq e^x / sqrt(2 pi x) ; $
对 $nu > 0$ 有 $x^nu K_nu(x) -> 2^(nu-1) Gamma(nu)$ 当 $x -> 0^+$；固定 $z > 0$ 时
$ K_nu(z) tilde.eq sqrt(pi/(2 nu)) (e z/(2 nu))^(-nu) , quad nu -> infinity . $
对 $|nu| < s$ 有 Mellin 变换
$ integral_0^infinity x^(s-1) K_nu(x) dif x = 2^(s-2) Gamma((s - nu)/2) Gamma((s + nu)/2) . $
更精确地，对每个实阶存在常数 $C > 0$，使 $x >= 1$ 时
$ abs(K_nu(x) - sqrt(pi/(2x)) e^(-x) (1 + (4 nu^2 - 1)/(8x))) <= C x^(-5/2) e^(-x) , $
且对数导数满足 $abs(K_nu'(x)/K_nu(x) + 1 + 1/(2x)) <= C/x^2$。
]
#proof[
各式的首项分别由 Laplace 方法、Schläfli 积分的端点展开与 Stirling 公式给出；Mellin 变换由 Basset–Macdonald 表示逐项积分得到。
]

此外有对阶一致的估计：当 $x >= 1$ 时 $e^(-x-1)/sqrt(x) <= K_nu(x)$ 且 $1/K_nu(x) <= e sqrt(x) e^x$；对任意 $x > 0$ 有 $K_nu(x) <= sqrt(2 pi / x) e^(-x + nu^2/(2x))$。$I_nu$ 的大阶渐近由 Debye 指数 $eta(z) = sqrt(1 + z^2) + log(z/(1 + sqrt(1 + z^2)))$ 控制：在正紧区间上一致地 $|log I_nu(nu z) - nu eta(z)| = O(log nu)$。

#proposition[修正 Bessel 比值][
设 $-1/2 <= nu$，令 $A_nu(kappa) = I_(nu+1)(kappa)/I_nu(kappa)$，并令 $A_nu(0) = 0$。则 $A_nu$ 是 $bb(R)$ 上严格递增的实解析函数，值域为 $(-1, 1)$，且在 $kappa != 0$ 处满足 Riccati 方程
$ A_nu'(kappa) = 1 - (2 nu + 1)/kappa A_nu(kappa) - A_nu(kappa)^2 . $
]
#proof[
把微分方程与相邻阶递推代入商的求导公式即可；严格单调性与值域由 Poisson 表示给出的 $|A_nu| < 1$、$A_nu' > 0$ 及 $kappa -> infinity$ 时的极限 $1$ 得到。
]

对 $nu >= 0$ 与 $x > 0$，比值满足根式下界 $x/((nu + 1) + sqrt((nu + 1)^2 + x^2)) < A_nu(x)$，而去奇异化的商 $A_nu(x)/x$ 在 $(0, infinity)$ 上严格递减。于是 $A_nu$ 把 $bb(R)$ 双射到 $(-1, 1)$，其反函数仍实解析且在原点处的导数为 $2(nu+1)$；基准情形为 $A_(-1/2)(kappa) = tanh kappa$。

对 $x > 0$ 有半整数闭式 $K_(1/2)(x) = sqrt(pi/(2x)) e^(-x)$、$I_(-1/2)(x) = sqrt(2/(pi x)) cosh x$ 与 $I_(3/2)(x) = sqrt(2/(pi x))(cosh x - (sinh x)/x)$。

阶导数可由 Schläfli 积分关于参数求导得到：$(partial K_nu(x))/(partial nu) = integral_0^infinity e^(-x cosh t) t sinh(nu t) dif t$，在 $nu = 1/2$ 处其值由指数积分 $E_1(2x)$ 表出。复阶、复自变量的理论同样成立：$K_nu$ 在右半平面全纯，并对 $op("Re") w > 0$ 有 $(2 pi r w)^(1/2) e^(-r w) I_nu(r w) -> 1$ 当 $r -> infinity$；在裂缝平面上 $K_nu$ 由弯曲轮廓的 Schläfli 积分延拓，满足 Schwarz 反射，整数阶时其单值化分支沿 $w arrow.r w + m pi i$ 的变化由 $I_n(e^w)$ 的项给出。纯虚阶的 $K_(i r)$ 由 Schläfli 余弦积分定义，满足 $K_(i r)(y) = K_0(y)$ 于 $r = 0$、关于 $r$ 为偶函数，且
$ abs(K_(i r)(y)) <= K_0(y) <= sqrt(pi/(2y)) e^(-y) ; $
它满足方程 $y^2 K_(i r)''(y) + y K_(i r)'(y) - (y^2 - r^2) K_(i r)(y) = 0$，因而 $sqrt(y) K_(i r)(c y)$ 是双曲 Laplace 算子的特征模，特征值为 $-(r^2 + 1/4)$。其小参数展开的主项由 $Gamma(1 + i r)$ 的相位决定，余项为 $O(y^2)$。

#remark[复平面上的进一步性质][
对实阶 $nu$，$K_nu$ 在右半平面上无零点，并在开第一象限内满足 Pick 正性 $op("Im")(w K_nu(w)/K_(nu+1)(w)) > 0$；同一区域内有 Hankel 联络 $K_nu(w) = -(pi i)/2 e^(-i pi nu/2) H_nu^((2))(-i w)$。实阶 $nu$ 与 $op("Re") z > 0$ 时 Lommel 交叉乘积恒等式 $I_nu(z) K_(nu+1)(z) + I_(nu+1)(z) K_nu(z) = 1/z$ 仍然成立。
]

应用方面，Yukawa 核的 Fourier 余弦变换由 $K_0$、$K_1$ 给出，例如
$ integral_0^infinity e^(-alpha sqrt(p^2 + beta^2))/sqrt(p^2 + beta^2) cos(gamma p) dif p = K_0(beta sqrt(alpha^2 + gamma^2)) ; $
有限区间上的核 $I_0(K sqrt(a^2 - u^2))$ 的 Fourier 变换有闭式 $2 sinh(a R)/R$，其中 $R^2 = K^2 - theta^2$；比值 $K_nu(sqrt(x))/(sqrt(x) K_(nu+1)(sqrt(x)))$ 是 Stieltjes 函数，其谱密度由 $J_(nu+1)$ 与 $Y_(nu+1)$ 的平方和给出；一维电报方程的基本解由 $I_0$ 与 $I_1$ 构成，并在抛物缩放下收敛到高斯热核。

== 抛物柱函数、多重伽马函数与多重正弦函数

#definition[Weber 抛物柱函数][设 $a, z in bb(C)$。抛物柱函数 $U_"p"(a,z)$ 由 Kummer 合流超几何函数 $M$ 按标准公式组合而成，系数中出现 $sqrt(pi) e^(-z^2/4)$ 以及 $2^(-a/2-1/4)/Gamma(3/4+a/2)$ 与 $2^(-a/2+1/4) z/Gamma(1/4+a/2)$，因而对一切 $a, z$ 无条件定义。当 $op("Re")(a+1/2) > 0$ 时它有 Laplace–Gaussian 积分表示
$ U_"p"(a,z) = e^(-z^2/4)/Gamma(a+1/2) integral_0^infinity t^(a-1/2) e^(-t^2/2 - z t) dif t, $
且把积分射线旋转角度 $psi$（$abs(psi) < pi/4$）不改变其值。]

#theorem[抛物柱函数的性质与渐近展开][对每个 $a in bb(C)$，函数 $z |-> U_"p"(a,z)$ 整，满足 Weber 方程 $U_"p"''(a,z) - (z^2/4+a) U_"p"(a,z) = 0$，以及升阶微分递推与三项递推
$ U_"p"'(a,z) = -(z/2) U_"p"(a,z) - (a+1/2) U_"p"(a+1,z), quad U_"p"(a-1,z) = z U_"p"(a,z) + (a+1/2) U_"p"(a+1,z). $
反射 Wronskian 恒等于 $sqrt(2 pi)/Gamma(a+1/2)$，$U_"p"(a,·)$ 与其导数不会同时为零，故其零点全为单零点。记 $P_s(a) = (-1)^s (a+1/2)_(2s)/(s! 2^s)$，则对任意 $N$ 与 $0 < delta < 3 pi/4$，在扇形 $abs(op("arg") z) <= 3 pi/4 - delta$、$abs(z) >= 1$ 上一致地有
$ U_"p"(a,z) = e^(-z^2/4) z^(-a-1/2) lr(( sum_(s<N) P_s(a) z^(-2s) + O(z^(-2N)) )). $
在扇形 $pi/4 + delta <= op("arg") z <= 5 pi/4 - delta$ 内须加上 Stokes 开关的指数增长项；特别地，沿负实轴且 $a = 1/2$ 时主展开失效。]

#proof[微分方程、递推与 Wronskian 恒等式由 Kummer 函数的相应性质直接代入得到。渐近展开则是在旋转后的射线上对积分表示施行 Laplace 方法，余项由一致的高斯型估计给出；越过 $abs(op("arg") z) = 3 pi/4$ 时另一鞍点的贡献被开启。]

参数取半整数时函数有闭形式：$U_"p"(-1/2,z) = e^(-z^2/4)$，$U_"p"(-3/2,z) = z e^(-z^2/4)$，沿实轴 $U_"p"(1/2,x) = sqrt(pi/2) e^(x^2/4) op("erfc")(x/sqrt(2))$，此时展开的系数与 $op("erfc")$ 的渐近系数一致，而在 $a = -1/2$ 时展开精确终止。连接公式把 $U_"p"(a,z)$ 表为 $U_"p"(a,-z)$ 与 $U_"p"(-a,-i z)$ 的线性组合，其系数为 $e^(-i pi (a+1/2))$ 与 $sqrt(2 pi) e^(-i pi (a-1/2)/2)/Gamma(a+1/2)$。在 $U_"p"(a,z) != 0$ 处，比值 $w(z) = -(a+1/2) U_"p"(a+1,z)/U_"p"(a,z)$ 满足 Riccati 方程 $w' = (a+1/2) + z w - w^2$。

#definition[Cornu–Bloch 对角传播子][设 $mu in bb(C)$，$a, s in bb(R)$。Cornu–Bloch 自旋方程组为
$ U'(s) = -(mu/4) e^(-i s^2) V(s), quad V'(s) = e^(i s^2) U(s). $
以 $a$ 为基点的基本解记为 $(U_a(mu,s), V_a(mu,s))$，对角传播子定义为 $Z(mu; a,b) = 2 U_a(mu,b) overline(U_a(bar(mu),b)) - 1$；对实耦合 $lambda$ 令 $Z_lambda(a,b) = op("Re") Z(lambda^2; a,b)$。]

方程组的解若在某点为零则恒为零。任意解与伴随方程的解之间有守恒配对 $U U_a + (mu/4) V V_a$；基本解满足
$ U_a(mu,s) overline(U_a(bar(mu),s)) + (mu/4) V_a(mu,s) overline(V_a(bar(mu),s)) = 1, $
故 $Z(mu;a,b) = U_a U_a^ast - (mu/4) V_a V_a^ast$。基点 $a=0$ 时 $U_0$ 为偶函数、$V_0$ 为奇函数。传播子满足反射与加倍对称 $Z(mu;-R,0) = Z(mu;0,R)$、$Z(mu;-R,R) = 2 Z(mu;0,R)^2 - 1$，在 $mu$ 为实数时取实值，并对上端点连续。它满足 Volterra 积分方程
$ Z(mu;a,b) = 1 - mu integral_a^b integral_a^(s_1) cos(s_1^2 - s_2^2) Z(mu;a,s_2) dif s_2 dif s_1. $

#theorem[Cornu–Bloch 传播子的极限][设 $mu = lambda^2 >= 0$。由 Weber 抛物柱积分
$ h_(plus.minus)(alpha,s) = integral_0^infinity t^(-i alpha) e^(-t^2/2 plus.minus (1-i) s t) dif t $
所给出的解给出
$ lim_(R -> infinity) Z(mu;0,R) = e^(-pi mu/8), quad lim_(R -> infinity) Z_lambda(-R,R) = 2 e^(-pi lambda^2/4) - 1. $]

#proof[把 Volterra 方程与 $h_(plus.minus)$ 的积分表示相比较，并用复 Laplace–Gamma 恒等式 $integral_0^infinity t^(z-1) e^(-c t) dif t = c^(-z) Gamma(z)$（$op("Re") z, op("Re") c > 0$）计算主导项。]

多重 Mittag-Leffler 函数为
$ E_(beta,beta_0)(s_1, dots, s_m) = sum_(k=0)^infinity sum_(kappa_1+dots+kappa_m=k) frac(k!, kappa_1! dots kappa_m!) frac(product_(j=1)^m s_j^(kappa_j), Gamma(beta_0 + sum_(j=1)^m beta_j kappa_j)), $
相应的分数阶核为 $cal(F)_(mu,beta)(t;a) = t^(beta-1) E_(mu,beta)(-a_1 t^(mu_1), dots, -a_m t^(mu_m))$。当所有 $beta_j > 0$ 时该级数绝对收敛，并给出 $bb(R)^m$ 上的连续函数；它对指标置换不变，$m=1$ 时退化为一维 Mittag-Leffler 函数，$s_j=0$ 时可删去第 $j$ 个坐标，且 $E_(beta,beta_0)(0) = 1/Gamma(beta_0)$。Li–Liu–Yamamoto 参数平移恒等式成立。当 $mu_j > 0$、$beta > 0$、$a_j >= 0$ 且 $sum_(j=1)^m a_j p^(-mu_j) < 1$ 时，核在 $(0,infinity)$ 上可积，其单边 Laplace 变换可逐项求出。

#theorem[核的完全单调性][若 $m >= 1$，$0 < mu_j <= beta <= 1$，$a_j >= 0$，则 $t |-> cal(F)_(mu,beta)(t;a)$ 在 $(0,infinity)$ 上完全单调，特别地处处非负。]

#proof[沿用预解式方法：由核所满足的积分方程逐步推出各阶导数的符号。]

分数阶积分满足 $I_(0^+)^alpha cal(F)_(mu,beta)(·;c) = cal(F)_(mu,beta+alpha)(·;c)$，并有 Luchko–Gorenflo 预解恒等式
$ cal(F)_(mu,beta)(t;c) + sum_(j=1)^m c_j (I_(0^+)^(mu_j) cal(F)_(mu,beta)(·;c))(t) = t^(beta-1)/Gamma(beta). $
由此，Volterra 卷积 $w = cal(F)_(mu,alpha) * v$ 给出相应多指标分数阶方程的解；多阶 Caputo 齐次初值问题的解为 $y(t) = 1 - lambda t^(alpha_1) E_(mu,1+alpha_1)(-c_1 t^(mu_1), dots, -c_(n+1) t^(mu_(n+1)))$，且可经参数平移恒等式分解为正项之和。

Barnes–Choi–Srivastava 多重伽马函数由 Weierstrass 标准乘积定义：$Gamma_n(z)^(-1) = e^(-Q_n(z-1)) product_(k>=0) E_n(z/(k+1))^(binom(n-1+k,n-1))$ 为整函数，其中 $E_n$ 为 $n$ 阶 Weierstrass 初等因子，$Q_n$ 为由 $Q_1 = -gamma_"E" X$ 递归确定的归一化多项式，而 $Gamma_n$ 为其倒数，在 $bb(C)$ 上亚纯。位移方程为 $Gamma_(n+1)(z+1) = Gamma_(n+1)(z)/Gamma_n(z)$。在 $(0,infinity)$ 上 $Gamma_n$ 取正值且实解析，$log Gamma_n$ 的各阶导数有高阶部分分式级数。Duke 多项式 $D_(k,l)(z) = sum_(j=1)^l binom(l-1,j-1) (-1)^(j+k) (j-z)^(k-1)$（$k,l >= 1$，否则为零）在 $k<l$ 时恒为零，并满足有限差分递推 $D_(k,l)(z+1) - D_(k,l+1)(z+1) = D_(k,l)(z)$ 与二项式重组恒等式 $sum_(l=1)^k D_(k,l)(x) binom(m+l-1,l-1) = (x+m)^(k-1)$。

#theorem[Adamchik 恒等式][对整数 $k >= 1$ 与 $x > 0$，Hurwitz zeta 函数在 $s = 1-k$ 处的导数的实部减去 $zeta'(1-k)$ 的实部，等于 $sum_(l=1)^k D_(k,l)(x) log Gamma_l(x)$。Dirichlet $L$ 函数在非正整数处的导数亦由 Duke–Imamoglu 公式用同一组多项式与 $log Gamma_l$ 表示。]

Koyama–Kurokawa 规范化为 $Gamma_1(s) = Gamma(s)/sqrt(2 pi)$，$S_1(s) = Gamma_1(s)^(-1) Gamma_1(1-s)^(-1) = 2 sin(pi s)$，以及 $Gamma_2(s) = e^(zeta'(-1)) (2 pi)^((s-1)/2)/G(s)$，$S_2(s) = Gamma_2(s)^(-1) Gamma_2(2-s) = (2 pi)^(1-s) G(s)/G(2-s)$，其中 $G$ 为 Barnes $G$ 函数。位移关系 $Gamma_2(s+1) = Gamma_2(s) Gamma_1(s)^(-1)$ 与 $S_2(s+1) = S_2(s) S_1(s)^(-1)$、反射 $S_2(s) S_2(2-s) = 1$ 及对数导数 $S_2'(s)/S_2(s) = pi (1-s) cot(pi s)$ 均成立，且 $S_2(1) = 1$、$S_2(1/2) = sqrt(2)$。Selberg 相位积分 $I(s) = (s-1/2) integral_0^1 pi u (s-1/2) tan(pi u (s-1/2)) dif u$ 在临界带内满足 $I'(s) = pi (s-1/2) tan(pi (s-1/2))$，并有 $exp(-2 n I(s)) = (S_2(s) S_2(s+1))^(-n)$。

Kurokawa 多重正弦由 $cal(S)_1(z) = 2 sin(pi z)$ 及高阶 Weierstrass 初等因子乘积定义，乘积无条件收敛；奇数阶 $r >= 2$ 时 $cal(S)_r$ 为整函数，零点恰为 $bb(Z) without {0}$。三重余弦 $cal(C)_3$ 由相应乘积定义，倍角公式为 $cal(S)_3(2z) = cal(S)_3(z)^4 cal(C)_3(z)^4$。二重正弦满足 $cal(S)_2(z) = e^z product_(n>=1) ((1 - z/n)/(1 + z/n))^n e^(2z) = (2 pi)^z G(1-z)/G(1+z)$，与 $S_2(1-z)$ 一致，并有 $cal(S)_2'(z)/cal(S)_2(z) = pi z cot(pi z)$ 与反演 $cal(S)_2(-z) = cal(S)_2(z)^(-1)$。在 $x in (0,1)$ 上有 Clausen 表示
$ cal(S)_2(x) = (2 sin(pi x))^x exp("Cl"_2(2 pi x)/(2 pi)), quad cal(S)_3(x) = (2 sin(pi x))^(x^2) exp(x/pi "Cl"_2(2 pi x) + ("Cl"_3(2 pi x) - zeta(3))/(2 pi^2)), $
由此得到特殊值 $cal(S)_2(1/4) = 2^(1/8) e^(G_"cat"/(2 pi))$、$cal(S)_3(1/2) = 2^(1/4) e^(-7 zeta(3)/(8 pi^2))$、$cal(C)_3(1/4) = 2^(1/32) e^(21 zeta(3)/(64 pi^2) - G_"cat"/(4 pi))$，其中 $G_"cat"$ 为 Catalan 常数；此外 $cal(S)_3'(1) = -2 pi$，并有 $pi = e^(3/2) product_(n>=2) e (1 - 1/n^2)^(n^2)$。

== 球面弦距、Rogers 对数与配置 Beta 积分

把复平面用球极投影补成黎曼球面 $hat(bb(C)) = bb(C) union \{infinity\}$，并把 $z in bb(C)$ 的球极逆像记作 $hat(z)$，它是单位球面 $S^2 subset bb(R)^3$ 上的点。

#definition[弦距、球面测度与根距][
弦距 $d(z, w) = frac(1, 2) norm(hat(z) - hat(w))$ 取值于 $[0, 1]$。球面面积测度是平面勒贝格测度关于密度 $z mapsto (1 + norm(z)^2)^(-2)$ 的加权。实轴上到根集 $\{0, 1\}$ 的距离记作 $rho(x) = min(abs(x), abs(1 - x))$，两点距离为 $abs(x - y)$。
]

球面测度满足两类径向估计：以原点为中心、半径 $r$ 的小圆盘上，以 $norm(z)^gamma$ 为权的径向积分在 $gamma > -2$ 时有界；在 $norm(z) >= r$ 的外部环域上，相应积分在 $gamma < -2$ 时有界。在 $(0, 1)$ 上以 $rho$ 为根距时，同样的两类估计分别要求 $gamma > -1$ 与 $gamma < -1$。连同乘积测度的积分恒等式，它们构成下文聚类估计的输入。

Rogers 对数由二对数函数加上一个对数修正项得到。

#theorem[Rogers 对数的积分表示与反射公式][
对 $x in [0, 1]$，令
$ cal(L)(x) = op("Li")_2(x) + frac(1, 2) log x log(1 - x) . $
则
$ cal(L)(x) = -frac(1, 2) integral_0^x lr(( frac(log(1 - t), t) + frac(log t, 1 - t) )) dif t , $
并且 $cal(L)(x) + cal(L)(1 - x) = pi^2 / 6$。函数 $cal(L)$ 在 $[0, 1]$ 上连续且严格递增，在 $(0, 1]$ 上为正，在 $[0, 1)$ 上满足 $cal(L)(x) < pi^2 / 6$。
]

#proof[二对数函数的 Euler 积分给出第一项，对 $log x log(1 - x)$ 分部积分得到第二项，两项合并即得所述积分表示；反射公式由被积函数在变换 $t mapsto 1 - t$ 下的对称性得到。在 $(0, 1)$ 上求导得 $cal(L)'(x) = -frac(1, 2) lr(( frac(log(1 - x), x) + frac(log x, 1 - x) )) > 0$，端点值由连续性确定。]

Abel 五项关系断言，对 $x, y in (0, 1)$，
$ cal(L)(x) + cal(L)(y) = cal(L)(x y) + cal(L)(frac(x(1 - y), 1 - x y)) + cal(L)(frac(y(1 - x), 1 - x y)) . $
它给出 $cal(L)(1 / 2) = pi^2 / 12$ 与黄金比取值 $cal(L)(phi^(-2)) = pi^2 / 15$，以及 $0 < cal(L)(phi^(-2)) < cal(L)(1 / 2) < cal(L)(phi^(-1)) < cal(L)(1)$。级数方面有 Richmond–Szekeres 恒等式 $sum_(n=0)^infinity cal(L)(1 / (n + 2)^2) = pi^2 / 6$，以及带两个整数参数与两个 $(0, 1)$ 内参数的 Hoorfar–Qi 伸缩级数恒等式。

#lemma[Hepp 扇区聚类可积性][
设 $(X, mu)$ 为 $sigma$-有限测度空间，$rho : X -> bb(R)$ 与 $delta : X times X -> bb(R)$ 分别为根距与对称的两点距离，并满足上述两类环域估计。则当 $-1 / n < theta$ 且每个 $alpha_i + (n - 1) theta > 0$ 时，核
$ product_(i=0)^(n-1) rho(x_i)^(alpha_i) product_(i < j) delta(x_i, x_j)^(2 theta) $
在 $X^n$ 上可积。
]

#proof[取边权按非增序排列的最小生成树，并令瓶颈边指标为使两个顶点在后缀子图中仍连通的最小指标；剥去一个非根叶子，把该边的权转移给相邻指标，可以保持严格上尾和估计。逐层剥叶后只剩根距的环域估计。若 $mu$ 非原子且对角线可测，则各非对角坐标超平面的测度为零。]

这个引理作用于绝对 Dotsenko–Fateev 核 $product_i norm(z_i)^(2 sigma - 2) norm(1 - z_i)^(2 tau - 2) product_(i < j) norm(z_i - z_j)^(4 theta)$：在 Forrester–Warnaar 收敛条件下它在 $bb(C)^n$ 上可积，并且在收敛区域内的紧参数盒上有一致可积控制。实 Selberg 核 $product_i abs(x_i)^(sigma - 1) abs(1 - x_i)^(tau - 1) product_(i < j) abs(x_i - x_j)^(2 theta)$ 在 $(0, 1)^n$ 上有同样的结论。球面版本把三个极点 $0, 1, infinity$ 的指数记作 $alpha_0, alpha_1, alpha_2$，以弦距代替欧氏距离，在 $alpha_0, alpha_1, alpha_2 > 0$ 与上述耦合条件下于 $bb(C)^n$ 上可积。

#proposition[Neretin 插值映射的雅可比][
给定互异结点 $z_0, dots, z_(m-1)$，主坐标为
$ x_alpha = -frac(product_(p=0)^m (u_p - z_alpha), product_(beta != alpha) (z_beta - z_alpha)), quad y = sum_(p=0)^m u_p - sum_(beta=0)^(m-1) z_beta . $
其雅可比行列式等于 $(-1)^(m(m-1)/2)$ 乘以 $product_(p < q)(u_p - u_q) / product_(alpha < beta)(z_beta - z_alpha)$；对偶坐标 $w_p = frac(product_alpha (z_alpha - u_p), product_(q != p)(u_q - u_p))$ 的雅可比行列式是它的倒数再乘以符号 $(-1)^(m(m+1)/2)$。复 Fréchet 导数由相应矩阵给出，实雅可比的绝对值为 $norm(op("det"))^2$。
]

#proof[把 $product_p (X - u_p)$ 按结点作部分分式展开即可读出坐标与雅可比矩阵的各行，行列式由 Vandermonde 乘积的比较得到。实部 Weyl 腔两两不交且其并的补集为零测集，故在腔上作变量替换得到 $(m + 1)!$ 倍的积分公式。]

#theorem[单纯形 Beta 积分的 Gamma 商][
设 $a_0, dots, a_n in bb(C)$ 且 $op("Re")(a_j) > 0$。则
$ integral_((0, infinity)^n) frac(product_(i=0)^(n-1) t_i^(a_i - 1), lr((1 + sum_(i=0)^(n-1) t_i)^(sum_(j=0)^n a_j))) dif t = frac(product_(j=0)^n op("Gamma")(a_j), op("Gamma")(sum_(j=0)^n a_j)) . $
]

#proof[关键是正象限上的可积性；实参数与复参数两种定义通过取实部相容，$n = 1$ 时即 Euler 第二 Beta 积分 $integral_0^infinity t^(a-1) (1 + t)^(-(a + b)) dif t = op("Gamma")(a) op("Gamma")(b) / op("Gamma")(a + b)$。]

最后考虑一维配置。设 $z_0 < dots < z_(n-1)$，取定射线幂在正负半轴上的分支常数，令 $Phi(t) = product_(k=0)^(n-1) (t - z_k)^(alpha_k)$，并定义腔 Beta 积分 $B_(j, r) = alpha_r integral_(z_j)^(z_(j+1)) frac(Phi(t), t - z_r) dif t$。条件 $op("Re")(alpha_k) > -1$ 保证 $Phi$ 在每个闭腔上可积；当 $r = j$ 或 $r = j + 1$ 时端点处出现奇性，正则化值 $B^("reg")_(j, r)$ 由解析延拓给出，并满足 Stokes 行和恒等式 $sum_(r=0)^(n-1) B^("reg")_(j, r) = 0$。实指数情形取 $Phi_(bb(R))(t) = product_k abs(t - z_k)^(a_k)$，$a_k > 1$ 时它连续可微，且实积分与正则化值一致。

#theorem[Varchenko 配置 Beta 积分行列式][
设 $n >= 2$，$z_0 < dots < z_(n-1)$，$op("Re")(alpha_k) > -1$，分支常数任意。则 $(n - 1) times (n - 1)$ 矩阵 $(B^("reg")_(j, r))$ 的行列式可显式写成成对差幂乘积与 Gamma 商及分支常数因子的乘积。取列 $r = 1, dots, n - 1$ 的子式与取列 $r = 0, dots, n - 2$ 的子式相差因子 $(-1)^(n - 1)$。
]

#proof[实指数 $a_k > 2$ 时，腔 Beta 积分关于每个 $z_i$ 满足一维 Knizhnik–Zamolodchikov 方程：非对角情形直接在积分号下求导，对角情形对行和恒等式求导，于是行列式与成对乘积 $product_(j != l) abs(z_j - z_l)^(a_l)$ 之比与配置无关，可把配置送到极限情形算出。复指数情形以 $n = 2$ 的 Beta–Gamma 显式计算为基例，并把分支常数从行列式中整体提出。]

两个反例说明条件不可放宽：$z = (0, 2, 1)$、$alpha = (0, 0, 0)$ 的非单调配置使结论失效，而 $z = (0, 1)$、$alpha = (-1 / 2, -1 / 2)$ 时未正则化的被积函数在端点处不可积。

== 球贝塞尔函数与球谐函数

设 $n in bb(N)$，$z in bb(C)$，并记 $d_n = product_(j=0)^n (2j+1)$。

#definition[球贝塞尔函数族][第一类球贝塞尔函数由整幂级数
$ j_n(z) = sum_(k=0)^infinity frac((-1)^k z^(n+2k), 2^k k! d_(n+k)) $
给出；第二类球贝塞尔函数由 $y_0(z) = -frac(cos z, z)$、$y_1(z) = -frac(cos z, z^2) - frac(sin z, z)$ 及递推 $y_(n+2)(z) = frac(2n+3, z) y_(n+1)(z) - y_n(z)$ 确定。球汉克尔函数定义为 $h_n^((1)) = j_n + i y_n$ 与 $h_n^((2)) = j_n - i y_n$；Riccati–Bessel 函数为 $cal(J)_n(z) = j_n(z) + z j_n'(z)$，Riccati–Hankel 函数为 $cal(H)_n(z) = h_n^((1))(z) + z (h_n^((1)))'(z)$。]

$j_n$ 与 $cal(J)_n$ 在整个复平面上收敛，其余函数在 $bb(C) without {0}$ 上全纯。又 $z^(n+1) h_n^((1))(z)$ 可延拓为整函数，并呈指数多项式形状。

#theorem[基本恒等式与 Wronskian][当 $z != 0$ 时 $j_0(z) = frac(sin z, z)$，$j_1(z) = frac(sin z, z^2) - frac(cos z, z)$；三项递推 $z j_(n+2)(z) + z j_n(z) = (2n+3) j_(n+1)(z)$ 对一切 $z$ 成立。导数满足 $j_n'(z) = frac(n, z) j_n(z) - j_(n+1)(z)$，而 $j_1'(0) = 1/3$，$j_n'(0) = 0$（$n != 1$）。此外 $cal(J)_n(z) = (n+1) j_n(z) - z j_(n+1)(z)$，并且
$ W(j_n, h_n^((1)))(z) = frac(i, z^2), quad j_n(z) cal(H)_n(z) - h_n^((1))(z) cal(J)_n(z) = frac(i, z) $.]
#proof[闭式与递推由级数逐项比较得到；Wronskian 的值先在 $n = 0$ 时直接计算，再用递推归纳。]

把 $z^n$ 从 $j_n$ 中分离出来，得到整函数 $tilde(j)_n$ 与 $tilde(cal(J))_n$，使 $j_n(z) = z^n tilde(j)_n(z)$、$cal(J)_n(z) = z^n tilde(cal(J))_n(z)$。

#proposition[小自变量估计][若 $norm(z) <= 1$，则 $norm(j_n(z) - z^n / d_n) <= norm(z)^(n+2) / d_n$，从而 $norm(j_n(z)) <= 2 norm(z)^n / d_n$；若 $0 < norm(z) <= 1/2$，则 $3 norm(z)^n / (4 d_n) <= norm(j_n(z))$，特别地 $j_n$ 在该去心圆盘上无零点。$cal(J)_n$ 满足同型估计，其下界为 $(3n+2) norm(z)^n / (4 d_n)$。]
#proof[分离幂级数首项并估计余项的绝对值。]

设 $a_(n,m) = frac((n+m)!, m! (n-m)!)$，$B_n = sum_(m=0)^n a_(n,m) / 2^m >= 1$。当 $0 < norm(z) <= 1$ 时有 $norm(h_n^((1))(z)) <= e B_n / norm(z)^(n+1)$，而实轴上 $abs(t) >= 1$ 时 $norm(h_n^((1))(t)) <= B_n / abs(t)$。另一方面，对实数 $t$ 有 $abs(h_n^((1))(t))^2 = abs(j_n(t))^2 + abs(y_n(t))^2$，故球汉克尔函数与 Riccati–Hankel 函数在非零实数处均不为零。共轭对称 $overline(j_n(z)) = j_n(overline(z))$ 与 $overline(h_n^((1))(z)) = h_n^((2))(overline(z))$ 亦成立。

在正半轴上 $j_n$ 与半整数阶贝塞尔函数由 $J_(n+1/2)(x) = sqrt(frac(2x, pi)) j_n(x)$ 相联系。记 $xi_(n,m)$ 为 $j_n$ 的第 $m$ 个正零点，则 $m |-> xi_(n,m)$ 严格递增，$xi_(n,m) < xi_(n+1,m) < xi_(n,m+1)$，且 $xi_(n,1) > n + 3/2$。径向积分可以精确求出，例如当 $p_1^2 != p_2^2$ 时
$ integral_0^R r^2 j_n(p_1 r) j_n(p_2 r) dif r = frac(R^2, p_2^2 - p_1^2) lr(( p_2 j_n(p_1 R) j_(n+1)(p_2 R) - p_1 j_(n+1)(p_1 R) j_n(p_2 R) )). $

经典勒让德多项式 $P_n$ 是 $n$ 次多项式，满足 $P_n(-x) = (-1)^n P_n(x)$、Sturm–Liouville 方程 $(1-x^2) P_n'' - 2x P_n' + n(n+1) P_n = 0$、Bonnet 递推 $(n+2) P_(n+2) - (2n+3) x P_(n+1) + (n+1) P_n = 0$，以及生成级数 $sum_(ell=0)^infinity r^ell P_ell(x) = (1 - 2 r x + r^2)^(-1/2)$（$abs(r) < 1$）。平面波积分给出 Rayleigh 公式
$ integral_(-1)^1 P_n(t) e^(i z t) dif t = 2 i^n j_n(z), quad e^(i rho x) = sum_(ell=0)^infinity i^ell (2ell+1) j_ell(rho) P_ell(x). $

若记 $hat(f)(ell) = integral_(-1)^1 f(x) P_ell(x) dif x$，则 Bessel 不等式与 Sturm–Liouville 分部积分 $ell(ell+1) hat(g)(ell) = -hat(L g)(ell)$ 表明：$C^4$ 函数的勒让德系数满足 $sum_(ell) (2ell+1) abs(hat(g)(ell)) < infinity$，因而其勒让德级数在 $[-1,1]$ 上处处收敛到原函数。对奇异二项式幂 $(1-x)^(a-1)$，勒让德系数可用 Gamma 函数之比精确表示，其级数在 $op("Re")(a) > 1/4$ 时于 $(-1,1)$ 内逐点收敛，在 $op("Re")(a) > 3/4$ 时绝对收敛，而在 $a = 1/8$、$x = 0$ 处部分和发散。球面测度在球坐标下为 $cos phi dif theta dif phi$，单位球面的总面积为 $4 pi$。

#definition[连带勒让德函数与球谐函数][连带勒让德函数 $P_n^m$ 在 $abs(m) <= n$ 时由 $P_n$ 的 $abs(m)$ 阶导数与 $(1-x^2)^(abs(m)/2)$ 给出，$abs(m) > n$ 时取零；它满足 $P_n^(-k)(x) = (-1)^k frac((n-k)!, (n+k)!) P_n^k(x)$ 与 $P_n^m(-x) = (-1)^(n+abs(m)) P_n^m(x)$。球谐函数为
$ Y_n^m(theta, phi) = c_n^m P_n^m(cos phi) e^(i m theta), quad c_n^m = sqrt(frac((2n+1)(n-m)!, 4 pi (n+m)!)), $
其中 $theta$ 为方位角，$phi$ 为极角。]

#theorem[正交归一性与加法定理][在球面测度下
$ integral_(bb(S)^2) Y_(n_1)^(m_1) overline(Y_(n_2)^(m_2)) dif sigma = delta_((n_1, m_1), (n_2, m_2)); $
共轭对称 $overline(Y_n^(-m)) = (-1)^m Y_n^m$ 成立。若 $hat(Y)_n^m = sqrt(frac(4 pi, 2n+1)) Y_n^m$，则对两方向间的夹角 $gamma$ 有
$ P_n(cos gamma) = sum_(m=-n)^n hat(Y)_n^m(theta, phi) hat(Y)_n^(-m)(alpha, beta). $]
#proof[方位角方向的正交性来自指数函数在 $[0, 2pi]$ 上的正交性；极角方向归结为连带勒让德函数在 $[-1, 1]$ 上的正交关系与精确范数，加法定理则由完备性得到。]

三个球谐函数的乘积积分由 Gaunt 系数给出：
$ integral_(bb(S)^2) Y_(ell_1)^(m_1) Y_(ell_2)^(m_2) Y_(ell_3)^(m_3) dif sigma = sqrt(frac((2ell_1+1)(2ell_2+1)(2ell_3+1), 4 pi)) mat(delim: "(", ell_1, ell_2, ell_3; 0, 0, 0) mat(delim: "(", ell_1, ell_2, ell_3; m_1, m_2, m_3). $
右端的 Wigner $3j$ 符号在三角形条件 $abs(ell_1 - ell_2) <= ell_3 <= ell_1 + ell_2$、$abs(m_i) <= ell_i$ 与 $m_1 + m_2 + m_3 = 0$ 之外为零，并对列的循环置换不变，对奇置换相差因子 $(-1)^(ell_1+ell_2+ell_3)$；当 $m_i$ 全为零时，它为零当且仅当 $ell_1 + ell_2 + ell_3$ 为奇数。

球谐函数族在 $L^2(bb(S)^2)$ 中构成完备正交归一基，每个平方可积函数都按它无条件收敛地展开并满足 Parseval 恒等式。把 $Y_ell^m$ 提升为 $ell$ 次调和齐次多项式 $r^ell Y_ell^m$，其限制到球面的映射是线性同构，故 $ell$ 次调和齐次多项式空间的维数为 $2ell + 1$。

向量球谐函数由球面梯度给出：$U_n^m = frac(1, sqrt(n(n+1))) "Grad"_(bb(S)^2) Y_n^m$，$V_n^m = hat(x) times U_n^m$，另有径向场 $Y_n^m hat(x)$。三者两两正交，$U_n^m$、$V_n^m$ 切于球面且范数相等，并满足 $"Div"_(bb(S)^2) U_n^m = -sqrt(n(n+1)) Y_n^m$ 与 $"Div"_(bb(S)^2) V_n^m = 0$；相应的 $H^(-1/2)("Div")$ 范数有精确的 Parseval 恒等式，并与谱定义的范数双边等价。借助半归一化球谐函数，三维 Laplace 势可展开为多极级数，$p$ 次截断的误差不超过 $frac(Q, r-a) (a/r)^(p+1)$，其中 $Q$ 为电荷绝对值之和，$a$ 为电荷到展开中心的最大距离，$r$ 为场点到中心的距离。

== 半整数环面勒让德函数与双曲正切演算

设 $chi > 1$。对每个整数 $n$，半整数环面勒让德函数（第二类）由周期积分
$ frak(Q)_(n - 1/2)(chi) = integral_(-pi)^pi frac(cos(n theta), sqrt(8 (chi - cos theta))) dif theta $
给出。它也有等价的复指数积分表示；当 $chi = 1 + delta^2$、$delta != 0$ 时，它与未归一化的余弦积分 $integral_(-pi)^pi frac(cos(n theta), sqrt(delta^2 + (1 - cos theta))) dif theta$ 只差一个与 $n$、$delta$ 无关的常数因子。实际估计中还要用到它的导数伴随组合以及两种控制函数。

#definition[伴随组合与模态控制函数][
令
$ frak(R)_n(chi) = frac(2 abs(n) - 1, chi + 1) (chi frak(Q)_(n - 1/2)(chi) - frak(Q)_(abs(n) - 3/2)(chi)) $，
并定义 $frak(P)_n(chi) = frak(Q)_(n - 1/2)(chi) + abs(frak(R)_n(chi))$。对 $C_1 >= 1$ 再令
$ frak(H)_n(C_1, chi) = sup_(kappa in lr([1, C_1])) frak(P)_n(1 + kappa (chi - 1)) $。
]

指标 $n$ 只通过 $abs(n)$ 进入上述各量：$frak(Q)_(-n - 1/2) = frak(Q)_(n - 1/2)$，而 $frak(R)$、$frak(P)$、$frak(H)$ 对 $n$ 均为偶函数。在零点附近作代数分解，可把 $frak(R)_n(1 + delta^2)$ 写成 $delta^2 frak(Q)_(n - 1/2)$ 与一阶差分 $frak(Q)_(abs(n) - 1/2) - frak(Q)_(abs(n) - 3/2)$ 的线性组合；特别地零模满足相消恒等式
$ frak(Q)_(-1/2)(chi) + frak(R)_0(chi) = frac(frak(Q)_(-1/2)(chi) + frak(Q)_(1/2)(chi), chi + 1) $，
这正是 $n = 0$ 时带符号组合可积的来源。

#proposition[基本分析性质][
对一切 $n in bb(Z)$ 与 $chi > 1$，有 $frak(Q)_(n - 1/2)(chi) > 0$；函数 $chi mapsto frak(Q)_(n - 1/2)(chi)$ 在 $(1, infinity)$ 上任意阶光滑，并在每个 $[c, infinity)$（$c > 1$）上局部 Lipschitz 连续。它满足三项递推
$ (2n - 3) frak(Q)_(n - 5/2)(chi) = 4 (n - 1) chi frak(Q)_(n - 3/2)(chi) - (2n - 1) frak(Q)_(n - 1/2)(chi) $
与微分关系
$ frac(upright("d"), upright("d") chi) frak(Q)_(n - 1/2)(chi) = frac(frak(R)_n(chi), 2 (chi - 1)) $。
对每个 $C_1 >= 1$，$chi mapsto frak(H)_n(C_1, chi)$ 在 $(1, infinity)$ 上连续，$frak(P)_n$ 亦然，二者均严格为正；定义 $frak(H)_n$ 的像集有上界，故上确界可由最小上界的刻画来使用；$frak(H)_n(1, chi) = frak(P)_n(chi)$，且当 $kappa in lr([1, C_1])$ 时 $frak(P)_n(1 + kappa (chi - 1)) <= frak(H)_n(C_1, chi)$。
]

#proof[
偶性由积分表示中 $theta |-> -theta$ 的替换得到；光滑性、局部 Lipschitz 界与正性来自对被积函数及其各阶导数的一致估计。递推关系与导数公式由分部积分得到，把导数公式与 $frak(R)_n$ 的定义比较即得最后一式。
]

#lemma[周期分部积分][
对 $n != 0$ 与 $delta > 0$，把 $2 sqrt(2) frak(Q)_(n - 1/2)(1 + delta^2)$ 写成余弦积分并分部积分，可将它以及一阶差分 $n (frak(Q)_(n - 1/2) - frak(Q)_(n - 3/2))$ 表示为带因子 $abs(n)^(-1)$ 的正弦型积分。反复迭代任意多次，并在每一步使用
$ integral_(-pi)^pi frac(dif y, (delta^2 + (1 - cos y))^(3/2)) <= frac(2 (pi^2 / 2)^(3/2), delta^2) $，
即得任意阶的模态衰减界。
]

初等的积分估计给出对一切 $n in bb(Z)$、$delta > 0$ 的一致界 $frak(Q)_(n - 1/2)(1 + delta^2) <= pi / (sqrt(2) delta)$；零模则满足 $frak(Q)_(-1/2)(1 + delta^2) <= frak(Q)_(1/2)(1 + delta^2) + pi$，故可与高阶模态用同一尺度控制。结合周期分部积分，可得如下三区域估计。

#theorem[三区域渐近估计][
存在常数 $C > 0$，使对一切 $n != 0$、$delta > 0$ 有
$ frak(Q)_(n - 1/2)(1 + delta^2) <= frac(C, (abs(n) delta)^2) $；
当 $delta >= 1$ 时有 $frak(Q)_(n - 1/2)(1 + delta^2) <= frac(C, abs(n)^3 delta^3)$，且对 $C_1 >= 1$ 一致地有 $frak(H)_n(C_1, 1 + delta^2) <= frac(C, abs(n)^2 delta^3)$；当 $abs(n) delta <= 1/2$ 时有
$ frak(Q)_(n - 1/2)(1 + delta^2) <= C log frac(1, abs(n) delta) $。
此外，对任意 $A in bb(R)$，存在 $C_A > 0$，使 $delta >= 1$ 时
$ abs(frak(R)_n(1 + delta^2)) <= frac(C_A, abs(n)^A delta^3) $，
而 $frak(Q)$ 与 $frak(P)_n$ 也有同型的任意阶模态衰减。
]

#proof[
大间隔情形由周期分部积分引理给出，其中的边界项因被积函数以 $2 pi$ 为周期而消失；对正弦型振荡积分取任意阶迭代，即得关于 $abs(n)$ 的任意阶衰减。小间隔情形利用 $1 - cos y approx y^2$ 把积分拆成局部部分与可积的尾部，局部部分给出对数增长。$frak(H)_n$ 的界由 $frak(P)_n$ 关于 $kappa$ 的单调性比较得到，并依赖 $C_1 >= 1$ 上的一致性。
]

#corollary[半直线可积性][
设 $n != 0$、$C_1 >= 1$。则 $s mapsto frak(H)_n(C_1, 1 + s^2)$ 在 $(0, infinity)$ 上可积，且存在与 $n$、$C_1$ 无关的 $C > 0$ 使
$ integral_0^infinity frak(H)_n(C_1, 1 + s^2) dif s <= frac(C, abs(n)) $；
特别地 $integral_0^infinity frak(P)_n(1 + s^2) dif s <= frac(C, abs(n))$。带符号的组合 $s mapsto frak(Q)_(n - 1/2)(1 + s^2) + frak(R)_n(1 + s^2)$ 对一切 $n in bb(Z)$ 可积，其中 $n = 0$ 的情形依赖零模相消；该组合的半直线积分也有一致的上界。此外，两个控制函数的半直线积分之间存在单调性比较：$integral_0^infinity frak(P)_n(1 + s^2) dif s <= integral_0^infinity frak(H)_n(C_1, 1 + s^2) dif s$。
]

这些假设是尖锐的：$frak(Q)_(-1/2)(1 + delta^2) >= frac(log(1 + 1 / delta), 2 sqrt(2))$，故 $delta -> 0^+$ 时 $frak(Q)_(-1/2)$ 发散；$s mapsto frak(Q)_(-1/2)(1 + s^2)$ 在无穷远处只以 $Theta(1 / s)$ 的量级衰减，因而不可积，$frak(P)_0$ 同样不可积。

最后汇集一组双曲函数的实分析性质，它们在逐点估计中反复出现。

#theorem[双曲正切与双曲正割][
对一切实数 $x$ 有 $op("tanh")^2 x + op("sech")^2 x = 1$，$exp(- abs(x)) <= op("sech") x <= 2 exp(- abs(x))$，$abs(op("tanh") x) <= abs(x)$。$op("tanh")$ 的值域为 $(-1, 1)$，且 $op("tanh")$ 与 $op("sech")$ 分别为 $1$-Lipschitz 与 $1/2$-Lipschitz。函数 $x mapsto log(op("cosh") x)$ 为偶函数、严格凸、$1$-Lipschitz，并满足 $log(op("cosh") x) <= x^2 / 2$。
]

#proof[
各项估计由有理指数表示 $op("tanh") x = (exp(2 x) - 1) / (exp(2 x) + 1)$ 与勾股恒等式直接得到；严格凸性与二次上界来自二阶导数 $op("sech")^2 x <= 1$。此外 $integral_a^b op("sech")^2 x dif x = op("tanh") b - op("tanh") a$，$integral_a^b op("tanh") x dif x = log(op("cosh") b) - log(op("cosh") a)$。$op("tanh")$ 在零点处的导数为 $1$，二阶导数为 $-2 op("tanh") x op("sech")^2 x$；对 $x >= 0$ 有 $x - x^3 / 3 <= op("tanh") x$，对 $x <= 0$ 有 $op("tanh") x <= x - x^3 / 3$，且 $x -> 0$ 时 $op("tanh") x / x -> 1$；$op("sech")$ 在 $[0, infinity)$ 上严格递减。
]

== 若干具体极限与级数判别

设 $(x_n)$ 是非负实数列，记 $s_n = sum_(k=0)^n x_k$。若 $sum_n x_n$ 发散，用部分和的幂归一化通项所得的级数，其敛散性恰好在指数 $1$ 处分开。

#theorem[Abel–Dini 定理][设 $(x_n)$ 非负且 $sum_n x_n = infinity$。则
$ sum_(n=0)^infinity x_n / s_n^alpha $
收敛当且仅当 $alpha > 1$；当 $alpha <= 1$ 时它发散。]
#proof[把 $x_n = s_n - s_(n-1)$ 与幂函数的积分作比较，$x_n / s_n^alpha$ 的部分和由 $integral s^(alpha - 1) dif s$ 在 $s_n$ 处的增量控制，而该积分在 $alpha > 1$ 时有界、在 $alpha <= 1$ 时无界。]

取 $x_n = 1$ 即回到经典的 $p$ 级数，取 $x_n = 1/(n+1)$ 得到以调和数为权的变体；从下标 $1$ 开始的写法给出同样的结论。

相邻项之比趋于 $1$ 时，比值判别法无能为力，需要用辅助数列度量比值偏离 $1$ 的速度。对严格正的 $(a_n)$ 与辅助数列 $(d_n)$，令
$ kappa_n = d_n (a_n / a_(n+1)) - d_(n+1) . $

#theorem[Kummer 判别法][设 $(a_n)$、$(d_n)$ 严格为正。若存在 $delta > 0$ 与 $N$，使 $kappa_n >= delta$ 对一切 $n >= N$ 成立，则 $sum_n a_n$ 收敛，且
$ sum_(k=0)^infinity a_(N+1+k) <= d_N a_N / delta . $
反之，若 $kappa_n <= 0$ 最终成立而 $sum_n 1/d_n$ 发散，则 $sum_n a_n$ 发散。]
#proof[乘以 $a_(n+1)$ 后缺陷裂项为 $kappa_n a_(n+1) = d_n a_n - d_(n+1) a_(n+1)$，对 $n$ 求和即得尾和的显式上界；发散方向由同一恒等式与 $sum_n 1/d_n$ 的发散得到。]

事实上，正数列可和当且仅当它存在这样的辅助数列。取 $d_n = n + 1$ 得 Raabe 判别法：若 $lim_(n -> infinity) (n + 1)(a_n / a_(n+1) - 1) > 1$ 则级数收敛，若该量最终不超过 $1$ 则发散，并带有相应的尾和估计。同一框架给出 Bertrand 级数
$ sum_(n=0)^infinity 1 / ((n + 2) (log (n + 2))^p) $
收敛当且仅当 $p > 1$，以及 Gauss 的比值判别法。上升阶乘比 $product_(k=0)^(n-1) (k + alpha)/(k + beta)$ 所成的级数在 $beta - alpha > 1$ 时收敛；特别地，归一化的 Catalan 数在临界半径 $1/4$ 处收敛于 $2$。

另一类精确信息来自相邻项之比一致离开 $1$ 的数列。

#definition[稀疏数列][正数列 $(a_n)$ 称为稀疏的，若存在 $q > 1$ 使 $q a_n <= a_(n+1)$ 对一切 $n$ 成立；若 $a_(n+1)/a_n -> infinity$，则称为超稀疏的。]

稀疏数列的部分和由末项控制：$sum_(m<=n) a_m <= q/(q - 1) a_n$。对超稀疏数列，严格在前的部分和相对于 $a_n$ 可以忽略，$sqrt(sum_(m<=n) a_m^2) tilde.eq a_n$，且存在常数 $k > 0$ 使 $sum_(m<=n) m^2 a_m^2 >= k n^2 sum_(m<=n) a_m^2$。几何数列是稀疏的却不是超稀疏的，而 $2^(2^n)$ 是超稀疏的。稀疏性还限制了取给定差值的指标对的数目。

#theorem[Zygmund 一致差引理][设 $(a_n)$ 严格递增且从某项起满足 $q a_n <= a_(n+1)$，其中 $q > 1$。则对每个 $c >= 0$，集合
$ lr(\{ (m, n) in bb(N)^2 | m != n, a_m - a_n = c \}) $
有限；若稀疏条件对所有 $n$ 成立，其基数不超过 $floor(log (q/(q - 1)) / log q) + 1$。]
#proof[固定较大的一项，另一项落在长度由 $c$ 控制的乘性窗口内；窗口中指标数的估计给出与 $c$ 无关的一致上界。]

同样的论证给出尺度不变的结论：落入 $lr([A, C A])$ 的项至多 $floor(log C / log q) + 1$ 个。条件 $q > 1$ 不可减弱，等差数列 $a_n = n$ 的差值纤维随 $n$ 无限增长。

绝对收敛的级数可以任意重排，条件收敛的级数则完全相反。

#theorem[Riemann 重排定理][设实级数 $sum_n a_n$ 的部分和收敛而 $sum_n abs(a_n) = infinity$。则对任意 $r in bb(R)$ 存在 $bb(N)$ 的置换 $sigma$，使重排后的部分和收敛于 $r$；也存在置换使部分和趋于 $+infinity$、趋于 $-infinity$，或振荡而无极限。]
#proof[此时正部与负部的级数各自发散到无穷。交替地取正项使部分和超过 $r$、取负项使部分和低于 $r$，并保证每个指标都被取到，即得所述各情形。]

在完备的半赋范群中，绝对收敛蕴含无条件和并对重排不变；在有限维实赋范空间里，绝对收敛与无条件和等价。交错调和级数是条件收敛的典型例子。

比值与部分和的极限之间也有精确的传递规律。

#theorem[Stolz–Cesàro 定理][设 $(b_n)$ 严格递增且 $b_n -> infinity$，$(a_n)$ 为实数列。若 $(a_(n+1) - a_n)/(b_(n+1) - b_n) -> l$，则 $a_n / b_n -> l$。]
#proof[用裂项求和把 $a_n - a_N$ 写成差商按 $b$ 的增量的加权和，再由加权平均的极限得到结论。]

向量值情形只需把除法换成数乘；$b_n$ 严格递减趋于 $0$ 而 $a_n -> 0$ 时有相应的 $0/0$ 型结论，并有下极限与上极限的双侧估计。更一般地，三角矩阵变换 $(T_W u)_n = sum_(k<n) W_(n,k) u_k$ 保持一切收敛数列的极限，当且仅当各行的绝对值和一致有界、每列趋于 $0$、行和趋于 $1$；加权 Riesz 平均与算术平均是其中的特例。Kronecker 引理说明，若 $sum_n a_n$ 的部分和收敛而 $b_n$ 正、递增趋于无穷，则 $b_n^(-1) sum_(k<n) b_k a_k -> 0$。此外，若 $u_(n+1)/u_n -> L$，则 $u_n^(1/n) -> L$；正数列收敛于 $L$ 时其几何平均也收敛于 $L$。

积分形式与之平行：若 $phi$ 在 $(delta, infinity)$ 上可积，而 $psi$ 正、单调且趋于无穷，则
$ psi(t)^(-1) integral_delta^t psi(s) phi(s) dif s -> 0 . $
幂权平均 $t^(-p) integral_T^t s^(p - 1) h(s) dif s$ 在 $h(t) -> 0$ 时也趋于 $0$，其离散版本同样成立。积分因子方法则给出：若 $w >= 0$，$w' + c w <= c h$，其中 $c >= 0$、$h -> 0$ 且 $integral_T^t c -> infinity$，则 $w -> 0$；幂律情形 $E' + (c/t) E <= C/t$ 给出统一界 $E(t) <= max(E(T), C/c)$，离散阻尼不等式有对应的乘积界。

最后是两个稠密性与不动点问题。若 $(x_n)$ 非负、趋于 $0$ 且其级数发散，则对每个 $N$，由下标不小于 $N$ 的有限非空指标集给出的子集和在 $[0, infinity)$ 中稠密；常值列 $x_n = 1$ 与可和列 $x_n = 2^(-(n+1))$ 分别说明这两个假设都不可省。对嵌套根式，设 $alpha > 0$、系数非负，若正数列满足 $x_k = (a_k + b_k x_(k+1))^alpha$ 且 $(a_N^alpha / x_N)^(alpha^N) -> 1$，则深度为 $N$、终端值取在 $[0, x_N]$ 内的嵌套根式趋于 $x_0$；平方根情形是其特例，且该增长条件是精确的。

== 紧算子与自伴算子的谱理论

设 $E$ 为复 Banach 空间，$T$ 为 $E$ 上的有界线性算子。对 $mu in bb(C)$，令 $N_k(mu) = ker((mu 1 - T)^k)$，称为 $T$ 在 $mu$ 处的第 $k$ 个迭代核。若有最小指标 $alpha$ 使 $N_alpha(mu) = N_(alpha+1)(mu)$，则称 $alpha$ 为升程，$N_alpha(mu)$ 为极大广义特征空间，其维数称为 $mu$ 的代数重数。若 $C$ 是复平面上不经过 $T$ 的谱的有限条闭曲线之并，则
$ P_C = (2 pi i)^(-1) integral.cont_(C) (z 1 - T)^(-1) dif z $
称为 $T$ 关于 $C$ 的 Riesz 投影。

#lemma[紧算子的 Riesz 投影][设 $T$ 为紧算子，$mu != 0$ 为其谱点，$C$ 为孤立 $mu$ 的谱圈。则 $P_C$ 的值域等于 $N_alpha(mu)$，其秩等于 $mu$ 的代数重数；$T$ 的 Banach 转置在 $mu$ 处有相同的升程与代数重数。]
#proof[紧算子的非零谱点都是孤立特征值，故迭代核在有限步内稳定；把预解式在 $C$ 内展开成 Laurent 级数，可见 $P_C$ 的值域恰由各阶广义特征向量张成。对偶结论由转置与原算子的迭代核之间的同构得到。]

紧自伴算子的谱分解是这一理论的核心。若 $T$ 为实 Hilbert 空间 $V$ 上紧、单射、非负且自伴的算子，则存在由 $T$ 的特征向量组成的正交归一 Hilbert 基 $(b_i)$，相应特征值 $lambda_i > 0$ 并趋于零。

#theorem[谱分解与 Parseval 恒等式][对每个 $u in V$，
$ u = sum_i lr(chevron.l u, b_i chevron.r) b_i, quad norm(T u)^2 = sum_i lambda_i^2 lr(chevron.l u, b_i chevron.r)^2. $
若 $A$ 是正定自伴的无界算子且有紧逆，则其特征值可排成严格递增并趋于 $+infinity$ 的序列 $(lambda_n)$，相应的正交谱投影 $P_n$ 两两正交，级数 $sum_n P_n x$ 无条件收敛于 $x$，且 $x in op("dom")(A)$ 当且仅当 $sum_n lambda_n^2 norm(P_n x)^2 < infinity$。]
#proof[由紧自伴算子的谱定理得到按特征空间分解的正交基；无界情形对紧逆算子作谱分解再取倒数。Parseval 恒等式与定义域的刻画由正交投影的勾股公式直接推出。]

以上述特征值为权可以定义与基无关的分数谱尺度 $V_T^s$：$u in V_T^s$ 当且仅当 $sum_i lambda_i^(-s) norm(P_i u)^2 < infinity$，其范数取该平方和的平方根；$V_T^1$ 恰为 $T$ 的正平方根的值域，$V_T^2$ 恰为 $T$ 的值域。若权函数有正下界，则相应的分数 Hilbert 尺度在 $p >= 0$ 时完备，并且随 $p$ 单调。

#definition[集体紧][设 $cal(F)$ 是 $E$ 到 $F$ 的一族有界线性算子。若并集 $union.big_(T in cal(F)) T(B)$ 全有界，其中 $B$ 为闭单位球，则称 $cal(F)$ 为集体紧的。]

#theorem[集体紧逼近的谱稳定性][设 $A_n$ 强收敛于 $A_0$，且 $lr(\{ A_n : n in bb(N) \}) union lr(\{ A_0 \})$ 集体紧。则对 $A_0$ 的预解集中的任一紧集 $K$，存在 $M > 0$，使得最终有 $K$ 包含于每个 $A_n$ 的预解集并且 $norm((z 1 - A_n)^(-1)) <= M$，预解式在 $K$ 上按强拓扑一致收敛。若开集 $U$ 包含 $sigma(A_0)$，则最终 $sigma(A_n) subset U$；沿任一谱圈 $C$，Riesz 投影强收敛，其值域维数最终不变，孤立非零谱点的代数重数守恒。]
#proof[集体紧性给出范数的一致有界性与乘积收敛，再由预解恒等式得到一致的预解式估计。谱的上半连续性与投影的收敛由 Riesz 积分在 $C$ 上一致收敛得到。]

#corollary[算子范数扰动的定量谱稳定性][若 $norm(A_n - A_0) -> 0$ 且 $A_0$ 紧，则 $sigma(A_n)$ 关于 Hausdorff 距离收敛于 $sigma(A_0)$，Gelfand 谱半径连续；若 $mu != 0$ 在 $A_0$ 处的升程为 $p$，则 $A_n$ 有谱点以 $O(norm(A_n - A_0)^(1/p))$ 的速率趋于 $mu$。对自伴算子还有 $d_H(sigma(S), sigma(T)) <= norm(S - T)$。]

#example[有限截面与 $ell^2$ 上的例子][在 $ell^2(bb(N))$ 上取 $T = 1 + op("diag")((n+1)^(-1))$。则 $T - 1$ 紧，$T$ 与每个有限截面 $T_n$ 都可逆且逆范数不超过 $1$，补角扩张 $(1 - P_n) + P_n T P_n$ 按算子范数收敛于 $T$。反之取 $T = 2 1$，则 $T - 1$ 不紧，截断误差恒不小于 $1$。]

其余方向可以概括如下。Courant–Fischer 变分特征值在二次型同时缩放、平移与相对扰动下分别按比例缩放、平移并连续；在对角基上它等于各 Rayleigh 商的最大值，加权 Ky Fan 原理则给出前若干个特征值的加权和对谱能量的极小刻画。有界开区域上 Dirichlet Laplace 算子的变分特征值与 $n^(2/d)$ 同阶。紧预解算子的有界自伴扰动族具有 Phillips 谱流，它与分割及截断的选取无关。此外，Banach 转置给出稠值域与剩余谱的对偶刻画，Gudder 逻辑序在正交投影上与 Loewner 序一致，Volterra 算子拟幂零而其代数核非平凡，谱位于右半平面的元素所生成的 Euler 乘积则按幂律衰减。

== 谱变分原理、扰动稳定性与渐近分布

设 $H$ 为复 Hilbert 空间，$A$ 为其上的有界自伴算子。$A$ 的 Rayleigh 商定义为
$ R_A(x) = "Re" lr(chevron.l x, A x chevron.r) \/ norm(x)^2 $，其中 $x != 0$。对有限维 Hermite 矩阵，将特征值按非降次序排成 $ lambda_0 <= lambda_1 <= dots.h $，则最小与最大特征值分别由 Rayleigh 商的极小值与极大值给出，二者之差称为基本谱隙。

#theorem[有限维谱的变分与扰动界][设 $A$ 为 $n$ 阶 Hermite 矩阵。若 $U$ 为酉矩阵，则酉合同 $U^* A U$ 保持最小特征值、最大特征值与谱隙不变。又对任意向量 $x$ 有
$ lambda_0 norm(x)^2 <= "Re" lr(chevron.l x, A x chevron.r) <= lambda_(n-1) norm(x)^2 $，
并且对任意 Hermite 矩阵 $B$ 有 $ abs(lambda_0(A) - lambda_0(B)) <= norm(A - B) $ 与 $ abs("gap"(A) - "gap"(B)) <= 2 norm(A - B) $，其中 $norm( dot.op)$ 为 Euclid 算子范数。]

两侧变分界由 Courant–Fischer 极小极大刻画直接得到，扰动界则比较 $A$ 与 $B$ 的二次型并对两个端点各用一次。

#theorem[紧正算子的谱分解与 Weyl 扰动][设 $T$ 为实 Hilbert 空间上的紧正自伴算子。则存在严格正的特征值序列 $ lambda_0 >= lambda_1 >= dots.h -> 0 $ 与相应的正交规范特征向量族，使 $T$ 按此族展开；该特征值序列由 $T$ 唯一确定。若 $S$ 为另一紧正自伴算子，则对每个 $k$ 有
$ abs(lambda_k(T) - lambda_k(S)) <= norm(T - S) $。]

#proof[正特征空间由谱投影的有限秩逼近逐级取出，特征值由极小极大原理唯一确定；扰动界由两算子之差的二次型估计与同一极小极大刻画得到。]

谱的有限维逼近由 Rayleigh–Ritz 离散化给出。设 $M$ 为实 Hilbert 空间 $V$ 上的对称强制连续双线性型，$J : V -> X$ 为到另一 Hilbert 空间的紧算子。变分特征值由
$ lambda_k = inf_(dim E = k+1) sup_(u in E, J u != 0) M u u \/ norm(J u)^2 $
给出，它们构成非降并趋于无穷的序列，且相应变分特征函数构成 $X$ 中的正交规范基。限制到有限维子空间 $V_h$ 上即得 Ritz 特征对，它们满足离散广义特征值问题，并在适当基下等价于矩阵束方程 $G x = mu L x$。若已知 Ritz 投影的残差估计，则可得到 Liu 型特征值包含界；Temple 型下界则要求 Rayleigh 商严格位于某个谱隙之下。

#theorem[簇稳健的 Ritz 误差界][设 $a, b$ 为实向量空间上的对称双线性型，$V_h$ 为有限维子空间，$P$ 为关于 $a$ 正交的 Ritz 投影。若 $psi_0, dots.h, psi_j$ 为 $b$-正交规范的广义特征向量，其特征值满足 $0 < lambda_0 <= dots.h <= lambda_j$，则第 $j$ 个 Ritz 特征值与 $lambda_j$ 的相对误差由 Ritz 投影在 $psi_0, dots.h, psi_j$ 所张成空间上的偏差控制；若该偏差为零，则 Ritz 值恰为 $lambda_j$。]

#proof[把 $P psi_i$ 在 $V_h$ 中按 Ritz 特征基展开，比较 $a$ 与 $b$ 的二次型并利用 $a$-正交投影的能量压缩性，即得相对误差界；簇的情形不要求单个特征值分离。]

谱扰动的另一条主线是预解式。若 $z$ 属于 $A_0$ 的预解集且 $norm((z - A_0)^(-1)) <= M$，则当 $norm(A - A_0) M < 1$ 时，$z$ 仍属于 $A$ 的预解集，并有
$ norm((z - A)^(-1)) <= M \/ (1 - norm(A - A_0) M) $。因此依算子范数收敛的算子列在紧集上一致地保持预解式收敛，围道积分与 Riesz 投影随之连续，谱子空间按投影间隙收敛；有限维时特征值按代数重数收敛。光滑参数族则可由全纯预解式构造全纯谱投影，并给出分离特征值与不变子空间的全纯框架。谱互不相交的两个算子，其 Sylvester 算子 $X |-> D X - X A$ 可逆；当自伴算子的谱相距 $delta > 0$ 时，其逆的范数不超过 $pi \/ (2 delta)$。

正规算子的谱对 Hausdorff 距离是 Lipschitz 的：若 $A, B$ 正规，则
$ d_H (sigma(A), sigma(B)) <= norm(A - B) $。对于交换的算子组，联合近似点谱由单位向量列给出，联合谱在坐标重排与块变换下不变，并满足到低维坐标的投影性质；有限维交换族有公共单位特征向量，紧自伴交换族有公共特征基。

周期离散 Schrödinger 算子 $H_V = Delta + V$ 经 Bloch–Floquet 变换酉地化为环面上纤维矩阵的乘法算子，其谱是有限个闭带的并。反问题方面，谱源椭球上的连续模具有 Tautenhahn 型 Hölder 上界 $ r^(2\/(p+2)) delta^(p\/(p+2)) $，谱上取等；谱滤波正则化在噪声与偏差平衡下收敛。

#theorem[磁 Dirichlet 算子的变分谱与 Weyl 渐近][设 $Omega subset bb(R)^2$ 为非空有限测度开集，$B in bb(R)$ 为常磁场。磁 Dirichlet 形式由闭形式域上的能量 $ norm((-i nabla + A_B) u)^2$ 给出，其 Friedrichs 扩张自伴且非负；当 $abs(Omega) < infinity$ 时形式域到 $L^2(Omega)$ 的嵌入是紧的，故存在由 Courant–Fischer 极小极大给出的非降特征值序列 $lambda_1 <= lambda_2 <= dots.h -> infinity$。记 $N_<(lambda)$ 为严格计数函数，$R_gamma(lambda) = sum_k (lambda - lambda_k)_+^gamma$，则对任意 $eta > 0$ 有
$ N_<(lambda) >= (1 - eta) abs(Omega) \/ (4 pi) lambda $，
$ R_gamma(lambda) >= (1 - eta) abs(Omega) \/ (4 pi (1 + gamma)) lambda^(1 + gamma) $，
当 $lambda$ 充分大时成立。]

#proof[抗磁不等式与有限测度上的 Poincaré 不等式给出形式强制性和 Rellich 紧性，从而得到离散谱；下界由实 Sobolev 空间到磁形式域的嵌入、方块上的计数比较以及层蛋糕公式推出。]

这些变分特征值对区域扩大单调不增，并在磁规范平移与磁场反向 $B |-> -B$ 下不变。相应的 Riesz 均值有 Berezin–Li–Yau 型上界，其 Legendre 变换给出特征值和的下界与 $1\/2$-Pólya 型下界；不同阶 Riesz 均值之间满足 Aizenman–Lieb 单调关系。三维情形中，单自旋密度矩阵满足 Rumin 型 Lieb–Thirring 动能不等式，其常数显式为 $9\/35 (6 pi^2)^(2\/3)$，并配有浴盆不等式的定量稳定性版本。

== 正则化、变分原理与谱表示

设 $H_1$ 与 $H_2$ 为完备实希尔伯特空间，$T : H_1 -> H_2$ 为有界线性算子。若方程 $T x = r_0$ 相容，则把任一解正交投影到 $op("ker") T$ 的正交补上即得最小范数解 $x_*$；它与 $op("ker") T$ 中每个向量正交，并对任意解 $x$ 给出勾股分解 $norm(x)^2 = norm(x_*)^2 + norm(x - x_*)^2$，故最小范数解存在且唯一。迭代 Tikhonov 正则化由 $x_0 = 0$ 与
$ x_(m+1) = (T^* T + alpha)^(-1) (T^* T x_* + alpha x_m) $
递归定义，逆由 $T^* T$ 的实连续函数演算给出。当 $alpha > 0$ 时，$x_(m+1)$ 是泛函 $norm(T x - r_0)^2 + alpha norm(x - x_m)^2$ 的全局极小点。

#definition[分数阶源条件][称 $x_*$ 满足指标为 $beta$ 的源条件，若存在 $w_0 in H_1$ 使 $x_* = (T^* T)^(beta/2) w_0$，其中幂由连续函数演算定义。]

#theorem[Tikhonov 正则化的偏差界][设 $alpha > 0$，$beta >= 0$，$norm(T) <= 1$。若 $x_*$ 满足指标为 $beta$ 的源条件，则迭代 Tikhonov 序列的误差阶由 $min(beta, 2m)$ 给出；若 $0 <= beta <= 1$，则对任意包含 $x_*$ 的集合 $S$（无需凸性），约束变分解 $x^*$ 满足 $norm(x^* - x_*)^2 <= 4 norm(w_0)^2 alpha^beta$。]

#proof[单步误差满足 $x_(m+1) - x_* = alpha (T^* T + alpha)^(-1) (x_m - x_*)$，迭代得闭式谱表示；代入源条件后对谱变量逐点估计即可，约束情形再把变分不等式与柯西不等式结合。两个分支均尖锐。]

变分谱理论处理实向量空间 $X$ 上的双线性形式对 $(a, b)$。若 $a$ 在子空间 $W$ 的非零向量上取负值，则称 $a$ 在 $W$ 上严格负定；负惯性指数是 $U$ 中使 $a$ 严格负定的有限维子空间维数的上确界。它对子空间单调，并且当 $U = Y + Z$、$Y$ 与 $Z$ 互相 $a$-正交且 $a$ 在 $Z$ 上严格正定时，它在 $U$ 与 $Y$ 上相等。设 $b$ 在 $V$ 上严格正定。广义特征空间由 $a(u, v) = mu b(u, v)$（$v in V$ 任意）定义，负惯性指数恰为负广义特征值按重数计的个数。

#theorem[Courant–Fischer 极小极大特征值][第 $k$ 个变分特征值是所有 $(k+1)$ 维子空间上 Rayleigh 商 $a(u,u)/b(u,u)$ 的上确界的下确界。它对定义域与指标均单调，并在 $b$-标准正交且特征值单调的广义特征向量组上与第 $k$ 个特征值重合。]

若形式对在某个线性对合 $R$ 下不变，把偶部与奇部的特征向量序列按特征值归并，仍得到 $b$-标准正交的广义特征向量系，其特征值为两个特征值序列的排序归并。

设 $X$ 为 $bb(R)$ 或 $bb(C)$ 上的赋范空间。有界线性算子 $T$ 称为良有界的，若存在 $a <= b$ 与 $K > 0$，使对每个多项式 $p$ 有
$ norm(p(T)) <= K (abs(p(a)) + integral_a^b abs(p'(t)) dif t) $
投影族 $(E(s))_(s in bb(R))$ 称为集中在 $[a, b]$ 上的谱族，若它由范数一致有界的幂等算子组成，满足 $E(s) E(t) = E(min(s,t))$，在 $s < a$ 时为零、在 $s >= b$ 时为恒等算子，并对每个向量右连续。若 $T$ 良有界且存在这样的谱族使 $T x = integral_a^b t dif E(t) x$ 在强算子拓扑下成立，则称 $T$ 为 (B) 型。

#theorem[(B) 型算子][由集中在 $[a, b]$ 上的谱族的 Riemann–Stieltjes 积分表示的算子必为良有界，常数可取 $1 + M$，其中 $M$ 为谱族的范数界；因而它是 (B) 型。零算子、恒等算子与连续幂等算子都是 (B) 型，而复空间上 $i$ 乘恒等算子不是良有界的。]

在完备复希尔伯特空间上，自伴算子 $A$ 的谱点由近似特征向量刻画：$mu$ 属于 $A$ 的谱当且仅当对每个 $epsilon > 0$ 存在单位向量 $v$ 使 $norm((A - mu) v) < epsilon$。有下界的自伴算子可逆，谱为 $lr(\{0\})$ 的自伴算子为零。若 $P, Q$ 为正交投影，则 $P + Q$ 的谱为实数且含于 $[0, 2]$，并关于 $1$ 对称。

设 $U$ 为复希尔伯特空间 $H$ 上的酉算子。其谱落在单位圆上，且 $U$ 正规。把谱投影值测度沿谱到圆周的包含推前，得到圆周上的谱测度；幂函数演算给出 $U^j$ 等于 $z^j$ 对该测度的积分，而单点 $lr(\{w\})$ 上的谱投影正是到 $op("ker")(U - w)$ 的正交投影。圆周上的归一化 Haar 测度无原子，并满足 Riemann–Lebesgue 引理。若 $U$ 的谱测度在 $Lambda$ 上局部绝对连续，则 $(U E(Lambda))^j$ 依弱算子拓扑趋于零；谱的聚点 $w$ 在去掉该点的谱投影后仍留在所得算子的谱中。

#theorem[酉算子的分数次幂][取主值支 $z^alpha = exp(alpha op("arg") z)$，由圆周谱测度的函数演算定义 $U^alpha$。则 $U^0 = 1$，$U^1 = U$，$U^(alpha + beta) = U^alpha U^beta$，$(U^alpha)^* = U^(-alpha)$，每个 $U^alpha$ 都是酉算子，且 $norm(U^alpha - U^beta) <= pi abs(alpha - beta)$。若 $U v = w v$，则 $U^alpha v = w^alpha v$。]

复希尔伯特空间上的有界算子称为对角的，若存在由其特征向量组成的希尔伯特基。对角性对数乘、伴随、酉共轭、有限直和与指数封闭，紧正规算子都是对角的。

#theorem[Weyl–von Neumann 定理][设 $H$ 可分。对任意 $epsilon > 0$，每个有界自伴算子可写成 $T = D + K$，其中 $D$ 是自伴对角算子，$K$ 紧且 $norm(K) < epsilon$；每个酉算子也可类似分解为酉对角算子与范数小于 $epsilon$ 的紧算子之和。]

对复希尔伯特空间上两两交换的 $d$ 元算子组 $T = (T_1, dots, T_d)$，Taylor 联合谱 $sigma(T)$ 由使 $T_j - mu_j$ 的 Koszul 复形不正合的 $mu in bb(C)^d$ 组成。欧氏联合谱半径为 $r(T) = op("sup")_(mu in sigma(T)) norm(mu)_2$。多元多项式在算子组上的取值按变元顺序展开，其谱映射定理把 $sigma(T)$ 送到 $sigma(p(T))$。

最后，设 $(e_i)$ 是实希尔伯特空间 $H$ 的希尔伯特基，$w_i > 0$。加权空间以 $norm(u)_w^2 = sum_i w_i^(-1) abs(lr(chevron.l e_i, u chevron.r))^2$ 为范数；当权有正下界且一致有界时，它与 $H$ 线性等距同构。对角块算子的精确范数由对称矩阵 $mat(delim: "(", a, sqrt(a c); sqrt(a c), c + d)$ 的最大特征值
$ lambda(a, c, d) = frac(1, 2) (a + c + d + sqrt((a + c + d)^2 - 4 a d)) $
控制：$2 times 2$ 上三角块、$1 times 2$ 行块与 $2 times 1$ 列块的算子范数平方都可写成该特征值对各指标的界取上确界，且权的改变会严格改变这些范数。

== 热半群、解析扰动与绝热展开的谱理论

设 $E$ 为有限维实内积空间，$P_t$ 为 $L^2(E)$ 上的欧氏热半群。对 $v in L^2(E)$，热核 Rayleigh 差商 $Q_t(v) = t^(-1)(norm(v)^2 - chevron.l v, P_t v chevron.r)$ 非负，$t mapsto Q_t(v)$ 在 $(0, infinity)$ 上连续，并可写成积分核表示。设 $Omega subset E$ 可测，记 $R_Omega$、$E_Omega$ 为限制与零延拓算子。

#definition[截断热步算子][对 $tau in bb(R)$，在 $L^2(Omega)$ 上定义 $F_Omega(tau) = R_Omega compose P_tau compose E_Omega$。]

$F_Omega(tau)$ 自伴、正且为压缩。其 $n$ 次迭代 $F_Omega(tau)^n 1_Omega$ 在 $Omega$ 上几乎处处由迭代截断热核 $k_Omega^((n))$ 表示，且 $chevron.l 1_Omega, F_Omega(tau)^n 1_Omega chevron.r = integral_Omega k_Omega^((n))$。若 $(1-theta) Omega_0 + theta Omega_1 subset Omega_theta$，$theta in (0,1)$，则 $k_Omega^((n))$ 逐点对数凹，因而上式左端关于 $theta$ 对数凹；这是 Prékopa–Leindler 不等式的迭代形式。

#theorem[凸区域零迹定理][若 $Omega subset E$ 为非空有界凸开集，$u in W^(1,2)(E)$ 在 $Omega$ 外几乎处处为零，则 $u$ 在 $Omega$ 上的限制属于 $W_0^(1,2)(Omega)$。]

设 $Omega subset bb(R)^iota$ 为有界开集。记 $R_0 = (-Delta + 1)^(-1)$ 为移位 Dirichlet 预解式，它把 $f in L^2(Omega)$ 送到方程 $(-Delta+1)u=f$ 的弱解 $u in W_0^(1,2)(Omega)$；相应双线性型 $a(u,v) = integral_Omega (chevron.l nabla u, nabla v chevron.r + u v)$ 在 $W_0^(1,2)(Omega)$ 上以 $1$ 为强制常数。对 $tau>0$，截断热预解式 $R_tau = (1 + tau^(-1)(1 - F_Omega(tau)))^(-1)$ 自伴、正且为压缩，并满足 $u + tau^(-1)(u - F_Omega(tau)u) = f$，其中 $u = R_tau f$。

#theorem[强预解式收敛与 Trotter 乘积公式][若 $Omega$ 非空、有界、凸且开，则对每个 $f in L^2(Omega)$，当 $tau -> 0^+$ 时 $R_tau f$ 在 $L^2(Omega)$ 中强收敛于 $R_0 f$；对 $T>0$，$F_Omega(T/n)^n f$ 强收敛于 $psi_T(R_0) f$，其中 $psi_T(r) = op("exp")(-T(r^(-1)-1))$（$r>0$），$psi_T(r)=0$（$r<=0$）。]

#proof[前者由一致能量界 $Q_tau(E_Omega R_tau f) <= norm(f)^2$ 与零迹定理给出；后者依据标量估计 $0 <= op("exp")(-n(1-s)) - s^n <= 2n/(n-1)^2$（$n>=2$，$s in [0,1]$），它给出算子范数比较 $norm(psi_T(R_(T/n)) - F_Omega(T/n)^n) <= 2n/(n-1)^2$，再由正压缩算子连续函数演算的强连续性取极限。]

对有界非空开集 $Omega subset bb(R)^(N)$，本征基展开给出 $chevron.l 1_Omega, psi_T(R_0) 1_Omega chevron.r <= norm(1_Omega)^2 op("exp")(-T lambda_1(Omega))$，而对基态取绝对值可得与 $T$ 无关的常数 $C>0$，使 $C op("exp")(-T lambda_1(Omega))$ 不超过该内积，故 $-T^(-1) op("log") chevron.l 1_Omega, psi_T(R_0) 1_Omega chevron.r -> lambda_1(Omega)$（$T -> infinity$）。

#theorem[Brascamp–Lieb 定理][对凸体 $K, L subset bb(R)^N$ 与 $t in [0,1]$，$lambda_1(t K + (1-t)L)^(-1/2) >= t lambda_1(K)^(-1/2) + (1-t) lambda_1(L)^(-1/2)$。]

#proof[将上述指数衰减速率、Trotter 乘积公式与截断热核的对数凹性结合，先得 $lambda_1(Omega_t) <= t lambda_1(Omega_0) + (1-t) lambda_1(Omega_1)$（其中 $t Omega_0 + (1-t) Omega_1 subset Omega_t$），再由特征值对伸缩的齐次性化为所陈述的凹性。]

等号在正位似体以及一维区间上成立；中点情形与更一般的重参数化 $K mapsto f(lambda_1(K))$（其中 $r mapsto f(r^(-2))$ 凹且单调不减）同样成立。对第二特征值 $lambda_2$，Minkowski 凹性失效，反例为 $bb(R)^2$ 中的矩形 $[0,1] times [0,1/2]$ 与 $[0,1] times [0,3/2]$；指数 $-1/2$ 是尖锐的。

#theorem[Kato 连续根定理][设 $[a,b]$ 为紧区间，$P$ 为其上次数固定为 $n$ 的首一复多项式连续族。则存在 $n$ 个连续函数 $r_1, dots, r_n : [a,b] -> bb(C)$，使 $P(t) = product_(i=1)^n (X - r_i(t))$。特别地，$n$ 阶复矩阵的连续族在 $[a,b]$ 上具有连续的特征值参数化。]

多维参数空间中，判别式轨迹周围的单值化障碍会阻止全局连续选根，故该结论本质上是一维的。典型例子为 $A(t) = mat(delim: "(", 0, t; 1, 0)$：其特征多项式为 $X^2 - t$，两个特征值在 $t=0$ 处相交。

设 $Z$ 为复 Banach 空间。当 $norm(S-T)$ 小于 $T$ 的预解式半径时，$S$ 在同一谱球内可逆，$(mu - S)^(-1)$ 由 Neumann 级数给出，并满足相应的算子范数界与预解式差界；于是谱是上半连续的，且闭圆盘可稳定到开球。对仿射族 $T(z) = A + z B$，Riesz 投影 $Pi_C(T(z))$ 在 $abs(z) < epsilon$ 内可展成幂级数；结合 Kato 的双投影秩不变性可知，秩为 $1$ 的孤立谱点是单极点，相应的简单孤立特征值随参数解析。沿围道 $C$ 定义约化预解式交换子逆 $R = -(2 pi upright(i))^(-1) integral.cont_C (z-G)^(-1) B (z-G)^(-1) dif z$，则 $G R - R G = B Pi_C - Pi_C B$，且 $norm(R) <= ell(C)/(2 pi) M^2 norm(B)$，其中 $M$ 为预解式在 $C$ 上的范数上界，$ell(C)$ 为围道弧长。映射 $T mapsto Pi_C(T)$ 在 $C$ 位于预解集的区域上 $C^infinity$ 光滑，沿固定围道关于参数 $C^m$ 光滑；一致谱隙保证局部围道分离，而在区间端点处 $t mapsto Pi_C(G(t))$ 无穷阶平坦。

设 $Pi_1, dots, Pi_m$ 为 $Z$ 上两两正交、幂等且和为恒等算子的有界算子族，称为投影分划。若 $Pi_j B Pi_j = 0$ 对每个 $j$ 成立，则称 $B$ 关于该分划非对角，此时有普适的双交换子恒等式 $frac(1,2) sum_j [[B, Pi_j], Pi_j] = B$。对 $C^1$ 的投影分划族，Kato 平行移动的生成元为 $K(t) = sum_j Pi_j'(t) Pi_j(t)$，基本交换关系为 $[K(t), Pi_j(t)] = Pi_j'(t)$；其传播子 $W(t,s)$ 满足交织关系 $W(t,s) Pi_j(s) = Pi_j(t) W(t,s)$，在各 $Pi_j(t)$ 自伴时为酉算子。若 $G(t)$ 与每个 $Pi_j(t)$ 交换，则 $c G + K$ 的传播子分解为平行移动与动力学相位之积。

#theorem[绝热分部积分与定量跟踪][设 $G, K$ 在 $[a,b]$ 上连续，$Pi$ 为投影分划且 $K$ 非对角，$C^1$ 路径 $R_j$ 满足 $[G, R_j] = [[K, Pi_j], Pi_j]$。则对 $epsilon != 0$，相应传播子之差满足 $norm(X_epsilon(t,r) - Y_epsilon(t,r)) <= C epsilon$，其中 $C$ 只依赖于 $R_j$、$R_j'$、$K R_j$ 的范数上界与区间长度；若 $R_j(a) = 0$，则界可改进为与 $t-a$ 成正比。]

#proof[对满足 $Z_1' = -Z_1(epsilon^(-1) G_1 + K_1)$、$Z_2' = (epsilon^(-1) G_2 + K_2) Z_2$ 的算子值振荡项作分部积分，以 $R_j$ 消去 $epsilon^(-1)$ 阶的项，余项由单传播子范数自举控制。同样的分部积分给出向量值非平稳相位估计：当相位导数纯虚且有正下界 $Delta$ 时，积分的范数由 $epsilon$ 乘以 $M_0, M_1, Omega_1$ 与 $Delta^(-1), Delta^(-2)$ 的组合控制。]

在 $bb(C)^2$ 上取坐标投影与 $K(v_0, v_1) = (v_1, -v_0)$，$G = -Pi_0 + Pi_1$，则跟踪误差不超过 $4 epsilon$；若改取对角扰动 $K = pi Pi_0$，则 $K$ 不再非对角，跟踪界失效，说明该条件不可省。

在实 Hilbert 空间 $H$ 上，设 $A$ 自伴、$S$ 有界自伴，定义 Birman–Schwinger 算子束 $L_gamma = A - gamma^(-1) S^2$ 与算子 $Q = S A^(-1) S$。由 Kato–Rellich 定理，$L_gamma$ 自伴；$Q$ 自伴，且当 $A$ 非负时二次型非负。当 $S compose A^(-1)$ 紧时，$Q$ 紧，且对 $gamma>0$ 与充分大的位移 $c$，$A$ 与 $L_gamma$ 在 $-c$ 处的预解式之差紧。由此得到 Weyl 型本质谱不变性：$L_gamma$ 与 $A$ 的本质谱相同，本质谱下确界亦不变，并以 $A$ 的谱隙为下界。

== Dirichlet 变分极大极小特征值

设 $Omega subset.eq bb(R)^d$（$d >= 1$）为开集，$W_0^(1,2)(Omega)$ 为其零边值 Sobolev 空间。在该空间上取 Dirichlet 能量 $cal(E)(u) = integral_Omega norm(nabla u)^2 dif x$、双线性型 $cal(E)(u, v) = integral_Omega chevron.l nabla u, nabla v chevron.r dif x$ 以及 $L^2$ 内积 $chevron.l u, v chevron.r = integral_Omega u v dif x$。只要 $Omega$ 非空，这个空间就是无穷维的。

#definition[Rayleigh 商与变分特征值][
非零元 $u$ 的 Rayleigh 商定义为 $R(u) = cal(E)(u) / norm(u)_(L^2)^2$。对子空间 $E subset.eq W_0^(1,2)(Omega)$，记 $m(E) = inf_(u in E, u != 0) R(u)$。第 $n$ 个变分 Dirichlet 特征值定义为
$ lambda_n (Omega) = sup_E m(E), $
其中上确界取遍 $W_0^(1,2)(Omega)$ 中余维数不超过 $n-1$ 的非零子空间 $E$。与之相应的非严格计数函数为
$ N_Omega (lambda) = op("card") lr(\{ k >= 1 : lambda_k (Omega) <= lambda \}). $
]

由定义直接得到：变分特征值非负且随指标单调不减；区域扩大使每个特征值不增，即 $Omega_1 subset.eq Omega_2$ 时 $lambda_n (Omega_2) <= lambda_n (Omega_1)$；而 $lambda_1 (Omega)$ 正是 Rayleigh 商在全体非零元上的下确界。若某个 $n$ 维子空间上恒有 $R <= M$，则 $lambda_n (Omega) <= M$；利用 $L^2$ 中几乎标准正交的试验族也可得到同类的上界。

#theorem[有限测度开集上的离散谱][
设 $Omega subset.eq bb(R)^d$ 非空且 Lebesgue 测度有限。则存在 $L^2 (Omega)$ 的一组标准正交 Hilbert 基 $(u_k)$ 与正数序列 $(kappa_k)$，使每个 $u_k in W_0^(1,2)(Omega)$ 满足
$ cal(E)(u_k, v) = kappa_k chevron.l u_k, v chevron.r quad (v in W_0^(1,2)(Omega)), $
并且 $lambda_(k+1)(Omega) = kappa_k$。特别地，每个变分特征值都是 $-Delta$ 的弱 Dirichlet 特征值，严格为正，且 $lambda_k (Omega) -> infinity$。
]
#proof[测度有限保证嵌入 $W_0^(1,p)(Omega) arrow.r.hook L^p(Omega)$ 紧，于是 Dirichlet 双线性型在 $L^2$ 范数下强制，变分极大极小原理给出标准正交特征基；正性、离散性与发散性随后由 Poincaré 不等式与紧性得到。]

在有界区域上，上述构造还可由任意一组标准正交弱特征基通过能量 Parseval 恒等式重新得到：$cal(E)(v) = sum_k kappa_k chevron.l u_k, v chevron.r^2$，且缩放后的族在 $W_0^(1,2)(Omega)$ 的图内积下构成 Hilbert 基。几何上，若 $Omega$ 含于平板 $lr(\{ x : a < x_i < b \})$，则对一切 $u in W_0^(1,2)(Omega)$ 有
$ (pi / (b - a))^2 norm(u)_(L^2)^2 <= norm(partial_i u)_(L^2)^2 <= norm(nabla u)_(L^2)^2, $
且常数是尖锐的。

#proposition[盒子的精确谱][
设 $Omega = product_i (a_i, b_i)$，$a_i < b_i$。则 $lambda_1 (Omega) = sum_i (pi / (b_i - a_i))^2$，全部特征值由正整指标 $m$ 给出，为 $sum_i (m_i pi / (b_i - a_i))^2$，其重数等于取同一值的指标个数。因此 $N_Omega (lambda)$ 等于落入椭球 $sum_i (m_i pi / (b_i - a_i))^2 <= lambda$ 的正整点个数；特别地在区间 $(0,1)$ 上 $lambda_n = n^2 pi^2$。
]
#proof[乘积正弦模在 $L^2$ 中标准正交并对角化 Dirichlet 双线性型，于是特征基已经显式给出，极大极小原理只需核对枚举。]

#theorem[Weyl 渐近律][
设 $Omega subset.eq bb(R)^d$ 非空有界且边界为零测集，记 $omega_d$ 为单位球的体积。则当 $lambda -> infinity$ 时
$ N_Omega (lambda) = (omega_d |Omega| / (2 pi)^d) lambda^(d/2) (1 + o(1)), $
从而对任意固定偏移 $k_0$，$lambda_(k + k_0) (Omega)$ 与 $lr(( (2 pi)^d k / (omega_d |Omega|) )^(2/d))$ 同阶，且体积 $|Omega|$ 可由计数函数或特征值渐近地恢复。若只假定 $Omega$ 非空有界，则存在常数 $c_1, c_2 > 0$ 使 $c_1 k^(2/d) <= lambda_k (Omega) <= c_2 k^(2/d)$。
]
#proof[用内、外方格逼近区域：Courant 的 Dirichlet 上界与 Neumann 余弦下界给出两侧的格点计数，再由方格体积收敛得到渐近；多项式界则由盒子的格点计数与区域单调性夹逼得到。]

#theorem[内半径与 Li–Yau 两侧界][
设 $Omega$ 非空有界，$rho(Omega)$ 为其内半径，$j_(d/2-1, 1)$ 为 Bessel 函数 $J_(d/2-1)$ 的第一个正零点。则
$ lambda_1 (Omega) <= (j_(d/2-1, 1) / rho(Omega))^2, $
若 $Omega$ 此外是凸的，则 $pi^2 / (4 rho(Omega)^2) <= lambda_1 (Omega)$。另一方面，对任意 $k >= 1$ 有 Berezin–Li–Yau 型下界
$ ((2 pi)^2 d / (d + 2)) (k / (omega_d |Omega|))^(2/d) <= lambda_k (Omega). $
]
#proof[上界取内切球上的径向 Bessel 基模作试验函数并用区域单调性；凸情形的下界沿到边界的距离方向使用一维 Poincaré 不等式。Li–Yau 下界由 Fourier 变换的动能估计与正交族的逐点 Bessel 界对特征值求和得到。]

这些界在简单区域上是尖锐的：区间上 Hersch–Protter 界与内切球界同时取等，单位正方形上 $rho = 1/2$、$lambda_1 = 2 pi^2$，而 Li–Yau 界在 $k=1$ 时给出 $2 pi$。

#proposition[刚体变换与伸缩][
设 $e$ 为 $bb(R)^d$ 的刚体等距，$a > 0$，$v in bb(R)^d$。则对每个 $n$ 有
$ lambda_n (e Omega) = lambda_n (v + Omega) = lambda_n (Omega), quad lambda_n (a Omega) = lambda_n (Omega) / a^2, $
相应地 $N_(a Omega) (lambda) = N_Omega (a^2 lambda)$。坐标置换同样不改变变分谱。
]
#proof[这些变换把零边值 Sobolev 空间等距地映到对应区域上，并分别保持或按比例改变 $L^2$ 范数与 Dirichlet 能量，故 Rayleigh 商及其极大极小值按所述方式变化。]

最后，变分原理还给出 Dirichlet 与 Neumann 谱的比较：在有界开集上 $mu_k (Omega) <= lambda_(k+1)(Omega)$，因而 $N_Omega^D (lambda) <= N_Omega^N (lambda)$；对两两不交的开子族，Dirichlet 计数函数超可加，而覆盖区域的 Neumann 计数函数次可加。由此可以陈述 Pólya 猜想 $N_Omega^D (lambda) <= (omega_d |Omega| / (2 pi)^d) lambda^(d/2)$，它对刚体变换与正伸缩不变，并沿全等的开铺砌向铺砌块传递。

== Jacobi 算子的谱结构与变分原理

设 $cal(H) = ell^2(bb(Z); bb(C))$，双边移位 $S$ 由 $(S psi)_n = psi_(n+1)$ 给出。对实序列 $a, b : bb(Z) -> bb(R)$，形式 Jacobi 差分式为
$ (tau_(a,b) u)_n = a_n u_(n+1) + b_n u_n + a_(n-1) u_(n-1) $；
$ell^2(bb(N); bb(C))$ 到 $cal(H)$ 的零延拓等距嵌入记为 $iota_(>=0)$，其伴随 $Pi_(>=0)$ 是到半直线的正交限制。

#definition[Jacobi 算子与传递矩阵][
设 $a, b in ell^infinity(bb(Z); bb(R))$。有界 Jacobi 算子 $J_(a,b) in cal(B)(cal(H))$ 是 $tau_(a,b)$ 在 $cal(H)$ 上诱导的有界算子；$a_n equiv 1$ 时，$H_V = J_(a, V)$ 称为势 $V$ 的离散 Schrödinger 算子。半直线 Jacobi 算子定义为压缩 $J_(a,b)^+ = Pi_(>=0) J_(a,b) iota_(>=0)$。若对一切 $n$ 有 $a_n != 0$，则一步传递矩阵
$ M_n(z) = mat(delim: "(", (z - b_n) / a_n, -1 / a_n; a_n, 0) $
的行列式为 $1$；记 $M^((N))(z) = M_(N-1)(z) ... M_0(z)$，$M^((0))(z) = I_2$。
]

#theorem[有界 Jacobi 算子的谱性质][
设 $a, b in ell^infinity(bb(Z); bb(R))$。则 $J_(a,b)$ 在 $cal(H)$ 上自伴，其谱非空且含于区间
$ lr(( - norm(b)_infinity - 2 norm(a)_infinity, norm(b)_infinity + 2 norm(a)_infinity )) $，
并且 $max(norm(a)_infinity, norm(b)_infinity) <= norm(J_(a,b)) <= norm(b)_infinity + 2 norm(a)_infinity$。若对一切 $n$ 有 $a_n != 0$，则每个特征空间 $ker(J_(a,b) - E I)$ 至多一维，且由 $delta_0, delta_1$ 在 $J_(a,b)$ 的多项式作用下生成的子空间在 $cal(H)$ 中稠密。
]

#proof[
算子可分解为对角算子与移位及其伴随的组合，由此得到自伴性与范数上界。点谱的单纯性来自二阶递推：形式解由初值 $u_0, u_1$ 唯一决定；多项式循环性则由递推把支撑逐位推向两侧得到。
]

二阶差分方程的渐近行为由 $2 times 2$ 辛矩阵控制。辛传递矩阵 $T(t) = mat(delim: "(", 0, -1; 1, t)$ 属于 $"SL"(2, bb(R))$，其中元素按迹的绝对值分为椭圆型（小于 $2$）、双曲型（大于 $2$，共轭于 $op("diag")(alpha, alpha^(-1))$，$abs(alpha) > 1$）与抛物型（等于 $2$，除去 $plus.minus I_2$）。设 $q : bb(Z) -> bb(R)$ 为实势，差分方程 $g(i+1) + g(i-1) + q(i) g(i) = 0$ 的状态向量 $u_g(i) = (g(i-1), g(i))^top$ 满足 $u_g(i+1) = -T(q(i)) u_g(i)$；以 $m$ 为基点的 $n$ 步单值矩阵 $M_n(q, m) = T(q(m+n-1)) ... T(q(m))$ 的行列式为 $1$。

#theorem[周期势的 Floquet–Bloch 色散关系][
设 $q : bb(Z) -> bb(R)$ 是 $n$ 周期势，$n > 0$。存在非零解满足 $g(i+1) + g(i-1) + q(i) g(i) = 0$ 与 $g(i+n) = e^(i n k) g(i)$，当且仅当 $e^(i n k)$ 是 $(-1)^n M_n(q, m)$ 的特征值。特别地，存在某个实拟动量的 Bloch 模当且仅当 $abs(op("tr") M_n(q, m)) <= 2$；若 $abs(op("tr") M_n(q, m)) > 2$，则该方程的每个实有界解都恒为零。
]

#proof[
状态向量的一步递推迭代 $n$ 步并利用周期性，即把拟周期条件化为带符号单值矩阵的特征值条件。迹的绝对值超过 $2$ 时单值矩阵为双曲型，其特征值的绝对值不等于 $1$，于是任何非零解在某一方向指数增长。
]

对 $tau_(a,b) u = z u$ 的两个形式解 $u, w$，Wronskian $W_a(u, w)_n = a_n (u_n w_(n+1) - u_(n+1) w_n)$ 与 $n$ 无关。

设 $a, b : bb(N) -> bb(R)$，$tau_(a,b)^+$ 在 $n = 0$ 处取 Dirichlet 边界条件。离散 Green 恒等式给出
$ sum_(k=0)^N (f_k (tau_(a,b)^+ g)_k - (tau_(a,b)^+ f)_k g_k) = W_a(f, g)_N $。
极小算子 $J_min(a, b)$ 定义在有限支撑序列上且对称，极大算子 $J_max(a, b)$ 满足 $J_min(a, b)^* = J_max(a, b)$。

#theorem[半直线的极限点判据][
设对一切 $n$ 有 $a_n > 0$。若存在 $lambda in bb(R)$ 与实的形式解 $v$ 满足 $tau_(a,b)^+ v = lambda v$ 而 $v in.not ell^2(bb(N); bb(C))$，则 $J_min(a, b)$ 本质自伴，其闭包等于 $J_max(a, b)$，从而 $J_max(a, b)$ 自伴；任何满足 $J_min(a, b) subset.eq S$ 的对称扩张 $S$ 的闭包仍等于 $J_max(a, b)$。
]

#proof[
由 Green 恒等式，边界项恰为 Wronskian，而非平方可和的实解排除了极大算子在非实点处的特征解，于是亏指数为 $(0, 0)$。
]

反之，若归一化的标准形式解在 $z = plus.minus i$ 处皆平方可和，则闭包的亏指数为 $(1, 1)$，极小算子不再本质自伴，其自伴扩张由圆周参数化；Berezanskii 增长判据（$a_n > 0$、$b$ 有界、$sum a_n^(-1) < infinity$ 且 $a_(n+2) a_n <= a_(n+1)^2$ 最终成立）给出充分条件，$a_n = 2^n$、$b = 0$ 即是这样的例子。

有限 Jacobi 矩阵 $Q_N(a, b)$ 是实对称三对角矩阵，其升序特征值满足 Cauchy 交错 $lambda_k(Q_(N+1)) <= lambda_k(Q_N) <= lambda_(k+1)(Q_(N+1))$，且在 $a_n != 0$ 时严格递增；边界秩一扰动与原矩阵的谱弱交错，扰动为正时严格交错。若 $abs(a_n) <= C$ 且 $b_n -> infinity$，则 $J_max(a, b)$ 有紧预解式，且有限截断的特征值单调下降收敛：$lambda_k(Q_N(a, b)) arrow.b lambda_k(J_max(a, b))$。对具有有序离散特征基的无界自伴算子，Ky Fan 型不等式 $sum_(j < k) lambda_j(A) <= sum_(j < k) q_A(phi_j)$ 对形式域中任意正交归一的 $phi_0, dots, phi_(k-1)$ 成立，其中 $q_A$ 为谱二次型。

设 $T$ 为无限维复 Hilbert 空间上的有界自伴算子。记 $E_min(T) = inf sigma_"ess"(T)$，$S_min(T) = inf_(norm(x) = 1) op("Re") chevron.l T x, x chevron.r$，并定义极小极大值
$ mu_n(T) = sup_(op("dim") L <= n) inf_(x in L^perp, norm(x) = 1) op("Re") chevron.l T x, x chevron.r $。

#theorem[本质谱之下的极小极大原理][
对每个 $n$ 有 $mu_n(T) <= E_min(T)$，且 $mu_n(T) -> E_min(T)$。并且恰有以下两种情形：若 $mu_n(T) < E_min(T)$，则它是严格位于 $E_min(T)$ 之下的离散特征值，并存在正交归一的特征向量 $e_0, dots, e_n$ 满足 $T e_i = mu_i(T) e_i$；若 $mu_n(T) = E_min(T)$，则 $E_min(T)$ 之下的离散特征值只有有限个，其总重数不超过 $n$。
]

#proof[
Weyl 判据表明，当 $a < E_min(T)$ 时谱子空间 $cal(H)_((-, a))$ 有限维，其维数等于 $a$ 之下各特征值重数之和；而 $mu_n(T) < a$ 当且仅当 $n$ 小于该维数，由此得到两种情形以及收敛性。
]

基态能量 $S_min(T)$ 等于谱的下确界，当它严格小于 $E_min(T)$ 时在单位球面上可达；谱隙为正时，约化预解式 $R$ 自伴非负且 $norm(R^(1/2)) <= Delta_0^(-1/2)$。对角元一致低于 $E_min(T)$ 且非对角元衰减的正交归一序列保证 $E_min(T)$ 之下有无穷多个离散特征值。

最后考虑赋范环中的广义 Drazin 逆。元素 $a$ 称为拟幂零的，若 $norm(a^n)^(1/n) -> 0$；在复 Banach 代数中这等价于其谱半径为零。

#theorem[广义 Drazin 逆的存在唯一性][
设 $A$ 为含单位的赋范环，$a in A$。若存在 $x in A$ 与 $a$ 交换，满足 $x a x = x$ 且 $a - a^2 x$ 拟幂零，则这样的 $x$ 唯一，记作 $a^d$，并称 $a$ 广义 Drazin 可逆。此时 $a^pi = 1 - a a^d$ 是与 $a$ 交换的幂等元，且 $a + a^pi$ 为单位；反之，若 $p = p^2$ 与 $a$ 交换、$a p$ 拟幂零且 $a + p$ 为单位，则 $a$ 广义 Drazin 可逆。又 $a b$ 广义 Drazin 可逆当且仅当 $b a$ 广义 Drazin 可逆，此时 $(b a)^d = b ((a b)^d)^2 a$。
]

#proof[
唯一性由双交换子定理得到：与 $a$ 交换的元素必与 $a^d$ 交换。Cline 公式则由直接验证得到。
]

对有界线性算子，这一条件等价于把空间分解为两个闭的不变子空间，使算子在一个上可逆、在另一个上拟幂零；此时 $0$ 不是谱的聚点。若 $a b = 0$ 且 $a, b$ 皆广义 Drazin 可逆，则 $a + b$ 亦然。

== 射影联合谱、谱的 Lebesgue 分解与 Neumann 谱

设 $R$ 为含单位元的 $bb(C)$-代数，$A = (A_i)_(i in I)$ 是 $R$ 中由有限指标集 $I$ 标号的一族元素。

#definition[射影联合谱][
系数向量 $c = (c_i)_(i in I)$ 属于 $A$ 的射影联合谱 $sigma(A)$，若 $sum_(i in I) c_i A_i$ 在 $R$ 中不可逆。
]

在非平凡代数中零向量总属于 $sigma(A)$；重新编号把联合谱变成原集合的原像，代数同构保持联合谱，域上的联合谱对数乘封闭。伴随族 $(A_i^*)$ 的联合谱是 $sigma(A)$ 逐坐标取共轭的原像，故自伴族的联合谱在逐坐标共轭下不变。设 $H$ 为复 Hilbert 空间，$U$ 为 $H$ 上的酉算子，则 $T mapsto U^* T U$ 是 $cal(B)(H)$ 的代数自同构，保持任意有限算子族的联合谱；若 $U$ 为反酉算子，该共轭把联合谱变为逐坐标共轭的原像，因而保持自伴算子族的联合谱。

在有限维复 Hilbert 空间上，正交投影按值域的包含关系成格，$P or Q$、$P and Q$ 分别是到 $P H + Q H$、$P H inter Q H$ 的正交投影。秩满足模等式 $op("rank")(P or Q) + op("rank")(P and Q) = op("rank") P + op("rank") Q$；每个投影是 $op("rank") P$ 个两两正交的秩一投影之和。

#theorem[正交投影的联合谱][
设 $P, Q$ 是非平凡有限维复 Hilbert 空间上的正交投影。$P + Q$ 可逆当且仅当 $P or Q = 1$，$P - Q$ 可逆当且仅当 $P or Q = 1$ 且 $P and Q = 0$。二元组 $(P, Q)$ 的联合谱由条件 $P = 1$、$Q = 1$、$P or Q = 1$ 以及（在 $P or Q = 1$ 时）$P and Q = 0$ 完全决定。
]

#proof[
把 $H$ 按 $P H$ 与 $Q H$ 的和、交及其正交补分解，逐块判断 $c_1 P + c_2 Q$ 的核，即可读出不可逆的系数对。
]

对有限族正交投影，其和可逆当且仅当格上确界为 $1$；上确界不为 $1$ 时联合谱是整个系数空间。例如 $bb(C)^3$ 中两条不张成全空间的直线上的投影，其联合谱即为全空间。

设 $P$ 是 $H$ 上的 Borel 投影值测度，对角标量测度为 $mu_psi(B) = norm(P(B) psi)^2$。则 $P(B) psi = 0$ 当且仅当 $mu_psi(B) = 0$，$P(B) psi = psi$ 当且仅当 $mu_psi$ 在 $B$ 的补上为零，$mu_(P(B) psi)$ 是 $mu_psi$ 在 $B$ 上的限制。

#definition[谱子空间][
设 $P$ 是实直线上的 Borel 投影值测度。向量 $psi$ 属于连续子空间 $cal(H)_c(P)$，若对每个 $x in bb(R)$ 有 $mu_psi({x}) = 0$；属于纯点子空间 $cal(H)_"pp"(P)$，若 $mu_psi$ 在其原子集之外为零；属于绝对连续子空间 $cal(H)_"ac"(P)$，若 $mu_psi$ 关于 Lebesgue 测度绝对连续；属于奇异子空间 $cal(H)_s(P)$，若 $mu_psi$ 与 Lebesgue 测度互奇异。奇异连续子空间为 $cal(H)_"sc"(P) = cal(H)_c(P) inter cal(H)_s(P)$。
]

#theorem[谱的 Lebesgue 分解][
$H = cal(H)_"ac"(P) plus.o cal(H)_"sc"(P) plus.o cal(H)_"pp"(P)$，三个子空间闭且两两正交。到它们的正交投影之和为恒等算子，且每个都与任意谱投影 $P(B)$ 交换，因而每个谱投影都保持这三个子空间不变。对每个 $psi$ 有 $mu_psi = mu_(P_"ac" psi) + mu_(P_"sc" psi) + mu_(P_"pp" psi)$，三部分依次绝对连续、无原子的奇异、纯原子；这样的分解唯一。
]

#proof[
每个对角测度的原子集可数，故纯点子空间是各单点谱投影值域的闭线性张成，并与连续子空间互为正交补；再对绝对连续与奇异部分作 Lebesgue 分解，唯一性由测度分解的唯一性得到。
]

有界自伴算子 $T$ 的实谱测度由其复谱测度沿取实部映射推前得到，单点谱投影 $P({mu})$ 的值域恰为特征空间 $op("ker")(T - mu)$，纯点子空间是全部实特征空间的闭线性张成。实连续函数演算由谱积分唯一确定并保持范数；对实与复两种数域，同样的构造给出谱对角测度与谱投影，并满足乘法与补集公式。点质量投影值测度在任意集合上纯原子，而 $L^2(bb(R))$ 上按示性函数相乘的投影值测度处处纯绝对连续。

作为对照，设 $V$ 是 $ell^2(bb(Z); bb(C))$ 上具有 $p$-周期有界实势的离散 Schrödinger 算子。其纯点子空间平凡：每个对角谱测度无原子，且对一切 $E in bb(R)$ 有 $op("ker")(H_V - E) = 0$。Floquet 判别式是 $p$ 次首一多项式，并在势的平移下不变，故带边有限；单值矩阵在 $bb(C) without bb(R)$ 上有唯一收缩特征值。

设 $Omega subset bb(R)^n$ 为开集，$W^(1,2)(Omega)$ 为其 Sobolev 空间。

#definition[变分 Neumann 特征值][
$mu_k(Omega) = inf_(op("dim") W = k + 1) sup_(u in W, u != 0) frac(norm(nabla u)_(L^2(Omega))^2, norm(u)_(L^2(Omega))^2)$，其中 $W$ 取遍 $W^(1,2)(Omega)$ 的 $(k+1)$ 维子空间。计数函数 $N_Omega(lambda)$ 是移位二次型 $u mapsto norm(nabla u)^2 - lambda norm(u)^2$ 的负惯性指数。
]

若 $Omega$ 非空且嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧，则 $L^2(Omega)$ 有由 Neumann 特征函数组成的标准正交基，特征值单调趋于无穷，体积有限时 $mu_0(Omega) = 0$。此时 $N_Omega(lambda) = \#{k : mu_k(Omega) < lambda}$ 有限且单调，并且 $mu_k(Omega) < lambda <=> k + 1 <= N_Omega(lambda)$；换成非严格不等式即得非严格计数函数。

#theorem[Neumann 谱的界][
设 $Omega$ 是 $bb(R)^n$ 中非空有界开集，嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧。记半经典常数 $L_(gamma, n) = frac(Gamma(gamma + 1), (4 pi)^(n / 2) Gamma(gamma + 1 + n / 2))$，则对每个 $lambda >= 0$ 有 $L_(1, n) abs(Omega) lambda^(1 + n / 2) <= sum_(mu_k(Omega) < lambda) (lambda - mu_k(Omega))$，且存在只依赖 $n$ 的常数 $C_n$ 使 $mu_k(Omega) <= C_n (k / abs(Omega))^(2 / n)$。若 $Omega$ 有界凸，则 $frac(pi^2, op("diam")(Omega)^2) <= mu_1(Omega)$；若 $Omega_1 subset Omega_2$ 均为非空有界凸开集，则 $mu_k(Omega_2) <= 92^2 n^2 mu_k(Omega_1)$。
]

#proof[
变分刻画把各不等式化为有限维测试子空间上的 Rayleigh 商比较；紧嵌入给出特征基与计数函数的谱解释，Riesz 均值下界再由 Aizenman–Lieb 单调性传递到高阶。
]

Pólya 猜想断言 $N_Omega^(<=)(lambda) >= L_(0, n) abs(Omega) lambda^(n / 2)$；在平面上它化为 $abs(Omega) lambda / (4 pi) <= N_Omega^(<=)(lambda)$，并等价于 $mu_l(Omega) <= 4 pi l / abs(Omega)$。有界凸开集与有界 Lipschitz 区域都满足紧嵌入。特征值在刚体等距下不变，缩放满足 $mu_k(a Omega) = mu_k(Omega) / a^2$，有限覆盖给出计数函数的次可加性，乘积域上 $N_(Omega_1 times Omega_2)(lambda) = \#{(i, j) : mu_i(Omega_1) + mu_j(Omega_2) < lambda}$。一维区间上 $mu_k((a, b)) = (k pi / (b - a))^2$，边长为 $ell$ 的正方形上前两个正特征值都是 $pi^2 / ell^2$。$C^1$ 微分同胚把 Neumann 型拉回为一致椭圆矩阵加权形式，其 Courant–Fischer 特征值与原特征值相同；不连通的开集上 $mu_1$ 为零。

== 正规算子的谱重数、Riccati 解耦与 Riesz 投影

设 $H$ 为复 Hilbert 空间，$N$ 为其上的有界正规算子。两个有界算子 $T$、$S$ 称为酉等价，若存在酉算子 $U$ 使 $U T = S U$；这是等价关系，并保持算子范数、谱、自伴性与正规性。对 $sigma(N)$ 上的 Borel 测度 $nu$，记 $N_nu$ 为 $L^2(nu)$ 上乘以坐标函数的算子，它是范数不超过 $norm(N)$ 的正规算子。

#definition[标量谱测度][$sigma(N)$ 上的 Borel 测度 $mu$ 称为 $N$ 的标量谱测度，若 $mu$ 与 $N$ 的谱投影有完全相同的零测 Borel 集。等价地，每个对角测度都绝对连续于 $mu$，且 $mu$ 在这些对角测度的零集上消失。]

标量谱测度在互相绝对连续下不变，可分空间上的每个正规算子都有有限标量谱测度。对 $xi in H$，全体 $f(N) xi$（$f$ 为有界 Borel 函数）张成的闭子空间称为 $xi$ 生成的星循环 Borel 子空间，它约化 $N$ 及有界 Borel 函数演算。映射 $f |-> f(N) xi$ 给出 $L^2(mu_xi)$ 与该子空间的线性等距同构，并把 $N_(mu_xi)$ 变为 $N$ 在其上的限制。当 $nu$ 绝对连续于 $mu$ 时，乘以密度平方根给出相应的酉等价，并保持坐标乘法。

在可分空间中可取一列向量 $e_k$，使相应的星循环子空间两两正交并张成 $H$，于是 $N$ 酉等价于这些限制的直和。

#theorem[谱重数定理][设 $H$ 可分，$mu$ 为 $N$ 的有限标量谱测度。则存在单调递减的 Borel 子集列 $Delta_n subset bb(C)$，$Delta_0 = sigma(N)$，使 $N$ 酉等价于各 $N_(mu bar Delta_n)$ 的 $ell^2$-直和。]

反之，任意非空紧集都是某个无穷维复 Hilbert 空间上有界正规算子的谱，但谱与范数相同的两个正规算子未必酉等价。

矩阵束 $(U, V)$ 的特征多项式为 $det(X U - V)$，它对分块上三角的束相乘。矩阵值函数在一点解析当且仅当每个元素解析；矩阵运算、行列式、特征多项式的系数、伴随矩阵及可逆处的求逆都保持解析性。若 $f$ 在 $0$ 处解析，$rho >= 1$，则沿 $t -> 0^+$ 有 $f(t^(1/rho)) = sum_(n=0)^infinity t^(n/rho) c_n$，一阶与二阶 Taylor 余项分别为 $O(t^(1/rho))$ 与 $O(t^(2/rho))$。

设 $p$、$q$ 互素，$a p + b q = 1$。投影 $P = (b q)(M)$ 与 $M$ 交换，不依赖于 Bézout 分解，并在 $p(M) q(M) = 0$ 时幂等。若 $M Phi_0 = Phi_0 Omega_0$，$Phi_0$ 列满秩，且 $chi_(Omega_0)$ 与 $chi_M / chi_(Omega_0)$ 互素，则可补出互补的 $Phi_c$、$Omega_c$，使 $M$ 在相应的基下分块对角化。

#lemma[幂零 Sylvester 方程][设 $R$ 为环，$A^N = 0$，$B$ 可逆。则对任意 $C$，方程 $A X - X B = C$ 有唯一解 $X = -sum_(k<N) A^k C B^(-(k+1))$；$A$ 可逆而 $B$ 幂零的情形对称。更一般地，若 $V$ 可逆且 $V^(-1) U$ 幂零，则对任意 $B$，方程 $V X - U X B = C$ 有唯一解。]

#proof[把 $X$ 写成有限 Neumann 级数并逐项代入，幂零性使级数截断，唯一性由同一恒等式作用于齐次方程得到。]

对角块均幂零的分块上三角矩阵仍幂零，与非对角块无关。当首项系数在中心参数处消失时次数下降，部分根逃向无穷；经 Möbius 反演可得根的连续性与孤立圆盘内根数的局部不变性，单根可延拓为局部解析分支。

#theorem[解析 Riccati 解耦][设分块矩阵族 $M_(i j)$ 在 $z_0$ 处解析，$M_(2 1)(z_0) = 0$，且 $chi_(M_(1 1)(z_0))$ 与 $chi_(M_(2 2)(z_0))$ 互素。则存在在 $z_0$ 处解析的矩阵 $P$，$P(z_0) = 0$，用它作分块三角变换即可把该矩阵族化为分块上三角。]

互素性不可省去：$mat(delim: "(", 1, 1; z, 1)$ 在 $0$ 处没有满足 $P(0) = 0$ 的解析解。三块结构在相应幂零与可逆假设下也有类似的解析降维。

设 $E$ 为复 Banach 空间，$A$ 为 $E$ 上的闭算子。闭图性质保证 $A$ 可与 Bochner 积分及闭路积分交换。

#definition[谱圈与 Riesz 投影][若闭路 $C$ 位于 $A$ 的预解集中，且紧集 $W subset.eq sigma(A)$ 恰由 $C$ 围住，则称 $C$ 为 $W$ 的谱圈。对全纯权 $phi$，定义围道算子 $(2 pi upright(i))^(-1) integral.cont_C phi(s) R(s, A) dif s$；取 $phi = 1$ 即得 Riesz 投影 $P_C$。]

围道算子的值域落在 $A$ 的定义域中，并与预解算子及 $A$ 交换；它在同调下不变，满足 $I_phi I_psi = I_(phi psi)$，$P_C$ 幂等，对应不交谱分量的投影乘积为零，对不交并可加。

#theorem[Riesz 谱分解][设 $C$ 为紧开谱分量 $W$ 的谱圈，$P = P_C$，$M = op("ran") P$，$N_0 = op("ker") P$。则 $M$ 与 $N_0$ 是 $E$ 的互补闭子空间，$A$ 在 $M$ 上的限制是有界算子且谱为 $W$，$A$ 在 $N_0$ 上的限制是闭算子且谱为 $sigma(A) without W$。]

若 $s_0$ 为孤立谱点，则相应的点 Riesz 投影与隔离圆的半径及谱圈无关。若 $A$ 在该投影的值域上就是乘以 $s_0$，则称 $s_0$ 为单谱极点；此时投影的值域恰为特征空间，预解式在 $s_0$ 处有一阶极点。令 $D = (A - s_0) P_(s_0)$，若 $D^m = 0$，则称 $s_0$ 为阶不超过 $m$ 的有限阶谱极点。此时对 $k >= 1$ 有 $D^k = (2 pi upright(i))^(-1) integral.cont_C (s - s_0)^k R(s, A) dif s$，预解式有 Laurent 展开 $R(z, A) = sum_(k=1)^m D^(k-1) (z - s_0)^(-k) + H(z)$，其中 $H$ 在隔离圆盘上解析；指数型函数演算则给出 $e^(s_0 t) sum_(k<m) frac(t^k, k!) D^k$。二阶 Jordan 块的零点是阶为 $2$ 而非 $1$ 的谱极点。

最后考虑带参数的分块矩阵族 $A_alpha = mat(delim: "(", -alpha^(-p) Gamma + R_alpha, B_alpha; C_alpha, Q_alpha)$，$p > 0$。设 $det Gamma != 0$，$norm(alpha^p R_alpha) -> 0$，且其余三块的各元素在 $alpha -> 0^+$ 时一致有界。

#theorem[切割单元块生成的无界谱][在上述假设下，设 $gamma_1, ..., gamma_m$ 为 $Gamma$ 的特征根。则存在一致界 $M_0$ 与 $m$ 条特征值分支 $mu_k$，使 $abs(mu_k(alpha) + alpha^(-p) gamma_k) <= M_0$；在 $Gamma$ 可对角化且 $R_alpha$ 一致有界时，分支可进一步展开。]

取 $0 < r < min_k abs(gamma_k)$。Schur 补给出分块预解式，而圆半径按 $a^(-1)$ 缩放与算子按 $a$ 缩放相容。圆盘 $abs(z) < r alpha^(-p)$ 之外的 Riesz 补空间是 $A_alpha$-不变子空间，当 $alpha$ 充分小时其维数为 $m$，与 $r$ 无关，并等于相应特征空间的直和；它与切割单元坐标子空间的间隙趋于零，正交投影依算子范数收敛。指标经任意置换后结论不变。

== 谱流、谱算子与 Titchmarsh–Weyl 理论

设 $E$ 为实拓扑向量空间。若 $E$ 上存在与其线性结构和拓扑相容的完备内积结构，则称 $E$ 可 Hilbert 化；这一性质沿连续线性等价传递，并对闭子空间、商空间与直积封闭。可 Hilbert 化空间上的连续双线性型称为 Fredholm 型，若其 Riesz 算子为 Fredholm 算子。

#definition[余维 Grassmannian][设 $E$ 为实赋范空间，$k in bb(N)$。余维 Grassmannian 由满足 $dim(E/W) = k$ 的闭子空间 $W$ 组成，拓扑由 Banach 图卡给出：固定 $W_0$ 及其补空间 $C$，$f |-> op("graph")(f)$ 是从 $op("Hom")(W_0, C)$ 到与 $C$ 互补的 $k$ 余维闭子空间之集的同胚。实 Hilbert 空间上，取正交补给出它与 $k$ 维 Grassmannian 的同胚。]

设 $omega$ 为实赋范空间上强非退化的连续辛形式，即 Riesz 算子可逆的反对称连续双线性型。Lagrange 子空间自动闭；可 Hilbert 化时，全体 Lagrange 子空间 $Lambda(omega)$ 以正交投影映射为拓扑嵌入。与 $L_1$ 互补者构成开集，并由图算子 $T_L : L_0 -> L_1$ 参数化，$T |-> omega(T u, v)$ 给出到 $L_0$ 上连续对称双线性型之空间的同胚。

子空间对 $(L_0, L)$ 称为 Fredholm 对，若 $L_0 inter L$ 有限维、$L_0 + L$ 闭且余维有限；该关系对称并沿连续线性等价保持。与参考 Lagrange 子空间构成 Fredholm 对的 Lagrange 子空间之集在 $Lambda(omega)$ 中是开集。

设 $H$ 为实 Hilbert 空间，自伴 Fredholm 算子 $T$ 的负惯性指数记为 $n_-(T)$。若 $K subset.eq H$ 有限维且 $T$ 在 $K^perp$ 上的压缩 $D$ 可逆，则称 $K$ 为容许 Schur 子空间，此时 Schur 补 $S$ 与 $T$ 分块合同，$n_-(T) = n_-(S) + n_-(D)$ 且 $ker S tilde.eq ker T$。把自伴 Fredholm 算子的连续道路分成有限段，每段取容许 Schur 子空间，各段 Schur 补的负惯性指数差之和即局部谱流。

#theorem[Schur 谱流][设 $L : [a, b] -> op("End")(H)$ 是自伴 Fredholm 算子的连续道路。局部 Schur 补谱流 $op("sf")(L; a, b) in bb(Z)$ 与容许分割无关，关于拼接可加、反向取负、正交直和可加；固定端点的同伦、合同与端点相匹配的紧扰动都不改变谱流；负惯性指数处处有限时它等于两端负惯性指数之差。]

#proof[把区间细分到每段内 Schur 补的负惯性指数差完全确定谱流，分割无关性来自对两个分割取公共细分时的可加性；同伦不变性由矩形边界上的谱流为零得到，合同不变性由 Schur 补的协变性推出。]

#theorem[Maslov 指数][设 $(E, omega)$ 为实可 Hilbert 化辛 Banach 空间，$L_0 in Lambda(omega)$。对 Fredholm Lagrange Grassmannian 中的连续道路 $ell : [a, b] -> Lambda(omega)$，存在整数值 Maslov 指数 $mu(ell; a, b)$，由图卡覆盖分割定义并与分割无关，单张图卡内等于图双线性型道路的双线性谱流。它关于拼接可加、同伦不变，并由这两条性质连同单图卡公式唯一确定。]

#proof[图卡之间的转换是可逆算子族诱导的合同，由谱流的合同不变性得局部值相等；拼接可加与单图卡公式随即给出分割无关性与唯一性。]

现转向复 Hilbert 空间上的谱算子。有界 Borel 单位分解是把可测集 $B$ 映到幂等算子 $E(B)$ 的映射，满足 $E(emptyset) = 0$、$E(X) = 1$、$E(B inter C) = E(B) E(C)$，且范数一致有界；有界 Borel 函数对 $E$ 的积分由在示性函数上取 $E(B)$ 唯一确定。

#theorem[谱算子的结构][每个有界 Borel 单位分解都与一个正交投影值测度相似。有界算子 $S$ 是标量型谱算子，当且仅当存在有界 Borel 单位分解 $E$ 与 $R >= 0$，使 $S = integral z dif E(z)$ 且 $E$ 支撑在 $norm(z) <= R$ 上；等价地，$S$ 相似于有界正规算子。若 $U = S + Q_0$，其中 $S$ 标量型谱、$Q_0$ 拟幂零且二者交换，则称 $U$ 为 Dunford 谱算子，此时 $sigma(U) = sigma(S)$。每个 Dunford 谱算子都有可数投影巢上的 Rogers 三角化 $U = N + Q_1$，其中 $N$ 正规、$Q_1$ 拟幂零、$sigma(N) = sigma(U)$，且 $Q_1 N$、$N Q_1$ 与换位子均拟幂零。]

#proof[Wermer–Mackey 定理把单位分解化为正交投影值测度；Rogers 的构造沿可数投影巢逐级逼近正规部分，使余项及其与正规部分的乘积和换位子都拟幂零。]

单边右移位算子不容许这样的三角化，因而不是 Dunford 谱算子。

最后设 $V : bb(R) -> bb(R)$。方程 $-u'' + V u = lambda u$ 的 Carathéodory 解是指函数对 $(u, u')$：$u'$ 连续，$u$ 以 $u'$ 为导数，且 $u'(b) - u'(a) = integral_a^b (V(t) - lambda) u(t) dif t$。以 $x_0$ 为基点的基本解 $theta$、$phi$ 分别满足初值 $(1, 0)$ 与 $(0, 1)$，其 Wronskian 恒为 $1$；它们关于 $lambda$ 为整函数并满足阶 $1/2$ 的增长估计。当 $op("Im") lambda != 0$ 且 $x_0 < b$ 时，Weyl 圆盘 $D_b(x_0, lambda)$ 由
$ (op("Im") lambda)^2 integral_(x_0)^b norm(theta(t) + m phi(t))^2 dif t <= op("Im") lambda * op("Im") m $
定义，它恰是半径为 $(2 abs(op("Im") lambda) integral_(x_0)^b norm(phi(t))^2 dif t)^(-1)$ 的闭圆盘，Dirichlet $m$-函数 $-theta(b)/phi(b)$ 在其边界上。圆盘随 $b$ 嵌套，交集非空，其中任一点给出右端 Titchmarsh–Weyl 函数 $m_+(x_0, lambda)$；Weyl 解 $psi_+ = theta + m_+ phi$ 属于 $L^2([x_0, infinity))$。

#theorem[Weyl 择一性与本质自伴性][设 $V$ 局部可积。若在某一点 $(x_0, lambda_0)$ 处 $theta$ 与 $phi$ 同时属于 $L^2([x_0, infinity))$，则一切解都平方可积；否则 $V$ 在 $+infinity$ 处为极限点，此时 $m_+$ 在 $bb(C) without bb(R)$ 上全纯，Weyl 半径趋于 $0$，有限区间 Dirichlet $m$-函数局部一致收敛于 $m_+$，且 $m_+(b) - m_+(a) = integral_a^b (-m_+(t)^2 + V(t) - lambda) dif t$。在 $(0, infinity)$ 上，极小算子 $T_0 = -dif^2/dif x^2 + V$ 本质自伴，当且仅当 $V$ 在 $0^+$ 与 $+infinity$ 两端均为极限点。]

#proof[圆盘的嵌套性与紧性给出交的非空性；极限点情形半径趋于零，圆盘收缩为一点，由此得到 $m$-函数的全纯性与 Riccati 方程；半直线上的结论则由边界 Wronskian 项消失及亏格子空间的刻画推出。]

极限点的充分条件包括 $V(x) >= -k x^2$、远端有下界与 Reed–Simon 比较判据。自由粒子 $V = 0$ 是极限点，$V(x) = 1 - e^(4x)$ 给出极限圆的例子。

== 扭转刚度、转移上同调与加权 Robin–Steklov 谱

设 $Omega subset.eq bb(R)^d$ 为有界开集，$d >= 1$，$W_0^{1,2}(Omega)$ 为零迹 Sobolev 空间。Saint-Venant 扭转泛函为 $J_Omega(psi) = 2 integral_Omega psi dif x - integral_Omega norm(nabla psi)^2 dif x$。

#definition[扭转刚度与扭转应力函数][扭转刚度定义为 $T(Omega) = 4 sup_(psi in W_0^{1,2}(Omega)) J_Omega(psi)$。称 $u in W_0^{1,2}(Omega)$ 为弱扭转应力函数，若对每个 $v in W_0^{1,2}(Omega)$ 都有 $integral_Omega chevron.l nabla u, nabla v chevron.r dif x = integral_Omega v dif x$，即 $-Delta u = 1$ 在零迹条件下的弱解。]

#theorem[存在唯一性与变分公式][弱扭转应力函数 $u_Omega$ 存在且唯一，且 $u_Omega >= 0$ 几乎处处；成立 $T(Omega) = 4 integral_Omega u_Omega dif x = 4 integral_Omega norm(nabla u_Omega)^2 dif x$，并且对每个 $psi in W_0^{1,2}(Omega)$ 有 $J_Omega(psi) = integral_Omega u_Omega dif x - integral_Omega norm(nabla (psi - u_Omega))^2 dif x$。]

#proof[由 Poincaré 不等式与 Lax–Milgram 定理得到存在唯一性；配方恒等式给出变分公式，取 $psi = u_Omega$ 即得能量恒等式，非负性由截断或极小性得到。]

由此，$T$ 非负，在非空有界开集上严格为正，关于包含关系单调，对平移与刚体运动不变，在伸缩 $Omega mapsto r Omega$ 下按 $r^(d+2)$ 缩放，并对不交并可加。球上 $u_(B(x_0, R))(x) = (R^2 - norm(x - x_0)^2) / (2d)$ 几乎处处，$T(B(x_0, R)) = 4 abs(B(0, 1)) R^(d+2) / (d (d + 2))$；坐标轴椭球 $E_a$ 上应力函数是 $1 - sum_i (x_i / a_i)^2$ 的常数倍，刚度为 $4 abs(B(0, 1)) / (d + 2) product_i a_i (sum_i a_i^(-2))^(-1)$。若 $Omega = G without union.big_i overline(H_i)$ 是有界 Lipschitz 多连通区域，则容许空间取为在每个洞上几乎处处为常数的函数，它在 $W_0^{1,2}(G)$ 中闭，极小元仍存在唯一，所得刚度不超过外域刚度的四分之一。对同心圆环可得径向显式解，其刚度为 $(abs(B(0, 1)) / (d (d + 2))) (r_2^(d+2) - r_1^(d+2))$，平面情形即 $(abs(B(0, r_2))^2 - abs(B(0, r_1))^2) / (8 pi)$。

#proposition[边界距离矩比较][设 $delta_Omega(x)$ 为 $x in Omega$ 到边界的距离，$I_2(Omega) = integral_Omega delta_Omega(x)^2 dif x$。则 $I_2(Omega) <= T(Omega)$，且 $(2 / d) I_2(Omega) <= T(Omega)$；进一步有抛物障碍 $delta_Omega(x)^2 / (2d) <= u_Omega(x)$ 几乎处处。]

#proof[对任意满足 $phi(0) = 0$ 的 Lipschitz 剖面，$phi compose delta_Omega$ 属于 $W_0^{1,2}(Omega)$；代入变分下界并作适当选取与极限即得两式，障碍由比较原理给出。]

球上 $T = (2 (d + 1) / d) I_2$，故常数 $2 / d$ 严格次优。

#theorem[Pólya–Saint-Venant 不等式及其定量形式][设 $Omega^*$ 为与 $Omega$ 等测度的球，$d >= 2$。则 $T(Omega) <= T(Omega^*) = 4 abs(B(0, 1))^(-2 / d) abs(Omega)^((d + 2) / d) / (d (d + 2))$，且存在仅依赖于 $d$ 的常数 $C > 0$，使 $T(Omega^*) - T(Omega) >= C abs(Omega)^((d + 2) / d) alpha(Omega)^2$，其中 $alpha(Omega)$ 为 Fraenkel 不对称度；等号 $T(Omega) = T(Omega^*)$ 成立当且仅当 $Omega$ 几乎处处等于一个球。]

#proof[下界由比较对称化后的试验函数得到；定量部分把差值估计为不对称度的二次型，等号情形随即由定量不等式推出。]

一维中穿孔区间 $(-1, 0) union (0, 1)$ 表明不对称度为零并不迫使等号；平面单位面积椭圆族给出二次阶的尖锐性，指数 $p < 2$ 时不存在一致的常数。凸区域若位于宽度为 $w$ 的板内，则 $T(Omega) / 4 <= w^2 abs(Omega) / 12$；平面上去掉有限个点不改变刚度。

设 $A : bb(R) -> "SL"(2, bb(C))$ 连续且以 $1$ 为周期，$alpha in bb(R)$。记 $A_n(alpha, x) = product_(j=0)^(n-1) A(x + j alpha)$，并定义 $L(alpha, A) = inf_(n >= 1) 1 / n integral_0^1 op("log") norm(A_n(alpha, x)) dif x$。由次可加性，该下确界是极限且非负；范数的指数增长 $norm(A_n) >= C e^(gamma n)$ 蕴含 $L >= gamma$，故一致双曲时 $L > 0$。若 $A$ 在水平带 $S_(delta_0) = lr(\{ z in bb(C) | abs(op("Im") z) < delta_0 \})$ 上全纯且以 $1$ 为周期，令 $A_epsilon(x) = A(x + i epsilon)$，并定义加速 $omega(alpha, A_epsilon) = 1 / (2 pi) lim_(h -> 0^+) (L(alpha, A_(epsilon + h)) - L(alpha, A_epsilon)) / h$。

#theorem[凸性、反射对称与 Avila 三歧][函数 $epsilon mapsto L(alpha, A_epsilon)$ 在 $(-delta_0, delta_0)$ 上凸且连续，右导数 $omega(alpha, A_epsilon)$ 处处存在并关于 $epsilon$ 单调。若 $A(overline(z)) = overline(A(z))$，则 $L(alpha, A_(-epsilon)) = L(alpha, A_epsilon)$，从而 $L(alpha, A_0)$ 是最小值；此时若实切片上的上同调不是一致双曲的，则它恰属于亚临界、临界、超临界三种情形之一。]

#proof[全纯迭代的圆平均给出次调和估计，由此得到凸性与连续性；反射对称由 Schwarz 反射原理从实切片条件推出；加速的单调性是凸函数右导数的单调性，三歧则由最小值与凸性分类得到。]

有界 Lipschitz 区域为上述问题提供几何框架：其边界的闭 $epsilon$-加厚体积为 $O(epsilon)$，内、外领口的体积同为 $O(epsilon)$，而单位球的内领口体积恰为 $(1 - (1 - epsilon)^d) abs(B(0, 1))$，线性阶不可改进。同一几何下，边界迹算子 $gamma_Omega : W^(1,q)(Omega) -> L^q(partial Omega)$ 连续且紧、值域稠密，其核正是 $W_0^(1,q)(Omega)$。

#theorem[加权 Robin–Steklov 谱与变分对偶][设 $Omega subset.eq bb(R)^m$ 为非空有界 Lipschitz 区域，权 $w$ 在 $overline(Omega)$ 上连续且严格为正。则对每个 $alpha in bb(R)$，加权 Robin 问题具有离散谱：存在 $L^2(Omega; w dif x)$ 的可数正交基由特征函数组成，第一特征值 $lambda_(1, alpha)$ 是 Rayleigh 商的下确界，第二特征值 $lambda_(2, alpha)$ 由 Courant–Fischer 极小极大刻画，并可由与第一特征函数正交的函数达到。记 $sigma_1$ 为第一非零加权 Steklov 特征值；若 $Omega$ 连通，则对任意 $beta in bb(R)$ 有 $lambda_(2, -beta) <= 0 <=> sigma_1 <= beta$，特别地 $lambda_(2, -sigma_1) = 0$ 且 $sigma_1 > 0$。]

#proof[由加权 Sobolev 空间中的紧嵌入与 Riesz 表示得到谱分解；Steklov 商在零边界平均的函数上的下确界，与 Robin 二次型的符号通过变分对偶相互转化。]

== 星代数的谱理论：Pták 半径、包络 C⋆-代数与 Gelfand–Naimark 定理

设 $A$ 为复 $*$‑代数，$phi$ 为其上的正线性泛函。

#definition[正泛函、纯性与可容许性][
内压缩 $phi_x (a) = phi(x^* a x)$ 仍是正泛函。非零正泛函 $phi$ 称为纯的，若每个满足 $psi <= phi$ 的正泛函 $psi$ 都形如 $psi = c phi$，其中 $0 <= c <= 1$。称 $phi$ 是 Hilbert 可容许的，若在由 $phi$ 构造的 GNS 准 Hilbert 空间中，由每个 $a in A$ 诱导的左乘算子都连续。可容许准态是满足 $op("Re") phi(1) <= 1$ 的可容许正泛函，可容许态是满足 $phi(1) = 1$ 的那些。
]

#lemma[极化恒等式与 Cauchy–Schwarz 不等式][
若 $A$ 含幺，则有
$ 4 a = sum_(k=0)^3 (-i)^k (1 + i^k a)^* (1 + i^k a), quad abs(phi(a))^2 <= op("Re") phi(1) dot op("Re") phi(a^* a). $
]
#proof[展开后交叉项由 $i^k$ 的周期性两两抵消；不等式则是 $phi$ 的二次型限制在由 $1$ 与 $a$ 张成的二维子空间上的 Gram 矩阵正定性。]

由此，两个在所有平方上取值相同的复线性映射相等；含幺时稠密轨道上的 GNS 实现彼此酉等价，可容许性在内压缩下封闭。

#definition[C⋆-半范数与包络 C⋆-代数][
$A$ 上的 C⋆-半范数是满足 $p(a b) <= p(a) p(b)$ 与 $p(a^* a) = p(a)^2$ 的复半范数，其零空间是双边理想。称 $A$ 是 C⋆-有界的，若对每个 $a$，所有 C⋆-半范数在 $a$ 处的取值有上界；此时逐点上确界 $norm(a)_(C^*)$ 仍是 C⋆-半范数，其 Hausdorff 完备化记作 $C^*(A)$。
]

对合等距性 $p(a^*) = p(a)$ 由次乘性与 C⋆-恒等式自动推出，C⋆-半范数沿 $*$‑同态拉回、并在逐点有界集上取逐点上确界仍封闭。

#theorem[包络 C⋆-代数的泛性质][
设 $A_p$ 为 C⋆-半范数 $p$ 的完备化。若 $B$ 为 C⋆-代数，$f : A -> B$ 是满足 $norm(f(a)) <= p(a)$ 的 $*$‑同态，则 $f$ 唯一地延拓为 $A_p -> B$ 的 $*$‑同态。特别地，对 C⋆-有界的 $A$，与典范嵌入预复合给出 $*$‑同态 $C^*(A) -> B$ 与 $A -> B$ 之间的双射。
]
#proof[不等式使 $f$ 关于 $p$ 诱导的伪度量一致连续，故唯一地延拓到完备化；乘法与对合的保持由稠密性传递。]

任意 $*$‑同态 $f : A -> B$ 满足 $norm(f(a))^2 <= r(a^* a)$，每个 C⋆-半范数亦满足 $p(a)^2 <= r(a^* a)$。于是每个 Banach $*$‑代数都是 C⋆-有界的，而从对合等距的 Banach $*$‑代数到 C⋆-代数的 $*$‑同态自动压缩并连续。

#definition[Pták 谱辅助函数][
在完备赋范复 $*$‑代数上定义
$ rho_*(a) = sqrt(op("sup") lr(\{ abs(lambda) : lambda in sigma(a^* a) \})). $
]

它在对合下不变，为偶函数且复齐次，$rho_*(1) = 1$；有 $rho_*(a)^2 = r(a^* a) <= norm(a^*) norm(a)$，对合等距时 $rho_*(a) <= norm(a)$；在自伴元上它与谱半径一致，到 C⋆-代数的 $*$‑同态总满足 $norm(f(a)) <= rho_*(a)$。与平方根的解析联系由 Ford 公式给出：$sqrt(1 - t)$ 的系数 $c_n$ 满足 $c_0 = 1$、$c_(n+1) < 0$ 与 $sum_n c_n = 0$，当 $r(x) < 1$ 时 $u(x) = sum_(n >= 0) c_n x^n$ 绝对收敛且 $u(x)^2 = 1 - x$；谱落在正半轴上的自伴元由此得到可逆的自伴平方根。

#definition[Hermite 代数与对称代数][
含幺复 $*$‑代数称为 Hermite 的，若每个自伴元的谱全为实数；称为对称的，若对每个 $a$ 有 $-1 in.not sigma(a^* a)$，等价地 $1 + a^* a$ 可逆。
]

对称蕴含 Hermite，每个 C⋆-代数都对称；在对称代数中 $a^* a$ 的谱由非负实数组成。

#theorem[Raikov–Pták 定理][
设 $A$ 为对合等距的含幺复 Banach $*$‑代数，则以下条件等价：对一切 $a$ 有 $norm(a^* a) = norm(a)^2$；$A$ 对称且 $norm(a)$ 恰为包络 C⋆-半范数；典范映射 $A -> C^*(A)$ 是等距。更一般地，在对称的含幺复 Banach $*$‑代数上包络 C⋆-半范数恒等于 $rho_*$，而 $rho_*$ 满足三角不等式并在自伴元上次可加，故其自身就是 C⋆-半范数。
]
#proof[对称性给出 Pták 基本不等式 $r(a) <= rho_*(a)$，反向估计由 $1 + a^* a$ 的可逆性得到；三角不等式归结为谱非负锥对加法封闭，后者由正谱元的平方根公式推出。]

对含幺 C⋆-有界代数，把所有可容许准态的 GNS 空间作 $ell^2$‑直和，便得到泛 GNS 表示。

#theorem[Dixmier–Raikov 公式与 Gelfand–Naimark 定理][
设 $pi_"univ"$ 为上述泛表示，则包络 C⋆-半范数满足 $norm(a)_(C^*) = norm(pi_"univ"(a))$，且存在可容许准态 $psi$ 使 $sqrt(op("Re") psi(a^* a)) = norm(a)_(C^*)$。Gelfand–Raikov $*$‑根 $frak(r)_*(A) = inter.big_(phi in Q_"adm") N_phi$ 恰为包络 C⋆-半范数的零空间，等价地 $a in frak(r)_*(A)$ 当且仅当 $pi_"univ"(a) = 0$；$A$ 为 $*$‑半单当且仅当典范映射 $A -> C^*(A)$ 单射。特别地，含幺 C⋆-代数的泛 GNS 表示是等距的。
]
#proof[表示范数是各坐标范数的上确界；反向不等式与极值准态的存在性由包络半范数的定义及分离论证给出，根的刻画则由这两个等式直接推出。]

#example[$ell^1(bb(Z)/2bb(Z))$][
赋卷积乘法后它 $*$‑半单，Fourier 变换 $a |-> (a_0 + a_1, a_0 - a_1)$ 给出它与 $bb(C) times bb(C)$ 的 $*$‑同构，包络半范数为 $op("max")(abs(a_0 + a_1), abs(a_0 - a_1))$。在 $x = (1, i)$ 处它等于 $sqrt(2) < 2 = norm(x)$。
]

#theorem[Hulanicki 引理][
设 $phi : A -> B$ 为含幺复 $*$‑代数之间的含幺 $*$‑同态，$B$ 对称，不假定 $phi$ 单射或连续。若对每个自伴元 $h in A$ 有 $r(h) <= r(phi(h))$，则 $phi$ 逆闭、保持每个元的全谱，并且 $A$ 自身对称；反之，逆闭等价于保谱。
]
#proof[先在自伴元上把谱半径控制提升为保谱，再借助 $a^* a$ 与对称性传递到一般元；$A$ 的对称性由逆闭性继承。]

$2 times 2$ 对角矩阵构成的含幺 $*$‑子代数是正例：它在 $M_2(bb(C))$ 中逆闭、保谱并继承对称性。反例说明 $B$ 的对称性不可省：$bb(C) times bb(C)$ 配上交换坐标的对合是等距对合的交换 Banach $*$‑代数，却既非 Hermite 也非对称。

闭无界 $*$‑导子的定义域赋图范数后仍是含幺 $*$‑代数；在对称的含幺复 Banach $*$‑代数中，由 Hulanicki 引理，该定义域逆闭并继承对称性，多个两两交换的闭导子的多指标迭代域同样如此。

这些结果在对合不假定连续时仍成立：Hermite 的含幺复 Banach $*$‑代数无条件对称，Pták 函数依旧给出 C⋆-半范数，谱非负元具有典范正平方根，交换集的双换位子代数逆闭。

== 傅里叶乘子、Oseen 符号与外域上的散度提升

设 $d >= 1$，$F$ 为复 Hilbert 空间。记 $bb(R)^d_*$ 为各坐标均非零的频率集，它是 $bb(R)^d$ 中的开集。取一维二进区间分解 $bb(R) = union.big_(k in bb(Z)) I_k$，对多重指标 $alpha$ 令 $R_alpha = product_(j=0)^(d-1) I_(alpha_j)$，则这些二进盒两两不交且覆盖 $bb(R)^d_*$。符号 $m : bb(R)^d -> bb(C)$ 的乘子先在 Schwartz 函数上定义为 $T_m phi = cal(F)^(-1)[m dot cal(F) phi]$。乘子与值空间上的连续线性映射以及坐标的正交变换可交换，故 $F$ 值结论可由标量情形推出。

#definition[乘子与 Marcinkiewicz 符号类][
称 $m$ 是 $(L^q, L^s)$ 乘子，若存在 $C >= 0$，使对每个 Schwartz 函数 $phi$ 有 $norm(T_m phi)_(L^s(bb(R)^d; F)) <= C norm(phi)_(L^q(bb(R)^d; F))$。称 $m$ 满足常数 $B$ 的 Marcinkiewicz 条件，若它在每个二进盒上有界，且对二进制多重指标 $alpha in \{0, 1\}^d$ 的混合导数带上权 $xi^alpha$ 后仍被 $B$ 控制；把权换成分数阶的 $abs(xi)^beta$（$0 <= beta < 1$）即得 Lizorkin 条件。
]

常数符号总满足 $beta = 0$ 的 Marcinkiewicz 条件，单位符号是 $(L^q, L^q)$ 乘子；乘子类对算子范数界单调，并对标量乘法与加法封闭。但尺度不变性是本质的：当 $q != s$ 时，单位符号不是任何 $(L^q, L^s)$ 乘子；而在 $beta > 0$ 时任何非零常数符号都不满足 Lizorkin 条件，无界的线性符号 $xi_0$ 也不满足 $beta = 0$ 的条件。

#theorem[Marcinkiewicz 乘子定理][
设 $d >= 1$ 且 $1 < q < infinity$。存在只依赖于 $d, q$ 的常数 $C > 0$，使每个满足常数 $B$ 的 Marcinkiewicz 条件的符号 $m$ 都是 $L^q(bb(R)^d; bb(C))$ 上的乘子，且 $norm(T_m) <= C B$。
]
#proof[把 $m$ 按二进盒分解为半直线投影乘子之差，利用一维投影在 $L^q$ 上的有界性以及 $d$ 维正向、反向 Littlewood–Paley 平方函数不等式，再用 Minkowski 不等式与坐标符号翻转把各盒上的估计合并。]

#theorem[Lizorkin 各向异性乘子定理][
设 $d >= 1$，$1 < q <= s < infinity$ 且 $1/q - 1/s < 1$。若 $m$ 满足某个分数阶 $0 <= beta < 1$ 的 Lizorkin 条件，则 $m$ 是 $(L^q(bb(R)^d), L^s(bb(R)^d))$ 乘子。
]
#proof[把权 $abs(xi)^beta$ 通过重标度吸收到符号中，化为 $beta = 0$ 的 Marcinkiewicz 情形，再应用上一定理。]

在 $bb(R) times bb(R)^3$ 上考虑时空弥散符号 $N(eta, xi) = norm(xi)^2 + i (s + omega eta - lambda xi_0)$。由 $abs(N)^2 = norm(xi)^4 + (s + omega eta - lambda xi_0)^2$ 可知，$xi != 0$ 时 $N$ 不为零。梯度型乘子 $m_(lambda, j)^"grad"(xi) = i xi_j / (norm(xi)^2 + i lambda xi_0)$ 的各向异性权由加权 AM–GM 不等式 $a^(n/(n+1)) b^(1/(n+1)) <= a + b$ 控制，从而 $product_(i=0)^(n-1) abs(xi_i)^(1/(n+1)) abs(m_(lambda, j)^"grad"(xi)) <= sqrt(2) lambda^(-1/(n+1))$；相应的各向异性指数为 $s_1(n, q) = ((n + 1) q)/(n + 1 - q)$ 与 $s_2(q) = (2 q)/(2 - q)$。

#proposition[时空 Oseen 乘子的逐点界与共振放大][
设 $lambda > 0$，$s != 0$，且 $abs(s + omega eta) >= abs(s)/2$。则乘子 $m_0 = i s / N$、$m_1 = i omega eta / N$、$m_2 = - i lambda xi_0 / N$ 满足 $abs(m_0) + abs(m_1) + abs(m_2) <= C (1 + lambda^2 / abs(s))$，而二阶空间乘子 $m_(j l) = - xi_j xi_l / N$ 无条件满足 $abs(m_(j l)) <= 1$。另一方面，对 $lambda, omega > 0$ 不存在 $theta > 0$ 使 $lambda^2 <= theta op("dist")(s, omega bb(Z) without \{s\})$ 对一切 $s in bb(R)$ 成立，因而放大因子 $cal(A)(lambda, omega, s) = (1 + lambda^2 / op("dist")(s, omega bb(Z) without \{s\}))^3$ 在格点附近无界。
]
#proof[前一部分由 $abs(N)$ 的显式表达式以及 $abs(s + omega eta - lambda xi_0)$ 与 $norm(xi)^2$ 的比较得到；共振部分取 $s$ 趋于格点 $omega k$ 的序列即可。]

设 $Omega subset bb(R)^n$ 为开集，其补集紧且非空，则称 $Omega$ 为外域；连通且具有一致 $C^(k, gamma)$ 边界者称为外域 $C^(k, gamma)$ 域。当 $k >= 2$ 时这类域自动是 $C^(1,1)$ 的，球的外补集是其典型例子。截断域 $Omega_R = Omega inter B(0, R)$ 测度有限，而 $Omega$ 本身测度无限；球壳既有有限测度又有正测度。在一致 $C^(1,1)$ 外域的每个边界点处，存在在原点正交且保测的 $C^1$ 展平映射，把局部边界送到半空间，并保持弱梯度与弱 Neumann 恒等式。此外，外域上几乎处处等于某个常向量的 $L^r$ 向量场必为零。

#theorem[环域上的 Bogovskii 散度提升定理][
设 $0 < R_1 < R_2$，$A = lr(\{ x in bb(R)^3 | R_1 < norm(x) < R_2 \})$，$1 < q < infinity$。存在线性连续算子 $cal(B) : L^q_0(A) -> W_0^(1, q)(A; bb(C)^3)$，使 $op("div") cal(B) h = h$ 在分布意义下成立；若 $h in W_0^(1, q)(A)$，则 $cal(B) h in W^(2, q)(A)$；其形式伴随 $cal(B)^*$ 满足 $W^(1, q')$ 估计，其中 $q'$ 是 $q$ 的共轭指数。
]
#proof[用星形锥覆盖球壳并在单位球面上取广度优先生成树，构造单位分解与树流分解，把零均值数据分成支集在星形域上的小片；对每片应用两项非奇异 Bogovskii 积分算子，其核分为 $-2$ 次的 Calderón–Zygmund 部分与弱奇异余项，振荡核的一致 $L^infinity$ 符号界与 Hörmander 估计给出导数的 $L^q$ 界，最后由稠密性延拓并取形式转置。]

#theorem[外域 Stokes–Liouville 定理][
设 $E$ 是维数大于 $1$ 的有限维实内积空间，$Omega subset E$ 为外域。若 $(u, p)$ 是 $Omega$ 上齐次 Stokes 方程 $op("div") u = 0$、$-nu Delta u + nabla p = 0$ 的光滑解，并满足环域通量恒等式所要求的可积性条件，则 $u$ 恒等于零。
]
#proof[将方程与 $u$ 作配对，利用 $op("div")(nabla phi) = Delta phi$、梯度与 Laplace 算子的交换以及伴随导数恒等式 $(D u)^* u = frac(1, 2) nabla(norm(u)^2)$，把应力能量通量的散度化为耗散项，再在球壳上积分并令半径趋于无穷。]

== 外域径向 Hardy 不等式、Stokeslet 与平移球

设 $0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$。外域的径向 Hardy 不等式在维数上呈现二分：高维时是带代数权的最佳常数不等式，平面时则退化为对数权不等式。

#theorem[径向外域 Hardy 不等式][
设 $d >= 3$，$0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$ 满足 $w(R_1) = 0$。则
$ integral_(R_1)^(R_2) w(r)^2 r^(d-3) dif r <= 4 / (d - 2)^2 integral_(R_1)^(R_2) w'(r)^2 r^(d-1) dif r , $
且常数 $4 / (d - 2)^2$ 最佳。端点条件换成 $w(R_1) = w(R_2) = 0$ 的双侧消失形式以及整体 $C^1$ 假设下的相应变体同样成立。
]
#proof[对 $w(r) r^(-(d-2)/2)$ 求导并在区间上作 Cauchy–Schwarz 估计，端点条件使边界项消失；最佳性由在 $R_1$ 附近逼近幂函数 $r^(-(d-2)/2)$ 的截断序列给出。]

平面情形的临界权由对数给出。设 $0 < R_0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$ 满足 $w(R_2) = 0$，则权为 $r^(-2) log(r / R_0)^(-2)$ 的对数 Hardy 不等式成立，双侧消失的变体亦然。关键的对象是径向对数调和容量剖面
$ eta_(R_1, R_2)(r) = log(r / R_1) / log(R_2 / R_1) , $
它在 $r = R_1$ 与 $r = R_2$ 处分别取值 $0$ 与 $1$，其径向 Dirichlet 积分可以精确求出：
$ integral_(R_1)^(R_2) eta'_(R_1, R_2)(r)^2 r dif r = 1 / log(R_2 / R_1) . $
因此固定 $R_1$ 时该积分随 $R_2 -> infinity$ 而趋于 $0$。这正是二维外域的二分：带对数权的 Hardy 不等式成立，而不加权的 $r^(-1)$ 型不等式不存在与 $R_2$ 无关的一致常数。

转向定常粘性流。设 $E$ 为有限维实内积空间，$nu > 0$ 为粘性系数。Stokes 动量残差为 $- nu Delta u(x) + nabla p(x)$，带常漂移 $U$ 的 Oseen 残差为 $- nu Delta u(x) + D u(x)(U) + nabla p(x)$。称 $(u, p)$ 是区域 $Omega$ 上外力 $f$ 的经典解，若 $u in C^2(Omega)$、$p$ 在 $Omega$ 上可微、$op("div") u = 0$，且残差等于 $f$；$f = 0$ 时称为齐次解。残差的代数演算（零漂移时 Oseen 化为 Stokes、解的叠加、压力规范的无关性）直接由定义得到，调和势流 $u = nabla phi$ 配以适当压力给出齐次解。对紧支集的 $C^2$ 无散场 $u$ 与 $C^1$ 压力 $p$，漂移对流项与压力梯度项在 $L^2$ 中都与 $u$ 正交：
$ integral_E lr(chevron.l D u(x)(U), u(x) chevron.r) dif mu(x) = 0 , quad integral_E lr(chevron.l nabla p(x), u(x) chevron.r) dif mu(x) = 0 . $
把方程与 $u$ 作内积即得 Oseen 与 Stokes 的精确能量耗散恒等式：耗散积分 $nu integral_E norm(D u(x))^2 dif mu(x)$ 等于外力功率 $integral_E lr(chevron.l f(x), u(x) chevron.r) dif mu(x)$。作为推论，全空间上紧支集的经典齐次 Oseen 解与 Stokes 解恒为零。

#definition[Stokeslet 基本解][
设 $sigma_d$ 为 $bb(R)^d$ 中单位球面的面积，$nu > 0$，$F in bb(R)^d$。当 $d >= 3$ 时，
$ cal(U)^("St")_(d, nu)(F)(x) = 1 / (2 (d - 2) sigma_d nu) ( norm(x)^(2 - d) F + (d - 2) norm(x)^(-d) lr(chevron.l x, F chevron.r) x ) ; $
当 $d = 2$ 时，
$ cal(U)^("St")_(2, nu)(F)(x) = 1 / (4 pi nu) ( - log norm(x) F + norm(x)^(-2) lr(chevron.l x, F chevron.r) x ) . $
两者均配以偶极压力场
$ cal(P)^("St")_d(F)(x) = lr(chevron.l x, F chevron.r) / (sigma_d norm(x)^d) , quad x != 0 . $
]

#theorem[Stokeslet 的方程与远场行为][
设 $nu > 0$。对 $d >= 3$ 与任意 $F in bb(R)^d$，$(cal(U)^("St")_(d, nu)(F), cal(P)^("St")_d(F))$ 是 $bb(R)^d without \{0\}$ 上的经典齐次 Stokes 解，速度场在原点之外光滑、无散，并满足双侧最佳范数估计与 $norm(cal(U)^("St")_(d, nu)(F)(x)) -> 0$（$norm(x) -> infinity$）。在 $d = 2$ 时同样得到齐次 Stokes 解，但对数伸缩给出
$ cal(U)^("St")_(2, nu)(F)(lambda x) = cal(U)^("St")_(2, nu)(F)(x) - (log lambda) / (4 pi nu) F , $
故当 $F != 0$ 时 $norm(cal(U)^("St")_(2, nu)(F)(x)) -> infinity$（$norm(x) -> infinity$）。
]
#proof[无散性与方程由直接的微分计算验证；$d >= 3$ 时的衰减与范数估计由 $norm(x)^(2-d)$ 的齐次性得到，平面情形的发散则由对数伸缩公式令 $lambda -> infinity$ 得到。]

最后考虑三维球的外域绕流。牛顿应力算子为 $cal(T)_nu(u, p)(x) = - p(x) upright("id")_E + nu (D u(x) + D u(x)^*)$，它关于内积是对称的。

#theorem[Stokes 平移球][
设 $a > 0$，$nu > 0$，$U in bb(R)^3$。Stokes 的平移球流为
$ u^("sph")_(a, U)(x) = (1 - (3 a) / (4 norm(x)) - a^3 / (4 norm(x)^3)) U - (3 a) / (4 norm(x)^3) (1 - a^2 / norm(x)^2) lr(chevron.l x, U chevron.r) x , $
$ p^("sph")_(a, nu, U)(x) = - (3 nu a) / (2 norm(x)^3) lr(chevron.l x, U chevron.r) . $
则 $(u^("sph")_(a, U), p^("sph")_(a, nu, U))$ 是 $bb(R)^3 without \{0\}$ 上的经典齐次 Stokes 解，在球面 $norm(x) = a$ 上速度恒为零（无滑移），且 $u^("sph")_(a, U)(x) -> U$、$p^("sph")_(a, nu, U)(x) -> 0$（$norm(x) -> infinity$）。速度可分解为点力 $6 pi nu a U$ 的三维 Stokeslet 与一个无旋偶极场之叠加，压力恰为该点力的 Stokeslet 偶极压力的相反数。在球面上应力给出常值面力 $(3 nu) / (2 a) U$，对其积分即得总阻力 $6 pi nu a U$。
]
#proof[分解式把解化为 Stokeslet 与无旋偶极场，后者由调和势流给出齐次解；无滑移与远场条件由代数计算验证，面力的常值性由把应力作用在外法向 $a^(-1) x$ 上得到，阻力公式再由球面积分得出。]

#theorem[外域 Stokes Liouville 定理与平移球的唯一性][
设 $a > 0$，$nu > 0$。若 $(w, q)$ 是 $\{ x in bb(R)^3 | norm(x) > a \}$ 上的经典齐次 Stokes 解，延拓为闭外域上的 $C^1$ 场，在球面上取零且在无穷远处趋于零，则 $w$ 恒为零。因此在满足无滑移边界条件与远场条件 $u -> U$ 的外域经典齐次 Stokes 流中，Stokes 平移球速度场是唯一的。
]
#proof[三维的球面通量—环域散度恒等式把环域上的能量积分化为两个球面上的边界项，边界与远场条件使它们消失，于是 $w$ 的 Dirichlet 积分为零，从而 $w$ 为常数并由远场条件为零；唯一性由与平移球解作差得到。]

== 施图姆–刘维尔方程与强极大算子

设 $q$ 是 $(0, L)$ 上的实值平方可积函数，$rho in bb(C)$ 是谱参数，方程为 $-y'' + q(x) y = rho^2 y$。

#definition[基本解][称 $y$ 是 $[0, L]$ 上的解，若存在 $[0, L]$ 上连续的 $y'$，使 $y(x) = y(0) + integral_0^x y'(t) dif t$ 与 $y'(x) = y'(0) + integral_0^x (q(t) - rho^2) y(t) dif t$ 成立。初值 $(1, 0)$ 与 $(0, 1)$ 确定左端点的两个基本解 $phi$ 与 $S$；右端点基本解 $T$ 由 $T(rho, L) = 0$、$T'(rho, L) = 1$ 归一化。]

#theorem[基本解与谱刻画][任意初值的初值问题有唯一解，任意两个解的 Wronskian 为常数，特别地 $phi S' - phi' S = 1$。基本解关于 $rho$ 整函数依赖且偶对称，$rho^2$ 为实数时取实值；非平凡解在 $[0, L]$ 上只有有限个零点。又 $rho^2$ 是两端 Dirichlet 问题的特征值当且仅当 $S(rho, L) = 0$，是左端 Neumann、右端 Dirichlet 问题的特征值当且仅当 $phi(rho, L) = 0$；两类谱不相交，且谱点处端点导数不为零。]

解由 Duhamel 型 Volterra 积分方程的逐次逼近得到，Wronskian 的常数性给出唯一性，参数依赖的解析性、偶对称与实值性则由积分方程逐项验证。

在有界开区间 $(a, b)$ 上取实值 $q in L^2(a, b)$ 与分离边界条件 $u(a) cos alpha + u'(a) sin alpha = 0$、$u(b) cos beta + u'(b) sin beta = 0$，记 $V_(alpha, beta)$ 为 $W^(1,2)(a, b)$ 中满足相应端点条件的子空间。一维 Agmon 不等式说明 $V_(alpha, beta)$ 到 $L^2(a, b)$ 的嵌入连续且紧，弱解与经典解的对应则由椭圆正则性给出。对非平凡解，积分 Prüfer 相位 $theta(t) = theta_0 + integral_a^t (cos^2 theta(s) + (lambda - q(s)) sin^2 theta(s)) dif s$ 给出极坐标表示，并在每个零点处以单位速度向上穿过；相位比较表明 $lambda_1 - q_1 <= lambda_2 - q_2$ 蕴含 $theta_1 <= theta_2$，严格不等式在某个子区间上成立时右端点也严格成立。

#theorem[谱理论][双线性形式 $B_q(u, v) = integral_a^b (u' v' + q u v) dif x$ 在 $V_(alpha, beta)$ 上对称连续，且存在只依赖于区间、边界参数与 $norm(q)$ 的 $c_0 > 0$，使 $B_q + c_0 lr(chevron.l dot.c, dot.c chevron.r)_(L^2)$ 强制。于是存在特征值 $lambda_0 <= lambda_1 <= dots.c$ 且 $lambda_n -> infinity$，相应特征函数构成 $L^2(a, b)$ 的正交规范基；特征值由 Courant–Fischer 极小极大原理刻画并连续依赖于势。它们严格递增且单重，第 $n$ 个特征函数在 $(a, b)$ 内恰有 $n$ 个零点，并且每个 $lambda_n$ 作为 $L^2(a, b)$ 上的泛函连续可微，在 $q$ 处的导数为 $h mapsto integral_a^b tilde(phi)_n(q)(x)^2 h(x) dif x$。]

#proof[强制性由 Agmon 不等式与边界项的估计得到，紧嵌入给出离散谱，稠密性给出基的完备性。把弱特征函数提升为绝对连续意义下的解后用 Prüfer 相位计数，相位每增加一个 $pi$ 对应一个内部零点，单重性由同一左端边值下解空间的一维性得到；可微性则由极小极大原理与一致 $W^(2,2)$ 估计推出。]

半直线情形取 $p in C^1$、$p > 0$ 与连续的 $q$，方程为 $-(p u')' - q u = z u$。同一谱参数的两个解的加权 Wronskian $p (u' v - u v')$ 为常数，Green 恒等式把 $(z - overline(w)) integral_0^x u overline(v) dif y$ 表示为两端 Wronskian 之差。振荡型尾 Volterra 方程在核有界时由 Neumann 级数给出唯一有界连续解，且 $psi - g -> 0$；取 Liouville–Green 核即得半直线上的渐近解。

基本解的级数表示来自 Povzner–Levitan 变换核。Goursat 核是相应积分方程的唯一连续解，由此得到 $K(x, t) = H((x + t) / 2, (x - t) / 2)$，它在三角域上连续，对角线上等于 $frac(1, 2) integral_0^x q(u) dif u$。球贝塞尔函数则由 Bauer–Gegenbauer 积分与 Legendre 多项式联系起来。

#theorem[球贝塞尔级数][基本解有精确展开 $phi(rho, x) = cos(rho x) + sum_(n=0)^infinity (-1)^n g_n(x) j_(2n)(rho x)$，系数 $g_n$ 由变换核的 Legendre 矩给出；$S$、$T$ 及其空间导数有相应的展开式。部分和关于 $rho$ 整函数，在每个水平带上一致收敛，余项估计在实轴上与 $rho$ 的大小无关，截断后的特征函数零点按重数一一对应。]

证明是在变换积分表示中代入球贝塞尔函数的展开，并用 Legendre–Parseval 恒等式确定系数；余项估计来自带形区域上的核估计，零点对应关系则由高虚部无零点带与 Rouché 定理得到。

$bb(R)^d$ 中的坐标轴平行矩形指各坐标为非退化有界区间的笛卡尔积。连续强极大算子 $M_(cal(R)) f(x) = sup_(R in cal(R), thin x in R) frac(1, abs(R)) integral_R norm(f(y)) dif y$ 对所有含 $x$ 的矩形取上确界；改取中心盒得到中心强极大算子，取 $m$ 个函数各平均之积的上确界得到多线性强极大算子。一维二进格的区间两两嵌套或不相交，每个闭区间被三个平移格之一的二进区间控制，故 $M_(cal(R)) f$ 被 $6^d$ 乘以三个乘积二进强极大算子之和逐点控制，中心版本与之相差因子 $2^d$。

#theorem[端点估计][设 $d >= 1$。强极大算子满足弱 $L(log^+ L)^(d-1)$ 型估计：水平集 $lr(\{ x | M_(cal(R)) f(x) > t \})$ 的测度由 $t^(-1)$ 乘以 $norm(f)$ 的 Zygmund 型积分控制，常数只依赖于 $d$。特别地，$L(log^+ L)^(d-1)(bb(R)^d)$ 中函数的强极大函数几乎处处有限。]

#proof[强极大算子逐点被按坐标迭代的一维非中心极大算子控制；一维情形由区间覆盖的弱 $(1, 1)$ 估计得到，层蛋糕表示把 $L(log^+ L)^m$ 的积分沿坐标提升为 $L(log^+ L)^(m+1)$，迭代 $d$ 次即得。]

强 Muckenhoupt 类由矩形上的 $A_p$ 特征量有限定义。乘积二进强权在几乎处处的坐标切片上继承一维或二维二进特征量，并满足双参数反向 Hölder 不等式与定量的左开性；Fubini 切片提升把切片上的强型、弱型估计搬到全空间，三格转移再把二进估计转回连续算子。定量 Marcinkiewicz 插值则在任意测度空间上把弱 $(r, r)$ 界与 $L^infinity$ 界结合成强 $L^p$ 界，常数带有在实直线上精确的 $(p - r)^(-1)$ 因子。

== 次可加函数、平移和与次正规算子

设 $E$ 为实半赋范空间。映射 $theta : E -> bb(R)$ 称为次可加的，若 $theta(x+y) <= theta(x) + theta(y)$ 对一切 $x, y in E$ 成立。次可加性对零映射、逐点加法、非负数乘、逐点取最大值以及与保加法映射的复合封闭。既次可加又正齐次（即 $g(c x) = c g(x)$，$c >= 0$）的泛函称为次线性泛函，它对逐点加法与非负数乘仍封闭。设 $U$ 为 $E$ 的子群，$phi$ 在 $U$ 上次可加，$g$ 在 $E$ 上次可加且 $phi <= g$ 于 $U$，则填充
$ phi_"fill"(r) = op("inf")_(u in U) (phi(u) + g(r - u)) $
在 $E$ 上次可加；若再设 $g(0) <= 0$，则它在 $U$ 上与 $phi$ 重合。

#lemma[次可加函数的 Lipschitz 正则性][
若 $theta$ 次可加，且存在 $C >= 0$、$delta > 0$，使 $abs(theta(h)) <= C norm(h)$ 对所有满足 $norm(h) < delta$ 的 $h$ 成立，则对一切 $x, y in E$ 有 $abs(theta(x) - theta(y)) <= C norm(x - y)$，即 $theta$ 是 $C$-Lipschitz 的。
]
#proof[把 $x$ 写成 $y + (x - y)$，先后对 $theta$ 与 $-theta$ 使用次可加性。]

若加法幺半群上的次可加函数取值有下界，则它处处非负；特别地，连续的次可加周期函数必非负。

序列 $a : bb(N) -> bb(R)$ 称为正指标次可加的，若 $a(m+n) <= a(m) + a(n)$ 对 $m, n >= 1$ 成立；把 $a(0)$ 置零所得的延拓在 $bb(N)$ 上次可加，当且仅当 $a$ 正指标次可加。

#theorem[Fekete 型收敛定理][
设 $a$ 正指标次可加，且 $c n <= a(n) <= C n$ 对 $n >= 1$ 成立，则 $a(n)/n$ 收敛于 $op("inf")_(n >= 1) a(n)/n$。若次可加性只在锥 $n/2 <= m <= 2n$（$n, m >= 1$）上成立，且 $lr(\{ a(n)/n | n >= 1 \})$ 有下界，则同一收敛结论仍然成立。
]
#proof[固定 $k$，反复剥去二进块 $floor(N/(2k)) k$，得 $N = Q k + r$（$1 <= r < 4k$）与 $a(N) <= Q a(k) + a(r)$；除以 $N$ 后先令 $N -> infinity$，再令 $k -> infinity$。]

这一原理有多种变体。若 $f$ 在 $(0, infinity)$ 上次可加且在每个 $[s, 2s]$ 上有上界，则 $f(t)/t$ 收敛于 $op("inf")_(t > 0) f(t)/t$，线性下界 $c t <= f(t)$ 已足以保证实值收敛。多维情形中，用 $floor(n/m)^d$ 个收缩立方体填充 $[-n, n]^d$ 的体积亏损是 $O(n^(d-1))$，故满足相应超可加性且有双侧体积界 $a (2n)^d <= u(n) <= b (2n)^d$ 的序列使 $u(n)/(2n)^d$ 收敛；对沿两个方向分别超可加的 $u(m, n)$，则 $u(m, n)/(m n)$ 沿 $m, n -> infinity$ 收敛，固定宽度的行极限再收敛于矩形上确界。

#proposition[几乎半乘性函数][
设 $g$ 在 $(0, infinity)$ 上为正，且存在 $c > 0$ 使 $c g(t_1 t_2) <= g(t_1) g(t_2)$ 对一切 $t_1, t_2 > 0$ 成立。则对每个 $a > 0$ 存在 $c_1, c_2 > 0$ 使 $c_1 g(t) <= g(a t) <= c_2 g(t)$；若 $g$ 在 $[a, b]$（$0 < a <= b$）上有上界 $M$，则存在 $c_0 > 0$ 使 $c_0 g(tau) <= g(t)$ 对所有满足 $tau/t in [a, b]$ 的 $tau, t$ 成立。
]
#proof[取 $t_1 = a$ 得一侧，再对 $1/a$ 重复得另一侧；后一结论由 $c g(tau) <= g(tau/t) g(t) <= M g(t)$ 得到。]

半乘性恰对应 $s mapsto op("log") g(e^s)$ 的次可加性，逐点乘积以及与单调外函数的复合都保持几乎半乘性。若 $phi^(-1)$ 在 $(0, infinity)$ 上是严格递增的双射且几乎半乘性，则共轭尺度变换 $eta(t) = t / phi^(-1)(1/t)$ 是 $(0, infinity)$ 上的连续双射，其反函数仍几乎半乘性。

#definition[核函数与平移和][
核函数是 $K : [-1, 1] -> bb(R) union \{ -infinity, +infinity \}$，它在 $(-1, 0)$ 与 $(0, 1)$ 上取有限值且为凹函数，在 $-1, 0, 1$ 处取单侧极限；$K(0) = -infinity$ 时称为奇异核。外 $n$-场指在 $[0, 1]$ 上有上界且在超过 $n$ 个点取有限值的函数。给定外场 $J$ 与节点 $0 = x_0 <= x_1 <= dots <= x_n <= x_(n+1) = 1$，令
$ F(x, t) = J(t) + sum_(j=1)^n K_j(t - x_j), quad m_k(x) = op("sup")_(t in [x_k, x_(k+1)]) F(x, t). $
]

记 $Y$ 为使所有 $m_k(x) > -infinity$ 的节点集，并定义差分映射 $Phi(x)_k = m_(k+1)(x) - m_k(x)$。若各核奇异且 $J$ 有上界，则 $Y$ 是 $bb(R)^n$ 中的非空开集，且 $Phi$ 在 $Y$ 上连续。

#theorem[差分映射的同胚与唯一等振][
设各 $K_j$ 为奇异、严格凹的核函数，满足周期化单调性 $K_j^prime(t) - K_j^prime(t - 1) >= 0$（几乎处处），$J$ 为外 $n$-场。则 $Phi : Y -> bb(R)^n$ 是局部双 Lipschitz 的同胚。特别地，存在唯一的 $x in Y$ 使 $m_0(x) = m_1(x) = dots = m_n(x)$。
]
#proof[在 $Y$ 的紧子集上，各核在远离 $lr(\{ -1, 0, 1 \})$ 处有统一的 Lipschitz 常数与下界；截断外场并用有限网与分段活动分支估计可得 $Phi$ 的 Lipschitz 估计，周期化单调性给出的 M-矩阵型 $ell^1$ 下界则给出局部反 Lipschitz 估计。由 Brouwer 不动点定理知像为开集，闭单纯形上的正常性给出像为闭集，故 $Phi$ 为同胚。]

环面上相应地成立极小极大与极大极小定理：对正权、奇异严格凹的 $1$-周期核与 $1$-周期外场，存在开环面单纯形中的点使各弧最大值相等；对一般奇异凹核，极小极大点仍然存在。

设 $H$ 为复 Hilbert 空间，$S$ 为其上的有界线性算子。若存在 Hilbert 空间 $K$、等距嵌入 $iota : H arrow.r.hook K$ 与正规算子 $N$ 使 $N iota = iota S$，则称 $(iota, N)$ 为 $S$ 的正规扩张；存在正规扩张的算子称为次正规的。扩张称为极小的，若 $K$ 中没有包含 $iota(H)$ 的真闭约化子空间。次正规算子都满足 $norm(S h) <= norm(S^dagger h)$，其各次幂仍次正规，而正规算子是其自身的极小正规扩张。

#theorem[极小正规扩张与谱的填洞][
每个次正规算子都有极小正规扩张，且任意两个极小正规扩张由酉等价的线性等距同构 $U$ 相互对应，满足 $U iota_1 = iota_2$ 与 $U N_1 = N_2 U$。若 $(iota, N)$ 为极小正规扩张，则 $partial sigma(S) subset sigma(N) subset sigma(S)$，且 $sigma(S)$ 由 $sigma(N)$ 添上 $sigma(N)^c$ 中那些完全落入 $sigma(S)$ 的连通分支得到。特别地，若 $sigma(N)$ 在乘以任意模 $1$ 的复数下不变，则 $sigma(S)$ 亦然。
]
#proof[极小扩张由 $lr((N^dagger)^j N^k iota h)$ 的闭线性张成给出，混合字的内积只依赖于 $S$，故由它定义的等距映射延拓为酉等价。谱的包含关系来自 $S$ 是 $N$ 的压缩，连通分支上的二择一性质给出填洞。]

== 对称 Fock 空间与玻色算子

设 $H$ 为复希尔伯特空间。记 $H^(times.o n)$ 为 $n$ 重完备张量幂，并约定 $H^(times.o 0) = bb(C)$。由纯张量幂 $f^(times.o n)$ 生成的闭线性子空间称为对称 $n$ 粒子空间，记作 $H^("sym" n)$。这些纯对称幂在其中稠密，因而从 $H^("sym" n)$ 出发的连续线性映射以及其中的向量都由它们在纯对称幂上的取值唯一确定。

#definition[对称 Fock 空间][对称 Fock 空间是希尔伯特直和 $ cal(F)_s (H) = plus.o.big_(n=0)^infinity H^("sym" n) $，其元素记为 $Psi = (psi_n)_(n in bb(N))$。有限粒子向量构成的子空间在 $cal(F)_s (H)$ 中稠密。]

在 $H^("sym" (n+1))$ 上把第一个张量因子与 $f$ 作内积的收缩保持对称子空间，限制后得到有界湮灭算子 $a_n (f) : H^("sym" (n+1)) -> H^("sym" n)$，其伴随为产生算子 $a_n^* (f)$。真空 $Omega$ 是第 $0$ 截面上的单位向量。指数向量与归一化相干态分别为
$ epsilon.alt(f) = plus.o.big_(n=0)^infinity f^(times.o n) / sqrt(n!) , quad C(f) = op("exp")(- norm(f)^2 / 2) epsilon.alt(f) . $
它们满足再生核公式 $ lr(chevron.l epsilon.alt(f), epsilon.alt(g) chevron.r) = op("exp") lr(chevron.l f, g chevron.r) $；映射 $f mapsto epsilon.alt(f)$ 连续，且指数向量的线性包在 $cal(F)_s (H)$ 中稠密。

#theorem[截面上的正则对易关系][对任意 $f, g in H$ 有 $a_0 (f) a_0^* (g) = lr(chevron.l f, g chevron.r) "id"$；对任意 $n$，
$ a_(n+1) (f) a_(n+1)^* (g) - a_n^* (g) a_n (f) = lr(chevron.l f, g chevron.r) "id" . $
不同截面上的湮灭算子两两交换，产生算子亦然。]
#proof[在纯对称幂上直接计算，再用稠密性把恒等式延拓到整个截面。]

粒子数算子 $N$ 在第 $n$ 截面上乘以 $n$，其定义域 $cal(D)(N)$ 是使所得向量仍平方可和的 $Psi$ 全体。$N$ 非负自伴，$N^(1/2)$ 与 $(N+1)^(1/2)$ 是相应的截面乘子算子，且
$ norm((N+1)^(1/2) Psi)^2 = norm(N^(1/2) Psi)^2 + norm(Psi)^2 . $
每个指数向量属于所有 $(N+1)^p$（$p in bb(R)$）的定义域。

#theorem[相干向量构成核][指数向量的有限线性组合构成 $N^(1/2)$ 的核：对任意 $Psi in cal(D)(N^(1/2))$ 与 $epsilon.alt > 0$，存在这样的有限线性组合 $Phi$ 使 $norm(Psi - Phi) + norm(N^(1/2)(Psi - Phi)) < epsilon.alt$。]
#proof[先用有限粒子向量逼近，再以单位根作离散 Fourier 平均把各截面上的纯对称幂换成指数向量的线性组合；两种图范数由上述勾股恒等式互相控制。]

对有界算子 $T$ 有函子式二次量子化 $Gamma(T)$，当 $norm(T) <= 1$ 时它是压缩，当 $T$ 酉时它是酉。微分二次量子化按截面定义：自伴算子 $A$ 在第 $n$ 截面上诱导强连续酉群 $t mapsto (op("exp")(i t A))^("sym" n)$，其 Stone 生成元记作 $upright("d")Gamma_n (A)$。

#theorem[微分二次量子化][设 $A$ 为 $H$ 上的自伴算子，则 $upright("d")Gamma(A) = plus.o.big_(n=0)^infinity upright("d")Gamma_n (A)$ 在 $cal(F)_s (H)$ 上自伴；$A$ 非负时它也非负。它的分数幂按截面分解，并且
$ op("exp")(i t upright("d")Gamma(A)) = Gamma(op("exp")(i t A)) . $
此外 $upright("d")Gamma(1) = N$，有界自伴算子的情形与由 Leibniz 法则给出的截面算子一致，二次型单调性随之成立。]
#proof[对每个截面应用 Stone 定理，再使用希尔伯特直和上自伴算子与分数幂的逐坐标分解。]

由截面算子可拼出定义在 $cal(D)(N^(1/2))$ 上的无界湮灭算子 $a(f)$ 与产生算子 $a^* (f)$，以及 Segal 场 $Phi_S (f) = a^* (f) + a(f)$ 和斜厄米场 $A(f) = a^* (f) - a(f)$。它们满足相对界 $norm(a(f) Psi) <= norm(f) norm(N^(1/2) Psi)$ 及 $norm(a^* (f) Psi) <= norm(f) norm((N+1)^(1/2) Psi)$，在 $cal(D)(N)$ 上有 $a(f) a^* (g) - a^* (g) a(f) = lr(chevron.l f, g chevron.r) "id"$，并且指数向量是 $a(f)$ 的特征向量。

#definition[Weyl 算子][对 $f in H$，Weyl 算子 $W(f)$ 是 $cal(F)_s (H)$ 上的酉算子，由
$ W(f) epsilon.alt(g) = op("exp")(- norm(f)^2 / 2 - lr(chevron.l f, g chevron.r)) epsilon.alt(g + f) $
唯一确定。]
#theorem[Weyl 关系及其生成元][对任意 $f, g in H$，
$ W(f) W(g) = op("exp")(- i thin op("Im") lr(chevron.l f, g chevron.r)) W(f + g) , quad W(f)^* = W(-f) . $
单参数群 $t mapsto W(t f)$ 强连续，在 $cal(D)(N^(1/2))$ 上强可微，导数为 $A(f)$，且
$ norm(W(f) Psi - Psi) <= norm(A(f) Psi) <= 2 norm(f) norm((N+1)^(1/2) Psi) . $]
#proof[先在指数向量上验证关系，再用其线性包的稠密性与等距性延拓；差商估计由 $A(f)$ 的相对界给出。]

Weyl 共轭保持 $cal(D)(N^(1/2))$，并给出 Bogoliubov 平移
$ W(f)^* a(g) W(f) = a(g) + lr(chevron.l g, f chevron.r) "id" , $
产生算子与两种场算子有相应的平移公式；同时 $norm(N^(1/2) W(f) Psi) <= norm(N^(1/2) Psi) + norm(f) norm(Psi)$，而 $upright("d")Gamma(A)^(1/2)$ 的定义域在 $f in cal(D)(A^(1/2))$ 时也被保持。

单模情形 $H = bb(C)$ 中，数态 ${lr(chevron.l n chevron.r)}$ 构成 $cal(F)_s (bb(C))$ 的标准正交基，并经 Hermite 基与 $L^2 (bb(R))$ 典范酉等价。位置伸缩酉算子 $D(r)$ 满足 $D(r)^(-1) a D(r) = op("cosh") r thin a - op("sinh") r thin a^*$。压缩算子由相位旋转与伸缩复合而成，$t mapsto S(t z)$ 是强连续酉群，其 Stone 生成元在 $cal(D)(N)$ 上为 $frac(i, 2) (z (a^*)^2 - overline(z) a^2)$。多模情形 $H = bb(C)^k$ 则有占有数基与 $ell^2 (bb(N)^k)$ 之间的典范等距。

#theorem[位移热态的相干重叠][设 $N >= 0$，$alpha, beta in bb(C)^k$，以几何权重 $w_N (n) = frac(1, N+1) (frac(N, N+1))^n$ 的乘积作对角算子定义热态 $S_N^k (0)$，并令 $S_N^k (alpha) = W(alpha) S_N^k (0) W(alpha)^*$。则 $S_N^k (alpha)$ 是密度算子，且对相干态投影 $P_(C(beta))$ 有
$ op("tr")(S_N^k (alpha) P_(C(beta))) = frac(1, (N+1)^k) op("exp")(- norm(alpha - beta)^2 / (N+1)) . $]
#proof[在占有数基下把矩阵元分解为各模的几何级数，逐模求和后相乘。]

== 时间尺度演算与 Toeplitz 算子的渐近谱理论

时间尺度是实直线上的非空闭子集，它同时涵盖连续情形 $bb(R)$、离散情形 $bb(Z)$ 以及几何情形 $lr(\{ q^n | n in bb(N) \})$（$q > 1$）。

#definition[时间尺度与跳跃算子][设 $bb(T)$ 为时间尺度。对 $t in bb(T)$，令 $sigma(t) = op("inf") lr(\{ s in bb(T) | t < s \})$，当 $bb(T)$ 中没有大于 $t$ 的点时取 $sigma(t) = t$；对称地定义后向跳跃算子 $rho(t) = op("sup") lr(\{ s in bb(T) | s < t \})$。粒度函数为 $mu(t) = sigma(t) - t$ 与 $nu(t) = t - rho(t)$。]

若 $t < sigma(t)$，称 $t$ 为右散点，若 $t$ 不是上界且 $sigma(t) = t$，则称为右稠点；左散点与左稠点对称定义。右散点集至多可数，且当 $a, b in bb(T)$ 时，$lr([a, b) without bb(T))$ 被开区间族 $lr((t, sigma(t)))$ 不交地分割。在去掉最大元所得的 $bb(T)^kappa$ 上，$Delta$-导数由沿 $bb(T)$ 取的极限
$ f^Delta(t) = lim_(s -> t) (f(sigma(t)) - f(s)) / (sigma(t) - s) $
定义；$nabla$-导数与带权 $alpha in [0, 1]$ 的菱形导数类似定义，且当两者都存在时菱形导数等于 $alpha f^Delta(t) + (1 - alpha) f^nabla(t)$。

$Delta$-测度是限制在 $bb(T)$ 上的 Lebesgue 测度加上集中在每个右散点 $t$ 处、质量为 $mu(t)$ 的原子测度，$nabla$-测度对称地定义。于是 $integral_a^b f(s) Delta s$ 是 $f$ 在 $lr([a, b) inter bb(T))$ 上关于 $Delta$-测度的积分，而菱形积分是 $alpha$ 倍 $Delta$-积分与 $1 - alpha$ 倍 $nabla$-积分之和；它对区间可加、对被积函数线性，并在 $alpha in [0, 1]$ 时保持非负性与单调性。在 $bb(R)$ 上它退化为通常的 Lebesgue 积分，在 $bb(Z)$ 上退化为有限和。

#theorem[Guseinov 推送表示][设时间尺度 $bb(T)$ 含于有界区间 $lr([a, b])$ 且 $a, b in bb(T)$。则 $Delta$-测度恰是限制在 $lr([a, b])$ 上的 Lebesgue 测度在后向跳跃算子 $rho$ 下的推送；特别地，对任意 $Delta$-可积的 $f$ 有 $ integral_a^b f(s) Delta s = integral_a^b f(rho(s)) dif s $。]

右稠点处沿 $bb(T)$ 的连续性与左稠点处沿 $bb(T)$ 的左极限给出右稠连续函数的概念，这类函数在紧区间上有界并且 $Delta$-可积。回归函数 $p$ 要求在 $bb(T)^kappa$ 上 $1 + mu(t) p(t) != 0$，其 Hilger 圆加法为 $p ⊕ q = p + q + mu p q$，据此可定义广义指数函数；对非负右稠连续函数的 Gronwall–Bellman 型不等式及其迭代形式亦随之成立。

Toeplitz 矩阵是元素只依赖于指标差 $i - j$ 的方阵。$2k + 1$-带状 Toeplitz 矩阵 $T_(k) = (n; k; sigma, delta, tau)$ 由主对角线 $delta$、下对角线 $sigma$ 与上对角线 $tau$ 决定。

#theorem[带状 Toeplitz 矩阵的正规性][设 $k <= n / 2$。实 $2k + 1$-带状 Toeplitz 矩阵 $T_(k) = (n; k; sigma, delta, tau)$ 正规，当且仅当它对称（$sigma = tau$）或平移反对称（$sigma = -tau$）。]

以 Frobenius 范数度量，矩阵到对称矩阵的投影由对角线平均给出，到 Toeplitz 子空间与带状 Toeplitz 子空间的最近元分别是逐条对角线取平均与截断平均。记 $T_(1,(k))^*$ 为对称部分，$C = sum_(j=0)^(k-1) (n - j - 1) sigma_j tau_j$；当 $C >= 0$ 时对称部分是 $T_(k)$ 的最近正规带状 Toeplitz 矩阵，$C > 0$ 时它唯一。三对角情形的精确距离为 $d_F (T_(1))^2 = ((n - 1) / 2) (abs(sigma_0) - abs(tau_0))^2$。

对称情形对应三角符号 $g(theta) = delta + 2 sum_(j=1)^k sigma_j cos(j theta)$，它连续、偶，并且满足 $abs(g(theta)) <= abs(delta) + 2 sum_(j=1)^k abs(sigma_j)$。二次型可写成
$ x^T T_(k) x = (1 / (2 pi)) integral_(-pi)^pi g(theta) abs(sum_r x_r e^(i r theta))^2 dif theta $，
故 $g >= 0$ 蕴涵半正定，而 $g$ 不在任何非空开区间上恒为零时得到正定。

#theorem[Szegő 第一极限定理][设 $F$ 连续，$g$ 为对称带状 Toeplitz 矩阵的符号。则当 $n -> infinity$ 时，$ (1 / n) sum_(h=1)^n F(lambda_h (T_(k)^((n)))) -> (1 / pi) integral_0^pi F(g(theta)) dif theta $。]

对系数绝对可和的实序列 $f$ 生成的实对称 Toeplitz 矩阵 $T_n(f)$，相应的极限为 $(1 / (2 pi)) integral_(-pi)^pi Phi(g(theta)) dif theta$；若符号满足 $g >= m > 0$，则还有对数行列式极限 $lim_(n -> infinity) (1 / n) log op("det") T_n(f) = (1 / (2 pi)) integral_(-pi)^pi log g(theta) dif theta$。多级情形下，对任意 $f in L^1(lr([-pi, pi]^k))$，多级 Toeplitz 矩阵的奇异值按 $abs(f)$ 渐近分布，而对实值 $f$ 其特征值按 $f$ 渐近分布；这一结论同样可由逼近类序列的收敛定理得到。

圆周上处处非零的连续函数的环绕数定义为其规范化所得单位圆路径的拓扑度。它在同伦下不变，对逐点乘积可加，取逆、取共轭或反向时变号，而 $t |-> e^(2 pi integral)$ 的环绕数为 $n$。任何处处非零的连续闭路都同伦于相应的 Fourier 单项式，可逆矩阵值闭路则可化归为对角 Fourier 特征。

#theorem[块 Toeplitz 算子][设 $f$ 是单位圆上连续的 $k times k$ 矩阵值符号。块 Toeplitz 算子 $T_f$ 是 Fredholm 算子，当且仅当对所有 $t$ 都有 $op("det") f(t) != 0$；其本质谱为 $lr(\{ mu in bb(C) | exists t, op("det")(f(t) - mu I) = 0 \})$，指标由行列式函数的环绕数决定，环绕数为零时 $T_f$ 是 Weyl 算子。]

其余结构可由上述结果读出：行循环矩阵被离散 Fourier 变换同时酉对角化且对求逆封闭；Hermite 半正定 Toeplitz 矩阵可分解为噪声项与单位圆节点上的加权 Vandermonde 秩一外积之和；带状 Toeplitz 算子在符号曲线之外绕数非零处的伪谱呈指数增长；单位圆上的正交多项式则给出 Szegő 再生核与加权 Hardy 空间。

== 环面上的 Sobolev 空间与全正矩阵

设 $bb(T)^d = (bb(R) slash bb(Z))^d$ 赋归一化 Haar 概率测度，对 $k in bb(Z)^d$ 记 $w(k) = 1 + sum_i k_i^2$，并以 $hat(f)(k)$ 表示 $f$ 的第 $k$ 个 Fourier 系数。

#definition[实阶周期 Sobolev 空间][
设 $s in bb(R)$。称 $f in L^2(bb(T)^d)$ 属于 $H^s(bb(T)^d)$，若
$ sum_(k in bb(Z)^d) w(k)^s abs(hat(f)(k))^2 < infinity . $
该级数给出 $H^s(bb(T)^d)$ 上的 Hilbert 空间范数。当 $s_1 <= s_2$ 时有连续的压缩嵌入 $H^(s_2) arrow.r.hook H^(s_1)$，且有限频率截断在 $H^s$ 中稠密。
]

#theorem[Sobolev 嵌入及其尖锐性][
设 $k$ 为非负整数。若 $s > d/2 + k$，则 $H^s(bb(T)^d)$ 连续地嵌入 $C^k(bb(T)^d)$：每个元素几乎处处等于一个具有 $C^k$ 周期提升的函数，且各阶导数被 $H^s$ 范数一致控制。临界阶 $s = d/2 + k$ 上嵌入失效。此外，光滑函数恰好是所有阶 Sobolev 空间的交：$ C^infinity(bb(T)^d) = inter.big_(s in bb(R)) H^s(bb(T)^d) $。
]
#proof[关键在于格点上逆权的可和性：当 $r > d/2$ 时 $sum_k w(k)^(-r)$ 收敛。对 Fourier 级数及其 $k$ 阶导数逐项使用 Cauchy–Schwarz 不等式，即得绝对一致收敛与导数界。临界情形由对数型频率截断给出反例。]

在尺度化的环面 $bb(T)_L^d = (bb(R) slash L bb(Z))^d$ 上，符号为 $sigma$ 的 Fourier 乘子把第 $k$ 个模乘以 $sigma(k)$；若 $abs(sigma(k)) <= C w(k)^((s_1 - s_2)/2)$，它便给出连续映射 $H^(s_1) -> H^(s_2)$。特别地，坐标偏导 $partial_i$ 与周期 Laplace 算子 $Delta$ 分别把 $H^(m+1)$、$H^(m+2)$ 连续地映到 $H^m$，并有 $ norm(u)_(H^1)^2 = norm(u)_(L^2)^2 + sum_i norm(partial_i u)_(L^2)^2 $。

设 $K_epsilon$ 是支集在 $(-epsilon, epsilon)$ 内、积分为 $1$ 的光滑偶核，$J_epsilon$ 为相应的周期 Friedrichs 磨光。则 $J_epsilon$ 在每个 $H^s$ 中强收敛于恒等映射，并与求导交换；对 $1$-周期的 $C^1$ 函数 $a$ 与 $f in L^2([0,1])$，换位子 $ K_epsilon' * (a f) - a (K_epsilon' * f) - a' (K_epsilon * f) $ 在 $L^2([0,1])$ 中趋于零。

#definition[全正矩阵与符号变化][
设 $A$ 为 $m times n$ 实矩阵。若所有行、列指标严格递增的 $r times r$ 子式均为正，则称 $A$ 全正；若这些子式均非负，则称 $A$ 全非负；只对不超过某阶 $r_0$ 的子式作要求时，相应地称为 $r_0$ 阶全正或全非负。以 $r$ 元递增指标集为指标的矩阵 $A_([r])$，其元素为相应的 $r$ 阶子式，称为 $r$ 阶复合矩阵。向量 $u$ 的符号变化数 $S(u)$ 是去掉零分量后相邻分量异号的次数，并约定 $S(0) = -1$。
]

#theorem[Fekete 判别与 Whitney 稠密性][
实矩阵全正当且仅当它的所有连续子式均为正。全非负矩阵构成闭集，且恰为全正矩阵的闭包；逐阶版本同样成立。
]
#proof[必要性直接来自定义。充分性对子式阶数归纳，其核心是三项 Plücker 型恒等式以及下三角矩阵的分解。闭性由行列式的连续性得到，而稠密性由高斯磨光核给出的全正矩阵与乘积封闭性得到。]

#theorem[变差缩减与符号一致性][
对实矩阵 $A$ 与非零向量 $x$，记 $S^-$、$S^+$ 分别为严格与弱符号变化数。则 $A$ 全正当且仅当对每个非零 $x$ 都有 $S^-(A x) <= S^+(x)$，且等号成立时 $A x$ 的首、末非零分量与 $x$ 的首、末非零分量同号；全非负矩阵有相应的非严格刻画。又若 $1 <= m < n$ 且 $n times m$ 矩阵 $X$ 列满秩，则 $X$ 是 $(m-1)$-变差有界的当且仅当 $X$ 是 $m$ 阶符号一致的；严格 $m$ 阶符号一致的矩阵总是 $(m-1)$-变差有界的。
]
#proof[充分性沿 $x$ 的符号块对列作聚合，所得矩阵仍全正，再对阶数归纳。必要性则取交错符号向量并考察相应子式的符号。符号一致性与变差有界的等价性由同一论证配合秩条件得到。]

若 $A$ 是 $n times n$ 实振荡矩阵，即 $A$ 全非负且某个正整数幂全正，则 $A$ 有 $n$ 个互不相同、严格为正且严格递减的实特征值，并可实对角化。有限个单位双对角阵与正对角阵之积（其中上、下因子各至少一个）的每个复合矩阵均本原，因而这样的矩阵是振荡矩阵。全非负矩阵还满足 Koteljanskii 不等式：$ op("det") A[I union J] op("det") A[I inter J] <= op("det") A[I] op("det") A[J] $，其特例是 Hadamard 不等式 $ op("det") A <= product_i A_(i i) $。典型例子包括核矩阵 $(exp(x_i y_j))$、Vandermonde 矩阵与 Cauchy 矩阵，它们在节点严格递增时全正；下三角 Pascal 矩阵则全非负。

== 平移铺砌与管状 Hardy 空间

先考虑 $bb(R)$ 上的平移铺砌。称 $T subset bb(R)$ 为周期集，如果存在 $a > 0$ 和有限集 $F$，使 $T = a bb(Z) + F$；局部有限的 $T$ 是周期集，当且仅当它对某个正平移不变。设 $S = lr(\{ s(n) | n in bb(Z) \})$，其中 $s$ 严格递增。称 $S$ 具有有限局部复杂度，如果相邻差 $s(n+1) - s(n)$ 只取有限多个值；称 $S$ 有界间隙，如果存在 $L > 0$，使每个闭区间 $[x, x+L]$ 都与 $S$ 相交。则 $S$ 具有有限局部复杂度，当且仅当 $S$ 有界间隙且 $S - S$ 在 $bb(R)$ 中闭且离散。

#theorem[可公度性与周期性][若一致离散的 $T subset bb(R)$ 同时含有两条等差数列 $a_1 bb(Z) + b_1$ 与 $a_2 bb(Z) + b_2$，其中 $a_1, a_2 > 0$，则 $a_1 / a_2$ 是有理数。特别地，一致离散的有限个两两不交的等差数列之并是周期集。]
#proof[若 $a_1 / a_2$ 无理，则两条数列在任意远处都存在相距任意小的两点，与一致离散性矛盾。取 $a_1$ 与 $a_2$ 的公倍数作为周期，即得周期集的表示。]

记 $cal(F) phi$ 为 $phi$ 的 Fourier–Laplace 延拓 $z |-> integral_(-infinity)^(infinity) e^(-2 pi i z x) phi(x) dif x$。紧支可积函数 $phi$ 的延拓是整函数；若 $phi$ 不几乎处处为零，则其实零点集在 $bb(R)$ 中闭且离散。于是，若非负的紧支可积函数 $phi$ 沿可数集 $T$ 几乎处处铺砌 $bb(R)$，且 $T$ 是有限个等差数列的不交并，则 $T$ 是周期集；把“等差数列之并”换成有限局部复杂度，结论仍然成立。

#definition[函数铺砌与填充][设 $H : bb(R)^d -> bb(R)$，$S subset bb(R)^d$，$w in bb(R)$。称 $H$ 沿 $S$ 在水平 $w$ 铺砌 $bb(R)^d$，如果对几乎每个 $xi$ 有 $sum_(s in S) H(xi - s) = w$；称 $H$ 沿 $S$ 填充 $bb(R)^d$，如果对几乎每个 $xi$ 该和不超过 $1$。点态版本要求等式或不等式处处成立。]

称 $Lambda subset bb(R)^d$ 具有均匀密度 $D$，如果当 $r -> infinity$ 时，立方体 $x + [0, r]^d$ 中 $Lambda$ 的点数与 $r^d$ 之比关于 $x$ 一致收敛于 $D$。于是 $bb(Z)^d$ 的均匀密度为 $1$，$a bb(Z)$ 的均匀密度为 $a^(-1)$；半格点 $lr(\{ x in bb(Z)^d | x_0 >= 0 \})$ 虽一致离散，却没有均匀密度。

#theorem[密度定理][设 $H : bb(R)^d -> bb(R)$ 可测且几乎处处非负，并沿可数集 $S$ 在水平 $1$ 铺砌 $bb(R)^d$。则 $S$ 具有均匀密度 $D$；若 $D > 0$，则 $H$ 在 $bb(R)^d$ 上可积，且其积分与 $D$ 互为倒数。]
#proof[把铺砌恒等式在边长为 $r$ 的立方体上积分，左端等于 $S$ 在该立方体附近的点数乘以 $H$ 的积分，边界误差相对于 $r^d$ 可以忽略。由此得到点数的渐近密度以及它与 $H$ 的 $L^1$ 范数的关系。]

#theorem[填充–铺砌等价][设 $f, g in L^1(bb(R)^d)$ 几乎处处非负，积分均为 $1$，并沿同一个可数集 $S$ 几乎处处填充 $bb(R)^d$。则 $f$ 与 $g$ 都沿 $S$ 在水平 $1$ 铺砌 $bb(R)^d$。]
#proof[两个填充和都不超过 $1$，而在立方体上积分后二者相等，迫使它们几乎处处取同一值；代入其中一个函数的填充条件即得另一个和恒等于 $1$。]

沿 $S$ 填充的集合自动可数，只要填充函数非负可积且积分严格为正。集合的填充也有刻画：$E subset bb(R)$ 沿 $S$ 几乎处处填充 $bb(R)$，当且仅当平移 $s + E$ 两两至多在零测集上相交；含 $0$ 的 $1$-分离集若使 $upright(1)_([0,1))$ 几乎处处铺砌 $bb(R)$，则它只能是 $bb(Z)$。

群论方面的工具是 Neumann 覆盖引理：若交换群 $G$ 被有限多个子群陪集 $y_i + H_i$ 覆盖，则至少有一个 $H_i$ 在 $G$ 中指数有限；它有稠密子群上的有限区间版本。由此得到余集环的结构：若 $T$ 属于由加法陪集生成的布尔代数，且与每个单位区间只有有限交，则 $T$ 的示性函数是有限多个陪集示性函数之和；等价地，$T$ 与有限个等差数列之并只相差一个有限集。

转向管状 Hardy 空间。设 $B subset bb(R)^n$ 为开集，管状域为 $T_B = lr(\{ z = x + i y in bb(C)^n | y in B \})$，其水平截面是 $x |-> F(x + i y)$。

#definition[管状 Hardy 空间][设 $0 < p < infinity$。$H^p(T_B)$ 是 $T_B$ 上全纯、并在 $T_B$ 外取零的函数 $F$ 所成的复向量空间，其准范数由 $norm(F)_(H^p) = sup_(y in B) (integral_(bb(R)^n) abs(F(x + i y))^p dif x)^(1/p)$ 给出。]

若底 $B$ 开且凸，则截面积分 $y |-> integral_(bb(R)^n) abs(F(x + i y))^p dif x$ 是 $B$ 上的凸函数；在八分体锥上它沿各坐标方向单调。一维与多圆盘上的次调和面积估计给出内点估计，由此得到 $H^p(T_B)$ 在其准范数下的完备性以及截面积分对 $y$ 的连续性。

在多圆盘 $bb(D)^d$ 上，以边界点 $theta$ 为顶点、孔径为 $beta$ 的 Stolz 区域由条件 $abs(w_i - theta_i) < beta_i (1 - abs(w_i))$ 逐坐标定义，非切向极大函数是 $F$ 在该区域上模的上确界。单项式逼近与对角环面切片给出径向收敛以及几乎处处的非切向边界极限，并使边界映射成为等距：$integral_(bb(T)^d) abs(f^*)^p = norm(f)^p$。

Cayley 变换 $beta(z) = (i - z) / (i + z)$ 把上半平面映到单位圆盘，逐坐标作用便给出管状域与多圆盘之间的变换；其 Jacobi 恒等式把环面上的归一化 Haar 测度变为 $bb(R)^n$ 上以 $product_i (pi (1 + x_i^2))^(-1)$ 为权的 Lebesgue 测度。

#theorem[Cayley 变换与边界等距][设 $0 < p < infinity$，$Gamma_sigma$ 为八分体锥。映射 $w |-> product_i (1 + w_i)^(-2/p) f(alpha(w))$ 给出 $H^p(T_(Gamma_sigma))$ 与多圆盘 Hardy 空间之间的复线性同构，并满足 $norm(f) = (4 pi)^(n/p) norm(f^*)$；非切向边界值 $f_sigma$ 满足 $integral_(bb(R)^n) abs(f_sigma(x))^p dif x = norm(f)_(H^p)^p$。]
#proof[Fatou 引理给出拉回函数的多圆盘 $H^p$ 有界性，逆映射由同一公式的反向形式给出。逐坐标的 Jacobi 恒等式把多圆盘上的边界 $L^p$ 等距搬到 $bb(R)^n$，常数来自 Cayley 变换的导数。]

此外，竖直平移在 $H^p(T_(Gamma_sigma))$ 中连续，截面积分的凸性延拓到闭包 $overline(Gamma_sigma)$，并且非切向边界值所成的子空间在 $L^p(bb(R)^n)$ 中是闭的。

== Frostman 测度、管状几何、Furstenberg 集与超可微函数类

设 $X$ 为扩张伪度量可测空间，$mu$ 为 $X$ 上的测度。

#definition[Frostman 测度][设 $s in bb(R)$，$C, r_0 in [0, infinity]$。若 $r_0 > 0$，$C < infinity$，且对任意 $x in X$ 与 $r <= r_0$ 都有
$ mu(overline(B)(x, r)) <= C r^s $，
则称 $mu$ 为 $(s, C, r_0)$-Frostman 测度。]

零测度是 Frostman 测度；把常数 $C$ 放大、把截断半径 $r_0$ 缩小、把测度限制到子集或乘以有限正常数，都保持这一性质。若集合 $A$ 的直径不超过 $r_0$，则 $mu(A) <= C ("diam" A)^s$；在每个尺度 $delta <= r_0$ 上，$mu(F)$ 被 $F$ 的 $delta$-外部覆盖数乘以 $C delta^s$ 所控制。

#theorem[质量分布原理][设 $X$ 为 Borel 扩张度量空间，$mu$ 为 $(s, C, r_0)$-Frostman 测度且 $C != 0$。则对任意 $F subset X$ 有
$ mu(F) <= C cal(H)^s (F) $。
若 $X$ 的拓扑第二可数，则该结论对任意 $(s, C, r_0)$-Frostman 测度成立，无需 $C != 0$。]

#proof[对 $F$ 的任意 $delta$-覆盖应用闭球上的质量界与测度的可数次可加性，再令 $delta -> 0$。]

特别地，若 $mu(F) > 0$，则 $cal(H)^s(F) > 0$，从而 $s <= "dim"_H F$；若还有 $0 < mu(F) < infinity$ 且 $F$ 的 Riesz $s$-能量有限，则同样得到 $cal(H)^s(F) > 0$。限制于 $[0, 1]$ 的 Lebesgue 测度是 $(1, 2, 1)$-Frostman 测度，而单点质量测度对任何常数 $C, r_0$ 都不是 $(1, C, r_0)$-Frostman 测度。

下面转向实内积空间 $E$。对方向 $v$ 与点 $x$，记正交拒绝为 $x - lr(chevron.l x, v chevron.r) v$；过 $p$、方向为 $v$ 的仿射直线是 $p + bb(R) v$，其闭 $delta$-管是这条直线的闭 $delta$-邻域。对单位向量 $v_1, v_2$，射影正弦
$ sigma(v_1, v_2) = sqrt(max(0, 1 - lr(chevron.l v_1, v_2 chevron.r)^2)) $
是单位球面上的伪度量，并与弦距离双侧可比：
$ sigma(v_1, v_2) <= min(norm(v_1 - v_2), norm(v_1 + v_2)) <= sqrt(2) sigma(v_1, v_2) $。
当 $v$ 为单位向量时，$x$ 属于闭 $delta$-管当且仅当 $norm(x - p - lr(chevron.l x - p, v chevron.r) v) <= delta$。横截投影不等式表明
$ sigma(v_1, v_2)^2 norm(w)^2 <= 2 (norm(P_(v_1) w)^2 + norm(P_(v_2) w)^2) $，
其中 $P_v$ 为沿 $v$ 的正交拒绝；由此得到两个闭 $delta$-管交集的尖锐横截界，其交集的直径由 $delta / sigma(v_1, v_2)$ 控制，而同一条管内两点的弦方向与管方向的夹角由 $delta$ 与弦长之比控制。设 $E$ 有限维，维数为 $n$。余维一的球冠装填界断言：球冠 $S(0, 1) inter overline(B)(u, r)$（$0 <= r <= 1 / 2$）中任意 $delta$-分离的有限集，其基数被 $(r / delta)^(n - 1)$ 的常数倍控制；射影形式对 $lr(\{ v in S(0, 1) | sigma(u, v) <= sigma_0 \})$ 给出同样的界。

#definition[Furstenberg 集与 bush 集][设 $s, t in [0, infinity]$。若存在非空方向集 $Omega subset S(0, 1)$，使 $"dim"_H Omega >= t$，且对每个 $v in Omega$ 存在 $p in E$ 使
$ "dim"_H (F inter (p + bb(R) v)) >= s $，
则称 $F subset E$ 为 $(s, t)$-Furstenberg 集。若对所有方向可取同一个 $p = z$，则称 $F$ 为以 $z$ 为中心的 bush $(s, t)$-Furstenberg 集。]

#theorem[bush 维数下界][设 $F subset E$ 为以 $z$ 为中心的 bush $(s, t)$-Furstenberg 集，且 $s > 0$。则
$ max(s, t) <= "dim"_H F $。]

#proof[直线段的维数为 $1$，故 $s <= "dim"_H F$。对方向集，先用管状邻域与球冠装填界控制各方向上的质量，再由质量分布原理得到 $t <= "dim"_H F$。]

这两类集合对参数 $s, t$ 反向单调、对集合包含单调，并在平移、非零伸缩与线性等距同构下不变。仿射直线的 Hausdorff 维数为 $1$；单条直线是 $(1, 0)$-Furstenberg 集，但当 $s > 0$ 且 $t > 0$ 时不是 $(s, t)$-Furstenberg 集。非平凡的有限维空间中球面的维数为 $n - 1$，单点 $lr(\{ z \})$ 是以 $z$ 为中心的 bush $(0, n - 1)$ 集，说明上述下界在 $s = 0$ 处仍然尖锐；闭单位球是 $(1, n - 1)$-Furstenberg 集。平面中的闭单位圆盘是 bush $(1, 1)$ 集。

#definition[权序列与相伴函数][权序列是满足 $M_0 = 1$、单调且对数凸的序列 $M : bb(N) -> bb(R)$，即对 $k >= 1$ 有 $M_k^2 <= M_(k - 1) M_(k + 1)$。记 $mu_k = M_k / M_(k - 1)$，并定义
$ h_M(t) = inf_(k >= 0) t^k M_k, quad omega_M(T) = sup_(k >= 0) "log" (T^k / M_k), quad Lambda_M(T) = "log" omega_M(T) $，
以及计数函数 $N_M(T)$，即集合 $lr(\{ k >= 1 | mu_k <= T \})$ 的基数。]

常用的附加条件有：微分稳定性 $M_(k + 1) <= D^(k + 1) M_k$；准解析条件 $sum_k M_k / ((k + 1) M_(k + 1)) = infinity$；真性 $M_k^(1 / k) -> infinity$；以及适度增长与两个权序列的指数等价。对不必归一化的正对数凸真权序列，Mandelbrojt–Komatsu 表示给出
$ omega_M(t) = integral_0^t N_M(u) / u dif u $，
反之 $M_j$ 可由 $M_0$ 与 $t^j / exp(omega_M(t))$ 的上确界恢复。尺度增长条件 $(G_beta)$ 是指存在 $R > 1$ 与 $c > 0$，使 $Lambda_M(T) - Lambda_M(T / R) >= c T^beta$ 对充分大的 $T$ 成立。对数权 $M_k = ("log" (k + e))^(a k)$ 在 $a > 0$ 时是满足适度增长与微分稳定性的真权序列，在 $0 <= a <= 1$ 时准解析，并满足 $(G_(1 / a))$；特别地，$0 < a <= 1$ 时满足一切 $beta < 1$ 的 $(G_beta)$。

给定开集 $U subset bb(R)^d$，Denjoy–Carleman 类 $C^M(U)$ 由在每个紧子集上一致成立的估计
$ abs(partial^alpha f(x)) <= A B^(abs(alpha)) abs(alpha)! M_(abs(alpha)) $
定义；Roumieu 类 $E_M(U)$ 去掉阶乘因子，Beurling 类 $E_((M))(U)$ 则要求相应估计对每个 $h > 0$ 成立。实解析函数属于任意 $C^M(U)$，而乘以阶乘的权 $k! M_k$ 总是真权序列，它给出无阶乘界与 $C^M$ 界之间的转换。

#theorem[求导封闭性][设 $U subset bb(R)^d$ 为非空开集，$d >= 1$。对数凸权序列 $M$ 的 Roumieu 类 $E_M(U)$ 对所有坐标偏导封闭，当且仅当 $M$ 满足微分稳定性条件；对真权序列，Beurling 类有同样的刻画。对由对数凸序列组成的权矩阵 $cal(M) = (M^(ell))_(ell > 0)$，封闭性等价于：每个 $ell_1 > 0$ 都存在 $ell_2 > 0$ 与 $D >= 1$，使 $M^(ell_1)_(k + 1) <= D^(k + 1) M^(ell_2)_k$。]

#proof[充分性由多重指标 Leibniz 法则与权不等式对阶数的归纳得到；必要性由指数函数在一点的导数估计反推权序列的商增长条件。]

Carleman 准解析性在一维上所需的调和分析工具如下。二次映射 $q(t) = t(1 - t)$ 把 $[0, 1]$ 映到 $[0, 1 / 4]$，并把在 $0$ 处无穷阶消失的函数变为在两个端点处都无穷阶消失且仍满足 $C^M$ 界的函数。Fourier–Laplace 变换
$ H(z) = integral_0^1 h(t) e^(- i z t) dif t $
对连续的 $h$ 是整函数；若 $h$ 在两端点为零且不恒为零，则存在 $n in bb(Z)$ 使 $H(2 pi n) != 0$。若 $h$ 在两端无穷阶消失且 $abs(h^((k))) <= A B^k k! M_k$，则对下半平面中非零的 $z$ 有 $abs(H(z)) <= A exp(- omega_N(norm(z)) + C norm(z))$，其中 $N_k = k! M_k$。

== 无界算子：伴随、闭值域与自伴扩张

设 $E$、$F$ 为赋范空间。定义在子空间 $D(T) subset E$ 上、取值于 $F$ 的线性映射称为偏线性映射，即无界算子；其图为 $G(T) = lr(\{ (x, T x) | x in D(T) \}) subset E times F$。若 $G(T)$ 在乘积拓扑中是闭集，则称 $T$ 闭；若 $D(T)$ 在 $E$ 中稠密，则称 $T$ 稠定。若 $G(T) subset G(S)$，称 $S$ 是 $T$ 的扩张，记作 $T <= S$。当 $G(T)$ 的闭包仍是一张图时，称 $T$ 可闭，该闭包给出闭化 $overline(T)$。

#definition[伴随算子][设 $T$ 稠定。对 $psi in F'$，若 $x mapsto psi(T x)$ 在 $D(T)$ 上连续，则由稠密性它唯一地延拓为 $E$ 上的连续线性泛函，记作 $T' psi$；这样的 $psi$ 全体构成 $D(T')$。当 $E$、$F$ 为 Hilbert 空间时，$T'$ 与 Riesz 表示一致，得到 Hilbert 伴随 $T^dagger$，由恒等式 $chevron.l T x, y chevron.r = chevron.l x, T^dagger y chevron.r$ 刻画。$T subset T^dagger$ 时称 $T$ 对称，$T = T^dagger$ 时称 $T$ 自伴。]

对偶伴随满足配对恒等式 $(T' psi)(x) = psi(T x)$，并且总是闭的；扩张关系反向：$T <= S$ 时 $S' <= T'$；其核恰为 $T$ 的值域的连续零化子；对有界算子它退化为预复合伴随。闭稠定算子的 $D(T')$ 分离 $F$ 的点；若 $F$ 自反，则由 Kato 范数稠密性定理，$D(T')$ 在 $F'$ 中范数稠密。自反性不可去：闭稠定的二进权算子 $x mapsto (2^n x_n)_n$ 从 $ell^2(bb(N))$ 到 $ell^1(bb(N))$，其对偶伴随的定义域并不范数稠密。

#lemma[Hille 定理][设 $A$ 是 Banach 空间之间的闭偏线性映射，$mu$ 为测度。若 $g$、$h$ 关于 $mu$ Bochner 可积，且对几乎处处的 $a$ 有 $(g(a), h(a)) in G(A)$，则
$ (integral g(a) dif mu, integral h(a) dif mu) in G(A) $
即 $integral g(a) dif mu in D(A)$ 且 $A(integral g(a) dif mu) = integral h(a) dif mu$。]
#proof[先对可积简单函数用线性性，再取简单函数逼近，并利用 $A$ 的闭性。]

闭性与像的可积性都不可去。闭算子的核是闭子空间；对稠定算子有 $op("ker") T^dagger = (op("ran") T)^perp$ 与 $overline(op("ran") T) = (op("ker") T^dagger)^perp$，闭稠定时还有 $op("ker") T = (op("ran") T^dagger)^perp$，而限制到核不改变伴随。Kato 闭值域定理断言：Banach 空间上的闭算子 $A$，若某个位移 $c dot I - A$ 的余核有限维，则 $A$ 的值域是闭的。

#theorem[闭值域的伴随判别][设 $T$ 是 Hilbert 空间之间的闭稠定算子，$V$ 是包含 $T$ 的值域的闭子空间。则 $T$ 的值域等于 $V$，当且仅当存在常数 $C >= 0$，使对所有 $g in V inter D(T^dagger)$ 有
$ norm(g) <= C norm(T^dagger g) $。]
#proof[必要性由开映射定理应用于 $T$ 到其闭值域上的限制得到；充分性则用核与伴随值域的正交关系把 $V$ 分解为值域与其正交补，再由稠密性消去正交补上的分量。]

对称算子的闭化仍对称，稠定可闭算子与其闭化有相同的伴随，闭稠定时 $T^(dagger dagger) = T$。自伴算子在对称算子中极大：若 $A <= B$ 且二者皆自伴，则 $A = B$。

#theorem[自伴扩张][设 $T$ 是 Hilbert 空间上的稠定对称算子。若 $T$ 有下界 $gamma$，则存在自伴扩张 $T_F$（Friedrichs 扩张），它保持下界 $gamma$ 且 $T_F subset T^dagger$；$T$ 本质自伴当且仅当 $T_F = overline(T)$。若 $H$ 为复 Hilbert 空间且 $T$ 闭，则
$ D(T^dagger) = D(T) plus.o K_+(T) plus.o K_-(T), quad K_+(T) = op("ker")(T^dagger - i I), quad K_-(T) = op("ker")(T^dagger + i I), $
该分解在图内积下正交且唯一；$T$ 自伴当且仅当两个亏子空间均为零。两个亏指数相等当且仅当 $K_+(T)$ 与 $K_-(T)$ 酉同构。]
#proof[Friedrichs 扩张由能量内积下的完备化给出，其自伴性归结为实位移 $T_F - (gamma - 1) I$ 的满射性；von Neumann 公式则是图内积 $chevron.l u, v chevron.r_T = chevron.l u, v chevron.r + chevron.l T^dagger u, T^dagger v chevron.r$ 下对 $D(T^dagger)$ 的正交分解。]

对半有界对称算子，$T$ 本质自伴当且仅当对某个实数 $mu < gamma$，位移 $T - mu I$ 的值域稠密，也当且仅当 $T^dagger$ 没有特征值 $mu$ 的非零特征向量；本质自伴算子的自伴扩张唯一，即其闭化。亏指数为 $(1,1)$ 时，全部自伴扩张由单位圆上的参数给出。

#corollary[典型算子][在 $L^2(mu)$ 上取极大定义域的乘法算子 $M_phi f = phi f$ 稠定且闭，其伴随为 $M_(overline(phi))$；当 $phi$ 几乎处处为实值时自伴，此时其谱为 $phi$ 的闭本质值域，预解式为乘以 $(z - phi)^(-1)$。序列空间上的对角算子有相应的结论。]

例：一维谐振子 $H = -dif^2/dif x^2 + x^2$ 在 Hermite 基下对角化，特征值为 $2j + 1$，故自伴，四分之一周期演化等于空间反射乘一个相位。欧氏 Laplace 算子由 Fourier 变换化为乘以 $-4 pi^2 norm(xi)^2$，自伴、谱为 $(-infinity, 0]$ 且纯绝对连续。径向 Bessel 算子 $h_0(sigma) = -dif^2/dif r^2 - r^(-1) dif/dif r + sigma r^(-2)$ 在 $L^2((0, infinity), r dif r)$ 上本质自伴当且仅当 $sigma >= 1$，否则亏指数为 $(1,1)$，自伴扩张由一个相位参数给出。闭稠定算子的 Moore–Penrose 伪逆给出最小二乘解中范数最小者，且两次取伪逆回到自身；Weyl 定理断言，两个自伴算子在某公共预解点的预解式之差为紧算子时，它们的非离散谱相同。

== 无条件基的刚性

设 $bb(K)$ 为实数域或复数域，$X$ 为 $bb(K)$ 上的赋范空间，$beta$ 为指标集。$X$ 中的一族向量 $(b_i)_(i in beta)$ 连同双正交泛函 $(b_i^*)_(i in beta)$ 称为无条件基，如果每个 $x in X$ 有唯一展开 $x = sum_i b_i^*(x) b_i$，且该级数无条件收敛、有限集坐标投影 $P_A$ 的范数被常数 $K$ 一致控制。基称为归一化的，如果 $norm(b_i) = 1$；称为半归一化的，如果存在 $0 < delta <= norm(b_i) <= M$。双正交性给出 $1 <= norm(b_i) norm(b_i^*) <= K$，而由 $norm(b_i) norm(b_i^*) = norm(P_(lr(\{i\})))$ 可读出投影常数。归一化、半归一化、等价与对称性对拓扑线性同构、对角重标与直和封闭；无条件基与任意重排等价，因此半归一化常可由归一化替代。

#definition[等价、置换等价与唯一性][
设 $(b_i)$ 与 $(c_i)$ 分别是 $X$、$Y$ 中以 $beta$ 为指标的无条件基。若存在拓扑线性同构 $T : X -> Y$ 使 $T b_i = c_i$ 对一切 $i$ 成立，则称两基等价；若指标先经一个双射重排后两基等价，则称置换等价。以 $beta$ 为指标的归一化无条件基称为唯一的，如果任意两个这样的基等价；称为置换唯一的，如果它们置换等价。当 $X$ 有归一化的对称无条件基时，这两种唯一性彼此等价。
]

Hilbert 空间的情形最为直接，其关键是 Rademacher 平均。

#theorem[Köthe–Toeplitz 刚性定理][
设 $H$ 为实或复 Hilbert 空间，$(b_i)_(i in beta)$ 为 $H$ 的半归一化无条件基。则坐标映射 $x mapsto (b_i^*(x))_(i in beta)$ 是 $H$ 到 $l^2(beta, bb(K))$ 的拓扑线性同构。特别地，$H$ 的任意两个以 $beta$ 为指标的半归一化无条件基彼此等价，从而 $H$ 与 $l^2(beta, bb(K))$ 有置换唯一的归一化无条件基。
]

#proof[
对任意有限集 $A$ 以随机符号 $epsilon_i = plus.minus 1$ 平均二阶矩，由投影的一致界得到 Bessel 型估计 $sum_(i in A) abs(b_i^*(x))^2 norm(b_i)^2 <= (2 K norm(x))^2$ 以及反向的合成估计 $norm(sum_(i in A) a_i b_i)^2 <= (2 K)^2 sum_(i in A) abs(a_i)^2 norm(b_i)^2$。半归一化把这些估计化为 $l^2$ 的坐标估计，故坐标算子及其逆均连续。
]

$l^1$ 与 $C_0$ 的情形需要更精细的度量结构。

#theorem[$l^1$ 与 $C_0$ 的刚性定理][
设 $beta$ 为离散指标集，$X$ 为 $l^1(beta, bb(K))$ 或 $C_0(beta, bb(K))$。则 $X$ 的每个以 $beta$ 为指标的半归一化无条件基都与标准单位坐标基等价；因而 $X$ 有唯一的、也是置换唯一的归一化无条件基。
]

#proof[
对 $l^1$，利用其 Rademacher 余型 $2$（最佳常数为 $sqrt(2)$）与 Grothendieck 双正交乘子不等式，可得坐标族的 $l^1$ 可和性及一致范数估计，再由合成算子与分析算子的复合得到值域可补的投影，从而构造坐标同构。对 $C_0$，下界 $delta <= norm(b_i)$ 保证坐标族沿余有限滤子趋于零，而对偶恒等式 $C_0(gamma)^* tilde.eq l^1(gamma)$ 把结论转移回 $l^1$ 的情形。
]

#corollary[经典三元组的刚性][
若赋范空间 $X$ 与 $C_0(beta, bb(K))$、$l^1(beta, bb(K))$ 或 $l^2(beta, bb(K))$ 之一拓扑线性同构，则 $X$ 有以 $beta$ 为指标的置换唯一的归一化无条件基。
]

刚性并非普遍成立。

#example[唯一性的失效][
在 $1 <= p < q < infinity$ 时，$l^p(bb(N)) times l^q(bb(N))$ 虽有归一化无条件基，却不满足唯一性；一般地，两个拓扑线性不同构的空间的直和给出非对称的交织基。$l^4(bb(N), bb(R))$ 有两个不置换等价的归一化无条件基，其构造是把逐层二进块 $l^2_(k+1)$ 以 $l^4$ 方式拼成 Pełczyński 分解，再由 Rademacher 嵌入与投影转移。唯一性一旦成立，每个归一化无条件基必为对称基。
]

支撑上述结论的还有一批一般工具：Pitt 紧性定理说明 $l^q -> l^p$（$1 <= p < q$）与 $C_0 -> l^p$ 的连续线性算子皆紧，Bessaga–Pełczyński 抽取保证含无条件基的 Banach 空间的每个无穷维闭子空间含无条件基本序列，James 定理则把无界完备性与收缩性缺失分别转化为 $l^1$ 与 $C_0$ 的可补拷贝。同一框架可延伸到准赋范空间，并用于多圆盘 Hardy 空间 $H_p(bb(T)^d)$（$0 < p < 1$）中的解析小波基。

== 复单位球上的全纯函数空间

设 $bb(B)_n = lr(\{ z in bb(C)^n | norm(z) < 1 \})$ 为 $bb(C)^n$ 中的开欧氏单位球。它是开、凸、连通且单连通的，因此其上处处不为零的全纯函数 $f$ 都有全纯对数 $g$，使 $exp(g(z)) = f(z)$；在原点处规定 $g(0) = log f(0)$ 之后，这样的 $g$ 唯一。对实数 $t$ 令 $f^t(z) = exp(t g(z))$，则 $norm(f^t(z)) = norm(f(z))^t$，且指数满足加法律。

对全纯函数 $f$ 定义径向导数 $R f(z) = D f(z)(z) = sum_j z_j partial_j f(z)$。它保持全纯性并满足 Leibniz 法则；迭代 $m$ 次后，单项式 $z^alpha$ 是特征函数，特征值为 $abs(alpha)^m$，故 $R^m$ 把第 $alpha$ 个 Taylor 系数乘以 $abs(alpha)^m$。

#definition[加权 Bergman 测度][
设 $s > -1$，$dif v$ 为 $bb(B)_n$ 上归一化的欧氏体积测度，其总质量为 $1$。称
$ dif v_s (z) = (1 - norm(z)^2)^s dif v(z) $
为 $bb(B)_n$ 上的加权 Bergman 测度。它是有限测度，并且每个非空开子集都有正测度，因而在 $bb(B)_n$ 上连续且几乎处处相等的两个函数必处处相等。
]

对多重指标 $alpha$ 记 $z^alpha = product_j z_j^(alpha_j)$，$abs(alpha) = sum_j alpha_j$。直接积分给出精确的单项式矩
$ integral_(bb(B)_n) norm(z^alpha)^2 dif v_s (z) = mu_alpha, quad mu_alpha = frac(n! product_j alpha_j!, Gamma(n + abs(alpha) + s + 1)) Gamma(s + 1), $
并且不同的单项式彼此正交；未归一化的欧氏体积为 $pi^n / n!$。

#theorem[加权 Parseval 恒等式][
设 $f$ 在 $bb(B)_n$ 上全纯，以 $c_alpha$ 记它在原点的多重 Taylor 系数，则
$ integral_(bb(B)_n) norm(f(z))^2 dif v_s (z) = sum_alpha mu_alpha abs(c_alpha)^2. $
特别地，$f$ 平方可积当且仅当右端有限；对平方可积的全纯函数 $f, g$（系数分别为 $c_alpha, d_alpha$）还有
$ integral_(bb(B)_n) f(z) overline(g(z)) dif v_s (z) = sum_alpha mu_alpha c_alpha overline(d_alpha). $
]
#proof[
按齐次次数展开 $f$ 的 Taylor 级数，它在 $bb(B)_n$ 上逐点收敛。由单项式矩公式，不同多重指标的单项式在 $L^2(v_s)$ 中正交，故各齐次部分和的平方范数恰为相应的有限和；令次数趋于无穷并用单调收敛定理即得。内积公式由极化得到。
]

#definition[加权 Bergman 空间与 Besov–Dirichlet 空间][
设 $s > -1$。加权 Bergman 空间 $L^2_a(bb(B)_n, v_s)$ 是 $L^2(v_s)$ 中具有全纯代表的等价类构成的闭子空间，其范数与内积由积分给出。给定 $m in bb(N)$，Besov–Dirichlet 空间 $cal(H)_(m,s)(bb(B)_n)$ 是 $bb(C) times L^2(v_s)$ 中由
$ lr(( h(0), R^m h )) $
（其中 $h$ 为 $bb(B)_n$ 上的全纯函数）构成的闭子空间，其范数为
$ norm(h)^2_(m,s) = abs(h(0))^2 + integral_(bb(B)_n) norm(R^m h(z))^2 dif v_s (z). $
]

由 Parseval 恒等式，$cal(H)_(m,s)$ 的范数也可写成 Taylor 系数的加权和，权重为 $1_(alpha = 0) + abs(alpha)^(2m) mu_alpha$。两个空间都是再生核 Hilbert 空间：$L^2_a$ 中的点值泛函满足 $abs(h(z)) <= K(z, z)^(1/2) norm(h)$，而 $cal(H)_(m,s)$ 中有 $abs(h(0)) <= norm(h)$ 与 $norm(R^m h)_(L^2) <= norm(h)$。若两个全纯函数在原点取值相同，且其 $m$ 阶径向导数关于 $v_s$ 几乎处处相等，则它们在 $bb(B)_n$ 上处处相等。

#theorem[乘子的范数控制][
设 $cal(H)$ 是 $X$ 上的复值再生核 Hilbert 空间，$f$ 是它的乘子，即对每个 $h in cal(H)$，逐点乘积 $f h$ 仍属于 $cal(H)$。若在每点 $w in X$ 处都存在 $cal(H)$ 中在该点不取零的函数，则乘法算子 $M_f$（$M_f h = f h$）是有界线性算子，并且
$ abs(f(w)) <= norm(M_f) quad (w in X). $
]
#proof[
在 $w$ 处的再生核向量是 $M_f$ 的伴随算子的特征向量，特征值为 $overline(f(w))$；它非零，故 $abs(f(w)) <= norm(M_f^*) = norm(M_f)$。
]

乘子在逐点运算下构成含单位元的复代数：常值函数以及乘子的和、差、数乘、积与自然数幂都是乘子；当常值函数 $1$ 属于 $cal(H)$ 时，每个乘子本身也属于 $cal(H)$。单项式（特别地，坐标函数）是 $cal(H)_(m,s)$ 的乘子。

#definition[Drury–Arveson 空间][
令 $omega_alpha = frac(product_j alpha_j!, abs(alpha)!)$。Drury–Arveson 空间 $H^2_n$ 由 $bb(B)_n$ 上可写成 $h(z) = sum_alpha c_alpha z^alpha$ 且
$ norm(h)^2_(H^2_n) = sum_alpha omega_alpha abs(c_alpha)^2 < infinity $
的全纯函数构成。其再生核为
$ K(z, w) = frac(1, 1 - chevron.l w thin z chevron.r), $
即级数 $sum_alpha omega_alpha^(-1) z^alpha overline(w^alpha)$ 在 $bb(B)_n times bb(B)_n$ 上绝对收敛于它。
]

#theorem[范数等价][
设 $m_0, k_0 in bb(N)$ 满足 $1 <= m_0$ 与 $2 m_0 = n + k_0$，并令 $mu_alpha$ 取 $s = k_0$。则 $H^2_n$ 与 $cal(H)_(m_0, k_0)(bb(B)_n)$ 是同一个函数空间，且
$ frac(1, sqrt(n! k_0!)) norm(h)_(m_0, k_0) <= norm(h)_(H^2_n) <= sqrt(frac((2 m_0 + 1)!, n! k_0!)) norm(h)_(m_0, k_0). $
因此恒等映射是这两个空间之间的连续线性同胚。
]
#proof[
由两个空间各自的 Parseval 恒等式，只需逐项比较权重。阶乘比 $frac(d^p d!, (d + p)!)$ 的上界 $1$ 与下界 $frac(1, (p + 1)!)$ 给出
$ frac(n! k_0!, (2 m_0 + 1)!) omega_alpha <= 1_(alpha = 0) + abs(alpha)^(2 m_0) mu_alpha <= n! k_0! omega_alpha, $
对 $alpha$ 求和即得。
]

作为推论，一个函数是 $H^2_n$ 的乘子当且仅当它是 $cal(H)_(m_0, k_0)$ 的乘子；坐标函数在 $H^2_n$ 上给出的乘子算子的范数恰为 $1$。对每个维数 $n$ 都存在满足 $1 <= m_0$ 与 $2 m_0 = n + k_0$ 的参数。零维情形须单独处理：此时权重恰为 $H^2_0$ 权重的两倍，相应常数为 $1 / sqrt(2)$ 与 $1$。

== 单位圆盘上的单叶函数理论

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。记 $cal(A)$ 为 $bb(D)$ 上全纯并满足 $f(0) = 0$、$f'(0) = 1$ 的函数类，$cal(S)$ 为其中的单叶函数类；对 $f in cal(A)$，以 $a_n = f^((n))(0) / n!$ 表示它在原点的 Taylor 系数。

#definition[基本函数类][
$cal(P)$ 为 $bb(D)$ 上满足 $p(0) = 1$ 且 $op("Re") p(z) > 0$ 的全纯函数类，$Omega$ 为满足 $omega(0) = 0$ 且 $abs(omega(z)) <= abs(z)$ 的全纯函数类。若存在 $omega in Omega$ 使 $F(z) = G(omega(z))$ 在 $bb(D)$ 上成立，则称 $F$ 从属于 $G$，记作 $F prec G$。凸函数类由 $op("Re")(1 + z f''(z) / f'(z)) > 0$ 刻画；把右端分别换成 $alpha$ 与 $mu$，便得到 $alpha$ 阶星形函数类与 $mu$ 阶凸函数类，其中星形情形的条件为 $op("Re")(z f'(z) / f(z)) > alpha$。近凸函数是指存在凸函数 $g$ 使 $op("Re")(f'(z) / g'(z)) > 0$ 的函数。
]

#lemma[Jack 引理与 Dieudonné 不等式][
设 $q$ 在包含闭圆盘 $lr([ abs(z) <= r ])$ 的开集上全纯，$q(0) = 0$，且 $abs(q)$ 在圆周 $abs(z) = r$ 上某点 $z_0$ 处取非零最大值。则存在实数 $k$ 使
$ z_0 q'(z_0) = k q(z_0) , $
特别地 $abs(q(z_0)) <= r abs(q'(z_0))$。对任意 $omega in Omega$ 与 $z in bb(D)$，还有
$ abs(z omega'(z) - omega(z)) <= frac(abs(z)^2 - abs(omega(z))^2, 1 - abs(z)^2) , $
且等号在 $omega(z) = z^2$ 的径向上成立。
]
#proof[在最大值点处对 $q$ 作边界分析，可得 $z_0 q'(z_0)$ 与 $q(z_0)$ 同向；第二个不等式由 Schwarz–Pick 引理作用于 $omega$ 后整理而得。]

#theorem[微分从属原理][
设 $h$ 为 $bb(D)$ 上的凸单叶函数，$h(0) = 1$，$eta != 0$，且 $op("Re")(eta h(z) + mu) > 0$。设 $p$ 在 $bb(D)$ 上全纯，$p(0) = 1$，并且
$ p(z) + frac(z p'(z), eta p(z) + mu) prec h(z) . $
则 $p prec q$，其中 $q$ 是 Briot–Bouquet 方程
$ q(z) + frac(z q'(z), eta q(z) + mu) = h(z) $
在 $bb(D)$ 上的全纯解。该解存在且唯一，并可写成指数核的积分表示。对含二阶导数的微分算子 $psi(p(z), z p'(z), z^2 p''(z), z)$，在相应的边界容许条件下结论同样成立。
]
#proof[在 $p$ 首次越出 $q(bb(D))$ 的接触点处应用 Jack 引理，此时微分表达式落入 $h(bb(D))$ 的补集，与边界容许条件矛盾。解的存在唯一性由积分表示与系数递推给出。]

#theorem[Study 凸性判别][
设 $F$ 在 $bb(D)$ 上全纯且 $F'(z) != 0$。则 $F(bb(D))$ 为凸集，当且仅当 $F$ 在 $bb(D)$ 上单射并且
$ op("Re")(1 + frac(z F''(z), F'(z))) > 0 , quad z in bb(D) . $
单射性本身不足以保证像为凸集：$z mapsto (1 + z)^2$ 在 $bb(D)$ 上单射，但像不是凸集。
]
#proof[正向由各同心子圆盘像的凸性及支撑半平面不等式取极限得到；反向把凸像的支撑条件局部化到每个子圆盘，再令半径趋于 $1$。]

#theorem[Grunsky 系数与 Faber–Grunsky 恒等式][
设 $f in cal(S)$，令
$ L_f(t, z) = log frac(f(t) - f(z), t - z) , quad L_f(0, 0) = 0 . $
则 $L_f$ 在 $bb(D) times bb(D)$ 上联合全纯，关于 $(t, z)$ 对称，并且
$ L_f(t, z) = sum_(p, q >= 0) omega_(p, q)(f) t^p z^q , quad omega_(p, q)(f) = omega_(q, p)(f) . $
若
$ frac(1, f(z)) = frac(1, z) + sum_(k >= 0) c_k z^k , $
则 $c_0 = -a_2$、$c_1 = a_2^2 - a_3$，且 $c_k = -omega_(1, k)$ 对一切 $k$ 成立；更一般地，以 $1/f$ 代入 Faber–Grunsky 生成函数所得展开的系数恰为 $-m omega_(m, q)$。
]
#proof[差商在双圆盘上无零点，其对数可由沿径向的差商导数积分显式构造，由此得到联合全纯性与对称性；把 $1/f$ 的 Laurent 展开代入生成函数并比较系数即得两个恒等式。]

#corollary[系数估计][
对 $f in cal(S)$ 有 $abs(a_3 - a_2^2) <= 1$，等号在 Koebe 函数处取得。对 $p in cal(P)$ 有
$ abs(frac(p''(0), 2) - frac(p'(0)^2, 2)) <= 2 - frac(abs(p'(0))^2, 2) , $
而 $cal(P)$ 的前四阶系数可由闭单位圆盘中的参数逐阶表示，相应的一阶、二阶与三阶极值函数由这些参数唯一确定。对 $alpha$ 阶星形函数，
$ abs(a_n) <= product_(k=2)^n frac(k - 2 alpha, k - 1) , $
且存在一个函数在所有阶上同时取等号。
]
#proof[第一个不等式由 Grunsky 列平方和估计与 $omega_(1,1) = a_3 - a_2^2$ 得到；星形函数的界则由圆周上的 Parseval 恒等式与从属乘积的系数不等式推出。]

这些类之间由积分算子与组合算子相互连接。Mocanu 的 $alpha$-凸组合算子
$ (1 - alpha) frac(z f'(z), f(z)) + alpha (1 + frac(z f''(z), f'(z))) $
保持全纯性，其第二、三阶系数分别为 $(1 + alpha) a_2$ 与 $2 (1 + 2 alpha) a_3 - (1 + 3 alpha) a_2^2$。广义 Bernardi 积分算子
$ (sigma + 1) integral_0^1 u^(sigma - 1) f(u z) dif u $
在 $sigma > -1$ 时保持 $cal(A)$，并满足一阶微分递推。Bazilevič 类由星形函数 $g$、Carathéodory 函数 $p$ 与径向积分核生成，该核满足一阶 Euler 微分方程；星形函数类与凸函数类都是 Bazilevič 类的特例，而 Bazilevič 类中的函数都是单叶函数，近凸函数亦然。圆盘星形条件 $abs(z f'(z) / f(z) - 1) < lambda$ 在 $lambda <= 1$ 时保证单叶性，并给出 $abs(a_2) <= lambda$；其凸性对应物给出 $abs(a_2) <= lambda / 2$。在圆盘内具有单极点 $p in (0, 1)$ 的凹单叶函数，其系数具有精确的上界；极点在原点、像的补集为凸集的亚纯单叶函数则满足 $op("Re")(-(1 + z F''(z) / F'(z))) >= 0$。

== 单叶函数论的基本函数类与系数估计

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，$overline(bb(D))$ 为其闭包。记 $f(z) = sum_(n >= 0) a_n z^n$ 为函数在原点的 Taylor 展开。

#definition[基本函数类][
若 $f$ 在 $bb(D)$ 上全纯、$f(0) = 0$ 且 $f'(0) = 1$，则称 $f$ 为规范化解析函数，其类记作 $cal(A)$；$cal(A)$ 中在 $bb(D)$ 上单射的函数称为单叶函数，其类记作 $cal(S)$。若 $omega$ 在 $bb(D)$ 上全纯、$omega(0) = 0$ 且 $abs(omega(z)) <= 1$，则称 $omega$ 为 Schwarz 映射，其类记作 $Omega$。若 $p$ 在 $bb(D)$ 上全纯、$p(0) = 1$ 且 $op("Re") p(z) > 0$，则称 $p$ 为规范化 Carathéodory 函数，其类记作 $cal(P)$。
]

若存在 $omega in Omega$ 使 $f(z) = g(omega(z))$，则称 $f$ 从属于 $g$。从属关系是本节多数积分均值估计的来源，其起点是下述高阶 Schwarz 引理。

#lemma[高阶 Schwarz 引理][
设 $omega in Omega$ 且 $omega^((k))(0) = 0$ 对一切 $k < n$ 成立，则对所有 $z in bb(D)$ 有 $abs(omega(z)) <= abs(z)^n$。
]
#proof[对 $omega(z)/z^k$ 反复应用极大模原理并在 $k < n$ 上归纳；精确消失阶的版本给出同一结论，并说明消失阶是唯一的。]

边界上的导数估计由 Jack 引理及其高阶形式给出：若 $omega$ 在圆盘 $abs(z) < R$ 上全纯、在原点消失到 $m$ 阶，且 $abs(omega)$ 在闭圆盘 $abs(z) <= r$ 上的最大值于边界点 $z_0$ 取得，则 $z_0 omega'(z_0)/omega(z_0)$ 为实数且不小于 $m$。把它与 $op("Re") p > 0$ 的条件结合，即得 Nunokawa 引理，它控制 $p(z_0) != 0$ 时 $z_0 p'(z_0)/p(z_0)$ 的取值。

#theorem[Grunsky 不等式][
设 $f in cal(S)$，$omega_(p q)$ 为 $f$ 的 Grunsky 系数。则对任意 $M >= 1$ 与 $x_p in bb(C)$（$1 <= p <= M$），
$ sum_(q=1)^infinity q abs( sum_(p=1)^M omega_(p q) x_p )^2 <= sum_(p=1)^M abs(x_p)^2 / p $
并且当 $sum_(p >= 1) abs(x_p)^2 / p < infinity$ 时，相应的无穷二次型收敛并满足同一不等式。特别地，$sum_(q >= 1) q abs(omega_(p q))^2 <= 1/p$。
]
#proof[把 Grunsky 核与有限 Faber 多项式测试函数作内积，用带绕数权的有向面积公式与 Parseval 恒等式把二次型写成非负面积；再令 $M -> infinity$ 得到无穷形式。]

对 $f in cal(S)$ 可取奇平方根提升 $h in cal(S)$，使 $h(z)^2 = f(z^2)$。奇函数的偶数阶 Taylor 系数以及 $p + q$ 为奇数的 Grunsky 系数都消失，于是上述不等式化为只含奇数指标的形式，其低阶截断给出 $abs(omega_(1 1))^2 + 3 abs(omega_(1 3))^2 + 5 abs(omega_(1 5))^2 + 7 abs(omega_(1 7))^2 <= 1$。Lebedev 的关系式把 $f$ 的系数与 $h$ 的 Grunsky 系数联系起来，例如 $a_2(f) = 2 omega_(1 1)(h)$，$a_4(f) = 2 omega_(3 3)(h) + 8 omega_(1 1)(h) omega_(1 3)(h) + 10/3 omega_(1 1)(h)^3$，高阶关系式具有同样的多项式形式。

#theorem[从属原理的积分均值不等式][
设 $f$ 从属于 $g$。则对 $0 < r < 1$ 有圆周均方不等式
$ 1/(2 pi) integral_0^(2 pi) abs(f(r e^(i theta)))^2 dif theta <= 1/(2 pi) integral_0^(2 pi) abs(g(r e^(i theta)))^2 dif theta $
若 $g$ 在闭圆盘上无零点，则对任意 $r > 0$ 有相应的 $L^r$ 积分均值不等式。对 Taylor 系数还有 $sum_(k=0)^n abs(a_k(f))^2 <= sum_(k=0)^n abs(a_k(g))^2$。
]
#proof[先对闭圆盘上连续、圆盘内全纯的函数建立 Poisson–Herglotz 平方模优超，再用径向极限过渡到一般情形；系数不等式由圆周均方恒等式逐次截断得到。]

优超关系是更一般的乘法形式：若 $f = psi g$，其中 $psi$ 全纯且模不超过 $1$，则 $abs(f(z)) <= abs(g(z))$；MacGregor 定理断言，当 $g(0) = 0$ 且 $r <= sqrt(2) - 1$ 时有 $sup_(abs(z) <= r) abs(f'(z)) <= sup_(abs(z) <= r) abs(g'(z))$，而半径 $sqrt(2) - 1$ 是精确的。线性微分从属方面，Hallenbeck–Ruscheweyh 变换 $q(z) = sum_(n >= 0) mu/(mu + n) a_n z^n$（$op("Re") mu >= 0$，$mu != 0$）满足 $q + mu^(-1) z q' = h$；当 $h$ 凸且单叶时 $q$ 仍凸且单叶，并且它是所有满足 $phi + mu^(-1) z phi'$ 从属于 $h$ 的全纯解的最佳控制。

#theorem[单叶函数的系数估计][
对 $f in cal(S)$ 有 $abs(a_n) <= n$（$n >= 1$），而旋转 Koebe 函数 $k_theta(z) = z/(1 - e^(i theta) z)^2$ 满足 $a_(n+1)(k_theta) = (n+1) e^(i n theta)$，故界是精确的。此外有 $abs(a_2 a_4 - a_3^2) <= 15/11$ 与 $abs(a_3 a_5 - a_4^2) <= 3$；当 $a_2 = 0$ 时后一界改进为 $2$，并有 $abs(a_5) <= 3/4 + 1/sqrt(7)$。
]
#proof[第一部分是 de Branges 定理的系数形式。其余各界由 Gronwall 面积定理作用于外部反演 $g(zeta) = 1/f(1/zeta)$ 及其奇平方根提升所得到的有限项面积不等式，再配合平方和估计推出。]

对数系数 $gamma_n$ 定义为 $(1/2) log (f(z)/z)$ 的第 $n$ 个 Taylor 系数，其低阶显式公式为 $gamma_1 = a_2/2$、$gamma_3 = (a_4 - a_2 a_3 + a_2^3/3)/2$，Koebe 函数则满足 $gamma_n = 1/n$。相应的对数 Hankel 行列式为 $H_(2,1)(F_f/2) = (a_2^4 - 12 a_3^2 + 12 a_2 a_4)/48$，并在旋转 $f_theta(z) = e^(-i theta) f(e^(i theta) z)$ 下按 $e^(4 i theta)$ 变换。局部逆函数的系数为 $A_2 = -a_2$、$A_4 = 5 a_2 a_3 - 5 a_2^3 - a_4$，其三阶 Hankel 行列式有显式公式，Koebe 函数的相应值为 $1$。

#theorem[二次圆盘泛函的精确值][
对实数 $a, b, c$ 令 $Y(a, b, c) = max_(abs(z) <= 1) (abs(a + b z + c z^2) + 1 - abs(z)^2)$。则最大值在闭单位圆盘上取到，且当 $0 <= a c$ 时
$ Y(a, b, c) = cases(abs(a) + abs(b) + abs(c) & "若" 2(1 - abs(c)) <= abs(b), 1 + abs(a) + b^2/(4(1 - abs(c))) & "若" abs(b) < 2(1 - abs(c))) $
当 $a c < 0$ 时，$Y(a, b, c)$ 由另一分段公式给出，其中用到按 $abs(c)(abs(b) + 4 abs(a)) <= abs(a b)$、$abs(a b) <= abs(c)(abs(b) - 4 abs(a))$ 与其余情形分别取 $abs(a) + abs(b) - abs(c)$、$-abs(a) + abs(b) + abs(c)$ 与 $(abs(a) + abs(c)) sqrt(1 - b^2/(4 a c))$ 的辅助量。
]
#proof[把极值点分为边界与内部两类：边界上由三角不等式给出系数绝对值之和，内部临界点给出二次型的极值；两类的分界恰为 $abs(b) = 2(1 - abs(c))$，而符号条件 $0 <= a c$ 保证候选值的大小关系一致。]

该泛函在同时取负与把 $b$ 换成 $-b$ 时不变，并且 $1 + abs(a) <= Y(a, b, c)$；开圆盘上的上确界与闭圆盘上的相同。符号条件不可去：$(a, b, c) = (1, 2, -1)$ 满足边界型条件，但 $Y(1, 2, -1) < abs(1) + abs(2) + abs(-1)$。具体算例为 $Y(1/2, 1, 1/4) = 11/6$（在 $z = 2/3$ 取到）、$Y(1, 1, 1) = 3$ 与 $Y(-2, 3, 1/4) = 19/4$。

凸性与星形性方面，解析凸类由 $f' != 0$ 与 $op("Re")(1 + z f''(z)/f'(z)) > 0$ 定义，其中函数均单叶且像为凸集；Marx–Strohhäcker 定理给出凸类含于阶为 $1/2$ 的星形类。Ma–Minda 类用从属条件 $1 + z f''/f'$ 从属于给定函数 $Phi$ 来定义，并由 $Phi$ 与 Carathéodory 函数复合所得的一阶微分方程实现；Alexander 积分变换 $I[f](z) = integral_0^z f(t)/t dif t$ 在两类之间起转换作用，其 Taylor 系数为 $a_n/n$。旋转有界转向函数类满足精确的系数界 $abs(a_n) <= 2(1 - beta)/n$（$n >= 2$），极值由对数函数给出。Carathéodory 类则由 Leverenz 的 Hermite 二次型条件刻画；阶为 $rho$ 的类通过仿射变换归约到 $cal(P)$，Pinchuk–Padmanabhan 类恰由两个 Carathéodory 函数的线性组合刻画。Schwarz 类的二阶系数界为 $abs(c_2) <= 1 - abs(c_1)^2$，三阶系数由 Prokhorov–Szynal 在相应参数区域内的不等式控制。Maclaurin 部分和的实部下界由 Silverman 定理给出，其条件为高阶系数绝对值之和受 $1/K$ 控制。

== 上半空间上的 Carleson 空间与 de la Vallée-Poussin 强求和

设 $E$ 为 $n$ 维实内积空间，$n >= 1$，体积测度记为 $mu$，上半空间 $E times (0, infinity)$ 中的点记为 $(x, t)$。函数 $u$ 称为上半空间上的调和函数，若它关于 $(x, t)$ 调和；称为热型函数，若它二阶连续可微且 $partial_t u = Delta_x u$。两种梯度满足勾股分解 $norm(nabla_(x, t) u)^2 = norm(nabla_x u)^2 + (partial_t u)^2$。Poisson 核
$ P_t(x) = Gamma((n + 1) / 2) pi^(-(n + 1) / 2) t (norm(x)^2 + t^2)^(-(n + 1) / 2) $
在 $t > 0$ 时总质量为 $1$，由此定义 Poisson 延拓 $e^(-t sqrt(-Delta)) f(x) = integral_E P_t(x - y) f(y) dif y$，并以热核 $K_t$ 定义热延拓 $e^(t Delta) f(x) = integral_E K_t(x - y) f(y) dif y$。

#definition[平方 Campanato 空间与 $Q_beta$ 空间][
设 $f$ 在 $E$ 上局部可积，$B = B(x_0, r)$ 为球，$f_B$ 为 $f$ 在 $B$ 上的平均。令
$ norm(f)_(cal(L)_(2, n + 2 alpha))^2 = op("sup")_(x_0, r > 0) r^(-(n + 2 alpha)) integral_B abs(f(x) - f_B)^2 dif x $，
$ norm(f)_(Q_beta)^2 = op("sup")_(x_0, r > 0) r^(2 beta - n) integral_B integral_B abs(f(x) - f(y))^2 norm(x - y)^(-(n + 2 beta)) dif y dif x $。
半范数有限的局部可积函数分别构成 $cal(L)_(2, n + 2 alpha)(E)$ 与 $Q_beta(E)$。
]

#theorem[Campanato 空间的刻划][
开球与闭球给出同一半范数，半范数为零的局部可积函数几乎处处为常数。对 $alpha > 0$，$f in cal(L)_(2, n + 2 alpha)(E)$ 当且仅当它几乎处处等于一个整体 $alpha$-Hölder 函数；对 $alpha = 0$，$cal(L)_(2, n)(E) = "BMO"(E)$。Morrey 空间连续嵌入其中：$norm(f)_(cal(L)_(2, n + 2 alpha)) <= 2 norm(f)_(cal(M)^(2, n + 2 alpha))$。
]

平方 Campanato 半范数还满足双积分刻划
$ 2 mu(B(0, 1)) norm(f)_(cal(L)_(2, n + 2 alpha))^2 = op("sup")_(x_0, r > 0) r^(-2(n + alpha)) integral_B integral_B abs(f(x) - f(y))^2 dif y dif x $
与伸缩律 $norm(x |-> f(c x))_(cal(L)_(2, n + 2 alpha)) = c^alpha norm(f)_(cal(L)_(2, n + 2 alpha))$，$c > 0$。当 $n + 2 alpha < 0$ 时该空间只含几乎处处常值的函数；而在 $0 <= n + 2 alpha$ 时，对 $alpha, beta in (-1, 1)$、$alpha != beta$，存在属于 $cal(L)_(2, n + 2 alpha)$ 而不属于 $cal(L)_(2, n + 2 beta)$ 的函数。

#definition[Carleson 空间、Bloch 空间与 Kato 空间][
设 $u$ 为上半空间上的函数，$alpha in bb(R)$。调和与热型 Bloch 半范数为
$ norm(u)_("HB") = op("sup")_(x, t > 0) t norm(nabla_(x, t) u(x, t)), quad norm(u)_("CB") = op("sup")_(x, t > 0) sqrt(t) norm(nabla_x u(x, t)) $；
Carleson 半范数为
$ norm(u)_(H^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^r norm(nabla_(x, t) u(x, t))^2 t dif t dif x $，
$ norm(u)_(cal(H)^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^r norm(nabla_(x, t) u(x, t))^2 t^(1 + 2 alpha) dif t dif x $，
$ norm(u)_(T^(alpha, 2))^2 = op("sup")_(x_0, r > 0) r^(-(2 alpha + n)) integral_B integral_0^(r^2) norm(nabla_x u(x, t))^2 dif t dif x $。
调和函数中相应半范数有限者构成 $H^(alpha, 2)$、$cal(H)^(alpha, 2)$ 与 $"HB"$；热型函数中相应半范数有限者构成 $T^(alpha, 2)$ 与 $"CB"$。对初值 $f$，热型齐次 Besov 半范数为 $op("sup")_(x, t > 0) sqrt(t) abs(e^(t Delta) f(x))$；Kato 解空间 $X_(n + 2 alpha, T)$ 的半范数由 $op("sup")_(x, 0 < t < T) sqrt(t) abs(u(x, t))$ 与 $op("sup")_(x_0, 0 < r < sqrt(T)) r^(-(2 alpha + n)) integral_0^(r^2) integral_B abs(u(y, t))^2 dif y dif t$ 之和给出。
]

调和 Carleson 空间具有如下结构性质。对调和函数 $u$ 及任意 $x_0 in E$、$t_0 > 0$，有内部梯度估计 $norm(nabla_(x, t) u(x_0, t_0)) <= C(E, alpha) t_0^(alpha - 1) norm(u)_(H^(alpha, 2))$，它来自 $nabla u$ 的调和性与实心球的平均值性质。沿双曲路径的振荡估计将近场 $norm(x - x_0) <= t$ 与远场 $norm(x - x_0) > t$ 分开：远场在 $alpha > 0$ 时给出幂次增长，在 $alpha = 0$ 时给出 $A(1 + 2 log(norm(x - x_0) / t))$。当 $alpha < 1$ 时竖直平移稳定，即 $norm((x, t) |-> u(x, t + delta))_(H^(alpha, 2)) <= C(E, alpha) norm(u)_(H^(alpha, 2))$，常数与 $delta > 0$ 无关。各向同性伸缩给出精确等式 $norm((x, t) |-> u(lambda x, lambda t))_(H^(alpha, 2)) = lambda^alpha norm(u)_(H^(alpha, 2))$，而 $cal(H)^(alpha, 2)$ 与 $"HB"$ 的半范数在伸缩下不变；又 $gamma <= alpha$ 时 $norm(u)_(cal(H)^(alpha, 2)) <= norm(u)_(cal(H)^(gamma, 2))$，并且对每个 $beta > 0$ 有 $cal(H)^(beta, 2) = "HB"$。

Poisson 核满足半群律 $P_t * P_s = P_(t + s)$ 与 Fourier 变换公式 $cal(F) P_t(xi) = e^(-2 pi t norm(xi))$，并可由热核经 Bochner 从属得到，其导数具有相应的衰减估计。若 $f$ 满足尾部条件 $integral_E (1 + norm(y))^(-(n + 1)) abs(f(y)) dif y < infinity$，则其 Poisson 延拓在上半空间上调和且可微，并在几乎处处的 Lebesgue 点 $x$ 满足 $e^(-t sqrt(-Delta)) f(x) -> f(x)$（$t -> 0^+$）；对 $f in cal(L)_(2, n + 2 alpha)$、$alpha < 1$，该尾部条件由二进球平均的望远镜求和得到。$Q_beta$ 空间在伸缩下不变，对 $beta >= 0$ 连续嵌入 $cal(L)_(2, n)$，且 $beta_1 <= beta_2$ 时 $Q_(beta_2)(E) subset Q_(beta_1)(E)$。

#theorem[从 $Q_beta$ 到 Carleson 空间的嵌入][
设 $beta in (0, 1)$。存在只依赖于 $E$ 与 $beta$ 的常数 $C$，使每个 $f in Q_beta(E)$ 的 Poisson 延拓满足
$ norm(e^(-t sqrt(-Delta)) f)_(cal(H)^(-beta, 2)) <= C norm(f)_(Q_beta) $。
]

#proof[将 Carleson 积分按 $t$ 与 $norm(y - x_0)$ 的大小分解：近场部分由 $Q_beta$ 半范数的双积分定义控制，远场部分由 Poisson 核的球外环域估计与 $integral_0^infinity t^(-beta) (d + t)^(-(n + 1 + beta)) dif t <= K d^(-(n + 2 beta))$ 控制，最后对球半径取上确界。]

反向估计所需的准备是一维竖直 Hardy 不等式
$ integral_0^R r^(-(1 + 2 beta)) (integral_0^r g(s) dif s)^2 dif r <= 1 / beta^2 integral_0^R g(s)^2 s^(1 - 2 beta) dif s $
以及球上径向函数的极坐标公式。

#definition[广义 de la Vallée-Poussin 权与强求和空间][
设 $lambda : bb(N) -> bb(R)$ 满足 $lambda_0 = 1$、单调不减、相邻两项之差不超过 $1$ 且 $lambda_k -> infinity$，称其为广义 de la Vallée-Poussin 权。令指标块 $I_k = lr(\{ j <= k | k - lambda_k + 1 <= j \})$，并对赋范交换群中的序列 $x = (x_j)$ 定义向量平均与绝对平均 $sigma_k(x) = lambda_k^(-1) sum_(j in I_k) x_j$ 与 $tau_k(x) = lambda_k^(-1) sum_(j in I_k) norm(x_j)$。若 $tau_k(x) -> 0$，记 $x in lr([V, lambda])_0$；若存在 $l$ 使 $x - l in lr([V, lambda])_0$，记 $x in lr([V, lambda])$；若 $(tau_k(x))$ 有界，记 $x in lr([V, lambda])_infinity$。取 $lambda_k = k + 1$ 得 Cesàro 权，其零空间即 Maddox 的 $w_0$。
]

这些空间对加法与数乘封闭，强极限在赋范交换群中唯一，常值序列的绝对平均趋于其范数，块上的点态收敛蕴含绝对平均的相应收敛。在任意实赋范域上，上述包含关系均为严格：$w_0$ 真包含于 $w$，$w$ 真包含于 $w_infinity$，且存在不属于 $w_infinity$ 的序列。

== 变指数 Lebesgue 空间与极大算子

设 $(alpha, mu)$ 为测度空间，$E$ 为赋范空间。指数 $p : alpha -> bb(R)$ 称为在 $(alpha, mu)$ 上有界，若它几乎处处可测，且存在 $1 <= p_min <= p_max < infinity$ 使 $p(x) in [p_min, p_max]$ 几乎处处成立；在非零测度空间上，$p$ 的本性下确界与本性上确界是这类界中最优的一对。若 $p_min > 1$，则逐点共轭指数 $p'(x) = p(x) / (p(x) - 1)$ 仍是有界指数，其本性下确界等于 $p_max / (p_max - 1)$；当 $p_max < q$ 时，混合指数 $p(x) q / (q - p(x))$ 也如此。

#definition[变指数 Lebesgue 空间][
对 $u : alpha -> E$ 定义模
$ rho_(p(dot.c))(u) = integral norm(u(x))^(p(x)) dif mu(x) $
与 Luxemburg 半范数
$ norm(u)_(L^(p(dot.c))) = inf lr(\{ r > 0 | rho_(p(dot.c))(u / r) <= 1 \}) . $
若 $u$ 几乎处处强可测且 $norm(u)_(L^(p(dot.c))) < infinity$，则称 $u in L^(p(dot.c))(mu; E)$；这时模 $rho_(p(dot.c))(u)$ 有限，等价地，函数 $norm(u(x))^(p(x))$ 可积。
]

模与范数的精确比较来自经典的 Young 不等式及其带参数的变形
$ Phi Psi^(p-1) <= frac(Phi^p, p epsilon^(p-1)) + frac(p - 1, p) epsilon Psi^p , $
其中等号当且仅当 $Phi = epsilon Psi$。若 $norm(u)_(L^(p(dot.c))) <= 1$，则
$ norm(u)_(L^(p(dot.c)))^(p_max) <= rho_(p(dot.c))(u) <= norm(u)_(L^(p(dot.c)))^(p_min) , $
而 $norm(u)_(L^(p(dot.c))) >= 1$ 时上下界互换；特别地，范数小于、等于、大于 $1$ 分别等价于模小于、等于、大于 $1$，且模收敛等价于范数收敛。

#theorem[Banach 空间结构][
设 $p$ 为有界指数，$E$ 为 Banach 空间。则 $L^(p(dot.c))(mu; E)$ 在 Luxemburg 范数下是完备的赋范空间；若 $E$ 是赋范域上的向量空间，则它也是赋范向量空间。常指数 $p equiv c >= 1$ 时，其范数与通常的 $L^c$ 范数一致。
]
#proof[三角不等式来自模的凸性，而凸性由逐点 Young 不等式积分得到。完备性按 Riesz–Fischer 方式证明：从 Cauchy 列中取出快速收敛的子列，使差分之和的模有限，由单调收敛定理得到几乎处处极限，再用模与范数的比较验证范数收敛。]

#proposition[广义 Hölder 不等式][
设 $p$ 为有界指数且 $p_min > 1$，$u in L^(p(dot.c))(mu)$，$v in L^(p'(dot.c))(mu)$。则 $u v$ 可积，且
$ integral norm(u(x) v(x)) dif mu(x) <= (1 + 1 / p_min - 1 / p_max) norm(u)_(L^(p(dot.c))) norm(v)_(L^(p'(dot.c))) . $
若 $p_max < q$，则 $L^(p(dot.c))$ 与 $L^(q)$ 中函数的乘积属于 $L^(tilde(p)(dot.c))$，其范数被两个因子的范数之积的常数倍控制。
]
#proof[逐点应用 Young 不等式并积分，再按两个因子的范数是否不超过 $1$ 分情形，使用范数不超过 $1$ 当且仅当模不超过 $1$ 这一刻画。]

在 $bb(R)^n$ 上，轴平行闭立方体 $Q$ 由中心与正边长决定，其 Lebesgue 测度等于边长的 $n$ 次方。记 $q_-(E) = inf_(x in E) q(x)$，$q_- = q_-(bb(R)^n)$。

#definition[指数类与极大算子][
设 $q$ 为 $bb(R)^n$ 上的 Borel 可测函数。若 $q_- > 0$ 且 $q$ 有上界，则称 $q in cal(P)_0(bb(R)^n)$；若此外 $q_- >= 1$，则记 $q in cal(P)(bb(R)^n)$。对非负函数 $g$ 定义非中心 Hardy–Littlewood 极大算子
$ M g(x) = sup_(x in Q) frac(1, abs(Q)) integral_Q g(y) dif y . $
若存在常数 $C > 0$ 使 $norm(M g)_(L^(q(dot.c))) <= C norm(g)_(L^(q(dot.c)))$ 对所有 $g in L^(q(dot.c))(bb(R)^n)$ 成立，则称 $q in cal(B)(bb(R)^n)$。
]

称 $p$ 在 $bb(R)^n$ 上全局对数 Hölder 连续，若存在 $C > 0$ 使 $abs(p(x) - p(y)) <= C / (- log norm(x - y))$ 对 $0 < norm(x - y) <= 1 / 2$ 成立，并且存在 $p_infinity$ 使 $abs(p(x) - p_infinity) <= C / log(e + norm(x))$ 对一切 $x$ 成立；后一条件等价于 Nekvinda 的两点衰减条件。此类指数连续，且对逐点共轭、混合指数、除以正数与倒数平移封闭。

#theorem[极大算子的有界性][
设 $p in cal(P)(bb(R)^n)$ 全局对数 Hölder 连续。则 $p in cal(B)(bb(R)^n)$，即 $M$ 在 $L^(p(dot.c))(bb(R)^n)$ 上有界；$M$ 在 $L^(p'(dot.c))(bb(R)^n)$ 上同样有界。
]
#proof[对数 Hölder 条件把 $p(x)$ 与 $p(y)$ 的差用 $(e + norm(y))^(-N)$ 形式的因子控制，于是常指数的强 $L^s$ 极大不等式（$1 < s < infinity$）与弱 $(1, 1)$ 型不等式可经指数的幂次伸缩与共轭运算拼接起来，得到所需的估计。]

端点是尖锐的：常指数 $c > 1$ 在任意维数下都属于 $cal(B)(bb(R)^n)$，而常指数 $1$ 不属于 $cal(B)$；径向指数 $p(x) = 2 + norm(x)$ 无上界，其共轭指数的下确界退化为 $1$。对测度有限的可测集 $S$，若 $a <= p(x) <= b$ 在 $S$ 上成立，则示性函数 $chi_S$ 的范数夹在 $min(mu(S)^(1/a), mu(S)^(1/b))$ 与 $max(mu(S)^(1/a), mu(S)^(1/b))$ 之间。

在区域 $E subset bb(R)^n$ 上，指数可取值于 $[0, infinity]$，共轭由 $q' = (1 - q^(-1))^(-1)$ 给出；模在指数有限的部分取积分，在指数为 $infinity$ 的部分取本性上确界。所得模是凸的并满足 Fatou 引理，Luxemburg 范数满足三角不等式与忠实性，范数不超过 $1$ 当且仅当模不超过 $1$；相应地有 Hölder 不等式
$ integral_E abs(f(x) g(x)) dif x <= 4 norm(f)_(L^(p(dot.c))(E)) norm(g)_(L^(p'(dot.c))(E)) . $
当 $1 < p_-(E) <= p_+(E) < infinity$ 时，$abs(f)^(p(dot.c) - 1)$ 属于 $L^(p'(dot.c))(E)$ 当且仅当 $f$ 属于 $L^(p(dot.c))(E)$，并且控制收敛定理对模与范数同时成立。

#corollary[一致凸性与自反性][
设 $1 < p_-(E) <= p_+(E) < infinity$。则 $L^(p(dot.c))(E)$ 是一致凸的自反 Banach 空间；配对 $g |-> (f |-> integral_E f(x) g(x) dif x)$ 给出 $L^(p'(dot.c))(E)$ 到 $L^(p(dot.c))(E)$ 的连续对偶中的线性算子，其算子范数不超过 $4 norm(g)$。
]
#proof[一致凸性由逐点 Clarkson 不等式的积分形式得到，自反性随后由一致凸性推出。]

最后，设 $Omega subset bb(R)^n$ 为有限测度的开集，$p in cal(P)(bb(R)^n)$。变指数 Sobolev 空间 $W^(1,p(dot.c))(Omega)$ 由 $W^(1,1)(Omega)$ 中函数值与弱梯度都属于 $L^(p(dot.c))(Omega)$ 的元素组成，$W_0^(1,p(dot.c))(Omega)$ 是光滑紧支函数像的闭包；当 $p_- >= 2$ 时，二者分别连续嵌入 $H^1(Omega)$ 与 $H_0^1(Omega)$。此外，$p(dot.c)$-Laplace 通量 $J_(p(x))(f(x))$ 随 $f in L^(p(dot.c))(Omega)$ 而属于 $L^(p'(dot.c))(Omega)$，相应的模能量 $integral_Omega norm(nu(x))^(p(x)) / p(x) dif x$ 是凸的，其 Gâteaux 导数由该通量给出。

== 变分分析的基本原理

设 $X$ 为实赋范空间，$Phi : X -> bb(R)$ 在开集 $D subset X$ 上局部 Lipschitz。

#definition[Clarke 广义梯度][$Phi$ 在点 $x$ 沿方向 $u$ 的广义方向导数是差商的上极限
$ Phi^0 (x; u) = limsup_(w -> x, t -> 0^+) frac(Phi(w + t u) - Phi(w), t) $;
广义梯度 $partial_C Phi(x)$ 是由所有满足 $zeta(u) <= Phi^0 (x; u)$（对一切 $u in X$）的连续线性泛函 $zeta$ 构成的集合。]

#theorem[Clarke 广义梯度的结构][若 $Phi$ 在开集 $D$ 上局部 Lipschitz，$x in D$，则 $partial_C Phi(x)$ 非空、闭、凸且有界，且
$ Phi^0 (x; u) = max lr(\{ zeta(u) | zeta in partial_C Phi(x) \}) $;
又若线段 $lr([x, y]) subset D$ 且 $x != y$，则存在 $tau in (0, 1)$ 与 $zeta in partial_C Phi(x + tau (y - x))$，使 $Phi(y) - Phi(x) = zeta(y - x)$。]

#proof[方向导数关于方向正齐次、次可加且连续，Hahn–Banach 定理给出支撑泛函；中值结论由沿线段的辅助函数与弱紧性得到。]

绝对值函数在 $0$ 处的广义梯度是 $[-1, 1]$，$C^1$ 函数的广义梯度退化为单点集；广义方向导数关于 $(x, u)$ 联合上半连续但一般不连续。对有限维纤维上的积分泛函 $J(y) = integral j(x, y(x)) dif mu$，有 Aubin–Clarke 不等式 $J^0 (y; z) <= integral (j_x)^0 (y(x); z(x)) dif mu$。

与逐点加法对偶的是下确界卷积 $inf_y (f(y) + g(x - y))$：它的严格上图是两个严格上图的 Minkowski 和，凸性随之保持；Fenchel 共轭把下确界卷积化为共轭的逐点相加，精确分解处次微分等于两个次微分的交。

#theorem[Moreau–Yosida 正则化][设 $H$ 为实 Hilbert 空间，$Phi : H -> overline(bb(R))$ 适当、下半连续且实上图凸，$tau > 0$。则每个 $x in H$ 有唯一的邻近点 $P_tau Phi(x)$，包络 $e_tau Phi$ 在 $H$ 上连续可微，梯度为 $tau^(-1) (x - P_tau Phi(x))$；并且
$ x = P_tau Phi(x) + tau P_(tau^(-1)) Phi^* (tau^(-1) x) $,
其中 $Phi^*$ 为 $Phi$ 的 Fenchel 共轭。]

#proof[平行四边形恒等式给出邻近点的存在唯一性与非扩张性，二次下界给出包络的光滑性；分解由共轭与次微分的对偶性得到。]

当 $tau -> 0^+$ 时，$e_tau Phi(x)$ 在有效域上单调下降到 $Phi(x)$，在其外趋于正无穷，同时 $P_tau Phi(x) -> x$。Brézis 链式法则断言：若曲线 $x$ 绝对连续且 $Phi(x(t))$ 有限，则复合函数绝对连续，且几乎处处有 $(dif Phi(x(t))) / (dif t) = lr(chevron.l x'(t), xi(t) chevron.r)$，其中 $xi(t) in partial Phi(x(t))$。

#theorem[Tonelli 直接方法][设 $E$ 为自反实赋范空间，$C subset E$ 非空且序列弱闭，$Phi$ 在 $C$ 上序列弱下半连续。若 $C$ 有界或 $Phi$ 在 $C$ 上范数强制，则 $Phi$ 在 $C$ 上达到下确界；若 $Phi$ 严格凸，则极小点唯一。]

#proof[取极小化序列，由强制性得有界，Eberlein–Šmulian 定理给出弱收敛子列，再由弱下半连续性取极限。]

凸且范数下半连续的泛函由 Mazur 定理自动序列弱下半连续，范数闭凸集序列弱闭；二次增长使极小化序列依范数收敛到唯一极小点。Ekeland 原理给出定量版本：完备度量空间中，$epsilon$-极小点附近存在严格极小点，距离不超过 $sqrt(epsilon)$；由此得到斜率趋于零的极小化序列，在光滑 Banach 空间上即 Palais–Smale 序列，而完备性恰是 Ekeland 原理、Caristi 不动点定理与 Takahashi 定理成立的充要条件。山路定理断言：若 $C^1$ 泛函在某球面上有严格障碍，则在山路水平上存在 Palais–Smale 序列，该水平满足 Palais–Smale 条件时被达到。

泛函列的稳定性由 Mosco 收敛刻画：它要求弱收敛序列满足下极限不等式，并存在依范数收敛的恢复序列；它蕴含范数 $Gamma$-收敛，有限维时二者等价。自反空间上一致强制的 Mosco 收敛泛函列的极小值收敛且极限达到下确界，Moreau–Yosida 包络逐点收敛、邻近点强收敛。Lions 集中紧性引理则把非负可积函数列按质量分为消失、紧性与二分三种情形。

#theorem[变分不等式的可解性][设 $V$ 为完备实内积空间，$K subset V$ 非空闭凸，$B$ 为 $V$ 上的强制连续双线性形式。则对每个连续线性泛函 $ell$，变分不等式 $u in K$，$ell(v - u) <= B(u, v - u)$（$v in K$）有唯一解；当 $B$ 对称时，这等价于在 $K$ 上极小化 Dirichlet 能量。]

更一般地，设 $A$ 为自反空间上取值于对偶的半连续单调算子；Browder–Minty 定理给出相应变分不等式的存在性，Minty 引理把解刻画为对一切 $v in K$ 有 $0 <= (A v - ell)(v - u)$，严格单调性给出唯一性，强制性与伪单调性给出满射性。

变分法从 Du Bois-Reymond 引理开始：Hilbert 空间中 $C^1$ 曲线的作用量对固定端点变分驻定，蕴含积分形式的 Euler–Lagrange 方程与自由端点的自然边界条件，联合凸性保证驻定性即全局极小。全导数给出零 Lagrange 量：一维时 $B(q, t) v + C(q, t)$ 为零 Lagrange 量当且仅当 $partial_2 B = partial_1 C$，高阶情形 Euler–Lagrange 算子零化一切全散度。Herglotz 作用量的一阶变分给出广义 Euler–Lagrange 方程，二阶变分经指数规范变换化为自伴 Jacobi 算子；Sturm–Liouville 二次型在第一共轭点之前正定，并给出 Wirtinger 不等式与 Rayleigh–Ritz 下界。自然力学 Lagrange 量的二次 Killing 张量与相容势函数给出守恒荷，取度量本身即得能量守恒。

函数空间上，Nemytskii 算子在 $L^(q_1) -> L^(q_2)$ 增长条件下范数连续，积分泛函、加权 $L^q$ 幂泛函与 $p$-Dirichlet 能量在 $1 < p < infinity$ 时连续 Fréchet 可微；闭非负对称二次型在稠密定义域上生成对称压缩半群。有限秩密度矩阵的 Hartree–Fock 能量有精确的二次展开，Müller–Hartree–Fock 交换能隙由动能与迹控制。

#theorem[原子能量的变分原理与半经典上界][对任意自旋重数 $q >= 1$ 与核电荷 $Z$，中性原子的量子基态能量不超过在全部容许单粒子密度矩阵上取的中性 Hartree–Fock 基态能量；对固定 $q$ 与任意 $epsilon > 0$，当 $Z$ 充分大时
$ E_"HF" (q, Z) <= (q/2)^(2/3) Z^(7/3) (e_"TF" + epsilon) $。]

== 变分分析：基本引理、变分不等式与变分谱

光滑试验函数是变分法的基石：对任意 $a < b$ 存在支集紧含于 $(a, b)$、在中点取 $1$ 的光滑函数，也有在 $0$ 附近恒为 $1$、远处为零的偶截断。

#lemma[变分基本引理][
  设 $a < b$。若 $g$ 在 $[a, b]$ 上连续，且对一切支集紧含于 $(a, b)$ 的光滑函数 $phi$ 都有
  $ integral_a^b g(t) phi(t) dif t = 0 $，
  则 $g$ 在 $[a, b]$ 上恒为零；若 $g$ 仅可积，则 $g = 0$ 几乎处处。
]

#proof[以光滑隆起函数在任意内点附近逼近点质量，再由连续性取极限。]

矩形与时空区域上有相应版本，并可分离出边界项。

第二差分 $ Delta_f (x, y; t) = f(t x + (1 - t) y) - t f(x) - (1 - t) f(y) $ 刻画凸性偏差：它关于函数加性、齐次，并在端点交换与权重互补下对称。

#theorem[二阶变分比原理][
  设 $a < b$，$f, g$ 在 $[a, b]$ 上连续、在 $(a, b)$ 上二阶可微，且 $g''$ 在 $(a, b)$ 上保号且不为零。若对一切 $s in (a, b)$ 有 $f''(s) / g''(s) <= C$，则对任意不同的 $x, y in [a, b]$ 与 $t in (0, 1)$ 有
  $ (Delta_f (x, y; t)) / (Delta_g (x, y; t)) <= C $；
  对 $x, y, t$ 取上确界即得 $f'' / g''$ 的上确界。若 $f', g'$ 在 $t_0$ 处可微且 $g''(t_0) != 0$，则对称中点处的比值当 $delta -> 0$ 时趋于 $f''(t_0) / g''(t_0)$。
]

#proof[二阶 Cauchy 中值定理把两个第二差分写成同一中间点处的二阶导数之比，再利用 $g''$ 的保号性比较。]

取 $f = t^2$、$g = t^4$，则 $f'' / g''$ 在 $0$ 附近无界，故有界性假设不可省。

极小化问题并不总是良定的。取容许类为 $[-1, 1]$ 上满足 $u(-1) = a$、$u(1) = b$ 的 $C^1$ 函数。

#example[Weierstrass 反例][
  令 $E(u) = integral_(-1)^1 (x u'(x))^2 dif x$。当 $a != b$ 时每个容许函数都有 $E(u) > 0$，但
  $ u_epsilon (x) = (a + b) / 2 + (b - a) / (2 op("arctan")(1 / epsilon)) op("arctan")(x / epsilon) $
  是容许的，且 $E(u_epsilon) -> 0$。故下确界为 $0$ 而不被取到；不带权的能量则在仿射插值函数上取到唯一极小。
]

正则化可恢复良定性。设 $H$ 为实 Hilbert 空间，$f$ 凸连续。Tikhonov 泛函 $f(x) + (epsilon / 2) norm(x)^2$ 的唯一极小点 $x_epsilon$ 满足 $ - epsilon x_epsilon in partial f(x_epsilon) $，可微时即梯度方程；若有全局极小点，则最小模极小点唯一，$x_epsilon$ 依范数收敛于它。

#theorem[伪单调变分不等式的适定性][
  设 $Y$ 为自反实赋范空间，$E subset Y$ 非空闭凸，$A : Y -> Y^*$ 有界、强制且 Brézis 伪单调，$phi : Y -> bb(R)$ 凸且下半连续，$g in Y^*$。则存在 $u in E$ 使
  $ g(z - u) <= (A u)(z - u) + phi(z) - phi(u) quad (z in E) $；
  若 $A$ 是 $m$-强单调的且 $m > 0$，则解唯一。
]

#proof[以仿射下界与自反空间中的序列式 Kakutani–Fan–Glicksberg 不动点定理得存在性，Minty 引理给出解的等价刻画，强单调性给出唯一性。]

闭凸集的常值序列按 Mosco 意义收敛，故 Mosco 扰动下解强收敛。特别地，有界 Lipschitz 区域上的无摩擦 Signorini 接触问题写成 $H^1$ 中闭凸锥上的变分不等式，由 Korn 不等式与混合边值强制性得到解的存在唯一性。

非光滑临界点理论处理 $cal(F) = phi + psi$，其中 $phi$ 为 $C^1$，$psi$ 真、凸且下半连续：Szulkin 极小原理断言局部极小点是临界点，鞍点定理在有限维投影的球上给出鞍点水平处的临界点。Hilbert 球的约束理论中，Lagrange 乘子使导数之差的范数等于切空间上的算子范数，Ekeland 形变引理与增广的 Palais–Smale 定理给出近似临界点。Taylor 型模型函数理论给出度量空间上的对应版本。

设 $V$、$H$ 为实 Hilbert 空间，$E$ 为 $V$ 上连续对称非负双线性型，$J : V -> H$ 连续线性，满足移位强制性 $alpha norm(u)^2 <= E(u, u) + norm(J u)^2$ 且 $J$ 紧。计数函数 $N(x; E, J)$ 定义为使 $E(u, u) <= x norm(J u)^2$ 在其上成立的有限维子空间的维数上确界。

#theorem[Dirichlet–Neumann 夹逼][
  在上述假设下，$N(x; E, J)$ 等于不超过 $x$ 的变分特征值个数（计重数），特征值非负且趋于无穷；限制到子空间不会增大计数函数，若子空间余维数有限，则计数函数至多增加该余维数；有限直和上计数函数相加。
]

#proof[由紧算子的谱定理与 Courant–Fischer 极小极大刻画，计数函数与特征基上的重数计数一致；子空间上的极小极大问题给出比较。]

变动 Hilbert 空间序列 $(H_n)$ 依 Kuwae–Shioya 方式收敛到 $H$，即存在稠密核与等距嵌入 $Phi_n$；弱收敛序列范数一致有界，范数关于弱极限下半连续，可分时有弱收敛子列。

#theorem[Kuwae–Shioya 等价定理][
  设 $H$ 可分，闭非负对称二次型 $Q_n$ 定义在 $H_n$ 上，$Q$ 定义在 $H$ 上，且形式定义域稠密。则下列条件等价：$Q_n$ 按 Mosco 意义收敛于 $Q$；预解式在每个 $alpha > 0$ 处强收敛；预解式在某个 $alpha_0 > 0$ 处强收敛；相应的对称压缩半群在每个 $t > 0$ 处强收敛。
]

#proof[预解式的 Neumann 展开把单点强收敛传播到所有正参数；Mosco 收敛与预解式强收敛的互推依靠稠密核上的逼近与下半连续性；半群部分用 Trotter–Kato 型论证。]

最后是原子能量的变分原理。多体构型空间上的积分由 Fubini 恒等式按坐标分解；由光滑紧支自旋轨道构造的 Slater 行列式光滑、紧支、反对称且 $L^2$ 归一，正交归一的 $W^(1,2)$ 轨道族可在 Hartree–Fock 能量意义下被光滑紧支轨道逼近，并可在无穷远处补足到 $Z$ 个轨道。Slater–Condon 恒等式把原子 Hamiltonian 在 Slater 行列式上的期望值等同于其秩 $N$ 投影的 Hartree–Fock 能量，给出基态能量的 Rayleigh–Ritz 上界。结合半经典上界、带稳定性的相空间下界与 Thomas–Fermi 能量的标度及尾部质量估计，Siedentop 定理给出：对固定自旋重数 $q$，中性原子的 Müller 基态能量与 Hartree–Fock 基态能量相差 $o(Z)$。

== Vilenkin 群上的调和分析

#definition[Vilenkin 群与区间][
设 $m = (m_k)_(k in bb(N))$ 为一列整数且 $m_k >= 2$，并令
$ G_m = product_(k in bb(N)) bb(Z)_(m_k) $，
其中 $bb(Z)_(m_k)$ 是模 $m_k$ 的剩余类群；$G_m$ 取乘积拓扑与逐坐标加法。混合进制的位值由 $M_0 = 1$、$M_(k+1) = m_k M_k$ 给出，$n$ 的第 $k$ 位数字为 $n_k = floor(n / M_k) - m_k floor(n / M_(k+1))$。$G_m$ 上赋以归一化 Haar 概率测度 $mu$，即各坐标上均匀计数测度的乘积。对 $x in G_m$，$n$ 阶区间 $I_n(x)$ 是由前 $n$ 个坐标与 $x$ 相同的元素组成的集合，并记 $I_n = I_n(0)$。
]

这些区间既开又闭，构成 $G_m$ 的拓扑基，且 $mu(I_n(x)) = M_n^(-1)$、$I_n(x) = x + I_n$。余集 $G_m without I_M$ 分解为互不相交的壳层 $I_t without I_(t+1)$，每个壳层又可按两个坐标同时跳变或单个坐标跳变进一步细分；这一分解是后面尾估计的基础。

#theorem[特征系与条件期望][
设 $r_k(x) = exp(2 pi upright("i") x_k / m_k)$，$psi_n = product_k r_k^(n_k)$。则 $(psi_n)_(n in bb(N))$ 是 $L^2(G_m, mu)$ 的标准正交基。对可积函数 $f$，其关于由 $n$ 阶区间生成的 $sigma$-代数的条件期望几乎处处等于区间平均 $M_n integral_(I_n(x)) f dif mu$，也等于第 $M_n$ 阶 Fourier 部分和 $S_(M_n) f(x)$；因而 $(S_(M_n) f)_(n in bb(N))$ 构成鞅。
]

#proof[
特征的正交性由各坐标上单位根的正交关系逐坐标积分得到；只依赖有限个坐标的函数在 $L^2$ 中稠密，故特征系完备。条件期望的等式则由 $psi_i$（$i < M_n$）在 $n$ 阶区间上取常值、且这些特征张成该 $sigma$-代数上可测函数的 $L^2$ 闭包推出。
]

#theorem[Fejér 核的一致可积性][
设 $D_n = sum_(k < n) psi_k$，$K_n = (1/n) sum_(k < n) D_k$，并令 $sigma_n f = f * K_n$。若 $m_k <= B$ 对所有 $k$ 成立，则存在只依赖 $B$ 的常数 $C$，使 $integral_(G_m) norm(K_n) dif mu <= C$ 对一切 $n$ 成立；特别地，$sigma_n$ 在 $L^infinity(G_m)$ 与 $L^1(G_m)$ 上一致有界。
]

#proof[
把 $n K_n$ 按 $n$ 的混合进制展开分块，每一块由某个 $K_(M_A)$ 控制。在 $I_A$ 上 $K_(M_A)$ 取常值，在壳层 $I_t without I_(t+1)$ 上由 Gát 公式显式给出；结合 $x_t != 0$ 时 $norm(1 - r_t(x)) >= 4 / B$ 的弦长下界逐层积分，即得只依赖 $B$ 的界。
]

#theorem[Lebesgue 常数][
令 $L_n = integral_(G_m) norm(D_n) dif mu $。则 $L_(M_k) = 1$，$n >= 1$ 时 $L_n >= 1$，并且存在绝对常数 $C$ 与 $c > 0$，使 $L_n <= C log n$（$n >= 2$）以及 $c log n <= (1/n) sum_(k=1)^n L_k <= C log n$。
]

#proof[
把柱面上的积分化为一维循环 Dirichlet 核在 $bb(Z)_(m_j)$ 上的平均，再用单位根的几何和估计得上界；下界则来自对两个坐标同时跳变的壳层的估计。
]

在 Walsh–Paley 情形 $m_k = 2$ 有更精确的刻画：若 $V(n)$ 是 $n$ 的二进制展开中的数位变差，则 $V(n) / 4 <= L_n <= V(n)$，且 $(sum_(k=1)^n V(k)) / (n log n) -> 1 / (2 log 2)$。

对关于上述 $sigma$-代数序列的鞅 $f = (f_n)_(n in bb(N))$，令 $f^*(x) = sup_n norm(f_n(x))$，并定义 $norm(f)_(H_p) = (integral_(G_m) (f^*)^p dif mu)^(1/p)$；使此量有限的鞅构成鞅 Hardy 空间 $H_p(G_m)$。可积函数 $a$ 称为 $p$-原子，若它支集含于某个 Vilenkin 区间 $I$、在 $I$ 上积分为零且 $norm(a)_infinity <= mu(I)^(-1/p)$；常数函数 $1$ 也列为原子。

#theorem[原子分解][
设 $2 <= m_k <= B$，$0 < p <= 1$。则 $f in H_p(G_m)$ 当且仅当存在 $p$-原子 $a_j$ 与系数 $mu_j$，使 $f$ 由级数 $sum_j mu_j a_j$ 的区间平均鞅给出，且 $sum_j norm(mu_j)^p < infinity$；此时该系数和的 $p$ 次根与 $norm(f)_(H_p)$ 以只依赖 $p$ 与 $B$ 的常数相互控制。若 $f$ 取实值，则原子可以取为实值函数。
]

#proof[
充分性由单个原子的极大函数估计与 $p <= 1$ 时的次可加性得到。必要性用停时 $nu_k(x) = inf lr(\{ n : exists y in I_n(x), norm(S_(M_(n+1)) f(y)) > 2^k \})$ 逐层截断，把每一层写成有限个柱面常值函数的组合，再把它们分解为原子；$m_k$ 的有界性保证常数一致。
]

由此得到 Weisz 的判别法：若 $sigma$-次线性算子 $T$ 在 $L^2$ 上有界，在原子的支集上满足点态控制，在支集外满足适当的尾估计，则 $T$ 从 $H_p(G_m)$ 到 $L_p(G_m)$ 有界。

#corollary[极大 Fejér 算子的弱型估计][
设 $2 <= m_k <= B$，$sigma^* f = sup_(n >= 1) norm(sigma_n f)$。则存在只依赖 $B$ 的常数 $C$，使对任意 $f in H_(1/2)(G_m)$ 与 $t > 0$ 有
$ t^(1/2) mu(lr(\{ x in G_m : sigma^* f(x) > t \})) <= C norm(f)_(H_(1/2)) $。
]

#proof[
先对单个原子利用壳层分解与核的离原点估计得到一致的尾估计，再用原子分解与 $sigma$-次线性性求和。
]

二维乘积群 $G_m times G_m$ 可逐坐标等同于底数为 $m_k^2$ 的 Vilenkin 群，方形柱面随之成为一维区间，因此上述理论有乘积版本：$norm(f)_(H_1) = integral sup_k norm(S_(M_k, M_k) f) dif mu_2$，且 $H_p(G_m times G_m)$ 具有带一致常数的原子分解。

== 黏性解的基本工具与比较原理

设 $E$ 为实内积空间。称连续算子 $F(x, r, p, X)$ 退化椭圆，如果它在对称算子变量上关于 Loewner 序反单调。

#definition[二阶半射][设 $Omega subset E$，$u : E -> bb(R)$，$x in Omega$。$u$ 在 $x$ 处相对于 $Omega$ 的上二阶半射 $J^{2,+}_Omega u(x)$ 由所有满足下述条件的对 $(p, X) in E times cal(L)(E)$ 组成：$X$ 对称，且对每个 $epsilon > 0$，在 $Omega$ 中 $x$ 的某邻域上有
$ u(y) <= u(x) + chevron.l p, y - x chevron.r + frac(1, 2) chevron.l X (y - x), y - x chevron.r + epsilon norm(y - x)^2 . $
其闭包由半射中的元素沿收敛的点列取极限得到；下二阶半射及其闭包由反向不等式定义。]

若 $phi$ 在 $x$ 处从上方切触 $u$ 且二阶连续可微，则 $(nabla phi(x), D^2 phi(x))$ 属于上二阶半射；严格切触要求在 $x$ 之外严格不等。

#theorem[黏性下解的等价刻画][设 $F$ 连续，$u$ 在 $Omega$ 上连续。则下列条件等价：
（1）对每个在 $x$ 处从上方切触 $u$ 的 $C^2$ 函数 $phi$，有 $F(x, u(x), nabla phi(x), D^2 phi(x)) <= 0$；
（2）同一不等式对严格从上方切触的 $C^infinity$ 函数成立；
（3）对每个 $(p, X) in J^{2,+}_Omega u(x)$ 有 $F(x, u(x), p, X) <= 0$；
（4）对每个 $(p, X) in overline(J)^{2,+}_Omega u(x)$ 有同一不等式。
对 $F >= 0$ 与下二阶半射的版本对偶成立。]
#proof[由光滑切触函数的二次近似得到（1）与（3）的等价；严格切触由减去小的严格凸二次项得到；闭包方向由连续性给出。]

Crandall–Lions 稳定性引理断言：若连续函数列 $u_k$ 局部一致收敛到 $u$，而 $phi$ 在 $x_0$ 处严格从上方切触 $u$，则对充分大的 $k$，$u_k$ 在 $x_0$ 附近被 $phi$ 的小扰动从上方切触；下方版本对偶。单调换元则说：若 $psi$ 二阶连续可微且导数为正，则 $psi(u)$ 的上二阶半射拉回后落在 $u$ 的上二阶半射中。

对有上界的 $u$ 与 $epsilon > 0$，二次上卷积
$ u^epsilon(x) = sup_(y in s) lr(( u(y) - frac(1, 2 epsilon) norm(x - y)^2 )) $
在距 $s$ 不超过 $R$ 的集合上是 $R / epsilon$-Lipschitz 的，加上 $frac(1, 2 epsilon) norm(x)^2$ 后凸；其半射可转移为 $u$ 在取到上确界的点处的半射，下卷积由取负对偶定义。Jensen 引理说：若 $u$ 加上 $frac(C, 2) norm(x)^2$ 后凸，则球内使某个线性扰动取得极大值的点集具有正测度。

#lemma[Crandall–Ishii 引理][设 $E$ 有限维，$Omega subset E$ 开，$u, v$ 在 $Omega$ 上连续，$epsilon, r > 0$。若 $(x_0, y_0)$ 是 $u(x) - v(y) - frac(1, 2 epsilon) norm(x - y)^2$ 在 $overline(B)(x_0, r) times overline(B)(y_0, r) subset Omega times Omega$ 上的极大点，则存在对称算子 $X, Y$，使
$ (epsilon^(-1) (x_0 - y_0), X) in overline(J)^{2,+}_Omega u(x_0) , quad (epsilon^(-1) (x_0 - y_0), Y) in overline(J)^{2,-}_Omega v(y_0) , $
并且 $X <= Y$，两者算子范数均不超过 $3 / epsilon$。以任意对称二次型耦合的版本，以及只假设 $u$ 上半连续、$v$ 下半连续的版本同样成立。]
#proof[先用四次项与线性项归一化，使 $(x_0, y_0)$ 成为严格极大点且一阶耦合消失；再对二次上卷积取极大点并应用二阶必要条件，最后令扰动参数趋于零。]

上述条件（1）定义的函数称为 $F(x, u, nabla u, D^2 u) = 0$ 的黏性下解，同时为下解与上解时称为黏性解。两个下解的逐点最大值仍为下解，一族上半连续下解的逐点上确界的上半连续包络仍为下解，上解对偶。结合稳定性与比较原理，Perron 方法给出解的存在性：取介于下解屏障与上解屏障之间的上半连续下解族，其逐点上确界的下半连续包络仍介于两屏障之间。

#theorem[比较原理][设 $Omega$ 为有限维欧氏空间中的有界开集，$F$ 为关于零阶变量单调的退化椭圆算子。若上半连续下解 $u$ 与下半连续上解 $v$ 在边界上满足 $u <= v$，则在 $Omega$ 上 $u <= v$。没有零阶项时改设 $u$ 为严格下解；在一般实 Hilbert 空间上，若 $v$ 是严格的古典上解，结论同样成立。]
#proof[若 $u - v$ 在内部取得正的最大值，则对 $u(x) - v(y) - frac(1, 2 epsilon) norm(x - y)^2$ 作变量加倍，在极大点处应用 Crandall–Ishii 引理，再由退化椭圆性令 $epsilon -> 0$ 得出矛盾。]

一阶理论平行地展开。称 $u$ 为 $F(x, u(x), nabla u(x)) = 0$ 的黏性下解，如果对每个在 $x_0$ 处从上方切触 $u$ 的 $C^1$ 检验函数 $phi$ 有 $F(x_0, u(x_0), nabla phi(x_0)) <= 0$，上解与解对偶定义；$C^1$ 函数是黏性解当且仅当它逐点满足方程。演化方程 $partial_t u + H(x, nabla_x u) = 0$ 用关于 $(t, x)$ 的 $C^1$ 检验函数定义黏性解，非自治与反向形式同样处理，反向问题经时间反演化为正向问题。障碍方程把方程与约束 $u >= g$ 合并为取小值的不等式，在动量线性增长时比较原理与唯一性成立。对不连续函数，用上、下半连续包络分别检验下解与上解条件。最优控制问题中，Bellman 哈密顿量 $H(x, p) = sup_(a in U) (- chevron.l p, f(x, a) chevron.r - L(x, a))$，动态规划的次优与超优条件分别给出下解与上解。

#theorem[有限传播锥比较][设 $F(t, x, r, p)$ 连续，$u$ 与 $v$ 是反向方程 $partial_t w + F(t, x, w, nabla_x w) = 0$ 在 $(t_0, T) times Omega$ 上的连续黏性解。若两者在终端锥底 $overline(B)(x_1, C (T - t_1) + rho)$ 上相同，则在 $(t_1, x_1)$ 处相同；特别地得到全局比较与唯一性，前向演化方程的结论由时间反演得到。]
#proof[以终端值为上界的锥函数作障碍，在其顶点附近作变量加倍论证，得到锥底上的比较，再沿特征速度传播到内部。]

#example[非光滑的黏性解][在实直线上，$u(x) = - norm(x)$ 是方程 $u + sqrt(norm(nabla u)^2 + 1) = - norm(x) + sqrt(2)$ 的黏性解，但不属于 $C^1$；锥函数 $q(x) = 1 - norm(x)$ 是单位球上程函方程 $norm(nabla q) - 1 = 0$ 的黏性解，而 $-q$ 不是上解。]

归一化 $p$-Laplace 射符号在 $q = 0$ 处用最小与最大特征值作上下半连续延拓；按非降序排列的特征值还给出截断 Laplace 算子。对 $infinity$-上调和函数，向下锥比较给出内部梯度界 $norm(nabla u(x_0)) <= u(x_0) / (r - norm(x_0 - c))$；连续函数的黏性凸性在开凸集上与凸性等价。

== 具体冯·诺依曼代数的结构、类型与指标

设 $H$ 为复希尔伯特空间，$M$ 为 $cal(B)(H)$ 中含单位元且对伴随封闭的代数。若 $M$ 等于其双交换子 $M''$，则称 $M$ 为具体冯·诺依曼代数。Kaplansky 密度定理给出这类代数的拓扑刻画：含单位元的 $*$-子代数在强算子拓扑下的闭包就是它的双交换子，而超弱闭包与超强闭包与之相同；特别地，冯·诺依曼代数在超弱拓扑下封闭。冯·诺依曼代数对连续函数演算封闭，因此若 $a in M$ 为正规元，则 $abs(a)$、$a$ 的极分解偏等距以及 $a$ 的每个 Borel 谱投影仍属于 $M$。由此可知 $M$ 中投影的复线性张成在算子范数下稠密于 $M$，并且 $T in M$ 当且仅当 $T$ 与 $M'$ 中的每个投影交换。

#definition[中心与因子][设 $M$ 为具体冯·诺依曼代数。$M$ 的中心是 $Z(M) = M inter M'$。若 $Z(M) = bb(C) 1$，即中心只含标量算子，则称 $M$ 为因子。]

代数与其交换子有相同的中心，故 $M$ 是因子当且仅当 $M'$ 是因子，也当且仅当 $M$ 与 $M'$ 生成的代数是 $cal(B)(H)$；$cal(B)(H)$ 与标量代数都是因子。对向量 $xi in H$，循环子空间 $[M xi]$ 上的正交投影属于 $M'$，于是 $xi$ 对 $M$ 循环当且仅当 $xi$ 对 $M'$ 分离，反之亦然。在有限维情形，$M$ 的单位元可分解为两两正交的中心极小投影之和；在每个中心极小投影之下存在一组空间矩阵单位，因此有限维因子同构于某个 $M_n(bb(C))$。

#definition[投影的比较与维数函数][对 $M$ 中的投影 $p, q$，若 $p q = p$，记作 $p <= q$；若存在 $v in M$ 使 $v^* v = p$ 且 $v v^* = q$，则称 $p$ 与 $q$ Murray–von Neumann 等价，记作 $p tilde.eq q$；若存在投影 $r <= q$ 使 $p tilde.eq r$，则称 $p$ 次优于 $q$。若投影 $p$ 之下与 $p$ 等价的投影只有 $p$ 本身，则称 $p$ 有限；若非零投影 $p$ 之下只有 $0$ 与 $p$ 两个投影，则称 $p$ 极小；没有极小投影的代数称为弥散的。取值于 $[0, infinity]$ 的函数 $D$ 若满足 $D(0) = 0$、对非零投影取正值、对正交投影可加并对等价投影取相同的值，则称为 Murray–von Neumann 维数函数。]

#theorem[因子类型][设 $M$ 非零，且其中心投影只有 $0$ 与 $1$。若维数函数 $D$ 在投影上的取值范围为 $lr(\{0, 1, dots, n\})$，则 $M$ 为 $upright("I")_n$ 型因子；若范围为 $bb(N) union \{infinity\}$，则为 $upright("I")_infinity$ 型；若 $M$ 弥散且范围为 $[0,1]$，则为 $upright("II")_1$ 型；若每个非零投影都无限且范围为 $lr(\{0, infinity\})$，则为 $upright("III")$ 型；介于 $upright("II")_1$ 与 $upright("III")$ 之间的弥散情形称为 $upright("II")_infinity$ 型。矩阵代数 $M_n(bb(C))$ 配以迹是 $upright("I")_n$ 型，而 $cal(B)(ell^2(bb(N)))$ 配以值域维数是 $upright("I")_infinity$ 型。]

#theorem[预对偶与 Sakai 对偶][$M$ 上超弱连续的有界线性泛函构成预对偶 $M_*$，它是 $M$ 的对偶空间中范数闭的子空间。每个 $f in M_*$ 可表为向量级数 $f(x) = sum_(n=0)^infinity chevron.l eta_n, x xi_n chevron.r$，其中 $(xi_n), (eta_n) in ell^2(bb(N), H)$。Sakai 对偶断言 $M_*$ 的对偶等距同构于 $M$ 本身。自伴预对偶 $M_{*, upright("sa")}$ 的正锥范数闭且生成整个空间，其序区间弱紧，范数满足 $0 <= f <= g$ 蕴含 $norm(f) <= norm(g)$。]

正线性泛函超弱连续当且仅当它在两两正交的投影族上完全可加。沿离散迹滤链，Cuculescu 递降投影 $q_k$ 给出非交换弱型 $(1,1)$ 极大不等式 $tau(1 - q_m) <= lambda^(-1) tau(x)$，并由此得到 Calderón–Zygmund 分解。

Jones 基本构造从一个子代数 $N subset M$ 及其上的保迹条件期望出发。设 $E : M -> N$ 为保伴随的条件期望，$e_1$ 为 $M_1$ 中的投影，满足 $e_1 a = a e_1$（$a in N$）与 $e_1 x e_1 = E(x) e_1$（$x in M$）；此时 $op("span")_(bb(C)) (M e_1 M)$ 是 $M_1$ 中不必含单位元的 $*$-子代数，$N = M inter \{e_1\}'$，而对应 $a arrow.r a e_1$ 的映射是 $N$ 到角代数 $e_1 M_1 e_1$ 的同构。若 $M_1$ 上的迹态 $tau_1$ 满足 $tau_1(x e_1) = beta^(-1) tau_1(x)$，则称其为指标参数 $beta$ 的 Markov 迹；正性迫使 $1 <= beta$。

#theorem[下推定理与 Pimsner–Popa 不等式][设 $E_M : M_1 -> M$ 为条件期望且 $E_M(e_1) = beta^(-1) 1$。则对每个 $z in op("span")_(bb(C)) (M e_1 M)$，存在唯一的 $x in M$ 使 $z e_1 = x e_1$，即 $x = beta E_M(z e_1)$。若 $E_N : M -> N$ 具有有限右拟基 $(u_j)$，则指标元 $sum_j u_j u_j^*$ 与拟基的选取无关并且属于 $M$ 的中心；对 $E_N$ 的指标 $beta > 0$，每个 $z in M$ 满足 $beta^(-1) z^* z <= norm(E_N(z z^*)) 1$。]

对离散群 $G$，右正则表示生成的右群代数 $cal(R)(G)$ 与左群代数 $cal(L)(G)$ 互为交换子，故二者相同当且仅当 $G$ 交换。在 $H$ 可分时，Effros–Maréchal 拓扑是第二可数的 Hausdorff 正则空间，因而可度量化；其收敛性可用强 $*$ 下极限与弱算子上极限刻画。

#theorem[超迹与可注入性][设具体冯·诺依曼代数 $M$ 具有迹循环单位向量，$N subset M$ 为子代数。则下列条件等价：$N$ 可注入；$(N, tau)$ 迹可顺从，即存在 $cal(B)(H)$ 上延拓 $tau$ 并与 $N$ 逐元交换的状态；存在 $N$ 的扩展超迹。特别地，交换子代数可注入，可顺从子群生成的群代数可注入，而自由群代数 $L(bb(F)_2)$ 不迹可顺从。]

在 $M_2(bb(C))$ 中，对角代数、对角压缩期望与秩一投影 $e_1 = frac(1,2) mat(delim: "(", 1, 1; 1, 1)$ 构成指标 $2$ 的基本构造；对角压缩是参数 $2$ 的下推期望，归一化迹是参数 $2$ 的 Markov 迹。有限支撑置换群生成的 $L(S_infinity)$ 是近似有限维的可注入 $upright("II")_1$ 型因子。在连续逻辑中，对角代数配以归一化迹具有性质 Gamma，而 $M_2(bb(C))$ 不具有，因此二者不初等等价。

== 涡丝的副法向流与 Hasimoto 变换

设 $L > 0$，记 $bb(T)_L = bb(R) slash (L bb(Z))$。对 $u, v in bb(R)^3$，以 $norm(u)$ 记欧氏范数，以 $u times v$ 记叉积。把 $bb(R)^3$ 逐分量地嵌入 $bb(C)^3$，并对 $N in bb(C)^3$ 逐分量取实部与虚部，记作 $op("Re") N$ 与 $op("Im") N$。称 $N$ 为复标准正交对，如果 $op("Re") N$ 与 $op("Im") N$ 是 $bb(R)^3$ 中互相正交的单位向量；它与单位向量 $T$ 构成右手定向的标准正交标架，如果 $(T, op("Re") N, op("Im") N)$ 是标准正交三元组，并且 $T times op("Re") N = op("Im") N$、$T times op("Im") N = - op("Re") N$。正交变换保持点积与范数，特殊正交变换还与叉积相容：对任意 $Q in "SO"(3)$，有 $(Q u) times (Q v) = Q (u times v)$。复共轭保持复标准正交对。

#definition[Hasimoto 标架方程][
  设 $a in bb(R)$，$psi$ 为时空上的复值函数，$T$ 取值于 $bb(R)^3$，$N$ 取值于 $bb(C)^3$。称 $(T, N)$ 满足 Hasimoto 标架方程，如果在 $t != 0$ 处有
  $ T_x = op("Re")(overline(psi) N), quad N_x = - psi T, $
  以及
  $ T_t = op("Im")(overline(psi_x) N), quad N_t = - i psi_x T - i frac(a^2 - t abs(psi)^2, 2 t) N. $
]

把标架排成矩阵 $F$ 后，上述方程写成 $F_x = F A(psi)$ 与 $F_t = F B(psi, psi_s)$，其中 $A(psi)$、$B(psi, psi_s)$ 是 $frak("so")(3)$ 中的 $3 times 3$ 实矩阵。它们的相容性归结为一条纯代数恒等式，而法平面内的旋转保持切向轴，并使空间矩阵按共轭方式变换；同一套代数还包含 Galilean 推进 $w(t, x) = e^{- i alpha^2 t} u(x - 2 alpha t)$。

#lemma[零曲率恒等式][
  设 $psi$ 满足三次非线性 Schrödinger 方程
  $ i psi_t + psi_(s s) + frac(1, 2) abs(psi)^2 psi = 0. $
  则
  $ A(psi_t) - partial_s B(psi, psi_s) + B(psi, psi_s) A(psi) - A(psi) B(psi, psi_s) = 0. $
]

#proof[将矩阵的各个元素展开，利用 $psi_t$ 的方程与 $abs(psi)^2$ 的乘积法则逐项比较；实部与虚部的等式分别由 $psi$ 的实部和虚部所满足的方程给出。]

周期 Sobolev 空间 $H^s(bb(T)_L, bb(C)^3)$ 中的曲线由 Fourier 系数刻画，实值性等价于 $u_(-n) = overline(u_n)$；当 $s > 1 slash 2$ 时曲线有连续代表，逐点的点积、叉积与数乘都是连续双线性映射，并满足 Leibniz 法则，而叉积还可延拓为 $H^1 times H^0 -> H^0$ 的连续映射。弧长参数化的周期曲线满足 Parseval 型恒等式 $sum_(n in bb(Z)) (2 pi n slash L)^2 norm(u_n)^2 = 1$。分析工具包括一维周期 Gagliardo–Nirenberg 不等式 $norm(u)_(L^infinity)^2 <= 2 norm(u)_(L^2) norm(u_s)_(L^2)$、导数插值 $norm(u_s)_(L^2)^2 <= norm(u)_(L^2) norm(u_(s s))_(L^2)$、Sobolev 范数的中点插值以及积分形式的 Grönwall 不等式。

自由群 $S(t) = e^{i t partial_s^2}$ 在每个 $H^s(bb(T)_L, bb(C))$ 上是酉的，并对 $(t, u)$ 联合连续，从 $H^(s+2)$ 到 $H^s$ 可微。对 $s >= 1$ 有驯服乘积估计
$ norm(a b)_(H^s) <= C_s (norm(a)_(H^s) norm(b)_(H^1) + norm(a)_(H^1) norm(b)_(H^s)) $
以及三次估计 $norm(op("N")(u))_(H^s) <= K_s norm(u)_(H^1)^2 norm(u)_(H^s)$，其中 $op("N")(u) = frac(i, 2) abs(u)^2 u$ 在 $s > 1 slash 2$ 时局部 Lipschitz。

#theorem[周期三次非线性 Schrödinger 方程的整体适定性][
  对任意 $u_0 in H^4(bb(T)_L, bb(C))$，方程 $u_t = i partial_s^2 u + frac(i, 2) abs(u)^2 u$ 存在唯一的整体经典解 $u in C(bb(R), H^4)$，且解连续依赖于初值。对任意 $u_0 in H^2(bb(T)_L, bb(C))$，存在 $u in C(bb(R), H^2)$ 满足同一方程，并在每个紧时间区间上可由 $H^4$ 的整体经典解一致逼近。
]

正向 Hasimoto 变换把每条实值、弧长参数化的周期曲线 $x_0 in H^4(bb(T)_L, bb(R)^3)$ 提升为一个平行的 $"SO"(3)$ 标架，其和乐扭转由初值决定。反过来，对由 $H^4$ 解逼近得到的 $H^2$ 极限，零曲率 Lax 对给出标架的重构，并且在 $k -> infinity$ 的极限过程中保持和乐。

#theorem[周期副法向流的整体存在性][
  设 $L > 0$。对任意实值且弧长参数化的初值 $x_0 in H^4(bb(T)_L, bb(R)^3)$，方程
  $ partial_t x = partial_s x times partial_s^2 x $
  存在整体 $H^4$ 解。
]

#proof[由正向 Hasimoto 变换取标架，用 Lax 对的零曲率表示把标架的演化化为三次非线性 Schrödinger 方程的解，再用上一定理提供的整体 $H^4$ 解及 $H^2$ 逼近，通过标架重构回到原方程。]

#theorem[唯一性][
  在 $H^4$ 类中，周期副法向流具有相同初值的两个解在所有 $t >= 0$ 上相同。因此该流在实值、弧长参数化的初值上是整体适定的。
]

#proof[对两个解之差作 $H^2$ 能量估计，利用弧长参数化与 Sobolev 乘积估计控制非线性项，再用 Grönwall 不等式。]

#corollary[守恒律与圆涡丝][
  若解从弧长参数化的初值出发，则弧长参数化随时间保持，流体冲量 $P[x] = frac(1, 2) integral_0^L x times x_s dif s$ 与曲率能量 $norm(x_(s s)(t))_(L^2)$ 均守恒；该流在 $"SO"(3)$、相移与平移下等变。半径为 $R$ 的圆涡丝 $x^R(s, t) = x_0^R(s) + (t slash R) e_2$ 是周期 $2 pi R$ 上的整体解，并且是相应初值的唯一解。
]

在圆涡丝附近记相对能量为 $E_R[u]$，则沿弧长参数化的解有 $norm(x_(s s)(t))_(L^2)^2 = 2 pi slash R + E_R[x(t) - x^R(t)]$，且相对能量守恒；流体冲量泛函在 $H^1$ 中满足二次稳定性估计。等变性是尖锐的：反射 $op("diag")(1, 1, -1) in "O"(3) without "SO"(3)$ 把圆涡丝的演化变为不满足方程的曲线，而 $2 x_0^R$ 既不满足弧长条件也不满足流方程；初值若不具有实值周期性，则相应的解不存在。

== Walsh–Fourier 级数、二进鞅与 Hardy 空间

设 $G = (bb(Z)/2bb(Z))^bb(N)$ 为 Cantor 二进群，运算为逐坐标模 $2$ 的加法，赋乘积离散拓扑，记 $e_n$ 为第 $n$ 个坐标单位向量。每个坐标上的均匀概率测度作可数无穷乘积，得到 $G$ 上的归一化 Haar 概率测度 $mu$，它在左平移下不变。固定前 $n$ 个坐标的集合是 $n$ 阶二进柱集 $I_n(x)$，并记 $I_n = I_n(0)$；有 $mu(I_n(x)) = 2^(-n)$，而 $I_M$ 的补集可按前一个或前两个非零坐标分解为互不相交的柱集。第 $k$ 个 Rademacher 函数 $r_k(x) = (-1)^(x_k)$ 是群特征，族 $(r_k)$ 在 $mu$ 下相互独立且均值为零。若 $n = sum_k n_k 2^k$ 为二进制展开，则 $n$ 阶 Walsh–Paley 函数为 $w_n(x) = product_k r_k(x)^(n_k)$。乘法规则表明 $w_m w_n$ 是下标为 $m$ 与 $n$ 按位异或的 Walsh 函数；$(w_n)_(n in bb(N))$ 是 $L^2(G, mu)$ 的完备标准正交基。在 $[0,1)$ 上由二进制数字给出同一组函数，此时 Walsh 多项式在 $L^1([0,1))$ 中稠密，并成立 Parseval 恒等式与 $L^2$ 收敛性。

Walsh–Dirichlet 核为 $D_n = sum_(k<n) w_k$，Fejér 核为 $K_n = n^(-1) sum_(k=1)^n D_k$。Yano 的估计给出 $integral_G abs(K_n) dif mu <= 2$，并且 $n K_n$ 可按 $n$ 的二进制块逐段展开。二进制变差 $V(n) = n_0 + sum_(k>=1) abs(n_k - n_(k-1))$ 等于 $n$ 的分离二进制段数的两倍，且 $lim_(n -> infinity) (n log n)^(-1) sum_(k=1)^n V(k) = 1/(2 log 2)$。

#proposition[Dirichlet 核的闭式][对每个 $n$ 有
$ D_(2^n)(x) = cases(2^n & "若" x in I_n, 0 & "否则") $，
且当 $j <= 2^m$ 时 $D_(j+2^m) = D_(2^m) + w_(2^m) D_j$。于是对 $f in L^1(G)$，部分和 $S_n f = f * D_n$ 满足 $(S_(2^n) f)(x) = 2^n integral_(I_n(x)) f dif mu$。]

#proof[按二进制数字把 $k < 2^n$ 分组，用乘法规则与正交性求和即得闭式与递推式；$2^n$ 阶部分和的积分表示就是 $D_(2^n)$ 的闭式代入卷积公式。]

以 $cal(F)_n$ 记由前 $n$ 个坐标生成的 $sigma$-代数，则 $(cal(F)_n)$ 构成二进滤子，而 $E_n f = S_(2^n) f$ 正是 $f$ 关于 $cal(F)_n$ 的条件期望。Doob 的弱型 $(2,2)$ 不等式把截断极大函数的分布与 $integral_G F_N^2 dif mu$ 联系起来；极大函数与平方变差之间成立停时型 good-$lambda$ 分布不等式。

#definition[二进 Hardy 空间][设 $F = (F_n)$ 为二进鞅，其差分为 $d_0 F = F_0$、$d_(n+1) F = F_(n+1) - F_n$。令 $F^*(x) = sup_n abs(F_n(x))$，$S(F)(x) = (sum_(n=0)^infinity (d_n F(x))^2)^(1/2)$。对 $0 < p < infinity$ 置 $norm(F)_(H_p) = norm(F^*)_(L^p)$，满足它有限的二进鞅组成 $H_p(G)$。对 $t in G$，共轭变换定义为 $tilde(F)^((t))_N = sum_(n=0)^N r_n(t) d_n F$。]

#theorem[Burkholder–Gundy 平方函数等价][对每个 $0 < p < infinity$ 存在只依赖 $p$ 的常数 $alpha_p, beta_p > 0$，使任意二进鞅 $F$ 满足
$ alpha_p norm(S(F))_p <= norm(F)_(H_p) <= beta_p norm(S(F))_p $。
特别地，$F in H_p(G)$ 当且仅当 $S(F) in L^p(G)$；共轭变换的 $H_p$ 拟范数与 $F$ 的拟范数一致地可比，并对有限步变换成立
$ A_p^p norm(S(F))_p^p <= sup_N integral_G norm(tilde(F)^((t))_N)_p^p dif mu(t) <= B_p^p norm(S(F))_p^p $。]

#proof[对截断的极大函数与平方变差用 good-$lambda$ 不等式作层蛋糕吸收，再令截断水平趋于无穷。共轭变换的情形由 Rademacher–Khintchine 不等式对参数 $t$ 积分得到。]

零均值二进 $p$-原子是支撑在某个柱集 $I_m(x_0)$ 上、均值为零且绝对值不超过 $2^(m/p)$ 的可测函数，常值函数 $1$ 也算作原子。标准原子 $a_(p,m) = 2^(m(1/p-1))(D_(2^(m+1)) - D_(2^m))$ 支撑在 $I_m$ 上，且满足 $norm(a_(p,m))_(H_p) = 1$。

#theorem[Weisz 原子分解][设 $0 < p <= 1$。每个 $F in H_p(G)$ 可表为 $F_n = sum_(k=0)^infinity mu_k S_(2^n) a_k$，其中 $a_k$ 为简单二进 $p$-原子且 $sum_k abs(mu_k)^p < infinity$；反之任何这样的表示给出 $H_p(G)$ 中的鞅，并满足 $norm(F)_(H_p)^p <= sum_(k=0)^infinity abs(mu_k)^p$。相应的原子下确界拟范数与 $H_p$ 拟范数等价，上界常数为 $1$。]

#proof[取可预测停时为 $|F_(n+1)|$ 首次超过 $2^k$ 的时刻，把差分按停时分解为零均值柱集原子与常值原子；$ell^p$ 可和性保证级数逐点收敛，原子的极大函数被 $2^(m/p)$ 乘以所在柱集的示性函数控制。]

#corollary[Weisz 次线性算子准则][设 $0 < p <= 1$，$T$ 为把二进鞅映为 $G$ 上可测函数的次线性算子。若对常值原子有 $norm(T a)_p <= A$，对每个零均值原子有 $norm(T a)_p <= B$，则存在只依赖 $p, A, B$ 的常数 $C$ 使 $norm(T F)_p <= C norm(F)_(H_p)$。]

回到 $[0,1)$，强 Cesàro 极大算子定义为 $sigma^* f(x) = sup_(n>=1) n^(-1) sum_(k=1)^n abs(S_k f(x))$。它可测且次可加；其平方平均由 Cauchy–Schwarz 不等式化为 $2$ 的幂次块上的均方部分和，后者又由二进 Walsh–Littlewood–Paley 平方函数控制。偏移二进极大算子族 $M_p$ 各自满足弱型 $(1,1)$ 不等式，其加权和的常数为 $24$。

#theorem[Rodin 弱型不等式][对 $[0,1)$ 上可积的 $f$ 与 $t > 0$ 有
$ t abs(lr(\{ x in [0,1) : sigma^* f(x) > t \})) <= 1024 integral_0^1 abs(f(x)) dif x $。]

#proof[在高度 $t_0$ 处作二进 Calderón–Zygmund 分解 $f = g + sum_q b_q$。好部由 $L^2$ 估计与平方函数控制；坏部利用二进异或配对与低频系数相消，逐块求和后得到与 $integral abs(f)$ 成比例的界。]

== 球面平均、显式解与运动点源的势

设 $E$ 为 $d$ 维实内积空间，$d >= 1$，$F$ 为实 Banach 空间。对 $f : E -> F$、半径 $r in bb(R)$ 与球心 $x in E$，令 $M_f(r, x)$ 表示函数 $theta |-> f(x + r theta)$ 在单位球面上关于球面测度的归一化平均，称为 $f$ 在球心 $x$、半径 $r$ 处的球面平均；相应地，$R_f(r,x)$ 是 $theta |-> D f(x + r theta)(theta)$ 的同一平均，它正是 $M_f$ 关于半径的导数。球面平均在正交变换下不变，关于半径为偶函数，而 $R_f$ 关于半径为奇函数；$M_f(0,x) = f(x)$，$R_f(0,x) = 0$，常值函数的球面平均仍为该常值。若 $f in C^k(E,F)$，则 $(r,x) |-> M_f(r,x)$ 属于 $C^k(bb(R) times E, F)$。维数为零时单位球面为空，球面平均恒等于零。

#definition[球面 Helmholtz 特征函数][令 $phi(x)$ 为函数 $theta |-> op("exp")(chevron.l x, theta chevron.r)$ 在单位球面上关于球面测度的归一化平均，并记 $phi_lambda(x) = phi(lambda x)$。]

函数 $phi$ 满足修正的 Helmholtz 方程 $Delta phi(x) = phi(x)$，其缩放 $phi_lambda$ 满足 $Delta phi_lambda(x) = lambda^2 phi_lambda(x)$。它正交不变、实解析且任意阶光滑，并满足双向估计 $1 <= phi(x) <= op("exp")(norm(x))$；一维时 $phi(x) = op("cosh")(x_1)$。此外有 Yordanov–Zhang 型的双边渐近界，以及常数只依赖于 $d$ 与 $theta$ 的尺度不变 $L^theta$ 积分界。

#lemma[欧氏达布方程][若 $f in C^2(E,F)$，则 $Delta_x M_f(r,x) = M_(Delta f)(r,x)$，并且对一切 $r != 0$ 有
$ partial_r^2 M_f(r,x) + frac(d-1, r) partial_r M_f(r,x) = M_(Delta f)(r,x) $；
去奇异形式 $ r partial_r^2 M_f(r,x) + (d-1) partial_r M_f(r,x) = r M_(Delta f)(r,x) $ 对包括 $r = 0$ 在内的一切 $r$ 成立。]

#proof[在球坐标下把拉普拉斯算子分解为径向部分与球面部分，并逐点对半径求导即可。$r = 0$ 处的情形由 $M_f$ 的偶对称性与 $R_f$ 的奇对称性取极限得到。]

三维时达布方程化为 $partial_r^2 (r M_f(r,x)) = r M_(Delta f)(r,x)$，这给出波动方程的显式解。

#theorem[三维波动方程的 Kirchhoff 解][设 $d = 3$，$f in C^3(E,F)$，$g in C^2(E,F)$，并令
$ u(tau, x) = partial_tau lr(( (tau - tau_0) M_f(tau - tau_0, x) )) + (tau - tau_0) M_g(tau - tau_0, x) $。
则 $partial_tau^2 u - Delta_x u = 0$ 在 $bb(R) times E$ 上处处成立，且 $u(tau_0, x) = f(x)$，$partial_tau u(tau_0, x) = g(x)$。当 $tau_0 < tau$ 时，$u(tau,x)$ 等于球面 $S(x, tau - tau_0)$ 上的曲面积分
$ frac(1, 4 pi (tau - tau_0)^2) integral_(S(x, tau - tau_0)) lr(( f(y) + (tau - tau_0) D f(y)lr(( frac(y - x, norm(y - x)) )) + (tau - tau_0) g(y) )) dif S_y $。]

#proof[对 $tau$ 求导两次并代入三维达布方程即得方程本身；初值由 $M_f(0,x) = f(x)$ 与 $R_f(0,x) = 0$ 得到。曲面表示是在球面平均中作代换 $y = x + r theta$。]

#corollary[Huygens 原理与紧支集衰减][若 $f$ 与 $g$ 的支集都含于以 $x_0$ 为心、半径 $R$ 的闭球，则当球面 $S(x, abs(tau - tau_0))$ 与该闭球不交时 $u(tau,x) = 0$；特别地，在光锥内部 $abs(tau - tau_0) > norm(x - x_0) + R$ 与光锥外部 $abs(tau - tau_0) < norm(x - x_0) - R$ 都有 $u(tau,x) = 0$。若 $f$ 与 $g$ 一致有界，则 $norm(u(tau,x)) = O(abs(tau - tau_0)^(-1))$。]

二维时把初值沿第三坐标常值延拓，三维 Kirchhoff 解便退化为平面 Poisson 公式
$ P_(f,g)(t,x) = frac(1, 2 pi) integral_(norm(xi) < 1) frac(f(x + t xi) + t D f(x + t xi)(xi) + t g(x + t xi), sqrt(1 - norm(xi)^2)) dif xi $。
这一下降法同时说明初值的光滑性如何传递到解上。

#proposition[平面波动方程的 Poisson 解][设 $f in C^3(bb(R)^2,F)$，$g in C^2(bb(R)^2,F)$。则 $u(t,x) = P_(f,g)(t,x)$ 满足 $partial_t^2 u - Delta_x u = 0$，并取初值 $u(0,x) = f(x)$ 与 $partial_t u(0,x) = g(x)$。若 $f$ 与 $g$ 的支集含于以 $x_0$ 为心、半径 $R$ 的闭球，且 $abs(t) < norm(x - x_0) - R$，则 $u(t,x) = 0$。]

非齐次项的处理沿用同一思想。一维波动方程 $partial_t^2 u = partial_x^2 u + w$ 在零初值下的解由 Duhamel 算子
$ frac(1, 2) integral_0^t integral_(x - t + s)^(x + t - s) w(s,y) dif y dif s $
给出，一般初值的解是它与达朗贝尔公式之和。二维的对应算子由 Poisson 解对时间积分得到。两种情形都只依赖后向光锥上的源项，因而有唯一延拓与有限传播速度；连续源项给出 $C^1$ 解，且这一阶数是精确的。

点源的情形先由基本解给出。函数 $G_p(x,t) = bb(1)_(norm(x-p) <= t) norm(x-p)^(-1)$ 在三维时空中局部可积并在每个紧集上平方可积，它所定义的分布在过去半空间上为零、支集恰为实心前光锥，并满足 $ (partial_t^2 - Delta_x) G_p = 4 pi H(t) delta(x-p) $，其中 $H$ 为 Heaviside 分布。

#theorem[运动点源的 Liénard–Wiechert 势][设 $c > 0$，$b : bb(R) -> bb(R)^3$ 为 $C^1$ 曲线且 $norm(b') <= K < c$。对每个 $(x,t)$，方程 $r + norm(x - b(r))/c = t$ 有唯一解 $r = r(x,t)$，映射 $(x,t) |-> r(x,t)$ 联合 Lipschitz 且在世界线之外是 $C^1$ 的。记多普勒因子 $D(r) = 1 - chevron.l b'(r), x - b(r) chevron.r / (c norm(x - b(r)))$，并令
$ psi(x,t) = frac(lambda, 4 pi norm(x - b(r)) D(r)) $
当 $r >= 0$，否则取零。则 $psi$ 所定义的分布在过去半空间上为零，并且是方程
$ lr(( c^(-2) partial_t^2 - Delta_x )) psi = lambda H(t) delta(x - b(t)) $
在所有满足同一因果条件的分布中唯一的解。]

#proof[不动点映射 $s |-> t - norm(x - b(s))/c$ 以 $K/c$ 为压缩比，故推迟时刻存在唯一；势的积分表示代入波动算子后归约为沿世界线的点源。唯一性来自常速波动算子的因果唯一性，它由向后 Duhamel–Kirchhoff 试验函数解得到。]

洛伦兹几何一侧给出相应的能量结构。对符号为 $(-,+,dots,+)$ 的对偶度量，能量动量张量 $Q_(alpha beta)(v) = partial_alpha v partial_beta v - frac(1,2) g_(alpha beta) g^(gamma delta) partial_gamma v partial_delta v$ 满足散度形式的乘子恒等式，而能量密度符号在非零余向量上处处为正恰好等价于乘子为前向类时符号。在函数空间一侧，对 $1+3$ 维三次半线性方程，初值问题是在时空 Sobolev 空间 $cal(H)^s(Omega,T) = inter.big_(k=0)^s C^k([0,T]; H^(s-k)(Omega))$ 中表述的，其源到解映射在有界源球上具有局部适定性与线性增长稳定性。

== 小波多分辨分析、弱级数与全空间 Schrödinger 算子

离散 Haar 滤波器组由尺度滤波器 $h = (1/sqrt(2), 1/sqrt(2))$ 与母小波滤波器 $g = (1/sqrt(2), -1/sqrt(2))$ 组成。二者都是单位 $ell^2$ 能量向量，$g$ 的分量之和为零，$h$ 的分量之和为 $sqrt(2)$，且 $h$ 与 $g$ 正交。两点恒等式 $((u+v)/sqrt(2))^2 + ((u-v)/sqrt(2))^2 = u^2+v^2$ 是全部能量守恒律的来源。

#definition[离散 Haar 变换与多分辨金字塔][
对离散信号 $f : bb(N) -> bb(R)$，令 $a_0 = f$，并递归定义第 $j+1$ 层的逼近系数为 $a_(j+1)(k) = (a_j(2k) + a_j(2k+1))/sqrt(2)$，细节系数由母小波滤波器 $g$ 与同一对相邻点作内积得到。尺度 $j$ 的重构逼近是分块常值信号 $tilde(f)_j (n) = a_j (floor(n/2^j))/sqrt(2^j)$，重构细节为相邻两级逼近之差。对有限周期信号以循环平移代替抽取，即得最大重叠变换；因果的不抽样变换则取过去 $2^j$ 个样本的滑动平均作为尺度 $j$ 的逼近。
]

#theorem[离散 Parseval 恒等式与精确重构][
对任意信号 $f$ 及 $J, M in bb(N)$，信号在 $0 <= n < 2^J M$ 上的能量正交地分解为第 $J$ 层粗逼近的能量与各层细节能量之和，并且逐点有 $f(n) = tilde(f)_J (n) + sum_(j=1)^J tilde(d)_j (n)$。最大重叠变换满足同样的能量守恒与逐点重构，其逼近系数对循环平移等变，各尺度细节能量对循环平移不变。
]

#proof[逐层对相邻两点应用两点恒等式，再对层数归纳。]

因果不抽样变换的局部尺度能量与局部带能量给出波动与趋势之比的中位数归一化指标。

在 $L^2(bb(R), bb(C))$ 上，角频率的 Bochner–Plancherel 变换把谱支集落在 $[-Omega, Omega]$ 内的函数组成一个闭子空间。归一化采样函数 $s_n (x) = sqrt(Omega/pi) "sinc"(Omega x - n pi)$ 的谱是 $[-Omega, Omega]$ 上的指示函数乘以一个指数因子。

#theorem[Whittaker–Shannon–Kotelnikov 采样定理][
设 $Omega > 0$。族 $(s_n)_(n in bb(Z))$ 构成带限子空间的一组 Hilbert 基；每个带限的 $f in L^2(bb(R), bb(C))$ 在该基下无条件展开，其系数等于 $sqrt(pi/Omega)$ 乘以其典范连续代表在 $n pi/Omega$ 处的值，样本的平方和等于 $(Omega/pi) norm(f)^2$。若 $f$ 本身连续，则展开逐点成立。
]

#proof[由谱侧的正交完备性与 Parseval 恒等式得到。]

设 $T_a$ 为平移，$hat(f)$ 为角频率 Fourier 变换。谱周期化括号 $[f,g](xi) = sum_(k in bb(Z)) overline(hat(f)(xi + 2 pi k)) hat(g)(xi + 2 pi k)$ 刻画整数平移的正交性：$(T_n f)$ 与 $(T_m g)$ 全体正交当且仅当 $[f,g] = 0$ 几乎处处，$(T_n phi)$ 标准正交当且仅当 $sum_k abs(hat(phi)(xi + 2 pi k))^2 = (2 pi)^(-1)$ 几乎处处。若 $phi$ 可细分，$hat(phi)(2 xi) = m_0 (xi) hat(phi)(xi)$，则正交镜像条件 $abs(m_0 (xi))^2 + abs(m_0 (xi + pi))^2 = 1$ 成立；配以典范高通 $m_1 (xi) = e^(-i xi) overline(m_0 (xi + pi))$，相应的二阶多相矩阵逐点酉。

复二进多分辨分析由 $L^2(bb(R), bb(C))$ 中的一列闭子空间 $(V_k)_(k in bb(Z))$ 与尺度函数 $phi in V_0$ 组成：$V_k subset V_(k+1)$，二进伸缩把 $V_k$ 等距地送到 $V_(k+1)$，$inter.big_k V_k = \{0\}$，$union.big_k V_k$ 稠密，且 $(T_n phi)$ 是 $V_0$ 的 Hilbert 基。

#theorem[Mallat–Meyer 小波基定理][
设 $(V_k, phi)$ 为复二进多分辨分析，$W_k = V_(k+1) inter V_k^perp$。则 $L^2(bb(R), bb(C)) = plus.o.big_(k in bb(Z)) W_k$，且存在典范母小波 $psi in W_0$，其整数平移构成 $W_0$ 的 Hilbert 基，从而 $(D_(2^k) T_n psi)_((k,n) in bb(Z) times bb(Z))$ 是 $L^2(bb(R), bb(C))$ 的 Hilbert 基。
]

#proof[取 $psi = sum_k (-1)^(1-k) overline(c_(1-k)) phi_(1,k)$，其中 $c_n = chevron.l phi_(1,n), phi chevron.r$ 为二尺度系数。由谱转移关系与正交镜像条件，其高通滤波恰为典范高通；再由各尺度细节子空间的两两正交与稠密性得到结论。]

Haar 尺度函数 $bold(1)_([0,1))$ 生成的分片常值空间给出 MRA，其典范母小波几乎处处在 $[0,1/2)$ 上取 $-1$、在 $[1/2,1)$ 上取 $1$。广义 Meyer 构造取连续截断函数 $theta$，令谱剖面在 $abs(xi) <= pi + a$ 上为 $cos(theta(abs(xi) - pi))$，其余为零；平方和恒为 $1$，所得空间夹在带宽为 $2^k (pi - a)$ 与 $2^k (pi + a)$ 的带限空间之间。带限空间 $V_k = B_(2^k pi)$ 与 $phi = s_0$ 给出 Shannon MRA。对任意 $a > 1$、$b > 0$，若仿射小波系 $(D_(a^j) T_(k b) psi)$ 是 Hilbert 框架，Calderón 许可不等式给出由框架界控制的、几乎处处成立的频率侧估计；反之存在带限的 Parseval 小波框架。

设 $E$ 为实或复半赋范空间。序列弱 Cauchy 指它在每个连续线性泛函下的像都收敛；级数弱无条件 Cauchy 指对每个连续线性泛函 $F$ 都有 $sum_n abs(F(x_n)) < infinity$；子级数弱收敛指每个指标子集对应的部分和都弱收敛。

#theorem[Orlicz–Pettis 定理][
在任何实或复半赋范空间中（不假设完备），若级数 $sum_n x_n$ 的每个子级数都弱收敛，则它无条件地依范数收敛。进一步，在弱序列完备的空间中，每个弱无条件 Cauchy 级数都有无条件范数和。
]

#proof[对连续泛函空间应用 Banach–Steinhaus 定理得到一致界，再由子级数的弱极限推出范数可和性。]

自反赋范空间、有限维空间以及 $ell^p$（$1 < p < infinity$）都是弱序列完备的，而 $c_0$ 不是：其标准基的部分和弱 Cauchy 而无弱极限。

设 $E$ 为有限维实内积空间。全空间 Sobolev 空间 $H^2(E)$ 赋予图内积 $chevron.l u, v chevron.r_(H^2) = chevron.l u, v chevron.r_(L^2) + chevron.l Delta u, Delta v chevron.r_(L^2)$；由 Calderón–Zygmund 估计，该范数与通常的 Sobolev 范数等价。实 Schwartz 函数在 $C_0(E, bb(R))$ 中一致稠密，因而乘以 $V in C_0(E, bb(R))$ 的算子 $H^2(E) -> L^2(E)$ 是紧的。

#theorem[全空间 Schrödinger 算子][
设 $E$ 非平凡，$delta > 0$，$V in C_0(E, bb(R))$。则 $-Delta + delta + V : H^2(E) -> L^2(E)$ 是指标为零的 Fredholm 算子，单射时为连续线性同构。其复化算子在 $L^2(E, bb(C))$ 上自伴，定义域为 $H^2(E, bb(C))$，本质谱为 $[delta, infinity)$。
]

#proof[对 $c > 0$，$-Delta + c$ 是连续线性同构，而势的乘法算子紧，故由紧扰动理论得 Fredholm 性；复化算子的自伴性由 Kato–Rellich 定理给出，本质谱由 Weyl 定理得到。]

条件 $delta > 0$ 是尖锐的：在 $delta = 0$、$V = 0$ 时，$-Delta$ 在 $H^2(E)$ 上没有下界，零维时它恒为零。

== Z 变换与差分方程的稳定性

#definition[双边 Z 变换][设 $X : bb(Z) -> bb(C)$ 为复值序列。对 $z in bb(C)$，若级数 $sum_(n in bb(Z)) X(n) z^(-n)$ 绝对可和，则称 $X$ 在 $z$ 处 Z 可和，并定义其双边 Z 变换为
  $ cal(Z) X (z) = sum_(n in bb(Z)) X(n) z^(-n) . $]

有限支撑序列在每一点都可和。Z 变换对零序列、取负与数乘无条件地相容，并在可和序列上可加；单个脉冲 $a delta_k$ 的变换为 $a z^(-k)$，平移在 $z != 0$ 时保持可和性并给出相应的前移公式。

有限支撑的 $c : bb(Z) -> bb(C)$ 称为模板，它对序列的作用为
$ (c star X)(n) = sum_(k in op("supp") c) c(k) X(n + k) , $
其符号为 $sigma_c (z) = sum_(k in op("supp") c) c(k) z^k$。当 $z != 0$ 时模板作用保持 Z 可和性，于是 Z 变换把差分方程化为代数方程。

#theorem[差分方程的传递函数][设 $z != 0$，序列 $U$、$V$ 在 $z$ 处 Z 可和，且 $cal(Z) V (z) != 0$。若 $a star U = b star V$ 且 $sigma_a (z) != 0$，则
  $ frac(cal(Z) U (z), cal(Z) V (z)) = frac(sigma_b (z), sigma_a (z)) . $]

#proof[对两个模板分别应用 $cal(Z)(c star X)(z) = sigma_c (z) cal(Z) X (z)$，再除以非零因子即得。]

#theorem[因果几何模式][对 $a in bb(C)$，令 $g_a (n) = a^n$（$n >= 0$），$g_a (n) = 0$（$n < 0$）。设 $z != 0$，则 $g_a$ 在 $z$ 处 Z 可和当且仅当 $norm(a) < norm(z)$，此时
  $ cal(Z) g_a (z) = frac(z, z - a) . $
特别地，$norm(a) < 1$ 时 $g_a (n) -> 0$（$n -> infinity$）；而 $g_(-1)$ 在闭单位圆盘上处处不可和，其模恒为 $1$。]

#proof[可和性归结为几何级数 $sum_(n >= 0) (a / z)^n$ 的收敛性，求和即得闭式；边界情形由通项不趋于零得出。]

设 $E$ 是非平凡赋范域上的完备赋范向量空间。序列 $f : bb(N) -> E$ 称为指数有界的，若存在 $b_1, b_2 > 0$ 使 $norm(f(t)) <= b_1 b_2^t$。常数序列、多项式增长序列与移位二项式序列都是指数有界的，该性质对数乘、和以及有界映射的像封闭。

#definition[单边 Z 变换][设 $f : bb(N) -> E$，$z != 0$。其单边 Z 变换定义为
  $ cal(Z)_+ f (z) = sum_(t in bb(N)) z^(-t) f(t) . $
若 $norm(f(t)) <= b_1 b_2^t$ 且 $b_2 < norm(z)$，则该级数绝对收敛，并且
  $ norm(cal(Z)_+ f (z)) <= frac(b_1 norm(z), norm(z) - b_2) . $]

设 $m : E times F -> G$ 为双线性配对，因果卷积由 $(f star_m g)(t) = sum_(j=0)^t m(f(j), g(t-j))$ 给出。它与单位脉冲的卷积就是平移，并在 $m$ 有界时保持指数有界性。

#theorem[单边 Z 变换的卷积定理][设 $m$ 为连续双线性映射，$f$、$g$ 分别满足上界 $norm(f(t)) <= b_1 b_2^t$ 与 $norm(g(t)) <= c_1 c_2^t$，且 $b_2 < norm(z)$、$c_2 < norm(z)$。则
  $ cal(Z)_+ (f star_m g)(z) = m(cal(Z)_+ f (z), cal(Z)_+ g (z)) . $]

#proof[绝对收敛允许交换求和次序，令 $t = j + k$ 后二重级数分解为两个一维级数的乘积。]

单边 Z 变换对指数有界序列是线性的，并与连续线性映射及左乘交换。系数可由尾部恢复：
$ z^N (cal(Z)_+ f (z) - sum_(t=0)^(N-1) z^(-t) f(t)) -> f(N) quad (norm(z) -> infinity) . $
因此，若两个指数有界序列的变换在充分大的 $norm(z)$ 处相等，则二者相等；实变量情形只需它们在某个大于 $R$ 的实数上相等即可。

对二元序列 $X : bb(Z) times bb(Z) -> bb(C)$，二维双边 Z 变换定义为
$ cal(Z)_2 X (z_1, z_2) = sum_((m, n) in bb(Z)^2) X(m, n) z_1^(-m) z_2^(-n) , $
可和性仍按绝对收敛理解。有限支撑、单脉冲、平移与线性等性质与一维情形平行；并且 $z_1 != 0$ 时二维可和性蕴含每一行在 $z_2$ 处的一维可和性。

#theorem[二维可分分解][设 $X$ 在 $(z_1, z_2)$ 处二维 Z 可和，则
  $ cal(Z)_2 X (z_1, z_2) = sum_(m in bb(Z)) cal(Z) (n mapsto X(m, n)) (z_2) z_1^(-m) . $
若 $X_1$ 在 $z_1$ 处、$X_2$ 在 $z_2$ 处一维可和，则张量积 $(m, n) mapsto X_1(m) X_2(n)$ 二维可和，且
  $ cal(Z)_2 (X_1 times.o X_2) (z_1, z_2) = cal(Z) X_1 (z_1) cal(Z) X_2 (z_2) . $]

#proof[迭代求和由绝对收敛级数的重排得到，乘积公式则是分离变量的直接结果。]

二维有限模板 $C$ 的符号 $sigma_C (z_1, z_2) = sum_p C(p) z_1^(p_1) z_2^(p_2)$ 满足同样的卷积公式，故差分方程 $A star U = B star V$ 的传递函数为 $sigma_B / sigma_A$。若模板本身可分离，即 $C = c_1 times.o c_2$，则其符号分解为 $sigma_(c_1) (z_1) sigma_(c_2) (z_2)$，传递函数随之分解为两个一维有理函数的乘积。

最后取二维因果几何模式 $G_(a, b)(m, n) = g_a (m) g_b (n)$。它在 $(z_1, z_2)$ 处可和当且仅当 $norm(a) < norm(z_1)$ 且 $norm(b) < norm(z_2)$，此时变换为 $frac(z_1, z_1 - a) frac(z_2, z_2 - b)$。若 $norm(a), norm(b) < 1$，则它沿余有限集以及对角线都趋于零；反之，只要 $norm(z_1) <= 1$，模式 $G_(-1, b)$ 在任意非零的 $z_2$ 处都不可和，其水平切片也不衰减，说明双圆盘上的稳定性条件不可减弱。

== 逼近论：三角逼近、迭代 Bernstein 算子与分组排序网络

设 $T > 0$，以 $bb(R) / T bb(Z)$ 记周期为 $T$ 的圆周。对 $N in bb(N)$，令 $cal(T)_N$ 为由 Fourier 模 $e_k (x) = exp(2 pi i k x / T)$（$abs(k) <= N$）张成的复三角多项式空间。这些模线性无关，故 $cal(T)_N$ 是连续函数空间的 $2N+1$ 维子空间；它对 $N$ 单调递增，对逐点乘法封闭，且在连续函数空间中 proximinal，因而对每个连续函数 $f$ 都存在最佳一致逼近，其误差记作 $E_N (f)$。

#definition[Jackson 核与 Jackson 算子][对 $m >= 1$，令 $F_m$ 为周期 $T$ 的 Fejér 核，$c_m = (2 m^2 + 1) / (3 m)$，并定义 Jackson 核 $J_m = c_m^(-1) F_m^2$。奇异积分 $I_m f = J_m * f$ 的 Haar 质量为 $1$，取值于 $cal(T)_(2m-2)$，并且在一致范数下不增。]

Jackson 核的二阶周期矩有精确估计，由此可得一阶矩的界 $integral abs(u) J_m (u) dif u <= T / (sqrt(2) m)$。将其与 $I_m$ 的连续模估计结合，即得周期函数的一致逼近速率。

#theorem[Jackson 直接定理][存在仅依赖于周期 $T$ 的常数 $C$，使对每个 $T$-周期连续函数 $f$ 与每个 $N$，都有 $E_N (f) <= C omega (f, T / N)$，其中 $omega$ 为周期连续模。]

#proof[将连续模的尺度取为 $T / m$，用 $I_m f in cal(T)_(2m-2)$ 估计 $E_(2m-2) (f)$，再由单调性过渡到一般的 $N$。]

当函数具有一阶导数时，Favard 不等式给出不可改进的常数。其证明是在等距节点上用奇三角多项式插值锯齿函数 $(pi - theta) / 2$，再利用最佳逼近的平移不变性与次可加性。

#theorem[Favard 不等式][设 $T > 0$，$G$ 为 $T$-周期的 $C^1$ 函数且 $abs(G') <= M$。则对每个次数 $d$，$E_d (G) <= T M / (4 (d + 1))$。代数情形下，若 $f in C^k ([-1, 1])$ 且 $abs(f^((k))) <= M$，$k <= d + 1$，则 $f$ 的 $d$ 次最佳一致多项式逼近误差由 $M$ 与下降乘积 $product_(j=0)^(k-1) (d + 1 - j)$ 控制，并可由某个 $d$ 次多项式达到。]

#proof[周期情形归结为周期 $2 pi$ 时常数 $pi / (2 (d + 1))$ 的插值构造，其余周期由尺度变换得到；代数情形经 Chebyshev 变换化归到对称三角多项式。]

对 Lipschitz 函数，Jackson 定理给出区间 $[a, b]$ 上次数不超过 $s$ 的多项式 $p$，使 $abs(f - p) < 6 (b - a) L / s$。作为基准，$abs(x)$ 在 $[-1, 1]$ 上的一次最佳一致逼近为常数 $1 / 2$，误差恰为 $1 / 2$；二次逼近 $x^2 + 1 / 8$ 的误差为 $1 / 8$。

三角多项式的求导受 Bernstein 不等式控制，其常数由单个模或余弦达到。Riesz 插值公式则用节点 $y_m = (2m + 1) T / (4N)$ 与交错权 $w_m = (-1)^m / (4 N sin^2 ((2m + 1) pi / (4N)))$ 给出导数的离散表示。

#proposition[Bernstein 不等式与 Riesz 插值][对每个 $P in cal(T)_N$，有 $norm(P') <= (2 pi N / T) norm(P)$，且迭代 $r$ 次后相应地出现因子 $(2 pi N / T)^r$；当 $N >= 1$ 时，$norm(P')$ 等于权 $abs(w_m)$ 之和所给出的插值表达式。]

#proof[第一个断言由 $cal(T)_N$ 上的解析求导算子与三角多项式的插值公式推出，第二个断言将插值公式逐项取绝对值；取 $e_N$ 或 $cos(2 pi N x / T)$ 即见常数不可改进。]

在代数逼近方面，区间 $[0, 1]$ 上的 Bernstein 算子 $B_m$ 满足中心矩恒等式 $mu_(m,0) = 1$、$mu_(m,1) = 0$、$mu_(m,2) (x) = x (1 - x) / m$，保持非负函数并在一致范数下收缩；其迭代导数由步长 $1 / m$ 的前向差分表示，偏离中心节点的基函数之和有次高斯尾界 $2 exp(- (5 / 8) delta^2 N)$。以权函数 $phi (x) = sqrt(x (1 - x))$ 定义 Ditzian–Totik 空间 $W_r ([0, 1])$，其范数在反射下不变，且有嵌入 $W_r arrow.r.hook W_s$（$1 <= s <= r$）。余项算子 $I - B_m$ 消去仿射函数并在端点处为零。

#theorem[迭代 Bernstein 余项的收敛速率][对 $ell >= 1$ 与 $1 <= r <= 2 ell$，存在仅依赖于 $ell$ 与 $r$ 的常数 $C$，使对每个 $f in W_r ([0, 1])$ 与每个 $m >= 1$，都有 $norm((I - B_m)^ell f)_(C([0,1])) <= C m^(- r / 2) norm(f)_(W_r ([0, 1]))$。]

#proof[先由 Taylor 射流余项的内点与边界估计证明一步的光滑度衰减 $(I - B_m) : W_(k+2) -> W_k$，再迭代得到多步衰减；每一步的常数由中心矩与尾界控制，最后与 $r = 1, 2$ 的基础速率拼接。]

在扩展 Chebyshev 系统的构造中，需要 Bessel 函数导数的零点。对实阶 $nu > -1$，$J_nu'$ 的正零点可严格递增地排列为 $j'_(nu, m)$，它们无上界且均为单零点；当 $nu > 0$ 时有严格交错 $j'_(nu, m) < j_(nu, m) < j'_(nu, m+1)$，并且 Watson 下界 $abs(nu) < j'_(nu, m)$ 成立。相应的球 Bessel 生成元 $f_n$ 是全实轴上的实解析奇函数，满足 $f_0 = sin$、递推 $f_(n+1)' = x f_n$ 与微分方程 $x f_n'' - 2n f_n' + x f_n = 0$，在原点的零点重数恰为 $2n + 1$。

最后考虑分组排序网络。设 $k divides n$，将 $bb(R)^n$ 分成 $n / k$ 个连续块并把每块按非增序排列，得到分组排序激活；它保持上确界范数与欧氏范数，并在上确界范数下是 $1$-Lipschitz 的。以 $op("GS")_k (d)$ 记所有权矩阵的行范数不超过 $1$、偏置范数有界的标量输出网络所实现的函数类。

#theorem[分组排序网络的逼近与对偶][类 $op("GS")_k (d)$ 中的函数都是 $1$-Lipschitz 的，且对取负封闭；$op("GS")_2 (d)$ 在任意紧集上的 $1$-Lipschitz 函数中一致稠密。对紧支撑概率测度 $P, Q$，有 Kantorovich–Rubinstein 表示 $"W"_1 (P, Q) = sup_f abs(integral f dif P - integral f dif Q)$，其中上确界取遍 $f in op("GS")_2 (d)$。]

#proof[逐层复合 $1$-Lipschitz 映射即得第一部分。稠密性由极大极小树网络给出，其规模为多项式、深度为对数级；最后利用 $1$-Lipschitz 函数在紧集上的一致逼近与 Kantorovich–Rubinstein 对偶，取极限得到等式。]

== 加性谱函数与乘性泛函的刻画

设 $A$ 为含单位元的复 Banach 代数，不假定 $norm(1) = 1$，并记 $sigma(x)$ 为元素 $x in A$ 在 $bb(C)$ 上的谱。本节讨论这样一类映射：它们不带任何线性性、连续性或乘性假设，仅凭一个把差送进谱中的条件，就被迫使成为代数同态。

#definition[加性谱函数][
设 $F : A -> bb(C)$。若 $F(0) = 0$，并且对任意 $x, y in A$ 都有
$ F(x) - F(y) in sigma(x - y), $
则称 $F$ 为 $A$ 上的加性谱函数。
]

加性谱函数的条件表面上很弱，却已经决定了 $F$ 的取值范围与正则性。

#lemma[基本性质][
设 $F$ 为 $A$ 上的加性谱函数。则对每个 $x in A$ 有 $F(x) in sigma(x)$；对任意 $c in bb(C)$ 有 $F(c dot 1) = c$，特别地 $F(1) = 1$；并且
$ F(x + c dot 1) = F(x) + c. $
此外 $F$ 是 $1$-Lipschitz 的：
$ norm(F(x) - F(y)) <= norm(x - y), $
因而 $F$ 连续。
]
#proof[
前两条分别由定义取 $y = 0$ 与取 $x = c dot 1$ 得到。对 $x + c dot 1$ 与 $x$ 应用谱条件，并注意 $sigma(c dot 1) = lr(\{ c \})$，即得标量平移公式。最后，$F(x) - F(y)$ 是 $x - y$ 的谱值，而谱值满足谱半径不超过范数，故有 Lipschitz 估计。
]

实线性情形是整套论证的原型，此时谱条件足以推出乘性。

#lemma[实线性谱泛函][
设 $L : A -> bb(C)$ 是实线性映射，且对每个 $a in A$ 有 $L(a) in sigma(a)$。则存在含单位元的 $bb(C)$-代数同态 $psi : A -> bb(C)$，使 $L$ 与 $psi$ 重合。
]
#proof[
谱条件作用于标量元素给出 $L(1) = 1$ 以及 $L$ 在实标量上恒等。关键在于对 $a + z b$ 形的一参数族反复使用谱条件：它把 $L$ 沿每条复直线的取值限制在相应的谱中，足以排除非乘性的可能，于是 $L$ 保持乘法并且与复数乘法相容。
]

以下两个分析事实是主定理证明中用到的工具。

#proposition[可分性与可测性][
复赋范代数中由两个元素生成的含单位元的闭子代数是可分的。又设 $g : Omega times bb(R) -> bb(C)$ 联合可测，且对每个 $omega in Omega$，函数 $t mapsto g(omega, t)$ 连续；则使 $t mapsto g(omega, t)$ 在 $0$ 处实可微的 $omega in Omega$ 构成可测集。
]
#proof[
可分性来自两个元素生成的含单位元子代数是复多项式的像、再取闭包这一事实。可测性则由实可微性可用差商沿有理数列的极限来刻画得到。
]

#proposition[Lipschitz 型 Morera 判别法][
设 $h : bb(C) -> bb(C)$ 是全局 Lipschitz 函数，并且在正方形 $(0, 1) times (0, 1)$ 上几乎处处满足 Cauchy–Riemann 方程。则 $h$ 在该正方形上复可微。
]
#proof[
Lipschitz 连续性使 $h$ 沿几乎所有水平线与竖直线绝对连续，于是 Cauchy–Riemann 方程可以沿这些直线积分。由 Green 公式型的论证得到 $h$ 沿三角形回路的积分为零，再应用通常的 Morera 定理。
]

现在可以陈述本节的主要结果。

#theorem[Kowalski–Słodkowski 定理][
设 $A$ 为含单位元的复 Banach 代数，$F : A -> bb(C)$ 满足 $F(0) = 0$，且对任意 $x, y in A$，复数 $F(x) - F(y)$ 落在 $x - y$ 的谱中；等价地，对任意 $x, y$，
$ (F(x) - F(y)) dot 1 - (x - y) $
均不可逆。则 $F$ 是含单位元的 $bb(C)$-代数同态；特别地，$F$ 可加、复齐次并且保持乘法。
]
#proof[
由基本性质，$F$ 是 $1$-Lipschitz 的。固定 $a, b in A$，并把 $F$ 限制到由 $a, b$ 生成的闭子代数上；该子代数可分，而限制仍是加性谱函数。函数 $z mapsto F(a + z b)$ 是 Lipschitz 的，借助可测性与可微性引理可知它几乎处处满足 Cauchy–Riemann 方程，Lipschitz 型 Morera 判别法于是给出它的全纯性。又
$ (F(a + z b) - F(a)) / z in sigma(b) quad (z != 0), $
故这个商是取值于有界集 $sigma(b)$ 的整函数，只能是常数；比较 $a = 0$ 与一般情形即得可加性与复齐次性。$F$ 既是复线性的，谱条件 $F(x) in sigma(x)$ 便推出乘性。
]

作为最简单的例子，$A = bb(C)$ 时加性谱函数只能是恒等映射，因为此时 $sigma(z) = lr(\{ z \})$。因此，谱条件实际上排除了除代数同态之外的一切可能。

== 单射 Banach 空间与投影常数

设 $bb(K)$ 为实数域或复数域，本节的赋范空间都是 $bb(K)$-空间。对任意指标集 $I$，记 $ℓ_infinity(I)$ 为 $I$ 上有界函数构成的空间，其范数为上确界范数。

#definition[单射性与补性][
设 $X$ 为赋范空间，$λ >= 0$。称 $X$ 是 $λ$-单射的，如果对任意 Banach 空间 $Z$、任意线性子空间 $E subset Z$ 以及任意连续线性算子 $T : E -> X$，都存在连续线性算子 $T' : Z -> X$，它在 $E$ 上与 $T$ 一致并且 $norm(T') <= λ norm(T)$。若对每个 $ε > 0$，$X$ 都是 $(λ + ε)$-单射的，则称 $X$ 是 $λ^+$-单射的。设 $M$ 为 $X$ 的线性子空间；若存在限制在 $M$ 上为恒等的连续线性算子 $P : X -> M$ 且 $norm(P) <= λ$，则称 $M$ 在 $X$ 中是 $λ$-补的。$M$ 在 $X$ 中的相对投影常数 $λ(M, X)$ 是所有这类投影范数的下确界；若某个投影达到这个下确界，则称 $M$ 达到其相对投影常数。
]

#proposition[基本性质][
单射性关于常数单调，并在线性等距同构下保持不变；非平凡的 $λ$-单射或 $λ^+$-单射 Banach 空间必满足 $λ >= 1$。若 $X$ 完备，则只需对 Banach 空间的闭子空间上的算子作延拓。有限个 $λ$-单射空间的 $ℓ_infinity$-直和仍是 $λ$-单射的。补子空间总是闭的，且 $M$ 是 $λ$-补的当且仅当存在值域为 $M$、范数不超过 $λ$ 的幂等算子。
]
#proof[前两条由范数不等式直接得到；闭子空间情形用完备化处理；直和情形逐坐标延拓。]

对任意指标集 $I$，$ℓ_infinity(I)$ 是 $1$-单射的：所需的延拓可以逐坐标由 Hahn–Banach 定理得到。特别地，$bb(K)$ 是 $1$-单射的，而 $ℓ_1^3(bb(R))$ 中的二维零和超平面不是 $1$-单射的。若 $X$ 是 $λ$-单射空间而 $j : X -> Y$ 是到 Banach 空间 $Y$ 的线性等距嵌入，则 $j(X)$ 在 $Y$ 中是 $λ$-补的。

若 $X$ 线性等距同构于自身的 $ℓ_infinity$-直平方，则称 $X$ 是等距平方的。按奇偶下标把 $bb(N)$ 分成两份，可见对任意赋范空间 $E$，$ℓ_infinity(bb(N), E)$ 是等距平方的。

#lemma[可分空间的对偶嵌入][
设 $V$ 是可分赋范空间。则其连续对偶 $V^*$ 线性等距嵌入 $ℓ_infinity(bb(N))$，嵌入由泛函在闭单位球中一条可数稠密序列上的取值给出。
]
#proof[闭单位球中序列的稠密性保证对偶范数可以在这条序列上取到，而每个取值的绝对值都不超过泛函的范数。]

作为应用，$[0,1]$ 上的 $L^1$ 空间可分，因为连续函数在其中稠密；于是 $L^infinity([0,1])$ 线性等距嵌入 $ℓ_infinity(bb(N))$。反方向，把有界序列映为按二进壳层取常值的阶梯函数，得到 $ℓ_infinity(bb(N))$ 到 $L^infinity([0,1])$ 的线性等距嵌入，且两个嵌入的像互为 $1$-补子空间。把 $[0,1]$ 二等分还给出 $L^infinity([0,1])$ 的等距平方性；此外 $L^infinity([0,1])$ 本身是 $1$-单射的。

#lemma[超平面投影的秩一形式][
设 $f in X^*$ 非零，$P : X -> "ker" f$ 是保持 $"ker" f$ 中每点不动的连续线性投影。则存在唯一的 $z in X$ 满足 $f(z) = 1$，使得对一切 $x in X$ 有 $P(x) = x - f(x) z$，并且 $norm(P) <= 1 + norm(f) norm(z)$。特别地，赋范空间的每个闭超平面的相对投影常数不超过 $2$。
]
#proof[在 $P$ 下取 $z = x - P(x)$，其中 $f(x) = 1$；唯一性与范数估计由三角不等式得到。]

#theorem[Blatter–Cheney 公式][
设 $f in ℓ_infinity(bb(N))^*$，$norm(f) = 1$ 且 $f(z) = 1$。则 $f$ 唯一地分解为 $f = g + φ$，其中 $g in ℓ_1(bb(N))$ 由 $g(k) = f(e_k)$ 确定，$φ$ 在所有标准单位向量上为零，并且 $norm(g + φ) = norm(g) + norm(φ)$。此时由 $f$ 与 $z$ 确定的超平面投影的范数由一个用 $g$ 的坐标上确界族与 $φ$ 表达的显式公式给出；当 $f$ 纯奇异时，该范数等于 $1 + norm(z)$。
]
#proof[分解由标准单位向量张成的子空间上的取值与其零化子给出；范数可加性则通过在适当选取的符号序列上取上确界得到。]

#theorem[投影常数不可达到的闭超平面][
对每个 $α in (1, 2]$，存在 $ℓ_infinity(bb(N))$ 的闭超平面 $Y_0$，其相对投影常数等于 $α$，却不被任何连续线性投影达到。
]
#proof[取 $bb(N)$ 上的超滤子，由超滤子极限构造泛函及其 Cesàro 平均泛函，再把后者限制到密度为 $1$ 的集合所生成的滤子上得到新的超滤子泛函，二者之差的一半给出 $α = 2$ 的情形，并以适当的指示序列作横截向量。一般情形由这一构造结合 Blatter–Cheney 公式调整参数得到。]

#corollary[单射常数的分离][
上述超平面 $Y_0$ 是 $α^+$-单射的，但不是 $α$-单射的。
]
#proof[若 $Y$ 是 $1$-单射空间的补子空间，则 $Y$ 是 $λ(Y)^+$-单射的；反之，当相对投影常数有限而未被达到时，$Y$ 的单射常数给出严格的下界。两个方向合起来即得结论。]

== 布尔函数分析

设 $iota$ 为有限指标集，记 $Omega_iota = lr(\{ 0,1 \})^iota$，其上赋均匀概率测度。对 $S subset iota$ 令 $chi_S(x) = product_(i in S) sigma(x_i)$，其中 $sigma(0) = 1$，$sigma(1) = -1$。

#definition[Walsh–Fourier 演算][对 $f : Omega_iota -> bb(R)$ 置 $hat(f)(S) = bb(E)_x [f(x) chi_S(x)]$。特征族 $lr(\{ chi_S | S subset iota \})$ 是 $bb(R)^(Omega_iota)$ 的一组基，因而有反演公式 $f(x) = sum_(S subset iota) hat(f)(S) chi_S(x)$ 与 Plancherel 恒等式 $chevron.l f, g chevron.r = sum_S hat(f)(S) hat(g)(S)$。]

齐次第 $k$ 层投影 $f^(=k)$ 与权重 $W^k[f]$ 给出 $bb(E)[f^2] = sum_k W^k[f]$。离散导数 $D_i$ 把 $chi_S$ 乘以 $bb(1)_(i in S)$，坐标期望 $E_i$ 消去含 $i$ 的项。置 $"Inf"_i[f] = bb(E)[(D_i f)^2]$ 与 $I[f] = sum_i "Inf"_i[f]$，则 $"Var"[f] <= I[f]$，且等号成立当且仅当 $f$ 的 Fourier 次数不超过 $1$。卷积满足 $hat(f * g)(S) = hat(f)(S) hat(g)(S)$，逐点乘积的系数由对称差给出；复值情形只需把内积换成带共轭的形式。

对 $rho in bb(R)$，噪声算子 $T_rho f = sum_S rho^(abs(S)) hat(f)(S) chi_S$ 等价于乘积核 $K_rho(x,y) = product_i (1 + rho sigma(x_i) sigma(y_i))/2$ 的作用。它满足 $T_(rho_1) T_(rho_2) = T_(rho_1 rho_2)$，$T_(-1) f(x) = f(bar(x))$，与 $E_i$ 交换，与 $D_i$ 交换并带因子 $rho$；当 $abs(rho) <= 1$ 时它保正，并在每个 $L^p$ 上压缩。

#theorem[Bonami–Beckner 超压缩性][设 $1 < p <= q$。对一切 $f : Omega_iota -> bb(R)$ 有 $norm(T_rho f)_q <= norm(f)_p$ 当且仅当 $abs(rho) <= sqrt((p-1)/(q-1))$。]

#proof[先证两点情形，即 Gross 的两点不等式，再沿坐标张量化；超过阈值的反例由单坐标函数的张量幂给出。]

复参数情形类似：当 $1 <= p <= 2 <= q$ 时，$T_(i t)$ 为 $L^p -> L^q$ 压缩当且仅当 $abs(t) <= min(sqrt(p-1), 1/sqrt(q-1))$，Weissler 的二阶判据给出复参数情形的必要条件。特别地，次数不超过 $d$ 的 $f$ 满足 $norm(f)_q <= (q-1)^(d/2) norm(f)_2$（$q >= 2$）与 $norm(f)_2 <= 3^d norm(f)_1$。Figiel 的 Rademacher 投影不等式给出 $norm(f^(=l))_infinity <= k^l / l! norm(f)_infinity$（$f$ 的次数不超过 $k$），以及 $d <= k$ 时 $norm(f^(<=d))_infinity <= e k^d norm(f)_infinity$。与多线性扩张的极值原理及极化恒等式相结合，得到齐次第 $k$ 层的 Bohnenblust–Hille 不等式
$ (sum_(abs(S)=k) abs(hat(f)(S))^(2k/(k+1)))^((k+1)/(2k)) <= (sqrt(3))^(k-1) k^k norm(f^(=k))_infinity $
并由此得到与维数无关的次数 $d$ 情形的常数上界，指数 $2d/(d+1)$ 是最优的。初等对称 chaos $e_(n,d) = binom(n,d)^(-1/2) sum_(abs(S)=d) chi_S$ 满足三项递推，并随 $n -> infinity$ 在每个 $L^p$ 中收敛到 Hermite 多项式 $h_d$；由此得到最优超压缩常数的根尺度极限 $C_(2,q)(d)^(1/d) -> sqrt(q-1)$。

在有限 $bb(F)_2$-向量空间 $G$ 上，归一化自相关 $C_f(alpha) = abs(G)^(-1) sum_x sigma(f(x) + f(x+alpha))$ 与 Walsh 变换 $W_f$ 满足 Wiener–Khintchine 恒等式 $W_f(alpha)^2 = hat(C_f)(alpha)$；一阶与限制形式的 Poisson 求和公式把子空间上的谱和与对偶子空间上的自相关和联系起来。称 $f$ 为 bent 函数，若对一切 $alpha$ 有 $abs(W_f(alpha)) = 2^(-abs(iota)/2)$；这等价于 $C_f(u) = 0$ 对一切非零 $u$ 成立，而 bent 函数存在当且仅当变量个数为偶数。传播特征与弹性分别由 $C_f$ 与 $W_f$ 的消失刻画。

对单位 $L^2$ 范数的 $f$，权重 $hat(f)(S)^2$ 构成概率分布，其 Shannon 熵 $H(hat(f)^2)$ 与最小熵 $H_infinity(hat(f)^2)$ 满足 $H_infinity <= H$。Fourier 熵–影响猜想断言存在绝对常数 $C$ 使 $H(hat(f)^2) <= C I[f]$ 对一切布尔值函数成立；它推出最小熵版本，并在次数不超过 $1$ 与 junta 情形无条件成立。

在矩阵空间 $M_(n times ell)(bb(F)_2)$ 上，秩 $1$ 矩阵恰为非零外积 $u times.o v$，且分解唯一。沿秩 $1$ 特征作第 $1$ 层投影 $P_(=1) f$，总有 $bb(E)[(P_(=1) f)^2] <= bb(E)[f^2]$。

#theorem[Khot–Minzer–Safra 双线性超压缩不等式][若 $f$ 是基不变的 $(1,eta)$-伪随机布尔函数，$eta >= 0$，则 $bb(E)[(P_(=1) f)^2] <= 5 eta^(1/2) bb(E)[f]$。]

#proof[把四阶矩按平衡四元组分解，得 $bb(E)[(P_(=1) f)^4] <= 9 y^2 + 2 eta^2 y$，其中 $y = bb(E)[(P_(=1) f)^2]$；再与两步 Cauchy–Schwarz 不等式 $y^4 <= bb(E)[f]^3 bb(E)[(P_(=1) f)^4]$ 联立即可。]

Kahn–Kalai–Linial 定理断言存在绝对常数 $c > 0$，使每个非恒定的布尔值函数 $f$ 满足 $max_i "Inf"_i[f] >= c "Var"[f] log abs(iota)/abs(iota)$；其平方影响形式及由它推出的边等周不等式同样成立，证明思路是用超压缩性控制高次 Fourier 层的能量，再与总影响相平衡。

Eldan–Gross 与 Talagrand 的敏感性不等式给出 $bb(E)[sqrt("sens"_f)] >= c "Var"[f]$ 以及到单调函数距离的估计 $epsilon(f) <= c bb(E)[sqrt("sens"^-_f)]$，其中 $c$ 为绝对常数；单侧与有向的版本分别借助单侧敏感坐标集与坐标排序算子。FKN 定理断言布尔值函数 $f$ 存在常数或带符号的独裁函数 $h$ 使 $bb(E)[(f-h)^2] <= 600 bb(E)[(f-f^(<=1))^2]$；Friedgut 的 junta 逼近定理则给出由总影响控制大小的坐标集，使其上的 junta 与 $f$ 的不一致概率任意小。

#example[奇数多数函数][$"Maj"_(2k+1)$ 平衡，且每个坐标影响为 $binom(2k,k)/2^(2k)$，故 $I["Maj"_(2k+1)] = (2k+1) binom(2k,k)/2^(2k) = Theta(sqrt(2k+1))$。]

== 圆盘上的 Bohr 现象与 Bohr 半径

设 $bb(D)$ 为复平面上的开单位圆盘，记 $cal(B)$ 为 $bb(D)$ 上全纯且模长不超过 $1$ 的函数类。最大模原理给出如下二分：若 $f in cal(B)$，则要么 $abs(f(z)) < 1$ 在 $bb(D)$ 上处处成立，要么 $f$ 是模长为 $1$ 的常数；特别地，当 $abs(f(0)) = 1$ 时，$f$ 的所有正阶系数均为零。若 $f(z) = sum_(n=0)^infinity a_n z^n$，则 $a_n = (n!)^(-1) f^((n))(0)$，且对每个 $r < 1$ 该级数绝对收敛。

#definition[Bohr 优级数与圆盘面积][对 $0 <= r < 1$，定义 $f$ 的 Bohr 优级数 $M_f(r) = sum_(n=0)^infinity abs(a_n) r^n$，以及面积泛函 $S_f(r) = integral_(abs(z) < r) abs(f'(z))^2 dif A(z)$，其中 $dif A$ 为平面 Lebesgue 测度。]

逐项取模的三角不等式给出 $abs(f(z)) <= M_f(abs(z))$，故优级数是函数值的径向控制。面积泛函可由系数精确表示为
$ S_f(r) / pi = sum_(n=1)^infinity n abs(a_n)^2 r^(2 n) $，
因而它关于半径单调不减，并在导数被逐点控制时保持相应的单调性。

#lemma[Wiener 系数不等式][若 $f in cal(B)$，则对每个 $n >= 1$ 有 $abs(a_n) <= 1 - abs(a_0)^2$，并且 $sum_(n=0)^infinity abs(a_n)^2 <= 1$。此外有 Schwarz–Pick 估计 $abs(f(z)) <= (abs(z) + abs(f(0))) / (1 + abs(z) abs(f(0)))$。]

#proof[前两式分别由以原点为中心的 Schwarz–Pick 估计与径向 Parseval 恒等式得到。令 $h_a(z) = (a - z) / (1 - a z)$，则 $h_a(z^n)$ 说明系数界对每个阶数与每个初值模长都是最佳的。]

#theorem[经典 Bohr 不等式][若 $f in cal(B)$，则对 $0 <= r <= 1/3$ 有 $M_f(r) <= 1$。常数 $1/3$ 是最佳半径：对每个 $1/3 < r < 1$，存在实参数 $0 < a < 1$，使圆盘自同构 $h_a$ 满足 $M_(h_a)(r) > 1$。]

#proof[将级数按 $n = 0$、$n = 1$ 与 $n >= 2$ 分段，对前两段用 Cauchy 估计，对尾部用 Wiener 系数不等式与平方可和性，即得 $r <= 1/3$ 时的界。又 $M_(h_a)(r) = a + (1 - a^2) r / (1 - a r)$，令 $a$ 趋于 $1$ 便得到半径的最佳性。]

#theorem[系数与面积的精确化][设 $f in cal(B)$，$c = abs(f(0))$。则对 $0 <= u <= 1$ 有 $sum_(n=0)^infinity n abs(a_n)^2 u^n <= u (1 - c^2)^2 / (1 - c^2 u)$；对 $0 <= r <= 1 / sqrt(2)$ 有 $S_f(r) / pi <= r^2 (1 - c^2)^2 / (1 - c^2 r^2)^2$；对每个 $m >= 0$ 有 $abs(a_(2 m + 1)) + sum_(k=0)^m abs(a_k)^2 <= 1$。]

#proof[第一式是加权平方系数不等式，第二式由它与面积级数表示相加得到；两者在 $h_a$ 上均取等号，而函数 $z^2$ 说明阈值 $1 / sqrt(2)$ 不能再增大。第三式来自有限 Toeplitz 压缩，并同样由 Möbius 映射达到等号。]

除上述形式外，还有以尾部级数与函数值偏差表述的各类精确化：它们在 $r <= 1/3$ 上改进经典不等式，并在 $h_a$ 上给出相应的等号情形。若 $h = g compose omega$，其中 $omega$ 是 Schwarz 映射，则对 $r <= 1/3$ 有 $M_h(r) <= M_g(r)$，且一阶尾部也满足同一控制；高阶尾部的相应结论不成立。

高阶导数也受同一几何控制。若 $f in cal(B)$，则对任意 $n >= 1$ 与 $z in bb(D)$ 有
$ abs(f^((n))(z)) / n! <= (1 - abs(f(z))^2) / ((1 - abs(z))^(n-1) (1 - abs(z)^2)) $。
常数因子可由圆盘自同构及其幂复合达到。若全纯函数 $p$ 满足 $op("Re") p(z) <= 1$，则 $abs(a_n) <= 2 (1 - op("Re") p(0))$，并且 $abs(p(z) - p(0)) <= 2 (1 - op("Re") p(0)) abs(z) / (1 - abs(z))$；这两个估计在半平面极值函数上取等号。

系数控制还可沿导数比较传递。设 $h$ 与 $g$ 在 $bb(D)$ 上全纯，且 $abs(g'(z)) <= k abs(h'(z))$，其中 $k >= 0$，则相应的加权平方系数和、一次尾部优级数均被 $k$ 乘以 $h$ 的对应量控制；在 $h$ 取值于闭单位圆盘时，这给出 $g$ 的尾部级数不超过 $k (1 - abs(h(0))^2) r / (1 - r)$。若更强地有 $abs(g'(z)) <= k abs(z h'(z))$，则在 $r <= 1/3$ 上得到导数型 Bohr 不等式。逐点模长控制 $abs(F) <= abs(G)$ 还可分解为 $F = psi G$，其中 $psi$ 全纯且取值于闭单位圆盘，这一分解以及 Schwarz 映射的复合把上述结论统一在从属关系之下。

#corollary[相关的最佳半径][Rogosinski 部分和满足 $abs(sum_(n=0)^(N-1) a_n z^n) <= 1$（$abs(z) <= 1/2$），且 $1/2$ 最佳。偏移圆盘 $Omega_gamma = lr(\{ z | abs(z + gamma / (1 - gamma)) < 1 / (1 - gamma) \})$ 的 Bohr 半径为 $(1 + gamma) / (3 + gamma)$，$0 <= gamma < 1$。解析 Cesàro 算子 $cal(C) f(z) = sum_(n=0)^infinity (n + 1)^(-1) (sum_(k=0)^n a_k) z^n$ 的 Bohr 半径是方程 $2 x = 3 (1 - x) op("ln")(1 / (1 - x))$ 在 $(0, 1)$ 内的唯一解，它介于 $1/2$ 与 $3/5$ 之间，约为 $0.5335$。]

#proof[部分和的界由非负的余弦核与 Parseval 恒等式得到，偏移圆盘的情形经仿射与 Möbius 参数化化归为单位圆盘，Cesàro 算子的结论则由其积分表示与 Möbius 极值函数的闭式优级数推出。]

== 单位圆盘上的 Hardy 空间与 Bergman 空间

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，$dif A$ 为其面积测度，$bb(T)$ 为单位圆周，$dif sigma$ 为 $bb(T)$ 上的归一化弧长测度。对圆盘上的全纯函数 $f$ 及 $0 <= r < 1$，记圆周 $L^p$ 均值
$ M_p(r, f) = frac(1, 2 pi) integral_0^(2 pi) abs(f(r e^(i theta)))^p dif theta. $

#definition[Hardy 空间][设 $0 < p < infinity$。$H^p(bb(D))$ 是由所有满足 $sup_(0 <= r < 1) M_p(r, f) < infinity$ 的全纯函数组成的 $bb(C)$-线性空间，赋拟范数 $norm(f) = (sup_(0 <= r < 1) M_p(r, f))^(1/p)$。当 $1 <= p < infinity$ 时它是 Banach 空间；当 $0 < p < 1$ 时它按距离 $norm(f - g)^p$ 成为完备的平移不变 F-空间。]

点值泛函总是连续的：对 $z in bb(D)$ 有
$ abs(f(z)) <= lr((frac(1 + abs(z), 1 - abs(z))))^(1/p) norm(f). $
此外每个 $f in H^p(bb(D))$ 均可写成 $f = u_1 u_2$，其中 $u_1, u_2 in H^(2p)(bb(D))$ 且 $norm(u_j) <= norm(f)^(1/2)$。该分解把一般指数的问题化为平方可积情形。

#theorem[径向边界极限][设 $0 < p < infinity$ 且 $f in H^p(bb(D))$。则当 $r$ 递增趋于 $1$ 时，$f(r e^(i theta))$ 对几乎处处的 $theta$ 收敛于边界函数 $f^*$，且 $f^* in L^p(bb(T))$，
$ norm(f)^p = integral_(bb(T)) abs(f^*(zeta))^p dif sigma(zeta), quad integral_(bb(T)) abs(f(r zeta) - f^*(zeta))^p dif sigma(zeta) -> 0. $]
#proof[借助平方根分解可设 $p$ 足够大；此时由径向切片的一致有界性与 Fatou 定理得到几乎处处的极限，边界函数的可积性以及切片按 $L^p$ 收敛则由有界全纯函数的逼近与单调性推出。]

#theorem[Littlewood–Paley 公式][设 $1 <= p < infinity$，$f$ 在 $bb(D)$ 上全纯。则 $f in H^p(bb(D))$ 当且仅当函数
$ z mapsto abs(f(z))^(p - 2) abs(f'(z))^2 log frac(1, abs(z)) $
关于面积测度可积；此时
$ norm(f)^p = abs(f(0))^p + frac(p^2, 2) integral_(bb(D)) abs(f(z))^(p - 2) abs(f'(z))^2 log frac(1, abs(z)) dif A(z). $]
#proof[在半径 $r$ 的圆盘上对 $M_p(r, f)$ 作分部积分，得到含对数面积积分的定量恒等式，再令 $r$ 趋于 $1$。]

由此得到一串连续嵌入：Dirichlet 空间 $D^2(bb(D))$ 连续嵌入 BMOA 空间，BMOA 空间连续嵌入每个 $H^p(bb(D))$。

#definition[加权 Bergman 空间][设 $alpha > -1$，$1 <= p < infinity$。在 $bb(D)$ 上取测度 $dif A_alpha (z) = (1 - abs(z)^2)^alpha dif A(z)$，其总质量为 $frac(1, alpha + 1)$。$A_alpha^p(bb(D))$ 是由所有满足 $integral_(bb(D)) abs(f)^p dif A_alpha < infinity$ 的全纯函数组成的 Banach 空间，范数取 $L^p$ 范数。]

点值估计
$ abs(f(z)) <= (alpha + 1)^(1/p) (1 - abs(z)^2)^(-(alpha + 2)/p) norm(f) $
是最佳的，单项式的范数可由 Gamma 函数精确算出。函数由其在原点的 Taylor 级数唯一决定，解析多项式在其中稠密，径向膨胀算子 $f mapsto (z mapsto f(r z))$ 是收缩算子并随 $r$ 趋于 $1$ 强连续。$H^p(bb(D))$ 以范数不超过 $(alpha + 1)^(-1/p)$ 的方式连续嵌入 $A_alpha^p(bb(D))$。

#theorem[复合算子的范数][设 $phi$ 是 $bb(D)$ 的全纯自映射。则 $C_phi f = f compose phi$ 是 $A_alpha^p(bb(D))$ 上的有界算子，并且
$ lr((frac(1, 1 - abs(phi(0))^2)))^((alpha + 2)/p) <= norm(C_phi) <= lr((frac(1 + abs(phi(0)), 1 - abs(phi(0)))))^((alpha + 2)/p). $
特别地，若 $phi(0) = 0$，则 $norm(C_phi) = 1$。]
#proof[上界由保原点自映射情形的 Littlewood 从属原理与 Möbius 共轭给出；下界取归一化的核函数作为检验函数。]

在 $p = 2$ 时这些空间具有 Hilbert 结构。

#theorem[加权 Bergman 投影][设 $alpha > -1$。则 $A_alpha^2(bb(D))$ 是 $L^2(bb(D), dif A_alpha)$ 的闭子空间，
$ K_alpha (z, w) = (alpha + 1) (1 - bar(z) w)^(-(alpha + 2)) $
是其再生核，而 $n$ 阶导数的再生核由 $w^n (1 - bar(z) w)^(-(alpha + n + 2))$ 乘以相应常数给出。正交投影 $P_alpha$ 是范数等于 $1$ 的自伴幂等算子。]
#proof[单项式 $z^n$ 在该空间中两两正交且范数可精确计算，由此得到完备正交基与核函数的展开；闭性由点值泛函的连续性得到。]

更一般地，对几乎处处可测、严格正且有限、倒数局部可积的权 $w$，令 $dif mu_w = w dif A$；测度加权的解析与调和 Bergman 空间 $A^2(w)$、$b^2(w)$ 都是 Hilbert 空间，并具有 Riesz 再生核。对标准径向权 $w(z) = (alpha + 1)(1 - abs(z)^2)^alpha$，调和空间中的每个元素唯一地分解为 $g + bar(h)$，其中 $g, h$ 全纯且 $g(0) = 0$。

Taylor 系数在 $H^p$ 中满足 $abs(hat(f)(n)) <= C (n + 1)^(1/p) norm(f)$，$p = 2$ 时有 Parseval 恒等式。对 $0 < p <= 2$，置 $s = 1/p - 1/2$，则加权平方和 $sum_(n >= 0) (1 + n^2)^(-s) abs(hat(f)(n))^2$ 收敛，且指数 $s$ 不能减小。复合与 Nevanlinna 计数函数相联系：若 $phi$ 是圆盘的全纯自映射，则对 $g in H^2(bb(D))$，
$ norm(g compose phi)^2 = abs(g(phi(0)))^2 + 2 integral_(bb(D)) abs(g'(w))^2 N_phi (w) dif A(w), $
其中 $N_phi$ 按零点重数计数。

边界值还给出算子理论：对 $1 < p < infinity$，M. Riesz 投影 $P_+$ 是 $L^p(bb(T))$ 上的有界算子，它保持非负 Fourier 模态并在 $H^p(bb(D))$ 的边界值上恒等。于是对每个 $phi in L^infinity(bb(T))$，Toeplitz 算子 $T_phi f = P_+(phi f^*)$ 在 $H^p(bb(D))$ 上有界；当符号为解析函数时它是乘法算子，当符号为共轭解析函数时它按符号的乘法性质复合。在 $p = 2$ 时其范数不超过符号范数。

边界奇性由幂函数给出：$z mapsto (1 - z)^(-s)$ 属于 $H^p(bb(D))$ 当且仅当 $Re s < 1/p$，属于 $A^p(bb(D))$ 当且仅当 $p Re s < 2$。多项式在 $H^p(bb(D))$ 中稠密，但在 $H^infinity(bb(D))$ 中不稠密。若把圆周均值限制在一段弧 $[A, B]$ 上，则得到局部化 Hardy 空间 $H^p_[A, B]$；它与各指数的交空间都是完备的 Baire 空间，弧长不小于 $2 pi$ 时与通常的 $H^p$ 空间等价。

== 右半平面 Hardy 空间、模型空间与近不变子空间

设 $bb(T)$ 为单位圆周并赋归一化 Haar 测度 $m$，$H^2(bb(T))$ 为其 Hardy 空间，$S$ 与 $S^dagger$ 分别为移位算子及其伴随。对 $theta in L^infinity(bb(T))$，以 $T_theta$ 记符号为 $theta$ 的 Toeplitz 算子。称子空间 $M subset H^2(bb(T))$ 是近 $S^dagger$-不变的，如果对每个 $f in M$，由 $F_f(0) = 0$ 可推出 $S^dagger f in M$；这等价于：凡满足 $S g in M$ 的 $g$ 必属于 $M$。更一般地，对有界线性算子 $T$ 称 $M$ 近 $T$-不变，如果 $T g in M$ 蕴含 $g in M$；这一性质对有限多个算子的幂的乘积封闭，并在相似变换下保持不变，对单参数算子族也有相应的半群版本。特别地，每个 Toeplitz 核 $"ker" T_F$ 对任意内乘子 $theta$ 近 $T_theta$-不变，因而在 $ker T_F$ 中除以 $theta$ 仍然留在 $ker T_F$ 中。

#definition[Cayley 变换与右半平面 Hardy 空间][
映射 $c(z) = (1 - z)/(1 + z)$ 是单位圆盘 $bb(D)$ 到开右半平面 $bb(C)_+ = lr(\{ s in bb(C) | "Re" s > 0 \})$ 的对合全纯双射，其逆为 $c(s) = (1 - s)/(1 + s)$。它在边界上诱导可测嵌入 $bb(R) arrow.r.hook bb(T)$，把 $y$ 送到 $-"arctan"(y)/pi$ 模 $1$ 的剩余类，其逆在 $(-1/2, 1/2]$ 上由 $t |-> -"tan"(pi t)$ 给出，并满足相应的变量替换公式。右半平面 Hardy 空间 $H^2(bb(C)_+)$ 定义为圆盘 Hardy 空间在酉同构 $V : L^2(bb(T), m) tilde.eq L^2(bb(R), dif y)$ 下的像；它是 $L^2(bb(R), dif y)$ 的闭子空间。
]

同一映射给出 $L^infinity$ 上的等距星代数同构，把圆盘乘子代数变为半平面乘子代数 $H^infinity(bb(C)_+)$。半平面 Toeplitz 算子满足 $T_b^dagger = T_(bar(b))$ 与 $norm(T_b) = norm(b)_infinity$，当 $b$ 为内乘子时 $T_b$ 是等距算子。每个 $g in H^2(bb(C)_+)$ 经 $c$ 延拓为 $bb(C)_+$ 上的全纯函数，此延拓唯一决定 $g$，并满足精确的点态估计 $abs(g(s)) <= norm(g)/(2 sqrt(pi "Re" s))$；若 $g(s)$ 沿 $bb(C)_+$ 趋于 $i y$ 时对几乎处处的 $y$ 收敛于 $b(y)$，则 $b$ 是 $g$ 在 $L^2(bb(R), dif y)$ 中的边界代表。

#theorem[再生核与导数核][
对 $w in bb(C)_+$，Szegő 核 $k_w in H^2(bb(C)_+)$ 的全纯延拓为 $s |-> 1/(2 pi (s + bar(w)))$，满足 $chevron.l k_w, f chevron.r = f(w)$、$chevron.l f, k_w chevron.r = bar(f(w))$ 与 $norm(k_w)^2 = 1/(4 pi "Re" w)$，并在边界上取几乎处处值，给出积分形式的 Cauchy 再生公式。对每个 $n in bb(N)$，导数核 $k_(w,n)$ 满足 $chevron.l k_(w,n), f chevron.r = ((-1)^n)/(n!) f^((n))(w)$，$n = 0$ 时它与 $k_w$ 重合。特别地，$r_n(s) = (1 + s)^(-(n + 1))$ 属于 $H^2(bb(C)_+)$，$norm(r_0)^2 = pi$，而它在圆盘上对应 $(sqrt(pi)/2^n)(1 + z)^n$。
]

#proof[这些核由圆盘上的 Szegő 核与导数核经 $c$ 搬运得到，范数公式由边界变量替换直接算出。]

#theorem[模型空间的结构][
设 $theta in L^infinity(bb(T))$，令 $K_theta = ("ran" T_theta)^perp$。则 $f in K_theta$ 当且仅当 $T_(bar(theta)) f = 0$；若 $theta$ 为内乘子，则 $K_theta^perp = "ran" T_theta$，$K_theta$ 上的正交投影为 $I - T_theta T_(bar(theta))$，且 $K_theta = \{0\}$ 当且仅当 $theta$ 是模为 $1$ 的常数。对两个内乘子有正交分解 $K_(theta_1 theta_2) = K_(theta_1) plus.o T_(theta_1)(K_(theta_2))$。模型空间在 $S^dagger$ 下不变；反之，每个真闭 $S^dagger$-不变子空间都是某个内乘子的模型空间。
]

#proof[分解由 $T_(theta_1)$ 的等距性与值域的正交补刻画得到；不变性与反向刻画是 Beurling 定理的对偶形式。]

压缩移位 $S_theta = P_theta S bar.v_(K_theta)$ 满足 $S_theta^dagger = S^dagger bar.v_(K_theta)$，其幂是 $S^n$ 的压缩，并且 $norm((S_theta^dagger)^n f) -> 0$；映射 $phi |-> phi(S_theta) = P_theta T_phi bar.v_(K_theta)$ 给出 $H^infinity(bb(T))$ 的函数演算。反线性等距对合 $C_theta f(zeta) = theta(zeta) bar(zeta f(zeta))$ 满足 $C_theta S_theta = S_theta^dagger C_theta$。再生核 $k_w^theta = P_theta k_w$ 在 $K_theta$ 上再生函数值，并满足 $norm(k_w^theta)^2 = (1 - abs(F_(T_theta e_0)(w))^2)/(1 - abs(w)^2)$，由此得到 $K_theta$ 上的精确点态估计；单项式模型空间给出 $K_(e_n) = "span"\{e_0, dots, e_(n - 1)\}$。

#theorem[Hitt 刻画定理][
设 $M subset H^2(bb(T))$ 为闭的近 $S^dagger$-不变子空间，$M_0 = M inter "ran" S$。若 $M != \{0\}$，则 $M_0$ 是 $M$ 的真子空间，且 $M = M_0 plus.o bb(C) u$，其中 $u$ 是与 $M_0$ 正交的唯一单位向量，且 $F_u(0)$ 为正实数。Hitt 压缩 $W f = S^dagger (f - chevron.l u, f chevron.r u)$ 是 $M$ 上的压缩，而 $J : M -> H^2(bb(T))$，$hat(J f)(j) = chevron.l u, W^j f chevron.r$，是压缩并刻画 $M$。反之，给定满足 $F_u(0) != 0$ 的 $u$、闭 $S^dagger$-不变子空间 $K$ 以及到 $H^2(bb(T))$ 的线性等距 $Phi$，按此方式构造的子空间是闭的近 $S^dagger$-不变子空间。
]

#proof[亏损空间 $M without M_0$ 的维数为一由近不变性与 $S^dagger$ 的核为一维得到；压缩性与反向构造由 $W$ 的定义与 $S^dagger$-不变性直接验证。]

#theorem[Frostman 定理][
设 $phi$ 为内函数，$w in bb(D)$，其 Frostman 位移为 $phi_w(z) = (phi(z) - w)/(1 - bar(w) phi(z))$，它仍为内函数。则对每个 $s in (0, 1)$ 与几乎处处的角度，$phi_(s e^{i theta})$ 是 Blaschke 乘积；对面积几乎处处的 $zeta in bb(D)$，$phi_zeta$ 是 Blaschke 乘积，取负的位移 $z |-> (zeta - phi(z))/(1 - bar(zeta) phi(z))$ 时结论相同。判据为：内函数 $phi$ 是 Blaschke 乘积，当且仅当存在 $r_n -> 1$ 使圆周平均 $(1/(2 pi)) integral_0^(2 pi) log abs(phi(r_n e^{i theta})) dif theta$ 趋于 $0$；对 Blaschke 乘积，该平均沿 $r -> 1$ 收敛于 $0$。若 $phi$ 非常数且不是圆盘自同构，则对面积几乎处处的 $zeta$，$phi^(-1)(zeta) inter bb(D)$ 至少含有两个点。
]

#proof[平均对数模判据由 Jensen 公式与内函数的边界性质给出；圆周上的结论由该判据与径向极限得到，圆盘情形再经极坐标积分推出。]

在边界乘子的语言中，若 $theta in L^infinity(bb(T))$ 为内乘子，则 $t |-> (theta(t) - w)/(1 - bar(w) theta(t))$ 仍为内乘子，且对面积几乎处处的 $zeta$ 它是 Blaschke 乘子；非恒定的内乘子恰是圆盘函数把 $bb(D)$ 映入 $bb(D)$ 的那些。

#corollary[Paley–Wiener 变换与 Lax 定理][
Laplace 变换给出酉同构 $cal(L) : L^2(0, infinity) tilde.eq H^2(bb(C)_+)$，把右移半群 $S(t) f(x) = f(x - t)$ 变为乘法半群 $M(t) = T_(e^{-i t y})$，后者在 $bb(C)_+$ 上是乘以 $e^{-t s}$ 的等距算子；圆盘一侧对应的是由奇异内函数 $z |-> exp(-t (1 - z)/(1 + z))$ 生成的等距半群。闭子空间 $M subset H^2(bb(C)_+)$ 对所有 $M(t)$ 不变，当且仅当它是某个内乘子 $b$ 的半平面模型空间 $K_b = ("ran" T_b)^perp$；圆盘一侧有以 $K_theta$ 表述的对偶刻画。
]

#proof[酉性是 Plancherel 定理在半轴上的形式；Lax 的刻画由半群不变性归结为 Beurling 定理的对偶形式。]

== 对数容量与对数势

设 $A subset.eq bb(C)$ 非空有界。对 $n >= 1$，令 $t_n (A)$ 为所有 $n$ 次首一复系数多项式在 $A$ 上的一致模界 $sup_(z in A) abs(P(z))$ 的下确界。

#definition[Chebyshev 数与对数容量][称 $c(A) = inf_(n >= 1) t_n (A)^(1/n)$ 为 $A$ 的对数容量；空集与无界集上约定 $t_n$ 与 $c$ 均取值 $0$。]

#theorem[Fekete 极限定理][对有界集 $A$ 有 $t_(m+n) (A) <= t_m (A) t_n (A)$，且 $lim_(n -> infinity) t_n (A)^(1/n) = c(A)$。若 $K$ 非空紧，则存在 $n$ 次首一多项式在 $K$ 上处处满足 $abs(P(z)) <= t_n (K)$。]

#proof[次可乘性由两个极值多项式相乘得到，次可加引理给出极限存在且等于下确界；紧集上的达到性来自多项式系数空间上的紧性。]

容量对包含关系单调、对闭包不变，有限集的容量为零。若 $f$ 为 $L$-Lipschitz 映射，则 $c(f(A)) <= L c(A)$；对任意 $a, b in bb(C)$ 有 $c(a A + b) = abs(a) c(A)$。

#theorem[容量与直径和面积][对任意有界集 $A$，
$ sqrt(frac(op("vol")(A), pi)) <= c(A) <= frac(op("diam")(A), 2) $；
若 $A$ 连通，则 $c(A) >= frac(op("diam")(A), 4)$。]

#proof[面积下界由 Cauchy 变换的 Ahlfors–Beurling 估计 $abs(integral_A frac(dif w, w - z)) <= sqrt(frac(op("vol")(A), pi))$ 推出，直径界则借助外部共形映射在无穷远处的归一化。]

圆与闭圆盘的容量等于其半径，线段的容量等于其长度的四分之一，半轴为 $a_1, a_2$ 的椭圆的容量为 $(a_1 + a_2)/2$。闭圆盘使面积不等式取等，而线段面积为零、容量为正。容量趋于零的集合序列，其平面面积也趋于零。

对 Jordan 域 $D$，其闭包的容量等于外共形容量：外部共形映射 $Psi_D$ 满足 $Psi_D (z)/z -> 1/c(overline(D))$。若 $K$ 是 Jordan 域的闭包或非退化线段，则 $phi_K = c(K) Psi_K$ 是 $K$ 的补集到半径 $c(K)$ 的闭圆盘之补集的双全纯映射，且 $phi_K (z)/z -> 1$。其外 Green 势 $Phi_K$ 在 $K$ 上等于 $c(K)$，在 $K$ 外等于 $norm(phi_K (z))$；对半径 $r$ 的闭圆盘有 $Phi (z) = max(r, norm(z - z_0))$。

在此类 $K$ 上取 $S$ 个 Fejér 点 $zeta_1, dots, zeta_S$，其节点多项式 $Pi_S (z) = product_(k=1)^S (z - zeta_k)$ 满足 Walsh 定理：$norm(Pi_S (z))^(1/S)$ 在 $K$ 的补集的紧子集上一致收敛于 $Phi_K (z)$，在 $K$ 上其上极限不超过 $c(K)$。

#definition[对数势][设 $mu$ 为 $bb(C)$ 上紧支的有限 Borel 测度。其对数势为 $U^mu (z) = integral_(bb(C)) (-log norm(z - w)) dif mu(w)$，允许取值 $plus.minus infinity$；当 $mu({z}) = 0$ 且核可积时它与通常的积分一致。]

记 $mu_"arcsine"$ 为 $[-1, 1]$ 上的平衡反正弦测度，$mu_"unif"$ 为其上的归一化 Lebesgue 测度。则 $U^(mu_"arcsine") (z) = log 2 - log R(z)$，其中 $R(z) = s + sqrt(s^2 - 1)$，$s = (norm(z + 1) + norm(z - 1))/2$，在 $[-1, 1]$ 上该势恒为 $log 2$。均匀测度的势在全平面上连续，在 $[-1, 1]$ 上满足 $1 - log 2 <= U^(mu_"unif") <= 1$。

#theorem[下降原理与严格最小原理][设紧支有限 Borel 测度 $mu_i$ 弱收敛于 $mu$ 且 $z_i -> z$，则 $U_*^mu (z) <= op("liminf")_(i -> infinity) U_*^(mu_i) (z_i)$。若 $mu != nu$ 是实轴上紧支、等质量、势连续的有限测度，则 $U^nu - U^mu$ 在某处严格为正；若闭集 $F subset.eq bb(R)$ 为真子集，且 $nu(A) <= mu(A)$ 对一切 $A subset.eq bb(R) without F$ 的 Borel 集成立，则 $U^nu - U^mu$ 在 $bb(C) without F$ 上次调和，而 $U^mu - U^nu$ 在该区域上严格为正。]

#proof[正部对数核下半连续且非负，由 Fatou 引理得下降原理；势差在支集之外调和，在支集附近借助连续性与控制条件作次调和延拓，再结合无穷远处的渐近与 $bb(C) without F$ 的连通性。]

实轴上紧支的有限测度若被紧集上的 Lebesgue 测度的常数倍控制，则其势在全平面连续且 $-U^mu$ 次调和；互对数能量 $I(mu, nu) = integral U^nu dif mu$ 在此类测度上对称且严格正定。若首一节点多项式 $P_i$ 的次数为 $n_i$，节点测度弱收敛于 $mu$，则 $n_i^(-1) log norm(P_i)_([-1, 1]) -> -inf_(x in [-1, 1]) U_*^mu (x)$，且该下确界被取到。实节点上的 Banach 空间值 Lagrange 插值在 Bernstein 椭圆的紧子集上以指数速率弱星收敛，误差由围道积分给出。

最后考虑单位圆盘上的对数 Carleson 测度。记 $bb(D)$ 为开单位圆盘；对 $0 < ell <= 1$，开 Carleson 盒 $S^compose (a, ell) = lr(\{ z in bb(D) : norm(z) > 1 - ell, "arg" z in "arc"(a, ell) \})$。若存在常数 $C$ 使 $nu(S^compose (a, ell)) (log frac(e, ell))^alpha / ell^s <= C$ 对一切 $a$ 与 $ell$ 成立，则称 $nu$ 为 $(alpha, s)$-对数 Carleson 测度；若上确界随 $ell -> 0$ 趋于零，则称其消失。一维版本以 $[t, 1)$ 代替 Carleson 盒；$[0, 1)$ 上的 Lebesgue 测度满足 $(0, 1)$ 条件，但对任意 $alpha > 0$ 不满足 $(alpha, 1)$ 条件。

#theorem[对数 Carleson 测度的再生核刻画][设 $0 <= alpha$，$0 < s$，$0 < t$，$nu$ 为集中在 $bb(D)$ 上的有限 Borel 测度。则 $nu$ 是 $(alpha, s)$-对数 Carleson 测度，当且仅当
$ (log frac(e, 1 - norm(a)^2))^alpha integral_(bb(D)) frac((1 - norm(a)^2)^t, norm(1 - overline(a) z)^(s + t)) dif nu(z) <= C $
对 $a in bb(D)$ 一致成立；消失性等价于该量在 $norm(a) -> 1$ 时趋于 $0$。]

#proof[将再生核的模平方在 Carleson 盒上积分并作盒覆盖即可互相推出。]

== 测度的 Cauchy 变换、非阿基米德 Nevanlinna 理论与正规族

设 $mu$ 为 $bb(C)$ 上的有限 Borel 测度。Cauchy 变换把测度的各阶矩与支集的几何联系起来。

#definition[测度的 Cauchy 变换][设 $mu$ 为 $bb(C)$ 上的有限 Borel 测度，定义
$ C^mu(z) = integral frac(1, z - y) dif mu(y) . $
对有限符号测度 $s = s^+ - s^-$，由其 Jordan 分解定义 $C^s = C^(s^+) - C^(s^-)$。]

#theorem[Cauchy 变换的解析性][设 $mu$ 为 $bb(C)$ 上的有限测度。则 $C^mu$ 在支集的补集上全纯，且
$ (C^mu)'(z) = - integral frac(1, (z - y)^2) dif mu(y) . $
若 $mu$ 的支集含于半径 $r$ 的闭圆盘，则当 $norm(z) > r$ 时有洛朗（矩）展开
$ C^mu(z) = sum_(k >= 0) frac(m_k(mu), z^(k+1)), quad m_k(mu) = integral y^k dif mu(y) , $
并且 $z C^mu(z) -> mu(bb(C))$（$norm(z) -> infinity$）。若 $mu$ 非零且支集含于实凸紧集 $S$，则 $C^mu$ 在 $S$ 外没有零点。]

#proof[在远离支集的局部区域上，被积函数关于 $z$ 全纯且一致有界，故可在积分号下求导；把 $1/(z-y)$ 展开成几何级数并逐项积分即得矩展开，符号测度的情形由 Jordan 分解归结为正测度。]

若 $mu$ 是支集含于半径 $r$ 的闭圆盘的概率测度，则当 $2r < R <= norm(z)$ 时有
$ frac(1 - r/R, (1 + r/R)^2) <= norm(z C^mu(z)) <= frac(R, R - r), quad norm(z^2 (C^mu)'(z)) < 4 . $
对总质量为 $1$ 的符号测度，只要 $r$ 与其全变差质量之和严格小于 $norm(z)$，其 Cauchy 变换便不为零。

用于多项式，即得零点分布与对数导数之间的对应。

#theorem[零点计数测度与离散 Hopf 恒等式][设 $P in bb(C)[X]$ 的次数为 $n$，记 $chi(P) = sum_(P(w) = 0) delta_w$ 为按重数计的零点计数测度。则当 $P(z) != 0$ 时
$ C^(chi(P))(z) = frac(P'(z), P(z)) . $
令 $Q_(n,k) = frac((n-k)!, n!) P^((k))$，$sigma_(n,k) = frac(1, n) chi(Q_(n,k))$，$v_(n,k) = C^(sigma_(n,k))$。若 $z$ 落在 $P$ 的根的凸包之外且 $k < n$，则
$ v_(n,k+1)(z) - v_(n,k)(z) = frac(1, n) frac((v_(n,k))'(z), v_(n,k)(z)) . $]

#proof[第一个等式是 $P'/P$ 的部分分式展开。第二个等式由 $Q_(n,k)' = (n-k) Q_(n,k+1)$ 与第一个等式对 $z$ 求导后相减得到；根的凸包之外的限制保证所涉及的 Cauchy 变换均不为零。]

设 $K$ 为完备的超度量赋范域。

#definition[非阿基米德亚纯函数与 Gauss 范数][$K$ 上的整幂级数构成整环，其分式域称为 $K$ 上的非阿基米德亚纯函数域。对整幂级数 $h(z) = sum_n a_n z^n$ 及 $r > 0$，定义 Gauss 范数 $abs(h)_r = op("sup")_(n >= 0) norm(a_n) r^n$；若亚纯函数 $f = h/g$，则 $abs(f)_r = abs(h)_r / abs(g)_r$。]

每个亚纯函数在点 $z$ 处有取值于 $bb(Z)$ 的阶 $"ord"_z(f)$，并由此得到零点阶、极点阶以及计数函数 $n(r, 1/h)$、价函数 $N(r, f)$ 和它们的精简版本与截断版本，对给定的目标值 $a$ 还有 $N(r, 1/(f-a))$。若 $K$ 代数闭，则无零点的整幂级数必为非零常数，从而每个亚纯函数可写成两个无公共零点的整幂级数之商，且这种表示在乘以非零标量的意义下唯一。特征零时，$"ord"_z(f) != 0$ 蕴含 $"ord"_z(f') = "ord"_z(f) - 1$，导数为零当且仅当函数为常数，对数导数在零点和极点处恰有一阶极点。

#theorem[非阿基米德 Poisson-Jensen 公式与主定理][设 $K$ 为特征零的代数闭完备超度量赋范域，$f$ 为非零亚纯函数。则存在常数 $C_f$，使
$ log abs(f)_r = N(r, 1/f) - N(r, f) + C_f . $
令 $m(r, f) = log^+ abs(f)_r$，$T(r, f) = m(r, f) + N(r, f)$。则对任意常数 $c in K$，$f != c$，有
$ T(r, 1/(f-c)) - T(r, f) = O(1) quad (r -> infinity) . $
此外对任意 $k$，有 $abs(f^((k))/f)_r <= r^(-k)$，且当 $r >= 1$ 时 $m(r, f^((k))/f) = 0$。对有限个互异的射影常数目标，第二主定理给出 $T(r, f)$ 被各目标的精简计数函数之和控制，误差为 $o(T(r, f))$。]

#proof[整幂级数情形由 Gauss 范数的乘法性与零点分解得到，取互素整表示之商即得一般情形；第一主定理是直接推论，第二主定理归结为对数导数引理与各目标计数函数的逐点比较。]

在单位圆盘 $bb(D)$ 上，给定 $1 <= p < infinity$ 与 $alpha in bb(R)$，解析平均 Lipschitz 空间 $Lambda^p_alpha(bb(D))$ 由满足
$ op("sup")_(0 < r < 1) (1 - r)^(1 - alpha) M_p(r, f') < infinity $
的全纯函数组成，范数为 $abs(f(0))$ 与该上确界之和。当 $1 < s$ 时有连续嵌入 $Lambda^s_(1/s)(bb(D)) arrow.r.hook cal(B)(bb(D))$，且随 $s$ 增大这些空间连续嵌入；函数 $z mapsto log(1 - z)$ 属于 $Lambda^s_(1/s)(bb(D))$。另一方面，对 $1 < p < infinity$，对角莫比乌斯不变 Besov 空间 $B_p(bb(D))$ 由导数属于加权 Bergman 空间 $A^p_(p-2)$ 的全纯函数组成，映射 $f mapsto (f(0), f')$ 给出它与 $bb(C) times A^p_(p-2)$ 的线性等距同构，故 $B_p(bb(D))$ 是 Banach 空间，其上的点值泛函满足
$ abs(f(z)) <= lr(( 1 + (p - 1)^(1/p) (1 - norm(z)^2)^(-1) )) norm(f) . $
$B_2(bb(D))$ 与 Dirichlet 空间拓扑线性同构，而一般的 $B_p(bb(D))$ 连续嵌入 Bloch 空间。

最后考虑取值于黎曼球面的全纯映射族。球面弦距满足 $q(z, infinity) = 2 / sqrt(1 + norm(z)^2)$，不超过 $2$，且倒数映射是弦距等距。球面导数在有限值处为 $norm(f'(z)) / (1 + norm(f(z))^2)$，在极点处由倒数坐标定义，它在倒数下不变，并满足仿射伸缩律。弦距局部一致收敛的全纯映射列的极限仍全纯，相应的 Hurwitz 定理（对有限值、极点、遗漏值及零点重数）均成立。

#theorem[Marty 判别法][设 $D subset bb(C)$ 为开集，$cal(F)$ 为 $D$ 上取值于黎曼球面的全纯映射族。则 $cal(F)$ 在 $D$ 上正规，当且仅当对每个紧集 $K subset D$ 存在常数 $M$，使 $f^sharp(z) <= M$ 对一切 $f in cal(F)$ 与 $z in K$ 成立。]

#proof[充分性由弦距的线段积分估计得到局部等度连续性，再用球面的紧性抽取子列；必要性来自球面导数在弦距局部一致收敛下的收敛性。]

正规性是局部性质。若族在 $z_0$ 处不正规，Zalcman 引理给出 $f_n in cal(F)$、$z_n -> z_0$ 与正数 $rho_n -> 0$，使重整化族 $f_n(z_n + rho_n zeta)$ 在全平面上弦距局部一致收敛于非常数整函数。Royden 判别法则用球面导数关于函数值大小的单调控制推出正规性。更弱地，族称为拟正规的，若每个序列都有子列在去掉一个与紧集交为有限的集合后弦距局部一致收敛；使该例外集至多含 $q$ 个点的最小 $q$ 称为拟正规阶，零阶拟正规即正规，而次数不超过 $d$ 的多项式族在非空开集上的拟正规阶恰为 $d$。

== 分裂复数、Smirnov 域与次调和逼近

实分裂复数代数 $bb(R)[omega] = lr(\{ x + y omega : x, y in bb(R) \})$ 满足 $omega^2 = 1$。按坐标赋予欧氏内积后，它是二维实内积空间，与 $bb(R)^2$ 线性等距同构。

#theorem[范数的乘法界][对任意 $z, w in bb(R)[omega]$，有 $ norm(z w) <= sqrt(2) norm(z) norm(w) $，且常数 $sqrt(2)$ 不可改进。]

#proof[在幂等坐标下乘法逐分量进行，欧氏范数与 $max(abs(u), abs(v))$ 相差至多 $sqrt(2)$ 倍；取 $z = w = 1 + omega$ 见等号。]

幂等坐标 $x + y omega mapsto (x + y, x - y)$ 给出代数同构 $bb(R)[omega] tilde.equiv bb(R) times bb(R)$。借此逐分量地定义偏序、格运算与上、下确界，得到 Dedekind 完备的格序环；双曲模为 $abs(x + y omega)_k = abs(x + y) e_+ + abs(x - y) e_-$，其中 $e_+ = (1 + omega)/2$、$e_- = (1 - omega)/2$，可逆元的逆与零因子上的伪逆也由幂等坐标显式给出。

在右楔 $W_+ = lr(\{ x + y omega : x > 0, x^2 - y^2 > 0 \})$ 上，双曲极半径 $rho(z) = sqrt(x^2 - y^2)$ 与双曲极角 $theta(z) = (log(x + y) - log(x - y)) / 2$ 给出唯一的分解 $z = rho(z) e^(omega theta(z))$，其中 $e^(omega t) = cosh t + omega sinh t$。开双曲环 $lr(\{ x + y omega : x > 0, a < x^2 - y^2 < b \})$ 单连通当且仅当 $a < b$ 且 $b > 0$。

曲线 $gamma : bb(R) -> bb(C)$ 在 $[a, b]$ 上连续且有界变差时称为可求长路径，其长度 $L(gamma)$ 是全变差。弧长测度与 Banach 空间值的围道积分沿单位速率的自然参数化定义，绝对连续时围道积分就是 $integral_a^b f(gamma(t)) gamma'(t) dif t$。基本估计是 $norm(integral_gamma f(z) dif z) <= norm(f)_(L^infinity(gamma)) L(gamma)$。可求长 Jordan 曲线的弧长测度与曲线迹上的一维 Hausdorff 测度一致。闭曲线上两点的较短弧长不超过弦长的常数倍时，称其为 Lavrentiev 曲线；其迹是 Ahlfors–David 正则集，任意两条 Lavrentiev 曲线有一致的 Cauchy 控制。

#theorem[可求长 Jordan 曲线上的 Cauchy–Goursat 定理][设 $gamma$ 是有界变差的 Jordan 曲线，$f$ 在它所围成的区域上全纯并具有使围道积分有意义的边界行为，则 $integral_gamma f(z) dif z = 0$。]

#proof[用一致 Cauchy 控制把曲线分割成小弧，在每段上应用局部 Cauchy 定理，再令分割加细。]

设 $Omega$ 是由可求长 Jordan 曲线围成的正向区域。$H^infinity(Omega)$ 是 $Omega$ 上的有界全纯函数类，非切向极限与边界迹借助 Stolz 锥定义。单位圆盘上处处不为零、径向边界值几乎处处非零且 Poisson 缺陷为零的全纯函数称为外函数。若存在保角 Jordan 参数化 $phi$ 使 $phi'$ 为外函数，则称 $Omega$ 为 Smirnov 域；$E^1(Omega)$ 是使 $integral_0^(2 pi) norm(f(phi(r e^(i t))) phi'(r e^(i t))) dif t$ 对 $r in (0, 1)$ 一致有界的全纯函数类。单位圆盘是 Smirnov 域。

设 $alpha < 1$。$cal(P)(alpha)$ 是单位圆盘上满足 $p(0) = 1$ 且 $op("Re") p(z) >= alpha$ 的全纯函数类，$cal(P) = cal(P)(0)$。

#theorem[McCarty 对数导数估计][设 $0 <= alpha < 1$，$p in cal(P)(alpha)$，$p'(0) = 2 b (1 - alpha)$ 且 $norm(b) <= 1$。则对每个 $norm(z) < 1$，$norm(z p'(z) / p(z))$ 不超过由 $alpha$、$b$ 与 $norm(z)$ 显式给出的量，且此界最佳。]

#proof[把 $p$ 用 Schwarz 映射参数化，问题化为正实部函数的对数导数估计。极值函数是有理函数 $p_(alpha, b)(z) = frac(1 + (overline(b) + (1 - 2 alpha) b) z + (1 - 2 alpha) z^2, 1 + (overline(b) - b) z - z^2)$，它在实半径上取等号；一般复 $b$ 的情形由旋转伸缩得到。]

设 $Phi$ 在单位圆盘上全纯、单射且 $Phi(0) = 1$。规范化解析函数 $f$ 称为 $Phi$-星形的，若 $z f'(z) / f(z) in Phi(bb(D))$；半径 $r$ 的圆盘上的情形由 $z mapsto f(r z) / r$ 归约。函数族 $cal(M)$ 的星形半径是使 $cal(M)$ 中每个函数都在半径 $r$ 的圆盘上 $Phi$-星形的 $r in (0, 1]$ 的上确界，常由半径多项式在 $(0, 1)$ 内的最小根给出。经典核包括阶 $alpha$ 核 $frac(1 + (1 - 2 alpha) z, 1 - z)$、双纽核 $sqrt(1 + z)$、抛物核、指数核 $e^z$、正弦核 $1 + sin z$ 与强星形核 $((1 + z) / (1 - z))^gamma$ 等。

#proposition[经典核的像与圆盘判据][
  - 阶 $alpha$ 核的像恰是半平面 $lr(\{ w : op("Re") w > alpha \})$；
  - 双纽核的像是 $lr(\{ w : norm(w^2 - 1) < 1, op("Re") w > 0 \})$，包含圆盘 $norm(w - 1) < sqrt(2) - 1$；
  - 抛物核的像是 $lr(\{ w : norm(w - 1) < op("Re") w \})$，当 $frac(1, 2) < a <= frac(3, 2)$ 且 $R <= a - frac(1, 2)$ 时包含圆盘 $norm(w - a) < R$；
  - 指数核的像是 $lr(\{ w != 0 : norm(log w) < 1 \})$；
  - 当 $0 < gamma <= 1$ 时，强星形核的像是扇形 $lr(\{ w != 0 : abs(op("arg") w) < gamma pi / 2 \})$，包含满足 $R <= a sin(gamma pi / 2)$ 的圆盘 $norm(w - a) < R$；
  - 其余各核有类似的像与圆盘判据。
]

$f$ 属于 $Phi$-凸类当且仅当 $z f'(z)$ 属于 $Phi$-星形类。对指数核，每个 $h in cal(P)$ 经 Cayley–Schwarz 变换 $w$ 给出指数星形类中的函数，使 $z f'(z) / f(z) = e^(w(z))$；指数凸类中则由 $1 + z f''(z) / f'(z) = e^(w(z))$ 实现。取 $h(z) = (1 + z^n) / (1 - z^n)$ 即得 $e^(z^n)$，前几个 Taylor 系数由 $h$ 的系数显式给出；对数系数猜想断言 $abs(gamma_n) <= 1 / (2 n)$。

平面次调和函数是在 $bb(C)$ 上多重次调和且不恒为 $-infinity$ 的函数；连续函数 $phi$ 次调和当且仅当圆均值不等式 $phi(z) <= frac(1, 2 pi) integral_0^(2 pi) phi(z + r e^(i t)) dif t$ 恒成立。若对每个 $epsilon > 0$ 都有 $u(z) <= C + norm(z)^(rho + epsilon)$，则称 $u$ 的增长阶至多 $rho$。Yulmukhametov 意义下的逼近要求：除去一族半径可和、尾半径和为 $o(R^(rho - beta))$ 的圆盘之后，$u$ 与整函数 $F$ 的对数模在外部区域上相互控制；实仿射调和势被 $e^(a z + b)$ 逼近，多项式的对数模也有相应的整函数逼近。这些假设都是尖锐的：恒为 $-infinity$ 的函数没有逼近，$e^(norm(z))$ 没有有限增长阶，尾半径和的指数也不能改进。

#theorem[Ransford 粘合引理][设 $S subset U$ 是复赋范空间 $V$ 中的开集，$u$ 在 $U$ 上多重次调和，$v$ 在 $S$ 上多重次调和，且对每个 $zeta in U inter partial S$ 有 $limsup_(z -> zeta, z in S) v(z) <= u(zeta)$。则在 $S$ 上取 $max(u, v)$、在 $U without S$ 上取 $u$ 所得的函数在 $U$ 上多重次调和。]

#proof[在单位圆盘上用边界数据的 Poisson 调和延拓作上界比较，再局部应用极大值原理。]

对二阶连续可微函数，$Delta u >= 0$ 与多重次调和等价。径向函数满足 $Delta h(norm(z)) = h''(norm(z)) + h'(norm(z)) / norm(z)$，而 $g(log norm(z))$ 次调和当且仅当 $g$ 凸；连续多重次调和函数的孤立奇点可去。由此，$e^(sqrt(norm(z)))$ 与在圆盘内取常数、外部取 $exp(log norm(z) / log log norm(z))$ 的分段径向势都是次调和的。

#theorem[穿孔引理][设 $u$ 在 $bb(C)$ 上连续且次调和，$lr(\{ bb(D)(a_k, r_k) \})$ 是局部有限的两两不交的圆盘族，使得 $z mapsto u(z) - frac(m_k, 4) norm(z - a_k)^2$ 在 $bb(D)(a_k, r_k)$ 上严格次调和。则存在 $bb(C)$ 上的次调和函数，它在每个圆盘之外等于 $u$，在圆盘之内由 $u$ 的 Poisson 调和延拓与一个在中心取 $-infinity$ 的局部模型粘合而成。]

#proof[逐个圆盘比较 Poisson 延拓与局部模型并应用粘合引理；局部有限性保证整体次调和。]

== 可测 Riemann 映射定理与 Cauchy 奇异积分

设 $0 <= k < 1$。平面上的 Beltrami 方程写作 $ partial_(overline(z)) f = mu partial_z f $，其中 $mu : bb(C) -> bb(C)$ 可测且几乎处处满足 $norm(mu(z)) <= k$；若 $mu$ 的支集紧，则称 $mu$ 为紧支 $k$-Beltrami 系数。实线性映射 $v |-> a v + b overline(v)$ 的两个 Wirtinger 导数分别是 $a$ 与 $b$，其 Jacobi 行列式为 $norm(a)^2 - norm(b)^2$。这些导数的弱版本由绝对连续线上的映射给出：若连续映射在几乎处处的直线上绝对连续、导数平方局部可积且几乎处处可微，则其经典导数就是弱导数。

#definition[Beltrami 解][设 $mu$ 为 $k$-Beltrami 系数。全局同胚 $rho : bb(C) -> bb(C)$ 称为 $mu$ 的 $k$-Beltrami 解，若它属于局部 Sobolev 空间 $W^(1,2)_("loc")$ 且几乎处处满足 Beltrami 方程；若还有 $lim_(z -> infinity) (rho(z) - z) = 0$，则称它为流体动力学规范化解。]

方程的线性部分由 Beurling 算子 $B$ 控制，$M_mu$ 记乘以 $mu$ 的算子。

#lemma[Beurling 压缩性与主解][算子 $B$ 在 $L^2(bb(C))$ 上是压缩的，即 $norm(B)_2 <= 1$，并由 Riesz–Thorin 插值与 Mihlin–Hörmander 估计在每个 $L^p(bb(C))$（$1 < p < infinity$）上有界。若 $k norm(B_p) < 1$，则 $I - M_mu compose B_p$ 在 $L^p(bb(C))$ 上可逆，其 Neumann 级数给出 $h = (I - M_mu compose B_p)^(-1) mu$，而 $f(z) = z + T h$ 是满足 $f(z) - z -> 0$ 的 Beltrami 方程主解。]

#theorem[紧支可测 Riemann 映射定理][对每个紧支 $k$-Beltrami 系数 $mu$（$0 <= k < 1$），存在唯一的流体动力学规范化的 $k$-Beltrami 解 $rho$；它是 $bb(C)$ 上的全局同胚，在 $mu$ 的支集之外全纯，且其极大膨胀率只依赖于 $k$。]

#proof[在 $L^p$ 上解 Neumann 级数得到主解，Cauchy 变换的正则性把 $L^p$ 数据变为局部 Hölder 连续的绝对连续线映射，再由 Hadamard 型整体同胚判别得到 $rho$ 是同胚。对光滑紧支系数，此论证给出整体 $C^1$ 微分同胚；磨光逼近与一致的逆 Morrey 界把它推广到可测系数。唯一性来自紧支解的导数在无穷远处以 $O(norm(z)^(-2))$ 衰减，从而属于 $L^2(bb(C))$。]

三个规范化条件都是尖锐的：$k < 1$ 不能放宽，单位闭圆盘的特征函数在 $k = 1$ 时没有解；去掉无穷远处的规范化时平移破坏唯一性；非零常系数的仿射解说明紧支性不可省。基例 $mu = 0$ 给出恒等映射。

#theorem[全局 Ahlfors–Bers–Morrey 定理][对每个 $k$-Beltrami 系数 $mu$（不必紧支），存在 $mu$ 的全局 $k$-Beltrami 解；若 $rho_1, rho_2$ 是同一系数的两个解，则存在 Möbius 变换 $M in "PSL"_2(bb(C))$ 使 $rho_2 = M compose rho_1$。]

#proof[以外域的 Beltrami 解为出发点，用 Weyl 引理把分布意义下的全纯性还原为经典全纯性，得到全局解。刚性部分借助 Courant–Lebesgue 振荡估计、Luzin 性质与平面换元公式，把复合映射的 $W^(1,2)$ 能量写成零 Lagrange 恒等式，从而复合为 Möbius 变换。]

#theorem[Ahlfors–Bers 连续依赖][设 $mu_n$ 与 $mu$ 为 $k$-Beltrami 系数且 $norm(mu_n - mu)_(L^infinity) -> 0$，则相应的规范化解 $rho_n$ 在 $bb(C)$ 的紧子集上一致收敛于 $rho$，逆映射亦然。]

#proof[先对光滑紧支系数作小膨胀线性估计，再用 Arzelà–Ascoli 定理与球面弦距离下的一致界得到紧性；一对系数同时用磨光逼近，最后取极限。]

另一条线索是 Ahlfors–David 正则集上的 Cauchy 奇异积分。设 $Gamma subset bb(C)$，$sigma_Gamma$ 为其弧长测度；$(1,D)$-Ahlfors–David 正则性要求 $sigma_Gamma$ 在所有球上与半径可比。这类集合的弧长测度满足一致的倍增估计 $sigma_Gamma(overline(B)(x, K r)) <= 128 D^2 K sigma_Gamma(B(x, r))$，有界集的弧长测度由直径控制，而紧连通且弧长有限的集合可由一条闭曲线以 Lipschitz 方式参数化。

#theorem[Calderón–David 定理][对任意 $D >= 1$ 与 $1 < p < infinity$，存在只依赖于 $(D,p)$ 的常数 $C$，使得对每个连通的 $(1,D)$-Ahlfors–David 正则集 $Gamma$、每个 $epsilon > 0$ 与每个 $f in L^p(sigma_Gamma)$，截断 Cauchy 奇异积分 $ T_(Gamma, epsilon) f(zeta) = integral_(Gamma without overline(B)(zeta, epsilon)) frac(f(eta), eta - zeta) dif sigma_Gamma(eta) $ 满足 $norm(T_(Gamma, epsilon) f)_(L^p(sigma_Gamma)) <= C norm(f)_(L^p(sigma_Gamma))$。]

#proof[升日引理给出 Lipschitz 图的大片性质。Lipschitz 图上的 Cauchy 算子借助二进 Haar 系统与 Menger 曲率的 Plancherel 估计得到 $L^2$ 有界性，水平涂抹的 balayage 把它连同弱 $(1,1)$ 估计搬到 Ahlfors–David 正则集上，最后插值。]

端点 $p = infinity$ 不成立，单位线段上即有反例；Lipschitz 图与 chord-arc 曲线上的 Coifman–McIntosh–Meyer 定理是上述结论的特例。单元的另一半工具属于单位圆盘上的有界解析函数与 Blaschke 乘积：有限 Blaschke 插值给出有界单位 Bézout 解，Carleson 装填与双曲导数界导出 Carleson–Newman 分解；解析拟共形解的局部 Stoïlow 分解则写成 $f = F compose rho$，其中 $F$ 全纯。

== 算子值域、de Branges–Rovnyak 空间与柱函数渐近

设 $E$、$F$ 为复 Hilbert 空间，$A : E -> F$ 为有界线性算子。代数像 $A(E)$ 一般不是闭子空间，但可以赋予 Hilbert 结构。

#definition[算子值域][
  $A$ 的算子值域 $cal(M)(A)$ 是 $F$ 中属于 $A(E)$ 的向量全体，其范数定义为原像范数的最小值。典范映射 $op("ker")(A)^perp -> cal(M)(A)$ 是线性等距同构，而包含映射 $cal(M)(A) -> F$ 的算子范数不超过 $norm(A)$。
]

因此当 $norm(A) <= 1$ 时该包含是压缩的。若 $T$ 是 $F$ 上的有界算子，并在算子序下满足 $T A A^* T^* <= c^2 A A^*$，则 $T$ 可提升为 $cal(M)(A)$ 上范数不超过 $c$ 的自同态，且与包含映射交织。

对压缩算子 $T : E -> F$，记 $D_T = (I - T T^*)^(1/2)$ 与 $D_(T^*) = (I - T^* T)^(1/2)$。二者满足 $T^* D_T = D_(T^*) T^*$ 及 $D_T T = T D_(T^*)$。

#theorem[缺陷恒等式][
  设 $norm(T) <= 1$，$v in F$，$x in E$，则
  $ norm(D_T v + T x)^2 + norm(T^* v - D_(T^*) x)^2 = norm(v)^2 + norm(x)^2 $。
  特别地，$ norm(D_T v + T x)^2 - norm(x)^2 <= norm(v)^2 $。
]
#proof[将两边展开为内积，利用 $D_T^2 = I - T T^*$、$D_(T^*)^2 = I - T^* T$ 以及上述交织关系，交叉项相消。]

设 $b$ 为单位圆盘 $bb(D)$ 上的 Schur 函数，$T_b$ 为 Hardy 空间 $H^2(bb(T))$ 上符号为 $b$ 的解析 Toeplitz 算子。de Branges–Rovnyak 空间定义为 $cal(H)(b) = cal(M)((I - T_b T_b^*)^(1/2))$，其包含映射 $iota_b$ 是压缩，再生核为 $k_w^b = iota_b^* k_w$。$S^*$ 在 $cal(H)(b)$ 上的限制给出压缩的后向移位 $X_b$；对 $w in bb(D)$，差商算子 $Q_w = (I - w X_b)^(-1) X_b$ 满足 $(z - w)(Q_w f)(z) = f(z) - f(w)$。当 $b$ 为内函数时，$cal(H)(b)$ 等距同构于模型空间 $(b H^2)^perp$。

#theorem[极端点与毕达哥拉斯对][
  设 $b$ 属于 $H^infinity(bb(D))$ 的闭单位球，$b^*$ 为其径向边值。则 $b$ 是该球的极端点，当且仅当
  $ integral_(bb(T)) -op("log")(1 - norm(b^*)^2) dif t = infinity $。
  非极端的 $b$ 恰有唯一的外函数 $a$ 与之构成毕达哥拉斯对，即 $a(0) > 0$ 且 $norm(a^*)^2 + norm(b^*)^2 = 1$ 几乎处处成立。
]
#proof[极端性等价于不存在非零的 $h in H^infinity$ 使 $b plus.minus h$ 仍为 Schur 函数，这由 $1 - norm(b^*)^2$ 的对数积分是否发散判别；外函数分解的唯一性给出伴侣 $a$ 的唯一性。]

对毕达哥拉斯对 $(a, b)$，Sarason 对空间 $cal(G)_(a, b) = lr(\{ (f, f^+) in H^2 plus.o H^2 | T_b^* f + T_a^* f^+ = 0 \})$ 是闭子空间，第一坐标投影为单射，并且 $cal(G)_(a, b)$ 与 $cal(H)(b)$ 线性等距同构。非极端时 $cal(H)(b)$ 上存在有界前向移位 $S_b$，满足 $X_b S_b = I$ 与
$ X_b^* = S_b - b times.o (S^* b) $；
$op("ker")(X_b - overline(w) I) = bb(C) dot.c k_w$，而 $S_b - w I$ 是 Fredholm 算子且指标为 $-1$。$X_b$ 与 $S_b^*$ 均属于 Cowen–Douglas 类 $B_1(bb(D))$，其曲率由 $b$ 与其外伴侣显式给出，由此得到酉等价分类。多项式在非极端的 $cal(H)(b)$ 中稠密，且
$ norm(z^n)_(cal(H)(b))^2 = 1 + sum_(k=0)^n abs(hat(phi)(k))^2 $，其中 $phi = b/a$。

在边界一侧，若 $b$ 在单位圆周上的点 $zeta$ 处有角导数，其非切向极限为 $w$、角导数为 $L$，则径向 Carathéodory 差商的极限为 $zeta L overline(w)$，且其实部严格为正；特别地，非极端的 Schur 函数的角导数点处该极限严格为正而 $L != 0$。对有理 Schur 函数，角导数的存在可由分子分母在 $zeta$ 处的取值直接判别。另一方面，若存在内点 $omega$ 与常数 $K >= 0$ 使 $norm(u(omega))^2 <= K (norm(u)^2 - norm(T_b u)^2)$ 对所有 $u in H^2$ 成立，则 $b$ 在 $H^infinity$ 闭单位球中不是极端点，这是 Szegő 密度定理的判别形式。

Smirnov 类 $N^+(bb(D))$ 由形如 $phi = psi / chi$（$chi$ 为外函数）的商组成，它与毕达哥拉斯对一一对应，对应关系为 $phi = b/a$；对 $0 < p <= infinity$，$phi in H^p$ 当且仅当 $(1 - norm(b^*)^2)^(-p/2) in L^1(bb(T))$，而边值本质有界时 $phi in H^infinity$ 且范数不超过该界。有理情形由 Fejér–Riesz 定理给出：互素多项式 $p$、$q$（$q$ 在 $bb(D)$ 上无零点）可实现为有理毕达哥拉斯对 $(q/r, p/r)$，其中 $r$ 为外多项式；此时 $cal(H)(b)$ 的成员由 $q$ 在单位圆周上的零点刻画。

#remark[算子值域与原空间的差别][
  算子值域一般不是闭的，其范数严格强于环境空间的范数。例如对角算子 $x |-> (x_n / (n+1))_n$ 在 $ell^2(bb(N))$ 中的值域稠密而不闭，其中存在非零向量 $z$ 使 $0 < norm(z)_(cal(M)(A)) < norm(z)$。这正是 de Branges–Rovnyak 空间在 $H^2$ 中不闭的典型来源。
]

最后考虑柱函数。Weber–Bessel 函数 $Y_nu$ 与 Hankel 函数 $H_nu^(1) = J_nu + i Y_nu$、$H_nu^(2) = J_nu - i Y_nu$ 满足三项递推 $2 nu Y_nu(z) = z Y_(nu-1)(z) + z Y_(nu+1)(z)$ 及 Lommel 恒等式 $J_nu(z) Y_(nu+1)(z) - J_(nu+1)(z) Y_nu(z) = -2/(pi z)$。阶变量的解析性来自对定义级数逐项求导，大自变量渐近来自对积分表示的渐近估计。

#theorem[柱函数的阶与大自变量渐近][
  对固定 $z != 0$，$nu |-> J_nu(z)$ 是整函数；对 $x > 0$，$kappa |-> J_kappa(x)$ 实解析。对 $L > 0$，
  $ J_k(2L) / (L^k / k!) - 1 = O(1/k) $，$quad$ $((partial / partial kappa) J_kappa(2L))_(kappa = k) / (-(op("log") k) L^k / k!) - 1 = O(1/op("log") k)$，
  其中 $k -> infinity$。在右半平面内，$H_nu^(2)(z)$ 与 $J_nu(z)$ 分别具有指数型与余弦型的大自变量渐近，并在整个右半平面上满足形如 $norm(H_nu^(2)(z)) <= C norm(z)^(-1/2) e^(op("Im") z)$ 的整体界。
]

== 椭圆伽马函数、雅可比 theta 乘积与 theta 空间

设 $q, t in bb(C)$ 且 $norm(q) < 1$、$norm(t) < 1$。单变量无限乘积
$ (x; t)_infinity = product_(n=0)^infinity (1 - x t^n) $
在整个复平面上收敛；再按第二个参数作一次无穷乘积，便得到多重 $q$-Pochhammer 乘积。

#definition[多重 $q$-Pochhammer 乘积][
  令
  $ (x; q, t)_infinity = product_(m, n >= 0) (1 - x q^m t^n), quad
    (x; p, q, t)_infinity = product_(l, m, n >= 0) (1 - x p^l q^m t^n). $
  前者要求 $norm(q) < 1$ 与 $norm(t) < 1$，后者再加上 $norm(p) < 1$。乘积按非条件可和意义理解，因而与分组方式无关。
]

#theorem[双乘积的解析性质][
  在上述收敛范围内，$x arrow.r (x; q, t)_infinity$ 是 $bb(C)$ 上的整函数，并且
  $ (x; q, t)_infinity = (x; t)_infinity (q x; q, t)_infinity = (x; t, q)_infinity. $
  此外 $(x; q, t)_infinity = 0$ 当且仅当存在 $m, n in bb(N)$ 使 $x q^m t^n = 1$。
]
#proof[按 $q$ 的幂次把双重乘积分组即得移位律，交换两个指标给出参数对称性；零点与整函数性来自绝对收敛乘积的标准理论。]

#definition[乘法雅可比 theta 乘积][
  对 $0 < norm(p) < 1$ 与 $z != 0$，令
  $ Theta_p(z) = (z; p)_infinity (p z^(-1); p)_infinity (p; p)_infinity. $
]

#theorem[theta 乘积的函数方程][
  对 $0 < norm(p) < 1$ 与 $z != 0$，有
  $ Theta_p(p z) = -z^(-1) Theta_p(z), quad Theta_p(z^(-1)) = -z^(-1) Theta_p(z), quad
    Theta_p(p z^(-1)) = Theta_p(z). $
  零点集恰为 $lr(\{ p^k : k in bb(Z) \})$，且 $z = 1$ 是单零点。
]
#proof[前两式由单变量乘积的指标平移直接得到，第三式是它们的组合；零点集与单重性由绝对收敛性给出。]

#definition[Ruijsenaars 椭圆伽马函数][
  在 $norm(q) < 1$、$norm(t) < 1$ 下令
  $ Gamma(x; q, t) = frac((q t x^(-1); q, t)_infinity, (x; q, t)_infinity), $
  在 $norm(p) < 1$ 时再令
  $ Gamma(x; p, q, t) = (x; p, q, t)_infinity (p q t x^(-1); p, q, t)_infinity. $
]

#theorem[椭圆伽马函数的差分方程][
  设 $p, q, t, x != 0$ 且所出现的分母不为零，则
  $ Gamma(q x; q, t) = Theta_t(x) Gamma(x; q, t), quad
    Gamma(p x; p, q, t) = Gamma(x; q, t) Gamma(x; p, q, t), $
  并且 $Gamma(p q t x^(-1); p, q, t) = Gamma(x; p, q, t)$；参数 $q$ 与 $t$ 可以互换。
]
#proof[把定义中的乘积按相应参数平移并约去公因子即可；反射对称性是同一计算的另一种写法。]

再转向周期参数。设 $omega_1, omega_2 in bb(C)$ 且 $"Im"(omega_1 / omega_2) > 0$。Ruijsenaars 的二次 Bernoulli 多项式
$ B_(2,2)(z | omega_1, omega_2) = frac(z^2 - z(omega_1 + omega_2), omega_1 omega_2) + frac((omega_1 + omega_2)^2 + omega_1 omega_2, 6 omega_1 omega_2) $
满足反射不变性 $B_(2,2)(omega_1 + omega_2 - z) = B_(2,2)(z)$，并在交换两个周期时不变。由它与一个无穷乘积商可定义双曲伽马函数 $G(z | omega_1, omega_2)$ 及其对称乘积 $G(z) G(-z)$；当 $omega_1 / omega_2$ 的虚部为负时交换两个周期，便得到在两个半平面上对称的定义。

#theorem[双曲伽马函数的亚纯延拓][
  $G$ 可延拓为去掉极点格 $lr(\{ -(m omega_1 + n omega_2) : m, n in bb(N) \})$ 后的全纯函数。延拓满足反射律与第一周期移位方程，在 $z = 0$ 处有一阶极点，且当实部 $omega_1, omega_2 > 0$ 时
  $ lim_(z -> 0) z G(z | omega_1, omega_2) = frac(sqrt(omega_1 omega_2), 2 pi). $
  竖直带上的渐近行为由反射律从一侧推出。
]
#proof[在原定义与反射像之间作解析拼接即可越过乘积的零点；极点阶数与留数由留数计算给出。]

最后取规范周期格 $Lambda_tau = bb(Z) + bb(Z) tau$，其中 $"Im" tau > 0$。对 $n >= 1$ 与乘法特征 $chi$，theta 空间由满足相应拟周期条件的整函数组成。

#theorem[theta 空间的维数与插值][
  若 $chi(1) = (-1)^n$ 且 $chi(tau) = (-1)^n e^(2 pi i alpha)$，则 $dim_bb(C) Theta_n(chi) = n$；两个在 $n$ 个两两 $Lambda_tau$-不等价的点上取相同值的元素必处处相等。
]
#proof[维数公式由拟周期条件下的计数论证得到，唯一性则是同一计数与整函数零点个数定理的推论。]

作为应用，由延拓后的 $G$ 构成的单变量双曲 beta 积分沿虚轴可积并关于参数全纯，且满足关于 $omega_1$ 的周期差分方程。把两侧在 $epsilon -> 0^+$ 的夹逼极限与闭式乘积作比较，可得比例常数必为 $1$。

== 整空间预解式与椭圆方程的内正则性

设 $m >= 1$，$0 < alpha < 1$。记 $C_b^(0,alpha)(bb(R)^m)$ 为 $bb(R)^m$ 上有界且全局 $alpha$-Hölder 连续的函数所成的空间，$C_b^(2,alpha)(bb(R)^m)$ 为二阶导数仍为有界 $alpha$-Hölder 连续函数的空间，二者均赋以自然的范数。算子 $Delta - 1$ 把后者映入前者，而其逆同样是有界线性算子。

#definition[整空间预解式][
设 $0 < alpha < 1$。则 $Delta - 1$ 有有界线性逆
$ (Delta - 1)^(-1) : C_b^(0,alpha)(bb(R)^m) -> C_b^(2,alpha)(bb(R)^m). $
]

#proof[在单位时间片 $[0, 1]$ 上用抛物型 Duhamel 热势把求逆化为反演 $I - e^(-1) K_1 ast$；由于 $e^(-1) K_1 ast$ 在 Hölder 范数下是压缩算子，压缩映射原理给出所要的有界逆。]

#theorem[预解式的方程与对称性][
设 $g in C_b^(0,alpha)(bb(R)^m)$，并令 $u = (Delta - 1)^(-1) g$。则 $u$ 在 $bb(R)^m$ 上处处满足 $Delta u - u = g$。若 $l$ 是 $bb(R)^m$ 的线性等距自同构且 $g compose l = -g$，则 $u compose l = -u$。
]

#proof[第一部分由热势表示逐项求导得到。奇对称性则来自唯一性：$u compose l$ 满足与 $u$ 相同的方程，故二者相等。]

以下设 $E$ 为有限维实赋范空间，$B_r$ 为以原点为心、半径 $r$ 的闭球。紧性是下列极限论证的基础。

#theorem[穷竭球上的局部 $C^1$ 紧性][
设 $v_k : E -> bb(R)$ 满足：对每个 $r > 0$，存在 $alpha in (0, 1)$ 与常数 $M_r$，使当 $k$ 充分大时 $v_k$ 在 $B_r$ 上有一致的 $C^(1,alpha)$ 界。则 $(v_k)$ 有子列在每个 $B_r$ 上按 $C^1$ 范数一致收敛，极限属于 $C_"loc"^1(E)$。
]

#proof[在每个 $B_r$ 上分别对函数与各个方向导数应用 Arzelà–Ascoli 定理，再用对角线法取出同时在所有球上收敛的子列。]

#theorem[非负弱超调和函数的强极小值原理][
设 $v : E -> bb(R)$ 连续、非负，并在分布意义下满足 $-Delta v >= 0$。若 $v$ 在某点取到零，则 $v$ 恒为零；等价地，若 $v$ 不恒为零，则 $v > 0$ 处处。对 $C^1$ 能量解，结论同样成立。
]

#proof[在取到零的点处取包含它的充分大的球，用有界区域上的弱 Harnack 不等式推出 $v$ 在该球上恒为零，再由 $E$ 的连通性延拓到全空间。]

#theorem[由穷竭球得到的整空间弱超调和极限][
设 $(v_k)$ 满足上述局部一致的 $C^(1,alpha)$ 界，并且在每个穷竭球上非负、在分布意义下满足 $-Delta v_k >= 0$。则 $(v_k)$ 有子列在 $C_"loc"^1(E)$ 中收敛于某个连续、非负的弱超调和函数 $v$；若 $v$ 不恒为零，则 $v > 0$ 处处。
]

#proof[紧性给出子列及其局部 $C^1$ 极限；弱超调和性在局部一致收敛下保持，故极限仍满足该不等式，最后应用强极小值原理。]

结论不是空泛的：在 $bb(R)^2$ 上常值序列 $v_k equiv 1$ 满足全部假设，其极限是严格正的弱超调和 $C^1$ 函数。

最后转向开集 $Omega subset bb(R)^n$（$n >= 1$）上分布意义下的 Poisson 方程 $-Delta u = F$。右端的正则性通过内部的 Schauder 型自举提升解的正则性。

#theorem[分布解的内部正则性][
设 $Omega subset bb(R)^n$ 开，$0 < alpha < 1$，$u in C^0(Omega)$ 在分布意义下满足 $-Delta u = F$。若 $F$ 在 $Omega$ 上局部 $alpha$-Hölder 连续，则 $u in C^2(Omega)$，且方程在 $Omega$ 上逐点成立；对 $C^1$ 能量解同样成立。若 $F in C^1(Omega)$，则 $u in C^(2,alpha)(Omega)$，且在每个紧子集上有由右端与 $u$ 的局部范数控制的 $C^(2,alpha)$ 估计。若 $F in C^1(Omega)$ 且 $F$ 的导数局部 $alpha$-Hölder 连续，则 $u in C^3(Omega)$。
]

#proof[在紧子集上把解分解为牛顿位势与调和函数之和，并对右端作磨光逼近；局部 $alpha$-Hölder 右端给出 $C^(2,alpha)$ 内估计，$C^2$ 结论由此取极限得到。右端属于 $C^1$ 时，先得 $C^2$ 再对导数重复同一论证得到 $C^(2,alpha)$；右端导数为局部 $alpha$-Hölder 时再提升一次即得 $C^3$。]

这一结论同样不是空泛的：在 $bb(R)^2$ 上 $u(x) = norm(x)^2$ 属于 $C^3$ 且满足 $-Delta u = -4$。
#context metadata(counter(page).get().first()) <pages>
