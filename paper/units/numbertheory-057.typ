== 有限域 Selberg 积分、二步幂零群与单项式指数和

设 $p$ 为素数，$R$ 为特征 $p$ 的交换环。对 $l >= 1$，一元多项式 $P in R[X]$ 在闭链 $[l]_p$ 上的积分定义为其 $x^(l p - 1)$ 项的系数，记作 $integral_([l]_p) P(x) dif x$。多变元时，对有限指标集 $sigma$ 与 $l : sigma -> bb(N)$，积分取各变量指数为 $l_i p - 1$ 的系数。它与系数环同态、变量置换相容，分离变量时化为乘积，而在变量次数不足 $l_i p - 1$ 时为零；类似 Stokes 公式的消失律 $integral_([l]_p) partial_i P dif x = 0$ 成立。

#definition[有限域 Selberg 积分][
对 $a, b, c in bb(N)$，$n$ 维 Selberg 主多项式为
$ Phi_n(x; a, b, c) = product_(i < j) (x_i - x_j)^(2 c) product_i x_i^a (1 - x_i)^b $。
它在闭链 $(l_1, dots, l_n)_p$ 上的积分记作 $S_n(l; a, b, c)$，单位闭链上的积分记作 $S_n(a, b, c)$。
]

模 $p$ 的阶乘运算是求值的基础：若 $a + b = p - 1$，则 $a! b! = (-1)^(a + 1)$，由此得到阶乘之比中单个因子 $p$ 的相消、连续剩余之积的阶乘商表示，以及平移的二项式系数同余。

#theorem[有限域 Selberg 积分的闭式][
设 $p$ 为素数，且 $p - 1 <= a + b + (n - 1) c$、$a + b + (2 n - 2) c < 2 p - 1$。则 $S_n(a, b, c)$ 在 $bb(F)_p$ 中由 $a!$、$b!$、$c!$ 及平移 $a + j c$、$b + j c$ 的阶乘之比显式给出；$n = 1$ 时它化为
$ S_1(a, b) = - frac(a! b!, (a + b + 1 - p)!) $。
]

#proof[
把主多项式展开为单项式之和，逐项用系数提取与 Beta 积分的闭式求值，再以 Wilson 型恒等式和阶乘相消化简。度数上界保证只有指数和落在 $n (p - 1)$ 附近的项有贡献。
]

条件不满足时积分消失；代换 $x_i arrow.r 1 - x_i$ 给出参数 $a$ 与 $b$ 的对称；闭链 $[2]_p$ 上的积分由 $x^p$ 的平移约化回 $[1]_p$。

#definition[二步幂零群][
群 $G$ 称为二步幂零的，如果换位子群 $[G, G]$ 含于中心 $Z(G)$。
]

这等价于三重换位子 $[[x, y], z] = 1$，等价于下中心列第二项平凡、上中心列第二项等于 $G$，也等价于 $G / Z(G)$ 交换。中心扩张判据表明，若 $N$ 为含于中心的正规子群且 $G / N$ 交换，则 $G$ 二步幂零。此性质沿满射同态遗传、沿单射同态拉回，并被群同构保持；幂零类等于 $2$ 当且仅当群非交换。换位子中心化，故换位子括号对左右乘与整数幂相容，归纳即得 Gauss–Malcev 幂公式 $(x y)^n = x^n y^n [y, x]^(binom(n, 2))$。

环 $R$ 上的 Heisenberg 群 $H(R)$ 由三元组 $(x, y, z)$ 组成，乘法为 $(x, y, z)(x', y', z') = (x + x', y + y', z + z' + x y')$。其中心与换位子群均等于竖直轴 $lr(\{ (0, 0, z) \})$，当 $R$ 非平凡时幂零类恰为 $2$。

#proposition[模 Heisenberg 群][
若 $m$ 与 $n$ 互素，则 $H(bb(Z) / (m n) bb(Z)) tilde.equiv H(bb(Z) / m bb(Z)) times H(bb(Z) / n bb(Z))$。又 $abs(H(bb(Z) / N bb(Z))) = N^3$，主同余子群 $Gamma(N) subset.eq H(bb(Z))$ 的指数为 $N^3$，且 $H(bb(Z)) / Gamma(N) tilde.equiv H(bb(Z) / N bb(Z))$。
]

整数幂有显式公式 $g^n = (n x, n y, n z + binom(n, 2) x y)$。在奇特征 $n$ 的环上每个元素满足 $g^n = 1$，故奇素数模下群的指数为 $p$；模 $2$ 时元素 $(1, 1, 0)$ 的阶为 $4$，群指数为 $4$。在带取整的有序环 $R$ 上，每个 $g in H(R)$ 唯一分解为 $gamma f$，其中 $gamma in H(bb(Z))$，$f in [0, 1)^3$；两个元素的小数部分相同当且仅当它们在同一左 $H(bb(Z))$-轨道中。沿轨道 $n arrow.r.bar (alpha, 1, beta)^n (0, 0, delta)$，小数部分的竖直坐标给出二次 Weyl 相位。

最后考虑单项式指数和。锯齿函数 $psi(x) = x - floor(x) - 1 / 2$ 是周期为 $1$ 的奇函数，绝对值不超过 $1 / 2$，并满足 $floor(u) - floor(v) = u - v - psi(u) + psi(v)$。Vaaler 的带限逼近以截断三角多项式 $psi_H^*$ 逼近 $psi$，误差由 Fejér 核
$ sigma_H(x) = frac(sin^2(pi (H + 1) x), 2 (H + 1)^2 sin^2(pi x)) $
控制，且 $sigma_H(x) <= frac(1, 8 (H + 1)^2 norm(x)^2)$；由此得到带权锯齿和的界，以及 $[0, 1)$ 上区间示性函数的加性分离与二进乘积的乘性分离。

对二进盒 $(M, 2M]^2 times (N, 2N]^2$，令 $S(alpha, beta, M, N, Delta)$ 为满足
$ abs((m_1 / M)^alpha (n_1 / N)^beta - (m_2 / M)^alpha (n_2 / N)^beta) <= Delta $
的四元组之集。

#theorem[Fouvry–Iwaniec 单项式间距界][
对任意 $alpha > 0$、$gamma > 0$，存在 $C > 0$，使对所有 $M, N >= 1$ 与 $Delta > 0$，
$ abs(S(alpha, -gamma, M, N, Delta)) <= C (M N op("log")(2 M N) + Delta M^2 N^2) $。
]

#proof[
用一维 Bombieri–Iwaniec 双重大筛控制双线性指数和，并以乘法区间分离处理余项。
]

当 $Delta >= op("max")(M, N)^(-1)$ 时有无对数因子的界，并可推出带 $(M N)^epsilon$ 损失的推论；$alpha = 0$ 时相应的对数界不成立。一维单项式间距满足 $abs(S_1(beta, M, Delta)) <= C (M + Delta M^2)$，小扰动下幂级数的变量分离亦成立。

若 $0 <= kappa <= 1 / 2$、$1 / 2 <= lambda <= 1$，且对每个 $s > 0$ 存在有限阶光滑条件使相应的 $s$-单项式相位指数和估计成立，则称 $(kappa, lambda)$ 为有限射流指数对。平凡对 $(0, 1)$ 与 van der Corput 对 $(1 / 2, 1 / 2)$ 都是有限射流指数对，而 $(-1, 1)$ 不是；每个有限射流指数对都是经典指数对，故有限射流猜想推出经典猜想。$A$ 过程给出 $lr((kappa / (2 kappa + 2), (kappa + lambda + 1) / (2 kappa + 2)))$，$B$ 过程在 $lambda > 1 / 2$ 或 $kappa = 1 / 2$ 时给出 $lr((lambda - 1 / 2, kappa + 1 / 2))$，凸插值与单调性亦成立。特别地，$A(1 / 2, 1 / 2) = (1 / 6, 2 / 3)$，$B A^2 (1 / 2, 1 / 2) = (2 / 7, 4 / 7)$。

#theorem[三线性单项式指数和估计][
设 $alpha, beta, gamma > 0$，$(kappa, lambda)$ 为有限射流指数对，$0 < epsilon <= 1 / 2$。则存在常数 $C > 0$，使二进盒 $(H, 2H] times (M, 2M] times (N, 2N]$ 上相位尺度为 $X M^beta N^gamma H^(-alpha)$、分母带扰动的倒数单项式三线性和 $S(alpha, beta, gamma; X, H, M, N, delta; a, b)$ 被 $C$ 乘以由 $H$、$M$、$N$、$X$ 与 $(kappa, lambda)$ 决定的幂次表达式控制。系数绝对值不超过 $1$ 时的平凡界为 $8 H M N$。
]

#proof[
扰动单项式差的有限射流引理给出统一的逼近阈值；用指数对的 $A$、$B$ 过程与变量分离估计各部分和，再作离散 Abel 分部求和。
]

对任意 $epsilon > 0$ 与 $X >= 1$ 有相应的推论。
