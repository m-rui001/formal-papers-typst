== 黎曼 zeta 函数的显式界与零点计数

记 $xi(s) = s (s - 1) Lambda_0(s) + 1$ 为 zeta 函数的整函数完成，$gamma$ 为 Euler 常数，$L(s)$ 为 zeta 函数的对数导数。$xi$ 的零点恰好是 zeta 函数的非平凡零点。

#definition[相位函数与零点计数][
Riemann–Siegel 相位函数定义为 $theta(T) = "Im" log Gamma(1/4 + i T / 2) - (T / 2) log pi$。对 $sigma, T in bb(R)$，令 $N(sigma, T)$ 为矩形 $[sigma, 1] times [-T, T]$ 内 zeta 函数零点的总重数，令 $N(T)$ 为满足 $0 < "Im" rho <= T$ 的非平凡零点 $rho$ 的总重数。Hardy 函数定义为 $Z(t) = "Re"(e^(i theta(t)) zeta(1/2 + i t))$；它在 $(0, infinity)$ 上连续，且 $Z(t) = 0$ 当且仅当 $xi(1/2 + i t) = 0$。
]

#theorem[任意阶 Euler–Maclaurin 展开][
设 $"Re" s > 0$，$s != 1$，$r, N in bb(N)$，$N >= 1$。则
$ zeta(s) = sum_(n=1)^(N-1) n^(-s) + frac(N^(1-s), s - 1) + frac(1, 2) N^(-s) + sum_(k=1)^r frac(B_(2 k), (2 k)!) (s)_(2 k - 1) N^(-s-2 k+1) + R_r (s, N) $
其中 $(s)_m = product_(j=0)^(m-1) (s + j)$ 为升阶乘，$B_(2 k)$ 为 Bernoulli 数，余项 $R_r (s, N)$ 有由 Bernoulli 数与 $N^(-"Re" s - 2 r - 1)$ 控制的显式上界。
]
#proof[
把 Euler–Maclaurin 求和公式施于 $sum_(n < N) n^(-s)$，再对余项中的周期 Bernoulli 函数积分；被积函数的高阶导数有显式模长界，由此得到余项估计。
]

取 $r = 0$ 并令 $N -> infinity$，得半平面 $"Re" s > 0$ 上的延拓
$ zeta(s) = frac(1, s - 1) + s integral_1^infinity (1 - lr(\{ t \})) t^(-s-1) dif t $
它给出该半平面上的显式模长界；同一条展开在水平线 $"Im" s = 671$ 上给出导数界 $norm(L(sigma + 671 i)) <= 260$，$1/2 <= sigma <= 1$。结合函数方程可知 $xi$ 是阶不超过 $1$ 的整函数，因而其对数导数有精确的 Hadamard 部分分式展开。在 $s = 1$ 与 $s = 0$ 处求值，得
$ frac(upright("d") xi, upright("d") s) (1) = 1 + frac(gamma, 2) - frac(1, 2) log (4 pi) $，$ L_xi (0) = - (1 + frac(gamma, 2) - frac(1, 2) log (4 pi)) $，
其中 $L_xi$ 为 $xi$ 的对数导数。

#theorem[零点计数的显式界][
对一切 $T >= 10$，
$ abs(N(T) - (theta(T) / pi + 1)) <= 4 log T + 20 $，$ abs(N(T) - (frac(T, 2 pi) log frac(T, 2 pi) - frac(T, 2 pi) + frac(7, 8))) <= 4 log T + 21 $。
]
#proof[
沿 L 形路径应用辐角原理，把 $pi N(T)$ 表示为 $theta(T) + pi$ 与 $zeta(2 + i T)$ 的辐角之和；再用 Backlund 的辐角估计与 Stirling 公式即得两式。
]

#theorem[Vinogradov 型无零点区域][
存在常数 $c > 0$ 与 $0 < alpha < 1$，使得当 $sigma >= 1 - c / (log (abs(t) + 3))^alpha$ 时，$zeta(sigma + i t) != 0$。
]
#proof[
由 Weyl 与 Kusmin–Landau 的指数和估计以及离散格点上的 Vinogradov 估计，结合 Euler–Maclaurin 求和，得到带状区域 $1 - (log abs(t))^(-4/5) <= sigma <= 2$ 内 $zeta$ 的对数上界；再由 Jensen 零点计数与对数导数的局部部分分式展开推出结论。
]

在直线 $"Re" s = -1$ 上 zeta 函数不为零；在竖直带 $-1 <= sigma <= -1/2$ 上有 $norm(L(sigma + i t)) <= C log (abs(t) + 2)$。对每个 $T >= 2$，存在 $T' in [T, T + 1]$ 避开全部零点的纵坐标，使 $norm(L(sigma plus.minus i T')) <= C (log T)^2$ 对一切 $-1 <= sigma <= 3$ 成立。

#theorem[零点的配对倒数和][
对 $xi$ 的全部零点按重数求和，有
$ sum_rho lr(( frac(1, rho) + frac(1, 1 - rho) )) = 2 + gamma - log (4 pi) $，$ sum_rho "Re" frac(1, rho) = 1 + frac(gamma, 2) - frac(1, 2) log (4 pi) > 0 $。
]
#proof[
把 $xi$ 的对数导数的对称 Hadamard 部分分式展开在 $s = 0$ 与 $s = 1$ 处求值；实部的可和性来自零点关于直线 $"Re" s = 1/2$ 的对称性，而对称截断 $abs("Im" rho) <= T$ 的极限给出同一常数。
]

这一常数严格为正，因而立即推出临界带内至少存在一个非平凡零点。关于素数分布，在黎曼猜想成立的条件下有 $abs(psi(x) - x) <= C sqrt(x) (log x)^2$，$x >= 2$；无条件地，由截断 Perron 公式与矩形围道平移可得 $psi$ 及其短区间差 $psi(x_2) - psi(x_1)$ 的截断显式公式和定量误差界。记切比雪夫第一函数为 $theta.alt$，则对 $x >= 750000$ 有 $psi(x) - theta.alt(x) <= 2.2 sqrt(x)$。Ingham 的四次矩给出
$ integral_(-T)^T abs(zeta(1/2 + i t))^4 dif t <= C T (log T)^4 $，$T >= 2$，
它在二进壳层上的局部化形式给出零点的分离化归约与第二类基数界。

在临界线上，引入有理权 Mellin 核 $K_A (w) = frac(pi / A, sin (pi w / A)) e^(- i pi w / 4)$ 与零阶权 $f_A (y) = frac(1, 1 + e^(-A y))$。把 $Lambda(s + w) K_A (w)$ 的积分路径平移并计算留数，得到精确的平滑近似函数方程；$zeta(1/2 + i t)^2$ 另有高斯平滑分解及相应的加权 $L^2$ 界。Stirling 公式的余项核可分解为一阶二次相位与在 $w = 0$ 处消失的误差核，由此得到 $T = 9019$ 时的统一主项误差积分界。

数值部分在纯自然数的定点算术中实现：振幅与三角函数用尺度 $10^8$，角度与对数用尺度 $10^13$，$n^(-s)$ 的定点求值用尺度 $10^9$。阶 $10$ 的定点 Euler–Maclaurin 求值器配合一棵平衡二叉表，表项为 $lr((n, floor(10^9 / sqrt(n)), "round"(10^9 log n)))$；表项与求值结果都由可核验的检查器确认，单项误差界形如 $(51 T + 2700) / 10^9$。符号判定方面，阶 $4$ 的 Euler–Maclaurin 检查器覆盖 $t in [13, 400]$，有理核检查器适用于 $A in lr(\{ 6, 8, 10, 12, 14, 16 \})$、$30 A <= t <= 9019$、$1 <= N <= 128$；只要相位 $theta(t)$ 的近似误差小于 $pi/2 - 5/t$，即可判定 $Z(t) > 0$。

#theorem[有限高度的黎曼猜想][
$ N(9019) = 9000 $。若 $rho$ 为 zeta 函数的零点，且 $0 < "Re" rho$、$abs("Im" rho) <= 9019$，则 $"Re" rho = 1/2$。
]
#proof[
在 $T = 9019$ 的水平线上，检查器在 $[1/2, 2]$ 的 $16$ 个子区间上逐一验证 $"Re" zeta(sigma + 9019 i) > 0$，其可靠性由 Stirling 核界与主项误差积分界保证；再配合 $16$ 组变号证书与上面的显式零点计数界，即得零点总数并排除临界带内的其他零点。
]
