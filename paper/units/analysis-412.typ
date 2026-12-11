== Mittag–Leffler 函数与相关特殊函数

三参数 Prabhakar 函数是 Mittag–Leffler 函数的自然推广，指数函数、双曲函数与三角函数都是它的特例。

#definition[Prabhakar 函数与 Mittag–Leffler 函数][
设 $alpha, beta, gamma in bb(C)$ 且 $"Re" alpha > 0$。定义
$ E_(alpha, beta)^gamma (z) = sum_(n=0)^infinity frac((gamma)_n, n! Gamma(alpha n + beta)) z^n , $
并记 $E_(alpha, beta) = E_(alpha, beta)^1$、$E_alpha = E_(alpha, 1)$。
]

该级数在 $bb(C)$ 上绝对收敛，故 $E_(alpha, beta)^gamma$ 是整函数；实参数时相应实函数在 $bb(R)$ 上光滑，且当 $alpha, beta, gamma > 0$ 时在 $[0, infinity)$ 上严格为正。逐项求导给出 $frac(d, d z) E_(alpha, beta)^gamma (z) = gamma E_(alpha, alpha + beta)^(gamma + 1) (z)$，参数平移给出 $z E_(alpha, alpha + beta)(z) = E_(alpha, beta)(z) - Gamma(beta)^(-1)$。例如 $E_(1,1)(z) = e^z$，$E_(2,1)(-z^2) = cos z$。

#theorem[完全单调性][
设 $alpha, beta > 0$。函数 $x arrow.r E_(alpha, beta)(-x)$ 在 $[0, infinity)$ 上完全单调，当且仅当 $alpha <= 1$ 且 $alpha <= beta$；特别地，$x arrow.r E_alpha(-x)$ 完全单调当且仅当 $alpha <= 1$。
]
#proof[
原点处的 $n$ 阶导数为 $n! / Gamma(alpha n + beta)$。充分性由负半轴上的正分支割线积分表示、Beta 积分卷积以及单边稳定从属密度的 Laplace 混合表示给出；必要性则由各阶导数的符号与 $Gamma$ 的倒数恰在非正整数处消失这一事实得到。
]

Laplace 变换把这类函数与分数阶预解式联系起来。

#theorem[Mittag–Leffler 核的 Laplace 变换][
设 $0 < alpha <= 2$，$c > 0$，$s > 0$，则
$ integral_0^infinity e^(-s t) t^(alpha - 1) E_(alpha, alpha)(-c t^alpha) dif t = frac(1, s^alpha + c) . $
当 $alpha > 2$ 时，同一公式对 $s > c^(1/alpha) cos(pi / alpha)$ 成立。
]
#proof[
先在 $c < s^alpha$ 时对幂级数逐项积分，再用 Hankel 围道展开与负半轴上的统一余项估计把等式延拓到整个收敛半平面。
]

分数阶微积分中，Mittag–Leffler 函数扮演本征函数的角色：阶为 $alpha$ 的 Caputo 导数满足 $D^alpha (s arrow.r E_alpha (w s^alpha))(t) = w E_alpha (w t^alpha)$，阶为 $2 alpha$ 的二阶公式在 $1 < alpha < 2$ 时同样成立。Riemann–Liouville 积分把幂核 $s^(q-1) E_(alpha, q)(w s^alpha)$ 仍映为同一族的幂核，参数 $q$ 换成 $p + q$；Abel 核与 Volterra 核的因果卷积满足 $k_(alpha, beta, lambda) * g_gamma = k_(alpha, beta + gamma, lambda)$。Marchaud 分部积分表示在 $C^1$ 函数或局部 Hölder 函数上与 Caputo 导数一致，并给出单调函数的符号原理。

#theorem[负半轴上的衰减与界][
设 $0 < alpha <= 1$，$beta >= alpha$。则 $x arrow.r E_(alpha, beta)(-x)$ 在 $[0, infinity)$ 上严格为正且单调递减，并且 $E_(alpha, beta)(-x) <= Gamma(beta)^(-1)$。对任意紧区间 $[alpha_0, alpha_1] subset (0, 1)$，存在常数 $C_1, C_2 > 0$，使
$ frac(C_1, Gamma(1 - alpha)(1 + x)) <= E_alpha (-x) <= frac(C_2, Gamma(1 - alpha)(1 + x)) $
对 $alpha in [alpha_0, alpha_1]$ 与 $x >= 0$ 一致成立。
]

沿负半轴还有精确的 $p$ 项移位恒等式，其系数为 $(-1)^(l+1) Gamma(beta - alpha l)^(-1) eta^(-l)$，余项在 $0 < alpha < 2$ 时有统一的界；Hankel 围道方法给出 $E_alpha(-x^alpha)$ 的任意阶渐近展开，实轴上的余弦积分表示则给出它在无穷远处的衰减。

#theorem[Mainardi 函数的矩与 Laplace 变换][
设 $0 < beta < 1$。Mainardi 函数 $M_beta$ 在 $(0, infinity)$ 上可积，总质量为 $1$；对 $r > -1$ 有
$ integral_0^infinity z^r M_beta(z) dif z = frac(Gamma(r + 1), Gamma(beta r + 1)) , $
且对 $s >= 0$ 有 $integral_0^infinity e^(-s z) M_beta(z) dif z = E_beta(-s)$。
]

#proposition[对数平均的积分表示与均值不等式][
设 $r, s > 0$。对数平均 $theta(r, s) = (r - s) / (log r - log s)$（$r != s$）可延拓为
$ theta(r, s) = integral_0^1 r^(1 - t) s^t dif t , $
并满足
$ min(r, s) <= theta(r, s) <= max(r, s), quad sqrt(r s) < theta(r, s) < frac(r + s, 2) quad (r != s) . $
]
#proof[
把 $theta$ 写成指数差商核 $phi(x) = (e^x - 1) / x$ 与 $log(s / r)$ 的复合，再对 $phi$ 的积分表示 $phi(x) = integral_0^1 e^(t x) dif t$ 应用 Jensen 不等式与积分的严格凸性即得。
]

#remark[相关函数族][
Matérn 相关函数 $cal(M)_nu (r) = frac(2^(1 - nu), Gamma(nu)) (sqrt(2 nu) abs(r))^nu K_nu (sqrt(2 nu) abs(r))$ 是高斯核关于逆 Gamma 混合密度的尺度混合，半整数 $nu$ 时有初等闭式，且 $nu -> infinity$ 时趋于 $e^(-r^2 / 2)$。一阶与广义 Marcum $Q$ 函数由非中心卡方分布的上尾概率定义，满足 Bessel 积分表示与指数界 $e^(-(a^2 + b^2) / 2) <= Q_1(a, b) <= e^(-(b - a)^2 / 2)$（$0 <= a <= b$）。Mehler 核生成 Ornstein–Uhlenbeck 半群并以 Hermite 多项式为本征函数，其谱迹为 $(1 - w)^(-1)$；Meijer $G$ 函数由 Mellin–Barnes 竖直围道积分定义，围道平移时的留数公式给出 $G_(0,1)^(1,0)(z) = e^(-z)$ 之类的化简。
]

上述级数定义可以直接搬到完备赋范代数上。

#proposition[赋范代数中的 Mittag–Leffler 级数][
设 $cal(A)$ 为完备实赋范代数，$A in cal(A)$，$alpha > 0$。级数
$ E_(alpha, beta)(A) = sum_(k=0)^infinity frac(1, Gamma(alpha k + beta)) A^k $
绝对收敛，映射 $A arrow.r E_(alpha, beta)(A)$ 连续，且 $A$ 与 $E_(alpha, beta)(A)$ 交换；特别地，对实方阵有 $E_(alpha, beta)(A^top) = E_(alpha, beta)(A)^top$。
]
#proof[
用 $Gamma$ 的 Stirling 型增长估计控制级数通项的范数，再用幂级数的标准论证得到连续性与自交换性；转置等变性由逐项取转置得到。
]

此外，本节还确定了 Lommel 函数 $s_(mu, nu)$ 所满足的非齐次 Bessel 型方程 $z^2 s'' + z s' + (z^2 - nu^2) s = z^(mu + 1)$、Mathieu 方程的整函数解及其 Schwarz 反射对称性、Machin 型反正切公式（如 $4 arctan(1/5) - arctan(1/239) = pi / 4$）与复指数判别法、Lotka–Volterra 积分方程亚单位根的 Lambert $W$ 表示及有理逼近链、Mehta 高斯 Vandermonde 积分的闭式，以及对数幂单项式在截断区间上的 Mellin 变换与对数 Laplace–Gamma 积分的闭式。
