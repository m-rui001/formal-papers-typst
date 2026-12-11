== 超越数：线性型、指数值与快速收敛级数

#definition[代数对数与对数线性型][设 $cal(L)$ 为 $bb(C)$ 中由代数数的全部复对数生成的 $bb(Q)$-线性子空间。对正实数 $alpha_i$ 与整数 $b_i$，称 $Lambda(alpha, b) = sum_i b_i log alpha_i$ 为对数线性型。]

指数函数在零点附近的估计 $abs(e^x - 1) <= e^{abs(x)} - 1$，以及 $abs(x) <= 1/2$ 时的 $abs(e^x - 1) <= 2 abs(x)$，把线性型的大小与乘法逼近 $abs(product_i alpha_i^{b_i} - 1)$ 互相转换。配合舍入误差估计与格基约化（$n$ 个指数的绝对值不超过 $X$ 时，平方距离与舍入偏差分别由 $n X^2$ 与 $(1 + n X)/2$ 控制），可得到线性型的有效 Baker 下界。

#theorem[Baker 定理][设 $lambda_1, dots, lambda_n in cal(L)$ 在 $bb(Q)$ 上线性无关。则 $1, lambda_1, dots, lambda_n$ 在代数数域 $overline(bb(Q))$ 上线性无关；特别地，任何非零的代数系数线性组合 $beta_0 + sum_i beta_i lambda_i$ 都是超越数。]

#proof[对线性无关元的个数作归纳。取整系数辅助函数 $F(z_0, dots, z_m) = sum_u p_u z_0^{u_0} product_(j < m) e^{u_(j+1) z_(j+1)}$，由数域上的 Siegel 引理选取非零系数，使其各阶混合偏导在整数对角点 $(l, dots, l)$ 上为零；清分母后用 Schwarz 引理把这些零点外推到一长串整数点，再由 Liouville 型估计迫使所有代数值为零，与系数的非零性矛盾。]

#corollary[Gelfond–Schneider 判据][设 $lambda_1, lambda_2 in cal(L)$ 且 $lambda_1 != 0$。则 $lambda_1, lambda_2$ 在 $bb(Q)$ 上线性无关，当且仅当 $lambda_2 slash lambda_1$ 是超越数。]

由此得到一系列经典超越数：$e^pi$、$2^{sqrt(2)}$、$sqrt(2)^{sqrt(2)}$ 皆超越；对代数数 $alpha != 0, 1$，$log alpha$ 超越；对非零代数数 $x$，$sin x$、$cos x$、$sinh x$、$tanh x$、$arctan x$ 皆超越；对不同的素数 $p != q$，$log q slash log p$ 超越；对正代数数 $alpha != 1$，$log alpha slash pi$ 超越。

#theorem[六指数定理][设 $x_0, x_1$ 与 $y_0, y_1, y_2$ 分别是 $bb(Q)$-线性无关的复数，则六个数 $e^{x_j y_k}$（$0 <= j < 2$，$0 <= k < 3$）中至少有一个是超越数。]

于是对任意无理实数 $beta$，$2^beta$、$3^beta$、$5^beta$ 中至少有一个超越。维数不可减小：$log 2$ 与 $1$、$log 3 slash log 2$、$log 5 slash log 2$ 的三个指数分别为 $2, 3, 5$。

线性无关性另有两个判别法。Nesterenko 判别法：若 $0 < alpha < 1 < beta$，整数 $p_(n,i)$ 满足 $lim_(n -> infinity) (1/n) log abs(sum_i p_(n,i) theta_i) = log alpha$ 且最终有 $abs(p_(n,i)) <= beta^n$，则 $theta_1, dots, theta_N$ 在 $bb(Q)$ 上线性无关；下界条件不可省去，Pell 幂给出了取等的情形。Hančl 判别法：若 $d$ 个有理级数 $sum_n b_(i,n)/a_(i,n)$ 满足超双指数增长条件，且对充分大的 $n$ 有 $a_(i,n) divides a_(0,n)$，则 $1$ 与这 $d$ 个级数在 $bb(Q)$ 上线性无关；取 $a_(0,n) = 2^{2^n}$、$b_(0,n) = 1$ 即得级数 $sum_n 2^{-2^n}$ 的无理性。

在定量方面，若 $I_n = u_n/D_n + v_n alpha$ 满足 $abs(I_n) approx e^{-c_0 n}$、$abs(v_n) <= e^{(c_1 + delta) n}$、$D_n <= e^{(c_2 + delta) n}$ 且 $c_2 < c_0$，则 $alpha$ 的无理度不超过 $(c_0 + c_1)/(c_0 - c_2)$；整系数线性型的情形给出 $1 + b/a$。由 Roth 定理，代数无理数满足指数 $2$ 的界。

#theorem[Apéry 定理][$zeta(3)$ 是无理数。]

#proof[Beukers 的三重积分
$ I_n = integral_0^1 integral_0^1 integral_0^1 frac(x^n (1-x)^n y^n (1-y)^n w^n (1-w)^n, (1 - (1 - x y) w)^{n+1}) dif w dif y dif x $
可写成 $I_n = u_n/op("lcm")(1, dots, n)^3 + v_n zeta(3)$，其中 $u_n, v_n in bb(Z)$，并且 $0 < I_n <= (1/4)(sqrt(2) - 1)^{4(n-1)}$。又 $op("lcm")(1, dots, n)^3 <= e^{(3+delta) n}$，故 $I_n$ 趋于零的速度快于分母的增长，若 $zeta(3)$ 为有理数则迫使 $u_n = v_n = 0$，矛盾。]

Mahler 测度方面，首一复多项式的 Mahler 测度等于 $1$ 当且仅当它的全部根落在闭单位圆盘内；对代数数，这等价于其全部共轭落在闭单位圆盘内。又若 $P_1$ 本原，$P_1 divides P_2 = Q(X^r)$，$r$ 为素数且 $op("deg")(P_1)^2 < r$，则 $M(P_1)^r <= M(P_2)$。Mahler 测度对乘积可乘、对倒数多项式不变，首一多项式的测度至少为 $1$；常数项与根的模的乘积均不超过测度。此外，若一个 $b$ 进制数字序列具有指数 $t > 1$ 的重复前缀条件，且重复段长度趋于无穷、长度比有界，则它所表示的实数是超越数。多点重数估计所需的扇形 Nilsson 类、形式展开、局部微分算子与留数计算亦已建立。

#remark[猜想][弱 Schanuel 猜想断言：$cal(L)$ 中任何 $bb(Q)$-线性无关的有限组在 $bb(Q)$ 上代数无关；它推出 Baker 定理与 Hermite–Lindemann 定理。Lang–Rohrlich 猜想断言：对整数 $q > 2$，$pi$ 与 $Gamma(a/q)$（$1 <= a < q$，$op("gcd")(a, q) = 1$）生成的域的超越次数至少为 $1 + phi.alt(q)/2$；在 $q = 2$ 时 $Gamma(1/2)^2 = pi$ 说明这一界不可再提高。]
