== 尖锐 Young 卷积不等式、强对数凹测度与双权 Hardy 不等式

设 $1 < p$，$p' = p / (p - 1)$ 为其共轭指数。Beckner 常数与三线性常数分别定义为
$ C_p = sqrt(frac(p^(1/p), (p')^(1/p'))) , quad B(c_1, c_2, c_3) = sqrt(frac(product_(i=1)^3 (1 - c_i)^(1 - c_i), product_(i=1)^3 c_i^(c_i))) . $
它们恒正，满足 $C_p C_(p') = 1$ 与 $C_2 = 1$，且 $B$ 可分解为三个 $C_p$ 值的乘积；特别地 $B(2/3, 2/3, 2/3) = C_(3/2)^3 = sqrt(3)/2 < 1$。

#theorem[尖锐 Young 卷积不等式][
设 $1 < p, q, r$ 满足 $1/p + 1/q = 1 + 1/r$，$f, g : bb(R) -> [0, infinity]$ 可测，则
$ norm(f * g)_(L^r(bb(R))) <= C_p C_q C_(r') norm(f)_(L^p(bb(R))) norm(g)_(L^q(bb(R))) $。
若 $E$ 为有限维实赋范空间、$mu$ 为其上的加性 Haar 测度，则同一不等式对 $E$ 上的函数成立；更一般地，对 $k >= 2$、$p_i > 1$、$r > 1$ 且 $sum_i 1/p_i = k - 1 + 1/r$，有
$ norm(f_0 * f_1 * ... * f_(k-1))_(L^r(E)) <= C_(r') product_i C_(p_i) product_i norm(f_i)_(L^(p_i)(E)) $，
而 $sum_i 1/p_i = k - 1$ 时有相应的 $L^infinity$ 端点形式。
]
#proof[一维情形由 Barthe 的最优传输证明给出：把一对 $(x, y)$ 沿最优映射推前到 $(x, x + y)$，再对三个因子分别用 Hölder 不等式并优化参数。$bb(R)^d$ 上的情形逐坐标应用一维结果，并以 Minkowski 积分不等式合并各坐标的积分；一般赋范空间的情形经 Haar 测度的坐标化归约到这一情形。多重卷积的结论由对因子数归纳得到。]

三线性形式为：若 $c_i in (0, 1)$ 且 $c_1 + c_2 + c_3 = 2$，则二重积分 $integral.double f_1(x)^(c_1) f_2(y)^(c_2) f_3(x + y)^(c_3) dif x dif y$ 被 $B(c_1, c_2, c_3)$ 与各 $f_i$ 的 $L^1$ 范数的相应幂的乘积所控制。标准高斯密度在 $c_1 = c_2 = c_3 = 2/3$ 时取等，故常数尖锐。把上述 $L^r$ 界用于均匀分布的指示函数，可得独立均匀随机向量之和的小球概率界，其常数由 $C_((k+1)/k)^(k+1) = (1 + 1/k)^(k/2) / sqrt(k + 1)$ 给出；在 $bb(R)$ 上取区间 $[-1, 1]$ 与 $k = 2$ 时该界为 $sqrt(3)/2 < 1$，因而非空洞。

#definition[强对数凹测度][
设 $E$ 为有限维实内积空间，$kappa > 0$，$V : E -> bb(R)$ 使 $V(x) - (kappa/2) norm(x)^2$ 为 $x$ 的凸函数。记
$ Z = integral_E e^(-V(x)) dif x , quad f(x) = Z^(-1) e^(-V(x)) , $
并令 $rho$ 为以 $f$ 为密度、关于 Lebesgue 测度的测度。
]

强凸函数在有限维内积空间上连续，并在唯一一点 $x_0$ 取得全局最小值，且 $V(x) >= V(x_0) + (kappa/2) norm(x - x_0)^2$。因此 $f(x) <= f(x_0) e^(-(kappa/2) norm(x - x_0)^2)$：$Z$ 有限且为正，$rho$ 是概率测度，关于 Lebesgue 测度绝对连续，拓扑支撑为全空间，并具有各有限阶矩；密度 $f$ 属于有界变差函数空间，且有显式的全变差界。

#theorem[Brascamp–Lieb 方差与协方差不等式][
设 $rho$ 如上，$v in E$。则
$ "Var"_rho (lr(chevron.l x, v chevron.r)) <= norm(v)^2 / kappa $。
若 $P subset E$ 为可测凸集且 $rho(P) > 0$，则同一界对限制在 $P$ 上并归一化的条件测度成立。对 $C^1$ 函数，成立带 Hessian 权的方差与协方差不等式，并推出 Poincaré 不等式、Bakry–Émery 对数 Sobolev 不等式以及协方差的 Cauchy–Schwarz 型估计。
]
#proof[一维情形先对 $C^3$ 势用单调传输把测度送到标准高斯，并结合高斯 Poincaré 不等式；再以凸磨光与紧穷竭推广到任意可测的强对数凹密度。高维情形沿单位方向投影，由 Prékopa–Leindler 定理知边缘仍强对数凹，再应用一维结论。]

常数 $kappa^(-1)$ 是尖锐的：二次势 $V(x) = (kappa/2) norm(x)^2$ 给出各向同性高斯并取等，而 $kappa = 0$ 的 Laplace 族 $V_epsilon(x) = epsilon abs(x)$ 表明一致界不再成立。与方差为 $a > 0$ 的中心各向同性高斯作卷积后，所得势仍强凸，其最佳参数为 $(kappa^(-1) + a)^(-1)$，二次势情形给出等式。

#theorem[Talagrand 二次传输–熵不等式][
设 $rho$ 为 $kappa$-强对数凹概率测度，$nu$ 为 $E$ 上任意概率测度，则
$ W_2(rho, nu)^2 <= (2/kappa) cal(H)(nu | rho) $；
对两个 $kappa$-强对数凹测度，相应的二分之一阶 Rényi 散度界亦成立。
]
#proof[沿唯一的位移插值考察熵的凸性，并由强凸性给出其二阶导数的下界；二次势情形可由直接计算得到取等。]

常数同样尖锐：二次势满足参数为 $c$ 的二次传输–熵不等式当且仅当 $c >= kappa^(-1)$。以上理论可推广到在凸的有效定义域之外取 $+infinity$ 的正常、下半连续的 $kappa$-强凸势：此时未归一化密度可积，并有二次加仿射的下界与高斯包络，故条件与无条件的 Brascamp–Lieb 界以及协方差矩阵的 Loewner 序界仍然成立。

#definition[双权 Hardy 算子与 Bradley 常数][
对 $t > 0$ 置
$ H f(t) = integral_0^t f(s) dif s , quad H^* f(t) = integral_t^infinity f(s) dif s . $
对 $1 < p <= q < infinity$ 与权 $h, omega$，定义
$ B_(p, q)(h, omega) = sup_(t > 0) lr(( integral_t^infinity h(s) dif s ))^(1/q) lr(( integral_0^t omega(s)^(-1/(p - 1)) dif s ))^(1 - 1/p) . $
]

#theorem[Bradley 双权 Hardy 不等式][
设 $1 < p <= q < infinity$，$h, omega$ 为几乎处处可测的非负权。则对所有可测的 $f$，
$ norm(H f)_(L^q(h)) <= C norm(f)_(L^p(omega)) $
成立当且仅当 $B_(p, q)(h, omega) < infinity$，且最佳常数与 $B_(p, q)(h, omega)$ 只相差依赖于 $p, q$ 的因子。
]
#proof[充分性由对单调积分的幂不等式与对偶论证给出，必要性则代入截断的检验函数；对共轭算子 $H^*$，用倒数变换把问题化归为前向情形。]

有限区间 $(0, b)$ 上有同样的刻画，其常数对右端点 $b$ 单调，并可由把内权在区间外延拓为 $+infinity$ 的截断权归约到半直线情形；$p = q = 2$ 时相应二次不等式的尖锐因子为 $4$，并由此得到满足 $f(0) = 0$ 的 $C^1$ 函数的一阶导数型 Hardy 不等式。例如在 $(0, 1)$ 上取 $h = omega = 1$ 时常数为 $1/2$，而半直线上相应常数为 $+infinity$。离散情形对序列的 $ell^p$ 半范数给出 $1 <= p <= q <= infinity$ 全范围内的 Muckenhoupt–Bradley 刻画，最佳常数与相应离散测试常数之间相差因子 $p^(1/q) (p')^(1/p') in [1, 2]$，且该因子等于 $2$ 当且仅当 $p = q = 2$。
