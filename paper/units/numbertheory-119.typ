== Selberg zeta 函数、Siegel $E$-函数与椭圆曲线的局部导子

设 $Gamma <= "PSL"_2(bb(R))$ 离散、无挠，且商空间 $Gamma without bb(H)$ 紧，这样的群称为紧致无挠 Fuchs 群。亏格 $g >= 2$ 的显式双曲曲面群都是这样的群，其双曲余体积由 Gauss–Bonnet 公式给出为 $4 pi (g - 1)$。

#definition[Selberg zeta 函数][
元素 $gamma in Gamma$ 称为本原的，若 $gamma != 1$ 且它不是 $Gamma$ 中任何元素的 $m >= 2$ 次幂；本原闭测地线即由本原元素组成的共轭类，其范数定义为 $N(P) = op("exp")(l(P))$，其中 $l(P)$ 是任一代表元的双曲平移长度。Selberg zeta 函数在半平面 $"Re"(s) > 1$ 上由 Euler 乘积
$ Z_Gamma(s) = product_(P in cal(P)) product_(n >= 0) (1 - N(P)^(-s - n)) $
给出，其中 $cal(P)$ 为本原闭测地线之集；$Z_Gamma$ 定义为与该乘积在半平面上一致的唯一整函数。
]

紧致性给出正的 systole：存在 $delta > 0$，使非单位元的平移长度至少为 $delta$，故每条本原闭测地线的范数大于 $1$。

#theorem[紧曲面的解析延拓与函数方程][
对每个紧致无挠 Fuchs 群 $Gamma$，$Z_Gamma$ 是 $bb(C)$ 上的整函数，在 $"Re"(s) > 1$ 上与 Euler 乘积一致且不为零，并在 $s = 1$ 处有单零点；在临界带 $0 < "Re"(s) < 1$ 上有函数方程
$ Z_Gamma(1 - s) = Z_Gamma(s) op("exp")((4 - 4 g) Phi(s)) $
其中 $Phi$ 是 Selberg 的相位积分。素测地线 Dirichlet 级数 $sum_P N(P)^(-sigma)$ 对每个 $sigma > 1$ 收敛；比值 $Z_Gamma(s + 1) / Z_Gamma(s)$ 是 $bb(C)$ 上的亚纯函数，在 $s = 1$ 处有单极点，并在 $"Re"(s) > 1$ 上等于 $product_P (1 - N(P)^(-s))^(-1)$。
]
#proof[Selberg 迹方法给出解析延拓与相位积分形式的函数方程，Euler 乘积的伸缩恒等式给出与简单测地乘积的对应。紧致性不可省去：平凡子群与 $z arrow.r op("exp")(z)$ 生成的循环群虽离散，却都不紧致无挠。]

#definition[Siegel $E$-函数][
整函数 $f : bb(C) -> bb(C)$ 称为 Siegel $E$-函数，若存在 $bb(Q)$ 的有限次扩张 $K subset bb(C)$ 及 $a_n in K$，使 $f(z) = sum_(n >= 0) a_n z^n / n!$ 对一切 $z in bb(C)$ 收敛，并且存在常数 $C > 0$，使每个 $a_n$ 的全体共轭的绝对值及其分母都不超过 $C^n$。
]

这类函数对取负、有限和、代数常数倍以及代数伸缩复合封闭，包含代数系数多项式与 $op("exp")(alpha z)$（$alpha$ 为代数数）；但 $f(0)$ 必为代数数，故取超越值的常值函数（如 $pi$）不是 $E$-函数。Hermite–Lindemann 定理给出非零代数数 $alpha$ 处 $op("exp")(alpha)$ 的超越性，由此得到 $e$ 与 $pi$ 的超越性。

对清化的线性微分方程组 $T(z) f_i'(z) = sum_j A_(i j)(z) f_j(z) + b_i(z)$，系数均取自 $bb(C)[z]$；称函数族在 $bb(C)(z)$ 上代数无关，若以 $bb(C)[z]$ 为系数的多项式在该族上恒等消失时必为零多项式。非奇异代数点是非零且使 $T(alpha) != 0$ 的代数数 $alpha$，其存在当且仅当 $T != 0$。

#theorem[指数积分级数的 $E$-函数性质与函数独立性][
级数 $E(z) = sum_(n >= 0) z^(n + 1) / ((n + 1)(n + 1)!)$ 是整函数，也是 Siegel $E$-函数，且函数对 $(op("exp")(z), E(z))$ 满足清化方程组 $z y_0' = z y_0$、$z y_1' = y_0 - 1$，并在 $bb(C)(z)$ 上代数无关。更一般地，若实数族 $(mu_i)$ 在 $bb(Z)$ 上线性无关，则函数族 $op("exp")(mu_i z)$ 在 $bb(C)(z)$ 上代数无关。
]
#proof[逐项求导给出 $z E'(z) = op("exp")(z) - 1$，实级数与复级数在实轴上一致；$E$-函数性质依赖于最小公倍数的增长估计 $log op("lcm")(1, dots, n) <= (log 4 + 4) n$。函数独立性则由指数族的线性无关性得到。]

在含无穷远点的有限点集上，Nilsson 类函数的多项式余项满足重数上界，其常数依赖于微分方程组；反例表明该常数不能与方程组无关，余项的线性无关性也不可省去。

转到非阿基米德赋值处。由 Tate 算法得到 Kodaira 约化符号，并据此读出粗约化型：好、乘性、加性，其温和导子指数分别为 $0$、$1$、$2$，且不超过 Ogg 指数。对域 $k$ 上的线性表示 $rho : I -> "GL"_2(k)$，温和 Artin 导子指数为 $op("dim")_k (V / V^I)$；它与椭圆导子指数之差称为 Kraus 缺陷。

#theorem[温和导子指数与惯性作用][
温和 Artin 导子指数为零当且仅当惯性作用平凡；若存在 $g in I$ 使 $op("det")(rho(g)) = 1$ 且 $op("tr")(rho(g)) != 2$，则该指数等于 $2$；若 $rho$ 是由 $A in "SL"_2(k)$ 生成的循环表示，$op("tr")(A) = 2$ 且 $A != 1$，则该指数等于 $1$。对 $ell in.not lr(\{ 2, 3 \})$，Serre 的温和导子指数在每个加性 Kodaira 符号处都等于 $2$；它为零当且仅当符号为 $I_n$ 且 $ell divides n$，或 $ell = 2$、符号为 $I_n^*$ 且 $2 divides n$。若特征 $p$ 的上三角惯性表示在 $ker(psi)$ 上非分裂，则 $p divides abs(rho(I))$。
]
#proof[第一断言由不变子空间等于全空间当且仅当表示平凡得到，其余情形逐一代入计算不变子空间的维数，并按 Kodaira 符号分类。非分裂性给出 $ker(psi)$ 中的 $p$ 阶元，由此得到整除性。]

设 $B_2(R)$ 为 $op("GL")_2(R)$ 的上三角 Borel 子群。子群 $H$ 称为可约的，若存在非零向量 $v in R^2$，使每个 $g in H$ 把 $v$ 映为它的数倍。则 $B_2(R)$ 及其一切子群可约；在约化交换环上，含两个初等换位 $T_(0, 1)(1)$、$T_(1, 0)(1)$ 的子群不可约，故 $op("GL")_2(R)$ 不可约；在域 $K$ 上，$H$ 可约当且仅当存在 $C in op("GL")_2(K)$ 把 $H$ 共轭进 $B_2(K)$。

最后考虑 Ekedahl–Oort 层的组合不变量。在 Coxeter 系中，左极小陪集代表由“对 $J$ 中每个简单反射均无左降”刻画，取逆给出它与右极小陪集代表的对偶，以及它与右陪集空间 $W_J without W$ 的典范双射。亏格 $g$ 的 Oort 初等序列是满足 $phi(0) = 0$ 且相邻增量取 $0$ 或 $1$ 的映射 $phi$，它与长度为 $g$ 的 0-1 步长向量一一对应。

#theorem[Ekedahl–Oort 层的维数][
对亏格 $g$ 的 Oort 初等序列 $phi$，相应 Siegel 模簇层的维数为 $d(phi) = sum_(i = 1)^g phi(i)$，它满足加权步长公式
$ d(phi) = sum_(j = 0)^(g - 1) (g - j) (phi(j + 1) - phi(j)) $
以及锐上界 $d(phi) <= g (g + 1) / 2$。以 $f(phi)$ 记满足 $phi(i) = i$ 的指标个数，以 $a(phi) = g - phi(g)$ 记 $a$-数，则 $f(phi) + a(phi) <= g$，且 $f(phi) = g$ 当且仅当 $phi(i) = i$，$a(phi) = g$ 当且仅当 $phi = 0$。
]
#proof[对步长指标按是否严格递增作展开即得加权公式；各项权不超过 $g - j$，求和给出上界，$phi(i) = i$ 时取等。$a$-数与 $p$-秩的界由 $phi(i) <= i$ 逐项相加得到。]
