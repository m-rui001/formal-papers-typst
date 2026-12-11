== 中心极限定理的精细化：Edgeworth 展开、Fejér–Esseen 平滑与 Hilbert 空间情形

记 $phi(x)$ 为标准正态密度，$Phi$ 为其分布函数。一阶 Edgeworth 密度因子是 $psi_1(x) = (1 - x^2) phi(x)$。它是偶函数，在 $x = 1$ 与 $x = -1$ 处取零，导数为 $(x^3 - 3 x) phi(x)$，在实轴上一致有界 $abs(psi_1(x)) <= 1$，导数满足 $abs(psi_1'(x)) <= 2$，且全积分为零。给定三阶累积量 $kappa_3$、标准差 $sigma$ 与样本量 $n$，一阶 Edgeworth 逼近为

$ E_(kappa_3, sigma, n)(x) = Phi(x) + frac(kappa_3, 6 sigma^3 sqrt(n)) psi_1(x). $

当 $kappa_3 = 0$ 时它退化为 $Phi$，一般情形下是全局 Lipschitz 的连续函数。

设 $mu$ 为实轴上的概率测度，$hat(mu)$ 为其特征函数。称 $mu$ 满足 Cramér 条件，若对每个 $delta > 0$ 存在 $rho < 1$，使 $abs(t) >= delta$ 时恒有 $abs(hat(mu)(t)) <= rho$。由特征函数的共轭对称性，只需在正半轴上验证；该条件在非退化仿射变换与标准化下不变。绝对连续于 Lebesgue 测度的概率测度都满足它，特别是一切非退化均匀分布与非退化正态分布；Dirac 质量与 Rademacher 分布则不满足。

平滑工具是实轴上的 Fejér–sinc 核 $k_T(x) = frac(T, 2 pi) "sinc"^2 lr((T x / 2))$。对 $x != 0$ 有闭式 $k_T(x) = frac(1 - cos(T x), pi T x^2)$，并有余弦积分表示 $k_T(x) = pi^(-1) integral_0^T (1 - t/T) cos(t x) dif t$。当 $T > 0$ 时 $k_T$ 是概率密度，其中心化原函数 $K_T$ 满足 $K_T' = k_T$ 与 $abs(K_T(y)) <= 1/2$，尾部满足 $integral_(abs(y) > s) k_T(y) dif y <= frac(4, pi T s)$。对概率测度 $mu$、$nu$，分布函数之差与 $k_T$ 的卷积可由 Parseval–Fubini 恒等式写成区间 $[-T, T]$ 上的带限 Fourier 积分；结合空间上的斜率与单调性去平滑引理，得到 Esseen 平滑不等式：若 $F_nu$ 为 $M$-Lipschitz，且 $t mapsto norm(hat(mu)(t) - hat(nu)(t))/abs(t)$ 在 $[-T, T]$ 上可积，则 $F_mu - F_nu$ 的一致范数由其平滑像以及依赖于 $M$、$T$ 的误差项控制。将 Fourier 变换 $integral psi_1(z) e^(i t z) dif z = t^2 e^(-t^2/2)$ 代入同一恒等式，即得一阶 Edgeworth 修正项的 Fejér–Fourier 平滑不等式。

#theorem[一阶 Edgeworth 展开][设独立同分布实随机变量具有有限三阶矩与正方差，其共同分布满足 Cramér 条件。记 $F_n$ 为标准化部分和的分布函数，$kappa_3$、$sigma$ 分别为标准化变量的三阶累积量与标准差，则

$ sup_(x in bb(R)) abs(F_n(x) - E_(kappa_3, sigma, n)(x)) = o(n^(-1/2)). $]

#proof[将所求之差与 $k_T$ 卷积，用 Parseval–Fubini 恒等式化为 $[-T, T]$ 上的带限积分；代入特征函数在零点的展开并分离出 $kappa_3$ 的一次修正项，Cramér 条件给出高频部分的一致可积控制，最后用去平滑引理转回分布函数本身。]

该展开对任何特征函数形如 $(hat(mu)(t/sqrt(n)))^n$ 的测度序列都成立，并可改写为累积量形式，逐点版本是它的特例。条件不可去：对称的 Rademacher 变量不满足 Cramér 条件，沿偶数样本量在 $x = 0$ 处达不到 $o(n^(-1/2))$ 的精度。

另一条精细化路线是 Gauss 混沌的极限定理。设 $(X, Y)$ 为中心化、方差为一、相关系数为 $rho$ 的联合正态对，$H_n$ 为概率论 Hermite 多项式。

#lemma[Hermite 相关与收缩不等式][对任意 $m$、$n$ 有 $bb(E)[H_m(X) H_n(Y)] = delta_(m n) n! rho^n$。若 $(U, V)$ 是 $bb(R)^r times bb(R)^r$ 中具有标准乘积正态边缘的中心化联合正态对，$h_1, h_2 in L^2(gamma_r)$ 的 Hermite 展开不含零次与一次项，则 $abs(bb(E)[h_1(U) h_2(V)])$ 被 $rho^2 norm(h_1)_2 norm(h_2)_2$ 控制。]

Hermite 多项式本身可按部分匹配展开：$H_n(x) = sum_M (-1)^(abs(M)) x^(n - 2 abs(M))$，其中 $M$ 取遍 $n$ 个指标上两两不相交的二元组；代入乘积累积量恒等式，得到无自环的 Gauss–Hermite 累积量图公式，即联合累积量等于按无自环图对协方差乘积求和。对平方可和的相关函数，连通图剥离引理断言：若 $p >= 3$，边多重集的底图连通且每个顶点至少与两条边相关，则相应的 $p$ 重相关和以 $N^(-p/2)$ 的尺度趋于零。

#theorem[秩不低于二的 Hermite 多项式的中心极限定理][设 $Y_1, Y_2, dots$ 为中心化平稳 Gauss 向量序列，$Y_1$ 服从标准乘积正态分布，各分量间的交叉协方差平方可和。则总次数不低于二的多元 Hermite 多项式的任意有限线性组合的部分和依分布收敛于正态分布，其极限方差由交叉协方差的平方可和级数给出。]

#proof[用 Hermite 相关公式把部分和的方差写成协方差乘积的图求和；收缩不等式与连通图剥离引理使一切非成对的高阶图对极限无贡献，成对图则给出 Cesàro 意义下的方差收敛。]

最后考虑无穷维情形。

设 $H$ 为实内积空间，$(b_i)_(i in I)$ 为其标准正交基，$X_(n m)$（$m < k_n$）为取值于 $H$ 的三角阵。若每个有效项属于 $L^2$，且对每个 $i in I$ 与 $epsilon > 0$ 都有

$ sum_(m < k_n) integral_(abs(lr(chevron.l X_(n m), b_i chevron.r)) > epsilon) lr(chevron.l X_(n m), b_i chevron.r)^2 dif P_n -> 0, $

则称该三角阵满足逐坐标的 Hilbert 空间 Lindeberg 条件。范数型 Lindeberg 条件蕴含上述逐坐标条件；条件对几乎处处修改不变，严格阈值与弱阈值给出同一条件。

#theorem[Hilbert 空间三角阵 Lindeberg 中心极限定理][设 $H$ 为可分实 Hilbert 空间，$X_(n m)$ 为行内相互独立、中心化的三角阵，满足上述条件。若沿基 $(b_i)$ 的有限维坐标投影依分布收敛于有限维正态分布，且行二阶矩迹 $sum_(m < k_n) bb(E)[norm(X_(n m))^2]$ 收敛于迹类算子 $C$ 的迹，则行和依分布弱收敛于协方差为 $C$ 的中心化 Hilbert 空间 Gauss 分布。]

#proof[坐标投影的有限维正态收敛由经典 Lindeberg 定理给出；迹的收敛补上二阶矩的一致控制，从而保证行和的胎紧性，有限维分布与胎紧性合起来给出弱收敛。]

若 $C != 0$，则平方范数分布无原子，其分布函数连续且在 $[0, infinity)$ 上严格递增，因此平方范数 $norm(sum_(m < k_n) X_(n m))^2$ 的分布函数按 Pólya 定理一致收敛于极限分布函数。
