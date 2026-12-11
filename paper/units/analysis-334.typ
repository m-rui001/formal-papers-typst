== 抛物型方程的 Cauchy 问题与光滑 Neumann 区域

设 $E$ 为实赋范空间，$t_0 < t_1$，$0 < alpha < 1$。闭时空板 $S = E times [t_0, t_1]$ 上赋予抛物度量，其上的二阶抛物型 Hölder 空间 $C_b^(2+alpha,1+alpha/2)(S)$ 由函数本身及其时间导数、空间一阶与二阶导数的抛物型 $alpha$-Hölder 范数定范。

#definition[抛物型算子与初值、终值数据算子][设 $a_(i j), b_i, c$ 为 $S$ 上的抛物型 $alpha$-Hölder 系数。定义
$ P_(a,b,c) u = partial_t u - sum_(i,j) a_(i j) partial_(x_i) partial_(x_j) u + sum_i b_i partial_(x_i) u + c u . $
初值数据算子 $Phi_(a,b,c)$ 把 $u$ 送到 $(P_(a,b,c) u, op("tr")_(t_0) u)$，其中 $op("tr")_t u$ 是 $u$ 在时刻 $t$ 的空间迹。反向算子由关于 $t_0 + t_1$ 的时间反演得到，终值数据算子把 $u$ 送到 $(P_(a,b,c)^("back") u, op("tr")_(t_1) u)$。]

这两个算子都是有界线性算子，其算子范数由系数控制：若 $A, B, C$ 分别为二阶、一阶、零阶系数算子，则 $norm(Phi_(a,b,c)) <= 1 + norm(A) + 24 (norm(B) + norm(C))$；它们对系数是 Lipschitz 依赖的，欧氏情形下可用各坐标系数范数之和给出界。时间平移 $(x, t) -> (x, t+s)$ 给出平移板之间 Hölder 空间的等距同构，并与抛物型算子交换；逐点乘以 $op("exp")(mu (t - t_0))$ 则把零阶系数 $c$ 平移为 $c - mu$。与时间无关的函数等距地嵌入抛物型空间，并给出拓扑直和分解
$ C_b^(2+alpha,1+alpha/2)(S) = cal(S) plus.o op("ker")(op("tr")_t) $，
其中 $cal(S)$ 为定常函数构成的闭子空间；在定常场上，抛物型算子化为相应的椭圆型算子，正向取负号，反向取正号。

#theorem[整体抛物型 Schauder 估计与 Cauchy 问题同构][设主部一致椭圆：
$ lambda norm(xi)^2 <= sum_(i,j) a_(i j)(p) xi_i xi_j <= Lambda norm(xi)^2, quad norm(a_(i j)), norm(b_i), norm(c) <= M, $
其中 $0 < lambda <= Lambda$，$M >= 0$。则存在只依赖于 $n, alpha, lambda, Lambda, M$ 及时间跨度上界的常数 $C > 0$，使
$ norm(u) <= C lr(( norm(P_(a,b,c) u) + norm(op("tr")_(t_0) u) )) $
对所有 $u in C_b^(2+alpha,1+alpha/2)(S)$ 成立；并且 $Phi_(a,b,c)$ 是 Banach 空间同构，其逆满足
$ norm(Phi_(a,b,c)^(-1)(f, g)) <= C (norm(f) + norm(g)). $]

#proof[用截断函数把问题局部化，并把主部冻结在球心，常系数估计经时间平移搬到任意闭板，冻结误差由系数的 Hölder 模吸收；再用全空间抛物型极值原理去掉函数值范数这一低阶项。满射性由常系数热算子出发的凸同伦与上述先验估计得到，单射性则取自退化椭圆情形下的唯一性。逆算子范数的一致界及其对系数的 Lipschitz 依赖由同一估计与预解式扰动不等式推出。]

一致椭圆 Hölder 系数组在乘积范数拓扑下构成开集，逆算子在该开集上按算子范数连续。初值项不可省去：与椭圆型方程中零阶项具有强制性时不同，抛物型 Cauchy 问题不能仅由 $norm(P_(a,b,c) u)$ 控制 $norm(u)$，常值函数即给出反例。

#corollary[终值问题][对终值数据算子，同样的同构、唯一可解性与逆算子的一致范数界成立；其逆由正向 Cauchy 问题之逆与时间反演共轭得到，对系数同样连续依赖。]

转向有界区域。设 $Omega subset bb(R)^n$（$n >= 2$）为有界开集，边界一致 $C^(2,theta)$（$0 < theta < 1$），外法向单位向量 $nu$ 在边界上连续，并满足 Gauss–Green 散度定理；称这样的 $Omega$ 为光滑 Neumann 区域。记 $Q_T = Omega times (0, T)$，其闭包上的各向异性 Schauder 范数由 $u$、$nabla u$、$partial_t u$ 与二阶空间偏导的抛物型 $C^(delta,delta/2)$ 范数以及 $partial_(x_i) u$ 关于时间的 $frac(1+delta, 2)$-Hölder 半范数组成。

#definition[经典 Neumann 问题][屏蔽 Neumann 边值问题为 $ -Delta V + lambda V = g $ 于 $Omega$ 内，$lr(chevron.l nabla V, nu chevron.r) = 0$ 于边界上；抛物型 Neumann 初边值问题为 $cal(P)_(b,c) u = f$ 于 $Q_T$ 内，$lr(chevron.l nabla u, nu chevron.r) = 0$ 于侧边界上，初值 $u(x,0) = u_0(x)$。两者的经典解分别要求 $V in C^2(overline(Omega))$ 与 $u in C^(2+delta,1+delta/2)(overline(Q_T))$，系数 $b, c$ 具有相应的抛物型 Hölder 正则性。]

这两个问题都是线性的：解对源项与初值的和、数乘与差封闭。几何上，区域所携带的抽象外法向与任意边界图坐标给出的几何外法向逐点一致，这由图坐标下的局部散度恒等式得到。欧氏球是光滑 Neumann 区域，其散度定理由极坐标与一维 Du Bois--Reymond 引理给出；若把单位球的外法向换成内法向，则所得区域不再是光滑 Neumann 区域。更一般地，一致 $C^(k,gamma)$ 定义函数边界给出无坐标的内法向，它等于定义函数梯度的单位化，在连续线性同构与平移下按相应方式变换，并对 Hölder 指数与可微阶数单调。
