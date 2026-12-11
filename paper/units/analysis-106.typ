== 椭圆型方程的极值原理、Schauder 估计与边值问题

设 $Omega subset.eq bb(R)^n$ 为开集，$D u$ 与 $D^2 u$ 分别记 $u$ 的梯度与 Hessian，$Delta$ 为欧氏 Laplace 算子。本节的结论沿着两条主线展开：系数与区域的正则性决定解的正则性，而极值原理控制解的零阶项。

#definition[非散度型算子、散度型椭圆性与区域类][
对系数场 $a_(i j)$、$b_i$、$c$ 与 $u in C^2(Omega)$，非散度型二阶线性算子由
$ cal(L)_(a,b,c) u (x) = sum_(i=1)^n sum_(j=1)^n a_(i j)(x) D^2 u(x)(e_i, e_j) + sum_(i=1)^n b_i(x) D u(x)(e_i) + c(x) u(x) $
给出；当 $a$ 为单位矩阵且低阶项消失时它就是 $Delta$。该算子在 $W^(2,p)(Omega)$ 中还有强形式，它与经典形式在几乎处处意义下相容。称散度型系数场 $A$ 在 $Omega$ 上一致椭圆，若存在 $0 < lambda <= Lambda$ 使几乎处处有
$ lambda abs(xi)^2 <= lr(chevron.l A(x) xi, xi chevron.r) <= Lambda abs(xi)^2 . $
有界非空开集称为 $C^(1,1)$ 类（相应地 $C^(2,alpha)$ 类），若每个边界点都有局部 $C^(1,1)$（相应地 $C^(2,alpha)$）展平微分同胚把边界映到超平面。$C^(2,alpha)$ 域必为 $C^(1,1)$ 域，且是正则开集；欧氏球与有界开区间都是 $C^(2,alpha)$ 域。
]

#lemma[强制性极值原理][
设 $cal(L)_(a,b,c)$ 的主部二次型非负，$op("tr")(a) <= T$，$norm(b) <= beta$，$c <= -gamma_0 < 0$。若 $u$ 在 $overline(Omega)$ 上连续、在 $Omega$ 内二阶连续可微、在 $partial Omega$ 上为零，且 $abs(cal(L)_(a,b,c) u) <= F$ 于 $Omega$，则
$ norm(u)_(L^infinity(overline(Omega))) <= F / gamma_0 . $
在全空间与半空间上只要求 $u$ 有界；单侧版本给出带边界数据的相应上界。
#proof[给 $u - F/gamma_0$ 加上二次障碍惩罚项并取内部极大点，令惩罚常数趋于极限即可；下界由 $u$ 与 $-u$ 的对称性得到。一维区间与半直线上的弱、强极值原理以及端点处的 Hopf 引理是同一论证的特例。]
]

#theorem[全局 $C^(2,alpha)$ 估计与 Dirichlet 问题的可解性][
设 $Omega subset.eq bb(R)^n$ 为有界 $C^(2,alpha)$ 域，$0 < alpha < 1$，系数 $a_(i j), b_i, c in C^(0,alpha)(overline(Omega))$，$a$ 一致椭圆且 $c <= 0$。则对任意 $f in C^(0,alpha)(overline(Omega))$ 与 $phi in C^(2,alpha)(overline(Omega))$，边值问题
$ cal(L)_(a,b,c) u = f "于" Omega, quad u = phi "于" partial Omega $
存在唯一解 $u in C^(2,alpha)(overline(Omega))$，并有只依赖区域、$alpha$ 与系数范数的先验估计。相应地，在 $bb(R)^(n+1)$ 上若 $c <= -gamma_0 < 0$，则
$ norm(u)_(C^(2,alpha)) <= C norm(cal(L)_(a,b,c) u)_(C^(0,alpha)) , $
而 $c = 0$ 时不存在这样的有限常数。
#proof[在标准化边界图卡中把算子拉回并冻结系数，得到半空间上小振荡系数的扰动问题，再用半空间预解式与内部缩放 Schauder 估计逐层提升；零阶项由极大值原理控制，全局范数由插值不等式闭合，最后以连续性方法得到存在性。]
]

#proposition[散度型弱解的 Caccioppoli 不等式与 Neumann 问题的 $H^2$ 可解性][
设 $A$ 可测且一致椭圆，$u in W^(1,2)(Omega)$ 是 $-op("div")(A nabla u) = 0$ 的弱解。则对每个满足 $overline(U) subset Omega$ 的开集 $U$，存在只依赖 $U$、$n$ 与椭圆常数的 $C > 0$ 使
$ integral_U abs(nabla u)^2 dif x <= C integral_Omega u^2 dif x , $
且有界解序列在 $W^(1,2)(Omega)$ 中有弱收敛子列。另一方面，在有界 $C^(1,1)$ 域上，对任意 $alpha, beta > 0$ 与 $f in L^2(Omega)$，移位齐次 Neumann 问题 $(alpha I - beta Delta) u = f$ 在 $W^(2,2)(Omega)$ 中唯一可解，并满足全局先验估计 $norm(u)_(W^(2,2)) <= C (norm(Delta_w u)_(L^2) + norm(u)_(L^2))$。
#proof[前者用截断函数作检验函数并吸收交叉项；后者把弱形式与 Green 第一、第二恒等式对照，再用 $H^2$ 内部估计与边界图卡得到全局正则性。]
]

#example[半直线 Green 核与一维均匀化][
对 $lambda > 0$，半直线上带齐次 Neumann 条件 $u'(0) = 0$ 的方程 $-u'' + lambda u = w$ 的 Green 核为
$ K_lambda (x, s) = frac(1, sqrt(lambda)) exp(-sqrt(lambda) max(x, s)) cosh(sqrt(lambda) min(x, s)) . $
它满足 $integral_0^infinity K_lambda (x, s) dif s = 1 / lambda$（$x >= 0$），相应的积分算子在 $L^2(0, infinity)$ 上自伴且范数不超过 $1 / lambda$。一维散度型方程 $(a u')' = f$ 在 $[x_L, x_R]$ 上带混合边值条件时，解由通量 $F(xi) = g_R - integral_xi^(x_R) f(s) dif s$ 的积分显式给出；纯 Dirichlet 齐次问题的常通量由柔度的区间平均决定，等效系数即调和平均
$ overline(a) = lr(( frac(1, x_R - x_L) integral_(x_L)^(x_R) a(xi)^(-1) dif xi ))^(-1) , $
当 $0 < m <= a <= M$ 时它落在 $m$ 与 $M$ 之间，离散与连续两种形式的调和平均—算术平均不等式均成立。
]

其余方向上，结论同样完整：带双曲正弦反应项的半线性 Poisson 方程在双边 $L^infinity$ 有界闭凸 Sobolev 子集上有唯一弱解并满足 Stampacchia 界；有界 $C^2$ 域的内向符号距离函数在边界的一个管状邻域内二阶连续可微；Hodge–Dirac 算子的平方逐分量等于 Laplace 算子，并给出全局 $L^2$ 能量恒等式。
