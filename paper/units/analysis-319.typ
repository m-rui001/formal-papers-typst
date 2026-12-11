== 蒙日–安培方程的全局古典可解性

设 $Omega subset bb(R)^n$（$n >= 1$）。对开集 $U$，记 $C^(k,alpha)(overline(U))$ 为 $U$ 上这样的函数构成的 Banach 空间：直到 $k$ 阶的各阶 Fréchet 导数都能连续延拓到闭包 $overline(U)$，并且 $k$ 阶导数在 $overline(U)$ 上是 $alpha$-Hölder 的（$0 < alpha < 1$）；取 $alpha = 0$ 时所得空间与 $C^k(overline(U))$ 等价范数。开集上的一致连续函数可以唯一地延拓到闭包，闭包上的有界连续场也可以在外部补零延拓到全空间，这两个延拓算子在下面的局部化与坐标拉回论证中反复使用。

#definition[一致凸区域][设 $k >= 2$。有界非空开凸集 $Omega subset bb(R)^n$ 称为一致凸的 $C^k$ 区域，如果存在包含 $overline(Omega)$ 的开邻域 $W$ 以及定义函数 $rho in C^k(W)$，使得 $Omega = lr(\{ x in W | rho(x) < 0 \})$，$rho$ 在 $partial Omega$ 上梯度不为零，并且 $D^2 rho$ 在 $partial Omega$ 上一致正定。]

一致凸的 $C^k$ 区域（$k >= 3$）自动是 $C^(2,alpha)$ 区域与 $C^(1,1)$ 区域，这由定义函数与 $C^3$ 逆函数定理直接得到。开球是任意阶的一致凸区域；空集、全空间与圆环都不是一致凸区域，它们分别违反非空性、有界性与凸性。

#definition[蒙日–安培算子][对 $u in C^2(Omega)$，以 $D^2 u(x)$ 记 $u$ 在 $x$ 处的 Hessian 矩阵，其 $(i,j)$ 元为 $D^2 u(x)(e_i, e_j)$；蒙日–安培行列式定义为 $op("det") D^2 u(x) = op("det")(D nabla u)(x)$，余因子矩阵定义为 $op("cof") D^2 u(x) = op("adj")(D^2 u(x))$。]

在二阶可微点处，Hessian 矩阵与余因子矩阵都是对称的，并且恒有 $op("det")(op("cof") D^2 u) = (op("det") D^2 u)^(n-1)$ 与 $D^2 u (op("cof") D^2 u) = (op("det") D^2 u) I$。凸函数的 Hessian 矩阵处处半正定。

#lemma[谱一致椭圆性][设 $u$ 在 $Omega$ 上凸且二阶可微，$0 < lambda <= op("det") D^2 u(x)$，$norm(D^2 u(x)) <= M$，且 $lambda <= M^n$。则存在只依赖 $n, lambda, M$ 的常数 $lambda_0 > 0$ 与 $Lambda_0 > 0$，使 $lambda_0 I <= D^2 u(x) <= Lambda_0 I$ 在 $Omega$ 上处处成立；余因子矩阵 $op("cof") D^2 u$ 也满足同样类型的一致正定界。]

#proof[由 $op("det") D^2 u = product_i lambda_i$ 与 $abs(lambda_i) <= M$，对特征值用算术–几何平均不等式即可得到每个特征值的正下界与上界；余因子矩阵的特征值是各特征值的 $n-1$ 重乘积，故结论随之成立。]

先验估计按由弱到强的顺序建立。比较原理给出解的 $C^0$ 估计与边界上的 $C^1$ 估计；在边界点处用 Householder 反射作刚体运动把法向规范化，再结合切向一阶、二阶导数恒等式与障碍函数，得到切向二阶导数和混合二阶导数的边界估计；配合内部的二阶约化即得全局 $C^2$ 估计。半空间上的变系数 Schauder 估计由冻结系数得到，平边界上的法向导数由 Krylov 边界 Harnack 不等式控制，而内部的二阶导数由 Evans–Krylov 估计控制。

#theorem[全局二阶先验估计][设 $Omega$ 为有界一致凸的 $C^4$ 区域，$u in C^4(overline(Omega))$ 为凸函数，满足 $op("det") D^2 u = g$ 于 $Omega$、$u = phi$ 于 $partial Omega$，其中 $0 < c_g <= g <= C_g$。则 $u$ 的 $C^2$ 范数被只依赖 $Omega$、$n$、$c_g$、$C_g$ 与边值数据的常数控制；并且存在 $gamma in (0,1)$，使 $D^2 u$ 在 $overline(Omega)$ 上是 $gamma$-Hölder 的。]

#proof[以边界展平图把边界附近拉回半空间，在半空间上用冻结系数与反射延拓得到 $C^(2,alpha)$ 型估计；Krylov 的平边界 $C^(1,gamma_1)$ 估计与内部 Evans–Krylov 的 $C^(0,gamma_0)$ 估计经有限紧致覆盖拼接，并利用余因子矩阵的 Schur 补扰动估计处理法向分量，即得所述的全局估计。]

线性理论是最后一步的基础。设 $L u = -(sum_(i,j) a_(i j) partial_i partial_j u + D u(b) - c u)$，系数属于 $C^(0,alpha)(overline(Omega))$，$c >= 0$，且 $lambda I <= (a_(i j)) <= Lambda I$。在有界一致凸的 $C^5$ 区域上，利用保持区域、闭包与边界不变的微分同胚单参数族作差商，可以把 $C^(2,alpha)$ 估计逐阶提升。

#theorem[线性 Schauder 理论与连续性方法][在上述假设下，对任意 $f in C^(0,alpha)(overline(Omega))$ 与 $phi in C^(2,alpha)(overline(Omega))$，Dirichlet 问题 $L u = f$ 于 $Omega$、$u = phi$ 于 $partial Omega$ 有唯一解 $u in C^(2,alpha)(overline(Omega))$，并满足相应的全局先验估计；若系数与右端项更光滑，则解相应地属于 $C^(3,alpha)$ 或 $C^(4,alpha)$。]

#proof[全局先验估计由半空间估计与边界展平图得到，存在性由 Leray–Schauder 延拓（等价地，由连续性方法）给出，唯一性由最大值原理给出；高阶正则性由差商算子与系数交换子的 $C^(0,alpha)$ 估计逐阶提升。]

#theorem[蒙日–安培方程的全局 $C^(4,alpha)$ 可解性][设 $Omega subset bb(R)^n$ 为有界一致凸的 $C^5$ 区域，$0 < alpha < 1$，$phi in C^5(overline(Omega))$，$g in C^(2,alpha)(overline(Omega))$ 且 $g > 0$。则 Dirichlet 问题 $op("det") D^2 u = g$ 于 $Omega$、$u = phi$ 于 $partial Omega$ 有唯一凸解 $u in C^(4,alpha)(overline(Omega))$，并且该解连续依赖于数据 $(g, phi)$。]

#proof[方程的线性化算子以余因子矩阵为主部，由 Jacobi 恒等式与逆 Hessian 系数的 $C^(0,alpha)$ 估计，可把微分后的方程纳入线性 Schauder 理论，从而把 $C^(2,gamma)$ 解提升为 $C^(4,alpha)$ 解。行列式的逐次伸缩恒等式与余因子扰动估计说明非线性映射在 $C^(4,alpha)$ 的一个开集上是开的；结合全局二阶先验估计与线性理论，用 Leray–Schauder 延拓得到存在性，由压缩映射得到唯一性与连续依赖性。]
