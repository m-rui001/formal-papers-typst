== 径向椭圆权、非线性位势与正则化方程的内部正则性

#definition[径向椭圆权][
设 $mu$ 是 $[0, infinity)$ 上的光滑正函数，存在常数 $0 < c_0 <= c_1$ 与 $theta_0 < 1$、$theta_1 > 0$，使得对一切 $s >= 0$ 有
$ c_0 <= mu(s) <= c_1 $，且
$ - theta_0 <= frac(2 s mu'(s), mu(s)) <= theta_1 $。
]

由权 $mu$ 构造势能密度、通量场与缩放梯度映射：
$ F(xi) = frac(1, 2) integral_0^(norm(xi)^2) mu(s) dif s $，
$ A(xi) = mu(norm(xi)^2) xi $，
$ V(xi) = sqrt(mu(norm(xi)^2)) xi $。
通量场在 $xi$ 处的导数为
$ D A(xi) = mu(norm(xi)^2) "id" + 2 mu'(norm(xi)^2) xi xi^T $，
其中第二项是秩一算子 $eta mapsto 2 mu'(norm(xi)^2) lr(chevron.l xi, eta chevron.r) xi$。条件 $theta_0 < 1$ 保证 $D A$ 一致椭圆。

#definition[Hedberg–Wolff 位势][
设 $X$ 为伪度量空间，$nu$ 为其上的测度，$alpha, p, s in bb(R)$ 且 $p > 1$。置
$ w(x, r) = frac(lr([ nu(B(x, r)) r^(alpha p - s) ])^(1/(p - 1)), r) $。
连续位势、$R$-截断位势与二进级数分别定义为
$ cal(W)_(alpha, p, s)(x) = integral_0^infinity w(x, r) dif r $，
$ cal(W)_(alpha, p, s)^R (x) = integral_0^R w(x, r) dif r $，
$ cal(W)_(alpha, p, s)^"dyad" (x) = sum_(k in bb(Z)) lr([ nu(B(x, 2^k)) 2^(k (alpha p - s)) ])^(1/(p - 1)) $。
]

#theorem[二进比较与 $p = 2$ 时的线性退化][
若 $1 < p$ 且 $alpha p <= s$，则存在只依赖 $alpha, p, s$ 的常数 $c_1, c_2 > 0$，使得
$ c_1 cal(W)_(alpha, p, s)^"dyad" (x) <= cal(W)_(alpha, p, s)(x) <= c_2 cal(W)_(alpha, p, s)^"dyad" (x) $。
若 $p = 2$ 且 $s = 2 alpha + gamma$、$gamma > 0$，则连续位势与同一测度的线性 Riesz 位势相等。
]

#proof[被积函数在每个二进区间上单调，故积分与二进级数可逐区间比较，常数可显式写出。$p = 2$ 时被积函数关于半径的幂次可分解，交换积分次序即把非线性位势化为线性位势。]

零测度的连续位势恒为零；位势对测度单调，并对测度的数乘具有 $1/(p-1)$ 次齐次性；沿趋于无穷的递增截断半径，截断位势单调收敛到连续位势。对点质量 $delta_(x_0)$，连续位势在极点处为无穷，而当 $alpha p < s$ 时在 $x != x_0$ 处有精确的径向公式，截断位势在 $R <= d(x, x_0)$ 时为零。若局部成立上 Ahlfors 衰减 $nu(B(x, r)) <= M r^sigma$ 且 $sigma > s - alpha p$，则截断位势有限；再加上 $alpha p < s$ 与有限总质量即可得到全局有限。条件 $alpha p < s$ 不可减弱：在 $bb(R)^3$ 上取限制在单位球上的体积测度，临界指数 $(alpha, p, s) = (1, 3, 3)$ 时全局位势仍为无穷。

为应用这些位势估计，需要一套测试函数演算。欧氏球的体积关于半径有精确的径向缩放，且存在支撑严格位于 $B(x_0, R)$ 内、在闭球 $overline(B)(x_0, r)$ 上等于 $1$ 的光滑径向截断 $eta$，其梯度满足 $norm(nabla eta) <= c / (R - r)$。弱 Dirichlet 梯度类对数乘、加法、与满足 $Phi(0) = 0$ 且 $abs(Phi') <= L$ 的 $C^1$ 函数复合、以及与有界且梯度有界的 $C^1$ 函数相乘都封闭；$C_c^1(Omega)$ 中的函数本身属于该类，而由 $C_c^1$ 逼近所得的极限自动给出对每个测试函数的分部积分。弱梯度在每个水平集上几乎处处为零，并可在任意开子集上限制为 $W^(1,p)$ 函数。对 $1 < p <= N$，记
$ kappa(N, p) = frac(2 N, 2 N - p) in (1, 2] $；
由上述演算得到尺度不变的球 Sobolev 不等式：存在只依赖 $N, p$ 的常数 $C$，使支撑在 $B(x_0, r)$ 内的 $w$ 满足
$ norm(w)_(L^(kappa p)(B(x_0, r))) <= C r norm(nabla w)_(L^p(B(x_0, r))) $。
该不等式对局部化乘积 $eta w$ 同样成立，无需球包含于定义域。

#lemma[容量弥散测度下的消去][
设 $1 <= p$，$Omega$ 为开集，$nu$ 为 $Omega$ 上有限的 $p$-容量弥散测度。若 $w$ 在 $Omega$ 上有弱 Dirichlet 梯度 $g_w$ 且 $g_w = 0$ 几乎处处，则 $w = 0$ 在 $nu$-几乎处处意义下成立；若可测集 $E subset Omega$ 在高度 $c > 0$ 上被梯度 $L^p(Omega)$ 范数任意小的 $W_0^(1,p)(Omega)$ 函数 $nu$-几乎处处控制，则 $nu(E) = 0$。
]

#proof[以梯度范数任意小的截断函数作测试函数并取极限。]

借助这条引理，有界开集上非负重整化 $p$-Laplace 解的容量消失性质与方程恒等式可以合并为一组结构条件，其中 $1 < p <= N$ 且边值测度有限。

#theorem[正则化径向椭圆方程的内部 $C^2$ 正则性][
设 $mu$ 为径向椭圆权，$Omega subset bb(R)^(n+1)$ 为开集。若 $h in W^(1,2)(Omega)$ 是方程
$ - op("div")(A(nabla h)) = 0 $
的弱解，则 $h in C^2(Omega)$。
]

#proof[先用 Nirenberg 差商估计得到局部 $H^2$ 界，再由 Sobolev 嵌入得到局部 $C^(1, beta)$ 正则性；代入方程并利用 $D A$ 的光滑性与一致椭圆即可提升到 $C^2$。]

对经典 $C^2$ 解还可得到尺度不变的定量估计。归一化线性化系数矩阵 $mu(norm(xi)^2)^(-1) D A(xi)$ 的椭圆常数为 $1 - theta_0$ 与 $1 + theta_1$，与全局界 $c_0, c_1$ 无关；加权 Hessian 密度
$ 2 sum_j lr(chevron.l D(nabla h) b_j, D A(nabla h)(D(nabla h) b_j) chevron.r) $
非负。以它为测试量作 Moser 迭代，给出只依赖维数与 $(theta_0, theta_1)$ 的内部梯度界，并在水平集上给出相应的择一估计。另一方面，通量差可线性化为割线平均矩阵
$ bar(A)(xi_0, xi) = integral_0^1 D A(xi_0 + t (xi - xi_0)) dif t $
作用的结果，即 $A(xi) - A(xi_0) = bar(A)(xi_0, xi)(xi - xi_0)$；沿割线的椭圆性给出 Meyers 型高阶可积性。

#theorem[梯度过剩的尺度不变衰减][
设 $h$ 是方程 $- op("div")(A(nabla h)) = 0$ 的 $C^2$ 解，结构常数 $(theta_0, theta_1, C_2)$ 一致有界。则 $nabla h$ 的 Campanato $L^2$ 过剩按尺度不变的方式衰减。
]

#proof[若冻结点满足 $c_0 M <= norm(xi_0) <= M$ 且球上的 $L^2$ 过剩不超过 $eta_B M^2$，则冻结系数方程结合割线线性化与高阶可积性给出一步衰减；其余情形由 Moser 梯度界控制。两种情形交替迭代即得所需衰减。]

按 Campanato 判据，这样的过剩衰减给出梯度的局部 Hölder 连续性。
