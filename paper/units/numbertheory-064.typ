== 格点计数与 Hermite–Rankin 不变量

设 $E$ 为 $D$ 维实赋范空间，$L subset E$ 为满离散格，$mu$ 为 $E$ 上的加性 Haar 测度。记 $R P = lr(\{ R x | x in P \})$，并以 $N_L(R, P)$ 表示 $L inter R P$ 的基数；离散性保证有界集与 $L$ 的交是有限集。计数问题的标准假设是：$P$ 有界且 $mu(partial P) = 0$。

标准格 $bb(Z)^d$ 的情形来自半开立方体：把每个格点 $u$ 换成以 $u / R$ 为顶点、边长 $1 / R$ 的半开立方体，这些立方体两两不交，其并的体积恰为格点数除以 $R^d$。这是把离散计数换成体积计算的常用手段。连续线性等价保持边界的零测性，也保持满离散格的结构，故结论可搬到任意满离散格。

#theorem[][若 $P subset E$ 有界且 $mu(partial P) = 0$，则
$ lim_(R -> infinity) N_L(R, P) / R^D = mu(P) / op("covol")(L, mu) . $]

#proof[用上述半开立方体覆盖 $R P$ 并精确计算其并的体积；落在 $R P$ 之外的立方体都靠近边界，其总体积由 $mu(partial P) = 0$ 控制。]

#definition[本原格点][格 $L$ 的非零向量 $v$ 称为本原的，若它不是 $L$ 中任何向量的非平凡正整数倍；本原向量全体记为 $L_"prim"$。相对于有限 $bb(Z)$-基，这等价于其坐标的最大公因数为 $1$。]

自由模中的每个非零向量唯一地分解为 $v = k w$，其中 $k >= 1$ 而 $w in L_"prim"$，这使本原格点的计数可以按倍数分层。离散格的非零向量长度有正的最小值，因而下面的反演和式只有有限项非零，这一有限性是从有限和过渡到无穷级数的关键。以 $N_L^"prim"(R, P)$ 记 $L_"prim" inter R P$ 的基数。

#theorem[][设 $D >= 2$。若 $P subset E$ 有界且 $mu(partial P) = 0$，则
$ lim_(R -> infinity) N_L^"prim"(R, P) / R^D = mu(P) / (zeta(D) op("covol")(L, mu)) . $]

#proof[由径向分解按倍数 $k$ 分拆计数，再作 Möbius 反演，得 $N_L^"prim"(R, P) = sum_(k >= 1) mu(k) N_L(R / k, P)$；代入格点计数，并用 $D >= 2$ 时绝对收敛的恒等式 $sum_(k >= 1) mu(k) / k^D = 1 / zeta(D)$ 即得。]

对标准格 $bb(Z)^2$ 与左闭右开的单位正方形，密度为 $6 / pi^2$；四维时为 $90 / pi^4$。零测边界的假设不可去：有理切片单位正方形的测度为零，其归一化本原计数仍趋于 $6 / pi^2$。维数假设同样不可去：一维时本原向量只有 $1$ 与 $-1$，零维时去掉零向量的归一化计数为 $0$。

以下设 $E$ 为实内积空间。对离散加法子群 $L$，商空间 $E / L$ 上的度量由 $op("dist")([a], [b]) = op("inf")_(g in L) norm(a - b - g)$ 给出，在完备赋范空间中该下确界可以取到。Gram 行列式等于 Gram–Schmidt 正交化向量长度平方之积，故 $L$ 的余体积等于任一 $bb(Z)$-基的 Gram–Schmidt 向量长度之积。以 $op("vol")(x_1, dots, x_r)$ 记 $r$ 个向量张成的欧氏体积。

#definition[Hermite 与 Rankin 不变量][设 $0 <= r <= D$。令 $x_1, dots, x_r$ 遍历 $L$ 中线性无关的向量组，定义
$ gamma_(D, r)(L) = op("inf")_x ( op("vol")(x_1, dots, x_r) / op("covol")(L)^(r / D) )^2 . $]

$r = 0$ 与 $r = D$ 时该不变量等于 $1$；$r = 1$ 时即 Hermite 不变量 $gamma_D(L) = op("inf")_(x in L without lr(\{ 0 \})) norm(x)^2 / op("covol")(L)^(2 / D)$。这些下确界都在 $L$ 的某个 $bb(Z)$-基的相应前缀上取到，故不变量严格为正；沿线性等距的拉回保持它们不变。

#theorem[][对 $D$ 维满离散格 $L$ 有 $gamma_(D, 1)(L) <= 1 + D / 4$。若以 $gamma_(D, r)$ 记 $D$ 维满离散格上 $gamma_(D, r)(L)$ 的上确界，则 $gamma_(D, 1) = gamma_D$，且 $gamma_D <= 1 + D / 4$、$gamma_(D, r) > 0$。]

#proof[Minkowski 凸体定理断言，对称凸体体积超过 $2^D op("covol")(L)$ 时含有非零格点；取适当半径的球即得线性上界。不变量在非零格点上取到，故为正。]

#theorem[Rankin 对偶][设 $L^*$ 为 $L$ 的对偶格。对 $0 <= r <= D$，
$ gamma_(D, D - r)(L^*) = gamma_(D, r)(L), quad gamma_(D, D - r) = gamma_(D, r) . $]

#proof[对一组 $bb(R)$-基及其内积对偶基，子格体积满足块行列式对偶恒等式；将 $L$ 的 $r$ 个线性无关格点与 $L^*$ 的 $D - r$ 个线性无关格点配对并取下确界即得。]

此外有统一的 Minkowski 上界 $gamma_(D, r)(L) <= D^r$，以及 $gamma_(D, D - 1)(L) <= gamma_D$。还存在这样的 $bb(Z)$-基：其前若干个向量使相应维数的子格体积最小，而末位 Gram–Schmidt 向量的长度由下一维的 Hermite 常数给出下界。
