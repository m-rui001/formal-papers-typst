== 波动方程的有限传播、边界散射与 Weyl 室上的热核

设 $I, Omega subset bb(R)$，$a in bb(R)$。称 $u(t,x)$ 是 $partial_t^2 u = a^2 partial_x^2 u$ 在时空矩形 $I times Omega$ 上的经典解，若它在该集合上二阶连续可微并逐点满足方程，其中偏导数均取集合内导数。经典解对加法、数乘、取负、时间平移、空间反射及定义域的限制封闭；在重叠矩形上相等的两个解还可沿一串重叠矩形拼接。d'Alembert 行波 $F(a t - x) + G(a t + x)$（$F, G$ 二阶连续可微）总是经典解，而偶延拓 $w(t,x) + w(t, 2 x_0 - x)$ 与奇延拓分别给出关于直线 $x = x_0$ 的 Neumann 与 Dirichlet 反射，并保持解的性质。

在闭矩形上定义截断特征锥能量
$ E(t) = (1/2) integral_(r(t))^(s(t)) lr(( (partial_t u)^2 + a^2 (partial_x u)^2 )) dif x $，
其中 $r, s$ 是始终留在矩形内的移动端点。

#theorem[特征锥唯一性][设 $u$ 是 $[t_0,t_1] times [X_A, X_B]$ 上的经典解，$0 <= a$，且 $u$ 与 $partial_t u$ 在 $t = t_0$ 处为零。若 $u$ 或 $partial_x u$ 沿左边界 $x = X_A$ 为零，则在自该边界出发的特征锥内 $u$ 恒为零；内部依赖锥、右边界以及半无限条带上的初边值问题等情形类似。]

#proof[对 $E(t)$ 求导并利用 Schwarz 混合偏导对称性，可知端点以速度 $a$ 移动时能量不增；于是 $E(t_0) = 0$ 蕴涵锥内处处为零。]

一维的传播几何由后向光锥 $K_c(t_0,x_0) = lr(\{ (t,x) | 0 <= t, c t + abs(x - x_0) < c t_0 \})$ 描述。包含初始切片 $\{0\} times bb(R)$、且每一点都落在某个含于其中的后向光锥里的集合称为锥并域。每个锥并域或为整个半平面 $[0,infinity) times bb(R)$，或由某个处处正且 $1/c$-Lipschitz 的寿命函数给出为 $lr(\{ (t,x) | 0 <= t < T(x) \})$，此时 $T$ 唯一；反之这类函数都给出锥并域。

三维波动方程的基本解是半径 $r$ 的球面上的归一化均匀测度 $G_r$。它与连续函数的卷积可写成 $S_r phi(x) = r integral_(S^2) phi(x - r u) dif sigma(u)$，并且只依赖于过去光锥内的值。其空间 Fourier 变换为 $xi mapsto frac(sin(t norm(xi)), norm(xi))$，在 $xi = 0$ 处按连续性取值 $t$，绝对值不超过 $min(t, norm(xi)^(-1))$。

设 $E$ 为有限维实内积空间，$K : E -> bb(R)$，考虑 $partial_t^2 u - op("div")(K nabla u) = F$。点态能量密度为 $(1/2) lr(( v^2 + K norm(nabla u)^2 ))$；初值紧支时齐次方程的总能量守恒，非齐次情形满足相应的能量平衡。

#theorem[有限传播速度][设 $0 < c$ 且 $0 <= K(x) <= c^2$。若初值在半径 $L$ 的球外为零，则对一切 $0 <= t$ 与 $c t + L < norm(x)$ 有 $u(t,x) = 0$；对时间原函数亦然。]

#proof[点态锥通量估计 $abs(lr(( K v chevron.l nabla u, nu chevron.r ))) <= c e$（$e$ 为能量密度，$norm(nu) = 1$）给出能量的锥内耗散，在后向光锥上作散度定理即得。]

设 $H$ 为实或复 Hilbert 空间。有界算子 $Z$ 称为增生的，若对一切 $x$ 有 $0 <= op("Re") chevron.l x, Z x chevron.r$；若存在 $gamma > 0$ 使 $gamma norm(x)^2 <= op("Re") chevron.l x, Z x chevron.r$，则称一致增生。Cayley 变换 $S = (Z - 1)(1 + Z)^(-1)$ 给出阻抗到散射的对应。

#theorem[Cayley 无源性判别][若 $1 + Z$ 可逆，则 $norm(S) <= 1$ 当且仅当 $Z$ 增生；$Z$ 一致增生时 $norm(S) < 1$；复情形中 $S$ 酉当且仅当 $Z$ 斜自伴。]

增生算子使 $1 + Z$ 可逆且其逆为压缩算子，功率平衡恒等式 $norm(x)^2 - norm(S x)^2 = 4 op("Re") chevron.l u, Z u chevron.r$（$u = (1 + Z)^(-1) x$）则给出上述各判别。记跃迁算子 $T = - i (S - 1)$，则通量守恒、算子关系 $i(T^* - T) = T^* T$ 与酉性彼此等价。

设 $Omega subset E$ 开，$1 < p < infinity$，$sigma$ 可测非负有界，$m$ 为 $E$ 上的测度。加权 $p$-能量为 $E_(sigma,p)(u) = integral_Omega sigma norm(nabla u)^p dif m$；容许类由条件 $u - g in W_0^(1,p)(Omega, m)$ 与梯度在理想导体 $D_infinity$ 上几乎处处为零组成。该类在范数下闭，能量在其上强制，故由弱下半连续性取到极小元；极小元由 Euler–Lagrange 关系刻画。若 $sigma$ 在 $D_0 union D_infinity$ 外几乎处处有正下界，则极小元唯一，且两个极小元之差属于 $W_0^(1,p)$、梯度在 $D_0$ 外几乎处处相同。逐点与积分形式的单调性不等式是唯一性的来源。

最后设 $R subset E$ 为约化有限根系统，$W$ 为其反射群，$H_alpha = (bb(R) alpha)^perp$。超平面并的补集分解为开凸的 Weyl 室；由 $x_0$ 确定的正根集给出基本室 $C_+ = lr(\{ x | forall alpha in R_+, chevron.l x, alpha chevron.r > 0 \})$，其闭包由非严格不等式刻画，面 $cal(F)_alpha$ 为闭包与 $H_alpha$ 之交。单根是 $R_+$ 中的不可分解者，反演集的大小等于字长，且对 $x, y in C_+$ 与 $g != 1$ 有 $norm(x - y) < norm(g x - y)$。给定符号特征 $eta : W -> bb(Z)^times$，$eta$-热核定义为 $K_eta(t,x,y) = sum_(g in W) eta(g) H_t(g x - y)$，其中 $H_t$ 为自由热核；它在反射超平面上满足相应于 $eta$ 的 Dirichlet 或 Neumann 条件，并在空间变量间对称。

#theorem[Weyl 室上的 Neumann 热核][对有限根系统与平凡特征，$K_eta$ 在闭室上与 $H_t$ 一致可比，并满足速率 $1/4$ 的精确 Gaussian 界：
$ K_eta(t,x,y) tilde.eq abs(lr(( B(x, sqrt(t)) inter C_+ )))^(-1) exp(- norm(x - y)^2 / (4 t)) $
对 $x, y in overline(C_+)$ 与 $t > 0$ 一致成立。]

#proof[反射原理给出有限和，室与球的交集体积一致可比于 $r^d$，再结合自由热核的精确 Gaussian 界。]

标准正交根系 $R_(d,k)$ 给出部分正象限，其 $eta$-热核分解为一维 Gaussian 乘积；平面二面体根系 $I_2(m)$ 给出角为 $pi/m$ 的楔形。函数 $op("Im")(x_1 + i x_2)^m$（$m$ 偶）或 $op("Re")(x_1 + i x_2)^m$（$m$ 奇）是该室上正、边界上为零的调和函数，并分解为 $m$ 个线性因子之积。Dirichlet 热核与由这些线性因子构造的有理饱和型之积一致可比的猜想尚未解决，它与用顶点及边界距离表述的版本无条件等价。
