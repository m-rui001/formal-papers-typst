== 丢番图逼近：连分数、无理数度量与定量子空间定理

记 $norm(x) = op("min")_(n in bb(Z)) abs(x - n)$ 为实数到最近整数的距离。

#definition[无理数型与无理数度量函数][
对 $alpha in bb(R)$ 令
$ T(alpha) = lr(\{ delta in bb(R) | op("liminf")_(q -> infinity) q^delta norm(q alpha) = 0 \}) $。
若 $alpha$ 无理、$T(alpha)$ 有上界且 $op("sup") T(alpha) = t$，则称 $alpha$ 为型 $t$ 的无理数。又定义
$ psi_alpha (x) = op("min")_(1 <= q <= floor(x)) norm(q alpha) quad (x >= 1) $，
并在 $x < 1$ 时令其为零。
]

集合 $T(alpha)$ 非空且向下封闭，型若存在则唯一且不小于 $1$，并且型 $t$ 等价于无理数指数 $mu(alpha) = t + 1$。由 Roth 定理，每个代数无理数都是型 $1$，Lebesgue 几乎处处的实数也是型 $1$。度量函数满足 Dirichlet 界 $psi_alpha (x) <= 1/x$；若 $alpha$ 无理且 $q_n <= x < q_(n+1)$，则 $psi_alpha (x) = norm(q_n alpha)$，相邻平台之比为 $psi_alpha (q_(n-1)) / psi_alpha (q_n) = a_(n+1)$。Kan–Moshchevitin 不等式给出 $q_(n+1)(alpha) <= q_s(beta)$ 时 $psi_beta (q_(s-1)(beta)) < psi_alpha (q_(n-1)(alpha))$。连分数尾等价是等价关系；与黄金分割比、$sqrt(2)$ 尾等价的数分别落在 $bb(Q)(sqrt(5))$、$bb(Q)(sqrt(2))$ 中，二者彼此不尾等价。

无限正则连分数的 continuant 分子与分母 $p_n, q_n$ 满足二阶递推以及 Euler–Cassini 恒等式 $p_n q_(n+1) - p_(n+1) q_n = (-1)^(n+1)$，$q_n$ 严格递增并以 Fibonacci 数为下界。

#theorem[连分数实现、坏逼近数与 Hurwitz 界][
设 $a_0 in bb(Z)$，$a_k >= 1$。无限正则连分数 $[a_0; a_1, a_2, dots]$ 收敛到无理数 $xi$，其部分商为 $a_(k+1)$，第 $n$ 个收敛分数的分母为 $q_n$，且
$ mu(xi) = 2 + op("limsup")_(k -> infinity) frac(op("log") a_k, op("log") q_k) $。
特别地，$xi$ 坏逼近当且仅当其部分商有界，当且仅当 Markov–Lagrange 常数 $c(xi) = op("liminf")_(m -> infinity) (m+1) norm((m+1) xi)$ 为正；对一切实数 $xi$ 有 $c(xi) <= 1/sqrt(5)$，黄金分割比取等号。
]
#proof[Gauss 移位递推 $xi = a_0 + xi'^(-1)$ 依次读出整数部分与部分商，$q_n -> infinity$ 给出收敛，Euler–Cassini 恒等式给出无理性。收敛分数误差的双侧界 $frac(1, (a_(n+1) + 2) q_n^2) < abs(xi - p_n / q_n) <= frac(1, a_(n+1) q_n^2)$ 把三种刻画互相翻译，并给出指数公式。]

对任意常数 $C > sqrt(5)$，只有有限多个有理数 $r/s$ 满足 $abs(phi - r/s) < 1/(C s^2)$。

在有效计算方面，Dujella–Pethő 约化断言：若 $abs(u gamma - v + theta) < A B^(-w)$，$u <= M$，且 $epsilon := norm(q theta) - M norm(q gamma) > 0$，则
$ w < frac(op("log")(A q / epsilon), op("log") B) $；
取 $q$ 为 $gamma$ 的收敛分母即得实用版本，其逆否形式给出无解判据。Legendre 型下界把有限段连分数前缀转化为分母有界的有理逼近的显式下界，前缀可由有理区间上的递归检验器认证并在线性时间内算出 continuant 分母。

#theorem[Baker–Wüstholz 对数线性型下界][
设 $K$ 为次数 $d = [K : bb(Q)]$ 的数域，$sigma : K arrow.r bb(C)$ 为复嵌入，$alpha_1, dots, alpha_n in K^times$，$b_1, dots, b_n in bb(Z)$，并设 $Lambda = sum_(i=1)^n b_i op("log") sigma(alpha_i) != 0$，其中对数取主值。记 $h'(alpha) = op("max")(h(alpha), norm(op("log") sigma(alpha)) / d, 1/d)$ 与 $B = op("max")(e, op("max")_i abs(b_i))$，则
$ norm(Lambda) >= B^(- C(n, d) product_(i=1)^n h'(alpha_i)) $，
其中 $C(n, d) = 18 (n+1)! n^(n+1) (32 d)^(n+2) op("log")(2 n d)$。
]
#proof[应用降次数的对数线性型下界，再把常数整理成只依赖 $n$ 与 $d$ 的形式。]

该下界另有乘法形式与实嵌入形式，常数在扩张数域时单调不减。作为推论，数域单位方程 $alpha x + beta y = 1$ 只有有限多解，且解的指数有显式界。假设不可削弱：$b != 0$ 与 $alpha_i != 1$ 不足以保证 $Lambda != 0$。

#theorem[Cassels 非齐次转移原理][
设 $iota, kappa$ 为非空有限指标集，$A = (a_(i j))$ 为实矩阵，$0 < C < 1$，$X > 1$。若每个满足 $abs(x_j) < X$ 的非零整向量 $x in bb(Z)^kappa$ 都有某个 $i in iota$ 使 $C <= norm(sum_j a_(i j) x_j)$，则 Cassels 整数参数 $h = floor((X^abs(kappa) C^abs(iota))^(-1))$ 满足 $h >= 1$，并且对每个目标向量 $alpha in bb(R)^iota$ 都存在整数向量，使各线性型与 $alpha$ 相应坐标的距离同时由 $X, C$ 与 $A$ 控制。
]
#proof[核心是紧环面上的 Macbeath 和集定理 $op("min")(1, op("vol") K + op("vol") L) <= op("vol")(K + L)$ 及其迭代形式 $op("min")(1, h op("vol") K) <= op("vol")(h K)$；自然投影在单射可测集上保体积，最近整数距离与单位圆周上的商范数等距且次可加。齐次假设经 Dirichlet 型论证给出 $X^abs(kappa) C^abs(iota) <= 1$。]

零矩阵的例子说明齐次下界假设不可省略。

#theorem[管状邻域的截口与面积][
设 $f$ 在紧区间 $I = [a, b]$ 上连续，$eta >= 0$。图像的上确界范数 $eta$-管状邻域是图像与闭方块 $[-eta, eta]^2$ 的 Minkowski 和；横坐标 $s$ 处的竖直截口是闭区间，其长度等于 $f$ 在窗口 $I inter [s - eta, s + eta]$ 上的振幅加 $2 eta$，而面积等于截口长度在 $[a - eta, b + eta]$ 上的积分。
]
#proof[紧性保证距离剖面取到下确界，截口由连续函数在连通窗口上的像的最小值与最大值给出，面积公式即 Tonelli 定理。]

由此得到小尺度面积估计：指数 $beta in (0, 1)$ 的强一致振荡函数满足面积 $op("Theta")(eta^beta)$，$K$-Lipschitz 函数满足 $op("Theta")(eta)$。相应的振荡原理猜想断言：对紧区间上连续的单分形函数，若存在一致振荡指数，则存在 $alpha > 0$，使凡 $delta(Q) >= Q^(-alpha)$ 时，$delta(Q)/Q$-管状邻域内分母不超过 $Q$ 的有理点计数有一致上界。

几何数论的输入包括椭球格点的 Babai 上界与凸体锥切片体积不等式。

#theorem[Evertse–Schlickewei–Schmidt 定量定理][
设 $F$ 为特征零的域，$Gamma subset F^times$ 为秩至多 $r$ 的乘法子群，$n >= 2$，$a_1, dots, a_n in F^times$。则方程 $sum_(i=1)^n a_i x_i = 1$ 的非退化解（没有真子集上的部分和为零）$x in Gamma^n$ 的个数不超过 $op("exp")((6n)^(3n)(r+1))$。
]
#proof[先经 Zariski 特殊化归到数域，并按高度分为小、中、大三种情形。扭高度系统的核心工具是数域的 Minkowski 第二定理：$n = 2$ 时把它用于 $2 times 2$ 矩阵的对称幂并令次数趋于无穷，可消去依赖数域的常数而得到 Roy–Thunder 乘积上界，一般 $n$ 再由二维提升归纳。Evertse 的绝对三角化引理用单点向量平衡把扭高度集中到一个无限位上，外幂与 Plücker 对偶间隙约化再把它化为余维一的 Hasse 导数非零性。整系数多重齐次辅助多项式（乘积单纯形上的 Hoeffding 不等式与 Siegel 引理给出系数界）结合线性型 Roth 引理排除了长的稀疏高度立方体。大高度格由至多 $(1 + 32 n^2)^r$ 个各点处行列式为 $plus.minus 1$ 的线性型胞腔覆盖，代数几何方面的输入是整二项式基下的分次 Hilbert–Serre 多项式与有效分次 Bézout 分解。]
