== 解析曲线上的反射、增长原理与零点分布

#definition[正则解析曲线][设 $Gamma subset.eq bb(C)$。若对每个 $z_0 in Gamma$ 存在 $r > 0$、开集 $V$ 以及从开圆盘 $lr(\{ w in bb(C) | abs(w) < r \})$ 到 $V$ 的双全纯映射 $phi$，使得 $phi(0) = z_0$、$phi'(0) != 0$，并且 $V inter Gamma$ 恰是 $phi$ 把实轴上某个开区间映成的像，则称 $Gamma$ 为正则解析曲线。]

开实区间或单位圆的开弧在导数处处非零的单射全纯映射下的像仍是正则解析曲线。设开集 $Omega subset.eq bb(C)$ 被正则解析曲线 $Gamma$ 分成两个不交的开部分 $Omega_+$ 与 $Omega_-$，并配有在 $Omega$ 上全纯、在 $Gamma$ 上满足 $S(z) = bar(z)$ 的函数 $S$（称为 Schwarz 函数），则称这一资料为反射域。对 $Omega_+$ 上的函数 $f$，定义其反射延拓

$ tilde(f)(z) = cases(f(z) & "若" z in Omega_+ union Gamma, overline(f(overline(S(z)))) & "若" z in Omega_-). $

#theorem[解析曲线上的 Schwarz 反射原理][设 $(Omega, Omega_+, Omega_-, Gamma, S)$ 为反射域。若 $f$ 在 $Omega_+$ 上全纯、在 $Omega_+ union Gamma$ 上连续且在 $Gamma$ 上取实值，则 $tilde(f)$ 在 $Omega$ 上全纯。]

#proof[映射 $z mapsto overline(S(z))$ 是 $Omega_+$ 与 $Omega_-$ 之间的反全纯对合，故延拓在 $Omega_-$ 上全纯；实值性与连续性保证两侧在 $Gamma$ 上有相同的边界值，局部化到曲线坐标后即归结为实轴上的经典反射原理。]

若 $Omega$ 连通且 $Omega_+$ 非空，则由恒等定理延拓唯一。基准例子是实轴（$S$ 为恒等映射）与单位圆（$S(z) = z^(-1)$，反射域可取对称圆环 $r < norm(z) < r^(-1)$）。

对导数处处非零的全纯函数 $f$，记 $"Sch"_f = frac(f''', f') - frac(3, 2) lr((frac(f'', f')))^2$。在非空开连通集 $U$ 上，$"Sch"_f$ 恒为零当且仅当 $f$ 与某个非退化 Möbius 变换 $z mapsto frac(a z + b, c z + d)$ 一致，其中 $a d - b c != 0$ 且分母在 $U$ 上无零点。充分性由直接计算得到；必要性令 $g = f''/f'$，条件化为 $g' = g^2/2$，积分后即得分式线性函数。例如 $op("exp")$ 的 Schwarz 导数恒为 $-1/2$，故它不与任何 Möbius 变换一致。

对 $a < b$，记开扇形 $Sigma_(a,b) = lr(\{ r e^(i theta) | r > 0, a < theta < b \})$，闭扇形则把 $r > 0$ 与 $a < theta < b$ 分别换成 $r >= 0$ 与 $a <= theta <= b$。

#theorem[扇形上的 Phragmén–Lindelöf 原理][设 $b - a < 2 pi$，$f$ 在 $Sigma_(a,b)$ 上全纯、在闭扇形上连续，并在两条边界射线上满足 $norm(f(z)) <= M$。若存在 $B > 0$ 与 $c < pi/(b - a)$ 使 $norm(f(z)) <= op("exp")(B norm(z)^c)$，则在整个闭扇形上 $norm(f(z)) <= M$。]

#proof[用指数映射把扇形拉回竖直带，对带上的函数乘以适当的衰减因子后应用带状域的 Phragmén–Lindelöf 定理；有限阶与多项式增长的各种变体由同一方法得到。]

临界指数不可放宽：$op("exp")$ 的阶为 $1$，在扇形 $(-pi/2, pi/2)$ 的两条边界射线上有界，却在该扇形内无界。有限阶整函数若在一个扇形之外有界、在该扇形内只有多项式增长，则在适当限制下必为常数。

#theorem[Hadamard 三圆定理][设 $0 < r_1 < r < r_2$，$f$ 在闭圆环 $r_1 <= norm(z - c) <= r_2$ 上连续、在开圆环上全纯。记 $M(s) = op("sup")_(norm(z - c) = s) norm(f(z))$。若 $M(r_1) <= A_1$ 且 $M(r_2) <= A_2$，则

$ M(r) <= A_1^(1 - theta) A_2^theta, quad theta = frac(op("log")(r/r_1), op("log")(r_2/r_1)). $]

证明是沿覆盖 $w mapsto c + e^w$ 把同心圆周拉回为竖直线，再应用三线不等式。于是 $t mapsto op("log") M(e^t)$ 是凸函数；Laurent 单项式 $a (z - c)^k$ 在整个区间上取等号，而 $z + z^(-1)$ 在圆环 $1 <= norm(z) <= 2$ 上给出严格不等式。

设 $f in bb(C)[X]$，记 $Z(f)$ 为其根集、$Z(f')$ 为其临界点集，并令

$ rho(f) = op("sup")_(z in Z(f)) op("inf")_(w in Z(f')) norm(w - z). $

Sendov 猜想断言：次数至少为 $2$、根全在闭单位圆盘内的首一复多项式满足 $rho(f) <= 1$。由 Gauss–Lucas 定理，$f'$ 的根落在 $f$ 的根的凸包内，因而无条件的界为 $rho(f) <= 2$；二次情形可直接算得 $rho(f) <= 1$。猜想中的界是精确的：$X^n - 1$ 的 Sendov 半径恰为 $1$，而 $X^n$ 的半径为 $0$。

对次数不超过 $n$ 的复多项式，Schur–Szegő 乘积定义为 $(f *_n g)(X) = sum_(k = 0)^n frac(f_k g_k, binom(n, k)) X^k$。若 $f$ 在 $norm(z) <= r_1$ 上无零点、$g$ 在 $norm(z) <= r_2$ 上无零点，则 $f *_n g$ 在 $norm(w) <= r_1 r_2$ 上无零点，且该半径不能放大。实系数首一二次多项式 $X^2 + a_1 X + a_0$ 的根全在开单位圆盘内，当且仅当 $0 < 1 + a_1 + a_0$、$0 < 1 - a_1 + a_0$ 且 $abs(a_0) < 1$。证明经 Cayley–Möbius 变换 $z mapsto (z + 1)/(z - 1)$ 把左半平面映到开单位圆盘；三次多项式以及 $2 times 2$、$3 times 3$ 实矩阵有相应的 Jury–Schur–Cohn 判别式，此时 Schur 稳定矩阵满足 $norm(A^k) <= C eta^k$ 且 $sum_k A^k = (1 - A)^(-1)$。

在几何方面，逐次挖去中间三分正方形得到的平面 Sierpiński 地毯是紧致且道路连通的连续统，并且在每一点附近都含有边界完全落在地毯内的小矩形。三角比度量 $s_D(x, y) = d(x, y) / op("inf")_(z in partial D) (d(x, z) + d(z, y))$ 在上半平面上等于 $op("tanh")(d_H(x, y)/2)$，并对平移、相似变换与区域单调性封闭。若多项式族在紧区间上系数连续、次数固定且每条纤维可分，则可在整个区间上连续选取全部根；对矩阵族即得连续特征值分支，在谱逐点不交时这些分支单射且两两不交。圆周上的族 $X^2 - z$ 没有连续根分支。

在分析方面，双边 $Z$ 变换 $X(z) = sum_(n in bb(Z)) x_n z^(-n)$ 在其收敛圆环内是以 $x_(-k)$ 为系数的 Laurent 级数，并可由 Cauchy 围道积分反演；单边变换是因果延拓的双边变换，满足左移公式与卷积定理。绝对可和系数幂级数构成的解析 Wiener 代数对线性因子与有限 Blaschke 乘积可除。Wirtinger 导数满足 Leibniz 法则、链式法则与积分型中值定理；单复变量时，$bar(partial)$-闭的函数在单连通域上有 $C^2$ 原函数，在 $bb(C) without {0}$ 上则有拓扑障碍。紧超椭圆曲面 $w^m = product_i (zeta - a_i)$ 上 Cauchy 型形式 $w^k upright("d") zeta/(zeta - c)$ 的留数可精确计算。单位圆盘自映射的迭代遵循 Denjoy–Wolff 二分法，Wolff 引理给出无内不动点时切圆盘的不变性，内不动点情形的收敛对左复合迭代函数系稳定。正则化 Cauchy 核 $(omega - i epsilon)^(-1)$ 的边界极限给出 Sokhotski–Plemelj 公式，矩形留数定理则把实轴上的反常积分沿水平带移动。
