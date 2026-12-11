== 第一 Painlevé 方程与抛物型 Cauchy 问题的正则性

设 $y$ 是开集 $s subset bb(R)$ 上的 $C^2$ 函数。若对每个 $x in s$ 都有 $y''(x) = 6 y(x)^2 - x$，则称 $y$ 是第一 Painlevé 方程在 $s$ 上的解。由 Cauchy 优级数法与局部 Grönwall 能量估计，每个这样的解在 $s$ 的每一点附近都实解析，因而自动是光滑的。自治模型 $y'' = 6 y^2$ 以双极点 $(x - c)^(-2)$ 为解，而后者在任何非空开集上都不是非自治方程的解。

#definition[形式渐近级数][
设 $alpha_0 = -1/2$，$alpha_1 = 1/50$，$alpha_2 = 49/2500$，并对 $n >= 1$ 由
$ alpha_(n+1) = frac(25 n^2 - 1, 25) alpha_n + sum_(j=1)^n alpha_j alpha_(n+1-j) $
递推定义有理数序列 $(alpha_n)$。对满足 $sigma^2 = 1$ 的符号 $sigma$，令
$ T_k^sigma (x) = -(2 / sqrt(6)) sigma^(k+1) alpha_k (25 / (8 sqrt(6)))^k x^(-(5k-1)/2) $，
则 $sum_(k >= 0) T_k^sigma (x)$ 是符号为 $sigma$ 的形式渐近级数，其首项为 $sigma sqrt(x / 6)$。
]

系数满足 $alpha_n > 0$（$n >= 1$），而对任意 $r > 0$ 加权序列 $k |-> alpha_k r^k$ 都不可求和，故该级数处处以 Gevrey-1 阶发散。另一方面，归一化极限 $lim_(n -> infinity) alpha_n / ((n-1)!)^2$ 收敛，其值 $c_"PI" = sqrt(15) / (20 pi^2)$ 落在 $0.01962076$ 与 $0.01962077$ 之间。

#theorem[左半直线上的爆破][
对任意 $x_0 in bb(R)$，第一 Painlevé 方程在左半直线 $(-infinity, x_0)$ 上没有 $C^2$ 实解。特别地，该方程在 $bb(R)$ 上没有整体实解。
]
#proof[
以双极点模型作比较可知，任何向左侧延拓的局部实解都会在有限时刻出现可动奇点；左半直线上的解可以延拓到整条直线，故与之矛盾。
]

取 Boutroux–Liouville 坐标 $s = frac(4, 5) 24^(1/4) x^(5/4)$，并令 $y = Y_M^sigma + x^(-1/8) w(s)$，其中 $Y_M^sigma = sum_(k=0)^M T_k^sigma$。形式截断的残差满足 $R_M^sigma (x) = O(x^(-(5M+3)/2))$，于是 $w$ 满足 $w'' = sigma w + G_M^sigma (s, w)$，右端关于 $w$ 是二次多项式，其系数与非齐次项均有显式的负幂估计。

#theorem[截断解的存在性与唯一性][
存在 $x_0 > 0$ 以及第一 Painlevé 方程在右半直线 $(x_0, infinity)$ 上的实解析解 $y_+$ 与 $y_-$，它们分别具有正支与负支的全部阶渐近展开，并满足 $y_+(x) / sqrt(x / 6) -> 1$ 与 $y_-(x) / sqrt(x / 6) -> -1$。在相应的渐近条件下这样的解唯一，但二者都不能作为 $C^2$ 解延拓到任何左半直线。
]
#proof[
正支由双曲 Green 算子的压缩映射得到，负支由振荡 Volterra 算子的压缩映射得到，后者的唯一性来自 Liouville 型能量估计；最大值原理随后把首项渐近提升为全部阶展开。
]

现在转向热方程 $partial_t u - Delta u = 0$。设 $Omega subset bb(R)^n$ 与 $I subset bb(R)$ 为开集，$u$ 在 $Omega times I$ 上连续。若对每个在 $(x_0, t_0)$ 处从上方接触 $u$ 的光滑检验函数 $phi$ 都有 $partial_t phi - Delta phi <= 0$，则称 $u$ 为黏性下解；反向的不等式与从下方接触给出黏性上解，二者同时成立时称为黏性解。

#theorem[黏性解与分布解][
连续的黏性下解必是分布意义下的下解：对每个非负的光滑紧支检验函数 $phi$，
$ integral_(bb(R)^n times bb(R)) u (-partial_t phi - Delta phi) dif x dif t <= 0 $。
]
#proof[
借助热核在 $tau = 0$ 处的光滑延拓与截断的 Duhamel 表示，在紧柱体上用光滑检验函数逼近，再由 Fatou 引理与对称二阶差商的分部积分取极限。
]

设 $u$ 定义在 $[0, T] times bb(R)^n$ 上。若存在 $M, A >= 0$ 使 $abs(u(t, x)) <= M "exp"(A norm(x)^2)$，则称 $u$ 属于 Tychonoff 二次指数增长类。更精细地，若 $abs(u(t, x)) <= B "exp"(norm(x) h(norm(x)))$，其中 $h$ 非负单调且 $integral_1^infinity dif r / max(h(r), 1) = infinity$，则称 $u$ 属于速率 $h$ 的 Täcklind 增长类。

#theorem[Tychonoff–Täcklind 唯一性][
设 $P = partial_t - sum_(i, j) a^(i j) partial_i partial_j - sum_i b^i partial_i - c$ 的主部一致抛物、漂移项线性增长、零阶项有上界。则在 Tychonoff 增长类中经典解满足最大值原理与比较原理，Cauchy 问题唯一；对热方程，Täcklind 增长类已足以保证唯一性。
]
#proof[
以高斯型障碍 $"exp"(K t + mu norm(x)^2 / (1 - kappa t))$ 作比较：它在一个短时间片上是严格上解，并在空间无穷远处控制 $u$，于是先得短片上的最大值原理，再逐段平移时间得到整片结论；Täcklind 情形改用按几何级数选取的半径做同样的吸收迭代。
]

高斯型上解 $(1 - 4 alpha t)^(-n/2) "exp"(alpha norm(x)^2 / (1 - 4 alpha t))$ 属于该增长类并在 $t = (4 alpha)^(-1)$ 处爆破，说明上述增长条件是尖锐的。

#theorem[内部光滑化与 Cauchy 同构][
设 $0 < alpha < 1$，系数属于抛物 $alpha$-Hölder 类且一致抛物。则存在只依赖于维数、$alpha$ 与椭圆常数的 $C > 0$，使得解在正时间之后的抛物 $C^(2+alpha, 1+alpha/2)$ 范数被先前的界控制，且 $C$ 与时间片长度无关。由此得到正向与反向的 Cauchy 同构，以及系数与数据扰动下的稳定性。
]
#proof[
对时间作三次 Hermite 截断，在抛物柱上用障碍函数控制算子作用，再用插值与 Young 不等式吸收非强制项；与全空间的最大值原理结合即可消去零阶范数。
]

在散度型情形，初值取自 $cal(L)_1 (bb(R)^d) inter H^1 (bb(R)^d)$，其中 $cal(L)_gamma$ 是带日本括号权 $chevron.l v chevron.r^gamma$ 的 $L^1$ 与 $L^2$ 的交。Gelfand 三元组方法给出弱解的 $L^2$ 能量耗散与收缩；结合截断函数、全空间分部积分与加权 Grönwall 不等式可得矩的演化估计。经空间磨光的扩散矩阵保持对称性与一致椭圆性，由此可构造指数衰减的经典解，并得到非负性保持以及与权的选取无关的唯一性。
