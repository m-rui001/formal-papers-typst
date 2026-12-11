== 施图姆–刘维尔方程与强极大算子

设 $q$ 是 $(0, L)$ 上的实值平方可积函数，$rho in bb(C)$ 是谱参数，方程为 $-y'' + q(x) y = rho^2 y$。

#definition[基本解][称 $y$ 是 $[0, L]$ 上的解，若存在 $[0, L]$ 上连续的 $y'$，使 $y(x) = y(0) + integral_0^x y'(t) dif t$ 与 $y'(x) = y'(0) + integral_0^x (q(t) - rho^2) y(t) dif t$ 成立。初值 $(1, 0)$ 与 $(0, 1)$ 确定左端点的两个基本解 $phi$ 与 $S$；右端点基本解 $T$ 由 $T(rho, L) = 0$、$T'(rho, L) = 1$ 归一化。]

#theorem[基本解与谱刻画][任意初值的初值问题有唯一解，任意两个解的 Wronskian 为常数，特别地 $phi S' - phi' S = 1$。基本解关于 $rho$ 整函数依赖且偶对称，$rho^2$ 为实数时取实值；非平凡解在 $[0, L]$ 上只有有限个零点。又 $rho^2$ 是两端 Dirichlet 问题的特征值当且仅当 $S(rho, L) = 0$，是左端 Neumann、右端 Dirichlet 问题的特征值当且仅当 $phi(rho, L) = 0$；两类谱不相交，且谱点处端点导数不为零。]

解由 Duhamel 型 Volterra 积分方程的逐次逼近得到，Wronskian 的常数性给出唯一性，参数依赖的解析性、偶对称与实值性则由积分方程逐项验证。

在有界开区间 $(a, b)$ 上取实值 $q in L^2(a, b)$ 与分离边界条件 $u(a) cos alpha + u'(a) sin alpha = 0$、$u(b) cos beta + u'(b) sin beta = 0$，记 $V_(alpha, beta)$ 为 $W^(1,2)(a, b)$ 中满足相应端点条件的子空间。一维 Agmon 不等式说明 $V_(alpha, beta)$ 到 $L^2(a, b)$ 的嵌入连续且紧，弱解与经典解的对应则由椭圆正则性给出。对非平凡解，积分 Prüfer 相位 $theta(t) = theta_0 + integral_a^t (cos^2 theta(s) + (lambda - q(s)) sin^2 theta(s)) dif s$ 给出极坐标表示，并在每个零点处以单位速度向上穿过；相位比较表明 $lambda_1 - q_1 <= lambda_2 - q_2$ 蕴含 $theta_1 <= theta_2$，严格不等式在某个子区间上成立时右端点也严格成立。

#theorem[谱理论][双线性形式 $B_q(u, v) = integral_a^b (u' v' + q u v) dif x$ 在 $V_(alpha, beta)$ 上对称连续，且存在只依赖于区间、边界参数与 $norm(q)$ 的 $c_0 > 0$，使 $B_q + c_0 lr(chevron.l dot.c, dot.c chevron.r)_(L^2)$ 强制。于是存在特征值 $lambda_0 <= lambda_1 <= dots.c$ 且 $lambda_n -> infinity$，相应特征函数构成 $L^2(a, b)$ 的正交规范基；特征值由 Courant–Fischer 极小极大原理刻画并连续依赖于势。它们严格递增且单重，第 $n$ 个特征函数在 $(a, b)$ 内恰有 $n$ 个零点，并且每个 $lambda_n$ 作为 $L^2(a, b)$ 上的泛函连续可微，在 $q$ 处的导数为 $h mapsto integral_a^b tilde(phi)_n(q)(x)^2 h(x) dif x$。]

#proof[强制性由 Agmon 不等式与边界项的估计得到，紧嵌入给出离散谱，稠密性给出基的完备性。把弱特征函数提升为绝对连续意义下的解后用 Prüfer 相位计数，相位每增加一个 $pi$ 对应一个内部零点，单重性由同一左端边值下解空间的一维性得到；可微性则由极小极大原理与一致 $W^(2,2)$ 估计推出。]

半直线情形取 $p in C^1$、$p > 0$ 与连续的 $q$，方程为 $-(p u')' - q u = z u$。同一谱参数的两个解的加权 Wronskian $p (u' v - u v')$ 为常数，Green 恒等式把 $(z - overline(w)) integral_0^x u overline(v) dif y$ 表示为两端 Wronskian 之差。振荡型尾 Volterra 方程在核有界时由 Neumann 级数给出唯一有界连续解，且 $psi - g -> 0$；取 Liouville–Green 核即得半直线上的渐近解。

基本解的级数表示来自 Povzner–Levitan 变换核。Goursat 核是相应积分方程的唯一连续解，由此得到 $K(x, t) = H((x + t) / 2, (x - t) / 2)$，它在三角域上连续，对角线上等于 $frac(1, 2) integral_0^x q(u) dif u$。球贝塞尔函数则由 Bauer–Gegenbauer 积分与 Legendre 多项式联系起来。

#theorem[球贝塞尔级数][基本解有精确展开 $phi(rho, x) = cos(rho x) + sum_(n=0)^infinity (-1)^n g_n(x) j_(2n)(rho x)$，系数 $g_n$ 由变换核的 Legendre 矩给出；$S$、$T$ 及其空间导数有相应的展开式。部分和关于 $rho$ 整函数，在每个水平带上一致收敛，余项估计在实轴上与 $rho$ 的大小无关，截断后的特征函数零点按重数一一对应。]

证明是在变换积分表示中代入球贝塞尔函数的展开，并用 Legendre–Parseval 恒等式确定系数；余项估计来自带形区域上的核估计，零点对应关系则由高虚部无零点带与 Rouché 定理得到。

$bb(R)^d$ 中的坐标轴平行矩形指各坐标为非退化有界区间的笛卡尔积。连续强极大算子 $M_(cal(R)) f(x) = sup_(R in cal(R), thin x in R) frac(1, abs(R)) integral_R norm(f(y)) dif y$ 对所有含 $x$ 的矩形取上确界；改取中心盒得到中心强极大算子，取 $m$ 个函数各平均之积的上确界得到多线性强极大算子。一维二进格的区间两两嵌套或不相交，每个闭区间被三个平移格之一的二进区间控制，故 $M_(cal(R)) f$ 被 $6^d$ 乘以三个乘积二进强极大算子之和逐点控制，中心版本与之相差因子 $2^d$。

#theorem[端点估计][设 $d >= 1$。强极大算子满足弱 $L(log^+ L)^(d-1)$ 型估计：水平集 $lr(\{ x | M_(cal(R)) f(x) > t \})$ 的测度由 $t^(-1)$ 乘以 $norm(f)$ 的 Zygmund 型积分控制，常数只依赖于 $d$。特别地，$L(log^+ L)^(d-1)(bb(R)^d)$ 中函数的强极大函数几乎处处有限。]

#proof[强极大算子逐点被按坐标迭代的一维非中心极大算子控制；一维情形由区间覆盖的弱 $(1, 1)$ 估计得到，层蛋糕表示把 $L(log^+ L)^m$ 的积分沿坐标提升为 $L(log^+ L)^(m+1)$，迭代 $d$ 次即得。]

强 Muckenhoupt 类由矩形上的 $A_p$ 特征量有限定义。乘积二进强权在几乎处处的坐标切片上继承一维或二维二进特征量，并满足双参数反向 Hölder 不等式与定量的左开性；Fubini 切片提升把切片上的强型、弱型估计搬到全空间，三格转移再把二进估计转回连续算子。定量 Marcinkiewicz 插值则在任意测度空间上把弱 $(r, r)$ 界与 $L^infinity$ 界结合成强 $L^p$ 界，常数带有在实直线上精确的 $(p - r)^(-1)$ 因子。
