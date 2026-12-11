== 一阶椭圆估计、Fisher–KPP 行波、跟驰模型与分数阶热方程

设 $A_1(D)$ 与 $A_2(D)$ 是 $bb(R)^n$ 上有限维实赋范空间之间的 $k$ 次齐次线性微分算子，系数局部可积。核心问题是：一个 $L^1$ 估计在多大程度上迫使 $A_2(D)$ 经由 $A_1(D)$ 分解。证明用到一类可分离凸的齐次函数。

#lemma[可分离凸的齐次函数][设 $g : bb(R)^n -> bb(R)$ 全局 Lipschitz、正齐次 1 次，并且对每个变量分别是凸函数。则存在 $xi in bb(R)^n$，使 $g(x) >= chevron.l x, xi chevron.r$ 对一切 $x in bb(R)^n$ 成立；若 $g$ 为偶函数，则 $g >= 0$。]

#proof[对 $n$ 作归纳，并利用沿各坐标方向的凸性把 $g$ 与其逐坐标差商比较；齐次性与全局 Lipschitz 性保证所构造的线性下界在全空间有效。]

与之配套的是周期平均：若 $F$ 为连续 1-周期函数、$alpha != 0$，则
$ lim_(N -> infinity) integral_a^b F(N alpha t + c) dif t = (b - a) integral_0^1 F(u) dif u $。
其证明依赖光滑反周期逼近及其各阶反周期原函数。

#theorem[Kirchheim–Kristensen 因式分解定理][设 $A_1(D), A_2(D)$ 如上。若存在常数 $C$，使对一切紧支光滑函数 $phi$ 有
$ norm(A_2(D) phi)_(L^1(bb(R)^n)) <= C norm(A_1(D) phi)_(L^1(bb(R)^n)) $，
则存在局部可积的线性算子场 $G(x)$，使 $A_2(D) = G(x) A_1(D)$ 几乎处处成立。常系数情形有相应的结论。]

#proof[先处理常系数情形：高阶微分演算把估计化归到纯幂方向，因为 $k$ 次对称张量由秩一张量张成；对高频振荡波用周期平均去掉快速变量，得到可分离凸齐次函数的线性下界。变系数情形在立方体网格上局部化，再用可测选择把逐点的线性下界拼成算子场。]

反应扩散部分考虑 Fisher–KPP 反应项。

#definition[Fisher–KPP 反应项][函数 $f : bb(R) -> bb(R)$ 在 $[0, 1]$ 上属于 $C^1$，满足 $f(0) = f(1) = 0$，在 $(0, 1)$ 上严格为正，且 $s mapsto f(s) / s$ 在 $(0, 1]$ 上单调不增。]

记 $tilde(f)$ 为 $f$ 在 $[0, 1]$ 外的零延拓，$f'(0)$ 为右导数，并令 $c^* = 2 sqrt(f'(0))$。此时 $f'(0) > 0$，$tilde(f)(s) <= f'(0) s$（$s >= 0$），$tilde(f)$ 在 $bb(R)$ 上全局 Lipschitz 且在非负半轴上次可加。经典 logistic 项 $s(1 - s)$ 是 Fisher–KPP 反应项，而 $s^2(1 - s)$ 与双稳态项 $s(1 - s)(s - 1/2)$ 都不是。速 $c$ 的行波是指 $C^2$ 严格递减函数 $phi : bb(R) -> (0, 1)$，满足 $phi(-infinity) = 1$、$phi(infinity) = 0$ 及 $phi'' + c phi' + tilde(f)(phi) = 0$。

#theorem[行波速度阈值][对每个 Fisher–KPP 反应项 $f$ 与每个 $c in bb(R)$，存在速 $c$ 的行波当且仅当 $c >= c^*$；其中 $c^*$ 是极小传播速度，且速为 $c^*$ 的行波在平移意义下唯一。]

#proof[把行波方程写成相平面系统。当 $c < c^*$ 时，由 $tilde(f)(s) <= f'(0) s$ 与 $0$ 处的线性化可得矛盾；当 $c >= c^*$ 时用上下解方法构造严格递减的剖面。极小速的唯一性由两个解的比较得到。]

取 $c > c^*$ 与阈值 $lambda > 0$，并取有限个方向 $e'$，则
$ v(t, x) = 2 sum_(e' in S) phi(chevron.l x, e' chevron.r - c^* (t - T) + R / 2) $
在 $R, T$ 充分大时给出收缩的抛物上解。

交通流部分研究加权跟驰模型。设速度剖面 $v$ 在 $[0, infinity)$ 上属于 $C^1$ 且单调不增，$v(0) = v_max$；$n + 1$ 个粒子的位置满足 $dot(x)_n = v_max$ 与
$ dot(x)_i = v(w_i / (x_(i+1) - x_i)) $，
其中权重 $w_i > 0$，初始间距为正。该系统有全局唯一解，且间距满足离散极值原理：若 $M$ 为初始最大离散密度，则
$ w_i / M <= x_(i+1)(t) - x_i(t) <= (x_n(0) - x_0(0)) + (v_max - v(M)) t $。
离散密度 $rho_i = w_i / (x_(i+1) - x_i)$ 满足
$ dot(rho)_i = - (rho_i^2 / w_i) (v(rho_(i+1)) - v(rho_i)) $，
其总变差不增。相应的分片常数欧拉密度在 $L^1(bb(R))$ 中关于时间 Lipschitz 连续，常数为 $(M K + v_max) op("TV")(rho_0)$，其中 $K$ 是 $v$ 在 $[0, M]$ 上的 Lipschitz 常数。初始化用分布函数之差定义重标度的 1-Wasserstein 距离
$ W_(L,1)(f, g) = integral abs(F_f(x) - F_g(x)) dif x $，
并用严格分位数原子化把初值切成质量恰为 $w_i$ 的小段，使初始欧拉密度与初值之差为 $O(op("max")_i w_i)$。

#theorem[跟驰模型到熵解的收敛][设初值 $rho_0$ 满足 $0 <= rho_0 <= M$ 几乎处处、紧支于 $[a, b]$ 且有界变差，$rho_(0, N)$ 为由严格分位数原子化得到的分片常数欧拉密度。则沿相应跟驰系统的欧拉密度在每个时刻按 $L^1(bb(R))$ 收敛，其极限是 $partial_t rho + partial_x (rho v(rho)) = 0$ 的唯一 Kružkov 熵解。]

#proof[离散 Kružkov 熵不等式、离散极值原理与总变差不增给出紧性；用 Helly 选择与对角线抽取子列，再由熵解的唯一性得到全序列收敛。]

最后考虑一维分数阶热方程 $partial_t u + (-Delta)^(1/2) u = 0$。Cauchy–Poisson 热核为
$ k(x, t) = 1 / (pi t) · 1 / (1 + abs(x)^2 / t^2) $（$t > 0$），其质量为 1。半拉普拉斯取主值：
$ I_epsilon f(x) = pi^(-1) integral_(abs(x - y) > epsilon) frac(f(x) - f(y), abs(x - y)^2) dif y $，
$ (-Delta)^(1/2)_(upright("PV")) f(x) = lim_(epsilon -> 0^+) I_epsilon f(x) $。
在加权尾类 $integral f(y) / (1 + y^2) dif y < infinity$ 中，$C^2$ 函数的主值处处存在且连续，并满足对称二阶差分公式以及与 $C_c^2$ 试验函数的分布对称性。热核是基本解：
$ (-Delta)^(1/2)_(upright("PV")) k(y - y_0, t)(x) = - partial_t k(x - y_0, t) $。
此外 $ -(-Delta)^(1/2)_(upright("PV")) op("log") k(y - y_0, t)(x) >= -2 / t $，等号当且仅当 $x = y_0$。

#theorem[Widder 表示与唯一性][设 $v$ 是 $bb(R) times [tau, T)$ 上非负强解。则对一切 $x in bb(R)$ 与 $t in (tau, T)$，
$ v(x, t) = integral k(x - y, t - tau) v(y, tau) dif y $。
因此初值相同的两个非负强解处处相等，并且 $v$ 在 $bb(R) times (tau, T)$ 上光滑。]

#proof[先建立下 Poisson 卷积界以及各时间片的一致加权尾界，再用 Abel–Poisson 边界收敛（借助 Schwarz 反射在紧集上一致）与主值半拉普拉斯的分布对称性，把解与其 Poisson 延拓比较。]

仅有上半平面的调和性不足以保证唯一性：$u(x, t) = t$ 非负、光滑、调和且初值为零，却不是分数阶热方程的解。
