== 整数格点上的连续时间热核与局部中心极限定理

设 $u : bb(Z) -> bb(R)$。其最近邻离散拉普拉斯算子定义为
$ (Delta_"disc" u)(x) = u(x+1) + u(x-1) - 2u(x). $
该算子关于 $ell^2(bb(Z))$ 的配对是自伴的：在最近邻平移绝对可和的条件下，两个配对都可求和，并成立离散的分部求和公式，即把差分从一侧移到另一侧时伴随一个平移的重新编号。逐点的三角不等式界 $abs((Delta_"disc" u)(x)) <= abs(u(x+1)) + abs(u(x-1)) + 2 abs(u(x))$ 也同时成立。

#definition[格点热核][
设 $alpha > 0$，$tau >= 0$，$x in bb(Z)$。定义
$ p_tau(x) = frac(1, 2 pi) integral_(-pi)^(pi) exp(-alpha tau (1 - cos theta)) cos(theta x) dif theta. $
当 $tau = 0$ 时它退化为集中在 $x = 0$ 处的点质量。
]

记 $P_n(x)$ 为从 $0$ 出发、$n$ 步对称简单随机游走到达 $x$ 的概率，它同样有积分表示
$ P_n(x) = frac(1, 2 pi) integral_(-pi)^(pi) (cos theta)^n cos(theta x) dif theta. $
把这一表示逐项代入泊松展开，得到
$ p_tau(x) = e^(-alpha tau) sum_(n >= 0) frac((alpha tau)^n, n!) P_n(x). $

泊松展开还表明，该核是连续时间对称简单随机游走的转移概率：游走以速率 $alpha$ 在相邻格点之间等概率跳跃，$e^(-alpha tau)$ 是 $tau$ 时间内不跳跃的概率，而 $n$ 次跳跃后的位置分布正是 $P_n$。热核对 $tau$ 光滑，在 $tau$ 增加时质量向两侧扩散但总质量不变。

#theorem[格点热方程][
设 $alpha > 0$。对 $tau > 0$ 与 $x in bb(Z)$，
$ partial_tau p_tau(x) = frac(alpha, 2) (Delta_"disc" p_tau)(x), $
并且该等式对 $tau = 0$ 在右导数意义下仍然成立；等价地，它对 $s |-> p_(tau - s)(x)$ 在 $s in [0, tau]$ 上成立，积分形式的方程亦随之成立。
]

#proof[
在积分号下对 $tau$ 求导，并利用 $1 - cos theta$ 正是 $frac(alpha, 2) Delta_"disc"$ 的傅里叶符号；在 $tau = 0$ 处只能取单侧导数，因为把核在 $tau < 0$ 时延拓为零后，$s |-> p_s(0)$ 在 $0$ 处从 $0$ 跳变到 $1$，两侧可微性不成立。
]

#proposition[基本性质][
设 $alpha > 0$，$tau, tau_1, tau_2 >= 0$。则 $p_tau(x) > 0$（$tau > 0$），质量守恒 $sum_(x in bb(Z)) p_tau(x) = 1$，半群性质
$ sum_(y in bb(Z)) p_(tau_1)(x - y) p_(tau_2)(y) = p_(tau_1 + tau_2)(x), $
并且对任意 $sigma in bb(R)$，
$ sum_(x in bb(Z)) p_tau(x) e^(sigma x) = exp(alpha (op("cosh") sigma - 1) tau). $
]

#proof[
泊松级数给出非负性与总质量为 $1$；半群性质由傅里叶符号的乘法性得到；矩母函数则把单步的矩母函数 $op("cosh") sigma$ 按泊松复合。
]

由偶对称性把 $abs(x)$ 拆到两条半轴上，可得指数尾矩界
$ sum_(x in bb(Z)) p_tau(x) e^(beta abs(x)) <= 2 exp(alpha (op("cosh") beta - 1) tau) $
及其对 $abs((Delta_"disc" p_tau)(x))$ 的版本，后者的常数为 $4 (e^beta + 1)$。这类带权界说明，虽然热核只满足线性的扩散尺度 $tau^(1/2)$，它的空间尾部仍被指数矩控制，因此在带指数权的求和中可以与多项式衰减的估计配合使用。

估计部分的基础是三个初等不等式：在 $[-pi, pi]$ 上有 $frac(2, pi^2) theta^2 <= 1 - cos theta$；对 $u in [0,1]$ 有
$ abs(cos(theta x) - cos(theta y)) <= 2^(1-u) abs(theta)^u abs(x - y)^u, quad abs(e^(-A) - e^(-B)) <= abs(A - B)^u; $
以及四阶余项估计 $abs((1 - cos u) - u^2/2) <= u^4/24$。

#theorem[扩散衰减与 Hölder 估计][
设 $alpha > 0$，$tau >= 0$，$u in [0,1]$，$x, y in bb(Z)$。则
$ p_tau(x) <= 2 (1 + alpha tau)^(-1/2), $
$ abs(p_tau(x) - p_tau(y)) <= 4 abs(x - y)^u (1 + alpha tau)^(-(1+u)/2), $
并且当 $0 <= tau_1 <= tau_2$ 时，时间方向的差 $abs(p_(tau_2)(x) - p_(tau_1)(x))$ 满足同类型的 $u/2$ 阶估计，其扩散尺度因子与空间情形一致。
]

#proof[
二次下界给出高斯型的积分衰减；空间差用余弦因子的分数阶 Hölder 不等式与指数因子的 Hölder 不等式分别估计；时间差则由积分形式的热方程或半群性质化归为空间差。
]

#proposition[带权求和估计][
设 $alpha > 0$，$tau >= 0$，$u in [0,1]$，$Lambda >= 0$，$delta in (0,1]$。把未加权的 Fourier 型 Nash 界与指数尾矩界按权重 $1 - delta$ 与 $delta$ 插值，可得带权 $ell^1(bb(Z))$ 与 $ell^2(bb(Z))$ 的 Nash 型衰减界，以及对 $z |-> abs(p_tau(x - z) - p_tau(y - z))$ 与 $z |-> abs(p_(tau_2)(x - z) - p_(tau_1)(x - z))$ 的带权空间差界和时间差界；各常数显式依赖于 $alpha$、$Lambda$、$delta$ 与 $u$。
]

最后比较格点核与全直线上的连续热核
$ Phi_(alpha, t)(x) = (2 pi alpha t)^(-1/2) exp(-frac(x^2, 2 alpha t)), quad t > 0. $

#theorem[局部中心极限定理][
设 $alpha > 0$，$t > 0$。当 $N -> infinity$ 时，
$ N p_(N^2 t)(floor(N x) - y) - (2 pi alpha t)^(-1/2) exp(-frac((x - y/N)^2, 2 alpha t)) -> 0, $
且收敛对 $x in bb(R)$ 与 $y in bb(Z)$ 一致；在固定紧集上也有相应的显式高斯形式。
]

#proof[
在傅里叶积分中作代换 $theta = xi/N$，用四阶 Taylor 余项把符号 $exp(-alpha N^2 t (1 - cos(xi/N)))$ 与 $exp(-alpha t xi^2/2)$ 比较，再由控制收敛（或黎曼和）得到一致收敛。
]

定理中的一致性不加任何空间限制，因此格点核在抛物缩放 $x approx N x$、$tau = N^2 t$ 下逐点且一致地收敛到全直线热核；连续热核自身的傅里叶反演给出高斯表达式，这正是极限项的来源。在固定紧集上重复同一论证，可以把余项写成显式的高斯形式。

取 $alpha = 2$、$tau = 1$、$u = 1/2$、$Lambda = 1$、$delta = 1/2$，上述严格正性、Nash 界、空间 $1/2$ 阶 Hölder 界与带权估计同时成立，说明这些界并非空泛。
