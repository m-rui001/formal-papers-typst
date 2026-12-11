== Jacobi theta 函数的零点、Littlewood 矩形引理与光滑 Jordan 域上的边界正则性

设 $tau$ 位于上半平面，记 $theta(z, tau)$ 为二变量 Jacobi theta 函数。逐项积分给出 $integral_0^1 theta(x, tau) dif x = 1$，故它不恒为零。

#theorem[Jacobi theta 函数的零点][
$theta(w, tau) = 0$ 当且仅当 $w in (1 + tau)/2 + bb(Z) + tau bb(Z)$；并且每个零点都是单零点，即其亚纯阶在该格点上为 $1$，在其余各点为 $0$。
]

#proof[
半周期点 $(1 + tau)/2$ 处的零点及其单性由平移公式与准周期关系直接得到，周期性把它搬遍整个格点；反向的包含关系由双周期亚纯函数的零极点计数给出。
]

对 $x in bb(C)$ 令 $theta_x(z, tau) = theta(z - (1 + tau)/2 - x, tau)$。它是不恒为零的整函数，零点恰为平移格点 $x + bb(Z) + tau bb(Z)$，关于 $z |-> z + 1$ 周期，关于 $z |-> z + tau$ 准周期。

#theorem[椭圆函数的 theta 商分解][
给定参数 $x_1, dots, x_N$ 与 $y_1, dots, y_N$，商 $q(z) = frac(product_(i=1)^N theta_(x_i)(z, tau), product_(j=1)^N theta_(y_j)(z, tau))$ 是亚纯函数，其在 $z$ 处的亚纯阶等于模格点与 $z$ 同余的 $x_i$ 的个数减去同余的 $y_j$ 的个数。反过来，任何关于 $1$ 与 $tau$ 双周期的亚纯函数都可以写成 $c dot q(z)$，其中 $sum_i x_i - sum_j y_j in bb(Z)$，且这样的表示在相差一个非零常数倍的意义下唯一。
]

#proof[
零点格点的结构给出阶的计算，准周期公式给出 $1$-周期性，而 $tau$-周期性恰要求指数因子的抵消，即 $sum_i x_i - sum_j y_j in bb(Z)$。把给定函数的零点与极点排成参数即得存在性，唯一性则归结为双周期整函数必为常数。
]

接下来设 $g$ 在 $[a, b]$ 上连续且处处不为零。它的连续辐角提升是指满足 $g(t) = |g(t)| e^{i theta(t)}$ 的连续函数 $theta$。任何两个提升的端点增量相同，故 $Delta theta = theta(b) - theta(a)$ 是良定的。提升对乘积、除法、共轭与整数次幂封闭；若 $g$ 的值域含于不含零点的圆盘或半平面，则 $|Delta theta| < pi$ 或 $|Delta theta| <= pi$。若 $f$ 沿 $C^1$ 曲线 $gamma$ 全纯且无零点，则对数导数的积分满足
$ integral_a^b gamma'(t) frac(f'(gamma(t)), f(gamma(t))) dif t = log |f(gamma(b))| - log |f(gamma(a))| + i (theta(b) - theta(a)) $，
其中 $theta$ 是 $f compose gamma$ 的提升。把它用于矩形的四条边，便得到矩形上的辐角原理：若 $f$ 在包含闭矩形的开集上全纯且边界无零点，则内部零点个数（按重数计）等于沿边界正向一周的辐角改变量除以 $2 pi$。

沿水平线段 $x |-> f(x + i T)$，Jensen–Backlund 方法用 $op("Re") f$ 的零点个数控制 $|Delta theta|$；并且对 $[a, b]$ 上的连续函数 $theta$ 有
$ floor(frac(|theta(b) - theta(a)|, 2 pi)) <= op("card") lr(\{ t in (a, b) : e^{i theta(t)} = -1 \}) $。

#theorem[Littlewood 矩形引理][
设 $z, w in bb(C)$ 满足 $op("Re") z <= op("Re") w$、$op("Im") z <= op("Im") w$，$f$ 在包含闭矩形 $R(z, w)$ 的开集上全纯，并在下、上、右三条边上无零点。则矩形内任意有限个零点（按重数计）到左边界的横坐标距离之和，由 $f$ 在左边上的辐角改变量控制。
]

#proof[
沿四条边计算对数导数的积分，并用 Backlund 界控制上、下、右三边的贡献，即可把零点项与左边上的辐角改变量分离开。
]

#definition[$C^{k, alpha}$ 光滑 Jordan 域][
平面集合 $D$ 称为 $C^{k, alpha}$ 光滑的 Jordan 域，如果它是 Jordan 域，且其边界可由一条 $2 pi$-周期的 $C^k$ 正则简单闭曲线 $gamma$ 参数化（$gamma'(t) != 0$），并且存在 $C >= 0$ 使 $norm(gamma^{(k)}(s) - gamma^{(k)}(t)) <= C |s - t|^alpha$。
]

这一定义关于正则阶 $k$ 与指数 $alpha in [0, 1]$ 单调，并对平移与非零伸缩不变；关于内点作反演时，外部区域仍是同样正则性的 Jordan 域。单位圆盘对一切 $k$ 与 $alpha$ 都是 $C^{k, alpha}$ 域，开单位正方形虽是 Jordan 域，却对任何 $k >= 1$ 都不是。

设 $f$ 是由单位圆盘到 $C^{1, alpha}$ Jordan 域 $D$（$0 < alpha <= 1$）上的双全纯映射。Koebe $1/4$ 定理与 Schwarz–Pick 引理给出
$ frac(1, 4) |f'(z)| (1 - |z|^2) <= op("dist")(f(z), partial D) <= |f'(z)| (1 - |z|^2) $。
同时，$D$ 的边界具有一致的局部楔形坐标：存在只依赖于 $D$ 的 $r_0, A > 0$，使每个边界点附近经旋转后，边界落在张角由 $A r^alpha$ 控制的楔形内，而到边界距离最小的内点落在该点的内法线上。

#theorem[Warschawski 一致导数界][
设 $D$ 是 $C^{1, alpha}$ Jordan 域，$0 < alpha <= 1$，$f$ 是由单位圆盘到 $D$ 的 Riemann 映射，并按 Carathéodory 定理连续单射地延拓到闭圆盘。则存在只依赖于 $D$ 的常数 $c, C > 0$，使
$ c <= frac(|f'(z)| (1 - |z|^2), op("dist")(f(z), partial D)) <= C $
对一切 $z in bb(D)$ 成立；从而延拓后的 $f$ 在闭圆盘上是双 Lipschitz 映射。
]

#proof[
调和屏障与局部楔形坐标给出 Green 函数沿内法线的两侧线性比较，即 $-log |f^{-1}(w)|$ 与 $op("dist")(w, partial D)$ 可比，再与上面的距离–导数估计结合即可。
]

由此，$D$ 关于分段线性弧是拟凸的。

两个边界工具：闭圆盘上处处不为零的连续函数具有连续对数，若它在圆盘内全纯则该对数也全纯；圆周同胚 $f(e^{i theta}) = gamma(s(theta))$ 可提升为严格单调的双 Lipschitz 映射 $s : bb(R) -> bb(R)$。此外，由弦差对数的一致收敛，可得 $L = log f'$ 的全纯分支的 Herglotz 表示 $L(z) = i cal(H)[v](z) + op("Re") L(0)$。

#theorem[内部 Kellogg–Warschawski 定理，$k = 1$ 的情形][
设 $D$ 是 $C^{1, alpha}$ Jordan 域，$0 < alpha < 1$，$f$ 是延拓到闭圆盘的 Riemann 映射。则 $f'$ 可以连续地延拓到闭圆盘，且该延拓具有 $alpha$-Hölder 连续性。
]

#proof[
把 Herglotz 表示与 Privalov 型边界正则性相结合，再令 $r arrow.r 1$ 取极限，即得导数的边界延拓。
]

最后是一组谱计算结果。设 $(Omega, P)$ 为概率空间，$(x_i)$ 为一族复随机变量。若 $bb(E)|x_i|^2 = 1$，则称其为单位功率的；若 $bb(E) x_i = bb(E) x_i^2 = 0$，则称其为二阶旋转对称的。当各 $x_i$ 独立且具有有限四阶矩 $mu_4 = bb(E)|x_i|^4$ 时，
$ bb(E)(|x_u|^2 |x_v|^2) = delta_(u v) mu_4 + (1 - delta_(u v)) $，
并且对 $a != b$、$c != d$ 有
$ bb(E)(x_a overline(x_b) overline(x_c) x_d) = 1_(a = c and b = d) $。
等概率独立同分布的 QPSK 星座 $lr(\{1, i, -1, -i\})$ 是满足 $mu_4 = 1$ 的例子。

对周期为 $N$ 的实序列 $x$ 记循环平均 $m(x) = frac(1, N) sum_n x(n)$、周期自相关 $r_x(k) = sum_n x(n) x(n - k)$，并以 $F x$ 记其酉离散 Fourier 变换。Parseval 恒等式、Wiener–Khinchin 关系与四阶范数恒等式分别给出
$ sum_k |(F x)_k|^2 = sum_n x(n)^2, quad sum_k r_x(k) = (N m(x))^2, quad sum_k r_x(k)^2 = N norm(F x)_4^4 $。
若 $x$ 只取 $0$ 与 $1$，则功率谱方差
$ op("PSV")(x) = frac(1, N) norm(F x)_4^4 - m(x)^2 >= 0 $；
相应的正负号序列 $1 - 2x$ 满足 $r_(1 - 2x)(k) = N (1 - 4 m(x)) + 4 r_x(k)$。取 $x$ 为子集 $C$ 的特征序列时，$r_x(k)$ 恰为 $C times C$ 中差为 $k$ 的有序对数目。
