== 区间与周期区域上的 Sobolev 空间及最优 Poincaré 不等式

设 $a < b$，$1 <= p <= infinity$。记 $W^{n,p}(a,b)$ 为区间上的 Sobolev 空间，$W^{n,p}_0(a,b)$ 为其中零边值元素构成的闭子空间。一维的迭代梯度与实数等距等同，因而弱导数给出连续线性映射 $W^{k+1,p}(a,b) -> W^{k,p}(a,b)$，并保持零边值子空间；遗忘低阶项与取迭代弱导数的映射同样连续。若 $k < n$，则 $u in W^{n,p}(a,b)$ 的 $k$ 阶弱导数有 $[a,b]$ 上的连续代表，满足微积分基本定理，并在 $k + 1 < n$ 时经典可微；$u$ 自身的典型代表属于 $C^{n-1}$。反之，给定一串相邻互为弱导数的函数即可构造出具有这些导数的元素；若它们连续且在两端为零，则所得元素属于 $W^{n,p}_0(a,b)$，分片 $C^1$ 函数的粘合引理是这一构造的工具。反复分部积分还表明，$n$ 阶弱导数与次数小于 $n$ 的多项式正交。

#theorem[零边值 Poincaré 不等式][设 $1 <= p <= infinity$，$u in W^{n,p}_0(a,b)$，$u^{(n)}$ 为其 $n$ 阶弱导数。则

$ norm(u)_(W^{n,p}) <= (1 + b - a)^n norm(u^{(n)})_(L^p) $

特别地，$u^{(n)} = 0$ 蕴含 $u = 0$。]

#proof[对 $n = 1$，由微积分基本定理与端点为零得 $norm(v)_(L^p) <= (b - a) norm(v')_(L^p)$；逐阶迭代后用 $b - a <= 1 + b - a$ 合并各步常数。仿射换元下各阶导数代表的缩放公式给出同一结论的尺度不变形式。]

现设权函数 $w$ 在 $(a,b)$ 上正、有限且对数凹。此时 $log w$ 凹，$w$ 连续、有界、可积且积分严格为正，并被某个指数函数控制。对数凹性还给出区间在内点处分裂时的乘积估计，这是下述不等式的关键。

#theorem[对数凹权的最优加权 $L^1$ Poincaré 不等式][设 $w$ 在 $(a,b)$ 上正、有限且对数凹，$v in C^1([a,b])$ 满足 $integral_a^b v(t) w(t) dif t = 0$。则

$ integral_a^b abs(v(t)) w(t) dif t <= frac(b - a, 2) integral_a^b abs(v'(t)) w(t) dif t $

常数中的因子 $frac(1,2)$ 不可改进：在 $(-1,1)$ 上取权为 $1$ 即给出反例。]

#proof[用指数控制函数把权化为指数权，再在适当内点处分裂区间并应用分裂乘积估计；指数权给出近于等号的情形，从而说明常数的最优性。]

高维情形依赖平面二分定理：若 $D subset bb(R)^2$ 为非空有界凸开集，$F$ 在 $D$ 上可积且积分为零，则存在一条直线同时平分 $D$ 的面积与 $F$ 的积分；任意非空有界凸开集 $G$ 都含于宽度不超过 $sqrt(2 op("vol")(G))$ 的条带中。

#theorem[凸域上的最优加权 $L^1$ Poincaré 不等式][设 $E$ 为有限维实内积空间，$U subset E$ 为有界凸开集，$w$ 在 $U$ 上正、可测、有界且对数凹。若 $u in C^1(U)$ 关于权 $w$ 的加权平均为零，则

$ integral_U abs(u) w dif x <= frac(op("diam")(U), 2) integral_U norm(gradient u) w dif x $

]

#proof[对维数归纳。平面情形由面积与均值同时二分的定理给出；迭代 $k$ 次得到 $2^k$ 个面积相等且 $F$ 的积分仍为零的凸块，其直径由条带宽度估计控制而趋于零，在每块上用一维结论再合并。]

#definition[圆周上的实值 Bessel–Sobolev 空间][设 $T > 0$，$s in bb(R)$。空间 $H^s(bb(R) / T bb(Z); bb(R))$ 由满足 $c_(-n) = overline(c_n)$ 的 Fourier 系数序列 $c : bb(Z) -> bb(C)$ 构成，并赋以范数

$ norm(c)^2 = sum_(n in bb(Z)) (1 + (2 pi n / T)^2)^s abs(c_n)^2 $

]

这是实 Hilbert 尺度：$H^0$ 与 $L^2(bb(R) / T bb(Z); bb(R))$ 等距同构，$r <= s$ 时包含映射是压缩的，$k$ 阶微分把 $H^t$ 连续映到 $H^s$（$s + k <= t$）。当 $s > 1/2$ 时每个元素有连续代表，逐点乘法连续；截断投影强收敛到恒等，Bessel 乘子 $Lambda^sigma$ 在 $r + sigma = s$ 时给出等距同构。

#theorem[圆周上的乘积与交换子估计][设 $T > 0$，$r > 1/2$，$r <= t$。则存在常数 $C > 0$，使

$ norm(u v)_(H^t) <= C (norm(u)_(H^r) norm(v)_(H^t) + norm(u)_(H^t) norm(v)_(H^r)) $

若还有 $r + 1 <= t$，则对 $g in H^t$ 与 $h in H^(t-1)$ 有

$ norm([Lambda^t, g] h)_(H^0) <= C (norm(g)_(H^(r+1)) norm(h)_(H^(t-1)) + norm(g)_(H^t) norm(h)_(H^r)) $

]

#proof[把乘积写成离散 Fourier 卷积；由 $-r <= t <= r$ 得卷积的绝对可和性，再对权 $(1 + xi^2)^(t/2)$ 作 Peetre 型分解，把高频归入光滑性较高的一方。交换子估计由同一分解与 Leibniz 型恒等式得到，分数阶变体由 Bessel 乘子的复合推出。]

周期 Helmholtz 算子 $1 - a^2 partial_x^2 : H^(s+2) -> H^s$（$a != 0$）是连续线性等价，其逆由周期 Green 核的卷积给出：若 $tilde(x)$ 为 $x$ 在 $[0,T)$ 中的代表，则核为

$ g(x) = frac(cosh((tilde(x) - T / 2) / a), 2 a sinh(T / (2 a))) $

该核严格为正，故逆算子保持非负性，并在 $f$ 于某点为正时给出严格正的像，同时满足由 $L^1$ 积分或 $H^s$ 范数控制的逐点估计。高斯 Fourier 磨光子把 $H^t$ 连续映到任意 $H^q$，在 $q <= t$ 时为压缩并强收敛到恒等，且与微分及 Bessel 乘子交换；相应的 Friedrichs 交换子关于磨光参数一致有界，并给出输运算子的分部积分公式：当 $r > 3/2$，$u in H^r$，$v in H^1$ 时，

$ chevron.l u partial_x v, v chevron.r_(H^0) = - frac(1, 2 T) integral_0^T (partial_x u)(x) v(x)^2 dif x $

最后考虑 $d$ 维周期盒 $Omega = product_j (a_j, b_j)$，边长 $L_j = b_j - a_j$，频率向量 $xi(k) = (2 pi k_j / L_j)_j$。空间 $H^s(Omega)$ 由满足 $sum_k (1 + norm(xi(k))^2)^s abs(c_k)^2 < infinity$ 的系数序列构成；它与加权序列空间 $ell^2$ 等距同构，$H^0$ 与 $L^2(Omega)$ 等距同构，并满足 Parseval 恒等式。当 $s > d/2$ 时，系数绝对可和，级数逐点无条件收敛到一个连续函数并满足 $abs(u(x)) <= C_(s,L) norm(u)$，此时 $H^s$ 是 Banach 代数；当 $s > d/2 + m$ 时合成函数属于 $C^m$。实值子空间由共轭不变的元素组成，零均值元素与关于各坐标的奇偶子空间都是闭的。Fourier 乘子、偏导数、Laplacian 及其逆、Riesz 变换与 Leray 投影都是连续算子，并成立 Helmholtz–Hodge 分解。谱投影 $P_N$ 在每个 $H^s$ 中强收敛，且当 $r <= s$ 时

$ norm(u - P_N u)_(H^r) <= (L_max / pi)^(s - r) N^(-(s - r)) norm(u - P_N u)_(H^s) $

Hilbert 尺度上的算子插值给出精确界 $norm(T) <= M_0^(1 - theta) M_1^theta$。自由 Schrödinger 群 $e^(i t Delta)$ 酉且强连续，生成元为 $-i(-Delta)$；Duhamel 积分连续依赖于时间，解的每个 Fourier 系数满足相应的标量常微分方程。$s > d/2$ 时奇次幂非线性在 $H^s$ 与 $L^2$ 中局部 Lipschitz，Volterra–Grönwall 不等式给出先验估计。

#theorem[Rellich–Kondrachov 紧性][设 $r < s$。则包含映射 $H^s(Omega) -> H^r(Omega)$ 是紧算子；特别地，$H^s$ 中闭球的像在 $H^r$ 中相对紧。]

#proof[先作有限频率截断，此时值域有限维且像有界；当 $r < s$ 时高频尾部由 $H^s$ 范数控制而一致地小，再作对角线选取即得。]
