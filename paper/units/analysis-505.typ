== 多重次调和函数与多圆盘上的有理内函数

设 $V$ 为复赋范空间，$U subset V$，并令 $overline(bb(R)) = bb(R) union \{ +infinity, -infinity \}$。

#definition[多重次调和函数][设 $u : V -> overline(bb(R))$。称 $u$ 在 $U$ 上多重次调和，若 $u$ 在 $U$ 上上半连续且不取值 $+infinity$，并且对任意 $z in U$、$v in V$，只要闭复仿射圆盘 $lr(\{ z + zeta v | norm(zeta) <= 1 \}) subset U$，就有 $u(z)$ 不超过它沿该圆盘边界的圆平均，即
$ u(z) <= (1 / (2 pi)) integral_0^(2 pi) u(z + e^(i theta) v) dif theta $。]

#theorem[圆平均刻画][设 $phi : V -> bb(R)$ 在 $U$ 上连续。则 $phi$ 在 $U$ 上多重次调和，当且仅当对任意 $z in U$、$v in V$ 及 $r > 0$，只要 $lr(\{ z + zeta v | norm(zeta) <= r \}) subset U$，便有
$ phi(z) <= (1 / (2 pi)) integral_0^(2 pi) phi(z + r e^(i theta) v) dif theta $。]

多重次调和性只依赖函数在 $U$ 上的取值，并对限制到子集封闭。常数函数、逐点和、非负数乘、逐点最大、递减序列的逐点下确界，以及与连续复线性映射和平移、与凸的单调不减函数的复合，都保持这一性质。全纯函数给出基本例子：若 $f$ 在开集 $U$ 上全纯，则 $log norm(f)$（在零点取 $-infinity$）与 $norm(f)^p$（$p > 0$）都在 $U$ 上多重次调和，其依据是 Jensen 公式。

#theorem[极大值原理][设 $U subset V$ 为连通开集，$u$ 在 $U$ 上多重次调和。若存在 $z_0 in U$ 使 $u(z) <= u(z_0)$ 对一切 $z in U$ 成立，则 $u$ 在 $U$ 上恒为 $u(z_0)$。又若 $K subset V$ 非空紧，$u$ 在 $K$ 上相对上半连续且在 $K$ 的内部多重次调和，则存在 $z_0 in partial K$ 使 $u(z) <= u(z_0)$ 对一切 $z in K$ 成立。]

#proof[在过 $z_0$ 的每个闭复仿射圆盘上应用圆平均不等式并迭代，即可把内部的最大值推到边界；紧的情形再由上半连续性排除内部最大点。]

特别地，全空间上有上界的多重次调和函数必为常数；闭单位圆盘上的平面 Hopf 引理给出边界附近的线性增长估计。多重次调和性还是局部性质。

在点 $z_0$ 处，$u$ 的 Lelong 数定义为
$ nu(u, z_0) = op("liminf")_(z -> z_0, z != z_0) u(z) / log norm(z - z_0) $，
它只依赖去心邻域上的取值，对逐点不等式反单调，对正数倍缩放齐次；局部有界的函数 Lelong 数为零，而 $z |-> log norm(z - z_0)$ 的 Lelong 数为 $1$。

#theorem[奇点可去性][设 $u$ 在去心圆盘 $lr(\{ z | norm(z - z_0) < R \}) without \{ z_0 \}$ 上多重次调和，且在该去心邻域上局部有上界，则 $u$ 可延拓为整个圆盘上的多重次调和函数。若 $u$ 为实值且沿去心邻域趋于有限极限 $L$，则令 $u(z_0) = L$ 即得圆盘上的连续多重次调和函数。]

#proof[局部上界使 Lelong 数为零，于是圆盘上的圆平均不等式在中心点也成立。]

严格多重次调和性要求 $phi$ 多重次调和、不恒为 $-infinity$，并且对任意紧支光滑函数 $theta$ 存在 $epsilon_0 > 0$，使 $phi + epsilon theta$ 对一切 $abs(epsilon) < epsilon_0$ 仍多重次调和；对 $C^2$ 函数，这等价于 Levi 形式正定。在非平凡复仿射圆盘上取常值的函数不可能严格多重次调和，而 $norm(z)^2$ 严格多重次调和。域的核心集由那些点组成：在这些点上，任何有上界并满足相应光滑性条件的多重次调和函数都不是严格多重次调和的。

在有限维情形，全纯映射的拉回保持多重次调和性，双全纯映射下则不变；有限多个连续多重次调和函数经凸的、逐坐标不减的函数复合后仍多重次调和，并可用光滑函数逼近。在复流形上，多重次调和性通过局部坐标定义，强极大值原理与紧连通流形上的 Liouville 定理仍然成立。

平面幂角核 $P_alpha(w) = norm(w)^alpha cos(alpha op("arg") w)$ 在 $alpha > 0$ 时全平面连续、在割平面上调和。当 $0 < alpha <= 1$ 时它在去心平面上次调和，故与全纯函数的复合仍次调和，由此得到乘积核 $(z, w) |-> P_alpha(z w)$ 在 $bb(C)^2$ 上多重次调和；$alpha = 3 slash 2$ 时这一结论失效。

Kiselman 的部分 Legendre 变换 $cal(L)_l u(z) = op("inf")_(tau != 0) lr(( u(z, tau) - l log norm(tau)^2 ))$ 关于斜率参数 $l$ 是凹的上半连续函数；在圆不变的情形它化为一维凹 Legendre 变换，后者满足 Fenchel–Young 不等式与 Fenchel–Moreau 双共轭定理。关于 $l$ 凹、关于底点上半连续且局部一致有界的一族函数，其在紧区间上的上确界包络仍上半连续。

现在转向多圆盘。对 $p in bb(C)[z_1, dots, z_d]$，反射多项式 $tilde(p)$ 把每个单项式的多重次数 $m$ 换成 $N - m$ 并取系数共轭，等价地 $tilde(p)(z) = z^N overline(p(1 / overline(z)))$。称 $p$ 在多圆盘上稳定，若它在开单位多圆盘 $bb(D)^d$ 上无零点；称 $p$ 无环面，若 $p$ 与 $tilde(p)$ 互素。稳定多项式在闭多圆盘上控制其反射。

#definition[多圆盘有理内函数][函数 $f$ 称为 $bb(D)^d$ 上的内函数，若 $f$ 全纯、$norm(f) <= 1$，且对几乎处处的 $zeta in bb(T)^d$，$f$ 沿径向趋于某个模为 $1$ 的值。若存在互素多项式 $P, Q$（$P != 0$）使 $P f = Q$ 在 $bb(D)^d$ 上成立，则称 $f$ 为有理内函数。]

#theorem[Rudin–Stout 定理][设 $P != 0$ 为稳定且无环面的多项式，$c$ 为模 $1$ 的常数，$alpha in bb(N)^d$。则
$ f(z) = c z^alpha tilde(P)(z) / P(z) $
是 $bb(D)^d$ 上的有理内函数；反之，每个有理内函数都可写成这种形式。]

#proof[若 $P$ 与 $Q$ 互素且 $P f = Q$ 在多圆盘上成立，则 Bézout–Hurwitz 零点分离表明 $P$ 在多圆盘上无零点，从而 $P$ 稳定；再由稳定多项式对反射的控制得到模不超过 $1$ 与径向边界值。]

在 $P(zeta) != 0$ 的边界点 $zeta in bb(T)^d$，第 $k$ 个坐标的 Carathéodory–Julia 权
$ omega_k(zeta) = alpha_k + op("deg")_k P - 2 op("Re") lr(( zeta_k partial_k P(zeta) / P(zeta) )) $
非负，并给出 $f$ 沿坐标切片与对角径向的导数极限。有理内函数的边界奇点集是闭的；对稳定无环面的 $P$，它恰为 $P$ 在 $bb(T)^d$ 上的零点。例如 $P = 2 - z_1 - z_2$ 的相应函数以 $lr((1, 1))$ 为唯一边界奇点。一维 Blaschke 因子 $(z - a) / (1 - overline(a) z)$（$norm(a) < 1$）是有理内函数，其权为 Poisson 核 $(1 - norm(a)^2) / norm(zeta - a)^2$。
