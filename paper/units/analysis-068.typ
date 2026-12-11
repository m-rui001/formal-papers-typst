== 调和 Bloch 空间、平面位势与双曲域

设 $bb(D)$ 为复平面上的开单位圆盘。对 $bb(D)$ 上的复值调和函数 $f$ 与 $alpha in bb(R)$，令
$ w_alpha(f, z) = (1 - norm(z)^2)^alpha (abs(partial_z f(z)) + abs(partial_(bar z) f(z))) $，$z in bb(D)$。

#definition[调和 $alpha$-Bloch 空间][
若 $w_alpha(f, z)$ 在 $bb(D)$ 上一致有界，则称 $f$ 属于调和 $alpha$-Bloch 空间 $cal("HB")(alpha)$，其半范数与范数分别为 $op("sup")_(z in bb(D)) w_alpha(f, z)$ 与 $abs(f(0)) + op("sup")_(z in bb(D)) w_alpha(f, z)$。若当 $norm(z) -> 1$ 时 $w_alpha(f, z) -> 0$，则称 $f$ 属于小调和 $alpha$-Bloch 空间 $cal("HB")_0(alpha)$。
]

每个 $f in cal("HB")(alpha)$ 都可写成 $f = h + bar(g)$，其中 $h$、$g$ 为圆盘上的全纯函数，$h(0) = 0$，$h' = partial_z f$；$partial_z f$ 与 $overline(partial_(bar z) f)$ 亦全纯。点值与两个 Wirtinger 导数的取值泛函皆连续，故 $cal("HB")(alpha)$ 与 $cal("HB")_0(alpha)$ 都是复 Banach 空间。径向积分给出增长界：$alpha = 1$ 时为对数增长，$0 < alpha < 1$ 时一致有界，其余情形为幂型增长。若 $phi$ 为圆盘的全纯自映射且 $alpha >= 1$，则由 Schwarz–Pick 的加权畸变界可知复合算子 $f mapsto f(phi(z))$ 在 $cal("HB")(alpha)$ 上有界。

单项式的范数由一个径向权函数控制。对 $n >= 1$、$alpha > 0$ 与 $x in [0, 1]$，令
$ H_(n, alpha)(x) = x^(n - 1) (1 - x^2)^alpha $，
其峰值点为 $r_n(alpha) = sqrt((n - 1) / (n - 1 + 2 alpha))$，$n = 1$ 时约定为 $0$。峰值点随 $n$ 严格递增且恒小于 $1$，相邻峰值之比 $H_(n, alpha)(r_(n + 1)) / H_(n, alpha)(r_n)$ 趋于 $1$ 并有正的统一界，从而沿 lacunary 子列的相应求和受几何级数控制。

#theorem[对称调和单项式的范数][
设 $alpha > 0$，$n >= 1$，$u_n(z) = z^n + bar(z)^n$。则 $u_n in cal("HB")_0(alpha)$，且
$ norm(u_n) = 2 n H_(n, alpha)(r_n(alpha)) $，又
$ n^(alpha - 1) norm(u_n) -> 2 (2 alpha / e)^alpha $（$n -> infinity$）。
]

#proof[
由于 $abs(partial_z u_n) + abs(partial_(bar z) u_n) = 2 n norm(z)^(n - 1)$，权重化为 $2 n H_(n, alpha)(norm(z))$；该函数在 $[0, r_n]$ 上递增、在 $[r_n, 1]$ 上递减，故最大值在 $r_n$ 处取得。代入峰值处的闭式并取极限即得渐近式。
]

#theorem[径向膨胀与 Cesàro 平均的紧性][
设 $alpha > 0$，$0 <= r < 1$。径向膨胀算子 $K_r f(z) = f(r z)$ 是 $cal("HB")(alpha)$ 上的有界算子，范数不超过 $1$，并把 $cal("HB")(alpha)$ 映入 $cal("HB")_0(alpha)$；特别地 $K_r$ 是紧算子。若 $r_k in [0, 1)$，则 Cesàro 平均 $L_n = (n + 1)^(-1) sum_(k = 0)^n K_(r_k)$ 在 $cal("HB")(alpha)$ 与 $cal("HB")_0(alpha)$ 上也都是紧算子。
]

#proof[
权重比估计给出 $w_alpha(K_r f, z) <= r w_alpha(f, r z)$，而当 $norm(z) -> 1$ 时 $r z$ 留在紧圆盘内、因子 $(1 - norm(z)^2)^alpha$ 趋于零，故像落在小空间内。固定 $r$ 时 $K_r f$ 由 $f$ 在紧圆盘上的限制决定，像集相对紧；$L_n$ 是有限个紧算子的平均。
]

归一化序列 $v_n = u_n / norm(u_n)$ 是弱零列：任一紧算子把它依范数送到零，沿 lacunary 子列的 Cesàro 平均以 $O(1 / N)$ 衰减。取有理测试函数 $f_(a, alpha)(z) = (1 - abs(a)^2)^(m + 1 - alpha) (1 - bar(a) z)^(-m)$（$m$ 为不小于 $alpha$ 的最小整数与 $1$ 中的较大者），可得权重比判据：若 $f mapsto f(phi(z))$ 在 $cal("HB")_0(alpha)$ 上有界，则 $(1 - norm(z)^2)^alpha / (1 - norm(phi(z))^2)^alpha abs(phi'(z))$ 有界；反之统一的加权畸变界保证在 $cal("HB")(alpha)$ 上有界。

对紧支集的 $C^1$ 函数 $u : bb(R) -> bb(C)$，逐点 Cauchy 主值 Hilbert 变换定义为
$ H u(s) = lim_(delta -> 0^+) pi^(-1) integral_(abs(s - s') >= delta) frac(u(s'), s - s') dif s' $。
对称截断积分的极限等于在 $(0, infinity)$ 上折叠的 Lebesgue 积分。$H$ 是复线性的，与共轭可交换，关于平移等变，把偶函数变为奇函数、把实值函数变为实值函数，并把 $C_c^infinity$ 映入 $C^infinity$。若 $u$ 是偶的、非负的、在 $[0, infinity)$ 上非增且 $u(0) > 0$，则对 $s > 0$ 有 $op("Re") H u(s) > 0$。

#theorem[扰动的 Sokhotski–Plemelj 极限][
设指标集 $K$ 上给定族 $s_p$、$g_p(·, epsilon)$ 与 $W_p(·, epsilon)$，连同极限 $g_(0, p)$、$W_(0, p)$ 一致支于 $[-R, R]$，且 $abs(s_p) <= R_0$，各族的界与 Lipschitz 常数与 $p$、$epsilon$ 无关，$g_(0, p)$ 为 $C^1$。则当 $epsilon -> 0^+$ 时，
$ integral frac(g_p(s', epsilon), (s_p - s') + epsilon W_p(s', epsilon)) dif s' $
在 $p in K$ 上一致收敛到 $pi H(g_(0, p))(s_p) - i pi g_(0, p)(s_p)$。去掉指标族即得逐点版本。
]

#proof[
将积分按 $abs(s' - s_p) >= delta$ 与近处小圆盘分裂：远处由一致 Lipschitz 控制与一致收敛取极限，近处利用 $g_(0, p)$ 的 $C^1$ 性把奇异核换成主值与半圆留数，扰动项 $epsilon W_p$ 由 Lipschitz 界控制。
]

Chebyshev 权 $1 / sqrt(1 - rho^2)$（区间外延拓为零）的主值积分与矩 $M_k = integral_(-1)^1 rho^k sqrt(1 - rho^2) dif rho$ 均可显式求值，带多项式权与三次势的情形由同一局部化截断得到。

平面 Borel 测度 $mu$ 的对数势 $G^mu(z) = integral log norm(z - y) dif mu(y)$ 关于测度的加法与数乘可加、齐次。若 $mu$ 是紧集 $K$ 上的有限测度，则 $G^mu$ 在 $bb(C) without K$ 上调和，且 $G^mu(z) - mu(bb(C)) log norm(z) -> 0$（$z -> infinity$）；当 $mu$ 非零时更有 $G^mu(z) -> +infinity$。若存在 $s > 0$、$C$ 使每个闭圆盘满足 $mu(B(z, r)) <= C r^s$，则 $G^mu$ 全平面连续，Ahlfors 正则测度即满足此条件；$s = 0$ 不可放宽，Dirac 质量是反例。若 $K$ 紧且每个边界点都存在 Perron 障碍，则对任意 $f in C(K)$，外 Dirichlet 问题在 $K^c$ 上有唯一的有界调和延拓，由单调 Perron 穷竭与无穷远处的 Kelvin 反演得到，并由此定义无穷远处的调和测度。

#definition[双曲域与 Poincaré 密度][
平面开连通集 $Omega$ 称为双曲域，若存在全纯覆盖映射 $p : bb(D) -> Omega$。对 $w in Omega$ 与满足 $p(0) = w$ 的覆盖 $p$，定义 Poincaré 密度 $rho_Omega(w) = abs(p'(0))^(-1)$；它与 $p$ 的选取无关，并在 $Omega$ 上严格为正。
]

密度满足拉回恒等式 $rho_Omega(p(u)) abs(p'(u)) = (1 - norm(u)^2)^(-1)$，在全纯映射下收缩，在双全纯映射下不变；圆盘上 $rho_(bb(D))(z) = (1 - norm(z)^2)^(-1)$。曲率 $-1$ 的双曲距离是圆盘双曲距离在所有提升上的下确界的两倍，下确界可取到，且与覆盖的选取无关。Deck 变换是圆盘自同构并保持双曲距离；deck 极限集是轨道在单位圆周上的聚点集，与基点无关，deck 群有限时为空。省略两个不同点的连通开集、单连通真子集、圆盘与半平面都是双曲域，双曲开集对开子集封闭。

#theorem[双曲度量原理][
设 $D_1 subset.eq D_2$ 为双曲域，则对 $u, v in D_1$ 有 $d_(D_2)(u, v) <= d_(D_1)(u, v)$；若包含严格且 $u != v$，则 $d_(D_2)(u, v) < d_(D_1)(u, v)$。双全纯映射保持双曲距离。
]

#proof[
包含映射是全纯的，由密度的 Schwarz–Pick 收缩与域的单调性，沿曲线的长度比较给出弱不等式；严格情形下由恒等原理排除等号。
]

把半平面经 Cayley 变换映到圆盘，即得伪双曲形式 $op("tanh")(d(u, v) / 2) = abs(u - v) / abs(1 - bar(v) u)$，一般圆盘与半平面有相应公式。Schwarzian 范数 $op("sup")_(z in Omega) abs(S_f(z)) / rho_Omega(z)^2$ 在 Schwarzian 恒为零的双全纯映射下不变，特别地在 Möbius 变换下不变。单叶性内半径是使“Schwarzian 范数不超过 $c$ 的局部单叶函数必整体单叶”成立的最大 $c$：范数严格小于它的局部单叶函数必整体单射。该半径在 Möbius 变换下不变，去掉有限个点不增大，圆盘上不超过 $2$。
