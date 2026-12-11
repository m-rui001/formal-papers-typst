== 围道积分与留数演算

设 $E$ 为复 Banach 空间。称 $f : bb(C) -> E$ 在 $z_0$ 处亚纯，若存在整数 $n$ 使 $z mapsto (z - z_0)^n f(z)$ 在 $z_0$ 的去心邻域上可去地延拓；$f$ 在 $z_0$ 处的留数记作 $op("Res")_(z_0) f$。留数与连续 $bb(C)$-线性映射可交换，并满足平移不变性、仿射换元法则以及反射法则 $op("Res")_(z_0)(f(-z)) = -op("Res")_(-z_0) f$；偶函数在对称点处的留数互相抵消，特别地在原点的留数为零。

#definition[常用围道][设 $c in bb(R)$，$R > 0$。以 $c$ 为中心、$R$ 为半径的开上半圆盘是 $lr(\{ z in bb(C) | 0 < "Im" z and norm(z - c) < R \})$，其正向边界由自左向右的水平直径与逆时针半圆弧拼成；下半圆盘与左半圆盘的边界分别由共轭与乘以 $i$ 得到。闭圆环扇形是 $lr(\{ r e^(i theta) | r in [r_1, r_2], theta in [theta_1, theta_2] \})$，$r_1 = 0$ 时即闭圆扇形；$cal(Q)_N$ 是以 $N + 1/2$ 为半边长的正方形。]

#lemma[高阶极点的留数][设 $f$ 在 $z_0$ 处亚纯，极点阶数不超过 $m >= 1$。若 $G$ 在 $z_0$ 解析，且在 $z_0$ 的去心邻域上 $(z - z_0)^m f(z) = G(z)$，则
$ op("Res")_(z_0) f = frac(G^((m-1))(z_0), (m-1)!) $。
若 $phi$ 在 $z_0$ 解析而 $f$ 至多有一阶极点，则 $op("Res")_(z_0)(phi f) = phi(z_0) op("Res")_(z_0) f$；若 $f$ 的亚纯阶为整数 $n$，则 $op("Res")_(z_0)(g f'/f) = n g(z_0)$。]

#theorem[半圆盘与矩形上的留数定理][设 $Gamma$ 是上半圆盘或左半圆盘的正向边界，或是矩形 $lr([a_1, a_2] times [b_1, b_2])$ 的逆时针边界，$U$ 是包含闭区域的开集，$S$ 是 $Gamma$ 内部有限个点。若 $f$ 在 $U without S$ 上全纯、在 $S$ 上亚纯，则
$ integral.cont_Gamma f(z) dif z = 2 pi i sum_(s in S) op("Res")_s f $。
若 $f$ 在整个 $U$ 上全纯，则积分为零。]
#proof[边界曲线在 $U$ 中零同调，对区域内部每一点的绕数为 $1$；把围道积分拆成直径与圆弧（或四条边）之和后，结论即零同调形式的留数定理。]

#theorem[圆弧估计与扇形旋转][设 $a > 0$。若在 $[0, pi]$ 上 $norm(f(c + R e^(i theta))) <= M$，则 $e^(i a z) f(z)$ 沿上半圆弧的积分的模不超过 $pi M / a$；若沿某滤子 $R M_R -> 0$，则该积分趋于零，下半圆弧有相应的变体。若 $g$ 在闭圆环扇形上连续、在其内部全纯，则正向边界上的积分为零；令外半径趋于无穷且外圆弧积分消失，即得沿正实轴的积分等于沿射线 $u mapsto u e^(i alpha)$ 的积分。]

特别地，若 $norm(g(R e^(i theta))) <= C e^(-gamma R^2 sin(2 theta))$，则外圆弧积分消失，于是对 $gamma > 0$ 有
$ integral_0^infinity e^(i gamma r^2) dif r = frac(sqrt(pi / gamma), 2) e^(i pi / 4) $；
其 Abel 阻尼形式给出 $integral_0^infinity r e^((-epsilon + i gamma) r^2) dif r = (2(epsilon - i gamma))^(-1)$。不带阻尼时线性权 $r e^(i gamma r^2)$ 的积分发散，说明圆弧消失条件不可省略。

#corollary[级数求和与部分分式][设 $S$ 是与 $bb(Z)$ 不交的有限集，$f$ 在 $S$ 之外全纯、在 $S$ 上亚纯，且 $norm(z^2 f(z))$ 在无穷远处有界。沿 $cal(Q)_N$ 的边界积分 $pi op("cot")(pi z) f(z)$ 并令 $N -> infinity$，得
$ sum_(n in bb(Z)) f(n) = - sum_(s in S) op("Res")_s (pi op("cot")(pi z) f(z)) $。
以 $pi / sin(pi z)$ 代替余切核即得交错级数的对应公式；取 $f(z) = (z - w)^(-1)$ 得 Mittag–Leffler 展开
$ frac(pi, sin(pi w)) = frac(1, w) + sum_(n=1)^infinity (-1)^n lr(( frac(1, w - n) + frac(1, w + n) )) $，
并可求出 $sum_(n in bb(Z)) 1/(n^2 + a^2)$ 的闭式。]

#theorem[加权辐角原理][设 $C$ 是开集 $U$ 中零同调的闭曲线，$f$ 在 $U without S$ 上全纯且无零点，在有限集 $S$ 上亚纯，$g$ 在 $U$ 上全纯。则
$ integral.cont_C g(z) frac(f'(z), f(z)) dif z = 2 pi i sum_(s in S) op("ord")_s f dot g(s) $。
取 $g = 1$ 即通常的辐角原理；$C$ 经过零点或极点时，公式以主值形式成立。]

同样的方法给出解析反演的 Lagrange 公式：若 $f$ 在开集 $U$ 上全纯单射，$g$ 在 $z_0$ 解析，则 $g$ 与 $f$ 的局部逆的复合在 $f(z_0)$ 处的 $n$ 阶导数等于 $(n-1)!$ 乘以 $z mapsto g'(z) lr((frac(z - z_0, f(z) - f(z_0))))^n$ 在 $z_0$ 的留数；例如 $z mapsto z e^(-z)$ 的局部逆在原点的 $n$ 阶导数为 $n^(n-1)$。

绕过负实轴的 Hankel 围道 $cal(H)(kappa)$ 给出 $Gamma$ 函数倒数的表示：对 $kappa > 0$ 与 $"Re" a > 0$，
$ integral_(cal(H)(kappa)) t^(s-1) e^(a t) dif t = frac(2 pi i, Gamma(1 - s)) a^(-s) $，
其值与 $kappa$ 无关。若 $f$ 在无穷远点亚纯，其无穷远留数定义为 $-op("Res")_0(w^(-2) f(w^(-1)))$，当 $z f(z) -> L$ 时它等于 $-L$；若 $f$ 在有限集 $S$ 之外全纯并在 $S$ 与无穷远点亚纯，则各点留数之和为零，由此可得亚纯函数的部分分式分解。
