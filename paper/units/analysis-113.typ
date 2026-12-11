== 迭代格式的标量递推与 Fejér 单调性

度量空间与内积空间中，松弛迭代与扰动迭代的收敛性大多归结为两类工具：非负标量序列所满足的递推不等式，以及迭代点到目标集的距离的逐点压缩。

#theorem[Robbins–Siegmund 递推][设非负实数列 $(u_n)$、$(alpha_n)$、$(b_n)$、$(epsilon_n)$ 满足
$ u_(n+1) <= (1 + alpha_n) u_n - b_n + epsilon_n $
并且 $sum_(n=0)^infinity alpha_n < infinity$、$sum_(n=0)^infinity epsilon_n < infinity$。则 $(u_n)$ 有上界并收敛于某个有限非负极限，耗散列 $(b_n)$ 可和且 $b_n -> 0$。]

#proof[逐次迭代递推，可把 $u_n$ 用初值、扰动的部分和以及乘积 $product_(k<n)(1+alpha_k)$ 控制。由 $sum_n alpha_n < infinity$，该乘积有界且收敛于正数，故 $u_n$ 有上界而 $sum_n b_n$ 有限。再由 $b_n -> 0$ 与扰动的可和性，即得 $u_n$ 收敛。]

其定量形式给出指数型 Grönwall 界：$u_n$ 不超过初值与扰动部分和之和经上述乘积放大所得的量。取 $alpha_n = 0$ 便得到加性准 Fejér 递推 $u_(n+1) <= u_n - b_n + epsilon_n$，此时只需扰动可和。

Halpern 迭代、粘性迭代与邻近点迭代的定量收敛率则归结为收缩型递推。

#theorem[Xu 的收缩扰动递推][设 $(U_k)$ 终归非负，$0 <= theta_k <= 1$，$gamma_k >= 0$，且终归有
$ U_(k+1) <= (1 - theta_k) U_k + theta_k epsilon_k + gamma_k $。
若 $sum_(k<n) theta_k -> infinity$，$sum_k gamma_k < infinity$，并且 $epsilon_k -> 0$，则 $U_k -> 0$。]

#proof[对 $U_k$ 超出任意 $delta > 0$ 的部分作归纳估计，把它与乘积 $product_(i<k)(1-theta_i)$ 比较。部分和发散使该乘积趋于零，而 $epsilon_k -> 0$ 与 $gamma_k$ 的可和性使余项可以任意小。]

把 $epsilon_k -> 0$ 换成 $op("limsup")_(k -> infinity) epsilon_k <= 0$，或改写成商形式 $U_(k+1) <= (1 - theta_k) U_k + zeta_k$ 并假设 $zeta_k / theta_k -> 0$，结论不变。部分和发散与 $zeta_k/theta_k -> 0$ 两个条件都不可省。

Sabach–Shtern 递推给出显式速率。设 $0 < gamma <= 1$，$2 <= N <= J$，$c_n <= L$，$s_0 <= L$，$a_n = N/(gamma (n+J))$，且 $s_(n+1) <= (1 - gamma a_(n+1)) s_n + (a_n - a_(n+1)) c_n$，则 $(s_n)$ 满足形如 $s_n <= K/(n+D)$ 的双曲界，从而可提取线性收敛速率 $phi(k) = K(k+1) - D$，即当 $n >= phi(k)$ 时 $s_n <= 1/(k+1)$。条件 $2 <= N$ 是精确的。

距离的逐点压缩由 Fejér 单调性刻画。设 $X$ 为伪度量空间，$C subset X$；若对每个 $z in C$ 与每个 $n$ 都有 $d(x_(n+1), z) <= d(x_n, z)$，则称 $(x_n)$ 关于 $C$ 是 Fejér 单调的。这一性质对目标集的缩小与指标平移封闭，常值序列关于任何集合都是 Fejér 单调的。若 $C$ 非空，则迭代点的值域有界，到每个锚点的距离单调收敛，到 $C$ 的下确界距离 $d(x_n, C)$ 也单调收敛。

#theorem[Fejér 单调序列的收敛][设 $X$ 为完备度量空间，$C$ 为非空闭集，$(x_n)$ 关于 $C$ 是 Fejér 单调的。若 $d(x_n, C) -> 0$，则 $(x_n)$ 强收敛于 $C$ 中某点。设 $E$ 为完备实内积空间，$(x_n)$ 关于非空集 $C subset E$ 是 Fejér 单调的，并且每个弱收敛子列的弱极限都属于 $C$，则 $(x_n)$ 弱收敛于 $C$ 中某点。]

#proof[强收敛情形由锚点距离的 Cauchy 性得到。弱收敛情形用到三点平方范数恒等式：若 $x_n$ 弱收敛于 $x^*$ 而 $y != x^*$，则终归有 $norm(x_n - x^*) < norm(x_n - y)$，从而 $op("liminf") norm(x_n - x^*) < op("liminf") norm(x_n - y)$，故弱聚点唯一。]

设 $E$ 为实内积空间。映射 $T$ 称为单调的，若 $lr(chevron.l T x - T y, x - y chevron.r) >= 0$；称为 $m$-强单调的，若该内积不小于 $m norm(x-y)^2$；称为 $beta$-余强制的，若 $beta norm(T x - T y)^2 <= lr(chevron.l T x - T y, x - y chevron.r)$；称为坚定非扩张的，若 $norm(T x - T y)^2 + norm((x - T x) - (y - T y))^2 <= norm(x - y)^2$。

#theorem[坚定非扩张算子的刻画][对实内积空间上的映射 $T$，以下条件等价：$T$ 坚定非扩张；$T$ 是 $1$-余强制的；$I - T$ 坚定非扩张；$2T - I$ 是 $1$-Lipschitz 的。此外，$T$ 坚定非扩张当且仅当它是 $1/2$-平均的，即 $T = 1/2 (I + N)$，其中 $N$ 是 $1$-Lipschitz 映射。]

#proof[由范数平方的展开式，坚定非扩张性可改写为 $1$-余强制性；对 $I - T$ 重复同一展开，并注意 $2T - I$ 的定义，即得其余等价。]

强单调算子在 $m >= 0$ 时单调，并满足 $m norm(x-y) <= norm(T x - T y)$；余强制算子给出 $beta^(-1)$-Lipschitz 界；两类算子对加法与非负数乘封闭。若 $A$ 单调，$gamma > 0$，而 $J$ 满足预解式恒等式 $x = J x + gamma A (J x)$，则 $J$ 坚定非扩张，且 $J x = x$ 当且仅当 $A x = 0$。Browder 的半闭原理说：若 $S$ 是 $1$-Lipschitz 的，$x_n$ 弱收敛于 $x^*$，而 $x_n - S x_n$ 依范数收敛于 $y$，则 $S x^* = x^* - y$；特别地，当残差范数趋于零时 $x^*$ 是 $S$ 的不动点。

设 $N$ 是 $1$-Lipschitz 映射且不动点集非空，$mu_n in [0,1]$。则 Krasnoselskii–Mann 迭代 $x_(n+1) = (1 - mu_n) x_n + mu_n N x_n$ 关于 $N$ 的不动点集是 Fejér 单调的，并且 $sum_n mu_n (1 - mu_n) norm(x_n - N x_n)^2 < infinity$；若还有 $sum_n mu_n (1 - mu_n) = infinity$，则 $norm(x_n - N x_n) -> 0$。

设 $E$ 为实赋范空间，$f: E -> bb(R)$ 在 $y$ 处 Fréchet 可微。Bregman 散度定义为 $D_f(x, y) = f(x) - f(y) - f'(y)(x - y)$；它在对角线上为零，对势函数的线性组合是线性的，并且对连续线性泛函与常数扰动不变。

#theorem[Bregman 散度的恒等式与一阶刻画][对任意 $x, y, z in E$，
$ D_f(x, z) = D_f(x, y) + D_f(y, z) + (f'(y) - f'(z))(x - y) $，
且 $D_f(x, y) + D_f(y, x) = (f'(x) - f'(y))(x - y)$。若 $s$ 为凸集，则 $f$ 在 $s$ 上是 $m$-强凸的，当且仅当对一切 $x, y in s$ 有 $f(x) >= f(y) + f'(y)(x - y) + m/2 norm(x - y)^2$，也当且仅当 $f'$ 在 $s$ 上是 $m$-强单调的。]

#proof[前两式由定义直接展开得到。强凸性的两个刻画互推，只需在两点上写出切线下界并相加、相减。]

取 $m = 0$ 得凸性的一阶刻画，严格凸性对应严格不等式与导数的严格单调性。若 $f'$ 在凸集上是 $L$-Lipschitz 的，则 $abs(D_f(x, y)) <= L/2 norm(x - y)^2$，并有下降界 $f(x) <= f(y) + f'(y)(x - y) + L/2 norm(x - y)^2$。Baillon–Haddad 定理断言：若 $f$ 凸且可微，其梯度映射 $g$ 是 $L$-Lipschitz 的，则 $g$ 是 $1/L$-余强制的。例：$f(x) = 1/2 norm(x)^2$ 给出 $D_f(x, y) = 1/2 norm(x - y)^2$，而 $-1/2 norm(x)^2$ 的散度严格为负。

#theorem[线性算子与坚定非扩张激活的级联][设 $U_n: cal(H)_n -> cal(H)_(n+1)$ 为有界线性算子，$Q_n$ 为坚定非扩张映射，$S_m$ 为 $Q_m, U_m, dots, Q_1, U_1$ 的逐层复合。由切片范数递推定义的复杂度系数 $theta_0 = 1$、$theta_n = sum_(i<n) theta_i norm(U_(n-1) dots U_i)$ 满足
$ norm(U_m dots U_0) <= theta_m / 2^(m-1) <= product_(k=0)^(m-1) norm(U_k) $，
并且 $norm(S_m x - S_m y) <= theta_m / 2^(m-1) norm(x - y)$。]

#proof[把复合算子按最后一层的下标展开，得到 $theta_m$ 等于对切割点集合求和的切片范数乘积之和；上述两侧估计由逐项比较得到，而 Lipschitz 界由对层数的归纳得到。]
