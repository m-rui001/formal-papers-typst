== 扭转刚度、转移上同调与加权 Robin–Steklov 谱

设 $Omega subset.eq bb(R)^d$ 为有界开集，$d >= 1$，$W_0^{1,2}(Omega)$ 为零迹 Sobolev 空间。Saint-Venant 扭转泛函为 $J_Omega(psi) = 2 integral_Omega psi dif x - integral_Omega norm(nabla psi)^2 dif x$。

#definition[扭转刚度与扭转应力函数][扭转刚度定义为 $T(Omega) = 4 sup_(psi in W_0^{1,2}(Omega)) J_Omega(psi)$。称 $u in W_0^{1,2}(Omega)$ 为弱扭转应力函数，若对每个 $v in W_0^{1,2}(Omega)$ 都有 $integral_Omega chevron.l nabla u, nabla v chevron.r dif x = integral_Omega v dif x$，即 $-Delta u = 1$ 在零迹条件下的弱解。]

#theorem[存在唯一性与变分公式][弱扭转应力函数 $u_Omega$ 存在且唯一，且 $u_Omega >= 0$ 几乎处处；成立 $T(Omega) = 4 integral_Omega u_Omega dif x = 4 integral_Omega norm(nabla u_Omega)^2 dif x$，并且对每个 $psi in W_0^{1,2}(Omega)$ 有 $J_Omega(psi) = integral_Omega u_Omega dif x - integral_Omega norm(nabla (psi - u_Omega))^2 dif x$。]

#proof[由 Poincaré 不等式与 Lax–Milgram 定理得到存在唯一性；配方恒等式给出变分公式，取 $psi = u_Omega$ 即得能量恒等式，非负性由截断或极小性得到。]

由此，$T$ 非负，在非空有界开集上严格为正，关于包含关系单调，对平移与刚体运动不变，在伸缩 $Omega mapsto r Omega$ 下按 $r^(d+2)$ 缩放，并对不交并可加。球上 $u_(B(x_0, R))(x) = (R^2 - norm(x - x_0)^2) / (2d)$ 几乎处处，$T(B(x_0, R)) = 4 abs(B(0, 1)) R^(d+2) / (d (d + 2))$；坐标轴椭球 $E_a$ 上应力函数是 $1 - sum_i (x_i / a_i)^2$ 的常数倍，刚度为 $4 abs(B(0, 1)) / (d + 2) product_i a_i (sum_i a_i^(-2))^(-1)$。若 $Omega = G without union.big_i overline(H_i)$ 是有界 Lipschitz 多连通区域，则容许空间取为在每个洞上几乎处处为常数的函数，它在 $W_0^{1,2}(G)$ 中闭，极小元仍存在唯一，所得刚度不超过外域刚度的四分之一。对同心圆环可得径向显式解，其刚度为 $(abs(B(0, 1)) / (d (d + 2))) (r_2^(d+2) - r_1^(d+2))$，平面情形即 $(abs(B(0, r_2))^2 - abs(B(0, r_1))^2) / (8 pi)$。

#proposition[边界距离矩比较][设 $delta_Omega(x)$ 为 $x in Omega$ 到边界的距离，$I_2(Omega) = integral_Omega delta_Omega(x)^2 dif x$。则 $I_2(Omega) <= T(Omega)$，且 $(2 / d) I_2(Omega) <= T(Omega)$；进一步有抛物障碍 $delta_Omega(x)^2 / (2d) <= u_Omega(x)$ 几乎处处。]

#proof[对任意满足 $phi(0) = 0$ 的 Lipschitz 剖面，$phi compose delta_Omega$ 属于 $W_0^{1,2}(Omega)$；代入变分下界并作适当选取与极限即得两式，障碍由比较原理给出。]

球上 $T = (2 (d + 1) / d) I_2$，故常数 $2 / d$ 严格次优。

#theorem[Pólya–Saint-Venant 不等式及其定量形式][设 $Omega^*$ 为与 $Omega$ 等测度的球，$d >= 2$。则 $T(Omega) <= T(Omega^*) = 4 abs(B(0, 1))^(-2 / d) abs(Omega)^((d + 2) / d) / (d (d + 2))$，且存在仅依赖于 $d$ 的常数 $C > 0$，使 $T(Omega^*) - T(Omega) >= C abs(Omega)^((d + 2) / d) alpha(Omega)^2$，其中 $alpha(Omega)$ 为 Fraenkel 不对称度；等号 $T(Omega) = T(Omega^*)$ 成立当且仅当 $Omega$ 几乎处处等于一个球。]

#proof[下界由比较对称化后的试验函数得到；定量部分把差值估计为不对称度的二次型，等号情形随即由定量不等式推出。]

一维中穿孔区间 $(-1, 0) union (0, 1)$ 表明不对称度为零并不迫使等号；平面单位面积椭圆族给出二次阶的尖锐性，指数 $p < 2$ 时不存在一致的常数。凸区域若位于宽度为 $w$ 的板内，则 $T(Omega) / 4 <= w^2 abs(Omega) / 12$；平面上去掉有限个点不改变刚度。

设 $A : bb(R) -> "SL"(2, bb(C))$ 连续且以 $1$ 为周期，$alpha in bb(R)$。记 $A_n(alpha, x) = product_(j=0)^(n-1) A(x + j alpha)$，并定义 $L(alpha, A) = inf_(n >= 1) 1 / n integral_0^1 op("log") norm(A_n(alpha, x)) dif x$。由次可加性，该下确界是极限且非负；范数的指数增长 $norm(A_n) >= C e^(gamma n)$ 蕴含 $L >= gamma$，故一致双曲时 $L > 0$。若 $A$ 在水平带 $S_(delta_0) = lr(\{ z in bb(C) | abs(op("Im") z) < delta_0 \})$ 上全纯且以 $1$ 为周期，令 $A_epsilon(x) = A(x + i epsilon)$，并定义加速 $omega(alpha, A_epsilon) = 1 / (2 pi) lim_(h -> 0^+) (L(alpha, A_(epsilon + h)) - L(alpha, A_epsilon)) / h$。

#theorem[凸性、反射对称与 Avila 三歧][函数 $epsilon mapsto L(alpha, A_epsilon)$ 在 $(-delta_0, delta_0)$ 上凸且连续，右导数 $omega(alpha, A_epsilon)$ 处处存在并关于 $epsilon$ 单调。若 $A(overline(z)) = overline(A(z))$，则 $L(alpha, A_(-epsilon)) = L(alpha, A_epsilon)$，从而 $L(alpha, A_0)$ 是最小值；此时若实切片上的上同调不是一致双曲的，则它恰属于亚临界、临界、超临界三种情形之一。]

#proof[全纯迭代的圆平均给出次调和估计，由此得到凸性与连续性；反射对称由 Schwarz 反射原理从实切片条件推出；加速的单调性是凸函数右导数的单调性，三歧则由最小值与凸性分类得到。]

有界 Lipschitz 区域为上述问题提供几何框架：其边界的闭 $epsilon$-加厚体积为 $O(epsilon)$，内、外领口的体积同为 $O(epsilon)$，而单位球的内领口体积恰为 $(1 - (1 - epsilon)^d) abs(B(0, 1))$，线性阶不可改进。同一几何下，边界迹算子 $gamma_Omega : W^(1,q)(Omega) -> L^q(partial Omega)$ 连续且紧、值域稠密，其核正是 $W_0^(1,q)(Omega)$。

#theorem[加权 Robin–Steklov 谱与变分对偶][设 $Omega subset.eq bb(R)^m$ 为非空有界 Lipschitz 区域，权 $w$ 在 $overline(Omega)$ 上连续且严格为正。则对每个 $alpha in bb(R)$，加权 Robin 问题具有离散谱：存在 $L^2(Omega; w dif x)$ 的可数正交基由特征函数组成，第一特征值 $lambda_(1, alpha)$ 是 Rayleigh 商的下确界，第二特征值 $lambda_(2, alpha)$ 由 Courant–Fischer 极小极大刻画，并可由与第一特征函数正交的函数达到。记 $sigma_1$ 为第一非零加权 Steklov 特征值；若 $Omega$ 连通，则对任意 $beta in bb(R)$ 有 $lambda_(2, -beta) <= 0 <=> sigma_1 <= beta$，特别地 $lambda_(2, -sigma_1) = 0$ 且 $sigma_1 > 0$。]

#proof[由加权 Sobolev 空间中的紧嵌入与 Riesz 表示得到谱分解；Steklov 商在零边界平均的函数上的下确界，与 Robin 二次型的符号通过变分对偶相互转化。]
