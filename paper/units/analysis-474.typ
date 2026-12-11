== 对数容量与对数势

设 $A subset.eq bb(C)$ 非空有界。对 $n >= 1$，令 $t_n (A)$ 为所有 $n$ 次首一复系数多项式在 $A$ 上的一致模界 $sup_(z in A) abs(P(z))$ 的下确界。

#definition[Chebyshev 数与对数容量][称 $c(A) = inf_(n >= 1) t_n (A)^(1/n)$ 为 $A$ 的对数容量；空集与无界集上约定 $t_n$ 与 $c$ 均取值 $0$。]

#theorem[Fekete 极限定理][对有界集 $A$ 有 $t_(m+n) (A) <= t_m (A) t_n (A)$，且 $lim_(n -> infinity) t_n (A)^(1/n) = c(A)$。若 $K$ 非空紧，则存在 $n$ 次首一多项式在 $K$ 上处处满足 $abs(P(z)) <= t_n (K)$。]

#proof[次可乘性由两个极值多项式相乘得到，次可加引理给出极限存在且等于下确界；紧集上的达到性来自多项式系数空间上的紧性。]

容量对包含关系单调、对闭包不变，有限集的容量为零。若 $f$ 为 $L$-Lipschitz 映射，则 $c(f(A)) <= L c(A)$；对任意 $a, b in bb(C)$ 有 $c(a A + b) = abs(a) c(A)$。

#theorem[容量与直径和面积][对任意有界集 $A$，
$ sqrt(frac(op("vol")(A), pi)) <= c(A) <= frac(op("diam")(A), 2) $；
若 $A$ 连通，则 $c(A) >= frac(op("diam")(A), 4)$。]

#proof[面积下界由 Cauchy 变换的 Ahlfors–Beurling 估计 $abs(integral_A frac(dif w, w - z)) <= sqrt(frac(op("vol")(A), pi))$ 推出，直径界则借助外部共形映射在无穷远处的归一化。]

圆与闭圆盘的容量等于其半径，线段的容量等于其长度的四分之一，半轴为 $a_1, a_2$ 的椭圆的容量为 $(a_1 + a_2)/2$。闭圆盘使面积不等式取等，而线段面积为零、容量为正。容量趋于零的集合序列，其平面面积也趋于零。

对 Jordan 域 $D$，其闭包的容量等于外共形容量：外部共形映射 $Psi_D$ 满足 $Psi_D (z)/z -> 1/c(overline(D))$。若 $K$ 是 Jordan 域的闭包或非退化线段，则 $phi_K = c(K) Psi_K$ 是 $K$ 的补集到半径 $c(K)$ 的闭圆盘之补集的双全纯映射，且 $phi_K (z)/z -> 1$。其外 Green 势 $Phi_K$ 在 $K$ 上等于 $c(K)$，在 $K$ 外等于 $norm(phi_K (z))$；对半径 $r$ 的闭圆盘有 $Phi (z) = max(r, norm(z - z_0))$。

在此类 $K$ 上取 $S$ 个 Fejér 点 $zeta_1, dots, zeta_S$，其节点多项式 $Pi_S (z) = product_(k=1)^S (z - zeta_k)$ 满足 Walsh 定理：$norm(Pi_S (z))^(1/S)$ 在 $K$ 的补集的紧子集上一致收敛于 $Phi_K (z)$，在 $K$ 上其上极限不超过 $c(K)$。

#definition[对数势][设 $mu$ 为 $bb(C)$ 上紧支的有限 Borel 测度。其对数势为 $U^mu (z) = integral_(bb(C)) (-log norm(z - w)) dif mu(w)$，允许取值 $plus.minus infinity$；当 $mu({z}) = 0$ 且核可积时它与通常的积分一致。]

记 $mu_"arcsine"$ 为 $[-1, 1]$ 上的平衡反正弦测度，$mu_"unif"$ 为其上的归一化 Lebesgue 测度。则 $U^(mu_"arcsine") (z) = log 2 - log R(z)$，其中 $R(z) = s + sqrt(s^2 - 1)$，$s = (norm(z + 1) + norm(z - 1))/2$，在 $[-1, 1]$ 上该势恒为 $log 2$。均匀测度的势在全平面上连续，在 $[-1, 1]$ 上满足 $1 - log 2 <= U^(mu_"unif") <= 1$。

#theorem[下降原理与严格最小原理][设紧支有限 Borel 测度 $mu_i$ 弱收敛于 $mu$ 且 $z_i -> z$，则 $U_*^mu (z) <= op("liminf")_(i -> infinity) U_*^(mu_i) (z_i)$。若 $mu != nu$ 是实轴上紧支、等质量、势连续的有限测度，则 $U^nu - U^mu$ 在某处严格为正；若闭集 $F subset.eq bb(R)$ 为真子集，且 $nu(A) <= mu(A)$ 对一切 $A subset.eq bb(R) without F$ 的 Borel 集成立，则 $U^nu - U^mu$ 在 $bb(C) without F$ 上次调和，而 $U^mu - U^nu$ 在该区域上严格为正。]

#proof[正部对数核下半连续且非负，由 Fatou 引理得下降原理；势差在支集之外调和，在支集附近借助连续性与控制条件作次调和延拓，再结合无穷远处的渐近与 $bb(C) without F$ 的连通性。]

实轴上紧支的有限测度若被紧集上的 Lebesgue 测度的常数倍控制，则其势在全平面连续且 $-U^mu$ 次调和；互对数能量 $I(mu, nu) = integral U^nu dif mu$ 在此类测度上对称且严格正定。若首一节点多项式 $P_i$ 的次数为 $n_i$，节点测度弱收敛于 $mu$，则 $n_i^(-1) log norm(P_i)_([-1, 1]) -> -inf_(x in [-1, 1]) U_*^mu (x)$，且该下确界被取到。实节点上的 Banach 空间值 Lagrange 插值在 Bernstein 椭圆的紧子集上以指数速率弱星收敛，误差由围道积分给出。

最后考虑单位圆盘上的对数 Carleson 测度。记 $bb(D)$ 为开单位圆盘；对 $0 < ell <= 1$，开 Carleson 盒 $S^compose (a, ell) = lr(\{ z in bb(D) : norm(z) > 1 - ell, "arg" z in "arc"(a, ell) \})$。若存在常数 $C$ 使 $nu(S^compose (a, ell)) (log frac(e, ell))^alpha / ell^s <= C$ 对一切 $a$ 与 $ell$ 成立，则称 $nu$ 为 $(alpha, s)$-对数 Carleson 测度；若上确界随 $ell -> 0$ 趋于零，则称其消失。一维版本以 $[t, 1)$ 代替 Carleson 盒；$[0, 1)$ 上的 Lebesgue 测度满足 $(0, 1)$ 条件，但对任意 $alpha > 0$ 不满足 $(alpha, 1)$ 条件。

#theorem[对数 Carleson 测度的再生核刻画][设 $0 <= alpha$，$0 < s$，$0 < t$，$nu$ 为集中在 $bb(D)$ 上的有限 Borel 测度。则 $nu$ 是 $(alpha, s)$-对数 Carleson 测度，当且仅当
$ (log frac(e, 1 - norm(a)^2))^alpha integral_(bb(D)) frac((1 - norm(a)^2)^t, norm(1 - overline(a) z)^(s + t)) dif nu(z) <= C $
对 $a in bb(D)$ 一致成立；消失性等价于该量在 $norm(a) -> 1$ 时趋于 $0$。]

#proof[将再生核的模平方在 Carleson 盒上积分并作盒覆盖即可互相推出。]
