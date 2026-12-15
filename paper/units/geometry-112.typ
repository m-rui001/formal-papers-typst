== 凸体的位似覆盖、超立方体铺砌与内平行体

设 $E$ 为实向量空间，$K subset.eq E$，记 $K_(lambda,u)=u+lambda K$。

#definition[位似覆盖与覆盖泛函][
若 $lambda>0$，且 $K subset.eq union.big_(i=1)^m K_(lambda,u_i)$，称 $\{u_i\}$ 为 $(m,lambda)$-位似覆盖。定义
$ gamma_m(K) = op("inf") \{ lambda > 0 | exists u_1, dots, u_m, K subset.eq union.big_(i=1)^m (u_i + lambda K) \}. $
若 $K$ 可由至多 $m$ 个平移的 $op("int") K$ 覆盖，记满足此条件的最小 $m$ 为内覆盖数 $c(K)$。
]

#theorem[位似覆盖的维数下界][
设 $E$ 为 $n$ 维实赋范空间，$K$ 为全维凸体。则 $c(K) <= m$ 当且仅当 $gamma_m(K) < 1$，且 $c(K) >= n+1$。若 $m <= n$，任一 $(m,lambda)$-位似覆盖均满足 $lambda >= 1$，故 $gamma_m(K)=1$。此外，$gamma_m$ 在仿射等价下不变、随 $m$ 增大而不增，并在全维凸体上取到正值最小值。
]

平行多面体的内覆盖数为 $2^d$；Hadwiger 猜想断言 $bb(R)^d$ 中任意全维凸体满足 $c(K) <= 2^d$，等号仅对仿射平行多面体成立。对 $p != q$，令 $d_K(p,q)=2 "dist"(p,q) \/ L_K(q-p)$，其中 $L_K(q-p)$ 为 $K$ 中平行于 $q-p$ 的最长弦；若 $p,q in u+lambda K$，则 $frac(1, 2)d_K(p,q) <= lambda$。单位球给出欧氏距离，交叉多面体 $K^d=\{x in bb(R)^d | sum_i abs(x_i) <= 1\}$ 给出 $sum_i abs(p_i-q_i)$，其 $2d$ 个符号基向量以比例 $frac(d-1, d)$ 给出规范覆盖。

#theorem[Minkowski–Hajós 定理][
设 $n >= 1$。若 $bb(R)^n$ 由同一棱长 $r$ 的闭超立方体作格铺砌，则其中必有两个不同立方体共享一个完整的 $(n-1)$-维面；因此单边格铺砌不存在。等价地，若满秩矩阵 $B$ 对应的平移格与边长 $r$ 的闭立方体铺砌全空间，则某两个格点之差为 $plus.minus r e_i$。一维时结论对任意等长闭区间铺砌均成立。
]

单一棱长假设不可去：一维周期铺砌交替使用长度 $1$ 与 $2$ 的闭区间（周期 $3$），即为单边格铺砌；零维标准单位立方体铺砌则显示正维数假设的必要性。

#definition[内平行体][
对 $A subset.eq E$ 与 $t in bb(R)$，令
$ A_t = \{ x in E | overline(B)(x,t) subset.eq A \}, $
称 $A_t$ 为 $A$ 的内平行体；约定 $t<0$ 时 $A_t=E$。
]

内半径 $r(A)=op("sup")\{t >= 0 | A_t != emptyset\}$。对紧凸 $A$，$A_t != emptyset$ 当且仅当 $t <= r(A)$，且 $0 <= t < r(A)$ 时内部非空。内平行运算保持凸性，并在 $s,t >= 0$ 时满足迭代律 $(A_s)_t=A_(s+t)$；对包含关系与参数分别单调和反单调。若 $A$ 含中心为 $o$、半径为 $r$ 的闭球，则 $t in [0,r]$ 时 $(1-frac(t,r))A + frac(t,r)o subset.eq A_t$。这些性质构成 Minkowski 腐蚀演算。

#theorem[内平行余面积公式][
设 $A subset.eq bb(R)^n$ 为紧凸集，$n >= 1$。对 $0 <= t <= r(A)$，
$ "vol"(A_t) = integral_t^(r(A)) cal(H)^(n-1)(partial A_s) dif s, $
特别地取 $t=0$ 得总体积公式；当 $t>r(A)$ 时 $A_t$ 为空。该公式把体积分解为内平行体边界的 Hausdorff 测度积分。
]

若 $n >= 1$，欧氏 $lambda$-凸体是紧凸且内部非空、局部 $lambda$-凸的集合；具有非空内部的有限个半径 $1\/lambda$ 闭球之交为 $lambda$-凸多面体，两个此类闭球之交为 $lambda$-透镜。正位似把 $lambda$ 变为 $lambda\/c$，等距保持该类不变。

#theorem[透镜极值与反向等周不等式][
设 $n >= 2$，$lambda>0$。任一 $lambda$-凸体 $K subset.eq bb(R)^n$ 满足 $0<r(K) <= 1\/lambda$，且等号成立当且仅当 $K$ 是半径 $1\/lambda$ 的闭球。存在与 $K$ 同边界面积的 $lambda$-透镜 $L$；反向内半径比较以 $L$ 为等号情形，并且
$ "vol"(L) <= "vol"(K), $
等号当且仅当 $K$ 本身为透镜。
]

二维时，$lambda$-透镜由其内半径唯一确定，周长与面积有显式公式，例如
$ cal(H)^1(partial L) = frac(4,lambda) op("arccos")(1-lambda r(L)). $
Cauchy 周长满足平面 Steiner 公式；内平行周长为凹函数，Bonnesen 不等式为
$ "vol"(A) <= r P - pi r^2, quad "vol"(A) + pi (frac(P, 2 pi)-r)^2 <= frac(P^2, 4 pi). $
对平面凸体 $Omega$，Cheeger 常数由 Cheeger 半径 $t_*$ 唯一确定，$t_*$ 满足 $"vol"_2(Omega_(t_*))=pi t_*^2$，且 $h(Omega)=1\/t_*$；圆盘 $overline(B)(c,R)$ 给出 $h=2\/R$。此外，有限个等半径圆盘交集的 Cauchy 周长可由两两圆心距离表示；嵌套平面凸帽的补弧长度满足 $L(D')^2 >= L(D)^2+4 d_H(gamma_(D'),gamma_D)^2$，常数 $4$ 最佳且不存在正乘性弦长因子。
