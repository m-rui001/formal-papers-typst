== 外域径向 Hardy 不等式、Stokeslet 与平移球

设 $0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$。外域的径向 Hardy 不等式在维数上呈现二分：高维时是带代数权的最佳常数不等式，平面时则退化为对数权不等式。

#theorem[径向外域 Hardy 不等式][
设 $d >= 3$，$0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$ 满足 $w(R_1) = 0$。则
$ integral_(R_1)^(R_2) w(r)^2 r^(d-3) dif r <= 4 / (d - 2)^2 integral_(R_1)^(R_2) w'(r)^2 r^(d-1) dif r , $
且常数 $4 / (d - 2)^2$ 最佳。端点条件换成 $w(R_1) = w(R_2) = 0$ 的双侧消失形式以及整体 $C^1$ 假设下的相应变体同样成立。
]
#proof[对 $w(r) r^(-(d-2)/2)$ 求导并在区间上作 Cauchy–Schwarz 估计，端点条件使边界项消失；最佳性由在 $R_1$ 附近逼近幂函数 $r^(-(d-2)/2)$ 的截断序列给出。]

平面情形的临界权由对数给出。设 $0 < R_0 < R_1 < R_2$，$w in C^1([R_1, R_2]; bb(R))$ 满足 $w(R_2) = 0$，则权为 $r^(-2) log(r / R_0)^(-2)$ 的对数 Hardy 不等式成立，双侧消失的变体亦然。关键的对象是径向对数调和容量剖面
$ eta_(R_1, R_2)(r) = log(r / R_1) / log(R_2 / R_1) , $
它在 $r = R_1$ 与 $r = R_2$ 处分别取值 $0$ 与 $1$，其径向 Dirichlet 积分可以精确求出：
$ integral_(R_1)^(R_2) eta'_(R_1, R_2)(r)^2 r dif r = 1 / log(R_2 / R_1) . $
因此固定 $R_1$ 时该积分随 $R_2 -> infinity$ 而趋于 $0$。这正是二维外域的二分：带对数权的 Hardy 不等式成立，而不加权的 $r^(-1)$ 型不等式不存在与 $R_2$ 无关的一致常数。

转向定常粘性流。设 $E$ 为有限维实内积空间，$nu > 0$ 为粘性系数。Stokes 动量残差为 $- nu Delta u(x) + nabla p(x)$，带常漂移 $U$ 的 Oseen 残差为 $- nu Delta u(x) + D u(x)(U) + nabla p(x)$。称 $(u, p)$ 是区域 $Omega$ 上外力 $f$ 的经典解，若 $u in C^2(Omega)$、$p$ 在 $Omega$ 上可微、$op("div") u = 0$，且残差等于 $f$；$f = 0$ 时称为齐次解。残差的代数演算（零漂移时 Oseen 化为 Stokes、解的叠加、压力规范的无关性）直接由定义得到，调和势流 $u = nabla phi$ 配以适当压力给出齐次解。对紧支集的 $C^2$ 无散场 $u$ 与 $C^1$ 压力 $p$，漂移对流项与压力梯度项在 $L^2$ 中都与 $u$ 正交：
$ integral_E lr(chevron.l D u(x)(U), u(x) chevron.r) dif mu(x) = 0 , quad integral_E lr(chevron.l nabla p(x), u(x) chevron.r) dif mu(x) = 0 . $
把方程与 $u$ 作内积即得 Oseen 与 Stokes 的精确能量耗散恒等式：耗散积分 $nu integral_E norm(D u(x))^2 dif mu(x)$ 等于外力功率 $integral_E lr(chevron.l f(x), u(x) chevron.r) dif mu(x)$。作为推论，全空间上紧支集的经典齐次 Oseen 解与 Stokes 解恒为零。

#definition[Stokeslet 基本解][
设 $sigma_d$ 为 $bb(R)^d$ 中单位球面的面积，$nu > 0$，$F in bb(R)^d$。当 $d >= 3$ 时，
$ cal(U)^("St")_(d, nu)(F)(x) = 1 / (2 (d - 2) sigma_d nu) ( norm(x)^(2 - d) F + (d - 2) norm(x)^(-d) lr(chevron.l x, F chevron.r) x ) ; $
当 $d = 2$ 时，
$ cal(U)^("St")_(2, nu)(F)(x) = 1 / (4 pi nu) ( - log norm(x) F + norm(x)^(-2) lr(chevron.l x, F chevron.r) x ) . $
两者均配以偶极压力场
$ cal(P)^("St")_d(F)(x) = lr(chevron.l x, F chevron.r) / (sigma_d norm(x)^d) , quad x != 0 . $
]

#theorem[Stokeslet 的方程与远场行为][
设 $nu > 0$。对 $d >= 3$ 与任意 $F in bb(R)^d$，$(cal(U)^("St")_(d, nu)(F), cal(P)^("St")_d(F))$ 是 $bb(R)^d without \{0\}$ 上的经典齐次 Stokes 解，速度场在原点之外光滑、无散，并满足双侧最佳范数估计与 $norm(cal(U)^("St")_(d, nu)(F)(x)) -> 0$（$norm(x) -> infinity$）。在 $d = 2$ 时同样得到齐次 Stokes 解，但对数伸缩给出
$ cal(U)^("St")_(2, nu)(F)(lambda x) = cal(U)^("St")_(2, nu)(F)(x) - (log lambda) / (4 pi nu) F , $
故当 $F != 0$ 时 $norm(cal(U)^("St")_(2, nu)(F)(x)) -> infinity$（$norm(x) -> infinity$）。
]
#proof[无散性与方程由直接的微分计算验证；$d >= 3$ 时的衰减与范数估计由 $norm(x)^(2-d)$ 的齐次性得到，平面情形的发散则由对数伸缩公式令 $lambda -> infinity$ 得到。]

最后考虑三维球的外域绕流。牛顿应力算子为 $cal(T)_nu(u, p)(x) = - p(x) upright("id")_E + nu (D u(x) + D u(x)^*)$，它关于内积是对称的。

#theorem[Stokes 平移球][
设 $a > 0$，$nu > 0$，$U in bb(R)^3$。Stokes 的平移球流为
$ u^("sph")_(a, U)(x) = (1 - (3 a) / (4 norm(x)) - a^3 / (4 norm(x)^3)) U - (3 a) / (4 norm(x)^3) (1 - a^2 / norm(x)^2) lr(chevron.l x, U chevron.r) x , $
$ p^("sph")_(a, nu, U)(x) = - (3 nu a) / (2 norm(x)^3) lr(chevron.l x, U chevron.r) . $
则 $(u^("sph")_(a, U), p^("sph")_(a, nu, U))$ 是 $bb(R)^3 without \{0\}$ 上的经典齐次 Stokes 解，在球面 $norm(x) = a$ 上速度恒为零（无滑移），且 $u^("sph")_(a, U)(x) -> U$、$p^("sph")_(a, nu, U)(x) -> 0$（$norm(x) -> infinity$）。速度可分解为点力 $6 pi nu a U$ 的三维 Stokeslet 与一个无旋偶极场之叠加，压力恰为该点力的 Stokeslet 偶极压力的相反数。在球面上应力给出常值面力 $(3 nu) / (2 a) U$，对其积分即得总阻力 $6 pi nu a U$。
]
#proof[分解式把解化为 Stokeslet 与无旋偶极场，后者由调和势流给出齐次解；无滑移与远场条件由代数计算验证，面力的常值性由把应力作用在外法向 $a^(-1) x$ 上得到，阻力公式再由球面积分得出。]

#theorem[外域 Stokes Liouville 定理与平移球的唯一性][
设 $a > 0$，$nu > 0$。若 $(w, q)$ 是 $\{ x in bb(R)^3 | norm(x) > a \}$ 上的经典齐次 Stokes 解，延拓为闭外域上的 $C^1$ 场，在球面上取零且在无穷远处趋于零，则 $w$ 恒为零。因此在满足无滑移边界条件与远场条件 $u -> U$ 的外域经典齐次 Stokes 流中，Stokes 平移球速度场是唯一的。
]
#proof[三维的球面通量—环域散度恒等式把环域上的能量积分化为两个球面上的边界项，边界与远场条件使它们消失，于是 $w$ 的 Dirichlet 积分为零，从而 $w$ 为常数并由远场条件为零；唯一性由与平移球解作差得到。]
