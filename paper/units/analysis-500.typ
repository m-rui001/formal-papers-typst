== 梯度依赖的 Monge–Ampère 方程的内正则性

设 $Omega subset bb(R)^n$ 为开集。对凸函数 $u : Omega -> bb(R)$，记 $M(u)$ 为其 Monge–Ampère 测度；当 $u$ 二阶可微时，$M(u) = op("det")(D^2 u) dif x$。本节研究右端为正的 Monge–Ampère 方程的内正则性：先在常右端情形建立 Pogorelov 与 Calabi 先验估计，再经 Caffarelli 的二进扰动得到二阶 Hölder 正则性，最后用 Schauder 型自举把解提升为光滑的。

#definition[局部 $C^(k,alpha)$ 凸解][
设 $k >= 2$，$0 < alpha <= 1$。称 $u$ 在 $Omega$ 上局部 $C^(k,alpha)$，若 $u in C^k(Omega)$ 且其 $k$ 阶导数在每个紧子集上满足 $alpha$-Hölder 条件；若 $D^2 u$ 处处正定，则称 $u$ 严格凸。
]

先看常右端情形。设 $U subset W subset bb(R)^n$ 为开集，$U$ 有界且 $overline(U) subset W$，光滑函数 $v$ 在 $W$ 上满足 $op("det")(D^2 v) = 1$，并在 $U$ 上为负、在 $partial U$ 上为零。

#theorem[常右端的 Pogorelov 内 $C^2$ 估计][
在上述假设下，$v$ 的二阶导数在 $U$ 内部被 $sup_U abs(v)$ 与到边界 $partial U$ 的距离控制；特别地，对每个紧子集 $K subset U$ 有只依赖于 $n$ 与 $K$ 的一致 $C^2$ 估计。
]

#proof[
对 $log op("det")(D^2 v)$ 沿任一方向求二阶导，并代入 $op("det")(D^2 v) = 1$ 化简，得到关于三阶导数的椭圆型不等式；再对截断函数加权的二阶导数平方应用极大值原理。
]

Calabi 的三阶估计是同一思想的延伸：存在一致常数 $rho_0 in (0, 1/4]$、$delta_0 > 0$ 与 $C_3 >= 0$，使单位球上满足常行列式方程的光滑凸解，只要其函数值与梯度满足由 $delta_0$ 给出的小性条件，就在半径 $rho_0$ 的同心球上满足 $norm(D^3 u) <= C_3$。这两条估计提供了扰动论证所需的光滑模型。

扰动论证还需要若干定量工具。二次缩放把解拉回单位球并保持方程的形式；有界二次多项式的系数估计与沿射线的三阶 Taylor 余项估计给出缩放解同二次逼近之间的定量比较。若两个连续非负密度在球上给出相同的测度，则它们在球心取值相同；而梯度的 $alpha$-Hölder 连续性，在二阶导数可微处可原样转移到二阶导数本身。

#proposition[光滑常行列式逼近][
设 $u_r$ 是单位球上的缩放解，满足 $(1 - eta) c <= op("det")(D^2 u_r) <= (1 + eta) c$，其中 $eta$ 充分小。则存在单位球上的光滑严格凸函数 $w$，满足 $op("det")(D^2 w) = c$，且 Aleksandrov 比较原理给出 $abs(w(y) - u_r(y))$ 被 $eta$ 与 $c$ 的负幂控制。
]

#proof[
先作二次缩放并对边值磨光，再用 Aleksandrov 极大值原理把 Dirichlet 问题化为常右端的严格凸解；所得解的光滑性与比较界由 Calabi 估计和常行列式 Dirichlet 解的连续性给出。
]

现在设 $u : bb(R)^n -> bb(R)$ 全局凸且 $C^1$，梯度全局 $L$-Lipschitz，即 $u in C^(1,1)$；右端 $f$ 局部 Lipschitz 且有正下界。

#theorem[内 $C^(2, 1/4)$ 正则性][
若 $M(u) = f dif x$，则 $u$ 在 $Omega$ 的紧子集上局部 $C^(2, 1/4)$，其 Hessian 正定，并且方程 $op("det")(D^2 u) = f$ 在每一点成立。
]

#proof[
二进缩放把局部问题化为常行列式情形，用上述光滑逼近与 Aleksandrov 比较逐次改进解与二次多项式之间的偏差；偏差按几何级数衰减，Campanato 迭代遂给出二阶导数的 $1/4$-Hölder 估计。严格凸性由二阶导数的正下界推出，方程逐点成立则由 $M(u)$ 与 $op("det")(D^2 u) dif x$ 作为测度相等得到。
]

作为定量副产物，若全局凸的 $C^(1,1)$ 函数 $u$ 的 Monge–Ampère 测度在某个凸区域上控制 $lambda_0 dif x$，则 $u$ 在该区域上满足定量的二次下界，其常数只依赖于 $n$、$L$、$lambda_0$ 与区域的几何量。

最后考虑右端依赖梯度的指数型方程。

#theorem[内 $C^infinity$ 自举][
设 $u$ 在 $Omega$ 上局部 $C^(2,alpha)$，$0 < alpha < 1$，$D^2 u$ 处处正定，并满足 $op("det")(D^2 u) = exp(g(x, nabla u))$，其中 $g$ 光滑。则 $u$ 在 $Omega$ 内局部 $C^infinity$。
]

#proof[
由 $u in C^(2,alpha)$ 知右端局部 $C^(1,alpha)$，常右端的 Schauder 型估计遂给出 $u in C^(3,alpha)$。局部 $C^(k,alpha)$ 映射与光滑标量函数复合仍局部 $C^(k,alpha)$，故右端的正则性随 $u$ 同步提高，逐阶归纳即得光滑性。
]
