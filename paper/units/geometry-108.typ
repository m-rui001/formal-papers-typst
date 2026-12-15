== 环面几何、容忍 Tverberg 划分与切向微积分

#definition[格锥与反射格多面体][
设 $i : N arrow.r V$ 是有限秩整格到实向量空间的嵌入，$d = op("rank") N$。一个格锥 $sigma$ 由有限个本原格向量 $v_1, dots, v_m$ 的非负组合生成，其射线格与饱和锥格分别为
$ N_(sigma,"ray") = sum_(j=1)^m bb(Z) v_j, quad N_sigma = N inter op("span")_bb(R) sigma, $
重数为 $"mult"(sigma) = [N_sigma : N_(sigma,"ray")]$。射线线性无关时称 $sigma$ 单形；单形且重数为 $1$ 时称正则。有限个格锥若闭于面且任意两个之交为公共面，便组成环面扇；所有锥正则时称正则扇。对 $Delta subset V^*$，定义下极
$ Delta^° = lr(\{ y in V | forall x in Delta, -1 <= x(y) \}). $
若 $Delta$ 与 $Delta^°$ 都是格多面体且 $0 in op("int")(Delta)$，则称 $Delta$ 为反射格多面体。
]

#theorem[反射多面体的对偶性][
反射性在整格同构与 $"GL"_n(bb(Z))$ 作用下不变。若 $Delta$ 反射，则 $(Delta^°)^° = Delta$，且 $Delta^°$ 仍为反射格多面体。暴露面的对偶给出面格的反正序同构：对真暴露面 $F$，其对偶面是
$ F^* = lr(\{ y in Delta^° | forall x in F, x(y) = -1 \}), $
并且 $op("dim")_("aff") F + op("dim")_("aff") F^* + 1 = d$。反射多面体内部唯一的格点是原点，其对偶的所有顶点都是本原格向量。
]

#theorem[法扇、除子与二维扇恒等式][
对整格中的有限扇 $Phi$，环面不变素除子以射线 $rho$ 为指标，主除子由角色 $m$ 给出：$D_rho$ 的系数为 $m(u_rho)$。除子类群 $"Cl"(Phi)$ 是 $"Div"_T(Phi)$ 模主除子之商，Picard 群 $"Pic"(Phi)$ 是环面不变 Cartier 除子群模主除子之商，且自然映射 $"Pic"(Phi) arrow.r "Cl"(Phi)$ 为单射。有界整多面体的内法扇、反射多面体真面的支撑扇都是完备扇；Delzant 多面体的法扇正则，而奇异有理三角形的法扇虽单形却不正则。对二维光滑完备扇，记 $D_i^2$ 为第 $i$ 个不变素除子的自交数，Poonen–Rodriguez-Villegas 数 $12$ 恒等式为
$ sum_i (3 + D_i^2) = 12; $
扇为半 Fano 当且仅当所有 $D_i^2 >= -2$。
]

#theorem[Batyrev 镜像对偶][
设 $Delta$ 是秩 $d$ 格中的反射多面体，$ell(P)$ 表示格点计数，$ell^*$ 表示相对内部格点计数。Batyrev 的弦 Hodge 数由 $ell(Delta^°)$、$ell(Delta)$ 以及余维 $2$ 面的双对偶格点计数给出；取极把 $h^(1,1)$ 与 $h^(d-2,1)$ 互换：
$ h^(1,1)(Z_(Delta^°)) = h^(d-2,1)(Z_Delta), quad h^(d-2,1)(Z_(Delta^°)) = h^(1,1)(Z_Delta). $
这两个数在整格同构下不变。秩 $5$ 时，$h^(1,2)$ 由余维 $3$ 面的 $ell^*(Theta) ell^*(Theta^*)$ 求和给出，而
$ h^(2,2) = 44 + 4 h^(1,1) - 2 h^(1,2) + 4 h^(3,1), quad chi = 48 + 6 h^(1,1) - 6 h^(1,2) + 6 h^(3,1) $
也在取极下不变。
]

转向离散凸性。设 $X$ 是实向量空间 $E$ 中的有限点集，$r,t in bb(N)$。若两两不交的有限集 $A_1, dots, A_r$ 覆盖 $X$，并且对任意满足 $abs(Y) <= t$ 的 $Y subset X$ 都有
$ inter.big_(i=1)^r op("conv")(A_i without Y) != emptyset, $
则称 $A_1, dots, A_r$ 为 $X$ 的 $t$-容忍 $r$-划分。对所有可行 $t$ 取上确界得 $t(X,r)$；再令 $N(d,t,r)$ 为使每个至少 $N$ 点的 $X subset bb(R)^d$ 都有 $t$-容忍 $r$-划分的最小整数。带重指标的点族有同样定义，只需在删除至多 $t$ 个指标后取凸包。

#theorem[容忍 Tverberg 界的精确性][
设 $1 <= r$，$op("dim") E = d$。迭代 Tverberg 定理给出：若
$ abs(X) >= (t+1)((r-1)(d+1)+1), $
则 $X$ 容许 $t$-容忍 $r$-划分。若 $r$ 是素数幂，Soberón–Strausz 定理将上界改进为
$ N(d,t,r) <= (r-1)(t+1)(d+1)+1; $
对任意 $r >= 2$ 则有 $N(d,t,r) <= (2r-2)(t+1)(d+1)+1$。零容忍时上界精确：
$ N(d,0,r) = (r-1)(d+1)+1, $
而 $N(d,t,1) = t+1$。在直线上，Mulzer–Stein 定理与矩曲线反例给出
$ N(1,t,r) = r(t+2)-1 quad (r >= 1), $
并且对 $r >= 2$，最小容忍度为 $floor(frac(n+1,r)) - 2$。
]

最后讨论 $bb(R)^3$ 中曲面 $Gamma$ 上的切向微分算子。设 $n$ 为单位法向，$P = I - n times.o n$ 与 $Q = n times.o n$ 分别是切向、法向投影。对光滑 $u$ 与向量场 $v$，定义
$ nabla_Gamma u = P nabla u, quad nabla_Gamma^("dir") v = (nabla v)P, quad nabla_Gamma^("cov") v = P nabla_Gamma^("dir") v, $
并置 Weingarten 映射 $H = nabla_Gamma^("dir") n$、平均曲率 $kappa = op("tr") H$ 及散度 $op("div")_Gamma v = op("tr") nabla_Gamma^("dir") v$；张量散度按行施加。逐点有
$ op("div")_Gamma (f v) = (nabla_Gamma f) dot v + f op("div")_Gamma v, quad op("div")_Gamma Q = kappa n, quad op("div")_Gamma P = -kappa n. $

#theorem[曲面散度定理][
设 $Gamma$ 是 $bb(R)^3$ 中紧定向 $C^2$ 曲面，边界 $partial Gamma$ 分段光滑，$nu$ 为边界外余法向。对连续可微向量场 $v$，
$ integral_Gamma op("div")_Gamma v dif mu_Gamma = integral_(partial Gamma) v dot nu dif mu_(partial Gamma). $
更一般地，对切向二阶张量场 $A$，
$ integral_Gamma lr([ (op("div")_Gamma A) dot v + lr(chevron.l A, nabla_Gamma^("dir") v chevron.r)_bb(R) ]) dif mu_Gamma = integral_(partial Gamma) (A nu) dot v dif mu_(partial Gamma). $
当 $A$ 处处切向时，平均曲率项消失，且 $nabla_Gamma^("dir") v$ 可换为协变梯度。Weingarten 映射恒满足 $H^T = H$ 与 $H n = 0$；若 $phi$ 为 $C^2$ 水平集函数且 $nabla phi != 0$，则
$ H = frac(1, norm(nabla phi)) P (nabla^2 phi) P, $
而当 $phi$ 为带符号距离函数时 $H = nabla^2 phi$。
]

例如，由 $(1,0)$ 与 $(1,2)$ 生成的二次锥在标准格中重数为 $2$；$[-1,2]$ 不是反射区间，而超立方体与交叉多面体给出反射族的典型成员；球面的 Weingarten 映射为 $Q$、平均曲率为 $2$，平面的平均曲率为 $0$。
