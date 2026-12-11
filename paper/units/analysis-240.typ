== 容量、Schauder 估计与 p-拉普拉斯正则性

设 $X$ 为拓扑空间。取值于 $[0, infinity]$ 的集函数 $C$ 称为 Choquet 容量，若 $C(emptyset) = 0$，$C$ 单调，且沿递增集列取上确界连续、沿递减紧集列取下确界连续；满足 $C(A union B) <= C(A) + C(B)$ 时称次可加。以紧子集上的上确界定义内容量 $C_*(E)$，以开超集上的下确界定义外容量 $C^*(E)$，二者都等于 $C(E)$ 时称 $E$ 可容。次可加的 Choquet 容量可数次可加，即 $C(union.big_k E_k) <= sum_k C(E_k)$：先在开集上用单调性与连续性，再用外开正则化与紧逼近。称性质 $P$ 在 $S$ 上 $C$-准处处成立，若 $C(lr(\{ x in S | not P(x) \})) = 0$；可数个准处处成立的性质的合取仍准处处成立。变分 $(k, p)$-容量由核势不小于 $1$ 的可测函数的 $integral f^p dif nu$ 取下确界得到，相对 Sobolev $p$-容量则对 $integral_Omega norm(nabla phi)^p dif m$ 取下确界；零延拓给出对区域的反向单调性，可数个零容量集之并仍为零容量。

在可测集上取实值本性下确界、上确界与振幅。Liao 的下半连续正则化 $u_*(x)$ 是使 $u >= c$ 几乎处处成立于某个含于 $Omega$ 的球 $B(x, r)$ 的 $c$ 的上确界，上半连续正则化为 $u^* = -(-u)_*$。性质 $(cal(D))$ 由局部本性下有界与一个一致的“由测度下界推出逐点下界”的传播条件组成。

#theorem[Liao 半连续性定理][设 $Omega$ 开，$u$ 在 $Omega$ 上局部可积并满足性质 $(cal(D))$。则在 $u$ 的每个 Lebesgue 点 $x$ 处有 $u(x) = u_*(x)$，从而 $u_* = u$ 在 $Omega$ 上几乎处处成立；对 $-u$ 应用即得上半连续的对偶结论。]

#proof[在 Lebesgue 点处用球平均把 $u(x)$ 与本性下界比较，再用性质 $(cal(D))$ 把局部本性下界提升为逐点下界。]

开集上的连续函数处处等于其下半连续正则化，而 $norm(x - x_0)^(-1)$、阶梯函数与带收缩凹陷的有界可测函数都不满足性质 $(cal(D))$。

闭单位球上的 $C^(2, alpha)(overline(B)_1)$ 实现为闭 jet $(u, D u, D^2 u)$ 的 Banach 空间，边界上恒为零的函数构成闭子空间；范数有界序列有子列使函数、梯度与 Hessian 一致收敛，并有二阶导数插值不等式。每一边界点都有把上半空间映入球内的光滑拉平图及其逆。第零坐标反射给出奇延拓，把上半空间上边界为零的函数提升到 $W^(2,2)$，再由内部 Campanato 衰减得到边界 $C^(2, alpha)$ Schauder 估计：闭上半空间与 $B(0, 4R)$ 的交上零边值古典解的二阶导数 $C^(0, alpha)$ 范数被右端项控制，常系数一致椭圆算子同样成立。

回到闭单位球。设 $L u = sum_(i j) a_(i j) partial_i partial_j u + sum_i b_i partial_i u + c u$，系数属于 $C^(0, alpha)(overline(B)_1)$；当 $c <= 0$ 时最大值原理给出 $norm(u)_infinity$ 被 $norm(L u)_infinity$ 的常数倍控制。

#theorem[闭单位球上的 Dirichlet 定理][设 $0 < alpha < 1$，系数一致椭圆且 $c <= 0$。则存在只依赖于 $(n, alpha, lambda, M)$ 的常数 $C$，使 $norm(u)_(C^(2, alpha)(overline(B)_1)) <= C norm(L u)_(C^(0, alpha)(overline(B)_1))$ 对所有零边值的 $u$ 成立；并且 $L$ 是从零边值 $C^(2, alpha)$ 空间到 $C^(0, alpha)(overline(B)_1)$ 的连续线性同构，因而 $L u = f$ 有唯一解。]

#proof[先对拉普拉斯证明满射，再沿连续段 $t |-> (1 - t) Delta + t L$ 用一致先验估计与范数界的满射判据过渡到一般算子。]

设 $S_k(A)$ 是恒等式 $det(t I + A) = sum_(j=0)^N S_j(A) t^(N-j)$ 中 $t^(N-k)$ 的系数。Newton 变换由 $T_0(A) = I$ 与 $T_(m+1)(A) = S_(m+1)(A) I - T_m(A) A$ 递推，满足 $(I + s A) sum_(m=0)^(N-1) s^m T_m(A) = det(I + s A) I$ 与迹恒等式 $op("tr")(T_m(A) A) = (m + 1) S_(m+1)(A)$；对 $C^3$ 函数 $u$，$T_m(D^2 u)$ 的每一行与每一列都无散度。

#theorem[Gårding 双曲性与对偶锥刻画][设 $1 <= k <= N$，开锥 $Gamma_k$ 由满足 $S_j(A) > 0$（$1 <= j <= k$）的对称矩阵组成。若 $B in Gamma_k$ 而 $A$ 对称，则 $z |-> S_k(z B + A)$ 的所有复根都是实数；若 $A, B in Gamma_k$，则这些根严格为负。在闭锥上有 $op("tr")(T_(k-1)(B) A) >= 0$，且 $A in overline(Gamma)_k$ 当且仅当此不等式对所有 $B in Gamma_k$ 成立。]

闭锥对加法与非负数乘封闭，$S_j$ 在其上单调；对 $A in overline(Gamma)_k$ 与 $m < k$，$T_m(A)$ 半正定。

设 $M$ 为紧致黎曼流形。$W^(1,p)(M)$ 由弱梯度刻画：$u in L^p$、$norm(g) in L^p$，且 $(u, g)$ 属于古典梯度图在 $L^p times L^p$ 中的闭包；这一性质对几乎处处相等与线性运算封闭，紧致连通流形上零能量蕴含 $u$ 几乎处处为常数。弱 Neumann $p$-拉普拉斯特征对 $(u, g)$ 是指对所有测试函数成立 $integral chevron.l Phi_p(g), g_phi chevron.r dif V = lambda integral Phi_p(u) phi dif V$，其中 $Phi_p(s) = abs(s)^(p-2) s$。第一正特征值是 Rayleigh 商 $integral norm(g)^p dif V \/ integral abs(u)^p dif V$ 在零符号幂平均锥上的下确界；特征对满足能量恒等式，非常数 $C^1$ 特征对的特征值严格为正。

对称正定算子 $T$ 的度量 $p$-拉普拉斯通量为 $chevron.l T xi, xi chevron.r^((p-2)/2) T xi$，其导数一致椭圆。差商估计给出方向导数属于局部 $H^1$，线性化变分方程再经 Schauder 估计升级为内部的 $C^(2, alpha)$ 与半空间上的 $C^2$ 正则性。

#theorem[度量 p-拉普拉斯方程的局部正则性][设 $1 < p < infinity$，$u$ 是球 $B_R(x_0)$ 上方程 $-div(rho(x) A_(G(x))(nabla u)) = f(x)$ 的弱 $W^(1,p)$ 解，其中 $rho$ 有界、正且 Lipschitz，$G$ 一致椭圆、对称且 Lipschitz，$f$ 有界可测。则存在只依赖于 $n$、$p$ 与结构常数的 $alpha in (0, 1)$，使 $u$ 在 $B_(R\/2)(x_0)$ 上与一个 $C^(1, alpha)$ 函数几乎处处相等。]

#proof[冻结系数替代与能量极小性给出超量的单球衰减，迭代得到 Campanato 衰减，再把积分衰减提升为梯度的 Hölder 连续性。]

Moser 迭代与负幂 Caccioppoli 估计给出弱 $p$-调和函数的定量梯度界，径向椭圆权的变分理论与光滑逼近把这些估计传给弱解。无边界光滑黎曼流形上的 $C^1$ 弱解 $-Delta_p v = h(v)$ 经坐标拉回后同样具有局部 $C^(1, alpha)$ 与内部 $C^2$ 正则性。
