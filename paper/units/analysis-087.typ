== 凸多面体上的边界面分析、Sobolev 正则性与卷积光滑化

设 $F$ 为有限维实 Hilbert 空间，$n = op("dim") F$。给定有限指标集 $I$、单位向量族 $(nu_i)_(i in I)$ 与实数族 $(c_i)_(i in I)$，由严格半空间不等式切出的开多面体记作 $ Omega = lr(\{ x in F | forall i in I, lr(chevron.l x, nu_i chevron.r) < c_i \}) $。它开且凸；非空时其闭包由把 $<$ 换成 $<=$ 得到的闭多面体给出。记 $Gamma_i$ 为边界与超平面 $lr(\{ x | lr(chevron.l x, nu_i chevron.r) = c_i \})$ 之交，称为第 $i$ 个面；只在一个不等式上取等号的边界点构成开面，任意两个面的交构成脊，边界恰为各开面与脊轨迹的无交并。

#theorem[凸域的定量 Lipschitz 定理][若开凸集 $Omega subset F$ 满足 $B(x_0, r) subset Omega subset B(x_0, R)$，其中 $0 < r$，则对每个 $eta in (0, 1)$，$Omega$ 是 Lipschitz 域，Lipschitz 常数可取 $L_eta = (1 + eta) R / ((1 - eta) r)$；特别地可取 $3 R / r$，而任意 $L > R / r$ 都可作为常数。]

#proof[把边界局部写成凸函数的图，用内切球与外接球控制该函数在切向上的斜率。]

只要 $F$ 与 $bb(R) times E$ 等距同构，任意开凸集（不必有界）都是 Lipschitz 域。法向两两不同时，两个不平行超平面之交是 $n - 1$ 维 Hausdorff 测度零集，故脊轨迹是零测集，每个开面在所属的闭面中占满 $(n - 1)$ 维测度。开单位立方体有 $2n$ 个面，每面面积为 $1$；平面 L 形域虽非凸，仍是 Lipschitz 域。

对 $C^3$ 函数 $u$ 记 Bochner–Reilly 向量场 $cal(B)_u = Delta u gradient u - D(gradient u) gradient u$，逐点有 $op("div") cal(B)_u = (Delta u)^2 - norm(D(gradient u))_"HS"^2$；在平直超平面附近，若 $u$ 沿切向为常数或法向导数为零，它的法向分量消失。Rellich 向量场 $cal(R)_(u, x_0) = lr(chevron.l x - x_0, gradient u chevron.r) gradient u - (1/2) norm(gradient u)^2 (x - x_0)$ 的散度为 $lr(chevron.l x - x_0, gradient u chevron.r) Delta u - (n - 2)/2 norm(gradient u)^2$。

#theorem[逐面 Gauss–Green 公式][设法向两两不同。对紧支 $C^1$ 向量场 $Phi$，
$ integral_Omega op("div") Phi(x) dif x = sum_(i in I) integral_(Gamma_i) lr(chevron.l Phi(x), nu_i chevron.r) dif cal(H)^(n-1)(x) $。
若 $Omega$ 有界，则此式对任意 $C^1$ 向量场成立，边界面积等于各面面积之和且有限。]

#proof[在每个开面附近把多面体局部化为半空间并用平直边界上的散度定理，再用单位分解拼合；脊是零测集，不产生贡献。]

#corollary[Rellich–Pohozaev 恒等式][设 $Omega$ 为有界开凸多面体，$u in C^2(F)$ 在每个面 $Gamma_i$ 上为零。则
$ integral_Omega lr(chevron.l x - x_0, gradient u(x) chevron.r) Delta u(x) dif x - (n - 2)/2 integral_Omega norm(gradient u(x))^2 dif x = 1/2 sum_(i in I) (c_i - lr(chevron.l x_0, nu_i chevron.r)) integral_(Gamma_i) norm(gradient u(x))^2 dif cal(H)^(n-1)(x) $。
若锚点 $x_0$ 属于闭多面体，右端非负。]

把梯度场代入逐面公式即得 Green 第一恒等式。设 $1 <= p <= infinity$：有界开凸多面体上有连续线性延拓算子 $cal(E) : W^(1,p)(Omega) -> W^(1,p)(F)$，$p < infinity$ 时直到边界的光滑函数在 $W^(1,p)(Omega)$ 中稠密，值嵌入 $W^(1,p)(Omega) -> L^p(Omega)$ 紧；当 $1 <= p < n$ 时有临界嵌入 $W^(1,p)(Omega) arrow.r.hook L^(p^*)(Omega)$，次临界指数时嵌入仍紧，而 $n < q < infinity$ 时有 Morrey 嵌入 $W^(1,q)(Omega) arrow.r.hook C^(0, 1 - n/q)(overline(Omega))$。

#theorem[多面体迹与零迹刻画][设 $Omega$ 为有界开凸多面体，$1 <= p < infinity$。存在连续线性算子 $T_(partial Omega) : W^(1,p)(Omega) -> L^p(partial Omega, cal(H)^(n-1))$，它在 $overline(Omega)$ 上连续的函数上与边界值一致，并由此唯一确定；限制到 $Gamma_i$ 得到面迹 $T_i$。并且 $u in W_0^(1,p)(Omega)$ 当且仅当对所有 $i$ 有 $T_i u = 0$。]

#proof[延拓与稠密性把 Lipschitz 域上的迹理论搬到多面体，唯一性由光滑函数的稠密性得到，零迹刻画由分部积分公式给出。]

多面体上还成立 Grisvard 的 $L^2$ Hessian–Laplacian 恒等式：在各面上为零的 $C^2$ 函数满足 $integral_Omega norm(D^2 u)_"HS"^2 dif x = integral_Omega (Delta u)^2 dif x$，远离脊轨迹时直到开面的局部 $H^2$ 椭圆正则性成立；在正交盒 $Q = product_m (a_m, b_m)$ 上这一等式整体成立，弱 Dirichlet 问题的解唯一且属于 $W^(2,2)(Q)$。复值情形给出复 Green 恒等式、阻抗边界条件下的 Helmholtz 型变分形式与 $k$-移位 Gårding 不等式。

光滑化方面，McShane–Whitney 包络 $E_(kappa, alpha) u(x) = sup_(y in S) (u(y) - kappa d(x, y)^alpha)$ 在整个空间上是 $(kappa, alpha)$-Hölder 的，截断到 $[-M, M]$ 后仍如此。记 $phi_delta(x) = delta^(-n) phi(x / delta)$，$u^delta = u * phi_delta$。

#lemma[径向磨光的定量估计][设 $phi in C^2(E)$ 支撑在单位球内且 $integral phi = 1$，$C_j(phi) = integral norm(D^j phi)$。若 $u$ 在闭球 $overline(B)_delta(x)$ 上是 $(kappa, alpha)$-Hölder 的，则 $abs(u^delta(x) - u(x)) <= kappa delta^alpha$，$norm(D u^delta(x)) <= C_1(phi) kappa delta^(alpha - 1)$，且当 $A >= C_2(phi) / 2$ 时，$z mapsto u^delta(z) + A kappa delta^(alpha - 2) norm(z)^2$ 在 $x$ 处的二阶导数半正定。]

#proof[把 $u(x - y) - u(x)$ 代入中心化的导数表示，再用伸缩核的质量守恒与导数的 $L^1$ 常数。]

由此得到边界到整体的 Hölder 等价：在有界开集上（$0 < alpha < 1$），$u$ 在 $overline(Omega)$ 上整体 $alpha$-Hölder、内部磨光误差为 $O(delta^alpha)$、闭球上确界差为 $O(delta^alpha)$ 三者互相等价。半空间磨光核 $K((t, y), w) = t^(-d) rho(t^(-1)(y - w))$ 把 $L^2$ 边界数据磨光成半空间上的 $C^1$ 函数，对 $alpha$-Hölder 边界数据满足 $norm(D^j) <= C_j t^(alpha - j)$，$j = 1, 2, 3$。一维时，局部绝对连续函数与光滑核的卷积可交换求导，$(phi * u)' = phi * u'$，并在带权 $L^r(omega dif x)$ 中收敛；上确界范数下的乘积磨光以速率 $K sigma$ 逼近 $K$-Lipschitz 函数，并保持逐坐标单调性、置换不变性与常数平移等变性。

#theorem[Titchmarsh 卷积定理][设 $T > 0$，$f, g in L^1(0, T)$，前向卷积 $(f *_0 g)(tau) = integral_0^tau f(s) g(tau - s) dif s$。记 $ell_T(f) = sup lr(\{ ell in (0, T) | f = 0 "几乎处处于" (0, ell) \})$。则 $f *_0 g$ 在 $(0, T)$ 上几乎处处为零，当且仅当 $T <= ell_T(f) + ell_T(g)$。]

#proof[正向由卷积的因果支撑传播得到；反向先证 Phragmén 的指数矩定理：闭区间上连续且所有指数矩一致有界的函数必为零，再对 $f$ 作 Mikusiński 的 $t$-乘子自举。]

复值函数、半直线与整条直线上左支撑的函数同样满足这一加法性，$m$ 重卷积的初始消失长度精确可加；作为推论，Volterra 第二类方程的解唯一，连续函数的自卷积若在 $[0, 2a]$ 上消失则在 $[0, a]$ 上消失。

最后，一阶矩概率密度 $rho$ 给出 Chen–Mangasarian 光滑化 $hat(phi)_rho(mu, x) = integral_(-infinity)^x (x - t) rho_mu(t) dif t$，它是凸的 $C^1$ 函数，且 $-D_2(rho) mu <= hat(phi)_rho(mu, x) - max(x, 0) <= D_1(rho) mu$；对称密度的绝对值光滑化满足 $0 <= phi_rho(mu, x) - abs(x) <= kappa(rho) mu$，单交叉的累积分布支配蕴含逐点支配。规范核给出闭式，例如代数核的光滑化为 $sqrt(4 mu^2 + x^2)$。空间乘子时间卷积 $(cal(G)_(K, b) f)(t, y) = b(y) integral K(s) f(t - s, y) dif s$ 在 $L^2(bb(R) times Y)$ 上的算子范数不超过 $norm(b)_infinity norm(K)_1$；小于 $1$ 时 $I - cal(G)$ 由 Neumann 级数可逆，逆的范数不超过 $(1 - norm(b)_infinity norm(K)_1)^(-1)$，因果粘弹性记忆核是其特例。
