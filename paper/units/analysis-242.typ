== k-Hessian 算子、p-Laplace 方程与无穷 Laplace 特征值

设 $R$ 为交换环，$A$ 为 $N times N$ 矩阵。$A$ 的第 $k$ 个初等对称多项式 $S_k(A)$ 由生成恒等式 $op("det")(I + s A) = sum_(j=0)^N S_j(A) s^j$ 唯一确定；当 $A$ 为实对称矩阵时，它是 $A$ 的特征值的第 $k$ 个初等对称函数。递推定义 Newton 张量 $T_0(A) = I$、$T_(m+1)(A) = S_(m+1)(A) I - T_m(A) A$，则 $sum_(m=0)^(N-1) s^m T_m(A)$ 是 $I + s A$ 的伴随矩阵，$S_(m+1)$ 在 $A$ 处的导数为 $B arrow.r.bar op("tr")(T_m(A) B)$，并有 Euler 恒等式 $op("tr")(T_m(A) A) = (m + 1) S_(m+1)(A)$。此外还有 Newton 与 Maclaurin 不等式。

#definition[$k$-Hessian 算子与 Gårding 锥][设 $Omega subset.eq bb(R)^N$ 为开集。对 $u in C^2(Omega)$，定义 $F_k[u](x) = S_k(D^2 u(x))$。开 Gårding 锥 $Gamma_k$ 由满足 $S_j(A) > 0$（$1 <= j <= k$）的实对称矩阵 $A$ 组成，其闭包 $overline(Gamma)_k$ 由满足 $S_j(A) >= 0$ 的实对称矩阵组成。]

Gårding 双曲性给出锥的几何性质。

#theorem[Gårding 双曲性与凹性][设 $1 <= k <= N$。若 $A in Gamma_k$ 而 $B$ 为实对称矩阵，则多项式 $t arrow.r.bar S_k(t A + B)$ 在 $bb(R)$ 上完全分裂；若还有 $B in Gamma_k$，则它的所有根均为负。因此 $Gamma_k$ 与 $overline(Gamma)_k$ 对加法与非负数乘封闭，且对 $A, B in overline(Gamma)_k$ 有
$ S_k(A)^(1/k) + S_k(B)^(1/k) <= S_k(A + B)^(1/k) , $
即 $S_k^(1/k)$ 在 $overline(Gamma)_k$ 上超可加且凹。]
#proof[双曲性由 $S_k$ 的连续性以及 $t arrow.r.bar S_k(t I + X)$ 对实对称 $X$ 的完全分裂经逼近得到，根的符号再由 $B$ 趋于零时的连续性确定。超可加性与凹性是双曲多项式的标准推论，其线性化形式则由 Newton 张量的正定性给出。]

对 $C^3$ 函数 $u$，$T_m(D^2 u)$ 的每一行都是无散向量场，由此得到一阶与二阶分部积分恒等式，特别地 $j integral_D eta S_j(D^2 u) dif x = integral_D u op("tr")(T_(j-1)(D^2 u) D^2 eta) dif x$。把它与显式径向截断的二阶导数估计相结合，在超临界情形 $2k > N$ 下可得到光滑 $k$-Hessian 算子的 Wolff 位势上界。另一方面，欧氏球上的非负 $C^2$ 上解满足 Krylov–Safonov 弱 Harnack 不等式，其证明是二进立方体上的幂次衰减与分层积分；中心二阶差商的平均值表示给出纯方向二阶导数情形下的极限形式。一致 $C^(2,alpha)$ 有界的 $C^2$ 函数列可由对角 Arzelà–Ascoli 抽取在紧集上连同导数一致收敛的子列。

在黏性框架下，$u$ 称为 $Omega$ 上的 $k$-下调和函数，如果它在 $Omega$ 上取有限值、上半连续，并且对每个相对紧开子域 $D$ 及 $v in C^2(D) inter C(overline(D))$，只要 $v$ 在 $D$ 内 $k$-调和且在 $partial D$ 上不小于 $u$，就有 $v >= u$ 于 $D$。不恒为 $-infinity$ 的 $k$-下调和函数构成锥 $Phi^k(Omega)$，它对递减序列的逐点下确界以及递增序列的负上确界封闭。Trudinger–Wang 测度算子把每个 $u in Phi^k(Omega)$ 映为局部有限 Borel 测度，并在 $C^2$ 函数上与经典算子一致；在一致 $(k-1)$-凸的 $C^2$ 区域上可定义带零 Dirichlet 迹的弱解。

#lemma[向量 $p$-Laplace 非线性与 Tartar–Lindqvist 不等式][设 $E$ 为实内积空间，$1 < p$，$J_p(xi) = norm(xi)^(p-2) xi$。函数 $xi arrow.r.bar norm(xi)^p / p$ 严格凸，$J_p$ 是它的梯度，故 $J_p$ 严格单调，且 $norm(J_p(xi)) = norm(xi)^(p-1)$。当 $2 <= p$ 时
$ 2^(1-p) norm(xi - eta)^p <= lr(chevron.l J_p(xi) - J_p(eta), xi - eta chevron.r) ; $
当 $1 < p <= 2$ 时成立以 $(p-1)(norm(xi) + norm(eta))^(p-2) norm(xi - eta)^2$ 为下界的奇异估计及其 Hölder 形式变体。]
#proof[前两条由 $norm(xi)^p / p$ 的二阶导数的正定性得到。Tartar–Lindqvist 型估计则由极化恒等式与标量情形的相应不等式推出。]

设 $Omega$ 为开集，$1 < p < infinity$。记 $A_p(u, v) = integral_Omega lr(chevron.l J_p(nabla u), nabla v chevron.r) dif x$，则 $abs(A_p(u, v)) <= norm(nabla u)_(L^p)^(p-1) norm(nabla v)_(L^p)$，$p$-Dirichlet 能量 $E_p(u) = norm(nabla u)_(L^p)^p / p$ 沿方向 $w$ 的 Gâteaux 导数为 $A_p(u, w)$，并且 $A_p(u, u - v) - A_p(v, u - v) >= 0$，等号当且仅当 $nabla u = nabla v$。弱解、上解、下解分别由对几乎处处非负的 $phi in W_0^(1,p)(Omega)$ 成立的 $A_p(u, phi) = ell(phi)$ 及其单侧不等式定义。

#theorem[$p$-Dirichlet 问题的存在唯一性与弱比较原理][设 $1 < p < infinity$，且 $W_0^(1,p)(Omega)$ 上成立 Poincaré 不等式 $norm(u)_(L^p) <= C_P norm(nabla u)_(L^p)$。则对任意 $g in W^(1,p)(Omega)$ 与 $ell in (W_0^(1,p)(Omega))^*$，问题 $-Delta_p u = ell$、$u - g in W_0^(1,p)(Omega)$ 存在唯一弱解；若 $u$ 为弱下解、$w$ 为弱上解且 $(u - w)^+ in W_0^(1,p)(Omega)$，则 $u <= w$ 几乎处处成立。]
#proof[泛函 $v arrow.r.bar E_p(v) - ell(v - g)$ 在闭的仿射 Dirichlet 类上连续且强制，由直接方法取极小元，一阶变分即给出 Euler–Lagrange 刻画。唯一性与比较原理由 $J_p$ 的严格单调性得到。]

经典 $p$-Laplace 算子可写成 $Delta_p phi = norm(nabla phi)^(p-2) Delta phi + (p - 2) norm(nabla phi)^(p-4) Delta_infinity phi$，其中 $Delta_infinity phi = lr(chevron.l D^2 phi nabla phi, nabla phi chevron.r)$；当 $nabla phi != 0$ 时，$Delta_p phi / ((p - 2) norm(nabla phi)^(p-2))$ 随 $p -> infinity$ 趋于 $Delta_infinity phi / norm(nabla phi)^2$。

#theorem[弱解与黏性解的等价及比较原理][设 $2 < p < infinity$。若 $u in W^(1,p)(Omega)$ 是 $-Delta_p u = g(u)$ 的弱上解，具有连续代表 $u_c$，且 $g$ 连续，则 $u_c$ 是同一方程的黏性上解；下解的情形取负得到。又若 $Omega$ 有界，$f$ 在 $overline(Omega)$ 上连续，$u$、$v$ 分别是 $Delta_p u = f$ 的有界连续黏性下解与上解，且在 $partial Omega$ 上 $u <= v$，则在 $Omega$ 内 $u <= v$；特别地连续黏性 Dirichlet 解唯一。]
#proof[当 $p > 2$ 时 $J_p(nabla phi)$ 对 $C^2$ 试验函数 $phi$ 是 $C^1$ 的，其散度等于经典 $Delta_p phi$，分部积分把弱上解不等式转为试验函数不等式。比较原理由二阶上半射的刻画与算子的 Loewner 单调性得到。]

第一变分 $(p, q)$-特征值定义为 $Lambda_(p,q)(Omega) = op("inf") lr(\{ integral_Omega norm(nabla u)^p dif x | u in W_0^(1,p)(Omega), norm(u)_(L^q) = 1 \})$，并记 $lambda_(1,p)(Omega) = Lambda_(p,p)(Omega)$。在超临界情形 $p > op("dim") E$ 下，$W_0^(1,p)$ 中的函数具有连续代表并满足 $p$-一致的 Morrey 估计与 $L^infinity$ 界，故梯度范数一致有界的序列当 $p_k -> infinity$ 时有 Lipschitz 极限。

#theorem[$(p, q)$-特征值向无穷特征值的收敛][设 $Omega$ 为非平凡有限维实内积空间中的有界非空开集，$R(Omega) = op("sup")_(x in Omega) op("dist")(x, partial Omega)$ 为其内半径。则当 $p, q -> infinity$ 时
$ Lambda_(p,q)(Omega)^(1/p) -> R(Omega)^(-1) = lambda_(1,infinity)(Omega) . $]
#proof[上界取边界距离函数 $delta_Omega$ 为检验函数并利用 $norm(nabla delta_Omega) <= 1$。下界由范数与梯度的序列弱下半连续性以及指数降低映射得到。]

相应地，沿 $q_k / p_k -> ell > 0$ 的非负归一化 $(p_k, q_k)$-特征函数列，其黏性极限满足次线性无穷特征值方程 $op("min") lr(\{ -Delta_infinity u, norm(nabla u) - lambda u^ell \}) = 0$。当 $0 < ell < 1$ 时该方程有比较原理与唯一性；解 $v_ell$ 关于 $ell$ 递减，$hat(v) = op("inf")_(ell in (0,1)) v_ell$ 是 $ell = 1$ 时的极大解，而当脊集含于最大距离集时 $R(Omega)^(-1) delta_Omega$ 是精确解。分数阶方面，主值意义下的 $(-Delta)_p^s$ 可由球面与球上的方向矩恒等式 $integral_(partial B_1) abs(lr(chevron.l v, u chevron.r))^alpha dif sigma(u) = mu_alpha norm(v)^alpha$ 给出渐近均值展开，$p = 2$ 时回到经典分数 Laplace 算子。最后，紧区间 $[a, b]$ 上可赋予由 $bb(R)$ 拉回得到的平坦黎曼度量：坐标投影是局部等距，Laplace–Beltrami 算子化为 $h''$，体积测度的推前为 Lebesgue 测度，外法向导数在两端分别为 $-h'(a)$ 与 $h'(b)$。
