== 随机 Wishart 矩阵的游走展开与渐近计数

设 $R$ 与 $C$ 分别为行标签集与列标签集。长度为 $2p$ 的二部闭游走由行标签 $r_0, dots, r_(p-1) in R$ 与列标签 $c_0, dots, c_(p-1) in C$ 给出：它依次经过 $c_0, r_0, c_1, r_1, dots, c_(p-1), r_(p-1)$ 再回到 $c_0$，共走出 $2p$ 条有向边。

#definition[二部闭游走与边重数][二部闭游走的第 $t$ 条偶步边为 $(r_t, c_t)$，第 $t$ 条奇步边为 $(r_t, c_(t+1))$，指标按模 $p$ 计算。边 $e in R times C$ 在游走 $w$ 中的重数 $M_w(e)$ 是它作为偶步边与作为奇步边出现的次数之和，故 $sum_e M_w(e) = 2p$。游走的顶点集与边集分别是它实际访问的顶点与边所成的有限集。]

对 $E subset R times C$，以 $G(E)$ 记以 $R$ 与 $C$ 的不交并为顶点集、以 $E$ 为边集的二部图。

#lemma[桥的偶次穿越][设闭游走 $w$ 的边集含于 $E$，且 $e_0$ 是 $G(E)$ 的桥，则 $M_w(e_0)$ 为偶数，并且 $w$ 在两个方向上经过 $e_0$ 的次数相等。]

#proof[删去桥 $e_0$ 把 $G(E)$ 分成两个连通分支，闭游走每次从一支进入另一支后都必须原路返回，因此穿越次数为偶数，且两个方向的次数相同。]

将闭游走族按共享边的关系分解为边连通分支，并记 $V_S$、$E_S$、$M_S(e)$ 为分支 $S$ 的顶点并、边并与总重数。欧拉示性数给出 $abs(V_S) <= sum_(i in S) p_i + 1$；当分支至少含两条游走且每条边的总重数不小于 $2$ 时，这改进为 $abs(V_S) <= sum_(i in S) p_i$，并且超额重数满足 $sum_(e in E_S) max(M_S(e) - 4, 0) <= 2 (sum_(i in S) p_i - abs(V_S))$。取到等号 $abs(V_S) = p_i + p_j$ 的二元分支恰分两类：并图为树且只共享一条边的树对，以及共享一个长度为 $2r$（$2 <= r <= min(p_i, p_j)$）的简单圈的单圈对。

接下来是代数框架。设 $bb(F)$ 为 $bb(R)$、$bb(C)$ 或四元数代数 $bb(H)$，其实维数 $beta in {1, 2, 4}$，并取标准实正交基 $e_0, dots, e_(beta-1)$。实部泛函 $"Re" x = chevron.l 1, x chevron.r$ 满足 $abs("Re" x) <= norm(x)$、$"Re"(x y) = "Re"(y x)$ 与 $x^* x = norm(x)^2$。于是对 $bb(F)$ 上的矩阵 $B$，$"Re" op("tr")((B^* B)^p)$ 可按长度为 $2p$ 的二部闭游走展开：每条游走贡献其各步矩阵元（偶步取共轭）之有序乘积的实部，而有序乘积中相邻的一对 $z^*, z$ 化为实数 $norm(z)^2$。沿一条 $2r$-圈，任意共轭选择模式下的交替基乘积的期望都等于同一个圈权

$ psi_beta(rho; r) = sum_sigma lr(( (1/beta) sum_u chi_sigma(u) rho_u ))^(2r), $

其中 $chi_sigma(u) = (-1)^(sum_j sigma_j u_j)$ 由二进制数字配对给出。反向遍历该圈不改变其值；在各向同性情形 $rho_u = c$ 下，$psi_beta(rho; r) = c^(2r)$。

#definition[Narayana 游走权][对 $mu, nu in bb(R)$ 与 $1 <= m <= p$，令 $ W_(p,m)(mu, nu) = (m/p) sum_(a=0)^(p-m) binom(p, a) binom(p, p-m-a) nu^a mu^(p-m-a) $；其余情形规定为 $0$。]

设 $G_R(z)$ 与 $G_C(z)$ 分别为行根、列根平面二部树的生成级数，则 Marchenko–Pastur 的 Catalan 级数 $H_(mu,nu)(z) = z G_R(z) G_C(z)$ 是方程 $H = z (1 + nu H)(1 + mu H)$ 的唯一不动点解，且 $G_R = 1 + nu H$、$G_C = 1 + mu H$。Lagrange–Bürmann 反演给出 $lr([ z^p ]) H_(mu,nu)^m = W_(p,m)(mu,nu)$。当参数取自然数 $M, N$ 时，$W_(p,r)(M,N)$ 恰为 $r$ 棵行根树与 $r$ 棵列根树、总边数为 $p - r$ 的有序森林的数目。固定一个单射的 $2r$-圈 $c$，其上长度为 $2p$ 的首圈游走与“模 $p$ 的起始指标加一个附着在圈上的平面树森林（新标签两两不同且不落在圈上）”一一对应，由此得到按顶点池计数的下降阶乘公式。

#theorem[半圆正弦谐波][对 $mu, nu >= 0$ 与 $p, m >= 1$，有 $ I_p(m; mu, nu) = (2/pi) integral_0^pi (mu + nu + 2 sqrt(mu nu) cos theta)^(p-1) sin theta sin(m theta) dif theta = (sqrt(mu nu))^(m-1) W_(p,m)(mu, nu). $]

以 $zeta(r, phi) = r e^(i phi)$ 参数化上半圆。对 $p_1, p_2 >= 1$，双半圆对数核 $K_("log")(q)$ 是 $(mu_1 + nu_1 + 2 "Re" zeta_1)^(p_1-1) (mu_2 + nu_2 + 2 "Re" zeta_2)^(p_2-1)$ 与一个对数因子在 $(0, pi] times (0, pi]$ 上的二重积分。

#theorem[双半圆围道核的取值][设 $beta != 0$、$mu_i, nu_i > 0$、$theta > 0$ 且 $abs(q) theta sqrt(mu_1 nu_1) sqrt(mu_2 nu_2) <= 1$，则对数核的被积函数绝对可积，且 $K_("log")(q)$ 等于 $1 <= m <= min(p_1, p_2)$ 上由 $W_(p_1,m)(mu_1, nu_1)$、$W_(p_2,m)(mu_2, nu_2)$ 与 $q^m$ 组成的有限和；误差核则满足 $K_("err")(kappa) = kappa theta p_1 p_2 (mu_1 nu_1 W_(p_1,1)(mu_1, nu_1)) (mu_2 nu_2 W_(p_2,1)(mu_2, nu_2))$。]

#proof[在 $abs(u) < 1$ 时把对数比值展开成一致收敛的 Fourier 正弦级数并逐项积分，每个正弦谐波由半圆正弦谐波恒等式化为 Narayana 权；上述条件保证对数主项可积，故求和与积分可以交换。]

最后把这些计数接回随机矩阵。设 $Z_(a,b)$ 是取值于 $bb(F)$ 的随机阵列，其各坐标相互独立、零均值、方差为 $1/beta$，并满足一致的 $L^(4+epsilon)$ 矩界；沿单射的行、列指标取出有限子矩阵 $B(omega)$，令 $W(omega) = L^(-1) B(omega)^* B(omega)$，考虑实部迹统计量 $X_p = "Re" op("tr")(W^p)$ 及其中心化 $tilde(X)_p = X_p - bb(E) X_p$。以 $L^tau$（$tau = 1/2 - epsilon/(4(4+epsilon))$）逐元素截断并减去截断后的均值，在矩条件与 $2p$ 阶矩可积的假设下，相应的中心化统计量与 $tilde(X)_p$ 依概率渐近等价。

#theorem[游走对的渐近计数][设行、列标签池随 $L$ 增大，两族游走的顶点密度分别趋于 $mu_1, nu_1$ 与 $mu_2, nu_2$，共享标签的密度趋于 $mu_(12), nu_(12)$。则树对的数目除以 $L^(p_1+p_2)$ 收敛到 $p_1 p_2 mu_(12) nu_(12) W_(p_1,1)(mu_1, nu_1) W_(p_2,1)(mu_2, nu_2)$；对每个 $2 <= r <= min(p_1, p_2)$，共享 $2r$-圈的单圈对的数目除以 $L^(p_1+p_2)$ 收敛到 $(2 p_1 p_2/r) (mu_(12) nu_(12))^r W_(p_1,r)(mu_1, nu_1) W_(p_2,r)(mu_2, nu_2)$。]

#proof[树对由共享单边上的唯一首圈游走刻画，计数化为下降阶乘与平面树森林的乘积；单圈对则对共享圈作双重计数，并除以圈的有向步数。两种情形的主项都由森林计数的生成级数给出。]
