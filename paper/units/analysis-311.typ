== 抛物与色散方程的分析基础及其李点对称

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。在 Sobolev 空间 $W_0^(1,2)(Omega)$ 上取移位型
$ a_lambda (u, v) = integral_Omega lr(chevron.l nabla u, nabla v chevron.r) dif x + lambda integral_Omega u v dif x $，
由 Lax–Milgram 定理得到预解式 $R_2 (lambda)$，它把 $L^2(Omega)$ 映入 $W_0^(1,2)(Omega)$；取 $lambda = 1$ 的逆移位即定义 $L^2(Omega)$ 上的 Dirichlet Laplace 算子。

#theorem[Dirichlet 热半群][
设 $lambda > 0$。由 $R_2 (lambda)$ 生成的算子 $-Delta_D$ 在 $L^2(Omega)$ 上自伴且 $m$-耗散，因而生成压缩半群 $T_2 (t)$；该半群对称、保正、单调，并且是次马尔可夫的：若 $f <= c$ 几乎处处，则 $T_2 (t) f <= c$ 几乎处处。预解式与半群均被欧氏热半群控制：若 $0 <= f$，则 $R_2 (lambda) f$ 不超过零延拓后再作用欧氏预解式所得函数的限制，且
$ abs((T_2 (t) f)(x)) <= integral_Omega K_t (x - y) abs(f(y)) dif y $
几乎处处成立。在有界开集上，半群延拓为 $L^1(Omega)$ 上的正压缩半群，并满足超压缩估计
$ norm(T_1 (t) f)_infinity <= (4 pi t)^(-n/2) norm(f)_1 $。
若 $Omega$ 为有界 $C^(2,alpha)$ 域，则半群还作用于 $C_0 (overline(Omega))$，并给出 $L^1(Omega) arrow.r C_0 (overline(Omega))$ 的瞬时光滑化，其算子范数同样不超过 $(4 pi t)^(-n/2)$；相应的 Duhamel 积分在 $(0, T]$ 上取值于 $C_0 (overline(Omega))$ 且连续。当 $Omega = E$ 时，该半群与欧氏热半群一致。
]

回到全空间热方程 $partial_t u - Delta u = f$。以热核作用于初值并加上 Duhamel 积分所给出的表达式称为温和解；在有界反应项下它与古典解一致。

#proposition[抛物正则性与实解析判据][
有界温和解 $u$ 在任意正时间子片 $[t_1, T] times E$ 上的空间梯度一致有界，且关于抛物距离等度连续；若反应项在有界区间上 Lipschitz，则 $u$ 是 $C^(1,2)$ 古典解，反之有界古典解可表示为温和解。椭圆一侧，若 $f$ 为平面上的紧支 $C^2$ 向量场，则其向量牛顿势 $u$ 光滑且满足 $Delta u = -f$，并在远场按 $norm(x)^(-1)$ 衰减，梯度有近场与环域的 $L^2$ 估计。若光滑映射 $g$ 在球上满足一致界 $norm(D^k g) <= M A^k k!$，则 $g$ 在球心实解析，反之实解析映射局部满足此类界。又对光滑紧支函数 $w$ 有 Calderón–Zygmund 恒等式
$ integral_(bb(R)^n) sum_(i,j) (partial_i partial_j w)^2 dif x = integral_(bb(R)^n) (Delta w)^2 dif x $，
以及仅依赖于维数的同心球 $H^2$ 估计。对一致抛物方程 $partial_t u = F(x, t, u, nabla u, D^2 u)$，抛物权不超过 $k$ 的各阶导数的 $C^(0,beta)$ 界给出一步内部 Schauder 提升。
]

转向一维非线性 Schrödinger 方程 $i partial_t u + partial_x^2 u + mu g(abs(u)^2) u = 0$，其中 $G' = g$。

#definition[局部化 virial 量][
对 $f : bb(R) -> bb(C)$ 与权函数 $phi, psi$ 置
$ cal(M)_phi (f) = integral_(bb(R)) phi abs(f)^2 dif x, quad cal(I)_psi (f) = 2 integral_(bb(R)) psi op("Im")(overline(f) partial_x f) dif x $，
能量为
$ cal(E)_(mu, G) (f) = frac(1, 2) integral_(bb(R)) abs(partial_x f)^2 dif x - frac(mu, 2) integral_(bb(R)) G(abs(f)^2) dif x $，
并记应力缺陷 $P_G (s) = s g(s) - G(s)$。逐点质量密度为 $abs(f)^2$，逐点动量密度为 $op("Im")(overline(f) partial_x f)$。
]

#theorem[virial–Morawetz 恒等式与 Glassey 障碍][
沿任意古典解，逐点成立局部质量守恒
$ partial_t abs(u)^2 + 2 partial_x op("Im")(overline(u) partial_x u) = 0 $
与动量–应力平衡；对紧支 $C^1$ 权 $phi$ 有
$ frac(dif, dif t) cal(M)_phi (u(t)) = cal(I)_(partial_x phi) (u(t)) $，
而紧支 $C^4$ 权给出局部化 virial–Morawetz 恒等式，其在 $[t_1, t_2]$ 上的积分即为时空色散不等式；此外
$ abs(cal(I)_psi (f)) <= 2 norm(psi)_1 norm(f)_2 norm(partial_x f)_2 $。
取纯幂 $g(s) = s^p$（$p > 0$）时，$P_(G_p) (s) = frac(p, p + 1) s^(p + 1)$，二阶矩的二次加速度
$ cal(K)_(mu, p) (f) = 8 integral abs(partial_x f)^2 - frac(4 mu p, p + 1) integral abs(f)^(2 p + 2) $
满足 Pohozaev 关系
$ cal(K)_(mu, p) (f) = 8 p cal(E)_(mu, G_p) (f) - 4 (p - 2) integral abs(partial_x f)^2 $
及其等价形式；若 $p >= 2$ 且 $cal(E)_(mu, G_p) (f) < 0$，则该二次量严格凹，Glassey 凹性障碍表明解必在有限时间内破裂，不能保持整体非负。
]

作为非空性见证，$u(t, x) = op("exp")(i (k x + (mu c - k^2) t))$ 对任意 $g$ 与 $k != 0$ 给出非平凡的整体古典解；自由高斯二阶矩曲线 $1 + 4 t^2$ 严格凸，而凹二次曲线 $1 - t^2$ 的二阶导数为 $-2$，且在 $t = 0$ 与 $t = 2$ 之间变号。

#theorem[立方 NLS 孤立波与稳定性斜率][
对 $omega > 0$，$Q_omega (x) = frac(sqrt(omega), op("cosh")(sqrt(omega) x))$ 光滑并满足 $-Q_omega'' + omega Q_omega - 2 Q_omega^3 = 0$，从而
$ Psi_(omega, v, x_0, gamma_0) (t, x) = Q_omega (x - x_0 - 2 v t) op("exp")(i (v x + (omega - v^2) t + gamma_0)) $
是聚焦立方方程的精确解，伽利略–规范变换亦把解映为解。其荷与能量为 $integral_(bb(R)) Q_omega^2 = 2 sqrt(omega)$ 与 $cal(E)(Q_omega) = -frac(1, 3) omega^(3/2) < 0$，且荷对频率的导数为 $omega^(-1/2) > 0$。偶扇区线性化算子 $L_(+, omega) = -partial_x^2 + omega - 6 Q_omega^2$ 以 $Q_omega'$ 为零模，以 $eta_omega = partial_omega Q_omega$ 为长期 Jordan 模，即 $L_(+, omega) eta_omega = -Q_omega$，且 Weinstein 斜率
$ -integral_(bb(R)) (L_(+, omega) eta_omega) eta_omega = frac(1, 2 sqrt(omega)) > 0 $。
又有 $integral_(bb(R)) (L_(+, omega) Q_omega) Q_omega = -frac(16, 3) omega^(3/2) < 0$，而 $chi_omega = op("cosh")(sqrt(omega) x)^(-2)$ 满足 $L_(+, omega) chi_omega = -3 omega chi_omega$。
]

最后考虑 $(1+1)$ 维发展方程的李点对称。基空间坐标为 $(x, t, u)$，点向量场 $X = xi partial_x + eta partial_t + phi partial_u$ 的各分量以及坐标偏导数、全导数与射流延拓均按递推方式定义。

#theorem[李点对称与决定方程组][
点向量场对可微函数的作用为 $X(F) = xi partial_x F + eta partial_t F + phi partial_u F$，李括号满足 $[X, Y](F) = X(Y(F)) - Y(X(F))$；其演化特征为 $Q = phi - xi u_x - eta u_t$，一阶与二阶延拓系数由全导数递推给出，图 $u = u(x, t)$ 为不变曲面当且仅当 $Q = 0$。对非退化方程
$ u_t = (f(x, u) u_x)_x + h(x, u) u_x + k(x, u) $，
在 $f != 0$ 的开集上，$X$ 为无穷小对称当且仅当二阶延拓 $X^((2))$ 作用于 $Delta = u_t - (f_x u_x + f_u u_x^2 + f u_(x x) + h u_x + k)$ 在解流形上为零，这等价于一个逐点决定方程组，其中 $eta_x = eta_u = xi_u = phi_(u u) = 0$；代入方程消去 $u_t$ 后，$u_(x x)^2$ 项全部抵消，附加 $phi_u = eta_t$ 所得的限制系统仍充分。四阶、五阶射流空间与李代数伴随作用把这一演算推广到高阶方程。
]
