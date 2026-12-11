== 非光滑积分泛函、历史依赖算子与液晶张量的熵势

设 $(alpha, mu)$ 为有限测度空间，$E$ 为有限维实赋范空间。称被积函数 $j : alpha times E -> bb(R)$ 满足线性增长的 Carathéodory 条件，如果对每个 $v in E$ 函数 $x |-> j(x, v)$ 可测，对几乎处处的 $x$ 函数 $v |-> j(x, v)$ 局部 Lipschitz，并且存在常数 $c >= 0$，使每个 $xi in partial j(x, v)$ 满足 $norm(xi) <= c (1 + norm(v))$。记 $j^0(x; v, w)$ 为 Clarke 方向导数。

#definition[积分泛函][ 对 $u in L^2(alpha; E)$ 定义
$ J(u) = integral_alpha j(x, u(x)) dif mu. $
若 $x |-> j(x, 0)$ 可积，则 $x |-> j(x, u(x))$ 对每个 $u$ 可积，因而 $J$ 是 $L^2(alpha; E)$ 上的实值泛函。 ]

#theorem[积分泛函的 Lipschitz 正则性][ 在上述条件下，对任意 $u, v in L^2(alpha; E)$ 有
$ abs(J(u) - J(v)) <= c (sqrt(mu(alpha)) + norm(u) + norm(v)) norm(u - v), $
特别地 $J$ 局部 Lipschitz；每个 $zeta in partial J(u)$ 满足
$ norm(zeta) <= c (sqrt(mu(alpha)) + norm(u)); $
并且
$ J^0(u; v) <= integral_alpha j^0(x, u(x); v(x)) dif mu. $
]

#proof[逐点用 Lebourg 中值定理把次梯度的线性增长转成界 $abs(f(v) - f(w)) <= c (1 + norm(v) + norm(w)) norm(v - w)$，Carathéodory 复合的可测性给出可积性，积分后即得整体估计；次梯度的范数界由逐点界积分得到，方向导数的上界是 Fatou 引理的应用。]

逐点的松弛单调性条件
$ j^0(x, s_1; s_2 - s_1) + j^0(x, s_2; s_1 - s_2) <= alpha_j norm(s_1 - s_2)^2 $
经积分后保持：若 $zeta_i in partial J(u_i)$，则 $chevron.l zeta_1 - zeta_2, u_1 - u_2 chevron.r >= - alpha_j norm(u_1 - u_2)^2$。在边界接触情形，$E = bb(R)^d$，被积函数沿单位法向 $nu$ 分解为法向分量 $v_nu = chevron.l v, nu chevron.r$ 与切向分量 $v_tau = v - v_nu nu$。若 $j(x, v) = j_nu(x, v_nu) + j_tau(x, v_tau)$，其中两部分各自满足上述条件，则 $j$ 仍满足线性增长（常数相加）与松弛单调性（常数取最大者），并且 $j^0(v; w) = j_nu^0(v_nu; w_nu) + j_tau^0(v_tau; w_tau)$，代入定理即得 $J^0(u; v) = integral_alpha j^0(x, u(x); v(x)) dif mu$。取 $alpha = [0, 1]$、$j(x, r) = abs(r)$ 得到非光滑的局部 Lipschitz 泛函，取 $j(x, r) = - r^2 \/ 2$ 得到非凸的松弛单调例子。

设 $X$ 为实 Banach 空间，$C([0, T], X)$ 为连续轨道空间。

#definition[历史依赖算子][ 算子 $S : C([0, T], X) -> C([0, T], X)$ 称为以常数 $L$ 历史依赖的，如果对任意 $u, v$ 与 $t in [0, T]$ 有
$ norm(S u(t) - S v(t)) <= L integral_0^t norm(u(s) - v(s)) dif s. $
]

具有连续且对状态 Lipschitz 的核的 Volterra 积分算子 $u |-> (t |-> integral_0^t K(t, s, u(s)) dif s)$ 是历史依赖的，而非平凡空间上的恒等算子不是。历史依赖算子在 $t = 0$ 处取相同的值。

#theorem[Banach–Bielecki 不动点与算子反演][ 设 $X$ 完备。若 $S$ 历史依赖，则 $S$ 在 $C([0, T], X)$ 中有唯一不动点，且该不动点对 $S$ 的扰动是 Grönwall 型稳定的。若 $X$ 为实 Hilbert 空间，$A in cal(L)(X)$ 满足 $chevron.l A u, u chevron.r >= m norm(u)^2$（$m > 0$），则 $A + S$ 在 $C([0, T], X)$ 上是同胚，其逆可写成 $A^(-1) + R$，其中 $R$ 是唯一的历史依赖算子。 ]

#proof[在 Bielecki 范数 $norm(u)_beta = sup_t e^(- beta t) norm(u(t))$ 下，$S$ 的 Lipschitz 常数为 $L \/ beta$，取 $beta > L$ 即得压缩映射；反演则是对 $A^(-1) (w - S u)$ 应用同一不动点定理。]

#theorem[历史依赖变分不等式][ 设 $K subset X$ 非空闭凸，$A$ 为 $m_A$-强单调且 $L_A$-Lipschitz 的算子，$j$ 凸下半连续，$S$ 历史依赖。对每个 $f in C([0, T], X)$ 存在唯一的 $u in C([0, T], X)$，使 $u(t) in K$ 且
$ chevron.l A u(t) + S u(t), v - u(t) chevron.r + j(v) - j(u(t)) >= chevron.l f(t), v - u(t) chevron.r $
对一切 $v in K$ 与 $t in [0, T]$ 成立；解对 $f$ 满足
$ norm(u_1 - u_2) <= m_A^(-1) e^((L_S \/ m_A) T) norm(f_1 - f_2). $
]

#proof[凸下半连续泛函在 Hilbert 空间上总有连续仿射下界，由此把第二类变分不等式化为强单调算子的方程；其解算子以 $m_A^(-1)$ 为 Lipschitz 常数，与历史依赖算子复合后在 Bielecki 范数下压缩，Grönwall 不等式给出所求估计。]

取 $C(t) = C_0 + g(t)$ 并以 $C_0$ 的示性函数代替 $j$，得到外法锥包含 $-u(t) in N_(C_0 + g(t))(A u(t) + S u(t))$ 的唯一解，且解对平移轨道 $g$ 满足同样的 Grönwall 型估计。若两个轨道问题 $cal(P), cal(Q) subset C([0, T], X)$ 满足 $u in cal(P) <=> (A + S) u in cal(Q)$，则上述同胚使它们互为对偶问题，因而可解性与唯一可解性互相等价。在几何一侧，有界开凸集（包括正交开盒与二维开矩形）都是有界 Lipschitz 域，其上的边界迹 $H^1(Omega; bb(R)^d) -> L^2(partial Omega; bb(R)^d)$ 是紧算子，法向迹与切向迹亦然，二者由勾股恒等式分解；对称且强制（常数 $m_cal(F)$）的线性弹性张量在夹持空间上诱导的算子以 $m_cal(F)$ 强单调。

在三维 $Q$ 张量空间 $cal(S)$ 上，令 $R(p) = p times.o p - I_3 \/ 3$，以 $sigma$ 记 $bb(S)^2$ 上总质量为 $4 pi$ 的 $O(3)$ 不变面积测度。配分函数 $Z(Lambda) = integral_(bb(S)^2) op("exp")(chevron.l Lambda, R(p) chevron.r) dif sigma(p)$ 的对数光滑，其梯度是一阶矩，Hessian 严格正定，故梯度给出 $cal(S)$ 到物理域 $cal(P)$（最小特征值大于 $-1 \/ 3$ 的张量）的双射。

#theorem[Ball–Majumdar 势的 Legendre–Fenchel 对偶][ 令
$ psi(Q) = op("inf")_(rho in cal(A)(Q)) integral_(bb(S)^2) rho op("log") rho dif sigma, $
其中 $cal(A)(Q)$ 是 $bb(S)^2$ 上非负可测且一阶矩为 $Q$ 的概率密度的全体。则 $psi$ 恰为 $Lambda |-> op("log") Z(Lambda)$ 的 Legendre–Fenchel 共轭；在 $cal(P)$ 上 $psi$ 光滑，且 $nabla psi(Q) = Lambda(Q)$，其中 $Lambda(Q)$ 是 $nabla op("log") Z$ 的唯一原像。 ]

#proof[Gibbs–Kullback–Leibler 恒等式把熵的极小化化为 Legendre 变换，梯度映射的严格单调性给出双射与光滑性。]

当 $Q$ 趋于 $cal(P)$ 的边界时 $psi(Q) -> +infinity$，其梯度按到边界距离的倒数爆破并带显式常数。光滑逼近由 Moreau–Yosida 正则化 $tilde(psi)_n(Q) = op("inf")_A lr(\{ (n + 1) norm(A - Q)^2 + psi(A) \})$（凸，梯度 $2(n + 1)$-Lipschitz）与径向磨光卷积并下移 $2^(-(n + 1))$ 得到：所得 $psi_n$ 光滑凸，在 $cal(P)$ 的每个紧子集上一致收敛到 $psi$，其梯度一致收敛到 $nabla psi$，并在紧集之外满足与 $n$ 无关的二次强制性。
