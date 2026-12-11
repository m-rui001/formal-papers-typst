== 加性噪声流的正则性与随机微分方程的适定性

设 $E$ 为完备实赋范空间，$phi_1 : E -> E$ 为全局 Lipschitz 漂移，$w : bb(R) -> E$ 为连续驱动路径。固定初值 $x in E$，加性噪声的逐轨道积分方程为
$ gamma(t) = x + integral_0^t phi_1 (gamma(s)) dif s + w(t) - w(0) . $
当 $phi_1$ 为 $K$-Lipschitz 时，它在任意区间 $[0, T]$ 上有唯一的连续解，且该解在 $t = 0$ 处取初值 $x$。

#definition[逐轨道加性噪声流][
对全局 Lipschitz 的 $phi_1$ 与连续的 $w$，记 $Phi_w (t, x)$ 为上述方程的解，即
$ Phi_w (t, x) = x + integral_0^t phi_1 (Phi_w (s, x)) dif s + w(t) - w(0) . $
它关于 $t$ 连续，并关于 $(x, t)$ 联合连续。
]

#proposition[逐轨道稳定性与唯一性][
设 $phi_1, psi_1$ 均为 $L$-Lipschitz，且对一切 $y in E$ 有 $norm(phi_1 y - psi_1 y) <= delta$。若 $gamma$ 与 $eta$ 分别是由 $(x, phi_1, w)$ 与 $(y, psi_1, v)$ 驱动的方程在 $[0, T]$ 上的连续解，则 $norm(gamma(t) - eta(t))$ 不超过 $norm(x - y)$、$delta T$ 与 $sup_(s <= t) norm(w(s) - v(s))$ 之和乘以 $exp(L t)$。特别地，连续解唯一。
]

流对初值有双侧 Lipschitz 依赖 $norm(Phi_w (t, x) - Phi_w (t, y)) <= norm(x - y) exp(K abs(t))$，并满足流的平移律：把 $w$ 换成 $w_h (s) = w(h + s) - w(h)$，则 $Phi_w (h + t, x) = Phi_(w_h) (t, Phi_w (h, x))$。解还有线性增长界 $norm(gamma(t)) <= (norm(x) + norm(phi_1 0) T + M_w) exp(L t)$，其中 $M_w$ 是 $w$ 在区间上的振幅。

若 $phi_1$ 还是 $C^(n+1)$ 的，则对每个 $t$，映射 $x |-> Phi_w (t, x)$ 也是 $C^(n+1)$ 的。其一阶空间导数满足与驱动路径无关的界 $norm(D_x Phi_w (t, x)) <= exp(K abs(t))$；二阶导数的界以及各阶导数关于时间的 Lipschitz 界，同样只由 $K$、$phi_1$ 的高阶导数上界与区间长度给出。Lipschitz 映射的光滑磨光与球上的紧支光滑逼近，为这些估计提供了逼近工具。

转向随机情形。标准 $d$ 维 Brownian 运动无条件存在，其增量具有协方差 $(t - s) I_d$ 的多元正态分布。对任意矩阵 $B$，$B (W_t - W_s)$ 的各坐标为中心正态，其 $q$ 次绝对矩可由 Gaussian 矩的递推精确写出，并满足
$ (bb(E) norm(B (W_t - W_s))^q)^(1/q) <= sqrt(max(1, q - 1)) sqrt(op("tr")(B^T B)) sqrt(t - s) . $
扩散矩阵的平方根取为 $sqrt(2 A)$：它总是对称半正定的，且当 $A$ 半正定时其平方等于 $2 A$。

取步长 $h > 0$ 与左端点网格 $chi_h (t) = h floor(t / h)$，Euler–Maruyama 格式给出分段插值的连续过程。无需对漂移作任何 Lipschitz 或可测性假设，该过程逐轨道存在且唯一，并且关于驱动路径、初值与时间联合可测。在仿射增长的漂移下，方程的解与 Euler 近似在 $L^q$ 中有先验 Grönwall 界，由此得到强 $L^q$ 误差界。

记
$ cal(L) u (t, x) = chevron.l nabla_x u (t, x), phi_1 (x) chevron.r + sum_(i, j) A_(i j) partial^2_(x_i x_j) u (t, x) , $
其中 $A$ 为半正定矩阵，并考虑 Cauchy 问题 $partial_t u = cal(L) u$、$u(0, x) = phi_0 (x)$。其典解是 Feynman–Kac 期望
$ v(t, x) = bb(E) [phi_0 (Phi_(sqrt(2 A) W) (t, x))] . $
该期望与所选 Brownian 运动的分布无关，并与由任意精确解过程给出的表达式一致；它还满足 Chapman–Kolmogorov 半群恒等式。黏性上、下解与黏性解以 $C^(1,2)$ 检验函数定义；在这一类中经典解与黏性解一致，取负使上、下解互换。仅有逐切片检验函数的较弱定义则不然：一维输运方程的解 $v(t, x) = - abs(x - t)$ 即为反例。

#theorem[Feynman–Kac 表示与黏性适定性][
设 $T > 0$，$A$ 半正定，$phi_0$ 连续且至多多项增长，$phi_1$ 全局 $K$-Lipschitz。则 $v$ 在 $[0, T] times bb(R)^d$ 上联合连续、至多多项增长，并且是 Cauchy 问题的唯一至多多项增长的黏性解。若进一步 $phi_1$ 为 $C^2$ 且二阶导数一致有界，$phi_0$ 为 $C^2$ 且各阶导数一致有界，则 $v$ 是经典解。
]

#proof[
期望的连续性、多项式增长以及关于空间的一、二阶可微性，由流的一致导数界与 Gaussian 矩估计得到；生成元极限由增量展开给出。唯一性由黏性上、下解的比较论证得到。
]

在一维情形，解可由波动率生成的色散流表示。色散流是一对 $(Phi, J)$，满足 $Phi(0, y) = y$、$partial_u Phi(u, y) = sigma(Phi(u, y))$ 且 $J > 0$；$J$ 满足变分上闭链恒等式 $J(z_1 + z_2, y) = J(z_1, Phi(z_2, y)) J(z_2, y)$，在 $sigma$ 为 $C^1$ 时由 Liouville 指数公式给出，而每个切片 $y |-> Phi(z, y)$ 都是保序同构。给定驱动 $w$，先解约化方程
$ Y_t = x_0 + integral_0^t b(Phi(w_s - w_0, Y_s)) / J(w_s - w_0, Y_s) dif s , $
再由 $X_t = Phi(w_t - w_0, Y_t)$ 复原。常数波动率给出平移 $y + sigma_0 z$，线性波动率给出 $y exp(sigma_0 z)$；当色散流与驱动均为 $C^1$ 时，这一表示与受控常微分方程的解一致。

#definition[Itô 方程的强解][
设概率空间上赋有滤过与一族相互独立的 Brownian 运动 $B$。称适应过程 $X$ 为方程 $dif X_t = b(t, X_t) dif t + sigma(t, X_t) dif B_t$、初值 $xi$ 在 $[0, T]$ 上的强解，若 $X$ 的样本路径几乎必然连续，$X_0 = xi$ 几乎必然成立，并且对每个 $t <= T$，
$ X_t = xi + integral_0^t b(s, X_s) dif s + integral_0^t sigma(s, X_s) dif B_s $
几乎必然成立。
]

#lemma[最大不等式与 Grönwall 估计][
若 $V_t = sum_j integral_0^t H_(dot, j)(s) dif B_s^j$，则
$ bb(E) [sup_(t <= T) norm(V_t)^2] <= 4 sum_(i, j) bb(E) [integral_0^T H_(i j)(s)^2 dif s] . $
由此得到 Itô 积分不等式的 $L^2$ 上确界矩 Grönwall 估计。
]

#theorem[Lipschitz 系数下的强适定性][
若 $b, sigma$ 在每个有限时域上关于状态全局 Lipschitz 且在原点有界，初值 $xi$ 关于零时刻的增广滤过可测，则方程存在全局强解，且强解逐轨道唯一；连续 $L^2$ 依赖成立：若 $xi_n -> xi$ 于 $L^2(P)$，则相应的解满足 $bb(E)[sup_(t <= T) norm(X^n_t - X_t)^2] -> 0$。若把全局 Lipschitz 换成局部 Lipschitz 加线性增长，存在性与唯一性仍然成立。
]

#proof[
全局情形由 Picard 迭代结合上述最大不等式与 Grönwall 估计得到；任意初值的情形按 $norm(xi)$ 的大小分割样本空间后拼接。唯一性用停时把解截断到球上，再使用球上的 Lipschitz 估计。局部情形借助 $1$-Lipschitz 的径向截断化归全局情形。
]
