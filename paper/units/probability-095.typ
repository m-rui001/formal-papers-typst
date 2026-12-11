== 长程相关与 Malliavin 分析

设 $H$ 为实内积空间，$(Omega, P)$ 为概率空间。线性映射 $W : H -> (Omega -> bb(R))$ 若使每个 $W h$ 可测且服从均值为 $0$、方差为 $norm(h)^2$ 的正态分布，则称为 $H$ 上的等距正态过程。此时 $bb(E)[W h] = 0$，$bb(E)[W h_1 W h_2] = lr(chevron.l h_1, h_2 chevron.r)$，故 $W$ 给出 $H$ 到 $L^2(P)$ 的线性等距。Wick 指数 $cal(E)_h = exp(W h - frac(norm(h)^2, 2))$ 平方可积、期望为 $1$，且 $bb(E)[cal(E)_(h_1) cal(E)_(h_2)] = exp(lr(chevron.l h_1, h_2 chevron.r))$。

#definition[Hermite 系数与 Hermite 秩][记 $gamma$ 为标准正态测度，$H_q$ 为概率论者的 Hermite 多项式，$J_q(G) = integral G(x) H_q(x) dif gamma(x)$。若 $G in L^2(gamma)$，$m >= 1$，对 $1 <= q < m$ 有 $J_q(G) = 0$ 而 $J_m(G) != 0$，则称 $G$ 的 Hermite 秩为 $m$。若每个次水平集示性函数 $bb(1)_(G <= x)$ 的低于 $m$ 阶系数均为零，而某个阈值处 $m$ 阶系数非零，则称 $G$ 的示性 Hermite 秩为 $m$。]

#theorem[Mehler–Hermite 协方差展开][设 $(X, Y)$ 为零均值、单位方差、相关系数为 $rho$ 的联合正态对，$f, g in L^2(gamma)$。则 $bb(E)[f(X) g(Y)] = sum_(q >= 0) frac(J_q(f) J_q(g), q!) rho^q$，中心化形式只保留 $q >= 1$ 的项。特别地，对单位向量 $h_1, h_2$ 有 $bb(E)[H_m(W h_1) H_n(W h_2)] = cases(m! rho^m & "若" m = n, 0 & "否则")$，其中 $rho = lr(chevron.l h_1, h_2 chevron.r)$。若 $f$ 的系数在 $k$ 阶以下全为零，则协方差绝对值不超过 $abs(rho)^k$ 与尾部 Bessel 和之积。]

四变量情形按配对图展开：期望 $bb(E)[product_(i=1)^4 H_m(X_i)]$ 是对满足 $a + b + c = m$ 的三元组求和，权为 $(m!)^4 / ((a!)^2 (b!)^2 (c!)^2)$；减去两组不交配对之积恰去掉非连通图。三个二阶 Hermite 多项式之积的期望恰为 $8 R_(12) R_(23) R_(31)$，而倾斜指数矩满足 $bb(E)[product_i exp(t_i X_i - frac(t_i^2, 2))] = exp(sum_(i < j) t_i t_j R_(i j))$。

在乘积空间 $(bb(R)^iota, gamma^iota)$ 上，归一化多元 Hermite 多项式 $Psi_a (x) = product_i H_(a_i)(x_i) / sqrt(a_i!)$ 构成正交基。记 $cal(H)_n$ 为由 $abs(a) = n$ 的 $Psi_a$ 张成的第 $n$ 阶 Wiener–Itô 混沌子空间，$J_n$ 为到它的正交投影。

#theorem[Wiener–Itô 混沌分解][对每个 $F in L^2(gamma^iota)$，有 $F = sum_(n >= 0) J_n F$，$norm(F)^2 = sum_(n >= 0) norm(J_n F)^2$ 以及 $"Var"(F) = sum_(n >= 0) norm(J_(n+1) F)^2$；各阶混沌子空间两两正交，且 $J_m J_n = delta_(m n) J_n$。]

谱 Ornstein–Uhlenbeck 半群 $T_t$ 在 $Psi_a$ 上乘以 $exp(- abs(a) t)$，它是自伴压缩半群，并与 $J_n$ 交换；若 $J_0 F = 0$，则 $norm(T_t F)^2 <= exp(-2 t) norm(F)^2$。Dirichlet 能 $cal(E)(F) = sum_a abs(a) abs(hat(F)(a))^2 = sum_(n >= 1) n norm(J_n F)^2$。

#theorem[谱 Poincaré 不等式][若 $cal(E)(F) < infinity$，则 $"Var"(F) <= cal(E)(F)$，等号成立当且仅当对一切 $n >= 2$ 有 $J_n F = 0$。]

Nelson–Bonami 超压缩性给出：若 $Z in cal(H)_k$ 且 $p >= 2$，则 $norm(Z)_p <= (p - 1)^(k/2) norm(Z)_2$；对次数不超过 $q$ 的多元多项式与非齐次混沌元，常数换成 $(q + 1)(p - 1)^(q/2)$，Janson 矩不等式则给出 $norm(P)_p <= (p - 1)^(d/2) norm(P)_2$。

Malliavin 演算在有限坐标空间上展开：经典梯度 $(D F)_i = partial_i F$、Skorokhod 散度 $delta(u) = sum_i (x_i u_i - partial_i u_i)$、Ornstein–Uhlenbeck 算子 $L F = sum_i (partial_i^2 F - x_i partial_i F)$，以容许观测量为检验函数得到弱定义，弱导数与弱散度在 $L^2$ 中唯一。分部积分及其迭代形式 $integral H_alpha f dif gamma^iota = integral partial^alpha f dif gamma^iota$（要求各阶偏导具指数增长）给出 Hermite 多项式与偏导的对偶。乘积法则 $delta(F u) = F delta(u) - lr(chevron.l D F, u chevron.r)$、分解 $L = - delta D$、交换关系 $[partial_i, delta_j] = delta_(i j)$ 与 Meyer 等距恒等式成立；对导数有界的 $C^1$ 函数 $psi$ 有链式法则 $D psi(F) = psi'(F) D F$。

#proposition[Malliavin–Sobolev 空间的谱刻画][$F$ 属于 $bb(D)^(1,2)(gamma^iota)$ 当且仅当 $sum_a abs(a) abs(hat(F)(a))^2 < infinity$，此时 $sum_i norm(D_i F)_2^2 = sum_a abs(a) abs(hat(F)(a))^2$。]

设 $P_k$ 为对前 $k$ 个坐标取条件期望的投影，$Delta_k = P_(k+1) - P_k$。则 $F - bb(E)[F] = sum_k Delta_k F$，各增量两两正交；对无平方多重指标的 Hermite 组合，有精确的 Clark–Ocone 表示 $F = bb(E)[F] + sum_k (P_k partial_k F)(x) x_k$，并由此得到方差夹逼 $sum_k integral (P_k partial_k F)^2 dif gamma^d <= "Var"(F) <= sum_k integral (partial_k F)^2 dif gamma^d$。

记 $K = (-L)^(-1)$ 为谱伪逆，它在零阶混沌上为零、在 $n$ 阶混沌上乘以 $n^(-1)$，Malliavin–Stein 权为 $W_F = sum_i (D_i F)(D_i K F)$。它可积且 $integral W_F dif gamma^iota = "Var"(F)$，在 $n$ 阶混沌上化为 $frac(1, n) sum_i (D_i F)^2$。

#theorem[Nourdin–Peccati 正态逼近][设 $F in bb(D)^(1,2)(gamma^iota)$ 中心化，$psi in C^1(bb(R))$ 导数有界，则 $integral F psi(F) dif gamma^iota = integral psi'(F) W_F dif gamma^iota$。于是对 $1$-Lipschitz 的 $h$ 及标准正态变量 $Z$ 有 $abs(bb(E)[h(F)] - bb(E)[h(Z)]) <= sqrt(frac(2, pi)) integral abs(1 - W_F) dif gamma^iota$；取示性函数得 Kolmogorov 界 $sup_z abs(P(F <= z) - Phi(z)) <= integral abs(1 - W_F) dif gamma^iota$。]

#definition[长程相关协方差序列][实序列 $r$ 称为记忆指数 $D in (0, 1)$、缓变因子 $L$ 的长程相关协方差序列，若 $L$ 可测且缓变，并且 $r(k) / (k^(-D) L(k)) -> 1$（$k -> infinity$）。]

当 $1/2 < H < 1$ 时，分数高斯噪声增量的相关序列 $r(k) = frac((k + 1)^(2H) - 2 k^(2H) + abs(k - 1)^(2H), 2)$ 是记忆指数 $D = 2 - 2H$、缓变因子为常数 $H(2H - 1)$ 的长程相关序列。Karamata 幂和渐近给出 $sum_(k < n) k^(-alpha) L(k) tilde frac(n^(1 - alpha) L(n), 1 - alpha)$（$alpha < 1$），相应的 Toeplitz 双重和极限为 $2 / ((1 - alpha)(2 - alpha))$。

#theorem[Hermite 部分和的方差渐近][设 $(X_i)$ 为协方差序列 $r$ 的平稳中心化单位方差高斯序列，$m D < 1$。则 $bb(E)[(sum_(i < n) H_m(X_i))^2] = m! sum_(i, j < n) r(abs(i - j))^m$，且该量与 $n^(2 - m D) L(n)^m$ 之比趋于 $frac(2 m!, (1 - m D)(2 - m D))$。]

若 $r(k) > 0$ 对一切 $k$ 成立，则二阶 Hermite 部分和的三阶矩严格为正，故其分布不可能是正态的。块长 $l(n) -> infinity$ 且 $l(n) = O(n^(1 - epsilon))$ 时，跨块的四重图和以多项式速率衰减。

在 Bernoulli 空间 $Omega = lr(\{ -1, 1 \})^bb(N)$ 上取参数序列 $p_n in (0, 1)$ 所决定的乘积测度 $bb(P)_p$，标准化坐标 $Z_n$ 相互独立、零均值、单位二阶矩，而 Walsh 混沌单项式 $Z_sigma = product_(j in sigma) Z_j$（$sigma$ 取遍有限子集）构成 $L^2(bb(P)_p)$ 的正交基。消灭算子 $partial_k$ 与产生算子 $partial_k^*$ 满足 $partial_k^2 = 0$ 与 $partial_k partial_k^* + partial_k^* partial_k = 1$，不同时刻的算子彼此交换；移位 $S_k = partial_k^* + partial_k$ 是自伴对合，数算子 $N_k = partial_k^* partial_k$ 是投影。支撑在 $lr(\{ 0, dots, n \})$ 内的单项式张成维数为 $2^(n + 1)$ 的闭子空间，其正交投影强收敛于恒等。

有限样本的 Rademacher 对称化给出单调族的极大不等式：线性型的二阶矩恒等式与四阶矩界成立，配合单调二进链式法，得到与维数无关的 $L^2$、$L^1$ 上界，适用于移动块自助法的单调经验计数过程。
