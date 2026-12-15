== 高阶差分离散、程函方程与曲线坐标求和分部

本节讨论非均匀网格与曲线坐标块上的高阶差分离散。设 $M$ 为加法交换群，$V$ 为实向量空间。

#definition[中心差分算子][
设 $h in M$，$u: M -> V$。置 $delta_h^0 u = u$，并对 $k >= 0$ 定义
$ delta_h^(2(k+1)) u(x) = delta_h^(2k) u(x + h) - 2 delta_h^(2k) u(x) + delta_h^(2k) u(x - h). $
另置
$ D_h u(x) = frac(1, 2) lr((u(x + h) - u(x - h))), $
这里 $D_h$ 的幂指算子复合，并记 $D_h delta_h^(2k) u = D_h(lr(delta_h^(2k) u))$。在 $bb(Z)^2$ 上分别沿两坐标轴作用并相加，即得二维偶阶中心差分。]

这些算子具有二项式闭式，除零阶外消去常数，且 $delta_h^(2k) u(x)$ 只依赖 $abs(m) <= k$ 处的 $u(x + m h)$。一阶平均差分满足七点恒等式
$ D_h^3 = D_h delta_h^2 + frac(1, 4) D_h delta_h^4. $

#theorem[中心展开的任意阶一致性][
令 $c_k$ 由
$ (2 op("arsinh")(z / 2))^2 = sum_(k=1)^infinity c_k z^(2k) $
确定，并置
$ L_p(h) u(x) = frac(1, h^2) sum_(k=1)^p c_k delta_h^(2k) u(x). $
若 $u in C^(2p+2)$，则当 $h -> 0$ 时
$ L_p(h) u(x) - u''(x) = O(h^(2p)). $
该公式对次数小于 $2p+2$ 的多项式精确，且在 $u(t) = t^(2p+2)$ 上首个未消去项的系数非零，因而此阶数不可改进。]

对 $r$ 个候选子模板，给定最优线性权 $d_k > 0$、$sum_k d_k = 1$、光滑指标 $beta_k >= 0$ 与 $epsilon > 0$，定义 Jiang–Shu 权
$ alpha_k = frac(d_k, (epsilon + beta_k)^2), quad omega_k = frac(alpha_k, sum_l alpha_l), $
以及重构 $R_epsilon(s) = sum_k omega_k s_k$。光滑指标可取子模板重构多项式导数的 $L^2(-1, 0)$ 指标或等价差分指标；五、七、九阶情形分别取相应的最优线性权。

#theorem[加权本质无振荡权与导数模板][
设 $d_k > 0$、$sum_k d_k = 1$、$beta_k >= 0$、$epsilon > 0$。则 $omega_k > 0$ 且 $sum_k omega_k = 1$；当各 $beta_k$ 相等时恢复 $omega_k = d_k$。重构 $R_epsilon(s)$ 保持常数、与常数平移等变，并落在 $op("min")_k s_k$ 与 $op("max")_k s_k$ 之间。若节点权 $w_j$ 与偏移 $xi_j$ 满足 $sum_j w_j xi_j = 1$，且对 $0 <= m <= p$、$m != 1$ 有 $sum_j w_j xi_j^m = 0$，则相应差分算子对次数不超过 $p$ 的多项式精确，并对 $C^(p+1)$ 函数达到 $O(h^p)$ 一致性。五、七、九阶重构的子模板精度分别为三、四、五阶，其最优线性组合分别达到五、七、九阶；在跳跃附近，非线性权集中于光滑子模板。单元平均重构与 Lax–Friedrichs 数值 Hamiltonian 的一致性、单调性和 Lipschitz 连续性也由此得到保证。]

程函方程的局部推进由扩展正值部分描述。令 $a$ 为实数或 $+infinity$，置
$ d_a(t) = cases(0 & a = +infinity, op("max")(t - a, 0) & a in bb(R)). $
在 $d$ 维正交网格上，设间距 $Delta_nu > 0$，邻点值 $m_nu$ 可等于 $+infinity$，定义 Godunov 上风残量
$ G_Delta(m, t) = sum_(nu=1)^d lr((frac(d_(m_nu)(t), Delta_nu)))^2. $
称 $t$ 为因果局部根，如果存在 $nu$ 使 $m_nu < t$，且 $G_Delta(m, t) = f^(-2)$。

#theorem[Godunov 局部程函方程][
设 $Delta_nu > 0$、$f > 0$。若至少一个邻点有限，则因果局部根存在且唯一，记为 $T_Delta(m, f)$；若所有邻点均为 $+infinity$，规定 $T_Delta(m, f) = +infinity$。有限时有 $T_Delta(m, f) > op("min")_nu m_nu$，且
$ T_Delta(m, f) <= t <=> f^(-2) <= G_Delta(m, t), $
$ t <= T_Delta(m, f) <=> G_Delta(m, t) <= f^(-2). $
$T_Delta$ 关于 $m$ 单调，关于 $f$ 反单调，并在邻点同时平移常数时向同一方向平移。特别地，一维解为 $m_0 + Delta_0 / f$（允许 $m_0 = +infinity$），且 $T_Delta$ 只依赖严格上风方向中低于根的邻点值。]

连续情形下，沿单位法向分解速度可得程函方程 $norm(op("grad") phi) = 1 / F$。径向穿越时间
$ phi(x) = frac(norm(x - c) - R, F) $
在 $x != c$ 处满足该方程；两个径向解的极小包络在等距冲击线之外仍满足同一方程，而在源点或冲击线上不可微。

对正权函数 $g$，设 $1 / g$ 可积，置 $S(x) = integral_a^x frac(1, g(s)) dif s$、$S_T = S(b)$ 及 $xi(x) = S(x) / S_T$，并将其反函数记为 $X$。

#theorem[等分布网格与加权刚度][
若 $a < b$ 且 $g > 0$，则 $xi$ 严格递增，并将 $[a, b]$ 双射到 $[0, 1]$；反函数 $X$ 连续且满足
$ X'(xi) = S_T g(X(xi)). $
取节点 $x_i = X(i / N)$，则 $x_0 < x_1 < dots < x_N$，并且
$ integral_(x_i)^(x_(i+1)) frac(1, g(s)) dif s = frac(S_T, N). $
若 $m <= g <= M$，则 $(S_T / N) m <= x_(i+1) - x_i <= (S_T / N) M$。对非均匀步长 $h_L, h_R$，满足 Taylor 矩条件的三点一阶差分具有 $O(h_L h_R)$ 误差，二阶差分具有 $O(h_L + h_R)$ 截断界；在网格节点上，以 $w_i = (h_i + h_(i+1)) / 2$ 加权的二阶刚度
$ K_x = -op("diag")(w) D_(2,x) = R_m op("diag")(h_j^(-1)) R_m^T $
对称正定，其中 $R_m$ 为相邻差分矩阵；相应的二维变网格薛定谔算子也加权正定。]

最后考虑曲线坐标块上的连续求和分部。设 $H = op("diag")(omega)$ 与一维微分矩阵 $D_1$ 满足 $H D_1 + D_1^T H$ 等于仅首、末对角元为 $-1$ 与 $1$ 的对角矩阵；Gauss–Lobatto–Legendre 配置及相应物理区间配置均满足此式。张量积后，给定 $J > 0$ 的曲线坐标映射，取体积范数 $tilde(H) = op("diag")(omega_i omega_j J_(i j))$。

#theorem[曲线网格上的 Green 恒等式与声波能量平衡][
当一维配置为对角范数求和分部时，曲线坐标下的离散拉普拉斯满足 Green 第一恒等式：体积分部项化为负的坐标导数能量，仅余边界面法向导数项；多块网格中，协调界面上的惩罚项相互抵消，去重后的整体算子给出同一恒等式。约束矩阵 $L$ 的正交投影
$ P = I - H^(-1) L^T lr((L H^(-1) L^T))^(-1) L $
满足 $L P = 0$、$P^2 = P$、$P^T H = H P$，并在 $L$ 的零空间上为恒等。对声波方程的半离散解，离散能量
$ E = (v')^T H_(Omega) v' + c^2 (D_x E P v)^T H^+ (D_x E P v) + c^2 (D_y E P v)^T H^+ (D_y E P v) $
满足精确平衡，其变化率等于边界吸收项的负二次型；当 $c >= 0$ 且边界范数半正定时能量不增，从而零初值解唯一。]
