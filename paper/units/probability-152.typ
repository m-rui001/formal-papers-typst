== 更新过程的 Wald 超出量恒等式与矩阵值更新定理

设 $(Omega, cal(F), P)$ 为概率空间，$H : bb(N) -> Omega -> bb(R)$ 为可测序列。对 $x in bb(R)$ 与 $m in bb(N)$，第 $m$ 步首次越过水平 $x$ 的事件定义为
$ { omega in Omega | (forall i < m, H_i (omega) <= x) and x < H_m (omega) } $。

#lemma[首次穿越事件的分解][对固定的 $x$，这些事件两两不交，故其概率之和不超过 $1$。若 $S_0, S_1, dots$ 为非负到达时刻，则第 $m+1$ 步的首次穿越事件恰为 $lr(\{ S_m <= t < S_(m+1) \})$。此外，若 $G$ 在 $[0, infinity)$ 上单调不减且次可加，$0 <= G(1)$，则对 $x >= 1$ 有 $G(x) <= 2 G(1) x$。]

设 $F$ 为 $bb(R)_(>= 0)$ 上的概率测度，$F(\{0\}) < 1$，记 $U_F = sum_(k >= 0) F^{*k}$ 为更新测度，$m_F (t) = U_F ([0, t]) - 1$ 为更新函数，并以 $mu_1 (F)$、$mu_2 (F)$ 表示 $F$ 的一阶与二阶实矩。

#definition[渐近更新常数与余项][令
$ c_R (F) = 1 / mu_1 (F), quad c'_R (F) = mu_2 (F) / (2 mu_1 (F)^2), $
并定义更新余项 $Delta_F (t) = U_F ([0, t]) - (c_R (F) t + c'_R (F))$，在负半轴上取 $0$。若一阶矩有限，则 $mu_1 (F) > 0$，因而 $c_R (F) > 0$。]

#definition[余项的衰减条件][称 $G : bb(R) -> bb(R)$ 满足参数为 $(c_R, c'_R, kappa, C)$ 的多项式余项界，若 $C > 0$ 且对一切 $x > 0$ 有
$ abs(G(x) - c_R x - c'_R) <= C (1 + x)^(-(kappa - 2)) $；
把右端换成 $C_1 e^(-C_2 x)$（$C_1, C_2 > 0$）即得指数余项界。]

#theorem[Wald 更新超出量恒等式][设 $X_0, X_1, dots$ 为独立同分布的非负随机变量，共同分布为 $F$，$F(\{0\}) < 1$ 且一阶矩有限。记 $S_0 = 0$，$S_(n+1) = S_n + X_n$，$E_t = S_(N(t)+1) - t$ 为时刻 $t$ 的剩余寿命。则 $E_t$ 可积，且
$ bb(E)[t + E_t] = (1 + m_F (t)) mu_1 (F) = U_F ([0, t]) mu_1 (F). $]

#proof[按首次穿越事件把样本空间分解，在每一块上对停止时刻应用 Wald 恒等式，再对步数求和；可积性由更新测度在 $[0, t]$ 上质量有限得到。]

两边除以 $mu_1 (F)$ 得 $U_F ([0, t]) = c_R (F) t + c_R (F) bb(E)[E_t]$。若二阶矩有限，则
$ Delta_F (t) = c_R (F) bb(E)[E_t] - c'_R (F). $

#theorem[余项基本方程][设 $F(\{0\}) < 1$ 且二阶矩有限。则对每个 $t >= 0$，
$ Delta_F (t) = integral_([0, t]) Delta_F (t - u) dif F(u) - c'_R (F) F((t, infinity)) + c_R (F) integral_((t, infinity)) (u - t) dif F(u). $]

#proof[将 $Delta_F$ 的定义代入更新方程 $U_F = delta_0 + F * U_F$，再用 $c_R (F) mu_1 (F) = 1$ 整理尾项。]

#example[Erlang-2 分布][对参数 $lambda > 0$，更新函数有闭式 $m_lambda (x) = (2 lambda x + e^(-2 lambda x) - 1) / 4$，它与 $(lambda / 2) x - 1 / 4$ 的差恰为 $e^(-2 lambda x) / 4$，故满足参数为 $(lambda / 2, -1/4, 1/4, 2 lambda)$ 的指数余项界。]

余项的尾部估计依赖于过剩量的二阶矩：若 $H >= 0$ 可测、$x > 0$、$kappa >= 2$ 且 $H^kappa$ 可积，则
$ integral_(H >= x) (H - x)^2 dif nu <= x^(2 - kappa) integral H^kappa dif nu $；
当指数矩有限时，另有相应的指数型尾部界。

下面转向矩阵值情形。设 $iota$ 为有限指标集。以 $bb(R)$ 上的 Borel 测度为元素的矩阵 $U$ 称为非负 Radon 更新矩阵，若每个 $U_(i j)$ 都是有限测度且在 $(-infinity, 0)$ 上为零；若每个非零元的拓扑支集都不是 $\{0\}$，则称 $U$ 在 $0$ 处非退化。

#definition[矩阵更新测度][定义矩阵加法卷积 $(U * V)_(i j) = sum_k U_(i k) * V_(k j)$、卷积幂 $U^{*0} = op("diag")(delta_0)$、$U^{*(k+1)} = U * U^{*k}$ 以及矩阵更新测度 $W = sum_(k >= 0) U^{*k}$。总质量矩阵 $U(+infinity)$ 与一阶矩矩阵 $M$ 的元素分别为 $U_(i j)(bb(R))$ 与 $integral_0^infinity t dif U_(i j)(t)$，且 $(U^{*k})(+infinity) = U(+infinity)^k$。]

沿状态路径 $eta = [i_1, dots, i_k]$ 的卷积测度给出简单圈（长度至少为 $2$，首尾相同，去掉末项后无重复）的路径测度；所有简单圈路径测度的支集生成的加法子群取拓扑闭包，得到闭更新子群 $cal(G)_U subset bb(R)$。对函数族 $f, z : iota -> bb(R) -> bb(R)$，向量值更新卷积为
$ (U * f)_i (x) = sum_j integral_(t >= 0) f_j (x - t) dif U_(i j)(t), $
相应的更新方程为 $f = z + U * f$（$x >= 0$）。

取离散位移 $U = delta_T A$，即 $U_(i j) = A_(i j) delta_T$。若 $A$ 逐元素非负，则 $U$ 的总质量矩阵为 $A$、一阶矩矩阵为 $T A$，且 $U^{*k} = delta_(k T) A^k$。此时方程 $f(x) = A f(x - T) + z(x)$ 在 $z$ 于 $(-infinity, 0)$ 上为零时有唯一解
$ f_i (x) = sum_(k >= 0) (A^k z(x - k T))_i, $
它与 $W * z$ 恒等。

#theorem[不可约离散位移矩阵更新定理][设 $A$ 为不可约非负矩阵，Perron 根为 $1$，$u$、$v$ 分别为归一化的正右、左 $1$-特征向量且 $v dot u = 1$，$rho$ 为 $A$ 的周期，$T > 0$。若 $z$ 的每个分量在单位区间上的确界可和，则上述解有界，且 $W * z$ 在 $x -> infinity$ 时收敛到由 $u$、$v$、$rho$ 与 $T$ 决定的格点平均。]

#proof[先用离散位移的级数解把问题化为 $A^k$ 的幂平均，再对不可约非负矩阵应用 Perron–Frobenius 分解。]

该结论中的跨度因子 $T$ 不可省略：取 $A = (1)$、$T = 2$、$z = 1_([0, 2))$，其解在 $x >= 0$ 上恒为 $1$。在同样假设下还有 Blackwell 型的区间极限：存在适当的格点平移 $t_(i j)$ 与由 $u_i$、$v_j$ 决定的常数 $c_(i j)$，使
$ W_(i j) (x + t_(i j) T, x + t_(i j) T + rho T] -> rho c_(i j). $

#theorem[非格点向量更新定理][设 $W$ 为局部有限的 Borel 测度矩阵，且对每个 $h > 0$ 有 $W_(i j) (x, x + h] -> h B_(i j)$。若 $z$ 的各分量 Borel 可测且直接 Riemann 可积，则
$ lim_(x -> infinity) sum_j integral z_j (x - t) dif W_(i j)(t) = sum_j B_(i j) integral z_j. $]

#proof[先对区间的示性函数使用 Blackwell 极限，再用直接 Riemann 可积函数的阶梯函数逼近；单位区间确界可和的函数在 $+infinity$ 处趋于 $0$，保证余项消失。]

格点情形有平行的结论：若 $W_(i j)$ 的支集落在平移格点 $a_(i j) + rho bb(Z)$ 上且单点质量有限，则由 Blackwell 区间极限同样得到相应的格点平均。例如 $delta_2$ 乘以二阶交换矩阵是非退化的非负 Radon 矩阵，其闭更新子群为 $4 bb(Z)$；而 $delta_0$ 乘以单位矩阵在 $0$ 处退化。
