== 岭回归与稳健估计

设 $iota$ 与 $kappa$ 为有限指标集，$X$ 为实设计矩阵，$y$ 为响应向量，$lambda >= 0$ 为正则化参数，记 $G_lambda (X) = X^"T" X + lambda I_kappa$。

#definition[岭回归目标][罚平方损失为
$ J_lambda (beta) = sum_(i in iota) (y_i - (X beta)_i)^2 + lambda sum_(j in kappa) beta_j^2. $
当 $lambda > 0$ 时，岭估计定义为 $hat(beta)_lambda = G_lambda (X)^(-1) X^"T" y$，相应残差为 $hat(e)_lambda = y - X hat(beta)_lambda$。]

#theorem[岭估计的唯一最优性][若 $lambda > 0$，则 $G_lambda (X)$ 对称正定且可逆，$hat(beta)_lambda$ 是 $J_lambda$ 在 $bb(R)^kappa$ 上的唯一全局极小点，即对一切 $beta != hat(beta)_lambda$ 有 $J_lambda (hat(beta)_lambda) < J_lambda (beta)$。它满足正则化正规方程 $G_lambda (X) hat(beta)_lambda = X^"T" y$，从而 $X^"T" hat(e)_lambda = lambda hat(beta)_lambda$。]
#proof[二次型恒等式 $v^"T" G_lambda (X) v = norm(X v)^2 + lambda norm(v)^2$ 给出正定性与可逆性。在任一正规方程解 $beta_0$ 处展开目标函数，得超额恒等式 $J_lambda (beta) - J_lambda (beta_0) = (beta - beta_0)^"T" G_lambda (X) (beta - beta_0)$；取 $beta_0 = hat(beta)_lambda$ 即得结论。]

岭估计对响应向量线性，多输出时逐列作用于响应矩阵，并在 $lambda = 0$ 处退化为最小二乘估计；列亏格时罚项给出收缩界 $lambda norm(hat(beta)_lambda)^2 <= norm(y)^2$。

稳健性部分以污染模型为起点。

#definition[污染邻域与修剪集][设 $P_0$ 为概率测度，$alpha in [0, 1]$。Huber 污染邻域 $cal(V)_alpha (P_0)$ 由所有形如 $(1 - alpha) P_0 + alpha Q$ 的概率测度组成，其中 $Q$ 为任意概率测度。概率测度 $P$ 的 $alpha$-修剪集 $R_alpha (P)$ 由满足 $(1 - alpha) P' (B) <= P (B)$（对一切可测集 $B$）的概率测度 $P'$ 组成。]

#theorem[污染与修剪的对偶][设 $alpha in [0, 1)$，$P$、$P_0$ 为概率测度。则 $P in cal(V)_alpha (P_0)$ 当且仅当 $P_0 in R_alpha (P)$。又 $P' in R_alpha (P)$ 当且仅当 $P'$ 关于 $P$ 绝对连续且 $dif P' / dif P <= (1 - alpha)^(-1)$ 几乎处处成立，也当且仅当存在取值于 $[0, 1]$ 的可测权 $w$ 使 $P'(B) = (1 - alpha)^(-1) integral_B w dif P$ 对一切可测集 $B$ 成立。同一邻域中的两个概率测度的总变差距离不超过 $2 alpha$；反之，总变差距离不超过 $2 alpha$ 等价于 $R_alpha (P) inter R_alpha (Q) != emptyset$。]
#proof[三种刻画由 Radon–Nikodym 定理与测度分解相互转换，对偶性则是分解 $P = (1 - alpha) P_0 + alpha Q$ 的改写；总变差的断言归结为取两测度的公共部分。]

在实直线上，这些关系经分布函数传递：$P in cal(V)_alpha (P_0)$ 当且仅当 $P$ 的分布函数形如 $(1 - alpha) F_0 + alpha G$，其中 $G$ 为分布函数；而 $P_0 in R_alpha (P)$ 当且仅当对一切 $x <= y$ 有 $(1 - alpha)(F_0 (y) - F_0 (x)) <= F (y) - F (x)$。两者还关于凸组合封闭。

Huber 损失 $ell_gamma$ 在 $abs(u) <= gamma$ 时取 $u^2 / 2$，其外取 $gamma (abs(u) - gamma / 2)$；它处处可微，导数 $psi_gamma (u) = max(-gamma, min(gamma, u))$ 全局 $1$-Lipschitz，且 $ell_gamma (u) <= min(u^2 / 2, gamma abs(u))$。若 $bb(E)[abs(epsilon)^(1 + kappa)] <= v$ 且 $0 <= kappa <= 1$，则 $bb(E)[psi_gamma (epsilon)^2] <= 2 v gamma^(1 - kappa)$，条件矩的版本同样成立。在实内积空间上，罚 Huber 经验目标
$ abs(s)^(-1) sum_(i in s) ell_gamma (y_i - chevron.l X_i, f chevron.r) + lambda norm(f)^2 $
是 $2 lambda$-强凸的，故在完备 Hilbert 空间中当 $lambda > 0$ 时有唯一极小元 $hat(f)$，并满足 $abs(s)^(-1) sum_(i in s) psi_gamma (y_i - chevron.l X_i, hat(f) chevron.r) X_i = 2 lambda hat(f)$。

#definition[散布 M 估计][称 $rho : bb(R) -> bb(R)$ 为散布损失函数，若它在 $[0, infinity)$ 上连续、单调不减，且 $x mapsto rho (exp x)$ 在 $bb(R)$ 上凸。设 $Y$ 为复数据矩阵，$n$ 为观测数，$S$ 为正定 Hermite 矩阵，散布 M 估计目标为
$ L_(rho, b) (Y, S) = (b n)^(-1) sum_(ell) rho (upright("Re") (y_ell^"H" S^(-1) y_ell)) - log (upright("Re") op("det") S^(-1)). $]

高斯损失 $rho (t) = t$ 的权函数恒为 $1$；Huber 损失在阈值 $c^2$ 内取 $t$，其外取 $c^2 (log(t / c^2) + 1)$，权函数在阈值外为 $c^2 / t$；多元 $t$ 损失为 $frac(nu + 2 N, 2) log(nu + 2 t)$，权函数为 $(nu + 2 N) / (nu + 2 t)$。三者都属于上述损失类，其权函数单调不增且有界。Tyler 损失 $N log t$ 是极限情形：当 $nu -> 0^+$ 时多元 $t$ 损失趋于它（相差常数 $N log 2$），但它不能延拓为散布损失函数。
#theorem[高斯极小与 Tyler 尺度不变性][在高斯损失下，若样本协方差矩阵 $Sigma_Y$ 正定，则 $Sigma_Y$ 是 $L_(rho, 1) (Y, dot)$ 在正定矩阵中的唯一极小点。Tyler 目标在 $S mapsto alpha S$（$alpha > 0$）下不变，其一致性因子则按 $alpha$ 齐次。若 $rho$ 在各 Mahalanobis 距离处可微、导数为 $u$，则沿秩一 Hermite 扰动 $S_0 + t a a^"H"$ 的一阶方向导数给出 Jaffer 必要条件：$t = 0$ 为局部极小点时 $a^"H" S_0^(-1) a = a^"H" S_0^(-1) R_Y S_0^(-1) a$，其中 $R_Y$ 为以 $u$ 加权的样本协方差矩阵。]
#proof[高斯情形把目标化为加权平方损失与行列式项之差，由矩阵的算术—几何平均型不等式取等即得唯一性。Tyler 情形由 $y^"H" (alpha S)^(-1) y = alpha^(-1) y^"H" S^(-1) y$ 直接得到。必要条件由求逆与对数行列式的方向导数公式展开后令一阶项为零得到。]

Lugosi–Mendelson 截尾均值把样本分成两半，在前半样本上取经验分位数作截断区间，在后半样本上对截断后的观测取平均。独立指示变量之和的 Bernstein 上下尾界、Chebyshev 外分位数下界与二阶矩内分位数上界保证阈值以高概率落在内点区间内，并给出截断变量的偏差界与方差界。由此，在强对抗污染下存在显式可测的良性内点集，估计量在其上对任意污染不变，并满足非渐近的次高斯浓度不等式；在随机 Huber 污染下取自适应截断水平可得同样结论。去掉污染水平保护时结论失效。

一维几何中位数恰为两个中心次序统计量之间的闭区间。若至少 $(1 - alpha) N$ 个观测落在以 $mu$ 为中心、半径 $rho$ 的区间内，$alpha < 1 / 2$，则以样本中位数为锚点、取最近的 $k$ 个观测所得的截尾均值与内点均值之差不超过 $frac(4 alpha, 1 - alpha) rho$；逐坐标施行则给出欧氏空间中的相应 $L^2$ 界。

分位数损失 $abs(tau - bb(1)_(nu < 0)) abs(nu)$ 的期望风险以 $tau$ 分位数为极小点：$theta$ 极小当且仅当 $mu((-infinity, theta)) <= tau <= mu((-infinity, theta])$。乘以 Huber 损失得到的非对称光滑版本在 $kappa -> 0^+$ 时按比例 $kappa$ 收敛于分位数损失，其极小点由相应的积分方程刻画。以中点水平 $(2 i + 1) / (2 N)$ 构成的阶梯分位数函数在 $L^1 (0, 1)$ 误差下最优，这正是 $1$-Wasserstein 逼近的离散版本。

最后，在可数生成的可测空间上，Yatracos 选择规则由两两候选之间的近似总变差区分事件与样本频率的集中给出 $3$-稳健保证：样本量取 $ceil(9 (2 log m + log(2 / delta)) / (2 epsilon^2))$ 时，所选分布与目标的距离不超过 $3$ 倍最优候选距离加 $epsilon$，概率至少 $1 - delta$。把候选密度量化成胞腔并按经验胞腔频率作凸组合，则得到不必落在候选族内的 $2$-稳健选择，其样本量随网格数的 $m$ 次幂增长。估计量序列称为定性稳健，若 $theta mapsto P_theta$ 经估计量诱导的分布族在参数集上等度连续；渐近稳健与有限样本稳健分别要求对充分大的样本量一致成立，以及带显式模的一致性。
