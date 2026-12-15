== 变分稳定性与 Wasserstein 分布鲁棒对偶

本节研究参数优化在采样、扰动与收敛下的稳定性，并给出最优传输模糊集上的强对偶。

#definition[采样半无穷问题][
设 $W,E$ 为实向量空间，$P subset.eq W$，$X subset.eq E$，$J: W -> bb(R)$，$g: I times W -> E$，$S subset.eq I$。全半无穷可行集与最优值为
$ F_S = lr(\{w in P | forall t in S, thin g(t, w) in X\}), quad v_S = inf_(w in F_S) J(w). $
对样本 $T: iota -> S$，令 $T_i = T(i)$，置
$ F_T = lr(\{w in P | forall i, thin g(T_i, w) in X\}), quad v_T = inf_(w in F_T) J(w). $
因为 $F_T supset.eq F_S$，总有 $v_T <= v_S$。
]

#theorem[有限样本约化与正则化][
若 $P$ 紧、$X$ 闭且各 $g(t,dot.op)$ 连续，则两类可行集紧；当 $P,X$ 凸且 $g(t,dot.op)$ 仿射时它们凸，故连续 $J$ 在非空紧可行集上达到最小值。若约束经 $m$ 维线性映射分解，则 Helly 原理表明：全不可行性、任一低于 $v_S$ 的严格下界，以及连续样本值的最优恢复，均可在至多 $m+1$ 个样本上检测；对线性子空间型约束，$m$ 个样本即可稳定核并精确恢复最优值。存在内点 Slater 条件时，$T mapsto v_T$ 连续。若 $eta$ 连续严格凸且 $w_*$ 是 $J$ 的最优解中使 $eta$ 最小者，则 $J + epsilon eta$ 的唯一极小点当 $epsilon -> 0^+$ 时收敛于 $w_*$。
]

对约束 $psi_i(w) <= 0$，若约束族在闭可行域上等度连续，则外逼近序列的任一聚点可行，目标连续时该聚点最优；缺少等度连续性时结论会失效。$Gamma$-收敛中，等度强制性保证紧性，进而保证极小值与近似极小点收敛；在第一可数空间上，它等价于上图及特征函数下水平集的 Painlevé–Kuratowski 收敛，图形收敛则给出广义方程解集的外稳定与内恢复。完全正则空间上的 Kenderov–Revalski 变分原则说明，下半连续有下界的泛函经小连续扰动具有强极小；反之，该原则刻画 Tychonoff 空间。

对参数问题 $inf \{g(x,y) | y in Y, thin H(x,y) in D\}$，记
$ V(x,u) = inf_(y in Y, thin H(x,y)+u in D) g(x,y), quad P(x,lambda) = inf_(y in Y) lr( g(x,y) + lambda op("dist")(H(x,y), D) r). $

#theorem[精确罚化][
设 $D != emptyset$ 且 $lambda >= 0$。线性误差界
$ V(x,0) <= V(x,u) + lambda norm(u) $ 对所有 $u$
成立，当且仅当 $P(x,lambda) = V(x,0)$。该性质一旦成立便对所有更大的罚参数保持。若 $g(x,dot.op)$ 为 $kappa_1$-Lipschitz，且 $H(x,dot.op)$ 到可行集有常数 $kappa_2$ 的度量误差界，则阈值 $kappa_1 kappa_2$ 可取。
]

对伪度量空间的子集定义非对称超距
$ "exs"(C,D) = sup_(x in C) inf_(y in D) d(x,y), quad "exs"_rho(C,D) = "exs"(C inter overline(B)(0,rho), D), $
以及截断 Hausdorff 距离 $d_rho(C,D) = max\{ "exs"_rho(C,D), "exs"_rho(D,C)\}$。当目标图为闭集时，扰动图与原图的截断超距连同残差容差若小于 $epsilon$，则相应近似解集到精确解集有定量误差界；广义方程 $0 in S(x)$ 的扰动同样满足该结论。

#theorem[次微分图的定量稳定][
在实 Hilbert 空间上，$Gamma_0$ 函数的次微分图具有定量 Attouch–Wets 稳定性：若原点至 $f,g$ 及其共轭函数的上图的距离均小于 $rho$，则子微分图的双侧 $rho$-截断超距由原函数图的截断超距按显式 Hölder 系数控制。没有共轭函数界时只能得到依赖目标函数的单侧界，且一维反例说明这种依赖不可去除。Mosco 收敛保证 Moreau–Yosida 包络、邻近算子及次微分图稳定，并与共轭函数的 Mosco 收敛等价，即 Wijsman 对偶定理。
]

#definition[最优传输模糊球][
设 $c: Xi times Xi -> bb(R)_(>= 0)$ 可测，$mu_0$ 为参考概率测度。成本预算 $epsilon$、支撑 $S$ 的模糊球为
$ cal(B)_c(S; mu_0, epsilon) = lr(\{ Q | Q(S^c)=0, thin inf_(pi in Pi(mu_0,Q)) integral c dif pi <= epsilon \}). $
取 $c(x,y)=d(x,y)^p$、预算 $rho^p$ 即得半径 $rho$ 的 $p$-Wasserstein 球。若 $P_0 = sum_i w_i delta_(xi_i)$ 是有限支撑经验测度，其中 $w_i >= 0$ 且 $sum_i w_i = 1$，相应模糊球以 $P_0$ 为中心。
]

#theorem[最优传输强对偶][
设 $P_0 = sum_i w_i delta_(xi_i)$，且各支撑点 $xi_i in S$。对适当可积并在 $S$ 上有界的可测 $f$，以及满足 $c(x,x)=0$ 的可测成本，令
$ Phi(lambda) = lambda epsilon + sum_i w_i sup_(xi in S) lr( f(xi) - lambda c(xi_i, xi) r), quad lambda >= 0. $
弱对偶给出
$ sup_(Q in cal(B)_c(S; P_0, epsilon)) integral f dif Q <= inf_(lambda >= 0) Phi(lambda). $
当 $epsilon > 0$ 且相应可积性与有界性成立时，等号成立且右端在有限时达到。对 $p=1$ 的线性增长、$p=2$ 的二次增长及 $1 <= p < infinity$ 的线性增长目标，分别得到相应 $p$-Wasserstein 强对偶；$p=1$ 时全局 Lipschitz 目标还可容许 $epsilon = 0$。若 $S$ 为多面体且 $f$ 是有限个仿射函数之极大，则对偶化为有限维线性规划，$p=1$ 时呈现坐标箱约束；若 $f$ 为有限极大凹函数，Slater 条件给出最优值意义下的强对偶，而不要求原问题达到。
]

在闭球紧的 Borel 度量空间上，闭支撑且指数非零的 Wasserstein 球弱紧且概率一致紧；支撑不闭时弱紧性可以失败，$p=1$ 的球则对凸组合封闭。有限维坐标表示下，逐坐标线性泛函的对偶范数由 Hölder 共轭指数给出。
