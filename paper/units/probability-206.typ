== 折扣马尔可夫博弈：正则化对偶、遍历极限与 Blackwell 最优性

#definition[马尔可夫博弈与正则化策略值][
设 $S$、$A$、$B$ 为有限集。映射 $P : S times A times B times S -> bb(R)$ 称为马尔可夫博弈核，如果对每个 $(a, b)$，矩阵 $(P(s, a, b, s'))_(s, s' in S)$ 行随机。实矩阵 $x in bb(R)^(S times A)$ 是行随机策略，当且仅当每个 $x_s$ 是 $A$ 上的概率分布；$y in bb(R)^(S times B)$ 同理。给定代价核 $c$，令
$ c_(x, y)(s) = sum_(a in A) sum_(b in B) x(s, a) y(s, b) c(s, a, b), quad P_(x, y)(s, s') = sum_(a in A) sum_(b in B) x(s, a) y(s, b) P(s, a, b, s'). $
设 $w_A$、$w_B$ 分别为两方的凸、凹正则项，记 $h_(x, y)(s) = w_A(x_s) - w_B(y_s)$。对 $0 <= gamma < 1$ 与 $tau in bb(R)$，定义折扣状态访问分布与正则化值函数
$ d_s^(x, y)(s') = (1 - gamma) (I - gamma P_(x, y))^(-1)(s, s'), quad V_tau^(x, y) = (I - gamma P_(x, y))^(-1) (c_(x, y) + tau h_(x, y)). $
]

#lemma[预解式的性质][
若 $M$ 为行随机矩阵且 $0 <= gamma < 1$，则 $I - gamma M$ 可逆，并且
$ ((I - gamma M)^(-1) r)(s) = sum_(t = 0)^infinity gamma^t (M^t r)(s). $
此外 $norm((I - gamma M)^(-1) r)_infinity <= norm(r)_infinity / (1 - gamma)$，映射 $r mapsto (I - gamma M)^(-1) r$ 保序，且常向量 $lambda bold(1)$ 被送到 $lambda / (1 - gamma) bold(1)$。
]
#proof[由 $norm(gamma M)_infinity <= gamma < 1$ 得 Neumann 级数收敛并给出展开式；其余性质由级数的逐项非负性与范数估计得到。]

由此，$V_tau^(x, y)$ 满足 Bellman 评估方程 $V_tau^(x, y) = c_(x, y) + tau h_(x, y) + gamma P_(x, y) V_tau^(x, y)$，并有两种形式的性能差引理：两策略的值之差等于各自的折扣访问分布对相应阶段差分的加权平均。若 $D_A$、$D_B$ 为两方正则项的界，则单侧扰动满足 $- tau D_B / (1 - gamma) <= V_tau^(x, y)(s) - V_0^(x, y)(s) <= tau D_A / (1 - gamma)$，进而 $norm(V_tau^(x, y) - V_(tau')^(x, y))_infinity <= abs(tau - tau') (D_A + D_B) / (1 - gamma)$。

给定阶段值函数 $Phi : bb(R)^(A times B) -> bb(R)$，令 $Q_v(s)(a, b) = c(s, a, b) + gamma sum_(s' in S) P(s, a, b, s') v(s')$，并定义 Shapley Bellman 算子 $(T_Phi v)(s) = Phi(Q_v(s))$。若 $Phi$ 是 $1$-Lipschitz 的，则 $T_Phi$ 是 $gamma$-压缩，其唯一不动点记为 $V_Phi^*$。

#theorem[Shapley 强对偶定理][
设 $P$ 为马尔可夫博弈核，$0 <= gamma < 1$，$Phi$ 为 $1$-Lipschitz 的阶段值函数。则存在行随机策略对 $(x^*, y^*)$，使它在每个状态上都是阶段博弈的鞍点，并且博弈的极大极小值与极小极大值在每个状态 $s in S$ 处都等于 $V_Phi^*(s)$。在代价与正则项归一化时 $norm(V_Phi^*)_infinity <= 1 / (1 - gamma)$。
]
#proof[压缩性给出最优值函数的唯一性。定义正则化对偶间隙 $G_tau(x, y) = op("max")_(s in S) (op("sup")_(y' in Pi_B) V_tau^(x, y')(s) - op("inf")_(x' in Pi_A) V_tau^(x', y)(s))$；间隙为零恰好刻画逐状态的鞍点性，而若每个状态的阶段间隙不超过 $kappa$，则 $G_tau(x, y) <= 2 kappa / (1 - gamma)$。此外 $G_0(x, y) <= G_tau(x, y) + tau (D_A + D_B) / (1 - gamma)$。]

对有限状态空间上的行随机矩阵 $Q$，令 $C_n(Q) = (n + 1)^(-1) sum_(m = 0)^n Q^m$，并逐元素定义其极限 $Q^*$。

#theorem[Cesàro 极限与 Blackwell 预解式展开][
设 $Q$ 为有限状态空间 $S$ 上的行随机矩阵。则 $bb(R)^S = op("ker")(I - Q) plus.o op("im")(I - Q)$，$C_n(Q) -> Q^*$ 逐元素成立，因而对任意 $r in bb(R)^S$ 有 $C_n(Q) r -> Q^* r$；$Q^*$ 仍行随机，满足 $Q Q^* = Q^* = Q^* Q^*$，并保持所有 $Q$-不变向量。令 $Z(Q) = (I - Q + Q^*)^(-1)$、$H(Q) = Z(Q)(I - Q^*)$，则对任意 $r in bb(R)^S$ 有多链 Poisson 方程
$ (I - Q) H(Q) r + Q^* r = r, $
且对 $0 <= gamma < 1$ 有精确分解
$ (I - gamma Q)^(-1) r = (1 - gamma)^(-1) Q^* r + H(Q) r - (1 - gamma)(I - gamma Q)^(-1) Q H(Q) r, $
其截断误差满足 $norm((I - gamma Q)^(-1) r - (1 - gamma)^(-1) Q^* r - H(Q) r)_infinity <= 2(1 - gamma) norm(H(Q) Q H(Q) r)_infinity$。
]
#proof[直和分解给出到调和子空间上的投影 $Q^*$，并说明 $I - Q + Q^*$ 可逆；$H(Q)$ 是 $I - Q$ 在 $I - Q^*$ 上的 Drazin 群逆，由此得到 Poisson 方程。把预解式展开到二阶即得分解与误差界。]

特别地，$lim_(gamma -> 1^-) (1 - gamma)(I - gamma Q)^(-1) r = Q^* r$，且相对偏差 $(I - gamma Q)^(-1) r - (1 - gamma)^(-1) Q^* r$ 趋于 $H(Q) r$。周期翻转矩阵 $mat(delim: "(", 0, 1; 1, 0)$ 的幂在 $0$ 与 $1$ 之间振荡而不收敛，但其 Cesàro 极限的每个元素均为 $1 / 2$。

在一般和情形，设收益核为 $r$，则未正则化的折扣策略值 $V_gamma^(x, y) = (I - gamma P_(x, y))^(-1) r_(x, y)$ 是 $tau = 0$ 的特例；它是 Bellman 评估方程的唯一解，满足超调比较原理，并对 $(x, y)$ 联合连续。固定对手策略 $y$，最佳响应 Bellman 算子 $T_y$ 是 $gamma$-压缩，其唯一不动点 $v^*(y)$ 对 $y$ 连续。最佳响应对应 $op("BR")_1(y)$ 由逐状态最大化 $Q^*(y)(s, dot)$ 的行随机策略组成，它非空、凸且具闭图，并且 $V_gamma^(x, y) = v^*(y)$ 当且仅当 $x in op("BR")_1(y)$。例如折扣匹配硬币博弈没有纯策略平稳纳什均衡，混合策略均衡则由下述定理保证存在。

#theorem[Fink 均衡存在定理][
设玩家集 $iota$ 与状态集 $S$ 有限，每个玩家 $j$ 的动作集 $A_j$ 非空有限。若 $P : S times (product_(j in iota) A_j) times S -> bb(R)$ 为随机博弈转移核，$u_i(s, a)$ 为玩家 $i$ 的收益，$0 <= gamma < 1$，则存在平稳行为策略组 $sigma$，使得对每个玩家 $i$、状态 $s$ 与任意只改变玩家 $i$ 策略的平稳偏离 $tau$，都有 $V_i^sigma(s) >= V_i^(sigma[i mapsto tau])(s)$，其中
$ r_i^sigma(s) = sum_(a in product_(j in iota) A_j) (product_(j in iota) sigma_j(s, a_j)) u_i(s, a), quad V_i^sigma = (I - gamma P_sigma)^(-1) r_i^sigma. $
]
#proof[对固定策略组，$V_i^sigma$ 是 Bellman 评估方程的唯一解，且关于策略组连续；一步偏离刻画把均衡条件化为每个状态上的有限维阶段最优性条件。策略空间的紧性与最佳响应对应的非空、凸、闭图性给出所需的不动点。两人一般和情形是它的特例。]

最后转向 Blackwell 最优性。设每个状态 $s$ 有非空有限动作集 $A_s$，转移族 $q(s, a, s')$ 与收益 $r(s, a)$ 给定。平稳策略 $f$ 诱导 $Q_f(s, s') = sum_(a in A_s) f(s, a) q(s, a, s')$ 与 $r_f(s) = sum_(a in A_s) f(s, a) r(s, a)$，其归一化折扣值为 $V_gamma^f = (1 - gamma)(I - gamma Q_f)^(-1) r_f$，且 $lim_(gamma -> 1^-) V_gamma^f = Q_f^* r_f$。称 $f$ 是 Blackwell 最优的，如果存在 $0 <= gamma_0 < 1$，使对所有 $gamma_0 <= gamma < 1$、任意平稳策略 $f'$ 与任意状态 $s$ 都有 $V_gamma^(f')(s) <= V_gamma^f(s)$。

#theorem[Blackwell 纯策略存在定理][
每个有限状态、动作集依状态给定且非空的马尔可夫决策过程，都存在确定性决策规则 $d^*$，使纯策略 $delta_(d^*)$ 是 Blackwell 最优的。任意 Blackwell 最优策略在每个初始状态上都达到最大的 Cesàro 平均收益 $Q_f^* r_f$。
]

若 $f$ 是 Blackwell 最优的，则其增益 $phi = Q_f^* r_f$ 与偏差 $h = H(Q_f) r_f$ 满足多链的增益–偏差最优性不等式；反之，从任何满足这些嵌套不等式的 $phi$、$h$ 出发，给 $h$ 加上充分大的正倍数 $M phi$ 即压缩为修正偏差势。存在两状态的例子说明 Blackwell 最优严格强于 Cesàro 增益最优。在两人零和且具完美信息的马尔可夫博弈中，互为 Blackwell 最佳响应的纯策略对拥有满足 Raghavan–Syed 增益与势不等式的修正偏差对；交替纯策略最佳响应轨道从任意初始策略出发都存在，单控制者情形在第 $0$ 步即达到互为最佳响应。一般情形的终止性是 Raghavan–Syed 猜想，已知只需对各状态动作集大小分别形如 $m_A(s) + 1$ 与 $m_B(s) + 1$ 的规范有限博弈验证即可。
