== 随机规划中的划分精化、情景分解与两阶段界

设 $Xi$ 为实向量空间中的有限支撑，$p:Xi -> bb(R)$ 非负且 $sum_(xi in Xi) p(xi)=1$。对有限胞腔 $Delta subset.eq Xi$，记 $p(Delta)=sum_(xi in Delta) p(xi)$，并在 $p(Delta)>0$ 时定义条件均值
$ bar xi_Delta = p(Delta)^(-1) sum_(xi in Delta) p(xi) xi, $
否则令其为零。

#definition[有限划分界][
设 $Phi$ 是 $Xi$ 的有限划分。函数 $Q$ 在该划分上的聚集界定义为
$ B_p(Q,Phi)=sum_(Delta in Phi)p(Delta)Q(bar xi_Delta). $
]

当划分按时间顺序分块，或由二叉、多叉分裂逐级生成时，都可以把胞腔组织成分块树。若 $Delta_0$ 是一个节点且 $p(Delta_0)>0$，沿树边使用条件转移概率 $frac(p(Delta_1),p(Delta_0))$，则叶值 $v$ 满足
$ p(Delta_0)V(Delta_0)=sum_(Delta in "leaves"(Delta_0))p(Delta)v(Delta). $
因此二叉树分裂恰增加一个胞腔，而递归求值等价于对叶胞腔加权求和。

#theorem[划分 Jensen 界与精化单调性][
设 $S$ 为凸集且 $Xi subset.eq S$，$Q$ 在 $S$ 上凸。对任意有限划分 $Phi$，
$ B_p(Q,Phi) <= bb(E)_p(Q)=sum_(xi in Xi)p(xi)Q(xi). $
若 $Phi_1$ 精化 $Phi_2$，则
$ B_p(Q,Phi_2) <= B_p(Q,Phi_1). $
当 $Q$ 在 $S$ 上凹时，两式反向；单点划分使聚集界精确等于 $bb(E)_p(Q)$，单胞划分则将其化为 $Q(bb(E)_p(xi))$。
]

#proof[
关键是把期望分解为先取胞腔条件期望、再按胞腔求和。在正概率胞腔上，凸性给出
$ Q(bar xi_Delta) <= p(Delta)^(-1)sum_(xi in Delta)p(xi)Q(xi), $
乘以 $p(Delta)$ 并求和即得第一式，零概率胞腔无贡献。精化时在每个粗胞腔内对子胞腔重复这一条件 Jensen 论证，再由全期望公式合并即得单调性；凹性只需将不等号反向。
]

考虑有限情景空间 $Omega$ 与概率权重 $(w_omega)_(omega in Omega)$。给定情景 $omega$ 时两阶段总成本记为 $F_omega(x)$，均值参数记为 $bar xi=sum_omega w_omega xi_omega$。

#definition[两阶段随机规划的基本值][
取均值参数问题的一个最优解 $hat x$，定义
$ "EVP"=op("inf")_(x in S)F_(bar xi)(x), quad "WS"=sum_omega w_omega op("inf")_(x in S)F_omega(x), $
$ "RP"=op("inf")_(x in S)sum_omega w_omega F_omega(x), quad "EEV"=sum_omega w_omega F_omega(hat x). $
完全信息期望值与随机解价值分别为 $"EVPI"="RP"-"WS"$、$"VSS"="EEV"-"RP"$，相对随机解价值以 $"EEV"$ 归一化。
]

#theorem[两阶段界链与固定补偿][
在相关下界存在的前提下，若均值值函数 $u -> op("inf")_(x in S)F_u(x)$ 在包含所有 $xi_omega$ 的凸集上为凸，则
$ "EVP" <= "WS" <= "RP" <= "EEV", $
故 $"EVPI">=0$、$"VSS">=0$。若 $F_u(x)$ 关于 $(u,x)$ 联合凸且各 $u$-纤维有下界，也得到 $"EVP"<="WS"$；而形如 $F_u(x)=f(x)+L(u)$ 的加性可分线性模型使四项全部相等。固定补偿线性规划是其典型情形：第二阶段值 $Q(x,r)$ 由 $op("inf") lr(\{ sum_j a_j v_j | W v >= r-T x, v>=0 \})$ 给出，在相对完全补偿、原问题可行且对偶可行时关于 $(x,r)$ 联合凸，关于 $r$ 单调，并满足 Jensen 不等式 $Q(x,bar r)<=sum_i p_i Q(x,r_i)$。
]

在补偿问题的记号下，设 $(G_g)_(g in Gamma)$ 是 $Omega$ 的划分，记组权 $p(G)=sum_(omega in G)w_omega$，以及正组权时的条件目标
$ q_G(x)=p(G)^(-1)sum_(omega in G)w_omega q_omega(x). $
令 $L_G=sum_g p(G_g)op("inf")_(x in S)q_(G_g)(x)$，并对任意可行候选族 $(x_g)$ 令 $U(x_g)=op("inf")_g sum_omega w_omega q_omega(x_g)$。

#theorem[情景分组夹逼与粗化单调性][
对任意情景划分 $G$ 及任意可行候选族，
$ "WS" <= L_G <= "RP" <= U(x_g). $
若 $G_1$ 精化 $G_2$，则 $L_(G_1)<=L_(G_2)$；单点划分下 $L_G="WS"$，单组划分下 $L_G="RP"$。若某候选是全局补偿问题的最优解，则上界精确；若 $L_G=U(x_g)$，则二者都等于补偿问题最优值，且达到上界的候选均为全局最优。
]

设 $mu$ 为随机参数分布，$f(y,z)$ 为损失，独立边缘乘积分布对应替代最优解 $z_"ind"$，原分布对应随机最优解 $z^*$。定义
$ "PoC"(mu,f,z_"ind",z^*)=frac(sum_y mu(y)f(y,z_"ind"),sum_y mu(y)f(y,z^*)). $
当 $z^*$ 随机最优、分母为正且 $z_"ind"$ 可行时，$"PoC">=1$。对布尔变量，多线性延拓恰等于独立乘积 Bernoulli 期望，并可构造相关分布使替代解严格劣于随机最优；两阶段集合覆盖在 $d=k^2$ 个元素分成 $k$ 个大小为 $k$ 的块时给出量级 $sqrt d\, op("log") op("log") d \/ op("log") d$ 的相关性价格下界，枢纽容量流与次模代价模型亦给出相应下界。

当各阶段实现相互独立时，情景节点是一条有限序列，节点概率为各阶段权重之积。区块可分离补偿模型把决策分为聚合状态、详细补偿与聚合策略；倒向动态规划在终端取零，按 Bellman 递推求值，根处与第一阶段成本共同给出多阶段最优值。该值等于两阶段广泛式重写的最优值；把策略限制为不随节点变化则得到上界。乘积网格上的支撑划分树给出同样的精化结构：叶概率沿路径相乘且总和为一，叶条件期望位于相应超立方体，凸函数的树聚集界随叶分裂收紧；在未固定坐标上分裂叶保持路径条件均值，并保持节点上图可行性。
