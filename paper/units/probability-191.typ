== 阿基米德 Copula 的生成元与参数族

设 $phi$ 是 $[0, 1]$ 上的连续严格递减函数，满足 $phi(1) = 0$；若 $phi$ 还在 $[0, 1]$ 上为凸函数，则称 $phi$ 为有限阿基米德生成元。其截断伪逆定义为 $phi^([-1])(s) = inf lr(\{ u in [0, 1] | phi(u) <= s \})$，相应的二元运算是 $C_phi (u, v) = phi^([-1])(phi(u) + phi(v))$。伪逆与 $phi$ 构成 Galois 联络：$phi^([-1])(s) <= u$ 当且仅当 $phi(u) <= s$；凸性在这一对应下互相转移。运算 $C_phi$ 满足结合律，且在把 $phi$ 换成正数倍 $c phi$ 时保持不变。

#theorem[Schweizer–Sklar 凸性定理][设 $phi$ 为有限阿基米德预生成元，则 $C_phi$ 是二元 Copula 当且仅当 $phi$ 在 $[0, 1]$ 上为凸函数。]

#proof[必要性来自 Copula 的二维递增性与边界条件；充分性由伪逆的 Galois 联络把体积不等式化为 $phi$ 的凸性不等式。]

严格的 Laplace 型生成元是 $[0, infinity)$ 上的连续、严格递减凸函数 $psi$，满足 $psi(0) = 1$ 且 $lim_(s -> infinity) psi(s) = 0$。此时 $psi$ 在 $(0, 1]$ 上有反函数 $psi^(-1)$，令 $A_psi (u, v) = psi(psi^(-1)(u) + psi^(-1)(v))$，并在任一坐标为 $0$ 时取 $0$。这样得到的 Copula 对称、可结合，在 $(0, 1]^2$ 上严格为正，并在对角线上满足 $A_psi (u, u) < u$（$0 < u < 1$）。若 $psi$ 二阶可微，则其混合二阶偏导为

$ frac(psi'' (s_0 + t_0), psi' (s_0) psi' (t_0)) $

其中 $s_0 = psi^(-1)(u_0)$，$t_0 = psi^(-1)(v_0)$。

标准族给出这一构造的具体例子：指数生成元 $psi(s) = exp(-s)$ 产生独立 Copula；$phi(u) = 1 - u$ 产生 Fréchet–Hoeffding 下界；$phi(u) = 1 - u^2$ 严格凹，故不产生 Copula。上界则无论由有限生成元还是严格 Laplace 型生成元都不能产生。

#theorem[参数族的显式形式与序][Clayton 族 $psi_("Cl", theta)(s) = (1 + theta s)^(-1\/theta)$（$theta > 0$）、Frank 族与 Gumbel–Hougaard 族 $psi_("GH", theta)(s) = exp(-s^(1\/theta))$（$theta >= 1$）均为严格 Laplace 型生成元；它们在 $(0, 1]^2$ 上分别取值 $lr((u^(-theta) + v^(-theta) - 1)^(-1\/theta))$、$lr(-theta^(-1) log lr((1 + (exp(-theta u) - 1)(exp(-theta v) - 1)/(exp(-theta) - 1))))$ 与 $exp(-lr(((-log u)^theta + (-log v)^theta)^(1\/theta)))$，并随参数递增而按一致性序严格递增。Gumbel–Barnett 族 $psi_("GB", theta)(s) = exp((1 - exp s)\/theta)$ 恰在 $0 < theta <= 1$ 时为严格 Laplace 型生成元，此时 $C_("GB", theta)(u, v) = u v exp(-theta log u log v)$，随参数严格递减，并在 $theta -> 0^+$ 时逐点收敛于独立 Copula。]

#proof[各族的凸性由二阶导数的符号直接验证，Gumbel–Barnett 的参数界是精确的。单调性由下文的次可加比较准则统一给出。]

Clayton 与 Frank 族严格位于独立 Copula 之上、Fréchet–Hoeffding 上界之下；Gumbel–Barnett 族则严格位于独立 Copula 之下、下界之上。Gumbel–Hougaard Copula 在 $theta = 1$ 时退化为独立 Copula，其上尾相关系数为 $2 - 2^(1\/theta)$，相应的 Kendall 统计量为 $(theta - 1)\/theta$。

高维情形需要更精细的单调性。称 $psi$ 在 $(0, infinity)$ 上为 $d$-单调的，若它 $d - 2$ 次可微、各阶导数交错非负，且最高阶带符号导数单调递减；完全单调函数对一切 $d >= 2$ 都是 $d$-单调的。若 $psi$ 在 $[0, infinity)$ 上连续、$psi(0) = 1$、趋于 $0$ 且在正半轴上 $d$-单调，则称其为 $d$ 维阿基米德生成元。令 $psi^(-1)(v) = inf lr(\{ x >= 0 | psi(x) <= v \})$，并定义

$ C_psi (u_1, dots, u_d) = psi lr((sum_(i=1)^d psi^(-1)(u_i))) $

任一坐标为 $0$ 时取 $0$。

#theorem[多维阿基米德 Copula][每个 $d$ 维阿基米德生成元按上式产生一个 $d$ 维 Copula；该 Copula 关于坐标置换不变，且其边缘分布由把其余坐标置为 $1$ 得到。若 $psi_2^(-1) compose psi_1$ 在 $[0, infinity)$ 上超可加，则 $C_(psi_1) <= C_(psi_2)$。]

#proof[充分性由 $d$ 单调性给出的符号交错前向差分不等式保证体积非负；比较准则把 $C_(psi_1) <= C_(psi_2)$ 化为超可加不等式。]

阿基米德生成元在正半轴上严格递减，其广义逆在 $(0, 1]$ 上连续且严格递减。多维 Clayton、Frank 与 Gumbel–Hougaard 生成元在各自参数范围内完全单调，因而对一切维数产生 Copula，并随参数递增而按一致性序递增；截断幂形式 $lr((max(1 + gamma t, 0))^(-1\/gamma))$ 在 $-1\/(d - 1) <= gamma < 0$ 时仍为 $d$-单调，这一界是精确的。分段线性函数 $max(1 - t, 0)$ 是二维生成元，但因在 $t = 1$ 处不可微而并非三维单调。

作为对照，Ali–Mikhail–Haq 族在二维有非阿基米德形式的显式表达式：$C^("AMH")_delta (u, v) = u v \/ (1 + delta (1 - u)(1 - v))$，$delta in [-1, 1]$，其中 $delta = -1$ 时补充约定 $C^((-1))(0, 0) = 0$。其分母在参数区间上非负，且除 $delta = -1$ 且 $u v = 0$ 外严格为正。

#proposition[Ali–Mikhail–Haq 族的性质][Ali–Mikhail–Haq 族在 $delta = 0$ 时退化为独立 Copula，对坐标交换对称，并按参数严格递减：当 $-1 <= delta_1 < delta_2 <= 1$ 时 $C^("AMH")_(delta_2) < C^("AMH")_(delta_1)$。参数为负时该族位于独立 Copula 之上，参数为正时位于其下。其多维生成元 $psi_("AMH", gamma)(t) = (1 - gamma)\/(exp t - gamma)$ 在 $0 <= gamma < 1$ 时完全单调，所得多维 Copula 随参数递增。]

#proof[平面矩形体积经多重仿射的角点化简逐角验证；参数单调性由分母对 $delta$ 的单调性得到，多维情形则应用超可加比较准则。]
