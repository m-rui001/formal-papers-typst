== 标准正态、选择正态与对称化 Dirichlet 分布

记 $phi(x) = (2 pi)^(-1/2) e^(-x^2/2)$ 为标准正态密度，$Phi$ 为其分布函数，$bar(Phi) = 1 - Phi$ 为生存函数，$h = phi / bar(Phi)$ 为危险率。密度 $phi$ 为偶函数，在正半轴上严格递减；$Phi$ 严格递增，值域为 $(0, 1)$，满足 $Phi(-x) = 1 - Phi(x)$ 与 $Phi' = phi$。分位数函数 $Phi^(-1)$ 连续且可微，$(Phi^(-1))'(p) = 1 / phi(Phi^(-1)(p))$。危险率满足 $h' = h(h - x) > 0$、$h'' > 0$，且 $h(x) > x$，$h(x) < x + x^(-1)$（$x > 0$）。尾函数有双侧界：当 $x > 0$ 时
$ frac(x, x^2 + 1) phi(x) < bar(Phi)(x) < frac(phi(x), x) $
对 $x >= 0$ 还有更精细的 Komatsu 界
$ frac(2 phi(x), sqrt(x^2 + 4) + x) <= bar(Phi)(x) <= frac(2 phi(x), sqrt(x^2 + 2) + x) $
其中上界要求 $x >= 0$。

设 $W tilde.eq N(mu, sigma^2)$。校正正态分布是 $W$ 在映射 $x |-> max(x, 0)$ 下的像测度。

#theorem[校正正态的一阶矩][
若 $sigma > 0$，则
$ bb(E)[max(W, 0)] = sigma phi(mu / sigma) + mu Phi(mu / sigma) $
且 $max(W, 0)$ 的方差有闭式表达；当 $sigma = 0$ 时 $bb(E)[max(W, 0)] = max(mu, 0)$，上式在 $sigma -> 0^+$ 时收敛到该值。
]
#proof[以 $W = mu + sigma Z$ 化归为标准正态的截断矩，并对指数因子分部积分。]

多元高斯向量 $W tilde.eq N(mu, S)$ 的任意一对坐标的交叉矩 $bb(E)[max(W_i, 0) max(W_j, 0)]$ 及相应协方差也有闭式表达，退化情形另行处理。

设 $P$ 是 $(theta, z)$ 的联合分布，$cal(C)$ 为可测约束区域，选择分布 $[theta | z in cal(C)]$ 是给定 $z in cal(C)$ 时 $theta$ 的条件律。它在选择事件概率为零时为零测度，在 $cal(C)$ 为全空间时退化为边际分布。

#definition[选择正态分布][
设 $(z, theta)$ 在 $bb(R)^iota times bb(R)^kappa$ 上服从联合多元高斯分布，均值为 $(mu_z, mu_theta)$，协方差为分块矩阵
$ mat(delim: "(", S_z, S_(z theta); S_(z theta)^T, S_theta) $
则 $[theta | z in cal(C)]$ 称为选择正态分布，记作 $op("SLCT-N")(mu_z, mu_theta, S_z, S_theta, S_(z theta), cal(C))$。
]

当联合协方差半正定、$cal(C)$ 可测且高斯概率 $bar(Phi)_n(cal(C); mu_z, S_z) > 0$ 时，它是概率测度；若 $S_theta succ 0$，它有关于 Lebesgue 测度的密度。其矩母函数有闭式表达，且方向指数矩唯一决定该分布。它对线性变换、与独立高斯向量的相加以及线性高斯重加权封闭。

#theorem[选择正态的均值与协方差][
设联合协方差半正定，$S_z succ 0$，$bar(Phi)_n(cal(C); mu_z, S_z) > 0$。令 $V_0^*$ 为 $N_n(0, S_z)$ 截断到 $cal(C) - mu_z$ 的分布，则
$ bb(E)[theta | z in cal(C)] = mu_theta + S_(z theta)^T S_z^(-1) bb(E)[V_0^*] $
且
$ op("Var")(theta | z in cal(C)) = S_theta - S_(z theta)^T S_z^(-1) (S_z - op("Var")(V_0^*)) S_z^(-1) S_(z theta) $
]
#proof[对 $theta$ 关于 $z$ 作高斯回归分解，残差与 $z$ 独立；截断只作用于 $z$，故条件律可表示为截断高斯 $V_0^*$ 与独立残差之和，再计算一、二阶矩。]

有限支撑的符号分布是 $X$ 上系数属于交换环 $R$、总和为 $1$ 的权重函数，不要求非负。它对点质量、推前、Kleisli 复合与张量积封闭，构成交换仿射单子并包含通常的离散概率分布，但在每个非平凡环上都不是强仿射的。给定先验 $pi$ 与信道 $c$，贝叶斯逆由两种配对联合分布相等来刻画，并在边际 $m(y) = sum_x pi(x) c(x, y)$ 非零时由 $d(y)(x) = pi(x) c(x, y) / m(y)$ 给出。开标准单纯形上有与图卡无关的参考测度，总质量为 $(abs(iota) - 1)!^(-1)$，Dirichlet 测度关于它有密度，且
$ integral_(Delta^iota) product_i r_i^(k_i) dif r = (product_i k_i!) / (sum_i k_i + abs(iota) - 1)! $
关于它积分为 $1$ 的可积函数给出单纯形上的连续符号密度与相应符号测度。

#definition[对称化 Dirichlet 分布][
设 $iota$ 为有限指标集，$alpha : iota -> bb(R)$。取相互独立的 Rademacher 符号 $S_i$ 与 Dirichlet 向量 $(P_i)$，令 $U_i = S_i sqrt(P_i)$，其分布记为 $cal("SD")(alpha)$。又设 $R tilde.eq mu_R$ 与 $U$ 独立，则 $R U$ 的分布称为广义对称化 Dirichlet 分布，记为 $cal("GSD")(alpha, mu_R)$。
]

$cal("SD")(alpha)$ 是概率测度当且仅当 $iota$ 非空且所有 $alpha_i > 0$，否则为零测度；它几乎必然落在单位球面上，坐标平方恢复 Dirichlet 分布，且在逐坐标变号下不变。对 $cal("GSD")$，$norm(R U)^2$ 的分布即 $R^2$ 的分布；当 $mu_R$ 几乎必然非负时，$norm(R U)$ 恢复 $mu_R$；径向重加权对应于按 $x |-> g(norm(x))$ 重加权。删去任一坐标 $i_0$ 后，$cal("SD")(alpha)$ 在单位球内的图卡密度为
$ frac(Gamma(sum_i alpha_i), product_i Gamma(alpha_i)) (1 - sum_(j != i_0) u_j^2)^(alpha_(i_0) - 1) product_(j != i_0) abs(u_j)^(2 alpha_j - 1) $
而 $cal("GSD")(alpha, mu_R)$ 有密度 $g(norm(x)^2) product_i abs(x_i)^(2 alpha_i - 1)$ 当且仅当 $mu_R$ 有径向密度 $2 (product_i Gamma(alpha_i) / Gamma(sum_i alpha_i)) g(r^2) r^(2 sum_i alpha_i - 1)$。

#theorem[标准 Kotz I 型分布的分解][
设 $iota$ 非空且 $alpha_i > 0$。取径向律为 $sqrt(Gamma(sum_i alpha_i, 1/2))$ 的广义对称化 Dirichlet 分布称为标准 Kotz I 型分布；它等于形状为 $alpha_i$ 的独立对称根 Gamma 分布的乘积，各坐标平方服从 $Gamma(alpha_i, 1/2)$。特别地，$alpha equiv 1/2$ 时它是独立标准正态的乘积，而 $cal("SD")(1/2)$ 是单位球面上均匀测度的坐标像。
]
#proof[把 Dirichlet 向量表示为独立 Gamma 变量的归一化，则归一化向量与径向变量独立，各坐标化为独立的根 Gamma 变量。]

对称根 Gamma 分布是 $S sqrt(G)$ 的分布，其中 $S$ 为 Rademacher 符号，$G tilde.eq Gamma(a, 1/2)$，其密度为 $2^(-a) Gamma(a)^(-1) abs(x)^(2 a - 1) e^(-x^2/2)$，在 $a = 1/2$ 时即为标准正态。Dirichlet 向量的块限制分解为独立的 Beta 变量与余块向量；因此 $cal("GSD")(alpha, mu_R)$ 限制到 $I$ 仍为广义对称化 Dirichlet 分布，其径向律为 $R sqrt(B)$ 的分布，其中 $B tilde.eq Beta(sum_(i in I) alpha_i, sum_(i in.not I) alpha_i)$，且在 $mu_R$ 支撑于正半轴时有显式密度；单个坐标平方的边际为 $R^2 B$，$B tilde.eq Beta(alpha_(i_0), sum_(i != i_0) alpha_i)$。线性变换 $A^T X$ 的密度由变量替换给出，$alpha equiv 1/2$ 时退化为协方差 $A^T A$ 的中心高斯密度。

瑞利衰落部分在复数域上进行。中心各向同性的适当复高斯向量 $h tilde.eq cal("CN")(0, v I_N)$ 的范数平方服从 $op("Erlang")(N, v^(-1))$，标量情形的模平方服从指数分布，且该律在酉变换下不变。其中 $op("Erlang")(0, r)$ 为点质量，$op("Erlang")(n, r) = Gamma(n, r)$（$n >= 1$）；同速率的独立 Erlang 变量之和仍为 Erlang 变量，其分布函数为 $1 - e^(-psi y) sum_(m < n) (psi y)^m / m!$。

#theorem[最大比传输的 Householder 分解][
设 $h_1 tilde.eq cal("CN")(0, v_1 I_(n+1))$ 与 $h_2 tilde.eq cal("CN")(0, v_2 I_(n+1))$ 独立，$v_1, v_2 > 0$。令
$ Y = frac(abs(lr(chevron.l h_1, h_2 chevron.r))^2, norm(h_1)^2), quad R_perp = norm(h_2)^2 - Y, quad S_1 = norm(h_1)^2 $
则 $Y$、$R_perp$、$S_1$ 相互独立，且
$ Y tilde.eq op("Exp")(v_2^(-1)), quad R_perp tilde.eq op("Erlang")(n, v_2^(-1)), quad S_1 tilde.eq Gamma(n + 1, v_1^(-1)) $
]
#proof[取单位范数的最大比传输波束形成向量 $hat(h_1)$，并构造酉 Householder 矩阵把第一个标准基向量 $e_0$ 映为 $hat(h_1)$。由酉不变性，$h_2$ 在该基下的坐标仍为独立同分布的复高斯变量，故投影增益为一个坐标的模平方，正交余量为其余 $n$ 个坐标的模平方之和。]

Erlang 分布函数还给出阈值事件的闭式：指数变量与独立 Erlang 变量的阈值概率可写成有限和，而
$ integral_0^infinity (1 - e^(-psi_1 c y) sum_(m <= n) (psi_1 c y)^m / m!) psi_2 e^(-psi_2 y) dif y = (frac(psi_1 c, psi_1 c + psi_2))^(n + 1) $
而移位倒数情形的积分归结为修正 Bessel 函数：
$ integral_0^infinity t^(-n) e^(-(a t + b / t)) dif t = 2 (b / a)^((1 - n) / 2) K_(n - 1)(2 sqrt(a b)) $
