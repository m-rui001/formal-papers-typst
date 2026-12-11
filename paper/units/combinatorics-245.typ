== Jack 多项式与 Cherednik 算子

设 $R$ 为交换环，$N$ 为正整数，记 $A = R[x_0, dots, x_(N-1)]$。对 $i != j$，令 $s_(i j)$ 为交换 $x_i$ 与 $x_j$ 的 $R$-代数自同构，并记 $s_i = s_(i thin i+1)$。代数除差算子由
$ Delta_(i j) f = frac(f - s_(i j) f, x_i - x_j) $
给出，$i = j$ 时取零；这个定义不含除法，因而在任意交换环上都有意义。给定参数 $theta in R$，Cherednik 微分-反射算子 $xi_i$ 是 $x_i partial_i$、恒等算子与各 $s_(i j)$ 的线性组合，其系数为 $theta$ 的整数倍。

#theorem[Cherednik 算子的关系][
对 $i + 1 < N$ 有 $xi_i(s_i f) - s_i(xi_(i+1) f) = theta f$；当 $j != i-1, i$ 时 $xi_i s_j = s_j xi_i$；又 $xi_i xi_j = xi_j xi_i$。
]
#proof[
记 $Phi$ 为 Knop–Sahi 循环移位算子 $(Phi f)(x_0, dots, x_(N-1)) = x_(N-1) f(x_(N-1), x_0, dots, x_(N-2))$。直接展开可得交织关系 $xi_i Phi = Phi xi_(i+1)$（$i + 1 < N$）与 $xi_(N-1) Phi = Phi(xi_0 + 1)$，以及 $Phi^N$ 等于乘以 $x_0 dots x_(N-1)$。由这些关系与相邻换位的生成关系即得所列等式。
]

A 型有理 Dunkl 算子为
$ tilde(xi)_i f = partial_i f + theta sum_(j != i) Delta_(i j) f. $
它在对称多项式上化为 $partial_i$，使齐次次数降低 $1$，与变量置换相容，并且两两交换。设 $T$ 为平移自同构 $x_i arrow.r x_i + 1$，则
$ T(xi_i f) = xi_i(T f) + tilde(xi)_i(T f), $
此式可对 $xi_i$ 的幂以及任意有限有序乘积迭代，从而把算子乘积在 $(1, dots, 1)$ 处的取值化为平移后算子在原点处的取值。

对组成 $eta : "Fin" N -> bb(N)$，Cherednik 特征值为
$ overline(eta)_i = eta_i - theta lr((op("card")(\{ j < i : eta_i <= eta_j \}) + op("card")(\{ j > i : eta_i < eta_j \}))). $
当 $theta > 0$ 时映射 $eta arrow.r overline(eta)$ 是单射；交换相邻两项恰好按同一置换重排特征值；若 $eta_i < eta_(i+1)$，则 $overline(eta)_(i+1) - overline(eta)_i >= 1 + theta$。记 $eta^+$ 为 $eta$ 的非增重排，定义 $mu <= alpha$ 指 $mu^+$ 被 $alpha^+$ 支配、且两者相同时按从左到右的字典序比较。算子 $xi_i$ 作用在单项式上呈三角性：$xi_i(x^m)$ 中出现的每个 $x^mu$ 都满足 $mu <= m$，而 $x^m$ 的系数为 $overline(m)_i$。

#definition[非对称 Jack 多项式][
对组成 $eta$，$E_eta(x_0, dots, x_(N-1); theta)$ 由 Knop–Sahi 递推定义。
]

#theorem[非对称 Jack 多项式的性质][
设 $theta > 0$。则 $E_eta$ 是所有 $xi_i$ 的共同特征函数，特征值为 $overline(eta)_i$；它齐次，次数为 $sum_i eta_i$；其支撑中的每个单项式 $x^m$ 满足 $m <= eta$，且 $x^eta$ 的系数为 $1$；所有系数非负。循环移位把 $E_eta$ 映为 $E_(Phi(eta))$。具有上述特征值且 $x^eta$ 系数为 $1$ 的共同特征函数是唯一的。
]
#proof[
由递推与 $Phi$ 的交织关系归纳得到特征函数方程，再由算子的三角性与特征值单射确定首项；系数的非负性来自递推中各因子的正性。
]

例如 $N = 2$、$eta = (1, 0)$ 时，$E_eta = x_0 + frac(theta, 1 + theta) x_1$。令 $"Sym"_N = frac(1, N!) sum_(sigma in S_N) sigma$ 为对称化算子，$c_eta(theta) = product_(a < b, eta_a < eta_b) lr((1 - frac(theta, overline(eta)_b - overline(eta)_a)))$。对组成 $lambda$，定义单项式对称 Jack 多项式
$ P_lambda(x; theta) = sum_(eta in S_N dot lambda) c_eta(theta) E_eta(x; theta). $

#theorem[对称 Jack 多项式][
设 $theta > 0$。则 $P_lambda$ 是对称多项式，齐次次数为 $sum_i lambda_i$，系数非负；其支撑中的单项式都被 $lambda$ 支配，当 $lambda$ 非增时 $x^lambda$ 的系数为 $1$，且指数满足 $lambda_(N-1) <= m_i <= lambda_0$。对任意对称多项式 $g$，$g(xi_0, dots, xi_(N-1))$ 以 $P_lambda$ 为特征函数；满足相应特征值且首项系数为 $1$ 的对称多项式与 $P_lambda$ 成比例。特别地，$"Sym"_N(E_eta)$ 是 $P_(eta^+)$ 的正数倍。
]
#proof[
对称性由轨道求和得到，其余各条由非对称情形的三角性、特征函数方程及初等对称函数与对称化算子的交换性推出。
]

对称 Jack 多项式具有稳定性：$P_(lambda + (1^N)) = (product_k x_k) P_lambda$，且在 $P_((lambda, 0))$ 中令 $x_N = 0$ 回到 $P_lambda$。令变量个数趋于无穷即得稳定的 Jack 对称函数，对每个次数 $n$，$lr((P_lambda)_(lambda tack.r n))$ 构成次数 $n$ 的稳定对称函数空间的基。把指标扩展到整数并乘以适当的单项式因子，可定义 Jack Laurent 多项式；它与所选平移无关，满足 $P_(lambda + c) = (product_i x_i^c) P_lambda$，并且系数非负、在 $(1, dots, 1)$ 处严格为正。若用 $P_lambda(1, dots, 1)$ 归一化，则乘积按 Jack Littlewood–Richardson 系数展开，这些系数关于次数满足选择规则且总和为 $1$。

#remark[正性猜想][
上述结构常数的非负性（Stanley 正性猜想）仍是未解决的问题。
]

与 Jack 理论平行的组合部分如下。设 $mu$ 为 Young 图，其内部角按从左下到右上的次序排列为 $(rho_1, gamma_1), dots, (rho_m, gamma_m)$，并补上哨兵 $rho_(m+1) = -1$、$gamma_0 = -1$；外角为 $(rho_k + 1, gamma_(k-1) + 1)$，$1 <= k <= m + 1$，它们恰为可加格，故外角比内角多一个。盒子生成函数为 $Q(mu) = sum_((i, j) in mu) r^i s^j$，角 Laurent 多项式为 $C(mu) = Q(mu)(1 - r)(1 - s)$，则
$ C(mu) = 1 + sum_(c in cal(C)(mu)) r^(c_1 + 1) s^(c_2 + 1) - sum_(c in cal(A)(mu)) r^(c_1) s^(c_2). $
其系数只取 $-1, 0, 1$，转置图对应于交换 $r$ 与 $s$，且 $C(mu)$ 在 $(1, 1)$ 处取零，由此重新得到外角数减内角数等于 $1$；对 $s$ 求导并令 $s = 1$ 得到行长的生成恒等式，混合偏导给出面积公式 $abs(mu) = sum_(k=1)^m (rho_k + 1)(gamma_k - gamma_(k-1))$。

#theorem[Jack 钩长与主特殊化][
对参数 $u, v$ 与格 $c$，令上钩长为 $h^*_mu(c) = u ell_mu(c) + v(a_mu(c) + 1)$，下钩长由转置与之交换参数得到；Jack–Plancherel 权为 $w(mu) = product_(c in mu) (h^*_mu(c) h_*^mu(c))^(-1)$。当 $u, v > 0$ 时 $w(mu) != 0$，单格覆盖的权之比可按内角的平台分解写成显式乘积。取 $theta > 0$ 时，$P_lambda(1^N; theta)$ 由上、下 Jack 钩长之比与含量乘积 $product_((i, j) in lambda) (N theta + j - theta i)$ 表出，且 $P_lambda(1^N; theta) != 0$ 当且仅当 $lambda$ 的长度不超过 $N$；Plancherel 特殊化在 $t > 0$ 时严格为正。
]
