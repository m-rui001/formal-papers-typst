== 分位数回归、凸极小点极限与成对比较估计

Koenker 的检查损失是分位数回归的出发点。

#definition[检查损失与经验分位数损失][
设 $p, u in bb(R)$，令 $f_p (u) = max(p u, (p - 1) u) = p max(u, 0) + (1 - p) max(-u, 0)$。给定基函数 $b_j$、样本点 $t_k$ 与响应 $x_k$，经验分位数损失为
$ J_p (beta) = sum_k f_p (x_k - sum_j beta_j b_j (t_k)) . $
]

函数 $f_p$ 对任意 $p$ 凸、连续、次可加且正齐次；它处处非负当且仅当 $p in [0, 1]$，此时它是 $max(p, 1 - p)$-Lipschitz 的并满足 $f_(1 - p)(-u) = f_p (u)$；$p in (0, 1)$ 时仅在 $u = 0$ 处取零，$p = 1/2$ 时退化为 $abs(u)/2$。经验损失继承这些性质且关于观测 Lipschitz；若 $b_1$ 的基函数在样本点上均属于 $b_2$ 的线性张成，则关于 $b_2$ 的下确界不超过关于 $b_1$ 的下确界。

#theorem[线性规划等价][
设 $p in [0, 1]$。把每个残差拆成非负松弛之差 $x_k - sum_j beta_j b_j (t_k) = u_k^+ - u_k^-$，得到凸多面体可行域与线性目标 $L_p = sum_k (p u_k^+ + (1 - p) u_k^-)$。每个 $beta$ 与其典范松弛 $u_k^+ (beta) = max(x_k - sum_j beta_j b_j (t_k), 0)$ 一起可行且 $L_p = J_p (beta)$；对任意可行三元组
$ J_p (beta) <= L_p (u^+, u^-), quad L_p (u^+, u^-) - J_p (beta) = sum_k min(u_k^+, u_k^-), $
等号当且仅当松弛对典范时成立。因此可行三元组全局极小当且仅当 $beta$ 在全空间上全局极小 $J_p$，两者下确界相等。
]
#proof[一般可行松弛只是在典范松弛上叠加公共的非负分量，它对目标的贡献恰为 $sum_k min(u_k^+, u_k^-)$，故不会更小；两侧极小点通过典范松弛互相转化。]

三点样本 $(0, 1, 3)$ 的常数回归在 $p = 1/2$ 时唯一极小于 $beta = 1$，在 $p = 1/4$ 时极小移到 $beta = 0$；四点样本 $(0, 1, 2, 5)$ 在 $p = 1/4$ 时的极小集是闭区间 $[0, 1]$，可见该损失一般不严格凸。

渐近理论依赖凸函数列的极小点极限。Rockafellar 定理断言：$bb(R)^p$ 上的凸函数列逐点收敛于连续函数时，在每个闭球上一致收敛；把这一有限网格论证与依概率收敛结合，即得 Pollard 凸性引理：凸随机函数列逐点依概率收敛于连续的确定性极限时，收敛在每个闭球上一致依概率成立。

#theorem[凸极小点极限表示][
设凸随机函数 $Z_n$ 在 $bb(R)^p$ 上逐点满足
$ Z_n (delta) = - chevron.l delta, W_n chevron.r + frac(1, 2) chevron.l delta, A delta chevron.r + o_P (1), $
其中 $W_n$ 依概率紧，$A$ 正定。若 $hat(delta)_n = O_P (1)$ 且 $Z_n (hat(delta)_n) <= inf_delta Z_n + o_P (1)$，则 $hat(delta)_n - A^(-1) W_n$ 依概率趋于零。
]
#proof[Pollard 引理把逐点展开提升为闭球上的一致展开；二次型的极小点为 $A^(-1) W_n$，极小点附近目标值之差经径向凸性估计控制参数之差。]

在线性中位数回归中，这一框架经由 Knight 恒等式实现：
$ frac(1, 2)(abs(u - t) - abs(u)) = - t (frac(1, 2) - bb(1)_(u <= 0)) + integral_0^t (bb(1)_(u <= s) - bb(1)_(u <= 0)) dif s . $
设误差独立同分布且中位数为零，$D_(0, n) = n^(-1) sum_(i < n) x_i x_i^T$。归一化得分向量 $W_n = n^(-1/2) sum_(i < n) (frac(1, 2) - bb(1)_(epsilon_i <= 0)) x_i$ 的期望为零，二次型的期望为 $frac(1, 4) op("tr")(A D_(0, n))$；若 $D_(0, n)$ 收敛且 $max_(i < n) norm(x_i)/sqrt(n) -> 0$，则 $W_n$ 依分布收敛于中心高斯极限，缩放目标在闭球上一致地展开为二次型，代入 $ell_1$-极小点即得 Bahadur–Kiefer 表示。

离散分布上的二阶结构可以精确计算：设独立同分布的 $bb(N)$-值观测的分布函数为 $F_0$，行权满足 $sum_(i < n) d_(n, i)^2 = 1$ 与 $max_(i < n) d_(n, i)^2 -> 0$，则加权经验分布偏差的期望为零、协方差为 $min(F_0 (j), F_0 (k)) - F_0 (j) F_0 (k)$，截断 Cramér–von Mises 统计量的期望为 $sum_(k <= m) F_0 (k)(1 - F_0 (k))$。稳健性由 Hampel 的污染 $P_nu = (1 - nu) P_0 + nu delta_z$ 描述：影响函数是 $(T(P_nu) - T(P_0))/nu$ 在 $nu arrow.r 0^+$ 时的右极限，仿射积分泛函的影响函数为 $alpha (g(z) - integral g dif P_0)$。

概率预测的评估依赖恰当评分规则。

#definition[恰当评分规则][
设 $cal(Y)$ 为有限结果空间，$ell : (cal(Y) -> bb(R)) -> cal(Y) -> bb(R)$。对分布 $p, q$ 令期望得分 $S(ell; p, q) = sum_y q(y) ell(p, y)$、广义熵 $G(ell; q) = S(ell; q, q)$、得分散度 $D_ell (p parallel q) = S(ell; p, q) - G(ell; q)$。若恒有 $G(ell; q) <= S(ell; p, q)$，称 $ell$ 恰当；若等号仅在 $p = q$ 时成立，称严格恰当。
]

概率单纯形是闭的、凸的、紧的标准 Borel 空间，两点情形与 $[0, 1]$ 同胚。多类 Brier 损失的得分散度为 $frac(1, 2) sum_j (p(j) - q(j))^2$，$[0, infinity]$-值对数损失按广义熵与 Kullback–Leibler 散度分解，二者皆严格恰当；约定 $log 0 = 0$ 的实值对数损失只在正开单纯形上严格恰当。预测规则 $mu$ 称为自校准的，如果 $mu(X)$ 是 $Y$ 关于 $sigma(mu(X))$ 的条件期望；此时有全局平衡 $integral mu(X) dif P = integral Y dif P$ 及预测分布与响应分布间的凸序与鞅耦合，有限值域时只需逐纤维验证条件均值。

设胜权 $W_(i j) >= 0$，正强度 $pi_i$ 的 Bradley–Terry 对数似然为 $sum_(i, j) W_(i j) log(pi_i/(pi_i + pi_j))$，它对强度乘以正常数不变；在对数强度坐标下，负对数似然连续、凸且在平移下不变。

#theorem[Bradley–Terry 极大似然估计的存在唯一性][
设 $W$ 非负，且由 $W_(i j) > 0$ 定义的胜图强连通。则负对数似然在中心子空间 $lr({ theta | sum_i theta_i = 0 })$ 上有唯一极小点，等价地，存在唯一的满足 $pi_(i_0) = 1$ 的正极大似然强度，由 Zermelo–Ford 条件
$ sum_j W_(k j) = sum_j (W_(k j) + W_(j k)) frac(pi_k, pi_k + pi_j) $
刻画；任意两个正极大似然点相差一个正的常数倍。
]
#proof[梯度为零即 Zermelo–Ford 条件；强连通性排除平移之外的平坦方向，使目标在中心子空间上严格凸，锚定一个强度即固定平移。]

权序列逐点收敛于强连通的极限时，中心化估计序列收敛；两项的传递竞赛说明强连通性不可省略。

相邻类别模型是同一指数族框架下的单参数模型：$P_y (z) = exp(alpha_y + delta_y z) / sum_l exp(alpha_l + delta_l z)$，类别间的对数几率比关于 $z$ 仿射。期望得分 $G(z) = sum_l delta_l P_l (z)$ 满足 $G'(z) = sum_l P_l (z) (delta_l - G(z))^2$，故 $delta$ 取两个不同值时严格递增，负对数似然严格凸；斜率为常数时方差恒为零。更一般地，岭正则化成对比较目标
$ F(theta) = sum_(i, j) w_(i j) ell_(i j)(theta_i - theta_j) + frac(gamma, 2) norm(theta)^2 $
在权非负且各 $ell_(i j)$ 凸时是 $gamma$-强凸的并具有显式梯度；当 $gamma > 0$ 且各导数全局 Lipschitz 时有唯一无约束极小点，而 $gamma = 0$ 时常向量方向不改变差值 $theta_i - theta_j$，唯一性失效。
