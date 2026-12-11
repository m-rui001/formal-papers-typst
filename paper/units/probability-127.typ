== 排队系统的平稳律与矩阵几何结构

设 $mu_Z$ 为 $bb(R)$ 上的概率测度。单服务台队列的等待时间由 Lindley 递推 $X_(j+1) = max(0, X_j + Z_j)$ 给出，其一步转移核为 $K_(mu_Z)(x, A) = mu_Z(lr(\{ z | max(0, x + z) in A \}))$。若增量均值为负，则随机游走几乎必然趋于 $-infinity$，全时上确界 $M_infinity = sup_(n >= 0) S_n$ 几乎必然有限。

#definition[平稳 Lindley 律][
  设 $integral z dif mu_Z (z) < 0$。称 $M_infinity$ 在 $mu_Z$ 下的分布 $pi_L$ 为该 Lindley 过程的平稳律。
]

#theorem[Loynes 定理][
  在上述负漂移条件下，$pi_L$ 是 $K_(mu_Z)$ 的不变概率测度，且 $K_(mu_Z)$ 的任一不变概率测度都等于 $pi_L$；此外 $pi_L(lr(\{0\})) > 0$。
]
#proof[
  负漂移保证 $M_infinity$ 有限且可测；两侧随机游走的平移不变性给出不变性。唯一性由耦合得到：两个平稳初值在同一增量序列驱动下，其差单调收缩到零。
]

对于到达率为 $lambda > 0$、服务时间独立同分布且分布为 $mu_S$ 的 $M/G/1$ 队列，增量分布是 $S - A$ 的分布，其中 $A$ 服从参数为 $lambda$ 的指数分布。记交通强度 $rho = lambda integral s dif mu_S (s)$，服务时间的 Laplace–Stieltjes 变换为 $phi_S (theta) = integral e^(- theta s) dif mu_S (s)$。

#theorem[Pollaczek–Khinchine 公式][
  设 $rho < 1$ 且服务时间非负。平稳等待时间分布 $pi_W$ 的 Laplace–Stieltjes 变换为 $ phi_W (theta) = frac((1 - rho) theta, theta - lambda (1 - phi_S (theta))) $，服务器空闲的概率为 $pi_W(lr(\{0\})) = 1 - rho$。若二阶矩有限，则平均等待时间为 $ frac(lambda integral s^2 dif mu_S (s), 2(1 - rho)) $，平均响应时间在此基础上再加 $integral s dif mu_S (s)$。
]
#proof[
  由 Loynes 定理得到 $pi_W$ 的存在与唯一性；计算指数吸收核即得函数方程，令 $theta -> 0$ 定出 $0$ 处的质量，再对变换求导得到均值公式。
]

服务时间为指数分布时，$pi_W$ 是 $0$ 处质量 $1 - lambda/mu$ 与参数 $mu - lambda$ 的指数分布的混合，其指数矩恰在 $t < mu - lambda$ 时可积；定长服务给出的平均等待时间是同均值指数服务情形的一半。

设 $Phi$ 为有限相位空间，$(B, A_0, A_1, A_2)$ 是状态空间 $bb(N) times Phi$ 上齐次连续时间拟生灭过程的块三对角生成元。Neuts 率矩阵 $R$ 是二次矩阵方程 $A_0 + R A_1 + R^2 A_2 = 0$ 的最小非负解；与之对偶的首达矩阵 $G$ 满足 $A_2 + A_1 G + A_0 G^2 = 0$，二者由 $G = W A_2$、$R = A_0 W$ 互相转换，其中 $W$ 是删失生成元的逆。

#theorem[矩阵几何平衡与谱收缩][
  设 $A_0 + A_1 + A_2$ 为块不可约生成元，且层漂移严格为负。则迭代 $R_0 = 0$、$R_(n+1) = (A_0 + R_n^2 A_2)(-A_1)^(-1)$ 逐元单调收敛到 $R$，且 $op("sp")(R) < 1$。对任意行向量 $alpha_0$，$alpha(n, j) = (alpha_0 R^n)_j$ 给出精确的全局平衡解 $sum_x alpha(x) Q(x, y) = 0$。
]
#proof[
  $-A_1$ 是非奇异 $M$ 矩阵，故迭代逐元非负且单调；负漂移给出 Foster–Lyapunov 压缩界，从而迭代有界并收敛。代入二次方程验证平衡方程，谱半径结论由压缩界得到。
]

在无限缓冲的 $M/"Hypo"/1$ 队列中，平稳层向量形如 $(1 - rho)(R^(n+1) e_0)$，总质量为 $1$，全局平衡解在归一化后唯一，层质量呈几何衰减 $eta_"lvl"(n + 1) <= p^n eta_"lvl"(1)$。

上述结论都有对应的确定性样本路径形式。对到达时刻 $A_k$ 与离开时刻 $D_k$，记 $N_A (tau) = op("card") lr(\{ k | A_k <= tau \})$、$L(tau) = op("card") lr(\{ k | A_k < tau <= D_k \})$、$W_k = D_k - A_k$。

#theorem[样本路径 Little 定律][
  设成本 $f_k (tau)$ 在窗口 $A_k < tau <= A_k + W_k$ 之外为零，且 $W_k / A_k -> 0$。若 $N_A (tau) / tau -> r$ 且 $G_f (k) = sum_j f_k (j) -> G$，则 $ frac(1, tau) sum_(j=1)^tau H_f (j) -> r G $，其中 $H_f (tau) = sum_k f_k (tau)$ 是瞬时系统成本。取 $f_k$ 为逗留窗口的指示函数，便得到 $L = lambda W$。
]
#proof[
  在有限时段内交换顾客与时刻的求和次序；窗口支撑条件 $W_k / A_k -> 0$ 使边界项相对于 $tau$ 可忽略。
]

其余模型是同一结构的具体化。记 $pi_b (n) = b^n / n! e^(-b)$ 为泊松质量函数，二项–泊松卷积核 $H_k (a, b, n) = sum_(j=0)^n binom(k, j) a^j (1 - a)^(k - j) pi_b (n - j)$ 以平均到达为 $c(1 - a)$ 的泊松测度为可逆测度，因而也为其不变测度。分时 Bernoulli 单服务台队列的 $k$ 步队长漂移夹在 $k(p - q)$ 的两侧，在 $p < q$ 时具有可逆的平稳分布。$M/D/1$ 的 $M$ 阈值启动与多重休假模型在离开时刻的平稳母函数分解为经典 $M/D/1$ 因子与休假因子，平均队长分别增加 $(M - 1)/2$ 与 $alpha/2$。谱半径小于 $1$ 的次随机路由矩阵，其预解式 $(I - P^T)^(-1)$ 逐元非负，并给出有效漂移的正性判据与重交通尺度极限。泊松驱动的马尔可夫服务网络在全局 Lipschitz 强度下逐跳存在且不爆炸，其缩放序列满足泛函强大数定律，极限是自治常微分方程的全局解。状态相依的 $M_n/G/1$ 队列用指数倾斜的剩余服务测度给出条件剩余服务时间分布的递归。不可观测 $M/M/1$ 队列的策略加入均衡由对称截止 $mu (v - p) / (lambda (v - p) + 1)$ 刻画，单一定价的最优收益率为 $mu (sqrt(1 + lambda v) - 1)^2 / lambda$。
