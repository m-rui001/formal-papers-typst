== 扩散过程：转移核、不变分布与边界问题

设 $iota$ 为有限指标集。给定实矩阵 $M in bb(R)^(iota times iota)$、向量 $b in bb(R)^iota$ 与 $sigma_0 > 0$，仿射 Ornstein–Uhlenbeck 方程为
$ dif X_t = (-M X_t + b) dif t + sigma_0 dif W_t . $

#definition[仿射 Ornstein–Uhlenbeck 转移核][
记矩阵指数为 $exp(-t M)$。均值轨道与有限时域协方差分别为
$ m(t, x_0) = exp(-t M) x_0 + integral_0^t exp(-s M) b dif s , quad Sigma_t = sigma_0^2 integral_0^t exp(-s M) exp(-s M^T) dif s . $
转移核 $P_t(x, dot)$ 是以 $m(t, x)$ 为均值、$Sigma_t$ 为协方差的高斯测度。
]

对每条连续驱动轨道，积分因子法给出方程的全局唯一连续解，且不需要漂移的 Lipschitz 假设；解对初值仿射，并满足时间平移的 cocycle 恒等式。把它作用在独立布朗坐标族上，即得半直线连续轨道空间上的路径律，其 $t$ 时刻边缘恰为 $P_t(x_0, dot)$。一维情形 $M = (gamma)$ 给出 $m_t(x) = mu + e^{-gamma t}(x - mu)$ 与 $v_t = (sigma^2 / (2 gamma))(1 - e^{-2 gamma t})$，并满足 Chapman–Kolmogorov 复合律。

#theorem[平稳分布与 Lyapunov 方程][
设 $-M$ 的全部特征值实部为负。则 $M$ 可逆，$mu_infinity = M^(-1) b$ 与
$ Sigma_infinity = sigma_0^2 integral_0^infinity exp(-s M) exp(-s M^T) dif s $
满足 $M Sigma_infinity + Sigma_infinity M^T = sigma_0^2 I$，且这是该方程的唯一解。高斯测度 $pi = cal(N)(mu_infinity, Sigma_infinity)$ 是 $P_t$ 的不变概率测度，也是唯一的不变概率测度；均值、协方差与二阶矩均以指数速率收敛到相应的平稳量。
]

#proof[
把解分解为确定性均值流与中心化噪声积分。稳定性使 $exp(-t M)$ 指数衰减，故无穷 Gramian 积分收敛，分部积分给出 Lyapunov 方程，其唯一性来自伴随算子的谱条件。不变性与收敛率由 $m(t, x) - mu_infinity = exp(-t M)(x - mu_infinity)$ 及尾协方差恒等式 $Sigma_infinity = Sigma_t + exp(-t M) Sigma_infinity exp(-t M)^T$ 读出。
]

反之，若 $-M$ 不稳定且 $sigma_0 != 0$，则 $op("tr")(Sigma_t) >= sigma_0^2 t$，从而不存在不变概率测度。各向同性情形 $M = alpha I$ 给出 $Sigma_infinity = (sigma_0^2 / (2 alpha)) I$。

Langevin 方程是同一框架下带势能的特例。

#theorem[Gibbs 测度的不变性][
设 $f : bb(R)^d -> bb(R)$ 可微、$L$-光滑且 $mu$-强凸，$mu > 0$。则过阻尼 Langevin 方程 $dif Y_t = -gradient f(Y_t) dif t + sqrt(2) dif B_t$ 的解保持 Gibbs 测度不变，且梯度平方沿平稳轨道可积。对欠阻尼方程，相空间密度 $rho(x, v) = exp(-kappa (2 U(x) + norm(v)^2) / sigma^2)$ 在其生成元下不变。
]

#proof[
过阻尼情形由生成元与前向算子在 $L^2$ 中的分部积分对偶得到。欠阻尼情形的生成元逐点分裂为反对称的 Hamiltonian Liouville 算子与速度方向的 Ornstein–Uhlenbeck 算子，二者分别关于 $rho$ 积分为零。
]

相空间密度分解为位置密度与速度高斯密度之积，故位置边缘的期望可由边缘测度计算。Euler–Maruyama 离散化取二进步长 $Delta_l = 2^(-l)$：加入位置噪声后，一步转移核对任意两个初态有正重叠；而不加位置噪声时，只要 $u_1 + Delta u_2 != tilde(u)_1 + Delta tilde(u)_2$，相应转移核便互相奇异。

一维扩散的另一套工具是 Feller 的尺度与速度演算。

#definition[尺度函数与速度测度][
对漂移 $b$ 与方差 $a > 0$，固定基点 $x_0$，令
$ s'(x) = exp(-integral_(x_0)^x (2 b(u)) / a(u) dif u) , quad S(x) = integral_(x_0)^x s'(y) dif y , quad m(x) = 2 / (a(x) s'(x)) . $
速度测度为 $m(x) dif x$。
]

#theorem[调和函数与 Green 势][
生成元可写成散度形式 $cal(L)_(b,a) f = (1 / m) (dif / dif x)(f' / s')$。于是全局 $C^2$ 调和函数在任意 $[l, r]$ 上由两端值唯一确定：
$ h(x) = h(l) + (h(r) - h(l)) (S(x) - S(l)) / (S(r) - S(l)) . $
对称 Green 核 $G_(l,r)(x, y) = ((S(min(x, y)) - S(l))(S(r) - S(max(x, y)))) / (S(r) - S(l))$ 所给出的势 $u(x) = integral_l^r G_(l,r)(x, y) psi(y) m(y) dif y$ 满足 $-(cal(L)_(b,a) u)(x) = psi(x)$，$x in (l, r)$。
]

#proof[
与尺度函数复合消去生成元的一阶项，得到散度形式；对它分部积分即得调和分类与 Green 核的对称性，Green 势的二阶导数可直接算出。
]

概率流 $cal(J)(p) = b p - (1/2)(a p)'$ 与前向算子 $cal(L)^* p = -cal(J)(p)'$ 是同一结构的另一面。零通量稳态权 $w(x) = sigma(x)^(-2) exp(integral_(x_0)^x 2 b / sigma^2)$ 恰为速度密度的一半；多元情形中，负梯度漂移与各向同性扩散下的 Gibbs 权 $exp(-2 Phi / sigma^2)$ 逐点满足 $cal(L)^* p = 0$。

在流形上，生成元为 $1/2 Delta_M$。紧致流形上的布朗运动几乎必然不爆炸；测地球的黎曼体积有限、随半径单调且在半径为正时严格为正。增长条件 $V(r) = exp(r^3 - 1)$ 给出了随机不完备的快速增长模型。

#theorem[双壁反射方程的强存在唯一性][
设 $alpha < beta$，漂移与扩散系数在 $[alpha, beta]$ 上 $K$-Lipschitz。则对任意初值与连续滤过的布朗运动，双壁反射随机微分方程存在强解且路径唯一，解取值于 $[alpha, beta]$；系数全局 $C^1$ 时，唯一性在无约束的 càglàd 控制表述下仍然成立。
]

#proof[
解等价于 Skorokhod 双壁反射算子的不动点表示，且把系数截断到 $[alpha, beta]$ 不改变解。先对 Itô 差过程用运行上确界范数的 $L^2$ Grönwall 判据得到路径唯一性，再以 Picard 迭代构造强解。
]

下壁局部时只在 $X_s = alpha$ 处增长，因而对连续 $g$ 有 $integral_0^T g(X_s) dif ell_s^+ = g(alpha)(ell_T^+ - max(0, alpha - x))$。

路径空间一侧，半直线连续轨道上的分布收敛等价于各紧区间限制的分布收敛；借助 Skorokhod 拓扑中的一致加厚与越界集，这一判据可搬到随空间变化的概率空间。Duhamel 映射
$ u |-> e^(-alpha u) y_0 + w(u) - alpha integral_0^u e^(-alpha (u - s)) w(s) dif s $
联合连续，且可由任意连续轨道 $Z$ 经 $W(u) = Z(u) - Z(0) + alpha integral_0^u Z$ 反解。平稳 Ornstein–Uhlenbeck 轨道在双侧 Wiener 平移下满足 Langevin 恒等式，其拉回能量积分在 $lambda > 0$ 时收敛、严格为正并且是缓增随机变量。
