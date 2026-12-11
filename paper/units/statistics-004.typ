== 贝叶斯后验：适定性、稳定性与高斯共轭

设 $Theta$ 为可测参数空间，$psi_0$ 为其上的参考测度，一般取为概率先验。给定前因子 $A$ 与势函数 $Phi$，广义 Gibbs 后验用未归一化的似然 $A(theta) exp(-Phi(theta))$ 对先验加权。

#definition[广义 Gibbs 后验][
  配分函数与后验密度分别为
  $ Z_(psi_0)(A, Phi) = integral_Theta A(theta) exp(-Phi(theta)) dif psi_0(theta), quad f_(A, Phi)(theta) = Z_(psi_0)(A, Phi)^(-1) A(theta) exp(-Phi(theta)) $
  后验测度 $mu_(A, Phi)$ 是以 $f_(A, Phi)$ 为密度、相对于 $psi_0$ 的测度。
]

高斯失配的反问题都落在这一框架内：取 $Phi(theta) = norm(y - G(theta))^2 / (2 sigma^2)$，或取 $Phi(theta) = 1/2 lr(chevron.l y - G(theta), Gamma^(-1) (y - G(theta)) chevron.r)$，其中 $Gamma$ 为正定噪声协方差，各向同性时二者一致。

#theorem[适定性与 Hellinger 稳定性][
  若 $psi_0$ 为概率测度，$A > 0$ 几乎处处且似然可积，则 $Z_(psi_0)(A, Phi) > 0$ 且 $mu_(A, Phi)$ 为概率测度；势函数加常数不改变后验。若 $Phi$ 与 $hat(Phi)$ 非负可测，则
  $ abs(Z_(psi_0)(A, Phi) - Z_(psi_0)(A, hat(Phi))) <= sqrt(integral A dif psi_0) sqrt(integral A (Phi - hat(Phi))^2 dif psi_0) $
  且两个后验的平方 Hellinger 距离被同一 $A$-加权 $L^2(psi_0)$ 误差控制。
]

后验推过 Markov 核不增大平方 Hellinger 距离；对范数有界于 $M$ 的 Banach 值观测量，两个后验期望之差不超过 $2 M$ 倍 Hellinger 距离。各向同性 Student-$t$ 势关于前向预测全局 Lipschitz，常数为 $(alpha + d/2) / sqrt(2 beta)$，故前向模型的 $L^2$ 近似误差直接给出后验的线性稳定性。尺度重整后的后验在局部二次展开下依 $L^1$ 收敛于非退化高斯分布。

#theorem[高斯模型的共轭更新][
  设 $X tilde.eq product.co_i cal(N)(mu_0(i), v_0(i))$ 与 $N tilde.eq product.co_i cal(N)(0, v_N(i))$ 独立，$Z = X + N$。则 $X$ 给定 $Z = z$ 的正则条件分布仍为乘积高斯，其第 $i$ 个坐标的均值为 $mu_0(i) + v_0(i) / (v_0(i) + v_N(i)) (z_i - mu_0(i))$，方差为 $v_0(i) v_N(i) / (v_0(i) + v_N(i))$。
]

层次模型同样共轭：正态–逆 Wishart 先验下协方差的边缘仍为逆 Wishart，均值给定协方差的条件律为 $cal(N)(mu_0, tau^(-1) S)$，族在可逆仿射变换与坐标置换下等变；把逆 Gamma 尺度混合掉则得到多元 Student-$t$ 分布及其精确边缘化公式。

#theorem[条件期望的均方最优性][
  设 $(Omega, mu)$ 为有限测度空间，$E$ 为实 Hilbert 空间，$X in L^2(mu; E)$，$m$ 为子 $sigma$-代数。则残差 $X - mu[X | m]$ 与每个 $m$-可测的 $Z in L^2(mu; E)$ 正交，因而
  $ integral norm(X - Z)^2 dif mu = integral norm(X - mu[X | m])^2 dif mu + integral norm(mu[X | m] - Z)^2 dif mu $
  特别地，$mu[X | m]$ 是均方误差的极小元，且在几乎处处意义下唯一。
]

按坐标平均后，最小均方误差与贝叶斯重叠互补；条件于更细的 $sigma$-代数不增加最小均方误差，对观测量作可测后处理亦然。对角高斯模型中它化为后验方差的平均 $1/d sum_i v_0(i) v_N(i) / (v_0(i) + v_N(i))$。错配的高斯信道里，边缘密度的对数导数由后验均值给出。

#theorem[Doob 后验相合性][
  设 $Theta$ 为标准 Borel 空间，$cal(X)$ 为可数生成的观测空间，$R : Theta arrow.r.squiggly cal(X)$ 为单射 Markov 核。则对任意先验 $Q$、$Q$-几乎处处的 $theta$ 与独立同分布样本 $x_1, dots, x_n$，后验期望 $Q[f(theta) | x_1, dots, x_n]$ 几乎必然收敛于 $f(theta)$；对平方可积的 $f$ 亦在 $L^1$ 与 $L^2$ 中收敛。
]

可信集与频率覆盖的关系由同一套分解给出：水平 $1 - a$ 的可信集在先验质量为正的参数处以至少 $1 - a$ 除以该先验质量的概率覆盖该参数；有限样本空间上，Le Cam 型 Hellinger 检验给出非渐近的后验收缩。

高斯过程一侧，设 $K$ 为协方差核，$K_z$ 为样本 $z_1, dots, z_n$ 的 Gram 矩阵，$k_z(x)_i = K(z_i, x)$。正则化后验均值与方差为 $mu_n(x) = k_z(x)^top (K_z + lambda I)^(-1) y$ 与 $sigma_n^2(x) = K(x, x) - k_z(x)^top (K_z + lambda I)^(-1) k_z(x)$。无噪声时，先对设计点条件化再纳入新点，与一次性条件化给出同一后验，其协方差按秩一修正更新；信息增益 $1/2 log det(I + lambda^(-1) K_z)$ 非负且可望远镜求和，自归一化过程在条件次高斯噪声下构成指数超鞅，从而给出时间一致的置信界。岭回归的精度矩阵 $X^top X + op("diag")(psi)$ 在 $psi_i > 0$ 时正定，简单克里金与普通克里金则是常数趋势下广义最小二乘的特例。

采集函数方面，对 $Z tilde.eq cal(N)(m, s^2)$，记 $Phi$、$phi$ 为标准正态的分布函数与密度，标准化改进为 $zeta = (y^* - m) / s$，则期望改进为 $"EI" = (y^* - m) Phi(zeta) + s phi(zeta)$，其方差为 $"EI" (y^* - m - "EI") + s^2 Phi(zeta)$；二者分别是 $max(y^* - Z, 0)$ 的期望与方差，在 $s > 0$ 时严格为正且至多为 $s^2$。

#theorem[固定先验期望改进的收敛率][
  在 $bb(R)^d$（$d >= 1$）中具有非空内部的紧域上，取各向异性 Matérn-$frac(5, 2)$ 核与固定先验均值，只要目标函数属于相应的再生核 Hilbert 空间，则期望改进序列的累积遗憾以 $O(n^(-1/d))$ 的速率收敛。
]

其余模型给出各自的最优性刻画：有限类高斯朴素贝叶斯的判别式最大化与错误率互补，二项混淆率的极大似然估计，非参数混合的广义极大似然估计集及其拟合密度的唯一性，Gamma–Laplace 尺度混合的 Lomax 边缘化与迭代重加权 $ell_1$ 序列的单调下降，以及加权二次、熵与 LINEX 损失下 Bayes 估计的显式解与唯一性。
