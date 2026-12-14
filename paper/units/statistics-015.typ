== 指数族与高斯过程

设 $(cal(X), cal(F))$ 为可测空间，$mu$ 为其上的测度，$a : cal(X) -> bb(R)$ 为非负可测的载体密度，$T : cal(X) -> bb(R)^q$ 为可测的充分统计量。对自然参数 $eta in bb(R)^q$，令
$ h_eta (x) = a(x) exp( sum_(j=1)^q eta_j T_j (x) ) , quad Z(eta) = integral h_eta dif mu , quad A(eta) = log Z(eta) . $

#definition[正则指数族][ 自然参数域是使 $h_eta$ 可积且 $Z(eta) > 0$ 的参数全体：
$ Omega = lr(\{ eta in bb(R)^q | h_eta in L^1 (mu) and Z(eta) > 0 \}) . $
对 $eta in Omega$，
$ dif P_eta = a(x) exp( sum_j eta_j T_j (x) - A(eta) ) dif mu $
是概率测度。记其均值参数为 $m_j (eta) = integral T_j dif P_eta$，协方差矩阵为
$ Sigma_(i j) (eta) = integral (T_i - m_i (eta)) (T_j - m_j (eta)) dif P_eta . $
若对每个 $eta in Omega$，线性组合 $sum_j y_j T_j$ 几乎必然为常数蕴含 $y = 0$，则称该族在 $Omega$ 上极小。 ]

#theorem[矩、凸性与加权极大似然][ 自然参数域 $Omega$ 是凸集。设 $U subset Omega$ 为开集，则 $Z$ 与 $A$ 在 $U$ 上按 Fréchet 意义可微，$nabla A(eta) = m(eta)$，且 $partial_i m_j (eta) = Sigma_(i j) (eta)$；$A$ 在开凸子集上为凸函数。若该族在开集 $U$ 上极小，则 $Sigma(eta)$ 在 $U$ 上正定，且 $m$ 在 $U$ 上单射。对带权样本 $lr((x_i, w_i))_(i in s)$，记 $bar(T)_j = (sum_(i in s) w_i T_j (x_i)) / (sum_(i in s) w_i)$，则加权对数似然与 $eta |-> sum_j eta_j bar(T)_j - A(eta)$ 只差一个与 $eta$ 无关的常数；在开凸子集 $U$ 上，$eta_0 in U$ 是它的极大点当且仅当 $m(eta_0) = bar(T)$，且这样的 $eta_0$ 唯一。 ]

#proof[ 开集上 $h_eta$ 的各阶多项式矩可积，故可在积分号下求导；极小性排除了退化方向，从而给出协方差矩阵的正定性与均值参数的单射性。极大似然的刻画是驻点条件，其余由 $A$ 的凸性得到。 ]

#example[Weibull 族与正态位置族][ 在正象限上取 $a(x) = product_(j=1)^d k_j x_j^(k_j - 1)$，$T_j (x) = x_j^(k_j)$，其中形状参数满足 $k_j > 0$。则独立 Weibull 分布落入上述指数族，其自然参数为 $eta_j = - lambda_j^(-k_j)$，落在开负象限中；在该象限上均值参数为 $-1 / eta_j = lambda_j^(k_j)$，协方差矩阵为对角阵，对角元为 $1 / eta_j^2$，且该族极小。在非负权重、总权为正且观测为正的条件下，加权极大似然的尺度参数为
$ lambda_j = lr(( (sum_(i in s) w_i x_(i j)^(k_j)) / (sum_(i in s) w_i) ))^(1 / k_j) , $
并且唯一。对一维正态位置族，取 $a(x) = (2 pi)^(-1/2) exp(- x^2 / 2)$，$T(x) = x$，则自然参数域为整个 $bb(R)$，$A(eta) = eta^2 / 2$，$P_eta$ 为方差为 $1$、均值为 $eta$ 的正态分布，均值参数为 $eta$，协方差为 $1$，且该族极小。 ]

设 $X$ 为指标集，$k : X times X -> bb(R)$ 为核，$Z = (z_i)_(i in I)$ 为有限节点族，$Y = (y_i)_(i in I)$ 为观测值。

#definition[高斯过程后验预测][ 记 $K_(Z Z) = (k(z_i, z_j))_(i j)$，$k_Z (x) = (k(z_i, x))_i$，并令 $tilde(K)_(Z Z) = K_(Z Z) + lambda^2 I$。后验均值、后验协方差核与后验方差分别为
$ mu(x) = lr(chevron.l k_Z (x), tilde(K)_(Z Z)^(-1) Y chevron.r) , $
$ k_(Z, lambda) (x, x') = k(x, x') - lr(chevron.l k_Z (x), tilde(K)_(Z Z)^(-1) k_Z (x') chevron.r) , quad sigma^2_(Z, lambda) (x) = k_(Z, lambda) (x, x) . $
对另一节点族 $Z'$，批量预测的均值为 $K_(Z' Z) tilde(K)_(Z Z)^(-1) Y$，协方差矩阵为 $K_(Z' Z') - K_(Z' Z) tilde(K)_(Z Z)^(-1) K_(Z Z')$。 ]

#theorem[后验协方差核的正定性][ 设 $k$ 半正定且 $lambda != 0$。则 $tilde(K)_(Z Z)$ 正定，后验协方差核 $k_(Z, lambda)$ 仍是 $X$ 上的半正定核，并且 $0 <= sigma^2_(Z, lambda) (x) <= k(x, x)$。若 $cal(H)_k$ 为以 $k$ 为再生核的 Hilbert 空间，$w(x) = tilde(K)_(Z Z)^(-1) k_Z (x)$，$r(x) = k(·, x) - sum_i w_i (x) k(·, z_i)$，则
$ k_(Z, lambda) (x, x') = lr(chevron.l r(x), r(x') chevron.r)_(cal(H)_k) , quad sigma^2_(Z, lambda) (x) = norm(r(x))^2_(cal(H)_k) + lambda^2 norm(w(x))^2_2 . $ ]

#proof[ 对任意非零系数 $c$ 有 $sum_(i j) c_i k(z_i, z_j) c_j + lambda^2 norm(c)^2_2 > 0$，故正则化 Gram 矩阵正定。后验核是增广节点集上联合 Gram 矩阵的 Schur 补，因此半正定；残差分解由再生性质直接展开。 ]

典型的协方差核都满足上述条件。平方指数核 $k_(lambda, beta) (x, y) = lambda exp(- norm(x - y)^2 / (2 beta^2))$ 在任意实内积空间上半正定（$lambda >= 0$，$beta != 0$），当 $lambda > 0$ 时在两两互异的节点上严格正定。各向异性版本 $k_phi (x, y) = exp(- sum_j phi_j (x_j - y_j)^2)$ 在 $phi_j > 0$ 时严格正定；若 $0 < phi_(1, j) <= phi_(2, j)$，则 $lr(( product_j sqrt(phi_(2, j) / phi_(1, j)) )) k_(phi_2) - k_(phi_1)$ 半正定。有理二次核 $lambda (1 + norm(x - y)^2 / (2 alpha beta^2))^(- alpha)$ 是平方指数核按 Gamma 分布的尺度混合，故在 $lambda > 0$、$alpha > 0$、$beta != 0$ 时严格正定，并在 $alpha -> infinity$ 时逐点收敛到平方指数核；它在一维网格上的单元平均可写成误差函数的闭式。对中心化二元高斯输入，误差函数激活给出反正弦核
$ kappa_"erf" (u, v, c) = 2 / pi arcsin(2 c / (sqrt(1 + 2 u) sqrt(1 + 2 v))) , $
线性整流激活给出
$ kappa_"ReLU" (u, v, c) = sqrt(u v) / (2 pi) (sin theta + (pi - theta) cos theta) , quad theta = arccos(c / sqrt(u v)) , $
阶梯激活给出 $(pi - theta) / (2 pi)$。把这些闭式逐元素作用在半正定矩阵上仍得到半正定矩阵，因而与任意半正定核复合仍给出半正定核。

#theorem[信息增益与自归一化集中][ 对零均值高斯过程回归，记 $M_x = K_x + sigma^2 I$，则后验均值为 $lr(chevron.l k_x (z), M_x^(-1) y chevron.r)$，后验方差为 $k(z, z) - lr(chevron.l k_x (z), M_x^(-1) k_x (z) chevron.r)$，有限样本信息增益为 $gamma(x) = 1/2 log op("det")(I + sigma^(-2) K_x)$。$gamma(x)$ 随样本逐点加入满足望远镜恒等式，并等于带噪观测与整条样本路径之间的互信息；记 $gamma_t$ 为它对 $t$ 点设计的上确界，则后验方差之和与预测带宽之和均由 $gamma_t$ 控制。若观测噪声条件 $R$-次高斯，则核化的自归一化二次型 $norm(epsilon)^2_2 - sigma^2 lr(chevron.l epsilon, M_x^(-1) epsilon chevron.r)$ 给出对任意时刻同时成立的置信界，其半径由信息增益与对数项控制。 ]

#proof[ 逐步递推由分块矩阵的 Schur 补公式给出；集中不等式由高斯混合指数过程构成的超鞅与相应的极大不等式得到。 ]
