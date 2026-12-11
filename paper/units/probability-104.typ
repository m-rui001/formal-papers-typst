== 马尔可夫过程：从生成元到路径空间

设 $S$ 为有限状态空间。元素非负且每行之和为 $1$ 的方阵称为行随机矩阵；满足 $P_0 = I$ 与 $P_(s+t) = P_s P_t$ 的行随机矩阵族称为矩阵转移半群。实方阵 $Q$ 称为马尔可夫生成元，若其非对角元非负且每行之和为零，并记 $q_i = sum_(j != i) Q_(i j)$ 为状态 $i$ 的离去率。给定 $Lambda > 0$，一致化链定义为 $P_Lambda = I + Lambda^(-1) Q$；当 $Lambda$ 控制全部离去率时它是行随机矩阵，而零行和条件与细致平衡在 $Q$ 与 $P_Lambda$ 之间等价。

#theorem[泊松一致化][设 $Q$ 为马尔可夫生成元，且 $Lambda >= op("max")_i q_i$。则对一切 $t >= 0$，
$ op("exp")(t Q) = sum_(n=0)^infinity op("exp")(-Lambda t) frac((Lambda t)^n, n!) P_Lambda^n , $
并且 $(op("exp")(t Q))_(t >= 0)$ 是行随机半群，在 $L^infinity$ 算子范数与全变差意义下均为收缩。]
#proof[把生成元写成 $Lambda(P_Lambda - I)$，将矩阵指数按幂级数展开并按 $P_Lambda$ 的幂次整理，即得泊松加权和；行随机性、收缩性与半群律 $op("exp")((s+t) Q) = op("exp")(s Q) op("exp")(t Q)$ 由同一展开逐项得到。]

设 $phi : S -> hat(S)$ 为满射。若同一纤维中的任意两个状态 $s_1, s_2$ 对每个 $y in hat(S)$ 都满足 $sum_(phi(t) = y) M_(s_1 t) = sum_(phi(t) = y) M_(s_2 t)$，则称 $M$ 关于 $phi$ 强可聚集。记 $Phi_phi$ 为 $phi$ 的确定性投影矩阵，$hat(M)$ 为相应的商矩阵。

#proposition[聚集与交织][$M$ 关于 $phi$ 强可聚集，当且仅当存在 $hat(M)$ 使 $M Phi_phi = Phi_phi hat(M)$；此时 $M^n Phi_phi = Phi_phi hat(M)^n$，对生成元有 $op("exp")(t Q) Phi_phi = Phi_phi op("exp")(t hat(Q))$。聚集保持行随机性与生成元性质，并与一致化及平稳分布的推前相容。]
#proof[纤维上的行和相等使 $Phi_phi$ 的列空间在 $M$ 下不变，选取右逆即得商矩阵；迭代与矩阵指数的连续性给出其余等式，行随机性与零行和条件按商矩阵的定义逐纤维求和得到。]

对可数状态空间上的 $Q$-矩阵，以右局部常值、在墓状态吸收的样本路径为轨道，记 $P_t^infinity(x, y)$ 为从 $x$ 出发在时刻 $t$ 位于 $y$ 的概率，$P_t(x, y)$ 为其取实值后的形式，$q_x$ 为总离去率。

#theorem[最小转移概率与后向方程][$P_t^infinity$ 是逐步向后 Volterra 迭代的上确界，并满足向后 Volterra 积分方程。它满足 Chapman–Kolmogorov 恒等式 $P_(s+t)(x, y) = sum_z P_s(x, z) P_t(z, y)$ 与 Lipschitz 界 $abs(P_s(x, y) - P_t(x, y)) <= q_x abs(s - t)$。对 $t > 0$，函数 $t |-> P_t(x, y)$ 可微并满足后向方程 $frac(d, dif t) P_t(x, y) = sum_z Q_(x z) P_t(z, y)$。]
#proof[对跳数作归纳，由跳时与保持时间的独立性得到迭代的 Volterra 表示；Chapman–Kolmogorov 恒等式由向后与向前两种迭代的交换性给出，再由全变差收缩导出 Lipschitz 界，最后对积分方程求导。]

若 $Lambda : hat(S) times S$ 是 $phi$ 的马尔可夫截面，即行随机且 $Lambda Phi_phi = I$，则交织条件 $Lambda P_t = Lambda P_t Phi_phi Lambda$ 使融合族 $Lambda P_t Phi_phi$ 仍为转移半群，并把 upstairs 柱矩阵夹成 downstairs 柱矩阵，从而给出投影过程的有限维分布恒等式。算子 $L_X$ 与 $L_Y$ 关于矩阵 $D$ 对偶，是指 $L_X D = D L_Y^upright(T)$；该条件等价于逐步期望对偶式，并对矩阵幂、与 $L_X$ 交换的算子以及 Hadamard 乘积封闭。在有限状态空间上，全变差距离、相对熵、卡方偏差、分离偏差与 $l^infinity$ 相对偏差之间存在系统比较，例如 $2 d_"TV"^2 <= D_"KL" <= d_(2, pi)^2$；有限时域马尔可夫轨道测度的相对熵满足逐步可加的链式法则。

#definition[泊松驱动的分段确定性过程][设 $E$ 为可测空间，$Phi : bb(R) -> E -> E$ 为确定性流，$psi : E -> M -> E$ 为跳后更新映射。取独立同分布的指数等待时间与独立标记，递归定义跳后状态 $Y_(k+1) = psi(Phi(tau_k, Y_k), m_k)$，并令 $X_t = Phi(t - T_(N_t), Y_(N_t))$，其中 $T_k$ 为累积跳时，$N_t$ 为 $[0, t]$ 内的跳数。]

#theorem[Dynkin 公式][设等待时间率为 $mu > 0$，$S$ 为正向不变集，$f$ 及其沿流的方向导数 $D f$ 在 $S$ 上有界可测。则
$ bb(E)[f(X_t)] = bb(E)[f(X_0)] + integral_0^t bb(E)[D f(X_s) + mu integral_M (f(psi(X_s, m)) - f(X_s)) dif nu(m)] dif s . $
因而 $t |-> bb(E)[f(X_t)]$ 在 $[0, infinity)$ 上可微并满足相应的微分方程；纯跳情形不需要状态空间上的拓扑与连续性假设。]
#proof[在第 $k$ 个跳时上对指数等待时间作补偿，得到补偿子恒等式，再对独立标记积分并按跳数求和；微分方程由积分公式与被积函数的连续性给出。]

在连续轨道空间 $C(bb(R)_(>= 0), S)$ 上，路径律族 $x |-> P_x$ 称为 Feller 的，若它是马尔可夫的，且对每个有界连续泛函 $F$，$x |-> integral F dif P_x$ 连续。Feller 路径律族在闭集的首中时处满足强马尔可夫积分分解，标准 Wiener 测度在独立前缀与增量的黏合下不变。时变有限状态过程的有限维柱测度族是相容的，由射影极限得到路径空间概率测度，其一维边缘由矩阵演化给出。

#theorem[对称半群、谱隙与遍历性][自伴马尔可夫 $L^2$ 半群保持非负性与质量，并在 $L^1$ 与 $L^2$ 上收缩。若对均值为零的 $f$ 有 $norm(P_t f) <= op("exp")(-lambda t) norm(f)$，则称 $lambda$ 为谱隙。谱隙为正的有限状态链无需可逆即依全变差指数混合，并由最坏情形相对变熵给出混合时间窗口界；具有全局 Lipschitz 漂移与强制条件的过阻尼 Langevin 扩散在二次或指数 Lyapunov 漂移下指数遍历，其 ULA 离散化的有限时间全变差误差有显式界。]

#remark[泊松连续化与局部 Poincaré 不等式][对马尔可夫核 $kappa$ 的速率 $1$ 泊松连续化半群 $cal(P)_t f = op("exp")(-t) sum_n frac(t^n, n!) kappa^n f$ 满足半群律，与差分生成元交换并满足 Kolmogorov 前向与后向微分公式；在非自治 Bakry–Émery 曲率条件下可得局部 Poincaré 不等式。]
