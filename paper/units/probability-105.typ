== 马尔可夫过程的稳健控制、强平稳时与遍历性

设 $S$ 为有限状态空间。矩阵 $Q$ 称为马尔可夫生成元，若其行和为零且非对角元非负。取严格大于所有离去率的时钟率 $Lambda$ 作泊松均匀化，得到随机矩阵 $I + Lambda^(-1) Q$；把它与独立的指数间隔更新过程相乘，就得到右连续且有左极限的样本轨道，其转移半群恰为矩阵指数 $exp(t Q)$，并满足马尔可夫性与 Dynkin 鞅恒等式。有限状态空间上概率分布的集合是紧的；对行随机矩阵 $P$ 与 $0 <= gamma < 1$，矩阵 $I - gamma P$ 可逆并满足离散极值原理。

#definition[稳健马尔可夫决策过程][设 $A$ 为行动空间，$c : S -> bb(R)$ 为每步费用。对每对 $(s, a)$ 给定 $S$ 上概率分布的紧非空集合 $P(s, a)$ 作为不确定集；费用向量与这些不确定集构成一个 $(s, a)$-矩形稳健马尔可夫决策过程。稳健马尔可夫链是其只有单一行动的特殊情形。]

#theorem[稳健 Bellman 算子的收缩性][对 $0 <= gamma < 1$，稳健 Bellman 算子是 $gamma$-压缩映射；策略迭代产生的值函数序列单调不增，并以 $gamma^t$ 的速率几何收敛。]

#proof[压缩性来自逐点的最坏情形估计与 $I - gamma P$ 的逆正性；单调性与几何收敛则是压缩映射的标准推论。]

设 $(E, cal(E))$ 为可测空间，$mu$、$nu$ 为其上的测度，$rho$ 为 $mu$ 关于 $nu$ 的 Radon–Nikodym 导数。分离偏差定义为 $frak(s)(mu, nu) = "esssup"_nu (1 - rho)$，下标表示对 $nu$ 取本性上确界。

#lemma[分离偏差的基本性质][若 $mu$、$nu$ 为概率测度，则 $frak(s)(mu, nu) in [0, 1]$，且它为零当且仅当 $mu = nu$。对任意可测集 $C$ 有 $abs(mu(C) - nu(C)) <= frak(s)(mu, nu)$，并且分离偏差控制全变差距离。若 $mu >= (1 - s) nu$，则 $frak(s)(mu, nu) <= s$；不同点处的 Dirac 质量达到最大值 $1$。]

#proof[前两条由本性上确界的定义得到；事件上的界取指示函数即可，Dirac 情形直接计算。]

设 $X_t$ 是取值于 $E$ 的随机过程，$nu$ 为目标概率测度。若随机时刻 $tau$ 满足每个事件 $lr(\{ tau <= t \})$ 可测，且在该事件上 $X_t$ 与 $tau$ 独立并服从 $nu$，则称 $tau$ 为强平稳时；把 $tau <= t$ 换成 $tau < t$ 得到严格形式。若分离偏差恰好等于尾部概率，则称 $tau$ 为尖锐的。

#theorem[Diaconis–Fill 尾界][若 $tau$ 是强平稳时，则对每个时刻 $t$，$X_t$ 的分布 $P_t$ 满足
$ frak(s)(P_t, nu) <= P(tau > t). $
若在时刻 $t$ 存在 $nu$-正测度的单点 $y$，使得 $tau = t$ 时必有 $X_t = y$，则等号成立。]

#proof[在事件 $lr(\{ tau <= t \})$ 上条件分布已是 $nu$，故密度比在其上恒为 $1$；在补集上用 $1 - rho <= 1$ 估计本性上确界即得尾界，停时状态则给出反向不等式。]

对局部可积的时变生成元控制 $a(t)$，Carathéodory 解给出随机演化族 $P(s, t)$，$0 <= s <= t$。它满足前向与后向 Kolmogorov 积分方程 $P(s, t) = I + integral_s^t P(s, u) a(u) dif u$ 与 $P(s, T) = I + integral_s^T a(u) P(u, T) dif u$，满足半群律 $P(s, r) P(r, t) = P(s, t)$，且每个 $P(s, t)$ 都是行随机矩阵；常值生成元给出 $exp((t - s) Q)$。相应的概率流保持单纯形及其内部，并在 $L^1$ 意义下收缩。

遍历性由 Foster–Lyapunov 漂移条件给出。对非负可测权 $V$，加权全变差距离定义为 $rho_V(mu, nu) = sup lr(\{ abs(integral h dif mu - integral h dif nu) | abs(h) <= V \})$。

#theorem[漂移条件下的遍历性][设 $kappa$ 为马尔可夫核，$V >= 1$ 可测。若存在 $gamma in [0, 1)$ 与 $K >= 0$ 使 $integral V dif(kappa(x)) <= gamma V(x) + K$，并且在 $V$ 的某个子水平集上有小集 Doeblin 次小化，则 $kappa$ 有唯一的不变概率测度 $pi$，其 $V$-矩不超过 $K / (1 - gamma)$，且存在 $M > 0$、$r in (0, 1)$ 使 $rho_(1 + V)(kappa^n(x), pi) <= M r^n$。把几何漂移换成 $W - c_1 W^alpha + B_1$（$0 < alpha < 1$）的多项式漂移，则得到多项式阶的 $f$-变差收敛；连续时间半群有相应的版本。]

#proof[漂移条件把返回小集的时间控制为几何分布，次小化给出有限步内的耦合，于是得到指数收敛；多项式情形用凹的时移耦合代替几何估计。]

#corollary[可逆生成元的谱隙与混合界][设 $Q$ 关于严格正的概率分布 $pi$ 可逆，记 $P_t = exp(t Q)$，$cal(E)_(Q, pi)(f, g) = - lr(chevron.l f, Q g chevron.r)_pi$，并以 $gamma(Q, pi) = inf cal(E)_(Q, pi)(f, f) / "Var"_pi(f)$ 为变分谱隙。则 $gamma(Q, pi) "Var"_pi(f) <= cal(E)_(Q, pi)(f, f)$，逐点混合界 $abs(P_t (i, j) - pi_j) <= sqrt(pi_j / pi_i) exp(- gamma(Q, pi) t)$ 成立，且 $frac(1, 2) exp(- gamma(Q, pi) t) <= d(t)$。谱隙与均匀化的时钟率无关。]

其余方向可以概括如下。逆向对偶 $R W = Q^T R$ 把 $exp(t W)$ 下的测度演化化为 $exp(t Q)$ 的线性组合，并可经时间反转生成元与生成元 Hamiltonian $- W^T$ 重述；不可约生成元有唯一且严格正的平稳分布。二参数非齐次半群配上测度演化系统，在轨道合并的假设下由弱收敛唯一确定极限律。均匀化链为单链时，连续时间过程仍向唯一平稳分布收敛，可达闭集的首达时具有几何尾界与各阶多项式矩；可数状态空间上的 $M/M/1$ 生灭过程则由 Hajek–BGT 型漂移界给出平稳尾界与矩界。对称截断把 Bakry–Émery 局部 Poincaré 不等式推广到无界可观测量，由此得到 $L^2(pi)$ 谱隙收缩、varentropy 混合窗界与截断判据。乘积测度的随机窗口扰动满足 Miller–Peres 型全变差界，区分统计量则给出全变差下界。Orlicz 对偶范数、时变 Dirichlet 型与超 Poincaré 不等式给出 Wang 的超可压缩性积分判据以及能量子水平集的紧性判据。无迹卡尔曼滤波用 Cholesky 因子构造对称 sigma 点并精确匹配二阶矩，Joseph 型中心化残差分解保证后验协方差半正定。
