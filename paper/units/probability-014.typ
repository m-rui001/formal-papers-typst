== 稳定收敛与三角阵列极限定理

设 $(Omega, cal(F), P)$ 为概率空间，$cal(G) subset.eq cal(F)$ 为子 $sigma$-代数。稳定收敛刻画的正是极限与 $cal(G)$ 中事件的关系。

#definition[稳定收敛][设 $X_i : Omega -> E$ 取值于可分度量空间，$l$ 为滤子，$kappa$ 为从 $Omega$ 到 $E$ 上概率测度的马尔可夫核。称 $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，若对每个 $F in cal(G)$ 且 $P(F) > 0$，$X_i$ 在条件律 $P(dot | F)$ 下的推前测度弱收敛于测度 $A mapsto integral kappa(omega, A) P(dif omega | F)$。若 $kappa$ 为常值核，则称 $X_i$ $cal(G)$-混合收敛。]

取 $F = Omega$ 可知稳定收敛蕴含依分布收敛；把极限核换成与它 $P$-几乎处处相等且 $cal(G)$-可测的核，结论不变。

#theorem[稳定收敛的条件刻画与连续映射][设滤子 $l$ 可数生成。(1) $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，当且仅当对每个 $F in cal(G)$、$P(F) > 0$，条件特征函数逐点收敛于 $kappa$ 对条件律的积分；在 $E = bb(R)$ 上，这又等价于条件分布函数在极限分布的每个连续点处收敛。(2) 若 $g : E -> E'$ 可测，且在 $integral kappa(omega, dot) P(dif omega)$ 几乎处处连续，则 $g(X_i)$ 沿 $l$ $cal(G)$-稳定收敛于核 $omega mapsto kappa(omega)∘g^(-1)$。]

#proof[对条件特征函数作截断逼近即可在可数生成的滤子下恢复条件律的弱收敛；连续映射部分则对每个条件律应用几乎处处连续的映射定理。]

三角阵列与鞅阵列的极限理论还需要不同测度空间上的一致可积性。

#definition[一致可积][设 $(Omega_i, P_i)$ 为一族测度空间，$X_i : Omega_i -> bb(R)$ 可积。称族 $(X_i)$ 一致可积，若对每个 $epsilon > 0$ 存在 $K >= 0$，使 $ integral_{abs(X_i) > K} abs(X_i) dif P_i <= epsilon $ 对一切 $i$ 成立。]

一致可积性对几乎处处相等、取绝对值、逐点控制与求和封闭，并蕴含一致的 $L^1$ 界与小测度控制；二阶矩一致有界即足以保证一致可积，四阶矩一致有界则保证平方族一致可积。Williams 定理断言：若 $(X_i)$ 在概率空间族上一致可积，则关于任意子 $sigma$-代数族的条件期望族仍一致可积；Vitali 定理则给出，一致可积且几乎处处收敛的序列必在 $L^1$ 中收敛。

在 $bb(R)^d$ 上，称 $m_n mu_n$ 远离零点半淡收敛于 $nu$，若对每个在零点某邻域上为零的有界连续函数 $f$，有 $ m_n integral f dif mu_n -> integral f dif nu $。这可由远离零点的 Borel 连续集上的测度收敛刻画，也可由带权有限测度的特征函数逐点收敛推出。

#definition[截断特征][经典的无穷可分特征为三元组 $c = (a, b, nu)$，其中 $a$ 为对称半正定矩阵，$b$ 为向量，$nu$ 为 $bb(R)^d$ 上的 Lévy 测度，截断函数取单位球的示性函数。其特征指数为
$ psi_c(u) = i lr(chevron.l u, b chevron.r) - 1/2 lr(chevron.l u, a u chevron.r) + integral (e^(i lr(chevron.l u, x chevron.r)) - 1 - i lr(chevron.l u, x chevron.r) 1_(norm(x) <= 1)) nu(dif x) . $
]

经典特征与光滑截断的三元组互为精确双射，且每个无穷可分概率测度有唯一的经典特征。对半径 $h > 0$，截断协方差 $a^(h)_(i j) = a_(i j) + integral_{norm(x) < h} x_i x_j nu(dif x)$ 半正定，修正漂移 $b^(h)$ 由 $b$ 加上或减去 $nu$ 在球壳 $h <= norm(x) <= 1$ 上的一阶矩得到，特征指数可在任意 $h$ 处精确分裂。

#theorem[三角阵列的卷积幂极限定理][设 $mu_n$ 为 $bb(R)^d$ 上的概率测度，$m_n -> infinity$，$c = (a, b, nu)$ 为经典特征。则卷积幂 $mu_n^("* " m_n)$ 弱收敛于 $c$ 对应的无穷可分律，当且仅当对某个（因而对每个）使球面 $nu$-零测的半径 $h > 0$：(i) $m_n mu_n$ 远离零点半淡收敛于 $nu$；(ii) 截断协方差逐元收敛，$ m_n integral_{norm(x) < h} x_i x_j dif mu_n -> a_(i j) + integral_{norm(x) < h} x_i x_j dif nu $；(iii) 截断漂移收敛，$ m_n integral_{norm(x) < h} x dif mu_n -> b^(h) $。]

#proof[依特征函数证明。截断展开把 $m_n (hat(mu)_n(u) - 1)$ 分解为线性漂移项、二次协方差项与关于 $nu$ 的积分项；条件 (i)–(iii) 与复指数的二阶 Taylor 估计给出它在每个闭球上一致收敛于 $psi_c(u)$，而 $m_n -> infinity$ 使卷积幂的特征函数趋于 $e^(psi_c(u))$，再由特征函数的唯一性定理得结论。]

若第 $n$ 行的 $m_n$ 个随机向量独立同分布、边缘律为 $mu_n$，则行和依分布收敛于该无穷可分律。行长 $m_n = n + 1$ 的 Bernoulli 阵列给出单位 Poisson 律，而 $m_n = 1$ 时两个方向均失效。

对于 $alpha in (0, 2)$ 的多元 $alpha$-稳定吸引域，谱测度 $Gamma$ 给出径向 Lévy 测度，即一维稳定 Lévy 测度与 $Gamma$ 的乘积在极坐标映射下的推前；相应的无穷可分特征为 $(0, kappa_alpha integral s dif Gamma, nu_(alpha, Gamma))$，其指数即多元稳定指数。尾条件 $r^alpha mu(lr(\{ y | norm(y) > r \})) <= M$ 推出重整化测度远离零点的淡收敛，以及一致的截断矩估计，例如 $ n integral_{norm(z) < delta} norm(z)^2 dif mu_n <= M / (1 - alpha / 2) delta^(2 - alpha) $；$alpha != 1$ 时另有相应的一阶矩界。适当的中心化向量满足 $b_n / n -> 0$。

#theorem[稳定 Slutsky 定理与稳定 Cramér–Wold 定理][设滤子 $l$ 可数生成。(1) 若 $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，$Y_i$ 依概率收敛于 $cal(G)$-可测的 $Y$，则 $(X_i, Y_i)$ 沿 $l$ $cal(G)$-稳定收敛于核 $omega mapsto kappa(omega) times.o delta_(Y(omega))$；对连续映射 $g$ 有 $g(X_i, Y_i)$ 稳定收敛于相应的推前核。在 $bb(R)$ 上取乘、除运算即得随机尺度的传递，矩阵情形只需逐元依概率收敛。(2) 在有限维实内积空间上，$X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，当且仅当对每个 $u in E$，$lr(chevron.l u, X_i chevron.r)$ 沿 $l$ $cal(G)$-稳定收敛于 $u$ 诱导的像核；特别地，随机均值与随机协方差的高斯核的稳定收敛由一切一维投影刻画。]

#proof[(1) 把联合条件律分解为 $X_i$ 的条件律与集中于 $Y$ 的 Dirac 核，再应用连续映射定理。(2) 由一维投影的线性张成与特征函数唯一性。]

作为 (1) 的矩阵形式，若 $W_n$ 稳定收敛于零均值高斯核，协方差矩阵列依概率收敛于几乎处处正定的极限，则经矩阵平方根白化后的序列仍稳定收敛于相应的高斯核。
