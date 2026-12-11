== 最优传输的对偶、唯一性与定量估计

设 $X$ 与 $Y$ 为 Polish 伪度量空间，$cal(P)(X)$ 为 $X$ 上 Borel 概率测度全体。对非负下半连续代价 $c : X times Y -> [0, infinity]$，最优传输问题是在给定边缘的耦合上极小化积分代价。

#definition[传输代价与 Wasserstein 距离][
  记 $"Cpl"(mu, nu)$ 为边缘分别为 $mu$ 与 $nu$ 的耦合全体，传输代价为
  $ cal(T)_c (mu, nu) = inf_(pi in "Cpl"(mu, nu)) integral c(z) dif pi(z) $。
  取 $c(x, y) = d(x, y)^p$ 并在具有有限 $p$ 阶矩的概率测度上取 $p$ 次根，即得 $p$-Wasserstein 距离 $W_p$。
]

对偶是这一结构的核心。$p = 1$ 时 Kantorovich–Rubinstein 公式把 $W_1$ 写成 Lipschitz 函数期望差的上确界；在 Polish 假设下该上确界可达。

#theorem[Polish 空间上的 Kantorovich 对偶][
  设 $1 <= p < infinity$，$mu, nu in cal(P)(X)$ 具有有限 $p$ 阶矩。则
  $ W_p(mu, nu)^p = sup_(f, g) lr(( integral f dif mu + integral g dif nu )) $，
  其中上确界取遍所有满足 $f(x) + g(y) <= d(x, y)^p$ 的全局 Lipschitz 势对。特别地，存在 $1$-Lipschitz 函数 $f$ 使 $W_1(mu, nu) = integral f dif mu - integral f dif nu$；若 $pi$ 是最优耦合，则 $f(x) - f(y) = d(x, y)$ 在 $pi$ 几乎处处成立，且当 $mu != nu$ 时 $f$ 的 Lipschitz 半范数恰为 $1$。
]
#proof[
  有界连续势的 Polish 对偶给出等式，而代价 $d^p$ 的共轭势保持 Lipschitz 正则性，故上确界可限制在 Lipschitz 势对上；紧性与下半连续性保证可达，互补松弛由等号条件积分得到。
]

一维情形可以显式求解。记 $F_mu$ 为 $mu$ 的分布函数，$Q_nu$ 为 $nu$ 的分位函数，复合 $Q_nu compose F_mu$ 给出单调非减的传输映射。

#theorem[一维单调耦合的唯一性][
  设 $mu, nu in cal(P)(bb(R))$，$1 < p < infinity$，且 $p$ 次幂代价的传输代价有限。则由分位函数构造的单调耦合是唯一的 $W_p$-最优耦合。更一般地，对连续非负严格凸函数 $h$，位移代价 $h(x - y)$ 的最优耦合唯一；任何支撑在序链上的耦合都与单调耦合相等。
]
#proof[
  下闭象限上的质量由两个边缘唯一确定，故链支撑耦合只能是单调耦合；严格凸性排除其余最优解。指数 $p = 1$ 时唯一性失效，紧支撑的两点测度即可给出反例。
]

经验测度的收敛速率由二进分解给出。

#theorem[经验测度的非渐近收敛速率][
  设 $mu$ 为 $bb(R)^d$ 上具有有限 $q$ 阶矩的 Borel 概率测度，$q > 1$，并排除临界指数：$d <= 2$ 时 $q != 2$，$d > 2$ 时 $q != d/(d-1)$。则存在只依赖于 $d$ 与 $q$ 的常数 $C > 0$，使对每个 $n >= 1$，
  $ bb(E)[W_1(mu, hat(mu)_n)] <= C r_(d, q)(n) $，
  其中 $d = 1$ 时 $r_(d, q)(n) = n^(-1/2) + n^(-(q-1)/q)$，$d = 2$ 时多出因子 $log(1+n)$，其余维数由同一率函数给出。
]
#proof[
  将 Kantorovich–Rubinstein 对偶限制在二进 Haar 函数上，在二进环与各分辨率上求和；环上质量由矩条件控制，经验频率的偏差由乘积测度下的二项 $L^1$ 估计给出，重级数求和即得率函数。
]

熵正则化使问题严格凸化。固定温度 $epsilon > 0$，以 $cal(T)_epsilon (mu, nu)$ 记加入相对熵惩罚后的传输代价，$S_epsilon$ 记相应的 Sinkhorn 散度。

#theorem[熵正则传输的拉回不变性与收缩][
  设 $f$ 与 $g$ 可测，$epsilon != 0$。则把代价与势沿 $f$ 与 $g$ 拉回所得的熵传输代价，等于把边缘沿 $f$ 与 $g$ 前推所得的熵传输代价，Sinkhorn 散度同样如此。若 $c_1 <= a c_2$ 且 $a < infinity$，则相应代价之比不超过 $max(a, 1)$。若 $f$ 为 $K$-Lipschitz，则 $p$ 次幂代价的熵传输以 $max(K^p, 1)$ 为因子收缩，二次代价时指数为 $2$，且该常数在 $0 < K < 1$ 时是尖锐的。
]
#proof[
  耦合沿 $f$ 与 $g$ 的前推与拉回互为逆运算，相对熵在确定性前推下不变；收缩估计由代价的逐点比较与 $max(a, 1)$ 的单调性得到，尖锐性由 $bb(R)$ 上 $delta_0$ 与 $delta_1$ 在伸缩映射下的直接计算给出。
]

二次代价在椭圆分布族上可以精确计算。以 $cal(N)(m, Sigma)$ 记均值 $m$、协方差 $Sigma$ 的多元高斯分布，$Sigma$ 允许退化。

#corollary[高斯分布的二次代价与 Gelbrich 下界][
  对任意具有有限二阶矩的概率测度 $mu, nu$，
  $ W_2(mu, nu)^2 >= norm(m_mu - m_nu)^2 + op("tr")lr(( Sigma_mu + Sigma_nu - 2 (Sigma_mu^(1/2) Sigma_nu Sigma_mu^(1/2))^(1/2) )) $；
  当 $mu$ 与 $nu$ 为高斯分布时等号成立。
]
#proof[
  耦合的联合协方差矩阵分块半正定，交叉协方差的迹以 Bures 平方根的迹为上界；高斯情形由正交 Procrustes 最优耦合取到等号。
]

上述结论还有若干自然的延伸。若 $E$ 为真赋范空间，$1 <= p_1 < p_2 < infinity$，则二阶矩不超过给定界的测度在 $cal(P)_(p_1)(E)$ 中相对紧，而 $p_1 = p_2$ 时该结论失效。二次 Wasserstein 重心在可分 Hilbert 空间上由成对代价的多边缘问题刻画，并在平移与正定仿射前推下等变，两点重心即测地插值。有限支撑测度上的 $W_1$ 由置换匹配达到，分数边缘的最优耦合可取为同一分数阶。测度值映射的最优耦合的可测选择、Markov 核混合下 $W_p$ 的凸性，以及 Arens–Eells 空间与尖点 Lipschitz 函数空间的对偶，也在同一框架内成立。条件的必要性由反例说明：$bb(R)$ 上测度列 $(1 - 1/(n+1)) delta_0 + (n+1)^(-1) delta_(sqrt(n+1))$ 弱收敛到 $delta_0$ 且一阶矩收敛，但二阶矩与 $W_2$ 距离均不收敛。
