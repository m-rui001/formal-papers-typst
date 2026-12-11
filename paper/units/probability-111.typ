== 矩、累积量与矩问题

设 $(Omega, \mu)$ 为概率空间，$X, Y$ 为其上的实值随机变量，并记期望为 $bb(E)[f] = integral_Omega f dif mu$。

#definition[各类矩与累积量][ 原始矩 $m_n(X) = bb(E)[X^n]$，中心矩 $mu_n(X) = bb(E)[(X - m_1(X))^n]$，下降阶乘矩 $mu_((n))(X) = bb(E)[(X)_((n))]$，其中 $(x)_((n)) = x(x-1) dots.c (x-n+1)$。令指数可积域 $cal(D)_X = lr(\{ t in bb(R) | e^(t X) in L^1(\mu) \})$，在其上定义累积量母函数 $K_X(t) = log bb(E)[e^(t X)]$，并称 $kappa_n(X) = K_X^((n))(0)$ 为 $X$ 的 $n$ 阶累积量。 ]

三种矩之间由线性关系互相转换，系数是二项式系数与两类 Stirling 数。

#lemma[矩的转换公式][ 若 $X^k in L^1(\mu)$ 对所有 $k <= n$ 成立，则
$ mu_n(X) = sum_(k=0)^n binom(n, k) (-m_1(X))^(n-k) m_k(X) $，
$ m_n(X) = sum_(k=0)^n S(n, k) mu_((k))(X) $，
$ mu_((n))(X) = sum_(k=0)^n (-1)^(n-k) s(n, k) m_k(X) $，
其中 $S(n,k)$ 与 $s(n,k)$ 分别为第二类与带符号的第一类 Stirling 数。特别地 $"Var"(X) = m_2(X) - m_1(X)^2 = mu_((2))(X) + m_1(X) - m_1(X)^2$。 ]

#proof[ 前两式分别由 $(X - m_1)^n$ 的二项式展开与 $x^n = sum_k S(n,k) (x)_((k))$ 积分得到；第三式由下降阶乘多项式在单项式基下的展开给出。 ]

累积量把独立和的卷积变成加法，因而是研究矩的更自然的量。

#theorem[累积量的可加性与半不变性][ 设 $0$ 为 $cal(D)_X$ 的内点。则 $K_X$ 在 $cal(D)_X$ 的内部光滑，且矩母函数的 $n$ 阶导数在 $0$ 处等于 $m_n(X)$。若 $X$ 与 $Y$ 独立并各自满足同样的内点条件，则 $kappa_n(X+Y) = kappa_n(X) + kappa_n(Y)$。对任意 $a, c in bb(R)$，有 $kappa_n(a X) = a^n kappa_n(X)$，$kappa_1(X+c) = kappa_1(X) + c$，而当 $n >= 2$ 时 $kappa_n(X+c) = kappa_n(X)$。 ]

#proof[ 由 $K_(X+Y) = K_X + K_Y$、$K_(a X)(t) = K_X(a t)$ 与 $K_(X+c)(t) = K_X(t) + c t$ 逐阶求导即得；导数与矩的对应则由被积函数在指数可积域内部可微并可用控制收敛。 ]

累积量还可纯组合地刻画：若 $Pi_n$ 为 $n$ 元集合的划分格，则
$ kappa_n(X) = sum_(P in Pi_n) (-1)^(|P|-1) (|P|-1)! product_(I in P) m_(|I|)(X) $。
于是解析定义与组合定义一致，并且若所有奇数阶矩消失，则所有奇数阶累积量也消失。

设 $cal(G)$ 为子 $sigma$-代数，记条件期望 $bb(E)[X | cal(G)]$、条件方差 $"Var"[X | cal(G)]$ 与条件协方差 $"cov"[X, Y | cal(G)]$。

#theorem[全协方差公式与 $L^2$ 投影][ 对平方可积的 $X, Y$，几乎处处有
$ "cov"[X, Y | cal(G)] = bb(E)[X Y | cal(G)] - bb(E)[X | cal(G)] bb(E)[Y | cal(G)] $，
且 $bb(E)["cov"[X, Y | cal(G)]] + "cov"(bb(E)[X | cal(G)], bb(E)[Y | cal(G)]) = "cov"(X, Y)$。若 $cal(G)_1 subset.eq cal(G)_2$，则
$ bb(E)["Var"[X | cal(G)_2]] <= bb(E)["Var"[X | cal(G)_1]] <= "Var"(X) $，
并且对 $cal(G)$-可测的平方可积 $Z$ 有
$ bb(E)[(X - Z)^2 | cal(G)] = "Var"[X | cal(G)] + (bb(E)[X | cal(G)] - Z)^2 $。 ]

#proof[ 条件期望是 $L^2(\mu)$ 到 $cal(G)$-可测子空间上的正交投影；全协方差公式由塔性质对 $X Y$ 展开得到，单调性与勾股恒等式则是投影的标准性质。 ]

投影观点还给出条件 Cauchy–Schwarz 不等式，以及以有限个 $cal(G)$-可测函数作线性预测时的最小二乘解由 Gram 正规方程刻画的结论。

矩的另一用途是给出不依赖分布的偏差界。

#theorem[单侧偏差与反集中界][ 设 $X$ 平方可积且 $t > 0$，则
$ mu(lr(\{ omega | t <= X(omega) - bb(E)[X] \})) <= "Var"(X) / ("Var"(X) + t^2) $。
若 $Z >= 0$ 且 $Z in L^p(\mu)$，$p > 1$，$0 <= theta <= 1$，则
$ (1 - theta)^p bb(E)[Z]^p <= mu(lr(\{ omega | theta bb(E)[Z] < Z(omega) \}))^(p-1) bb(E)[Z^p] $。 ]

#proof[ 第一式是对 $X - bb(E)[X] + "Var"(X)/t$ 应用柯西–施瓦茨不等式；第二式对事件示性函数应用 Hölder 不等式。 ]

作为四阶矩的特例，若 $bb(E)[X] = 0$、$bb(E)[X^2] = 1$、$bb(E)[X^4] <= 2$，则
$ sqrt(3) - 3/2 <= mu(lr(\{ omega | 0 < X(omega) \})) $；再假设 $bb(E)[X^3] = 0$，则下界可改进为 $1/4$，并有 $1 / (2 bb(E)[X^4]) <= mu(lr(\{ omega | X(omega) < 0 \}))$。类似地，指数尾 $mu(lr(\{ t < X \})) <= K e^(-t/beta)$ 给出截断超额积分的层蛋糕估计，而对取值于 $[m, M]$、$[n, N]$ 的有界变量有 Grüss 型界
$ abs("cov"(f, g)) <= kappa (M - m)(N - n) $，其中测度敏感常数 $kappa <= 1/4$。

最后考虑矩序列的可实现性。

#theorem[Hamburger 矩问题][ 实数列 $(s_n)$ 是某个有限 Borel 测度的矩序列，当且仅当所有有限 Hankel 矩阵 $H_N = (s_(j+k))_(0 <= j, k < N)$ 半正定；它是某个概率测度的矩序列，当且仅当再要求 $s_0 = 1$。 ]

#proof[ 必要性来自 $sum_(j,k) c_j c_k s_(j+k) = integral (sum_j c_j x^j)^2 dif mu >= 0$；充分性利用非负一元多项式可写成两个平方之和，再由 Riesz 的正线性延拓定理构造测度。 ]

#theorem[Carleman 判据与矩方法][ 设 $\mu$ 的各阶矩有限。若 $sum_(n >= 1) (integral x^(2n) dif mu)^(-1/(2n)) = infinity$，则 $\mu$ 由其矩唯一确定。若概率测度列 $\mu_i$ 的各阶矩收敛于某个矩确定概率测度 $\mu$ 的各阶矩，则 $\mu_i$ 弱收敛于 $\mu$。 ]

#proof[ 矩确定性由 Hamburger 定理与 Carleman 的发散级数判据得到；弱收敛则先用矩的收敛控制尾部、抽出子列极限，再由矩确定性识别该极限。 ]

#example[典型分布][ 对高斯分布 $cal(N)(m, v)$，有 $kappa_1 = m$ 且 $n >= 3$ 时 $kappa_n = 0$，其累积量幂级数在整个复平面上收敛。对称 Rademacher 分布满足 $kappa_2 = 1$、$kappa_4 = -2$、$kappa_6 = 16$，其累积量幂级数的收敛半径恰为 $pi/2$。参数为 $r$ 的 Poisson 分布的下降阶乘矩为 $r^n$，原始矩由 Touchard 多项式给出，Fano 因子等于 $1$。 ]
