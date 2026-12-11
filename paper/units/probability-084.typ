== 最长递增子序列的渐近规律

设 $sigma in frak(S)_N$ 为 $N$ 元置换，记 $"LIS"(sigma)$ 与 $"LDS"(sigma)$ 分别为其最长递增子序列与最长递减子序列的长度。对任意两个下标 $i < j$，$sigma(i)$ 与 $sigma(j)$ 的关系非增即减，把全部下标按这两种关系归类便得到 Erdős–Szekeres 对偶不等式
$ N <= "LIS"(sigma) "LDS"(sigma). $
若 $ell_N$ 表示均匀随机置换的 $"LIS"$ 的期望，则由此有 $sqrt(N) <= ell_N$；直接枚举可得 $ell_2 = 3/2$。

平面上点的递增链是上述置换情形的几何版本。

#definition[平面递增链与测度最长递增链][平面上的有限点集 $S$ 称为严格递增链，如果其中任意两个不同的点 $p != q$ 都满足 $p_1 < q_1 and p_2 < q_2$，或者反向的两个严格不等式同时成立；$S$ 中最长严格递增链的基数记为 $"LIS"_("pt")(S)$。对点配置 $X_1, dots, X_N$，当各点的横坐标与纵坐标两两不同时，把各点按横坐标排序、再取其纵坐标的秩，所得置换的 $"LIS"$ 恰为 $"LIS"_("pt")(X_1, dots, X_N)$。

为处理随机点过程，再把这一长度定义在测度上。设 $mu$ 为 $bb(R)^2$ 上的测度，$a < b$，$c < d$。把半开矩形 $[a, b) times [c, d)$ 等分为 $2^m times 2^m$ 个半开小格，某个小格上 $mu$ 的质量至少为 $1$ 时赋权 $1$，否则赋权 $0$；记 $"LIS"_m (mu)$ 为该权网格上最长严格递增链的权，并令
$ "LIS"("meas")(mu) = sup_(m >= 0) "LIS"_m (mu). $
这一构造关于 $mu$ 单调且可测；对有限个 Dirac 质量之和，它与点集意义下的 $"LIS"_("pt")$ 完全一致。]

#lemma[Efron–Stein 方差界][设网格上的权由相互独立的 Bernoulli 随机变量给出，$L$ 为其最长严格递增链的权，则
$ "Var"(L) <= bb(E)[L]. $
对有限强度矩形上的 Poisson 随机测度 $N$，同样有 $"Var"("LIS"("meas")(N)) <= bb(E)["LIS"("meas")(N)]$。]

#proof[逐个重采样各格点的变量并应用 Efron–Stein 不等式。把单个格点的权改变至多 $1$，最长链的权至多改变 $1$，故各坐标的影响被 $1$ 控制，求和即得结论；测度情形由二进网格的 $L^2$ 逼近与单调收敛得到。]

齐次情形常经由 Poisson 化来研究。设 $Phi(T)$ 为强度 $T^2$ 的齐次 Poisson 点过程在单位正方形上的 $"LIS"("meas")$ 的期望。Burke 平稳性给出上界 $Phi(T) <= 2T$，而超可加性 $Phi(s) + Phi(t) <= Phi(s + t)$（$s, t >= 0$）由 Fekete 引理给出极限斜率 $c in [0, 2]$；结合上面的方差界与变分下界，可把这个斜率确定为 $2$。

#theorem[齐次 Poisson 情形的渐近常数][对强度 $T^2$ 的齐次 Poisson 点过程，有
$ Phi(T) / T -> 2 quad (T -> infinity). $
更一般地，在任意非退化矩形上，当强度趋于无穷时，$"LIS"("meas")$ 依概率集中在其期望的渐近值附近。]

#proof[上界即 Burke 平稳性给出的 $Phi(T) <= 2T$；下界由单调盒分割的变分逼近给出，方差界则把期望的收敛提升为依概率收敛。]

非齐次情形由一个变分常数刻画。

#theorem[Deuschel–Zeitouni 定理][设 $rho$ 为 $[0, 1]^2$ 上 $C^1$ 且有正下界的概率密度，$X_1, X_2, dots$ 独立同分布、密度为 $rho$。则
$ N^(-1/2) "LIS"_("pt")(X_1, dots, X_N) -> K_rho quad (N -> infinity) $
依概率收敛，其中
$ K_rho = sup_(phi in cal(A)) 2 integral_0^1 sqrt(rho(phi(t)) phi_1'(t) phi_2'(t)) dif t, $
$cal(A)$ 为连接 $(0, 0)$ 与 $(1, 1)$ 的坐标单调不减的 $C^1$ 路径全体。]

#proof[把点过程 Poisson 化后，变分泛函分别给出上下界：下界来自单调盒分割的 Riemann 逼近，上界来自量子化的切片链模板；Poisson 侧的 Chernoff 尾界与 thinning 耦合再把结论转回独立同分布情形。]

变分常数满足 $K_rho >= 2 sqrt(c)$，其中 $c$ 是 $rho$ 在 $[0,1]^2$ 上的正下界，因而严格为正；特别地 $K_1 = 2$。上确界也可在 Lipschitz 的坐标单调路径上取。取 $rho equiv 1$ 并把点按横坐标排序，即得均匀置换的对应结论。

#theorem[Vershik–Kerov–Logan–Shepp 定理][设 $sigma_N$ 为 $N$ 元均匀随机置换，$ell_N$ 为 $"LIS"(sigma_N)$ 的期望，则
$ ell_N / sqrt(N) -> 2, quad (ell_N - 2 sqrt(N)) / sqrt(N) -> 0. $
]

#proof[由 Deuschel–Zeitouni 定理与 $K_1 = 2$ 得 $N^(-1/2) "LIS"(sigma_N) -> 2$ 依概率；再由 Poisson 化与方差界给出的 $L^2$ 控制得到期望的渐近。]

#example[奇异情形][若把均匀分布换成支撑在对角线上的奇异测度 $u |-> (u, u)$ 所诱导的测度，则独立同分布的 $N$ 个点几乎必然排成一条长度为 $N$ 的递增链，故 $N^(-1/2) "LIS"_("pt")$ 不依概率收敛到任何有限常数；相应地零密度给出 $K_0 = 0$。这说明变分常数严格为正依赖于密度的正下界。]
