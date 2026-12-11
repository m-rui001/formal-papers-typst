== 随机交图、随机置换与随机超图

设 $V$ 与 $W$ 为集合，$omega : V times W -> {0, 1}$ 为二值数组。对 $v in V$，称
$ W_v (omega) = lr(\{ w in W | omega(v, w) = 1 \}) $
为 $v$ 的特征集；$omega$ 同时给出顶点集为 $V union.sq W$ 的二部图，其中 $v$ 与 $w$ 相连当且仅当 $omega(v, w) = 1$。

#definition[交图与随机交图][
给定特征集族 $S : V -> cal(P)(W)$，其交图是 $V$ 上的简单图：相异的 $u, v$ 相邻当且仅当 $S(u) inter S(v) != emptyset$。由特征数组 $omega$ 的特征集族诱导的交图称为随机交图，记作 $G(V, W, omega)$。
]

当 $W$ 有限而各坐标 $omega(v, w)$ 独立地以概率 $p$ 取 $1$ 时，得到 $G(V, W, p)$ 的分布；此时每个特征集的大小服从参数为 $(|W|, p)$ 的二项分布。

#theorem[边概率的容斥公式][
设 $W$ 有限且 $u != v$。在 $G(V, W, p)$ 中，
$ P(u "与" v "相邻") = 1 - (1 - p^2)^(|W|) . $
]

#proof[
两点不相邻当且仅当对每个特征 $w$，$omega(u, w)$ 与 $omega(v, w)$ 不同时为 $1$；各坐标相互独立，故不相邻的概率为 $(1 - p^2)^(|W|)$。容斥函数 $x |-> 1 - (1 - x)^m$ 的二阶余项可写成 $m x - m (m - 1) / 2 (1 - c)^(m - 2) x^2$（$0 < c < x$），因而当 $m x -> 0$ 时它与 $m x$ 渐近等价。
]

#definition[均匀随机置换的循环数据][
设 $alpha$ 为有限集，$sigma$ 为 $alpha$ 上的置换。$x$ 的循环长度 $l(sigma, x)$ 是使 $sigma^k (x) = x$ 的最小正整数 $k$；其循环轨道是 $lr(\{ y in alpha | sigma^m (x) = y "对某个" m in bb(Z) \})$，基数为 $l(sigma, x)$。记 $c_j (sigma)$ 为长度恰为 $j$ 的循环个数，$C(sigma) = sum_(j >= 1) c_j (sigma)$ 为循环总数。$alpha$ 上的均匀随机置换指全体置换上的均匀概率测度。
]

循环长度在取逆、共轭与重标号下不变，同一循环上的点循环长度相同，并且恒有柯西恒等式
$ sum_(x in alpha) l(sigma, x)^(-1) = C(sigma) . $
对均匀随机置换作积分即为对全体置换取平均。

#theorem[边际分布与循环长度的均匀性][
设 $sigma$ 在 $n = |alpha|$ 元集合上均匀分布。则对任意 $x, y in alpha$，
$ P(sigma(x) = y) = 1 / n , $
而对相异的 $x_1, x_2$ 与相异的 $y_1, y_2$，
$ P(sigma(x_1) = y_1 and sigma(x_2) = y_2) = 1 / (n (n - 1)) . $
又对 $1 <= k <= n$ 与 $x in alpha$，
$ P(l(sigma, x) = k) = 1 / n , $
从而 $E[l(sigma, x)] = (n + 1) / 2$，$E[l(sigma, x)^(-1)] = H_n / n$，其中 $H_n$ 为调和数。
]

#proof[
所述概率均由计数得到：恰有 $(n - 1)!$ 个置换使 $l(sigma, x) = k$，而在有限个点上指定单射取值后恰余 $(n - |s|)!$ 个置换。由此作循环收缩可得各阶矩。
]

不动点个数 $c_1(sigma)$ 满足 $P(c_1(sigma) = k) = 1 / k! sum_(j = 0)^(n - k) (-1)^j / j!$（$k <= n$），故 $E[c_1] = 1$，且当 $n >= 2$ 时 $E[c_1^2] = 2$；错排概率为 $sum_(j = 0)^n (-1)^j / j!$。循环总数的期望恰为 $H_n$，并夹在 $log(n + 1)$ 与 $1 + log n$ 之间。

#theorem[换位 Lipschitz 观测量上的集中][
设 $f$ 为置换群上的实值函数。若对任意换位 $tau$ 与任意 $sigma$ 都有 $abs(f(sigma tau) - f(sigma)) <= c$，则称 $f$ 为 $c$-换位 Lipschitz 的，用左乘换位刻画是等价的。则对均匀随机置换成立单侧 McDiarmid–Maurey 型指数集中不等式；特别地，对任意 $C >= 0$ 与 $epsilon > 0$，存在只依赖于 $C$ 与 $epsilon$ 的阈值，使任何有限集上的 $C$-换位 Lipschitz 观测量超出该阈值的概率不超过 $epsilon$。
]

#proof[
对中心化矩母函数作换位分解并逐次换位比较，再用 Markov 不等式；常数与底集大小无关。
]

这类性质对取负、数乘与相加封闭。不动点个数是 $2$-换位 Lipschitz 的，且常数 $2$ 不能换成 $1$。

#theorem[短循环规避与 Poisson 逼近][
记 $a_k (n) = P(c_1 (sigma) = dots.c = c_k (sigma) = 0)$，其中 $sigma$ 为 $n$ 元集合上的均匀随机置换。则当 $n > k$ 时
$ n a_k (n) = sum_(j = 0)^(n - k - 1) a_k (j) , $
当 $k < n <= 2 k + 1$ 时 $a_k (n) = 1 / n$，并且
$ abs(e^(H_k) a_k (n) - 1) <= 6 / floor((n - 1) / k)! , $
从而固定 $k$ 时 $a_k (n) -> e^(-H_k)$。更一般地，向量 $(c_1, ..., c_k)$ 的分布被独立 Poisson 乘积控制：其点质量不超过 $e^(H_k)$ 乘以参数为 $1/j$ 的独立 Poisson 乘积测度的点质量，两者的全变差距离则被一个显式的非增包络函数控制。
]

#proof[
精确的点质量来自循环收缩与 $(n - r)! / n!$ 型乘积公式，并由此得到二项矩恒等式
$ E product_(j = 1)^k binom(c_j (sigma), a_j) = product_(j = 1)^k 1 / (j^(a_j) a_j!) $
（要求 $sum_j j a_j <= n$）。再结合 Stein–Chen 型尾部估计与加权循环和的 Chernoff 界 $P(sum_j j C_j >= t b) <= e^(-1) (e / t)^t$，即得 Poisson 控制；全变差包络的对数渐近为 $log F(x) ~ - x log x$。
]

在 Poisson 一侧相应的 Buchstab 型估计为：若 $u = s / b > 1$，则 $abs(e^(H_b) a_b (s) - 1) <= 7 / 4 (e / u)^u / u$。

#proposition[无放回样本均值][
设 $E$ 为实内积空间，$X_1, dots, X_n in E$，$sigma$ 为 $n$ 个下标上的均匀随机置换。记
$ bar(X)_k (sigma) = 1 / k sum_(j < k) X_(sigma(j)) , quad bar(x) = 1 / n sum_(i < n) X_i . $
则对 $1 <= k <= n$ 有 $E[bar(X)_k] = bar(x)$，且
$ E norm(bar(X)_k - bar(x))^2 = (n - k) / (k (n - 1)) * 1 / n sum_(i < n) norm(X_i - bar(x))^2 . $
]

#proof[
将偏差按 $sigma(j) -$ 均值展开，交叉项由边际公式 $P(sigma(x) = y) = 1 / n$ 与两点边际公式求出。
]

把各前缀的方差相加，可得与经验方差成正比的精确恒等式：未归一化前缀和的方差之和为 $n (n + 1) / 6$ 倍经验方差，前缀均值的加权方差之和为 $(n + 1) / (6 n)$ 倍经验方差。独立均匀随机向量的乘积测度可沿任一坐标分裂为该坐标与其余坐标的乘积。

#definition[二项随机一致超图][
设 $V$ 有限，$k >= 1$。$k$-一致超图是 $V$ 的 $k$ 元子集组成的一个集合族，其全体共有 $2^(binom(|V|, k))$ 个。二项随机 $k$-一致超图是全体 $k$-一致超图上的概率测度，其中每个 $k$ 元集独立地以概率 $p$ 成为超边；当 $p = 1 / 2$ 时它就是均匀计数测度。
]

#theorem[图的情形与余度分布][
当 $k = 2$ 时，$V$ 上的简单图与 $2$-一致超图之间有保持相邻关系的自然双射，二项随机图沿此双射的推前正是二项随机 $2$-一致超图。设 $k >= 2$ 且 $x != y$，则点对 $lr(\{x, y\})$ 的余度，即同时含 $x$ 与 $y$ 的超边个数，服从二项分布
$ "Bin"(binom(|V| - 2, k - 2), p) , $
其期望为 $p binom(|V| - 2, k - 2)$。
]

#theorem[余度的一致集中][
设 $k >= 3$ 固定，$p in (0, 1]$，$delta > 0$。在 $n$ 个顶点上的二项随机 $k$-一致超图中，当 $n -> infinity$ 时，以趋于 $1$ 的概率，所有相异点对的余度同时与其期望的相对偏差不超过 $delta$。
]

#proof[
对单个点对应用两侧乘性 Chernoff 界
$ P(abs(X - p M) >= epsilon p M) <= 2 e^(- epsilon^2 p M / 3) $
（$epsilon in (0, 1]$，此限制是尖锐的），再对全部点对取并界。又
$ binom(n - 2, k - 2) = n^(k - 2) / (k - 2)! product_(r = 2)^(k - 1) (1 - r / n) , $
故该二项参数与 $n^(k - 2) / (k - 2)!$ 之比以 $O(1 / n)$ 的速度趋于 $1$，并界随 $n$ 增大而消失。
]
