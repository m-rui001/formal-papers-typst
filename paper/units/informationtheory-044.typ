== f-散度与种子随机性提取器

设 $f : (0, infinity) -> bb(R)$ 在 $(0, infinity)$ 上凸且 $f(1) = 0$，取 $f$ 在 $1$ 处的次梯度 $a$。平移后的函数 $g_a(t) = f(t) - a (t - 1)$ 在 $(0, infinity)$ 上非负，在 $[0, 1]$ 上单调递减；它在 $t = 0$ 处补充 $(0, 1)$ 内的上确界后，在 $[0, infinity)$ 上仍是凸的、下半连续的且 Borel 可测，并可写成正有理数处一族非负截断线性函数的上确界。因此 $g_a$ 的积分与次梯度 $a$ 的选取无关，而 $f$ 在 $0$ 处的右极限严格大于 $-infinity$。

#definition[Csiszár–Ali–Silvey 散度][
设 $mu, nu$ 为同一可测空间上的概率测度。若 $mu$ 关于 $nu$ 绝对连续，则
$ D_f(mu parallel nu) = integral g_a lr(( upright("d") mu )/( upright("d") nu )) dif nu ; $
否则令 $D_f(mu parallel nu) = infinity$。对一般的有限测度，改以 $mu + nu$ 为支配测度，对一次齐次的透视函数
$ (u, v) mapsto cases(v g_a(u / v) & "若" v > 0, u c_infinity & "若" v = 0) $
积分，即得无需绝对连续性的 $f$-散度，其中 $c_infinity = lim_(t -> infinity) f(t)/t$。
]

#theorem[数据处理不等式][
设 $f$ 在 $(0, infinity)$ 上凸且 $f(1) = 0$，$kappa$ 为马尔可夫核，$cal(F)$ 为子 $sigma$-代数。则
$ D_f(kappa compose mu parallel kappa compose nu) <= D_f(mu parallel nu) , $
对可测映射的推前以及对 $cal(F)$ 的限制同样成立。沿递增滤子作限制时，散度随滤子单调不减；把 $mu, nu$ 与同一个马尔可夫核作乘积扩张时散度不变。若两个马尔可夫核把 $(mu, nu)$ 变为 $(mu', nu')$ 并能反向还原，则 $D_f(mu' parallel nu') = D_f(mu parallel nu)$。
]

#proof[
关键是 $g_a$ 的逐点凸性。子 $sigma$-代数情形归结为条件期望的收缩性，可测映射与马尔可夫核情形由简单函数逼近得到，滤子单调性则是同一估计的逐层应用；乘积扩张的不变性来自似然比在纤维上的不变性。
]

#theorem[联合凸性与零点刻画][
对 $lambda in [0, 1]$ 有
$ D_f(lambda mu_1 + (1 - lambda) mu_2 parallel lambda nu_1 + (1 - lambda) nu_2) <= lambda D_f(mu_1 parallel nu_1) + (1 - lambda) D_f(mu_2 parallel nu_2) . $
若存在 $c$ 使 $c (t - 1) < f(t)$ 对一切 $t > 0$、$t != 1$ 成立，则 $D_f(mu parallel nu) = 0$ 当且仅当 $mu = nu$；严格凸的生成元都满足这一条件。
]

#theorem[变分对偶][
设 $P$ 关于 $Q$ 绝对连续，$f$ 在 $[0, infinity)$ 上凸，并记半直线共轭 $f_+^*(u) = sup_(t >= 0) (t u - f(t))$。则
$ D_f(P parallel Q) = sup_(g in cal(G)) lr(( integral g dif P - integral f_+^*(g) dif Q )) , $
其中 $cal(G)$ 为使两个积分都有意义的可测函数类，上确界在 $g = f^prime (upright("d") P / upright("d") Q)$ 处达到。
]

取 $f(t) = t log t$ 得 Kullback–Leibler 散度，$f(t) = abs(t - 1)/2$ 得全变差的一半，$f(t) = (sqrt(t) - 1)^2$ 得平方 Hellinger 距离，$f(t) = (t - 1)^2$ 得 Pearson $chi^2$ 散度；借助透视表示，这些等式在放弃绝对连续性后仍然成立。生成元 $t mapsto (t - 1)^2/(2 (t + 1))$ 给出对称的碰撞散度，它等于 $mu$ 到中点 $(mu + nu)/2$ 的 $chi^2$ 散度，对概率测度不超过 $1$；Vincze–Le Cam 三角判别则是 $(1 - t)^2/(2 (1 + t))$ 的透视散度。

在有限字母上，散度化为有限和 $sum_x q(x) g_a(p(x)/q(x))$，它关于 $p$ 在 $q$ 的支撑面上连续，下水平集紧。若生成元在 $1$ 处有严格支撑直线，则该和为零当且仅当 $p = q$。在二点空间上，记参数为 $p, q$ 的两点分布为 $mu_p, mu_q$，则 $p mapsto D_f(mu_p parallel mu_q)$ 在 $[q, 1]$ 上单调且下半连续，下水平集是闭区间，因此由散度上界可反推参数范围；取 $f(t) = t log t$ 时有偏差界 $abs(p - q) <= sqrt(B/2)$，其中 $B$ 为散度上界。

给定乘积空间 $alpha times beta$ 上的联合分布 $rho$ 及其边缘 $rho_1, rho_2$，称 $D_f(rho parallel rho_1 times.o rho_2)$ 为 $f$-互信息。它关于两个坐标对称，并满足两侧的数据处理不等式；在可数空间上，它不超过对角分布的 $f$-互信息。特别地，在 $M$ 元字母上 $chi^2$-互信息不超过 $M - 1$，互信息不超过 $log M$，而边缘全支撑时对角耦合恰好取到 $M - 1$。

最后转向随机性提取。概率质量函数 $p$ 称为 $k$-源，若每点质量不超过 $2^(-k)$；称为平坦 $K$-源，若它在某个 $K$ 元子集上均匀。每个满足 $p(x) <= 1/K$ 的分布都是有限多个平坦 $K$-源的凸组合，故只需对平坦源验证提取器。给定 $"Ext" : alpha times beta -> gamma$，若对每个 $k$-源 $p$，独立均匀种子 $Y$ 与 $"Ext"(X, Y)$ 的联合分布同 $Y$ 乘均匀分布的统计距离不超过 $epsilon$，则称 $"Ext"$ 为平均情形强提取器；要求坏种子的质量不超过 $epsilon$ 即得逐种子强提取器。

#theorem[提取器的概率存在性][
设 $alpha, beta, gamma$ 有限，$1 <= K$ 且 $log_2 K <= k$。若
$ 2 binom(abs(alpha), K) 2^(abs(beta) abs(gamma)) "exp"(- 2 K abs(beta) epsilon^2) < 1 , $
则存在 $(k, epsilon)$-平均情形强提取器；把 $epsilon^2$ 换成 $epsilon^4$，则存在逐种子强提取器。在比特串情形，若 $m + 2 log_2 (1/epsilon) + 1 <= k$，则存在种子长度不超过 $log_2 (n - k + 1) + 2 log_2 (1/epsilon) + 3$ 的平均情形强提取器。反之，若输出字母至少有两个元素且 $k <= log_2 abs(gamma)$，则不存在零熵损的平均情形强提取器；种子只有一个点时，任何确定性映射都不可能是弱提取器。
]

#proof[
在函数空间 $alpha times beta -> gamma$ 上取均匀随机函数，用 Hoeffding 不等式估计它对单个平坦源的最大偏差的尾部概率，并对全部 $K$ 元子集作联合界；所给条件保证存在一个函数同时满足所有约束。逐种子情形再对坏种子的比例使用 Markov 不等式。
]
