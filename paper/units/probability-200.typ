== 泊松随机测度的子图耦合与时间重标度

设 $(X, cal(A))$ 为可测空间，$mu$ 为其上的测度，$m$ 为 $RR$ 上的勒贝格测度。对可测的广义非负函数 $g : X -> [0, infinity]$，定义

#definition[强度子图][
  $ S_g = lr(\{ (x, t) in X times RR | 0 < t and t <= g(x) \}) subset X times RR. $
]

给定 $X times RR$ 上的测度 $Xi$，把 $Xi$ 限制在 $S_g$ 上，再沿第一坐标投影推前，所得的 $X$ 上的测度称为 $g$ 关于 $Xi$ 的子图投影测度，记作 $Q_g(Xi)$。对可测的 $g_1, g_2$ 与可测集 $W subset X$，记 $D(g_1, g_2) = (S_(g_1) without S_(g_2)) union (S_(g_2) without S_(g_1))$，并记 $pi_1$ 为第一坐标投影。

#lemma[对称差的精确质量][
  $ (mu times m)(D(g_1, g_2) inter pi_1^(-1)(W)) = integral_W |g_1(x) - g_2(x)| dif mu(x), $
  右端按广义非负积分理解，允许取 $infinity$。把 $m$ 换成它在正半直线上的限制时，同一公式成立。
]

因此，若 $Xi$ 在 $D(g_1, g_2) inter pi_1^(-1)(W)$ 上的质量为零，则 $Q_(g_1)(Xi)$ 与 $Q_(g_2)(Xi)$ 在 $W$ 上的限制相等。

#theorem[Kurtz–Kingman 子图耦合][
  设 $Xi$ 是强度为 $mu times m$ 的泊松随机测度。则对每个可测的 $g$，映射 $omega |-> Q_g(Xi_omega)$ 是强度为 $g dif mu$ 的泊松随机测度。此外，对任意可测的 $g_1, g_2$ 与 $W$，
  $ "PP"( Q_(g_1)(Xi)|_W != Q_(g_2)(Xi)|_W ) <= 1 - e^(- integral_W |g_1 - g_2| dif mu) <= integral_W |g_1 - g_2| dif mu. $
  将强度换成 $mu$ 与正半直线上的勒贝格测度的乘积，结论同样成立。
]

#proof[泊松随机测度限制在可测集上仍是泊松随机测度，其强度为原强度在该集上的限制；对 $S_g$ 的竖直切片积分即得投影测度的强度。两个投影测度在 $W$ 上不同，蕴含对称差中至少有一个配置点，其概率由泊松无点公式给出；线性界来自 $1 - e^(-x) <= x$。]

重叠耦合给出不依赖拓扑结构的另一种比较方式。设 $Lambda_1, Lambda_2$ 为 $X$ 上的 $sigma$-有限测度，$Lambda_0$ 为二者的下确界测度。

#proposition[重叠耦合与全变差稳定性][
  取相互独立的泊松随机测度 $N_0, N_1, N_2$，强度依次为 $Lambda_0$、$Lambda_1 without Lambda_0$、$Lambda_2 without Lambda_0$。则 $N_0 + N_1$ 与 $N_0 + N_2$ 分别是强度为 $Lambda_1$ 与 $Lambda_2$ 的泊松随机测度，而事件 $lr(\{ N_1(W) > 0 "或" N_2(W) > 0 \})$ 的概率恰为
  $ 1 - e^(-((Lambda_1 without Lambda_0)(W) + (Lambda_2 without Lambda_0)(W))). $
  当 $Lambda_1(W)$ 与 $Lambda_2(W)$ 有限时，指数中的量等于二者限制在 $W$ 上的全变差距离。特别地，若 $cal(P)(Lambda)$ 表示强度为 $Lambda$ 的泊松随机测度的分布，则
  $ d_(upright("TV"))(cal(P)(Lambda_1), cal(P)(Lambda_2)) <= 2(1 - e^(- d_(upright("TV"))(Lambda_1, Lambda_2))). $
]

#proof[独立泊松测度按强度相加仍为泊松测度，残余分量在 $W$ 上无点的概率由泊松无点公式给出。重叠耦合把两个泊松律放在同一概率空间上，其不一致的概率不超过残余活动概率，全变差界即由此得到。]

若 $Lambda_i = f_i dif mu$ 且 $f_1 - f_2$ 可积，则即便单个强度的总质量无限，也有 $d_(upright("TV"))(cal(P)(f_1 dif mu), cal(P)(f_2 dif mu)) <= 2 integral |f_1 - f_2| dif mu$；该界是精确的，取 $Lambda_1$ 为 $m$ 在 $[0, 1]$ 上的限制、$Lambda_2 = 0$ 时等号成立，所得值为 $2(1 - e^(-1))$。在有限维实赋范空间上，若 $mu$ 为加法 Haar 测度，则强度为 $c mu$ 的泊松随机测度沿可逆仿射变换 $x |-> L x + b$ 推前后强度变为 $(c / abs(op("det") L)) mu$，特别地平移保持强度不变。

现在转向时间重标度。设 $M$ 为 $RR$ 上的计数测度，$tau_k$ 为其第 $k$ 个跳跃时刻，$lambda$ 为给定的强度轨道。累积强度重标度间隔为 $E_0 = integral_0^(tau_0) lambda(u) dif u$ 与 $E_k = integral_(tau_(k-1))^(tau_k) lambda(u) dif u$（$k >= 1$），若某个跳跃时刻为无穷则相应间隔记为零。反向构造则从一列正数 $e = (e_k)$ 出发：对依赖时间与历史的强度函数 $Lambda$，递归取最小的 $t_k$ 使 $integral_(t_(k-1))^(t_k) Lambda(u, (t_0, dots, t_(k-1))) dif u >= e_k$，并记 $M_e^Lambda$ 为以 $(t_k)$ 为跳跃时刻的计数测度。

#theorem[逆重标度过程的随机强度][
  在独立同分布的单位指数序列 $e$ 的乘积测度下，$M_e^Lambda$ 几乎必然不爆破，并以 $Lambda$ 为随机强度。
]

#proof[由定义直接得到每个 $t_k$ 有限且严格递增。跳跃时刻满足指数型 Chernoff 尾界，在线性增长条件下还有平方倒数型尾界，级数收敛即给出不爆破；逐级的累积强度方程表明补偿过程是鞅，故 $Lambda$ 为随机强度。]

#theorem[时间重标度定理][
  设 $M$ 为有序计数过程，其随机强度由历史决定且至多线性增长。则重标度间隔序列 $(E_k)_(k in NN)$ 独立同分布，每个 $E_k$ 服从参数为 $1$ 的指数分布；由该序列构造的更新到达测度是 $[0, infinity)$ 上强度为勒贝格测度的泊松随机测度。
]

#proof[在由独立指数间隔生成的概率空间上，逆构造给出以 $Lambda$ 为随机强度的计数过程；对这样的过程作重标度即恢复原间隔，因此重标度间隔与 $e$ 同分布。]

#example[尖锐性][
  对任意常数速率 $r > 0$，齐次泊松过程满足时间重标度定理。反之，取 $lambda(t) = 1_(t >= 0) e^(-t)$，则总强度有限，“几乎必然不爆破”的结论失效，其概率为 $"PP"(N_infinity = 0) = e^(-1)$，且重标度后的到达不构成泊松过程。
]
