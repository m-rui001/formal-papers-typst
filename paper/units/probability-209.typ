== 路径二次变差、Stieltjes 积分与时间加权 Wiener 增量

设 $a <= b$，$X$ 与 $V$ 是 $[a, b]$ 上的连续函数，$(tau_k)$ 是 $[a, b]$ 的一族单调分割，其网格随 $k$ 趋于零。记左端点二次和为 $sum_i (X_(tau_(k, i+1)) - X_(tau_(k, i)))^2$。若这些和以及对连续测试函数加权后的版本都收敛，则称 $V$ 为 $X$ 沿 $(tau_k)$ 的路径二次变差。

#theorem[Föllmer 前缀和刻画][
在上述连续性假设下，若对每个 $t in [a, b]$，阈值二次和
$ sum_(tau_(k, i) <= t) (X_(tau_(k, i+1)) - X_(tau_(k, i)))^2 $
收敛到 $V$ 在 $[a, t]$ 上的相应增量，则把 $tau_(k, i)$ 换成 $tau_(k, i+1)$ 所得的右端点阈值和同样收敛，反之亦然；该条件又与对连续测试函数的加权二次和的收敛等价。
]

#proof[右端点与左端点阈值和只相差至多两个小区间上的项，由 $X$ 的一致连续性知其贡献随网格趋于零；测试函数形式与前缀和形式的相互推出则由连续函数的一致逼近与 $V$ 的连续性得到。]

于是 $X$ 对自身的左端点 Itô 和收敛到 $(X_b^2 - X_a^2 - (V_b - V_a)) / 2$。若 $A$ 在 $[a, b]$ 上连续且有界变差，则它沿任何网格趋于零的单调分割族的路径二次变差为零，由此得到沿分割的确定性分部积分公式。光滑轨道 $t^2$ 沿均匀分割的路径二次变差为零，而存在连续轨道其路径二次变差为恒等函数却不具有界变差，说明二次变差与全变差互不控制。

逐轨道地，对随机过程 $Y$ 与 $A$ 定义有限变差 Stieltjes 过程积分：当 $r arrow.r.bar A_r (omega)$ 在 $[0, t]$ 上有界变差时取它在 $(0, t]$ 上的 Riemann–Stieltjes 积分，否则定义为 $0$。若两条轨道连续，则带标签的 Riemann–Stieltjes 和与左端点 Itô 和都收敛到该积分；它对被积函数左可加，对积分器右线性，常数被积函数给出 $c (A_t - A_0)$，且关于时间连续。若 $A$ 由局部可积密度给出，即 $A_u = integral_0^u b_s dif s$，则该积分就是 $integral_0^t Y_s b_s dif s$。当 $Y$ 与 $A$ 连续且适应时，所得过程仍适应；若 $A$ 的轨道局部有界变差，则它还是可预测的。

#theorem[有限变差 Stieltjes 分部积分][
设 $A (omega)$ 与 $B (omega)$ 在 $[0, t]$ 上连续且有界变差，则
$ integral_0^t A_s dif B_s + integral_0^t B_s dif A_s = A_t B_t - A_0 B_0 $
特别地，
$ integral_0^t A_s dif A_s = (A_t^2 - A_0^2) / 2 $
]

#proof[在每个分割上对乘积 $A B$ 作 Abel 分部求和，再令网格趋于零；连续性保证端点项与余项收敛。]

#definition[时间加权 Wiener 增量][
设 $W$ 是取值于实向量空间的随机过程，$s <= t$。其时间加权增量定义为
$ Delta_(s, t) (omega) = (t - s) W_t (omega) - integral_s^t W_r (omega) dif r $
其 $m$ 点等距左矩形近似为
$ Delta_(s, t)^(m) (omega) = (t - s) W_t (omega) - (t - s) / m sum_(ell = 0)^(m - 1) W_(s + ell (t - s) / m) (omega) $
]

当轨道在 $[s, t]$ 上连续时，这些近似逐点收敛到 $Delta_(s, t)$。对有限维柱状布朗运动 $W_t = sum_j beta_j (t) e_j$，其中 $e_j$ 为正交归一系，各项矩公式是标量情形的逐坐标叠加。

#theorem[加权增量的分布、矩与求积误差][
设 $B$ 为标准布朗运动，$s <= t$。则 $Delta_(s, t)$ 服从中心高斯分布 $cal(N)(0, (t - s)^3 / 3)$，二阶矩为 $(t - s)^3 / 3$，一般地
$ bb(E)[abs(Delta_(s, t))^(2 q)] = (2 q - 1)!! ((t - s)^3 / 3)^q $
且 $bb(E)[(B_t - B_s) Delta_(s, t)] = (t - s)^2 / 2$。近似 $Delta_(s, t)^(m)$ 仍为中心高斯变量，其二阶矩为 $(t - s)^3 (m + 1)(2 m + 1) / (6 m^2)$，并且
$ bb(E)[(Delta_(s, t) - Delta_(s, t)^(m))^2] = (t - s)^3 / (3 m^2) <= (t - s)^3 / (3 m) $
右端在 $m = 1$ 时取到。若 $e_1, dots, e_M$ 正交归一，则相应地 $bb(E)[norm(W_t - W_s)^2] = M (t - s)$，$bb(E)[norm(Delta_(s, t))^2] = (M / 3) (t - s)^3$，而求积误差的平方为 $M (t - s)^3 / (3 m^2)$；特别地当 $m (t - s) >= 1$ 时它不超过 $(M / 3) (t - s)^5$，并在 $m (t - s) = 1$ 时取到。
]

#proof[由 Paley–Wiener–Zygmund 分部积分，$Delta_(s, t)$ 几乎必然等于随机积分 $integral_s^t (r - s) dif B_r$，故为中心高斯变量，矩公式由 Itô 等距与高斯矩的递推给出；求积误差由精确二阶矩相减得到。]

此外，区间 $[s, t]$ 上全体增量所生成的 $sigma$-代数与 $cal(F)_s$ 独立，因而 $Delta_(s, t)$ 及其近似也与 $cal(F)_s$ 独立，并与任意 $cal(F)_s$-可测的平方可积变量正交；相应的乘积期望分解成立。

对布朗 Itô 积分，定义累积二次协变差 $chevron.l H, K chevron.r_t = integral_0^t H_s K_s dif s$。若 $A$ 适应、连续、递增、初值为零且每时刻可积，并使 $M^2 - A$ 成为鞅，则称 $A$ 为 $M$ 的可预测二次变差。

#theorem[Kunita–Watanabe 不等式][
对局部平方可积的 $H, K$，有
$ abs(integral_0^t H_s K_s dif s) <= sqrt(integral_0^t H_s^2 dif s) sqrt(integral_0^t K_s^2 dif s) $
更强地，$chevron.l H, K chevron.r_t$ 在 $[s, t]$ 上的全变差等于 $integral_s^t abs(H_u K_u) dif u$；$chevron.l H, K chevron.r_t$ 可由 $chevron.l H + K chevron.r$ 与 $chevron.l H - K chevron.r$ 经极化恒等式表示。
]

#proof[在每个分割上对离散二次协变差应用 Cauchy–Schwarz 不等式，取极限得积分形式；再对分割取上确界，并用单调逼近得到全变差形式。]

作为其后果，平方 Itô 积分减去其括号后是鞅，两个 Itô 积分之积减去相应协变差后也是鞅，而 $chevron.l H chevron.r$ 正是 Itô 积分 $integral H dif B$ 的可预测二次变差。

#corollary[分解与可预测二次变差的唯一性][
在有限测度空间上，若连续局部鞅 $M$ 满足 $M_0 = 0$ 且其轨道局部有界变差，则 $M$ 几乎必然恒为零。因此，若 $M + A$ 与 $N + B$ 是同一连续半鞅的两个分解，其中 $M, N$ 为连续局部鞅，$A, B$ 为初值为零的连续局部有界变差过程，则 $M = N$ 且 $A = B$ 几乎必然成立；可预测二次变差在不可区分的意义下唯一。
]

#proof[两个分解相减后，$M - N = B - A$ 是连续局部鞅且轨道局部有界变差，由有界变差局部鞅消失定理为零。]

在 Wiener 空间上存在非平凡概率空间、滤子以及非常值鞅及其可预测二次变差，说明上述概念并非空泛；反例则表明零过程未必是给定非平凡连续鞅的可预测二次变差。
