== 多元 copula：Fréchet–Hoeffding 界、Sklar 定理与生存结构

设 $d$ 为正整数，记 $I = [0, 1]$。对 $a <= b$ 属于 $I^d$ 与 $S subset.eq \{1, dots, d\}$，令 $v_S^(a, b)$ 为超矩形 $[a, b]$ 的顶点：第 $i$ 个坐标在 $i in S$ 时取 $a_i$，否则取 $b_i$。

#definition[超矩形体积与 $d$ 维 copula][
对函数 $C : I^d -> bb(R)$，定义
$ V_C([a, b]) = sum_(S subset.eq \{1, dots, d\}) (-1)^(|S|) C(v_S^(a, b)) $。
称 $C$ 为 $d$ 维 copula，如果：某个坐标为 $0$ 时 $C(u) = 0$；把一个坐标换成 $t$、其余坐标保持为 $1$ 时，$C$ 的值为 $t$；并且对一切 $a <= b$ 有 $V_C([a, b]) >= 0$。
]

若 $C$ 是随机向量 $Y$ 的联合分布函数，则 $V_C([a, b])$ 等于矩形事件 $lr(\{ omega : a_i < Y_i(omega) <= b_i, i in \{1, dots, d\} \})$ 的概率。$d$ 维 copula 按逐点比较构成偏序集，两个 copula 的凸组合仍是 copula。

#proposition[基本性质][
每个 $d$ 维 copula 取值于 $[0, 1]$，对每个坐标单调不减，并且
$ abs(C(v) - C(u)) <= sum_(i=1)^d abs(v_i - u_i) $，
因而在 $I^d$ 上连续。把若干坐标固定为 $1$ 得到低维边缘，它仍是 copula；坐标置换给出该偏序集上的序自同构；$d = 2$ 时这一概念与二元 copula 完全一致。
]
#proof[固定其余坐标时，体积的非负性给出单坐标单调性，体积公式给出单坐标增量不超过该坐标的增量；沿各坐标依次移动并累加即得所述的界。]

两个典型 copula 是独立 copula $Pi_d(u) = product_(i=1)^d u_i$ 与同单调 copula $M_d(u) = op("min")_i u_i$。

#theorem[Fréchet–Hoeffding 界及其尖锐性][
设 $d >= 1$。对任意 $d$ 维 copula $C$ 与 $u in I^d$，
$ W_d(u) <= C(u) <= M_d(u), quad W_d(u) = op("max")(sum_(i=1)^d u_i - (d - 1), 0) $。
$M_d$ 是 copula，且是该偏序集中的最大元；$W_d$ 是 copula 当且仅当 $d <= 2$。对每个点 $u^*$，存在 copula $C$ 使 $C(u^*) = W_d(u^*)$，所以 $W_d$ 是逐点下包络；但当 $d >= 3$ 时不存在按逐点序最小的 copula。
]
#proof[上界由单调性与均匀边缘直接得到，下界由接地性与边缘条件经容斥得到。$W_d$ 在 $[1/2, 1]^d$ 上的体积等于 $1 - d/2$，在 $d >= 3$ 时为负，故此时它不是 copula。逐点达到下界由锚定在 $u^*$ 的循环移位 copula 实现。]

每个 copula 唯一决定 $I^d$ 上的一个 Borel 概率测度 $mu_C$，它满足 $mu_C(lr(\{ x : x_i <= u_i, i in \{1, dots, d\} \})) = C(u)$，各一维边缘都是均匀测度且无原子，每个坐标超平面都是零测集。反之，$bb(R)^d$ 上的概率测度由它对下正象限的概率唯一确定。

#theorem[多元 Sklar 定理][
设 $pi$ 是 $bb(R)^d$ 上的 Borel 概率测度，$F_pi(x) = pi(lr(\{ z : z_i <= x_i, i in \{1, dots, d\} \}))$ 为其联合分布函数，$F_i$ 为第 $i$ 个坐标的边缘分布函数。则存在 $d$ 维 copula $C$ 使得
$ F_pi(x) = C(F_1(x_1), dots, F_d(x_d)) $。
若各边缘无原子，则这样的 $C$ 唯一。
]
#proof[无原子时，下正象限构成生成乘积 $sigma$-代数的 $pi$-系，表示式中的 copula 由这些概率唯一确定。一般情形借助 Rüschendorf 的随机化概率积分变换，把任意边缘分布拉成均匀分布后再取联合律的 copula。]

若边缘有原子，唯一性可能失效：对点质量测度，每个 copula 都满足 Sklar 等式。另一方面，独立 copula 对应的测度是乘积测度，$M_d$ 对应的测度是对角线上的推前测度；沿各坐标作严格单调变换不改变 Sklar copula。

生存对偶 $hat(C)(u) = V_C([1 - u, 1])$ 仍是 $d$ 维 copula，并满足 $V_(hat(C))([a, b]) = V_C([1 - b, 1 - a])$；它是对合，且与凸组合、边缘和坐标置换相容。$Pi_d$ 与 $M_d$ 在对合下不变。

#example[Farlie–Gumbel–Morgenstern 族][
当 $d >= 2$ 且 $theta in [-1, 1]$ 时，
$ C_theta^"FGM"(u) = (product_(i=1)^d u_i) (1 + theta product_(i=1)^d (1 - u_i)) $
是 $d$ 维 copula。$theta = 0$ 时它是独立 copula；它的每个真子集边缘以及每个低维边缘都退化为独立 copula；其生存 copula 是参数为 $(-1)^d theta$ 的同一族成员。$d = 1$、$theta = 1$ 时该表达式不满足均匀边缘，因而不是 copula。
]

#theorem[分位数推前联合律与次序统计量][
设 $C$ 为 $d$ 维 copula，$mu_1, dots, mu_d$ 为 $bb(R)$ 上任意概率测度，允许有原子。把 $mu_C$ 沿 $u mapsto (F_(mu_1)^(-1)(u_1), dots, F_(mu_d)^(-1)(u_d))$ 推前，得到 $bb(R)^d$ 上的概率测度，其第 $i$ 个边缘恰为 $mu_i$，联合分布函数为 $C(F_(mu_1)(x_1), dots, F_(mu_d)(x_d))$；对任意坐标子集也有相应的边缘公式。把 $C$ 换成生存 copula 并把自变量换成 $1 - u_i$，得到生存联合律，它与生存分位数耦合一致，且各边缘仍为 $mu_i$；若每个 $mu_i$ 在 $(-infinity, 0]$ 上无质量，则该测度几乎必然支撑在正象限内。
此外，记 $N(omega) = abs(lr(\{ i in \{1, dots, d\} : omega in B_i \}))$ 为事件 $B_1, dots, B_d$ 中含有 $omega$ 的个数。对 $1 <= m <= d$，
$ P(m <= N(omega)) = sum_(J subset.eq \{1, dots, d\}, abs(J) >= m) (-1)^(abs(J) - m) binom(abs(J) - 1, m - 1) P(inter.big_(i in J) B_i) $。
代入 $B_i = \{ Y_i <= x \}$ 得到联合律下第 $m$ 小次序统计量的分布函数；特别地，最大值的分布函数为 $C(F_(mu_1)(x), dots, F_(mu_d)(x))$，最小值的生存函数由生存 copula 给出。
]
#proof[边缘与联合分布函数的结论由分位数变换和 $mu_C$ 的下正象限公式直接算出；次序统计量的公式是 Jordan 的容斥恒等式在相应事件上的应用。]
