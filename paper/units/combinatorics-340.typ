== 拓扑指数：度数函数、Szeged 指数与极值树

设 $G$ 为有限简单图，顶点集为 $V$，边集为 $E(G)$，$d_v$ 为顶点 $v$ 的度，$Delta(G)$ 与 $delta(G)$ 分别为最大度与最小度。记 $M_1(G) = sum_(v in V) d_v^2$、$M_2(G) = sum_("uv" in E(G)) d_u d_v$、$F(G) = sum_(v in V) d_v^3$。度为 $r$ 的顶点个数 $n_r(G)$ 给出顶点集按度的分拆，并给出按度分组的握手引理 $sum_r r n_r(G) = 2 abs(E(G))$；当 $G$ 连通且至少有两个顶点时，求和可限制在 $1 <= r <= Delta(G)$ 上。

#definition[度数函数指数][
对函数 $f : bb(N) -> bb(R)$，定义顶点度数函数指数 $H_f(G) = sum_(v in V) f(d_v)$，边和指数 $"TI"_f(G) = sum_(lr(\{u, v\}) in E(G)) (f(d_u) + f(d_v))$，以及在余图 $G^c$ 上求和的余指数 $overline("TI")_f(G)$。
]

每个顶点在 $d_v$ 条边中出现，故 $"TI"_f(G) = sum_(v in V) d_v f(d_v)$，而 $overline("TI")_f(G) = sum_(v in V) (abs(V) - 1 - d_v) f(d_v)$。

#proposition[余图守恒][
对任意有限简单图与任意 $f$，有 $"TI"_f(G) + overline("TI")_f(G) = (abs(V) - 1) H_f(G)$。
]

取 $f(d) = d^alpha$ 得零阶广义 Randić 指数 $R_alpha^0(G) = sum_(v in V) d_v^alpha$，其特例为 $R_1^0(G) = 2 abs(E(G))$、$R_2^0(G) = M_1(G)$，在 $P_n$ 上等于 $(n - 2) 2^alpha + 2$。当 $0 < alpha < 1$ 时，$t arrow.r.bar (t + 1)^alpha - t^alpha$ 严格递减，故把度序列向均衡方向移动会增大幂和：若 $k$ 个正整数之和固定为 $N$，则幂和以各分量相差不超过 $1$ 的均衡组达到最大，$alpha < 0$ 或 $alpha > 1$ 时不等号反向。由此得到 $delta(G) >= 1$ 时 $R_alpha^0(G)$ 的整体上界。

第二 Sombor 指数 $"SO"_2(G) = sum_("uv" in E(G)) frac(abs(d_u^2 - d_v^2), d_u^2 + d_v^2)$ 度量相邻顶点度数的平方差异。其权重对称、非负、在对角线上为零且严格小于 $1$，故 $0 <= "SO"_2(G) <= abs(E(G))$，并且 $"SO"_2(G) = 0$ 当且仅当每条边两端度数相等，即每个连通分支正则。另有含最大度与最小度的精确上界 $"SO"_2(G) <= abs(E(G)) frac(Delta(G)^2 - delta(G)^2, Delta(G)^2 + delta(G)^2)$。对至少三个顶点的树，$"SO"_2(T) >= 6/5$，等号当且仅当 $T$ 同构于路；星图则达到树类的上界。

$sigma$-不规则指数 $sigma(G) = sum_("uv" in E(G)) (d_u - d_v)^2$ 满足恒等式 $sigma(G) = F(G) - 2 M_2(G)$，因而 $sigma(G) <= F(G)$。它非负，且为零当且仅当每条边连接等度顶点；在连通图上这等价于正则性。其在 $n$ 个顶点的星图上取值 $(n - 1)(n - 2)^2$，在至少三个顶点的路上取值 $2$。同一框架中的椭圆 Sombor 指数 $"ESO"(G) = sum_("uv" in E(G)) (d_u + d_v) sqrt(d_u^2 + d_v^2)$ 与 Euler Sombor 指数 $"EU"(G) = sum_("uv" in E(G)) sqrt(d_u^2 + d_v^2 + d_u d_v)$ 满足 $F(G) <= "ESO"(G) <= "HM"_1(G) <= sqrt(2) "ESO"(G)$ 与 $"SO"(G) <= "EU"(G) <= sqrt(3/2) "SO"(G)$，其中 $"HM"_1$ 与 $"SO"$ 分别为第一超 Zagreb 指数与 Sombor 指数。

Revan 度定义为 $r_u = Delta(G) + delta(G) - d_u$，它满足 $r_u + d_u = Delta(G) + delta(G)$ 以及 $r_G(u) + r_(G^c)(u) = abs(V) - 1$，平均 Revan 度为 $overline(r)_G = Delta(G) + delta(G) - overline(d)_G$。第一 Revan 指数 $R_1(G) = sum_("uv" in E(G)) (r_u + r_v) = sum_(u in V) d_u r_u$ 满足守恒律 $R_1(G) + M_1(G) = 2 abs(E(G)) (Delta(G) + delta(G))$，而 Revan Sombor 指数 $"RSO"(G) = sum_("uv" in E(G)) sqrt(r_u^2 + r_v^2)$ 夹在 $"RSO"(G) <= R_1(G) <= sqrt(2) "RSO"(G)$ 之间。乘法情形有顶点幂分解 $R_(2 Pi)(G) = product_(u in V) r_u^(d_u)$ 与算术–几何平均不等式 $4^(abs(E(G))) R_(2 Pi)(G) <= R_(1 Pi)(G)^2$。

Szeged 指数依赖距离。记 $n(a, b) = abs(lr(\{ x in V | "dist"(x, a) < "dist"(x, b) \}))$，则 $"Sz"(G) = sum_(lr(\{a, b\}) in E(G)) n(a, b) n(b, a)$。在树上，每条边都是桥，去掉边 $lr(\{a, b\})$ 所得的两个分支恰为分别离 $a$、$b$ 更近的顶点集合。

#theorem[Wiener–Gutman 定理][
对任意有限树 $T$，Wiener 指数与 Szeged 指数相等：$W(T) = "Sz"(T)$。
]
#proof[树的每条边把顶点集分成两个分支，其权重等于两分支顶点数的乘积；对所有边求和即得全部顶点对的距离之和。]

于是 $P_(n + 1)$ 的 Szeged 指数等于 $binom(n + 2, 3)$，而 $C_4$ 表明该等式在有圈图上不成立。对以有限连通图 $Q$ 为商、以非空有限图 $H_i$ 为纤维的代换图，其距离由 $Q$ 的距离与纤维内的邻接关系逐项决定，从而得到 Szeged 指数的精确公式；当所有纤维为完全图且 $Q$ 的直径不超过 $2$ 时，该公式有显式闭形式。

距离为 $k$ 的无序顶点对数记作 $d(G, k)$，Wiener 极性指数为 $W_P(G) = d(G, 3)$。若 $G$ 既无三角形也无四圈，则 $d(G, 2) = frac(1, 2) M_1(G) - abs(E(G))$。

#theorem[Liu–Liu 定理][
对任意有限简单图，$W_P(G) <= "RM"_2(G) = sum_("uv" in E(G)) (d_u - 1)(d_v - 1)$，且 $W_P(G) = M_2(G) - M_1(G) + abs(E(G))$ 当且仅当 $G$ 的围长至少为 $7$；在连通情形下，这等价于 $G$ 为树或围长至少为 $7$。
]
#proof[距离为 $3$ 的顶点对可由其中间边的两端度数计数，所得贡献不超过 $(d_u - 1)(d_v - 1)$；等号要求所有相关顶点对互不重合，这恰好排除长度不超过 $6$ 的圈。]

树的内部度序列，即度至少为 $2$ 的顶点度数构成的非增列表，唯一确定树的度序列：$abs(V) = 2 + sum_i (d_i - 1)$，叶数为 $2 + sum_i (d_i - 2)$。对树作换边，删去 $lr(\{x, u\})$、$lr(\{y, v\})$ 而加入 $lr(\{x, v\})$、$lr(\{y, u\})$，只要 $u$、$v$ 均不在 $x$ 到 $y$ 的唯一路上，结果仍是树且所有度数不变。

#definition[交叉核][
对称函数 $f : bb(N) times bb(N) -> bb(R)$ 称为交叉核，若 $y <= x$、$b <= a$ 时 $f(y, a) + f(x, b) <= f(x, a) + f(y, b)$；若 $y < x$、$b < a$ 时严格不等号成立，则称为严格交叉核。
]

#theorem[Wang 极值树定理][
设 $d$ 为有效内部度序列，$f$ 为交叉核，$A$ 与 $G_0$ 分别为 $d$ 的交错贪心树与贪心树。则对任意具有内部度序列 $d$ 的有限树 $T$，
$ sum_("uv" in E(A)) f(d_u, d_v) <= sum_("uv" in E(T)) f(d_u, d_v) <= sum_("uv" in E(G_0)) f(d_u, d_v) $。
]
#proof[任何两棵具有同一内部度序列的树可经有限次保持度数的换边互相转化，而交叉核条件保证每次换边使边权和单调变化，故极值由两种贪心树给出。]

对严格交叉核，非极值树处两侧不等号严格；把 $f$ 换成 $-f$ 时极大与极小互换。乘积核 $(x, y) arrow.r.bar x y$ 是严格交叉核，例如内部度序列为 $(4, 3, 2)$ 时，第二 Zagreb 指数的三个取值依次为 $32 < 35 < 36$。
