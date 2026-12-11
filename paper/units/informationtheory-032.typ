== Fisher 信息、数据处理与 Fisher–Rao 几何

设 $iota$ 为有限集。记 $Delta_iota$ 为 $bb(R)^iota$ 中非负且坐标和为 $1$ 的概率分布全体，$cal(D)_iota$ 为其中坐标全为正的开部分。开部分在 $p$ 处的切空间是零和子空间，它自然地带有 Fisher–Rao 内积。

#definition[有限概率单纯形与 Fisher–Rao 度量][
在 $p in cal(D)_iota$ 处令
$ T_p cal(D)_iota = lr(\{ u in bb(R)^iota | sum_i u_i = 0 \}), quad g_p^"FR"(u, v) = sum_i frac(u_i v_i, p_i). $
]

取 $iota = \{1, dots, n\}$，以 $theta = (theta_1, dots, theta_(n-1))$ 为整体坐标，其定义域为 $lr(\{ theta in (0, infinity)^(n-1) | sum_a theta_a < 1 \})$，坐标映射把 $theta$ 送到 $(theta_1, dots, theta_(n-1), 1 - sum_a theta_a)$。此时切空间以 $e_a - e_n$ 为基，维数为 $n-1$；度量的坐标矩阵为 $G_(a b)(p) = delta_(a b) slash p_a + 1 slash p_n$，其逆为 $p_a delta_(a b) - p_a p_b$，行列式为 $product_i p_i^(-1)$，故体积密度为 $sqrt(op("det") G(p))$。借助这一坐标，$cal(D)_(k+1)$ 获得解析流形结构，其切空间与零和子空间典范同构。参数模型 $theta mapsto (p_i(theta))_i$ 的得分 $s_a(i; theta) = p_i(theta)^(-1) partial_a p_i(theta)$ 所给出的 Fisher 信息矩阵，恰好是 $g^"FR"$ 的拉回；该矩阵半正定，正定当且仅当 $p$ 在 $theta$ 处的微分单射。

#theorem[Fisher–Rao 几何][
平方根映射 $p mapsto (sqrt(p_i))_i$ 把 $Delta_iota$ 嵌入单位球面，两点间的 Fisher–Rao 测地距离为
$ d_"FR"(p, q) = 2 op("arccos") lr(( sum_i sqrt(p_i q_i) )). $
映射 $p mapsto (2 sqrt(p_i))_i$ 把 $cal(D)_(k+1)$ 局部等距地浸入半径为 $2$ 的球面，因而该度量的截面曲率恒为 $1/4$。以 $(8 op("log") 2)^(-1)$ 重新标度所得的以 $2$ 为底的 Jensen–Shannon 度量具有常截面曲率 $2 op("log") 2$，并与有限 Jensen–Shannon 散度在零点的混合二阶导数相容。
]

#proof[平方根映射的切映射为 $u mapsto (u_i slash sqrt(p_i))$，它把 Fisher–Rao 内积变为半径 $2$ 球面的诱导度量，故局部等距；曲率与距离公式随即由球面几何读出。]

同余 Markov 嵌入由一个满射分割与每个纤维上严格正、和为 $1$ 的分裂权重组成，它把分布 $p_i$ 推前为 $p_(pi(j)) w_j$，并在零和切空间上诱导线性映射。这类嵌入对复合与重标号封闭。

#theorem[Chentsov 唯一性定理][
设 $(g_n)_n$ 是各有限开概率单纯形切空间上的一族对称、正定、并对基点连续的双线性型。若它对所有同余 Markov 嵌入不变，则存在唯一常数 $c > 0$ 使 $g_n = c g^"FR"$。对光滑 Riemann 度量族有同样的结论。
]

#proof[在固定 $n$ 上，由重标号不变性与对称性，$g_n$ 在切空间上必为欧氏内积的倍数；再用有理分布的稠密性与等权细分把不同 $n$ 的倍数联系起来，系数与 $n$ 无关。正定性排除零度量，从而 $c > 0$。]

正定性、连续性与对称性缺一不可：平坦欧氏度量与某些共形 Fisher–Rao 族满足这三条却不满足同余 Markov 不变性，而非同余的严格正随机信道会严格压缩度量。

#definition[得分算子与 Fisher 信息][
设 $E$ 为实赋范空间，$(P_theta)_(theta in E)$ 为概率测度族。若沿每个方向 $v$ 平方根密度的差商在 $L^2(P_theta)$ 中收敛于 $S v$，且 $S : E -> L^2(P_theta)$ 连续线性，则称 $S$ 为 $theta$ 处的得分算子。相应的 Fisher 信息双线性型、算子与坐标矩阵分别为
$ cal(I)_S(v, w) = lr(chevron.l S v, S w chevron.r), quad J_S = S^* S, quad I_(i j) = lr(chevron.l S e_i, S e_j chevron.r). $
]

信息矩阵总是半正定的，在线性重参数化下按合同变换，并且在有限维坐标空间上正定当且仅当 $S$ 单射。沿可测等价搬运测度时，双线性型与矩阵均保持不变。

#theorem[数据处理与信息损失][
设 $(P_t)$ 在 $theta$ 处有得分 $u$，$T$ 为可测统计量，并记 $P_T$ 为推前测度族。若 $P_T$ 在 $theta$ 处有得分 $v$，则对一切 $f in L^2(P_(T, theta))$ 有
$ integral f v dif P_(T, theta) = integral f(T x) u(x) dif P_theta, $
并且
$ norm(u)^2 = norm(v)^2 + norm(u - v(T))^2, quad I_(P_T)(theta) <= I_P(theta). $
等号成立当且仅当 $u = v(T)$ 几乎处处。经 Markov 核的推前同样给出平方范数压缩与相应的信息不等式；若存在重构核使该核与 $P_T$ 复合后在 $theta$ 附近恢复 $P_t$，则信息无损，且得分经 $T$ 分解。
]

#proof[推前得分算子是 $L^2$ 上的伴随算子，故为压缩；把 $u$ 分解为投影 $v(T)$ 与正交余项即得恒等式。]

#theorem[Cramér–Rao 下界][
设 $E$ 与 $F$ 为实 Hilbert 空间，$S$ 为得分算子且 $J_S$ 可逆，$T$ 为取值于 $F$ 的平方可积统计量。若连续线性映射 $D : E -> F$ 满足 $lr(chevron.l D v, w chevron.r) = integral lr(chevron.l w, T - bb(E) T chevron.r) S v dif mu$，则对一切 $w in F$ 有
$ lr(chevron.l D J_S^(-1) D^* w, w chevron.r) <= integral lr(chevron.l w, T - bb(E) T chevron.r)^2 dif mu. $
两端之差恰为 $L^2(mu)$ 中的投影缺陷，等号当且仅当 $lr(chevron.l w, T - bb(E) T chevron.r) = S(J_S^(-1) D^* w)$ 几乎处处。标量无偏情形化为 $1 <= op("Var")(T) I_P(theta)$。
]

#proof[对 $lr(chevron.l w, T - bb(E) T chevron.r)$ 与 $S(J_S^(-1) D^* w)$ 应用 $L^2$ 中的 Cauchy–Schwarz 不等式，并注意后者的范数平方正好是左端。]

对协方差为 $tau^2$ 的各向同性高斯均值模型，若均值映射在 $theta$ 处 Fréchet 可微、导数为 $D$，则得分算子连续线性，信息矩阵为 $I_(i j) = tau^(-2) lr(chevron.l D e_i, D e_j chevron.r)$；各向同性正常复高斯位置族的情形给出双线性型 $2 sigma^(-2) op("Re") lr(chevron.l u' v, u' w chevron.r)$。

标量 $Lambda$-信息定义为
$ Lambda_T(theta) = frac(lr(( upright("d") slash dif theta ) bb(E)_theta [T])^2, op("Var")_theta (T)). $
在得分正则性下，参数依赖的期望满足 $(bb(E) t)' = bb(E) t' + bb(E)[t_theta u]$，故 $Lambda_t(theta) <= I_P(theta)$，等号当且仅当 $t_theta$ 与得分仿射相关。

在多维局部渐近论证中，常用支撑于 $[-r, r]^d$ 的余弦平方先验，其根密度的导数给出先验信息 $pi^2 slash r^2$。对有界零均值的线性倾斜 $1 + lr(chevron.l u, Delta chevron.r)$，当 $B norm(u) <= 1 slash 2$ 时倾斜后仍为概率测度，其相对熵不超过 $B^2 norm(u)^2$。向闭球的径向截断则连续、压缩，并在半径趋于无穷时逐点收敛。
