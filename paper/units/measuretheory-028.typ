== 最优传输的舍入、量化与对偶

设 $I$、$K$ 为有限指标集，$r : I -> bb(R)$、$c : K -> bb(R)$ 为非负边际，且二者总质量相等。对 $I times K$ 上的实矩阵 $C$ 与 $P$，运输代价是逐项配对 $lr(chevron.l C, P chevron.r) = sum_(i,j) C_(i j) P_(i j)$。

#definition[传输多面体与对偶可行对][
传输多面体 $cal(P)(r, c)$ 是行和为 $r$、列和为 $c$ 的非负矩阵之集；它非空当且仅当两边际总质量相等。势对 $(f, g)$ 称为对偶可行的，若对一切 $i in I$、$j in K$ 有 $f_i + g_j <= C_(i j)$。
]

#theorem[离散 Kantorovich 对偶][
设 $r$、$c$ 非负且总质量相等（总质量为零亦可）。则运输代价在 $cal(P)(r, c)$ 上取到最小值，且
$ min_(P in cal(P)(r, c)) lr(chevron.l C, P chevron.r) = max_(f + g <= C) lr(( sum_i r_i f_i + sum_j c_j g_j )) $。
]
#proof[对偶可行对逐项给出下界，弱对偶由此成立；有限维线性规划的原问题与对偶问题同时可达，取最优计划与最优势即得等式。]

近似计划往往不满足边际约束。舍入算法分三步：先按行截断，使第 $i$ 行的和不超过 $r_i$；再按列截断；最后把剩余的行列亏量按比例补回。

#theorem[舍入的可行性与误差][
设 $P >= 0$，并记其舍入为 $hat(P)$。若 $r$、$c$ 非负且总质量相等，则 $hat(P) in cal(P)(r, c)$，且
$ sum_(i,j) abs(P_(i j) - hat(P)_(i j)) <= sum_i abs(sum_j P_(i j) - r_i) + 2 sum_j abs(sum_i P_(i j) - c_j) $。
于是对任意矩阵 $W$，配对的改变量不超过 $norm(W)_(infinity)$ 乘以上式右端；只修补一侧边际时，同类估计以 $C$ 的振幅为常数。
]
#proof[截断只缩小各行与各列的和，故非负性保持；亏量按比例分配后边际恰好补齐，逐项比较即得 $ell^1$ 估计。]

有限可测划分给出另一种离散化：设 $lr(\{ Q_i \})$ 是几乎处处覆盖 $mu$ 的两两不交可测族，$c_i$ 为代表点，则量化测度为 $sum_i mu(Q_i) delta_(c_i)$，把每个胞腔整体搬到其中心的图耦合是它与 $mu$ 的耦合。若每个胞腔到其中心的距离不超过 $delta$，则 $W_2(mu, mu')^2 <= delta^2$。在欧氏空间中可取 Voronoi 胞腔，此时量化是最优的。

#theorem[Voronoi 量化的最优性][
设 $S$ 为有限生成元集，$mu$ 支撑在可测集 $Omega$ 上，$mu_S$ 为按 Voronoi 胞腔分配质量所得的量化测度。则对 $0 < p < infinity$ 有
$ W_p(mu, mu_S)^p = integral_Omega op("dist")(x, S)^p dif mu $，
且 $mu_S$ 在一切由 $S$ 承载的测度中使 $W_p(mu, nu)$ 最小。
]
#proof[每个点归入最近的生成元，胞腔内的质量整体搬到该生成元，所得耦合给出上界；由 $S$ 承载的任意测度都给出逐点下界，两者相等。]

在连续情形，对偶由 Lipschitz 势刻画。

#theorem[Kantorovich–Rubinstein 对偶的可达性][
设 $X$ 为波兰伪度量 Borel 空间，$mu$、$nu$ 为一阶矩有限的概率测度。则
$ W_1(mu, nu) = sup_f lr(( integral f dif mu - integral f dif nu )) $，
其中 $f$ 取遍 $1$-Lipschitz 实函数，且上确界可以取到；还可要求 $f$ 在任意给定基点处为零，或只要求 $f$ 在 $(mu + nu)$ 的支集上 Lipschitz。
]
#proof[在支集上 Lipschitz 的势可延拓到全空间并保持常数，故归结为整体情形；紧性给出极值势，而减去基点处的值不改变积分之差。]

对符号测度，符号代价定义为正负部交叉组合的普通 Wasserstein 距离。总质量相等且各部一阶矩有限时，它等于差测度正负部之间的 $W_1$，并满足三角不等式；对 $p > 1$ 三角不等式失效。舍去公共部分不会减小距离。对不平衡传输，代价为运输代价加上与质量亏量成正比的惩罚 $lambda$；下半连续代价的原问题在波兰空间上可达，并有相应的强对偶，两点之间的值为 $min(c(x, y), 2 lambda)$。

#definition[切片距离][
设 $Phi : Theta -> X -> Z$ 联合可测，$sigma$ 为 $Theta$ 上的概率测度，记 $mu_theta$、$nu_theta$ 为 $mu$、$nu$ 沿 $Phi_theta$ 的推前。切片距离是函数 $theta |-> W_p(mu_theta, nu_theta)$ 在 $L^p(sigma)$ 中的范数。实半赋范空间上的最大切片距离是 $sup_(norm(ell) <= 1) W_p(mu_ell, nu_ell)$，其中 $mu_ell$、$nu_ell$ 是沿连续线性泛函 $ell$ 的推前。
]

#theorem[切片距离的分离性与比较][
在可分实 Banach 空间上，对任意 $p != 0$ 与有限 Borel 测度 $mu$、$nu$，最大切片距离为零当且仅当 $mu = nu$。在有限维实内积空间上，以单位球面上的均匀测度作切片时，切片距离对线性等距同构不变，且对 $0 < p$ 有 $"SW"_p(mu, nu) <= kappa_(d,p) W_p(mu, nu)$，其中 $kappa_(d,p)$ 是球面上各向同性的 $p$ 阶绝对矩常数。
]
#proof[分离性由 Cramér–Wold 定理给出；等距同构把单位球面映到单位球面并保持均匀测度，故切片距离不变；比较不等式由一维平移恒等式与球面矩公式逐方向积分得到。]

投影可能丢失信息：沿单一坐标投影的切片距离可以为零，而最大切片距离仍为正。其余结果给出稳定性与集中性：Wasserstein 距离可由全变差控制，且两点情形取等号；一维上 $W_2$ 经符号平方映射化归为 $W_1$，并由此得到经验测度的非渐近集中不等式；Strassen 定理给出闭加厚条件下的耦合存在性，并精确刻画 Prokhorov 距离；沿 Lipschitz 向量场的流保持有界支集与绝对连续性，并以 Grönwall 型估计控制推前测度的距离；绝对连续曲线的最小范数切速度场存在且唯一。
