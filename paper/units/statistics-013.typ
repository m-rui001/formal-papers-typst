== 稳健估计：Fréchet 中位数、保序回归与 James–Stein 收缩

设 $(X, d)$ 为伪度量空间，$mu$ 为 $X$ 上的测度，$x_1, dots, x_n in X$ 为有限样本。

#definition[总体与经验 Fréchet 集][
对 $q in bb(R)$，总体 $q$-Fréchet 目标函数为 $F_(mu,q)(x) = integral_X d(x,y)^q dif mu(y)$，其全局极小点集称为总体 $q$-Fréchet 集；$q = 1$ 时称为 Fréchet 中位数集，$q = 2$ 时称为 Fréchet 均值集。经验目标函数为 $F_n(y) = frac(1, n) sum_(k=1)^n d(y, x_k)^q$，其极小点集称为经验 $q$-Fréchet 集。
]

取 $mu$ 为样本的经验分布，则在开集可测的伪度量空间上 $F_(mu,q) = F_n$，两种极小点集也重合。极小点集沿双可测等距同构等变；有限非空伪度量空间上总体极小点集非空。若单点集可测，则点质量 $delta_a$ 的中位数集为 $lr(\{a\})$。在 $bb(R)$ 上的 Rademacher 分布下，Fréchet 均值唯一且等于 $0$，中位数集则为整个闭区间 $[-1, 1]$；在带 Hamming 度量的二元立方体上，对径样本的经验中位数集可以充满全空间。

经验几何中位数在有限维实赋范空间中总存在。下面的引理给出它的崩溃点。

#lemma[Minsker 崩溃引理][
设 $E$ 为实内积空间，$mu in E$，$y^*$ 为样本 $x_1, dots, x_n$ 的经验几何中位数，$C_alpha = frac(1 - alpha, sqrt(1 - 2 alpha))$，其中 $0 < alpha < 1/2$。若 $C_alpha r < norm(y^* - mu)$，则满足 $r < norm(x_k - mu)$ 的样本点所占比例大于 $alpha$。
]

#proof[把极小性 $sum_k norm(y^* - x_k) <= sum_k norm(mu - x_k)$ 与三角不等式结合，并按到 $mu$ 的距离是否超过 $r$ 把样本分为两组，即得所需的比例界。]

因此不超过 $alpha$ 比例的离群点无法把中位数推离 $mu$ 超过 $C_alpha r$。把样本分成 $K$ 组、各组取均值后再取几何中位数，则在仅有逐组超出概率的假设下可得到关于 $r$ 的指数型尾界。

区间回归中，目标值与预测区间的偏离由逐点带损失度量。

#definition[区间带超出损失][
对目标值 $y$ 与端点 $l <= u$，上超出量为 $op("max")(y - u, 0)$，下超出量为 $op("max")(l - y, 0)$，总超出量为二者之和；到最近端点的距离为 $op("min")(abs(y - u), abs(y - l))$。
]

总超出量恰在 $l <= y <= u$ 时为零；当 $l <= u$ 时它等于 $op("max")(op("max")(y - u, l - y), 0)$，在带外则等于到最近端点的距离，并可由端点距离的平方控制。对有限指标集，严格越界率是满足 $u_k < y_k$ 或 $y_k < l_k$ 的指标所占比例，它不超过把等号计入的弱越界率；样本均方根误差 $sqrt(frac(1, abs(s)) sum_(k in s) e_k^2)$ 在非空样本上为零当且仅当每个 $e_k$ 都为零。

保序回归是到单调锥的欧氏投影。设
$ cal(C)_m = lr(\{ x in bb(R)^m | x_1 <= dots <= x_m \}), quad cal(C)_(m,c) = lr(\{ x in cal(C)_m | forall i, c <= x_i \}). $
二者皆为非空闭凸集，故度量投影存在唯一，分别记为 $hat(y)$ 与 $hat(y)^(c)$。

#theorem[保序回归的表示与截断][
记 $bar(y)_(u,v) = frac(1, v-u+1) sum_(j=u)^v y_j$。则 $hat(y)_k = max_(u <= k) min_(v >= k) bar(y)_(u,v) = min_(v >= k) max_(u <= k) bar(y)_(u,v)$，并且 $hat(y)^(c)_i = op("max")(hat(y)_i, c)$；特别地，非负单调锥上的投影就是 $hat(y)$ 的逐坐标正部。
]

#proof[第一个等式来自 PAVA 的块结构：$hat(y)$ 在每个块上取块平均，块边界由相邻块平均的大小决定；第二个等式是同一块结构的 max–min 对偶形式。截断结论由投影的变分刻画与逐坐标截断的保序性得到。]

投影保持总和 $sum_i hat(y)_i = sum_i y_i$，满足正交恒等式 $sum_i hat(y)_i y_i = sum_i hat(y)_i^2$，且对任意函数 $g$，残差 $y - hat(y)$ 与 $g(hat(y))$ 正交；它关于 $y$ 逐坐标单调。若真实均值 $mu$ 单调而观测为 $mu + delta$，则对任意 $v >= k$ 有 $hat(mu + delta)_k - mu_k <= (mu_v - mu_k) + max_(u <= k) bar(delta)_(u,v)$，下界由对称方式给出。

Hudson 恒等式把自然指数族的得分写成微分形式。Hudson 指数族由支集开区间、正权函数 $a$、典范统计量 $b$、参数域与对数配分函数 $Lambda$ 给出，密度在支集上形如 $f_theta(x) = c(x) exp(theta b(x) - Lambda(theta))$，支集外为零。

#theorem[Hudson 得分恒等式][
对支集内每个 $x$，$(a f_theta)'(x) = (theta - x) f_theta(x)$。此外 $b$ 在支集上严格递增，其每个水平集在 $P_theta$ 下为零测集。
]

#proof[对密度求导并使用指数族中权、载体与典范统计量之间的关系即得微分恒等式；严格单调性与水平集的零测性由同一恒等式推出。]

单位方差 Gaussian 位置族（权为 $1$、典范统计量为 $x$）与固定速率的 Gamma 族都是它的特例，后者在 $theta = r^(-1)$ 时退化为速率 $r$ 的指数分布。由此得到 Hudson–Stein 分部积分：在适当可积性与端点消失的条件下，$integral (x - theta) g(x) dif P_theta = integral a(x) g'(x) dif P_theta$，对有界函数以及独立乘积测度有相应版本。指数分布说明权函数不可省去：取 $g(x) = exp(-x)$ 时两端分别为 $-1/4$ 与 $-1/2$，取 $g(x) = x^2$ 时分别为 $4$ 与 $2$。

在独立指数尺度分布的乘积下，极大似然估计的二次风险为 $sum_i theta_i^2$，维数至少为 $2$ 时 $norm(x)^(-1)$ 可积并有 Jensen 下界。对协方差为 $V$ 的多元 Gaussian，$integral norm(y - mu)^2 dif P_(mu,V) = op("tr")(V)$，有协方差加权的分部积分恒等式，且在 $V$ 正定、维数至少为 $2$ 时有 $integral norm(y)^(-1) dif P_(mu,V) >= (norm(mu) + sqrt(op("tr")(V)))^(-1)$。对 Hudson 族的独立乘积测度，典范范数平方 $S(x) = sum_i b(x_i)^2$ 的平方根倒数同样可积，并由两坐标的 AM–GM 控制给出上界。Gamma 分布的对数满足 $integral op("log") x dif P = psi(a) - op("log") r$ 与 $op("Var")(op("log") X) = psi_1(a)$，其中 $psi$ 与 $psi_1$ 为 digamma 与 trigamma 函数。digamma 的余项满足 $frac(1, 2x) < op("log") x - psi(x) < frac(1, 2x) + frac(1, 12x^2)$，并且 $x (op("log") x - psi(x))$ 在 $(0, infinity)$ 上严格凸且严格递减。

最后考虑正态均值估计的收缩。设 $P_mu$ 为 $bb(R)^p$ 上均值 $mu$、协方差为单位阵的 Gaussian 分布，James–Stein 估计量为 $hat(y) = (1 - frac(p - 2, norm(y)^2)) y$。

#theorem[Stein 风险恒等式与严格占优][
若 $p >= 3$，则对每个 $mu$，
$ integral norm(y - hat(y))^2 dif P_mu = p - (p - 2)^2 integral frac(1, norm(y)^2) dif P_mu < p , $
而 $p$ 正是恒等估计（即极大似然估计）的均方误差。
]

#proof[逐坐标的 Gaussian 分部积分给出 Stein 恒等式；把展开式中的交叉项用该恒等式改写即得风险表达式。又因 $p >= 3$ 时 $norm(y)^(-2)$ 可积且几乎处处为正，严格不等式成立。]

该估计量是奇函数，沿线性等距同构等变且可测，并在 $p >= 3$ 时属于 $L^2(P_mu)$。当 $mu = 0$ 时其均方误差恒为 $2$，协方差矩阵为 $frac(2, p)$ 倍的单位阵，与观测坐标的交叉协方差也为 $frac(2, p)$。位置族在二次均值意义下可微，得分算子 $v mapsto chevron.l v, y - mu chevron.r$ 是 $L^2$ 中的等距算子，Fisher 信息矩阵为恒等阵。此外，二次型的二阶矩为 $op("tr")(S) + norm(mu)^2$，方差为 $2 op("tr")(S^2) + 4 chevron.l mu, S mu chevron.r$；在各向同性情形，$norm(x)^(-2)$ 的期望有 Laplace 积分表示，且 $integral chevron.l x, A x chevron.r / norm(x)^4 dif P_0 = op("tr")(A) / (p (p - 2))$。
