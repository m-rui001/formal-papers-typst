== 马尔可夫链的遍历性、击中时间与罐过程

设 $S$ 为可数状态空间，其 sigma 代数使每个单点可测。实矩阵 $P = (P(u,v))_(u,v in S)$ 称为行随机的，若其元素非负、每行可和且行和为 $1$。行随机矩阵按行给出转移核 $kappa(u) = sum_v P(u,v) delta_v$，核则由单点质量 $P(u,v) = kappa(u) \{y\}$ 还原矩阵。在有限状态空间上，行随机矩阵、转移概率族与马尔可夫核之间存在典范双射；矩阵的 $n$ 次幂对应核的 $n$ 步迭代并满足 Chapman–Kolmogorov 方程，向量右乘矩阵对应测度沿核的推前。

#definition[吸收态与吸收链][ 设 $kappa$ 为 $S$ 上的转移核。若 $kappa(x) = delta_x$，称 $x$ 为吸收态；若对每个状态 $x$ 都存在吸收态 $y$，使 $x$ 可在有限步内以正概率到达 $y$，则称 $kappa$ 为吸收链；矩阵版本把后一条件写成 $(P^n)(x,y) > 0$。 ]

有限吸收核从任意初值出发都几乎必然在有限时间进入吸收态集合，平均吸收时间有限，吸收时间平方可积。设状态空间分裂为暂留部分与吸收部分，$Q$、$R$ 分别为暂留—暂留块与暂留—吸收块。

#theorem[吸收链的基本矩阵][ 设每个暂留状态都能到达吸收部分。则存在 $m > 0$ 与 $rho < 1$，使 $Q^m$ 的每行之和不超过 $rho$。于是 $1 - Q$ 可逆，基本矩阵 $N = (1 - Q)^(-1) = sum_(t >= 0) Q^t$ 逐元素成立，块矩阵的 $t$ 次幂收敛于把 $Q$ 换成零块、把 $R$ 换成 $N R$ 的块矩阵，且 $N R$ 的每行之和为 $1$。若 $tau$ 为首次吸收时间，则对暂留状态 $i$ 有
$ E_i[tau] = (N bold(1))_i, quad E_i[tau^2] = ((2 N - 1) N bold(1))_i. $
]

若转移矩阵不固定而取自一个集合 $cal(T)$，则可定义下转移算子 $underline(T) f (x) = inf_(T in cal(T)) sum_y T(x,y) f(y)$。当 $cal(T)$ 非空、紧且各行分别指定时，该算子在一致范数下非扩张，且下确界可由单个矩阵同时达到。若每个 $T in cal(T)$ 的目标集 $A$ 都可达，则平均击中时间由预解式 $(1 - T_(A^c))^(-1) bold(1)_(A^c)$ 给出，它同时是相应 Dirichlet–Poisson 方程的最小非负解，并随 $T$ 连续变化。

#theorem[Green 函数与 Martin 核][ 设 $P$ 为可数状态空间上的行随机矩阵，$G(u,v) = sum_(n >= 0) P^n(u,v)$ 为 Green 函数，$F(u,v)$ 为从 $u$ 出发击中 $v$ 的概率。若 $P$ 暂留，则
$ G(u,v) = F(u,v) G(v,v), quad G(u,v) = delta_(u,v) + sum_w P(u,w) G(w,v), quad F(u,w) F(w,v) <= F(u,v). $
固定根 $o$，Martin 核 $K(u,v) = frac(G(u,v), G(o,v))$ 关于 $v$ 一致有界，其上界为 $F(o,u)^(-1)$。若存在层级函数 $ell$，使每条正概率转移都严格提高层级，则 $P$ 暂留，每个状态至多被访问一次，$G(u,v) = F(u,v)$，且 $G(u,v)$ 化为 $n <= ell(v) - ell(u)$ 上的有限和。
]

#theorem[收缩加性噪声链的几何遍历性][ 设 $E$ 为完备可分度量空间，$Delta : E -> E$ 可测且为 $alpha$-Lipschitz 映射，$alpha < 1$，$nu$ 为噪声 $Z$ 的分布。则核 $kappa(x) = (Delta(x) + Z)_* nu$ 在 $p$ 阶 Wasserstein 距离下逐点 $alpha$-Lipschitz，$1 <= p < infinity$。若 $nu$ 具有有限 $p$ 阶矩，则 $kappa$ 有唯一平稳分布 $mu in cal(P)_p(E)$，且对任何具有有限 $p$ 阶矩的初值 $nu_0$，$nu_0 kappa^t$ 以速率 $alpha^t$ 几何收敛于 $mu$。对任意初值概率测度（无需矩条件），$nu_0 kappa^t$ 弱收敛于 $mu$；任何不变概率测度都等于 $mu$。
]

在可分实 Hilbert 空间上取 $p = 2$。平稳分布满足二阶矩平衡 $ integral norm(x)^2 dif mu = integral norm(Delta x)^2 dif mu + integral norm(z)^2 dif nu $；若噪声均值为零，则有下界 $ integral norm(z)^2 dif nu <= integral norm(x)^2 dif mu $；若还有 $Delta(0) = 0$，则上界为 $ integral norm(x)^2 dif mu <= (1 - alpha^2)^(-1) integral norm(z)^2 dif nu $。更一般地，若 $beta norm(x) <= norm(Delta x)$，下界改进为 $(1 - beta^2)^(-1) integral norm(z)^2 dif nu$。在 $2$ 阶 Wasserstein 收敛下，满足二次 Lipschitz 增长条件的可测泛函的期望随之收敛。

#theorem[亚稳态与击中时间 cut-off][ 设 $(kappa_N)$ 为一列齐次马尔可夫核，初态为 $x_0(N)$，目标集为 $T_N$，尺度为 $m_N$。若首次进入 $T_N$ 的时间除以 $m_N$ 后依分布收敛于标准指数分布，则称该列是亚稳的；若存在 $0 < c_1 < c_2$，使进入时间落在 $c_1 m_N$ 之前与 $c_2 m_N$ 之后的概率分别趋于 $0$ 与 $1$，则称其具有击中时间 cut-off。在概率空间上的真滤子下，这两种性质不能同时成立，也并非二者必居其一。
]

无需可逆性或平稳性：若在整数时域 $M$ 上有统一的返回或击中尾界，则进入时间的生存概率满足次乘性近似无记忆性 $G(s + M + u) <= G(s)(G(u) + r)$，由此推出亚稳性；若内部状态上的平均进入时间与尺度之比趋于零，这一条件即可验证。存在平均击中时间随 $N$ 增长的两状态亚稳链，也存在具有 cut-off 而平均击中时间发散的确定性链。

#theorem[平衡多色罐的强律与中心极限定理][ 设 $A$ 为有限颜色集上的平衡替换矩阵，行和为常数 $theta > 0$；$X_n$ 为第 $n$ 次抽取后的权重向量，$v_1$ 满足 $A^T v_1 = theta v_1$ 与 $sum_i v_1(i) = 1$。设 $A$ 在零和超平面 $H = lr(\{ u : sum_i u(i) = 0 \})$ 上诱导的算子的每个特征值 $z$ 满足 $op("Re") z < theta$。则几乎必然
$ n^(-1) X_n -> theta v_1, quad frac(X_n, sum_i X_n (i)) -> v_1. $
若进一步 $op("Re") z < theta / 2$（小指标情形），则
$ n^(-1/2) (X_n - n theta v_1) arrow.r.squiggly cal(N)(0, Sigma_infinity), $
其中渐近协方差 $Sigma_infinity$ 的行和与列和均为零、对称半正定，并且是方程
$ theta Sigma_infinity = A^T Sigma_infinity + Sigma_infinity A + theta M $
的唯一解，这里 $M = A^T (op("diag")(v_1) - v_1 v_1^T) A$ 是一步渐近条件协方差。
]

罐的总权重是确定性的：$sum_i X_n(i) = T_0 + n theta$。中心化状态 $U_n = X_n - (T_0 + n theta) v_1$ 满足随机逼近递推 $U_(n+1) = U_n + (T_0 + n theta)^(-1) A^T U_n + eta_n$，其中 $eta_n$ 是鞅差，其条件协方差为 $A^T (op("diag")(p_n) - p_n p_n^T) A$，$p_n$ 为当前抽取比例。离散转移乘积满足上循环恒等式，并在小指标条件下以低于平方根的多项式速度增长；连续时间的 Hurwitz Lyapunov 算子 $P_B = integral_0^infinity (e^(t B))^T e^(t B) dif t$ 在 $B$ 的特征值实部均为负时强制有界，并解相应的 Lyapunov 方程。谱隙条件不可去掉：对角 Pólya–Eggenberger 罐不满足 $op("Re") z < theta$，不同初值保持不同的渐近期望。
