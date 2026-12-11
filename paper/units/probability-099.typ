== 马尔可夫链的常返性、势理论与混合

设 $S$ 为可测空间，$kappa$ 为 $S$ 上的马尔可夫核，$kappa^n$ 为 $n$ 步转移核。记 $T_x$ 为从 $x$ 出发首次返回 $x$ 的时刻，$m_x$ 为其期望返回时间。返回概率为 $1$ 且 $m_x < infinity$ 的状态称为正返的，返回概率为 $1$ 而 $m_x = infinity$ 的称为零返，其余称为瞬态。

#definition[游程占位测度][
测度 $gamma_x(A) = sum_(n < T_x) bb(P)_x (X_n in A)$ 称为 $x$ 处的游程占位测度；它对非负可测函数 $f$ 的积分等于返回之前 $sum_(n < T_x) f(X_n)$ 的期望。其总质量为 $m_x$；当 $x$ 正返时，$pi_x = m_x^(-1) gamma_x$ 是概率测度。
]

#theorem[常返性的三分与 Kac 公式][
每个状态恰为正返、零返、瞬态之一。对任意 $kappa$-不变测度 $mu$ 有最小支配 $mu(lr(\{x\})) gamma_x <= mu$；若 $x$ 常返，则 $gamma_x$ 本身 $kappa$-不变，且 $gamma_x(lr(\{y\})) > 0$ 当且仅当 $y$ 可由 $x$ 到达。若链不可约且存在不变概率测度 $pi$，则每个状态正返，$m_x = pi(lr(\{x\}))^(-1)$，且 $pi = pi_x$；特别地，不可约链至多有一个不变概率测度，而有限不可约链必有唯一的不变概率测度。
]
#proof[在返回时刻处把两段游程拼接即得 $gamma_x$ 的不变性，最小支配由对 $x$ 的首次进入分解得到；Kac 公式则是把 $pi$ 与 $gamma_x$ 在单点上的取值相比较。]

对非负可测函数 $u$ 记 $(P u)(x) = integral_S u(y) dif(kappa(x))$。满足 $P u = u$ 的函数称为调和的，满足 $P u <= u$ 的称为超调和的。令 $G f = sum_(n=0)^infinity P^n f$ 为 Green 位势，$c(u) = u - P u$ 为 Riesz 荷，$h(u) = inf_n P^n u$ 为调和尾。

#theorem[离散 Riesz 分解][
若 $u$ 非负可测且超调和，则 $u = G c(u) + h(u)$。若 $u$ 处处有限，且 $u = G f + h$ 中 $h$ 调和、$f$ 可测，则必有 $f = c(u)$ 与 $h = h(u)$。
]
#proof[将 $u - P^n u$ 沿 $n$ 求和并取单调极限，而 $P^n u$ 的递减极限 $h(u)$ 调和；唯一性由荷的非负性与调和尾的消失得到。]

命中概率 $p_A(x) = bb(P)_x (T_A < infinity)$ 是 $A$ 的外部 Dirichlet 问题的最小超调和解。沿正有限调和函数 $h$ 作 Doob 变换 $kappa^h(x, dif y) = h(x)^(-1) h(y) kappa(x, dif y)$，则 $u$ 对 $kappa^h$ 调和当且仅当 $h u$ 对 $kappa$ 调和，有限长轨迹的柱概率则被比值 $h(omega_N) / h(x_0)$ 倾斜。在可数空间上，$x_0$ 瞬态当且仅当存在在 $x_0$ 处的禁忌调和函数；不可约常返链上的非负超调和函数必为常数。无限状态空间上不可约双随机核的常返状态全是零返的，因为计数测度不变。

#theorem[Foster–Lyapunov 判据][
设链不可约且单点可测。(i) 若存在有限集 $A$ 与有限值非负函数 $h$，在 $A$ 外满足 $P h <= h$，且水平集 $lr(\{ x | h(x) <= M \})$ 皆有限，则每个状态常返；(ii) 若有界函数 $f$ 在 $A$ 外满足 $P f <= f$ 且在 $A$ 上严格小于 $f$，则链瞬态；(iii) 若 $V$ 非负、$A$ 有限非空，且在 $A$ 外有 $epsilon n(x) + (P^(n(x)) V)(x) <= V(x)$，其中 $epsilon > 0$、$n(x) >= 1$，则 $A$ 的平均返回时间有限，从而每个状态正返，并存在唯一的不变概率测度。
]
#proof[把 $A$ 外的过程与在 $A$ 上吸收的核比较，$h$ 给出超鞅，故以概率 $1$ 返回 $A$；正返情形反复迭代 $V$ 得到命中时刻的几何尾界。]

#theorem[Nummelin 分裂与再生分解][
设 $C$ 为小集，即对 $x in C$ 有 $kappa(x) >= delta nu$，$0 < delta <= 1$。在 $S times bb(B)$ 上进入 $C$ 时以概率 $delta$ 掷出记号并按 $nu$ 转移，否则按残差核转移，由此得到分裂链，其到 $S$ 的投影与原链的轨道律一致。若 $pi$ 不变，则记号为真的原子给出状态无关的再生：各再生时刻之后的块相互独立且同分布，平均再生时间等于 $(delta pi(C))^(-1)$，相应的游程测度等于该倍数乘以提升测度。
]
#proof[每次进入 $C$ 时独立掷币，掷出记号即从 $nu$ 重新开始；强马氏性给出再生块的独立同分布性，Kac 型公式由游程测度的平稳性得到。]

在可数生成的可测空间上，$pi$-不可约核总存在 $m$ 步小集。不可约链的谱半径 $rho = op("limsup")_n (kappa^n(x, lr(\{x\})))^(1/n)$ 与基点无关且属于 $(0, 1]$；非周期时该极限由超乘性 Fekete 引理得到，强非周期时还有比值极限 $kappa^(n+1)(x, lr(\{y\})) / kappa^n(x, lr(\{y\})) -> rho$。Nummelin–Orey 定理据此给出一般状态空间上的全变差收敛。

#theorem[有限链的谱隙与混合时间][
设 $P$ 为有限状态空间上的行随机矩阵，$pi$ 为其平稳分布。若 $P$ 对 $pi$ 可逆，则在零均值子空间上 $P$ 可对角化，$alpha P^t = pi + sum_j lambda_j^t (alpha dot psi_j) phi_j$。记 $lambda_* = max_j abs(lambda_j)$，$tau_"rel" = (1 - lambda_*)^(-1)$，则
$ d_"TV"((P^t)_x, pi) <= frac(1, 2) sqrt(frac(1 - pi(x), pi(x))) lambda_*^t $
且混合时间满足
$ (tau_"rel" - 1) log(frac(1, 2 epsilon)) <= t_"mix"(epsilon) <= tau_"rel" log(frac(1, epsilon pi_"min")) $
对不可逆链，由零均值 $ell^2(pi)$ 算子范数定义的奇异隙 $gamma in [0, 1]$ 及其伪谱隙给出同样的收缩与全变差界。
]
#proof[谱分解给出 $ell^2(pi)$ 中的收缩，再用 Cauchy–Schwarz 不等式转为全变差界；混合时间的上下界分别由点质量的测试函数与 $pi_"min"$ 得到。]

同一谱隙还控制可加泛函的偏差：可逆链有 Bernstein 型不等式与 $L^2$ 方差界，不可逆链借助伪谱隙与残差类子链得到相应界，有限链上另有 McDiarmid 型最大偏差界与乘法 Chernoff 界。有限可逆链的平稳分布可由有根内树权重之和显式写出，O'Cinneide 的相对扰动界表明两个不可约链的平稳分布之比不超过 $M^(2(|S| - 1))$。其余专题包括随机障碍函数给出的有限时域安全概率下界、由命中时间表示的泊松方程解、图上的 Ollivier–Ricci 曲率与 Wasserstein 收缩、随机阿贝尔 Cayley 图的谱隙下界，以及 Rost 的极限形状 $sqrt(x) + sqrt(y) = h$ 所围面积 $h^4 / 6$。
