== 率失真感知函数、信息瓶颈与量化

在经典率失真问题中增加对重构分布与源分布之间散度的约束，即得到率失真感知函数。设 $P_X$ 是可测空间 $alpha$ 上的概率测度，$Delta : alpha times beta -> [0, infinity]$ 是失真代价，$d$ 是概率测度之间的感知散度。

#definition[率失真感知函数][
对失真预算 $D$ 与感知预算 $P$，
$ R(D, P) = inf_(kappa) I(P_X times kappa) $，
其中下确界取遍所有马尔可夫核 $kappa : alpha arrow.r.squiggly beta$，满足
$ integral Delta dif (P_X times kappa) <= D $ 与 $ d(P_X, kappa compose P_X) <= P $。
]

任意满足两项约束的核都给出 $R(D, P)$ 的上界；反过来，在标准 Borel 非空目标空间上，$R(D, P)$ 等于对所有第一边缘为 $P_X$ 且满足两项约束的联合概率测度取互信息的下确界，也可写成先对满足 $d(P_X, P_Y) <= P$ 的目标分布 $P_Y$ 取下确界、再对 $P_X$ 与 $P_Y$ 的耦合取下确界的两层形式。函数 $R(D, P)$ 关于 $D$ 单调不增；当 $d(P_X, nu)$ 关于 $nu$ 凸时，它关于 $(D, P)$ 联合凸，特别地对平方二次 Wasserstein 距离 $d(mu, nu) = W_2^2(mu, nu)$ 成立。相对熵、互信息与平方 $W_2$ 距离在无限乘积上服从张量化不等式：相互独立的坐标族给出互信息的坐标超可加性，相互独立的信道对则给出精确可加性；在可分实 Hilbert 空间中，沿任一可数标准正交族的坐标平方差之和不超过平方 $W_2$ 距离，取完备标准正交基时等号成立。对称 Bernoulli 源在 Hamming 失真与相对熵感知下，$R(0, 0) = log 2$，而 $R(1/2, 0) = 0$。

#theorem[标量高斯闭式][
设源是方差为 $lambda$ 的单变量高斯分布，失真取平方误差，感知散度取平方二次 Wasserstein 距离。记
$ D_"max"(P; lambda) = lambda + (max(sqrt(lambda) - sqrt(P), 0))^2 $。
则 $R^G(D, P; lambda)$ 在 $D >= D_"max"$ 时为零，在 $D <= 0$ 时为无穷，在 $0 < D <= lambda$ 且 $sqrt(lambda) - sqrt(lambda - D) <= sqrt(P)$ 时等于 $frac(1, 2) log(lambda / D)$，其余情形由最优重构方差给出。该值由形如 $cal(N)(m_X + a (x - m_X), v_0)$ 的仿射高斯核达到，最优重构方差在上述第二个区域内为 $lambda - D$，否则为 $(max(sqrt(lambda) - sqrt(P), 0))^2$。闭式关于 $(D, P)$ 联合单调不增，在正失真区域连续，在整个象限上下半连续。
]

信息瓶颈以表示 $T$ 与目标 $Y$ 的互信息为收益，以表示与输入 $X$ 的互信息为代价，目标泛函为 $cal(L)_"IB" = I_P(T; Y) - beta^(-1) I_P(X; T)$。以 2 为底的散度 $D_"KL,2"(p parallel q)$ 非负且正定，并可由测度论相对熵除以 $log 2$ 得到；互信息与条件互信息同样非负，且关于两个变量对称。

#lemma[边信息链式法则][
$ I_P(X; T, S) = I_P(X; T) + I_P(X; S mid T) = I_P(X; S) + I_P(X; T mid S) $。
特别地，增加边信息不会减少关于 $X$ 的互信息，且当 $I_P(X; S mid T) > 0$ 时增益严格；对第二个变量作任意可测后处理不增加条件互信息。
]

#proof[由条件互信息的非负性与互信息的链式法则直接相加得到；数据处理不等式是对复合核应用条件互信息的非负性。]

对 $N = n + 1$ 个特征 $X_0, dots, X_n$，留一法协同度为 $I_P(X; Y) - frac(1, N) sum_i I_P(X_(-i); Y)$，单个特征时恒为零，两个特征时等于联合互信息超出各部分之和的量；和与整体基线为 $I_P(X; Y) - sum_i I_P(X_i; Y)$，两者之差有显式表达。广义信息瓶颈目标在 $Z = Y$、$Q = Z$、$H_P(Z mid X) = 0$ 且相应马尔可夫条件成立时支配信息瓶颈目标，对确定性目标 $Y = f compose X$ 尤其如此；$beta = infinity$ 时惩罚项消失，目标退化为 $I_P(Z; Y)$。另一方面，对有限字母表有 $I_P(Z; Y) <= H_P(Y)$，取等当且仅当 $H_P(Y mid Z) = 0$，当且仅当存在确定性函数 $g$ 使 $Y = g compose Z$ 几乎处处成立；沿 $Y arrow.l.r.double X arrow.l.r.double Z$ 马尔可夫链，此时 $Z$ 是 $Y$ 关于 $X$ 的充分统计量。对随机编码核取上确界，总有 $sup_kappa I(Z; Y) <= H(Y)$，取等当且仅当存在马尔可夫核达到该值。

#theorem[隐私漏斗][
沿马尔可夫链 $S -> X -> Y$，对任意先验与隐私机制有 $I(S; Y) <= I(S; X)$，在 $S$ 与 $X$ 独立的乘积先验下还不超过保留的数据效用 $I(X; Y)$；与输入无关的常数机制给出零泄漏。定义
$ P(D) = inf_(kappa : integral d(X, Y) dif P_(X, Y) <= D) I(S; Y) $，
则 $P(D)$ 非负、关于 $D$ 单调不增且凸；当 $S = X$ 时它退化为香农率失真函数。离散情形下，泄漏与效用关于机制的凸混合均为凸。
]

设 $E$ 是 $n$ 维实内积空间，$L subset E$ 是满离散格。可测映射 $Q : E -> E$ 称为 $L$ 的格量化器，若 $Q x in L$ 且对任意 $y in L$ 有 $Q(x + y) = Q x + y$。判决域 $Omega(Q) = Q^(-1)(\{0\})$ 是 $L$ 的加法基本域，其体积等于 $L$ 的余体积。均方量化误差 $E(Q)$、归一化二阶矩 $G(Q) = E(Q) / (n op("vol")(Omega(Q))^(2/n))$ 与相关矩阵 $R(Q)_(i j)$ 满足 $op("tr") R(Q) = E(Q)$，且 $R(Q)$ 正定。若还有 $norm(x - Q x) <= norm(x - y)$ 对一切 $y in L$ 成立，则称 $Q$ 为最小距离量化器，此时 $Omega(Q)$ 与 Voronoi 胞腔 $cal(V)(L)$ 几乎处处相等，且 $integral_(cal(V)(L)) x dif x = 0$。

#theorem[Voronoi 最优性与 Voronoi 码][
Voronoi 量化器的二阶矩最优：对任意格量化器有 $E_infinity(Q_0) <= E_infinity(Q)$，对最小距离量化器有 $E(L) <= E(Q)$ 与 $G(L) <= G(Q)$；若存在正测度子集严格更靠近某个非零格点，则不等式严格。右乘可逆矩阵 $A$ 把 $L$ 的量化器变为 $L A$ 的量化器 $y arrow.r Q(y A^(-1)) A$，并有 $R(tilde(Q)) = A^top R(Q) A$ 与 $E(tilde(Q)) = op("tr")(A A^top R(Q))$；对 $a > 0$ 有 $E(a L) = a^2 E(L)$ 与 $G(a L) = G(L)$。格 $bb(Z)^n$ 的 Voronoi 胞腔是 $lr(\{ x mid abs(x_i) <= 1/2 \})$，$E(bb(Z)^n) = n / 12$，$G(bb(Z)^n) = 1 / 12$，而坐标取整量化器的归一化二阶矩为 $1 / 3$。嵌套格 Voronoi 码 $A_r = L inter (r Omega(Q))$ 有限，基数为 $r^n$，并与 $L$ 模 $r L$ 的商群自然双射。
]

最后考虑一阶 $Sigma Delta$ 量化。步长为 $delta$ 的 $2K$ 级中升字母表为 $lr(\{ (-K + 1/2 + j) delta mid 0 <= j < 2K \})$，相应的均匀量化器把 $abs(u) <= K delta$ 的输入量化到误差不超过 $delta / 2$。给定排列 $p$，状态与输出由 $u_(k+1) = u_k + x_(p(k)) - q_k$ 与 $q_k = Q(u_k + x_(p(k)))$ 递推；若每个输入满足 $abs(x_i) <= (K - 1/2) delta$，则 $abs(u_k) <= delta / 2$。设 $F_1, dots, F_N$ 是 $d$ 维实内积空间中的 $A$-紧单位范数框架，则 $sum_i lr(chevron.l F_i, x chevron.r) F_i = A x$ 且 $N = A d$。

#theorem[一阶量化误差界][
对重构 $overline(x) = (d / N) sum_k q_k F_(p(k))$，误差 $norm(x - overline(x))$ 由 $delta$ 与框架变差
$ sigma(F, p) = sum_(k=0)^(N-2) norm(F_(p(k)) - F_(p(k+1))) $
控制。对 $d >= 3$，利用反射二进制 Gray 码与 Wang 在单位立方体中的旅行商界，存在排列使
$ sigma(F, p) <= 4 sqrt(d + 3) N^(1 - 1/d) - 4 sqrt(d + 3) $，
从而得到阶为 $O(N^(1 - 1/d))$ 的次优误差界。
]
