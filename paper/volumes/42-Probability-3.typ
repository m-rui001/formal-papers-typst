#import "/paper/lib/preamble.typ": *
#let unit-label = "概率论"
#set document(title: "概率论（3/4）——Probability", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[概率论（3/4）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Probability]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 点过程：强度、分布唯一性与 Gibbs 测度

设 $(Omega, cal(F), P)$ 为带滤流的概率空间。半直线上的随机测度 $M$ 称为有序计数测度，若它几乎必然在 $(0, infinity)$ 上取整数值、是简单的（每点质量不超过 $1$），并在每个有界区间上有限。记其第 $k$ 个正跳点为 $tau_k$，累计计数为 $N_t = M((0, t])$。有序性使有限跳点严格递增，且 $M$ 在正半轴上等于这些跳点处 Dirac 质量之和。

#definition[随机强度][设 $r_t >= 0$ 且局部可积，$Lambda_t = integral_0^t r_s dif s$ 关于滤流适应，而 $N - Lambda$ 为鞅，则称 $r$ 为 $N$ 的随机强度，$Lambda$ 为其补偿子。]

强度在补偿子唯一的意义下确定。对非齐次 Poisson 随机测度，计数减去均值测度的积分是鞅，其平方减去同一积分也是鞅；在其自然滤流下，确定的常强度就是它的随机强度。

#theorem[Watanabe 刻画][设 $N$ 适应且几乎必然具有单调、右连续的单位跳路径，$r$ 确定、非负、局部可积，而 $N_t - integral_0^t r_s dif s$ 为鞅，则 $N$ 的增量独立于过去，且 $N_t - N_s$ 服从均值为 $integral_s^t r_u dif u$ 的 Poisson 分布；反之，具有这种独立增量与 Poisson 分布的计数过程满足上述鞅性质。]

#proof[对每个复数 $theta$，指数过程 $exp(i theta N_t - (e^{i theta} - 1) integral_0^t r_s dif s)$ 是鞅，取条件期望即知条件特征函数只依赖均值；反向对同一指数过程逐个 $theta$ 验证鞅性质。]

若强度由历史决定，同一论证给出条件存活公式：给定到时刻 $s$ 的历史，下一个跳点超过 $t$ 的条件概率为 $exp(- integral_s^t r_u dif u)$。

#theorem[到达间隔的分布唯一性][若两个有序计数过程分别定义在各自的带滤流概率空间上，且随机强度都由历史决定，则它们的跳点序列同分布，因而限制在 $(0, infinity)$ 上的随机测度同分布。]

#proof[由条件存活公式对跳点序列归纳。]

应用于线性 Hawkes 过程，其历史强度为基线率的正部加上各既往跳点处激发核正部之和，于是非齐次与齐次线性 Hawkes 过程的随机测度、积分强度以及中心化并归一化后的积分强度都同分布。简单性假设不可省：去掉简单性而保留整数值性、局部有限性与同一强度，唯一性即失效。

指数过程 $Z_t = exp(-a N_t + (1 - e^{-a}) Lambda_t)$ 在有界阶段上由二进分割与控制收敛成为真鞅，局部化后为局部鞅，无界情形下则为正超鞅。

#theorem[指数尾界][设 $a > 0$ 使 $Z$ 为超鞅，$0 < epsilon < 1$，$s <= t$。则对任意 $cal(F)_s$-可测事件 $G$ 与 $v >= 0$，
$ P(G inter {N_t - N_s <= (1 - epsilon) v} inter {v <= Lambda_t - Lambda_s}) <= P(G) exp(- epsilon^2 v / 2). $
]

取 $a = -log(1 - epsilon)$ 即得最优的二次速率。单位跳假设是尖锐的：把单个指数跳加倍后，适应性、补偿子的连续性与鞅性质都保持，指数过程的相应结论却失效。

设 $S$ 为正常度量 Borel 空间，$nu$ 局部有限且无原子，$phi(x, y)$ 为对称配对势，取值于 $[0, infinity]$，硬核情形取 $infinity$。给定活度 $z$ 与逆温度 $beta$，窗口内的总能量是内部对能量与边界相互作用能量之和，Boltzmann 权即其指数衰减；单点剥离与嵌套窗口分解是配分函数计算的基础。概率测度 $P$ 称为连续统 Gibbs 测度，如果它在每个有界可测窗口上的边缘由相应的有限体积 Gibbs 核给出。

#theorem[DLR 与 GNZ 的等价及存在性][在上述假设下，$P$ 是连续统 Gibbs 测度当且仅当它满足 Georgii–Nguyen–Zessin 方程
$ integral sum_(x in omega) F(x, omega without x) dif P = z integral integral F(x, omega) exp(- beta sum_(y in omega) phi(x, y)) dif nu(x) dif P(omega). $
若 Mayer 函数 $1 - exp(- beta phi)$ 可积（例如势有有限程），则至少存在一个这样的测度。]

#proof[有限体积核满足嵌套窗口的一致性，且由单点剥离得到有限体积的 GNZ 方程，取极限即得正向结论；反向由同一恒等式与可测逼近恢复窗口边缘。存在性则由配置空间上受控的集合型序列紧性得到。]

Mayer 可积性是尖锐的：在无限质量空间上取恒为无穷的势，不存在 Gibbs 测度；而实直线上距离小于 $1$ 时取无穷的硬核势则存在 Gibbs 测度。

行列式点过程由相关核刻画。设 $K$ 是关于 $mu$ 的 Hermite 再生核，即 $K(x, y) = overline(K(y, x))$ 且 $integral K(x, z) K(z, y) dif mu(z) = K(x, y)$；概率测度称为行列式点过程，如果它的 $n$ 点相关函数是 $det(K(x_i, x_j))$。平移不变的 Fourier 投影核 $K_A(x, y) = cal(F)(1_A)(x - y)$ 是典型例子。

#theorem[线性统计量的二阶矩][设 $K$ 为 Hermite 再生核且对角线局部可积。则对有界可测、紧支集的 $f$，
$ bb(E) lr([ sum_(x in omega) f(x) ]) = integral f(x) K(x, x) dif mu(x), quad "Var" lr(( sum_(x in omega) f(x) )) = integral f(x)^2 K(x, x) dif mu(x) - integral integral f(x) f(y) abs(K(x, y))^2 dif mu(x) dif mu(y). $
]

#proof[由相关函数的行列式展开，取 $n=1,2$ 阶矩。]

最后考虑可料被积函数。配置空间上的左极限历史定义为 $cal(H)_(u-) = union.big_(r < u) cal(H)_r$；被积函数 $U(p, mu)$ 称为可料的，若它联合可测，且对每个 $p = (t, theta)$，截面 $mu arrow.r U(p, mu)$ 关于 $cal(H)_(t-)$ 可测。左极限历史随时间单调，包含严格过去的历史并被当前历史控制，因此可料泛函只通过过去的窗口族依赖配置，在加入现在或未来时刻的点时保持不变。对强度为 $Lambda$ 的 Poisson 随机测度与平方可积的可料被积函数，补偿 Poisson 积分满足等距 $bb(E) lr([ (integral U dif tilde(N))^2 ]) = integral U(p, N)^2 dif (Lambda times.o P)$；对有界可料散度，其加一点差分关于 $cal(H)_(t-)$ 的条件期望等于 $U$ 本身，这正是条件 Malliavin 导数的恒等式。

== 局部有限点配置、行列式点过程与 Hawkes–Oakes 簇

设 $S$ 为赋有有界结构的空间。称 $omega subset.eq S$ 局部有限，如果它与每个有界集 $Lambda$ 的交都有限；这一性质对有限并、删去任意点集、限制到子集以及窗口拼接都封闭。配置 $omega$ 的计数测度为 $mu_omega = sum_(x in omega) delta_x$，它在可测集 $A$ 上取 $omega inter A$ 的基数，非负函数关于它的积分化为对 $omega$ 的求和。点配置空间上的 σ-代数由有界可测窗口上的局部计数生成；在具有可测开集的伪度量空间中，它与由所有可测集上的计数生成的 σ-代数相同，也等于沿 $omega mapsto mu_omega$ 拉回的 Giry σ-代数。在适当的度量 Borel 空间上，局部有限、取整数值且单点质量不超过 $1$ 的测度与点配置一一对应。

设 $iota$ 为有限基集。对实对称矩阵 $K$ 与 $T subset.eq iota$，记 $K_T$ 为相应的主子阵。

#definition[有限行列式点过程][称 $iota$ 的子集上的概率测度 $mu$ 为以 $K$ 为边缘核的行列式点过程，如果 $K$ 与 $1 - K$ 均半正定，且对每个 $T subset.eq iota$ 有 $mu(lr(\{ S | T subset.eq S \})) = op("det") K_T$。]

若 $V$ 的列正交，则以 $V V^T$ 的 $|kappa|$ 阶主子式为权的投影行列式点过程是边缘核为 $V V^T$ 的行列式点过程；若 $L$ 半正定，则以 $op("det") L_S / op("det")(1 + L)$ 为权的 $L$-系综的边缘核为 $L (1 + L)^(-1)$。固定大小 $k$ 的行列式点过程是 $L$-系综在基数为 $k$ 的子集上的条件分布，而矩阵 $A$ 的体积抽样正是 $L = A^T A$ 的固定大小情形。

#theorem[包含边缘、唯一性与 Schur 补条件化][边缘核为 $K$ 的行列式点过程存在且唯一。若 $S_0 subset.eq iota$ 且 $op("det") K_(S_0) != 0$，则条件于 $lr(\{ S | S_0 subset.eq S \})$ 的分布等于边缘核为 Schur 补 $K / S_0 = K - K_(dot, S_0) K_(S_0, S_0)^(-1) K_(S_0, dot)$ 的行列式点过程。]

#proof[存在性由 Cauchy–Binet 恒等式给出的归一化与主子式分解得到，唯一性由有限测度在子集格上的向上 Möbius 反演得到。Schur 补情形利用不交并上主子式的分解，把条件分布仍写成行列式形式。]

设 $G$ 为可测加法群。测度的空间平移定义为沿 $y mapsto y - x$ 的推前，带标情形只平移空间坐标。随机测度 $N$ 称为平稳的，如果对每个 $x$ 都有 $omega mapsto "shift"_x (N omega)$ 与 $N$ 同分布。记 $lambda$ 为其强度测度。给定有界可测窗口 $B$ 与 Haar 测度 $mu_G$，Matthes–Mecke Palm 测度是把 $omega$ 映为“限制到 $B$ 后再对其中每个原子平移”的测度的推前，并按 $(mu_G B)^(-1)$ 归一化。

#theorem[平稳强度测度的 Haar 比例性与 Palm 公式][设 $G$ 为局部紧第二可数阿贝尔群，$N$ 为平稳随机测度。则 $lambda$ 等于 $mu_G$ 的常数倍，即比值 $lambda(B) / mu_G(B)$ 与非退化窗口 $B$ 的选取无关。进一步，Matthes–Mecke Palm 测度与窗口无关，记为 $Q$，且对非负可测 $f$ 有
$ E lr(( integral_G f(x, "shift"_x (N omega)) dif N(x) )) = integral_G integral f(x, N') dif Q(N') dif mu_G(x). $
特别地，强度为 $c dot.o mu_G$ 的 Poisson 随机测度的 Palm 测度等于在其配置上添加 $delta_0$ 所得的 Poisson 律。]

#proof[强度测度的平移不变性来自平稳性，比例性是局部紧群上平移不变测度的唯一性。窗口无关性由覆盖截断下的积分公式与平移不变性得到，Slivnyak 情形则由 Poisson 过程的独立分散性直接算出。]

现在取可测非负的 $phi$，子代到达强度为 $[0, infinity)$ 上以 $phi$ 为密度的测度。对每个 Ulam–Harris 字独立取一个以此为强度的 Poisson 过程，所得乘积律记为 $Q_phi$；节点的出生时刻由根的 $0$ 及父节点出生时刻加上第 $i$ 个子代到达时刻递归给出。

#definition[簇测度与积分簇激励][记 $N_omega$ 为簇树 $omega$ 中全部有限出生时刻构成的点测度，其总质量为簇大小。对 $A >= 0$ 定义积分簇激励
$ I_phi(A)(omega) = integral_0^A lr(( integral_0^(A - r) phi(y) dif y )) dif N_omega(r). $]

#theorem[次临界簇的矩与激励的 Laplace 变换][设 $m = integral_0^infinity phi(t) dif t < 1$。则在 $Q_phi$ 下簇大小几乎必然有限、属于 $L^3$，且均值为 $1 / (1 - m)$。记 $L_theta(A) = E_(Q_phi) lr([ exp(- theta I_phi(A)) ])$，则对 $theta >= 0$ 与 $A >= 0$ 有
$ L_theta(A) = exp lr(( - integral_0^A phi(y) (theta + 1 - L_theta(A - y)) dif y )), $
并且 $f_theta(t) = - log L_theta(T - t)$ 满足反向非线性 Volterra 方程
$ f_theta(t) = integral_t^T phi(s - t) (theta + 1 - exp(- f_theta(s))) dif s. $]

#proof[子树彼此独立同分布，且与根的子代过程独立，簇测度与激励都有一阶分支分解。矩由分支递推与 $m < 1$ 的可和性得到；Laplace 变换则对根的子代 Poisson 过程使用指数公式，并把每个子树平移到其出生时刻。]

最后设移民强度为 $mu$ 的移民-簇 Poisson 律为 $P_(mu, phi)$，其叠加点测度的积分强度为移民贡献与各簇激励之和。

#corollary[积分强度的高斯逼近][在次临界条件下，对任意 $mu in L^1((0, T])$，积分强度在 $P_(mu, phi)$ 下与某个正态变量的 $1$-Wasserstein 距离被一个由 $mu$、$phi$ 与 $T$ 显式给出的量控制；$mu$ 为常数时该界更为具体。借助 Laplace 变换在 $[0, infinity)$ 上对有限测度的唯一决定性以及二进网格上的鞅变换逼近，同一结论可转移到任意有序线性 Hawkes 过程的积分强度。]

#proof[积分强度的 Laplace 变换有闭式表达，二阶矩满足由 $phi$ 的预解式给出的 Volterra 方程，二者给出逼近所需的矩界；转移一步只需证明两种积分强度同分布。]

== 可能性测度、Maslov 代价与参数期望

设 $Omega$ 为样本空间，其子集称为事件。

#definition[可能性测度与共轭必然性][设 $P$ 是 $Omega$ 上的实值集合函数，满足 $P(emptyset) = 0$、$P(Omega) = 1$ 以及 $P(A union B) = max(P(A), P(B))$，则称 $P$ 为初等可能性测度。与之共轭的必然性函数定义为 $N(A) = 1 - P(A^c)$。]

共轭必然性对有限交取极小，并满足 $min(N(A), N(A^c)) = 0$；反之 $1 - N(A^c) = P(A)$，故二者互相确定，相应性质对同构与原像拉回封闭。与此对照，有限可加概率只在不交事件上要求可加，并满足容斥恒等式 $P(A union B) + P(A inter B) = P(A) + P(B)$；若对一切事件都要求 $P(A union B) = P(A) + P(B)$，则满足 $P(emptyset) = 0$ 与 $P(Omega) = 1$ 的集合函数不存在。

给定剖面 $L : Omega -> bb(R)$，由 $P_L(A) = op("sup")_(omega in A) L(omega)$ 定义的集函数对任意指标族完全可取极大，即 $P_L(union.big_i A_i) = op("sup")_i P_L(A_i)$。非负、有上界且 $op("sup")_omega L(omega) = 1$ 的剖面称为点可能性分布。在有限样本空间上，可能性测度与点可能性分布一一对应，对应由单点值 $L(omega) = P(lr(\{ omega \}))$ 给出。该对应在无限空间上失效：在 $bb(N)$ 上令 $P(A)$ 在 $A$ 无限时取 $1$、有限时取 $0$，所得测度不满足可数极大性，也不能由任何实值或扩展非负实值剖面生成。

#theorem[Maslov 对数变换与热带半域][负对数变换把正实数 $r$ 送到 $-log r$，并约定非正数送到 $+infinity$；它给出非负实数与 $bb(R) union lr(\{ +infinity \})$ 之间的反序同构，在乘法形式下把 $(bb(R)_(>= 0), max, times)$ 同构于极小热带半域，把 $(bb(R)_(>= 0), min, times)$ 同构于极大热带半域，二者由热带取负相容。在扩展非负实数上，把 $0$ 送到 $+infinity$、把 $+infinity$ 送到 $-infinity$ 的双侧变换给出与扩展实数完全格的反序同构，并把任意上确界变为任意下确界。]

完全可能性测度 $"Pos"$ 取值于 $[0, 1]$，满足 $"Pos"(emptyset) = 0$、$"Pos"(Omega) = 1$，并对任意子集族取上确界：$"Pos"(union.big_(A in cal(A)) A) = op("sup")_(A in cal(A)) "Pos"(A)$；完全必然性测度则对任意交集取下确界。归一化的单位区间值隶属函数 $mu$ 诱导完全可能性测度，其在 $A$ 上的值为 $op("sup")_(omega in A) mu(omega)$；若对一切 $A subset.eq bb(R)$ 有 $"Pos"(xi^(-1)(A)) = op("sup")_(r in A) mu(r)$，则称 $mu$ 为模糊变量 $xi$ 的可能性分布。

#theorem[对偶性与参数测度][取补给出完全可能性测度与完全必然性测度之间的双射：$"Nec"(A) = 1 - "Pos"(A^c)$，其逆为 $"Pos"(A) = 1 - "Nec"(A^c)$。对参数 $lambda$ 令 $m_lambda(A) = lambda "Pos"(A) + (1 - lambda) "Nec"(A)$；取 $lambda = 1/2$ 即得可信性测度 $"Cred"(A) = ("Pos"(A) + "Nec"(A)) / 2$。]

#definition[上确界积分与可能性推前][对剖面 $L : X -> bb(R)_(>= 0)$ 与被积函数 $f$，Shilkret–Maslov 上确界积分定义为 $S_L(f) = op("sup")_(x in X) f(x) L(x)$。对映射 $T : X -> Y$，可能性推前定义为 $(T star_p L)(t) = op("sup")_(x in T^(-1)(lr(\{ t \}))) L(x)$。]

上确界积分关于被积函数单调、对非负标量齐次、对取极大线性，并对任意指标族完全线性；取示性函数时它恢复上确界集函数。推前与原像交换，即 $P_(T star_p L)(B) = P_L(T^(-1)(B))$，并满足变量替换公式 $S_(T star_p L)(g) = S_L(g(T(x)))$ 与复合的函子性；实值版本及其变体同样成立。Maslov 变换把这一演算翻译为代价的下确界演算：集合代价为 $c(A) = op("inf")_(x in A) c(x)$，推前代价由纤维上的下确界给出，Bellman 恒等式断言 $op("inf")_t (h(t) + (T star_c c)(t)) = op("inf")_x (h(T(x)) + c(x))$。对有界非负剖面，负对数把上确界集函数、推前与上确界积分精确地变为相应的下确界代价；归一化条件等价于代价函数非负且下确界为零。

模糊变量 $xi_1, xi_2$ 称为可能性独立的，若对任意 $A, B subset.eq bb(R)$ 有 $"Pos"(xi_1^(-1)(A) inter xi_2^(-1)(B)) = min("Pos"(xi_1^(-1)(A)), "Pos"(xi_2^(-1)(B)))$；对指标族则要求在任意非空有限子族上，相应交集的可能性等于各边缘的极小。独立性在逐坐标变换、取负与有限和下保持，且任一变量与常值变量独立。在有限非空乘积空间上，以各坐标隶属函数的极小为联合隶属函数即得非交互乘积可能性测度，其坐标投影以原隶属函数为边缘并相互独立。

设 $m_lambda$ 由 $"Pos"$ 诱导，模糊变量 $xi$ 的参数期望为
$ E_lambda(xi) = integral_(-infinity)^0 (m_lambda(lr(\{ omega | r <= xi(omega) \})) - 1) dif r + integral_0^(infinity) m_lambda(lr(\{ omega | r <= xi(omega) \})) dif r $
其中两端的积分均有限。$E_(1/2)$ 与可信性期望一致；$E_lambda$ 关于 $lambda$ 与 $xi$ 单调，有界支撑时化为区间积分，并在 $xi$ 为正时严格为正。

#theorem[参数期望的分解与线性性][设 $xi$ 在 $lambda = 0$ 与 $lambda = 1$ 处均可积，则对 $lambda in [0, 1]$ 有 $E_lambda(xi) = lambda E_1(xi) + (1 - lambda) E_0(xi)$，且 $E_1(xi) = integral_0^1 u_xi(alpha) dif alpha$，其中 $u_xi(alpha) = op("sup") lr(\{ r | alpha <= "Pos"(lr(\{ omega | r <= xi(omega) \})) \})$ 是上层分位函数。若 $xi_1, xi_2$ 可能性独立，则 $u_(xi_1 + xi_2) = u_(xi_1) + u_(xi_2)$，从而 $E_lambda(xi_1 + xi_2) = E_lambda(xi_1) + E_lambda(xi_2)$；对相互独立族上逐坐标函数的有限和同样成立。此外 $E_lambda(xi + c) = E_lambda(xi) + c$，$E_lambda(-xi) = -E_(1 - lambda)(xi)$，且当 $alpha >= 0$ 时 $E_lambda(alpha xi) = alpha E_lambda(xi)$。]

高斯型剖面给出一个可算的实例：给定均值 $mu$ 与正定协方差矩阵 $S$，$L(x) = exp(-frac((x - mu)^"T" S^(-1) (x - mu), 2))$ 是归一化的点可能性分布，其 Maslov 代价正是该二次型。沿满射线性映射 $A$ 的推前仍是高斯型，均值为 $A mu$、协方差为 $A S A^"T"$；纤维 $lr(\{ x | A x = t \})$ 上使代价极小的点有闭式 $hat(x)(t) = mu + S A^"T" (A S A^"T")^(-1) (t - A mu)$。

#example[梯形模糊变量及其倒数][设 $D = (r_1, r_2, r_3, r_4)$，$r_1 <= r_2 <= r_3 <= r_4$，$lambda in [0, 1]$，则 $E_lambda(D) = (1 - lambda) frac(r_1 + r_2, 2) + lambda frac(r_3 + r_4, 2)$，特别地可信性期望为 $(r_1 + r_2 + r_3 + r_4) / 4$。若 $0 < r_1$，则 $1 / D$ 可积；非退化时 $E_lambda(1 / D) = frac(lambda, r_2 - r_1) log frac(r_2, r_1) + frac(1 - lambda, r_4 - r_3) log frac(r_4, r_3)$，并有精确下界 $1 / r_4 <= E_lambda(1 / D)$，且该值随 $lambda$ 严格递增。]

三角、区间与清晰情形均作为退化情形包含在内；逐坐标在 $r_1 / 2$ 处截断的变量保持原有梯形分布，并在乘积可能性测度下相互独立。

== 概率度量与概率质量函数

#definition[距离分布函数][设 $f : [0, infinity] -> [0, 1]$ 单调，满足 $f(0) = 0$、$f(infinity) = 1$，且对每个 $0 < x < infinity$ 有 $f(x) = sup_(t < x) f(t)$。这样的 $f$ 称为距离分布函数，其全体记为 $Delta^+$。]

左上确界恒等式恰好刻画了 $(0, infinity)$ 上的左连续性，因此可由边界值与单调性直接构造距离分布函数。逐点序使 $Delta^+$ 成为完备格。其典型族有三类：单位阶跃函数 $epsilon_r$ 在 $r$ 之后由 $0$ 跳到 $1$，映射 $r |-> epsilon_r$ 是 $[0, infinity]$ 到 $Delta^+$ 的反序嵌入，并把任意上确界送到下确界；内部常值函数 $V_p$ 在 $(0, infinity)$ 上恒取 $p$，$p |-> V_p$ 保序并保持任意上确界；分段线性斜坡函数由 $0$ 线性升至 $p$ 后保持常值。此外，由严格下水平集的上确界可定义 $f$ 的左连续拟逆 $y |-> sup_(f(t) < y) t$。

在 $Delta^+$ 上，令 $d_L(f, g)$ 为所有 $h in (0, 1]$ 的下确界，使得对一切实数 $x < 1 / h$ 同时有 $f(x) <= g(x + h) + h$ 与 $g(x) <= f(x + h) + h$。

#theorem[Sibley 度量的收敛刻画][按 $d_L$ 收敛等价于在极限函数的每个内部连续点处逐点收敛。映射 $p |-> V_p$ 是等距嵌入，$r |-> epsilon_r$ 是闭拓扑嵌入。]

三角模是 $[0, 1]$ 上以 $1$ 为单位元、单调、可交换且可结合的二元运算；三角余模是 $[0, infinity]$ 上以 $0$ 为单位元的同类运算。映射 $x |-> - ln x$（约定 $0 |-> infinity$）给出 $[0, 1]$ 与 $[0, infinity]$ 之间的反序同胚，并诱导对偶 $T^*(x, y) = - ln (T(e^(-x), e^(-y)))$：$T$ 是三角模当且仅当 $T^*$ 是三角余模，联合连续性亦相互对应。由此得到最大值、加法、Łukasiewicz 与 drastic 等标准余模，且一切余模满足普遍界 $max(x, y) <= L(x, y) <= L_D(x, y)$。

#theorem[上确界卷积][设 $T$ 为左连续三角模，$L$ 为满足严格单调条件 LCS 的连续三角余模。则 $tau_(T, L)(f, g)(x) = sup_(L(u, v) = x) T(f(u), g(v))$ 是 $Delta^+$ 上的三角函数；若 $T$ 也连续，则它在 $d_L$ 下联合连续。反之，若该卷积由 $Delta^+$ 上的联合连续运算实现，则 $T$ 必连续。]

连续运算的幂等元集是闭集。对 $x$ 令 $a_x$ 与 $b_x$ 分别为不超过 $x$ 的幂等元之上确界与不小于 $x$ 的幂等元之下确界。若 $x, y$ 不落在同一开补区间 $(a_x, b_x)$ 内，则 $L(x, y) = max(x, y)$。

#theorem[Ling–Mostert–Shields 分类][设 $L$ 为连续三角余模，$x$ 为其非幂等元。限制在 $[a_x, b_x]$ 上的有序幺半群同构于 $([0, infinity], +)$ 或 Łukasiewicz 余模。特别地，$L$ 是 Archimedean 的当且仅当其幂等元只有 $0$ 与 $infinity$，此时任意正元的迭代幂趋于 $infinity$。连续三角模有相应的对偶陈述。]

#definition[有限概率分布][设 $X$ 为有限集。函数 $p : X -> bb(R)$ 称为概率分布，若对每个 $x$ 有 $p(x) >= 0$，且 $sum_(x in X) p(x) = 1$。]

概率分布恰为 $X$ 上标准单纯形的权向量，并与 $X$ 上的概率质量函数典范地一一对应；有限支撑的概率测度、实标准单纯形与有限支撑的质量函数三者彼此典范等价。Dirac 点质量、二元先验 $(p, 1 - p)$ 与均匀分布是其特例。令 $d_"TV"(p, q) = frac(1, 2) sum_(x in X) abs(p(x) - q(x))$，则总变差距离满足 Scheffé 恒等式与变分刻画 $d_"TV"(p, q) = max_B abs(p(B) - q(B))$，最大值可在基数不超过 $abs(X) / 2$ 的事件上取到；它对确定性推前与 Markov 核收缩，并满足对 Kullback–Leibler 散度的 Pinsker 不等式。把 $p$ 舍入到 $1 / N$ 网格所得的 $hat(p)_N$ 仍是概率分布，逐点误差不超过 $1 / N$，且 $d_"TV"(p, hat(p)_N) <= abs(X) / (2 N)$。经验分布中替换单个样本点，至多改变 $1 / t$ 的事件概率与总变差距离。

在线性序集 $alpha$ 上，独立抽取 $X tilde p$ 与 $Y tilde q$ 时记 $W(p, q) = P(X < Y)$。当 $p, q$ 支撑有限时它有按面值求和的精确公式，并等于乘积测度下事件 $lr(\{ (x, y) | x < y \})$ 的概率。均匀骰子由非空有限面值集给出，其胜率是严格有序的面对数除以两边数之积。称 $n$ 元组 $(A_0, dots, A_(n-1))$ 为平衡非传递的，若所有循环相邻胜率 $W(A_i, A_(i+1))$ 相等且大于 $1 / 2$。

#theorem[Bogdanov–Komisarski 上界][设 $n >= 3$。任意 $n$ 元组中至少有一个循环相邻胜率不超过 $1 - frac(1, 4 (cos(pi / (n + 2)))^2)$，故平衡 $n$ 元组的公共胜率不超过此界。该界严格递增且恒小于 $3 / 4$；在 $n >= 3$ 时它为有理数当且仅当 $n = 4$。当 $1 <= n <= 2$ 时不存在非传递元组。]

#theorem[水塘抽样][对 $m$ 个元素作单遍扫描并维护大小为 $k$ 的水塘（Waterman 算法 R），所得 $k$ 元子集在全部 $binom(m, k)$ 个子集上均匀分布，每个元素的入选概率恰为 $k / m$，并且与均匀随机排列取前 $k$ 个元素所得的分布相同。]

设 $mu$ 是 $nu$ 的 $gamma$-子分布，即逐点质量不超过 $nu$ 而剩余的失败质量不超过 $gamma$；这等价于存在支撑在对角线与失败符号上的耦合。独立重试 $r$ 次并取首次成功，失败概率至多 $gamma^r$，各点成功概率至多 $(1 - gamma)^(-1) nu(a)$。有限乘积分布由各坐标权重相乘给出，其边缘即原分布；独立指示和满足乘法型 Chernoff 界，例如 $P(X >= (1 + delta) mu) <= exp(- mu delta^2 / (2 + delta))$；对坐标单调的函数成立有限乘积 FKG 不等式。多类型 Galton–Watson 过程的后代生成算子把单位立方体映入自身，灭绝概率向量是其最小不动点，全一向量是最大不动点；纯死亡情形下该算子恒为 $1$，纯存活情形下它为恒等而灭绝概率为 $0$。

== 随机过程的正则性、谱表示与极限

设 $(Omega, cal(F), mu)$ 为有限测度空间，$(cal(G)_n)$ 为 $cal(F)$ 的递降子 $sigma$-代数序列，并记 $cal(G)_infinity = inter.big_n cal(G)_n$。

#theorem[条件期望的向下收敛][对实 Banach 空间 $E$、$1 <= p < infinity$ 与 $f in L^p(mu; E)$，条件期望 $mu[f | cal(G)_n]$ 在 $L^p(mu; E)$ 中收敛于 $mu[f | cal(G)_infinity]$；当 $f$ Bochner 可积时，还有 $integral norm(mu[f | cal(G)_n] - mu[f | cal(G)_infinity]) dif mu -> 0$。]

证明用反向鞅收敛定理、收缩性与稠密性。若 $cal(G)_infinity$ 是 $mu$-平凡的，则极限为常数，概率测度情形下等于 $integral f dif mu$。两个有限测度限制到各 $cal(G)_n$ 所得的全变差距离，也向下收敛到限制在 $cal(G)_infinity$ 上的全变差距离。

实核 $K : T times T -> bb(R)$ 称为协方差核，如果对任意 $x_1, dots, x_m in T$，矩阵 $(K(x_i, x_j))_(i,j)$ 半正定。秩一核 $g(x)g(y)$、有限和、逐点可和的级数与沿滤子的逐点极限都仍是协方差核，而 $-g(x)g(y)$ 在 $g$ 非零时不是。

#definition[Laplace 混合协方差][设 $mu$ 是集中在 $[0, infinity)$ 上的有限测度。令 $c(tau) = c_infinity + integral_0^infinity e^(-a tau) dif mu(a)$，$r(tau) = integral_0^infinity a e^(-a tau) dif mu(a)$，分别称为平稳协方差函数与伴随的弛豫响应函数。]

对 $tau > 0$ 有涨落耗散关系 $r(tau) = -c'(tau)$。若 $mu$ 几乎处处满足 $a >= iota > 0$，则 $c(tau) - c_infinity$ 以 $e^(-iota tau)$ 的速率衰减；若一阶矩有限，则 $c$ 是 Lipschitz 的。核 $(s,t) mapsto c(abs(t-s))$ 是 $bb(R)$ 上的协方差核；谱测度取 $delta_0$ 时 $c$ 为常数，说明严格谱隙不可省。

分数布朗运动族的核同样由积分表示获得。令 $C_(H K)(s,t) = t^(2 H K) + s^(2 H K) - (t^(2H) + s^(2H))^K$，则 $0 < K <= 1$ 时它是 $bb(R)_(>=0)$ 上的协方差核，$C_(H 1)$ 恒为零而 $C_(1 2)$ 不是。

#theorem[三分数布朗运动的存在与光滑性][设 $0 < H <= 1$，$0 < K < 1$，则存在几乎必然连续、在每个紧区间上局部 Hölder 的三分数布朗运动；若只假定 $0 < H$ 与 $0 < K < 1$，则任一三分数布朗运动的样本轨道在 $(0, infinity)$ 上几乎必然为 $C^2$。]

#proof[半正定性来自表示 $C_(H K)(s,t) = integral_0^infinity (1 - e^(-u s^(2H)))(1 - e^(-u t^(2H))) u^(-(1+K)) dif u$；连续修正由下述准则得到，轨道可微性则把过程与其两个形式导数耦合成三维 Gauss 射流后逐分量应用同一准则。]

更高阶的情形由递推给出：$n$ 阶分数布朗运动的核由 $abs(t-s)^(2H)$ 减去 $n$ 项二项式修正构成，并满足把 $(n+1, H)$ 化为 $(n, H-1)$ 的二重积分递推。当 $n - 1 < H < n$ 时该核半正定，且存在样本轨道几乎必然为 $C^(n-1)$ 的过程；在 $(H, n) = (3/2, 1)$ 处半正定性失效。

#theorem[Kolmogorov–Chentsov 连续修正定理][设 $X$ 为取值于完备度量空间 $E$ 的过程，且存在 $p > 0$、$q > 1$、$M >= 0$ 使 $integral d(X_s, X_t)^p dif P <= M abs(t-s)^q$。则 $X$ 有几乎必然连续的修正；对每个 $0 < gamma < (q-1)/p$ 与 $T > 0$，该修正在 $[0, T]$ 上几乎必然是 $gamma$-Hölder 的。]

思路是二进链：相邻二进增量最大值的 $p$ 阶矩有显式上界，阈值 $2^(-gamma n)$ 处的尾概率级数可和，由 Borel–Cantelli 引理得到链的一致收敛与局部 Hölder 界。临界指数 $q = 1$ 失效：单位跳跃过程 $J_t(omega) = 1_(omega <= t)$ 满足 $q = 1$ 的条件，却没有几乎必然连续的修正。若指标集是 $d$ 维实赋范空间的紧子集，则条件改为 $q > d$ 与 $0 < gamma < (q-d)/p$，此时 Hölder 半范与上确界位移的 $p$ 阶矩都有显式界，并给出分布的紧性；$q = d$ 时两界均不成立。

两个过程互为修改，是指对每个时刻二者几乎必然相等。在可数指标集上，修改与不可区分等价；指标集可分、目标空间为 Hausdorff 且样本轨道几乎必然连续或右连续时仍然等价。互为修改的过程的有限维分布相同，且不需要底测度有限。对角尖峰过程 $X_t(omega) = 1_(omega = t)$ 是零过程的修改，却与零过程不同，说明可数性或轨道正则性不可省去。

随机时间 $tau$ 称为因果的，如果事件 $tau(omega) <= t$ 只依赖于轨道在 $lr(\{ s | s <= t \})$ 上的取值。在各纤维非空的预序指标集上，$tau$ 是停时，当且仅当各水平集可测且 $tau$ 因果；一步前瞻时间的水平集全可测却不因果，因而不是停时。

轨道的可微性可以用可数的有理差商刻画：在开区间上，连续函数满足一阶有理差商的一致 Cauchy 条件即为 $C^1$，同时满足一阶与二阶条件即为 $C^2$。相应事件可测，故具有相同路径分布的两个过程中，一个几乎必然为 $C^1$ 时另一个也如此。

谱表示从正交散射测度开始：它由线性等距的随机积分 $I : L^2(mu; bb(C)) -> L^2(Omega, P; bb(C))$ 给出，不交可测集的像互相正交，协方差为 $mu(Delta_1 inter Delta_2)$；稠密张成族与相同的 Gram 内积唯一确定这样的测度。

#theorem[Cramér–Rozanov 谱表示][设 $eta = (eta_u (n))$ 是 $q$ 维宽平稳复序列，相关矩阵 $R(tau)$ 的 $(u,v)$ 元为 $integral eta_u (tau) overline(eta_v (0)) dif P$。则 $R$ 是正定核，且存在集中在 $[0, 2 pi)$ 上的有限控制测度 $mu_u$ 与正交散射测度 $Phi_u$，使 $integral e^(i omega n) dif Phi_u (omega) = eta_u (n)$ 几乎处处成立；对任意可测集 $Delta_1, Delta_2$ 有 $integral Phi_u (Delta_1) overline(Phi_v (Delta_2)) dif P = F_(u v)(Delta_1 inter Delta_2)$，其中 $F_(u v)$ 是由 $eta_u plus.minus eta_v$ 的 Herglotz 测度极化得到的交叉谱分布。]

其依据是 Herglotz 定理与三角多项式的稠密性。

最后，在可数离散空间上，沿任意滤子的弱收敛等价于各单点质量的逐点收敛；在序列空间 $bb(N) -> alpha$ 上，它等价于有限前缀柱事件的概率收敛。边缘分布的收敛不够：交替公平硬币路径的律在每个时刻都是同一 Bernoulli 分布，却不弱收敛于任何概率测度。Ryll–Nardzewski 定理则断言：独立复系数幂级数的收敛半径几乎必然为 $1$ 时，若它以正概率不以单位圆为自然边界，则系数的随机性退化。

== 排队系统的忙期、平稳分布与信息年龄

单服务台先到先服务队列的解析理论以生灭过程为起点。纯灭过程在状态 $j$ 的期望停留时间为 $1 / (j mu)$，从 $N$ 清空到 $K$ 的期望时间为 $sum_(j=K+1)^N 1 / (j mu)$。对 $M/M/1$ 队列，单个顾客引发的忙期在 $lambda < mu$ 时平均长 $1 / (mu - lambda)$，否则为无穷；这一结论由首步更新不等式的最小非负解刻画，并推广到 $bb(Z)$ 上状态相依的生灭过程。

#theorem[Reich 表示][
设 $W_0 = w_0$，$W_(n+1) = max(0, W_n + S_n - A_n)$，其中 $S_n$ 与 $A_n$ 分别为服务时间与到达间隔。则
$ W_n = max_(0 <= k <= n) lr(( bb(1)_(k = 0) w_0 + sum_(j=k)^(n-1) (S_j - A_j) )) . $
]
#proof[对 $n$ 归纳，把递推式中的极大值与已得的部分和合并即可。]

同一步递推给出服务器的空闲时间，满足工作量守恒与互补性 $W_(n+1) I_(n+1) = 0$。由此得到关于初值、服务时间与到达间隔的单调性、稳定性与次可加性。

在独立同分布且均值为负的增量驱动下，等待时间依分布收敛到平稳分布，任意非负初值在有限时间内被遗忘，平稳平均等待时间由 Spitzer 级数给出。若增量平方可积，则平稳平均等待时间不超过 $frac(rho, 1 - rho) frac(c_a^2 + c_s^2, 2) L$。零击中时刻把链分成独立同分布的再生循环，Kac 公式给出循环长度均值与平稳概率的关系，且循环长度的二阶矩一致有界。

#theorem[忙期的 Takács 变换][
设服务时间分布 $mu_S$ 支于 $[0, infinity)$，到达率为 $lambda$，且 $rho = lambda integral u dif mu_S < 1$。则忙期的 Laplace–Stieltjes 变换 $B^*(s)$（$s > 0$）是方程
$ x = phi_S (s + lambda (1 - x)) $
在 $[0, 1]$ 上的唯一解，其中 $phi_S$ 为 $mu_S$ 的 Laplace–Stieltjes 变换；忙期均值等于 $(integral u dif mu_S) / (1 - rho)$。
]
#proof[对忙期作首步分解并应用 Wald 恒等式即得变换方程，唯一性来自 $phi_S$ 的严格单调性。]

平稳逗留时间的变换分解为等待时间变换与服务时间变换的乘积。特别地，亚临界 $M/M/1$ 队列的平稳逗留时间恰为参数 $mu - lambda$ 的指数分布。

#theorem[Little 定律的分布形式][
设到达率为 $lambda$ 的泊松到达先到先服务队列处于平稳，$X$ 为平稳队长，$T$ 为顾客的逗留时间。则对 $z in [0, 1]$，
$ bb(E)[z^X] = integral exp(- lambda (1 - z) T) dif P, $
即 $X$ 是以 $lambda T$ 为均值的混合泊松变量；特别地 $bb(E)[X] = lambda bb(E)[T]$。
]
#proof[用更新计数表示队长并对泊松到达取条件即得母函数恒等式，比较一阶导数得均值公式。]

样本轨道方面，若所有顾客都在观察窗 $[0, T]$ 内到达并离开，则时间平均队长等于经验到达率与经验平均逗留时间之积，一般情形须加上边界修正；无穷时域的 Stidham 定理与到达平均的 PASTA 形式给出同样的极限。独立性假设不可去：存在耦合使队长恒为 $1$，其母函数为 $z$，而上述右端为 $1 / (2 - z)$。

#definition[信息年龄][
设更新包在时刻 $t_k$ 生成、在时刻 $d_k$ 交付，且 $t_k <= d_k$、两列均单调。时刻 $tau$ 的信息年龄是最近一次已交付更新的年龄，其在 $[0, T]$ 上的累积信息年龄为 $integral_0^T Delta(tau) dif tau$；后者非负、不超过 $T^2 / 2$，并关于 $T$ 单调不减。
]

#theorem[平稳平均信息年龄][
先到先服务 $M/M/1$ 队列的平稳平均信息年龄为
$ Delta(lambda, mu) = mu^{-1} lr(( 1 + mu / lambda + lambda^2 / (mu (mu - lambda)) )) . $
归一化形式 $Delta_1(rho) = (rho^3 - rho^2 + 1) / (rho (1 - rho))$ 在 $(0, 1)$ 上严格凸且恒大于 $2$，其唯一极小点 $rho^*$ 是四次多项式 $rho^4 - 2 rho^3 + rho^2 - 2 rho + 1$ 在 $(0, 1)$ 内的唯一根，满足 $531 / 1000 < rho^* < 532 / 1000$。
]
#proof[把累积年龄按更新间隔分解为梯形面积，利用平稳逗留时间与到达间隔的独立性求期望即得闭式；导数的符号给出严格凸性与唯一极小点。]

无缓冲 $M/M/1/1$ 队列有相应的闭式，离散的 $"Ber/Geo/1/1"$ 更新系统则有联合平稳分布、闭式平均年龄与 Cesàro 强大数定律；更一般地，若梯形面积的期望恒定、终端二阶矩一致有界且尾部受指数控制，则期望时间平均信息年龄收敛到该常数。有限缓冲 $M/M/1/n_0$ 队列中进入顾客的逗留时间是若干 Erlang 分布的有限混合，其风险率单调递增。

#theorem[矩阵几何平稳分布][
设 $Q$ 为不可约的有限层块三对角连续时间 Markov 生成元，对角、上、下块分别记为 $Q_1, Q_0, Q_2$。则 $Q$ 有 UL 型分解 $Q = (I - R_U) U_D (I - G_L)$，$R$ 测度满足二次矩阵方程 $Q_0 (k) + R_k Q_1 (k+1) + R_k R_(k+1) Q_2 (k+1) = 0$，平稳分布逐层满足 $pi_(m+1) = pi_m R_m$，其中 $pi_0$ 是第 $0$ 层删失生成元 $U_0$ 的平稳向量。该平稳分布严格正且唯一。
]
#proof[由 $M$ 矩阵的可达性判据，$(-U_(k+1))$ 可逆且其逆逐元非负；逐层代入分解即得二次方程与平稳性，唯一性由不可约性给出。]

其余模型按同一方式处理。$J$ 相位亚指数服务队列的速率矩阵有 Sherman–Morrison 闭式，Neuts 迭代逐元单调收敛到它，全局平衡分布存在当且仅当 $lambda sum_j mu_j^{-1} < 1$。状态相依的离散时间生灭链以逐步比值的乘积为唯一平稳分布且可逆；$M/M/infinity$ 队列的 Mehler 核以均值 $lambda / mu$ 的泊松分布为可逆平稳分布；有限容量双端易腐匹配队列有唯一严格正的平稳分布；状态相依的 $M_n/G/1/S$ 队列的空队列概率关于到达率与容量均反单调；带批量唤醒的 $M/D/1$ 嵌入链在亚临界时正再生，平稳母函数满足泛函方程。

== 排队系统的平稳律与矩阵几何结构

设 $mu_Z$ 为 $bb(R)$ 上的概率测度。单服务台队列的等待时间由 Lindley 递推 $X_(j+1) = max(0, X_j + Z_j)$ 给出，其一步转移核为 $K_(mu_Z)(x, A) = mu_Z(lr(\{ z | max(0, x + z) in A \}))$。若增量均值为负，则随机游走几乎必然趋于 $-infinity$，全时上确界 $M_infinity = sup_(n >= 0) S_n$ 几乎必然有限。

#definition[平稳 Lindley 律][
  设 $integral z dif mu_Z (z) < 0$。称 $M_infinity$ 在 $mu_Z$ 下的分布 $pi_L$ 为该 Lindley 过程的平稳律。
]

#theorem[Loynes 定理][
  在上述负漂移条件下，$pi_L$ 是 $K_(mu_Z)$ 的不变概率测度，且 $K_(mu_Z)$ 的任一不变概率测度都等于 $pi_L$；此外 $pi_L(lr(\{0\})) > 0$。
]
#proof[
  负漂移保证 $M_infinity$ 有限且可测；两侧随机游走的平移不变性给出不变性。唯一性由耦合得到：两个平稳初值在同一增量序列驱动下，其差单调收缩到零。
]

对于到达率为 $lambda > 0$、服务时间独立同分布且分布为 $mu_S$ 的 $M/G/1$ 队列，增量分布是 $S - A$ 的分布，其中 $A$ 服从参数为 $lambda$ 的指数分布。记交通强度 $rho = lambda integral s dif mu_S (s)$，服务时间的 Laplace–Stieltjes 变换为 $phi_S (theta) = integral e^(- theta s) dif mu_S (s)$。

#theorem[Pollaczek–Khinchine 公式][
  设 $rho < 1$ 且服务时间非负。平稳等待时间分布 $pi_W$ 的 Laplace–Stieltjes 变换为 $ phi_W (theta) = frac((1 - rho) theta, theta - lambda (1 - phi_S (theta))) $，服务器空闲的概率为 $pi_W(lr(\{0\})) = 1 - rho$。若二阶矩有限，则平均等待时间为 $ frac(lambda integral s^2 dif mu_S (s), 2(1 - rho)) $，平均响应时间在此基础上再加 $integral s dif mu_S (s)$。
]
#proof[
  由 Loynes 定理得到 $pi_W$ 的存在与唯一性；计算指数吸收核即得函数方程，令 $theta -> 0$ 定出 $0$ 处的质量，再对变换求导得到均值公式。
]

服务时间为指数分布时，$pi_W$ 是 $0$ 处质量 $1 - lambda/mu$ 与参数 $mu - lambda$ 的指数分布的混合，其指数矩恰在 $t < mu - lambda$ 时可积；定长服务给出的平均等待时间是同均值指数服务情形的一半。

设 $Phi$ 为有限相位空间，$(B, A_0, A_1, A_2)$ 是状态空间 $bb(N) times Phi$ 上齐次连续时间拟生灭过程的块三对角生成元。Neuts 率矩阵 $R$ 是二次矩阵方程 $A_0 + R A_1 + R^2 A_2 = 0$ 的最小非负解；与之对偶的首达矩阵 $G$ 满足 $A_2 + A_1 G + A_0 G^2 = 0$，二者由 $G = W A_2$、$R = A_0 W$ 互相转换，其中 $W$ 是删失生成元的逆。

#theorem[矩阵几何平衡与谱收缩][
  设 $A_0 + A_1 + A_2$ 为块不可约生成元，且层漂移严格为负。则迭代 $R_0 = 0$、$R_(n+1) = (A_0 + R_n^2 A_2)(-A_1)^(-1)$ 逐元单调收敛到 $R$，且 $op("sp")(R) < 1$。对任意行向量 $alpha_0$，$alpha(n, j) = (alpha_0 R^n)_j$ 给出精确的全局平衡解 $sum_x alpha(x) Q(x, y) = 0$。
]
#proof[
  $-A_1$ 是非奇异 $M$ 矩阵，故迭代逐元非负且单调；负漂移给出 Foster–Lyapunov 压缩界，从而迭代有界并收敛。代入二次方程验证平衡方程，谱半径结论由压缩界得到。
]

在无限缓冲的 $M/"Hypo"/1$ 队列中，平稳层向量形如 $(1 - rho)(R^(n+1) e_0)$，总质量为 $1$，全局平衡解在归一化后唯一，层质量呈几何衰减 $eta_"lvl"(n + 1) <= p^n eta_"lvl"(1)$。

上述结论都有对应的确定性样本路径形式。对到达时刻 $A_k$ 与离开时刻 $D_k$，记 $N_A (tau) = op("card") lr(\{ k | A_k <= tau \})$、$L(tau) = op("card") lr(\{ k | A_k < tau <= D_k \})$、$W_k = D_k - A_k$。

#theorem[样本路径 Little 定律][
  设成本 $f_k (tau)$ 在窗口 $A_k < tau <= A_k + W_k$ 之外为零，且 $W_k / A_k -> 0$。若 $N_A (tau) / tau -> r$ 且 $G_f (k) = sum_j f_k (j) -> G$，则 $ frac(1, tau) sum_(j=1)^tau H_f (j) -> r G $，其中 $H_f (tau) = sum_k f_k (tau)$ 是瞬时系统成本。取 $f_k$ 为逗留窗口的指示函数，便得到 $L = lambda W$。
]
#proof[
  在有限时段内交换顾客与时刻的求和次序；窗口支撑条件 $W_k / A_k -> 0$ 使边界项相对于 $tau$ 可忽略。
]

其余模型是同一结构的具体化。记 $pi_b (n) = b^n / n! e^(-b)$ 为泊松质量函数，二项–泊松卷积核 $H_k (a, b, n) = sum_(j=0)^n binom(k, j) a^j (1 - a)^(k - j) pi_b (n - j)$ 以平均到达为 $c(1 - a)$ 的泊松测度为可逆测度，因而也为其不变测度。分时 Bernoulli 单服务台队列的 $k$ 步队长漂移夹在 $k(p - q)$ 的两侧，在 $p < q$ 时具有可逆的平稳分布。$M/D/1$ 的 $M$ 阈值启动与多重休假模型在离开时刻的平稳母函数分解为经典 $M/D/1$ 因子与休假因子，平均队长分别增加 $(M - 1)/2$ 与 $alpha/2$。谱半径小于 $1$ 的次随机路由矩阵，其预解式 $(I - P^T)^(-1)$ 逐元非负，并给出有效漂移的正性判据与重交通尺度极限。泊松驱动的马尔可夫服务网络在全局 Lipschitz 强度下逐跳存在且不爆炸，其缩放序列满足泛函强大数定律，极限是自治常微分方程的全局解。状态相依的 $M_n/G/1$ 队列用指数倾斜的剩余服务测度给出条件剩余服务时间分布的递归。不可观测 $M/M/1$ 队列的策略加入均衡由对称截止 $mu (v - p) / (lambda (v - p) + 1)$ 刻画，单一定价的最优收益率为 $mu (sqrt(1 + lambda v) - 1)^2 / lambda$。

== 连续时间信息年龄与随机流体过程

设数据包依次在时刻 $t_1, t_2, dots$ 生成，并在时刻 $d_1, d_2, dots$ 送达。在任一时刻，已经送达的最新数据包决定了此刻信息的新旧程度。

#definition[连续时间信息年龄][记 $k(tau) = op("sup") lr(\{ k in bb(N) | d_k <= tau \})$，即在时刻 $tau$ 或之前送达的最后一个数据包的指标，其生成时刻为 $t_(k(tau))$。时刻 $tau$ 的瞬时信息年龄定义为 $A(tau) = tau - t_(k(tau))$。第 $k$ 个年龄梯形的面积定义为 $S_k = frac(1, 2) (d_k - t_(k-1))^2 - frac(1, 2) (d_k - t_k)^2$，并约定 $S_0 = 0$。]

若送达时刻单调递增，则 $d_k <= tau < d_(k+1)$ 时有 $k(tau) = k$，于是在区间 $[d_(k-1), d_k)$ 上年龄按 $A(tau) = tau - t_(k-1)$ 线性增长，并在送达时刻回落到系统时间 $d_k - t_k$。梯形面积可按生成间隔与系统时间分解为
$ S_k = (t_k - t_(k-1))(d_k - t_k) + frac(1, 2) (t_k - t_(k-1))^2. $

#theorem[累积信息年龄的梯形分解][对任意 $n >= 1$，积分 $integral_0^(d_n) A(tau) dif tau$ 等于 $sum_(k=1)^n S_k$ 加上末端三角形面积、减去初始悬垂三角形面积。因此时间平均信息年龄由梯形面积的平均值与首尾两项修正给出。]

#proof[在每个送达区间上年龄是斜率为 $1$ 的线性函数，其积分正是梯形面积；相邻区间在端点处的三角形相互抵消，只留下首尾两项。]

下面转向由马尔可夫调制的流体过程。相位空间分成三类：正速率相位 $cal(S)_+$、负速率相位 $cal(S)_-$ 与零速率相位 $cal(S)_0$。

#definition[随机流体轨道][设速率函数 $r$ 在 $cal(S)_+$ 上为正、在 $cal(S)_-$ 上为负、在 $cal(S)_0$ 上为零。给定初值 $z >= 0$ 与右连续的相位轨道 $phi$，令
$ tilde(X)(t) = z + integral_0^t r(phi(u)) dif u, quad underline(X)(t) = op("inf")_(u in [0, t]) tilde(X)(u). $
流体水平定义为 $X(t) = tilde(X)(t) - op("min")(0, underline(X)(t))$，即在无界轨道上作零反射。]

#theorem[反射的极小性与右导数][过程 $X$ 是保持非负且增量受控于 $tilde(X)$ 的最小过程：若 $Y(0) >= z$、$Y$ 非负且 $Y$ 的增量不小于 $tilde(X)$ 的增量，则对一切 $t >= 0$ 有 $X(t) <= Y(t)$。若 $phi$ 在 $[t, t + delta)$ 上恒等于 $i$，则 $X$ 在 $t$ 处的右导数等于 $r(i)$；内部情形与边界情形由同一公式统一给出。]

#proof[反射只在下确界下降时起作用，故 $X$ 的增量不超过 $tilde(X)$ 的增量；对 $Y$ 作同样的下界比较即得极小性。常相位区间上积分是线性的，右导数随之得出。]

相位过程本身可用一致化离散时间链描述。取 $q$ 不小于生成元 $T$ 的对角元的绝对值，则 $P_q = I + q^(-1) T$ 是行随机矩阵，并给出相位轨道空间上的马尔可夫路径律；有限测度 $nu$ 在该链下不变，当且仅当 $nu^top T = 0$。矩阵指数 $op("exp")(t T)$ 可按元素展开为以 $P_q$ 的幂为项的 Poisson 级数。平稳平均漂移为 $mu(r, nu) = sum_(i in cal(S)) r(i) nu(i)$，它刻画流体的长期趋势。

生成元按三个相位块分成九块，并可重组为非正相位方块、活跃相位方块等分块形式。交换正负相位的对合给出符号反转矩阵，从而把正速率与负速率两种情形互相转化。

#lemma[零速率预解式][令 $q = 1 + sum_(k in cal(S)_0)(-T_(00)(k, k))$，$B = T_(00) + q I_0$。若 $op("Re")(s) > 0$，则 $s I_0 - T_(00)$ 可逆，且
$ (s I_0 - T_(00))^(-1) = sum_(n=0)^infinity (q + s)^(-(n+1)) B^n, $
并有逐元素的模长控制 $abs(((s I_0 - T_(00))^(-1))_(k l)) <= ((op("Re")(s) I_0 - T_(00))^(-1))_(k l)$。]

#proof[矩阵 $B$ 非负，且 $q$ 的取法保证级数在右半平面上按元素绝对收敛，其与 $s I_0 - T_(00)$ 的乘积逐项相消；模长控制由级数的逐项比较得到。]

#definition[流体生成元块与 Riccati 方程][设 $C_+ = op("diag")(c_+)$，$abs(C_-) = op("diag")(abs(c_-))$。以零速率预解式作 Schur 补，定义
$ Q_(++)(s) = C_+^(-1) (T_(++) - s I + T_(+0) (s I_0 - T_(00))^(-1) T_(0+)), $
$ Q_(-+)(s) = abs(C_-)^(-1) (T_(-+) + T_(-0) (s I_0 - T_(00))^(-1) T_(0+)), $
另外两块及其在实参数下的形式类似定义。一个 $cal(S)_+ times cal(S)_-$ 复矩阵 $Psi$ 称为流体 Riccati 方程的解，若
$ Q_(+-)(s) + Q_(++)(s) Psi + Psi Q_(--)(s) + Psi Q_(-+)(s) Psi = 0; $
对偶方程相应地由 $cal(S)_- times cal(S)_+$ 矩阵给出。]

这些块是 Metzler 矩阵，并满足相应的行和缺陷性质，符号反转把两族 Riccati 方程互相转化。最简单的例子是两相位开关模型：$T(a, b) = mat(delim: "(", -a, a; b, -b)$，其平稳权重为 $(b/(a+b), a/(a+b))$；对参数 $(3, 2, 1)$，矩阵 $Psi = (1/2)$ 是相应 Riccati 方程的显式解。

== 随机指派问题与 Mézard–Parisi 空腔方程

设 $iota$ 为有限指标集，$w : iota times iota -> bb(R)$ 为权函数。完全二部图上的每个完美匹配由一个双射 $sigma in frak(S)_iota$ 给出。

#definition[匹配代价与最小指派代价][
称 $C_w(sigma) = sum_(i in iota) w(i, sigma(i))$ 为双射 $sigma$ 所对应完美匹配的总权；称
$ c(w) = op("min")_(sigma in frak(S)_iota) C_w(sigma) $
为 $w$ 的最小指派代价。
]

记 $cal(B)_iota$ 为 $iota times iota$ 上双随机矩阵全体所成的 Birkhoff 多面体。

#theorem[Birkhoff–von Neumann 松弛与弱对偶][
$ c(w) = op("inf")_(M in cal(B)_iota) sum_(i, j in iota) w(i, j) M_(i, j) $，并且该下确界可由某个双随机矩阵取到。又若势函数 $u, v : iota -> bb(R)$ 满足 $u(i) + v(j) <= w(i, j)$ 对一切 $i, j in iota$ 成立，则 $c(w) >= sum_i u(i) + sum_j v(j)$。
]

#proof[
置换矩阵是双随机矩阵的极点，其凸包恰为 $cal(B)_iota$。线性函数在紧多面体上取到最小值，而它在极点上的最小值就是 $c(w)$。弱对偶不等式只需把 $u(i) + v(j) <= w(i, j)$ 逐项乘以 $M_(i, j)$ 并利用行和、列和均为 $1$。
]

特别地，任何双随机矩阵给出的随机化匹配，其期望代价都不小于 $c(w)$；当权函数本身来自随机阵列时，这给出最小指派代价的一个下界。

现设 $(Omega, P)$ 为概率空间，$X_(i, j) : Omega -> bb(R)$ 为一族随机变量。若它们的共同分布 $mu$ 是支撑在 $[0, infinity)$ 上的概率测度，且诸 $X_(i, j)$ 相互独立，则称 $(X_(i, j))$ 为以 $mu$ 为共同分布的独立同分布非负阵列。

#theorem[尾偏差概率的典范化][
设 $mu$ 为 $bb(R)$ 上的概率测度，$mu^(iota times iota)$ 为坐标空间 $iota times iota -> bb(R)$ 上的乘积测度。若 $(X_(i, j))$ 是以 $mu$ 为共同分布的独立同分布非负阵列，则它将 $P$ 推前为 $mu^(iota times iota)$；特别地，重新标度后的最小指派代价的尾偏差概率在 $(Omega, P)$ 上与在典范乘积空间上相等。
]

#proof[
独立同分布性正是乘积测度的刻画，故推前测度由各坐标的分布唯一确定；尾偏差概率只依赖于联合分布。
]

称支撑在 $[0, infinity)$ 上的概率测度 $mu$ 具有指数为 $d > 0$ 的幂律下尾，若
$ op("lim")_(x -> 0^+) mu((-infinity, x]) / x^d = 1 $。
形状参数为 $d$ 的单位尺度 Weibull 分布具有指数 $d$ 的幂律下尾；单位速率指数分布与 $(0, 1]$ 上的均匀分布都具有指数 $1$ 的幂律下尾。下尾指数刻画了权值在零附近的疏密：$d$ 越小，小权值出现的机会越大，最优匹配越倾向于选取许多很小的边。它也正是空腔方程中核函数 $y -> d (x + y)^(d - 1)$ 的来源。

对 $d, lambda in bb(R)$ 与 $f : bb(R) -> bb(R)$，定义截断空腔算子
$ (T_(d, lambda) f)(x) = op("exp")(-integral_(-x)^lambda (d (x + y)^(d - 1) f(y))_+ dif y) $
与全直线空腔算子
$ (T_d f)(x) = op("exp")(-integral_(-x)^infinity (d (x + y)^(d - 1) f(y))_+ dif y) $，
其中积分发散时约定算子取值为 $0$。在 $[-lambda, lambda]$ 上几乎处处强可测、取值于 $[0, 1]$ 且满足 $f(x) = (T_(d, lambda) f)(x)$ 的函数称为截断空腔解；取值于 $[0, 1]$ 且在全直线上满足 $f(x) = (T_d f)(x)$ 的函数称为全直线空腔解。在 $d = 1$、$lambda = frac(2, 3) op("log") 2$ 时，光滑的 logistic 剖面 $x -> frac(3, 2) / (1 + op("exp")(3 x / 2))$ 是截断空腔方程的解；在 $d = 1$ 时，$x -> (1 + op("exp") x)^(-1)$ 是全直线空腔方程的解。

#theorem[全直线空腔解的尾部衰减与熵][
设 $d >= 1$，$f$ 为全直线空腔方程的解。则对一切 $x >= 0$，
$ f(x) <= op("exp")(-(d f(0) / 2^d) x^d) $，
特别地 $op("lim")_(x -> +infinity) f(x) = 0$；并且 $x -> -f(x) op("log") f(x)$ 在 $bb(R)$ 上可积，故熵泛函
$ cal(E)(f) = d integral_(bb(R)) (-f(x) op("log") f(x)) dif x $
有定义。
]

#proof[
在不动点方程中用 $f <= 1$ 估计核并作迭代，可得关于 $x^d$ 的指数型上界，右端随 $x$ 增大而趋于零，由此得到边界极限与可积性；可积性亦可由解的取值范围与尾部估计直接推出。
]

对截断空腔解，函数 $x -> -f(x) op("log") f(x)$ 在 $[-lambda, lambda]$ 上同样自动可积，相应的截断熵为 $d integral_(-lambda)^lambda (-f(x) op("log") f(x)) dif x$。

#example[$d = 1$ 的显式解][
取 $d = 1$，则 $f(x) = (1 + op("exp") x)^(-1)$ 是全直线空腔解。由 $f(0) = 1 / 2$ 与尾部估计，它满足 $f(x) <= op("exp")(-x / 4)$，因而其熵泛函有限。
]

== 随机矩阵：分布、行列式恒等式与范数估计

#definition[复高斯矩阵系综][设 $Sigma$ 为 $K times K$ 半正定复矩阵，$m$ 为 $M times K$ 复矩阵。称随机矩阵 $X$ 服从复矩阵正态分布 $op("CN")(m, I_M times.o Sigma)$，若其共轭行相互独立，且第 $r$ 个共轭行服从均值 $overline(m)_r$、协方差 $Sigma$ 的正常复高斯分布；$m = 0$、$Sigma = 1$ 时称为标准复高斯矩阵。实高斯矩阵系综则由各元素独立同分布于标准正态分布的矩阵给出。]

标准复高斯矩阵在左乘酉矩阵、右乘等距矩阵、转置与按行分块下保持不变；右乘矩阵 $R$ 把协方差 $Sigma$ 变为 $R^* Sigma R$，向量化把它送到协方差为 $I_M times.o Sigma$ 的复高斯向量，正交投影的像相互独立。这些性质及其对实高斯矩阵的对应版本是下面矩计算的出发点。

#lemma[复高斯的四阶矩与二次型][设 $z$ 服从协方差为 $C$ 的中心化正常复高斯分布。则
$ bb(E)[overline(z)_a z_b overline(z)_c z_d] = C_(b a) C_(d c) + C_(d a) C_(b c), quad bb(E)[z_a z_b z_c z_d] = 0, $
奇数个共轭的混合四阶矩同样为零；对任意矩阵 $A$，
$ bb(E)[z^* A z] = op("tr")(C A), quad bb(E)[abs(z^* A z)^2] = op("tr")(C A C A^*) + abs(op("tr")(C A))^2. $]

#proof[先对实高斯线性泛函证明四点 Isserlis–Wick 恒等式，再把复坐标写成实部与虚部的实线性组合；二次型的公式由四阶恒等式对 $A$ 的元素求和得到。]

#theorem[Andréief 恒等式与圆 Morris 积分][设 $mu$ 为 $sigma$-有限测度，函数 $f_1, dots, f_N$ 与 $g_1, dots, g_N$ 使下式两端可积。则
$ 1/(N!) integral product_(i=1)^N dif mu(x_i) det[f_j(x_i)] det[g_j(x_i)] = det lr([ integral f_i g_j dif mu ]). $
取 $mu$ 为圆周上的归一化均匀测度，$f_j(x) = e^{i j x}$，$g_j(x) = e^{-i j x}$，并提出行权 $w(x_i)$，由单位圆上的 Vandermonde 恒等式得到圆 Morris 积分（$gamma = 1$）
$ 1/(N!) integral product_(i=1)^N dif mu(x_i) product_i w(x_i) product_(i<j) abs(e^{i x_i} - e^{i x_j})^2 = det lr([ integral w(t) e^{i (j-k) t} dif mu(t) ]). $]

#proof[把两个行列式按置换展开，交换积分与求和，再用乘积测度的积分公式归并；Vandermonde 恒等式由 $abs(e^{i x_i} - e^{i x_j}) = abs(1 - e^{i(x_j - x_i)})$ 展开得到。]

Keating–Snaith 环面积分是上式在 $ell = 0$ 时的特例。代数方面，$N times N$ 多项式矩阵 $Q^{(N)}(A, B)$ 的行列式有闭式 $det Q^{(N)}(A, B) = product_(j<N) j! product_(t<j) (A + B - 1 + t)$，它对任意交换环与任意 $A, B$ 成立。令 $f_i = g_i = phi_i$ 则得到投影型行列式点过程，其密度为 $1/(N!) (det[phi_i(x_j)])^2$，$r$ 点相关函数由核 $K(s, t) = sum_i phi_i(s) phi_i(t)$ 的 $r$ 阶行列式给出。特别地，$bb(E)[sum_i f(x_i)] = integral f(t) K(t, t) dif mu(t)$；乘法算子 $g$ 在基 $phi_i$ 下的压缩矩阵的特征多项式有只含 $k <= N$ 各项的 Fredholm 展开。

#theorem[对称随机矩阵的算子范数界][设 $X$ 为 $n times n$ 实对称随机矩阵，其无序对元素相互独立、分布对称，且绝对值几乎必然不超过 $K$、方差不超过 $sigma^2$。则对 $n >= 2$，
$ bb(E) norm(X) <= 4 sigma + 32 K sqrt(log n). $
此外对 $0 < epsilon <= 1/2$ 与 $t >= 0$ 有指数尾界，其指数尺度由 $128 (1 + epsilon)^2 \/ log(1 + epsilon)$ 控制。]

#proof[用迹方法：$norm(A)^(2k) <= op("tr")(A^(2k))$，而后者等于闭游走之和。对称矩阵的展开按无序边的重数分组，独立性使期望分解为各边矩的乘积。长度 $2k$、恰经过 $v$ 个顶点的闭偶游走不超过 $n^v 4^(2k) v^(2(k+1-v))$ 个，由此得到偶阶迹矩界，取 $k$ 约为 $log n$ 即得结论。]

零对角、上三角元素独立且有界的对称矩阵可以省去对称化，得到不带额外 $sqrt(log n)$ 因子的多项式尾界；矩形独立中心化有界矩阵有 Achlioptas–McSherry 型中位数界与尾界，并可用于无偏 Poisson 稀疏化的误差估计。矩形 Gram 矩阵迹的高阶枚举则需要二分图闭游走的奇偶性计数。两个常用的比较工具是 Sudakov–Fernique 不等式：若对每对 $i, j$ 有 $sum_a (A_(i a) - A_(j a))^2 <= sum_b (B_(i b) - B_(j b))^2$，则 $bb(E) sup_i sum_a A_(i a) g_a <= bb(E) sup_i sum_b B_(i b) h_b$；以及 Gordon–Chevet 界 $bb(E) norm(S G T) <= norm(S) sqrt(op("tr")(T^* T)) + sqrt(op("tr")(S^* S)) norm(T)$。复高斯乘积系综还满足分部积分与 Poincaré 不等式，Lipschitz 观测量满足次高斯集中。

#theorem[复 Wishart 的 Bartlett 分解与最小特征值尾界][设 $G$ 为 $k times nu$ 标准复高斯矩阵，$k <= nu$。则 $G G^*$ 服从自由度为 $nu$ 的非奇异复 Wishart 分布，其 Cholesky 坐标相互独立：对角元服从根 Gamma 分布，严格下三角元为标准复高斯。若 $nu = k + p$，$p >= 1$，则
$ bb(E)[(G G^*)^(-1)] = 1/(nu - k) I_k, quad bb(P)(lambda_("min")(G G^*) < epsilon) <= lr(( e^2 (k+p)/(p+1)^2 epsilon ))^(p+1), $
并且 $bb(E) norm(G^+)_F^2 = k/p$，$bb(E) norm(G^+)^2 <= e^2 (k+p)/(p(p+1))$。]

#proof[用复 Householder–球极投影图卡对立体角纤维积分，其 Jacobian 为 $abs(op("det")(B - lambda I_m))^2 (1 + sum_j norm(y_j)^2)^(-(m+1))$；再对 Cholesky 坐标用 Stirling 公式与算术—几何平均不等式。]

#proposition[确定性等价的不动点][设 $R_1, dots, R_K$ 与 $S$ 为 $M times M$ 半正定复矩阵，$sigma^2 > 0$，并令
$ T(e) = lr(( 1/M sum_i 1/(1 + e_i) R_i + S + sigma^2 I ))^(-1). $
则映射 $e_i |-> 1/M op("tr")(R_i T(e))$ 有唯一的非负不动点 $e^*$，且 $norm(T(e)) <= sigma^(-2)$；若非负向量 $e$ 满足残差 $norm(e - F(e))_infinity <= epsilon < 1$，且 $e, e^* <= B$，则 $abs(e_i - e_i^*) <= epsilon/(1-epsilon) (1+B)$。]

样本协方差预解式依概率收敛到 $T(e^*)$ 的相应迹，这由复高斯二次型的四阶矩集中与 Borel–Cantelli 引理给出。与之平行，变形 Marchenko–Pastur 测度由主方程 $m(z) = m_B (z - gamma integral u/(1 + u m(z)) dif A(u))$ 在上半平面的唯一解刻画，$gamma = 0$ 时它退化为 $B$；边界 Stieltjes 反演给出 $-i y m_mu(a + i y) -> mu({a})$。在高斯 $beta$ 系综中，密度 $exp(-N beta/4 sum_k x_k^2) product_(i<j) abs(x_i - x_j)^beta$ 在整体平移下满足精确的恒等式，由此得到 Wegner 型估计 $bb(E)[N(I)] <= e^(beta/4) N abs(I) bb(E)[N([a - 1/N, b + 1/N])]$。对扰动广义高斯矩阵，其最大特征值经适当归一化后依分布收敛到软边 $"TW"_2$ 律，且收敛对确定性扰动一致。

== 高斯随机矩阵的范数、奇异值与谱积分

设 $G$ 为 $d times m$ 矩阵，其元素相互独立且均服从标准正态分布，称 $G$ 为标准高斯矩阵。给定实对称的 $k times k$ 矩阵 $A_1, dots, A_N$ 与独立的标准正态变量 $g_1, dots, g_N$，记 $S = sum_(i=1)^N g_i A_i$。对有限维实内积空间 $E$ 中的有界集 $U$，定义

#definition[高斯宽度][
  $ omega(U) = bb(E) lr([ sup_(u in U) chevron.l g, u chevron.r ]), $
  其中 $g$ 服从 $E$ 上的标准高斯分布，空集的高斯宽度取 $0$。
]

高斯宽度在取负、正数倍放大与包含关系下具有相应的对称性、齐次性与单调性，并可由 $sup_(u in U) norm(u)$ 与期望高斯范数的乘积控制。

比较原理是本节的基本工具。设 $X_(i j)$ 与 $Y_(i j)$ 是指标集 $I times J$ 上的中心化高斯族。

#theorem[Gordon 极小极大比较][
  若 $bb(E)[X_(i j)^2] = bb(E)[Y_(i j)^2]$，同一行内的增量满足
  $ bb(E)[(Y_(i j) - Y_(i j'))^2] <= bb(E)[(X_(i j) - X_(i j'))^2] $，
  而不同行之间相反，则
  $ bb(E)[inf_(i in I) sup_(j in J) X_(i j)] <= bb(E)[inf_(i in I) sup_(j in J) Y_(i j)] . $
]
#proof[用光滑函数逼近极小极大示性函数，在两族之间作插值并对插值参数求导；高斯分部积分把导数写成协方差之差，于是由假设得到单调性，再令光滑参数趋于零。]

尾概率形式、对单调函数的积分形式与指数矩形式均由此推出；只有一行或只有一列的特例给出 Slepian 引理，而等方差假设去掉后结论一般不成立。

以 $a_M = bb(E)[norm(h)]$ 记 $bb(R)^M$ 中标准高斯向量 $h$ 的期望范数，则 $a_M >= sqrt(M - 1/2)$。

#theorem[Gordon 逃出网格][
  设 $S$ 为 $bb(R)^n$ 中单位球面的非空子集，$G$ 为 $M times n$ 标准高斯矩阵，$t <= a_M - omega(S)$。则
  $ bb(P)(exists u in S, norm(G u) <= t) <= exp(-(a_M - omega(S) - t)^2 / 2) . $
]
#proof[先用 Gordon 比较把 $inf_(u in S) norm(G u)$ 的期望下界化为 $a_M - omega(S)$，再用高斯 Lipschitz 集中把期望界提升为尾概率界。]

特别地，当 $omega(S) <= a_M$ 时，$"ker" G^T$ 与 $S$ 相交的概率不超过 $exp(-(a_M - omega(S))^2 / 2)$。

#theorem[标准高斯矩阵的奇异值集中][
  设 $1 <= m <= d$，$G$ 为 $d times m$ 标准高斯矩阵，$t >= 0$。则
  $ bb(P)(sigma_"min"(G) < sqrt(d) - sqrt(m) - t " 或 " norm(G) > sqrt(d) + sqrt(m) + t) <= 2 exp(-t^2 / 2) . $
]
把 $G$ 换成 $G / sqrt(m)$ 即得尺度为 $sqrt(d / m) plus.minus 1$ 的相应界。借助单位球面上的 $1/4$-网与对称二次型的极化不等式，同样的方法给出高斯子空间嵌入：线性子空间中的所有向量同时保持平方范数的相对误差不超过 $epsilon$，其概率至少为 $1 - 2 exp(-c epsilon^2 d)$，$c$ 为绝对常数。特别地，列数不超过行数的标准高斯矩阵几乎必然列满秩。

#theorem[高斯矩阵级数的算子范数期望界][
  设 $A_1, dots, A_N$ 为 $k times k$ 实对称矩阵，$S = sum_(i=1)^N g_i A_i$，其中 $g_i$ 独立且服从标准正态分布。则
  $ bb(E)[norm(S)] <= 5 sqrt(norm(sum_(i=1)^N A_i^2)) sqrt(log (max 2 k)) . $
]
#proof[先用高斯分部积分展开偶数次迹矩，得到 $bb(E)[op("tr")(S^(2p))] <= (2p)^p k norm(sum_(i=1)^N A_i^2)^p$；再由 $norm(M)^(2p) <= op("tr")(M^(2p))$ 与 Chebyshev 不等式并优化 $p$。]

方差代理上的平方根不可省略，对数因子也必须修正为 $log(max 2 k)$，否则 $k = 1$ 时界退化为零。

对非齐次对称高斯矩阵 $X_(i j) = b_(i j) g_(i j)$，记 $sigma = max_i sqrt(sum_j b_(i j)^2)$，$sigma_* = max_(i j) abs(b_(i j))$。则 $bb(E)[norm(X)]$ 由 $sigma$ 与 $sigma_* sqrt(log k)$ 控制，且谱范数集中在其期望附近：
$ bb(P)(norm(X) >= bb(E)[norm(X)] + s) <= exp(-s^2 / (4 sigma_*^2)) . $
高斯正交系综的矩阵元素在对角上方差为 $2$、非对角上方差为 $1$，奇数次矩为零，并满足 $bb(E)[norm(W)^(2p)] <= (2 sqrt(M) + 4 sqrt(p))^(2p)$。对标准逆 Wishart 矩阵 $B$，当 $p + 3 < n$ 时有 $bb(E)[B_(i i)^2] = 1 / ((n - p - 1)(n - p - 3))$，不同对角元的协方差与迹的方差也有精确的有理表达式。

谱积分方面，Girko 厄米化把 $m times n$ 矩阵 $A$ 变为分块矩阵 $mat(delim: "(", 0, A; A^*, 0)$。它的特征值关于取负对称，偶次幂的迹为 $2 op("tr")((A A^*)^k)$，且当 $z$ 远离实轴时其 Stieltjes 变换满足 $m(z) = z m_(A^* A)(z^2)$；把经验谱测度沿 $x mapsto x^2$ 推前即得 Gram 矩阵的谱测度。对厄米矩阵，Weyl 积分公式把酉不变观测量在矩阵坐标下的积分化为特征值上的积分，其密度含 Vandermonde 平方 $product_(i<j) (lambda_i - lambda_j)^2$。Haar 分布的正交矩阵的一列，其平方元素服从参数全为 $1/2$ 的 Dirichlet 分布，酉矩阵的对应参数全为 $1$；正交共轭对角矩阵的前 $k$ 阶主子式的期望为 $e_k(d) / binom(n, k)$，其中 $e_k$ 为 $k$ 次初等对称和，Newton 不等式给出 $e_k / binom(n, k)$ 的对数凹性。作为 Dyson 常数项公式的推论，

#example[环面行列式积分][
  对单位圆上的归一化 Haar 测度，
  $ integral_(theta in bb(T)^M) product_(i<j) abs(e^(i theta_j) - e^(i theta_i))^(2k) dif theta = (M k)! / (k!)^M . $
]

== 随机矩阵的二次型、比较与谱渐近

随机矩阵理论中的大量结论归结为对二次型 $chevron.l X, A X chevron.r$ 的精细估计。设 $X_1, dots, X_n$ 是相互独立、中心化、二阶矩同为 $s$ 的随机变量，$B$ 为确定矩阵。把 $chevron.l X, B X chevron.r$ 拆成对角项与非对角项：若各坐标两两正交，则其期望恰为 $s op("tr")(B)$。若各坐标四阶可积且四阶矩有界，则中心化二次型属于 $L^2$，其均方偏差由 $norm(B)^2$ 控制，这给出复值 $L^2$ 型 Hanson–Wright 不等式及其 Frobenius 形式；实对称情形另有精确的四阶矩方差恒等式。若 $M$ 是与 $X$ 独立、几乎必然 Frobenius 有界的随机矩阵，同样的估计对 $chevron.l X, M X chevron.r - s op("tr")(M)$ 成立。取 $M$ 为厄米矩阵 $A$ 的预解式 $(A - z I)^(-1)$，其中 $z$ 的虚部非零，并用 Ward 恒等式把预解式的 Frobenius 范数平方表示为其对角元虚部之和，即得预解式二次型的集中不等式，其中对 $A$ 不需要任何矩或范数假设。

#lemma[二次型迹引理][设维数为 $N_n$ 的随机向量 $X^(n)$ 的坐标相互独立、中心化，且 $bb(E) norm(X_i^(n))^2 = N_n^(-1)$，八阶矩由 $M_8 N_n^(-4)$ 控制；又设 $A_n$ 与 $X^(n)$ 独立，其归一化 Frobenius 四阶矩可和。则 $chevron.l X^(n), A_n X^(n) chevron.r - N_n^(-1) op("tr")(A_n) -> 0$ 几乎必然。]

#proof[对随机矩阵的四阶矩 Hanson–Wright 不等式取四阶矩，再应用 Borel–Cantelli 引理。]

#definition[高斯正交系综][$n$ 阶实对称矩阵 $G$ 称为高斯正交系综矩阵，若其对角线上方的元素相互独立，对角元服从均值为 $0$、方差为 $2$ 的高斯分布，非对角元服从标准正态分布。等价地，$G$ 与 $frac(1, sqrt(2))(R + R^T)$ 同分布，其中 $R$ 的元素为相互独立的标准正态变量。]

#theorem[二次型的精确分布律][对任意 $x in bb(R)^n$，$chevron.l x, G x chevron.r$ 服从方差为 $2 norm(x)^4$ 的中心高斯分布；对任意确定性矩阵 $Q$ 与 $beta in bb(R)$，$chevron.l x, (Q + beta G) x chevron.r$ 服从均值为 $chevron.l x, Q x chevron.r$ 的高斯分布。若 $W$ 服从 Gram 型或非奇异 Wishart 分布，则 $chevron.l x, W x chevron.r$ 服从形状参数为 $p / 2$ 的 Gamma 分布。]

#proof[把二次型按 $G$ 的上三角元素展开为独立高斯变量的线性组合，再用独立高斯和的方差可加性；Wishart 情形把 $W$ 写成高斯矩阵的 Gram 矩阵并作正交对角化。]

高斯过程的比较是另一类基本工具。有限指标集上的 Slepian 引理及其平方正部形式，配合光滑化的对数指数和逼近，可以把极小极大问题化为二次型比较；这种逼近满足与真实极值相差 $alpha^(-1) log abs(I) + beta^(-1) log abs(J)$ 的定量夹逼。

#theorem[有限指标 Slepian 比较][设 $X$、$Y$ 是有限指标集 $I$ 上的中心化高斯过程，逐点方差相同，且对一切 $i != j$ 有 $"Cov"(X_i, X_j) <= "Cov"(Y_i, Y_j)$。则对任意 $t in bb(R)$ 有
$ P(sup_(i in I) X_i > t) <= P(sup_(i in I) Y_i > t) $，
并且 $bb(E)[(op("max")(sup_(i in I) X_i, 0))^2] <= bb(E)[(op("max")(sup_(i in I) Y_i, 0))^2]$。]

#proof[把两个高斯向量写成独立标准正态变量的线性组合，对协方差之差作插值并比较高斯密度；平方正部形式由尾概率不等式对 $t$ 积分得到。]

正交群的 Haar 积分由 Weingarten 演算给出。设 $cal(P)_(2k)$ 为 $2k$ 个点上的完美配对全体；对 $p in cal(P)_(2k)$ 与指标 $i$，令 $delta_p(i)$ 在 $p$ 的每一对点上取值相等时为 $1$、否则为 $0$。对两个配对 $p, q$，令 $ell(p, q)$ 为二者之并所成的交替圈数，并令 Gram 矩阵 $G(p, q) = d^(ell(p, q))$。

#theorem[正交 Haar 积分的 Weingarten 公式][对任意 $d, k$ 与指标 $i, j$，有
$ integral_(O(d)) product_(r=1)^(2k) R_(i_r j_r) dif R = sum_(p, q) delta_p(i) delta_q(j) W(p, q) $，
其中 $W$ 为 $G$ 的 Moore–Penrose 逆；奇数个矩阵元之积的 Haar 积分为零。当 $k <= d$ 时 $G$ 对称正定，$W$ 就是通常的逆矩阵，特别地两个矩阵元之积的积分等于 $d^(-1)$ 或 $0$。]

#proof[配对收缩恒等式给出 $G = Delta^T Delta$，其中 $Delta$ 是配对关联矩阵；$k <= d$ 时 $Delta$ 列满秩，故 $G$ 正定，代入收缩公式即得结论。]

在谱渐近方面，归一化 Wigner 矩阵的经验谱分布收敛于半圆律。证明的骨架是 Pastur 自洽方程的全局稳定性：半圆律的 Stieltjes 变换满足二次自洽方程，其残差由 Herglotz 型估计控制，再配合主元删除的预解式迹微扰界与四阶矩估计。

#theorem[Wigner 半圆律][设归一化 Wigner 矩阵的非对角元相互独立、中心化、方差为 $v$、四阶矩一致有界，对角元相互独立且二阶矩一致有界。则其经验谱分布几乎必然弱收敛于半圆律：对任意有界连续函数 $f$，
$ frac(1, n) sum_(i=1)^n f(lambda_i) -> integral f dif mu_"sc" $
几乎必然成立；其 Stieltjes 变换与半圆律 Stieltjes 变换之差在期望与均方意义下均为 $O((n+1)^(-1/2))$。]

#proof[由自洽方程的残差界与主元删除的迹微扰界作归纳，再用四阶矩估计与 Borel–Cantelli 引理提升为几乎必然收敛；高斯正交系综与高斯酉系综是它的特例。]

同一批方法还给出若干精确积分与集中不等式：有序单纯形上的 De Bruijn 恒等式把行列式积分表示为反对称迭代积分矩阵的 Pfaffian，结合 Laguerre 多项式的正交性可得有序室上 Vandermonde 指数积分的闭式与 Laguerre–Schur 型 Selberg 积分；对 Kronecker 结构的复高斯信道，正则化预解式给出唯一稳定的耦合正不动点，并由此得到对数行列式互信息的确定性等价、二阶涨落方差与中心极限定理；此外还有复矩阵高斯级数的 Tropp 尾部界、实矩阵 Rademacher 非交换 Khintchine 不等式，以及由涨落平均自举得到的最优局部半圆律。

== 随机矩阵的谱集中、极值特征值与算子范数

设 $I, J$ 为有限集，$Z : I -> J -> bb(R)$。对 $beta > 0$ 与 $g : J -> bb(R)$ 令
$ L_beta(g) = beta^(-1) log sum_(j in J) exp(beta g(j)) $，
对 $alpha > 0$ 与 $f : I -> bb(R)$ 令
$ S_alpha(f) = -alpha^(-1) log sum_(i in I) exp(-alpha f(i)) $。
二者分别从上方与下方光滑地逼近有限最大值与有限最小值，并各自带有归一化的指数权；嵌套量 $M_(alpha,beta)(Z)$ 先对每个 $i$ 取第 $i$ 行的 $L_beta$ 值，再对所得数值取 $S_alpha$，从而逼近鞍点值。

#theorem[光滑极小极大近似的误差界][
$ abs(M_(alpha,beta)(Z) - inf_(i in I) sup_(j in J) Z(i,j)) <= alpha^(-1) log abs(I) + beta^(-1) log abs(J) $。
]

#proof[把 $ max_j g(j) <= L_beta(g) <= max_j g(j) + beta^(-1) log abs(J) $ 及其对偶不等式逐层叠加即得。]

对 $M_(alpha,beta)$ 作指数倾斜后成立一个多元高斯分部积分恒等式，其中梯度与 Hessian 权由上述指数权代数地表示。

记 $F_n$ 为 $n$ 阶归一化 Wigner 矩阵的经验谱分布函数，$m_n(z)$ 为其 Stieltjes 变换，$eta$ 为 $z$ 的虚部。相互独立的上三角元按第 $k$ 行与第 $k$ 列切片分组后仍相互独立；改动一个切片只改变十字形位置的元素，而十字形矩阵的秩至多为 $2$。于是异质 McDiarmid 有界差分不等式及其方差形式给出如下结论。

#theorem[Wigner 谱测度的集中][无需任何矩或中心化假设，对 $epsilon >= 0$ 有
$ bb(P)(abs(F_n(t) - bb(E) F_n(t)) >= epsilon) <= 2 exp(-n epsilon^2 / 2) $；
当 $eta != 0$ 时 $ bb(E) norm(m_n(z) - bb(E) m_n(z))^2 <= 2 / (n eta^2) $，相应的双侧尾界为 $ 4 exp(-n eta^2 epsilon^2 / 4) $，且 $m_n(z) - bb(E) m_n(z) -> 0$ 几乎处处。
]

设 $W$ 为维数 $p$、自由度 $k+p$ 的标准实非奇异 Wishart 矩阵，特征值降序排列，最小、次小、最大者分别记作 $lambda_"min"(W)$、$lambda_2(W)$、$lambda_"max"(W)$。这些特征值在实对称矩阵空间上连续，并由 Rayleigh 商的下确界与上确界刻画；最小特征值的边缘分布与两个最小特征值的联合分布由单坐标 Householder–球极投影换元精确给出，其代数基础是 Schur 补的秩一更新公式。

#theorem[Wishart 逆矩与极值尾界][若 $k >= 1$，$p >= 2$，则
$ bb(E) op("tr")(W^(-1)) = k / (p - 1) $，$ bb(E) op("tr")(W^(-1))^(p/2) <= (3k / (p+1))^(p/2) $，从而 $ bb(P)(sqrt(op("tr")(W^(-1))) > t sqrt(3k/(p+1))) <= t^(-p) $；
又有 $ bb(E) lambda_"min"(W)^(-1) <= (17/20) e^2 (k+p) / p^2 $。
]

方阵情形（维数与自由度均为 $s >= 2$）的硬边估计为 $ bb(P)(lambda_2(W) <= r^2) <= s(s-1) r^4 / 12 $；最小特征值满足 $ bb(P)(lambda_"min"(W) <= x/s) <= e sqrt(x) $，并在 $0 < x <= 1$ 时有下界 $sqrt(x)/8$，最大特征值满足 $ bb(P)(lambda_"max"(W) >= 9s(1+t)) <= 2 exp(-s t) $，第 $j$ 小特征值低于 $alpha^2 (j+1)^2 / s$ 的概率至多为 $(e alpha)^(j+1)$；一维时这些界退化为卡方分布的相应结论。

#theorem[自适应正交查询分解][设 $G$ 为 $n$ 阶标准高斯矩阵，$W = G G^top$，$m <= n$，查询 $q_0, dots, q_(m-1)$ 按 $G$ 适应地选取并保持标准正交。记 $Q$ 为以查询为列的矩阵，$R = G Q$，$V$ 为 $Q$ 的 Householder 正交补标架，则 $W = R (Q^top R)^(-1) R^top + V hat(G) hat(G)^top V^top$，其中第一项是秩 $m$ 的 Schur 补更新，残差因子 $hat(G)$ 独立于查询过程且仍为标准高斯矩阵。
]

其证明逐次对 Schur 补作秩一更新，并用 Householder 正交补标架把残差块正交地分离出来。

算子范数方面，平方 Chevet 不等式给出 $ bb(E) norm(S G T)_2^2 <= (norm(S)_2 sqrt(op("tr")(T^top T)) + sqrt(op("tr")(S^top S)) norm(T)_2)^2 $。对独立中心化的 $psi_2$ 随机矩阵，体积 $1/4$-网与双线性网界给出非渐近的算子范数尾界；几乎处处有界于 $M$ 的变量满足 $norm(X)_(psi_2) <= M / sqrt(log 2)$，中心化 $psi_2$ 变量的矩母函数以 $8 norm(X)_(psi_2)^2$ 为方差代理。对称独立元模型还满足 $ bb(P)(abs(norm(M X)_2 - norm(M)_F) >= t) <= 2 exp(-t^2 / (2^21 B^4 norm(M)^2)) $。矩方法一侧，闭迹展开与高斯比较把结构化对称矩阵 $b dot.o g$ 的迹矩与标准高斯 Wigner 矩阵的迹矩相联系，并给出 $ bb(E) norm(b dot.o g) <= 9216 kappa (sigma + sigma_max sqrt(log abs(V))) $。

#theorem[稀疏对称 Bernoulli 矩阵的谱范数][设 $A$ 为 $n$ 阶对称随机矩阵，上三角元相互独立，$A_(i j)$ 服从参数 $P_(i j) <= d/n$ 的 Bernoulli 分布，且 $c_0 log n <= d$。则存在只依赖 $c_0$ 与 $r$ 的常数 $C$，使 $ bb(P)(norm(A - P) > C sqrt(d)) <= n^(-r) $。
]

其证明先用乘法 Chernoff 界控制行和与 Kahn–Szemerédi 型二分边偏差，再用 $1/4$-网离散化把重坐标对与轻坐标对的二次型分开估计。

最后，谱测度有两个结构来源。ReLU 网络的像落在有限个线性子空间的并中，各子空间维数不超过瓶颈宽度；因此测量数小于子空间维数时线性感知不可能，而当维数严格小于测量数时，高斯测量几乎必然在相差整体符号的意义下唯一确定有限个子空间上的相位恢复问题。另一方面，实对称矩阵上的 Lebesgue 测度经降序特征值映射推前，等于严格递减 Weyl 室上的 Lebesgue 测度乘以 Vandermonde 因子 $product_(i < j) abs(x_i - x_j)$ 与一个归一化常数；对正定锥上的正交合同不变函数积分即得 Weyl 积分公式，Wishart 矩阵的联合特征值测度是其特例，经验谱测度依概率弱收敛则由 Hoffman–Wielandt 型扰动界给出。

== 复反射、Haar 分解与酉 Weingarten 演算

设 $a in bb(C)^n$ 非零，$alpha in bb(C)$。沿 $a$ 的复反射是线性映射 $v mapsto v - (1 - alpha) frac(lr(chevron.l a, v chevron.r), lr(chevron.l a, a chevron.r)) a$，它在标准基下的矩阵为 $I - (1 - alpha) frac(a a^*, norm(a)^2)$；当 $abs(alpha) = 1$ 时该矩阵是酉矩阵。

#definition[复反射][酉矩阵 $R$ 称为复反射，如果 $R = I$，或者 $I - R$ 的秩等于 $1$。对 $bb(C)^n$ 中两个不同的单位向量 $e$ 与 $m$，存在唯一的复反射矩阵 $R$ 使 $R e = m$。]

对 $bb(C)^(n+1)$ 中末坐标不等于 $1$ 的单位向量 $x$，显式反射矩阵 $R_n(x)$ 把 $e_(n+1)$ 送到 $x$，而 $P_n(x) = I - R_n(x)$ 是秩一矩阵。映射 $x mapsto R_n(x)$ 在整个单位球面上可测，并在去掉末坐标等于 $1$ 的点后连续。块嵌入 $V mapsto "diag"(V, 1)$ 是 $U(n) arrow.r.hook U(n+1)$ 的群同态，其像恰由末列为 $e_(n+1)$ 的酉矩阵组成；Neretin 投影 $pi_n : U(n+1) -> U(n)$ 与取末列的球面投影一起给出可测双射

$ S^(2n+1) times U(n) arrow.l.r.double U(n+1), quad (x, V) mapsto R_n(x) "diag"(V, 1) $，

其逆把 $U$ 送到它的末列与 $pi_n(U)$。左乘 $W in U(n+1)$ 把 $x$ 变为 $W x$，差别仅在于右乘某个块嵌入的 $K in U(n)$。

#theorem[Haar 分解][在上述可测双射下，球面均匀测度 $sigma_(n+1)$ 与 $U(n)$ 上归一化 Haar 概率测度的乘积被推前为 $U(n+1)$ 上的归一化 Haar 概率测度。等价地，对 $U(n+1)$ 上可积的 $f$，

$ integral f(U) dif U = integral integral f(R_n(x) "diag"(V, 1)) dif V dif x $。]

迭代这一分解得到虚拟等距：取独立均匀的 $x_k in S^(2k+1)$（$0 <= k < n$），由递推构造的反射乘积 $tilde(R)_(n-1) dots.c tilde(R)_0$ 的分布恰为 $U(n)$ 上的 Haar 测度，且其后 $n - k$ 列只依赖于尾乘积。

球面测度本身具有丰富的不变性。把每个坐标拆成实部与虚部，$bb(C)^n$ 与 $bb(R)^(2n)$ 等距；单位球面上均匀点的各坐标模平方服从对称 Dirichlet 分布。均匀球面测度在逐坐标相位旋转与酉群作用下不变，单点集的测度为零。

#lemma[复球面的单项式矩][设 $n > 0$，$m, l$ 是取值于 $bb(N)$ 的指标函数，$u$ 服从 $bb(C)^n$ 单位球面上的均匀分布，则

$ bb(E) product_(i=1)^n u_i^(m_i) overline(u_i)^(l_i) = cases(product_i m_i! / n^(sum_i m_i) & "若" m = l, 0 & "否则") $。]

特别地，模平方矩为 $bb(E) product_i abs(u_i)^(2 m_i) = frac(product_i m_i!, n^(overline(sum_i m_i)))$，其中 $n^(overline(k)) = n (n+1) dots.c (n+k-1)$。

Weingarten 演算在对称群代数 $bb(C)[frak(S)_k]$ 中展开。其上的卷积为 $(f * g)(pi) = sum_sigma f(sigma) g(sigma^(-1) pi)$，单位元是恒等置换的 delta 函数；类函数与所有函数交换，Specht 特征标在卷积下满足正交关系。记 $f^mu$ 为分拆 $mu$ 的标准 Young 表个数，$chi^mu$ 为相应的不可约特征标，移位内容多项式定义为

$ C_mu(z) = product_((i, j) in mu) (z + j - i) $。

Weyl 维数公式给出 $C_mu(n) = k! dim S^mu(bb(C)^n) / f^mu$，且 $C_mu(n) = 0$ 当且仅当 $n$ 小于 $mu$ 的第一列长度；当 $k <= n$ 时它恒不为零。Gram 函数 $G_(k,z)(sigma) = z^(kappa(sigma))$（$kappa$ 为含不动点的轮换数）对任意 $z in bb(C)$ 有展开

$ G_(k,z) = frac(1, k!) sum_(mu tack.r k) f^mu C_mu(z) chi^mu $，

因而它在群代数中可逆当且仅当 $z$ 避开所有满足 $abs(j) < k$ 的整数。

#definition[代数 Weingarten 函数][对 $z in bb(C)$，令

$ "Wg"_(k,z)(sigma) = frac(1, k!) sum_(mu tack.r k) frac(f^mu chi^mu(sigma), C_mu(z)) $，

其中内容多项式为零的项取零。]

在非奇异参数下，$"Wg"_(k,z)$ 是 $G_(k,z)$ 的卷积逆；无条件地，它满足两个 Moore–Penrose 方程 $G * W * G = G$ 与 $W * G * W = W$，是类函数且对取逆不变，并在类函数中由这两个方程唯一确定。低阶取值为 $"Wg"_(1,z) = z^(-1)$（$z = 0$ 时取零）、$"Wg"_(2,z)(1) = 1/(z^2 - 1)$ 与 $"Wg"_(2,z)((0 1)) = -1/(z (z^2 - 1))$。

#theorem[酉 Weingarten 公式][设 $U$ 服从 $U(n)$ 上的 Haar 分布，$w$ 满足 $G_(k,n) * w * G_(k,n) = G_(k,n)$，则

$ bb(E) product_(r=1)^k U_(i_r j_r) overline(U_(i'_r j'_r)) = sum_(sigma, tau in frak(S)_k) w(sigma tau^(-1)) product_r delta_(i_r, i'_(sigma r)) delta_(j_r, j'_(tau r)) $。

取 $w = "Wg"_(k,n)$ 时该公式对一切 $n, k$ 无条件成立；当 $k <= n$ 时有 $"Wg"_(k,n)(pi) = bb(E) product_r U_(r r) overline(U_(r, pi r))$。若两个乘积的次数不同，则期望为零。]

经验谱分布的收敛用 Lévy 距离刻画。实概率测度的弱收敛等价于 Lévy 距离趋于零；该距离对弱拓扑联合连续且 Borel 可测，Hermite 随机矩阵逐元几乎处处可测蕴含其经验谱测度与相应 Lévy 距离的几乎处处可测性。于是依概率收敛、依测度收敛与 Lévy 距离趋于零彼此等价，并推出分布函数在每个连续点依测度收敛。

#theorem[Gram 矩阵的 Lévy 距离估计][对 $m times m$ Hermite 矩阵 $A, B$，其经验谱测度的 Lévy 距离的平方被两矩阵特征值之差的归一化 $ell^1$ 距离控制；对 $m times n$ 矩阵 $A, B$（$m$ 非空），$A A^*$ 与 $B B^*$ 的经验谱测度的 Lévy 距离的四次方被一个关于 $A - B$ 的显式四次量控制。]

将矩阵各列除以其欧氏范数即得列归一化。当各列非零时，它关于对角权的带权 Gram 迹恰等于权之和，一般情形下该迹的实部介于零与权之和之间。标准复高斯向量几乎必然非零，其方向在单位球面上均匀分布。

最后考虑实随机变量的反集中。取 $0 <= alpha <= 1/2$，三点分布为 $(1 - 2 alpha) delta_0 + alpha delta_1 + alpha delta_2$，它在有限指标集上的乘积测度使各坐标投影相互独立，且当 $a != b$ 时相应三点取值映射的点质量至多 $1 - alpha$。若 $mu$ 是 $bb(R)$ 上的 Borel 概率测度，其最大点质量不超过 $p_0 < 1$，则存在阈值 $s < t$，使 $mu$ 是某个乘积空间上三点分布与阈值示性函数之积的推前；由此，独立随机矩阵的奇异性问题可经 Fubini 化归为确定性三元组上的三点立方体测度。线性代数方面，每个子空间都有一组个数等于其维数的坐标主元，由此得到三点立方体落入余维数为 $r$ 的子空间的概率随 $r$ 衰减的界；耦合的混合行系综则给出 Odlyzko 稀疏正交界。Fourier 侧，余弦相位泛函 $f(theta) = sum_j (1 - cos theta_j)$ 的平方根次可加，连同多维 Wiener 盒极限与 Kolmogorov–Rogozin 相位次水平密度界，给出相对反集中不等式：核命中概率 $bb(P)(L(X) = 0)$ 被一维随机游走命中概率的幂控制。

#theorem[三点型矩阵的奇异性界][对任意 $alpha_0 in (0, 1/2)$，存在 $delta in (0, 1)$ 与 $n_0 >= 1$，使得对一切 $n >= n_0$ 以及所有步长严格为正的确定性矩阵，相应的 $n times n$ 三点型随机矩阵的奇异概率不超过 $delta^n$。]

== 随机 Airy 算子、Airy 行列式与随机矩阵普适性

随机 Airy 算子 $H_1 = -upright("d")^2 / upright("d") x^2 + x + 2 B'(x)$ 是随机矩阵边缘普适性的算子模型，其分析依托一个带权的 Sobolev 型空间。记 $L^2_+$ 为 $(0, infinity)$ 上实值平方可积函数所成的 Hilbert 空间。

#definition[随机 Airy 型空间][
设 $cal(L)^*$ 为满足下列条件的函数 $f : (0, infinity) -> bb(R)$ 所成的空间：$f(0) = 0$，$f$ 的弱导数 $f'$ 属于 $L^2_+$，并且 $sqrt(1 + x) f(x)$ 属于 $L^2_+$。赋予范数
$ norm(f)^2 = norm(f')_(L^2_+)^2 + norm(sqrt(1 + x) f(x))_(L^2_+)^2 . $
]

由 $f(x) = integral_0^x f'(t) dif t$ 可给出逐点的连续取值。映射 $u |-> (f', sqrt(1 + x) f)$ 把 $cal(L)^*$ 实现为 $L^2_+ times L^2_+$ 中的闭子空间，故 $cal(L)^*$ 是 Hilbert 空间。向 $L^2_+$ 的自然嵌入 $J$ 连续、单射且值域稠密，而 Rellich 型紧性定理断言 $J$ 是紧算子。支撑在 $[0, L]$ 上、网格为 $1 / K$ 的紧支分段线性函数在 $cal(L)^*$ 中稠密，因此乘积求导公式与分部积分可以先在光滑函数上验证，再经逼近推广到一般情形。

解析方面的基础是 Airy 函数的位移围道表示：对任意 $c > 0$，
$ "Ai"(u) = frac(1, 2 pi) op("Re") integral_(-infinity)^infinity exp(i ((w + i c)^3 / 3 + u (w + i c))) dif w , $
并有导数的相应公式。取鞍点高度 $c = sqrt(u)$ 即得右尾的拉伸指数衰减，而直接估计给出 $abs("Ai"(u)) <= (2 sqrt(pi c))^(-1) exp(c^3 / 3 - c u)$。实 Airy 核满足正移恒等式
$ K_"Ai"(x, y) = integral_0^infinity "Ai"(x + u) "Ai"(y + u) dif u , $
并由此得到核的指数右尾界与双围道表示；积分变换 $f |-> (x |-> integral_0^infinity "Ai"(x + y + s) f(y) dif y)$ 是从 $L^2_+$ 到 $L^2(bb(R))$ 的等距嵌入。

#definition[可容许噪声与随机 Airy 二次型][
连续路径 $B : [0, infinity) -> bb(R)$ 称为可容许的，若存在常数 $C > 0$，使对每个 $x >= 0$ 及 $x <= y <= x + 1$ 都有 $abs(B(y) - B(x)) <= C (1 + x)^(1/4)$。此时随机 Airy 二次型 $Q_B$ 是 $cal(L)^*$ 上的有界对称双线性型；当 $u, v$ 在 $[L, infinity)$ 上消失时，
$ Q_B(u, v) = integral_0^L (u' v' + x u v - 2 B (u' v + u v')) dif x , $
再由稠密性延拓到整个 $cal(L)^*$。
]

噪声的光滑化平均 $tilde(B)(x) = integral_x^(x + 1) B(t) dif t$ 满足 $tilde(B)'(x) = B(x + 1) - B(x)$，把 $B$ 分解为这一平均与振荡部分即得如下的强制性估计。

#theorem[Gårding 不等式][
设 $B$ 是常数为 $C$ 的可容许噪声，并令 $beta(C) = 1 + 4 C^2 + 64 C^4$。则对每个 $u in cal(L)^*$，
$ frac(1, 2) norm(u)^2 <= Q_B(u, u) + beta(C) norm(J u)^2 . $
]

#proof[光滑平均部分经分部积分并入导数项，振荡部分用单位区间上的振荡界与带权 Cauchy–Schwarz 不等式估计，所得常数只依赖于 $C$。]

把 $B$ 换成 $B + delta min(dot, 1)$（$delta > 0$）使二次型增加 $2 delta integral_0^1 u v dif x$。结合强制性估计与变分谱定理，可以得到完整的谱分解。

#theorem[谱分解与严格单调性][
对可容许噪声 $B$，存在 $cal(L)^*$ 的正交基 $(e_r)_(r in bb(N))$ 与实数列 $lambda_0 <= lambda_1 <= dots.c$，使得 $lambda_r -> infinity$ 且对一切 $v in cal(L)^*$ 有 $Q_B(e_r, v) = lambda_r chevron.l J e_r, J v chevron.r$。每个 $lambda_r$ 由 Courant–Fischer 极小极大原理刻画；若把 $B$ 换成 $B + delta min(dot, 1)$（$delta > 0$），则每个 $lambda_r$ 严格增大。
]

本征函数满足唯一延拓性质：在 $[0, 1]$ 上消失的变分解必恒为零。标准布朗运动的样本路径几乎必然可容许，这由反射原理与 Borel–Cantelli 引理得到；映射 $(omega, z) |-> lambda_r(W + z min(dot, 1))$ 联合 Borel 可测。进一步，由布朗桥分解与严格单调性可知每个本征值的分布无原子，因而 $k$ 点边缘联合分布函数连续。同一框架还给出 $chi_m$ 变量的分位数与标准正态分位数在 $L^2(0, 1)$ 中的耦合：
$ integral_0^1 (sqrt(2) (q_m(u) - sqrt(m)) - Phi^(-1)(u))^2 dif u -> 0 quad (m -> infinity) . $

行列式一侧，GUE 的 Airy Fredholm 级数
$ F_2(s) = sum_(k = 0)^infinity frac((-1)^k, k!) integral_((s, infinity)^k) op("det")(K_"Ai"(x_i, x_j)) dif x $
绝对收敛并在 $bb(R)$ 上连续；Hadamard 不等式及其因子化形式是估计各项的主要工具，并由此得到具有一致指数右尾的核列逐点收敛时行列式收敛的传递定理。GOE 情形使用 Hankel 核 $B_s(x, y) = "Ai"(x + y + s)$ 与 $2 times 2$ 块核。

#theorem[GOE Airy 行列式的平方公式][
对每个 $s in bb(R)$，$2 times 2$ 块 GOE Airy Fredholm 行列式满足
$ op("det")(I - K_"GOE") = F_1(s)^2 , $
其中 $F_1(s) = op("det")(I - B_s)$ 是 Hankel Airy 行列式。
]

#proof[对充分大的 $s$，用规范共轭把块核分解为 $I - B_s^2$ 的因子，并通过偶次 Neumann 预解式求逆；余下的标量因子由迹导数恒等式与一个一阶常微分方程确定，恰好给出平方。两侧均可全纯延拓到 $bb(C)$，故由解析延拓知等式对所有 $s$ 成立。]

同一算子演算给出 Painlevé II 方程 $q''(s) = s q(s) + 2 q(s)^3$ 与第一积分 $u^2 - 2 v = q^2$；相应的 Hastings–McLeod 解在全直线上严格为正，并给出 GUE 与 GOE 行列式的积分恒等式。

#theorem[局部半圆律与体本征值刚性][
对 GUE 矩阵 $H$，在远离谱边缘 $plus.minus 2$ 的区域一致局部半圆律成立。并且对任意 $kappa' in (0, 1 / 2)$、$epsilon > 0$ 与 $D > 0$，存在 $N_0$，使得当 $N >= N_0$ 时，在概率至少为 $1 - N^(-D)$ 的事件上，$H$ 的全部本征值落在 $[-3, 3]$ 内，且每个体本征值满足 $abs(lambda_i - gamma_(N, i)) <= N^(-1 + epsilon)$。
]

#proof[先由闭路偶次矩估计排除 $[-3, 3]$ 之外的离群本征值，再用高矩涨落平均与竖直方向的迭代自举在 $N^(-4)$ 网格上建立一致局部律，最后由 Helffer–Sjöstrand 公式把局部律转化为计数误差与刚性。]

确定性一侧，Brézin–Hikami 围道积分的分析给出形变系综 $A + sqrt(t) "GUE"(N)$ 的鞍点、Biane 曲线与阶梯围道几何；经最速下降法，规范化共轭后的重标度核在体内一致收敛于 Dyson 正弦核，误差由 $1 / sqrt(N t)$ 与 $t / N^2$ 阶的显式项控制。

== 随机矩阵普适性：累积量展开、行列式相关与 Dyson 核

设 $mu$ 为概率测度，实值可观测量 $X$ 的 $r$ 阶矩记为 $m_r = integral X^r dif mu$。当 $X$ 不是高斯变量时，高斯分布的分部积分恒等式必须加上由古典累积量加权的高阶导数修正项。

#definition[古典累积量][前四个古典累积量为
  $ kappa_1 = m_1, quad kappa_2 = m_2 - m_1^2, quad kappa_3 = m_3 - 3 m_2 m_1 + 2 m_1^3, $
  $ kappa_4 = m_4 - 4 m_3 m_1 - 3 m_2^2 + 12 m_2 m_1^2 - 6 m_1^4. $
  若 $kappa_4 <= 0$，称 $X$ 为次峰度的。]

它们与中心矩相容：$kappa_2 = integral (X - m_1)^2 dif mu$，$kappa_4 = integral (X - m_1)^4 dif mu - 3 (integral (X - m_1)^2 dif mu)^2$。前两个累积量在仿射变换下分别按一次与二次齐次变化，并在独立可加时分别可加。高斯测度下坐标变量的四阶累积量为零，Rademacher 测度下为 $-2$，方差为 $1$ 的对称三点测度 $frac(1,8) delta_(-2) + frac(3,4) delta_0 + frac(1,8) delta_2$ 下为 $1$。

#theorem[累积量分部积分展开][设 $X$ 是有限测度空间上中心化的可观测量，$abs(X)^3 in L^1(mu)$，$f in C^2(bb(R))$ 且 $abs(f'') <= M_2$。则
  $ abs( integral X f(X) dif mu - kappa_2(X) f'(0) ) <= frac(M_2, 2) integral abs(X)^3 dif mu. $
  在概率空间上可把 $f'(0)$ 换成 $integral f'(X) dif mu$；若 $f$ 三次连续可微且三阶导数绝对值不超过 $M_3$，则再添入 $frac(kappa_3, 2) f''(0)$ 一项，余项由 $M_3$ 与 $integral abs(X)^4 dif mu$ 控制。四阶展开及其期望平移形式类似。]

#proof[在原点处作带积分余项的 Taylor 展开，中心化使一阶项消失，二阶与三阶矩分别化为 $kappa_2$ 与 $kappa_3$，余项用导数上界与矩的绝对值估计。]

现在转向行列式点过程。给定 $L^2(bb(R))$ 中的标准正交族 $phi_1, dots, phi_N$，其 Gram 核为 $K(x,y) = sum_(j=1)^N phi_j(x) phi_j(y)$，$N$ 粒子联合密度为 $rho_N(x) = frac(1, N!) (op("det") (phi_j(x_i))_(i,j=1)^N)^2$。Gram 矩阵半正定，其行列式非负并满足 Hadamard 上界；当 $r > N$ 时 $r$ 阶 Gram 行列式为零。仿射重标 $phi_j(u) |-> phi_j(beta + alpha^(-1) u) / sqrt(alpha)$ 保持标准正交性，密度则按 $alpha^(-N)$ 的雅可比因子变换。

#theorem[Gaudin–Mehta–Andréief 相关恒等式][对任意标准正交族与有界可测函数 $g_1, dots, g_r$，
  $ integral sum_(iota) product_(a=1)^r g_a(x_(iota(a))) rho_N(x) dif x = integral product_(a=1)^r g_a(x_a) op("det")(K(x_a, x_b))_(a,b=1)^r dif x, $
  求和遍历所有保序嵌入 $iota : lr(\{1, dots, r\}) arrow.r.hook lr(\{1, dots, N\})$。]

证明只需把行列式平方展开成交换求和，再用标准正交性把双重求和收缩为 $r$ 阶 Gram 行列式。

Dyson 布朗运动的确定性骨架是对数气体哈密顿量 $cal(H)_(beta,gamma)(x) = frac(gamma,4) sum_p x_p^2 - frac(beta,4) sum_(p != q) log abs(x_p - x_q)$，其负梯度给出漂移 $b_(beta,gamma)(x)_p = -frac(gamma,2) x_p + frac(beta,2) sum_(q != p) (x_p - x_q)^(-1)$，定义在严格递增的 Weyl 室 $cal(W)_N$ 上。成对斥力的总和恒为零，故质心只受谐振子项作用；维里恒等式为 $sum_p x_p b_(beta,gamma)(x)_p = -frac(gamma,2) sum_p x_p^2 + frac(beta,4) N (N-1)$。当 $beta >= 0$ 时漂移耗散：
$ sum_p (x_p - y_p) (b_(beta,gamma)(x)_p - b_(beta,gamma)(y)_p) <= -frac(gamma,2) sum_p (x_p - y_p)^2, $
从而在 $gamma > 0$ 时，确定性 Dyson 流的任意两条轨道在 $L^2$ 距离下指数收缩。

软边一侧的核由 Airy 函数给出。Wronskian 恒等式 $W("Ai", "Bi") = pi^(-1)$ 说明 Airy 方程的两个标准解张成全部整解。Airy 核由这两个解及其导数的 Wronskian 商定义，可连续延拓到对角线，满足对称性、Christoffel–Darboux 型恒等式 $K_"Ai"(x,y) - K_"Ai"(x+L, y+L) = integral_0^L op("Ai")(x+t) op("Ai")(y+t) dif t$，并在 $x <= 0$ 上对角元严格为正。对形变矩阵 $A + sqrt(t) G$（$G$ 为 $N$ 阶 GUE），Brézin–Hikami 构造高斯基函数 $Phi_j(u) = (2 pi t / N)^(-1/2) exp(-N (u-a_j)^2 / (2t))$ 与 Lagrange 对偶多项式，两族双正交；相应核可写成矩形或阶梯形双围道积分，并在指数型规范变换下不变，由此得到最大特征值分布函数的精确 Fredholm 行列式展开。

#theorem[体区正弦核普适性][设 $(H_N)$ 为复 Hermite 渐近广义 Wigner 矩阵序列，具有一致的方差平坦性与次指数尾。则对任意 $E in (-2, 2)$、$k >= 1$ 与紧支撑连续函数 $O$，按 $N rho_"sc"(E) (lambda_i - E)$ 重标后的 $k$ 点经验相关和的期望收敛到
  $ integral O(x_1, dots, x_k) op("det")(K_"sin"(x_a, x_b))_(a,b=1)^k dif x, quad K_"sin"(x,y) = op("sinc")(pi (x-y)). $]

#proof[先用短时 $t_N = N^(-3/4)$ 的保方差插值 $H_u = alpha(u) H + u G$ 把原系综与高斯可除系综连接，再用 Green 函数比较把微观体区的 resolvent 逐点转移；可除系综的核由 Brézin–Hikami 渐近分析化为正弦核。]

一点与两点情形以及 $x |-> x + h$ 下的微观平移不变性都是特例。方差平坦性不可省：独立同分布的 $lr([ -sqrt(3), sqrt(3) ])$ 对角矩阵在 $E = 0$ 处给出不同的极限；而在开区间 $(-2, 2)$ 之外半圆密度为零，经验相关和发散。二阶矩阵的精确间隙分布分别给出 GOE 的 Rayleigh 律与 GUE 的三次能级排斥。软边的对应结论则把耦合 Ornstein–Uhlenbeck 流的 Moser 迭代与 $"TW"_2$ 边缘桥接起来，其输入是强局部律与边缘刚性。

== 广义 Wigner 矩阵的边缘局部律与上边缘夹逼

设 $(alpha_p)_(p in iota)$ 为一族可测空间，$(nu_p)_(p in iota)$ 为其上的概率测度族，$nu = product_(p in iota) nu_p$ 为乘积测度，$E$ 为实 Banach 空间。边缘分析从对部分坐标作条件积分的算子开始。

#definition[切片条件期望][对有限集 $S subset.eq iota$ 与函数 $f : product_p alpha_p -> E$，令
  $ E_S f (g) = integral f(g_1, g_2) dif (product_(p in S) nu_p)(g_1) , $
  其中 $g_1$、$g_2$ 分别是 $g$ 在 $S$ 上与 $S$ 外的坐标。该算子保持强可测性、非负性与线性性，满足塔性质
  $ integral E_S f (g) dif nu(g) = integral f(g) dif nu(g) $
  以及逐点范数界 $norm(E_S f (g)) <= E_S (norm(f))(g)$。若有限个可积因子 $u_1, ..., u_k$ 的坐标支撑两两不交，则其乘积可积，且
  $ integral u_1 ... u_k dif nu = product_(j=1)^k integral u_j dif nu . $]

#lemma[矩插值][设非负随机变量 $Z$ 满足 $Z <= B$ 几乎处处，并且
  $ integral Z^2 dif nu <= C r^2 , quad integral Z^4 dif nu <= C r^4 , quad C >= 1 , quad r, B >= 0 . $
  则对每个 $m in bb(N)$，
  $ integral Z^m dif nu <= C r^(op("min")(m, 4)) B^(m - op("min")(m, 4)) . $]

#proof[当 $m <= 4$ 时由四阶矩与 Hölder 不等式插值；当 $m >= 4$ 时由 $Z^m = Z^4 Z^(m-4) <= Z^4 B^(m-4)$ 直接得到。]

#proposition[二次型大偏差不等式][设 $x_a$ 为 $nu$ 下相互独立的实或复随机变量，其至多 $4q$ 阶矩由常数 $B$ 控制。对任意系数 $A_(a b)$ 与 $d_a$，
  $ integral norm(sum_(a != b) A_(a b) x_a x_b)^(2q) dif nu <= C_q (sum_(a != b) norm(A_(a b))^2)^q , $
  $ integral norm(sum_a d_a (x_a^2 - integral x_a^2 dif nu_a))^(2q) dif nu <= C'_q (sum_a norm(d_a)^2)^q , $
  其中常数只依赖 $q$ 与 $B$。同一方法还给出重标度后单行线性型 $sum_(k != i) b_k y_k$ 以及 Schur 二次涨落
  $ sum_(k, l != i) R_(k l) y_k y_l - N^(-1) sum_(k != i) R_(k k) $
  的同型 $2q$ 阶矩界。]

#proof[用恒等式
  $ 1_(a != b) = (4 / 2^(abs(iota))) sum_(S subset iota) 1_(a in S and b in.not S) $
  把非对角指标解耦成条件独立的两组坐标之和，对二进偶数阶 $2^r$ 的矩应用线性 Rosenthal 不等式并归纳，其余阶数由矩插值补足。再结合 Markov 不等式即得粗糙算子范数界 $nu(norm(H) > N) <= mu(2q) / N^q$。]

系综一侧先作分块稀疏截断：对角坐标的阈值为 $N^(-1/3 - delta)$，非对角坐标的阈值为 $N^(-1/6 - delta)$，其中 $delta = op("min")(epsilon, 1) / 64$。边缘 Green 函数的比较则基于 Taylor 型 Lindeberg 演算：平滑截断的边缘计数在初等 Hermite 扰动下的四阶与五阶展开给出一维比较界，三阶项用删去两个顶点的主子矩阵的 Schur 补恒等式解耦。坐标逐个替换时，乘积测度的单坐标与双坐标更新公式把这些界沿混合坐标族传递，从而把具有 $4 + epsilon$ 阶矩的广义 Wigner 系综与截断高斯模型比较，并保持沿整条路径一致的逐元素局部律尾界。

#theorem[边缘局部半圆律][设 $H$ 为满足标准矩条件的广义 Wigner 矩阵，$G(z) = (H - z I)^(-1)$，其中 $I$ 为单位矩阵；设
  $ M_B (z) = (B - (z + m_"sc"(z)) I)^(-1) $
  为由半圆 Stieltjes 变换 $m_"sc"$ 决定的确定性块对角预解式。对任意 $0 < gamma < 1$、$delta > 0$ 与 $D > 0$，存在 $N_0$，使得当 $N >= N_0$ 时，以至少 $1 - N^(-D)$ 的概率，对所有满足 $3/2 <= "Re" z$、$N^(-1+gamma) <= "Im" z <= 2$ 的 $z$ 及所有 $i, j$，
  $ norm(G_(i j)(z) - M_(i j)(z)) <= N^(-1/2 + delta) . $]

#proof[这是确定性的三区自举。远端区域由算子范数与 Frobenius 范数的粗糙界给出先验；中间区域用块 Schur 补的残差界与逐点条件大偏差界自改进；近端区域借助 Dobrushin 稳定性控制中心化对角涨落。沿步长为 $h$ 的下降网格 $op("max")(a, b - k h)$ 归纳后，用
  $ norm(m_"sc"(z_1) - m_"sc"(z_2)) <= norm(z_1 - z_2) / "Im" z_1 $
  把结论延拓到整个区域；随机部分来自支撑事件、行平方和事件与逐点大偏差事件的并界。]

#theorem[涨落平均][设 $Q$ 为固定的光滑函数，$T$ 为块顶点集，$Psi$ 为控制参数。则存在常数 $C_"good"$、$C_"bad"$，使得
  $ integral norm(N^(-1) sum_(i in.not T) Q_i ((G_(i i))^(-1)))^(2p) dif nu <= C_"good" Psi^(4p) + C_"bad" nu(Omega^c) . $]

#proof[沿逐顶点条件期望把 $(G_(i i))^(-1)$ 写成 Schur 公式并展开为因子树。若某个叶因子与一个孤立顶点独立，则该叶的积分为零；其余叶由截断边重数指数控制，再配合像集大小为 $s$ 的元组个数不超过 $M^M N^s$ 的计数即可。]

#theorem[上边缘的两侧 Poisson 夹逼][取支集在 $(1/3, 2/3)$ 内的光滑凸起函数，构造从 $1$ 过渡到 $0$ 的单调截断 $chi_r$ 以及乘积观测量 $product_(r < k) chi_r (v_r)$。对 Hermite 矩阵 $A$ 定义 Poisson 平滑计数
  $ N_eta (a, b) = pi^(-1) integral_a^b op("Im") op("Tr") (A - (y + i eta) I)^(-1) dif y , $
  它有精确的反正切表达式。对标准实对称 Wigner 系综、任意 $k$、阈值元组与衰减指数 $D$，存在一致的 $N_0$ 与常数 $C$，使得当 $N >= N_0$ 时，以至少 $1 - N^(-D)$ 的概率，前 $k$ 个最大特征值的位置被 $N_eta$ 的上、下两侧估计同时控制。]

#proof[先排除大实部：若某特征值 $lambda_i >= 4$，则
  $ 1 / (N eta) <= op("Im") (N^(-1) op("Tr") (H - (lambda_i + i eta) I)^(-1)) , $
  这与局部律给出的上界矛盾，因此在 $lambda_i < 4$ 的区域上工作。把光滑可观测量展开为预解式积分，用高斯比较与涨落平均控制其期望和方差，最后由 Markov 不等式与并界得到两侧夹逼。]

== 随机矩阵的精确系综结构与软边普适性

设 $(alpha, mu)$ 为测度空间，$K : alpha times alpha -> bb(R)$ 为可测核。核的复合由积分
$ (A * B)(x, y) = integral_z A(x, z) B(z, y) dif mu(z) $
给出；对每个 $k in bb(N)$，第 $k$ 项 Fredholm 积分项是
$ d_k(K) = integral det(K(x_i, x_j))_(i,j) dif mu^(times k)(x_1, dots, x_k) $ 。

#definition[Fredholm 行列式][
称级数
$ "det"(I - K) = sum_(k=0)^infinity ((-1)^k)/(k!) d_k(K) $
为核 $K$ 关于 $(alpha, mu)$ 的 Fredholm 行列式。对连续对称且指数衰减的核，$n$ 次迭代核 $K^(star n)$ 的对角积分给出 $op("tr")(K^n)$，并在谱半径内满足 Fredholm 指数迹恒等式；阶梯核的行列式可由分块矩阵行列式精确计算，二进区间上的核满足乘法性。
]

Hadamard 不等式是整个理论的收敛性基础。

#lemma[Hadamard 界与超指数可和][
若核 $K$ 的各行平方和被可积函数控制，则存在只依赖该控制的常数 $C$，使得
$ abs(d_k(K)) <= C^k k^(k/2) / k! $
特别地 Fredholm 级数绝对收敛；若把 $K$ 换成带权的因子分解形式，同一界对其变体仍然成立。
]

#proof[把行列式按行展开并对每一行应用 Hadamard 不等式，再对 $k$ 个变量作积分；$k!$ 的增长快于 $k^(k/2)$，故级数超指数可和。]

正交不变性与三对角化给出 GOE 的精确结构。记 $A_N = sqrt(N/2) "Re"(G)$，其中 $G$ 为标准复高斯系综；对任意正交矩阵 $Q$，$Q A_N Q^T$ 与 $A_N$ 同分布。

#theorem[Dumitriu–Edelman 三对角化与 GOE 联合特征值密度][
设 $a_i$ 独立且服从标准正态分布，$b_i$ 独立且服从尺度为 $1/sqrt(2)$、自由度为 $N-1-i$ 的卡方分布。则 $A_N$ 的有序特征值与对称三对角矩阵（对角元 $a_i$、次对角元 $b_i$）的有序特征值同分布；其联合密度在严格递减的 Weyl 室上为
$ (2^(N/2) product_(k=1)^N Gamma(k/2))^(-1) product_(i<j) abs(lambda_i - lambda_j) exp(-(sum_i lambda_i^2)/2) $ 。
]

#proof[用可测的 Householder 反射把矩阵逐步约化为三对角形，卡方范数的推前给出次对角元的分布；再作矩空间的变量替换，其 Jacobi 行列式为合流 Vandermonde 行列式与权乘积。]

复情形有更简洁的行列式结构。

#theorem[GUE 的精确联合特征值密度][
未缩放复 GUE 的有序特征值 $lambda_0 > dots > lambda_(N-1)$ 具有 Lebesgue 密度
$ ((sqrt(2 pi))^N product_(j<N) j!)^(-1) exp(-(sum_i lambda_i^2)/2) (product_(i<j) (lambda_i - lambda_j))^2 $ 。
经 $lambda |-> lambda/sqrt(2)$ 缩放后，该分布等于 $N!$ 乘以 Hermite 函数构成的行列式密度。
]

#proof[沿用三对角化与矩映射的 Jacobi 计算，并把 Vandermonde 平方写成 Hermite 行列式；置换不变性使有序室上的积分等于全空间积分除以 $N!$。]

普适性则来自 resolvent 的精确微分公式与逐坐标替换。沿 Hermitian 直线 $R(t) = (A + t B - z I)^(-1)$，在 $z$ 离开实轴时 $R$ 光滑且
$ (dif^k R)/(dif t^k) = (-1)^k k! R(t) (B R(t))^k $ ，
其算子范数仅由 $abs("Im" z)^(-1)$ 与 $norm(B)$ 控制；与多元 Lindeberg 替换相结合即得一般 $r$ 阶矩的 Green 函数比较，取 $r=4$ 给出四矩比较及其 Stieltjes 变换版本。

#theorem[实对称 Wigner 矩阵的软边普适性][
设 $H$ 为具有一致 $(4+epsilon)$ 阶矩的实对称渐近 Wigner 矩阵。经截断、与高斯可除系综的矩匹配、Green 函数四矩比较以及 Johansson–Airy  Fredholm 行列式逼近，最大特征值在适当仿射缩放后依分布收敛于 GOE Tracy–Widom 分布。
]

#proof[先在阈值 $N^(-phi)$ 处截断并控制均值偏移，再经 Lindeberg 逐坐标替换过渡到高斯可除系综，最后用有限网格上的 Airy 核 Fredholm 行列式逼近并取极限。]

#corollary[GOE 的边缘律与矩阵值 Fredholm 行列式][
对 GOE，最大特征值在适当缩放下依分布收敛于 $F_1$。在有限尺寸 $N = 2m$ 时，缺口概率等于一个 $2 times 2$ 矩阵值 Fredholm 行列式；相应秩一修正 Airy 核的行列式满足 Ferrari–Spohn 分解，即该行列式等于 $F_1(s)^2$。
]

== 随机矩阵的软边普适性与局部半圆律

设 $psi_n$ 为 $bb(R)$ 上标准正交的 Hermite 函数，即概率论 Hermite 多项式 $H_n$ 乘以 $e^(-x^2/2)$ 后归一化。GUE 的 $N$ 阶关联核由它们张成，而谱边缘 $sqrt(2N)$ 附近的缩放极限是 Airy 核。

#definition[Hermite 核、软边坐标与 Airy 核][
对 $N>=1$，Hermite 关联核为
$ K_N(x,y)=sum_(n<N) psi_n(x)psi_n(y) $。
软边坐标取 $x_N(u)=sqrt(2N)+u/(sqrt(2)N^(1/6))$，边缘缩放核为
$ tilde(K)_N(u,v)=(sqrt(2)N^(1/6))^(-1) K_N(x_N(u),x_N(v)) $。
Airy 核定义为
$ K_"Ai"(u,v)=integral_0^infinity "Ai"(u+w)"Ai"(v+w) dif w $，
其中 $"Ai"$ 为 Airy 函数。
]

当 $x!=y$ 时，Christoffel–Darboux 公式给出
$ K_N(x,y)=sqrt(N/2)(psi_N(x)psi_(N-1)(y)-psi_(N-1)(x)psi_N(y))/(x-y) $；
对角线上则有无导数恒等式
$ K_N(x,x)=N psi_(N-1)(x)^2-sqrt(N(N-1))psi_N(x)psi_(N-2)(x) $。
因此边缘极限归结为 $psi_N$、$psi_(N-1)$ 及其导数在 $x_N(u)$ 处的渐近。

#lemma[移位围道表示与一致指数尾部界][
概率论 Hermite 多项式满足
$ H_n(u)e^(-u^2/2)=(2pi)^(-1/2)op("Re")integral_(-infinity)^infinity(-i y)^n e^(-y^2/2+i u y) dif y $。
把积分路径平移到高度 $sigma$ 后，$psi_n$ 与 $psi_n'$ 仍可表示为以
$(sigma-i t)^n exp(-(t+i sigma)^2/2+i x(t+i sigma))$
为被积函数的水平围道积分，且积分值与 $sigma$ 无关。
对任意 $s_0 in bb(R)$，存在常数 $C>0$，使对一切 $n>=1$ 与 $s>=s_0$，
$ abs(n^(1/12)psi_n(x_n(s)))<=C e^(-s) $；
导数与移位指标的变体满足同型的界。
]

#theorem[软边 Airy 极限与体区渐近][
对每个 $u,v in bb(R)$，
$ lim_(N->infinity) tilde(K)_N(u,v)=K_"Ai"(u,v) $。
在体区 $x=sqrt(2N)cos theta$、$theta$ 属于 $[delta,pi-delta]$（$0<delta<pi/2$）上，对固定 $k$ 有一致的 Plancherel–Rotach 渐近：$psi_(N-k)(sqrt(2N)cos theta)$ 等于由相位
$ Phi_N(theta)=(N/2)sin(2theta)-(N+1/2)theta+pi/4 $
给出的振荡主项，误差为 $O(N^(-5/4))$。
以反对称原函数
$ (epsilon f)(x)=frac(1,2)(integral_(-infinity)^x f-integral_x^infinity f) $
构造的 GOE 核有相应的结论。
]
#proof[
Christoffel–Darboux 公式把核化为相邻 Hermite 函数的组合。鞍点模估计
$ norm(sigma-i t)^n e^(-t^2/2)<=sigma^n exp(-(sigma^2-n)t^2/(2sigma^2)) $
使围道可以移到最速下降线上，于是一致尾部界允许把积分限制在鞍点邻域并逐项取极限；体区渐近由同一围道的展开得到。
]

对 $t in (0,1/8]$ 与谱数据 $a=(a_1,dots,a_N)$，记 $J_N^t(a;x,y)$ 为 $A+sqrt(t) op("GUE")(N)$ 的 Johansson–Brézin–Hikami 核。取 Joukowsky 椭圆 $z(theta)=A_t cos theta+i B_t sin theta$，其中 $A_t=alpha+(1-t)/alpha$，则 $J_N^t$ 可写成沿该椭圆与一条竖直线 $w=c_w+i y$ 的双重围道积分。作软边缩放 $x=2+N^(-2/3)u$ 并以规范因子作对角共轭，得到边缘缩放核 $tilde(J)_N^t(a;u,v)$；这一变换使每个 $k$ 维 Fredholm 行列式积分保持不变。

#theorem[变形 GUE 的软边普适性][
设 $t in (0,1/8]$，$s in bb(R)$。存在与 $N$、$a$、$u$、$v$ 无关的常数 $B(t,s)$，使对 $u,v>=s$ 有
$ abs(tilde(J)_N^t(a;u,v))<=B(t,s)e^(-(u+v)/2) $。
若经验 Cauchy 变换在椭圆外紧集上一致收敛，并在三个实点 $(2-t)+j N^(-1/4)$（$j=0,1,2$）处以 $N^(2/3)$ 尺度收敛，则逐点有
$ lim_(N->infinity) tilde(J)_N^t(a;u,v)=K_"Ai"(u,v) $，
且相应的 Fredholm 行列式收敛。
]
#proof[
沿任意 $C^1$ 曲线 $gamma$ 有路径积分分解
$ product_m (gamma(u_1)-a_m)/(gamma(u_0)-a_m)=exp(N integral_(u_0)^(u_1) m_N(gamma(u))gamma'(u) dif u) $。
缩放半圆律的 Cauchy 变换在 Joukowsky 椭圆上取闭式 $m_t(z)=(alpha e^(i theta))^(-1)$，故最速下降相位估计给出统一的指数尾部；再用三点有限差分恢复导数、Cauchy 留数公式与可通过有限 $epsilon$-网检验的确定性 Fredholm 逼近，即得结论。
]

局部半圆律所需的确定性工具包括：删去指标集 $T$ 的主子矩阵及其零填充预解式 $G^(T)(z)$、Schur 补与秩一更新展开、各向同性 Ward 恒等式，以及独立中心化变量的高阶矩大偏差不等式；后者给出线性型、非对角二次型与双线性型的 $2p$ 阶矩界，并由一致偶数阶矩界推出随机支配。

#theorem[最优各向同性局部半圆律][
设 $(H_N)$ 为渐近广义 Wigner 矩阵序列，$G(z)=(H_N-z)^(-1)$，$m_"sc"$ 为标准半圆律的 Stieltjes 变换。存在 $tau>0$，使在局部谱域
$ cal(D)_N(tau)=lr(\{z in bb(C) | abs(op("Re") z)<=N,\ N^(-1+tau)<=op("Im") z<=tau^(-1)\}) $
上，对单位向量 $v,w$ 一致地有
$ abs(lr(chevron.l v,G(z)w chevron.r)-lr(chevron.l v,w chevron.r)m_"sc"(z)) prec Psi_N(z) $，
其中
$ Psi_N(z)=sqrt((op("Im")m_"sc"(z))/(N op("Im")z))+(N op("Im")z)^(-1) $。
取 $v,w$ 为标准基向量即得逐元素局部半圆律；同时得到平均迹局部律、体区与边缘的最优特征值刚性，以及特征向量的完全离域。
]
#proof[
先由多子式稳定性把对角 Schur 方程化归为广义 Wigner 自洽方程，并在网格上作迭代自举：每一步把亏损指数减半，最后用一次最优步长得到 $N^(-1)$ 尺度的界。各向同性部分由 $2p$ 阶矩自洽递推、线性大偏差界与好事件转移逐级提升。
]

在最优刚性下，经验谱分布与半圆律的 Kolmogorov–Smirnov 距离满足
$ op("sup")_x abs(F_(H_N)(x)-F_"sc"(x)) prec N^(-1) $，
其证明基于 Stieltjes 变换的矩形反演与对全部特征值的并界。特别地，GUE 与对称 Rademacher Wigner 矩阵都满足上述结论。

#remark[Stieltjes 变换的 Helffer–Sjöstrand 表示][
对 $bb(R)$ 上任意有限测度 $mu$，取在 $[-7/2,E]$ 上等于 $1$、在 $(-4,E+eta)$ 之外为零的分段五次 $C^2$ 光滑化示性函数，以及在 $[0,1/2]$ 上等于 $1$、在 $1$ 处为零的 $C^1$ 竖直截断函数，可得四项 Helffer–Sjöstrand 表示：光滑测试函数关于 $mu$ 的积分由 $m_mu$ 的实部、虚部及相应导数与截断的组合给出。特别地，$y mapsto y op("Im")m_mu(x+i y)$ 在 $y>0$ 上单调。
]

复 GUE 的特征值与 Dumitriu–Edelman 实对称三对角矩阵的特征值同分布（对角元为独立标准正态，次对角元为独立的 $chi$ 型分布），因此 $beta=2$ 的高斯系综可由实随机变量实现。另一方面，酉不变热半群在对角矩阵上的作用满足 Vandermonde 热方程，其径向 Laplace 算子的计算可由特征多项式的 $2 times 2$ 对角化完成。

== 随机矩阵的局部半圆律与谱边缘

设 $H$ 为 $N times N$ 厄米矩阵，谱参数 $z = E + i eta$，$eta > 0$。记预解式 $G(z) = (H - z I)^(-1)$，其归一化迹为 $m_H(z) = N^(-1) op("Tr") G(z)$。删去指标集 $T$ 所对应的行与列得到主子矩阵，其预解式记为 $G^{(T)}(z)$，并在被删去的行列处补零，使其仍为 $N times N$ 矩阵；这些补零的主子矩阵预解式是整个局部半圆律论证的基本对象。方差为 $1$ 的半圆律的 Stieltjes 变换 $m_"sc"(z)$ 是二次方程 $w^2 + z w + 1 = 0$ 在上半平面中具有正虚部的根。更一般地，中心为 $a$、方差为 $v$ 的半圆律由 $v w^2 + (z - a) w + 1 = 0$ 刻画，其稳定性分母 $2 v m_(a,v)(z) + (z - a)$ 的平方恰为 $(z - a)^2 - 4 v$，另一个位于下半平面的根为 $(v m_(a,v)(z))^(-1)$。

#definition[局部谱区域与控制尺度][给定 $epsilon, E_0, eta_0 > 0$，局部谱区域是
$ cal(D)_N = lr(\{ z in bb(C) | abs(op("Re") z) <= E_0 "、" N^(-1 + epsilon) <= eta <= eta_0 \}) $
而逐元局部半圆律的控制尺度是
$ Psi_N(z) = sqrt(frac(op("Im") m_"sc"(z), N eta)) + frac(1, N eta) $
]

局部律的证明建立在两类工具之上。其一是预解式的代数恒等式：Schur 补把对角元写成主子的二次型，Ward 恒等式把虚部与预解式平方的范数联系起来。其二是关于独立中心化随机变量的高阶矩估计：线性型、非对角二次型与双线性型的 $2p$ 阶矩由变量的 $L^(2p)$ 范数控制，由此经 Markov 不等式得到相应的尾部界；随机矩阵乘积空间上的部分期望与逐坐标替换则使这些估计可以逐行迭代。

#lemma[Schur 补与半圆稳定性][设 $A$ 为厄米矩阵，$a_i$ 为其第 $i$ 列删去第 $i$ 个分量所得的向量。则
$ op("Tr") G(z) - op("Tr") G^{(i)}(z) = G_(i i)(z) (1 + a_i^* G^{(i)}(z)^2 a_i) $
从而 $abs(op("Tr") G(z) - op("Tr") G^{(i)}(z)) <= eta^(-1)$；对任意向量 $v$ 有 Ward 恒等式
$ op("Im") (v^* G(z) v) = eta sum_j abs((G(z) v)_j)^2 $
若 $w$ 近似满足半圆方程，则 $abs(w - m_(a,v)(z)) <= abs(v w^2 + (z - a) w + 1) / eta$，且当 $v abs(w - m_(a,v)(z))$ 不超过稳定性分母模的一半时，误差由该分母控制。把 $m_A(z)$ 代入半圆方程，其残差被各行的 Schur 涨落之和按 $(N eta)^(-1)$ 的尺度控制。]

由上述引理，自洽方程 $m = - (z + m)^(-1)$ 在方差矩阵近似平坦时是稳定的：方差矩阵对 $ell^infinity$ 的收缩因子为 $1 - c_1 + (c_3 + 2 c_1) / N$，向量形式的自洽半圆稳定性即由此得到。对渐近广义 Wigner 矩阵，沿竖直方向做归纳式自举，并把逐元估计与涨落平均相结合，便得到逐元与平均意义下的最优局部律。

#theorem[最优局部半圆律][设 $(H_N)$ 为渐近广义 Wigner 矩阵序列，其方差矩阵满足一致平坦性 $0 < c_1 <= c_2$ 且行和亏损由 $c_3$ 控制，各元素具有次指数尾。则对任意 $epsilon, E_0, eta_0 > 0$、$delta, D > 0$，存在常数 $C$ 与 $N_0$，使得当 $N >= N_0$ 且 $z in cal(D)_N$ 时，以至少 $1 - C N^(-D)$ 的概率同时有
$ abs(m_(H_N)(z) - m_"sc"(z)) <= frac(N^delta, N eta), quad abs(G_(i j)(z) - delta_(i j) m_"sc"(z)) <= N^delta Psi_N(z) $
其中 $delta_(i j)$ 为 Kronecker 记号。]

#corollary[特征向量退局域化与特征值计数][在上述定理的条件下，以至少 $1 - C N^(-D)$ 的概率，$H_N$ 的任一对应于 $abs(lambda) <= E_0$ 的单位特征向量 $v$ 满足 $abs(v_i) <= sqrt(3) N^(-1/2 + epsilon/2)$；并且对所有 $abs(E) <= E_0$ 与 $N^(-1+epsilon) <= eta <= eta_0$，区间 $[E - eta, E + eta]$ 中的特征值所占比例被 $2 eta$ 加上一个由局部律误差给出的修正项控制。]

这些确定性估计本身也具有独立意义：对任意厄米矩阵，特征向量坐标的平方由对角预解式虚部控制，区间内特征值比例由 $2 eta op("Im") m_A(E + i eta)$ 控制；半圆变换满足 $abs(m_"sc"(z)) < 1$ 与 $abs(m_"sc"(z_1) - m_"sc"(z_2)) <= abs(z_1 - z_2) / (eta_1 eta_2)$。若全部特征值满足关于半圆分位数的刚性估计，则经验谱分布与半圆律的 Kolmogorov--Smirnov 距离被 $N$ 的负幂控制，其证明依赖于半圆密度在边缘处的显式比较不等式。沿远外区域 $E >= 10$ 的连续性链，再结合外区域局部律，可得最大特征值以压倒性概率不超过 $10$，并进一步得到谱边缘的精确界。

#remark[相关的确定性结果][方差为任意轮廓的实对称高斯矩阵，其算子范数具有超多项式尾部上界，并由 Borel--Cantelli 引理得到几乎处处的渐近上界；非对称情形通过分块矩阵 $mat(delim: "[", 0, M; M^T, 0)$ 的对称化归结为对称情形，且该对称化保持算子范数。在各向异性样本协方差方面，Silverstein 伴随 Stieltjes 变换在上半平面与负实轴上存在且唯一，在 $Sigma = I$ 时化为 Marchenko--Pastur 变换。Hastings--McLeod 意义下的 Painlevé II 方程 $q'' = x q + 2 q^3$ 的解给出 Tracy--Widom 分布的积分表示，其右尾以任意速率指数衰减；相应的 Gavish--Donoho 收缩子在 Marchenko--Pastur 边缘处仍关于参数连续。]

== 随机矩阵普适性与局部半圆律

#definition[广义 Wigner 矩阵][
设 $H = (H_(i j))_(1 <= i, j <= N)$ 为随机厄米矩阵，其上三角元素相互独立且均值为零。若存在常数 $0 < c_1 <= c_2$ 使得
$ c_1 / N <= bb(E) norm(H_(i j))^2 <= c_2 / N $
且每行方差之和等于 $1$，则称 $H$ 为广义 Wigner 矩阵；若只要求行和偏差不超过 $c_3 / N$（$c_3 >= 0$），则称为渐近广义 Wigner 矩阵。
]

实对称（$beta = 1$）与复厄米（$beta = 2$）给出两个对称类：前者要求全部矩阵元为实数，后者要求严格上三角元的实部与虚部相互独立且二阶矩相等；当 $N >= 2$ 且方差为正时，两者互不相容。高斯系综是基本例子：高斯酉系综是参数 $c_1 = c_2 = 1$ 的广义 Wigner 矩阵，其重标度矩阵元满足 $bb(P) lr(\{ norm(sqrt(N) H_(i j)) >= t \}) <= 2 e^(-t^2 / 2)$；高斯正交系综的行方差和为 $1 + 1/N$，是渐近广义 Wigner 矩阵，适当重标度后成为精确的广义 Wigner 矩阵。

半圆律是普适极限。方差为 $1$ 的标准半圆律支撑在 $[-2, 2]$ 上，密度为 $rho_"sc"(x) = (2 pi)^(-1) sqrt(4 - x^2)$，它在 $bb(R)$ 上积分为 $1$；其分布函数有显式表达式且处处可微，导数即为 $rho_"sc"$。中心化半圆律的 Stieltjes 变换满足方差缩放 $m_(0, v)(z) = v^(-1/2) m_(0, 1)(v^(-1/2) z)$。记分位数函数为 $gamma$，则它在 $(0, 1)$ 上反对称，且 $gamma'(u) = rho_"sc"(gamma(u))^(-1)$；第 $k$ 个经典位置为 $gamma_(N, k) = gamma(((N - k) - 1/2) / N)$，满足反射对称 $gamma_(N, N - 1 - k) = -gamma_(N, k)$，而 $N = 1$ 时唯一的经典位置为 $0$。

#lemma[次指数尾的矩界][
随机变量 $X$ 称为具有参数 $theta, B > 0$ 的次指数尾，若对一切 $t >= 0$ 有 $bb(P) lr(\{ norm(X) >= t \}) <= B e^(-t^theta)$。此时 $X$ 属于所有 $L^p$（$p > 0$），并且
$ integral norm(X)^p dif P <= B Gamma(p / theta + 1) $
反之，任意 Pareto 律都不具有次指数尾。
]

#proof[把尾界代入层状表示并交换积分次序；Pareto 律的尾为 $t^(-alpha)$ 阶，衰减过慢。]

高阶迹矩是控制谱范数的主要工具。把 $op("tr")(H^(2 k))$ 展开为对所有长度 $2 k$ 的闭迹求和；若一条闭迹所经过的每条无向边都至少出现两次，则称其为存活闭迹。树测地计数表明，访问 $t$ 个顶点的存活闭迹数目由只依赖 $k$ 的因子乘以 $N^t$ 控制。又 $norm(A)^(2 k) <= op("tr")(A^(2 k))$，于是 Markov 不等式给出谱范数的尾界。

#theorem[高阶迹矩界与谱范数尾][
设 $H$ 为实对称渐近 Wigner 矩阵，其上三角元素相互独立、中心化并具有有限 $2 k$ 阶矩。若 $norm(H_(i j)) <= M$ 且 $(2 k)^4 max(M^2, c_2 / N) <= c_2$，则
$ bb(E) op("tr")(H^(2 k)) <= (k + 1) N (16 c_2)^k $
因此对任意 $t > 4 sqrt(c_2)$ 与 $D > 0$，存在 $N_0$，使当 $N >= N_0$ 时
$ bb(P) lr(\{ norm(H) > t \}) <= N^(-D) $
]

#proof[将迹矩按闭迹展开后，存活闭迹的数目由树测地计数控制，其余闭迹因含有只经过一次的边而在取期望后消失；逐边取期望并按 $k$ 的幂次配对，对角项给出因子 $N$。所得矩界代入 Markov 不等式，并对 $k$ 作优化。]

Wigner 矩阵可以实现为上三角乘积空间上的函数。记 $cal(U)_N = lr(\{ (i, j) | 1 <= i <= j <= N \})$；由上三角实坐标可连续地重构出实对称矩阵，任意具有一致矩条件的实对称标准 Wigner 矩阵都与某个乘积测度下的重构矩阵同分布，高斯正交系综亦然。两个独立族的三角插值 $cos theta H_1 + sin theta H_2$ 仍属于标准 Wigner 族，其参数关于 $theta$ 一致。在复坐标情形，把第 $i$ 行与第 $i$ 列的坐标积掉得到部分期望 $E_i$，并令涨落算子 $Q_i = I - E_i$。

#proposition[行/列算子的性质][
在乘积测度下，对 $k >= 1$ 有
$ integral norm(E_i f)^k dif P <= integral norm(f)^k dif P, quad integral norm(Q_i f)^k dif P <= 2^k integral norm(f)^k dif P $
若 $g$ 不依赖第 $i$ 行与第 $i$ 列的任何坐标，则 $integral g Q_i f dif P = 0$。特别地，当 $i in T$ 时，$T$-子式 resolvent 的每个元素都不依赖第 $i$ 行与第 $i$ 列。
]

#proof[前两条由条件期望的压缩性与 $Q_i = I - E_i$ 推出；正交性则因 $E_i$ 保持不依赖第 $i$ 行与第 $i$ 列的函数。]

同一乘积空间上还成立线性大偏差不等式：若各坐标均值为零，且 $1 <= m <= 2 q$ 阶绝对矩不超过 $B >= 1$，则
$ integral (sum_a b_a x_a)^(2 q) dif P <= (q + 1)^(2 q + 1) B^q (sum_a b_a^2)^q $
复系数情形的常数多出因子 $2^(q + 1)$。

#theorem[局部半圆律][
设 $H$ 为渐近广义 Wigner 矩阵，$z = E + i eta$。在局部律区域 $N^(-1 + tau) <= eta <= tau^(-1)$、$abs(E) <= tau^(-1)$ 上，以趋于 $1$ 的概率同时成立：resolvent $G(z) = (H - z I)^(-1)$ 的逐元素界与二次平均界，迹平均 $N^(-1) op("tr") G(z) - m_"sc"(z)$ 的界，以及谱外区域上更尖锐的平均界；误差均由局部尺度给出。
]

#proof[先在有限谱格点上建立弱局部律，其误差尺度为 $N^(5 delta_1) (Phi(N, z) + (N eta)^(-1/4))$；再由竖直方向的连续性归纳、逐点集中与确定性竖直 bootstrap 把格点上的界转移到连续区域，最后用涨落平均把逐元素界提升为平均界。]

高斯酉系综的情形另有正交不变性：标准高斯乘积测度在正交变换下不变，由此得到谱的对称性以及迹平移的反集中估计，这些是耦合 Dyson 布朗运动分析体区特征值间距的基础。

#remark[Dumitriu–Edelman 变量替换的坐标部分][
交错双射把 $m + 1$ 个对角参数与 $m$ 个非对角参数排成 $2 m + 1$ 个坐标；配合单纯形体积与有序 Vandermonde 乘积 $product_(i < j) (x_i - x_j)$（在严格递减元组上为正），即得 Jacobi 行列式的三对角矩映射部分。
]

== Wishart 矩阵的精确谱律与软边缘极限

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$beta$ 相应地取 $1$ 或 $2$。元素独立同分布的标准高斯矩阵测度在左乘正交（或酉）矩阵下不变，向量 Euclid 范数的推前测度是 $chi$ 分布。相配的 Householder 反射 $U(v)$ 把向量 $v$ 映为 $norm(v) e_0$，本身是正交（或酉）矩阵，且逐元素可测。对矩阵的行与列反复施行这一反射并逐次分离首行首列，即得到 Dumitriu–Edelman 双对角化。

#theorem[Dumitriu–Edelman 双对角化][
  设 $X$ 为 $(m+1) times (d+m+1)$ 矩阵，其各行向量的乘积分布酉不变，范数服从自由度为 $beta n$ 的 $chi$ 分布。则存在正交（或酉）矩阵 $U, V$，其中 $U$ 固定 $e_0$，把 $X$ 化为下双对角矩阵 $B(x,y)$；其对角元 $x_i$ 与次对角元 $y_j$ 相互独立，分别服从自由度为 $beta(d+m+1-i)$ 与 $beta(m-j)$ 的 $chi$ 分布。特别地，$X X^*$ 与 $B(x,y) B(x,y)^*$ 酉相似。
]
#proof[每一步只用一个 Householder 反射把首行（或首列）旋到坐标轴上；高斯测度的正交/酉不变性保证余下的子矩阵仍是独立高斯矩阵，于是可递归进行，最后由各步的独立性读出各 $chi$ 分布的自由度。]

双对角化把谱问题化为三对角 Gram 矩阵。记
$ L_k^((d))(x) = sum_(j=0)^k (-1)^j binom(k+d, k-j) x^j / j! $
为连带 Laguerre 多项式，并令
$ phi_k^((d))(x) = sqrt(k! / (k+d)!) x^(d/2) e^(-x/2) L_k^((d))(x) $。
函数族 $phi_k^((d))$ 在 $L^2(0,infinity)$ 中标准正交，Christoffel–Darboux 核
$ K_N^((d))(x,y) = sum_(k<N) phi_k^((d))(x) phi_k^((d))(y) $
满足代数恒等式及其积分表示；半移位函数 $psi_k^((d))(x) = x^(-1/2) phi_k^((d))(x)$ 满足 $x psi_k^((d))$ 的导数递推。

#theorem[Laguerre $beta$-系综的精确特征值律][
  对任意 $beta >= 1$，设 $(x,y)$ 服从上述独立 $chi$ 乘积测度。则 $B(x,y) B(x,y)^*$ 的降序特征值在正 Weyl 腔
  $ lr(\{ lambda in bb(R)^(m+1) | 0 < lambda_1 < dots < lambda_(m+1) \}) $
  上的联合密度正比于
  $ product_i lambda_i^(beta(d+1)/2 - 1) e^(-lambda_i/2) product_(i<j) abs(lambda_j - lambda_i)^beta $；
  对置换不变的被积函数，积分可对称化到整个正象限上，只差一个阶乘因子。
]
#proof[把 $(x,y)$ 依次映为 Gram 矩阵的对角元与次对角元，再由实对称矩阵的谱定理映为特征值与特征向量的首分量。两个映射的 Jacobian 由列成对出现的合流 Vandermonde 行列式给出，对特征向量部分积分后恰好留下 $abs(Delta)^beta$；谱矩映射在正象限上的像与特征值区域的像相同，故换元是双射。]

实与复的高斯 Wishart 矩阵最大特征值的分布函数由此写成上述权重在正象限上积分之比，$beta=1$ 与 $beta=2$ 分别给出 LOE 与 LUE 的精确分布。实对称情形还带有 Pfaffian 结构：偶数阶矩阵的 Pfaffian 满足合同律与 Cayley 恒等式 $op("Pf")(A)^2 = op("det")(A)$，并有 de Bruijn 型的积分恒等式。

极限一侧需要 Fredholm 行列式。对 $(s,infinity)$ 上的核 $K$，令
$ op("det")(I-K)_(L^2(s,infinity)) = sum_(k>=0) (-1)^k / k! integral_((s,infinity)^k) op("det")(K(x_i,x_j)) dif x_1 dots dif x_k $。
Hadamard 不等式给出各阶项的控制，于是在逐点收敛加一致行指数界 $abs(K_n(x,y)) <= A e^(-c x)$ 下，由控制收敛定理得到 Fredholm 行列式的连续性；分段常数核的 Fredholm 行列式恰为相应有限矩阵的 $op("det")(I-M)$。

#theorem[有限秩 Fredholm 恒等式][
  设 $K(x,y) = sum_(r<N) f_r(x) g_r(y)$，且每个乘积 $f_i g_j$ 在 $(s,infinity)$ 上可积。令 $G_(i j) = integral_s^infinity f_i(t) g_j(t) dif t$。则 $K$ 在 $(s,infinity)$ 上的 Fredholm 行列式等于 $op("det")(I-G)$。
]
#proof[Andréief 恒等式把第 $k$ 阶 Fredholm 项化为 Gram 矩阵 $G$ 的 $k$ 阶主子式之和，再按 $op("det")(I-M)$ 的主子式展开求和即得。]

软边缘由 Airy 函数控制。对任意 $c>0$，
$ "Ai"(x) = 1/(2 pi) integral_(-infinity)^infinity e^((c+i t)^3/3 - x(c+i t)) dif t $，
对其求导可得导数的同类表示。取 $c = sqrt(x)$ 得超指数衰减
$ abs("Ai"(x)) <= 1/(2 sqrt(pi) x^(1/4)) e^(-2/3 x^(3/2)) $（$x>0$）；Airy 核有半直线表示
$ K_"Ai"(x,y) = integral_0^infinity "Ai"(x+t) "Ai"(y+t) dif t $
以及全局指数界。

#theorem[Ferrari–Spohn 分解][
  设 $F_1$ 为 GOE 的 Tracy–Widom 分布函数。则对每个 $s in bb(R)$，
  $ op("det")(I - K_"Ai" - "Ai"(x)(1 - integral_y^infinity "Ai"(u) dif u))_(L^2(s,infinity)) = F_1(s)^2 $，
  并且 $F_1(s) >= 0$。
]
#proof[竖直直线围道积分给出 Airy 函数的指数衰减，据此 Airy 核的 Hankel 型二次型可由 $L^2$ 范数控制，从而得到 $F_1$ 的非负性；秩一扰动的 Fredholm 行列式按 Fredholm 展开逐阶计算，化为同一因子的平方。]

#theorem[LUE 软边缘极限][
  设 $N -> infinity$ 且 $N/(N+d) -> gamma > 0$。在软边缘中心
  $ mu_(N,d) = (sqrt(N+d) + sqrt(N))^2 $
  与尺度
  $ sigma_(N,d) = (sqrt(N+d) + sqrt(N))((N+d)^(-1/2) + N^(-1/2))^(1/3) $
  下，复高斯 Wishart 矩阵最大特征值的分布函数收敛，其极限为 Airy 核的 Fredholm 行列式。
]
#proof[有限 $N$ 时，最大特征值分布函数之比等于 Laguerre 核 $K_N^((d))$ 的 Fredholm 行列式。鞍点估计与圆周围道积分给出该核在软边缘尺度下的一致指数界与逐点 Airy 极限，再由 Fredholm 行列式的控制收敛定理取极限。]

#remark[带尖峰的样本协方差][
  设总体协方差为 $Sigma = I_p + V op("diag")(theta) V^*$，即单位体加有限秩扰动，样本协方差为 $Q = Sigma^(1/2) X X^* Sigma^(1/2)$。其排序后的最大特征值与相应的规范特征向量可按软边缘 Airy 尺度重标定；软边缘参数与 Marchenko–Pastur 上边缘及其尺度在 $p <= n$ 与 $n <= p$ 两种情形下均精确匹配。
]

== 广义 Wigner 矩阵的局部半圆律与谱刚性

设 $H$ 为 $N times N$ 实对称矩阵，其上三角元素相互独立、均值为零、方差为 $1/N$，并带一致的次高斯尾界。分析准备有二，其一是凸分析。

#definition[强凸势][设 $Omega subset.eq bb(R)^d$ 为开凸集，$c > 0$。若 $V$ 对 $x, y in Omega$ 与 $0 <= theta <= 1$ 满足
  $ V((1 - theta) x + theta y) <= (1 - theta) V(x) + theta V(y) - (c/2) theta (1 - theta) norm(x - y)^2 $，
  则称 $V$ 在 $Omega$ 上 $c$-强凸。]

#theorem[Bakry–Émery 对数 Sobolev 不等式][设 $mu$ 是 $Omega$ 上密度为 $e^(-V)$ 的概率测度，$V$ 为 $c$-强凸的可测势。则对任意 $C^1$ 函数 $f$，
  $ integral f^2 log f^2 dif mu - (integral f^2 dif mu) log (integral f^2 dif mu) <= (2/c) integral norm(nabla f)^2 dif mu $。]

#proof[由 Prékopa–Leindler 不等式经下卷积论证得到，先对有界 Lipschitz 函数证明，再用逼近过渡。]

其二是区间 $[s_L, s_R]$ 上不需主值的正则化 Hilbert 变换
$ cal(H) g (x) = integral_(s_L)^(s_R) (g(t) - g(x))/(x - t) dif t + g(x) log ((x - s_L)/(s_R - x)) $
及其二阶差商积分；它们在反射与仿射变换下不变并满足精确的求导恒等式，用于半圆密度时给出 Stieltjes 变换的显式恒等式。

实对称矩阵与上三角实坐标一一对应，独立的上三角元素被推前为乘积测度，渐近 Wigner 条件在此坐标化下保持不变；矩条件较弱的系综则作截断与中心化。所需尾界由次高斯偶数阶矩界、复线性组合的尾界以及复二次型与双线性型的 Hanson–Wright 不等式提供。

记 $G(z) = (H - z I)^(-1)$，$G^(i)$ 为删去第 $i$ 行与第 $i$ 列所得的预解式。确定性代数给出逐元素界 $norm(G_(i j)(z)) <= 1/op("Im") z$、谱参数的 Lipschitz 界、Ward 恒等式与 Schur 恒等式 $G_(j k) - G_(j k)^(i) = G_(j i) G_(i k)/G_(i i)$（$j, k != i$），以及自洽方程 $G_(i i)(z + sum_j S_(i j) G_(j j) - r_i) = -1$，其中误差 $r_i$ 由二次涨落、加权主小偏移与 $S_(i i) G_(i i)$ 组成。

#theorem[自归一化条件 Schur 尾界][设次高斯参数为 $K$，$op("Im") z > 0$，$j != i$。则事件
  $ norm( sum_(a != i) G_(j a)^(i) H_(a i) ) >= t sqrt(K op("Im") G_(j j)^(i) / op("Im") z) $
  的概率由次高斯型尾界控制，常数只依赖 $K$，无需对 $G^(i)$ 作先验截断；二次型涨落 $chevron.l a_i, G^(i) a_i chevron.r - sum_(j != i) S_(i j) G_(j j)^(i)$ 在阈值 $u K sqrt(op("Im") op("tr") G^(i)/op("Im") z)$（$u >= 64$）下有同类型尾界。]

#proof[条件于第 $i$ 行以外的元素，$G^(i)$ 是确定的；线性情形用复线性组合的尾界并以 Ward 恒等式归一化，二次情形用条件 Hanson–Wright 不等式。]

涨落平均用到乘积测度上的行条件期望与涨落投影 $P_A = sum_(B subset.eq A) (-1)^(abs(B)) E_B$，这些投影两两交换。Schur 展开把 $P_A$ 作用到预解式对角元的倒数上，表示为至多 $(4 abs(A) + 1)^(abs(A))$ 个单项式之和；配合 Hölder 不等式与孤立指标计数得到二次涨落的高阶矩界，常数与维数无关。

确定性稳定性给出半圆变换的外部下界、判别式对虚部的控制与对角偏差的线性稳定性。结合自归一化尾界与逐点 Schur 误差估计，先自举出 $op("Im") G_(j j)^(i) <= 2 op("Im") G_(j j)$，再沿虚轴以步长 $N^(-5)$ 的格点归纳得到弱局部律；在 $N^(-4)$ 网格上做一步改进并结合涨落平均，得到最优平均局部律。

#theorem[弱局部半圆律与最优平均局部律][设 $H$ 为独立实对称广义 Wigner 矩阵，$eta_"min" <= op("Im") z <= eta_"max"$。则存在概率随 $N$ 与 $eta_"min"$ 多项式小的坏事件，在其补集上
  $ abs(m_N (z) - m_"sc" (z)) <= C/(N op("Im") z) $
  对矩形区域内的 $z$ 一致成立，$m_N = N^(-1) op("tr") G$；逐元素弱局部律以同一尺度成立，平均局部律达到最优阶。]

#proof[先在网格点上用自归一化 Schur 尾界估计好事件的概率，再用预解式关于谱参数的 Lipschitz 界延拓到整个矩形。]

谱计数函数由一维反正切矩形恒等式控制：$op("Im") m_mu (x + upright(i) y)$ 沿实轴区间的积分等于 Poisson 核的反正切积分，实部沿虚轴的积分给出相应差值。代入最优平均局部律，得经验分布函数与半圆分布函数之差为 $1/N$ 量级。外部排除先由粗算子范数尾界给出中等尺度排除，再由外部稳定性得到尖锐谱边排除 $abs(lambda_k) <= 2 + N^(-2/3 + 3 tau)$。

#theorem[最优谱刚性][设特征值均落在 $[-3, 3]$ 内，且经验分布函数与半圆分布函数之差在 $[-3, 3]$ 上被 $M/N$ 控制。记 $gamma_(N, k)$ 为经典位置，则
  $ abs(lambda_k - gamma_(N, k)) <= C N^(4 tau) hat(k)^(-1/3) N^(-2/3) $，
  从而 $ sum_k (lambda_k - gamma_(N, k))^2 <= C' N^(-1 + 8 tau) $。对次高斯系综与有界元素系综，存在事件使局部半圆律与刚性同时成立，且 $bb(E)[sum_k (lambda_k - gamma_(N, k))^2] <= C'' N^(-1 + 9 tau)$。]

#proof[把计数函数界与谱边排除结合，把每个特征值夹在相邻的半圆分位数之间；逐点界平方求和得 $L^2$ 界，期望情形再用坏事件的概率估计。]

高斯正交系综是基线系综：实对称矩阵由对角与严格上三角坐标参数化，上三角元素独立，对角方差为 $2/N$，非对角方差为 $1/N$，系综有显式的高斯密度，特征值重合的轨迹测度为零。实反对称矩阵上的 Cayley 变换 $K mapsto 2 (I - K)^(-1) - I$ 给出正交群中单位元邻域的坐标图，它在 Weyl 腔与 Cayley 盒的乘积上单射。

#theorem[高斯正交系综的 Weyl 积分公式][在上述坐标图上换元，系综上的积分化为 Weyl 腔上的积分，常数由 Haar 纤维的重数、Cayley 盒上 Jacobi 行列式绝对值的积分与特征值映射的 Jacobi 行列式给出；特征值的边缘密度由矩阵的高斯权重与 Vandermonde 行列式的乘积给出。]

#proof[用 Haar 测度的平移不变性把正交作用化为坐标变换，再以 Jacobi 行列式与纤维重数计算积分。]

以上结论经逐元素测度的桥接传递到一般系综：截断的广义 Wigner 矩阵、Ornstein–Uhlenbeck 正则化的三阶矩匹配系综与高斯正交系综在乘积空间上相互比较。

== 随机游走的常返性、符号振荡与 Green 核

设 $(X_i)_(i in bb(N))$ 是概率空间上的一列独立同分布实值随机变量，记部分和 $S_n = sum_(i<n) X_i$。称游走常返，若对每个 $epsilon > 0$，部分和几乎必然无穷多次落入区间 $(-epsilon, epsilon)$。

#theorem[Chung–Fuchs 判别法][
若对每个 $delta > 0$，访问概率之和 $sum_(m>=1) P(abs(S_m) < delta)$ 发散，则对每个 $epsilon > 0$，部分和几乎必然无穷多次返回 $(-epsilon, epsilon)$。
]

#proof[有限时域的更新不等式把“始终不进入邻域”的概率与截断的访问概率之和联系起来；令时域趋于无穷，不可和性迫使该概率为零。]

不可和性假设不能省去：恒等于 $1$ 的确定性增量给出独立同分布却非常返的游走。

#corollary[柯西游走与零均值游走的常返性][
若增量的特征函数为 $phi(t) = exp(-abs(t))$，则游走常返；更一般地，若 $X_0$ 可积且均值为零，则对每个 $epsilon > 0$，部分和几乎必然无穷多次返回 $(-epsilon, epsilon)$，并且几乎必然 $0$ 是序列 $(S_n)$ 的聚点。
]

#proof[尺度为 $gamma$ 的对称柯西分布的 $m$ 重卷积仍是柯西分布，故 $P(abs(S_m) < r) = (2/pi) op("arctan")(r/(m gamma))$，其和发散；对可积零均值情形，则由截断特征函数的展开得到访问概率的不可和性。两者均代入判别法。]

记持久概率 $q = P(forall k >= 1, S_k <= 0)$，并考虑 Spitzer 级数 $sum_(k>=1) P(S_k > 0)/k$。

记持久概率 $q = P(forall k >= 1, S_k <= 0)$。由生存概率生成函数的对偶性与有限截断的指数上界可得 Spitzer 二分：$q > 0$ 当且仅当级数 $sum_(k>=1) P(S_k > 0)/k$ 收敛，此时 $q = exp(-sum_(k>=1) P(S_k > 0)/k)$。若增量可积、均值为零且不退化，则该级数发散，因而 $q = 0$，并且由弱生存概率的消失及其关于取负的对偶形式可知，几乎必然 $S_n > 0$ 与 $S_n < 0$ 都出现无穷多次。

负漂移时该级数收敛，因而持久概率严格为正。

#theorem[Pólya 维数定理][
设 $d$ 维整数格点 $bb(Z)^d$ 上的简单对称随机游走从 $x$ 出发。它在 $x$ 处常返当且仅当 $d <= 2$。当 $d <= 2$ 时，从任意初始分布出发，几乎每条轨道无穷多次访问每个格点；当 $d >= 3$ 时，几乎每条轨道对每个格点只访问有限次。
]

#proof[对坐标的平衡符号轮廓作多项式分解，得到平方和集中界 $sum_k p_d (n,k)^2 <= d/(n+1)$，故 $d >= 3$ 时返回概率以 $(n+1)^(-3/2)$ 的阶衰减，Green 级数收敛；$d <= 2$ 时 Green 级数发散，再由常返性的级数刻画得出结论。]

#theorem[图上的常返性判别][
设 $G$ 是连通的局部有限简单图，其简单随机游走在相邻顶点间的转移概率为 $op("deg")(x)^(-1)$。若 $G$ 的度有界且某基点处的球体积呈线性增长，则 $G$ 常返；更一般地，若 $G$ 拟等距嵌入 $bb(R)$，则 $G$ 常返。常返性对图同构、连通子图以及保持边的单射同态封闭。
]

#proof[常返性等价于单位电导网络到无穷远的有效电导为零，也等价于每个顶点的常返性。把有限支撑的势截断到 $[0,1]$ 不增加 Dirichlet 能量，由此得到变分刻画；Rayleigh 单调性给出子图与单射同态的结论，线性球体积增长则可构造能量趋于零的截断势。]

在非常返情形，Green 函数在极点之外离散调和，在极点处的离散 Laplace 算子取值为 $op("deg")(o)$；它是具有这一性质的非负离散超调和函数中最小的，且其下确界为零。

对称懒惰游走（步长取 $-1,0,1$，概率分别为 $q/2$、$1-q$、$q/2$）满足一致障碍回避界 $P(forall k <= n, S_k < 1) <= 2/sqrt(q(n+1))$。反射游走 $W_(t+1) = max(0, W_t + X_t)$ 满足 Skorokhod 表示 $W_t = max_(0 <= m <= t) (S_t - S_m)$，并由此得到二阶矩与 $(1+gamma)$ 阶矩的界。非负独立同分布增量若期望无穷，则几乎必然 $op("limsup")_n X_n/S_n = infinity$；格点游走留在半径 $R$ 的立方体内的概率有下界 $exp(-c n/R^2)$。

指数倾斜与鞍点法给出整数上取值随机变量的局部极限定理：对 $eta({0}) > 0$ 的分布，$m(b) = b G'(b)/G(b)$ 在 $[0,1)$ 上严格递增，倾斜分布的均值为 $m(b)$、方差为 $b m'(b)$，在步数作 $O(1)$ 平移时鞍点保持 $O(1/n)$ 的稳定性。在紧空间上的半群作用与连续加性上同调方面，唯一平稳测度保证 Breiman 遍历定理与 Benoist–Quint 的大数定律及中心极限定理成立。

== 带屏障的随机游走与激活随机游走

设 $(xi_i)_(i >= 0)$ 是概率空间 $(Omega, P)$ 上的一列 $bb(N)$ 值步长，记 $S_k = sum_(i < k) xi_i$。给定屏障 $n in bb(N)$，屏障游走从 $0$ 出发，在第 $i$ 步当且仅当当前位置与 $xi_i$ 之和仍严格小于 $n$ 时接受这一步，否则保持不动。

#definition[跳数、首超时间与更新权][
  记 $X_i$ 为屏障游走在时刻 $i$ 的位置。被接受的跳数 $M_n$ 是集合 $lr(\{ i : X_i + xi_i < n \})$ 的基数，首超时间 $tau_n = op("inf") lr(\{ i >= 1 : n <= S_i \})$，欠跳量 $U_n = n - S_(tau_n - 1)$。对 $k in bb(N)$，更新权为 $u(k) = sum_(m >= 0) P(S_m = k)$，更新函数为 $V(n) = sum_(k < n) u(k)$。
]

#lemma[路径分解][
  若所有步长满足 $xi_i >= 1$，则 $X_i < n$ 恒成立，被接受的时刻只有有限多个，且 $1 <= tau_n <= n$、$1 <= U_n <= n$、$M_n < n$。对 $n >= 1$ 还有精确的耦合恒等式：$M_n$ 等于 $tau_n - 1$ 加上由时刻 $tau_n$ 之后的步长重新开始的屏障游走的跳数。去掉正性假设时这些结论失效。
]

#proof[
  位置始终留在屏障之下，是因为被接受的步不越过 $n$。正步长使位置严格递增，故被接受的步至多 $n - 1$ 个，而未停止的部分和至多经过 $n$ 步便越过 $n$。耦合恒等式由在首超时刻把路径切成两段并对后一段作平移得到。
]

#theorem[更新结构与弱大数律][
  设步长独立同分布且 $xi_0 >= 1$ 几乎必然。则 $M_n$ 与 $tau_n$ 的分布只依赖于单步分布，更新权满足 $u(0) = 1$ 与 $u(k) <= 1$，并且对 $1 <= k <= n$ 有
  $ bb(E)[tau_n] = V(n), quad P(U_n = k) = u(n - k) P(xi_0 >= k), quad V(b) - V(a) <= V(b - a) quad (a <= b). $
  按首步取值作条件化还给出 $P(xi_0 < n) bb(E)[M_n] = P(xi_0 < n) + sum_(1 <= k < n) P(xi_0 = k) bb(E)[M_(n - k)]$。若截尾均值与某个缓变函数 $ell$ 渐近等价，则两个期望的一阶渐近由 $ell$ 决定，且
  $ M_n / bb(E)[M_n] -> 1 quad "与" quad tau_n / bb(E)[tau_n] -> 1 quad "依概率". $
]

#proof[
  独立同分布使更新权成为首超时间分布的离散卷积核，首步条件化给出更新方程；欠跳分布则由强马氏性在首超时刻的分解得到，次可加性来自更新权在平移下的分解。弱大数律由缓变截尾均值下的矩估计推出。
]

设 $P(xi_0 >= n) tilde.eq ell(n) / n$，其中 $ell$ 缓变而不必可测。取尺度函数 $c$ 使 $x P(xi_0 >= c(x)) -> 1$，中心化函数为 $phi(x) = x integral_0^(c(x)) P(xi_0 > y) dif y$。若 $X$ 服从偏谱负的 $1$-稳定律，其特征函数为 $exp(i t log abs(t) - frac(pi, 2) abs(t))$。广义中心极限定理断言 $lr((sum_(i < k) xi_i - phi(k)) / c(k))$ 依分布收敛到 $-(X + gamma)$，在分子中补上 $gamma c(k)$ 后极限为 $-X$。

#theorem[非对称柯西吸引域中的首达与跳数极限][
  设步长独立同分布且取正整数值，$P(xi_0 >= n) tilde.eq ell(n) / n$，并取 $b$、$a$ 满足 $phi(b(x)) tilde.eq x$ 与 $a(x) tilde.eq x^(-1) b(x) c(b(x))$。若二阶中心化条件 $(n - phi(b(n)) + gamma c(b(n))) / c(b(n)) -> 0$ 成立，则
  $ (tau_n - b(n)) / a(n) quad "与" quad (M_n - b(n)) / a(n) $
  均依分布收敛，其特征函数逐点收敛；欠跳量在相应归一化下依概率收敛。
]

#proof[
  先由尺度关系建立尾概率的双侧 Potter 界与截断尾层表示，再用特征函数法处理部分和，最后以强马氏分解把结论传给 $tau_n$ 与 $M_n$。
]

离散柯西尾分布取质量 $1 / (k(k + 1))$（$k >= 1$），其尾概率恰为 $P(xi >= n) = 1 / n$。此时取 $c(x) = x$、$b(x) = x / log x + x log log x / (log x)^2$、$a(x) = x / (log x)^2$，上述定理的结论成立；若丢掉二阶项 $x log log x / (log x)^2$，一阶渐近全部保留而结论不再成立。

转向激活随机游走。设 $eta_0 : bb(Z)^d -> bb(N)$ 为初始粒子构型，其初始律 $nu$ 平移不变或遍历，密度记为 $zeta$。每个格点带有一叠指令：粒子沿最近邻方向移动，或以参数 $lambda$ 休眠；超过容量的格点不稳定。确定性冻结动力学中，每个格点永久保留最先到达的粒子，其余粒子依次沿该点尚未用过的方向走出。标记同步过程为每个粒子指定标号，其位置与移动计数具有二次因果锥局部性；Cesàro 核 $I_(K, T)$ 统计前 $K$ 次移动中访问原点的平均次数。

#theorem[超临界活动性与阈值比较][
  对任意维数 $d >= 1$ 与任意休眠参数 $lambda$，密度 $zeta > 1$ 的遍历初始律使过程几乎必然永不固定。因此临界密度满足 $zeta_c(d, lambda) <= 1$，且密度大于 $zeta_c(d, lambda)$ 的遍历初始律几乎必然保持活动。此外，$zeta_c(d, lambda)$ 不超过盒子 $lr([1, L]^d)$ 上的一致驱动有界链阈值密度。
]

#proof[
  冻结动力学与独立简单随机游走之间的有限组合双射给出原点处未安置粒子数的二阶矩一致上界，由此得到超临界活动性。有界链比较则借助泊松–多项式稀疏化恒等式，把无限体积的固定性问题化为有限盒子上的期望比较。
]

#theorem[亚临界固定性与质量守恒][
  设 $d >= 1$。若强度为 $r$ 的齐次泊松初始律几乎必然局部固定，则密度 $zeta < r$ 的遍历初始律也几乎必然局部固定；若该泊松初始律几乎必然保持活动，则密度 $zeta > r$ 的遍历初始律亦然。特别地，密度严格小于 $zeta_c(d, lambda)$ 的遍历初始律几乎必然局部固定。若初始律平移不变且可积，并且几乎必然局部固定，则终端睡眠构型在原点的期望粒子数等于初始密度；遍历情形下至少有 $zeta$ 不超过该期望。
]

#proof[
  在两个乘积测度之间作保持密度的耦合即可得到泊松比较；对同步的容量过剩预倾倒过程应用最小作用原理，可得无限时间倾倒计数几乎必然有限。质量守恒则由 Cesàro 核的二阶矩界与局部固定下的确定性倾倒上界推出。
]

== 电网络、循环游程与环面热核

设 $V$ 为有限顶点集。对称非负的边权函数决定一个电导网络，并进而决定一个可逆的随机游走。

#definition[电导网络与电导随机游走][
设 $c : V times V -> bb(R)_(>= 0)$ 满足 $c(x,y) = c(y,x)$。称 $pi_c(x) = sum_y c(x,y)$ 为顶点 $x$ 的电导，$C_"tot"(c) = sum_x pi_c(x)$ 为总电导。电导随机游走从 $x$ 出发以概率 $c(x,y) slash pi_c(x)$ 跳到 $y$，当 $pi_c(x) = 0$ 时停留在 $x$；总电导为正时，测度 $pi_c$ 归一化为概率测度。有限简单图的单位电导网络在相邻顶点间取 $1$、其余取 $0$，此时 $pi_c(x)$ 是 $x$ 的度数，$C_"tot"(c)$ 是边数的两倍。
]

#theorem[Dirichlet 变分原理与 Rayleigh 单调性][
对 $f, g : V -> bb(R)$ 令
$ cal(E)_c(f,g) = 1/2 sum_x sum_y c(x,y)(f(x)-f(y))(g(x)-g(y)) , quad cal(E)_c(f) = cal(E)_c(f,f) >= 0 . $
则对任意 $x, y$ 有 $pi_c(x) K_c(x,y) = pi_c(y) K_c(y,x)$，故随机游走关于 $pi_c$ 可逆，$pi_c$ 是其不变测度；并且成立分部求和公式
$ cal(E)_c(f,g) = sum_x pi_c(x) f(x)(g(x) - (P_c g)(x)) , $
其中 $(P_c g)(x) = sum_y K_c(x,y) g(y)$。对不交的 $A, B subset V$，令 $cal(V)(A,B)$ 为在 $A$ 上取 $1$、在 $B$ 上取 $0$ 的函数全体，定义有效电导
$ C_"eff"(c; A, B) = inf_(f in cal(V)(A,B)) cal(E)_c(f) . $
若 $h in cal(V)(A,B)$ 在 $A union B$ 之外调和，则 $C_"eff"(c;A,B) = cal(E)_c(h)$，且任意 $f in cal(V)(A,B)$ 满足 $cal(E)_c(f) = cal(E)_c(h) + cal(E)_c(f-h)$。此外 $C_"eff"(c;A,B) = C_"eff"(c;B,A)$，并且 $c <= c'$ 蕴含 $C_"eff"(c;A,B) <= C_"eff"(c';A,B)$。
]
#proof[可逆性与分部求和公式由有限和的重排得到；调和性使交叉项消失，能量正交分解，变分刻画随即给出取到性与单调性。]

命中时间给出变分问题的概率解释。

#theorem[通勤时间与常返判别][
设 $a != b$，并设从每个顶点出发到达 $a$、$b$ 的平均命中时间有限。记 $R_"eff"(a,b) = C_"eff"(c; {a},{b})^(-1)$，$kappa(a,b)$ 为通勤时间，则
$ kappa(a,b) = C_"tot"(c) R_"eff"(a,b) . $
特别地，连通有限简单图上的通勤时间等于边数的两倍乘以有效电阻。又 $x |-> bb(P)_x(tau_A < tau_B)$ 正是变分原理中取到下确界的调和函数，而 $C_"eff"(c;{a},B) = pi_c(a) bb(P)_a(tau_B < tau_a^+)$。在可数、连通、局部有限的电导网络上，以 $C_infinity(a)$ 记从 $a$ 到无穷远的有效电导，即满足 $f(a) = 1$ 且支集有限的势函数的能量之下确界，则游走在 $a$ 处常返当且仅当 $C_infinity(a) = 0$。
]
#proof[前两个等式由调和函数的唯一性与分部求和公式对首达概率函数作内积得到。常返判别把无穷远问题化为有限 Dirichlet 问题的极限，并借助单位流的 Cauchy–Schwarz 估计建立两侧的不等式。]

变分观点有两处延伸。其一是极值长度：使 $V_1$ 到 $V_2$ 的每条路径长度至少为 $1$ 的边度量称为容许的，其加权平方能量之下确界的倒数给出电阻的变分版本；顶点度量给出顶点极值长度，它在顶点电导一致有界时与边电阻可比，并蕴含抛物性、极值常返性与离散 Liouville 性质之间的关系。其二是有限区域上的 Dirichlet 问题，其解由接地矩阵的可逆性保证存在、唯一，并光滑依赖于参数。

#theorem[Kemperman 循环引理][
设 $n >= 1$，$x = (x_0, dots, x_(n-1)) in bb(Z)^n$，前缀和为 $S_k = sum_(i<k) x_i$。若每个 $x_i >= -1$ 且 $S_n = -m$，其中 $m >= 1$，则恰有 $m$ 个循环移位使 $-m$ 在第 $n$ 步才首次被击中。当 $m = 1$ 时无需下界条件，恰有一个这样的移位。若 $S_n > 0$，则使全部正时刻前缀和严格为正的循环移位至多有 $min(S_n, n)$ 个；若 $S_n <= 0$，则一个也没有。
]
#proof[在每个移位上考察前缀和的最小值及其首次达到的位置，即得计数；$m = 1$ 时归结为唯一性，严格正的情形是同一计数论证的对偶形式。]

对循环移位不变的增量，上述计数给出首次击中概率与移位存在性概率之间的等式及其条件期望的相应上界。

这一引理被用来研究中心化的 Poisson(1) 随机游走 $S_k = sum_(i<k)(X_i - 1)$ 在条件 $tau_(-1) = n+1$ 下的游程。Borel 权 $w_m$ 满足 $w_m approx m^(-3/2)$。在时刻 $k$ 处把游程拆成非负桥与后缀首次击中两部分，得到精确的分裂公式；记 $q(k,d)$ 为长度 $k$、终点为 $d$ 的非负桥概率，则 $q(k,d) <= C d k^(-3/2)$ 且 $sum_(x <= d <= n) d q(k,d) <= C e^(-x/(8 sqrt(k)))$，游程的点质量与尾概率估计由此推出。

在有限强连通有向图上，各顶点的出边权重相互独立地服从 Dirichlet 分布时，得到乘积环境测度。

#theorem[Dirichlet 环境的统计可逆性][
设 $G$ 为有限强连通有向图，边权 $a$ 严格为正，且在每个顶点处无散度，即入权之和等于出权之和。记 $bb(P)_a$ 为相应的乘积 Dirichlet 环境测度，$tilde(omega)$ 为由平稳分布给出的时间反转环境。则 $tilde(omega)$ 在 $bb(P)_a$ 下的分布仍为 $bb(P)_a$，且任意闭轨道的退火概率等于其时间反转的退火概率。零散度假设不可去：在三顶点的强连通图上取 $a(0,1) = 2$、其余为 $1$，则上述分布等式失效。
]
#proof[无散度条件使 Dirichlet 混合矩化为顶点度与边权的 Gamma 比值之积；闭游程的弧计数在反转下守恒，故两侧矩相等。]

最后考虑 $d$ 维有限环面。

#theorem[环面热核与局部极限定理][
设 $T_(d,N) = (bb(Z) slash N bb(Z))^d$，$3 <= N$，并令 $gamma_N = 1 - cos(2 pi slash N)$。热核 $p_t$ 关于均匀分布 $pi$ 可逆，并按坐标分解为 $d$ 个一维核的乘积。相对密度 $u_t(x) = p_t(0,x) slash pi(x)$ 的 Dirichlet 型满足
$ cal(E)_(d,N)(u_t) = sum_(m != 0) Lambda_m e^(-2 Lambda_m t) , quad integral_0^infinity 2 cal(E)_(d,N)(u_t) dif t = N^d - 1 , $
其中 $Lambda_m = sum_i (1 - cos(2 pi m_i slash N))$。在扩散时间尺度上，重标后的热核在任意紧时间区间内一致地以 $O(1 slash N)$ 的误差逼近连续环面的热核。
]
#proof[一维情形由余弦变换对角化，多维情形由张量分解得到；求和与积分的交换由有限性保证，局部极限定理则把离散 Fourier 展开与连续核的 Riemann 和作比较。]

== 整数格点上的随机游走与局部极限定理

设 $d >= 1$，状态空间为 $bb(Z)^d$，$e_1, dots, e_d$ 为标准基向量。简单对称格点游走每步等概率走到 $x plus.minus e_i$（$1 <= i <= d$），其转移核记为 $P$。它具有平移不变性与对称性：$P^m(x, y)$ 只依赖 $y - x$，且 $P^m(x, y) = P^m(y, x)$。计数测度对 $P$ 既不变又可逆，每个状态的周期为 $2$，奇数步的返回概率为零。转移概率可写成词计数形式：凡坐标与符号序列的位移之和为 $y - x$ 者，各贡献 $(2 d)^(-m)$。一维时 $2n$ 步返回概率为 $binom(2n, n) / 4^n$。

在 $bb(Z)$ 上，称非负、偶且在非负整数上单调不增的序列为对称单峰序列。可和的对称单峰序列满足全变差恒等式 $sum_(x in bb(Z)) abs(f(x) - f(x-1)) = 2 f(0)$。

#theorem[Wintner 定理][两个可和对称单峰序列的离散卷积仍是对称单峰序列。]

#proof[把卷积写成差分的叠加，即见它在非负半轴上仍单调不增；对称性与非负性显然。]

取 $r = d - sqrt(d^2 - 1)$ 与 $c = (d - 1) / sqrt(d^2 - 1)$，则 $x |-> c r^(abs(x))$ 是 $bb(Z)$ 上的对称单峰概率分布，满足离散 Helmholtz 差分方程，并具有显式的余弦 Fourier 变换。其 $m$ 次卷积幂在原点的值不超过 $pi sqrt(d - 1) / (2 sqrt(2) sqrt(m))$，全变差以 $m^(-1/2)$ 的速度衰减。

吸收问题的一般框架如下。设 $kappa$ 为状态空间 $S$ 上的齐次马尔可夫核，$B$、$C$ 为不交可测集，记 $h(x)$ 为从 $x$ 出发先于 $C$ 严格进入 $B$ 的概率。它在 $B union C$ 外是 $kappa$-调和的，并且是满足同一组边界条件的最小非负超调和函数。

#lemma[有界 Dirichlet 唯一性][若从任一状态出发几乎必然在有限时间内进入 $B union C$，则 $h$ 是满足 $h = 1$ 于 $B$、$h = 0$ 于 $C$、并在 $B union C$ 外 $kappa$-调和的唯一有界可测函数。]

#proof[由一步转移得到调和性；差值满足零边值的有界调和方程，沿轨道取期望并令步数趋于无穷即得差值为零。]

若 $h_n(x)$ 表示恰在第 $n$ 步首次进入 $B union C$ 且落在 $B$ 的概率，则生成函数 $G(x, s) = sum_(n >= 0) h_n(x) s^n$ 在 $abs(s) < 1$ 时满足折扣调和方程 $G(x, s) = s integral G(y, s) dif kappa(x)(y)$。

设 $0 < p < 1$，考虑 $bb(Z)$ 上以概率 $p$ 向右、以 $1-p$ 向左的最近邻游走。对 $a < b$，从 $[a, b]$ 内出发几乎必然且平均有限时间到达边界。

#theorem[赌徒破产问题][对称情形 $p = 1/2$ 时，先于 $a$ 到达 $b$ 的概率为 $(x - a) / (b - a)$，平均退出时间为 $(x - a)(b - x)$；$p != 1/2$ 时相应概率与平均退出时间由比值 $rho = (1 - p) / p$ 的幂给出。在区间 $[0, A]$ 上，破产时刻的生成函数为 $rho^x (lambda_1^(A - x) - lambda_2^(A - x)) / (lambda_1^A - lambda_2^A)$，其中 $lambda_1$、$lambda_2$ 是 $p s lambda^2 - lambda + (1 - p) s = 0$ 的两根。]

单侧情形同样有显式解：$a <= x$ 时最终访问 $a$ 的概率为 $rho^(x - a)$ 与 $1$ 中较小者；右偏 $p > 1/2$ 时永不访问 $a$ 的概率为 $1 - rho^(x - a)$。此时没有几乎必然吸收，Dirichlet 边值问题失去唯一性。

#theorem[局部中心极限定理][设惰性格点游走每步以概率 $1 / (2d + 1)$ 停留，其余概率均分给 $x plus.minus e_i$。则存在 $c > 0$ 使其特征函数满足 $abs(phi(theta)) <= exp(-c sum_j theta_j^2)$，且当 $n -> infinity$ 时
$ sup_(v in bb(Z)^d) abs(n^(d/2) "P"_n(v) - "G"_(d, n)(v)) -> 0 $
其中 $"G"_(d, n)(v) = ((2d + 1) / (4 pi))^(d/2) exp(-(2d + 1) sum_j v_j^2 / (4n))$。]

非惰性游走的情形以高斯核逼近 $n$ 步转移概率，误差为 $O(n^(-d/2 - 1))$，前置常数为 $2 (d / (2 pi))^(d/2)$，并要求 $n$ 与格点距离之和为偶数；去掉这一奇偶条件结论即不成立，而在 $d >= 2$ 时欧氏范数也不能换成 $ell^1$ 距离。平面情形另有恒等式 $"P"^(2n)(x, x) = (binom(2n, n) / 4^n)^2$，从而返回概率夹在 $1 / (4n)$ 与 $1 / (n+1)$ 之间。

#definition[连续时间热核][一维核定义为 $p_s(k) = (2 pi)^(-1) integral_(-pi)^pi exp(-s(1 - cos theta)) cos(k theta) dif theta$；$d$ 维核取各坐标一维核之积。]

它等于修正 Bessel 函数 $e^(-s) I_(abs(k))(s)$，并可展开为格点游走转移概率的复合 Poisson 级数。对 $d >= 3$，Green 函数 $G(x) = sum_(n >= 0) P^n(0, x)$ 可和，且 $G(x) = integral_0^infinity p_t(x) dif t$。Chernoff 估计给出 $p_s(k) <= exp(-lambda abs(k) + s (op("cosh")(lambda) - 1))$，由此得到高斯型指数衰减；把 Fourier 展开保留到六阶，并以 Hermite 多项式 $u^4 - 6 u^2 + 3$ 修正，可得六阶 Edgeworth 展开及其逐坐标乘积形式。

#theorem[Green 函数的渐近展开][对 $d >= 3$，当 $abs(x) -> infinity$ 时
$ G(x) = C_1 / abs(x)^(d - 2) + C_2 (sum_j (x_j / abs(x))^4 - 3 / (d + 2)) / abs(x)^d + O(abs(x)^(-d)) $，
其中 $C_1 = d Gamma(d/2 - 1) / (2 pi^(d/2))$，$C_2 = d^2 (d + 2) Gamma(d/2) / (24 pi^(d/2))$，余项比前两项衰减更快。]

#proof[把 Green 函数写成热核的时间积分，在 Fourier 空间中展开被积函数的相位并逐项积分。]

在有限环面 $(bb(Z) / N bb(Z))^d$ 上，热核由一维核周期化后取张量积得到，满足 Chapman–Kolmogorov 关系与正向热方程；离散的 Duhamel 变易常数公式给出带阻尼项的解，最近邻离散梯度的 $ell^1$ 范数有 Nash 型衰减界。逐坐标量子化 $x |-> floor(N x)$ 的误差为 $1 / N$，扩散重标度后的环面热核在 $L^1(bb(T)^d)$ 中一致收敛于连续热核。

== 随机游走：随机飞行、反射原理、Spitzer 恒等式与生成树

设 $E$ 为 $d$ 维实内积空间，$d >= 1$，$u$ 在单位球面上均匀分布。对任意 $alpha in E$，投影 $u mapsto lr(chevron.l alpha, u chevron.r)$ 的奇数阶矩由对径对称性消失，偶数阶矩为
$ bb(E) lr([chevron.l alpha, u chevron.r]^(2k)) = frac((1/2)_k, (d/2)_k) norm(alpha)^(2k), $
其中 $(a)_k = Gamma(a+k)/Gamma(a)$，且系数比值落在 $(0, 1]$ 内。速度为 $c$ 的自由飞行一步，其特征函数按时间展开为 $sum_(n >= 0) theta_(n+1)(norm(alpha)) t^n / n!$，这里 $theta_n(r) = Theta_n(r^2)$，$Theta_(2k) = 0$，$Theta_(2k+1) = (-1)^k frac((1/2)_k, (d/2)_k) c^(2k) X^k$。方向以强度 $"lam"$ 按泊松过程切换时，Kolesnik 径向多项式由 $Gamma_0 = 0$、$Gamma_1 = 1$ 及卷积递推
$ Gamma_(n+2) = Theta_(n+2) + "lam" sum_(k=1)^(n+1) Gamma_(n+2-k) Theta_k $
确定；$Gamma_n$ 关于 $X = r^2$ 的次数不超过 $(n-1)/2$，其径向函数 $gamma_n(r) = Gamma_n(r^2)$ 满足 $gamma_n(0) = "lam"^(n-1)$ 与 $|gamma_n(r)| <= (abs("lam") + abs(c) abs(r))^(n-1)$。给定 $n$ 次换向，位移几乎必然落在半径 $c t$ 的闭球内；换向次数服从参数 $"lam" t$ 的泊松分布，由此得到随机飞行的概率律。

#theorem[Kolesnik 特征函数级数][设 $"lam" >= 0$，$t >= 0$。对称马尔可夫随机飞行在时刻 $t$ 的特征函数是收敛级数
$ e^(-"lam" t) sum_(n >= 0) gamma_(n+1)(norm(alpha)) t^n / n! . $]

#proof[把换向次数按泊松分布展开，并对给定换向次数的位移用球面投影矩的上升阶乘公式逐项积分，所得系数恰满足 Kolesnik 递推；系数界保证级数绝对收敛。]

在整数格点上，用步词 $epsilon in lr(\{plus.minus 1\})^n$ 编码轨道 $omega_k = x + sum_(j<k) epsilon_j$。把首次击中 $a$ 之后的所有步反向，得到步词集合上的对合，它把端点 $y$ 映为关于 $a$ 的反射 $2a - y$；单位步长的离散介值性质保证“曾经达到 $a$ 以上”等价于“有限时刻击中 $a$”。

#theorem[联合反射原理][对对称随机游走，若 $x <= a$ 且 $y <= a$，则
$ P_x lr(\{ exists k <= n, omega_k >= a \}) inter lr(\{ omega_n = y \}) = P_x lr(\{ omega_n = 2a - y \}) . $]

#proof[在给定端点的步词纤维上，击中后的反射是保持步数的双射；对称情形下每个步词等权，故两侧概率相等。]

对 $y <= a$ 求和即得 Bachelier–Lévy 恒等式 $P_x (op("max")_(k<=n) omega_k >= a) = P_x(omega_n >= a) + P_x(omega_n > a)$，以及首达时公式 $P_x(tau_a <= n) = 2 P_x(omega_n > a) + P_x(omega_n = a)$。

#theorem[选票定理与首达时公式][在含 $u$ 个上步、$d$ 个下步且 $d < u$ 的步词中，轨道始终严格为正的比例为 $frac(u-d, u+d)$。对任意步参数 $p in lr([0, 1])$（包括非对称与退化情形）与 $n >= 1$，首达时满足 $P_(x,p)(tau_a = n) = frac(a-x, n) P_(x,p)(omega_n = a)$。]

#proof[反射双射把越过 $a$ 且以 $y$ 结束的步词与以 $2a-y$ 结束的步词一一对应，计数即得选票定理；首达时公式由同一双射在固定终点纤维中按循环移位给出。]

对称性假设是本质的：当 $p != 1/2$ 时联合反射等式严格失效。返回原点的次数也可精确计数：长度为 $2m$ 的步词中恰有 $k$ 次正时刻返回原点的有 $2^k binom(2m-k, m)$ 个，故公平情形下其概率为 $2^(-(2m-k)) binom(2m-k, m)$；奇数步长下的分布与去掉最后一步后的分布相同。

对一般的独立同分布实值增量，Feller–Spitzer 测度序列由 $nu_0 = delta_0$ 与
$ nu_(n+1) = frac(1, n+1) sum_(j=0)^n lr([mu^(*(j+1))]_(I)) * nu_(n-j) $
递归定义，其中 $I subset.eq bb(R)$；若 $I$ 是可测加法子半群，则 $nu_n$ 支在 $I$ 中。把 $bb(R)$ 分成两个可测加法子半群 $I_+$ 与 $I_-$ 时，卷积幂分解为 $mu^(*n) = nu_n^+ * nu_n^-$，且这种分解唯一。

#theorem[Spitzer–Sparre Andersen 恒等式][设 $S_k$ 为部分和，$q_n = P(S_1 <= 0, dots, S_n <= 0)$。则 $q_0 = 1$，且对 $n >= 1$，
$ n q_n = sum_(k=1)^n P(S_k <= 0) q_(n-k); $
从而对 $abs(z) < 1$，
$ sum_(n >= 0) q_n z^n = exp lr(( sum_(k >= 1) frac(z^k, k) P(S_k <= 0) )) . $
严格非正性的变体同样成立。]

#proof[把上述测度分解作用于“部分和始终非正”的事件，得到的卷积递推在生成函数中恰为指数；全程不需要矩或连续性假设。]

同一分解还给出 Spitzer 的拉普拉斯恒等式：对 $s > 0$ 与 $abs(z) < 1$，
$ sum_(m >= 0) z^m bb(E) lr([e^(-s M_m)]) = exp lr(( sum_(k >= 1) frac(z^k, k) bb(E) lr([e^(-s op("max")(S_k, 0))]) )) , $
其中 $M_m$ 为前 $m$ 步的运行最大值。

#theorem[Kirchhoff 加权生成树定律][设 $G$ 为有限连通简单图，边权 $w > 0$，$L$ 为加权拉普拉斯矩阵。则加权生成树配分函数等于任一接地子式 $det L lr([V without lr(\{r\})])$，而边 $e$ 属于加权均匀生成树的概率为 $w(e) R_"eff"(e)$，其中 $R_"eff"(e)$ 为有效电阻。]

#proof[路径收缩的矩阵树恒等式把配分函数化为接地拉普拉斯行列式；再把接地行列式按逃逸概率分解，即得边包含概率与有效电阻的乘积公式。]

接地行列式恒为正，且当 $0 < w <= 1$ 时边包含概率有最大度倒数形式的下界。

最后考虑轨道的再生边，即前 $n$ 步中恰好被经过一次的无向边，其数目记为 $R_n$。$d$-正则树可规范地实现为无相邻相同字母的约化词，其每个顶点度恰为 $d$；任何局部有限的 $d$-正则树以任一顶点为根都与它同构，因此 $R_n$ 的分布在所有 $d$-正则树上一致。

#theorem[小步长再生概率][设 $G$ 局部有限且各顶点度为正。则 $R_0 = 0$，$R_1 = 1$，且
$ P_(G,y_0)(R_2 = 0) = frac(1, op("deg")(y_0)) sum_(z in N(y_0)) frac(1, op("deg")(z)); $
特别地，在 $d$-正则图上 $P(R_2 >= 1) = 1 - 1/d$。]

#proof[前两步恰在第二步原路返回时没有再生边，其概率为相邻两顶点度的倒数之积的均值。]

一般猜想断言：最小度至少为 $3$ 的树上，$R_n$ 随机占优于 $3$-正则树上的 $R_n$。该断言在 $n <= 2$ 时无条件成立；$n = 2$ 时 $3$-正则树与 $4$-正则树的再生概率分别为 $2/3$ 与 $3/4$，可见度数更高时严格更大。

== 正则变化与重尾大偏差

#definition[正则变化尾][
  设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，$alpha > 0$，$p_+, p_- >= 0$ 且 $p_+ + p_- = 1$。称 $mu$ 具有指标为 $alpha$、尾部平衡为 $(p_+, p_-)$ 的正则变化尾，如果 $x |-> mu(\{ y : abs(y) > x \})$ 是指标为 $-alpha$ 的正则变化函数，并且当 $x -> infinity$ 时
  $ mu((x, infinity)) / mu(\{ y : abs(y) > x \}) -> p_+, quad mu((-infinity, -x)) / mu(\{ y : abs(y) > x \}) -> p_- . $
]

等价地，存在缓变函数 $L$ 使 $mu(\{ y : abs(y) > x \}) = L(x) x^(-alpha)$。若 $p_+ > 0$，则右尾 $x |-> mu((x, infinity))$ 是指标为 $-alpha$ 的正则变化函数。反射 $y |-> -y$ 保持指标而交换平衡权重，正数倍缩放保持指标与平衡，对支撑在 $(0, infinity)$ 上的律取 $q > 0$ 次幂则把指标变为 $alpha / q$、平衡变为 $(1, 0)$。Pareto 律是正则变化尾的例子，正速率的指数律对任何指标都不是。

#theorem[次指数性][
  设 $mu$ 是支撑在 $(0, infinity)$ 上、平衡为 $(1, 0)$ 的正则变化概率律，$F_mu$ 为其分布函数。则对每个 $n >= 1$，当 $x -> infinity$ 时
  $ (1 - F_(mu^(ast n))(x)) / (n (1 - F_mu(x))) -> 1, quad (1 - F_(mu^(ast n))(x)) / (1 - F_mu(x)^n) -> 1 . $
  特别地，$mu$ 是次指数分布。
]

#proof[对 $n$ 重卷积的尾作归纳：新增的一项要么由一个大于 $x$ 的分量造成，要么由若干中等大小的分量共同造成；后者的贡献相对于 $n (1 - F_mu(x))$ 可忽略。最大值与卷积尾的比值则由单一大跳占优得到。]

一维情形下，正则变化尾还决定矩的有限性以及截断二阶矩的阶。记 $Z_x^* = Z 1_(abs(Z) <= x)$。

#theorem[绝对矩与截断方差][
  设随机变量 $Z$ 的尾部被指标为 $-alpha$ 的正则变化函数 $h$ 控制，即最终有 $P(abs(Z) > z) <= h(z)$。则对每个 $0 <= r < alpha$ 有 $abs(Z)^r in L^1(P)$。若 $Z$ 具有指标为 $alpha$ 的正则变化尾，则当 $alpha > 2$ 时 $Z in L^2(P)$ 且 $op("Var")(Z_x^*) <= integral Z^2 dif P$；当 $0 < alpha <= 2$ 时 $x |-> op("Var")(Z_x^*)$ 是指标为 $2 - alpha$ 的正则变化函数。
]

#proof[由分层表示 $integral (Z_x^*)^2 dif P = integral_0^x 2 t P(abs(Z) > t) dif t - x^2 P(abs(Z) > x)$，代入尾部估计并应用缓变函数的 Karamata 积分定理即可；绝对矩的结论是同一表示在 $r$ 次幂下的直接推论。]

#theorem[乘积尾的对数因子][
  设 $X, Y$ 独立，$Y >= 0$，$alpha > 0$，且 $r^alpha P(X > r) -> c_1$、$r^alpha P(Y > r) -> c_2$，其中 $c_1, c_2 > 0$。则当 $r -> infinity$ 时
  $ P(X Y > r) tilde.equiv frac(c_1 c_2, alpha) frac(log r, r^alpha) . $
  特别地，若 $X, Y$ 独立且都服从单位 Pareto 律，则 $(r / log r) P(X Y > r) -> 1$。
]

#proof[对 $X$ 的取值分层积分并换元 $s = r / x$：$P(X Y > r) = integral P(Y > r / x) dif P_X(x)$。靠近 $x = 0$ 的一端给出 $r^(-alpha)$ 阶的贡献，而 $x$ 在 $[1, r]$ 上积分时两侧的幂律尾相乘，积分出一个 $log r$ 因子。对绝对值尾以及带符号的上下尾常数，同样的论证给出相应的变体。]

对数因子不可省略：单位 Pareto 律的乘积满足 $r P(X Y > r)$ 没有有限极限。

#definition[多元正则变化][
  记 $E = [-infinity, infinity]^d without \{0\}$。局部有限测度 $nu$ 称为 $(-alpha)$-齐次的，如果对一切 $c > 0$ 与 Borel 集 $Phi$ 有 $nu(c Phi) = c^(-alpha) nu(Phi)$。称 $bb(R)^d$-值随机向量 $Z$ 属于 $"RV"(nu, alpha)$，如果 $nu$ 是 $(-alpha)$-齐次的，且当 $u -> infinity$ 时 $u P(u^(-1) Z in Phi) -> nu(Phi)$ 对 $nu$-连续集 $Phi$ 成立。
]

由定义立得，范数尾 $u |-> P(norm(Z) > u)$ 是指标为 $-alpha$ 的正则变化函数，因而对 $0 <= r < alpha$ 有 $bb(E)[norm(Z)^r] < infinity$；齐次性还迫使 $nu$ 在含有无穷坐标的点上无质量。可逆连续线性变换 $cal(A)$ 保持多元正则变化，把尾测度变为 $nu compose cal(A)^(-1)$，并且对条件分布给出相应的弱收敛。对称 Pareto 向量 $omega abs(omega)^(-1/alpha - 1) e_0$ 在 $alpha > 0$ 时是多元正则变化的例子，当 $alpha > 1$ 时可积且均值为零；高斯向量与几乎处处有界的向量都不是。

独立中心化有界随机变量的有限和与可数级数满足 Prokhorov 的幂尾集中不等式，其右端由方差与 Bennett 率函数给出，并有相应的双侧形式；对重尾新息的加权级数，只要权重绝对可和，就几乎必然绝对收敛。

#theorem[单大跳原理][
  设 $Y_i$ 独立同分布、均值为零，$Y_i in "RV"(mu, alpha)$，$alpha > 1$，$S_n = sum_(i=0)^(n-1) Y_i$。若 $Psi$ 是远离原点的 Borel 集，且其边界对 $mu_(bb(R)^d)$ 的测度为零，则
  $ P(S_n in n Psi) / (n P(norm(Y_0) > n)) -> mu_(bb(R)^d)(Psi) . $
]

#proof[先由范数尾估计 $n P(norm(Z) > n c) -> 0$ 与 $n P(norm(Z) > n tau)^2 / P(norm(Z) > n) -> 0$ 说明，在线性增长的窗口内两个大跳同时发生的概率可以忽略，截断后的小跳之和依概率为 $o(n)$；于是事件 $S_n in n Psi$ 的概率渐近等于恰有一个 $Y_i$ 落在 $n Psi$ 中的概率，再由多元正则变化的连续集极限给出结论。]

== 更新过程、梯分解与破产概率

设 $(T_n)$ 是非负独立同分布随机变量，共同分布为 $F$。记到达时刻 $S_n = sum_(i < n) T_i$，$N(t)$ 为不超过 $t$ 的到达时刻的个数，剩余寿命 $R(t) = S_(N(t) + 1) - t$。若初始延迟服从平衡剩余寿命分布，则过程自始即处于平稳状态。

#definition[更新测度与平衡剩余寿命][
  更新测度定义为 $U = sum_(n >= 0) F^{*n}$，更新卷积为 $ (h * U)(t) = integral_0^t h(t - s) dif U(s) $。设 $m = integral_0^infinity u dif F(u) < infinity$。平衡剩余寿命分布 $F_"eq"$ 由恒等式
  $ integral g dif F_"eq" = (1 / m) integral_0^infinity (integral_0^u g(t) dif t) dif F(u) $
  刻画。若 $F$ 的 $(q + 1)$ 阶矩有限，则 $F_"eq"$ 的 $q$ 阶矩等于 $ (integral_0^infinity u^(q + 1) dif F(u)) / ((q + 1) m) $，其指数矩由 $F$ 的相应矩控制。]

关键更新定理的自然假设是直接黎曼可积性：函数在每个有限区间上黎曼可积，且 $|g|$ 在各半开单位区间上的上确界所成序列可和。指数衰减函数满足这一条件，常函数与狄利克雷型函数则不满足。

#theorem[关键更新定理][
  设 $F$ 是 $bb(R)_(>= 0)$ 上的概率测度，$F({0}) < 1$。若 $F$ 非格，而 $h$ 非负、单调不增且在 $(0, infinity)$ 上可积，则
  $ lim_(t -> infinity) (h * U)(t) = (1 / m) integral_0^infinity h(s) dif s $。
  若 $F$ 的最大格距为 $d$ 且 $sum_(k >= 0) abs(h(k d)) < infinity$，则沿 $t = n d$ 有
  $ lim_(n -> infinity) (h * U)(n d) = (d / m) sum_(k >= 0) h(k d) $。
]

#proof[
  用单位区间上确界的可和性控制尾项，即可把 $h$ 换成直接黎曼可积的逼近；非格情形由更新测度的平滑化论证得到极限；格情形把 $n d$ 处的卷积化为有限离散和。
]

剩余寿命的二阶矩界是更新理论中最常用的定量估计。

#lemma[Lorden 剩余寿命不等式][
  若 $F({0}) < 1$ 且 $integral_0^infinity u^2 dif F(u) < infinity$，则对每个 $t >= 0$，
  $ bb(E)[R(t)] <= (integral_0^infinity u^2 dif F(u)) / (2 m) $。
]

#proof[
  在不爆炸轨道上逐点积分，得到 $integral_0^t R(x) dif x$ 等于首达指标之前增量平方和的一半减去一个非负修正项。再对该停时应用 Wald 第二矩恒等式，并利用更新测度在初始区间上的次可加性。
]

随机游走的梯分解给出更新测度的另一种分解。设增量分布为 $nu$，$S_n$ 为部分和。前缀反转保持乘积测度不变，并满足 $S_m(T_n omega) = S_n(omega) - S_(n - m)(omega)$；由此得到 Feller 的时反演对偶：非负持续事件与弱上升梯事件等概率，下降梯更新函数等于严格下降梯事件概率之和。展布性保证梯高分布仍然展布。

#theorem[Feller–Spitzer 梯分解与全时上确界][
  设 $tau_+$ 为首次严格上升梯时刻，$mu_+$ 为梯高分布，$V_-$ 为梯前占据测度。若 $tau_+ < infinity$ 几乎必然，则更新测度分解为梯高更新测度与 $V_-$ 的卷积。若 $nu$ 绝对连续、均值有限且为正，则对有界可积且在 $+infinity$ 处趋于零的 $g$，
  $ lim_(t -> infinity) integral g(t - z) dif U(z) = (1 / m) integral g(z) dif z $。
  记 $phi_0(u) = P(forall n >= 1, S_n <= u)$，则当 $phi_0(0) > 0$ 时有 Sparre Andersen–Pollaczek–Khinchine 表示
  $ phi_0(u) = phi_0(0) sum_(n >= 0) mu_+^{*n}([0, u]) $。
]

#proof[
  对每个 $n$ 把路径的前 $n$ 步反转，即把梯前占据事件送到严格下降梯事件；求和后得到分解式。两侧关键更新定理再对梯高更新测度应用非格更新定理，并注意梯前占据测度有限且其总质量由 Wald 恒等式与平均增量相联系。
]

风险储备过程为 $R(t) = u + c t - sum_(i < N(t)) U_i$，其中 $u$ 为初始准备金，$c$ 为保费率，$U_i$ 为索赔额；相对负荷比 $rho = lambda bb(E)[U_0] / c$。有限时域破产概率不超过无限时域破产概率，零初始准备金时弱破产概率恒为 $1$。

#theorem[Cramér–Lundberg 破产与 Esscher 倾斜][
  设 $c >= 0$。若 $N$ 是由不减到达时刻序列产生的计数过程，且到达时刻趋于无穷或索赔非负，则严格破产事件等于各到达时刻处储备为负的事件的可数并，因而在到达时刻可测时为可测事件。对泊松到达率 $lambda > 0$ 与独立同分布索赔，$1 - psi(u)$ 等于净增量 $U_i - c T_i$ 的部分和永不越过 $u$ 的概率。
  若 $mu$ 支撑在 $[0, Q]$ 上、$mu((0, infinity)) > 0$ 且 $p in (0, 1)$，则存在唯一的 $kappa > 0$ 使 $integral e^(kappa x) dif mu(x) = 1 / p$；以 $x$ 处密度 $p e^(kappa x)$ 定义的倾斜测度是概率测度，保持非格性与支撑，指数分布经倾斜后仍为指数分布。
]

#proof[
  路径上储备只在到达时刻下降，故下确界必在某个到达时刻取得，可数并的表示随即给出可测性；典范乘积空间上的分布同一则由乘积测度的重排得到。倾斜部分先由生成函数的严格单调性与无界性得到根的存在唯一性，再验证总质量为 $1$。
]

最后考虑在更新时刻停止的随机游走。

#proposition[更新停止的随机游走][
  设 $(T_n, X_n)$ 独立同分布，$P(T_0 = 0) < 1$，$X_0$ 可积，则 Wald 第一方程给出
  $ bb(E)[sum_(k < N(t) + 1) X_k] = (bb(E)[N(t)] + 1) bb(E)[X_0] $。
  若还有 $T_0$ 可积且 $bb(E)[T_0] > 0$，则几乎必然
  $ lim_(t -> infinity) (sum_(k < N(t)) X_k) / t = bb(E)[X_0] / bb(E)[T_0] $。
  在 $r >= 2$ 阶矩有限的假设下，$abs(S_(N(t) + 1) / sqrt(t))^r$ 一致可积。
]

#proof[
  强数律由独立同分布序列的线性增长判据与 $N(t) / t$ 的渐近性推出；跨越时刻的增量在除以 $t$ 后趋于零。一致可积性则来自停时 Rosenthal 不等式给出的矩界。
]

离散与折现的情形平行成立。离散更新核满足 $p(0) = 0$、非负、可和且总质量不超过 $1$，其生存概率按危险率分解为乘积；相继访问集合所成的更新块仍独立同分布。几何卷积经均值归一化后与单位指数分布的 Kolmogorov–Smirnov 距离不超过二阶矩与均值平方之比乘以 $p$。折现更新报酬的期望满足 $V = bb(E)[R_0] / (1 - bb(E)[gamma^(L_0)])$，且当 $gamma -> 1$ 时 $(1 - gamma) V$ 趋于平均报酬与平均周期之比。幂律尾 $q(t) tilde.eq c t^(-lambda - 1)$ 在 $n$ 重卷积下变为 $n c t^(-lambda - 1)$，几何复合从属保持这一渐近。

== 更新测度、缺陷更新与破产概率

设 $F$ 是 $bb(R)_(>=0)$ 上的 Borel 概率测度，$F^(ast n)$ 为其 $n$ 重卷积幂，更新测度为
$ U = sum_(n=0)^infinity F^(ast n) . $
若 $F$ 不集中在任何格 $a bb(N)$ 上，则称它非格。对支于 $[0, infinity)$、一阶矩有限且均值为正的测度 $mu$，记 $m = integral_0^infinity x dif mu(x)$，积分尾平衡分布 $mu_I$ 关于 Lebesgue 测度的密度为 $mu((x, infinity)) / m$；它与右尾积分所得的构造一致，并满足停止损失恒等式
$ integral_0^infinity max(x - d, 0) dif mu(x) = m mu_I((d, infinity)) . $
指数分布是这一构造的不动点，而 $mu_I$ 的每个正卷积幂都无原子；其 Laplace 变换由尾恒等式 $integral_0^infinity e^(-s x) mu((x, infinity)) dif x = (1 - hat(mu)(s)) / s$ 给出。

#theorem[非格 Blackwell 更新定理][
设 $F$ 非格，均值 $m$ 有限且为正。则对任意 $d > 0$，
$ U((t, t + d]) -> d / m quad (t -> infinity) . $
]

格情形由周期极限代替：若最大步长为 $ell$，则对具有双侧指数衰减的连续函数 $z$，更新卷积趋于
$ (ell / m) sum_(k in bb(Z)) z(t + k ell) ， $
其在一个周期上的平均值恰为 $m^(-1) integral_(-infinity)^infinity z(x) dif x$。有限支撑的离散更新律 $sum_i p_i delta_(alpha_i)$ 的最大步长为 $ell$ 当且仅当每个 $alpha_i$ 都是 $ell$ 的整数倍，且其 $n$ 重卷积幂支于 $[n alpha_min, infinity)$。非格性可由散布性保证：绝对连续的推前必非格，独立随机变量之和只要有一个加数绝对连续便仍绝对连续；散布时更新测度还有 Stone 分解 $U = W_1 + W_2 ast U$，其中 $W_1$ 有限而 $W_2$ 为概率测度。

设在非爆炸轨道上到达时刻为 $S_n = sum_(i < n) T_i$，记 $N(t)$ 为 $[0, t]$ 内完成的周期数。已完成周期报酬为 $R(t) = sum_(k < N(t)) R_k$，把正在进行的周期一并计入则得 $overline(R)(t)$；二者都可写成按到达时刻截断的级数。

#theorem[更新报酬定理][
设各周期 $(T_k, R_k)$ 相互独立且同分布，$T_0$ 可积，$bb(P)(T_0 = 0) < 1$，$R_0$ 非负可积。则几乎必然
$ R(t) / t -> bb(E)[R_0] / bb(E)[T_0] quad (t -> infinity) ， $
且期望的相应比值也收敛到同一极限；夹在 $R(t)$ 与 $overline(R)(t)$ 之间的累积过程同样如此。
]

每个固定时域上的期望由 Wald 恒等式给出，即对各周期按到达时刻截断后求和；并且第 $k$ 个到达时刻与第 $k$ 个周期报酬相互独立。

把 $F$ 换成总质量 $p < 1$ 的次概率测度 $mu$，同一构造给出缺陷更新测度 $U_mu$，其总质量为 $(1 - p)^(-1)$；条件 $p < 1$ 不可去，因为 $delta_a$ 的更新测度总质量为无穷。对局部有界的可测 $z$，$z ast U_mu$ 是更新方程的唯一解。

#theorem[缺陷更新极限定理][
设 $mu(bb(R)_(>=0)) = p < 1$，$z$ 可测、有界且 $z(t) -> L$。则 $ (z ast U_mu)(t) -> L / (1 - p) $。
]

临界情形借助 Esscher 倾斜处理：设 $mu$ 支于 $[0, Q]$ 且 $p in (0, 1)$，记 $kappa(mu, p)$ 为 Cramér 指数，$m^sharp(mu, p)$ 为倾斜均值。缺陷更新常数为 $c_2 = (1 - p) / (kappa(mu, p) m^sharp(mu, p))$，尾核 $z_(mu, p)(x) = p e^(kappa(mu, p) x) mu((x, infinity))$（$x >= 0$）在 $(0, infinity)$ 上可积，积分为 $(1 - p) / kappa(mu, p)$；它与半直线倾斜测度的卷积幂作卷积可化为 $e^(kappa t)$ 乘以相邻两阶卷积幂的分布函数之差，于是正向区间极限可经单调分裂转移。

重尾情形用积分右尾 $m_mu(t) = integral_0^t mu((x, infinity)) dif x$ 与缓变函数刻画。若 $mu((t, infinity)) = L(t) t^(-alpha)$，$L$ 缓变，$alpha in (0, 1)$，则 Erickson 常数 $c^*(alpha) = 1 / (Gamma(alpha) Gamma(2 - alpha))$ 与 Dynkin–Lamperti 常数 $c_"DL"(alpha) = 1 / (Gamma(alpha) Gamma(1 - alpha))$ 是相应的基本常数，并可写成 Beta 归一化形式；但由前者给出的极限函数不能归一化为概率分布，故不存在使 $bb(P)(E_t / t <= x)$ 收敛于该极限的概率模型。

在 Cramér–Lundberg 模型中，设理赔额分布为 $mu_U$，到达率为 $lambda$，保费率为 $c$，并设净利条件 $rho = lambda m / c < 1$ 成立。记 $h_n$ 为由积分尾密度迭代定义的 Volterra 累积序列，则 $h_n$ 正是 $mu_(U, I)^(ast n)$ 的分布函数。

#theorem[Pollaczek–Khinchine 破产级数][
对每个 $u >= 0$，
$ psi(u) = (1 - rho) sum_(n=1)^infinity rho^n mu_(U, I)^(ast n)((u, infinity)) ， quad 1 - psi(u) = (1 - rho) sum_(n=0)^infinity rho^n h_n(u) . $
]

等价地，取几何分布的 $M$（$bb(P)(M = n) = (1 - rho) rho^n$）与独立同分布的 $mu_(U, I)$ 样本 $X_i$，则 $psi(u) = bb(P)(X_1 + dots.h + X_M > u)$。零准备金时 $psi(0) = rho$，而 $u > 0$ 时严格破产与弱破产概率相同。理赔额为参数 $beta$ 的指数分布时 $rho = lambda / (beta c)$，且 $psi(u) = rho e^(-(1 - rho) beta u)$。逐步分析时，生存函数满足带缺陷的 Volterra 更新方程，其解在压缩意义下唯一并可展开为迭代 Volterra 级数；负漂移的强数定律保证相应随机游走趋于负无穷。

#proposition[连续 Takács 投票定理][
设 $T, c > 0$，$t_1, dots, t_n$ 为任意到达时刻，$u_i >= 0$。拟周期准备金过程 $h(x) = c x - sum_i u_i floor((x - t_i) / T)$ 在一个周期内不低于其起点水平的循环起点集合，其 Lebesgue 测度为
$ T max(1 - (sum_i u_i) / (c T), 0) . $
]

把到达时刻取为 $[0, T]$ 上独立同分布的均匀随机变量，即得零准备金生存概率 $max(1 - (sum_i u_i) / (c T), 0)$；理赔额随机时对理赔额分布取期望。泊松到达时这一结论换成停止损失形式。

#theorem[有限时域零准备金破产概率][
在泊松到达、到达率为 $lambda$、理赔额独立同分布且非负的模型中，记 $S_T$ 为 $[0, T]$ 内的总理赔额。则零准备金的有限时域破产概率为
$ (c T)^(-1) bb(E)[min(S_T, c T)] = 1 - (c T)^(-1) integral_0^(c T) bb(P)(S_T <= x) dif x ， $
其中 $bb(E)[min(S_T, c T)] = bb(E)[S_T] - bb(E)[max(S_T - c T, 0)]$。对混合泊松到达过程，同一公式仍然成立，只需把计数过程换成时间变换所得的混合泊松计数。
]

== 更新过程的 Wald 超出量恒等式与矩阵值更新定理

设 $(Omega, cal(F), P)$ 为概率空间，$H : bb(N) -> Omega -> bb(R)$ 为可测序列。对 $x in bb(R)$ 与 $m in bb(N)$，第 $m$ 步首次越过水平 $x$ 的事件定义为
$ { omega in Omega | (forall i < m, H_i (omega) <= x) and x < H_m (omega) } $。

#lemma[首次穿越事件的分解][对固定的 $x$，这些事件两两不交，故其概率之和不超过 $1$。若 $S_0, S_1, dots$ 为非负到达时刻，则第 $m+1$ 步的首次穿越事件恰为 $lr(\{ S_m <= t < S_(m+1) \})$。此外，若 $G$ 在 $[0, infinity)$ 上单调不减且次可加，$0 <= G(1)$，则对 $x >= 1$ 有 $G(x) <= 2 G(1) x$。]

设 $F$ 为 $bb(R)_(>= 0)$ 上的概率测度，$F(\{0\}) < 1$，记 $U_F = sum_(k >= 0) F^{*k}$ 为更新测度，$m_F (t) = U_F ([0, t]) - 1$ 为更新函数，并以 $mu_1 (F)$、$mu_2 (F)$ 表示 $F$ 的一阶与二阶实矩。

#definition[渐近更新常数与余项][令
$ c_R (F) = 1 / mu_1 (F), quad c'_R (F) = mu_2 (F) / (2 mu_1 (F)^2), $
并定义更新余项 $Delta_F (t) = U_F ([0, t]) - (c_R (F) t + c'_R (F))$，在负半轴上取 $0$。若一阶矩有限，则 $mu_1 (F) > 0$，因而 $c_R (F) > 0$。]

#definition[余项的衰减条件][称 $G : bb(R) -> bb(R)$ 满足参数为 $(c_R, c'_R, kappa, C)$ 的多项式余项界，若 $C > 0$ 且对一切 $x > 0$ 有
$ abs(G(x) - c_R x - c'_R) <= C (1 + x)^(-(kappa - 2)) $；
把右端换成 $C_1 e^(-C_2 x)$（$C_1, C_2 > 0$）即得指数余项界。]

#theorem[Wald 更新超出量恒等式][设 $X_0, X_1, dots$ 为独立同分布的非负随机变量，共同分布为 $F$，$F(\{0\}) < 1$ 且一阶矩有限。记 $S_0 = 0$，$S_(n+1) = S_n + X_n$，$E_t = S_(N(t)+1) - t$ 为时刻 $t$ 的剩余寿命。则 $E_t$ 可积，且
$ bb(E)[t + E_t] = (1 + m_F (t)) mu_1 (F) = U_F ([0, t]) mu_1 (F). $]

#proof[按首次穿越事件把样本空间分解，在每一块上对停止时刻应用 Wald 恒等式，再对步数求和；可积性由更新测度在 $[0, t]$ 上质量有限得到。]

两边除以 $mu_1 (F)$ 得 $U_F ([0, t]) = c_R (F) t + c_R (F) bb(E)[E_t]$。若二阶矩有限，则
$ Delta_F (t) = c_R (F) bb(E)[E_t] - c'_R (F). $

#theorem[余项基本方程][设 $F(\{0\}) < 1$ 且二阶矩有限。则对每个 $t >= 0$，
$ Delta_F (t) = integral_([0, t]) Delta_F (t - u) dif F(u) - c'_R (F) F((t, infinity)) + c_R (F) integral_((t, infinity)) (u - t) dif F(u). $]

#proof[将 $Delta_F$ 的定义代入更新方程 $U_F = delta_0 + F * U_F$，再用 $c_R (F) mu_1 (F) = 1$ 整理尾项。]

#example[Erlang-2 分布][对参数 $lambda > 0$，更新函数有闭式 $m_lambda (x) = (2 lambda x + e^(-2 lambda x) - 1) / 4$，它与 $(lambda / 2) x - 1 / 4$ 的差恰为 $e^(-2 lambda x) / 4$，故满足参数为 $(lambda / 2, -1/4, 1/4, 2 lambda)$ 的指数余项界。]

余项的尾部估计依赖于过剩量的二阶矩：若 $H >= 0$ 可测、$x > 0$、$kappa >= 2$ 且 $H^kappa$ 可积，则
$ integral_(H >= x) (H - x)^2 dif nu <= x^(2 - kappa) integral H^kappa dif nu $；
当指数矩有限时，另有相应的指数型尾部界。

下面转向矩阵值情形。设 $iota$ 为有限指标集。以 $bb(R)$ 上的 Borel 测度为元素的矩阵 $U$ 称为非负 Radon 更新矩阵，若每个 $U_(i j)$ 都是有限测度且在 $(-infinity, 0)$ 上为零；若每个非零元的拓扑支集都不是 $\{0\}$，则称 $U$ 在 $0$ 处非退化。

#definition[矩阵更新测度][定义矩阵加法卷积 $(U * V)_(i j) = sum_k U_(i k) * V_(k j)$、卷积幂 $U^{*0} = op("diag")(delta_0)$、$U^{*(k+1)} = U * U^{*k}$ 以及矩阵更新测度 $W = sum_(k >= 0) U^{*k}$。总质量矩阵 $U(+infinity)$ 与一阶矩矩阵 $M$ 的元素分别为 $U_(i j)(bb(R))$ 与 $integral_0^infinity t dif U_(i j)(t)$，且 $(U^{*k})(+infinity) = U(+infinity)^k$。]

沿状态路径 $eta = [i_1, dots, i_k]$ 的卷积测度给出简单圈（长度至少为 $2$，首尾相同，去掉末项后无重复）的路径测度；所有简单圈路径测度的支集生成的加法子群取拓扑闭包，得到闭更新子群 $cal(G)_U subset bb(R)$。对函数族 $f, z : iota -> bb(R) -> bb(R)$，向量值更新卷积为
$ (U * f)_i (x) = sum_j integral_(t >= 0) f_j (x - t) dif U_(i j)(t), $
相应的更新方程为 $f = z + U * f$（$x >= 0$）。

取离散位移 $U = delta_T A$，即 $U_(i j) = A_(i j) delta_T$。若 $A$ 逐元素非负，则 $U$ 的总质量矩阵为 $A$、一阶矩矩阵为 $T A$，且 $U^{*k} = delta_(k T) A^k$。此时方程 $f(x) = A f(x - T) + z(x)$ 在 $z$ 于 $(-infinity, 0)$ 上为零时有唯一解
$ f_i (x) = sum_(k >= 0) (A^k z(x - k T))_i, $
它与 $W * z$ 恒等。

#theorem[不可约离散位移矩阵更新定理][设 $A$ 为不可约非负矩阵，Perron 根为 $1$，$u$、$v$ 分别为归一化的正右、左 $1$-特征向量且 $v dot u = 1$，$rho$ 为 $A$ 的周期，$T > 0$。若 $z$ 的每个分量在单位区间上的确界可和，则上述解有界，且 $W * z$ 在 $x -> infinity$ 时收敛到由 $u$、$v$、$rho$ 与 $T$ 决定的格点平均。]

#proof[先用离散位移的级数解把问题化为 $A^k$ 的幂平均，再对不可约非负矩阵应用 Perron–Frobenius 分解。]

该结论中的跨度因子 $T$ 不可省略：取 $A = (1)$、$T = 2$、$z = 1_([0, 2))$，其解在 $x >= 0$ 上恒为 $1$。在同样假设下还有 Blackwell 型的区间极限：存在适当的格点平移 $t_(i j)$ 与由 $u_i$、$v_j$ 决定的常数 $c_(i j)$，使
$ W_(i j) (x + t_(i j) T, x + t_(i j) T + rho T] -> rho c_(i j). $

#theorem[非格点向量更新定理][设 $W$ 为局部有限的 Borel 测度矩阵，且对每个 $h > 0$ 有 $W_(i j) (x, x + h] -> h B_(i j)$。若 $z$ 的各分量 Borel 可测且直接 Riemann 可积，则
$ lim_(x -> infinity) sum_j integral z_j (x - t) dif W_(i j)(t) = sum_j B_(i j) integral z_j. $]

#proof[先对区间的示性函数使用 Blackwell 极限，再用直接 Riemann 可积函数的阶梯函数逼近；单位区间确界可和的函数在 $+infinity$ 处趋于 $0$，保证余项消失。]

格点情形有平行的结论：若 $W_(i j)$ 的支集落在平移格点 $a_(i j) + rho bb(Z)$ 上且单点质量有限，则由 Blackwell 区间极限同样得到相应的格点平均。例如 $delta_2$ 乘以二阶交换矩阵是非退化的非负 Radon 矩阵，其闭更新子群为 $4 bb(Z)$；而 $delta_0$ 乘以单位矩阵在 $0$ 处退化。

== 路径流、Grönwall 不等式与 Sakhanenko 分位数耦合

设 $T >= 0$。给定漂移 $a$、驱动路径 $w$ 与初值 $x_0$，考虑 $[0,T]$ 上的加性噪声积分方程
$ gamma(t) = x_0 + integral_0^t a(s, gamma(s)) dif s + w(t) - w(0). $

#definition[路径解][连续路径 $gamma : [0,T] -> bb(R)$ 称为该方程在 $[0,T]$ 上的解，若对每个 $t in [0,T]$ 上式成立。]

解的基本性质是直接的：$gamma$ 在 $[0,T]$ 上连续，$gamma(0) = x_0$，并且解可以限制到任何更短的区间 $[0,T']$ 上。

#lemma[稳定性与唯一性][设漂移在 $[0,T] times bb(R)$ 上联合连续，且存在 $L >= 0$ 使 $abs(a(s,x) - a(s,y)) <= L abs(x-y)$ 对 $s in [0,T]$、$x,y in bb(R)$ 成立。若两个解分别对应初值 $x_1,x_2$、漂移 $a_1,a_2$ 与驱动路径 $w_1,w_2$，则它们之差由初值差、漂移之差与驱动路径之差给出指数型估计。特别地，同一数据下连续解唯一；若还有 $abs(a(s,0)) <= C_0$ 与 $abs(w(s) - w(0)) <= M_w$，则 $abs(gamma(t)) <= (abs(x_0) + C_0 T + M_w) e^(L T)$。]

#proof[对两个解之差应用积分形式的 Grönwall 不等式；唯一性是它的直接推论，指数增长界由同一不等式作用于 $abs(gamma(t))$ 得到。]

#theorem[路径流][在上述条件下方程有唯一连续解，由此定义流 $Phi_t(x_0,w)$。它满足 $Phi_0(x_0,w) = x_0$，并具有因果性：当 $t <= T$ 时，$Phi_t(x_0,w)$ 只依赖于 $w$ 在 $[0,t]$ 上的取值。映射 $(x_0,w) |-> Phi_t(x_0,w)$ 对初值与驱动路径满足 Lipschitz 型稳定性；若驱动路径适应于滤子 $(cal(F)_t)$ 且样本路径连续，则 $omega |-> Phi_t(x_0,w(omega))$ 关于 $cal(F)_t$ 可测。]

#proof[存在性由压缩映射方法给出，唯一性来自前一引理；因果性由解在短区间上的限制性质得到，可测性则由流映射作为路径空间取值映射的连续性推出。]

#proposition[Grönwall 不等式][设 $f$ 在 $[0,T]$ 上区间可积，$B >= 0$，且对每个 $t in [0,T]$ 有 $f(t) <= A + B integral_0^t f(s) dif s$，则 $f(t) <= A e^(B t)$。对有界强迫项、单调不减强迫项以及 $p$ 次幂形式有相应的版本；取空间切片上确界后即得过去光锥上的版本。条件 $B >= 0$ 不可省略，$B < 0$ 时结论可以失效。]

#proof[对辅助函数求导，或先对阶梯近似证明再取极限；指数函数满足相应的积分恒等式并使不等式取等，故所得界是最优的。]

以下转向非独立同分布的和的分布。记 $nu_mu$ 为独立随机变量之和的分布。

#definition[Sakhanenko 类][设 $lambda > 0$。中心化概率测度 $nu$ 称为满足速率 $lambda$ 的 Sakhanenko 条件，若它具有正方差，$abs(x)^3 e^(lambda abs(x))$ 关于 $nu$ 可积，并满足该条件所要求的矩不等式。若族中每个 $mu_i$ 都满足速率 $lambda$ 的条件，则称该族属于 $frak(D)(lambda)$；若进一步倾斜后的特征函数在 $abs(h) <= epsilon < lambda$ 上一致可积，则称它属于光滑类 $frak(D)_0(lambda, mu)$。这两个类对取负、拼接以及光滑参数的增大封闭。]

#theorem[倾斜、累积量与局部极限定理][对光滑 Sakhanenko 和，记 $Lambda(h) = op("log") integral e^(h x) dif nu_mu$，并记 $sigma^2$ 为单变量方差。则 $Lambda$ 在 $(-lambda, lambda)$ 上可微且对独立和可加，对 $abs(h) <= 1/50$ 有 $1/2 sigma^2 <= Lambda''(h) <= 3/2 sigma^2$。指数倾斜后的和分布满足一致的 Berry–Esseen 估计，其 Fourier 反演密度满足指数倾斜恒等式与全局 Chernoff 上界，并在倾斜均值处满足一致的 Cramér 局部中心极限定理。]

#proof[先对单个加项作累积量的 Taylor 估计并控制倾斜后的三阶中心矩，再利用独立乘积结构；局部极限定理由倾斜特征函数的二阶高斯近似与反演积分得到，Chernoff 上界来自同一特征函数的次高斯模估计。]

一维情形下，上述结果给出无原子性的分位数耦合：光滑 Sakhanenko 和的分布具有连续有界的 Fourier 反演密度，其分位数与同方差高斯分位数在中等偏差窗口内满足相对误差界。在中心窗口上，若 Berry–Esseen 常数 $C$ 满足 $2000 C <= lambda B$，则分位数与相应高斯分位数之差不超过 $1000 C / lambda$。

对两个独立的光滑 Sakhanenko 和，取 $alpha_1, alpha_2 > 0$，考虑线性变换 $(x_1,x_2) |-> (x_1+x_2, alpha_2 x_1 - alpha_1 x_2)$。其联合密度与边缘密度由 Fourier 反演显式给出，条件密度被高斯密度两侧夹逼并在外尾指数衰减；尺度变换下这些密度与条件核的分布函数具有相应的协变性。

#theorem[条件分位数耦合不等式][存在只依赖于光滑参数的常数 $c_1,c_2,c_3 > 0$，使得对任意两个独立的光滑 Sakhanenko 和，当 $c_3 <= lambda B$ 时，由条件核与高斯变量经条件分位数变换得到的耦合，在中等偏差窗口内满足分位数偏差不等式：条件分位数与相应高斯条件分位数之差由和的标准差与条件标准差控制。]

#proof[将条件密度的两侧高斯夹逼与外尾指数衰减转化为分布函数误差估计，再分别对中心窗口与中等偏差尾部作分位数反演；尾部部分使用高斯尾的 Mills 比与相对尾界。]

== 二进壳层演算、粗糙路径与周期 Besov 空间

设 $E_1, E_2, E$ 为实 Banach 空间，$B : E_1 times E_2 -> E$ 为连续双线性映射。对壳层序列 $u = (u_j)_(j in bb(N))$，记低频部分和 $S_(j-1) u = sum_(i=0)^(j-2) u_i$（在 $j = 0, 1$ 时为零），并定义旁积壳层与近对角共振壳层
$ cal(T)_B(u, v)_j = B(S_(j-1) u, v_j), quad cal(R)_B(u, v)_j = sum_(abs(j-k) <= 1) B(u_j, v_k). $

#definition[二进壳层空间][设 $alpha in bb(R)$。若存在 $M >= 0$ 使 $norm(u_j) <= M 2^(-j alpha)$ 对一切 $j in bb(N)$ 成立，则称 $u$ 具有二进正则性 $alpha$。具有该正则性的壳层序列构成 $bb(N) -> E_1$ 的实向量子空间，记作 $cal(B)^alpha(E_1)$，其上赋半范数
$ norm(u)_(cal(B)^alpha) = sup_(j in bb(N)) 2^(j alpha) norm(u_j). $
]

#theorem[Bony 分解与共振阈值][对任意截断 $N in bb(N)$ 有恒等分解
$ B(sum_(j < N) u_j, sum_(k < N) v_k) = sum_(j < N) cal(T)_B(u, v)_j + sum_(k < N) cal(T)_B(v, u)_k + sum_(j < N) cal(R)_B(u, v)_j, $
其中共振和只取满足 $0 <= j, k < N$ 的指标对。若 $u in cal(B)^alpha(E_1)$、$v in cal(B)^beta(E_2)$，则 $cal(R)_B(u, v)$ 具有二进正则性 $alpha + beta$，常数为 $norm(B) M_u M_v (2^beta + 1 + 2^(-beta))$；当 $alpha + beta > 0$ 时共振级数在 $E$ 中收敛，自第 $m$ 项起的余项为 $O(2^(-m(alpha+beta)))$。反之若 $alpha + beta <= 0$，取标量序列 $u_j = 2^(-j alpha)$、$v_j = 2^(-j beta)$，则它们分别属于 $cal(B)^alpha(bb(R))$ 与 $cal(B)^beta(bb(R))$，而 $cal(R)(u, v)_j >= 1$，级数发散。]

#proof[有限截断的分解只是把二重和按 $abs(j - k)$ 的大小重新分组；壳层估计来自 $abs(j - k) <= 1$ 时 $2^(-j alpha) 2^(-k beta) <= 2^(-j(alpha+beta)) max(2^beta, 2^(-beta))$，而等比序列说明阈值不可改进。]

当 $alpha > 0$ 时，旁积 $cal(T)_B(u, v)$ 保持 $v$ 的正则性 $beta$；在临界情形 $alpha = 0$，壳层估计多出对数因子 $j - 1$，因而 $cal(T)_B(u, v) in cal(B)^(beta - epsilon)$ 对每个 $epsilon > 0$ 成立。记 $Sigma(f) = sum_(j=0)^infinity f_j$。

#theorem[旁控换位子的收敛][设 $A$ 为实 Banach 代数，$f in cal(B)^alpha(A)$、$g in cal(B)^beta(A)$、$h in cal(B)^gamma(A)$，其中 $alpha > 0$ 且 $alpha + beta + gamma > 0$。则换位子壳层
$ cal(C)(f, g, h)_j = cal(R)(cal(T)(f, g), h)_j - Sigma(f) cal(R)(g, h)_j = (S_(j-1) f - Sigma(f)) cal(R)(g, h)_j $
具有二进正则性 $alpha + beta + gamma$，从而级数 $sum_j cal(C)(f, g, h)_j$ 在 $A$ 中收敛。若 $u = cal(T)(u', g) + u^sharp$，其中 $u' in cal(B)^alpha(A)$、$u^sharp in cal(B)^(alpha+beta)(A)$，则对每个截断从 $u$ 与 $h$ 的共振截断和中减去 $Sigma(u') sum_(j < N) cal(R)(g, h)_j$ 恰好消去奇异部分，重整化后的截断和收敛。]

#proof[关键是因子 $S_(j-1) f - Sigma(f)$ 为 $f$ 的高频尾部，其衰减与 $f$ 相同，与共振壳层相乘后即得 $alpha + beta + gamma$ 的正则性。]

截断张量代数 $T^((N))(bb(R)^d) = product.co_(k=0)^N (bb(R)^d)^(times k)$ 的乘法由字的拼接给出，单位元在零层取 $1$、其余各层取零；该乘法满足结合律与双线性性，零层为 $1$ 的元素具有乘法逆元。沿节点序列的有限乘积还满足去点与望远镜恒等式。

#definition[截断张量代数与粗糙路径][设 $p >= 1$，并记
$ norm(X)_q = sup_(m, t_0 <= dots <= t_m) lr(( sum_(i=0)^(m-1) norm(X_(t_i, t_(i+1)))^q )^(1/q)) $
为两参数映射的扩展 $q$-变差半范数。映射 $X : [a, b]^2 -> T^((floor p))(bb(R)^d)$ 称为 $p$-粗糙路径，若它满足陈氏乘法恒等式 $X_(s, u) times X_(u, t) = X_(s, t)$，且第 $k$ 层 $X^((k))$ 具有有限的 $(p/k)$-变差（$1 <= k <= floor p$）。其距离取非齐次 $p$-变差
$ sum_(1 <= k <= floor p) norm(X^((k)) - Y^((k)))_(p/k). $
]

#theorem[完备性与洗牌恒等式][在上述距离下，$p$-粗糙路径空间是完备的；光滑路径的截断签名在该空间中的闭包给出几何 $p$-粗糙路径，它构成完备的闭子空间。对 $C^1$ 路径 $z$，第 $k$ 层迭代签名 $S^((k))(z)_(s, t)$ 满足洗牌恒等式
$ S^((a))(z)_(s, t)(u) S^((b))(z)_(s, t)(v) = sum_(w in op("Sh")(u, v)) S^((a+b))(z)_(s, t)(w). $
]

控制函数在对角线上为零、非负且超可加；$q$-变差的 $q$ 次幂是控制，右连续控制允许贪心分割，其段数不超过 $floor(omega(a, b)/delta) + 1$，每段的控制增量不超过 $delta$。近似乘法泛函的分割乘积与自身的偏差由乘法缺陷线性控制，两条路径的粗化余项之差关于增量差线性有界。光滑签名的第 $k$ 层 $(p/k)$-变差由 $C^k (t - s)^k$ 控制，并关于端点连续。与之配套，$"Lip"(gamma)$ 正则性要求 $f in C^k$（$k = ceil(gamma) - 1$）且各阶导数有界、$D^k f$ 为 Hölder 连续；该性质对常值映射成立，对有限乘积封闭，且高阶导数关于其变元的任意置换对称。

#definition[周期 Besov–Hölder 空间][设 $bb(T)^d = (bb(R)/bb(Z))^d$。周期分布是多项式增长的 Fourier 系数序列，其全体记作 $cal(S)'(bb(T)^d)$。固定光滑二进 Littlewood–Paley 单位分解 $(chi, rho)$，记 $Delta_j u$ 为第 $j$ 个有限和块。称 $u in cal(C)^beta(bb(T)^d) = B_(infinity, infinity)^beta$，若存在 $C >= 0$ 使
$ norm(Delta_j u)_infinity <= C 2^(-j beta) quad (j >= -1). $
若还有 $2^(j beta) norm(Delta_j u)_infinity -> 0$（$j -> infinity$），则称 $u in c^beta(bb(T)^d)$。]

块乘积的 Fourier 系数给出分布意义下的低频—高频旁积 $u prec v$、交换项与近对角共振部分，三者之和即 Bony–Young 乘积，它在光滑常数模态上与通常乘积一致；相应的三项换位子的壳层级数按模态收敛。周期 Laplace 算子、Bessel 势与热半群分别以符号 $-4 pi^2 norm(k)^2$、$(1 + 4 pi^2 norm(k)^2)^(-1)$ 与 $e^(-4 pi^2 norm(k)^2 t)$ 作用于 Fourier 系数。用径向光滑磨子作周期磨光，在二维时 Wick 重整化常数为 $c_epsilon = sum_(k in bb(Z)^2) abs(hat(phi)(epsilon k))^2 / (1 + 4 pi^2 norm(k)^2)$。例如实值模态 $cos(2 pi x_0)$ 非零、光滑且属于所有 $c^beta$，而当 $beta > 0$ 时 Dirac 质量 $delta_0$ 不属于 $cal(C)^beta$。

最后考虑一维整直线上的乘法型随机热方程 $partial_t cal(Z) = (alpha/2) partial_(x x) cal(Z) + lambda cal(Z) xi$（$alpha > 0$，$xi$ 为时空白噪声）。其温和 Duhamel 方程与相应的鞅问题确定支撑在 $C([0, T], C(bb(R)))$ 上的唯一 Borel 概率律，窄楔初值的情形则支撑在 $C((0, T], C(bb(R)))$ 上。严格正性定理保证样本轨道严格为正，因此 Cole–Hopf 映射在严格正路径集上由 $F |-> ((t, x) |-> lambda^(-1) log F_t(x))$ 给出，在其外取零。

== 整数格点上的连续时间热核与局部中心极限定理

设 $u : bb(Z) -> bb(R)$。其最近邻离散拉普拉斯算子定义为
$ (Delta_"disc" u)(x) = u(x+1) + u(x-1) - 2u(x). $
该算子关于 $ell^2(bb(Z))$ 的配对是自伴的：在最近邻平移绝对可和的条件下，两个配对都可求和，并成立离散的分部求和公式，即把差分从一侧移到另一侧时伴随一个平移的重新编号。逐点的三角不等式界 $abs((Delta_"disc" u)(x)) <= abs(u(x+1)) + abs(u(x-1)) + 2 abs(u(x))$ 也同时成立。

#definition[格点热核][
设 $alpha > 0$，$tau >= 0$，$x in bb(Z)$。定义
$ p_tau(x) = frac(1, 2 pi) integral_(-pi)^(pi) exp(-alpha tau (1 - cos theta)) cos(theta x) dif theta. $
当 $tau = 0$ 时它退化为集中在 $x = 0$ 处的点质量。
]

记 $P_n(x)$ 为从 $0$ 出发、$n$ 步对称简单随机游走到达 $x$ 的概率，它同样有积分表示
$ P_n(x) = frac(1, 2 pi) integral_(-pi)^(pi) (cos theta)^n cos(theta x) dif theta. $
把这一表示逐项代入泊松展开，得到
$ p_tau(x) = e^(-alpha tau) sum_(n >= 0) frac((alpha tau)^n, n!) P_n(x). $

泊松展开还表明，该核是连续时间对称简单随机游走的转移概率：游走以速率 $alpha$ 在相邻格点之间等概率跳跃，$e^(-alpha tau)$ 是 $tau$ 时间内不跳跃的概率，而 $n$ 次跳跃后的位置分布正是 $P_n$。热核对 $tau$ 光滑，在 $tau$ 增加时质量向两侧扩散但总质量不变。

#theorem[格点热方程][
设 $alpha > 0$。对 $tau > 0$ 与 $x in bb(Z)$，
$ partial_tau p_tau(x) = frac(alpha, 2) (Delta_"disc" p_tau)(x), $
并且该等式对 $tau = 0$ 在右导数意义下仍然成立；等价地，它对 $s |-> p_(tau - s)(x)$ 在 $s in [0, tau]$ 上成立，积分形式的方程亦随之成立。
]

#proof[
在积分号下对 $tau$ 求导，并利用 $1 - cos theta$ 正是 $frac(alpha, 2) Delta_"disc"$ 的傅里叶符号；在 $tau = 0$ 处只能取单侧导数，因为把核在 $tau < 0$ 时延拓为零后，$s |-> p_s(0)$ 在 $0$ 处从 $0$ 跳变到 $1$，两侧可微性不成立。
]

#proposition[基本性质][
设 $alpha > 0$，$tau, tau_1, tau_2 >= 0$。则 $p_tau(x) > 0$（$tau > 0$），质量守恒 $sum_(x in bb(Z)) p_tau(x) = 1$，半群性质
$ sum_(y in bb(Z)) p_(tau_1)(x - y) p_(tau_2)(y) = p_(tau_1 + tau_2)(x), $
并且对任意 $sigma in bb(R)$，
$ sum_(x in bb(Z)) p_tau(x) e^(sigma x) = exp(alpha (op("cosh") sigma - 1) tau). $
]

#proof[
泊松级数给出非负性与总质量为 $1$；半群性质由傅里叶符号的乘法性得到；矩母函数则把单步的矩母函数 $op("cosh") sigma$ 按泊松复合。
]

由偶对称性把 $abs(x)$ 拆到两条半轴上，可得指数尾矩界
$ sum_(x in bb(Z)) p_tau(x) e^(beta abs(x)) <= 2 exp(alpha (op("cosh") beta - 1) tau) $
及其对 $abs((Delta_"disc" p_tau)(x))$ 的版本，后者的常数为 $4 (e^beta + 1)$。这类带权界说明，虽然热核只满足线性的扩散尺度 $tau^(1/2)$，它的空间尾部仍被指数矩控制，因此在带指数权的求和中可以与多项式衰减的估计配合使用。

估计部分的基础是三个初等不等式：在 $[-pi, pi]$ 上有 $frac(2, pi^2) theta^2 <= 1 - cos theta$；对 $u in [0,1]$ 有
$ abs(cos(theta x) - cos(theta y)) <= 2^(1-u) abs(theta)^u abs(x - y)^u, quad abs(e^(-A) - e^(-B)) <= abs(A - B)^u; $
以及四阶余项估计 $abs((1 - cos u) - u^2/2) <= u^4/24$。

#theorem[扩散衰减与 Hölder 估计][
设 $alpha > 0$，$tau >= 0$，$u in [0,1]$，$x, y in bb(Z)$。则
$ p_tau(x) <= 2 (1 + alpha tau)^(-1/2), $
$ abs(p_tau(x) - p_tau(y)) <= 4 abs(x - y)^u (1 + alpha tau)^(-(1+u)/2), $
并且当 $0 <= tau_1 <= tau_2$ 时，时间方向的差 $abs(p_(tau_2)(x) - p_(tau_1)(x))$ 满足同类型的 $u/2$ 阶估计，其扩散尺度因子与空间情形一致。
]

#proof[
二次下界给出高斯型的积分衰减；空间差用余弦因子的分数阶 Hölder 不等式与指数因子的 Hölder 不等式分别估计；时间差则由积分形式的热方程或半群性质化归为空间差。
]

#proposition[带权求和估计][
设 $alpha > 0$，$tau >= 0$，$u in [0,1]$，$Lambda >= 0$，$delta in (0,1]$。把未加权的 Fourier 型 Nash 界与指数尾矩界按权重 $1 - delta$ 与 $delta$ 插值，可得带权 $ell^1(bb(Z))$ 与 $ell^2(bb(Z))$ 的 Nash 型衰减界，以及对 $z |-> abs(p_tau(x - z) - p_tau(y - z))$ 与 $z |-> abs(p_(tau_2)(x - z) - p_(tau_1)(x - z))$ 的带权空间差界和时间差界；各常数显式依赖于 $alpha$、$Lambda$、$delta$ 与 $u$。
]

最后比较格点核与全直线上的连续热核
$ Phi_(alpha, t)(x) = (2 pi alpha t)^(-1/2) exp(-frac(x^2, 2 alpha t)), quad t > 0. $

#theorem[局部中心极限定理][
设 $alpha > 0$，$t > 0$。当 $N -> infinity$ 时，
$ N p_(N^2 t)(floor(N x) - y) - (2 pi alpha t)^(-1/2) exp(-frac((x - y/N)^2, 2 alpha t)) -> 0, $
且收敛对 $x in bb(R)$ 与 $y in bb(Z)$ 一致；在固定紧集上也有相应的显式高斯形式。
]

#proof[
在傅里叶积分中作代换 $theta = xi/N$，用四阶 Taylor 余项把符号 $exp(-alpha N^2 t (1 - cos(xi/N)))$ 与 $exp(-alpha t xi^2/2)$ 比较，再由控制收敛（或黎曼和）得到一致收敛。
]

定理中的一致性不加任何空间限制，因此格点核在抛物缩放 $x approx N x$、$tau = N^2 t$ 下逐点且一致地收敛到全直线热核；连续热核自身的傅里叶反演给出高斯表达式，这正是极限项的来源。在固定紧集上重复同一论证，可以把余项写成显式的高斯形式。

取 $alpha = 2$、$tau = 1$、$u = 1/2$、$Lambda = 1$、$delta = 1/2$，上述严格正性、Nash 界、空间 $1/2$ 阶 Hölder 界与带权估计同时成立，说明这些界并非空泛。

== 整直线上的乘性随机热方程

设 $alpha > 0$。一维热方程 $partial_t u = frac(alpha, 2) partial_(x x) u$ 在 $bb(R)$ 上的基本解为
$ G_alpha(t, x) = (2 pi alpha t)^(-1/2) exp(-frac(x^2, 2 alpha t)) $，当 $t > 0$ 时严格为正且空间总质量为 $1$；它满足 Chapman–Kolmogorov 恒等式
$ integral_(bb(R)) G_alpha(s, x - y) G_alpha(t, y) dif y = G_alpha(s + t, x) $。
由此定义热传播算子 $ (P_t^alpha f)(x) = integral_(bb(R)) G_alpha(t, x - y) f(y) dif y $。
对次指数增长的连续初值 $z_0$，即存在 $C, kappa >= 0$ 使 $abs(z_0(x)) <= C exp(kappa abs(x))$，轨道 $t |-> P_t^alpha z_0$ 在 $[0, T] times bb(R)$ 上连续。

#definition[整直线温和解与窄楔温和解][
设 $xi$ 为 $(0, infinity) times bb(R)$ 上的时空白噪声，$J$ 为由它驱动的适应 Walsh 随机积分，$lambda in bb(R)$。整直线温和解是指取值于 $C([0, T], C(bb(R)))$ 的随机过程 $Z$，满足
$ Z(t, x) = (P_t^alpha z_0)(x) + lambda integral_0^t integral_(bb(R)) G_alpha(t - s, x - y) Z(s, y) xi(dif s, dif y) $。
窄楔温和解是指取值于 $C((0, T], C(bb(R)))$ 的过程，满足同一等式，但以 $G_alpha(t, x)$ 取代热传播项，并以 $delta_0$ 为初始迹。
]

热核的平方与指数权估计给出了 Duhamel 项的先验控制；带指数权的 Volterra 压缩不等式（分别对应整直线核 $(t - s)^(-1/2)$ 与窄楔核 $sqrt(t) ((t - s) s)^(-1/2)$）以及偶数阶矩估计，使 Picard 迭代在 $L^{2m}$ 中收敛。

#theorem[存在性与矩估计][
在任一携带适应 Walsh 积分的概率空间上，整直线温和解存在，且对 $m = 7$ 有
$ sup_(t in [0, T]) bb(E)[Z(t, x)^(2m)] <= C exp(a abs(x)) $；
窄楔温和解存在，且满足高斯包络估计
$ bb(E)[Z(t, x)^(2m)] <= B G_alpha(t, x)^(2m) $。
]

证明思路是 Picard 迭代：迭代序列在加权 $L^{2m}$ 中一致有界，差分由 Volterra 压缩不等式控制，再由 Fatou 引理把界传到极限。所得解在每个紧盒 $[epsilon, T] times [-K, K]$ 上 $L^2$ 一致连续；配合 $[0, 1]^2$ 上的二进链式 Kolmogorov–Chentsov 定理与可数有理点上确界，得到连续修正。整直线情形下，若两解具有次指数二阶矩增长，则逐轨道唯一；窄楔情形亦然。解还满足时间平移半流（cocycle）恒等式。

Martingale 问题以空间配对 $lr(chevron.l f, phi chevron.r) = integral_(bb(R)) f(x) phi(x) dif x$ 表述：线性泛函 $M_t(phi)$ 与补偿二次泛函 $Q_t(phi)$ 都是鞅。

#theorem[温和解与鞅解的等价及分布唯一性][
具有次指数连续初值的整直线温和解恰为 Bertini–Giacomin 鞅解；窄楔温和解在正时间上给出相应的线性与二次鞅，并在 $t arrow.r 0$ 时以 $L^2$ 意义收敛到 Dirac 初始迹。任两个（可在不同概率空间上的）整直线温和解具有相同的路径分布；窄楔温和解亦然。
]

证明思路为双向的。正向由 Itô 等距与热核估计直接计算二次变差。反向则用截断的后向热核测试函数 $chi_R(y) G_alpha(t + delta - s, x - y)$，先在紧区间上作二进望远镜求和，再令截断半径趋于无穷、$delta arrow.r 0$，得到全直线上的 Duhamel 恒等式；所构造的正交随机积分由 Lévy 特征刻画识别为时空白噪声。分布唯一性则由夹断的时空网格离散格式给出：有限多个 $L^2$ 测试函数对白噪声的取值具有与具体实现无关的联合分布，而网格格式可在任意两个 Walsh 概率空间上同时实现，故有限维分布一致。

#theorem[比较原理与严格正性][
设整直线温和解的初值几乎必然非负，且满足 $bb(E)[Z(0, y)^2] <= C_0 exp(c_0 abs(y))$。则 $Z(t, x) >= 0$ 对所有 $(t, x) in [0, T] times bb(R)$ 同时几乎必然成立，并且二阶矩增长界沿时间传播。若 $Z_1(0, y) <= Z_2(0, y)$ 几乎必然成立，则 $Z_1(t, x) <= Z_2(t, x)$ 同时几乎必然成立。若初值连续、次指数、非负且不恒为零，则 $Z(t, x) > 0$ 在 $(0, T] times bb(R)$ 上几乎必然成立；窄楔解同样在 $(0, T] times bb(R)$ 上几乎必然严格为正。
]

证明思路是把噪声在空间上截断并磨光，用常系数比较得到非负性与比较原理，再取极限；严格正性则借助梯形初值经热传播后的统一正下界与噪声的局部小涨落估计。条件是尖锐的：去掉初值非平凡性时零解不严格为正；$alpha = lambda = 0$ 时紧支非负鼓包给出常值解；增长条件也不能去掉，$exp(x^2)$ 不满足次指数增长界。

#remark[基本情形][
当 $lambda = 0$ 时，$Z(t, x) = exp(x + frac(alpha t, 2))$ 既是整直线温和解也是鞅解，$G_alpha(t, x)$ 是严格为正的窄楔解；对任意 $alpha, lambda$，零初值给出零解。
]

== 整条直线上的随机热方程：Walsh 积分、矩估计与 Trotter 分裂

设 $(Omega, cal(F), mu)$ 为概率空间，$(cal(F)_t)_(t in bb(R))$ 为滤流，$W$ 为时空白噪声，即满足
$ bb(E)[W(f) W(g)] = integral_(bb(R)^2) f(s, y) g(s, y) dif y dif s $
的等距高斯过程。称 $W$ 关于该滤流是因果的，若对每个 $t$，$W$ 在半空间 $\{ s > t \}$ 上生成的 σ-代数与 $cal(F)_t$ 独立。称被积函数 $H(s, y, omega)$ 可预测，若它关于时空与样本的乘积可测结构可测，且对几乎处处的 $(s, y)$，$H(s, y, omega)$ 关于 $cal(F)_s$ 可测。记 $cal(P)_T$ 为支撑在 $(0, T] times bb(R)$ 上的平方可积可预测被积函数所成的空间。

#definition[适应 Walsh 积分算子][对时空矩形 $A subset (s, r] times bb(R)$ 与有界 $cal(F)_s$-可测的 $Y$，令 $J(1_A Y) = Y W(1_A)$。称线性映射 $J : cal(P)_T -> L^2(mu)$ 为适应 Walsh 积分算子，若它在上述简单被积函数上由该式给出，且对一切 $H in cal(P)_T$ 满足等距性 $bb(E)[J(H)^2] = integral H^2 dif nu$，其中 $nu$ 为时空 Lebesgue 测度。]

可预测阶梯函数在 $cal(P)_T$ 中按 $L^2(nu)$ 稠密，因此简单被积函数上的随机积分可以按等距性连续延拓。

#theorem[存在性与唯一性][对任意因果时空白噪声，存在适应 Walsh 积分算子 $J$。它满足极化恒等式
$ bb(E)[J(H_1) J(H_2)] = integral H_1 H_2 dif nu, $
且由同一白噪声驱动的任意两个适应 Walsh 积分算子在每个 $H in cal(P)_T$ 上几乎处处相等。]

#proof[在简单被积函数上构造积分并用阶梯函数的稠密性取极限；唯一性由等距性推出。]

这套积分的演算规则与 Itô 积分平行。乘积公式 $J(psi dot Y) = Y dot W(psi)$ 对支撑在 $(a, b] times bb(R)$ 上的 $psi in L^2(nu)$ 与 $cal(F)_a$-可测的 $Y in L^2(mu)$ 成立，并可延拓到无界的 $L^2$ 乘子；未来局部化 $J(1_(s > r) Y H) = Y J(1_(s > r) H)$ 与事件局部化给出条件零均值与相应的鞅结构。随机 Fubini 定理允许对任意 σ-有限参数空间上的 Bochner 积分与 $J$ 交换次序。连续适应过程给出的被积函数自动可预测；时间平移 $cal(F)_t^((t_0)) = cal(F)_(t + t_0)$ 与 $(tau_(t_0) H)(s, y, omega) = 1_(s > t_0) H(s - t_0, y, omega)$ 保持可预测性。

#lemma[奇异 Volterra 核的 Gronwall 不等式][对标准核 $K(t, s) = (t - s)^(-1/2)$ 与窄楔核 $tilde(K)(t, s) = ((t - s) s)^(-1/2)$，相应的 Volterra–Gronwall 不等式成立：若非负函数 $f$ 满足 $f(t) <= a(t) + c integral_0^t K(t, s) f(s) dif s$，则 $f$ 被 $a$ 与核 $K$ 的二重迭代卷积所控制。]

#proof[对核作 Abel 变换，用 Tonelli 定理交换积分次序，并对所得不等式再迭代一次。]

#theorem[Walsh 积分的 BDG 不等式][对每个 $m >= 1$，存在只依赖于 $m$ 的常数 $C_m > 0$，使对一切 $H in cal(P)_T$ 都有
$ bb(E)[abs(J(H))^(2m)] <= C_m bb(E)[lr(( integral H^2 dif nu ))^m]. $]

#proof[先对正交的有限程阶梯被积函数展开 $2m$ 次矩，并用中心高斯偶次矩 $bb(E)[Z^(2j)] = 2^j Gamma(j + 1/2) / sqrt(pi)$ 估计二项式系数和；再用位移二进胞腔平均与截断量子化逼近一般可预测被积函数，借助依测度收敛取极限。]

离散化框架如下。取 $Delta t = T / (N + 1)$，$h = sqrt(Delta t)$，$t_k = k Delta t$，空间胞腔 $I_j = (a_j, a_j + h]$，$a_j = (j - (N + 1)) h$，$j$ 遍历 $2 (N + 1)$ 个指标，胞腔上的噪声方差参数为 $sigma^2 = lambda^2 h$。指数 Trotter 分裂格式为
$ U_(k+1)(omega, x) = integral_(bb(R)) G_alpha(Delta t, x - y) M_k(omega, y) U_k(omega, y) dif y, $
其中 $G_alpha$ 为热核，$M_k(omega, y) = op("exp")((lambda / h) W_(k, j)(omega) - sigma^2 / 2)$ 当 $y in I_j$。

#theorem[指数 Trotter 分裂格式的一致估计][设初值 $U_0$ 关于 $cal(F)_0$ 与空间变量联合可测、非负，并满足 $bb(E)[U_0(y)^2] <= C_0 op("exp")(c abs(y))$。则存在与 $N$ 无关的常数，使离散解与离散 Walsh 被积函数的加权二阶矩一致有界；并且当 $N -> infinity$ 时，胞腔平均的离散 Trotter 被积函数在加权时空 $L^2$ 中关于 $(m, x)$ 一致收敛到 mild 方程的 Duhamel 被积函数。]

#proof[逐步估计使用离散 Volterra 和的界 $sum_(r=1)^m (Delta t) / sqrt(r Delta t) <= 2 sqrt(m Delta t)$ 及其指数加权形式 $sum_(r=1)^m Delta t op("exp")(- beta r Delta t) / sqrt(r Delta t) <= 5 / sqrt(beta)$，误差项用 $(a - b)^2 <= 2 a^2 + 2 b^2$ 拆分后按时间层分解求和。]

mild 解的先验估计同样来自 BDG 不等式：整条直线上的 Walsh 卷积具有加权 $L^(2m)$ 矩界；取 $m = 7$、指数 $q = 3$ 时得到二维 Kolmogorov 增量界，而加权 $L^2$ 差分估计是压缩的。这些界与上述 Gronwall 引理一起构成 mild 解构造和离散误差估计的输入。

#theorem[鞅问题解与 mild 解的等价性][整条直线上的 Bertini–Giacomin 鞅问题的解与整条直线随机热方程的 mild 解相互对应，并且路径分布唯一。]

#proof[在磨光的 Duhamel 恒等式中令下截断 $a_n$ 递减趋于 $0$、末端磨光尺度 $delta_n$ 递减趋于 $0$ 取极限。]

正时间上的鞅解接口由整条直线与窄楔两种情形共同满足，其生成元内积等距把鞅问题与 Dirichlet 型算子联系起来；全时间因果白噪声可提升到乘积空间上的滤流。

== 斯科罗霍德空间与 J_1 拓扑

设 E 为拓扑空间。称路径 $x : bb(R)_(>= 0) -> E$ 为 càdlàg 的，若它在每一点右连续，并且在每个正时刻有左极限。右连续性与左极限的存在性在连续严格递增的时间重参数化下保持，在连续映射的后复合下也保持；阶梯路径 $t |-> x_(floor(c t))$ 总是 càdlàg 的，而示性函数 $bold(1)_((1, infinity))$ 在 $t = 1$ 处不右连续。càdlàg 路径在每个紧区间上的像有界，并且至多有可数个不连续点。

#definition[半直线上的斯科罗霍德空间][设 E 为伪度量空间，记 $D([0, infinity), E)$ 为全体 càdlàg 路径 $x : bb(R)_(>= 0) -> E$ 所成的集合。对 $T >= 0$ 与 $epsilon > 0$，令
$ U_(T, epsilon) = lr(\{ (x, y) | exists gamma, op("sup")_(t <= T) abs(gamma(t) - t) < epsilon and op("sup")_(t <= T) d(x(gamma(t)), y(t)) < epsilon \}) , $
其中 gamma 取遍 $bb(R)_(>= 0)$ 的全体保序双射（时间变换），d 为 E 的度量。族 $lr(\{ U_(T, epsilon) \})$ 构成 $D([0, infinity), E)$ 上一致结构的邻近基，其诱导的拓扑称为 J_1 拓扑。]

紧区间情形完全类似：对任意 $T >= 0$，记 $D([0, T], E)$ 为闭区间 $[0, T]$ 上 càdlàg 路径的空间，其 J_1 一致结构由时间变换 $gamma : [0, T] -> [0, T]$ 与状态空间的一致邻近给出。当 $E = bb(R)$、$T = 1$ 时，将该空间记作 $cal(D)[0, 1]$。

#definition[Billingsley 度量与连续性模][在 $cal(D)[0, 1]$ 上，令
$ d_(J_1)(f, g) = op("inf")_lambda op("max")(op("sup")_t abs(lambda(t) - t), op("sup")_t abs(f(lambda(t)) - g(t))) , $
其中 lambda 取遍 $[0, 1]$ 的全体保序同胚。对 $delta > 0$，三点模 $w''(f, delta)$ 是所有满足 $t_1 <= t <= t_2$ 与 $t_2 - t_1 <= delta$ 的三点组上 $min(abs(f(t) - f(t_1)), abs(f(t_2) - f(t)))$ 的上确界；阶梯分割模 $w'(f, delta)$ 是使 f 能被某个间距均大于 delta 的有限分割上的阶梯函数以误差不超过 c 逼近的最小 $c >= 0$。]

#proposition[基本性质][设 E 为可分伪度量空间。则：(1) 在每个紧区间上一致收敛蕴含 J_1 收敛；若极限路径连续，则 J_1 收敛等价于局部一致收敛；(2) 连续路径的嵌入连续，逐点求值在路径的连续点处连续，后复合 Lipschitz 映射或一致连续映射保持 J_1 连续性，连续线性映射的后复合与单位区间上的 Bochner 积分泛函亦然；(3) J_1 一致结构有可数基，故空间可伪度量化，当 E 为度量空间时它是 Hausdorff 的；(4) 坐标求值 Borel 可测，Borel sigma-代数与由全体坐标求值生成的柱 sigma-代数相同。]

#proof[取恒等时间变换即得 (1) 的正向，反向则利用 càdlàg 路径在有限多个跳跃之外振幅一致小这一事实。(2) 与 (3) 由邻近基的直接估计得到；(4) 先把闭球的原像写成可数多个开集条件的交，再用状态空间的第二可数性取出可数生成族。]

#theorem[阿尔泽拉–阿斯科利型紧性准则][设 K 为 $cal(D)[0, 1]$ 的闭子集。若 $op("sup")_t abs(f(t))$ 在 K 上一致有界，且当 $delta -> 0$ 时 $op("sup")_(f in K) w'(f, delta) -> 0$，则 K 在 $d_(J_1)$ 下紧。在 $D([0, infinity), bb(R))$ 上，子集 A 的闭包紧，当且仅当对每个 $T >= 0$，上确界范数 $op("sup")_(t <= T) abs(x(t))$ 在 A 上一致有界且 $op("sup")_(x in A) w'_x(delta, T) -> 0$；仅对一个 T 要求此条件不足以保证相对紧性。]

#proof[在 delta-稀疏分割上用阶梯函数逼近每个路径，w' 的一致消失给出等度逼近性；结合一致有界与对角线抽取，得到在每个有限时间网格上收敛的子列，再由阶梯模在 J_1 扰动下的稳定性以及模比较 $w'(f, delta) <= 4 M$ 推出 J_1 收敛，其中 M 控制 $w''(f, 3 delta)$ 与端点附近的振幅。]

#theorem[普罗霍罗夫型弱收敛与 Aldous 紧性准则][设 E 为可分度量 Borel 空间，mu_n 与 mu 为 $D([0, infinity), E)$ 上的概率测度。若 $lr((mu_n))$ 的律构成紧族，且对任意有限时间组 $t_1 < dots < t_k$，$mu_n$ 的相应边缘分布弱收敛于 mu 的边缘分布，则 $mu_n$ 弱收敛于 mu；概率测度由其有限维分布唯一决定，且只需在稠密时间子集上比较。又若 $lr((X_i))$ 是一族取值于 $cal(D)[0, 1]$ 的适应过程，其粗尺度 $theta_0 < 1/4$ 上的停时增量一致有界、细尺度上的二进阶梯模尾概率一致小，则 $lr((X_i))$ 的律构成紧族。]

#proof[有限维分布的收敛给出柱集上的一致逼近，而紧性把该逼近提升为弱收敛；固定不连续时刻至多可数，故稠密时间子集上的边缘分布已足够。Aldous 准则由粗细两个尺度上的停时模估计与二进阶梯模的尾界给出。]

#corollary[时间反演与最早最大化点][在 $cal(D)[0, 1]$ 上令 $cal(R)(f)(s) = f((1 - s)-)$。则 cal(R) 关于 $d_(J_1)$ 是 1-Lipschitz 的，因而连续且 Borel 可测；$cal(R)(cal(R)(f)) = f$ 当且仅当 f 在右端点 1 处连续。又令 $t^*(f)$ 为使 $max(f(t), f(t-))$ 达到上确界的最小时刻，则 $t^* : cal(D)[0, 1] -> [0, 1]$ Borel 可测，且在最大点唯一的连续路径处 J_1 连续。]

#proof[反射共轭保持时间变形的上确界，故反演不增大 J_1 代价。包络 $t |-> max(f(t), f(t-))$ 上半连续，因而达到上确界的点集是闭集，其下确界即最早最大化点。]

阶梯路径 $bold(1)_([1/2, 1])$ 属于 $cal(D)[0, 1]$ 而不属于连续路径空间，其反演为 $bold(1)_([0, 1/2))$；最早最大化点在常值路径 1 处不连续，因为路径 $t |-> 1 + (n + 1)^(-1) t$ 的最大点恒为 1，而常值路径的最大点取为 0。

== 尖峰样本协方差与 Marchenko–Pastur 谱理论

设 $gamma >= 0$，记 $a_-(gamma) = (1 - sqrt(gamma))^2$，$a_+(gamma) = (1 + sqrt(gamma))^2$。

#definition[Marchenko–Pastur 律与主势函数][
参数为 $gamma$ 的 Marchenko–Pastur 律在 $(a_-(gamma), a_+(gamma))$ 上的密度为 $frac(sqrt((x - a_-(gamma))(a_+(gamma) - x)), 2 pi gamma x)$，其余处为零；当 $0 < gamma < 1$ 时它在 $0$ 处还带有质量 $1 - gamma^(-1)$。其 Stieltjes 变换在 $z > a_+(gamma)$ 处由
$ m_gamma(z) = -frac(z + gamma - 1 - sqrt((z - a_-(gamma))(z - a_+(gamma))), 2 gamma z) $
给出（$gamma = 0$ 时取 $m_0(z) = (1 - z)^(-1)$），并定义主势函数 $psi_gamma(z) = -z m_gamma(z)$。
]

该测度是概率测度当且仅当 $gamma >= 0$；其支集含于 $[0, a_+(gamma)]$，一阶矩恒为 $1$。

#lemma[主势函数的二次恒等式与值域][
若 $0 <= gamma$ 且 $z > a_+(gamma)$，则 $gamma z m_gamma(z)^2 + (z + gamma - 1) m_gamma(z) + 1 = 0$。函数 $m_gamma$ 在 $(a_+(gamma), infinity)$ 上严格递增，$psi_gamma$ 严格递减；当 $gamma > 0$ 时
$ psi_gamma((a_+(gamma), infinity)) = (1, 1 + gamma^(-1/2)) $，
而 $gamma = 0$ 时该值域为 $(1, infinity)$。
]
#proof[将密度代入积分即得二次恒等式；对它求导并利用根式在区间内的正性得到单调性，再由两端极限定出值域。]

设 $v$ 为 $bb(R)^p$ 中的单位向量。秩一尖峰总体协方差矩阵为 $Sigma(sigma^2, theta, v) = sigma^2 I + theta v v^*$，其对称着色算子为 $L = sqrt(sigma^2) I + (sqrt(sigma^2 + theta) - sqrt(sigma^2)) v v^*$，满足 $L^2 = Sigma$。二者的逆由 Sherman–Morrison 公式显式给出，行列式与正半定性的刻画同样可以显式写出。当 $theta >= 0$ 时，$Sigma$ 的最大特征值为 $sigma^2 + theta$，其余特征值均为 $sigma^2$；有限个尖峰的情形由 $sigma^2 I + V D V^*$ 给出，其中 $D$ 为对角阵，其谱结构与行列式公式是秩一情形的直接推广。

#theorem[尖峰样本矩阵的长期方程][
设 $S$ 为 $p times p$ 矩阵，$v$ 为单位向量，$theta > -1$ 且 $theta != 0$，并令 $hat(S) = L(1, theta, v) S L(1, theta, v)$。若 $z$ 不属于 $S$ 的谱，则 $z$ 属于 $hat(S)$ 的谱当且仅当
$ -z lr(chevron.l v, (S - z I)^(-1) v chevron.r) = 1 + theta^(-1) $。
若 $S$ 为厄米矩阵，$lambda$ 为 $hat(S)$ 的特征值且不在 $S$ 的谱中，则相应的特征向量都落在 $L^(-1)(S - lambda I)^(-1) v$ 张成的一维子空间内，与 $v$ 的内积非零；对单位特征向量 $u$ 有
$ abs(lr(chevron.l v, u chevron.r))^2 = frac(1 + theta, theta (theta lambda^2 norm((S - lambda I)^(-1) v)^2 - (1 + theta))) $。
]
#proof[着色算子可逆，故 $hat(S)$ 与 $S Sigma(1, theta, v)$ 相似，特征多项式相同；再按 Weinstein–Aronszajn 恒等式分解秩一扰动的行列式即得长期方程。特征向量的结论由解线性方程组并对预解式二次型求导得到。]

在有限样本上，着色扰动满足 $norm(hat(S) - Sigma) <= (sigma^2 + theta) norm(S - I)$，结合 Weyl 不等式与 Davis–Kahan 定理即给出特征值与主特征向量的稳定性。

一般总体谱分布的情形由 Silverstein 方程刻画：设 $H$ 为支撑紧含于 $[0, infinity)$ 的概率测度，$c >= 0$，则
$ -frac(1, m(z)) = z - c integral frac(t, 1 + t m(z)) dif H(t) $
在上半平面有唯一满足 $op("Im") m(z) > 0$ 的解，该解全纯并唯一确定广义 Marchenko–Pastur 概率测度。当 $c > 0$，且 $x_0$ 位于 $H$ 的上支撑边缘右侧并满足 $c integral (t / (x_0 - t))^2 dif H(t) < 1$ 时，$x_0$ 是该测度上边缘的一个上界。

#theorem[各向异性 Marchenko–Pastur 律与广义 BBP 相变][
设 $p_k / n_k -> c > 0$ 且样本量严格递增，$Z_k$ 为条目相互独立、零均值、单位方差且四阶矩一致有界的随机矩阵，$A_k$ 为半正定总体协方差矩阵，其算子范数一致有界且经验谱分布收敛于 $H$。令 $S_k = A_k^(1/2) S(Z_k) A_k^(1/2)$，则几乎必然地 $S_k$ 的经验谱分布弱收敛于参数为 $c$ 与 $H$ 的广义 Marchenko–Pastur 律。若 $A_k$ 另有 $r$ 个固定尖峰 $alpha_1 >= dots >= alpha_r$ 位于 $H$ 的上支撑边缘之上，则超临界尖峰对应的样本特征值几乎必然收敛到由 Silverstein 方程在实轴上确定的离群位置，临界与亚临界尖峰以及最大的非尖峰特征值则收敛到广义 Marchenko–Pastur 律的上边缘。
]
#proof[先逐元素截断并标准化，把问题化为有界四阶矩情形；借助留一列分解、二次型的高阶矩不等式与 Efron–Stein 方差估计得到预解式的确定性等价。随后在谱边缘附近用差分 Poisson 核控制支撑外的特征值个数，并以三十二阶矩的鞅 Rosenthal 估计完成自举。]

去掉条目独立性，或去掉“最大的非尖峰总体特征值收敛到 $H$ 的上支撑边缘”这一无离群条件，结论均不成立；相应的反例由所有条目取同一个 Rademacher 变量的矩阵给出。

当 $H$ 为 $1$ 处的点质量时，临界尖峰强度为 $theta_c(gamma) = sqrt(gamma)$。对 $theta > sqrt(gamma)$，离群位置为 $lambda_"BBP" = (1 + theta)(1 + gamma / theta)$，特征向量对齐度为 $frac(theta^2 - gamma, theta(theta + gamma))$，二者由 $m_gamma(lambda_"BBP") = -(theta + gamma)^(-1)$ 与长期方程相互刻画。映射 $theta |-> lambda_"BBP"$ 是 $(sqrt(gamma), infinity)$ 到 $(a_+(gamma), infinity)$ 的严格递增保序同构，其逆为 $hat(theta)(gamma, lambda) = frac(lambda - 1 - gamma + sqrt((lambda - a_-(gamma))(lambda - a_+(gamma))), 2)$。

#corollary[最优秩一收缩][
设 $gamma > 0$ 且 $theta > sqrt(gamma)$。用方向 $u$ 的秩一尖峰逼近方向 $v$ 的尖峰时，Frobenius 风险在幅度 $theta abs(lr(chevron.l v, u chevron.r))^2$ 处取得唯一最小值；相应的特征值收缩估计在 $lambda_"BBP"$ 处取 $1 + frac(theta^2 - gamma, theta + gamma)$，它严格小于总体尖峰特征值 $1 + theta$，而 $lambda_"BBP"$ 严格大于 $1 + theta$。
]

== 尖峰样本协方差矩阵的谱边缘与相变

设 $H$ 为 $[0, infinity)$ 上紧支撑的 Borel 概率测度，$c > 0$ 为样本量与维数之比。由 $(c, H)$ 唯一确定广义 Marchenko–Pastur 律 $mu_(c,H)$ 及其伴随律 $omega_(c,H)$，并记 $b_H$ 为 $H$ 的支撑上缘。尖峰样本协方差问题关心的是：当总体协方差在少数方向上的特征值远离 $H$ 的支撑时，相应的样本特征值是仍被吸在体边缘，还是脱离体而成为离群值。

矩的计算是整个分析的第一步。对 $p times n$ 矩阵 $W$，迹矩 $op("tr")((W W^T)^m)$ 可精确展开为长度 $2m$ 的闭二分游走之和；每个游走由行、列指标函数给出顶点与边的编码，并可借助势函数作规范编码，以控制同一游走的重数。这一展开是后续高阶矩算子范数估计的出发点。

#definition[Silverstein 阈值、转移映射与体边缘][
对 $x > b_H$ 令
$ J_(c,H)(x) = c integral (t / (t - x))^2 dif H(t), quad psi_(c,H)(x) = x lr(( 1 + c integral t / (x - t) dif H(t) )) . $
尖峰阈值与体右边缘分别定义为
$ lambda^*_(c,H) = op("inf") lr(\{ x > b_H | J_(c,H)(x) <= 1 \}), quad b_(c,H) = op("inf") psi_(c,H) lr(( lambda^*_(c,H), infinity )) . $
]

#theorem[Silverstein–Choi 右支撑边缘][
设 $H$ 为 $[0, infinity)$ 上紧支撑的概率测度，$c > 0$。则 $mu_(c,H)$ 的支撑上缘恰为 $b_(c,H)$。此外，对 $x > lambda^*_(c,H)$ 有自复合恒等式 $psi_(c, mu_(c,H))(psi_(c,H)(x)) = psi_(c,H)(x)^2$，并且对任意 $c_1 > 0$ 与 $c_2 in bb(R)$ 恒有 $b_(c_1,H) <= lambda^*_(c_2, mu_(c_1,H))$。
]

#proof[
右边缘的刻画由 Silverstein 不动点方程的单调性与阈值积分的符号变化给出，自复合恒等式则说明转移映射在体外的二次结构，迭代支配性则由阈值积分关于 $c$ 的单调性得到。对标准情形 $H = delta_1$，所得体律无原子，且在 $1/2$ 处其分布函数严格小于 $1$。
]

随机矩阵一侧取缩放平方根样本矩阵 $n^(-1/2) B^(1/2) Z$，其 Gram 矩阵就是各向异性样本协方差，而伴随矩阵 $n^(-1) Z^T A Z$ 与它具有相同的非零谱（按降序补零）。浓度工具包括留一法的偶数阶 Burkholder–Rosenthal 界、列独立性以及 Stieltjes 变换的 McDiarmid 有界差分：改动一列使 $n^(-1) op("tr")(A R(z))$ 的改变量不超过 $2C / (n op("Im") z)$，由此得到指数尾界。Silverstein 方程的稳定性由积分 $c integral t^2 / abs(s - t)^2 dif H(t)$ 控制；配合截断矩阵到嵌套切片的转移，以及从 $z_m = q + i / (m+1)$ 到实轴 $q > b_(c,H)$ 的解析延拓，第零阶段的平均偏差界 $O(n^(-1/2) v^(-3) + n^(-1) v^(-4))$ 于是转化为体外的实轴长期方程极限。标准 Marchenko–Pastur 律的对数势 $integral log(1 + eta x) dif mu_gamma(x)$ 在 $eta > 0$ 时有限，并可借助根式核 $F(x, z) = (sqrt(x (1 + sqrt z)^2 + 1) - sqrt(x (1 - sqrt z)^2 + 1))^2$ 写成根式闭式；对其求导即可把预解式矩 $integral x / (1 + eta x) dif mu_gamma(x)$ 化为同一核的有理式。

#proposition[负实轴上的 Silverstein 方程][
设 $c > 0$，$lambda > 0$，并记
$ v(lambda) = integral (s + lambda)^(-1) dif omega_(c,H)(s), quad m(lambda) = integral (s + lambda)^(-1) dif mu_(c,H)(s) . $
则
$ v(lambda)^(-1) = lambda + c integral t / (1 + t v(lambda)) dif H(t), quad m(lambda) = (v(lambda) - (1 - c) / lambda) / c, $
且导数满足
$ v'(lambda) = lr(( v(lambda)^(-2) - c integral t^2 / (1 + t v(lambda))^2 dif H(t) ))^(-1) . $
这些量严格为正，并且是上半平面相应 Stieltjes 变换的边界极限。
]

#theorem[加权预解式迹的 Ledoit–Péché 极限][
设 $S_k = n_k^(-1) Z_k^T A_k Z_k$，总体谱测度趋于 $H$，$p_k / n_k -> c$，且 $sum_k n_k^(-2) < infinity$，$norm(A_k)$ 最终一致有界。则在同一个满测度事件上，对每个满足 $op("Im") z > 0$ 的 $z in bb(C)$，
$ p_k^(-1) op("tr") lr(( A_k (S_k - z I)^(-1) )) -> c^(-1) lr(( -(z g_(c,H)(z))^(-1) - 1 )), $
其中 $g_(c,H)$ 为伴随律的 Stieltjes 变换；对每个 $lambda > 0$ 相应地有
$ p_k^(-1) op("tr") lr(( A_k (S_k + lambda I)^(-1) )) -> c^(-1) lr(( (lambda v(lambda))^(-1) - 1 )) . $
]

#theorem[广义 BBP 相变][
设总体协方差在尖峰方向上的特征值为 $alpha$，体方差为 $sigma^2 > 0$，纵横比 $c > 0$。若 $alpha > sigma^2 (1 + sqrt c)$，则对应的各向同性样本特征值几乎必然收敛到
$ alpha lr(( 1 + c sigma^2 / (alpha - sigma^2) )) ; $
否则它收敛到体边缘 $sigma^2 b_c$，其中 $b_c$ 为标准 Marchenko–Pastur 律的支撑上缘。以 $alpha = sigma^2 (1 + theta)$ 参数化时，该极限等于 $sigma^2$ 乘以相应的 BBP 顶特征值函数。
]

#proof[
把样本协方差与伴随矩阵的长期方程约化为总体谱测度 $H$ 的确定性函数，再结合右边缘刻画、负实轴上的 Silverstein 方程与加权预解式迹的几乎必然极限，即可在体外的实轴上逐点取极限；所需的一致控制由谱网格上的 Stieltjes 尾界与截断转移给出，而阈值的迭代支配性保证极限落在体边缘之内或之外。
]

== 乘积尖峰样本协方差：范数控制与预解式近似

设 $W$ 是 $p times n$ 实随机矩阵，其元素相互独立、可测、均值为零、方差为一，并具有统一的四阶矩界 $M_4$；这样的矩阵称为标准化数组。若还有 $abs(W_(i j)) <= K$ 处处成立，则称为 $K$-有界标准化数组。沿 Marchenko–Pastur 标度，$p$ 与 $n$ 同阶增长且 $frac(p, n) -> c$。样本协方差矩阵指 $n^(-1) W W^top$；给定半正定矩阵 $A$，各向异性样本协方差矩阵指 $A^(1/2) (n^(-1) W W^top) A^(1/2)$，其算子范数不超过 $norm(A)$ 与样本协方差算子范数之积，更换数据矩阵时相应的扰动界同样成立。

对四阶矩统一可积的标准化数组序列，以 $n^(1/3)$ 与 $delta sqrt(n)$ 为阈值作三路截断，再逐元素重新中心化并重新标定方差，所得矩阵仍为标准化数组，并以 $4 n^(1/3)$ 为界，从而把一般情形化为有界情形。范数估计本身依赖如下组合界。

#lemma[Schur 判别法][
  设实矩阵 $A$ 的每一行的 $ell^1$ 范数不超过 $R$，每一列的 $ell^1$ 范数不超过 $C$，则 $norm(A) <= sqrt(R C)$。
]

若每行每列至多含 $d$ 个非零元且 $abs(A_(i j)) <= alpha$，则 $norm(A) <= d alpha$；一般地，算子范数不超过 Frobenius 范数 $sqrt(sum_(i, j) A_(i j)^2)$。

迹矩的展开归结为二分图上的闭迹计数。长度 $L$ 的闭迹 $w$ 在第 $s$ 步经过的无向边是 $lr(\{ w_s, w_(s+1) \})$，其重数是这条边出现的步数。规范闭迹指无自环、且每条无向边至少被经过两次的闭迹。

#lemma[规范闭迹计数][
  长度为 $L$、顶点集大小为 $v$ 的规范闭迹至多有 $4^L v^(6 (L - 2 (v - 1)))$ 条。
]

#proof[
  按 Füredi–Komlós 编码逐步记录首次访问的顶点与边：每一步至多有四个局部选择，每新增一个顶点至多增加六个编码自由度，而生成树部分占用 $2(v-1)$ 步。
]

#proposition[Füredi–Komlós 迹矩界][
  设 $W$ 为 $K$-有界标准化数组，$K >= 1$，$k >= 1$，$n > 0$，则
  $ bb(E) op("tr")((n^(-1) W W^top)^k) <= n (16 (1 + frac(p, n)))^k sum_(m=0)^(k-1) (frac((k+1)^12 K^2, n))^m $。
]

对半正定矩阵 $B$ 有 $norm(B)^k <= op("tr")(B^k)$，于是取 $k = 2 floor(log_2 (n+2)) + 2$ 并结合截断即得

#theorem[样本协方差的算子范数][
  沿 Marchenko–Pastur 标度，任意一列 $4 n^(1/3)$-有界标准化数组 $W_j$ 满足
  $ bb(P) ( norm(n^(-1) W_j W_j^top) > 32 (2 + c) ) -> 0 $。
]

#proof[
  迹矩按规范闭迹展开，独立性把每条闭迹的贡献化为各阶矩之积，计数引理给出闭迹总数；代入 $K = 4 n^(1/3)$ 后矩界成为指数小量，再由 Markov 不等式得到所述结论。
]

以下转向预解式的精细结构。记 $R(z) = (A^(1/2) (n^(-1) W W^top) A^(1/2) - z I)^(-1)$，其中 $z in bb(C)$ 且 $eta = op("Im") z > 0$；实矩阵 $M$ 的复化记作 $M_(bb(C))$。把 $W$ 的第 $j$ 列置零得到去掉第 $j$ 列的矩阵 $W^((j))$，相应的预解式与 $R(z)$ 之间由 Sherman–Morrison 秩一公式联系，并由此给出伴随的 Stieltjes 恒等式。

#remark[方差的 Efron–Stein 估计][
  复值随机变量的 Efron–Stein 方差不等式对任意去一列代理成立。结合列的相互独立性与四阶矩的线性型估计，各向异性预解式的迹与伴随 Stieltjes 变换的方差为 $O(n^(-2) eta^(-10))$，而双线性型 $u^top R(z) v$ 的方差为 $O(n^(-1) eta^(-6))$。
]

最后构造有限样本的确定性等价。令
$ b(z) = (1 + n^(-1) bb(E) op("tr")(A_(bb(C)) R(z)))^(-1), quad D(z) = (b(z) A_(bb(C)) - z I)^(-1) $。
其分母不为零，且 $abs(b(z)) <= frac(norm(z), eta)$，$op("Im") b(z) <= 0$，$op("Im") (- b(z) / z) > 0$。记 $beta_j$ 为第 $j$ 列对应的去一列标量。

#theorem[预解式的确定性等价][
  设 $A$ 半正定、$W$ 为有界标准化数组、$C$ 为确定性矩阵、$eta > 0$。则存在只依赖于 $p$、$n$、$M_4$、$norm(A)$ 与 $z$ 的显式量 $E$（形如 $3 (frac(norm(z), eta))^4$ 乘以由 $M_4$、$frac(p, n)$、$norm(A)$ 与 $eta^(-2)$ 构成的 $O(n^(-1))$ 因子），使得 $bb(E) norm(beta_j - b(z))^2 <= E$，并且
  $ norm( n^(-1) bb(E) op("tr")(C (R(z) - D(z))) ) <= O(n^(-1) eta^(-3)) + sqrt(E) O(eta^(-2)) $。
]

#proof[
  迹偏差经去一列分解与 Stieltjes 恒等式化为各列的标量偏差；标量偏差的平方期望由 Efron–Stein 估计与四阶矩界控制，最后对 $norm(A)$ 与 $eta$ 的幂次作粗估即得。
]

== 高斯乘法混沌、共形 KPZ 标度与平面界面的变分原理

设 $(Omega, P)$ 为概率空间，$G$ 为方差 $v$ 的中心化高斯随机变量。对耦合常数 $gamma$，其 Wick 重整化指数权重定义为 $W_(gamma, v)(G) = op("exp")(gamma G - frac(gamma^2 v, 2))$。该权重对任意 $gamma$ 可积，期望恒为 $1$，二阶矩为 $op("exp")(gamma^2 v)$。给定有限测度空间 $(D, nu)$ 上联合可测的高斯场 $X$ 与可测方差分布 $v$，集合 $A$ 的正则化乘法混沌质量为 $M_(gamma, X, v)(A) = integral_A W_(gamma, v(x))(X_x) dif nu(x)$，其期望仍为 $nu(A)$。若 $X_x + X_y$ 是方差 $u$ 的中心化高斯变量，记 $c = frac(u - v(x) - v(y), 2)$，则两点关联为 $op("exp")(gamma^2 c)$；沿独立增量高斯序列的部分和作 Wick 指数，得到一个鞅。一维径向对数核 $K_gamma(r) = op("exp")(gamma^2 op("log") r^(-1))$ 在 $(0, 1]$ 上可积当且仅当 $abs(gamma) < 1$，此时积分为 $frac(1, 1 - gamma^2)$。

#definition[Liouville 参数与共形 KPZ 映射][对 $gamma > 0$，定义背景荷 $Q(gamma) = frac(2, gamma) + frac(gamma, 2)$、中心荷 $c_"LQG"(gamma) = 1 + 6 Q(gamma)^2$，以及指数映射 $Phi_gamma(Delta) = (1 - frac(gamma^2, 4)) Delta + frac(gamma^2, 4) Delta^2$。称欧氏指数 $Delta_0$ 与量子指数 $Delta$ 满足共形 KPZ 关系，若 $Delta_0 = Phi_gamma(Delta)$。]

#theorem[共形 KPZ 标度关系][对每个 $gamma > 0$，$Phi_gamma$ 在 $bb(R)$ 上严格凸；在次临界区间 $0 < gamma < 2$ 上，它限制为 $[0, 1]$ 到 $[0, 1]$ 的双射。当 $0 < gamma <= 2$ 且 $Delta_0 >= 0$ 时，存在唯一的非负 $Delta$ 满足 $Delta_0 = Phi_gamma(Delta)$，即
$ Delta = frac(sqrt((1 - frac(gamma^2, 4))^2 + gamma^2 Delta_0) - (1 - frac(gamma^2, 4)), frac(gamma^2, 2)) $。
此外 $c_"LQG"(gamma) = 25$ 当且仅当 $gamma = 2$，并且有对偶恒等式 $Phi_(frac(4, gamma))(frac(gamma^2, 4) Delta + 1 - frac(gamma^2, 4)) = Phi_gamma(Delta)$。]

上半平面中，实驱动点 $u$ 处的弦 Loewner 向量场为 $V_u(z) = frac(2, z - u)$。若曲线 $gamma(t)$ 始终留在开上半平面并满足 $gamma'(t) = V_(U(t))(gamma(t))$，则称其为驱动 $U$ 的弦 Loewner 轨道；其虚部沿凸时间区间严格递减，零驱动时 $gamma(t)^2 - 4t$ 守恒，对应竖直裂缝 $z arrow.r sqrt(z^2 + 4t)$。向量场在无穷远处满足 $z V_u(z) -> 2$，这正是半平面容量的流体归一化；紧包 $K$ 的容量满足 $op("hcap")(r K) = r^2 op("hcap")(K)$。以 $sqrt(kappa) B_t$ 为驱动的包族给出弦 $"SLE"_kappa$，它在扩散标度与保角映射下不变，后者在带标记的 Jordan 区域上适定，且保角映射保持 Hausdorff 维数。

#theorem[弦 SLE 的中心荷与对偶性][设 $c_"SLE"(kappa) = frac((3 kappa - 8)(6 - kappa), 2 kappa)$，边界指数 $h_(1, 2)(kappa) = frac(6 - kappa, 2 kappa)$，Bessel 维数 $d(kappa) = 1 + frac(4, kappa)$。对 $kappa > 0$ 有对偶 $c_"SLE"(frac(16, kappa)) = c_"SLE"(kappa)$ 与普遍上界 $c_"SLE"(kappa) <= 1$；等号 $c_"SLE"(kappa) = 1$ 当且仅当 $kappa = 4$，而 $c_"SLE"(kappa) = 0$ 当且仅当 $kappa = frac(8, 3)$ 或 $kappa = 6$。把 $"SLE"_(gamma^2)$ 耦合到 $gamma$-Liouville 量子引力时，$c_"SLE"(gamma^2) + c_"LQG"(gamma) = 26$。又 $d(kappa) <= 2$ 当且仅当 $kappa >= 4$，这区分了简单曲线相与自触相、空间填充相。]

自旋玻璃一侧的解析工具是有限维高斯 Poincaré 不等式（适用于偏导有界且至多线性增长的 $C^1$ 函数）以及概率空间上的贪心 Turán 积分不等式：若 $S$ 中不存在 $(k+1)$ 个两两不相邻的顶点（零测度意义下），则 $integral_S (1 - w(x))^m dif nu(x) <= frac(k, m + 1)$，其中 $w(x)$ 为 $x$ 的归一化度。

#proposition[高斯比较与 Guerra 插值][设 $S$ 为非空有限集，$X, Y$ 为其上的中心化高斯场，协方差之差处处不超过 $Delta$，则
$ abs(bb(E) op("log") sum_(s in S) op("exp")(b_s + X_s) - bb(E) op("log") sum_(s in S) op("exp")(b_s + Y_s)) <= Delta $。
Guerra 插值场 $H_t = sqrt(t) U + sqrt(1 - t) V$ 的协方差沿 $t$ 线性过渡；对数配分函数的插值导数由高斯分部积分化为一个 softmax 方差，故非负。Parisi 分数对数矩算子 $Lambda_(mu, m)(X) = frac(1, m) op("log") integral op("exp")(m X) dif mu$ 对 $m > 0$ 保序、关于指数单调、关于 $X$ 凸，并由 Jensen 不等式不小于线性期望。]

#theorem[混合 p 自旋模型的自由能界][设 $H_N(sigma) = sum_(p >= 2) H_(N, p)(sigma)$ 为有限体积混合 p 自旋哈密顿量，其耦合为独立标准高斯变量。则 $H_N(sigma)$ 是中心化高斯变量，协方差为 $bb(E)[H_N(sigma) H_N(tau)] = N xi(R(sigma, tau))$，其中 $R$ 为归一化自旋重叠，$xi$ 由耦合系数决定；配分函数的期望为 $(2 op("cosh") h)^N op("exp")(frac(N xi(1), 2))$，故淬火自由能满足 $F_N(beta, h) <= op("log")(2 op("cosh") h) + frac(xi(1), 2)$。此外有 Parisi 上界 $F_N(beta, h) <= cal(P)_(beta, h)(delta_0)$、分数矩界 $F_N(beta, 0) <= frac(op("log") 2, t) + frac(t xi(1), 2)$（$0 < t <= 1$），以及基态能量的夹逼 $frac(1, gamma) F_N(gamma beta, 0) - frac(op("log") 2, gamma) <= bb(E)[M_N(beta)] <= frac(1, gamma) F_N(gamma beta, 0)$；腔多项式与 Ruelle 变分原理给出相应的下界。]

#theorem[六角 Voronoi 几何与 Cardy 交叉比][三角格点阵的六角 Voronoi 胞腔外接半径为 $frac(delta, sqrt(3))$，不相邻胞腔的间距至少为该值，两胞腔相交当且仅当其中心重合或相邻。对有界 Jordan 四边形 $(D; a, b, c, d)$，存在唯一的保角交叉比 $eta in (0, 1)$；Cardy 比 $F(eta) = I_eta(frac(1, 3), frac(1, 3))$ 在 $[0, 1]$ 上连续且严格递增，满足 $F(eta) + F(1 - eta) = 1$，因而 $p(D; a, b, c, d) + p(D; b, c, d, a) = 1$，保角对称的四边形取值为 $frac(1, 2)$。]

临界点渗流（$p_c = 1/2$）与平面 Ising 模型的界面理论在六角对偶格上展开：探索过程把四段弧的穿越事件对偶为第三臂事件，临界 Ising 逆温度由 $op("sinh")(2 beta_c) = 1$ 刻画。移位几何权重的有向最后通过渗流中，Johansson–Seppäläinen 形状函数为 $mu(epsilon, gamma) = frac(1 + 2 sqrt(epsilon gamma) + gamma, 1 - epsilon)$；离散 Burke 翻转在参数满足 $(1 - p_a)(1 - p_b) = 1 - p$ 时保持乘积测度，并给出形状之上的非渐近指数上尾界与严格正的速率函数。积分核 Fredholm 行列式、Painlevé II 的 Hastings–McLeod 解与 Airy 变换的 Plancherel 等距把该模型与 GUE Tracy–Widom 分布联系起来；KPZ 固定点则在次图空间 $"UC"$ 上以 $1 : 2 : 3$ 标度描述，其 Burgers 极限由 Kruzhkov 熵解（如稀疏扇 $rho(t, u) = op("min")(1, op("max")(0, frac(1 - u / t, 2)))$）给出。

== 自旋玻璃的 Parisi 变分公式与临界渗流的共形极限

设 $g = (g_(i j))$ 为标准高斯独立同分布族，$sigma in \{plus.minus 1\}^N$ 为自旋构型。Sherrington–Kirkpatrick 模型的哈密顿量与配分函数为
$ H_N(g, sigma) = (2N)^(-1/2) sum_(i,j) g_(i j) sigma_i sigma_j, quad Z_N(beta, h; g) = sum_sigma exp(beta H_N(g, sigma) + h sum_i sigma_i) $，
其淬火自由能为 $F_N(beta, h) = (1/N) bb(E)_g log Z_N(beta, h; g)$。

更一般地，设混合 $p$-自旋权重 $(beta_p)_(p >= 2)$ 满足 $sum_(p >= 2) 2^p beta_p^2 < infinity$，并记协方差级数 $xi(s) = sum_(p >= 2) beta_p^2 s^p$。对 $[0, 1]$ 上的概率测度 $zeta$，以 $alpha_zeta(t) = zeta([0, t])$ 记其分布函数，以 $Phi_zeta$ 记终端条件为 $Phi(1, x) = log(2 cosh x)$ 的后向 Parisi 抛物型方程的解。Parisi 变分泛函为
$ cal(P)_(beta, h)(zeta) = Phi_zeta(0, h) - (1/2) integral_0^1 t xi''(t) alpha_zeta(t) dif t $。

#theorem[Talagrand–Panchenko 公式][对任意 $beta, h in bb(R)$，有
$ lim_(N -> infinity) F_N(beta, h) = inf_(zeta) cal(P)_(beta, h)(zeta) $，
其中右端取遍 $[0, 1]$ 上的全体概率测度，而 $xi(s) = beta^2 s^2$。特别地，热力学极限存在。]

#proof[上界是 Guerra 插值不等式。下界依赖于 Ghirlanda–Guerra 恒等式的渐近成立：在哈密顿量中加入尺度为 $N^(3/8)$ 的多自旋高斯微扰并对微扰参数取平均，高斯分部积分与 Poincaré 不等式给出缺陷的一致小量估计。所得重叠阵列的极限点由无胞腔噪声的核表示与克隆论证而具有超度量支撑，再用尺度为 $floor(N^(7/8))$ 的介观块作腔分解，最后由弱星紧性取出极限。]

#proposition[重叠阵列的超度量性][设 $mu$ 为可交换的重叠阵列分布。则存在取值于 $[-1, 1]$ 的可测对称核 $r : I^3 -> bb(R)$ 表示 $mu$；若 $mu$ 还满足 Ghirlanda–Guerra 恒等式，则 $mu$ 的支撑由超度量阵列组成。]

#proof[核表示是 Aldous–Hoover 定理的对称化形式。超度量性由克隆论证得到：对给定的基事件与枢轴条件，逐个复制副本并比较重叠的分布，归纳可得任意三点重叠的强三角不等式。]

有限分支的 Ruelle 概率级联给出了上述变分问题的离散逼近。其 Pareto 权重的 Laplace 变换在分支数趋于无穷的迭代极限下收敛到离散 Parisi 泛函，其中用到 Frullani 恒等式
$ log(a/b) = integral_0^infinity (e^(-b t) - e^(-a t)) / t dif t $；
相应的中国餐馆过程权重之和为 $1$，且同一组有限分支可同时逼近泛函与任意有限个重叠深度分布。

#example[副本对称解及其失效][对 Dirac 测度 $delta_0$ 有 $cal(P)_(beta, h)(delta_0) = log(2 cosh h) + (1/2) xi(1)$。当 $2 log 2 < xi(1)$ 时有严格不等式 $sqrt(2 xi(1) log 2) < cal(P)_(beta, 0)(delta_0)$；特别地在 $beta = 100$、$h = 0$ 时，$F_N(100, 0)$ 对充分大的 $N$ 严格低于副本对称变分下确界。]

对任意 $epsilon > 0$，存在有限步的 Parisi 试验参数，使其离散泛函低于变分下确界加 $epsilon$，因此变分问题可由有限步逼近。

#theorem[Smirnov 的 Cardy 公式][设 $Omega subset bb(C)$ 为 Jordan 域，$phi : Omega -> T$ 为到正三角形的共形双射，$a, b, c, d$ 为依次排列的边界点，满足 $phi(a) = 0$、$phi(b) = 1$、$phi(c) = tau$、$phi(d) = x tau$，其中 $0 < x < 1$。则三角格点上临界点渗流（$p_c = 1/2$）在弧 $(a, b)$ 与弧 $(c, d)$ 之间的穿越概率，当网格尺度趋于零时收敛于 $x$。]

#proof[先用 Voronoi 胞与 Schoenflies 同胚把 $Omega$ 逼近为六边形 Jordan 域，使三条边界弧分别靠近三个角点。在这类域上建立双色探索游走的颜色翻转双射，得到离散旁费米子观测量在每个内部顶点处的旋转对称恒等式。由等度连续性与边界极限取子列，极限函数为边界取给定值的全纯函数，再由唯一性确定穿越概率的极限。]

#corollary[共形不变性与对偶性][模数相同的两个 Jordan 四边形具有相同的渐近穿越概率；在 $x = 1/2$ 处穿越概率趋于 $1/2$；互补穿越概率趋于 $1 - x$，且一对互补穿越概率之和趋于 $1$。]

#theorem[弦 $"SLE"_kappa$ 的相变与维数][设 $kappa > 0$。弦 $"SLE"_kappa$ 的迹的 Hausdorff 维数为 $d(kappa) = min(1 + kappa/8, 2)$。当 $kappa <= 4$ 时迹为简单曲线，当 $4 < kappa < 8$ 时迹自触而不充满，当 $kappa >= 8$ 时迹充满整个区域。弦 $"SLE"_6$ 满足局部性，且恰为 $kappa = 6$ 时满足该性质的弦过程；它是临界三角格点渗流界面的标度极限，其内部迹的维数为 $7/4$。弦 $"SLE"_3$ 是临界平面 Ising 界面在任意弦 Jordan 域中的标度极限，几乎必然为简单曲线，只在两个端点处接触边界，维数为 $11/8$。]

#proof[各相的拓扑刻画由驱动 Brown 运动的 Bessel 维数阈值给出，局部性由域 Markov 性与共形变换的协变性推出。渗流与 Ising 的标度极限分别由 Cardy 公式与相应的离散全纯观测量得到，维数结论则由 Beffara 的估计结合相的划分给出。]

== 副本重叠、Ghirlanda–Guerra 恒等式与临界三角渗流

设 $s$ 为有限指标集，$sigma, tau$ 为实值自旋构型，其归一化格点重叠为
$ R_s(sigma, tau) = frac(1, abs(s)) sum_(i in s) sigma_i tau_i . $
若二者于 $s$ 上取值于 $[-1, 1]$，则重叠仍落在 $[-1, 1]$ 内；自重叠 $R_s(sigma, sigma) = 1$ 当且仅当每个 $sigma_i$ 都属于 $lr(\{1, -1\})$。

#definition[副本重叠矩阵][设 $H$ 为实内积空间，$(sigma_a)_(a in A)$ 为 $H$ 中的指标族。定义副本重叠矩阵 $Q_sigma (a, b) = lr(chevron.l sigma_a, sigma_b chevron.r)$，$a, b in A$。]

对有限指标集有二次型恒等式
$ sum_a sum_b c_a c_b Q_sigma (a, b) = norm(sum_a c_a sigma_a)^2 , $
故每个副本重叠矩阵半正定，且其矩阵元满足 $abs(Q_sigma (a, b)) <= norm(sigma_a) norm(sigma_b)$。

称子集 $S subset H$ 满足重叠超度量性，若对任意 $x, y, z in S$ 有
$ min(lr(chevron.l x, y chevron.r), lr(chevron.l y, z chevron.r)) <= lr(chevron.l x, z chevron.r) . $
当三点的平方范数同为 $r$ 时，球面极化恒等式 $norm(x - y)^2 = 2 (r - lr(chevron.l x, y chevron.r))$ 表明该条件等价于 Hilbert 范数所诱导度量的超度量性。于是任意三点的三个两两重叠中，较小者彼此相等且不超过第三个；若 $lr(chevron.l x, y chevron.r) != lr(chevron.l y, z chevron.r)$，则第三个重叠恰为前两者的最小值。平面单位球面上既有满足该性质的子集，也有反例。

#definition[Ghirlanda–Guerra 恒等式][设 $mu$ 为概率测度，$K$ 为实值核，$(sigma_i)_(i in bb(N))$ 为随机变量序列，记 $R_(i j) = K(sigma_i, sigma_j)$。称该序列满足 $n$ 阶 Ghirlanda–Guerra 恒等式，若对任意有界可测函数 $f$ 与 $psi$ 有
$ bb(E)[f(sigma_1, dots, sigma_n) psi(R_(0, n+1))] = frac(1, n) bb(E)[f] bb(E)[psi(R_(0, 1))] + frac(n - 1, n) bb(E)[f psi(R_(0, 1))] . $
若对一切 $n >= 2$ 成立，则称其为 Ghirlanda–Guerra 副本阵列。]

二阶情形给出双函数恒等式
$ bb(E)[phi(R_(0 1)) psi(R_(0 2))] = frac(1, 2) bb(E)[phi(R_(0 1))] bb(E)[psi(R_(0 1))] + frac(1, 2) bb(E)[phi(R_(0 1)) psi(R_(0 1))] $
以及 Talagrand 半方差恒等式
$ bb(E)[psi(R_(0 1)) psi(R_(0 2))] - bb(E)[psi(R_(0 1))]^2 = frac(1, 2) (bb(E)[psi(R_(0 1))^2] - bb(E)[psi(R_(0 1))]^2) , $
后者立即推出副本相关非负；三阶情形给出相应的三次矩公式。常值序列是副本阵列，而独立公平自旋对乘积核违反二阶恒等式。把满足上述恒等式的可交换重叠分布量化到均匀网格 $frac(r, k)$ 上，所得深度阵列几乎必然超度量，其有限维分布与递归中国餐馆过程的权重一一对应。

设 $S_0$ 为 $n times n$ 重叠矩阵的事件，$c$ 为阈值，$m$ 步 urn 事件要求左上主块落在 $S_0$ 内且 $Q_(0, n+j) <= c$（$j < m$）。若 $S_0$ 中每个阵列都满足 $Q_(0, ell) <= c$（$1 <= ell < n$），则该事件的概率由一列上升乘积显式给出；再设 $theta = mu(Q_(0, 1) <= c) > 0$ 且零步事件有正测度，则当 $m -> infinity$ 时 $(m + 1)$ 乘以 $m$ 步事件的概率无界。

#theorem[Talagrand 正性][设可交换的副本重叠分布满足 Ghirlanda–Guerra 恒等式，则几乎必然 $Q_(0, 1) >= 0$。]

设 $eta : bb(Z) -> lr(\{0, 1\})$ 为排斥构型，$eta^(x, x+1)$ 为最近邻格点交换。连续时间 TASEP 的生成元对柱可观测量 $f$ 取值为
$ cal(L) f (eta) = sum_(x in bb(Z)) eta(x)(1 - eta(x+1)) (f(eta^(x, x+1)) - f(eta)) ; $
阶梯初值在 $x <= 0$ 处取 $1$、其余取 $0$，穿过键 $(0, 1)$ 的积分流为 $J(eta) = sum_(k >= 0) eta(k+1)$，高度剖面在原点处锚定为 $-2 J(eta)$。宏观形状为
$ Phi(x) = cases(frac(1 + x^2, 2) & abs(x) <= 1, abs(x) & abs(x) > 1) , $
并在 $abs(x) <= 1$ 上满足 $(1 - Phi(x))^2 = Phi(x)^2 - x^2$。在 $bb(N)_(>= 1)^2$ 上以角点递推（边界取零）定义最后通道时间 $L(M, N)$，它等于所有从 $(1, 1)$ 到 $(M, N)$ 的右上格路的顶点权之和的上确界。取独立同分布的 $"Exp"(1)$ 权时，Rost 耦合把第 $n$ 个粒子的位置写成 $X_n (t) = 1 - n +$ 满足 $L(m, n) <= t$ 的 $m >= 1$ 的个数。

#theorem[Rost 耦合与流–通道对偶][设顶点权非负，并令 $J_t$ 为满足 $L(n, n) <= t$ 的 $n >= 1$ 的个数。当 $t$ 小于相应的对角通道时间时，有 $J_t >= N <=> L(N, N) <= t$；特别地在独立同分布 $"Exp"(1)$ 权下，
$ bb(P)(J_t >= N) = bb(P)(L(N, N) <= t) $
对一切 $t in bb(R)$ 与 $N >= 1$ 成立。]

空构型与全占据构型是平稳过程，而冻结的阶梯构型不是；耦合轨道在 $t = 0$ 处对每个柱可观测量都满足生成元方程。

最后考虑平面三角晶格。记 $tau = frac(1, 2) + frac(sqrt(3), 2) upright("i")$，顶点为 $0, 1, tau$ 的开等边三角形是 Jordan 域，其闭包是 $lr(\{0, 1, tau\})$ 的凸包。Eisenstein 嵌入把 $(m, n)$ 映为 $m - n / 2 + (sqrt(3) / 2) n upright("i")$，两个格点相邻当且仅当其像的欧氏距离为 $1$。以格点为中心的六边形 Voronoi 胞腔覆盖全平面且局部有限；给定构型，取被占据格点的开胞腔之并得开区域，穿越事件要求一条连续路径在该区域内连接两条边界弧。穿越事件是增事件，其概率关于密度、区域与边界弧均单调，并在正伸缩与复共轭下不变。

连续一侧，由 Brouwer 不动点定理推出的 Poincaré–Miranda 定理表明正方形中左右穿越与上下穿越必相交；经 $[0, 1]^2$ 到闭三角形的双线性同胚，得到三角形中两族对边穿越的相交性。对收缩弧，开穿越与闭穿越互斥，故在临界密度 $p_c = 1 / 2$ 处二者概率之和不超过 $1$，而离散游走可提升为连续穿越。

#proposition[RSW 倍增不等式与单臂衰减][在临界三角晶格上，存在一致正常数，使宽 $8 m$、高 $m$ 的六边形矩形中存在水平穿越的概率对一切 $m >= 1$ 有正下界；由此得到欧氏球内单臂事件的概率随半径一致多项式衰减。]

Smirnov 的三个分离概率 $H_A, H_B, H_C$ 满足染色交换恒等式，其全纯组合 $H_A + omega H_B + omega^2 H_C$ 的离散围道积分消失。子序列极限在三角形内任意矩形上满足 Morera 条件，因而唯一地等于 Carleson–Cardy 重心坐标经共形映射拉回所得的函数，反向边界定向被排除。

#theorem[Smirnov 的 Cardy 公式][三角晶格上临界（$p_c = 1 / 2$）点渗流的穿越概率在网格尺度趋于零时收敛到等边三角形中相应的 Carleson–Cardy 重心坐标；特别地，连接底边与参数为 $x$ 的左上弧的穿越概率由该重心坐标给出。]

== 关联不等式与吉布斯测度的唯一性

#definition[格上的吉布斯测度][设 $L$ 为有限分配格，$mu : L -> bb(R)$ 非负且 $sum_(x in L) mu(x) > 0$。归一化的有限体积吉布斯测度 $bb(P)_mu$ 由 $bb(P)_mu(lr(\{ x \})) = mu(x) / sum_(y in L) mu(y)$ 确定。若对一切 $x, y in L$ 成立 $mu(x) mu(y) <= mu(x or y) mu(x and y)$，则称 $mu$ 对数超模。]

Ahlswede–Daykin 四函数定理是格上正关联不等式的共同来源。记 $A or B$ 与 $A and B$ 分别为两个子集逐点取上确界、下确界所得的集合。

#theorem[Ahlswede–Daykin 定理与 FKG 不等式][设 $f_1, f_2, f_3, f_4 : L -> bb(R)$ 非负，且对一切 $x, y in L$ 有 $f_1(x) f_2(y) <= f_3(x or y) f_4(x and y)$。则对任意 $A, B subset L$，
$ (sum_(x in A) f_1(x)) (sum_(y in B) f_2(y)) <= (sum_(z in A or B) f_3(z)) (sum_(w in A and B) f_4(w)). $
特别地，若 $mu$ 对数超模而 $f, g$ 单调不减，则 $bb(E)_mu[f] bb(E)_mu[g] <= bb(E)_mu[f g]$；若非负权 $mu, nu$ 满足 $mu(x) nu(y) <= nu(x or y) mu(x and y)$，则对任意上集 $U$ 有 $bb(P)_mu(U) <= bb(P)_nu(U)$。]

#proof[对格作归纳，关键一步是把 $L$ 分成使 $f_1, f_2$ 可比较的两块。FKG 不等式由四函数定理作用于 $mu$ 与单调函数的乘积得到，Holley 判据则由它对指示函数取极限得到。]

取有限顶点集 $V$，自旋构型 $omega : V -> lr(\{ -1, 1 \})$，多自旋观测量 $sigma_A(omega) = product_(i in A) omega_i$。给定耦合矩阵 $J$、外场 $h$ 与逆温度 $beta$，哈密顿量与玻尔兹曼权分别为
$ H(omega) = -(1/2) sum_(i in V) sum_(j in V) J_(i j) omega_i omega_j - sum_(i in V) h_i omega_i, quad w(omega) = exp(-beta H(omega)), $
吉布斯平均由 $chevron.l f chevron.r = (sum_omega w(omega) f(omega)) / (sum_omega w(omega))$ 给出。当 $beta >= 0$ 且 $J$ 铁磁时，$w$ 对数超模，于是单调观测量正关联且随外场单调；零外场时自旋翻转对称性使奇数个自旋的平均为零。对数配分函数是外场的凸函数，其二阶方向导数是自旋协方差矩阵的二次型。

#theorem[铁磁 Ising 模型的关联不等式][设 $beta >= 0$，$J_(i j) >= 0$（$i != j$），$h_i >= 0$。则对任意 $A, B subset V$ 有 $chevron.l sigma_A chevron.r >= 0$、$chevron.l sigma_A sigma_B chevron.r >= chevron.l sigma_A chevron.r chevron.l sigma_B chevron.r$，且三点累积量 $u_3(i, j, k) <= 0$。]

#proof[前两条由 $w$ 的对数超模性经格上的归纳展开得到，多体耦合情形归结为 Walsh–Fourier 特征的正交性。第三条把第二条对两个外场分量求导，磁化率沿非负场射线的单调不增与磁化强度的凹性随即由导数恒等式推出。]

同样的结论适用于以超边为耦合单元的多体模型，并可由随机流表示给出另一种证明：多自旋关联等于源集为 $A$ 的流配分函数与无源流配分函数之比，切换引理把两个流配分函数的乘积改写为按连通分支奇偶性求和。对于取实值的对称自旋，同样的不等式在由有限坐标乘积生成的锥上成立；Wells 不等式断言，对任一非退化的对称紧支单点测度，存在一个尺度使相应的锥不等式成立。

#theorem[Dobrushin 唯一性定理][设单点马尔可夫核族 $pi = (pi_i)_(i in I)$ 只依赖于其余坐标，并在全变差意义下拟局部。若其相互依赖矩阵 $C_(i j) = sup lr(\{ d_("TV")(pi_i(eta), pi_i(zeta)) | eta_k = zeta_k, k != j \})$ 满足 $sup_(i in I) sum_(j in I) C_(i j) <= c < 1$，则至多存在一个与 $pi$ 满足单点 DLR 相容性的概率测度。]

#proof[对有界局部函数作单点条件期望时，Föllmer 振荡算子把单点振幅向量 $b$ 映为 $D_i b$，并使总振幅减少 $(1 - c) b_i$。沿一个无重复的有限扫描累加即得一致的压缩因子，再由压缩映射原理得到相容测度的唯一性。]

这一定理在坐标更新封闭的子集、乘积子集以及有限体积规范诱导的单点核族上都有相应形式；借助逐坐标收缩可去掉子集在核下不变的假设。对局部有限的超图预修正规范，相互依赖矩阵由对数振幅控制：$C_(i j) <= (1/2) sum_(e supset.eq lr(\{ i, j \})) delta(e)$，行和由 $(1/2) sum_(e in E_i) (abs(e) - 1) delta(e)$ 控制。Föllmer 强唯一性进一步推出全局柱 Markov 性。Wu 的 Poincaré 不等式则用同一矩阵的 Perron 根给出随机扫描热浴链的谱隙下界；有限体积测度的弱星聚点给出无限体积吉布斯测度的存在性。

#theorem[Ghirlanda–Guerra 恒等式][设 $mu$ 为重叠阵列 $Q = (Q_(ell ell'))_(ell, ell' in bb(N))$ 上的可交换概率律，其支集落在对称半正定锥内并满足 Ghirlanda–Guerra 恒等式。则对任意有界 Borel 函数 $f : [-1, 1] -> bb(R)$，
$ bb(E)_mu[f(Q_(0 1)) f(Q_(0 2))] = (1/2) bb(E)_mu[f(Q_(0 1))^2] + (1/2) bb(E)_mu[f(Q_(0 1))]^2, $
$ bb(E)_mu[f(Q_(0 1)) f(Q_(2 3))] = (1/3) bb(E)_mu[f(Q_(0 1))^2] + (2/3) bb(E)_mu[f(Q_(0 1))]^2. $]

#proof[把恒等式中的副本指标按可交换性重新编号，再与全体副本的平均比较，即得三副本与四副本公式。]

重叠阵列空间是紧的 Polish 空间，其上的弱星收敛等价于所有有限主子矩阵边际的弱星收敛。可交换性、半正定锥上的全测度支集、超度量支集与精确的 Ghirlanda–Guerra 恒等式在弱星极限下都保持成立，渐近恒等式的极限也满足精确恒等式。超度量性只需对三个副本验证，并等价于弦距离的超度量三角不等式；希尔伯特空间单位球中随机测度经 Gram 映射得到的副本重叠律满足上述全部条件。

#proposition[高斯分部积分与智能路径插值][设 $u, v$ 为独立的中心化高斯随机向量，$Z_r = sqrt(r) u + sqrt(1 - r) v$，$r in (0, 1)$。若 $F$ 二阶连续可微且直到二阶导数具有多项式增长，则
$ frac(d, dif r) bb(E)[F(Z_r)] = bb(E)[(L_(u v) F)(Z_r)], quad (L_(u v) F)(x) = (1/2) sum_(i, j) (bb(E)[u_i u_j] - bb(E)[v_i v_j]) partial_i partial_j F(x). $
若 $F$ 为 $2n$ 阶可微且各阶导数具有多项式增长，则 $n$ 阶导数为 $bb(E)[(L_(u v)^n F)(Z_r)]$。]

#proof[一阶公式由 Stein 分部积分 $bb(E)[Z_i F(Z)] = sum_j bb(E)[Z_i Z_j] bb(E)[partial_j F(Z)]$ 对插值参数求导得到，高阶情形对同一公式逐步迭代。]

在 $H^(2|2)$ 双曲西格玛模型的球坐标表示中，$s$ 方向的积分给出以球坐标精度矩阵为二次型的中心高斯密度；该矩阵在钉扎场逐分量钉扎时正定，其逆保持非负锥。

== Stein 方法：正态方程、零偏差与交换对

设 $gamma$ 为标准正态分布。对 $gamma$-可积的 $h$，记 $overline(h) = integral h dif gamma$。正态 Stein 算子为 $cal(A) f(x) = f'(x) - x f(x)$，其典则解为
$ f_h(x) = e^{x^2/2} integral_(-infinity)^x (h(u) - overline(h)) e^{-u^2/2} dif u . $
它满足 $cal(A) f_h = h - overline(h)$；当 $h$ 连续时 $f_h in C^1(bb(R))$，且该方程的有界解唯一。由尾部平衡与 Mills 比估计：若 $h$ 为 $L$-Lipschitz 函数，则 $norm(f_h)_infinity <= L$，$norm(f_h')_infinity <= sqrt(2/pi) L$，并且 $f_h'$ 是 $2L$-Lipschitz 的。对半直线示性函数，相应解在阈值处不可微，导数有严格小于 $1$ 的一致界，并满足 Chen–Shao 型指数衰减。

#theorem[正态分布的 Stein 刻画][设 $mu$ 为 $bb(R)$ 上的 Borel 测度，恒等函数关于 $mu$ 可积，$m in bb(R)$，$v >= 0$。若对每个有界且导数有界的 $C^1$ 函数 $f$ 都有
$ integral (v f'(x) - (x - m) f(x)) dif mu = 0, $
则 $mu$ 是均值为 $m$、方差为 $v$ 的正态分布；当 $v = 0$ 时 $mu$ 为点质量 $delta_m$。]

#proof[分部积分给出正态分布满足该恒等式。反之，代入典则解即对一切有界光滑的 $h$ 得到 $integral h dif mu = integral h dif N(m, v)$，再由分离性推出 $mu = N(m, v)$。对称 Rademacher 分布不满足 $v = 1$ 的恒等式。]

设 $p$ 为具有有限二阶矩的概率密度。尾积分 $T_p(beta)(x) = integral_x^infinity (beta(y) - integral beta p) p(y) dif y$ 关于 $beta$ 线性，取 $beta$ 为恒等函数时非负；$tau_p = T_p("id")/p$ 即 Stein 核。有界 $C^1$ 函数 $phi$ 满足分部积分
$ integral phi'(x) tau_p(x) p(x) dif x = integral phi(x)(x - mu) p(x) dif x, $
取 $phi$ 为恒等函数即得方差恒等式。高斯密度的 Stein 核恒为方差 $v$，$tau$ 在 $x mapsto a x + b$ 下变为 $a^2 tau$；若 $(q p)' = -(x - mu) p$ 且在无穷远消失，则 $tau_p = q$。该恒等式可推广到导数有界的线性增长检验函数。

设 $mu$ 为中心化、二阶矩有限且方差 $v > 0$ 的 Borel 概率测度。$mu^*$ 称为 $mu$ 的零偏差分布，若对每个导数有界的 $C^1$ 函数 $f$ 有
$ integral x f(x) dif mu = v integral f'(x) dif mu^* . $
这样的 $mu^*$ 存在且唯一，密度为 $p^*(y) = (integral_y^infinity x dif mu)/v$，且 $integral |y|^m dif mu^* = (integral |x|^(m+2) dif mu)/((m+1) v)$。非退化中心高斯分布恰为其不动点，对称 Rademacher 分布的零偏差变换是 $[-1, 1]$ 上的均匀分布。该变换对伸缩等变，且与独立和相容：独立中心化测度有限卷积的零偏差分布，是以各分量方差为权的零偏差分布的混合。

#theorem[零偏差的 Wasserstein 界][若 $mu$ 为中心化、二阶矩有限的 Borel 概率测度，方差 $v > 0$，则 $W_1(mu, N(0, v)) <= 2 W_1(mu, mu^*)$。三阶绝对矩有限的独立中心化随机变量之和（方差 $sigma^2$）与 $N(0, sigma^2)$ 的 $W_1$ 距离由三阶绝对矩之和显式控制，独立同分布时为 $O(n^(-1/2))$。]

#proof[把典则解代入零偏差恒等式并与高斯恒等式相减，再取 $1$-Lipschitz 检验函数的上确界；独立和的结论由混合分解与伸缩等变性得到。]

#definition[线性 Stein 交换对][设 $(W, W')$ 可交换，$W$ 关于子 $sigma$-代数 $cal(F)$ 可测，$lambda > 0$，且 $bb(E)(W' - W | cal(F)) = -lambda W$，则称 $(W, W')$ 为 $lambda$-线性 Stein 交换对。]

此时一阶矩为零，$bb(E)(W' - W)^2 = 2 lambda bb(E) W^2$，且对有界可测的 $f$ 有
$ bb(E)(W f(W)) = 1/(2 lambda) bb(E)((W' - W)(f(W') - f(W))) . $
线性关系近似成立时恒等式多出余项 $R$ 的贡献。标准正态下的对偶对 $(x, -x)$ 是速率为 $2$ 的例子，对角对则不是。

#theorem[交换对的正态逼近][设 $(W, W')$ 为 $lambda$-线性 Stein 交换对且 $W in L^3$。则 $cal(L)(W)$ 与标准正态的 $W_1$ 距离由 $lambda^(-1) bb(E)|W' - W|^3$ 及条件方差 $V = (2 lambda)^(-1) bb(E)((W' - W)^2 | cal(F))$ 与 $1$ 的偏差显式控制；近似线性情形与 Kolmogorov–Smirnov 距离有相应的修正界。]

#proof[将典则解代入交换对恒等式，用解的一阶与二阶正则性界估计各项，条件方差的波动由 Cauchy–Schwarz 不等式控制。]

局部依赖结构把上述界用于独立和。设 $(xi_i)$ 为中心化随机变量，$A_i$ 为其邻域，使 $xi_i$ 与邻域外的部分和独立，则二阶矩分解为 $bb(E)(sum_i xi_i)^2 = sum_i bb(E)(xi_i sum_(j in A_i) xi_j)$，而 Chen–Goldstein–Shao 的 $W_1$ 界以三阶绝对矩与邻域大小控制误差，单位模独立中心化变量的标准化和误差为 $(sqrt(n))^(-1)$；Kolmogorov–Wasserstein 转移不等式再把 $W_1$ 界转为分布函数的一致界。

组合情形中，设 $a = (a_(i j))$ 为 $n times n$ 双中心化矩阵，即每行每列之和为零，$pi$ 为均匀随机置换，$W(pi) = sum_i a_(i, pi(i))$。则 $bb(E) W = 0$，且在 $sum_(i, j) a_(i j)^2 = n - 1$ 时方差为 $1$。Bolthausen 的条件交换恒等式为
$ bb(E)(W f(W)) = 1/n sum_(i, j) a_(i j) bb(E)(f(W(pi^(i j))) - f(W(pi))), $
其中 $pi^(i j)$ 把 $pi(i)$ 换成 $j$；换位对满足速率为 $2/n$ 的线性回归关系。

#theorem[Bolthausen 组合中心极限定理][设 $n >= 2$，$a$ 为双中心化实矩阵，$sigma > 0$，且 $1/(n-1) sum_(i, j) a_(i j)^2 = sigma^2$。则 $W(pi)$ 与 $N(0, sigma^2)$ 的 Kolmogorov–Smirnov 距离由最大行和、列和 $Lambda$ 与 $n$、$sigma$ 的显式量控制，当 $n -> infinity$ 时趋于零。]

#proof[对换位增量作条件交换展开，分离对角二次型与离对角双线性项；后者用子矩阵条件化与 $L^1$ 矩界控制，截断条件方差的方差有统一上界。]

Poisson 情形中，Chen–Stein 算子为 $cal(A)_r g(k) = r g(k+1) - k g(k)$，其典则解 $g_h$ 满足 $cal(A)_r g_h = h - bb(E)(h)$，期望取参数 $r$ 的 Poisson 分布；反之，满足该恒等式的概率测度必为此分布，均值为 $p$ 的 Bernoulli 分布即不满足，映射 $k mapsto k + 1$ 则给出离散 size-bias 耦合。生灭过程给出统一的离散框架：若 $pi$ 满足细致平衡 $b_k pi_k = (k+1) pi_(k+1)$，则 Mills 比 $M_k^(-) = F_(k-1)/(k pi_k)$、$M_k^(+) = Q_k/(k pi_k)$ 满足 $b_k M_(k+1)^(-) - k M_k^(-) = 1$，且对 $[0, 1]$ 值函数 $h$ 有逐点界 $abs(g_h(k)) <= M_k^(-) M_k^(+)/(M_k^(-) + M_k^(+))$，并在示性函数上取到；Brown–Xia 单调性 $M_(k+1)^(-) >= M_k^(-)$、$M_(k+1)^(+) <= M_k^(+)$ 等价于 $F_k/F_(k-1) >= b_k/k >= Q_(k+1)/Q_k$。

总变差距离对乘积、独立和与混合具有次可加性与凸性，去相关望远镜不等式把联合分布与其边际乘积的差距控制为前缀去相关项之和。应用到至多命中一次的独立计数向量，得到 Barbour 多元 Le Cam 不等式：和与坐标独立的 Poisson 乘积的总变差距离不超过 $2 sum_j p_(j, "tot")^2$；Barbour–Holst–Janson 单调耦合界给出有限个示性变量之和的 Poisson 逼近界。

多元情形中，均值 $m$、半正定协方差 $S$ 的高斯向量 $X$ 满足 $bb(E)((X - m) f(X)) = S bb(E)(nabla f(X))$，退化情形亦然，二阶 Bonnet–Price 恒等式把二阶矩与 Hessian 联系起来。对称势 $V$ 的密度方法给出密度 $Z_V^(-1) exp(-V)$ 与算子 $f' - V' f$，下 Mills 比满足 $m' = 1 + V' m$，半直线示性解的 Kolmogorov 包络为 $F_V(z)(1 - F_V(z))/p_V(z)$。

== 随机逼近的收敛理论

设 $E$ 为实赋范空间。随机逼近研究形如 $x_(n+1) = x_n + a_n (h(x_n) + xi_n)$ 的递推，其中 $h$ 是确定性漂移，$xi_n$ 是观测噪声，$(a_n)$ 是步长。收敛性要求步长趋于零而累计步长发散。

#definition[Robbins–Monro 步长][非负序列 $(a_n)$ 称为 Robbins–Monro 步长，若 $sum_n a_n = infinity$ 且 $sum_n a_n^2 < infinity$。记累计时钟 $t_n = sum_(k<n) a_k$。]

多项式步长 $a_n = c / (n + gamma)^p$（$c, gamma > 0$）是 Robbins–Monro 步长当且仅当 $1/2 < p <= 1$：调和步长 $1/(n+1)$ 是典型例子，$1/(n+1)^2$ 因可和而被排除，$1/sqrt(n+1)$ 因平方不可和而被排除。阻尼乘积的指数估计是步长分析的基本工具。

#lemma[阻尼乘积的指数上界][若 $0 <= c a_k <= 1$，则 $product_(k=m)^(n-1) (1 - c a_k) <= exp(-c (t_n - t_m))$；特别地，当 $sum_k a_k = infinity$ 时该乘积随 $n$ 趋于 $0$。]

由此得到压缩型递推的收敛：若非负序列满足 $u_(n+1) <= (1 - alpha_n) u_n + alpha_n beta_n + gamma_n$，其中 $alpha_n$ 不可和且最终不超过 $1$、$beta_n -> 0$、$gamma_n$ 可和，则 $u_n -> 0$。对调和步长还有速率估计：若 $u_(n+1) <= (1 - mu/(n+gamma)) u_n + K/(n+gamma)^(1+q)$ 且 $0 < q < mu$，则 $(n+gamma)^q u_n$ 有界；把常数 $K$ 换成趋于零的序列时该乘积趋于零。次调和多项式步长有相应的变体。

噪声部分在实内积空间中处理。称 $(d_n)$ 为关于滤子 $(cal(F)_n)$ 的鞅差序列，若 $d_n$ 关于 $cal(F)_(n+1)$ 可测、可积且 $bb(E)[d_n | cal(F)_n] = 0$。对强适应的权重 $(w_n)$，加权和 $S_n = sum_(k<n) w_k d_k$ 仍是鞅，并满足条件勾股恒等式 $bb(E)[norm(S_(n+1))^2 | cal(F)_n] = norm(S_n)^2 + w_n^2 bb(E)[norm(d_n)^2 | cal(F)_n]$。

#lemma[鞅差噪声级数的收敛][若 $sum_n w_n^2 bb(E)[norm(d_n)^2 | cal(F)_n] < infinity$ 几乎必然成立，则 $S_n$ 几乎处处收敛；在二阶矩一致有界时，对每个 $p > 1/2$ 有 $(n+1)^(-p) sum_(k<n) d_k -> 0$ 几乎处处成立。]

#proof[由条件勾股恒等式得到平方范数的一致可积性，再用 Doob 的 $L^2$ 极大不等式推出级数的几乎处处收敛；重对数型的结论由 Kronecker 引理得到。]

算法的核心工具是把 Lyapunov 一步下降写成几乎超鞅不等式。

#theorem[Robbins–Siegmund 收敛定理][设非负适应过程 $(V_n)$ 的各分量可积，$(beta_n)$、$(D_n)$、$(xi_n)$ 非负适应，且 $bb(E)[V_(n+1) | cal(F)_n] <= (1 + beta_n) V_n - D_n + xi_n$。若 $sum_n beta_n < infinity$ 且 $sum_n xi_n < infinity$ 几乎必然成立，则 $V_n$ 几乎处处收敛于有限极限，且 $sum_n D_n < infinity$ 几乎必然成立。]

#proof[令 $W_n = V_n + sum_(k>=n) xi_k$ 减去累积耗散项，得到非负上鞅，再应用非负上鞅的 Doob 收敛定理。]

具体地，设 $V$ 在开集 $U$ 上为 $C^1$ 函数，$h$ 在 $U$ 上连续，且在紧集 $K subset U$ 上 $lr(chevron.l nabla V(x), h(x) chevron.r) < -delta$。则存在只依赖 $K$ 的常数，使确定性一步更新使 $V$ 至少下降 $lambda a$；在有界累计加权噪声下，$V$ 的紧子水平集保持不变。于是迭代的聚点落入 $lr(\{ x | lr(chevron.l nabla V(x), h(x) chevron.r) = 0 \})$。若迭代可能离开 $U$，可采用逐步扩大的紧截断集：只要截断指标有界，重置就只发生有限次，迭代最终留在最后一个截断集内。

连续时间观点把上述论证统一起来。沿累计时钟作分段线性插值，噪声的尾窗条件要求：任意固定长度的时间窗上，累计噪声和一致趋于零。

#theorem[Kushner–Clark–Benaïm 的 ODE 方法][设 $h$ 为 Lipschitz 映射，$S$ 为由 $dot(x) = h(x)$ 生成的连续半流。若步长为正、不可和且趋于零，噪声满足尾窗条件，则插值轨道是 $S$ 的渐近伪轨道，其 $omega$-极限集是非空紧集且在半流下不变。若极限集上存在严格 Lyapunov 函数，则极限集含于该函数的临界点集；特别地，当紧正向不变集内平衡点唯一时，$x_n -> x^*$ 几乎必然成立。]

#proof[在每个长度为 $T$ 的时间窗上，插值轨道与半流轨道之差由 Lipschitz 性质与 Grönwall 不等式控制；尾窗条件使该差一致趋于零。极限集的紧性与不变性来自伪轨道性质与有界性，严格 Lyapunov 函数排除非临界点处的极限点。]

主要应用有三类。其一是求根：在完备实内积空间中，若步长为 Robbins–Monro 步长、噪声为平方可积鞅差且条件二阶矩线性增长、算子满足锐角条件 $lr(chevron.l H(x) - H(x^*), x - x^* chevron.r) > 0$ 与 $H(x^*) = 0$，则迭代几乎处处收敛于 $x^*$；在强单调与 Lipschitz 条件下，调和步长的均方误差以 $O(1/(n+gamma))$ 衰减。其二是异步情形：有限坐标集上的 sup-范数压缩算子，配以不可和且平方可和的坐标步长、有界且趋于无穷的延迟与 $L^2$ 鞅差噪声，迭代几乎处处收敛；表格型 Q-learning 即其特例，在每个状态—动作对被无限次访问时以访问次数倒数作步长收敛到最优值函数，贪心策略最终最优。其三是投影算法与复杂度：带偏梯度估计的投影 Robbins–Monro 在紧凸集上几乎处处收敛；光滑随机下降配合随机化停止给出 $O(ln N / sqrt(N))$ 的梯度范数界，用反步长加权平均可去掉对数因子。

条件大多是尖锐的：严格压缩系数不能放宽到 $1$，步长的不可和性不能去掉，调和步长的增益需超过临界阈值 $2 c m = 1$，否则即使无噪声的线性递推也不收敛到根。渐近正态性方面，步长为 $n^(-alpha)$（$0 < alpha <= 1$）的对角线性化递推经适当归一化后依分布收敛于高斯分布，其协方差由 Cauchy 加权矩阵给出。

== 布朗随机积分、随机微分方程与鞅表示

先记两条轨道层面的工具。设 $f : bb(R)_(>= 0) -> bb(R)$ 左连续、右极限存在，$f(0) = 0$，且在每个紧区间上全变差有界。记 $V_f(t)$ 为 $[0, t]$ 上的全变差，则 $f$ 有 Jordan 分解，其正部为 $f^+(t) = frac(1, 2)(V_f(t) + f(t))$；从 $f^+$ 中扣除右跳的正部，余下部分是连续单调函数，给出连续的 Stieltjes 测度，负部同理。若 $f$ 由两个连续单调且振荡支集互不相交的调节元 $ell^+, ell^-$ 生成，则其全变差、正变差与连续正变差可以精确写出，初值之差是 $t = 0$ 处唯一的跳。

另一条是多项式逼近：$d$ 元 Landau 核卷积
$ L_(n, R) G (x) = integral G(y) product_(k = 1)^d c_n R^(-1) lr((1 - lr((frac(x_k - y_k, R)))^2))^n dif y $
在 $G$ 连续且紧支时是 $d$ 元多项式，可在积分号下求偏导，取适当尺度后在盒上一致收敛于 $G$。

以下设 $(Omega, cal(F), bb(P))$ 为概率空间，$(cal(F)_t)_(t >= 0)$ 为滤子，$W$ 为其上的连续布朗运动。

#definition[布朗 Itô 过程][设 $X_0 in L^2(bb(P))$ 且 $cal(F)_0$ 可测，$b$ 可积、$sigma$ 布朗可积且均可预测。若连续适应过程 $X$ 满足
$ X_t = X_0 + integral_0^t b_s dif s + integral_0^t sigma_s dif W_s $
对几乎所有轨道成立，则称 $X$ 为 $L^2$ 布朗 Itô 过程。由有限族独立布朗运动驱动的情形逐坐标定义，其积分为 $M_H(t) = sum_(i in iota) integral_0^t H_s^i dif B_s^i$。]

积分满足 Itô 等距 $bb(E)[I_H(t)^2] = bb(E)[integral_0^t H_s^2 dif s]$ 及其增量形式与条件形式；不同坐标的积分彼此正交，$M_H^2 - chevron.l M_H chevron.r$ 是鞅。Burkholder–Davis–Gundy 不等式在 $p = 1$ 时给出
$ bb(E)[op("sup")_(0 <= s <= T) abs(M_H(s))] <= 9 bb(E)[sqrt(chevron.l M_H chevron.r_T)] $；
对偶数阶矩，若 $abs(H_s) <= B_s$ 且 $B^2$ 在 $(0, t]$ 上可积，则 $norm(I_H(t))_(L^(2 k)) <= sqrt(k(2 k - 1)) norm(B)_(L^2((0, t])))$，取 $k = ceil(p / 2)$ 即得一般的 $L^p$ 矩界。局部可积情形同理。

#theorem[多维 Itô 公式][设 $X$ 为取值于 $bb(R)^d$ 的多维局部 Itô 过程，漂移为 $b_t$、扩散矩阵为 $sigma_t$，$U subset.eq bb(R)^d$ 为开集，且 $X$ 几乎必然始终取值于 $U$。则对 $U$ 上的 $C^2$ 函数 $F$，
$ dif F(X_t) = sum_i (partial_i F)(X_t) b_t^i dif t + frac(1, 2) sum_(i, j) (partial_i partial_j F)(X_t) sum_k sigma_t^(i k) sigma_t^(j k) dif t + sum_(i, k) (partial_i F)(X_t) sigma_t^(i k) dif W_t^k. $]

整体、停时与矩阵生成元形式都是它的变体；平面布朗运动的平方范数是带常数漂移 $2$ 的 Itô 过程。取 $F$ 为有界 $C^2$ 函数并对有界停时取期望，得到 Dynkin 公式
$ bb(E)[f(B_tau)] = bb(E)[f(B_0)] + bb(E)[integral_0^tau (L f)(B_s) dif s] $，
其中生成元为 $(L f)(x) = frac(1, 2) sum_(i, j) K_(i j) (partial_i partial_j f)(x)$，$K$ 为协方差矩阵。对两个 Itô 过程取乘积的期望则给出分部积分公式
$ bb(E)[X_t Y_t] = bb(E)[X_0 Y_0] + integral_0^t bb(E)[X_s b_s^Y + b_s^X Y_s + sigma_s^X sigma_s^Y] dif s $，
带确定性 $C^1$ 权重的版本与 Grönwall 型稳定性估计随之而来。

#theorem[全局 Lipschitz 随机微分方程的适定性][设漂移与扩散系数关于状态变量全局 Lipschitz 且一致有界，初值 $X_0 in L^2(bb(P))$ 且 $cal(F)_0$ 可测。则方程 $dif X_t = b(X_t) dif t + sigma(X_t) dif W_t$ 存在强解，且任意两个解在每个有限时段上不可区分。]
#proof[系数的 Carathéodory 可测性保证沿解的复合仍可预测，Picard 迭代在 $L^2$ 中压缩；两个解之差的二阶矩由 Itô 等距与 Lipschitz 条件控制，再由 Grönwall 不等式得到路径唯一性。]

带时滞的方程先把历史路径延拓到负时间：给定 $[-tau, 0]$ 上的连续历史 $xi$，把时间截断到该区间即可把轨道延拓到实轴，且连续性保持。沿可测的非负时滞函数回移所得的过程是强可预测的，其与连续函数的复合仍是局部布朗可积的，由此得到时滞方程的适定性。

#theorem[Girsanov 定理][设 $H$ 为局部布朗可积的可预测过程，$T > 0$，且随机指数 $Z_t = exp(integral_0^(min(t, T)) H_s dif W_s - frac(1, 2) integral_0^(min(t, T)) H_s^2 dif s)$ 是鞅。令 $dif bb(Q) = Z_T dif bb(P)$，则 $W^H_t = W_t - integral_0^(min(t, T)) H_s dif s$ 在 $bb(Q)$ 下是连续布朗运动。]
#proof[由指数鞅的均值恒等式知 $bb(Q)$ 是概率测度，再对 $W^H$ 的指数矩展开并用 Itô 公式验证其增量独立且方差等于时间长度；有界漂移与 Novikov 条件分别保证 $Z$ 是鞅。]

用与滤子独立的 $sigma$-代数扩大滤子后定理仍成立，且 $bb(Q)$ 与 $bb(P)$ 在 $cal(F)_0$ 上一致；独立性不可省去。指数上鞅不等式 $bb(E)[exp(lambda M_T - frac(lambda^2, 2) chevron.l M chevron.r_T)] <= 1$与复值指数鞅恒等式是同一主题的另一方面，由此可得连续时间局部鞅的中心极限定理。在连续路径 Wiener 空间上，带可预测 Cameron–Martin 漂移的平移测度与 Wiener 测度绝对连续，漂移范数几乎必然有界时互相绝对连续。

#theorem[布朗鞅表示定理][设 $cal(F)_T$ 含于 $W$ 的自然滤子的零扩充，$xi in L^2(bb(P))$ 且 $cal(F)_T$ 可测。则存在布朗可积过程 $Z$，在 $T$ 之后恒为零，使 $xi = bb(E)[xi] + integral_0^T Z_s dif W_s$ 几乎必然成立，且 $Z$ 在乘积测度意义下唯一。对有限族独立布朗运动以及取值于 $bb(R)^n$ 的鞅，有相应的向量值版本。]
#proof[先对终端变量作 $L^2$ 逼近得到表示，再由 Itô 等距推出唯一性与二阶矩恒等式。]

Hilbert 空间值的 Itô 积分由连续的 $L^2$ 鞅实现，它与任一向量的内积几乎必然等于标量 Itô 积分，多维表示定理由逐坐标的标量结果得到。滤子的条件不可省去：布朗滤子中添入独立的公平硬币投掷后，该变量无法表示为常数与 Itô 积分之和。

#theorem[耦合单调 FBSDE 的全局适定性][设正向方程的系数与反向方程的生成元关于状态变量 Lipschitz，并满足系数为 $beta_1$、强单调常数为 $beta_2 > 0$ 的单调条件。则任意有限时段 $[0, T]$ 上耦合的正倒向随机微分方程存在 $L^2$ 强解，且解在不可区分的意义下唯一。]
#proof[在 $alpha = 0$ 时方程化为仿射单调情形，其解已知。取 $delta <= frac(min(1, beta_2), 2(beta_1 + 1))$ 逐步延拓：迭代序列在能量范数下以 $frac(1, 4)$ 的速率一致压缩，残差在 $L^2$ 中趋于零；能量估计给出唯一性。]

强单调常数不能取零：$beta_2 = 0$ 时唯一性失效。

== 布朗随机积分的 $theta$-点近似、随机指数与稳定极限定理

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t in bb(R)_(>=0))$ 为滤子，$W$ 为关于该滤子的标准一维布朗运动。固定 $T > 0$，称满足 $tau_0 = 0$、$tau_n = T$ 的递增点列 $tau_0 <= ... <= tau_n$ 为 $[0, T]$ 的单调网格，其网格宽度为 $op("max")_i (tau_(i+1) - tau_i)$；等距二进网格是其中最常用的例子。

#definition[$theta$-点随机和][
对过程 $g$、$X$、网格 $tau$ 与 $theta in bb(R)$，令
$ S^theta (g, X; tau) = sum_(i=0)^(n-1) ((1 - theta) g(tau_i) + theta g(tau_(i+1))) (X(tau_(i+1)) - X(tau_i)) . $
$theta = 0$ 给出左端点 Itô 和，$theta = 1 / 2$ 给出中点 Stratonovich 和，$theta = 1$ 给出右端点和。与之相伴的离散协变差和为
$ C(g, X; tau) = sum_(i=0)^(n-1) (g(tau_(i+1)) - g(tau_i)) (X(tau_(i+1)) - X(tau_i)) . $
]

#lemma[代数分解][
对任意 $theta$ 都有 $S^theta (g, X; tau) = S^0 (g, X; tau) + theta C(g, X; tau)$。取 $g = X$ 得
$ S^theta (X, X; tau) = (X(tau_n)^2 - X(tau_0)^2) / 2 + (theta - 1 / 2) C(X, X; tau) , $
特别地，中点和恰为平方差之半，二次修正项恒为零。
]
#proof[逐项展开即可看出左端点和与右端点和之差正是离散协变差和；对 $g = X$ 再作平方伸缩求和。]

#theorem[布朗运动的 $theta$-点积分与 Itô 公式][
设网格序列的宽度趋于零。则依概率有
$ S^theta (W, W; tau) arrow.r W_T^2 / 2 + (theta - 1 / 2) T , $
并且对任意 $f in C^2(bb(R))$，
$ S^theta (f' (W), W; tau) arrow.r f(W_T) - f(W_0) + (theta - 1 / 2) integral_0^T f''(W_s) dif s . $
取 $theta = 1 / 2$ 即得 Stratonovich 链式法则。若 $X$ 在 $[a, b]$ 上具有路径二次变差，则同样的公式对 $X$ 逐轨道成立；若 $X$ 几乎必然有界变差而 $Y$ 几乎必然连续，则 $C(X, Y; tau) arrow.r 0$，因而 $theta$-点和的极限与 $theta$ 无关。
]
#proof[由分解引理，只需分别确定左端点和的极限与离散协变差和的极限；前者是 Itô 积分的通常逼近，后者由 Taylor 展开与布朗增量的独立增量性给出。等距网格上的均方误差可以精确计算，一般网格再由可加性逼近。]

对局部布朗可积过程 $H$，记 $M_t = integral_0^t H_s dif W_s$，$A_t = integral_0^t H_s^2 dif s$，后者即 $M$ 的二次变差。

#definition[Doléans–Dade 随机指数][
$ cal(E)(H)_t = exp(M_t - A_t / 2) . $
它处处严格为正；常值被积函数的情形与指数鞅一致；停止与取随机指数可交换，即 $cal(E)(H)_(t and tau)$ 与以 $H 1_(lr([0, tau]))$ 为被积函数的随机指数不可区分。乘法恒等式与实幂恒等式同样成立。
]

#theorem[Novikov 判别法][
随机指数 $cal(E)(H)$ 是非负局部鞅，也是超鞅，且 $bb(E) cal(E)(H)_t <= 1$。若
$ bb(E) exp(A_T / 2) < infinity , $
则停止在 $T$ 的过程 $(cal(E)(H)_(t and T))_(t <= T)$ 是期望恒为 $1$ 的真鞅，并在 $L^1(P)$ 中一致可积；若该条件对每个有限的 $T$ 都成立，则 $cal(E)(H)$ 是整体鞅。若 $A_t <= K$ 几乎必然成立，则 $cal(E)(H)$ 是 $L^2$ 鞅且 $bb(E) cal(E)(H)_t^2 <= exp(K)$；更一般地有 $bb(E) cal(E)(H)_T^p <= exp(p (p - 1) K / 2)$。
]
#proof[先由截断与指数矩估计处理二次变差有界的情形；对一般情形取 $r in (0, 1)$ 的缩放指数并作局部化，再由 $L^p$ 界推出 $L^1$ 一致可积性。]

作为随机指数的特征刻画，$Z = cal(E)(H)$ 满足线性随机微分方程 $Z_t = 1 + integral_0^t Z_s H_s dif W_s$，等式在不可区分意义下成立，其中乘积过程 $Z H$ 仍局部布朗可积。

#theorem[稳定鞅中心极限定理][
设 $H^n$ 为局部布朗可积过程。若 $A_T^n = integral_0^T (H_s^n)^2 dif s$ 依概率收敛，而相应的积分与终端 $sigma$-代数 $cal(F)_T^W$ 的协变差消失，则随机积分序列 $(integral_0^t H_s^n dif W_s)_(t <= T)$ 在 $cal(F)_T^W$-稳定意义下收敛到 $sqrt(A_T) B$，其中 $B$ 为与 $cal(F)_T^W$ 独立的布朗运动。多维情形：若各分量间的协变差矩阵收敛到关于子 $sigma$-代数 $cal(G) subset cal(F)_0$ 可测的矩阵 $S$，则向量积分稳定收敛到以 $S$ 为条件协方差的条件高斯混合律；对 $F in cal(G)$ 与 $u in bb(R)^d$，
$ integral_F exp(i lr(chevron.l I_T, u chevron.r)) dif P = integral_F exp(- lr(chevron.l u, S u chevron.r) / 2) dif P . $
]
#proof[关键是自然滤子下布朗指数鞅的 $L^1$ 密度：一致有界的随机变量列若与所有有限线性组合的指数函数 $exp(i sum_j eta_j W_(t_j))$ 的积分都收敛，则它对 $cal(F)_T^W$ 中任意事件以及任意有界可测乘子的积分也收敛。由此可用条件特征函数刻画稳定极限；与独立 $sigma$-代数或独立滤子作滤子扩大不改变布朗运动性质，Itô 积分在更细的滤子下也不变。]

最后，向量值情形的基础设施包括 Itô 分部积分、Carathéodory 可预测性判别与 $L^2$ 极限理论；结合任意 $C^2$ 函数在紧盒上与一、二阶偏导同时被多元多项式一致逼近，以及光滑有界截断与开集的光滑穷竭，可把多布朗驱动的 Itô 过程的乘积法则与多项式 Itô 公式推广到紧立方体上的一致极限，从而得到一般的多元 Itô 公式。

== 逐轨道随机积分、Itô 公式与时滞随机微分方程

设 $X$ 与 $Y$ 是有限区间上的实值轨道，$tau_0 < tau_1 < dots.c < tau_n$ 是其上的一个单调分割。对称协变差和与左端点 Riemann–Itô 和分别定义为
$ sum_(i<n) (X_(tau_(i+1)) - X_(tau_i))(Y_(tau_(i+1)) - Y_(tau_i)) $
与
$ sum_(i<n) g(tau_i)(X_(tau_(i+1)) - X_(tau_i)) $。
二者由离散的乘积伸缩恒等式与平方恒等式互相联系，沿二进一致分割取极限便得到逐轨道积分；其依据是紧区间上二阶 Taylor 余项的一致界与加权振荡和的消失。

#definition[逐轨道二次变差][设 $X$ 与 $V$ 在闭区间上连续，$V$ 为有界变差的累积函数。称 $X$ 沿一列网格趋于零的单调分割族具有逐轨道二次变差 $V$，若对每个连续检验函数 $h$，左加权平方增量和 $sum_i h(tau_i)(X_(tau_(i+1)) - X_(tau_i))^2$ 沿该族收敛到 Stieltjes 积分 $integral h(s) dif V(s)$。]

#theorem[Föllmer 逐轨道 Itô 公式][若 $X$ 沿上述分割族具有逐轨道二次变差 $V$，且 $f$ 二阶连续可微，则左端点和 $sum_i f'(X_(tau_i))(X_(tau_(i+1)) - X_(tau_i))$ 收敛到
$ f(X_b) - f(X_a) - (1/2) integral_a^b f''(X_s) dif V(s) $。]

#proof[将 $f$ 在 $X_(tau_i)$ 处展开到二阶，余项由紧区间上的一致界控制；二次项按定义收敛到 Stieltjes 积分，其余加权振荡和消失。]

连续有界变差轨道的二次变差为零，故有界变差扰动不改变逐轨道二次变差。对标准布朗运动，沿任意确定性网格族有子列几乎必然满足上述条件且 $V(s) = s$；相应的左端点和依概率收敛，预布朗运动情形则有均方精确收敛。

称 $X$ 为连续布朗 Itô 过程，若它适应、几乎必然连续、强可预测，且可写成 $X_t = X_0 + integral_0^t mu_s dif s + integral_0^t sigma_s dif W_s$。这类过程对常数过程、加法以及停时截断封闭。

#theorem[连续 Itô 过程的二阶公式][设 $X$ 为连续布朗 Itô 过程，其轨道几乎必然落在开集 $U$ 中，$F$ 在 $U$ 上二阶连续可微。则 $F(X_t)$ 仍为连续 Itô 过程，且
$ F(X_t) = F(X_0) + integral_0^t (F'(X_s) mu_s + (1/2) F''(X_s) sigma_s^2) dif s + integral_0^t F'(X_s) sigma_s dif W_s $。
对处处二阶连续可微的 $F$ 以及停时截断的过程，结论同样成立。]

#proof[先对扩散系数为有界简单过程的情形直接验证，再用局部化以及同时逼近函数及其一、二阶导数的 Bernstein 多项式逼近过渡到一般情形；多元情形先对多项式归纳，再用张量积逼近。]

对由有限族相互独立的滤子布朗运动驱动的过程，结论依旧成立，二阶项为各坐标扩散平方之和；多元情形写作 Hessian 的二次型，并有无坐标的欧氏表述。乘积公式、平方公式、指数时间乘子以及关于非正漂移的超鞅判据都随之得到。略去 Itô 修正项或混合偏导项会破坏结论，二维 Wiener 空间上的例子表明这些项均不可省。

#theorem[带跳的 Itô–Tanaka 公式][设 $Y$ 为连续布朗 Itô 过程，$xi$ 为适应的左连续局部有界变差过程且 $xi_0 = 0$，$S$ 为有限集，$w$ 一阶连续可微并在 $S$ 之外二阶连续可微。则 $w(Y_t + xi_t)$ 等于 $w(Y_0)$ 加上漂移积分、Itô 积分、二阶项以及沿 $xi$ 的跳跃修正之和；过程在有限集上的二次占有为零。]

#proof[用向后时间平均光滑化左连续轨道，并证明相应的 Riemann–Stieltjes 和收敛；对逐段二阶可微的 $w$ 作紧支集截断逼近，再取右极限以计入跳跃。]

由此得到折现的 Dynkin 型期望恒等式：在漂移与扩散于有限时域上一致有界时，
$ bb(E)[e^(-alpha T) Y_T] - bb(E)[Y_0] = bb(E)[integral_0^T e^(-alpha s)(mu_s - alpha Y_s) dif s] $，
几何布朗运动是漂移与扩散均正比于自身的 Itô 过程。

对相互独立的滤子布朗运动族 $(B^k)_(k in kappa)$ 与被积过程族 $H^k$，多维随机指数为
$ Z_t = product_k exp(integral_0^t H_s^k dif B_s^k - (1/2) sum_k integral_0^t (H_s^k)^2 dif s) $。
它严格为正、几乎必然连续，是局部鞅与非负超鞅；二次变差有界时它是平方可积鞅，且 $bb(E)[Z_T^p] <= exp(p(p-1)M/2)$。

#theorem[多维 Novikov 判据][若
$ bb(E)[exp((1/2) sum_k integral_0^T (H_s^k)^2 dif s)] < infinity $，
则 $bb(E)[Z_T] = 1$，停止在 $T$ 的过程 $t |-> Z_(t and T)$ 为真鞅且一致可积；若该条件对每个有限时域成立，则 $Z$ 为整体鞅。]

#proof[用能量击中时作局部化，再对缩放后的指数族作次临界估计并取极限。]

最后考虑欧氏空间中的时滞随机微分方程：初值历史 $xi$ 给在 $[-tau, 0]$ 上，方程为
$ X_t = xi(0) + integral_0^t b(X_s, X_(s - tau(s))) dif s + sum_k integral_0^t sigma_k(X_s, X_(s - tau(s))) dif B_s^k $，
其中 $tau$ 为非负可测时滞。全局 Lipschitz 条件是指
$ norm(b(x, y) - b(x', y')) <= L (norm(x - x') + norm(y - y')) $，扩散系数同理。

#theorem[时滞方程的适定性][若系数全局 Lipschitz 且一致有界，则对任意初值历史存在强连续解，且解路径唯一。若系数仅局部 Lipschitz 并满足 Khasminskii 线性增长条件
$ 2 chevron.l x, b(x, y) chevron.r + sum_k norm(sigma_k(x, y))^2 <= K (1 + norm(x)^2 + norm(y)^2) $，
则在平方可积的初值历史下仍有全局强解，并满足有限时域的均方矩界。]

#proof[用径向投影把系数截断到闭球上，在球内化为有界全局 Lipschitz 情形并以 Picard 迭代得到存在性；唯一性先在球退出时停止，用 Doob 均方极大不等式与 Grönwall 迭代，再令半径趋于无穷。]

滤波问题中，由观测过程驱动的带零阶势线性抛物型 Zakai 方程在任意有限时域上存在唯一弱解，并由其伴随 Itô 方程的解给出随机 Feynman–Kac 表示；解关于时空联合可测且满足 $L^q$ 矩估计。

== 布朗运动的 Itô 积分与 Lévy 鞅刻画

设 $(Omega, cal(F), P)$ 为概率空间，$cal(F) = (cal(F)_t)_(t >= 0)$ 为其上的滤子；本节不对滤子作右连续性或零集完备化的假设。称 $W$ 为关于 $cal(F)$ 的布朗运动，若它适应、样本轨道几乎必然连续、$W_0 = 0$ 几乎必然成立，且增量独立于过去并服从方差为时间长度的正态分布。初等情形是直接的：若 $H$ 在一个单调网格的每个区间上取 $cal(F)$ 可测的常值，则它在时刻 $t$ 的随机积分就是该网格上的增量按这些高度加权之和。

#definition[布朗可积过程][设 $H$ 为强可料过程。若对每个 $T >= 0$ 都有 $ integral_0^T integral_Omega H_s(omega)^2 dif P dif s < infinity $，则称 $H$ 关于 $W$ 布朗可积，并记其 Itô 积分为 $ integral_0^t H_s dif W_s $。若只要求 $H$ 在每个有限时域上经局部化后平方可积，则得到局部化的 Itô 积分。]

#theorem[Itô 等距与积分的存在唯一性][设 $H$ 布朗可积。则存在一个连续强可料 $L^2$ 鞅 $(I_t)_(t >= 0)$，在不可区分的意义下唯一，它是上述初等积分在 $L^2$ 意义下的延拓，并且对任意 $0 <= s <= t$ 有

$ bb(E) lr(( (I_t - I_s)^2 )) = bb(E) lr(( integral_s^t H_u^2 dif u )) . $]

#proof[对初等过程，等距与相应的双线性恒等式由布朗增量的独立性与正态性直接得到；再在乘积测度的 $L^2$ 空间中取极限，并利用 $L^2$ 极限的唯一性得到不可区分意义下的唯一性，轨道连续性由初等积分的连续性与几乎处处收敛的子列得到。]

积分还满足下列运算性质。若 $I, J$ 分别是 $H, K$ 的积分，则 $ bb(E) lr((I_t J_t)) = bb(E) lr((integral_0^t H_s K_s dif s)) $，且两者的增量在条件期望下彼此正交；被积过程在乘积测度下几乎处处相等时，相应的积分不可区分；在确定性时刻 $S$ 截断时域，等价于把积分停在 $min(t, S)$。有界强可料因子与布朗可积过程相乘仍给出布朗可积过程，有限和的线性以及窗口乘法结合律也成立。

#theorem[极大不等式][设 $M$ 为几乎必然连续的 $L^2$ 鞅，则对每个 $T >= 0$ 有 $ bb(E) lr((sup_(t in lr([0, T])) abs(M_t)^2)) <= 4 bb(E) lr((M_T^2)) $。若 $I_t = integral_0^t H_s dif W_s$，则

$ bb(E) lr((sup_(t in lr([0, T])) abs(I_t)^2)) <= 4 integral_0^T bb(E) lr((H_s^2)) dif s . $

更一般地，对 $p >= 2$ 有 $ bb(E) lr((sup_(t in lr([0, T])) abs(I_t)^p)) <= C_p bb(E) lr((lr((integral_0^T H_s^2 dif s))^(p / 2))) $，其中 $ C_p = lr((frac(p, p - 1)))^(p^2 / 2) lr((frac(p (p - 1), 2)))^(p / 2) $；特别地 $C_2 = 4$。]

几乎必然连续的 $L^2$ 鞅在任意停时处停止后仍是鞅。同一类估计可以推广到 $p > 0$ 的情形：以二次变差的 $p / 2$ 次方控制极大函数的 $L^p$ 范数，对几乎必然连续的鞅与多维 Itô 积分都成立。

作为等距与极大不等式的应用：若几乎必然连续的 $L^2$ 鞅 $M$ 满足 $ bb(E) lr((M_T^2)) <= C_0 + C_1 T $，则 $M_t / t -> 0$ 几乎必然成立。特别地，对几乎必然有界的强可料被积过程 $H$ 有 $ frac(1, t) integral_0^t H_s dif W_s -> 0 $，布朗运动本身也满足 $W_t / t -> 0$。积分的结合律则表述如下：设 $B$ 为独立坐标的布朗运动，$M$ 一致有界且强可料，$W$ 是与 $ integral_0^t M_s dif B_s $ 不可区分的连续布朗运动，则对每个布朗可积的 $H$，$ integral_0^t H_s dif W_s $ 与 $ integral_0^t H_s M_s dif B_s $ 不可区分；局部化的多维积分同样如此。

#definition[复 Lévy 指数过程][对实过程 $W$ 与频率 $theta in bb(R)$，令

$ E_t^theta = exp(i theta W_t + frac(theta^2, 2) t) . $

其模等于确定性因子 $exp(theta^2 t / 2)$，而 $theta = 0$ 时它恒等于 $1$。]

#theorem[Lévy 的鞅刻画][设 $W$ 关于 $cal(F)$ 适应，样本轨道几乎必然连续，且 $W_0 = 0$ 几乎必然成立。则下列条件等价：

+ $W$ 是关于 $cal(F)$ 的布朗运动；
+ 对每个 $theta in bb(R)$，复过程 $E^theta$ 是鞅；
+ $W$ 是平方可积鞅，且 $W_t^2 - t$ 也是鞅。]

#proof[布朗运动的情形由增量的独立性与正态性直接得到。反过来，从条件 $W_t^2 - t$ 为鞅出发：在 $abs(W)$ 首次击中给定水平时截断过程，利用有界鞅平方增量之和的二阶矩估计控制余项，对复指数作到二阶的 泰勒展开，即知截断后的复指数是鞅；再由停时取极限得到指数鞅性质。由指数鞅性质取条件期望，可得增量在给定过去之下的特征函数为高斯特征函数，正态性与独立性随之恢复。轨道连续性用于把稠密时刻上的结论拼成不可区分意义下的结论。]

刻画中的条件不可删去：在典型 Wiener 概率空间上，零过程是连续的平方可积鞅，但 $-t$ 不是鞅。

#corollary[多维情形][设 $(W_i)_(i in iota)$ 是有限族适应过程，各坐标的轨道几乎必然连续且 $W_i(0) = 0$ 几乎必然成立。则 $W$ 是独立坐标的布朗运动，当且仅当对每个频率向量 $theta : iota -> bb(R)$，联合复指数

$ exp(i sum_(i in iota) theta_i W_i(t) + frac(1, 2) sum_(i in iota) theta_i^2 t) $

是鞅；也当且仅当每个 $W_i$ 是平方可积鞅，$W_i(t)^2 - t$ 是鞅，且不同坐标的乘积 $W_i W_j$ 是鞅。]

特别地，若 $B$ 是独立坐标的布朗运动，$A$ 是行正交归一的强可料系数矩阵，则由 $A$ 对 $B$ 作 Itô 积分得到的过程仍是独立坐标的布朗运动。二维 Wiener 空间上的正交旋转给出这一结论的实例，而把第一坐标复制成 $(W_0, W_0)$ 则给出反例。

== 局部布朗伊藤积分、多维 Girsanov 定理与多维伊藤公式

设 $(Omega, cal(F), P)$ 为概率空间，$cal(F) = (cal(F)_t)_(t >= 0)$ 为原始滤流，既不要求右连续，也不要求零集完备化，$W$ 为关于该滤流的滤波布朗运动。局部化的出发点只是平方能量沿样本路径的有限性。

#definition[局部布朗可积与局部伊藤积分][
称强可料过程 $H$ 局部布朗可积，若对 $P$-几乎处处的 $omega$，平方能量
$ integral_0^T H_s(omega)^2 dif s $
对每个 $T > 0$ 有限。此时存在强可料、样本路径 $P$-几乎必然连续的过程，它是关于 $(cal(F), P)$ 的局部鞅，并在每个停时截断处与平方可积的伊藤积分一致；这样的过程称为 $H$ 的局部伊藤积分，记作 $integral_0^t H_s dif W_s$。
]

局部布朗可积性对停时截断与作差封闭，乘以强可料的几乎必然连续过程也保持不变。构造的关键是能量击中局部化：对任意 $c > 0$ 存在停时 $sigma$，使停后的平方能量在每个有限时段上不超过 $c$，由此得到严格正的局部化序列。半直线上的累积积分与累积平方能量积分都保持强可料性，因而上述构造无需滤流的右连续性。

#lemma[停时相容性与路径局部性][
设 $H$ 局部布朗可积，$tau$ 为停时。则
$ integral_0^(t and tau) H_s dif W_s = lr(( integral_0^t H_s dif W_s ))_(t and tau) $
在 $P$-几乎必然意义下同时对所有 $t$ 成立；若沿某条样本路径 $H_s(omega) = 0$ 在 $(0, t]$ 上几乎处处成立，则积分在该时刻取零。积分对被积过程可加、对常数齐次，并在几乎处处相等的被积过程之间不变；把驱动布朗运动换成不可区分的滤波布朗运动也不改变积分。特别地，
$ integral_0^t W_s dif W_s = (W_t^2 - t) / 2 $。
]
#proof[在二进右连续停时逼近下，截断后的过程落入平方可积情形，结论由平方可积伊藤积分的相应恒等式沿局部化序列传递；路径局部性则由积分对被积过程几乎处处相等的不变性得到。]

现转向多维情形。设 $(B^k)_(k in kappa)$ 为有限族相互独立的滤波布朗运动，$sigma^k$ 局部布朗可积，记
$ M_t = sum_(k in kappa) integral_0^t sigma_s^k dif B_s^k $。
沿任意网格趋于零的分割序列，二次变差和依概率收敛到 $sum_k integral_0^t (sigma_s^k)^2 dif s$，而由不同坐标驱动的两个积分之间的协变差和依概率收敛到零；抽取子列后，可同时得到有限族连续半鞅的路径二次变差与交叉变差。这些事实是一切链式法则的输入。

#theorem[有限维 $C^2$ 伊藤公式][
设 $E$ 为有限维实赋范空间，$X$ 为 $E$-值连续布朗伊藤过程，
$ X_t = X_0 + sum_(k in kappa) integral_0^t sigma_s^k dif B_s^k + integral_0^t b_s dif s $，
其中 $sigma^k$ 局部布朗可积，$b$ 沿样本路径局部可积。设 $F : E -> bb(R)$ 二阶连续可微。则对每个 $T > 0$，$P$-几乎必然地对所有 $t <= T$ 有
$ F(X_t) = F(X_0) + sum_(k in kappa) integral_0^t D F(X_s)(sigma_s^k) dif B_s^k + integral_0^t lr(( D F(X_s)(b_s) + 1/2 sum_(k in kappa) D^2 F(X_s)(sigma_s^k, sigma_s^k) )) dif s $。
若 $F$ 只在开集 $U subset E$ 上二阶连续可微，而 $X$ 的样本路径几乎必然始终留在 $U$ 内，则同一恒等式在 $U$ 上成立。
]
#proof[在紧球上取二阶 Taylor 余项的一致估计，沿二进分割展开，并以依概率收敛的二次变差与交叉变差控制二阶项；被积过程中出现的 $X_s$ 以可料的左采样正则化代替，由此得到局部可积性并取极限。]

允许 $F$ 显含时间时，需要时空正则性：时间变量一次可微且时间导数与空间变量联合连续，空间变量二阶连续可微。

#theorem[时空 $C^(1,2)$ 伊藤公式][
在上述假设下，对所有 $t <= T$ 几乎必然有
$ F(t, X_t) = F(0, X_0) + integral_0^t frac(partial F, partial t)(s, X_s) dif s + sum_(k in kappa) integral_0^t D_x F(s, X_s)(sigma_s^k) dif B_s^k + integral_0^t lr(( D_x F(s, X_s)(b_s) + 1/2 sum_(k in kappa) D_x^2 F(s, X_s)(sigma_s^k, sigma_s^k) )) dif s $。
]
#proof[先对空间变量作 Taylor 展开，再把时间增量写成积分，余项由同一组二次变差估计控制。]

上述公式的确定性路径版本沿共同分割族成立，此时二次变差与交叉变差取路径意义下的值。由同一框架还得到乘积公式、单驱动下的相关二维公式（其交叉项为 $sigma^X sigma^Y dif s$，不可略去）、任意 $p > 0$ 的连续时间 Burkholder–Davis–Gundy 估计，以及多通道 Doléans–Dade 指数所满足的线性随机微分方程。

最后考虑测度变换。设 $A_t = sum_(k in kappa) integral_0^t (H_s^k)^2 dif s$ 为漂移族 $H = (H^k)_(k in kappa)$ 的累积二次变差。

#theorem[多维 Girsanov 定理][
设各 $H^k$ 局部布朗可积，且 $exp(A_T / 2)$ 在坐标 Wiener 测度 $bb(P)$ 下可积。则多维随机指数
$ cal(E)(H dot.op B)_t = product_(k in kappa) cal(E)(H^k dot.op B^k)_t $
在 $[0, T]$ 上是真鞅，在终端处取期望 $1$；由密度 $cal(E)(H dot.op B)_T$ 定义的测度 $bb(Q)$ 是概率测度。在 $bb(Q)$ 下，
$ W_t^(H, k) = B_t^k - integral_0^(t and T) H_s^k dif s $
构成相互独立的滤波布朗运动族，其联合增量的特征函数与独立性同 Wiener 测度下的情形一致，且沿坐标漂移路径的推前测度仍为 Wiener 测度。
]
#proof[先对有界漂移证明指数过程属于一切有限阶 $L^p$ 并由此得到真鞅性质；一般情形按比例缩放 $r H$、$r in (0, 1)$ 作子临界逼近，再由局部鞅的 Fatou 型引理取极限。]

#corollary[相对熵与 Pinsker 不等式][
若 $A_T$ 在 $bb(Q)$ 下可积，则 $bb(Q)$ 相对于 $bb(P)$ 的相对熵等于 $bb(E)_(bb(Q))[A_T] / 2$；并且对任意可测路径事件 $S$，
$ 4 (bb(Q)(S) - bb(P)(S))^2 <= bb(E)_(bb(Q))[A_T] $。
]

对确定性漂移，密度化为 Cameron–Martin 公式；常值漂移时相对熵即为 $T sum_k (c^k)^2 / 2$。

== 随机微分方程的离散格式、跳驱动解流与适定性

设 $(Omega, cal(F), (cal(F)_t)_(t >= 0), P)$ 为带滤概率空间，$W$ 为关于 $(cal(F)_t)$ 的实值预布朗运动。

#definition[Euler–Maruyama 与 Milstein 网格格式][
设 $b, sigma : bb(R) -> bb(R)$，$tau$ 为 $bb(R)_(>= 0)$ 中的非降确定性时间网格，$xi$ 为初值。记 $h_n = tau_(n+1) - tau_n$，$Delta W_n = W_(tau_(n+1)) - W_(tau_n)$。由 $X_0 = xi$ 与
$ X_(n+1) = X_n + b(X_n) h_n + sigma(X_n) Delta W_n $
递推得到的序列 $(X_n)$ 称为沿 $(tau, W)$ 的 Euler–Maruyama 网格逼近。给定 $sigma'$，在右端加上修正项
$ sigma(X_n) sigma'(X_n) I_2, quad I_2 = frac(1, 2) ((Delta W_n)^2 - h_n) $
即得 Milstein 网格逼近；当 $sigma' equiv 0$ 时它与 Euler–Maruyama 格式逐点重合。
]

#theorem[网格格式的漂移恒等式与均方稳定性][
设 $b, sigma$ Borel 可测，$xi$ 关于 $cal(F)_(tau_0)$ 强可测。则对每个 $n <= N$，$X_n$ 关于 $cal(F)_(tau_n)$ 强可测，$sigma(X_n) Delta W_n$ 平方可积，且几乎处处
$ E[sigma(X_n) Delta W_n | cal(F)_(tau_n)] = 0, quad E[X_(n+1) - X_n | cal(F)_(tau_n)] = h_n b(X_n) . $
若 $(b, sigma)$ 还满足线性增长与全局 Lipschitz 条件，则 $X_n in L^2(P)$，且存在只依赖于系数与网格的常数 $C$，使 $sup_(n <= N) E[X_n^2] <= C$；初值或系数受到扰动时，相应的均方误差满足离散的 Grönwall 界。
]

#proof[
适应性由递推与非降网格归纳得到。条件期望恒等式来自增量 $W_t - W_s$ 与 $cal(F)_s$ 的独立性；均方估计则由正交恒等式 $E[(U + V (W_t - W_s))^2] = E[U^2] + (t - s) E[V^2]$（$U, V$ 关于 $cal(F)_s$ 强可测且平方可积）与一步线性增长界归纳，再用离散 Grönwall 不等式封闭。
]

取仿射漂移 $b(x) = -gamma x + c$ 与常波动率 $sigma_0$，有 $E[X_(n+1)] = (1 - gamma h_n) E[X_n] + c h_n$；在等距网格 $tau_n = n h$ 上 $E[X_n] = (1 - gamma h)^n E[xi]$，而方差有界当且仅当 $0 < gamma h < 2$，此时它收敛到 $sigma_0^2 / (2 gamma - gamma^2 h)$。对线性乘性噪声方程 $dif X_t = alpha X_t dif t + beta X_t dif W_t$，Milstein 格式在等距网格上的均方演化有闭式
$ E[Y_n^2] = ((1 + alpha h)^2 + beta^2 h + frac(1, 2) beta^4 h^2)^n E[xi^2] , $
其一步二阶矩分解为漂移项、扩散项与双重 Itô 增量三部分的正交和。

路径唯一性可以在弱于 Lipschitz 的模条件下得到。设 $delta_0 > 0$；若 $kappa : bb(R) -> bb(R)$ 在 $[0, infinity)$ 上连续、非降，$kappa(0) = 0$，在 $(0, infinity)$ 上取正值，且
$ integral_r^(delta_0) frac(1, kappa(u)) dif u -> infinity quad (r -> 0^+) , $
则称 $kappa$ 为 $(0, delta_0]$ 上的 Osgood 模；若把被积函数换成 $rho(u)^(-2)$，则称 $rho$ 为 Yamada–Watanabe 模，这等价于 $rho^2$ 为 Osgood 模。

#theorem[幂模的精确分类与加性噪声的路径唯一性][
对 $alpha > 0$ 令 $rho_alpha (u) = max(u, 0)^alpha$。则 $rho_beta$ 在 $(0, 1]$ 上是 Osgood 模当且仅当 $beta >= 1$，而 $rho_alpha$ 在 $(0, 1]$ 上是 Yamada–Watanabe 模当且仅当 $alpha >= 1/2$。若 $kappa$ 是 $(0, 1]$ 上的 Osgood 模，且漂移满足 $abs(b(x) - b(y)) <= kappa(abs(x - y))$，则加性噪声方程的解在路径意义下唯一。
]

#proof[
分类归结为 $integral_0^1 u^(-beta) dif u$ 在 $0$ 附近的发散性。唯一性由 Bihari–Osgood 型比较引理给出：若非负连续函数 $v$ 满足 $v(t) <= integral_0^t kappa(v(s)) dif s$，则积分条件的发散性迫使 $v$ 恒为零；把它作用于两个解之差即可。
]

作为对照，当 $0 < beta < 1$ 时，漂移 $b(y) = max(y, 0)^beta$ 从 $0$ 出发、零噪声的方程除零解外还有非零解 $Y_t = ((1 - beta) t)^(1 / (1 - beta))$，说明 Osgood 条件不能减弱。平方根模 $u mapsto sqrt(max(u, 0))$ 是 Yamada–Watanabe 模，它给出 Cox–Ingersoll–Ross 型波动率的 $1/2$-Hölder 界。

另一类模型由跳过程驱动。设 $E$ 为实 Banach 空间，$kappa$ 为有限通道指标集，$(N_k)_(k in kappa)$ 为一族相互独立的适应 Poisson 计数过程，强度为 $r_k$；设 $f, g_k : bb(R) -> E -> E$。对每条样本轨道，解流 $X(t_0, x_0, t, omega)$ 递归地定义：在相邻跳时之间沿时变常微分方程 $dot(x)(t) = f(t, x(t))$ 的流演化，在每个跳时按唯一发生跳的通道作替换 $x |-> x + g_k(tau_j, x)$。几乎必然地，各通道的轨道只发生单位跳且不同时跳，因此递归良定。

#theorem[跳驱动解流的正则性与 Dynkin 公式][
设 $f$ 与各 $g_k$ 满足全局 Lipschitz 与线性增长条件。则解流适应于滤、几乎处处强可测，样本轨道几乎必然右连续，且在每个 $t > t_0$ 处几乎必然两侧连续；对每个 $t >= 0$ 有 $X(t_0, x_0, t) in L^2(P)$。若 $V : E -> bb(R)$ 为 $C^1$ 函数且至多二次增长，则生成元
$ (cal(L) V)(t, x) = D V(x) [f(t, x)] + sum_(k in kappa) r_k (V(x + g_k(t, x)) - V(x)) $
沿解轨道可积，$u mapsto E[V(X(t_0, x_0, u))]$ 在每个 $t >= t_0$ 处右可微，右导数为 $E[(cal(L) V)(t, X(t_0, x_0, t))]$，相应的积分形式给出期望的演化公式。
]

#proof[
沿简单不相交的样本轨道，解流是常微分方程流与有限次跳跃的复合，可测性与连续性由此得到；$L^2$ 界来自轨道指数增长的 Grönwall 估计。Itô–Poisson 链式法则把 $V(X)$ 写成漂移积分与跳增量之和，取期望并用 $E[N_k(t) - N_k(s)] = r_k (t - s)$ 即得生成元公式。
]

再转向连续时间的多维 Itô 方程。设 $(W^(j))_(j=1)^m$ 为相互独立的适应布朗运动，$b, sigma_j : bb(R)^d -> bb(R)^d$；强 $L^2$ 解指强可预测、几乎必然连续并满足相应积分方程的过程。

#theorem[全局 Lipschitz 系数下的强适定性][
设 $b$ 与各 $sigma_j$ 全局 Lipschitz，初值 $xi$ 关于 $cal(F)_0$ 强可测且平方可积。则
$ dif X_t = b(X_t) dif t + sum_(j=1)^m sigma_j (X_t) dif W_t^(j), quad X_0 = xi $
存在强 $L^2$ 解，且任意两个初值几乎必然相等的强解不可区分。解关于初值在固定时刻与运行上确界的 $L^2$ 范数下均连续依赖，相应的误差界由 Grönwall 型估计给出。
]

#proof[
Picard 逐次逼近在每个紧区间上按运行上确界的 $L^2$ 范数收敛，其极限满足积分方程。唯一性与稳定性由范数平方的 Itô 公式、Doob 极大不等式与 Grönwall 不等式得到；系数仅满足单侧 Lipschitz 条件时，同一论证给出轨道唯一性与相应的 $L^p$ 增长界。
]

#theorem[抛物型 Cauchy 问题的 Feynman–Kac 表示][
设 $cal(L)_(b, sigma, c) phi = frac(1, 2) sum_(i, j) (sigma sigma^top)_(i j) partial_i partial_j phi + sum_i b_i partial_i phi + c phi$。若 $u$ 是 $(0, T] times bb(R)^N$ 上的经典 $C^(1,2)$ 解，在 $[0, T] times bb(R)^N$ 上连续，满足 $partial_t u = cal(L)_(b, sigma, c) u$ 与 $u(0, z) = g(z)$，且空间上至多二次增长，$c$ 连续有界，则
$ u(t, x) = E[exp(integral_0^t c(s, X_s^x) dif s) g(X_t^x)] , $
其中 $X^x$ 是以 $x$ 为初值的强解。$c equiv 0$ 时退化为 Kolmogorov 后向表示，$sigma equiv 0$ 时退化为输运–反应方程的确定性表示。
]

系数不必全局 Lipschitz：在每个紧区间上局部 Lipschitz 且满足 Khasminskii 型单调增长条件时，强解仍存在且轨道唯一；去掉单调增长条件则可能出现有限时间爆破。非 Lipschitz 漂移 $b(x) = sqrt(max(x, 0))$ 使解不唯一，而 $exp(W_t + t / 2)$ 满足 $dif X_t = X_t dif t + X_t dif W_t$ 却不满足零漂移的同一方程，说明 Itô 公式中的漂移修正不可省略。

== 加性噪声流的正则性与随机微分方程的适定性

设 $E$ 为完备实赋范空间，$phi_1 : E -> E$ 为全局 Lipschitz 漂移，$w : bb(R) -> E$ 为连续驱动路径。固定初值 $x in E$，加性噪声的逐轨道积分方程为
$ gamma(t) = x + integral_0^t phi_1 (gamma(s)) dif s + w(t) - w(0) . $
当 $phi_1$ 为 $K$-Lipschitz 时，它在任意区间 $[0, T]$ 上有唯一的连续解，且该解在 $t = 0$ 处取初值 $x$。

#definition[逐轨道加性噪声流][
对全局 Lipschitz 的 $phi_1$ 与连续的 $w$，记 $Phi_w (t, x)$ 为上述方程的解，即
$ Phi_w (t, x) = x + integral_0^t phi_1 (Phi_w (s, x)) dif s + w(t) - w(0) . $
它关于 $t$ 连续，并关于 $(x, t)$ 联合连续。
]

#proposition[逐轨道稳定性与唯一性][
设 $phi_1, psi_1$ 均为 $L$-Lipschitz，且对一切 $y in E$ 有 $norm(phi_1 y - psi_1 y) <= delta$。若 $gamma$ 与 $eta$ 分别是由 $(x, phi_1, w)$ 与 $(y, psi_1, v)$ 驱动的方程在 $[0, T]$ 上的连续解，则 $norm(gamma(t) - eta(t))$ 不超过 $norm(x - y)$、$delta T$ 与 $sup_(s <= t) norm(w(s) - v(s))$ 之和乘以 $exp(L t)$。特别地，连续解唯一。
]

流对初值有双侧 Lipschitz 依赖 $norm(Phi_w (t, x) - Phi_w (t, y)) <= norm(x - y) exp(K abs(t))$，并满足流的平移律：把 $w$ 换成 $w_h (s) = w(h + s) - w(h)$，则 $Phi_w (h + t, x) = Phi_(w_h) (t, Phi_w (h, x))$。解还有线性增长界 $norm(gamma(t)) <= (norm(x) + norm(phi_1 0) T + M_w) exp(L t)$，其中 $M_w$ 是 $w$ 在区间上的振幅。

若 $phi_1$ 还是 $C^(n+1)$ 的，则对每个 $t$，映射 $x |-> Phi_w (t, x)$ 也是 $C^(n+1)$ 的。其一阶空间导数满足与驱动路径无关的界 $norm(D_x Phi_w (t, x)) <= exp(K abs(t))$；二阶导数的界以及各阶导数关于时间的 Lipschitz 界，同样只由 $K$、$phi_1$ 的高阶导数上界与区间长度给出。Lipschitz 映射的光滑磨光与球上的紧支光滑逼近，为这些估计提供了逼近工具。

转向随机情形。标准 $d$ 维 Brownian 运动无条件存在，其增量具有协方差 $(t - s) I_d$ 的多元正态分布。对任意矩阵 $B$，$B (W_t - W_s)$ 的各坐标为中心正态，其 $q$ 次绝对矩可由 Gaussian 矩的递推精确写出，并满足
$ (bb(E) norm(B (W_t - W_s))^q)^(1/q) <= sqrt(max(1, q - 1)) sqrt(op("tr")(B^T B)) sqrt(t - s) . $
扩散矩阵的平方根取为 $sqrt(2 A)$：它总是对称半正定的，且当 $A$ 半正定时其平方等于 $2 A$。

取步长 $h > 0$ 与左端点网格 $chi_h (t) = h floor(t / h)$，Euler–Maruyama 格式给出分段插值的连续过程。无需对漂移作任何 Lipschitz 或可测性假设，该过程逐轨道存在且唯一，并且关于驱动路径、初值与时间联合可测。在仿射增长的漂移下，方程的解与 Euler 近似在 $L^q$ 中有先验 Grönwall 界，由此得到强 $L^q$ 误差界。

记
$ cal(L) u (t, x) = chevron.l nabla_x u (t, x), phi_1 (x) chevron.r + sum_(i, j) A_(i j) partial^2_(x_i x_j) u (t, x) , $
其中 $A$ 为半正定矩阵，并考虑 Cauchy 问题 $partial_t u = cal(L) u$、$u(0, x) = phi_0 (x)$。其典解是 Feynman–Kac 期望
$ v(t, x) = bb(E) [phi_0 (Phi_(sqrt(2 A) W) (t, x))] . $
该期望与所选 Brownian 运动的分布无关，并与由任意精确解过程给出的表达式一致；它还满足 Chapman–Kolmogorov 半群恒等式。黏性上、下解与黏性解以 $C^(1,2)$ 检验函数定义；在这一类中经典解与黏性解一致，取负使上、下解互换。仅有逐切片检验函数的较弱定义则不然：一维输运方程的解 $v(t, x) = - abs(x - t)$ 即为反例。

#theorem[Feynman–Kac 表示与黏性适定性][
设 $T > 0$，$A$ 半正定，$phi_0$ 连续且至多多项增长，$phi_1$ 全局 $K$-Lipschitz。则 $v$ 在 $[0, T] times bb(R)^d$ 上联合连续、至多多项增长，并且是 Cauchy 问题的唯一至多多项增长的黏性解。若进一步 $phi_1$ 为 $C^2$ 且二阶导数一致有界，$phi_0$ 为 $C^2$ 且各阶导数一致有界，则 $v$ 是经典解。
]

#proof[
期望的连续性、多项式增长以及关于空间的一、二阶可微性，由流的一致导数界与 Gaussian 矩估计得到；生成元极限由增量展开给出。唯一性由黏性上、下解的比较论证得到。
]

在一维情形，解可由波动率生成的色散流表示。色散流是一对 $(Phi, J)$，满足 $Phi(0, y) = y$、$partial_u Phi(u, y) = sigma(Phi(u, y))$ 且 $J > 0$；$J$ 满足变分上闭链恒等式 $J(z_1 + z_2, y) = J(z_1, Phi(z_2, y)) J(z_2, y)$，在 $sigma$ 为 $C^1$ 时由 Liouville 指数公式给出，而每个切片 $y |-> Phi(z, y)$ 都是保序同构。给定驱动 $w$，先解约化方程
$ Y_t = x_0 + integral_0^t b(Phi(w_s - w_0, Y_s)) / J(w_s - w_0, Y_s) dif s , $
再由 $X_t = Phi(w_t - w_0, Y_t)$ 复原。常数波动率给出平移 $y + sigma_0 z$，线性波动率给出 $y exp(sigma_0 z)$；当色散流与驱动均为 $C^1$ 时，这一表示与受控常微分方程的解一致。

#definition[Itô 方程的强解][
设概率空间上赋有滤过与一族相互独立的 Brownian 运动 $B$。称适应过程 $X$ 为方程 $dif X_t = b(t, X_t) dif t + sigma(t, X_t) dif B_t$、初值 $xi$ 在 $[0, T]$ 上的强解，若 $X$ 的样本路径几乎必然连续，$X_0 = xi$ 几乎必然成立，并且对每个 $t <= T$，
$ X_t = xi + integral_0^t b(s, X_s) dif s + integral_0^t sigma(s, X_s) dif B_s $
几乎必然成立。
]

#lemma[最大不等式与 Grönwall 估计][
若 $V_t = sum_j integral_0^t H_(dot, j)(s) dif B_s^j$，则
$ bb(E) [sup_(t <= T) norm(V_t)^2] <= 4 sum_(i, j) bb(E) [integral_0^T H_(i j)(s)^2 dif s] . $
由此得到 Itô 积分不等式的 $L^2$ 上确界矩 Grönwall 估计。
]

#theorem[Lipschitz 系数下的强适定性][
若 $b, sigma$ 在每个有限时域上关于状态全局 Lipschitz 且在原点有界，初值 $xi$ 关于零时刻的增广滤过可测，则方程存在全局强解，且强解逐轨道唯一；连续 $L^2$ 依赖成立：若 $xi_n -> xi$ 于 $L^2(P)$，则相应的解满足 $bb(E)[sup_(t <= T) norm(X^n_t - X_t)^2] -> 0$。若把全局 Lipschitz 换成局部 Lipschitz 加线性增长，存在性与唯一性仍然成立。
]

#proof[
全局情形由 Picard 迭代结合上述最大不等式与 Grönwall 估计得到；任意初值的情形按 $norm(xi)$ 的大小分割样本空间后拼接。唯一性用停时把解截断到球上，再使用球上的 Lipschitz 估计。局部情形借助 $1$-Lipschitz 的径向截断化归全局情形。
]

== 随机几何中的泊松过程与几何图

设 $G$ 为颗粒映射，把芽点 $x in X$ 送到 $Y$ 的子集 $G(x)$。检验集 $K$ 的命中轨迹为 $H_G(K) = lr(\{ x in X | G(x) inter K != emptyset \})$。由测度 $mu$ 的拓扑支集生成的芽粒并集是 $union.big_(x in op("supp")(mu)) G(x)$，$K$ 击中它当且仅当支集与 $H_G(K)$ 相交；在遗传 Lindelöf 空间中，开命中轨迹与支集相交又等价于它具有正测度。

#definition[Choquet 容量][随机集 $Xi$ 的 Choquet 容量泛函在 $K$ 处取 $P(\{ omega | Xi(omega) inter K != emptyset \})$，即 $K$ 被击中的概率。]

#theorem[Matheron–Poisson 容量公式][设 $N$ 为强度 $Lambda$ 的泊松随机测度，$Xi(omega) = union.big_(x in op("supp")(N(omega))) G(x)$。若 $H_G(K)$ 是可测开集，则 $T_Xi(K) = 1 - exp(-Lambda(H_G(K)))$。该公式在可测开集构成的遗传 Lindelöf 空间上无条件成立；在标准 Borel 空间上只需实现几乎必然外正则、$sigma$-有限且取整数值；强度在紧集上有限的局部紧 Polish 空间亦然。]

#proof[泊松随机测度在给定可测集上无点的概率是 $exp(-Lambda(H_G(K)))$，而 $K$ 未被击中恰好意味着 $H_G(K)$ 中没有芽点。平稳模型中，闭球的命中轨迹体积等于 Minkowski 平行集的体积，代入即得体积分数。]

特别地，颗粒为紧集 $K_0$、速率为 $lambda$ 的平稳布尔模型中，任一点的覆盖率是 $1 - exp(-lambda op("vol")(K_0))$，窗口 $W$ 中被覆盖体积的期望是该体积分数乘以 $op("vol")(W)$。

点配置 $omega$ 的乘积泛函 $Phi_u(omega) = product_(x in op("supp")(omega)) u(x)$ 在空配置上取 $1$，插入新点时分离出因子 $u(x)$；当 $u <= 1$ 时它关于 $u$ 单调，并可写成指数与积分的复合。

#theorem[生成泛函与散粒噪声的 Laplace 变换][设 $N$ 为强度 $Lambda$ 的泊松随机测度。若 $0 <= u <= 1$，则 $Phi_u(N)$ 的期望为 $exp(integral (u - 1) dif Lambda)$；对散粒噪声场 $S_h(y) = integral h(x, y) dif N(x)$ 与 $s >= 0$，$exp(-s S_h(y))$ 的期望是 $exp(-integral (1 - exp(-s h(x, y))) dif Lambda(x))$，均值为 $integral h(x, y) dif Lambda(x)$；若两个切片属于 $L^1 inter L^2$，则协方差为 $integral h(x, y_1) h(x, y_2) dif Lambda(x)$。]

#proof[各式都是泊松指数泛函的特例，取 $f = op("log") u$ 或 $f(x) = -s h(x, y)$ 即得；均值与协方差由 Campbell 公式给出。倒数型生成泛函在 $integral (u^(-1) - 1) dif Lambda$ 发散时取无穷。]

核标记把强度 $Lambda$ 与马尔可夫核 $kappa$ 合成为乘积强度：标记泊松随机测度投影到 $X$ 仍是强度 $Lambda$ 的泊松随机测度；在右平移不变的 $s$-有限强度与概率测度 $nu$ 下，沿 $p arrow.r p_1 + p_2$ 的位移不改变分布；限制在两两不交可测族上的部分投影后相互独立，由此得到独立染色与稀疏化。多时隙标记的簇散粒噪声满足 Campbell 一阶矩与 Laplace 泛函的分解。Palm 演算给出约化 Slivnyak–Mecke 恒等式 $integral integral g(x, N - delta_x) dif N dif P = integral integral g(x, N) dif P dif Lambda$，Slivnyak 刻画则断言随机测度为泊松当且仅当它几乎必然取整数值且 Palm 核为原分布加 Dirac 质量。

伪度量空间中，站点集 $S$ 内 $x$ 的闭 Voronoi 胞腔是 $V_S(x) = lr(\{ y | forall z in S, d(y, x) <= d(y, z) \})$；$y in V_S(x)$ 当且仅当开球 $B(y, d(y, x))$ 不含 $S$ 的点。$S$ 非空有限，或 $X$ 正常且 $S$ 非空闭时，这些胞腔覆盖 $X$；相异两点构成 Delaunay 对，当且仅当存在到二者等距的 $c$ 使 $B(c, d(c, x))$ 不含 $S$ 的点。在实内积空间中，胞腔是 $x$ 对各站点平分半空间之交，因而是凸集。平面泊松直线过程用法向式 $ell(phi, p) = lr(\{ (x, y) | x sin phi + y cos phi = p \})$ 参数化，强度为 $F(phi) dif phi dif p$；倾角 $alpha$、长 $h$ 的线段被方向 $phi in (alpha, pi)$ 的直线击中的强度宽度是 $h sin(phi - alpha) / sin alpha$。

#theorem[圆盘内的点距分布][设 $x$ 在半径 $R$ 的圆盘上均匀分布。则 $norm(x - c)^2 / R^2$ 服从 $[0, 1]$ 上的均匀分布，即 $norm(x - c)$ 在 $(0, R)$ 上的密度为 $2 r / R^2$；$K$ 个独立点到圆心距离的第 $k$ 个顺序统计量的密度为 $frac(K!, k! (K - 1 - k)!) (2 r / R^2) (r^2 / R^2)^k (1 - r^2 / R^2)^(K - 1 - k)$；两个独立均匀点的距离 $r in (0, 2 R)$ 的密度为 $frac(4 r, pi R^2) (arccos(r / (2 R)) - (r / (2 R)) sqrt(1 - r^2 / (4 R^2)))$。]

密度由极坐标面积元与弦长几何给出，到圆盘外定点的距离密度则由余弦定理给出。

几何图由嵌入 $Psi$ 与阈值 $r > 0$ 决定：相异顶点相邻当且仅当 $d(Psi(u), Psi(v)) <= r$；长为 $k$ 的途径两端距离不超过 $k r$，故图距离有度量下界。星图 $K_(1,6)$ 不是单位圆盘图。若采样测度绝对连续于 Haar 测度，则独立样本的两两距离几乎必然互异。

#theorem[随机几何图的度分布][设 $V$ 有限，$n = |V|$，顶点位置按概率测度 $nu$ 独立同分布。给定一个顶点的位置 $x$，其余顶点中与它相邻的个数服从参数为 $n - 1$ 与 $a(x, ell) = nu(overline(B)(x, ell))$ 的二项分布；度的期望为 $(n - 1) p(ell)$，期望边数为 $binom(n, 2) p(ell)$，其中 $p(ell) = integral a(x, ell) dif nu(x)$。若 $nu$ 是 $[-1/2, 1/2]^2$ 上的均匀测度，则 $1/6 p(ell) <= a(x, ell) <= 6 p(ell)$，且当 $0 <= ell <= 1/2$ 时 $(1 - 2 ell)^2 pi ell^2 <= p(ell) <= (1 - ell / 6) pi ell^2$。]

条件于一个顶点的位置后，其余顶点独立地落入闭球，命中计数即二项分布；$p(ell)$ 的界由圆盘面积的内外估计积分得到，最小度的集中由 Chernoff 界与联合界给出。

随机连接模型把阈值换为连接函数 $g$：给定顶点位置，相异顶点以概率 $g(d(x_u, x_v))$ 独立相邻，无条件律是位置分布与该条件核的复合，边际边概率为平均边概率 $integral g(d(x, y)) dif (nu times nu)(x, y)$。若两样本距离的分布有密度 $f$ 且支在 $[0, D]$，则它化为 $integral_0^D f(r) g(r) dif r$；$[0, 1]$ 上两均匀点的距离密度是 $2 (1 - r)$，阈值为 $1/2$ 时得 $3/4$。非齐次独立边模型在常数边概率下退化为二项随机图，在距离阈值的指示函数下退化为几何图上的 Dirac 质量。最后，$k$-簇子图是所在连通分支基数至少为 $k$ 的顶点诱导的子图，它连通当且仅当原图恰有一个这样的分支；环面上强度为 $n$ 的泊松随机几何图的 $k$-簇子图的连通性被表述为一个阈值猜想，阈值由 $n op("vol")(B_d) r_n^d$ 与满足 $w_n -> infinity$、$w_n / op("log") op("log") n -> 0$ 的序列的比较给出。

== 泊松随机测度的矩公式、簇过程与几何渗流

设 $(Omega, cal(F), P)$ 为概率空间，$X$ 为可测空间，$cal(M)(X)$ 为 $X$ 上测度的空间，赋予使积分映射可测的最弱 $sigma$-代数。可测映射 $N : Omega -> cal(M)(X)$ 称为随机测度；若几乎必然有 $N(omega)$ 取整数值，则称 $N$ 为点过程。若对任意两两不交的可测集 $A_1, dots, A_k$，随机变量 $N(A_i)$ 相互独立，且 $N(A_i)$ 服从参数为 $Lambda(A_i)$ 的泊松分布，则称 $N$ 是强度为 $Lambda$ 的泊松随机测度。

#definition[空概率与球形接触分布][
随机测度 $N$ 在可测集 $A$ 上的空概率是 $P lr(\{ omega | N(omega)(A) = 0 \})$。在伪度量空间上，$N$ 在点 $x$、半径 $r$ 处的球形接触分布是 $P lr(\{ omega | N(omega)(bar(B)(x, r)) != 0 \})$。给定取值于测度的核 $kappa$，空空间 $J$-函数是约化 Palm 分布 $kappa(x)$ 与无条件分布在闭球 $bar(B)(x, r)$ 上空概率之比。
]

同分布的随机测度具有相同的空概率、球形接触分布与 $J$-函数。泊松随机测度的空概率等于 $exp(-Lambda(A))$，其均值测度等于 $Lambda$。Campbell 定理给出 $bb(E) integral f dif N = integral f dif Lambda$，对非负可测函数与 $Lambda$-可积的实值函数均成立，且不需要 $Lambda$ 的 $sigma$-有限性；在此一般性下，强度相同的两个泊松随机测度在 $cal(M)(X)$ 上诱导相同的分布律。在有限维实内积空间上，强度为 $lambda$ 倍体积测度的泊松随机测度满足 $H(x, r) = 1 - exp(-lambda v_d r^d)$，其常值核下的 $J$-函数在空概率为正处恒为 $1$；若强度 $sigma$-有限且无原子，则几乎必然每个单点的质量至多为 $1$。

#theorem[Slivnyak–Mecke 刻画][
设 $Lambda$ 为 $sigma$-有限测度，$N$ 为概率空间上的可测随机测度。则 $N$ 是强度为 $Lambda$ 的泊松随机测度，当且仅当对任意联合可测函数 $g : X times cal(M)(X) -> lr([0, infinity])$ 都有
$ bb(E) integral g(x, N) dif N = integral bb(E) lr([ g(x, N + delta_x) ]) dif Lambda(x) $.
]
#proof[正向由泊松律的独立增量性及无穷乘积分解得到；反向对 $g$ 取指示函数并求解 Laplace 泛函所满足的积分方程，其解唯一。]

对乘积测度应用同一恒等式，可得泊松线性泛函 $I_f = integral f dif N$ 的二阶矩公式：当 $f, g in L^1(Lambda) inter L^2(Lambda)$ 时，$I_f in L^2(P)$，且
$ op("Cov")(I_f, I_g) = integral f g dif Lambda, quad op("Var")(I_f) = integral f^2 dif Lambda. $

#theorem[多元阶乘矩公式][
设 $Lambda$ 为 $sigma$-有限的无原子测度，$X$ 的对角线可测，$N$ 为强度 $Lambda$ 的泊松随机测度。对 $q$ 元非负可测函数 $f$，令
$ M_q(N, f) = integral_(x_1) integral_(x_2 in.not lr(\{ x_1 \})) dots integral_(x_q in.not lr(\{ x_1, dots, x_(q-1) \})) f(x_1, dots, x_q) dif N(x_q) dots dif N(x_1), $
即逐层限制在已选点之补集上的 $q$ 重互异元组积分。则 $bb(E) lr([M_q(N, f)])$ 等于 $f$ 关于 $Lambda$ 的 $q$ 重乘积测度的积分；对可积的实值 $f$，分正负部分后同一等式仍成立。
]
#proof[反复应用 Mecke 恒等式，每插入一点便从积分域中去掉该点；无原子性保证对角线上的贡献为零。]

#definition[Neyman–Scott 簇过程][
设 $E$ 为可测加法群，$Lambda_p$ 为母点强度，$nu_d$ 为总质量有限的子代强度。母–簇强度是 $E times cal(M)(E)$ 上的测度 $Lambda_p times.o cal(P)(nu_d)$，其中 $cal(P)(nu_d)$ 是强度为 $nu_d$ 的泊松律。若 $M$ 是以此为强度的泊松随机测度，则 Neyman–Scott 簇过程由 $Phi(omega)(A) = integral mu lr(\{ y | x + y in A \}) dif M(omega)(x, mu)$ 给出；把每个子代点与其母点配对，即得 $E times E$ 上的带标记簇过程。
]

簇过程的一阶矩满足 Campbell 恒等式：可测集 $A$ 中簇点数的期望为 $integral nu_d(lr(\{ y | x + y in A \})) dif Lambda_p(x)$。在母点强度为 $lambda$ 倍体积测度的平稳情形，这一期望等于 $lambda nu_d(E)$ 与 $A$ 的体积之积，且过程几乎必然局部有限；带标记过程在第一坐标上的投影逐点恢复无标记过程。

#theorem[平稳簇 Boolean 模型的容量泛函][
设 $E$ 为有限维实内积空间，母点强度为 $lambda$ 倍体积测度，子代强度 $nu_d$ 总质量有限，$K_0$ 为紧颗粒。记 $H_x = lr(\{ y | (x + y) + K_0 inter K != emptyset \})$。则命中紧集 $K$ 的 Choquet 容量泛函为
$ T(K) = 1 - exp lr((- lambda integral_E (1 - exp(- nu_d(H_x))) dif x) ) $。
它关于 $K$ 的包含关系单调，且不超过强度匹配的独立泊松 Boolean 模型的容量泛函；颗粒为闭球时，$H_x$ 可写成 $K$ 与球的闵可夫斯基和的平移。
]
#proof[位于 $x$ 的簇不命中 $K$ 的概率是 $exp(-nu_d(H_x))$，对母点用空概率公式即得；比较不等式由被积函数的逐点估计得到。]

#theorem[Gilbert 渗流的亚临界消失][
设 $v_d$ 为 $d$ 维单位闭球的体积，$theta_d(z, r)$ 为强度 $z$、连接半径 $r$ 的齐次泊松–Gilbert 图中含原点的簇为无限集的概率，$z_c(d)$ 为 $r = 1$ 时的临界强度。则对任意 $n$ 有 $theta_d(z, r) <= (z r^d v_d)^(n+1)$；特别地，$z r^d v_d < 1$ 时 $theta_d(z, r) = 0$，从而 $v_d^(-1) <= z_c(d)$ 且 $z_c(d) > 0$。
]
#proof[从 $bar(B)(0, r)$ 出发的 $n$ 步自回避链的期望条数不超过 $(z r^d v_d)^(n+1)$；由 König 引理，无限簇蕴含任意长的自回避链，令 $n -> infinity$ 即得。]

渗流概率在平移下不变，并满足 $theta_d(z, r) = theta_d(z r^d, 1)$；在亚临界区域，由 Slivnyak–Mecke 公式可得自有界 Borel 集出发到达远边界的概率随距离衰减。Laguerre 镶嵌由幂距离 $norm(y - p_1)^2 + p_2$ 给出：点 $p$ 的闭胞腔是 $S$ 中各点幂距离均不小于 $p$ 的点集，故为闭半空间之交，从而是凸集；该构造在仿射变换下不变，并可由空球排除区域与锥覆盖给出体积界。

在单位立方体 $[0, 1]^d$ 上，均匀测度是体积为 $1$ 的概率测度。$n$ 个点的最短闭合回路长度对点的重标号不变，删点不增，插入一点所增长度不超过该点到其余点中最近邻距离的两倍，并且关于上确界度量为 $2n$-Lipschitz。在平面上，把 $[0, 1]^2$ 切成条带并蛇形穿行，可得任意 $n$ 个点的闭合回路长度不超过 $4 sqrt(n) + 5$；对矩形上独立均匀的 $n$ 个点，最近点唯一这一性质失效的概率不超过 $6/n$。

== 泊松线过程与停时集

设 $X$ 为可测空间，记 $cal(M)(X)$ 为 $X$ 上测度的全体。对可测集 $K subset X$，限制映射 $nu mapsto nu|_K$ 在 $cal(M)(X)$ 上拉回一个 $sigma$-代数，记作 $cal(F)_K$，即使限制映射可测的最小的 $sigma$-代数。停时集正是这一族 $sigma$-代数的停时类比：$cal(F)_K$ 只记录测度在 $K$ 上的行为。

#definition[停时集][设 $cal(C)$ 是由 $X$ 的可测子集构成的可数族，$W$ 把每个测度 $nu$ 映为 $cal(C)$ 中的一个集合。若对每个 $K in cal(C)$，事件 $lr(\{ nu | W(nu) = K \})$ 都属于 $cal(F)_K$，则称 $W$ 为取值于 $cal(C)$ 的停时集。]

常值闭球 $nu mapsto overline(B)(0, R)$ 是最简单的紧停时集。更一般地，给定一列半径与阈值 $c$，取使闭球的测度首次达到 $c$ 的指标，也可得到停时集的例子。构造中反复使用的技术工具是二进逼近：尺度为 $2^(-n)$ 的闭二进立方体的有限并构成可数族，用它们从外部逼近集合便得到随尺度加密的 $sigma$-代数族，可测性与停止性质借此化归到有限并的情形。

#theorem[Zuyev 强马尔可夫性质][设 $Phi$ 是 $bb(R)^d$ 上的泊松随机测度，$W$ 为其紧停时集。则在 $W$ 处停止后，过程仍具有泊松随机测度的强马尔可夫性质，即停止后的测度仍按原强度测度服从泊松随机测度，并且与停止前所获得的信息独立。]
#proof[关键是证明事件 $lr(\{ nu | W(nu) = K \})$ 关于限制 $sigma$-代数 $cal(F)_K$ 可测，从而可对停时集作可数分解。借助闭二进立方体的外逼近把问题化归到有限并，再用泊松随机测度在不相交区域上的独立性取极限即得。]

该性质对带标记的空间同样成立，包括柱面扩张与局部有限的情形。

下面转向平面上的直线。用单位向量 $u(theta) = (cos theta, sin theta)$ 表示法向，直线由法向角与偏移两个参数确定。

#definition[法向偏移参数化与弦长][对 $theta, r in bb(R)$，令
$ gamma_(theta, r)(v) = r u(theta) + v (-sin theta, cos theta), quad v in bb(R). $
记 $L(theta, r) = lr(\{ x in bb(R)^2 | chevron.l u(theta), x chevron.r = r \})$，并称 $ell_S(theta, r) = lambda_1 (gamma_(theta, r)^(-1)(S))$ 为直线 $L(theta, r)$ 落在集合 $S$ 中的弦长，其值在 $[0, infinity]$ 中。]

对每个 $theta, r$，映射 $v mapsto gamma_(theta, r)(v)$ 是 $bb(R)$ 到 $bb(R)^2$ 的等距嵌入，这是由于 $u(theta)$ 与其正交向量构成标准正交基；标架 $(r, v) mapsto gamma_(theta, r)(v)$ 保持平面 Lebesgue 测度，是平面上的线性换元。由等距性，对任意 $S subset bb(R)^2$ 还有 $ell_S(theta, r) = cal(H)^1 (L(theta, r) inter S)$。

#theorem[平面 Cauchy–Crofton 恒等式][对任意 Borel 集 $S subset bb(R)^2$，
$ integral_0^(2 pi) integral_0^infinity ell_S(theta, r) dif r dif theta = pi lambda_2(S). $
若 $S$ 的面积有限，则两边皆为有限实数，恒等式在实数意义下成立。]
#proof[对示性函数用标架的保测度性作换元，再经单调逼近推广到任意 Borel 集。]

#example[闭圆盘][对半径 $R$ 的闭圆盘，水平直线在偏移 $r in [0, R]$ 处的弦长为 $2 sqrt(R^2 - r^2)$，从而
$ integral_0^(2 pi) integral_0^infinity ell_(overline(B)(0, R))(theta, r) dif r dif theta = pi^2 R^2. $]

#definition[齐次平面泊松线过程][令 $cal(D) = lr(\{ (theta, r) | 0 <= theta < 2 pi, r > 0 \})$。强度为 $lambda_L$ 的齐次平面泊松线过程，是指 $cal(D)$ 上的泊松随机测度，其强度测度为 $lambda_L$ 乘以平面 Lebesgue 测度在 $cal(D)$ 上的限制。每个原子 $(theta, r)$ 对应一条直线 $L(theta, r)$。]

以此线过程为随机强度的泊松点过程称为泊松线 Cox 过程；齐次情形与独立标记情形分别在 $bb(R)^2$ 与 $bb(R)^2 times M$ 上考虑，其中标记空间 $M$ 上的强度测度与线过程独立。

Cauchy–Crofton 恒等式表明：把一条直线的两个参数按 Lebesgue 测度平均，其落在 $S$ 中的弦长恰好还原 $S$ 的面积，这正是线 Cox 过程与齐次泊松点过程相区别的几何来源。

== 随机矩阵群与随机积分

设 $S$ 为有限指标集，$"GL"_S (bb(R))$ 为以 $S$ 为指标的实可逆矩阵群。
#definition[随机群与仿射群][可逆矩阵 $A$ 称为行随机的，若其每行元素之和为 $1$，等价地 $A$ 右乘全 $1$ 列向量后保持该向量不变。行随机矩阵全体构成子群 $S(S, bb(R))$，称为随机群；行和与列和均为 $1$ 的可逆矩阵构成广义双随机群 $Omega^1 (S, bb(R))$，它是随机群的子群。又记 $"Aff"_n (bb(R))$ 为保持最后一个坐标为 $1$ 的 $(n+1) times (n+1)$ 可逆矩阵所成的实仿射群。]

#theorem[闭子群、李代数与 Poole 同构][随机群、广义双随机群与实仿射群都是相应可逆矩阵群中的闭子群。设 $Q$ 为实矩阵，则对一切 $t in bb(R)$ 都有 $exp(t Q) in S(S, bb(R))$ 当且仅当 $Q$ 的每行元素之和为 $0$；对广义双随机群，充要条件改为每行与每列元素之和都为 $0$。此外，由上三角幺幂基变换矩阵诱导的换位映射给出拓扑群同构 $S(n+1, bb(R)) tilde.eq "Aff"_n (bb(R))$。]

逐元素非负性在取逆时并不稳定：存在 $2 times 2$ 的行随机矩阵，其逆含有严格负的元素，因此广义双随机群是随机群的真子群。

现转向随机积分。设 $(Omega, cal(F), P)$ 为概率空间，$W$ 为关于滤子 $(cal(F)_t)_(t >= 0)$ 的布朗运动。固定有限时域 $T$，以 $lambda_T$ 记 $(0, T]$ 上的 Lebesgue 测度。区间示性函数在 $L^2 (lambda_T)$ 中张成稠密子空间，而布朗增量在 $L^2 (P)$ 中正交，故阶梯积分可唯一地延拓。
#theorem[确定性 Wiener 积分][存在唯一的实线性等距映射 $I_T : L^2 (lambda_T) -> L^2 (P)$，使得对 $a <= b$ 有 $I_T (bold(1)_((a, b])) = W_(min(b, T)) - W_(min(a, T))$。它保持内积，$bb(E)[I_T f] = 0$，$"Cov"(I_T f, I_T g) = lr(chevron.l f, g chevron.r)$，且 $I_T f$ 服从中心高斯分布 $cal(N)(0, norm(f)^2)$。]

于是 $I_T f$ 与 $I_T g$ 独立当且仅当 $f$ 与 $g$ 正交。把 $lambda_T$ 换成 $bb(R)$ 上的 Lebesgue 测度，同样的构造给出双侧布朗运动的 Wiener 积分；若两个双侧布朗运动相互独立，则相应积分相互独立，其和服从方差为 $norm(f)^2 + norm(g)^2$ 的中心高斯分布。初等可预测积分还满足路径逐点意义下与停时的交换、离散网格上的分部求和公式、连续时域的 Itô 等距，以及补偿平方过程为鞅等性质。
#lemma[指数矩与正交投影][设 $f in L^2 (lambda_T)$，$c, r in bb(R)$。指数泛函 $E_c (f) = exp(c I_T f - c^2 norm(f)^2 / 2)$ 满足 $bb(E)[E_c (f)] = 1$ 与 $bb(E)[E_c (f)^r] = exp((r^2 - r) c^2 norm(f)^2 / 2)$；若 $q > 0$，则 $norm(E_c (f))_(L^q) = exp((q - 1) c^2 norm(f)^2 / 2)$。若 $f$ 与 $g$ 正交，则在给定 $I_T f$ 的条件期望下，$E_c (f + g)$ 化为 $E_c (g)$。]

高斯性还给出 $norm(I_T f)_(L^q) = m_q norm(f)$，其中 $m_q$ 为标准正态分布 $q$ 阶绝对矩的 $q$ 次根；结合 Hölder 不等式即得指数泛函之差的 $L^q$ 稳定性估计。对光滑被积函数，积分满足均方意义下的分部积分公式；例如取阻尼核 $s mapsto exp(-theta (T - s))$（$theta != 0$），所得积分的方差为 $(1 - exp(-2 theta T)) / (2 theta)$。

设 $0 < H$，$K in (0, 1]$ 且 $1/2 < H K$，令 $W$ 为双分数布朗运动，其协方差为 $R^(H, K) (s, t) = 2^(-K) ((s^(2 H) + t^(2 H))^K - abs(t - s)^(2 H K))$。它可写成混合偏导核 $cal(K)_(H, K)$ 在矩形上的二重积分，其中 $cal(K)_(H, K)$ 是正则项 $alpha_(H, K) (u^(2 H) + v^(2 H))^(K - 2) (u v)^(2 H - 1)$ 与奇异项 $beta_(H, K) abs(u - v)^(2 H K - 2)$ 之和，在坐标轴与对角线上取 $0$，关于两个变量对称且为 $2 H K - 2$ 次正齐次。
#theorem[双分数 Wiener 积分][存在由 $J_T (bold(1)_((a, b])) = W_(min(b, T)) - W_(min(a, T))$ 唯一确定的连续线性算子 $J_T : L^2 (lambda_T) -> L^2 (P)$，其算子范数不超过 $sqrt(M_(H, K, T))$，其中 $M_(H, K, T) = (abs(alpha_(H, K)) 2^(K - 2) + 2 beta_(H, K)) T^(2 H K - 1) / (2 H K - 1)$。两个积分的协方差等于 $f(u) g(v) cal(K)_(H, K)(u, v)$ 在 $(0, T]^2$ 上的二重积分，且 $J_T f$ 服从以其 $L^2$ 范数平方为方差的中心高斯分布。]

核的严格正定性来自奇异部分的表示：对 $1/2 < alpha < 1$ 及非零的 $G in L^1 (bb(R)) inter L^2 (bb(R))$，二次型 $integral_(bb(R)) integral_(bb(R)) G(u) G(v) abs(u - v)^(2 alpha - 2) dif u dif v$ 有限且严格为正。

最后考虑跳过程。设 $N$ 为时空 $bb(R)_(>= 0) times Z$ 上、强度为 $lambda times nu$ 的滤子泊松随机测度，其中 $nu$ 为 $sigma$-有限测度。有限时域上的可预测能量测度由乘积测度限制到可预测 $sigma$-代数得到，初等可预测矩形 $((a, b] times A) times B$（$A in cal(F)_a$，$nu(B) < infinity$）的示性函数在相应 $L^2$ 空间中稠密。
#theorem[补偿泊松积分][存在由初等矩形上的补偿增量唯一确定的线性等距映射 $Phi_T : L^2 (mu_T) -> L^2 (P)$，并存在强适应、几乎必然右连续且有左极限的 $L^2$ 鞅过程 $Phi (H)$，在每个时刻与 $Phi_T$ 几乎必然相等。积分具有零均值、线性性与时域相容性，满足二阶矩等距 $bb(E) norm(Phi (H)_t)^2 = bb(E) integral_0^t integral_Z norm(H(s, omega, z))^2 dif nu(z) dif s$ 与 Doob $L^2$ 极大不等式，并具有强可预测的版本。]

向量值情形逐坐标构造：若每个坐标可积，则以各坐标的标量积分组成的向量定义欧氏空间值积分，它仍是鞅，并满足二阶矩等距与 Doob 极大不等式。对带参数的 Volterra 核 $G(t, s, omega)$，截断核 $bold(1)_(s <= t) G(t, s, omega)$ 在每个时刻可积；借助 $pi$-$lambda$ 论证与 Borel 选择，可取到全局强渐进可测的版本，使 $t mapsto integral_0^t G(t, s) dif W_s$ 及相应的补偿泊松版本均强渐进可测。

== 概率阶、凸序与随机偏微分方程

设 $E$ 为半赋范空间，$(Omega_n, mu_n)$ 为一列概率空间，$X_n : Omega_n -> E$ 为三角阵列。

#definition[渐近速率与随机阶][
对实数列 $(a_n)$ 与 $(b_n)$，若对任意 $epsilon > 0$ 最终有 $abs(a_n) <= epsilon abs(b_n)$，称 $a_n$ 相对 $b_n$ 渐近可忽略；若存在常数 $0 < c <= C$ 使最终有 $c abs(b_n) <= abs(a_n) <= C abs(b_n)$，则记 $a_n asymp b_n$。称阵列 $X$ 为 $o_p (a_n)$，若对任意 $epsilon > 0$，
$ mu_n lr(\{ omega | epsilon abs(a_n) < norm(X_n (omega)) \}) -> 0 $；
称其为 $O_p (a_n)$，若对任意 $epsilon > 0$ 存在 $M > 0$，使最终
$ mu_n lr(\{ omega | M abs(a_n) < norm(X_n (omega)) \}) <= epsilon $。
]

#theorem[随机阶的演算][
$o_p (a_n)$ 的阵列对加、减、数乘与取负封闭，且必为 $O_p (a_n)$；若 $X$ 为 $O_p (a_n)$ 且 $a_n$ 相对 $b_n$ 渐近可忽略，则 $X$ 为 $o_p (b_n)$；速率等价 $a_n asymp b_n$ 保持 $o_p$；半赋范环中两个 $O_p$ 阵列的乘积为 $O_p (a_n b_n)$；若 $bb(E)[norm(X_n)] = o(a_n)$，则 $X$ 为 $o_p (a_n)$。
]

在固定概率空间上，$o_p (1)$ 与依测度收敛到零等价。两点概率空间上的消失 Rademacher 序列同时为 $o_p (1)$ 与 $O_p (1)$，而常值序列为 $O_p (1)$ 但不是 $o_p (1)$。

转向凸序。设 $E$ 为 Borel 实 Banach 空间，$(mu_t)_(t in T)$ 为概率测度族。若对 $s <= t$ 及任意凸函数 $phi$ 有 $integral phi dif mu_s <= integral phi dif mu_t$，则称该族在凸序下递增。

#theorem[凸序递增族的马氏实现][
取值于 Borel 实 Banach 空间的任一鞅，其边缘分布族在凸序下递增。反之，设 $(kappa_n)$ 为一步膨胀核，$mu_0$ 为初始概率测度，则由二者生成的轨道测度的坐标过程是离散时间鞅，其边缘分布族在凸序下递增；更一般地，作用在具有限一阶矩的初始分布上的鞅转移族给出该测度族的 Kellerer 马氏实现。
]

伸缩与时间反演给出具体例子：若 $nu$ 中心化且具有限一阶矩，$phi$ 非负单调，则 $t |-> nu_(phi(t))$ 在凸序下递增，其中 $nu_c$ 为 $nu$ 在伸缩 $x |-> c x$ 下的推前；族 $t |-> nu_(t phi(1/t))$（$t > 0$）亦然。

对具有 Lebesgue 密度 $f$ 的边缘分布，看涨价格变换为 $ C_f (K) = integral (x - K)^+ f(x) dif x $。Breeden–Litzenberger 恒等式给出 $ C_f ' (K) = - integral_K^infinity f(x) dif x $，以及当 $f$ 在 $K$ 处连续时 $ C_f '' (K) = f(K) $。沿凸序递增族，到期方向的切片单调，执行价方向的切片为凸函数。

#theorem[Dupire 前向方程与局部波动率][
设 $C(t, K)$ 为看涨价格曲面，在区域 $D subset bb(R)^2$ 上对到期时间可微、对执行价二阶可微，且 $partial_K^2 C(t, K) != 0$。则在 $D$ 上存在唯一的波动率平方曲面满足 Dupire 前向方程，它由
$ sigma^2 (t, K) = frac(2 partial_t C(t, K), partial_K^2 C(t, K)) $
给出。对密度族 $f(t, x)$，其中的条件化为 $partial_K^2 C(t, K) = f(t, K) != 0$ 与 $t |-> C(t, K)$ 可微。
]

无限维随机积分建立在 $Q$-Wiener 过程之上。设 $U$ 与 $H$ 为实 Hilbert 空间，$Q$ 为 $U$ 上的对称非负有界算子。对滤过的 $Q$-Wiener 过程 $W$ 与任意 Hilbert 基 $(b_i)$，有 $ bb(E)[norm(W_t - W_s)^2] = (t - s) sum_i chevron.l Q b_i, b_i chevron.r $；而在无限维完备 Hilbert 空间上不存在以恒等算子为协方差的滤过 Wiener 过程，这是柱状白噪声的障碍；若 $chevron.l Q u, u chevron.r = norm(G^* u)^2$，则对简单可预测阶梯被积过程，初等随机积分满足 Itô 等距；线性推前 $B W$ 则是以 $B Q B^*$ 为协方差的 Wiener 过程。

#theorem[无限维 Ornstein–Uhlenbeck 协方差][
设 $(T(t))_(t >= 0)$ 为实 Hilbert 空间 $H$ 上指数稳定的强连续半群，增长界为 $(gamma, M)$，$R$ 为有界算子。有限时域协方差算子满足余圈恒等式 $Q_(s + t) = Q_s + S(s) Q_t S(s)^*$（$S(t) = T(t)^*$），且当 $R$ 为正算子时在 Loewner 序下随时间递增；平稳协方差 $Q_infinity$ 满足 $S(t) Q_infinity S(t)^* + Q_t = Q_infinity$，且 $ norm(Q_infinity - Q_t) <= frac(M^2 norm(R), 2 gamma) e^(- 2 gamma t) $。弱代数 Lyapunov 方程在生成元的定义域上存在解，而以 $Q_infinity$ 为协方差的中心化 Gauss 测度在 Ornstein–Uhlenbeck 转移步下不变。
]

协方差算子的迹类性由噪声算子的 Hilbert–Schmidt 能量刻画。有限维情形中，一般（可非对称）漂移的 Lyapunov 方程 $L S + S L^top = Q$ 在 $L + L^top$ 正定时有唯一解；离散时间的 Stein 方程 $S - G S G^* = Q$ 在 $norm(G^n) <= C r^n$（$0 <= r < 1$）时有唯一解 $S = sum_k G^k Q (G^k)^*$。标量模态下，$norm(g) != 1$ 时 $n$ 步方差为几何和，平稳极限为 $sigma^2 / (1 - norm(g)^2)$；$norm(g) = 1$ 时方差线性发散而方程无解。

设 $(b_k)$ 为 Hilbert 基，$lambda_k >= 0$，热半群由谱乘子 $e^(- lambda_k t)$ 给出，Galerkin 投影 $P^N$ 投到前 $N$ 个模态。模态随机热卷积的方差为 $ v_k (t) = q_k (1 - e^(- 2 lambda_k t)) / (2 lambda_k) $，平稳值为 $q_k / (2 lambda_k)$。在柱状时空白噪声下，若 $c_1 (k + 1)^(2 alpha / d) <= lambda_k <= c_2 (k + 1)^(2 alpha / d)$，则模态方差可和当且仅当 $d < 2 alpha$，二阶随机热方程即 $alpha = 1$ 时仅一维可和；一维区间 $(0, ell)$ 上的 Dirichlet 谱 $lambda_k = pi^2 (k + 1)^2 / ell^2$ 给出精确的平稳迹 $sum_k v_k (infinity) = ell^2 / 12$。若 $sum_k q_k lambda_k^(theta - 1) < infinity$，则模态增量具有 $theta$ 阶的时间 Hölder 型估计，结合 Gauss 增量的偶次矩界即得 Kolmogorov 连续性。指数矩方面，条件期望界递推给出对所有时刻一致的界 $bb(E)[e^(Y_k)] <= max(1, bb(E)[e^(Y_0)]) e^(B / (1 - r))$（$0 <= r < 1$），而 $e^(mu norm(W)^2)$ 可积蕴含各偶次矩可积。

#theorem[温和半线性演化方程的适定性][
设 $X$ 为实 Banach 空间，$(S(t))_(t >= 0)$ 为强连续半群，漂移 $F$ 联合连续且关于状态 Lipschitz，$x_0 in X$，$z$ 为连续加性扰动。则温和半线性方程
$ u(t) = S(t) x_0 + integral_0^t S(t - s) F(s, u(s)) dif s + (z(t) - S(t) z(0)) $
存在唯一的全局连续解 $Phi_(S, F)(x_0, z)$，它由 Picard 迭代逐点收敛得到，并满足余圈律 $Phi_(S, F)(x_0, z)(r + t) = Phi_(S, F_r)(Phi_(S, F)(x_0, z)(r), tilde(z)_r)(t)$，其中 $F_r (s, x) = F(r + s, x)$，$tilde(z)_r (s) = z(r + s) - S(s) z(r)$。
]

在有限区间上，解对初值、漂移与扰动满足 Grönwall–Duhamel 型的定量 Lipschitz 稳定性。漂移为零或与状态无关时即为线性 Duhamel 解。超线性情形则有障碍：取 $X = bb(R)$、$S = id$、$F(t, x) = x^2$、$x_0 = 1$ 且 $z = 0$ 时不存在全局温和解。随机情形下，初值强可测、扰动适应且样本轨道连续时，解过程适应并满足任意指数 $p$ 的 $L^p$ 极大矩界。

若马氏核在二阶 Wasserstein 距离下以因子 $r < 1$ 压缩，则存在唯一的不变概率测度，唯一性不需要矩条件，且对 $C^1_q$ 观测量有几何遍历性；以速率 $gamma > 0$ 压缩的连续时间马氏半群则有指数遍历性与矩的继承。谱 Galerkin 截断方面，若线性部分满足 $chevron.l A w, w chevron.r <= - lambda norm(w)^2$ 且漂移单调，则截断方程的解之差同步收缩，前 $N$ 个模态张成的子空间对温和解不变，并由此得到耗散解的路径先验界。

== 随机过程：可测性、停时与高斯场

设 $Y$ 为开集可测的 Hausdorff 空间，$mu$ 为其上的有限测度，$s subset Y$ 为解析集。则 $s$ 对 $mu$ 零可测，且对任意 $epsilon > 0$ 存在紧集 $K subset s$ 使 $mu s <= mu K + epsilon$；在 $sigma$-有限测度下，$s$ 的外测度等于其紧子集测度的上确界。这是首达时可测性论证的基础。

#theorem[Dellacherie 的 Borel 首达定理][
设 $E$ 为 Polish 状态空间，$cal(F)$ 为 $bb(R)_(>= 0)$ 上右连续且关于有限测度 $P$ 完备的滤子，$X$ 为 $cal(F)$-适应、轨道处处右连续的 $E$-值过程，$B subset E$ 为 Borel 集。则首达时 $tau_B = inf { t >= 0 | X_t in B }$ 是 $cal(F)$-停时。
]
#proof[把事件 ${tau_B < t}$ 写成可数多个时刻的进入事件之并，用右连续性把每个进入事件化为解析集，再由零可测性与完备性补全。]

两个过程称为互为修正，若对每个指标 $t$ 有 $X_t = Y_t$ 几乎处处；若几乎处处的轨道完全相同，则称为不可区分。不可区分蕴含修正，指标集可数时二者等价。修正保持有限维分布、独立增量性与高斯性；在可分时间集上，轨道几乎处处连续或右连续的过程，其修正必不可区分。过程在 $t_0$ 处依测度连续，是指 $X_t$ 依测度收敛于 $X_(t_0)$。

#theorem[Doob 的联合可测修正定理][
设 $X : bb(R)^d -> Omega -> bb(R)$ 逐截面几乎处处可测且依测度连续，则 $X$ 有联合可测的修正。
]
#proof[紧集上的依测度连续性给出一致性，用二进格点舍入得到可数值可测逼近，再抽取几乎处处收敛的子列。]

随机时间 $tau$ 称为可料停时，若随机射线 $chevron.l tau, infinity chevron.r$ 属于可料 $sigma$-代数；若存在一列停时 $sigma_n$ 逐点递增、严格小于 $tau$ 并逐点收敛于 $tau$，则称 $tau$ 可宣布。每个可宣布的随机时间都是可料停时，因而是停时；可料停时对逐点取小与可数上确界封闭，在离散时间上可料性等同于先见性。开集的首达时在右连续滤子下是停时。

#theorem[可达与全不可达分解][
设 $P$ 为有限测度，$tau$ 为第二可数有底线性序上的停时。则存在可达停时 $tau_a$ 与全不可达停时 $tau_i$，使 $tau = min(tau_a, tau_i)$，且在 $tau_a < infinity$ 上 $tau_a != tau_i$。
]
#proof[用可数多个可料停时覆盖 $tau$ 的有限部分并作互不相交化，余下的部分即全不可达。]

若停时有连续单调补偿子且几乎必然不为零，则它与任何可宣布停时几乎处处不相等。

设 $T$ 为紧的第二可数局部紧空间，$f : Omega -> C(T, bb(R))$ 为连续轨道的实值高斯过程。由 Fernique 定理，存在 $C > 0$ 使 $integral exp(C norm(f(omega))^2) dif P < infinity$；特别地，$norm(f)$ 的任意有限次幂可积，均值函数与协方差函数分别连续。

独立同分布的中心化高斯过程作正交线性组合后仍与原过程同分布。设增广块核在 $T plus kappa$ 上为协方差核，记 $S^+$ 为观测协方差矩阵的 Moore–Penrose 伪逆，则广义 Schur 补 $k(x,x') - sum_(i j) c_i(x) (S^+)_(i j) c_j(x')$ 仍为协方差核，并给出以条件均值与该核为特征的连续指标高斯过程，它正是对有限个线性泛函作条件化所得的正则条件分布。

#theorem[Loève 定理][
设随机场 $Z$ 二阶可积、均值为常数、协方差平稳，即 $"cov"[Z_x, Z_y] = C(x - y)$。则 $Z$ 沿方向 $u$ 为 $kappa$ 次均方可微，当且仅当 $t |-> C(t u)$ 在 $0$ 处 $2 kappa$ 次可微。
]
#proof[将 $Z$ 嵌入 $L^2(P)$，由内积 $chevron.l Z_s, Z_t chevron.r = C(s - t) + m^2$ 把 Hilbert 空间值曲线的可微性化为协方差函数的可微性。]

由 Bochner 表示，这一条件又等价于谱测度下 $norm(omega)^(2 kappa)$ 可积；对高斯尺度混合协方差 $integral_0^infinity exp(-u norm(h)^2) g(u) dif u$，相应的光滑阶由 $u^kappa g(u)$ 在 $(0, infinity)$ 上的可积性决定。对零均值弱平稳场作空间卷积滤波 $(K * Z)(s) = integral K(s - u) Z(u) dif u$，$K in L^1$，则滤波结果仍二阶可积且均值为零，其协方差由频响 $hat(K)(xi) = integral exp(i chevron.l xi, v chevron.r) K(v) dif v$ 的模平方调制谱密度。

特别地，若二元零均值弱平稳场的谱密度 $f(xi)$ 逐点半正定且 $f_(1 1)(xi) > 0$，则任意线性预测的均方误差不小于 $integral (f_(0 0)(xi) - norm(f_(0 1)(xi))^2 / f_(1 1)(xi)) dif xi$，且当 $hat(K)(xi) = f_(0 1)(xi) / f_(1 1)(xi)$ 几乎处处成立时取等号。

分数布朗运动的协方差核为 $R_H(s,t) = frac(1,2)(s^(2H) + t^(2H) - abs(t - s)^(2H))$。当 $0 < H <= 1$ 时 $R_H$ 是正半定协方差核，$H = 1/2$ 时退化为 $min(s,t)$。以它为协方差的中心化高斯过程具有平稳高斯增量，其方差为 $abs(t-s)^(2H)$，有处处连续、局部 Hölder 的修正，并在 $0 < H < 1$ 时满足强局部非确定性。双侧分数布朗运动与双分数布朗运动 $2^(-K)((s^(2H) + t^(2H))^K - abs(t-s)^(2 H K))$ 的协方差核在相应参数范围内同样正半定。对 $0 < delta < H$，$[0,1]$ 上 Hölder 半范数 $N_delta(X)$ 的任意有限次矩可积，且存在 $C > 0$ 使 $P(N_delta(X) <= x) >= exp(-C/x)$，$0 < x <= 1$。

#theorem[Kahane 的图维数定理][
设 $0 < H <= 1$，$X$ 为 $m$ 维分数布朗运动，$0 <= a < b$。则几乎处处 $op("dim")_H lr(\{ (t, X_t) | t in [a, b] \}) = min(1/H, m + 1 - m H)$。
]
#proof[上界由局部 Hölder 正则性与 Besicovitch–Ursell 型图覆盖给出，下界由图上 Riesz 能量积分的有限性得到。]

当 $0 < H < 1/2$ 时，再生核 Hilbert 空间实现为支集在 $[0,1]$ 内的分数阶 Sobolev 空间，区间示性函数在其中稠密，且 $norm(1_([0,t]) - 1_([0,s]))^2 = abs(t-s)^(2H)$；在 $0$ 处为零的 $alpha$-Hölder 函数（$H + 1/2 < alpha <= 1$）嵌入其中。

#theorem[Cameron–Martin 平移公式][
设 $0 < H < 1/2$，$u$ 属于分数布朗运动的 Cameron–Martin 空间，$h_u(t) = chevron.l u, 1_([0,t]) chevron.r$，$Z_u$ 为对应的 Paley–Wiener 随机积分。则对任意可测路径事件 $A$，
$ P(X + h_u in A) = integral_A exp(Z_u - norm(u)^2 / 2) dif P $
]

独立系数、一阶矩一致有界且具有非平凡反集中性的随机幂级数，其收敛半径几乎处处为 $1$，单位圆几乎处处为它的自然边界。
#context metadata(counter(page).get().first()) <pages>
