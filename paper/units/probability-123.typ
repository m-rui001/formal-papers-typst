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
