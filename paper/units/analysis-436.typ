== 射影联合谱、谱的 Lebesgue 分解与 Neumann 谱

设 $R$ 为含单位元的 $bb(C)$-代数，$A = (A_i)_(i in I)$ 是 $R$ 中由有限指标集 $I$ 标号的一族元素。

#definition[射影联合谱][
系数向量 $c = (c_i)_(i in I)$ 属于 $A$ 的射影联合谱 $sigma(A)$，若 $sum_(i in I) c_i A_i$ 在 $R$ 中不可逆。
]

在非平凡代数中零向量总属于 $sigma(A)$；重新编号把联合谱变成原集合的原像，代数同构保持联合谱，域上的联合谱对数乘封闭。伴随族 $(A_i^*)$ 的联合谱是 $sigma(A)$ 逐坐标取共轭的原像，故自伴族的联合谱在逐坐标共轭下不变。设 $H$ 为复 Hilbert 空间，$U$ 为 $H$ 上的酉算子，则 $T mapsto U^* T U$ 是 $cal(B)(H)$ 的代数自同构，保持任意有限算子族的联合谱；若 $U$ 为反酉算子，该共轭把联合谱变为逐坐标共轭的原像，因而保持自伴算子族的联合谱。

在有限维复 Hilbert 空间上，正交投影按值域的包含关系成格，$P or Q$、$P and Q$ 分别是到 $P H + Q H$、$P H inter Q H$ 的正交投影。秩满足模等式 $op("rank")(P or Q) + op("rank")(P and Q) = op("rank") P + op("rank") Q$；每个投影是 $op("rank") P$ 个两两正交的秩一投影之和。

#theorem[正交投影的联合谱][
设 $P, Q$ 是非平凡有限维复 Hilbert 空间上的正交投影。$P + Q$ 可逆当且仅当 $P or Q = 1$，$P - Q$ 可逆当且仅当 $P or Q = 1$ 且 $P and Q = 0$。二元组 $(P, Q)$ 的联合谱由条件 $P = 1$、$Q = 1$、$P or Q = 1$ 以及（在 $P or Q = 1$ 时）$P and Q = 0$ 完全决定。
]

#proof[
把 $H$ 按 $P H$ 与 $Q H$ 的和、交及其正交补分解，逐块判断 $c_1 P + c_2 Q$ 的核，即可读出不可逆的系数对。
]

对有限族正交投影，其和可逆当且仅当格上确界为 $1$；上确界不为 $1$ 时联合谱是整个系数空间。例如 $bb(C)^3$ 中两条不张成全空间的直线上的投影，其联合谱即为全空间。

设 $P$ 是 $H$ 上的 Borel 投影值测度，对角标量测度为 $mu_psi(B) = norm(P(B) psi)^2$。则 $P(B) psi = 0$ 当且仅当 $mu_psi(B) = 0$，$P(B) psi = psi$ 当且仅当 $mu_psi$ 在 $B$ 的补上为零，$mu_(P(B) psi)$ 是 $mu_psi$ 在 $B$ 上的限制。

#definition[谱子空间][
设 $P$ 是实直线上的 Borel 投影值测度。向量 $psi$ 属于连续子空间 $cal(H)_c(P)$，若对每个 $x in bb(R)$ 有 $mu_psi({x}) = 0$；属于纯点子空间 $cal(H)_"pp"(P)$，若 $mu_psi$ 在其原子集之外为零；属于绝对连续子空间 $cal(H)_"ac"(P)$，若 $mu_psi$ 关于 Lebesgue 测度绝对连续；属于奇异子空间 $cal(H)_s(P)$，若 $mu_psi$ 与 Lebesgue 测度互奇异。奇异连续子空间为 $cal(H)_"sc"(P) = cal(H)_c(P) inter cal(H)_s(P)$。
]

#theorem[谱的 Lebesgue 分解][
$H = cal(H)_"ac"(P) plus.o cal(H)_"sc"(P) plus.o cal(H)_"pp"(P)$，三个子空间闭且两两正交。到它们的正交投影之和为恒等算子，且每个都与任意谱投影 $P(B)$ 交换，因而每个谱投影都保持这三个子空间不变。对每个 $psi$ 有 $mu_psi = mu_(P_"ac" psi) + mu_(P_"sc" psi) + mu_(P_"pp" psi)$，三部分依次绝对连续、无原子的奇异、纯原子；这样的分解唯一。
]

#proof[
每个对角测度的原子集可数，故纯点子空间是各单点谱投影值域的闭线性张成，并与连续子空间互为正交补；再对绝对连续与奇异部分作 Lebesgue 分解，唯一性由测度分解的唯一性得到。
]

有界自伴算子 $T$ 的实谱测度由其复谱测度沿取实部映射推前得到，单点谱投影 $P({mu})$ 的值域恰为特征空间 $op("ker")(T - mu)$，纯点子空间是全部实特征空间的闭线性张成。实连续函数演算由谱积分唯一确定并保持范数；对实与复两种数域，同样的构造给出谱对角测度与谱投影，并满足乘法与补集公式。点质量投影值测度在任意集合上纯原子，而 $L^2(bb(R))$ 上按示性函数相乘的投影值测度处处纯绝对连续。

作为对照，设 $V$ 是 $ell^2(bb(Z); bb(C))$ 上具有 $p$-周期有界实势的离散 Schrödinger 算子。其纯点子空间平凡：每个对角谱测度无原子，且对一切 $E in bb(R)$ 有 $op("ker")(H_V - E) = 0$。Floquet 判别式是 $p$ 次首一多项式，并在势的平移下不变，故带边有限；单值矩阵在 $bb(C) without bb(R)$ 上有唯一收缩特征值。

设 $Omega subset bb(R)^n$ 为开集，$W^(1,2)(Omega)$ 为其 Sobolev 空间。

#definition[变分 Neumann 特征值][
$mu_k(Omega) = inf_(op("dim") W = k + 1) sup_(u in W, u != 0) frac(norm(nabla u)_(L^2(Omega))^2, norm(u)_(L^2(Omega))^2)$，其中 $W$ 取遍 $W^(1,2)(Omega)$ 的 $(k+1)$ 维子空间。计数函数 $N_Omega(lambda)$ 是移位二次型 $u mapsto norm(nabla u)^2 - lambda norm(u)^2$ 的负惯性指数。
]

若 $Omega$ 非空且嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧，则 $L^2(Omega)$ 有由 Neumann 特征函数组成的标准正交基，特征值单调趋于无穷，体积有限时 $mu_0(Omega) = 0$。此时 $N_Omega(lambda) = \#{k : mu_k(Omega) < lambda}$ 有限且单调，并且 $mu_k(Omega) < lambda <=> k + 1 <= N_Omega(lambda)$；换成非严格不等式即得非严格计数函数。

#theorem[Neumann 谱的界][
设 $Omega$ 是 $bb(R)^n$ 中非空有界开集，嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧。记半经典常数 $L_(gamma, n) = frac(Gamma(gamma + 1), (4 pi)^(n / 2) Gamma(gamma + 1 + n / 2))$，则对每个 $lambda >= 0$ 有 $L_(1, n) abs(Omega) lambda^(1 + n / 2) <= sum_(mu_k(Omega) < lambda) (lambda - mu_k(Omega))$，且存在只依赖 $n$ 的常数 $C_n$ 使 $mu_k(Omega) <= C_n (k / abs(Omega))^(2 / n)$。若 $Omega$ 有界凸，则 $frac(pi^2, op("diam")(Omega)^2) <= mu_1(Omega)$；若 $Omega_1 subset Omega_2$ 均为非空有界凸开集，则 $mu_k(Omega_2) <= 92^2 n^2 mu_k(Omega_1)$。
]

#proof[
变分刻画把各不等式化为有限维测试子空间上的 Rayleigh 商比较；紧嵌入给出特征基与计数函数的谱解释，Riesz 均值下界再由 Aizenman–Lieb 单调性传递到高阶。
]

Pólya 猜想断言 $N_Omega^(<=)(lambda) >= L_(0, n) abs(Omega) lambda^(n / 2)$；在平面上它化为 $abs(Omega) lambda / (4 pi) <= N_Omega^(<=)(lambda)$，并等价于 $mu_l(Omega) <= 4 pi l / abs(Omega)$。有界凸开集与有界 Lipschitz 区域都满足紧嵌入。特征值在刚体等距下不变，缩放满足 $mu_k(a Omega) = mu_k(Omega) / a^2$，有限覆盖给出计数函数的次可加性，乘积域上 $N_(Omega_1 times Omega_2)(lambda) = \#{(i, j) : mu_i(Omega_1) + mu_j(Omega_2) < lambda}$。一维区间上 $mu_k((a, b)) = (k pi / (b - a))^2$，边长为 $ell$ 的正方形上前两个正特征值都是 $pi^2 / ell^2$。$C^1$ 微分同胚把 Neumann 型拉回为一致椭圆矩阵加权形式，其 Courant–Fischer 特征值与原特征值相同；不连通的开集上 $mu_1$ 为零。
