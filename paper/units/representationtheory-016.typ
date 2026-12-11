== 正自伴 Hopf 代数与正定函数

Zelevinsky 的正自伴 Hopf 代数把带正锥的分级整环、Mackey 理论与对称函数联系在一起。设 $P$ 为这样的代数：它由有限分级基集 $Omega_n$（$n >= 0$）、$Omega_0$ 中唯一的单位元、非负的乘法结构常数以及与之相容的余乘法组成。记 $cal(A)(P) = plus.big_(n >= 0) bb(Z) Omega_n$，并以 $e_omega$ 记 $union.big_n Omega_n$ 中的基元；元素 $x = sum_omega x_omega e_omega$ 称为正的，若所有系数 $x_omega >= 0$。

#definition[标准内积与伴随][基元 $e_omega$ 构成 $cal(A)(P)$ 的标准正交基，相应的对称正定双线性型记作 $lr(chevron.l x, y chevron.r)$。对每个 $y in cal(A)(P)$，伴随算子 $op("adj")(y)$ 由恒等式 $lr(chevron.l op("adj")(y)(x), z chevron.r) = lr(chevron.l x, y z chevron.r)$ 唯一确定。]

次数至少为 $1$ 且没有非平凡乘法分解的基元称为本原元；对本原元 $rho$，$op("adj")(e_rho)$ 是 $cal(A)(P)$ 上的导子。若 $S$ 是本原元集合的子集，称基元 $omega$ 支撑在 $S$ 上，若对每个 $rho in.not S$ 都有 $op("adj")(e_rho)(e_omega) = 0$。支撑不相交的元素具有张量型行为：若 $alpha$ 支撑在 $S$ 上而 $y$ 支撑在与 $S$ 不交的 $T$ 上，则 $op("adj")(e_alpha)(x y) = op("adj")(e_alpha)(x) y$，相应的内积亦逐因子分解；特别地，对本原元集合的任一划分，每个基元都可唯一地写成支撑分别落在两侧的基元之积。

固定一个本原元 $rho$，记 $m = deg rho$。纯 $rho$ 基元的次数都是 $m$ 的倍数，并且 $e_rho^2 = e_alpha + e_beta$ 可分裂为两个不同的纯 $rho$ 基元。选定一个有序分裂 $(alpha, beta)$ 即给出定向，由此得到两族生成元：初等生成元 $e_k(rho)$ 被 $op("adj")(e_beta)$ 零化，完全生成元 $h_k(rho)$ 被 $op("adj")(e_alpha)$ 零化，二者由这些零化条件唯一确定，并满足 $sum_(i=0)^n (-1)^i e_i(rho) h_(n-i)(rho) = delta_(n, 0)$ 与除幂移位 $op("adj")(e_a(rho))(e_c(rho)) = e_(c-a)(rho)$（$a <= c$）。把 Jacobi–Trudi 行列式 $J_D(f) = det(f(D_i - i + j))$ 作用于序列 $h(rho)$，便得到 Schur 元 $w_(rho, D)$。

#theorem[Schur 元的正交归一性与 Pieri 规则][Schur 元满足 $lr(chevron.l w_(rho, D_1), w_(rho, D_2) chevron.r) = delta_(D_1, D_2)$，且每个 $w_(rho, D)$ 都是某个纯 $rho$ 基元 $e_(omega_(rho, D))$，因而落在正锥中。乘法与伴随由 Pieri 规则给出：
$ e_rho w_(rho, D) = sum_(D' in cal(O)(D)) w_(rho, D'), quad op("adj")(e_rho)(w_(rho, D)) = sum_(D' in cal(I)(D)) w_(rho, D'), $
其中 $cal(O)(D)$ 与 $cal(I)(D)$ 分别是在 $D$ 的外角格处加一格、在内角格处减一格所得的 Young 图全体。此外 $op("adj")(h_k(rho))(w_(rho, D)) = 0$ 当且仅当 $D_0 < k$，而当 $k = D_0$ 时结果恰为删去顶行所得的 Schur 元。]

#proof[分裂的唯一性给出生成元链的存在唯一性；转置 Young 图使初等生成元与完全生成元互换，这一对偶性连同 Cauchy–Vandermonde 恒等式给出 Schur 元的正交归一性。Pieri 规则由 $e_rho$ 的乘法展开与伴随的移位公式逐项比较得到，行长判据则是 $op("adj")(h_k(rho))$ 在生成元上移位作用的直接推论。]

#theorem[全局张量积结构定理][对每个本原元固定一个有序分裂。参数是给本原元赋 Young 图且仅对有限多个本原元取非空图的函数 $lambda$，其次数为 $deg lambda = sum_(rho in "supp" lambda) deg rho |lambda(rho)|$。映射 $lambda |-> product_(rho in "supp" lambda) w_(rho, lambda(rho))$ 给出次数为 $n$ 的参数与 $Omega_n$ 之间的双射。]

#proof[把本原元集合逐次划分，由不相交支撑的张量分解定理将任一基元分解为纯本原元因子之积，再对每个因子应用单本原元的 Schur 基双射即可；唯一性来自支撑分解的唯一性。]

#corollary[有限一般线性群的 Zelevinsky 分类][设 $bb(F)_q$ 为有限域，$K$ 为特征零的代数闭域。抛物诱导重数使 $plus.big_(n >= 0) bb(Z) "Irr"_K("GL"_n(bb(F)_q))$ 成为正自伴 Hopf 代数，并且次数为 $n$ 的 Young 图参数与 $"GL"_n(bb(F)_q)$ 的不可约类一一对应。平凡表示类在次数 $1$ 时是本原元；在该本原元处取标准定向后，第 $k$ 个完全生成元正是次数 $k$ 的平凡表示类，而 $op("adj")(h_k)$ 零化参数 $lambda$ 当且仅当 $lambda$ 在该本原元处的 Young 图顶行长度小于 $k$，这等价于左半单位抛物子群的不变量判据。]

#proof[二块抛物子群的双陪集由标准坐标子空间的交维数分类，由此得到 Mackey–Hopf 相容恒等式；Harish-Chandra 伴随性给出内积与伴随算子，结构定理遂给出所需的分类双射。]

现在转向群上的正型函数。设 $Gamma$ 为群。函数 $phi : Gamma -> bb(C)$ 称为正型的，若对任意 $n$、$g_1, dots, g_n in Gamma$ 与 $c_1, dots, c_n in bb(C)$ 都有
$ sum_(i, j) c_i overline(c_j) phi(g_j^(-1) g_i) >= 0. $
若 $phi - psi$ 为正型，则称 $psi$ 被 $phi$ 支配。

#theorem[正型函数的刻画][对群 $Gamma$ 上的函数 $phi : Gamma -> bb(C)$，下列条件等价：$phi$ 为正型；对任意有限指标族，Toeplitz–Gram 矩阵 $lr((phi(g_i^(-1) g_j)))$ 半正定；存在复 Hilbert 空间 $H$ 上的酉表示 $pi$ 与循环向量 $xi$，使 $phi(gamma) = lr(chevron.l xi, pi(gamma) xi chevron.r)$；$phi$ 在群 $*$-代数 $bb(C)[Gamma]$ 上的线性延拓是正泛函。]

#proof[前两条等价性是 Gram 矩阵展开的定义；由正半定核的构造得到循环酉表示及其逆命题；把群代数元素写成 $a = sum_gamma c_gamma delta_gamma$ 后直接计算，即得正泛函与正型函数的对应。]

正型函数满足 Hermite 对称性 $phi(gamma^(-1)) = overline(phi(gamma))$ 与 $abs(phi(gamma)) <= "Re" phi(1)$；Gram 矩阵的半正定性还给出 Krein 增量不等式与 Bessel 型正交消失律。逐点乘积保持正型，从子群按零延拓亦然。支配关系是偏序：若 $psi$ 与 $phi$ 互相支配，则 $phi = psi$。

#definition[$G$-不变迹与特征标][设群 $G$ 通过群自同构作用于群 $Gamma$。满足 $phi(1) = 1$ 的 $G$-不变正型函数称为 $G$-不变迹，其全体记作 $"Tr"(Gamma, G)$；该集合的实极端点称为 $G$-不变特征标，记作 $"Char"(Gamma, G)$。取 $G$ 为共轭作用，便得到群迹 $"Tr"(Gamma)$ 与 Thoma 特征标 $"Char"(Gamma)$。]

$"Tr"(Gamma, G)$ 对实凸组合封闭，而 $phi in "Char"(Gamma, G)$ 当且仅当 $phi in "Tr"(Gamma, G)$ 且每个被 $phi$ 支配的 $G$-不变迹都是 $phi$ 的实数倍。每个取值于 $bb(Z)^times$ 的群同态都给出 Thoma 特征标。在群代数一侧，$phi$ 的线性延拓是态当且仅当 $phi$ 是归一化的正型函数，是迹态当且仅当 $phi in "Tr"(Gamma)$；于是迹态集合与 $"Tr"(Gamma)$ 自然双射，并诱导极端迹态与 $"Char"(Gamma)$ 的双射。
