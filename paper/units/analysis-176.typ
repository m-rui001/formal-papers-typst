== 内积空间上的算子半径、本质数值域与外代数几何

设 $E$ 为内积空间，标量域取 $bb(R)$ 或 $bb(C)$。对有限指标集 $I$ 上的一族连续线性算子，同时考察两种整体量。

#definition[欧几里得算子半径与范数][若 $T_i : E -> E$，令
$ w_e(T) = sup_(norm(x) = 1) sqrt(sum_(i in I) abs(lr(chevron.l x, T_i x chevron.r))^2) $；
若 $T_i : E -> F$，令
$ norm(T)_e = sup_(sum_(i in I) abs(c_i)^2 <= 1) norm(sum_(i in I) c_i T_i) $。]

两个上确界都是有限的，并分别满足逐点二次估计与双线性估计
$ sqrt(sum_(i in I) abs(lr(chevron.l x, T_i x chevron.r))^2) <= w_e(T) norm(x)^2 $，$ sum_(i in I) abs(lr(chevron.l y, T_i x chevron.r))^2 <= norm(T)_e^2 norm(x)^2 norm(y)^2 $。

#theorem[单位球面表示][对 $T_i : E -> F$，有
$ norm(T)_e = sup_(norm(x) = norm(y) = 1) sqrt(sum_(i in I) abs(lr(chevron.l y, T_i x chevron.r))^2) $。]

#proof[固定 $x$，向量 $(lr(chevron.l y, T_i x chevron.r))_i$ 的欧几里得范数是 $y$ 的连续函数，其在单位球面上的最大值由柯西–施瓦茨不等式达到；再对 $x$ 取上确界，并用闭单位球中系数的凸组合逼近，即得等式。]

这两个量都绝对齐次且次可加，在重指标、等距共轭与酉共轭下不变，$norm(T)_e = 0$ 当且仅当每个 $T_i = 0$。坐标下界与 $ell^2$ 上界同时成立：
$ w(T_j) <= w_e(T) <= sqrt(sum_(i in I) w(T_i)^2) $，$ norm(T_j) <= norm(T)_e <= sqrt(sum_(i in I) norm(T_i)^2) $，并且 $w_e(T) <= norm(T)_e$。Popescu 的 $C^*$-界给出 $ norm(T)_e^2 <= norm(sum_(i in I) T_i^* T_i) $。在复数域上，$w_e(T, T^*) = sqrt(2) w(T)$，而 $w_e(op("Re") T, op("Im") T) = w(T)$。

设 $E$ 为完备复 Hilbert 空间，$T$ 为其上的有界算子。记 $op("Re") T = (T + T^*) / 2$、$op("Im") T = (T - T^*) / (2 i)$，并定义笛卡尔切片
$ A_theta(T) = cos theta op("Re") T + sin theta op("Im") T $。它是自伴算子，关于 $theta$ 连续且以 $2 pi$ 为周期，其范数以 $pi$ 为周期；取伴随使角度反号，酉共轭与压缩均与切片交换。

#theorem[数值半径的笛卡尔刻画][有
$ w(T) = sup_(theta in [0, 2 pi]) norm(A_theta(T)) $，且
$ w(T)^2 <= norm((op("Re") T)^2 + (op("Im") T)^2) $。]

#proof[把 $lr(chevron.l x, T x chevron.r)$ 写成模长与辐角，即知其模是某个方向切片在 $x$ 处的二次型；自伴算子的范数等于其数值半径，取上确界得等式。平方界由对实部与虚部应用柯西–施瓦茨不等式得到。]

对块算子 $mat(delim: "(", 0, T; S^*, 0)$，角度 $theta$ 处的切片范数等于 $frac(1, 2) norm(T + e^(2 i theta) S)$，故有 Hirzallah–Kittaneh–Shebrawi 恒等式
$ 2 w(mat(delim: "(", 0, T; S^*, 0)) = sup_(theta in bb(R)) norm(T + e^(i theta) S) $。正规算子满足 $w(T) = norm(T)$，平方为零的算子满足 $w(T) = norm(T) / 2$，非对角块算子的范数是两个块范数的最大值。自伴组合 $H + i K$ 的数值半径在交换 $H$、$K$ 或把 $i$ 换成 $-i$ 时不变。算子称为增生–耗散的，若其数值域落在闭第一象限，这等价于 $op("Re") T$ 与 $op("Im") T$ 在 Loewner 序下均非负。

#definition[本质数值域][设 $H$ 为复 Hilbert 空间，$T$ 为其上的有界算子。定义
$ W_e(T) = lr(\{ z in bb(C) | exists (u_n)_(n in bb(N)) "为标准正交序列", lim_(n -> infinity) lr(chevron.l u_n, T u_n chevron.r) = z \}) $。]

本质数值域含于数值域的闭包以及半径为 $norm(T)$ 的闭圆盘，并且是闭集；$H$ 无限维时它非空，有限维时为空集。它在数乘、平移、伴随与酉共轭下按相应方式变换，在紧扰动下不变，并以算子范数作 Hausdorff 距离的 Lipschitz 估计：$ d_H(W_e(A), W_e(B)) <= norm(A - B) $。

#theorem[本质数值域与本质谱][Fredholm 本质谱满足 $sigma_e(T) subset W_e(T)$。若 $T$ 自伴且 $H$ 无限维，则
$ W_e(T) = op("conv")(sigma_e(T)) = [m_e(T), M_e(T)] $。
若 $lambda$ 属于 $W_e(T)$ 的内部，则每个闭有限余维子空间 $M$ 中有单位向量 $x$ 使 $lr(chevron.l x, T x chevron.r) = lambda$，并且存在无穷维闭子空间 $K$，使 $P_K T P_K = lambda P_K$。]

#proof[包含关系由有限余维子空间中逼近本质谱点的正交序列给出。自伴情形的等式来自本质谱的凸包与端点 $m_e$、$M_e$ 的刻画。内点的精确实现则把有限余维刻画与逐次选取正交向量的过程结合起来。]

例如 $ell^2(bb(N))$ 上由 $D e_n = (-1)^n e_n$ 给出的自伴对角算子，其本质谱为 $lr(\{ -1, 1 \})$，而 $W_e(D) = [-1, 1]$。

设 $E$ 为内积空间，$Phi, Psi : I -> E$ 为有限族。称 $(Phi, Psi)$ 为对偶框架对，若对每个 $x$ 都有
$ sum_(i in I) lr(chevron.l Phi_i, x chevron.r) Psi_i = x $ 与 $ sum_(i in I) lr(chevron.l Psi_i, x chevron.r) Phi_i = x $。该关系对称，在重指标与等距同构下保持，Parseval 框架恰好是自对偶的。

#theorem[对偶框架的仿射参数化][设 $Phi$ 为有限框架，$tilde(Phi)$ 为其典范对偶。则 $Psi$ 与 $Phi$ 对偶，当且仅当 $Psi = tilde(Phi) + U$，其中 $U$ 满足
$ sum_(i in I) lr(chevron.l U_i, x chevron.r) Phi_i = 0 $ 对所有 $x$ 成立。特别地，单侧重构恒等式已足以保证两侧重构。]

对偶对的存在迫使 $E$ 有限维，且两族自动成为带显式界的框架；迹恒等式 $ sum_(i in I) lr(chevron.l Phi_i, Psi_i chevron.r) = "dim" E $ 成立。例如 $bb(R)^2$ 中的冗余框架 $(e_0, e_1, e_1)$ 有无穷多个对偶 $(e_0, t e_1, (1 - t) e_1)$，$t in bb(R)$。

设 $f : bb(N) -> M$ 为取值于幺半群的序列，降积 $f(i) f(i-1) dots f(j+1)$ 满足上链恒等式，且当各因子可逆时降积可逆。设 $M$ 为可逆算子，定义度量扭曲伴随 $ Lambda^(dagger_M) = M^(-1) Lambda^* M $，它满足复合规则并可由无除法的交织条件刻画。若 $M$ 严格正，则 $(x, y) mapsto lr(chevron.l x, M y chevron.r)$ 给出形变内积；此时 $B$ 可写成扭曲 Gram 分解 $B = Omega^(dagger_M) Omega$（$Omega$ 可逆），当且仅当 $B$ 是 $M$-自伴、可逆且 $M$-非负的，并且 $M B$ 严格正。

设 $E$ 为有限维复内积空间。$n$ 次外幂上有典范 Hermite 内积，使
$ lr(chevron.l v_1 and dots and v_n, w_1 and dots and w_n chevron.r) = op("det")(lr(chevron.l v_j, w_i chevron.r)) $。
正交归一基诱导出由 $n$ 元子集标号的外幂正交归一基，等距线性映射诱导的外幂保持内积与范数，分解向量由其与所有外积向量的内积唯一确定。由此得到 Hadamard 不等式 $ norm(v_1 and dots and v_n) <= product_i norm(v_i) $，而平行多面体的 $p$ 维 Hausdorff 测度等于其 Gram 行列式的平方根。

设 $U$ 有限维，$V$ 有正交投影。二者的不交因子是正弦嵌入 $x mapsto P_(V^perp) x$ 的几何 Jacobi 行列式，不交角为其反正弦。它不超过 $1$，为零当且仅当 $U$ 与 $V$ 有非零交，为 $1$ 当且仅当二者正交；它关于 $U$、$V$ 对称，并等于主夹角正弦之积。实外积满足
$ norm(u_0 and dots and u_(p-1) and v_0 and dots and v_(q-1)) = norm(u_0 and dots and u_(p-1)) norm(v_0 and dots and v_(q-1)) sin Upsilon(U, V) $，
其中 $U$、$V$ 分别为两族向量张成的子空间。把复空间视为实空间时，实化像的不交因子是原不交因子的平方，Gram 行列式变为复 Gram 行列式模长的平方。
