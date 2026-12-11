== 希尔伯特空间上有界算子的数值域、伪逆与正则化

设 $H$ 为内积空间，$T$ 为 $H$ 上的有界线性算子。二次型在单位球面上的取值是研究非自伴算子的基本工具。

#definition[数值域与数值半径][
$W(T) = lr(\{ lr(chevron.l x, T x chevron.r) | norm(x) = 1 \})$，$w(T) = op("sup") lr(\{ abs(z) | z in W(T) \})$。
]

数值域在酉共轭与取伴随下封闭：伴随的数值域是原数值域的共轭像，数值半径在两种运算下不变。实部与虚部算子 $frak(R) T$、$frak(I) T$ 的数值域是 $W(T)$ 在实轴与虚轴上的投影；沿等距嵌入作压缩不增大数值域与数值半径。在复空间上有 $w(T) <= norm(T) <= 2 w(T)$，$T$ 自伴当且仅当 $W(T)$ 只含实数，$T$ 正当且仅当 $W(T) subset.eq [0, infinity)$；谱含于数值域的闭包，谱半径不超过数值半径。秩一算子的数值半径由 Buzano 不等式给出为 $(norm(x) norm(y) + abs(lr(chevron.l y, x chevron.r))) / 2$。

#theorem[Toeplitz–Hausdorff 凸性定理][
数值域 $W(T)$ 是凸集。其支撑函数由 Lumer 公式给出：$op("sup") op("Re") W(T) = lim_(t -> infinity) (norm(t dot 1 + T) - t)$。
]

#theorem[幂零算子的数值半径][
若 $T^n = 0$ 且 $n >= 1$，则 $w(T) <= norm(T) cos(pi / (n + 1))$；当 $norm(T) <= 1$ 时还有 $norm(T + T^*) <= 2 cos(pi / (n + 1))$。$n$ 维后向移位算子在离散正弦模上达到等号。
]

设 $H_1$、$H_2$ 为完备希尔伯特空间，$A : H_1 -> H_2$ 的值域闭，并记 $P_M$ 为子空间 $M$ 上的正交投影。

#definition[Moore–Penrose 伪逆][
$A^+$ 是唯一满足 $A A^+ A = A$、$A^+ A A^+ = A^+$、$A A^+ = P_(op("ran") A)$、$A^+ A = P_((op("ker") A)^perp)$ 的有界算子。
]

伪逆的值域为 $(op("ker") A)^perp$，核为 $(op("ran") A)^perp$，并且 $(A^+)^+ = A$、$(A^*)^+ = (A^+)^*$。自伴闭值域算子的伪逆自伴，正算子的伪逆仍正且与正平方根交换；逆序律 $(S T)^+ = T^+ S^+$ 在适当的值域相容条件下成立。

#theorem[最小二乘解][
$x$ 极小化 $z |-> norm(A z - y)$ 当且仅当 $A x$ 是 $y$ 在 $op("ran") A$ 上的正交投影。$A^+ y$ 是范数最小的最小二乘解，解集为 $A^+ y + op("ker") A$。
]

在正算子的 Loewner 序下，求逆是反单调的，预解式随之反单调并满足 $R T R <= (4 lambda)^(-1) dot 1$，其中 $R = (T + lambda dot 1)^(-1)$，$lambda > 0$；迹类算子的迹关于该序单调。算子 Lyapunov 方程 $H Z + Z H = R$ 在 $H$ 自伴且一致正时有唯一解 $Z = integral_0^infinity e^(- t H) R e^(- t H) dif t$，它保持自伴性与正性。

#theorem[Landweber 迭代与 Morozov 停止规则][
设 $norm(A) <= 1$，$y = y_0 + A x_*$。迭代 $x_(k+1) = x_k + A^* (y - y_0 - A x_k)$ 的误差为 $x_k - x_* = (1 - A^* A)^k (x_0 - x_*) + sum_(j < k) (1 - A^* A)^j A^* (y - y_0 - A x_*)$，在精确数据下强收敛于 $x_* + P_(op("ker") A) (x_0 - x_*)$。对扰动数据取残差首次低于阈值 $tau$ 的最小指标停止；若 $x_0 - x_* = (A^* A)^mu omega$（$mu > 0$），则误差为 $O(delta^(2 mu / (2 mu + 1)))$。
]

对复希尔伯特空间上的有限算子族 $(A_j)$，列算子 $C_A x = (A_j x)_j$ 满足 $norm(C_A)^2 = norm(sum_j A_j^* A_j)$。联合数值域由单位向量给出的坐标 $lr(chevron.l x, A_j x chevron.r)$ 组成；联合极大数值域由使 $norm(C_A x_n)$ 趋于 $norm(C_A)$ 的单位向量列的极限点组成，它非空且紧，并在每个 $A_j$ 都紧时与范数可达联合数值域重合。范数的可加性同样有数值域刻画：$norm(A + B) = norm(A) + norm(B)$ 当且仅当 $norm(A) norm(B)$ 属于 $W(B^* A)$ 的闭包；复空间上 $A$ 是 normaloid 当且仅当存在 $c != 0$ 使 $norm(A + c dot 1) = norm(A) + abs(c)$。

范数可达集 $M(T) = lr(\{ x | norm(T x) = norm(T) norm(x) \})$ 借算子缺陷的 Cauchy–Schwarz 不等式可验证为闭线性子空间，其单位球面即范数可达集；只要该集合非空且不是一对对径点，它就是道路连通的。算子之间还有三种偏序。星序 $S <=_* T$ 等价于存在正交投影 $P$、$Q$ 使 $S = P T$ 且 $S^* = Q T^*$，也等价于 $S^* S = S^* T$ 与 $S S^* = T S^*$；星序蕴含减序，二者由值域的正交分解刻画，尖序则由值域与核的直和分解刻画。

法方程的共轭梯度法给出另一种求解方式：残差范数严格下降，法残差两两正交，有限维时至多 $dim H_1$ 步终止。其余方向沿用同一套工具：正算子的平方根给出 Cameron–Martin 子空间及其 Tikhonov 极小解；开球上保距映射的局部极化推出 $C^1$ 局部等距刚性；Lipschitz 曲线几乎处处强可微并满足 Bochner 微积分基本定理；半直线上取正值的算子值多项式可写成算子平方和。
