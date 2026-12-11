== 高维统计中的非渐近堆积、集中与稀疏估计

设 $d, s, N$ 为自然数且 $N >= 1$。在字母表 $\{0, 1, dots, N\}^d$ 上以 Hamming 距离为度量。

#definition[稀疏词与稀疏 Hamming 球][
记非零坐标恰有 $s$ 个的词所成的集合为
$ cal(S)_(d, s, N) = lr(\{ u in \{0, 1, dots, N\}^d | abs("supp"(u)) = s \}) $.
则 $abs(cal(S)_(d, s, N)) = binom(d, s) N^s$。以 $u$ 为心、半径为 $r$ 的稀疏球是 $cal(S)_(d, s, N)$ 中与 $u$ 相距不超过 $r$ 的词所成的集合；当 $r <= d$ 时，它的基数不超过 $binom(d, r) (N + 1)^r$。
]

一般地，在带有对称距离的有限集 $U$ 上，若每个半径为 $r$ 的闭球至多含 $B$ 个元素，则贪心选取给出基数至少为 $abs(U)/B$ 的 $r$-分离子集。把它用于上面的体积界，并注意对 $r <= s <= d$ 有
$ frac(binom(d, s), binom(d, r)) >= lr(( (d - s) / s ))^(s - r) $
以及 $frac(N^(s - r), 2^r) <= frac(N^s, (N + 1)^r)$，即得

#theorem[稀疏向量的指数堆积][
设 $1 <= s$，$2 s <= d$，$4 <= N$。则 $cal(S)_(d, s, N)$ 中存在非空子集 $A$，其元素两两 Hamming 距离严格大于 $s/2$，且
$ log abs(A) >= frac(s, 2) log frac(d, 2 s) + frac(s, 4) log N. $
]

#proof[
贪心地取词并删去以它为心、半径为 $s/2$ 的稀疏球，直到取尽；所得集合的基数至少为稀疏词总数与球体积上界之比。代入 $r = s/2$ 处的二项式比下界与字母表比下界后取对数即可。
]

把符号向量 $u |-> d^(-1/2) (plus.minus 1, dots, plus.minus 1)$ 映入单位球面，其距离平方为 $4 rho(u, v)/d$。以 $u_0$ 为参照的 Hamming 偏差和是参数为 $d/4$ 的次高斯变量，故半径为 $d/8$ 的 Hamming 球在均匀测度下的概率不超过 $exp(-frac(9, 32) d)$；在布尔立方体上作贪心堆积再经上述映射送入球面，得到

#corollary[单位球面上的指数堆积][
对每个 $d >= 1$，$bb(R)^d$ 的单位球面上存在 $M >= 2$ 个单位向量 $v_1, dots, v_M$，两两距离大于 $1/sqrt(2)$，且
$ log M >= frac(9, 32) d. $
]

下面转向随机向量的集中。设 $E$ 为实内积空间。随机向量 $Z : Omega -> E$ 称为参数为 $c >= 0$ 的次高斯随机向量，如果对每个 $u in E$ 与每个 $t in bb(R)$，
$ bb(E) exp(t lr((chevron.l u, Z chevron.r))) <= exp(frac(c norm(u)^2 t^2, 2)). $
该性质对参数单调，并对线性等距同构、数乘以及独立和封闭，独立和的参数为各参数之和。

#theorem[欧氏范数的集中][
设 $Z : Omega -> bb(R)^d$ 是概率空间上参数为 $c > 0$ 的次高斯随机向量。则对每个 $t >= 0$，
$ bb(P) lr(\{ norm(Z)_2 >= t \}) <= 5^d exp(-frac(t^2, 8 c)), $
并且 $bb(E) norm(Z)_2 <= 2 sqrt(2 c d log 5)$。
]

#proof[
取单位球面的 $1/2$-网，则任一向量的范数不超过 $2$ 乘以它在该网上的最大内积，而体积论证给出至多 $5^d$ 个网点的覆盖。对这些方向的内积应用单侧 Chernoff 界并取并界，再对尾部积分。
]

同一机制给出有限极大不等式：若 $X_1, dots, X_n$ 是参数为 $c$ 的次高斯随机变量，则 $bb(E) max_i X_i <= sqrt(2 c log n)$，且事件 $max_i abs(X_i) <= sqrt(2 c (log(2 n) + delta))$ 的概率至少为 $1 - exp(-delta)$。

在矩阵层面，接口是 Orlicz 范数。若 $norm(lr((chevron.l u, X chevron.r)))_(psi_2) <= K$ 对单位球面上一切 $u$ 成立，则 $X$ 平方可积且 $norm(bb(E)[X X^T])_op <= (log 2) K^2$；对独立样本 $X_1, dots, X_n in bb(R)^d$，以至少 $1 - 2 exp(-d)$ 的概率有
$ norm(frac(1, n) sum_(i = 1)^n X_i X_i^T)_op <= 288 K^2 lr(( 1 + sqrt(frac(d, n)) + frac(d, n) )). $
其证明用到 $psi_1$ 乘积不等式、次指数的 Bernstein 型尾界，以及由低秩二次型控制过渡到算子范数的极化。对称矩阵的算子范数可在单位球面的 $eta$-网上取值，并由逐坐标的二进逼近选出可测的最高单位特征向量。此外，若 $norm(A_0^(-1)) norm(A - A_0) <= 1/2$，则 $A$ 可逆且 $norm(A^(-1)) <= 2 norm(A_0^(-1))$。

最后考虑设计矩阵 $X in bb(R)^(M times J)$、真值 $theta^*$ 与观测 $y = X theta^* + w$。记
$ norm(X v)_n^2 = frac(1, abs(M)) sum_(i in M) (X v)_i^2, $
Lasso 目标为 $frac(1, 2 abs(M)) sum_(i in M) (y_i - (X theta)_i)^2 + lambda norm(theta)_1$。对支集 $S$ 与 $alpha > 0$，相容锥为
$ cal(C)(S, alpha) = lr(\{ Delta | norm(Delta_(S^c))_1 <= alpha norm(Delta_S)_1 \}) $；
称 $X$ 在 $(S, alpha)$ 上满足常数 $phi$ 的相容条件，如果对一切 $Delta in cal(C)(S, alpha)$ 有 $phi norm(Delta_S)_1^2 <= abs(S) norm(X Delta)_n^2$。限制特征值条件 $kappa norm(Delta)_2^2 <= norm(X Delta)_n^2$（$Delta in cal(C)(S, alpha)$）蕴含同一常数的相容条件。

#theorem[Lasso 的确定性预言不等式][
设 $theta^*$ 在 $S$ 外为零，$lambda > 0$，且对每个 $j in J$ 有
$ abs(frac(1, abs(M)) sum_(i in M) w_i X_(i, j)) <= frac(lambda, 2). $
若 $X$ 在 $(S, 3)$ 上满足常数 $phi > 0$ 的相容条件，则每个 Lasso 极小点 $hat(theta)$ 都满足
$ norm(X (hat(theta) - theta^*))_n^2 <= frac(9 abs(S) lambda^2, phi), $
并有相应量级的 $ell_1$ 误差界。
]

#proof[
将极小点处的目标值与真值处比较得基本不等式；对偶范数条件把噪声项控制为 $frac(lambda, 2) norm(hat(Delta))_1$，从而误差落在相容锥 $cal(C)(S, 3)$ 中，且 $norm(X hat(Delta))_n^2 + lambda norm(hat(Delta))_1 <= 4 lambda norm(hat(Delta)_S)_1$。在锥上用相容条件估计 $norm(hat(Delta)_S)_1$ 即得结论。
]

若噪声独立且为参数 $sigma^2$ 的次高斯变量、各列的平方范数不超过 $C^2$，取 $lambda = 2 C sqrt(2 sigma^2 (log(2 abs(J)) + delta) / abs(M))$，则上述假设以由 $delta$ 控制的高概率成立。

#remark[加权与复情形的变体][
以 $sum_(j in S) w_j^2 <= k$ 取代 $abs(S) <= s$ 得到加权限制等距性质；它对权重预算与畸变单调，并在单位权重时退化为通常的限制等距性质。有界正交系的蒙特卡洛采样矩阵在样本量满足相应下界时以高概率满足该性质，两点 Walsh 系上取 $m = 1$ 的反例说明样本量下界不可省略。在复数情形，稀疏单位球在行最大半范数下的覆盖数由体积论证与 Maurey 经验网给出，多尺度 Dudley 界控制行平方模长剖面的经验 Rademacher 复杂度，而复限制等距性质只需在可数稠密网（因而只需在有限网）上验证。加权 Lasso 在加性限制特征值条件 $kappa_2 norm(x)_2 - kappa_1 norm(x)_1 <= norm(A x)_2$ 下有相应的确定性预言界，而限制等距性质推出该条件。
]
