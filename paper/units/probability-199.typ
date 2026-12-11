== 向量值随机信号的交叉矩与块 Wiener 滤波

设 $mu$ 为概率测度，$L^2(mu; bb(R)^m)$ 为 $bb(R)^m$ 值平方可积随机向量所成的空间。交叉矩矩阵逐坐标地记录两个随机向量之间的全部二阶混合矩，是把向量值滤波问题化为矩阵代数问题的基本工具。

#definition[交叉矩矩阵][设 $x in L^2(mu; bb(R)^m)$，$y in L^2(mu; bb(R)^n)$。其交叉矩矩阵 $E_(x y) in bb(R)^(m times n)$ 的第 $(i, j)$ 元定义为 $ E_(x y)(i, j) = integral x_i(omega) y_j(omega) dif mu(omega) $。]

矩阵对随机向量的作用是逐点的：每个矩阵 $A in bb(R)^(m times n)$ 诱导有界线性算子 $T_A : L^2(mu; bb(R)^n) -> L^2(mu; bb(R)^m)$，使 $T_A y$ 在 $omega$ 处的取值为 $A y(omega)$。以 $lr(chevron.l u, v chevron.r)$ 记 $L^2$ 内积，以 $lr(chevron.l A, B chevron.r)_F$ 记矩阵的 Frobenius 内积，则有传递恒等式
$ lr(chevron.l T_A y, x chevron.r) = lr(chevron.l A, E_(x y) chevron.r)_F $
以及
$ norm(T_A y)^2 = norm(A E_(y y)^(1/2))_F^2 $，
其中 $E_(y y)^(1/2)$ 是自矩矩阵的半正定平方根。

#lemma[交叉矩的基本性质][对平方可积的随机向量 $x$、$y$，有矩阵形式的 Cauchy–Schwarz 不等式 $ norm(E_(x y))_F^2 <= norm(x)^2 norm(y)^2 $；自矩矩阵 $E_(y y)$ 半正定。]
#proof[把积分按坐标展开，并对每个分量应用 Cauchy–Schwarz 不等式后对 $i$、$j$ 求和，即得第一个结论。对任意 $c in bb(R)^n$，有 $ chevron.l E_(y y) c, c chevron.r_F = norm(sum_j c_j y_j)^2 >= 0 $，故自矩矩阵半正定。]

记 $S^(+)$ 为矩阵 $S$ 的 Moore–Penrose 伪逆。半正定性保证平方根存在，且对半正定矩阵有 $(S^(1/2))^(+) = S^(+) S^(1/2)$。无需任何可逆性假设，交叉矩矩阵总满足正规方程
$ E_(x y) E_(y y)^(+) E_(y y) = E_(x y) $，$ E_(x y) (E_(y y)^(1/2))^(+) E_(y y)^(1/2) = E_(x y) $，
等价地，$E_(x y)$ 与正交投影 $I - E_(y y) E_(y y)^(+)$ 的乘积为零。这些恒等式可由自矩矩阵的谱分解在其值域上逐项验证。

有限样本情形是上述框架的特例。

#proposition[经验测度下的样本矩阵][设 $mu_N$ 为 $N$ 个样本点上的均匀概率测度，样本矩阵 $X in bb(R)^(m times N)$、$Y in bb(R)^(n times N)$ 的各列分别视为 $bb(R)^m$ 与 $bb(R)^n$ 中的一个实现。则 $ E_(X Y) = (1/N) X Y^t $，且 $ norm(X)_(L^2(mu_N))^2 = (1/N) norm(X)_F^2 $。]

#definition[互正交与块 Wiener 滤波器][随机向量族 $(w_j)_(j<p)$ 称为互相正交，若对 $i != j$ 有 $E_(w_i w_j) = 0$。对 $x in L^2(mu; bb(R)^m)$ 与互相正交的 $w_j in L^2(mu; bb(R)^n)$，定义块 Wiener 增益矩阵及相应的滤波器为
$ T_j^* = E_(x w_j) E_(w_j w_j)^(+), quad P_p (x, w) = sum_(j<p) T_j^* w_j $，
其中矩阵对随机向量的作用仍按逐点乘法理解。对任意矩阵组 $(T_j)$，定义超出风险
$ J(x, w, T) = sum_(j<p) norm(T_j E_(w_j w_j)^(1/2) - E_(x w_j) (E_(w_j w_j)^(1/2))^(+))_F^2 $。]

互相正交的信号可由逐次块 Gram–Schmidt 过程得到。给定有限族 $(v_i)_(i<p)$ 及任意给定的矩阵组 $M_(i l)$，令 $w_0 = v_0$，并递推地取
$ w_i = v_i - sum_(l<i) K_(i l) w_l $，
其中增益矩阵为 $ K_(i l) = E_(v_i w_l) E_(w_l w_l)^(+) + M_(i l) (I - E_(w_l w_l) E_(w_l w_l)^(+)) $。第二项只作用在自矩矩阵的核上，故可自由选取。

#theorem[块 Gram–Schmidt 正交化][按上述方式构造的 $(w_i)$ 互相正交，且无需对 $(v_i)$ 作任何可逆性或线性无关性假设。若 $(v_i)$ 在 $bb(R)$ 上线性无关，则存在有界线性算子 $R_i$，使 $R_i v_i = w_i$。]
#proof[对 $i$ 归纳：第 $i$ 步的增益矩阵 $K_(i l)$ 正是 $v_i$ 在 $w_l$ 所张成的方向上的最小二乘系数，故减去 $sum_(l<i) K_(i l) w_l$ 后与所有 $w_l$ 的交叉矩为零。算子 $R_i$ 由各步增益矩阵的逐点作用复合而成。]

#theorem[Wiener 误差分解][设 $(w_j)_(j<p)$ 互相正交。则对任意矩阵组 $(T_j)$，
$ norm(x - sum_(j<p) T_j w_j)^2 = norm(E_(x x)^(1/2))_F^2 - sum_(j<p) norm(E_(x w_j) (E_(w_j w_j)^(1/2))^(+))_F^2 + J(x, w, T) $。
特别地，Wiener 滤波器自身的均方误差等于上式右端的前两项之差。]
#proof[用传递恒等式展开平方范数，互正交性使交叉项消失；再借助关于平方根的正规方程对每个 $j$ 配方，即得超出风险项。]

#corollary[最优性][在所有形如 $sum_(j<p) T_j w_j$ 的线性矩阵组合中，$P_p (x, w)$ 使均方误差最小。若各 $E_(w_j w_j)$ 均正定，则把增益中的矩换成估计量所得的代入式滤波器在均方误差意义下渐近最优。]
#proof[第一部分由分解式中 $J(x, w, T) >= 0$ 且在 $T_j = T_j^*$ 时取等号得到；第二部分利用伪逆在可逆矩阵处的连续性。]
