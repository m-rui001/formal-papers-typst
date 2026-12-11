== 矩阵分析工具与谱分割

设 $d$ 为有限指标集，本节矩阵均为 $d times d$ 的实矩阵或复矩阵，其上的序为 Loewner 序 $A <= B$。

#definition[伪逆、值域投影与外积和][
  矩阵 $A$ 的 Moore–Penrose 伪逆记作 $A^dagger$，$P_A = A A^dagger$ 是到 $A$ 的值域的正交投影。对有限向量族 $(v_i)_(i in I)$，外积和为 $S_v = sum_(i in I) v_i v_i^dagger$；对 $J subset.eq I$ 记 $S_(v,J) = sum_(i in J) v_i v_i^dagger$，并称 $v_i^dagger S_v^dagger v_i$ 为 $v_i$ 的杠杆分数。
]

伪逆关于实数是齐次的，值域投影在非零数乘下不变，$P_A$ 的迹等于 $A$ 的秩。外积和总是半正定的，关于指标集的包含单调，其值域恰为族中向量的线性张成；电阻网络的 Laplace 矩阵正是其活动边集上带电导权的外积和。

#lemma[Loewner 夹逼下的不变性][
  设 $A$、$B$ 厄米，$c A <= B <= C A$，其中 $0 < c <= C$。则 $A$ 与 $B$ 有相同的值域与相同的核，且 $P_A = P_B$；若 $A$、$B$ 半正定，则
  $ C^(-1) A^dagger <= B^dagger <= c^(-1) A^dagger. $
  特别地，若 $0 <= A <= B$ 且 $A$、$B$ 值域相同，则 $B^dagger <= A^dagger$。
]
#proof[
  夹逼的两端分别给出核的包含与值域的包含，反向包含由反向夹逼得到；伪逆在同值域的半正定矩阵上关于 Loewner 序反单调，分别与两端比较即得所述的界。
]

#theorem[杠杆分数恒等式][
  对任意有限向量族 $(v_i)_(i in I)$，
  $ sum_(i in I) v_i^dagger S_v^dagger v_i = op("rank")(S_v), quad 0 <= v_i^dagger S_v^dagger v_i <= 1, $
  且最后一个量等于 $0$ 当且仅当 $v_i = 0$。
]
#proof[
  左端是 $P_(S_v)$ 的迹；上界由 $v_i v_i^dagger <= S_v$ 以及广义 Schur 补的两个主元之间的对偶得到。
]

#theorem[Schatten–Hölder 不等式][
  设 $1 <= p, q, r$ 且 $1/p + 1/q = 1/r$，则 $norm(A B)_r <= norm(A)_p norm(B)_q$；当 $1/p + 1/q = 1$ 时还有 $abs(op("tr")(A B)) <= norm(A)_p norm(B)_q$。
]
#proof[
  由奇异值的乘积不等式与迹的 Hölder 不等式得到。
]

Schatten 范数的其余性质——与算子范数的两侧比较、合同界、指数加倍 $norm(A)_(2 r)^2 = norm(A^dagger A)_r$、关于 Loewner 序的单调性、关于指数的连续性以及与恒等矩阵的张量积缩放——都是它的直接推论。

#definition[广义 Schur 补与主主轴变换][
  对分块矩阵 $A = mat(delim: "(", A_(11), A_(12); A_(21), A_(22))$，其广义 Schur 补为 $A_(11) - A_(12) A_(22)^dagger A_(21)$，广义主主轴变换为
  $ mat(delim: "(", A_(11) - A_(12) A_(22)^dagger A_(21), A_(12) A_(22)^dagger; - A_(22)^dagger A_(21), A_(22)^dagger); $
  带符号的版本把左下块换成 $A_(22)^dagger A_(21)$、右下块换成 $-A_(22)^dagger$。
]

当 $A_(22)$ 与其伪逆可交换时，这一变换是 $A$ 的合同，并在二次型上等于先对第二块变量取极小所得的变分值，极小点集是一个仿射子空间。合同保持矩阵的虚部，因此虚部半正定的矩阵在变换下仍具有半正定的虚部。

#theorem[Albert 判据与主主轴变换的单调性][
  厄米分块矩阵 $A$ 半正定，当且仅当 $A_(22)$ 半正定、$op("ker") A_(22) subset.eq op("ker") A_(12)$、$op("ran") A_(21) subset.eq op("ran") A_(22)$ 且其广义 Schur 补半正定。对厄米矩阵 $A <= B$，以下条件等价：带符号主主轴变换满足 $op("PPT")(A) <= op("PPT")(B)$；$B_(22)^dagger <= A_(22)^dagger$；矩阵 $(1-t) A_(22) + t B_(22)$ 的秩在 $0 <= t <= 1$ 上恒定。
]
#proof[
  半正定判据是 Aitken 分块对角化的变分形式；单调性各条件的等价性来自伪逆差的 Schur 补恒等式，而秩条件刻画该伪逆差的符号。
]

双随机缩放提供了另一类工具。给定实方阵 $Y$，存在唯一的双随机矩阵 $S$ 形如 $S_(i j) = exp(Y_(i j) + alpha_i + beta_j)$，它是逐元素取指数后的矩阵在双随机矩阵多面体上的相对熵投影；$Y$ 上加行位势、列位势或常数不改变 $S$，$S$ 的元素严格为正，且 $S$ 关于 $Y$ 实解析。它在 $Y = 0$ 处的导数是双中心投影 $Pi Y Pi$，其中 $Pi$ 逐行逐列减去平均并加回全平均；逐行 softmax 再逐列 softmax 的一阶展开即由此得到。

谱分割的理论建立在混合特征多项式的实稳定性上。设 $S$ 厄米、$B_1, dots, B_m$ 半正定，则
$ mu_S[B_1, dots, B_m](x) = product_(i=1)^m (1 - partial_(z_i)) op("det")(x I - S + sum_i z_i B_i) |_(z=0) $
是首一实根多项式：行列式铅笔在上半平面的多圆盘上无零点，算子 $1 - partial_(z_i)$ 保持这一性质，再限制到实轴即可。实根多项式的凸组合若两两有公共交错子则仍为实根多项式，由此得到交错族的最大根不超过期望的最大根。

#theorem[谱分割定理][
  设 $B_i = sum_a p_i(a) v_(i,a) v_(i,a)^dagger$，其中 $p_i$ 为概率分布且 $sum_i B_i = I$。则存在一个正概率的选择 $a$ 使
  $ sum_i v_(i,a_i) v_(i,a_i)^dagger <= lambda_"max"(mu[B_1, dots, B_m]) I. $
  特别地，若 $sum_(i in I) v_i v_i^dagger = I$ 且 $norm(v_i)^2 <= alpha$，则对任意 $r >= 1$ 存在 $I$ 的两两不交分划 $T_1, dots, T_r$，使 $S_(v, T_j) <= (1/sqrt(r) + sqrt(alpha))^2 I$。
]
#proof[
  混合特征多项式是这些随机矩阵之和的特征多项式的期望，交错族的选择定理给出一个最大根不超过期望最大根的分支；各向同性情形再对行列式多项式沿坐标做保持实稳定性的移动，把最大根压到 $(1/sqrt(r) + sqrt(alpha))^2$ 以下。
]

作为特例，任意向量族都有二分，使两块的部分和外积和同时夹在 $(1/2 - 5 sqrt(alpha)) A$ 与 $(1/2 + 5 sqrt(alpha)) A$ 之间，其中 $A$ 为全族的外积和，$alpha$ 为最大杠杆分数；对电阻网络，这给出活动边的二分并保持 Laplace 矩阵的核。重复两块抽取可以对两个向量族同时保留谱下界，代价是样本量中的一个普适常数；$r >= 2$ 时标准正交基表明 $sqrt(alpha)$ 这一加性项不可去掉。
