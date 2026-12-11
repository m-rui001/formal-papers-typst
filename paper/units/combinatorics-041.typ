== 组合偏差与向量平衡

设 $iota$ 为有限指标集。向量 $epsilon.alt : iota -> bb(R)$ 称为超立方体符号向量，若其每个坐标等于 $1$ 或 $-1$；坐标取值于 $lr(\{ -1, 0, 1 \})$ 的向量称为部分符号向量。当 $iota$ 有限时，超立方体符号向量共有 $2^(abs(iota))$ 个，并与 $iota$ 上的二值函数一一对应。

#definition[偏差][设 $v_1, ..., v_n in bb(R)^iota$，$C >= 0$。若存在符号向量 $epsilon.alt$ 使 $abs(sum_(j=1)^n epsilon.alt_j v_(j,i)) <= C$ 对一切 $i in iota$ 成立，则称该序列的偏差不超过 $C$；若该不等式对每个前缀 $1 <= k <= n$ 都成立，则称前缀偏差不超过 $C$。对有限子集族 $cal(A)$，把坐标换成 $A in cal(A)$ 上的部分和即得组合偏差；限制在 $X subset iota$ 上的版本称为子集偏差，遗传偏差则是子集偏差对一切 $X$ 的上确界。]

#definition[向量域与 Komlós 猜想][记 $B_1 = lr(\{ v | sum_i abs(v_i) <= 1 \})$，$B_2 = lr(\{ v | sum_i v_i^2 <= 1 \})$。称 $v_j in B_1$ 的序列为 Beck–Fiala 序列，$v_j in B_2$ 的序列为 Komlós 序列；显然 $B_1 subset B_2$，且维数至少为二时包含关系严格。Komlós 猜想断言存在绝对常数 $K$，使每个 Komlós 序列的偏差不超过 $K$。]

零对称性（即 $x in K$ 蕴含 $-x in K$）对交、奇映射下的原像以及数乘封闭。设 $gamma_iota$ 为标准高斯乘积测度，坐标板条 $S_i(R) = lr(\{ x | abs(x_i) <= R \})$ 满足 $gamma_iota (S_i(R)) >= 1 - e^(-R^2 / 2)$，且不同半径的板条交有精确分解 $gamma_iota (inter.big_i S_i(R_i)) = product_i gamma_iota (S_i(R_i))$。于是半径 $R_(m,n) = sqrt(2 log(2 m n))$ 的对称超立方体在 $m$ 维下的测度至少为 $1 - 1 / (2 n)$。

#theorem[前缀向量平衡][对任意 Komlós 序列 $v_1, ..., v_n in bb(R)^m$，存在符号向量 $epsilon.alt$ 使每个前缀带符号和的每个坐标绝对值不超过 $sqrt(n) R_(m,n)$，其中 $R_(m,n) = sqrt(2 log(2 m n))$。]

#proof[在乘积 Rademacher 测度下，每个坐标的前缀带符号和是次高斯的，方差代理为相应的前缀平方和；Chernoff 尾界给出单坐标偏移的指数小概率，再结合高斯超立方体测度下界即可得到所需的符号向量。]

同一类分数超立方体舍入还给出 Bárány–Grinberg 向量平衡：若 $E$ 是 $d$ 维实内积空间，$v_1, ..., v_n in E$ 且 $norm(v_j) <= R$，则存在符号向量使 $norm(sum_j epsilon.alt_j v_j) <= sqrt(d) R$；标准正交基表明该界精确。坐标 $ell_1$ 过滤说明重坐标少于 $n$ 个，故对角情形的前缀界给出与维数无关的界。

#theorem[Beck–Fiala 舍入定理][设 $F in bb(R)^(m times q)$ 的每列 $ell_1$ 范数不超过 $d >= 0$。则存在符号向量 $chi in lr(\{ -1, 1 \})^q$ 使 $norm(F chi)_(infinity) <= 2 d$；若 $d >= 1$，则相应的集合系统偏差不超过 $2 d - 1$。特别地，每个 Beck–Fiala 序列的偏差不超过 $2$。]

#proof[从零向量出发沿 $F$ 的零空间方向移动，使 $F x$ 保持不变；秩–零化度定理保证活跃行数严格小于浮动坐标数，故每步至少有一个坐标到达边界，累积误差由每列的 $ell_1$ 范数控制。]

#theorem[Spencer 六标准差定理][设 $n >= 1$，$A$ 为 $n times n$ 实矩阵且 $abs(A_(i,j)) <= 1$。则存在 $x in lr(\{ -1, 1 \})^n$，使每个行和满足 $abs(sum_j A_(i,j) x_j) <= lambda_(n,n) sqrt(n) <= 6 sqrt(n)$，其中 $lambda_(n,m) = sqrt(22 + 23 / 10 log(n / m))$。因此，若 $abs(cal(A)) <= abs(alpha)$，则 $cal(A)$ 的组合偏差不超过 $6 sqrt(abs(alpha))$。]

#proof[按行和的整数桶把符号向量分组，用 Rademacher 次高斯尾界估计桶的经验熵；熵的次可加性与最大纤维引理给出至少着色一半元素的部分符号向量。取阶段阈值 $lambda_(n,m) sqrt(m)$ 反复迭代这一部分着色步骤即可。]

Marton 运输熵不等式断言：在 $lr(\{0, 1\})^m$ 上赋 Hamming 度量时，任意概率分布 $mu$ 均可与均匀分布耦合，使平均距离的平方不超过 $2 D(mu parallel U_m)$；证明由条件分布的链式法则与 Bernoulli 情形的 Pinsker 不等式 $2 (p - 1/2)^2 <= D(p parallel 1/2)$ 给出。其推论是：基数不小于 $2^m e^(-epsilon.alt m)$ 的子集必含 Hamming 距离为 $sqrt(m)$ 量级的两点。

正交矩阵的子矩阵和满足 Lindsey 引理：若 $H$ 是 $n$ 阶实 Hadamard 矩阵，则 $(sum_(i in A) sum_(j in B) H_(i,j))^2 <= n abs(A) abs(B)$。特别地，当 $A$ 与 $B$ 不交且 $abs(A) = abs(B) > sqrt(n)$ 时，相应子矩阵必同时含 $1$ 与 $-1$；又由 Parseval 恒等式，存在一行的带符号和绝对值至少为 $sqrt(n)$，说明 Spencer 定理的量级不可改进。Sylvester–Walsh 矩阵 $H_j$ 可由二进制内积递归构造，$W_j = (J + H_j) / 2$（$J$ 为全一矩阵）是对称零一矩阵，并满足能量下界 $(2^j) / 4 sum_(k != 0) z_k^2 <= sum_i (W_j z)_i^2$。

线性偏差方面，对任意 $A in [-1, 1]^(n times m)$ 与 $z in [0, 1]^m$，存在 $x in lr(\{0, 1\})^m$ 使 $norm(A (z - x))_(infinity) = O(sqrt(n))$；其 $p$ 加权版本不超过 $161 sqrt(n)$，且把 $p$ 换成 $1 - p$ 时数值不变。证明先用秩–零化度把浮动坐标数降到 $n$ 以内，再逐位舍入。Spencer 超饱和定理进一步说明：满足每行带符号和不超过 $C sqrt(n log(m / n + 2))$ 的符号向量至少有 $(2 - delta(C))^n$ 个，其中 $delta(C) > 0$ 且 $lim_(C -> infinity) delta(C) = 0$。

复数情形中，相应的猜想要求对每个满足 $norm(a_(i,j)) <= 1$ 的 $n times n$ 复矩阵 $a$，存在模为 $1$ 的向量 $x$ 使 $abs(sum_j x_j a_(i,j)^*) <= sqrt(n)$；$n <= 2$ 的情形已无条件成立，而复 Hadamard 矩阵给出 $sqrt(n)$ 的下界。

#theorem[在线部分着色][存在一个在线随机过程：给定 $v_0, ..., v_(m-1) in bb(R)^D$ 与阈值 $T > 0$，它逐步决定保留或丢弃当前向量，使被保留向量的每个前缀和范数不超过 $T$，且丢弃概率由 $norm(v_i)$ 与 $T$ 的比值显式控制。若所有 $norm(v_i) <= 1$，则迭代该过程得到完全着色，其带符号和不超过 $T + (2 pi) / log 2 dot log(2 m)$。]

#proof[取一维 Dirichlet 余弦基态波 $psi_L (x) = L^(-1/2) cos(pi x / (2 L))$（在 $[-L, L]$ 外为零），其张量化密度给出 $[-L, L]^D$ 上的概率测度；Rademacher 提议的 Metropolis–Hastings 步保持该测度不变，并用 $L^2$ Fisher 信息全变差偏移界控制拒绝概率。]

把这一在线过程与独立 Bernoulli 子集测度结合，迭代稀疏化给出随机化的 Beck 转移，常数由 $2 pi + (2 pi) / log 2$ 控制。Bansal–Jiang 的半正定规划方法从另一方向给出满足对角占优约束的半正定协方差矩阵，其谱采样分布具有单位向量支撑、零均值与精确的二阶矩。
