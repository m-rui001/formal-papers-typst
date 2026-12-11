== 度量丢番图逼近与稀疏算子序列的避免集

设 $iota$ 为有限指标集，记 $n$ 为其元素个数，$psi : bb(N) -> bb(R)$。第 $q$ 层的共振加厚格点集定义为
$ cal(A)_iota(psi, q) = lr(\{ theta in bb(R)^iota : exists p in bb(Z)^iota, forall i in iota, abs(q theta_i - p_i) <= psi(q) \}) , $
同时 $psi$-可逼近集为其上极限 $cal(W)_iota(psi) = op("limsup")_(q -> infinity) cal(A)_iota(psi, q)$。向量 $theta$ 的同时丢番图指数 $omega(theta)$，是使 $theta$ 属于幂律速率 $psi(q) = q^{-tau}$ 所对应可逼近集的那些 $tau$ 的上确界。

#definition[稀疏序列与避免集][设 $E$ 与 $F$ 为实赋范空间。称有界线性算子序列 $(M_k)_(k >= 0)$，$M_k : E -> F$，为稀疏的，若 $norm(M_0) > 0$ 且存在 $r > 1$ 使 $r norm(M_k) <= norm(M_(k+1))$ 对一切 $k$ 成立；此时 $norm(M_k) >= r^k norm(M_0)$，因而范数严格递增且趋于无穷。给定子集序列 $Z_k subset F$，定义避免集
$ tilde(E)(M, Z) = lr(\{ x in E : op("inf")_(k >= 0) op("dist")(M_k x, Z_k) > 0 \}) , $
其中 $op("dist")$ 为点到集合的距离。]

#theorem[稀疏避免定理][设 $(M_k)$ 为从 $bb(R)^n$（$n >= 1$）到实赋范空间 $F$ 的有界线性算子的稀疏序列，$(Z_k)$ 为 $F$ 中一致 $rho$-分离的子集序列，$rho > 0$。则 $tilde(E)(M, Z)$ 非空，即存在 $x$ 与 $delta > 0$ 使 $op("dist")(M_k x, Z_k) >= delta$ 对一切 $k$ 成立。实矩阵序列的情形是它的特例。]

#proof[在坐标立方体上估计 $M_k$ 的坏集：沿达到算子范数的方向取一维仿射直线，伸缩比 $R$ 把落在目标集 $rho$-邻域内的参数测度压到与 $rho / R$ 成比例的常数以下，再用 Fubini 定理提升到立方体。逐层嵌套这些立方体可得坏集测度严格小于立方体体积，故其补集非空。]

两个假设都不可省：取 $M_k x = 2^k x_0$ 而 $Z_k = { m / (k+1) : m in bb(Z) }$，分离性随 $k$ 退化，结论不成立；取 $M_k = 0$ 而 $Z_k = bb(Z)$，则避免集为空。

#theorem[收敛的 Khintchine–Groshev 定理][若 $psi(q) >= 0$（$q >= 1$）且 $sum_(q=1)^infinity psi(q)^n < infinity$，则 $cal(W)_iota(psi)$ 的 Lebesgue 测度为零。]

#proof[第 $q$ 层共振集在单位立方体中的测度由 $psi(q)^n$ 的常数倍控制，级数收敛时由 Borel–Cantelli 引理即得。]

对幂律速率 $psi(q) = q^{-tau}$，这一结论与 Dirichlet 定理合起来给出二分：$tau <= 1/n$ 时每个向量都可逼近，$tau > 1/n$ 时可逼近集测度为零。特别地，对几乎处处的 $theta in bb(R)^iota$ 有 $omega(theta) = 1/n$。对线性形式，几乎处处的 $theta$ 与 $1$ 不满足任何非平凡整数线性关系，且齐次线性形式丢番图指数几乎处处等于 $n$。非齐次情形中，收敛的 Khintchine–Groshev 定理无需单调性：$sum_(q >= 1) q^(n-1) psi(q)^m < infinity$ 蕴含相应可逼近集测度为零；非平行整数向量对应的目标集两两独立，可逼近集在正整数伸缩下测度不变。

#theorem[Jarník–Besicovitch 维数上界][设 $tau > 1/n$。则对每个 $s > (n+1)/(tau+1)$，速率 $q^{-tau}$ 对应的同时可逼近集的 $s$ 维 Hausdorff 测度为零，从而其 Hausdorff 维数不超过 $(n+1)/(tau+1)$；同时丢番图指数为无穷的向量构成的集合维数为零。]

#proof[用第 $q$ 层共振集作覆盖，其直径与个数分别由 $q^{-(tau+1)}$ 与 $q^n$ 控制，$s$ 维 Hausdorff 测度的上界级数在 $s > (n+1)/(tau+1)$ 时收敛。]

一维时维数可以算准：$cal(J)(beta)$ 为满足 $abs(x - p/q) <= q^{-(2+beta)}$ 的既约分数 $p/q$ 有无穷多个的 $x$ 构成的集合，其 Hausdorff 维数恰为 $2/(2+beta)$，临界维数处的 Hausdorff 测度为无穷。只允许奇数分母所得的集合 $cal(J)_"odd"(beta)$ 维数不变，因为相邻收敛分母互素且不可能同时为偶数，故每个无理数有无穷多个奇分母收敛。Liouville 数构成的集合维数为零。

Kaufman 的测度如下构造。取块半长 $ell >= 2$，字母表由长度为 $2 ell$、数字取自 $lr(\{1, dots, 4 ell\})$ 且首末数字为 $2$ 的连分数数字块组成；块 $b$ 的权重取 $q_(2 ell)(b)^{-2}$，其中 $q_(2 ell)(b)$ 是相应连分数的分母。配分函数有统一正下界 $1/162$，故可在块路径空间上取乘积概率测度，再经连分数求值推前到实轴，得到支撑在 $[0,1]$ 中坏可逼近数的紧子集上的概率测度 $mu_ell$。

#theorem[Kaufman 测度的 Frostman 界][对每个 $rho' in (0,1)$，存在 $ell >= 2$，使每个有限块词 $u$ 的柱集概率不超过 $q(u)^{-2 rho'}$，其中 $q(u)$ 为 $u$ 的连分数分母；此时存在常数 $C_ell > 0$，使 $mu_ell([a, b]) <= C_ell (b - a)^(rho')$ 对一切 $a <= b$ 成立。]

#proof[在分母首次达到尺度 $R$ 的无前缀停止割上作自相似的积分分解；Möbius 柱参数化给出柱集像的直径由 $q(u)^{-2}$ 控制，对停止割求和即得区间界。]

最后考虑互素限制。互素共振集为 $cal(A)^op("cop")(psi, q) = lr(\{ x : exists a in bb(Z), op("gcd")(a, q) = 1, abs(q x - a) <= psi(q) \})$，其上极限记作 $cal(W)^op("cop")(psi)$。当 $0 <= psi(q) <= 1/2$ 时，第 $q$ 层集合在 $[0,1)$ 上的测度恰为 $2 phi(q) psi(q)/q$。

#theorem[Duffin–Schaeffer 二分律][设 $psi(q) >= 0$（$q >= 1$）。若 $sum_(q=1)^infinity phi(q) psi(q)/q < infinity$，则 $cal(W)^op("cop")(psi) inter [0, 1)$ 的 Lebesgue 测度为零；若该级数发散，则其测度为 $1$。]

#proof[收敛方向由第 $q$ 层测度的精确公式与 Borel–Cantelli 引理得到。发散方向用最大公约数图的迭代：在以 $phi(q) psi(q)/q$ 为顶点权的二部图上极大化障碍质量泛函，得到不可再改进的子图；对图外的素数 $p$，顶点质量集中在单一 $p$-进赋值上，否则单素数分裂的 $ell^{3/5}$ 耦合与二进块压缩可严格改进边质量。尾部素数倒数得分与 Mertens 筛界控制偏离集中赋值的顶点质量；结合中国剩余定理计数、基本引理筛给出的 Pollington–Vaughan 重叠上界与单分母的 Paley–Zygmund 下界，得到重叠层级上边质量的指数衰减，二阶矩方法遂给出满测度。]

作为对照，1941 年的经典发散定理在附加的部分和比较条件下成立，而去掉 $phi(q)/q$ 权重的相应陈述有反例。以素数倍数为分母的逼近集在指数 $2$ 处有满测度，经质量转移可得指数 $mu > 2$ 时的 Hausdorff 维数下界 $2/mu$。
