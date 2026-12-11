== 经验过程：一致收敛、复杂度与 VC 理论

设 $(Omega, cal(F), P)$ 为概率空间，$(X_i)_(i>=1)$ 为取值于可测空间 $E$ 的独立同分布随机元，$hat(P)_n = frac(1, n) sum_(i=1)^n delta_(X_i)$ 为经验测度。对函数类 $cal(F)$，偏差 $norm(hat(P)_n - P)_cal(F) = sup_(f in cal(F)) abs(frac(1, n) sum_(i=1)^n f(X_i) - bb(E) f(X_1))$ 度量经验测度对 $P$ 的一致逼近。

#definition[Carathéodory 被积函数][设 $Theta$ 为伪度量空间。称 $v : E times Theta -> bb(R)$ 为 Carathéodory 被积函数，若对每个 $theta in Theta$，映射 $x |-> v(x, theta)$ 可测，且对每个 $x in E$，映射 $theta |-> v(x, theta)$ 连续。在 $K subset Theta$ 上只需对 $theta in K$ 可测并在 $K$ 上连续。记 $Delta_K(x) = sup_(theta in K) abs(v(x, theta))$。]

当 $K$ 紧时，包络 $Delta_K$ 可测（取 $K$ 的可数稠密子集即可，无需 $Theta$ 可分），且 $theta |-> bb(E)[v(X_1, theta)]$ 在 $K$ 上连续。

#theorem[紧参数集上的一致强大数定律][设 $v$ 为 Carathéodory 被积函数，$K subset Theta$ 非空紧，并存在可积函数 $Delta$ 使 $abs(v(x, theta)) <= Delta(x)$ 对一切 $theta in K$ 成立。若 $(X_i)$ 两两独立同分布，则几乎必然有 $sup_(theta in K) abs(frac(1, n) sum_(i=1)^n v(X_i, theta) - bb(E)[v(X_1, theta)]) -> 0$。]

#proof[紧子空间可分，故可取可数稠密子集把上确界化为可数上确界；局部振动的期望沿半径趋于零由控制收敛得到，再结合独立和的强律与紧性拼合。]

紧性与可积包络均不可去：$v(x, theta) = theta / x$ 在 $[0, 1]$ 上是 Carathéodory 被积函数，但在 $(0, 1)$ 上均匀抽样时没有可积包络，经验均值在 $theta = 1$ 处发散；$v(u, theta) = theta u$ 在非紧的 $bb(R)$ 上局部可支配却不一致收敛。若 $Theta$ 局部紧且第二可数，则局部可支配性已足够，且存在单一零测集使上述收敛对一切紧子集同时成立。

Rademacher 复杂度是控制这类偏差的主要工具。设 $epsilon_1, dots, epsilon_n$ 为独立 Rademacher 符号，$x = (x_1, dots, x_n)$ 为样本，定义 $hat(frak(R))_x (cal(F)) = bb(E)_epsilon [ sup_(f in cal(F)) frac(1, n) sum_(i=1)^n epsilon_i f(x_i) ]$；在求和前取绝对值并对 $x$ 按乘积测度取期望，即得绝对值版本与总体版本。对可数有界类，对称化把总体偏差的期望控制为经验 Rademacher 复杂度期望的两倍；Ledoux–Talagrand 收缩原理断言若 $phi$ 为 $L$-Lipschitz 映射，则 $hat(frak(R))_x (phi compose cal(F)) <= L hat(frak(R))_x (cal(F))$，其向量值形式带有不可改进的 $sqrt(2)$ 因子；Massart 的有限类最大不等式给出 $bb(E)_epsilon [sup_(f in cal(F)) sum_i epsilon_i f(x_i)] <= r sqrt(2 log abs(cal(F)))$，其中 $r$ 为 $cal(F)$ 在 $bb(R)^n$ 中的欧氏半径；复杂度在有界类上对凸包不变。

#definition[VC 维数与增长函数][设 $cal(C) subset cal(P)(alpha)$。若对任意 $T subset S$ 存在 $C in cal(C)$ 使 $S inter C = T$，则称 $cal(C)$ 打散 $S$；若 $cal(C)$ 不打散任何含 $d+1$ 个点的有限集，则称其 VC 维数至多 $d$。对样本 $x = (x_1, dots, x_n)$，记迹 $cal(C) lr(|)_x = lr(\{ lr(\{ i | x_i in C \}) | C in cal(C) \})$，增长函数为 $Pi_cal(C)(n) = sup_x lr(|cal(C) lr(|)_x|)$。]

#theorem[VC 类的多项式复杂度][若 $cal(C)$ 的 VC 维数至多 $d$，则对每个 $n$ 有 $Pi_cal(C)(n) <= sum_(k=0)^d binom(n, k) <= (n+1)^d$。对 $1 <= q < infinity$，指示函数类在 $L^q(mu)$ 中的覆盖数至多为 $A_d epsilon^(-2 d)$，其中 $A_d$ 仅依赖于 $d$。于是对非空有限指标集 $kappa$ 有 $bb(E) lr([norm(hat(P)_X - P)_cal(C)]) <= 2 sqrt(frac(2 (d log (abs(kappa) + 1) + log 2), abs(kappa)))$，且存在仅依赖于 $d$ 的常数 $c_d$ 与通用常数 $c$，使当样本量 $k >= frac(1, epsilon^2)(c_d + c log frac(1, delta))$ 时，独立同分布样本以至少 $1 - delta$ 的概率成为 $cal(C)$ 的一致 $epsilon$-逼近。]

#proof[迹数由 Sauer–Shelah–Perles 归纳控制；对有限类应用 Massart 不等式并对可数类作截断；覆盖数的多项式界由随机化与打包论证得到，样本复杂度再由尾界积分推出。]

其直接推论是：可数可测且 VC 维数有限的集合族，其指示函数类是 Glivenko–Cantelli 类。相对 VC 偏差不等式给出更精细的尾界（阈值条件为 $n epsilon^2 >= 5$），并可经有理中心与有理半径的可数逼近提升到欧氏闭球族与同心闭球族，后者 VC 维数至多 $1$。

其他方向的结果可概括如下。Talagrand 的集中不等式比较弱方差与强方差，并在有限类上给出 Bennett 型上尾；Ledoux–Talagrand 的 $psi_alpha$ Orlicz 不等式控制独立和的最大部分和范数。二元链与线性序阈值类的经验 $L^2$ 覆盖数至多 $floor(1 / r^2) + 1$，其期望偏差为 $O(n^(-1/2))$，与维数无关；单位立方体上星偏差的期望为 $O_d(sqrt(N))$；当 $d < 2 s$ 时，多项式加权的 $C^s$ 类的经验上确界均方为 $O(n^(-1))$。一致括号数与内部覆盖数给出筛极值估计的 Bernstein–Bennett 尾界及 $O_P(r_n)$ 收敛速率。星形包络给出有限类与凸包的显式临界半径 $12 B sqrt(log (abs(cal(F)) + 2) / n)$ 与 $12 B sqrt((abs(s) + 1) / n)$。在算法稳定性方面，$gamma$-一致稳定蕴含期望泛化界，而以留一为中心的稳定性函数 $g_i$ 满足补集条件中心化，且 $abs("gen"(s) - frac(1, n) sum_(i=1)^n g_i(s)) <= 2 gamma$。环面上有界 Lipschitz 类则由 Fourier–Fejér 逼近给出 $L (1 + log N) / N$ 的一致误差及相应的 Rademacher 复杂度界。
