== Minkowski 含量与抛物型 Hausdorff 测度

设 $S subset.eq bb(R)^n$。对 $epsilon > 0$，记 $N_epsilon(S)$ 为 $S$ 的闭 $epsilon$-邻域，即 Minkowski 香肠，并令
$ gamma_x = frac(pi^(x/2), Gamma(x/2 + 1)) $
为 $x$ 维欧氏单位球的体积常数；于是 $gamma_0 = 1$，$gamma_2 = pi$，而 $bb(R)^n$ 中半径为 $r$ 的闭球的体积恰为 $gamma_n r^n$。集合 $S$ 的 $d$ 维 Minkowski 比值是 $op("vol")(N_epsilon(S)) / (gamma_(n-d) epsilon^(n-d))$；去掉因子 $gamma_(n-d)$ 得到的未规范化比值与它只相差一个依赖于 $n - d$ 的正因子。

#definition[Minkowski 含量与 Minkowski–Bouligand 维数][
设 $S subset.eq bb(R)^n$，$d in bb(R)$。沿 $epsilon -> 0^+$ 取上述比值的上极限与下极限，分别得到 $S$ 的上、下 $d$ 维 Minkowski 含量 $overline(M)_d(S)$ 与 $underline(M)_d(S)$。若二者都等于 $c$，则称 $S$ 的 $d$ 维 Minkowski 含量为 $c$，这等价于 Minkowski 比值在 $epsilon -> 0^+$ 时收敛。若 $underline(M)_d(S) > 0$ 且 $overline(M)_d(S) < infinity$，则称 $S$ 是 $d$-Minkowski 非退化的。上 Minkowski–Bouligand 维数是使未规范化 $delta$ 维比值沿 $epsilon -> 0^+$ 趋于 $0$ 的指数 $delta >= 0$ 中的最小者，下维数是使同一比值的下极限趋于无穷的指数的上确界。
]

这些量具有常用的稳定性：下含量不超过上含量，上含量对包含关系单调并且对取闭包不变；闭邻域的体积在正位似下按 $x^n$ 缩放；有限个非退化集合的并仍非退化，而非退化集合本身非空且满足 $0 <= d <= n$。Kneser–Stachó 单调性断言，当 $x >= 1$ 时 $op("vol")(N_(x epsilon)(S)) <= x^n op("vol")(N_epsilon(S))$，当 $0 < x <= 1$ 时不等号反向；因此闭邻域体积被 $epsilon^(n-d)$ 的常数倍从两侧控制，恰好等价于 $S$ 的 $d$-Minkowski 非退化性。

#theorem[体积夹逼与盒维数等价][
设 $N(S, epsilon)$ 为覆盖 $S$ 所需的半径 $epsilon$ 的闭球的最小个数。则对任意 $epsilon > 0$，
$ N(S, 2 epsilon) gamma_n epsilon^n <= op("vol")(N_epsilon(S)) <= N(S, epsilon) gamma_n (2 epsilon)^n $。
因此 $S$ 的上、下 Minkowski–Bouligand 维数分别等于其上、下盒计数维数；特别地，$d$-Minkowski 非退化集的上盒维数为 $d$。
]
#proof[下界把覆盖球的体积相加，并利用这些球都落在 $N_epsilon(S)$ 中；上界则把 $N_epsilon(S)$ 放入各覆盖球的 $2 epsilon$-邻域。两侧的体积渐近阶相同，故两种维数一致。]

非退化性在双 Lipschitz 映射下不变，这一结论对任意两个欧氏空间之间的映射成立，并可特别用于 $bb(R)$ 到 $bb(R)^n$ 的嵌入。直线与一维欧氏空间之间的标准等距同构保持闭邻域的体积，因而把直线上的计算搬到任意欧氏空间中。

#example[幂序列][
对 $alpha > 0$，取 $E_alpha = lr(\{ k^(-alpha) | k in bb(N), k >= 1 \}) subset.eq bb(R)$。则 $E_alpha$ 是 $frac(1, alpha + 1)$-Minkowski 非退化的，上盒维数为 $frac(1, alpha + 1)$，规范化 Minkowski 含量为
$ (frac(2, alpha sqrt(pi)))^(frac(alpha, alpha + 1)) (alpha + 1) Gamma(frac(alpha, 2(alpha + 1)) + 1) $。
]

均匀自相似 Cantor 集给出另一种精确计算。设 $N >= 2$，$0 < r < 1/N$，$s = frac(1 - N r, N - 1)$，$d = -frac(op("log") N, op("log") r)$。由 $N$ 个形如 $r x + j(r+s)$ 的相似映射生成的集合 $E_(N, r) = inter.big_k E_k subset.eq [0, 1]$，在每个几何壳层 $s r^(k+1)/2 <= epsilon <= s r^k / 2$ 上有精确的邻域体积公式，由此得到未规范化上含量 $2 N (s/2)^d frac(1 - r, 1 - N r)$ 与下含量 $frac(2, 1 - d) (frac(1 - d, 2 d))^d$；二者严格不等，说明 Minkowski 含量一般并不存在。对轮廓函数 $g(t) = (s/2)^(d-1) t^(d-1) + 2 (s/2)^d t^d$ 应用权重为 $1 - d$ 与 $d$ 的加权算术–几何平均不等式，即得下含量的界，并在临界点 $t^* = frac(1 - d, d s) > 1$ 处取等。中三分 Cantor 集是 $N = 2$、$r = 1/3$ 的特例。

对于嵌入 $bb(R)^n$ 的单位立方体 $K_m = [0,1]^m times lr(\{ 0 \})^(n-m)$（$m <= n$），Steiner 公式给出精确的邻域体积 $sum_(k=0)^m binom(m, k) 2^(m-k) gamma_(n-k) epsilon^(n-k)$，其中 $binom(m, k) 2^(m-k)$ 是 $m$ 维立方体的 $k$ 维面的个数；其首项表明 $K_m$ 的规范化 $m$ 维 Minkowski 含量为 $1$，上盒维数为 $m$。

#definition[抛物型 Hausdorff 测度与维数][
在时空 $bb(R) times bb(R)^d$ 上赋予乘积的欧氏度量。给定 $alpha > 0$，闭 $alpha$-抛物柱体是形如 $[t, t+c] times product_(j=1)^d [x_j, x_j + c^(1/alpha)]$ 的集合，其中 $0 < c <= 1$。对 $beta >= 0$，令 $Phi_alpha^beta(A)$ 为 $A$ 的所有可数柱体覆盖上 $sum_k c_k^beta$ 的下确界；再对尺度取上确界即得 $alpha$-抛物型 $beta$-Hausdorff 外测度 $cal(P)^beta_alpha$，它由 Carathéodory 构造诱导出度量外测度。抛物型 Hausdorff 维数 $op("dim")_(cal(P)^alpha)(A)$ 是使 $cal(P)^beta_alpha(A) = 0$ 的最小 $beta$。
]

含量与外测度的零点相同，抛物型维数对可数并稳定，并且时空中的每个子集都有有限的抛物型维数。Peres–Sousi 引入的 $H$-抛物型含量用同一族柱体而以 $H$ 重新标度指数，其维数与 $op("dim")_(cal(P)^alpha)$ 之间满足一个只依赖于 $H$ 的缩放关系，其中 $0 < H <= 1$。

#theorem[与 Hausdorff 维数的比较及切片公式][
对任意 $A subset.eq bb(R) times bb(R)^d$ 与 $alpha > 0$，有 $op("dim")_H A <= op("dim")_(cal(P)^alpha) A$；当 $0 < alpha <= 1$ 时还有
$ op("dim")_H A <= alpha op("dim")_(cal(P)^alpha) A + (1 - alpha) $，$ op("dim")_(cal(P)^alpha) A <= op("dim")_H A + (frac(1, alpha) - 1) d $。
特别地，$alpha = 1$ 时抛物型维数与 Hausdorff 维数相等。若 $C in bb(R)^d$，$T subset.eq bb(R)$，则当 $d >= 1$ 时
$ op("dim")_(cal(P)^alpha)(T times lr(\{ C \})) = max(alpha, 1) op("dim")_H T $。
]
#proof[比较不等式来自柱体与球之间的尺度换算；切片公式把 $T$ 的 $delta$-覆盖与柱体覆盖互相转换，并用到时间投影上的 Hausdorff 测度下界。]

两个反例说明比较界不能改进：单点的 $2$-抛物型维数为 $0$，而 $S = lr(\{ (t, 0) | t in [0, 1] \})$ 满足 $op("dim")_H S = 1$ 而 $op("dim")_(cal(P)^2) S = 2$，即抛物型维数可以严格大于 Hausdorff 维数。

#theorem[抛物型 Frostman 引理][
设 $alpha > 0$，$beta >= 0$，$E subset.eq bb(R) times bb(R)^d$ 为解析集（特别地，Borel 集），且 $cal(P)^beta_alpha(E) > 0$。则存在支撑于 $E$ 的 Borel 概率测度 $mu$ 与常数 $C > 0$，使对每个尺度为 $c$ 的 $alpha$-抛物柱体 $P$ 都有 $mu(P) <= C c^(beta / max(alpha, 1))$；当 $0 < alpha <= 1$ 时指数就是 $beta$。若 $beta < op("dim")_(cal(P)^alpha) E$，同样结论成立。
]
#proof[先在紧集上作标准的极大分离小球构造，再由解析集的内正则性取出正测度的紧子集；阈值情形通过选取略大的指数并应用单调性归入前一情形。]

上述指数是精确的：在 $bb(R) times bb(R)$ 中，单位时间段 $[0, 1] times lr(\{ 0 \})$ 支撑一个满足 $c^(1/2)$ 衰减的 Borel 概率测度，而单点不支撑任何正指数的衰减界。
