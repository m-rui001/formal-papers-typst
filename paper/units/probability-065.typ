== 次高斯链、度量熵与经验过程的集中不等式

设 $H$ 为实 Hilbert 空间，$P$ 为概率测度。随机元 $X$ 称为满足参数 $sigma$ 的次高斯双曲余弦条件，若对每个 $lambda >= 0$，$cosh(lambda norm(X))$ 可积且 $ bb(E) cosh(lambda norm(X)) <= exp(lambda^2 sigma^2 / 2) $。由于 $cosh$ 为偶函数，同一界对一切 $lambda in bb(R)$ 成立。范数几乎处处不超过 $M$ 的随机元满足参数 $M$ 的条件；若随机场的增量在参数集上为 $M$-Lipschitz 的，其增量亦满足该条件。对中心化实随机变量，这一条件与次高斯矩母函数条件等价。

#lemma[Pinelis 一步不等式][对任意 $x, z in H$ 与 $lambda >= 0$，$cosh(lambda norm(x + z))$ 不超过 $cosh(lambda norm(x)) cosh(lambda norm(z))$ 加上由泛函 $ell_(lambda, x)(z) = frac(sinh(lambda norm(x)), lambda norm(x)) lambda^2 chevron.l x, z chevron.r$ 给出的一阶修正项；结合 $e^b - b <= cosh(sqrt(3 / 2) b)$ 可得乘法形式。]

#theorem[Pinelis–Milz 和界][设 $xi_1, ..., xi_N$ 相互独立，$Phi_i$ 为取值于 $H$ 的中心化映射，且 $Phi_i(xi_i)$ 满足参数 $sigma_i$ 的次高斯双曲余弦条件。则 $sum_(i=1)^N Phi_i(xi_i)$ 满足参数为 $sigma_1, ..., sigma_N$ 的平方和的平方根的同一条件，经验平均 $N^(-1) sum_(i=1)^N Phi_i(xi_i)$ 满足相应的 $1/N$ 缩放。]
#proof[对每个 $i$ 将一步不等式作用于 $x = sum_(j < i) Phi_j(xi_j)$ 与 $z = Phi_i(xi_i)$ 并取条件期望；中心化使一阶项消失，余下部分由双曲余弦的乘法结构归纳闭合，可积性同时得到。]

若 $Z_1, ..., Z_N$ 独立、中心化且平方可积，则 $ bb(E) norm(sum_i Z_i)^2 = sum_i bb(E) norm(Z_i)^2 $，此即 Hilbert 空间的勾股恒等式；于是 $bb(E) norm(Z_i)^2 <= v$ 时 $ bb(E) norm(overline(Z)_N)^2 <= v / N $，这给出 Yurinsky 的 $L^2$ 样本均值界。

#theorem[度量熵链界][设 $C$ 为直径不超过 $D$ 的非空集，$x_0 in C$，$G$ 为取值于 Banach 空间的随机场，其增量满足参数 $sigma$ 的次高斯双曲余弦条件。若覆盖数在 $(0, D / 2]$ 上满足 $cal(N)(C, epsilon) <= 2^(c / epsilon)$，则
$ bb(E) sup_(x in C) norm(G(x)) <= bb(E) norm(G(x_0)) + K sigma integral_0^(D / 2) sqrt(log(2 cal(N)(C, epsilon))) dif epsilon $，
其中 $K$ 为普适常数；右端有限，且样本路径在 $C$ 上几乎必然有界。]
#proof[在逐级加密的覆盖网上沿三角不等式展开，每一层的增量由有限族的最大值期望界控制，再对二进尺度求和；覆盖数的指数增长保证熵积分有限。]

应用于独立观测 $Xi_1, ..., Xi_N$ 的经验平均 $hat(G)_N(x) = N^(-1) sum_(i=1)^N G(x, Xi_i)$，取 $H$ 为 Hilbert 空间并在 $x_0$ 处用 Yurinsky 界控制锚点，即得一致期望界；$sigma = 1$ 与直径恰为 $D$ 的情形给出相应的简化形式。

#theorem[Klein–Rio 与 Massart 型集中不等式][设 $X_1, ..., X_n$ 相互独立，$cal(F)$ 为可数非空的中心化可测函数类，$abs(f) <= a$，并令 $Z = sup_(f in cal(F)) sum_(i=1)^n f(X_i)$，$Z_"abs" = sup_(f in cal(F)) abs(sum_(i=1)^n f(X_i))$，$sigma^2 = sup_(f in cal(F)) sum_(i=1)^n bb(E) f(X_i)^2$。则对 $t >= 0$，
$ bb(P)(Z >= bb(E) Z + sqrt(2 sigma^2 t) + 3 a t) <= e^(-t) $，
而对 $eta > 0$，
$ bb(P)(Z_"abs" <= (1 - eta) bb(E) Z_"abs" - sqrt(10.8 sigma^2 t) - (2.5 + 43.2 / eta) a t) <= e^(-t) $。]
#proof[对单个 $f$ 展开指数矩母函数并用有界变量的 Bennett 型界，再对可数类取上确界；Einmahl–Li 形式把偏差项拆成次高斯部分与指数部分，Maximal Bernstein 与 Bousquet 不等式则给出有限时域上最大偏差的同类界。]

集合族 $cal(C)$ 的 VC 维数是被它打散的有限集的最大基数。函数类 $cal(F) subset.eq bb(R)^alpha$ 的伪维数定义为其严格上图 $S_f = lr(\{ (a, t) in alpha times bb(R) | t < f(a) \})$ 所成族的 VC 维数；伪打散与上图族的打散等价。

#theorem[典型类的维数][$bb(R)^d$ 中开或闭仿射半空间的 VC 维数为 $d + 1$，齐次开线性半空间的 VC 维数为 $d$，仿射线性函数类的伪维数为 $d + 1$；闭下正象限族的 VC 维数为 $d$；线性序上至多 $ell$ 个序连通集之并的族的 VC 维数至多 $2 ell$，且该界精确。]
#proof[上界由 Radon 定理给出：$d + 2$ 个点总有 Radon 分割，故不能被凸集且补集亦凸的族打散；下界由标准单纯形的顶点或初始 $2 ell$ 个点给出。]

伪维数不超过 $d$ 且一致有界于 $[-R, R]$ 的函数类，其 $L^1(nu)$ 覆盖数满足 Haussler 界 $ N(epsilon, cal(F), L^1(nu)) <= 2 (frac(4 e R, epsilon) log frac(4 e R, epsilon))^d $；VC 维数不超过 $d$ 的集合族，其经验 $L^2(hat(P)_x)$ 覆盖数由 Dudley–Pollard 界控制。代入截断的 Dudley 熵积分即得无对数因子的界：经验 Rademacher 复杂度与期望一致偏差均不超过 $C sqrt(d / n)$，$C$ 为普适常数。

其余结果沿同一框架展开。非独立同分布样本的 McDiarmid 界与 Gini–VC 对称化给出 $sqrt((d log(n + 1) + log 2) / n)$ 型期望偏差及高斯尾；可实现情形下 Blumer–Ehrenfeucht–Haussler–Warmuth 界给出分布自由的泛化界；星形包、局部化 Rademacher 复杂度与临界半径经二进剥离给出局部化集中不等式；坐标 Lipschitz 类、有界 Lipschitz 类与多面体决策损失类分别给出 $n^(-1/d)$、$n^(-1/2)$ 与 $sqrt(nu log(K + 1) / n)$ 型复杂度界；偏移平方损失的超额风险满足 Bernstein 自界方差不等式并由此得到集中。$L^2(mu)$ 括号数与 Gassiat 对数似然比不等式、Maurey 稀疏化、参数为 $n$ 的 Poisson 分布在众数处至少 $1 / (8 sqrt(n))$ 的质量下界，以及单位超立方体上由 $F_mu$ 钉住的高斯桥与 Davydov–Zitikis 空间中的多元经验过程，构成了相应的辅助工具与极限理论。
