== 恰当度量、扭量纤维化、邻近结构与选择原理

若度量空间的每个闭球都紧，则称该空间是恰当的。恰当度量空间必完备、局部紧、豪斯多夫、$sigma$-紧且第二可数；反之，相容的恰当度量所要求的拓扑条件恰是局部紧、豪斯多夫与第二可数。

#theorem[Vaughan 恰当度量定理][设 $E$ 是局部紧、豪斯多夫且第二可数的拓扑空间，则 $E$ 上存在与原拓扑相容的度量，使 $E$ 成为恰当度量空间。]

#proof[此时 $E$ 的单点紧化可度量化。记 $rho(x) = d(x, infinity)^(-1)$，它恒正，且沿余紧滤子趋于 $+infinity$。令
$ d_V (x, y) = d(x, y) + abs(rho(x) - rho(y)) $
则 $d_V$ 是度量，其球邻域给出的拓扑与原拓扑一致。$d_V$ 的闭球含于紧化中一个闭球与 $rho$ 的一个水平集的交，该交集紧且不含无穷远点，故闭球在 $E$ 中紧。]

对可度量空间，条件可减弱为局部紧且 $sigma$-紧。两个条件都不可省：$bb(Q)$ 豪斯多夫且第二可数，却非局部紧；赋离散拓扑的 Cantor 空间局部紧且可度量，却不可数。开区间 $(0, 1)$ 在欧氏子空间度量下不是恰当的，因为以 $1/2$ 为心、半径 $1/2$ 的闭球就是整个非紧区间；但它可改赋相容的恰当度量。

把四元数体 $bb(H) = bb(C) plus.o upright(j) bb(C)$ 看成二维右 $bb(C)$-向量空间，四元数 Hopf 商 $S^(4n+3) -> bb(H)P^n$ 便分成两步：先对复单位球面按左圆作用取商，再作投影。

#theorem[扭量投影][由上述分解得到的扭量投影 $pi_"tw" : bb(C)P^(2n+1) -> bb(H)P^n$ 是满的开商映射，其纤维同胚于 $bb(C)P^1$；右乘虚四元数单位诱导 $bb(C)P^(2n+1)$ 的一个自同胚。]

#definition[覆盖类][设 $cal(U) subset cal(P)(X)$ 满足 $union.big cal(U) = X$ 且 $X in.not cal(U)$，称其为真覆盖。若每个点属于无穷多个成员，称其为大覆盖；若每个有限子集含于某个成员，称其为 $omega$-覆盖；若它无限且每个点只漏掉有限多个成员，称其为 $gamma$-覆盖；若它是大覆盖，且任意两点的点星之差至少有一个有限，称其为 $t$-覆盖。]

在非空载体上，这些类构成层级 $Gamma subset.eq T subset.eq Omega subset.eq Lambda subset.eq cal(O)$，各层严格。删去有限多个成员不改变大覆盖、$omega$-覆盖、$gamma$-覆盖与 $t$-覆盖；正则空间中每个真开覆盖与每个开 $omega$-覆盖都可收缩。

选择原理 $S_1 (cal(F), cal(G))$ 要求对 $cal(F)$ 中的每个序列选出 $x_n in U_n$，使所得点集属于 $cal(G)$；$S_"fin"$ 允许每步选有限集并取其并，$U_"fin"$ 则把目标换成各步所选并集组成的族。相应的无限对策中，若 Bob 有必胜策略或 Alice 无必胜策略，则该选择原理成立。层级之间可互相化归：当 $Phi$ 对有限集过滤封闭时，$S_1 (Phi, cal(O)(cal(A)))$ 等价于 $S_1 (Phi, Lambda(cal(A)))$；在二元交封闭时 $S_"fin" (Omega, Gamma)$ 等价于 $S_1 (Omega, Gamma)$。

#theorem[性质 $(gamma)$][每个开 $omega$-覆盖都含有开 $gamma$-子覆盖，这等价于空间有性质 $(gamma)$。每个可数空间有性质 $(gamma)$；非空的 $T_1$ 空间若有性质 $(gamma)$，则是 Rothberger 空间。对 Tychonoff 空间 $X$，$X$ 有性质 $(gamma)$ 当且仅当连续函数空间 $C_p (X)$ 是 Fréchet–Urysohn 空间。在 Martin 公理下，基数小于连续统的第二可数空间都有性质 $(gamma)$。]

对覆盖 $cal(U)$ 与子集 $A$，星 $op("St")(A, cal(U))$ 是所有与 $A$ 相交的成员的并。强星型选择原理要求每步选有限集或一点，使各步的星之并覆盖全空间；绝对强星型版本还要求所选点落在给定的稠密子集中。每个可数空间是选择性强星 Rothberger 的，不可数离散空间不是强星 Menger 的，豪斯多夫空间紧可数当且仅当它强星紧。星型性质之间的分离由删去角点的 BCKM 板给出：在不可数离散空间 $D$ 的单点紧化与 $[0, abs(D)^+]$ 的乘积中删去 $(infinity, abs(D)^+)$，所得 Tychonoff 空间是星型 Rothberger 的，却既非强星 Menger 也非强星 Rothberger。

Čech 邻近是 $cal(P)(X)$ 上的对称关系，对有限并分配，$A zeta B$ 蕴含 $A$、$B$ 非空，且 $A inter B != emptyset$ 蕴含 $A zeta B$；若再有分裂公理，即 $not(A zeta B)$ 时存在 $E$ 使 $not(A zeta E)$ 且 $not(E^c zeta B)$，则称其为 Efremovič 邻近。primal 是不含 $X$、对包含向下封闭、且交属于它时必有一因子属于它的子集族。相对于 primal $cal(P)$ 的局部函数 $A^diamond (cal(P))$ 由“每个含 $x$ 的开集 $U$ 都满足 $(U inter A)^c in cal(P)$”刻画，而 $A union A^diamond (cal(P))$ 是 Kuratowski 闭包算子。

#theorem[邻近诱导的拓扑][Čech 邻近 $zeta$ 的闭包算子 $op("cl")_zeta (A) = lr(\{ x | lr(\{ x \}) zeta A \})$ 给出拓扑 $tau_zeta$，且 $zeta$ 分离当且仅当 $tau_zeta$ 是 $T_1$ 的。Efremovič 邻近的 $delta$-邻域恰为 $tau_delta$ 的拓扑邻域，相对于 $delta$ 的 primal 局部函数与拓扑局部函数一致。primal 与滤子、集合理想分别对偶；Leader 乘积邻近使坐标投影与配对映射具有泛性质，而在紧豪斯多夫空间之间邻近连续恰好等价于连续。]

Mrówka–Isbell 空间 $Psi (cal(A))$ 由几乎不相交族 $cal(A)$ 构造：自然数是孤立点，余点 $A$ 的基本邻域形如 $lr(\{ A \}) union (A without F)$，$F$ 为有限集。它总是 Hausdorff、零维、可分且完全正则；$cal(A)$ 极大时它弱紧，对任何无限族它都不紧可数。Luzin 序列给出基数为 $aleph_1$ 的几乎不相交族。Baire 空间上的控制数与支配数满足 $aleph_0 < frak(b) <= frak(d) <= frak(c)$，$op("MA")(kappa)$ 蕴含 $kappa < frak(b)$，而在 $op("MA")(aleph_1)$ 下有 $2^(aleph_0) = 2^(aleph_1)$。拟正规收敛要求误差由一个趋于 $0$ 的数列统一控制；完全正规空间是 QN-空间当且仅当每个 Borel 可测映射 $X -> bb(N)^bb(N)$ 的值域最终有界。可分性方面，$M$-可分蕴含可分，$H$-可分蕴含 mH-可分，而 $omega_1$ 不是 $M$-可分的。
