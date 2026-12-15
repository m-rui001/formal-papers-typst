== 极小作用与亚纯函数的逃逸集

设幺半群 $M$ 作用于紧 Hausdorff 空间 $X$，记相映射 $tau_m(x)=m dot x$。在紧 Hausdorff 均匀空间上，两点 $x,y$ 称为近端，如果对每个均匀邻域 $V$，存在 $m in M$ 使 $(m dot x,m dot y) in V$；若近端推出相等，则称作用为远端。$X$ 的极小集是非空闭 $M$-不变子集，且不含真非空闭 $M$-不变子集；点 $x$ 为几乎周期点，如果它沿 $M$ 回到任意邻域的返回时间集相对稠密。

#definition[Ellis 包络半群][
设 $X$ 为紧 Hausdorff 空间。作用的 Ellis 包络半群为
$ E(M,X)=overline(lr(\{ tau_m | m in M \})) subset.eq X^X, $
赋逐点拓扑。它对映射复合构成紧 Hausdorff 右拓扑幺半群。对包络半群的乘法，左理想指满足 $E(M,X) dot.op L subset.eq L$ 的非空子集，极小左理想是其下的极小者。
]

#theorem[极小左理想与轨道闭包][
每个极小左理想 $L subset.eq E(M,X)$ 含有幂等元 $u=u dot.op u$，且 $p u=p$ 对所有 $p in L$ 成立。对任意 $x in X$，有
$ overline(cal(O)_M(x))=lr(\{ p(x) | p in E(M,X) \}). $
并且 $L(x)=lr(\{ p(x) | p in L \})$ 是极小集；反之，每个极小集都可这样得到。
]

#theorem[Auslander–Ellis 与远端刚性][
设 $M$ 逐点连续作用于紧 Hausdorff 均匀空间 $X$。两点 $x,y$ 近端当且仅当存在 $p in E(M,X)$ 使 $p(x)=p(y)$。每个 $x in X$ 都近端于其轨道闭包中的一个几乎周期点。若作用为远端，则 $E(M,X)$ 的唯一幂等元是恒等映射，所有轨道闭包都是极小集，且极小集构成 $X$ 的划分。
]

若作用一致等度连续，则包络半群中的映射也一致等度连续，复合与求值联合连续。当 $M$ 为群时，$E(M,X)$ 是紧 Hausdorff 拓扑群，每个元素都是 $X$ 的自同胚；极小一致等度连续群作用是合并的，每个连续等变自映射自动为自同胚。若群交换，则求值映射 $p mapsto p(x_0)$ 给出 $E(G,X)$ 与 $X$ 的同胚，且连续等变自映射由唯一包络元给出。更一般地，每个拓扑群都有唯一的普遍极小流，正则超滤子空间给出了普遍 ambit 的显式模型；普遍 ambit 间的态射由基点像唯一决定，从紧空间到 Hausdorff ambit 的态射自动满射。极小性沿因子与几乎一一扩张传递；一致等度连续作用的 Hausdorff 因子是开映射并具有唯一不变概率测度。对极小群作用，连续上闭链是连续上边界当且仅当它在一个点沿群的取值有界；离散情形即极小同胚的 Birkhoff 和判据。

转到亚纯函数。设 $f:bb(C)->bb(C)$ 在 $bb(C)$ 上亚纯，记 $m_f(a)$ 为 $a$ 处的极点重数。

#definition[类 $cal(B)$、逃逸集与极点级数][
由有限临界值与有限渐近值组成的奇异值集若有界，则称 $f$ 属于 Eremenko–Lyubich 类 $cal(B)$。若点 $z$ 的前向轨道始终不为极点且 $abs(f^n(z))->infinity$，则称 $z$ 为逃逸点；所有逃逸点组成逃逸集 $cal(I)(f)$。对极点 $a$，记 $c_f(a)$ 为主部系数，置
$ sigma_f(a)=abs(c_f(a))^(1/m_f(a)). $
给定极点集 $S$ 与 $mu>=1$，称
$ sum_(a in S without \{0\}) lr(frac(sigma_f(a), abs(a)^(1+1/mu)))^t $
收敛的下确界为极点级数临界指数 $delta(f,S,mu)$。
]

对类 $cal(B)$ 的极点，外原像的连通分支构成极点轨道；适当提高阈值后，每个极点轨道双全纯等价于左半平面，包含唯一极点，互不相交且闭包紧。若 $infinity$ 不是亚纯渐近值，则这些轨道耗尽外原像。由 Koebe 四分之一估计与逆分支延拓，所有 $f in cal(B)$ 的极点级数在 $t=2$ 时收敛，故对无限 $S$ 与 $mu>=1$ 有 $0<=delta(f,S,mu)<=2$。若 $f$ 有有限 Nevanlinna 级 $rho$，则上界改进为 $delta(f,S,mu)<=2 mu rho/(2+mu rho)$。

#theorem[Barański–Schubert 全维数定理][
设 $f$ 是类 $cal(B)$ 的超越亚纯函数，具有有限 Nevanlinna 级，且 $infinity$ 是 $f$ 的亚纯渐近值。则
$ op("dimH") cal(I)(f)=2. $
对任意实数 $R$，集合 $lr(\{ z in cal(I)(f) | op("liminf")_(n->infinity) abs(f^n(z))>=R \})$ 也具有 Hausdorff 维数 $2$。
]

#corollary[维数不足的后果][
若类 $cal(B)$ 的有限级超越亚纯函数满足 $op("dimH") cal(I)(f)<2$，则 $infinity$ 不是 $f$ 的亚纯渐近值，且 $f$ 有无穷多个极点。反之，具有有限多个极点的此类函数，其逃逸集和每个阈值大集都有维数 $2$。
]

这些条件不可去掉：线性压缩 $f(z)=z/2$ 属于类 $cal(B)$ 且以 $infinity$ 为渐近值，但非超越，逃逸集为空；函数 $g(z)=(e^z-1)^(-1)$ 是有限级超越类 $cal(B)$ 函数，却不以 $infinity$ 为渐近值，其逃逸集维数严格小于 $2$。另一方面，$f(z)=2z$ 的逃逸集为 $bb(C) without \{0\}$，而指数函数的逃逸集具有全维数 $2$。
