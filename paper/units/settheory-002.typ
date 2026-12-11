== 基数组合学、理想与连续统特征

#definition[基数构造、滤子与理想][
称 $A$ 被 $B$ 吸收，若 $A$ 与 $B$ 的不交并可嵌入 $B$，这等价于 $A times bb(N)$ 可嵌入 $B$。称 $c:lr([alpha]^2) -> alpha$ 为 $kappa$-配对穷尽染色，若对每个满足 $abs(iota) <= kappa$ 的覆盖 $alpha = union.big_(i in iota) U_i$，总有某个 $U_i$ 内的二元组取得全部颜色。独立族要求任意两个不交有限子族的成员及补成员之交均有 $abs(alpha)$ 个元素，独立矩阵要求每行构成满基数分拆且任意有限行的选择具有满基数交。

在线性序 $alpha$ 上定义对角交
$ triangle_(b<a) f(b) = lr(\{a in alpha | forall b<a, a in f(b)\}) $
与对角并
$ nabla_(b<a) f(b) = lr(\{a in alpha | exists b<a, a in f(b)\}) $。
正规滤子是非平凡且对对角交封闭的滤子，正规理想则对应对角并，二者通过
$ J^* = lr(\{S subset alpha | alpha without S in J\}) $
互为对偶；精细正规性还要求滤子包含所有终射线。对理想 $I$，以 $s without t in I$ 定义 $cal(P)(alpha)/I$ 的商序；商完备、模 $I$ 反链及 $lambda$-饱和分别指每个子族有商上确界、正集两两交于 $I$、以及每个模 $I$ 反链的基数小于 $lambda$。闭无界集对有向上确界封闭，平稳集与每个闭无界集相交；菱形、弱菱形、极弱菱形和俱乐部原则以逐点前段族在平稳或余终多个阶段猜中子集、局部染色或余终集。
]

#definition[关系、连续统与局部化][
对二元关系 $r$ 而言，$r$-有界集被某个右侧元素控制，$r$-支配集则能控制每个左侧元素，相应最小基数记为 $frak(b)(r)$ 与 $frak(d)(r)$。连续统特征 $frak(p)$ 是具有强有限交性质而没有无穷伪交的最大家族基数，$frak(h)$ 是交为空的几乎稠密开族族的最小基数，$frak(b)$、$frak(a)$、$frak(s)$ 分别取最终无界序列族、无限极大几乎不交族及分裂族的最小基数。对测度 $mu$，$op("non")(mu)$、$op("cov")(mu)$、$op("add")(mu)$ 分别取非零外测度集、零测度覆盖以及并集非零的零测度族的最小基数；$op("loc")(h)$ 是不能被各层大小不超过 $h(n)$ 的有限集序列最终捕获的序列族之最小基数。真余终数是乘积中严格递增且最终严格支配所有函数的序列，$op("pp")(lambda)$ 是相应乘积之真余终数的上确界，强假设断言每个奇异基数满足 $op("pp")(lambda)=lambda^+$。
]

#proposition[组合构造、正规性与饱和性][
若 $A$ 与 $C$ 的不交并可嵌入 $B$ 与 $C$ 的不交并，则存在 $A_0 subset A$，使 $A_0$ 被 $C$ 吸收而 $A without A_0$ 可嵌入 $B$；对 $n>=1$，有 $n times A arrow.r.hook n times B arrow.r.double.long A arrow.r.hook B$，且若 $m times A$ 与 $n times B$ 等势而 $d=op("gcd")(m,n)$，则 $A$、$B$ 分别等势于 $(n/d) times R$、$(m/d) times R$。若 $alpha$ 无限且 $abs(alpha)^kappa=abs(alpha)$，则存在满射的 $kappa$-配对穷尽染色，并有大小为 $2^(abs(alpha))$ 的独立族及含 $2^(abs(alpha))$ 行的独立矩阵。

正规滤子与正规理想互为对偶，Fodor 压下定理断言正规理想正集上的回归映射有正纤维，限制到正集保持正规性与精细正规性。若 $cal(P)(alpha)/I$ 完备，则每个模 $I$ 反链 $cal(A)$ 满足 $2^(abs(cal(A))) <= 2^(abs(alpha))$，故非 $lambda$-饱和推出 $2^lambda<=2^(abs(alpha))$，且 $I$ 总是 $2^(abs(alpha))$-饱和的。正则不可数基数序中，余终数为 $omega$ 的每个平稳子集可分成 $abs(alpha)$ 个两两不交的平稳集；菱形原则推出俱乐部原则，极弱菱形原则给出严格的连续统幂跳跃。
]

#proof[
吸收的等价刻画由 Hilbert 酒店式编码得到，Tarski 减法把嵌入中的可吸收部分逐层剥离，有限除法则归结为欧几里得余数构造；配对染色、独立族和独立矩阵由超限对角化及有限布尔组合编码构造。压下定理对回归纤维作对角并论证，商反链的分离性质给出饱和界，平稳分裂与俱乐部猜测则使用有界性引理、Fodor 定理和超限递归。
]

#theorem[连续统、划分与覆盖][
关系对偶满足 $frak(b)(r^perp)=frak(d)(r)$ 与 $frak(d)(r^perp)=frak(b)(r)$。有
$ aleph_1 <= frak(p) <= frak(h) <= frak(c) $，
$ aleph_1 <= frak(b) <= op("non")(cal(M)) <= frak(c) $，
且 $frak(b)$、$frak(a)$、$frak(s)$ 均介于 $aleph_1$ 与 $frak(c)$ 之间；若 $h(n) -> infinity$，则
$ op("loc")(h) = op("add")(cal(N)) = op("add")^*(cal(I)_(1/n)) = op("add")^*(cal(I)_d) $
与增长速率无关，每个 $P$-理想满足 $aleph_1<=op("add")^*(I)$，非 $P$-理想则满足 $op("add")^*(I)=aleph_0$。商代数 $cal(P)(omega)/op("fin")$ 的分拆数、分裂数分别等于 $frak(a)$、$frak(s)$；当 $0<nu<frak(p)$ 时，$frak(c)^nu=frak(c)$ 且 $frak(p)<=op("cf")(frak(c))$。

无限 Ramsey 定理给出 $aleph_0 -> (aleph_0)^n_k$；Lázár–Hajnal 定理保证，若一元集合映射的每个值域小于某个 $mu<kappa$，则存在大小为 $kappa$ 的自由集；Ramsey 基数是强不可达基数，也是完全 Jónsson 基数。无限 $kappa$-树恰有 $kappa$ 个结点，序列树 $beta^(<kappa)$ 是 $kappa$-树当且仅当对每个 $mu<kappa$ 有 $abs(beta)^mu<kappa$；极瘦的正则不可数 $kappa$-树少于 $kappa$ 条余终分支，因而不存在极瘦 $kappa$-Kurepa 树。

对奇异 $lambda$ 有 $lambda^+ <= op("pp")(lambda) <= lambda^(op("cf")(lambda))$，且广义连续统假设推出强假设。无条件地
$ op("cof")(lr([aleph_0]^(<=omega))) = 1 $，
$ op("cof")(lr([aleph_1]^(<=omega))) = aleph_1 $，
而 $op("cf")(tau)=aleph_0$ 时 $tau^+ <= op("cof")(lr([tau]^(<=omega)))$，在强假设下后两种情形分别精确等于 $tau$ 与 $tau^+$。Baumgartner 公理否定连续统假设；每个非空完美波兰空间均含有大小为 $op("non")(cal(M))$ 的非贫子集。
]

#proof[
Tukey 映射传递有界族与支配族，给出关系对偶和单调性。零测度集、slalom 与有限编码之间的双向块构造给出局部化恒等式，对调和可和理想和密度零理想分别使用二进块及尾部分拆。连续统幂界由独立族定理和低于 $frak(p)$ 的伪交构造得到，商代数中的不变量则由模有限理想的标准刻画识别。自由集由 Zorn 提取和超限归纳得到，树层大小由序列取值直接计数；伪幂界来自真余终数的唯一性与 König 型不等式，覆盖二分由超限归纳得到。
]
