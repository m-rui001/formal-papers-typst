#import "/paper/lib/preamble.typ": *
#let unit-label = "集合论"
#set document(title: "集合论——Set Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[集合论]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Set Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[23 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 383 个模块的内容，分为 23 节，涵盖 描述集合论、Iterated Proper Forcing、Fine Structure Determinacy、基数、Game、序数、Forcing、pcf 理论、反基础、累积层次、Banach双正交一致性、Inner Model、组合数学、Ramsey，共 14 个方向。各节先给出定义，再给出主要结果。

#remark[规模][描述集合论 96 个模块；Iterated Proper Forcing 76 个模块；Fine Structure Determinacy 56 个模块；基数 36 个模块；Game 20 个模块；序数 19 个模块；Forcing 18 个模块；pcf 理论 14 个模块；反基础 12 个模块；累积层次 12 个模块；Banach双正交一致性 10 个模块；Inner Model 7 个模块；组合数学 4 个模块；Ramsey 3 个模块。]
#pagebreak()
== Banach空间中的双正交系与强迫公理

设 $E$ 为实或复赋范空间，$E^*$ 为其连续对偶。

#definition[双正交系及其变体][
若指标族满足 $f_i(x_j)=cases(1 & i=j, 0 & i != j)$，称 $(x_i,f_i)$ 为连续双正交系。在线性有序指标集上，若 $f_i(x_i)=1$，且 $j<i$ 时 $f_i(x_j)=0$，称下三角双正交系；实情形下若还满足 $i<j$ 时 $f_i(x_j)>=0$，称半双正交系。若 $x_i$ 不属于其余向量线性张成空间的闭包，称原族极小。双正交系的原族线性张成稠密且泛函族分离点时，称 Markushevich 基。若 $norm(x_i)<=M$、$norm(f_i)<=K$，称 $(M,K)$-有界；两组范数均为 $1$ 时称 Auerbach 系。
]

#theorem[分离、极小性与可数性][
代数双正交系的原向量线性无关，交换情形下对偶泛函也线性无关。连续双正交系满足 $1<=norm(f_i)norm(x_i)$，且当 $i!=j$ 时有 $1<=norm(f_i)norm(x_i-x_j)$；其原向量值域是离散子空间，故可分赋范空间中的指标集必可数。原族极小当且仅当它具有连续双正交对偶族，此时可取
$norm(f_i)=op("dist")(x_i,op("span")lr(\{x_j | j != i\}))^-1$。
]
#proof[
前两个不等式由 $f_i(x_i)=1$ 与 $f_i(x_i-x_j)=1$ 直接得到，核超平面则隔离每个 $x_i$。极小性对应的泛函由商空间上的 Hahn–Banach 定理给出，并达到所述范数。可分性结论由离散子空间的可数性推出。
]

称有限集族为向日葵，若其中任意两个不同成员之交均为同一有限集；该公共交集称为根。

#lemma[Shanin的不可数Delta系统引理][
每个不可数有限集族都含有基数恰为 $aleph_1$ 的向日葵子族。对不可数指标集上的有限值映射，也存在同样大小的指标子集，使不同像集的交恒定。
]
#proof[
先用 Zorn 引理在逐点只属于可数多个集合的族中提取不可数两两不交子族，再对一致大小作归纳。最后按大小分层，并使用不可数鸽巢原理得到 $aleph_1$ 规模的子族。
]

在强迫预序中，$q<=p$ 表示 $q$ 强化 $p$。可数链条件要求每个两两不相容集可数；Knaster 条件要求每个不可数子集含有不可数个两两相容条件。马丁公理 MA 要求对至多给定基数个稠密集，存在同时与之相交的滤子；MM 将预序条件放宽为保持 $omega_1$ 的平稳集。

#theorem[链条件与强迫公理][
取值集可数的有限部分函数预序是 Knaster 预序；由有限指标集组成、互异指标的两种足迹不交的支撑不交预序，在对角交叠逐点可数时也满足 Knaster 条件，因而二者均满足可数链条件。若交叉消失的有限双正交团预序满足可数链条件，且每个条件有不可数多个单点延拓，则 $"MA"(aleph_1)$ 给出 $aleph_1$ 规模的双正交子系统。Rasiowa–Sikorski 定理给出 $kappa<=aleph_0$ 时的 $"MA"(kappa)$，而 $"MA"(frak(c))$ 不成立。MM 蕴含 MA，且 $"MM"(kappa)$ 只能成立于 $kappa<=aleph_1$；特别地，MM 否定 CH，给出 $aleph_2<=frak(c)$，并否定 Jensen 的菱形原理。CH 与 $"MA"(aleph_1)$ 互斥。
]
#proof[
Knaster 性质由 Delta 系统引理和不可数鸽巢原理得到，滤子中条件的并给出所需双正交子族。Rasiowa–Sikorski 定理处理可数多个稠密集，有限二进制序列的对角化否定 MA 在连续统处成立。可数链条件预序与 $omega$-闭预序均保持平稳集，而 $omega$-闭的支撑坍缩预序否定 $"MM"(aleph_2)$。
]

设 $B$ 为布尔代数。若每个 $a_i$ 都不属于其余元素生成的布尔子代数，称 $(a_i)$ 不可冗余；记 $B$ 的 Stone 谱为 $S(B)$。

#theorem[Stone空间转移][
不可冗余族 $(a_i)$ 给出超滤子 $u_i,v_i$，使开闭指示函数 $1_(a_i)$ 与点值泛函之差 $delta_(u_i)-delta_(v_i)$ 在 $C(S(B),bb(R))$ 中构成 $(1,2)$-有界双正交系。紧空间上不可冗余的开闭集族具有同样结论。若 $B$ 无限，则 $w(S(B))=abs(B)$；Stone 谱第二可数当且仅当 $B$ 可数。
]
#proof[
对生成的布尔子代数应用超滤子分离，可在每一步找到在其余元素上一致、却分离 $a_i$ 的两个超滤子。指示函数与点值差随即满足双正交关系；紧性则迫使任一基中的基本开闭集由有限多个基本开闭集表示，从而得到权重等式。
]

拓扑空间称为散空间，若每个非空子空间都有孤立点；称其具有可数离散度，若每个离散子空间可数；称其遗传可分，若每个子空间可分。Kunen 紧空间是权与基数均为 $aleph_1$、所有有限正次幂均遗传可分的紧 Hausdorff 散空间。

#theorem[紧空间上的存在性与障碍][
每个非可分实或复赋范空间都有 $omega_1$-下三角双正交系，满足 $1<=norm(x_alpha)<=2$、$norm(f_alpha)=1$，且不同原向量距离至少为 $1$。紧 Hausdorff 空间的每个离散子空间都在 $C(K,bb(R))$ 中产生同指标的 Auerbach 系。若范数有界的 $L subset E^*$ 的实线性张成范数稠密，且每个有限幂 $L^n$ 的弱星拓扑具有可数离散度，则 $E$ 中每个连续双正交系可数；Dirac 泛函张成稠密的紧空间 $X$ 给出 $C(X,bb(R))$ 的相应结论。每个无限紧 Hausdorff 散空间 $K$ 的 Dirac 泛函张成范数稠密，$d(C(K,bb(R))^*)=abs(K)$，并具有 $omega_1$-指标的半双正交 Dirac 系。因此 Kunen 紧空间 $K$ 满足 $d(C(K,bb(R)))=d(C(K,bb(R))^*)=aleph_1$：其函数空间不可分，所有连续双正交系可数，却仍有 $omega_1$-规模的半双正交系。
]
#proof[
第一部分由沿 $omega_1$ 的超限递归和商空间上的 Hahn–Banach 延拓得到。离散子空间中的单点在闭包中开闭，Tietze 延拓给出 Auerbach 系。对偶障碍把不可数双正交系转化为某个有限弱星幂中的不可数离散子空间。散紧空间的结论来自原子对偶定理、孤立点剥离与 Urysohn 引理；遗传可分蕴含可数离散度，故得到 Kunen 紧空间的全部推论。
]

自由序列是指各初始段闭包与相应尾段闭包两两不交的点族。

#theorem[CH与MA下的构造][
在 CH 下，存在一个 Kunen 紧空间，它是一点紧化，底层是 $omega_1$ 上细于 Cantor 拓扑的局部紧 Hausdorff 散拓扑。在 $"MA"(aleph_1)$ 下，每个不可数布尔代数都有 $omega_1$-指标的不可冗余族，因而其 Stone 空间的实连续函数空间具有 $omega_1$-指标的 $(1,2)$-有界双正交系。
]
#proof[
CH 允许枚举全部可数序列，超限递归据此构造递减的紧开邻域，再取一点紧化；散性、权重及有限幂的遗传可分性由该递归保证。MA 情形先由超滤子分离构造下三角布尔序列，并考察相应的有限条件预序。预序满足可数链条件时用 MA 提取不可冗余族；否则不可数反链经 Delta 系统引理产生有限幂中的自由序列，再由 Malykhin 乘积定理、Arhangel'skii 定理及开闭集分离回到不可冗余族。
]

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

== 强紧致性、弱幂与组合基数

#definition[精细超滤子、乌拉姆矩阵与点质量表示][
把基数视为初始序数，令
$ cal(P)_kappa(lambda)=lr(\{x subset.eq lambda | |x|<kappa\}) $。
其上的滤子称为 $kappa$-完备的，如果少于 $kappa$ 个成员之交仍属于该滤子；超滤子称为精细的，如果对每个 $alpha in lambda$，锥
$ C_alpha=lr(\{x in cal(P)_kappa(lambda) | alpha in x\}) $
都属于它。若 $aleph_0<=kappa<=lambda$ 且存在 $cal(P)_kappa(lambda)$ 上的 $kappa$-完备精细超滤子，则称 $kappa$ 为 $lambda$-强紧致基数；若对每个 $lambda>=kappa$ 上述条件均成立，则称 $kappa$ 为强紧致基数。乌拉姆矩阵是子集族 $A_(n,i)subset.eq Omega$（$n in bb(N)$、$i in I$），每一行中的集合两两不交，而每一列满足
$ Omega without union.big_(n in bb(N)) A_(n,i) $
可数。测度 $mu$ 的可数狄拉克概率表示由点列 $(omega_n)$ 和非负权重 $(w_n)$ 组成，满足
$ sum_(n=0)^infinity w_n=1, quad mu=sum_(n=0)^infinity w_n delta_(omega_n) $。
]

#theorem[强紧致性、乌拉姆消没与可数支撑][
基数 $aleph_0$ 对每个无限 $lambda$ 都是 $lambda$-强紧致的，因而是强紧致基数；若 $kappa$ 是 $lambda_2$-强紧致的且 $kappa<=lambda_1<=lambda_2$，则 $kappa$ 也是 $lambda_1$-强紧致的。若 $|Omega|<=aleph_1$，则 $Omega$ 上不存在包含所有余单点集的可数完备超滤子，特别是不存在 $aleph_1$-完备的非主超滤子。若 $Omega$ 的每个子集都可测，则每个在单点上为零的 $s$-有限测度均为零。每个概率测度都有可数狄拉克概率表示：对有界函数 $f:Omega->bb(R)$，有
$ integral f dif mu = sum_(n=0)^infinity w_n f(omega_n) $。
]

#proof[
$cal(P)_(aleph_0)(lambda)$ 是有限子集族，各精细锥具有有限交性质，故可扩张为超滤子，而 $aleph_0$-完备性只要求有限交封闭；限制单调性由沿 $x mapsto x inter lambda_1$ 推前超滤子得到。以 $aleph_1$ 为列指标，在可数载体上取全空矩阵，在不可数且大小至多 $aleph_1$ 的载体上搬运标准乌拉姆矩阵；行的不交性给出测度消没，而可数完备性将迫使同一行中两个不交集合同时属于超滤子。概率测度的正质量点集可数，其补集上的限制由消没定理为零，故枚举正质量点即得所需表示。
]

#definition[弱幂、不可达性与塔][
对基数 $gamma,delta$ 定义弱幂
$ gamma^{<delta}=sup_(nu<delta) gamma^nu $。
不可数、正则且为极限基数的 $kappa$ 称为弱不可达基数；若对每个 $rho<kappa$ 都有 $2^rho<kappa$，则称 $kappa$ 为强极限基数，而强不可达基数恰是强极限的弱不可达基数。对无限基数 $mu$，局部奇异基数假设是
$ mu^{op("cf")(mu)}=op("max")(mu^+,2^{op("cf")(mu)}) $，
全局奇异基数假设要求每个奇异基数 $mu$ 都满足这一等式。对 $A,B subset.eq bb(N)$，记 $A subset^* B$，如果 $A without B$ 有限；无限集合 $D$ 是族 $cal(A)$ 的伪交，如果对每个 $A in cal(A)$ 都有 $D subset^* A$。一个 $alpha$-塔是无限集合的 $subset^*$-下降族 $(A_i)_(i<alpha)$，且其值域没有无限伪交。塔数 $frak(t)$ 是所有塔的最小长度基数；有界数 $frak(b)$ 是没有共同最终上界的函数族的最小基数，连续统记为 $frak(c)=2^(aleph_0)$。
]

#theorem[弱幂恒等式、奇异基数假设与塔数][
若 $delta$ 是正则无限基数且 $1<alpha<=delta$，则
$ (gamma^{<delta})^{<alpha}=gamma^{<delta} $。
若 $kappa$ 不可数且正则，则 $kappa^{<kappa}=2^{<kappa}$；对每个无限基数 $mu$，
$ (mu^+)^{<mu^+}=2^mu, quad 2^mu=(2^{<mu})^{op("cf")(mu)} $。
全局奇异基数假设等价于：凡满足 $2^{op("cf")(kappa)}<kappa$ 的奇异基数 $kappa$，均有 $kappa^{op("cf")(kappa)}=kappa^+$；广义连续统假设推出全局奇异基数假设。塔数与有界数满足
$ aleph_1<=frak(t)<=frak(b)<=frak(c) $；
若马丁公理 $"MA"(kappa)$ 成立，则 $kappa<frak(t)$；完全马丁公理给出 $frak(t)=frak(b)=frak(c)$。
]

#proof[
弱幂的幂等式以及正则基数和后继基数的恒等式，由按指数指标取余终子族、指数的分段估计及 König 不等式得到；连续统的余终数恒等式由沿 $op("cf")(mu)$ 的共尾序列取上确界得到，而广义连续统假设使每个局部等式直接成立。用超限递归不断把当前伪交分成两个不交的无限部分并选取其中之一，可在至多 $frak(c)$ 步后得到无伪交的下降族，可数对角化则给出 $aleph_1<=frak(t)$；把塔的有限差异编码为最终无界函数可得 $frak(t)<=frak(b)$，马丁公理下的结论分别由 Booth 引理及对相应稠密集族的选取得到。
]

== 累积层级、反射与组合集合论

#definition[层级、编码、坍缩与模型结构][
将基数与其初始序数等同。对序数 $alpha$ 递归定义 $V_0=emptyset$、$V_(alpha+1)=cal(P)(V_alpha)$，极限处 $V_lambda=union.big_(beta<lambda)V_beta$；令 $t_0=0$、$t_(k+1)=2^(t_k)$，Ackermann 编码由强递归定义为 $op("ack")(m)=\{op("ack")(n) | n<m,\ op("bit")(m,n)=1\}$，其中 $op("bit")(m,n)$ 是 $m$ 的二进制展开第 $n$ 位。再令 $U_0(x)=x$、$U_(n+1)(x)=union.big U_n(x)$、$op("tc")(x)=union.big_(n<omega)U_n(x)$，并对基数 $kappa$ 定义 $H_kappa=\{x | op("card")(op("tc")(x))<kappa\}$。

称二元关系 $r$ 外延，如果 $forall a,b,\ (forall c,\ r(c,a)<=>r(c,b))=>a=b$。若 $r$ 良基且每个前驱类都是集合，其 Mostowski 坍缩由 $pi_r(a)=\{pi_r(b) | r(b,a)\}$ 定义，载体为集合 $A$ 时令 $M_r=\{pi_r(a) | a in A\}$。设 $(cal(U),in)$ 为满足 $"ZF"^-$ 的环境，以内部 von Neumann 序数为指标定义 $R(alpha,A)=op("tc")(A) union union.big_(beta in alpha)cal(P)(R(beta,A))$ 与 $op("WF")(A)=union.big_(alpha in op("Ord"))R(alpha,A)$。类或集合继承成员关系诱导的结构，若该结构对所有一阶公式保持真值，便称为初等子模型。Grothendieck 宇宙是传递集，并对无序对、幂集以及以自身成员为指标的并封闭。

设 $alpha$ 为无限集合。自由理想 $cal(I)subset cal(P)(alpha)$ 对二元并及子集封闭，包含所有有限集而不含 $alpha$；其正部为 $cal(I)^+=\{A subset alpha | A in.not cal(I)\}$。经典方形原理 $op("Sq")_lambda$ 要求对每个极限序数 $alpha<lambda^+$ 指定序型不超过 $lambda$ 的闭无界集 $C_alpha subset alpha$，并在极限点 $beta$ 处满足 $C_beta=C_alpha inter beta$；参数化原理 $op("Sq")_lambda(chi)$ 只考虑满足 $chi<=op("cf")(alpha)$ 的极限序数。弱 Mahlo 基数是不可数正则基数且其下的正则初始序数构成平稳集，Mahlo 基数还要求为强极限基数。
]

#theorem[累积层级、坍缩与相对构造][
对每个有限 $k$，$op("ack")$ 将满足 $n<t_k$ 的自然数双射到 $V_k$，成员关系由 $op("ack")(n) in op("ack")(m)<=>op("bit")(m,n)=1$ 刻画，按位或与按位与分别对应并与交，且 $op("ack")(bb(N))=V_omega=H_(aleph_0)$。每个 $H_kappa$ 都是传递集，序数秩为 $kappa$，并对分离、任意并和差封闭；无限基数情形还对无序对及笛卡尔积封闭。无限基数时幂集封闭当且仅当 $kappa$ 是强极限基数，$H_kappa$-指标并封闭当且仅当 $kappa$ 正则，而且 $op("card")(H_kappa)=op("sup")_(mu<kappa)2^mu$。又有 $H_kappa=V_kappa<=>forall alpha<kappa,\ op("preBeth")(alpha)<kappa$，故强不可达基数给出 $H_kappa=V_kappa$。

坍缩 $pi_r$ 单射当且仅当 $r$ 外延，此时它给出 $r$ 与 $M_r$ 上成员关系的同构并满足递归方程的唯一性；传递集之间的成员关系同构只能是恒等映射。相对层级满足 $R(0,A)=op("tc")(A)$、$R(alpha+1,A)=cal(P)(R(alpha,A))$ 及非零极限处的 $R(lambda,A)=union.big_(beta<lambda)R(beta,A)$。类 $op("WF")(A)$ 是包含 $A$ 的传递 $"ZF"^-$ 模型；环境满足选择公理时它也满足选择公理。
]

#theorem[反射、宇宙与初等模型][
基本集合关系与运算以及传递性、序数性在传递类与整个宇宙之间具有 $Delta_0$ 绝对性。任给可数集合 $S$，存在基数为 $aleph_0$ 的传递集 $M$ 及初等嵌入，其像包含 $S$。若 $Theta$ 为正则基数且 $aleph_0<=mu<Theta$，每个基数不超过 $mu$ 的种子都可扩充为基数恰为 $mu$ 的 $H_Theta$ 的初等子模型；包含给定可数种子的可数初等子模型构成闭无界族。

Grothendieck 宇宙恰为 $emptyset$、$V_omega$，或强不可达基数 $kappa$ 对应的 $V_kappa$；“每个集合属于某个宇宙”等价于强不可达基数无界。每个极限序数 $alpha>omega$ 的 $V_alpha$ 满足 $"ZC"$，而强不可达阶段及提升所得宇宙满足完整 $"ZFC"$。
]

#theorem[自由理想与方形原理][
非空自由理想族的交仍为自由理想。自由理想极大当且仅当每个集合或其补集属于该理想，极大自由理想的对偶滤子是超滤子。Sierpiński 定理断言自由理想具有 Cantor 空间 Baire 性质当且仅当其特征像为贫集，因此极大自由理想不具有 Baire 性质。

$op("Sq")_lambda$ 等价于在所有小于 $lambda^+$ 的极限序数上存在相干闭无界序列；参数化原理随 $chi$ 增大而减弱，当 $chi<=aleph_0$ 时与经典方形原理等价。$op("Sq")_(aleph_0)$ 与 $op("Sq")_lambda(lambda)$ 均在 $"ZFC"$ 中成立，而在 $V=L$ 下所有经典及参数化方形原理均成立。弱 Mahlo 基数必为极限基数，Mahlo 基数必为强不可达基数。Devlin 判据断言：若 $op("Sq")_kappa$ 在环境中失败，则 $kappa^+$ 在 $L$ 中是 Mahlo 基数。
]

#proof[
对二进制位、有限层级和迭代并作归纳，可得到 Ackermann 编码、传递闭包及 $H_kappa$ 的基数与闭包性质；Mostowski 坍缩的结论来自良基递归唯一性，传递集的刚性由对秩归纳得到，相对层级及其模型性质则由递归方程和内部集合运算的封闭性验证。反射结论由 Skolem 壳的闭无界性得到，初等模型由向下 Löwenheim–Skolem 定理和坍缩构造给出，宇宙分类则先证明宇宙等于其秩对应的累积阶段。理想部分使用 Zorn 引理、逐坐标翻转的拓扑零一法则及无界块长构造；方形原理的正面情形由适当余终数的闭无界集给出，Devlin 判据则将有界相干系统与 $L$ 的精细结构结合。
]

#corollary[典型阶段与边界][
对有限基数 $n$，$H_n=V_n$ 当且仅当 $n<=3$；例如 $V_3 in V_4$ 但 $V_3 in.not H_4$。阶段 $V_omega=H_(aleph_0)$ 可数且缺少无穷集，$V_(omega+omega)$ 是满足 $"ZC"$ 而不满足 $"ZFC"$ 的典型模型。
]

== 描述集合论中的层次、编码与 Borel 图

#definition[有限 Borel 层次、Baire 类、Bernstein 集与 Borel 图][
设 $X$ 为拓扑空间。有限 Borel 层次以既开又闭的集合为 $Sigma^0_0$，以开集为 $Sigma^0_1$，并递归令 $Sigma^0_(n+2)$ 为 $Pi^0_(n+1)$ 集合的可数并；$Pi^0_n$ 由补集定义，而 $Delta^0_n=Sigma^0_n inter Pi^0_n$。映射 $f:X -> Y$ 称为 Baire 第一类，若每个开集的原像属于 $Sigma^0_2$。子集 $B subset X$ 称为 Bernstein 集，若每个不可数闭集 $F$ 都满足 $F inter B != emptyset$ 与 $F inter (X without B) != emptyset$。若存在 Borel 集 $F subset X times (bb(N) -> bb(N))$ 使 $A=pi_X(F)$，则称 $A subset X$ 为解析集；Borel 码是 $bb(N) -> bb(N)$ 中的序列，其在有限自然数序列树上的子关系良基，叶节点表示可数基中的集合，递归求值所得集合记为 $W_d$。标准 Borel 空间上的图称为 Borel 图，若其邻接关系是 $X times X$ 的 Borel 子集；它具有至多 $n$ 的 Borel 渐近维数，若对每个有限半径 $r$ 存在 Borel 等价关系 $F$ 和有限常数 $D$，使每个 $F$-类的直径至多 $D$，且每个闭 $r$-球至多与 $n+1$ 个 $F$-类相交。
]

#theorem[Baire 定理、Bernstein 构造与解析编码][
设 $X$ 为伪可度量空间。实值映射 $f:X -> bb(R)$ 属于 Baire 第一类，当且仅当它是连续映射列的逐点极限；若 $X$ 为 Polish 空间而 $Y$ 为可分伪可度量空间，则 $f:X -> Y$ 属于 Baire 第一类，当且仅当它在每个非空紧子集上的限制都有连续点。任意 Polish 空间均有由 Cantor 空间索引的两两不交 Bernstein 集族；包含于 Bernstein 集或与其不交的闭集均可数，不可数 Bernstein 集不是 $sigma$-紧的；若 $X$ 完美且完全可度量，则 Bernstein 集与每个非空开集的交均非第一纲。

游程编码把 Baire 空间同胚到 Cantor 空间中由含有无穷多个 $1$ 的序列组成的 $G_delta$ 子空间，因此 Polish 空间中的解析集恰为 $X times (bb(N) -> lr(\{0,1\}))$ 中某个 $G_delta$ 集的第一投影。良基 Borel 码集属于 $Pi^1_1$，第二可数空间中的每个 Borel 集均为某个 $W_d$；病态树集 $op("IF")_omega$ 是 $Sigma^1_1$-完备的，故每个不可数 Polish 空间含有非 Borel 的解析集。
]

#proof[
实值情形由闭集分解和逐点逼近得到，紧集上的振荡引理给出 Baire 大定理；Bernstein 构造枚举所有不可数闭集，并在每一步选取两个尚未使用的新点，范畴结论由 Mycielski 型论证得到。游程编码给出以 Cantor 空间为纤维的投影刻画，良基递归产生全部 Borel 码，病态树构造给出解析完备性。
]

#theorem[约化、一致化、Borel 着色与渐近维数][
设 $X$ 为伪可度量空间且 $n >= 2$。可数个 $Sigma^0_n$ 集合有保持总并的两两不交 $Sigma^0_n$ 约化，两个不交的 $Pi^0_n$ 集合可由 $Delta^0_n$ 集合分离，每个第二坐标为可数离散空间的 $Sigma^0_n$ 关系都有同层一致化；实直线上的连通性说明第一层的开约化与开一致化均可能失败。若 Borel 关系具有可数竖截面，则 Lusin–Novikov 定理把它分解为可数多个 Borel 部分图；若 Borel 图的度至多为 $d$，则 Kechris–Solecki–Todorcevic 构造给出 Borel 正常 $(d+1)$-着色，其边还可分解为 $d^2$ 个 Borel 部分双射，而图 $G_0$ 的 Borel 色数不可数。局部有限 Borel 图的路径度量是可数 Borel 扩张度量，距离关系与连通关系均可测；渐近维数为零的局部有限 Borel 图是超有限的，持久边界上的选择构造把重数 $n+2$ 降为渐近维数至多 $n$。
]

#proof[
约化由逐层不交化得到，分离与一致化由同一递归给出。Lusin–Novikov 分解由可测截面选择得到；Kechris–Solecki–Todorcevic 着色先取可数 Borel 着色，再按颜色次序逐阶段改色，边分解则来自可测的邻点枚举；图距离关系由归纳得到，渐近维数的分解族给出超有限逼近。
]

== 描述集合论中的层次、选择与可数结构

设 $X,Y$ 为标准 Borel 空间；需要拓扑时，取与其 Borel 结构相容的 Polish 拓扑。

#definition[基本结构与理想][
对每个可数序数 $1 <= xi < omega_1$，由开集、补集和可数并递归定义 $bold(Sigma)^0_xi$、$bold(Pi)^0_xi$ 与 $bold(Delta)^0_xi$。解析集是 Baire 空间 $bb(N)^bb(N)$ 的闭子集的连续像，余解析集是解析集的补集。记 $cal(M)(X)$ 为贫集理想，$cal(N)(mu)$ 为零测集理想；Luzin 集与每个贫集的交至多可数，Marczewski 零集 $A$ 满足每个非空完美集 $P$ 都含有与 $A$ 不交的非空完美子集。对拓扑模 $X$，以 $op("Sub")(X)$ 表示闭线性子空间全体；Effros Borel 代数由
$lr(\{ F in op("Sub")(X) | F inter U != emptyset \})$
生成，其中 $U$ 遍历开集，Wijsman 拓扑则由距离函数
$d_F(x)=op("inf")_(y in F) norm(x-y)$
诱导。
]

标准 Borel 空间可测嵌入 $bb(R)$，由此拉回一个 Borel 线性序；有限子集空间以基数和按序排列的实数代码编码，仍为标准 Borel 空间，基数、按序取元、隶属关系及有界量词均保持 Borel 可测性。

#theorem[Effros–Wijsman 与可测选择][
设 $X$ 是可分赋范域上的可分 Banach 空间。闭线性子空间全体带上 Wijsman 拓扑后是 Polish 空间，其 Borel 代数恰为 Effros Borel 代数，换成等价范数时结论不变；闭子空间之间的连续线性同构关系在 Wijsman 乘积中是解析集，且闭子空间具有 Borel 可测的稠密选择子序列。若标准 Borel 空间乘积中的可测关系各竖截面至多有 $M$ 个元素，则其投影可测，并可由 $M$ 个可测函数枚举各截面，非空截面具有可测选择；若非空值多值映射取值于可数空间，且每个元素的成员纤维可测，则最小代码选择给出可测选择函数。
]
#proof[
Effros 下集与 Wijsman 距离函数给出两套可比较的可测结构，可分性保证相应的 Polish 性；连续线性同构可由两组稠密选择子及一个连续线性映射编码，再取 Borel 集的投影；有限截面则按典范 Borel 序排列，并分解为有限个可测图。
]

#definition[Borel 等价关系与图][
等价关系 $E$ 称为 Borel 的，若其图在 $X times X$ 中可测；有限或可数 Borel 关系分别要求各等价类有限或可数，超有限 Borel 关系是递增有限 Borel 等价关系列的并。光滑关系可 Borel 约化到相等关系，超光滑关系可 Borel 约化到 Cantor 空间上的最终相等关系 $E_0$，Borel 嵌入是单射的 Borel 约化；$k$-对一的映射每个纤维至多有 $k$ 个元素。Borel 图的邻接关系可测，局部有限性和有界度分别要求邻域有限及有一致基数上界，超有限 Borel 图要求其连通关系超有限；完全截面与每个等价类相交，横截恰好与每个等价类相交于一点。
]

#theorem[可数关系、连续图与超有限性][
标准 Borel 空间上的每个可数 Borel 等价关系都由可数族 Borel 对合生成，因而是某个可数生成自由群的 Borel 作用轨道关系；光滑可数 Borel 关系具有 Borel 横截和选择函数并且超有限，超光滑可数 Borel 关系也超有限，超有限性对 Borel 子关系、有限指数扩张及可数个两两不交的不变可测覆盖封闭。$k$-对一可测映射保持可测像并可分解为 $k$ 个限制上单射的可测部分，有界度 Borel 图具有可数可测独立覆盖；局部有限的连续图在第二可数 Hausdorff 空间上具有连续正常 $bb(N)$-染色和开闭极大独立集。作为锐性例子，$E_0$ 超有限但不光滑，而 $E_1$ 超光滑却不具有可数类。
]
#proof[
可数截面选择将关系分解为可测生成元，并给出对合及群作用；有限近似、有限指数论证和分层吸收分别建立超有限性；连续图染色由开闭字典序构造。
]

一般标准 Borel 空间上，递增超有限 Borel 等价关系的可数并是否仍超有限仍是未决问题；局部有限性等假设不能省略。

== 描述集合论中的树、点类与轨道结构

#definition[描述树与完全树][
设 $A$ 为字母表。描述树是对取前缀封闭的有限字集合 $T$，其树体为
$ op("Body")(T) = lr(\{ x in bb(N) -> A | forall n, x|_(<n) in T \}) $，
即所有有限前缀均属于 $T$ 的无限序列；若每个结点都有一步延拓，则称 $T$ 为修剪树。$S$ 的前缀树由 $S$ 中序列的全部有限前缀组成，分裂结点是有两个不同一步延拓的结点，Sacks 树是含空字、修剪且每个结点均可延拓到分裂结点的树。在全体描述树上，成员柱集 $lr(\{ T | u in T \})$ 及其补集生成树空间拓扑。
]

#definition[点类、特殊集合与轨道][
设 $X$ 为拓扑空间。射影类 $Sigma^1_0$ 与 $Sigma^1_1$ 由 $X times (bb(N) -> bb(N))$ 中闭集的投影给出，更高层由低一层余集类的投影递归定义，$Pi^1_n$ 由补集定义，$Delta^1_n$ 是二者的交。Selivanov 类 $Sigma^0_1$ 由开集组成，当 $alpha >= 2$ 时，$Sigma^0_alpha$ 由低层集合之差 $A_i without B_i$ 的可数并组成。Baire 类以连续映射为第零层，正层由严格低层映射的逐点极限定义。准 Borel 集是由开集经补集、可数并及开分离族之并生成的集合；完美集是没有孤立点的闭集，全不完备集不含非空完美子集；Bernstein 集及其补集均与每个非空完美集相交；强测度零集 $s$ 是指对每个正数列 $epsilon_n$，存在有界集 $U_n$ 使
$ s subset union.big_n U_n, quad op("diam")(U_n) < epsilon_n $。
尾集在改变有限多个坐标后 membership 不变；函数 $f$ 的函数图以不同点为顶点，并在 $f(x)=y$ 或 $f(y)=x$ 时连边。良二元关系按无坏阵列定义，若它同时是拟序，则称良拟序。
]

#theorem[拓扑、层次与范畴结构][
设 $A$ 赋予离散拓扑。任意描述树 $T$ 的树体是闭集，前缀树总是修剪树，且 $op("Body")(op("Pref")(S)) = op("cl")(S)$；若 $T$ 修剪，则 $op("Pref")(op("Body")(T))=T$，故前缀树与树体构成 Galois 连接，而树良基当且仅当其树体为空，非空修剪树必有无限分支。

在可数字母表上，树空间是 Polish 空间，包含关系是闭的；有限字母表上的不良基树集是闭集，可数字母表上它是解析集，而修剪树与 Sacks 树均构成 $G_delta$ 集。离散字母表上的 Sacks 树与非空完美集按包含关系保序同构；可数离散字母表上，两棵树有公共 Sacks 子树当且仅当其树体交不可数。

射影类对连续原像、可数并交以及沿 Baire 空间的投影或全称量化封闭；在 Polish 空间中，$Sigma^1_1$ 集恰为解析集。通用集与 Cantor 对角化表明，在 Baire 空间及每个不可数 Polish 空间上，$Sigma^1_n$ 与 $Pi^1_n$ 均不相交；标准通用 $Pi^1_n$ 集是 $Pi^1_n$-完全的，良基树集是 $Pi^1_1$-完全的。射影一致化公理在 Baire 空间与 Cantor 空间上等价，并可转移到任意 Polish 空间乘积。

准 Borel 集都有 Baire 性质，在第二可数空间中恰为 Borel 集；Nikodym 定理保证 Baire 性质对 Suslin 运算封闭，Marczewski 定理则给出解析集与余解析集的 Baire 性质。若 $X$ 为伪可度量空间，$Y$ 为可分、道路连通的度量空间且 $xi >= 2$，则 $f$ 属于 Baire 第 $xi$ 层当且仅当每个开集的原像属于 $Sigma^0_(xi+1)$。公平硬币测度下，尾集的测度为 $0$ 或 $1$，且它是贫集或剩余集。
]

#proof[
树体是各层柱集之并的可数交，而闭包刻画由逐项延拓有限前缀得到，修剪性给出前缀树的反向恢复，依赖选择则从每个结点选取后继。树空间结论来自成员柱集的乘积编码及上述 Galois 对偶，射影严格性则由可数基枚举出的通用集作对角化。准 Borel 与范畴结论由超限归纳、Suslin 运算和拓扑细化得到，Baire 函数层次的反向结论使用逐点稳定的低层双歧逼近；尾集结论则利用有限坐标变化不改变 membership。
]

#theorem[测度、动力与组合结构][
完备度量空间中的每个非空完美集都含有连续统多个两两不交的非空紧完美子集。强测度零集构成 $sigma$-理想，其 Hausdorff 维数为零；在完备度量空间中它们全不完备。每个第二可数完备度量空间都有 Bernstein 集；在实数上 Bernstein 集不可测，在无孤立点的非空 Polish 空间中也不具 Baire 性质。

无限自然数子集空间上的移位图虽有色数为二的普通染色，其 Borel 色数却为 $aleph_0$。Miller 定理断言：移位不变子空间上的限制移位图具有有限 Borel 色数，当且仅当存在一个 Borel 集，使每条移位轨道都既进入又离开它；这等价于 Borel 色数不超过 $4$，也等价于存在到 $K_4$ 的 Borel 同态。

Pouzet 定理保证每个良二元关系包含一个良拟序；Nash–Williams 定理保证支配子字关系保持良二元关系与良拟序。
]

#proof[
完美集构造使用嵌套闭集与坐标交错，测度结论则结合有理平移的不交性、外正则零测包络和完美集避让。移位图的 Borel 色数由非周期前向标记、周期分量的环形分割及嵌套标记得到；良拟序结论则以极小坏阵列引理为核心。
]

== 强迫论：序结构、布尔值宇宙与恰当扩张

#definition[强迫预序、闭性与链条件][
设 $P$ 为预序，$q <= p$ 表示 $q$ 加强 $p$；$p,q$ 相容当且仅当有 $r <= p$ 且 $r <= q$。$D subset.eq P$ 稠密当每个条件可加强为 $D$ 中条件，在 $p$ 下稠密当每个 $q <= p$ 可进一步加强为 $D$ 中条件；$S$ 预稠密当每个条件与 $S$ 中某元素相容，两两不相容的集合称为强迫反链。$P$ 分离当 $q <= p$ 不成立时有与 $p$ 不相容的 $r <= q$；分裂当每个条件有两个互不相容的加强。$P$ 是 $kappa$-闭的若每个长度小于 $kappa$ 的非空下降序列有下界，$kappa$-有向闭的若每个基数小于 $kappa$ 的非空向下有向集有下界，小于 $kappa$ 分配的若少于 $kappa$ 个稠密下闭集之交仍稠密；它满足 $kappa$-链条件若每个强迫反链的基数小于 $kappa$，具 Knaster 性质若每个不可数子集含不可数的两两相容子集。序滤子 $G$ 对 $cal(D)$ 泛型当它与每个 $D in cal(D)$ 相交。
]

#definition[Heyting 值名字][
设 $A$ 为完备 Heyting 代数。一个 $A$-名字是三元组 $x = chevron.l I, f, w chevron.r$，其中 $f : I -> V^(A)$，$w : I -> A$，语法秩递归定义为
$ op("rank")(x) = op("sup")_(i in I) (op("rank")(f(i)) + 1) $；
指标集可数且直接子名字递归满足同一条件时，称 $x$ 为遗传可数指标名字。若 $y = chevron.l J, g, v chevron.r$，则
$ lr([x = y])_A = (op("inf")_(i in I) (w(i) => op("sup")_(j in J) (v(j) and lr([f(i) = g(j)])_A))) and (op("inf")_(j in J) (v(j) => op("sup")_(i in I) (w(i) and lr([f(i) = g(j)])_A))) $，
$ lr([x in y])_A = op("sup")_(j in J) (v(j) and lr([x = g(j)])_A) $。
映射 $Phi : V^(A) -> A$ 称为 $A$-外延的，若 $lr([x=y])_A and Phi(x) <= Phi(y)$；常值名字 $op("check")(x)$ 以 $top$ 为全部权值。
]

#theorem[基本结构、正则开完备化与布尔值模型][
极大强迫反链即预稠密反链，任意反链可扩张为极大反链；可数族 $cal(D)$ 的成员均在 $p$ 下稠密时存在包含 $p$ 的 $cal(D)$-泛型滤子，分裂预序中还可避开可数个给定滤子。令
$ p tilde.eq q arrow.l.r.double forall x, op("Compat")(x,p) <=> op("Compat")(x,q) $，
其商保持并反映相容性与预稠密性；下闭集框架的正则元组成完备布尔代数 $op("RO")(P)$，典范映射
$ e_P(p) = lr(\{ q in P | q <= p \})^(c c) $
的像在非零元中稠密，每个正则开集是某个 $e_P(q)$ 的上确界；$P$ 分离时它是稠密序嵌入，预稠密集对应上确界 $top$，极大反链对应单位分解。$kappa$-有向闭蕴含 $kappa$-闭，后者由超限 Baire 论证蕴含小于 $kappa$ 分配，在第一个不可数基数处即 $omega$-闭与 $omega$-分配。完备 Heyting 代数上等式真值自反、对称、传递，成员真值对等式同余，并满足外延性公式
$ lr([x=y])_A = op("inf")_z ((lr([z in x])_A => lr([z in y])_A) and (lr([z in y])_A => lr([z in x])_A)) $；
空集、无序对、并、分离与幂集名字满足相应的成员公式，分离公式要求谓词外延，权值两两不交时混合名字在每个权值下等于相应分量；布尔代数情形下 Heyting 真值与布尔真值一致，每个外延谓词在某名字上达到上确界。给定滤子 $G$，
$ op("val")_G(x) = lr(\{ op("val")_G(f(i)) | i in I, w(i) in G \}) $，
且 $op("val")_G(op("check")(x))$ 与 $x$ 外延等价；由 $x,y$ 语法子项上的成员上确界与否定蕴含集合组成真值族 $cal(S)(x,y)$，若 $G$ 是 $cal(S)(x,y)$-完备超滤子，则
$ op("val")_G(x) = op("val")_G(y) <=> lr([x=y])_B in G $，
$ op("val")_G(x) in op("val")_G(y) <=> lr([x in y])_B in G $；
若 $x,y$ 遗传可数指标，则该真值族可数：真值为 $top$ 当且仅当对所有相应超滤子求值成立，真值非零当且仅当存在这样的超滤子。
]
#proof[
等式、成员与集合运算的真值公式由对语法秩的归纳得到，混合引理由权值不交性逐项验证；最大原则先把谓词的上确界分解为两两不交的权值，再以混合名字收集见证；泛型真值引理对子项归纳并使用上确界判定集的稠密性，完备性由该引理及超滤子存在性得到。
]

#theorem[链条件与恰当二步强迫][
不可数集合上的映射或有不可数纤维，或有不可数像；纤维皆可数时可抽取不可数子集使其上单射；有限支撑且坐标值域可数时，不可数族有共同有限根且根上取值一致。由此 Knaster 性质蕴含可数链条件，Knaster 与可数链条件强迫的乘积仍满足可数链条件，可数坐标的有限支撑乘积具有 Knaster 性质，二者在分离商与正则开完备化的非零部分之间不变。若强迫关系在相容条件下单值，则 $kappa$-链条件使每个基模型候选值集合的基数小于 $kappa$，正则 $kappa$ 时不塌缩正则基数。广义 Cohen 强迫 $op("Add")(kappa,I,Y)$ 由定义域小于 $kappa$ 的偏函数组成，正则 $kappa$ 时有向闭、链闭且小于 $kappa$ 分配。纤维化强迫族满足反链混合条件，且顶层纤维的下降 $omega$-序列有下界或纤维被强迫满足第一个不可数链条件时，其纤维恰当；底强迫恰当则相应二步强迫恰当，恰当强迫的主下锥仍恰当，且恰当性给出 $omega_1$ 上的一致无界稳定化。布尔值可数塌缩纤维的顶层是 $omega$-闭的，其二步扩张恰当，不增加新的可数序列，并使泛型映射取得每个目标值。
]
#proof[
链条件与 Knaster 结论由不可数纤维二分和有限支撑根一致提取得到，有限支撑乘积与广义 Cohen 强迫则通过支撑乘积的序同构归结到同一抽取论证；恰当性证明把可数多个稠密需求分配到底强迫的最大反链上，再在每个纤维中混合相应加强。
]

== 组合博弈、康威数与亏损理论

#definition[预博弈、递归比较与主要子类][
预博弈是递归的二人博弈树，写为 $ x=lr(\{x_i^L | x_j^R\}) $；立即选项的非空传递闭包给出后续位置，否定交换左右并递归取否定。令 $"LF"(x,y):=not(y<=x)$，并以结构递归规定
$ x<=y quad <=> quad (forall i,"LF"(x_i^L,y)) and (forall j,"LF"(x,y_j^R)) $。
定义 $x<y:=x<=y and not(y<=x)$、$x approx y:=x<=y and y<=x$，以及 $x parallel y:="LF"(x,y) and "LF"(y,x)$。基本常数为 $0=lr(\{ | \})$、$1=lr(\{0 | \})$ 和 $"star"=lr(\{0 | 0\})$。

析取和允许当前方在任一分量中走一步，另一分量保持不变，并定义 $x-y=x+(-y)$；按 $approx$ 取商所得的博弈类记为 $cal(G)$。预博弈 $x$ 的序数生日为
$ b(x)=op("max")(union.big_(i)(b(x_i^L)+1),union.big_(j)(b(x_j^R)+1)) $，
序数 $o$ 的规范预博弈 $"ord"(o)$ 以全部 $"ord"(c)$（$c<o$）为左选项而无右选项；短预博弈是指着法指标集有限且所有选项递归为短的预博弈。无偏预博弈满足 $-x approx x$，且其所有选项无偏；序数 Nim 堆 $"nim"(o)$ 允许双方走到任意 $"nim"(c)$（$c<o$），Grundy 值由 $gamma(x)=op("mex")lr(\{gamma(x_i^L) | i\})$ 递归定义。数值预博弈要求每个左选项严格小于每个右选项，且所有选项递归为数值预博弈，其等价类商记为 $cal(S)$；若 $z$ 严格位于 $x$ 的全部左选项与全部右选项之间，称 $z$ 嵌于 $x$；二进有理数 $d$ 的规范预博弈记为 $"dy"(d)$。
]

#theorem[代数结构、序数界与规范表示][
立即选项关系及后续位置关系均良基，递归比较是预序，取反使其反向。任意 $x,y$ 至少满足 $x<y$、$x approx y$、$y<x$、$x parallel y$ 之一；与 $0$ 比较时，正、负、零等价及与零模糊四类两两排斥且穷尽。

$cal(G)$ 是非平凡的偏序交换群，和对序平移单调，满足消去律及 $-x+x approx 0$；并且 $x-y<=0$ 当且仅当 $x<=y$。元素 $"star"$ 的加法阶为 $2$，且与 $0$ 不可比。生日沿每个选项严格下降，且 $b("ord"(o))=o$；映射 $o mapsto "ord"(o)$ 严格保序并反映序与等价，而
$ -"ord"(b(x))<=x<="ord"(b(x)) $；
若 $b(x)<o$，两端均为严格不等式。短性对常数、取反、和、差封闭，短预博弈的生日小于 $omega_0$。

每个无偏预博弈或等价于 $0$，或与 $0$ 模糊，且 $x+x approx 0$。Sprague–Grundy 定理给出 $x approx "nim"(gamma(x))$，故每个无偏博弈唯一对应一个序数 Nim 堆；有限情形满足
$ "nim"(a)+"nim"(b) approx "nim"(op("xor")(a,b)) $。
数值预博弈两两可比且不模糊，$"LF"$ 与严格序重合，其商 $cal(S)$ 是非平凡线性有序交换群。简单性定理断言：嵌于 $x$ 且没有更简单嵌合选项的数值预博弈与 $x$ 等价。每个短数值预博弈唯一等价于某个 $"dy"(d)$。
]

#proof[
良基性与比较关系的性质由博弈树上的同时归纳得到，四分法结合递归判据与排中律。和、序与取反的性质由对两棵博弈树作嵌套归纳得到，逆元律来自镜像应着；生日和序数嵌入使用超限递归，短性则沿有限选项归纳。Grundy 定理由最小排除值归纳和 Nim 堆的应着策略得到，Bouton 公式再对二进制位归纳；数值博弈的全序性与简单性定理由选项夹逼推出，二进表示则对生日归纳。
]

#definition[亏损形式、宇宙与远星][
亏损玩法规定无合法着法者获胜。增强博弈形式是带左右两个墓碑标记的有限博弈树，按选项集及标记的递归同构取商；每个形式写成 $G=(L,R,t_L,t_R)$，并具有交换幺半群加法与交换左右角色的共轭。结局四元类的偏序满足 $R<N<L$、$R<P<L$，而 $N,P$ 不可比；不含任何墓碑的形式称为朴素形式，它们与短预博弈相互对应。

亏损宇宙是非空的朴素形式集，对加法、共轭、取选项以及由非空有限左右选项构造无墓碑形式封闭。定义
$ G>=_U H quad <=> quad forall X in U, o(H+X)<=o(G+X) $，
并以双向不等式定义模 $U$ 等价。左维护要求 $G$ 的每个右选项不小于 $H$ 的某右选项，或其某个左选项不小于 $H$，右维护条件对偶；强度条件分别要求加入任意左端型测试形式后左方先手获胜，以及加入任意右端型测试形式后右方先手获胜。

令远星为 $m->infinity$ 时的 $"nim"(m)$；称 $g,h$ 远星等价，如果对每个短博弈 $x$，当 $m$ 充分大时，$g+x+"nim"(m)$ 与 $h+x+"nim"(m)$ 具有相同结局。定义 $"up"=lr(\{0 | "star"\})$、$"down"=lr(\{"star" | 0\})$；若 $g$ 远星等价于整数倍 $n dot.o "up"$，则称 $g$ 的整数原子权为 $n$。
]

#theorem[亏损比较与原子权演算][
对任意亏损宇宙 $U$，关系 $G>=_U H$ 成立当且仅当 $G,H$ 同时满足左右维护条件及相应的端型强度条件；模 $U$ 等价在加法下保持。对每个 surreal 数 $s$，有 $lr(\{s | s\})=s+"star"$ 及 $lr(\{s+"star" | s+"star"\})=s$。整数原子权在取反时变号，并对短加数可加。若短博弈的原子权为 $n$，则其与远星相加最终为正、负或模糊，分别等价于 $n>=1$、$n<=-1$ 或 $n=0$；两项领先规则给出若 $n>=2$ 则该博弈为正，而 $"up"+"star"$ 表明界不可改进。

对非空整数表 $A,B$，形式 $lr(\{A | B\})$ 等于某个整数，当且仅当所有 $a in A$、$b in B$ 均满足 $a+2<=b$。若有限选项均有整数原子权，且
$ x=op("max")_(l in L)(f_L(l)-1)<=y=op("min")_(r in R)(f_R(r)+1) $，
则 $lr(\{L | R\})$ 的原子权在远星最终为正时为 $y$，最终为负时为 $x$，最终模糊时为 $0$。
]

#proof[
比较定理的充分性由二分杀手序列和结局分离形式给出，必要性则逐一考察选项及端型测试形式；原子权结论由远星比较的稳定化及对有限选项的归纳得到。
]

== 可数支撑迭代、内模型强迫与强迫公理

#definition[可数俱乐部与正规理想][
设 $X$ 为集合，$lr([X])^(<= omega)$ 是 $X$ 的可数子集按包含关系组成的偏序。子族 $cal(C)$ 称为俱乐部，如果它共终，并且对每个递增序列 $(a_n)$ 都有 $union.big_(n<omega) a_n in cal(C)$；子族称为平稳的，如果它与每个俱乐部相交。对 $X$-指标族 $(cal(C)_x)$，其对角交为 $op("diagInter")(cal(C)) = lr(\{ a | forall x in a, a in cal(C)_x \})$。给定有限元运算 $h$，令 $cal(C)_h$ 为所有对 $h$ 封闭的可数子集所成的族；$lr([X])^(<= omega)$ 上的理想称为精细理想，如果它非平凡、对可数交封闭，并含有每个 $lr(\{a | x in.not a\})$；称为正规理想，如果它非平凡且对对角并封闭。俱乐部族的对角交仍是俱乐部，平稳族上的每个选择回归映射都在某个平稳子族上取常值，正规理想恰好满足这一压下性质，且每个俱乐部都含有某个 $cal(C)_h$。
]

#definition[完全嵌入、真强迫与链条件][
设 $P,Q$ 为强迫预序。对映射 $i:P -> Q$，称 $p_0$ 是 $q$ 的一个 $i$-约化，如果每个满足 $r <= p_0$ 的条件 $r$ 的像都与 $q$ 相容；若 $i$ 单调、反射相容性，并且每个 $q$ 都有约化，则称 $i$ 为完全嵌入。设 $M$ 为传递 ZF 模型，$P$ 是 $M$ 中的强迫预序；弱强迫按名称的秩与公式结构递归定义，泛型滤子 $G$ 通过名称赋值产生泛型扩张 $M[G]$。称 $P$ 在 $M$ 中为真强迫，如果存在内部俱乐部 $cal(C)$，使其中每个条件都有对 $cal(C)$ 中所有稠密集均为泛型条件的增强；$P$ 满足 $kappa$-链条件，是指 $M$ 中每个反链的模型基数都小于 $kappa$。
]

#theorem[完全嵌入、内模型强迫与保持性质][
对单调且反射相容性的 $i:P -> Q$，完全嵌入、预稠密子集像的保持以及极大反链的单射保持彼此等价；每个稠密嵌入都是完全嵌入，并诱导布尔完成的同构。模型内的基本对象均可内部构造，真强迫性可由一阶公式表达并可反射到可数初等子模型。弱强迫关系单调、对稠密性封闭并且统一可定义，真值引理断言 $M[G] models phi$ 当且仅当存在 $p in G$ 强迫 $phi$，且 $M[G]$ 是与 $M$ 具有相同序数的传递 ZF 模型。若 $P$ 满足 $kappa$-链条件且 $kappa$ 在 $M$ 中正则，则 $M[G]$ 保持所有不小于 $kappa$ 的基数与正则基数；真强迫保持 $(omega_1)^M$ 的正则性及数值。
]

#proof[
约化给出预稠密性，极大反链刻画由逐个增强条件得到，正则开代数上的任意并与补给出所诱导的布尔同态；内部对象由定义性、良基递归及公式归纳构造，压下刻画则把可数闭包要求编码为有限元运算。链条件覆盖引理收集决定每个可能值的相容条件，排除新的共终映射即得基数与正则性的保持。
]

设 $alpha$ 为带最小元和最大元的有界良序，$I$ 是其上的可数支撑迭代；对二进制序列 $r:bb(N) -> 2$，令 $op("Mrp")(r)$ 的条件为 $lr([omega_3])^(aleph_0)$ 中可数长度的连续严格递增链，并在其终段满足由 $r$ 选出的反射要求。记 $op("MA")(kappa)$ 为 Martin 公理，$"PFA"$、$"SPFA"$ 与 $"MM"$ 分别表示真强迫公理、半真强迫公理与 Martin 最大值；Suslin 树是不可数且所有链与反链均可数的集合论树。

#theorem[可数支撑迭代、映射反射与强迫公理][
若可数支撑迭代 $I$ 满足逐阶段反链混合性质，并且每个非终段都在相应初始段迭代上给出真强迫，则终段初始段强迫也是真强迫。对任意稠密集族 $(D_i)_(i in I)$，存在一个由 $I$ 与 $op("Mrp")(r)$ 的不交并的可数子集组成的俱乐部 $cal(W)$，使每个 $p_0 in cal(W)$ 都有增强 $q <= p_0$，并且对每个 $i in cal(W)$，存在 $s in D_i inter cal(W)$ 使 $q <= s$；因此 $op("Mrp")(r)$ 是真强迫。若 $kappa$ 在 $M$ 中是超紧基数，则存在 $M$ 中的函数 $f:kappa -> V_kappa^M$，使对每个 $M$-基数 $lambda >= kappa$ 与每个满足 $abs(op("tc")(lr(\{x\})))^M <= lambda$ 的 $x in M$，都存在 $P_kappa(lambda)^M$ 上的超紧度量；由任一包含 $f$、$kappa$、$x$ 的传递集合得到的内部超幂嵌入 $j$ 均满足 $lr(chevron.l kappa, x chevron.r) in j(f)$。Solovay 几乎不交编码偏序是 $sigma$-中心的，故 $op("MA")(kappa)$ 给出：对大小不超过 $kappa$ 的几乎不交族 $cal(A)$ 及任意 $X subset cal(A)$，存在 $S subset bb(N)$ 使 $abs(S inter a) < aleph_0 <=> a in X$；于是对每个 $aleph_0 <= lambda <= kappa$ 有 $2^lambda = frak(c)$，特别地 $op("MA")(aleph_1)$ 蕴含 Suslin 假说。$"PFA"$ 蕴含 $frak(c)=aleph_2$ 与 Suslin 假说；$"MM"$ 还蕴含 $op("NS")_(omega_1)$ 是 $aleph_2$-饱和的、奇异基数假说成立，并且 $"SPFA" arrow.l.r.double "MM"$。
]

#proof[
迭代情形对阶段作良基超限归纳，并取对支撑、截断、更新与稠密开投影封闭的可数包络；映射反射情形在封闭俱乐部中递归选择同时进入所有相关稠密集的增强条件。超紧度量、超幂及反例条件可写成统一可定义公式并相对化到适当传递集合，若出现反例则取最小反例基数，再通过度量投影和因子嵌入降到更小基数。几乎不交编码由有限茎集中控制，可直接应用 $op("MA")(kappa)$；对非平稳理想的饱和性，先将反链扩张为极大反链，再用密封强迫沿对角并射击俱乐部，$"MM"$ 与压下引理遂给出所需枚举。
]

== 序数的结构、算术与空间

#definition[标准形、自然运算与基本序列][
以 $omega$ 为底，每个序数 $alpha$ 唯一对应一个有限支撑函数 $c_alpha$，使 $alpha = sum_e omega^e c_alpha(e)$。赫森贝格自然和逐点相加系数，自然积则按指数的自然和作卷积。非零序数 $alpha < epsilon_0$ 唯一写成 $alpha = beta + omega^gamma$，其中 $beta$ 的每个指数均不小于 $gamma$；令 $q_0(x) = 0$，并递归定义基本序列
$ q_alpha(x) = cases(beta & "若" gamma = 0, beta + omega^delta x & "若" gamma = delta + 1, beta + omega^(q_gamma(x)) & "若" gamma "为极限"). $
递归伪范数由 $p(0) = 0$、$p(alpha) = max_(e in op("supp")(c_alpha)) max(p(e), c_alpha(e))$ 给出。对有限集 $X subset bb(N)$，沿其递增枚举依次作用基本序列所得的值记为 $E(alpha, X)$；若 $E(alpha, X) = 0$，称 $X$ 为 $alpha$-大。
]

#definition[构造性序数、秩、层级与序数空间][
构造性预序数由载体及传递、外延、良基的严格关系组成，构造性序数为其关系同构类，严格序由“同构于对方的一个严格初段”给出。元素秩与整体秩分别为 $r_A(a) = sup_(b < a)(r_A(b) + 1)$ 与 $rho(A) = sup_(a in A)(r_A(a) + 1)$。序列树是含空序列并对前缀封闭的有限序列集合；克莱尼–布劳威尔序令空序列最大、真扩充小于原序列，其余按首个不同字母比较。

给定映射 $F$，瓦伦蒂尼层级递归定义为 $B_gamma = lr(\{x in A | F(x) subset union.big_(i < gamma) B_i\})$，其闭包序数是首次不再产生新元素的阶段；拉贾链自由集由不能启动无限链 $x_0 in F(a)$、$x_(n+1) in F(x_n)$ 的元素 $a$ 组成。划分箭头 $alpha -> (beta_0, dots, beta_(k-1))^n$ 指每个 $n$ 元子集的 $k$ 染色有某色、序型为相应目标的齐次子集。

序数区间赋予序拓扑。函数 $f : [1, kappa) -> [1, kappa)$ 若严格递增，并在每个极限处取此前函数值的上确界，则称为正规函数；不动点导数枚举正规函数的不动点，闭无界子集也具有正规枚举函数。
]

#lemma[标准形算术与步进][
系数函数给出反字典序：$alpha < beta$ 当且仅当存在最大不同指数 $e_0$ 使 $c_alpha(e_0) < c_beta(e_0)$，而所有 $e > e_0$ 处两系数相等。自然和与自然积构成交换半环，自然和关于两个变量严格单调，自然积在另一因子非零时严格单调，并且 $alpha + beta <= alpha \# beta$、$alpha beta <= alpha times.o beta$。基本序列满足 $q_alpha(x) < alpha$，并在指数分离时满足 $q_(beta + alpha)(x) = beta + q_alpha(x)$。若 $alpha < beta < epsilon_0$ 且 $p(alpha) < x$，则 $alpha <= q_beta(x)$，等号恰在 $beta = alpha + 1$ 时成立；此外 $p(alpha) - 1 <= p(q_alpha(x)) <= max(p(alpha), x)$。伪范数判据保证从 $beta$ 经有限次基本序列步进到达 $alpha$。秩函数的值域恰为初始段 $[0, rho(A))$，严格单调映射不降低秩，良序型的整体秩等于其序型。
]

#theorem[级数、划分、层级与空间定理][
超限和在极限处连续，并可在任意中间序数处分裂：
$ sum_(i < lambda) f(i) = sup_(delta < lambda) sum_(i < delta) f(i), quad sum_(i < lambda) f(i) = sum_(i < gamma) f(i) + sum_(gamma <= i < lambda) f(i). $
可数序数集 $C$ 的全体子集上确界仍可数，因此任意 $omega$-指标序数级数的双射重排和只有有限多个。

划分方面，无限拉姆齐定理给出 $omega -> (omega, dots, omega)^n$，且总有 $alpha -> (alpha, 2)^2$；但 $alpha -> (abs(alpha) + 1, omega)^2$ 不成立。每个序数都是强的：良序型的任意子集可分成有限个依序排列的加法不可分解块，并保持各块序型的总和。

在良序字母表上，序列树上的克莱尼–布劳威尔序良基当且仅当该树没有无限分支。瓦伦蒂尼总并集等于拉贾链自由集，在闭包序数处已经稳定，并且不属于 $F$ 的值域，从而给出康托尔幂集定理。若 $c$ 为不可数正则基数，则不动点导数、闭无界集枚举以及少于 $c$ 个正规函数的公共值交仍为正规函数。$alpha$-大性对超集封闭；指数分离时，$beta + alpha$-大性等价于分解为严格有序的 $alpha$-大块与 $beta$-大块。

每个闭序数区间 $[0, a]$ 紧，半开区间 $[0, a)$ 局部紧，后者的单点紧化典范同胚于 $[0, a]$。$[0, omega_1)$ 的每个 $sigma$-紧子集包含于某个 $[0, b]$，$b < omega_1$，因而有紧闭包；整个空间既非 $sigma$-紧，也没有稠密的 $sigma$-紧子集。每个真闭初段 $[0, o]$，$o < omega_1$，均可数，$omega_1$ 以下的任意可数族也有严格上界。

在局部紧豪斯多夫空间 $K$ 上等价：每个 $sigma$-紧子集有紧闭包；每个 $C_0(K)$ 函数在某个紧集之外为常数；每个 $C_0(K)$ 函数在某个紧集之外为零。特别地，$[0, omega_1)$ 上消失于无穷的函数最终恒为零，$[0, omega_1]$ 上的连续函数最终恒等于 $f(omega_1)$。

在不可数集合上，可数余可数可测空间的迪厄多内测度在 $E$ 可数时取 $0$、否则取 $1$。它是取值为 $0$ 或 $1$ 的概率测度，单点均为零测集，且不同于任何狄拉克测度；性质几乎处处成立当且仅当其失败集可数。因此 $[0, omega_1]$ 上的连续函数几乎处处等于其终点值。
]

#proof[标准形把自然运算化为有限支撑系数上的逐点运算或卷积，超限和则由字典序序型给出连续性、分裂及重排和的有限性；克莱尼–布劳威尔定理由可及性归纳得到，瓦伦蒂尼层级与正规函数由超限递归分析。空间结论利用闭初段的紧性以及 $omega_1$ 以下可数族的有界性。]

#corollary[典型例子与尖锐性][
在 $bb(N)$ 上取 $F(n) = lr(\{k in bb(N) | k < n\})$，则第 $m$ 层为 $lr(\{k | k <= m\})$，闭包序数为 $omega$。奇偶交错级数的单射重排和可以有无限多个；非空常值序列集合没有无限分支，却使克莱尼–布劳威尔序不良基。
]

== 拓扑 Ramsey 空间与抽象 Ellentuck 定理

#definition[拓扑 Ramsey 空间与基本集合][
设 $R$ 为非空预序拓扑空间，$cal(A)$ 为预序集，并给定有限逼近 $r_n:R -> cal(A)$。若该结构满足公理 A.1—A.4，其拓扑与把 $cal(A)$ 视为离散空间所得的乘积拓扑相容，且 $R$ 按各坐标 $r_n(A)$ 映入 $bb(N) -> cal(A)$ 后的像为闭集，则称 $R$ 为拓扑 Ramsey 空间。每个 $a in cal(A)$ 有唯一长度 $|a|$。若存在 $B in R$ 及 $n <= m$，使 $a=r_n(B)$、$b=r_m(B)$，则称 $a$ 是 $b$ 的初始段。

对 $B in R$ 定义
$ [B]=lr(\{A in R | A <= B\}), quad [a,B]=lr(\{A in R | A <= B and exists n, r_n(A)=a\}), quad [n,B]=[r_n(B),B]. $
近似 $a$ 在 $B$ 中的深度是满足 $a <= r_k(B)$ 的最小自然数 $k$；若不存在这样的 $k$，则深度取 $infinity$。由所有非空基本集合 $[a,B]$ 生成的拓扑记作 $tau_E$，称为 Ellentuck 拓扑。
]

#definition[融合、严格有限化与抽象 Baire 性质][
称序列 $(A_n)$ 为融合序列，如果对每个 $n$ 都有 $A_(n+1) in [n,A_n]$。更一般地，给定严格递增的自然数序列 $(n_k)$，若 $Y_(k+1) in [n_k,Y_k]$ 对所有 $k$ 成立，则称 $(Y_k)$ 为沿 $(n_k)$ 的一般融合序列。

若 $a$ 是 $b$ 的初始段且 $a != b$，则称 $a$ 是 $b$ 的真初始段。严格有限化公理 A.2(3) 要求：若 $a$ 是 $b$ 的真初始段且 $b <= c$，则存在 $c$ 的真初始段 $d$ 使 $a <= d$。第 $n$ 近似像定义为
$ I_n(a,A)=lr(\{r_n(D) | D in [a,A]\}). $
称 $X subset R$ 具有抽象 Baire 性质，如果每个非空 $[a,A]$ 都含有非空基本集合 $[c,C]$，使得 $[c,C] subset.eq [a,A]$，并且 $[c,C] subset.eq X$ 或 $[c,C] inter X=emptyset$。
]

#proposition[基本拓扑、融合与深度][
度量柱集既开又闭，$R$ 为 Hausdorff 且全不连通；锥 $[B]$ 以及基本集合 $[a,B]$、$[n,B]$ 在度量拓扑中均为闭集。对每个 $B$，集合
$ lr(\{a in cal(A) | exists m, a <= r_m(B)\}) $
自动可数，因此每个锥和基本集合都是波兰空间及标准 Borel 空间；若 $cal(A)$ 可数，则 $R$ 本身是波兰空间。非空基本集合构成 $tau_E$ 的基，$tau_E$ 细于度量拓扑，每个 $[a,B]$ 在其中既开又闭，近似像则给出 Ellentuck 邻域的等价刻画。

每条融合序列都有唯一极限 $L$，满足 $L <= A_k$ 且 $L in [n,A_n]$；一般融合序列也有唯一极限，并属于所有相应的 $[n_k,Y_k]$。若 $C in [L]$，则存在无穷多个 $n$ 及 $s in cal(A)$，使
$ op("depth")_(A_n)(s)=n, quad C in [s,A_n]. $
在严格有限化下，任意 $m in bb(N)$ 的有界深度集合
$ lr(\{c in cal(A) | op("depth")_A(c) <= m\}) $
是有限的，并且 $|a| <= op("depth")_B(a)$、$op("depth")_B(r_n(B))=n$；沿有限深度的真初始段，深度严格增加。
]

#proof[
公理的有限延拓与乘积闭性给出可数近似及波兰结构，Ellentuck 部分则由基本集合的生成定义直接验证。融合极限由闭基本集套的交确定，覆盖性质通过逐层选取深度恰为 $n$ 的近似得到。严格有限化反复截取真初始段，从而给出长度—深度界、严格单调性及有界深度集合的有限性。
]

#definition[完全 Ramsey 集与 Ramsey 零集][
设 $X subset R$。若 $[a,B] subset.eq X$，则称 $B$ 接受 $a$；若 $op("depth")_B(a)=k$ 时没有 $A in [k,B]$ 接受 $a$，则称 $B$ 拒绝 $a$。接受或拒绝 $a$ 统称为判定 $a$。

称 $X$ 完全 Ramsey，如果对任意 $a in cal(A)$、$B in R$ 及有限深度 $op("depth")_B(a)=k$，存在 $A in [k,B]$，使 $[a,A] subset.eq X$ 或 $[a,A] inter X=emptyset$。若总可选择 $A$ 使 $[a,A] inter X=emptyset$，则称 $X$ 为 Ramsey 零集。
]

#lemma[判定融合与拒绝传播][
若 $op("depth")_(B_0)(a_0)=k_0$，则存在 $A in [k_0,B_0]$，它判定所有满足 $a_0$ 为其初始段且 $[b,A]$ 非空的 $b$。若 $A_0$ 判定所有这样的延拓并拒绝 $a_0$，则存在 $D in [k_0,A_0]$，使对所有 $C in [a_0,D]$ 及 $m >= |a_0|$，$A_0$ 都拒绝 $r_m(C)$。因此，对每个满足 $[b,D]$ 非空的相应延拓 $b$，$A_0$ 均拒绝且不接受 $b$。
]

#theorem[抽象 Ellentuck 定理][
对任意 $X subset R$，以下性质等价：$X$ 完全 Ramsey；$X$ 具有抽象 Baire 性质；$X$ 在 Ellentuck 拓扑 $tau_E$ 中具有 Baire 性质。类似地，$X$ 为 Ramsey 零集，当且仅当它在 $tau_E$ 中无处稠密，也当且仅当它在 $tau_E$ 中贫乏。

此外，$(R,tau_E)$ 是 Baire 空间；完全 Ramsey 集对补集和可数并封闭，Ramsey 零集对可数并封闭。每个度量开集以及每个度量 Borel 集都是完全 Ramsey 集。
]

#proof[
对给定的有限深度基本集合，将所有相关延拓逐层编码并反复细化，得到同时判定所有非空延拓的判定融合。若出现拒绝，则用公理 A.4 沿融合传播拒绝，并把不能齐次化的部分控制在 Ramsey 零集内；若出现接受，则直接得到包含于 $X$ 或与 $X$ 不交的基本集合。反向由抽象 Baire 性质逐层判定，而 Ellentuck 拓扑的 Baire 性及可数闭包把 Baire 可测性化为同一局部条件。对有限颜色的各原像应用这一结论即得着色情形。
]

#corollary[有限 Borel 着色][
设 $c:R -> lr(\{0,dots,k-1\})$ 为度量 Borel 着色。若 $op("depth")_A(s)=n$，则存在 $B in [n,A]$ 及颜色 $i$，使 $c$ 在 $[s,B]$ 上恒等于 $i$。若仅已知 $s <= r_n(A)$，则可取 $d <= n$ 使 $op("depth")_A(s)=d$，并找到 $B in [d,A]$ 使 $c$ 在 $[s,B]$ 上常值。同一结论也适用于锥上由有限个 Baire 可测部分组成的划分。
]

#example[典型空间与深度尖锐性][
取 $R=[bb(N)]^infinity$，预序为包含关系，$r_n(A)$ 为 $A$ 的前 $n$ 个元素组成的有限集。此时 $[A]$ 是 $A$ 的所有无限子集组成的集合，而 $[s,A]$ 由所有以 $s$ 为初始段的无限子集 $X subset A$ 组成；该空间满足严格有限化。

令 $s=lr(\{0\})$，并定义度量可测着色
$ c(X)=cases(0 & "若" 1 in X, 1 & "否则"). $
不存在 $B in [2,bb(N)]$ 使 $c$ 在 $[s,B]$ 上常值。这里 $s$ 的深度小于 $2$，说明着色结论必须按精确深度细化，不能把 $[op("depth")_A(s),A]$ 任意替换为更深的 $[n,A]$。

此外，在二元离散空间上取相等预序，并令第 $0$ 层近似为空、第 $k+1$ 层近似为 $(k,b)$，便得到一个有限承载的拓扑 Ramsey 空间；两个元素的锥彼此不交，给出了非平凡性的有限见证。
]

== 广义 Baire 空间与 Arsenin–Kunugui 选择定理

#definition[组合概念与基数不变量][
设 $kappa$ 为正则基数并与序数代表等同。记
$ lr([kappa])^{<kappa}=lr(\{x subset.eq kappa | abs(x)<kappa\}), quad lr([kappa])^kappa=lr(\{x subset.eq kappa | abs(x)=kappa\}), quad cal(M)_kappa=lr(\{f:kappa->kappa | f "严格递增"\}), $
并定义
$ f <=_(kappa)^* g arrow.l.r.double abs(lr(\{alpha<kappa | g(alpha)<f(alpha)\}))<kappa, quad a subset.eq_(kappa)^* b arrow.l.r.double abs(a without b)<kappa. $
函数族有界、支配分别是指存在函数最终控制其全体成员、对每个函数都有族中成员最终控制它；大子集族的相应概念经严格递增枚举定义。称 $cal(A) subset.eq lr([kappa])^kappa$ 为 $kappa$-中心族，若每个非空且基数小于 $kappa$ 的子族之交给出基数 $kappa$ 的集合；集合 $b$ 是其 $kappa$-伪交，若 $abs(b)=kappa$ 且对所有 $a in cal(A)$ 均有 $b subset.eq_(kappa)^* a$。$kappa$-塔是按 $subset.eq_(kappa)^*$ 递减、值域为中心族且没有伪交的大子集序列。$frak(b)_kappa$、$frak(d)_kappa$、$frak(p)_kappa$、$frak(t)_kappa$ 分别为无界函数族、支配函数族、无伪交中心族及 $kappa$-塔的最小基数。
]

#definition[广义乘积拓扑与选择原理][
对拓扑空间族 $(X_i)_(i in I)$，$kappa$-乘积拓扑由盒 $product_(i in S) U_i$ 生成，其中 $S subset.eq I$、$abs(S)<kappa$ 且各 $U_i$ 开。广义 Cantor 空间、幂集空间、Baire 空间分别记为 $2^kappa$、$cal(P)(kappa)$、$kappa^kappa$，初段柱为 $C(s,alpha)=lr(\{x subset.eq kappa | x inter alpha=s\})$。空间称为 $P_kappa$-空间，若少于 $kappa$ 个开集之交仍为开集；$kappa$-紧、$K_kappa$、$kappa$-Lindelöf 分别是指每个开覆盖有基数小于 $kappa$ 的子覆盖、可表为至多 $kappa$ 个 $kappa$-紧子空间之并、或每个开覆盖有基数至多 $kappa$ 的子覆盖。$kappa$-覆盖是没有成员等于全空间且每个小于 $kappa$ 的集合含于某成员的开覆盖，$gamma_kappa$-覆盖还要求基数为 $kappa$ 且每点被少于 $kappa$ 个成员遗漏；$Omega_kappa(X)$、$Gamma_kappa(X)$ 表示基数为 $kappa$ 的开 $kappa$-覆盖与开 $gamma_kappa$-覆盖。
选择原理 $S_1^kappa$、$S_(<kappa)^kappa$、$U_(<kappa)^kappa$ 依次从每个覆盖选一个成员、少于 $kappa$ 个成员，并考察各次选取之并；$kappa$-Hurewicz、$kappa$-Menger、$gamma_kappa$-空间依次由 $U_(<kappa)^kappa$ 作用于开覆盖与 $Gamma_kappa(X)$、$S_(<kappa)^kappa$ 作用于开覆盖、以及每个开 $kappa$-覆盖具有 $gamma_kappa$-子覆盖来定义。不可数 $kappa$ 若使 $2^kappa$ 为 $kappa$-紧则称为弱紧基数。
]

#definition[矩形闭截面类与选择关系][
设 $X$ 可测、$Y$ 拓扑。可数矩形闭截面类 $cal(R)(X,Y)$ 由形如
$ C=inter.big_(m<omega) lr(((D_m times Y) union (X times F_m))) $
的关系组成，其中各 $D_m$ 可测、各 $F_m$ 闭；$M$ 在 $E$ 内被矩形 $sigma$-覆盖，是指存在 $C_n in cal(R)(X,Y)$ 使 $C_n subset.eq E$ 且 $M subset.eq union.big_(n<omega) C_n$。$(P,N)$ 在 $B$ 上局部矩形可分，是指存在可测集 $A_m subset.eq X$ 使每个 $P inter (A_m times V_m)$ 在 $E$ 内被矩形 $sigma$-覆盖，且 $N inter (B times Y) subset.eq union.big_(m<omega)(A_m times V_m)$；有限目标组与比较对称为链式不可分离，若对任意可测集 $D_i,B_l$ 满足 $lr((inter.big_(i<r) D_i) inter (inter.big_(l<q) B_l))=emptyset$，就不能同时使各 $M_i inter (D_i^c times Y)$ 被矩形 $sigma$-覆盖并使各 $(P_l,N_l)$ 在 $B_l^c$ 上局部可分。
关系 $E subset.eq X times Y$ 的均匀化是满足 $S subset.eq E$ 且每个非空竖截面恰含 $S$ 中一点的集合；闭关系称为沿收敛基列纤维序列紧，若 $u_n -> u$ 且 $(u_n,v_n) in E$ 时 $(v_n)$ 有收敛子列。
]

#lemma[组合、拓扑与闭图选择][
若 $kappa$ 正则，子集有界当且仅当其基数小于 $kappa$，共尾当且仅当其基数为 $kappa$，且少于 $kappa$ 个 club 的交仍为 club；大子集的唯一严格递增枚举给出 $lr([kappa])^kappa$ 与 $cal(M)_kappa$ 的典范双射。正则时 $kappa$-乘积盒构成拓扑基，离散纤维时该拓扑为零维 Hausdorff 的 $P_kappa$-空间；幂集空间同胚于 $2^kappa$，大子集子空间同胚于 $cal(M)_kappa$。
若 $U$ 可度量 Borel、$V$ 波兰 Borel，闭关系 $E subset.eq U times V$ 沿收敛基列纤维序列紧，则对闭集 $F subset.eq V$ 投影 $pi_U(E inter (U times F))$ 闭，竖截面紧且 Effros 可测，故有 Borel 均匀化。
]
#proof[
有界性、共尾性及 club 交的性质来自正则性，典范同胚由特征函数及递增枚举给出。闭图选择先由序列紧性得到闭投影、紧截面和 Effros 可测性，再应用 Kuratowski–Ryll-Nardzewski 选择定理。
]

#theorem[广义不变量与选择特征][
$cal(M)_kappa$ 既无界又支配，故 $frak(b)_kappa$ 与 $frak(d)_kappa$ 可在 $cal(M)_kappa$ 或 $lr([kappa])^kappa$ 上计算；$frak(b)_kappa$ 正则且严格大于 $kappa$，存在基数为 $frak(d)_kappa$ 的支配大子集族。于是
$ kappa^+ <= frak(p)_kappa <= frak(t)_kappa <= frak(b)_kappa <= frak(d)_kappa <= 2^kappa. $
若 $kappa$ 弱紧，则 $cal(P)(kappa)$ 为 $kappa$-紧且 $kappa$ 强不可达。选择性质满足
$ K_kappa arrow.r.double.long kappa"-Hurewicz" arrow.r.double.long kappa"-Menger" arrow.r.double.long kappa"-Lindelöf". $
对零维 $P_kappa$-空间，$kappa$-Hurewicz（相应地 $kappa$-Menger）等价于 $kappa$-Lindelöf 且到 $cal(M)_kappa$ 的每个连续像有界（相应地无一支配）；把 $cal(M)_kappa$ 换成 $lr([kappa])^kappa$ 结论不变。基数小于 $frak(b)_kappa$ 的空间满足 $S_1^kappa(Gamma_kappa,Gamma_kappa)$。若 $kappa$ 强不可达，非 Hurewicz、非 Menger、非 $gamma_kappa$ 性质的临界基数分别为 $frak(b)_kappa$、$frak(d)_kappa$、$frak(p)_kappa$。对 $S subset.eq cal(P)(kappa)$ 且 $kappa<=abs(S)$，Korch–Weiss 定理给出
$ S "为" gamma_kappa"-空间" arrow.l.r.double S "满足" S_1^kappa(Omega_kappa,Gamma_kappa), $
且这等价于每个到 $lr([kappa])^kappa$ 的连续 $kappa$-中心像都有 $kappa$-伪交。
]
#proof[
严格递增主函数及大子集的典范枚举把函数族与集合族的有界性、支配性互相转化，中心族、塔与伪交的阈值给出不变量链。正则性、闭开不交细化及连续严格递增主函数给出 Hurewicz 与 Menger 的组合刻画；弱紧性推出强不可达性，临界基数等式由相应的选择阈值和反例构造得到。
]

#theorem[Saint Raymond 分解与 Arsenin–Kunugui 定理][
设 $X$ 波兰 Borel、$Y$ 紧波兰 Borel，$E subset.eq X times Y$ 为 Borel 集，其每个竖截面
$ E_x=lr(\{y in Y | (x,y) in E\}) $
均为 $sigma$-紧集。则存在 Borel 集 $C_n subset.eq X times Y$，使
$ E=union.big_(n<omega) C_n, $
且每个 $(C_n)_x$ 紧；特别地，$pi_X(E)$ 为 Borel 集，$E$ 具有 Borel 均匀化。更一般地，若 $U,V$ 为任意波兰 Borel 空间，$E subset.eq U times V$ 为 Borel 集且竖截面皆 $sigma$-紧，则 $pi_U(E)$ 为 Borel 集，并存在 Borel 均匀化 $S subset.eq E$；其图像为 $S$ 的 Borel 选择子在 $pi_U(E)$ 上唯一。
]
#proof[
Hurewicz 树对角化表明满足逐层逼近条件的集合非 $sigma$-紧。若 $E$ 不能在自身内被矩形 $sigma$-覆盖，则从链式不可分系统出发逐层分裂并以 Baire 柱细化，得与截面皆 $sigma$-紧相矛盾的构造；故 $E$ 被可数个矩形闭截面关系覆盖，紧值域给出分解与均匀化。一般情形将 $U$ 嵌入实直线、$V$ 嵌入 Hilbert 立方体，应用紧值域情形后沿单射乘积 Borel 嵌入拉回；投影可测性由 Lusin–Souslin 定理得到。
]

== 决定性、内模型与精细结构

#definition[无限博弈][
设 $A$ 为离散字母表，一次对局是函数 $x:bb(N) -> A$；先手策略 $sigma$ 在偶数长度历史上指定一步，后手策略 $tau$ 在奇数长度历史上指定一步，每一对 $(sigma,tau)$ 产生唯一的对局。给定收益集 $X$，若所有遵循 $sigma$ 的对局均属于 $X$，称 $sigma$ 为先手的获胜策略；若所有遵循 $tau$ 的对局均不属于 $X$，称 $tau$ 为后手的获胜策略；若二者之一存在，称 $X$ 所定义的游戏是决定的。
]

两种获胜策略不能同时存在；首步分解把先手获胜化为存在首步 $a_0 in A$ 使后手在剩余游戏中获胜，把后手获胜化为对每个 $a_0 in A$ 先手在剩余游戏中获胜。

对开集 $U$，从柱集包含于 $U$ 的位置开始迭代前驱算子：保留已有位置，加入具有至少一个后继属于当前集合的偶数长度位置及所有后继均属于当前集合的奇数长度位置，极限阶段取并集；序列稳定于不动点，位置首次进入的序数称为其进入秩。

#theorem[决定性定理及其界限][
任意离散字母表上的开集、闭集及既开又闭集所定义的游戏均是决定的。若 $U_0 supset.eq dots.c supset.eq U_n$ 为有限递降开集链，递归定义 $D(emptyset)=emptyset$ 及 $D(U_0,dots,U_n)=U_0 without D(U_1,dots,U_n)$，则交替差及其补集均被决定；由开集经有限布尔运算得到的集合恰可表示为这种交替差，因而均被决定且均为 Borel 集。反之，选择公理下每个至少含两个元素的字母表上都存在未被决定的收益集，故 $A$ 上所有游戏均被决定当且仅当 $abs(A)<=1$。
]

#proof[
前驱序列稳定后，进入秩给出获胜策略：良序字母表上先手选取使后继位置进入秩最小的着法，后手选取保持在稳定集合之外的最小着法，一般情形经良序化归入此情形；闭集情形由补集及角色互换得到，交替差与开布尔组合由表示定理和对链长的归纳得到，反例由超限对角化构造。
]

#definition[内模型基数与初等集合闭包][
设 $M$ 为传递的 ZF 模型类，若它还满足选择公理则称为传递的 ZFC 模型类，若此外包含全部序数则称为 ZFC 的内模型。序数 $alpha in M$ 称为 $M$-基数，若不存在 $beta<alpha$ 及 $M$ 中的双射 $beta -> alpha$；无穷 $M$-基数称为 $M$-正则的，若 $M$ 中不存在到 $alpha$ 的更小共尾映射；$(alpha^+)^M$ 是严格大于 $alpha$ 的最小 $M$-基数。初等集合函数由语法码生成，基本构造为空集、坐标投影、差集、无序对、复合及有界并；对所有初等集合函数封闭的集合称为初等封闭的，$u$ 的初等闭包记为 $op("rud")(u)$。
]

#theorem[内模型坍缩与初等闭包][
设 $M$ 为传递的 ZF 模型类。若 $M$ 中的关系 $R$ 良序 $B$，则存在唯一的序数 $xi in M$ 及 $M$ 中的序同构 $xi -> (B,R)$；若 $Y in M$ 且 $Y subset.eq alpha$，则 $Y$ 坍缩为某个 $tau<=alpha$。通常意义下的基数若属于 $M$，必为 $M$-基数；每个属于 $M$ 的序数都与某个不超过它的 $M$-基数内部等势；每个 $beta<(alpha^+)^M$ 均可内部单射到 $alpha$；若 $M$ 满足选择公理，则每个无穷 $M$-基数的相对后继在 $M$ 中正则。另一方面，初等封闭集对有界分离封闭；初等闭包是最小的初等封闭扩张，单调、幂等并保持传递性，$op("Def")(u) subset.eq op("rud")(u union lr(\{u\}))$，其基数不超过 $abs(u)$ 与可数基数中的较大者，且 $op("rank")(op("rud")(u)) <= op("rank")(u)+omega$；$op("rud")(emptyset)=V_omega=L_omega$，若 $u subset.eq L_alpha$ 则 $op("rud")(u) subset.eq L_(alpha+omega)$。
]

#proof[
内部坍缩由良基递归及类内分离、替换得到，随后可推出相对基数的单射、双射和后继刻画；Gödel 配对由内部良序构造，正则性则结合覆盖单射与选择公理。初等函数部分对语法码及公式结构作归纳，闭包的最小性、幂等性和秩界随即成立；构造性阶段界由代码的无复合范式得到。
]

在初等代码中增加 $x mapsto x inter A$ 得相对初等闭包 $op("rud")_A(u)$。相容前鼠阶段 $J_alpha^E$ 递归定义：$J_0^E=emptyset$，后继阶段取 $J_beta^E union lr(\{J_beta^E\})$ 对 $E$ 截至 $beta+1$ 的限制的相对初等闭包，极限阶段取并。典范的 $lambda$-指标潜在前鼠要求活动延拓器相容且可公理化，其临界点是相应截段的内部基数；可接受性要求每增加一个低序数子集便同时给出到该阶段高度的满射，驯服性要求活动延拓器不与本阶段内部的 Woodin 基数重叠。正常 $k$-极大迭代树以 $k$-可靠前鼠为根，后继步取内部延拓器超幂，极限步取非下降分支的直接极限；存在获胜迭代策略的前鼠称为可迭代的，而 $(omega,omega_1+1)$-可迭代前鼠称为鼠。

没有包含内部 Woodin 基数的初始段的前鼠必为驯服的；正常 $k$-极大性在限制到任意正长度时保持，长度为一的正常极大树即以原模型为根的平凡树；可迭代性关于迭代长度界反单调，被动的 $J_1$ 对任意长度界均可迭代，因而是鼠。

== 内模型、反射与可构造宇宙

设 $V$ 为环境集合宇宙，类均指 $V$ 的子类；集合论语言 $cal(L)$ 只有二元隶属关系符号，公式可带类中的参数。

#definition[传递类、公式层级与累积滤过][
类 $M$ 称为传递的，若 $x in M$ 且 $y in x$ 时必有 $y in M$；若 $M subset.eq N$，且 $x in M$、$y in N$、$y in x$ 时总有 $y in M$，则称 $N$ 是 $M$ 的端扩张。$Delta_0$ 公式由等式、隶属关系、假命题、蕴含及有界量词生成；$Sigma_1$ 公式在其上允许无界存在量词并对合取、析取和有界量词封闭，$Pi_1$ 公式相应地允许无界全称量词；给定 $M subset.eq N$，若公式对来自 $M$ 的参数在 $(M,in)$ 与 $(N,in)$ 中真值相同，则称它绝对，只要求一个方向成立时分别称为向上绝对和向下绝对。

序数类称为 club，若它无界且对非空有界子集的上确界封闭；集合族 $(W_alpha)$ 称为类 $M$ 的连续累积滤过，若它单调、在极限序数处满足 $W_lambda=union.big_(xi<lambda)W_xi$，并且 $M=union.big_(alpha)W_alpha$。对 $W subset.eq M$，若公式及其全部语法子公式对来自 $W$ 的参数在 $(W,in)$ 与 $(M,in)$ 中真值相同，则称 $W$ 在 $M$ 中遗传反射该公式。
]

#theorem[有界绝对性与反射][
若 $M$ 是传递类，则每个包含 $M$ 的类都是它的端扩张；沿端扩张，每个 $Delta_0$ 公式绝对，每个 $Sigma_1$ 公式向上绝对，每个 $Pi_1$ 公式向下绝对，特别地 $Delta_0$ 公式在传递类 $M$ 中成立当且仅当它在 $V$ 中成立；一般包含则不能替代端扩张。

Tarski–Vaught 判据表明，$W subset.eq M$ 遗传反射 $phi$，当且仅当 $M$ 中对 $phi$ 的每个全称子公式的反例都能在 $W$ 中找到。设 $(W_alpha)$ 是 $M$ 的连续累积滤过，$Phi$ 是有限公式表，$beta$ 是序数，则存在极限序数 $alpha>beta$ 使 $W_alpha$ 在 $M$ 中反射 $Phi$，且所有这样的反射阶段组成 club。特别地 $(V_alpha)$ 是 $V$ 的连续累积滤过；对任意类 $M$，$M_alpha=M inter V_alpha$ 给出 $M$ 的连续累积滤过，当 $M$ 传递时每个 $M_alpha$ 都是传递集。
]

#proof[
绝对性由公式结构归纳得到：原子公式由包含映射保持，有界量词由端扩张条件处理，无界量词的见证或反例分别沿相应方向传递。反射则利用 Tarski–Vaught 判据，逐次把有限多个公式及参数所需的反例见证放入后续阶段，再取极限；滤过的连续性保证所得阶段仍反射这些公式，而对反射阶段取非空有界上确界保持反射，故反射阶段既闭又无界。
]

类 $M$ 称为初等闭的，若它含 $emptyset$ 与 $omega$ 并对无序对、并集、差集和笛卡尔积封闭；若它传递且对环境中的任意子集向下封闭，则称为超传递的；称 $M$ 几乎全域，若每个满足 $a subset.eq M$ 的集合 $a$ 都被某个 $b in M$ 包含。相对化分离要求由 $x in M$ 中满足给定公式的 $M$-元素组成的子集仍属于 $M$；相对化幂集要求 $cal(P)(x)$ 中属于 $M$ 的元素组成一个属于 $M$ 的集合；相对化替换要求公式在 $x inter M$ 上唯一确定的像属于 $M$。传递、初等闭并满足这三类纲要的类称为传递 ZF 模型类；它若还几乎全域并包含所有冯·诺依曼序数，就称为 ZF 的内模型。对集合 $x$，令 $op("Def")(x)$ 为 $cal(P)(x)$ 中所有能在 $(x,in)$ 上用 $x$ 中参数定义的子集；哥德尔层级由 $L_0=emptyset$、$L_(alpha+1)=op("Def")(L_alpha)$、$L_lambda=union.big_(xi<lambda)L_xi$ 给出，并令 $L=union.big_(alpha)L_alpha$。

#theorem[内模型判据与哥德尔定理][
传递、初等闭、几乎全域、满足相对化分离并包含全部序数的类恰为内模型，而每个内模型都是真类。环境宇宙 $V$ 本身是内模型；各 $V_alpha$ 超传递并满足分离，极限阶段满足幂集，大于 $omega$ 的极限阶段初等闭；强不可达基数 $kappa$ 使 $V_(o_kappa)$ 成为传递 ZF 模型类，但任何 $V_alpha$ 都不是内模型。

可定义幂集对布尔运算封闭并包含全部有限子集，有限时等于 $cal(P)(x)$，且 $abs(op("Def")(x)) <= op("max")(aleph_0,abs(x))$，故无限集合的可定义幂集是真实幂集的真子集。各 $L_alpha$ 传递且包含于 $V_alpha$，满足 $L_alpha inter op("On")=alpha$ 与 $op("rk")(L_alpha)=alpha$；在有限阶段及 $omega$ 阶段有 $L_n=V_n$、$L_omega=V_omega=H(aleph_0)$，对无限 $alpha$ 有 $abs(L_alpha)=abs(alpha)$，而 $L_(omega+1)$ 是 $V_(omega+1)$ 的真子集。

层级 $(L_alpha)$ 是 $L$ 的连续累积滤过，其反射阶段组成 club；类 $L$ 初等闭且几乎全域，满足相对化分离、幂集和替换，因而是 ZF 的内模型并且是真类，而任何单个阶段 $L_alpha$ 都不是内模型。更一般地，若 $M$ 是内模型，则 $M inter V_alpha$ 是传递集，其秩为 $alpha$，其中恰含小于 $alpha$ 的序数。
]

#proof[
几乎全域判据由相对化分离分别构造内部幂集和替换像得到；可定义幂集的闭包及明确的阶段界给出各阶段的结构、初等闭性和基数计算；累积滤过与反射给出 $L$ 的几乎全域性，给定分离公式后选取包含有关参数的反射阶段并在该阶段的可定义幂集中构造所需子集，判据随即给出幂集和替换，而全部序数均属于 $L$。最后，内模型不可能是集合，秩切片的结论由传递性与秩计算得到。
]

== 恰当强迫、可数支撑迭代与反射原理

#definition[恰当强迫与可数支撑迭代][
设 $P$ 为强迫预序，约定 $q <= p$ 表示 $q$ 强化 $p$。若每个 $r <= q$ 都与 $S$ 中某条件相容，则称 $S subset.eq P$ 在 $q$ 下预稠密；给定 $M subset.eq P$ 和稠密下集 $D$，若 $D inter M$ 在 $q$ 下预稠密，称 $q$ 为 $(M,D)$-泛型，主条件则同时对一族稠密下集泛型。称 $P$ 恰当，如果对每个稠密下集族 $(D_i)_(i in I)$，在指标集与 $P$ 的不交并的可数子集空间中存在俱乐部，使每个 $Z$ 和每个 $p in Z inter P$ 都有 $q <= p$，且 $q$ 对所有 $i in Z inter I$ 均为 $(Z inter P,D_i)$-泛型。

在 Shelah 博弈中，第一位玩家依次给出稠密下集 $D_n$，第二位玩家在第 $n$ 步为每个 $k <= n$ 选取可数集 $B_(n,k) subset.eq D_k$；从 $p$ 获胜，是指每局都有 $q <= p$ 使 $union.big_(n >= k) B_(n,k)$ 对每个 $k$ 在 $q$ 下预稠密。

一个可数支撑迭代为每个 $a < alpha$ 指定一个 $P_(<a)$-名称 $Q_a$，$P_(<b)$ 与 $P_(<=b)$ 分别表示开、闭初始段，$P_alpha$ 的条件具有可数支撑。阶段反链混合保证沿极大反链的局部兼容选择可以混合；若 $P_(<a)$ 强迫 $Q_a$ 恰当，则称第 $a$ 阶段恰当。
]

称 $S subset.eq [X]^(<= omega)$ 驻留，如果它与每个俱乐部相交；正则开映射把预稠密性化为布尔序：$S$ 在 $q$ 下预稠密，当且仅当 $op("ro")(q) <= union.big_(s in S) op("ro")(s)$。

#theorem[恰当性的刻画与可数支撑迭代][
对强迫预序 $P$，以下条件等价：$P$ 恰当；第二位玩家在 Shelah 博弈中从每个条件出发都有必胜策略；对每个集合 $X$，$P$ 保持 $[X]^(<= omega)$ 的所有驻留子集相对于 $op("RO")(P)$-俱乐部的驻留性。满足可数链条件或 $omega$-闭的强迫均恰当；恰当性沿完全嵌入向下传递，并在稠密嵌入与分离化商下保持不变；恰当强迫具有可数覆盖性质，因而不坍缩 $aleph_1$，而对不可数 $X$，$op("Col")(omega,X)$ 不恰当。

设迭代系统 $I$ 满足阶段反链混合，且每个阶段 $a$ 都在 $P_(<a)$ 上恰当，则每个开初始段、闭初始段以及全迭代 $P_alpha$ 都恰当，因而该迭代保持 $[X]^(<= omega)$ 的所有驻留子集并且不坍缩 $aleph_1$。若 $P$ 恰当，且纤维族满足反链混合与纤维恰当性，则二步强迫 $P * Q$ 恰当。
]
#proof[
主条件俱乐部可改写为博弈中的可数响应，正则开代数则把预稠密性、俱乐部闭包和驻留性统一为布尔陈述；可数链条件与 $omega$-闭性直接给出相应策略，嵌入和商构造传递这些策略。对指标作归纳：后继阶段把已有主条件与阶段主条件合并，极限阶段利用可数支撑和主条件俱乐部完成混合；二步强迫稠密嵌入相应的二阶段可数支撑迭代，故继承恰当性。
]

一个 $omega_1$-序数名称是下闭集族 $(A_xi)_(xi < omega_1)$，且 $union.big_xi A_xi$ 稠密。称 $P$ 半恰当，如果对每个由这类名称组成的族 $(A_i)_(i in I)$，存在相应可数子集空间中的俱乐部，使得对其中 $Z$ 和 $p in Z inter P$，有 $q <= p$ 满足：对每个 $i in Z inter I$，存在 $xi in Z inter omega_1$ 使 $A_i(xi)$ 在 $q$ 下预稠密。令 $"PFA"(kappa)$ 表示每个非空恰当强迫及至多 $kappa$ 个稠密子集都有滤子与之相交；以半恰当强迫替换恰当强迫得到 $"SPFA"(kappa)$，以保持 $omega_1$ 驻留集的强迫替换则得到 $"MM"(kappa)$，在 $aleph_1$ 处分别简记为 $"PFA"$、$"SPFA"$ 和 $"MM"$。相对嵌入 $iota:omega_1 arrow.r.hook X$，称 $S subset.eq [X]^(<= omega)$ 投影驻留，如果对每个驻留集 $T subset.eq omega_1$，集合 $lr(\{x in S | exists delta in T,\ iota^(-1)[x]=delta\})$ 驻留。记 $E_omega^theta$ 为 $theta$ 中可数上确界序数组成的集合。

#theorem[强迫公理、反射与基数算术][
有蕴含链 $P$ 恰当 $arrow.r.double.long$ $P$ 半恰当 $arrow.r.double.long$ $P$ 保持 $omega_1$ 的驻留子集，并有 $"MM"(kappa) arrow.r.double.long "SPFA"(kappa) arrow.r.double.long "PFA"(kappa) arrow.r.double.long "MA"(kappa)$，其中最后一项只量化满足可数链条件的强迫。在 ZFC 中，$"PFA"(kappa)$ 对 $kappa <= aleph_0$ 成立，而 $"PFA"(2^(aleph_0))$ 与 $"PFA"(aleph_2)$ 均不成立，故它可能的基数恰为不超过 $aleph_0$ 的基数或 $aleph_1$。在 $"SPFA"$ 下，弱反射原理成立：对每个驻留族 $S subset.eq [X]^(<= omega)$ 和嵌入 $omega_1 arrow.r.hook X$，存在包含该嵌入像且大小至多 $aleph_1$ 的 $W subset.eq X$，使 $S inter [W]^(<= omega)$ 在 $[W]^(<= omega)$ 中驻留；进一步，每个保持 $omega_1$ 驻留集的强迫都是半恰当的，故 $"SPFA" arrow.r.double.long "MM"$。

对每个正则不可数 $theta$，$E_omega^theta$ 可分裂为 $theta$ 个两两不交的驻留集，由 $"MM"$ 可得强反射原理：每个投影驻留族含有覆盖 $iota$ 的像的连续单调 $omega_1$-链；最终 $"MM"$ 蕴含每个正则 $lambda >= aleph_2$ 都满足 $lambda^(aleph_0)=lambda$，在 $"PFA"$ 下，$2^(aleph_0)=aleph_2$，故连续统假设不成立，$"Diamond"_(omega_1)$ 也被否定。

若每个正则基数 $lambda >= aleph_2$ 都满足 $lambda^(aleph_0)=lambda$，则全局奇异基数假设成立：对奇异基数 $mu$，
$ cases(
mu^(aleph_0) <= mu^+ & "若" op("cf")(mu)=aleph_0 "且" 2^(aleph_0)<mu,
mu^theta=mu^+ & "若" theta=op("cf")(mu)>aleph_0 "且" 2^theta<mu
) $
特别地，$"MM"$ 蕴含这一假设。
]
#proof[
公理层级来自相应强迫类别的包含关系；弱反射强迫由反射族的连续可数链组成，可数项包证明其半恰当性；若保持驻留集的强迫不半恰当，则压下反例并应用弱反射，再以连续 $omega_1$-滤链得到矛盾；Solovay 分裂与强反射强迫把函数编码为序数，从而给出 $lambda^(aleph_0)$ 到 $lambda union lambda$ 的注入；连续统下界来自 $"PFA"$，上界则由映射反射强迫把每个实数注入 $omega_2 times omega_2$，两个反证分别使用对角化与 $omega$-闭坍缩强迫。当 $op("cf")(mu)=aleph_0$ 时对正则的 $mu^+$ 应用假设即可，当余不可数时对 $mu$ 以下基数归纳并利用压下引理给出的几乎不交函数界。
]

== 无基础集合论中的良基核、图表示与反基础公理

#definition[无基础模型与内部层级][
设 $V$ 为成员关系语言的一阶结构。记 $V models "ZFC"^-$，若它满足外延、空集、配对、并集、幂集、无穷、选择以及一阶分离与替换模式；基础公理不在其中。模型可以是非标准的，以下对象均指内部对象。

令 $0^V=emptyset^V$ 及 $S^V(x)=x union lr(\{x\})$。称 $x$ 传递，如果其成员的元素仍属于 $x$；称 $J$ 归纳，如果 $0^V in J$ 且 $J$ 对 $S^V$ 封闭，最小的归纳集记为 $omega^V$。称 $alpha$ 为内部序数，如果 $alpha$ 传递，成员关系在 $alpha$ 上给出严格良序，并且每个非空内部子集都有成员极小元。

由内部递归定义
$ h_x(0^V)=x, quad h_x(S^V(n))=union.big_(z in h_x(n)) z, quad op("trcl")_V(x)=union.big_(n in omega^V) h_x(n) $；
对内部序数，超限递归给出累积层级
$ cal(V)_(0^V)=emptyset^V, quad cal(V)_(S^V(alpha))=cal(P)^V(cal(V)_alpha) $，
极限层取以前各层的并。良基核是类
$ op("WF")_V=lr(\{x | exists alpha, op("Ord")_V(alpha) and x in cal(V)_alpha\}) $，
对 $x in op("WF")_V$，其秩 $op("rk")_V(x)$ 是满足 $x in cal(V)_(S^V(beta))$ 的最小内部序数 $beta$。
]

#theorem[内部递归、良序与良基核][
对任意内部集合 $S$，分离集
$ r(S)=lr(\{z in S | z in.not z\}) $
满足 $r(S) in.not S$，这一构造不依赖基础公理。$omega^V$ 是传递的内部序数，其成员均传递且不自属，成员关系在其上严格三分并构成良序。内部 $omega$ 归纳成立；给定 $a_0 in A$ 和内部全映射 $F:omega^V times A -> A$，存在唯一内部全映射 $f:omega^V -> A$ 满足
$ f(0^V)=a_0, quad f(S^V(n))=F(n,f(n)) $。内部序数对成员、后继及序数集之并封闭，满足三分、超限归纳和超限递归；$op("trcl")_V(x)$ 是包含 $x$ 的最小传递集。

每个内部集合都承认严格良序，并因此与某个内部序数内部双射。累积层级满足
$ x in cal(V)_alpha arrow.l.r.double exists beta in alpha, x subset.eq cal(V)_beta $，
各层均为传递集，并沿序数成员关系单调。良基核中的每个非空集合都有成员极小元，秩沿成员关系严格上升。良基核连同继承的成员关系构成 $"ZFC"^-$ 的模型并满足基础公理，因而是 $"ZFC"$ 的模型。
]

#proof[
若 $r(S) in S$，则由分离定义得到 $r(S) in r(S)$ 当且仅当 $r(S) in.not r(S)$，矛盾。最小归纳集由无穷公理和分离取得，有限近似及替换给出内部 $omega$ 递归，超限近似则由函数限制、替换和极限处取并得到。良序定理通过比较 $c$-链的公共初始段得到，序数坍缩则由超限递归和序数刚性给出。层级、秩及最小秩技巧给出良基核的封闭性和基础性质，各公理经相对化后成立。
]

#definition[可达指向图、集合图像与反基础公理][
指向图编码为内部三元组 $((V_G,E_G),p_G)$，其中 $E_G subset.eq V_G times V_G$ 且 $p_G in V_G$，顶点 $a$ 的子节点集为
$ C_G(a)=lr(\{b in V_G | chevron.l a,b chevron.r in E_G\}) $。
内部有限路径是定义在某个 $S^V(n)$ 上的内部函数；若每个顶点都可由 $p_G$ 经内部有限路径到达，则称 $G$ 为可达指向图。后代子图 $G[a]$ 以从 $a$ 可达的顶点为顶点集并限制边关系，替换公理给出内部集合 $G[G]=lr(\{G[a] | a in V_G\})$。保持并反映边关系且映基点到基点的内部双射称为图同构，记为 $G tilde.eq G'$。

集合 $x$ 的规范图像 $G_x$ 定义为
$ V_(G_x)=op("trcl")_V(lr(\{x\})), quad chevron.l a,b chevron.r in E_(G_x) arrow.l.r.double b in a, quad p_(G_x)=x $，
与 $G_x$ 同构的可达指向图称为 $x$ 的精确图像。可达指向图称为外延的，如果不同顶点具有不同的子节点集。定义
$ G approx G' arrow.l.r.double lr(\{G[a] | a in C_G(p_G)\})=lr(\{G'[a'] | a' in C_(G')(p_(G'))\}) $。
若 $G[a] approx G[b]$ 蕴含 $a=b$，则称 $G$ 为 $approx$-外延的；若 $G[a] tilde.eq G[b]$ 蕴含 $a=b$，则称其为同构外延的。正规性是指每个精确图像都同构外延。

只关联可达指向图的二元关系称为图关系；若图关系是等价关系并包含 $approx$ 与图同构，则称其为正则图关系；若 $R(G[a],R(G[b]))$ 蕴含 $a=b$，则称 $G$ 为 $R$-外延的。双模拟关系要求相关两图根节点的子节点后代子图能够沿 $R$ 往返匹配。参数化反基础公理 $"AFA"^R$ 断言：可达指向图是精确图像当且仅当它是 $R$-外延的。Boffa 第一公理 $"BA"_1$ 断言精确图像恰好是外延图；Finsler–Forti–Honsell 公理 $"FAFA"$ 断言精确图像恰好是同时外延且同构外延的图。最大双模拟 $G equiv_M G'$ 是由定义在 $G[G] union G'[G']$ 上、且包含 $(G,G')$ 的内部双模拟关系集合见证的关系，Aczel 反基础公理 $"AFA"$ 是 $"AFA"^R$ 在 $R=equiv_M$ 时的特例。
]

#theorem[图表示与一阶表达][
后代子图保持可达指向图性质，并满足 $G[p_G]=G$ 及 $(G[a])[b]=G[b]$；图同构与 $approx$ 均为等价关系，图同构还把后代子图映为相应的后代子图。每个可达指向图都与一个良基可达指向图同构。每个规范图像都是可达指向图，且对 $a in op("trcl")_V(lr(\{x\}))$ 有 $G_x[a]=G_a$；每个精确图像都是外延图。一个图外延当且仅当它 $approx$-外延。正规性成立当且仅当规范图像表示唯一集合，即 $G_x tilde.eq G_y$ 蕴含 $x=y$。

若图关系 $R$ 由二元公式给出，则图关系、正则性、双模拟及 $"AFA"^R$ 的条件均可写成成员关系语言的句子；$"BA"_1$、$"FAFA"$ 与 Aczel 的 $"AFA"$ 也都是一阶可表达的。
]

#proof[
可达性的传递性保证后代子图仍可达，规范图像的可达性则由传递闭包得到；集合外延性说明精确图像外延，良基副本由向良基核的推前构造得到，其余结论由后代子图编码的单射性推出。各公理的条件最后由公式组合子写成成员关系语言的一阶句子。
]

== 可能余终数理论与覆盖定理

#definition[Shelah 钻石序列][
设 $kappa,lambda$ 为基数。称序列 $cal(C)=chevron.l cal(C)_gamma colon gamma<lambda chevron.r$ 为 $(kappa,lambda)$ 处的 Shelah 钻石，如果每个 $cal(C)_gamma$ 的基数小于 $lambda$，且其中每个 $A$ 都是 $gamma$ 的子集并满足 $abs(A)<kappa$。对每个 club $C subset lambda$，存在 $alpha in C$ 满足 $op("cf")(alpha)=kappa$，以及 $alpha$ 中的相对 club $D subset C inter alpha$，使得 $op("otp")(D)=kappa$，并且对每个 $xi<alpha$，存在 $gamma<alpha$ 使 $D inter xi in cal(C)_gamma$。
]

#theorem[钻石序列的存在性][
若 $kappa,lambda$ 均为正则基数，且 $kappa^{++}<lambda$，则存在 $(kappa,lambda)$ 处的 Shelah 钻石。特别地，$(aleph_0,aleph_3)$ 处存在这样的序列。
]
#proof[
由正则基数上的 club 猜测定理取得相应的猜测序列，再在每个阶段收集阶型为 $kappa$ 的相对 club 的有界初段。条件 $kappa^{++}<lambda$ 保证各阶段所得集合族的基数仍小于 $lambda$。
]

#definition[PCF 的基本对象][
设 $iota$ 为指标集，$a=chevron.l a_i colon i in iota chevron.r$ 为正则基数族，并记 $P_a=product_(i in iota) a_i$。超滤子 $U$ 的对偶理想为 $I_U=lr(\{B subset iota | iota without B in U\})$；反过来，每个极大理想也唯一确定一个超滤子。模 $U$ 的真余终数记作 $op("tcf")(P_a/I_U)$，并定义
$ op("pcf")(a)=lr(\{mu | exists U, op("tcf")(P_a/I_U)=mu\}) $，
以及
$ op("pcf")(a|B)=lr(\{mu | exists U, B in U and op("tcf")(P_a/I_U)=mu\}) $。
若对每个 $i$ 都有 $abs(iota)<a_i$，则称 $a$ 为渐进正则族。

严格与弱 PCF 理想分别定义为
$ J_(<lambda)[a]=lr(\{B subset iota | forall mu in op("pcf")(a|B), mu<lambda\}) $，
$ J_(<=lambda)[a]=lr(\{B subset iota | forall mu in op("pcf")(a|B), mu<=lambda\}) $。
对理想 $J$，令 $f=_J g$ 表示其不一致点集属于 $J$，并令 $f<_J g$ 表示 $lr(\{i | not(f_i<g_i)\}) in J$。函数 $g$ 是序列 $chevron.l f_alpha colon alpha<delta chevron.r$ 的模 $J$ 精确上界，是指每个 $f_alpha<_J g$，且每个 $h<_J g$ 都对某个 $alpha$ 满足 $h<_J f_alpha$。类似地，$lambda$-尺度是在指定集合上模 $J$ 严格递增且余终的序列。若 $J_(<=lambda)[a]$ 等于由 $J_(<lambda)[a]$ 与主理想 $chevron.l B chevron.r$ 生成的理想，则称 $B$ 是 $lambda$ 在 $a$ 上的 PCF 生成元。

此外，称 $eta$ 具有参数为 $(mu,theta)$ 的覆盖族，是指存在子集族 $cal(F)$，其基数至多为 $mu$，每个成员的大小小于 $eta$，且每个大小至多为 $theta$ 的子集都包含于某个成员中。正则指标指代表某个不可数正则基数的序数指标；集合 $A$ 上的回归支配族是至多 $mu$ 个回归函数组成的族，使每个可数集 $S subset A$ 上的回归函数都被其中某个函数在 $S$ 的正则指标上最终严格支配。可数子集偏序集记作 $[lambda]^(<=omega)$，按包含关系排序。
]

#theorem[精确上界、生成元与尺度][
对任意正则基数族 $a$ 和超滤子 $U$，模 $U$ 的真余终数存在且唯一。对真理想 $J$ 和正则基数 $lambda$，$op("tcf")(P_a/J)=lambda$ 当且仅当存在长度为 $lambda$ 的模 $J$ 严格递增序列，以坐标函数 $i mapsto a_i$ 为精确上界。

若 $lambda$ 正则、每个 $a_i$ 非零，且 $g$ 是严格递增 $lambda$-序列模 $J_(<lambda)[a]$ 的精确上界并逐点不超过 $a$，则等值集 $B=lr(\{i in iota | g_i=a_i\})$ 属于 $J_(<=lambda)[a]$；若此外 $B in.not J_(<lambda)[a]$，则 $lambda$ 是 $op("pcf")(a|B)$ 的最大元。若存在集合族 $B_mu$，使每个真余终数为 $mu$ 的超滤子都含有 $B_mu$，则有限多个这样的集合覆盖 $iota$。结合各 PCF 值的生成元与超滤子紧致性，可得最大 PCF 值的存在准则。

现设 $a$ 为渐进正则族，则每个 $mu in op("pcf")(a)$ 都满足 $abs(iota)<mu$，且 $J_(<=lambda)[a]=J_(<lambda^+)[a]$。若每个 $a_i$ 还大于 $op("max")lr(\{aleph_0,abs(iota)^+\})$，由尺度递归定义的严格、弱尺度理想分别与上述两个 PCF 理想重合；仅在渐进条件下，相应的严格与弱有界性仍成立。每个 $lambda in op("pcf")(a)$ 都有生成元，每个属于弱理想但不属于严格理想的集合上都有 $lambda$-尺度。非空渐进正则族的 $op("pcf")(a)$ 有最大元，并且
$ op("cof")(P_a)=op("max")op("pcf")(a) $；
在最大元处还可取一个模严格理想、同时逐点余终的尺度。每个 $S subset iota$ 都由有限多个属于 $op("pcf")(a|S)$ 的生成元覆盖。
]
#proof[
尺度理想由超限递归构造。钻石序列使任意长度 $lambda$ 的序列能逐点抬高为模 $J_(<lambda)[a]$ 严格递增并服从猜测的序列，其水平集随后稳定。按指标基数的一次、二次和三次后继划分坐标：大坐标使用钻石序列，小坐标使用尺度递归及 club 上逐坐标最小上确界。所得生成元配合超滤子紧致性给出有限覆盖与最大元，而逐点余终尺度给出乘积的余终数。
]

例如，可数族 $a_n=aleph_(n+1)$ 是渐进正则族；它的每个 PCF 值都有生成元，且其乘积余终数等于最大 PCF 值，无须对 $2^(aleph_0)$ 作额外限制。

#theorem[传递性、局部化与平滑生成元][
设 $a$ 为渐进正则族。若 $b=chevron.l b_j colon j in kappa chevron.r$ 满足每个 $b_j in op("pcf")(a)$，且对所有 $i$ 有 $abs(kappa)<a_i$，则 $op("pcf")(b) subset op("pcf")(a)$。

更一般地，设 $b$ 是取值于 $op("pcf")(a)$ 的单射族，并在每个弱不可达基数之下有界。给定 $a$ 的生成元序列 $B_rho$，定义
$ b^*_rho=lr(\{j in kappa | b_j in op("pcf")(a|B_rho)\}) $。
对 $kappa$ 上的每个超滤子 $U$，有
$ op("tcf")(product_(j in kappa)b_j/I_U)=op("min")lr(\{rho in op("pcf")(a) | b^*_rho in U\}) $。
因此 $op("pcf")(b) subset op("pcf")(a)$，且 $b^*_lambda$ 是 $lambda$ 在 $b$ 上的生成元。每个 $lambda in op("pcf")(b)$ 还可在某个 $c subset kappa$ 上见证，其中 $abs(c)<=abs(iota)$。

若 $a$ 本身为单射渐进正则族，则存在平滑生成元序列 $B_x$：每个 $B_x$ 是 $a_x$ 的生成元，且 $y in B_x$ 蕴含 $B_y subset B_x$。最后，不存在长度 $abs(iota)^+$ 的序列 $chevron.l lambda_xi colon xi<abs(iota)^+ chevron.r$，其每项属于 $op("pcf")(a)$，并使每个初始段族的全部 PCF 值都小于对应的 $lambda_xi$。
]
#proof[
一般传递性由超滤子的 Fubini 复合及 Tukey—Galois 比较得到，拉回公式随即给出生成元。平滑性沿指标基数的二次后继长度链，对特征函数生成元取传递闭包；局部化则把该拉回构造与跳跃界结合。
]

#theorem[强假设下的界与覆盖][
以下假设 Shelah 强假设。若 $a$ 是由不可数正则基数组成的可数族，或是由大于 $aleph_1$ 的正则基数组成且严格递增的 $aleph_1$-序列，并且各项均不超过 $tau$，则每个 $mu in op("pcf")(a)$ 都满足 $mu<=tau^+$，从而 $op("cof")(P_a)<=tau^+$。更一般地，若区间 $(theta,mu]$ 中的正则基数至多有 $theta$ 个，则以这些正则基数为坐标的族的 PCF 值均不超过 $mu^+$，其乘积余终数也不超过 $mu^+$。

若奇异基数 $eta$ 满足 $op("cf")(eta)=aleph_1$，并已具备 $eta$ 以下的可数覆盖归纳假设，则
$ op("cov")(eta,eta,aleph_2,2)<=eta^+ $，
且存在长度 $eta^+$、模有界理想严格递增的回归支配尺度，支配定义在至多 $aleph_1$ 个正则基数上的每个回归函数。

最终，对每个基数 $tau$ 都有
$ op("cof")([tau]^(<=omega),subset.eq)<=tau^+ $。
非平凡情形是 $tau$ 不可数且 $op("cf")(tau)=aleph_0$；结论也包括满足 $tau=aleph_tau$ 的不动点。
]
#proof[
在可数余终数阶段，假定以下各层已有覆盖界，以有限个 Skolem 运算把可数子集偏序集的余终数归约为回归支配族。若这样的支配族不存在，则一个 $aleph_1$-阶段闭包递归产生可数的极限基数指标集，其成员余终数大于 $aleph_1$，且任意截去初始段后仍无相应支配族。对可数多个余终数为 $aleph_1$ 的奇异基数选取尾段并合并支配族，再用特征函数生成元排除上述障碍。正则区间界与非不动点归纳处理其余阶段，而超限归纳最终跨越所有 $aleph$-不动点。
]

== Baire 空间的三个基数不变量

令 $bb(N)^bb(N)$ 赋予离散空间 $bb(N)$ 的可数乘积拓扑，称为 Baire 空间。其基本开集由有限个坐标的取值确定。记 $frak(c)=abs(bb(N)^bb(N))=2^(aleph_0)$，并以 $cal(M)$ 表示其中所有贫集组成的理想；这里贫集是可数个无处稠密集的并。

#definition[基本记号与不变量][
对 $f,g in bb(N)^bb(N)$，定义最终控制关系
$ f <=^(ast) g quad <=> quad exists N in bb(N) forall n >= N, f(n) <= g(n). $
覆盖数 $"cov"(cal(M))$ 是覆盖 Baire 空间的贫集族的最小基数。控制数 $frak(d)$ 是满足如下条件的族 $cal(D) subset bb(N)^bb(N)$ 的最小基数：对每个 $g in bb(N)^bb(N)$，存在 $f in cal(D)$ 使 $g <=^(ast) f$。紧分划数 $frak(a)_T$ 是将 Baire 空间分划为两两不交、非空紧集的一族的最小基数。
]

#lemma[紧集与有限分支树][
Baire 空间的每个紧子集都是闭且无处稠密的。更精确地，$K subset bb(N)^bb(N)$ 为紧集，当且仅当存在一棵由有限自然数序列组成的修剪树 $T$，其每个结点只有有限多个直接后继，并且每个结点都能延长为树中的无限分支，使得 $K=[T]$，其中 $[T]$ 由所有有限初始段均属于 $T$ 的函数组成。
]
#proof[
紧集在该 Hausdorff 空间中闭，而各坐标投影是离散空间 $bb(N)$ 的紧子集，因而均为有限集；所以紧集产生的初始段树是有限分支的修剪树。若紧集含有非空内部，它便包含一个基本柱集；该柱集是紧集的闭子集，却可按下一坐标的取值写成没有有限子覆盖的可数开覆盖，矛盾。反之，有限分支树的每一层有限，其树体是某个有限离散空间乘积的闭子集，故为紧集。
]

#theorem[覆盖数与控制数][
$"cov"(cal(M))$ 也等于覆盖 Baire 空间的闭无处稠密集族的最小基数；$frak(d)$ 也等于覆盖 Baire 空间的紧集族的最小基数。因此，指标集基数小于 $"cov"(cal(M))$ 的贫集族或闭无处稠密集族不能覆盖 Baire 空间，指标集基数小于 $frak(d)$ 的紧集族同样不能覆盖它。此外，
$ aleph_1 <= "cov"(cal(M)) <= frak(d) <= frak(c), $
而且上述两个最小基数都由相应的覆盖族或控制族达到。
]
#proof[
Baire 范畴定理排除可数个贫集的覆盖；每个贫集包含于可数个闭无处稠密集之并，反向关系显然，而任何贫集覆盖均不可数，故闭化过程不改变覆盖族的基数。可数函数族可由对角函数击败，所以控制族必不可数。若紧集族覆盖 Baire 空间，则每个紧集在各坐标上有界，从中选取逐点界便得到一个规模至多相同的控制族；反之，对控制族中的 $f$ 和有限初段 $s$，令 $K_(f,s)$ 由初始段为 $s$ 且对一切 $n >= abs(s)$ 满足 $g(n) <= f(n)$ 的函数组成，这些集合紧，并覆盖所有被 $f$ 最终控制的函数。单点族给出 $"cov"(cal(M)) <= frak(c)$，整个函数空间给出 $frak(d) <= frak(c)$，而大小为 $frak(d)$ 的紧覆盖由前述引理也是贫集覆盖。最后，所考虑的基数集合非空且良序，故其最小值能够达到。
]

#theorem[紧分划数与统一不等式][
紧分划数 $frak(a)_T$ 由某个紧分划达到。若拓扑空间 $X$ 同胚于 Baire 空间，则 $X$ 分划为非空紧集的最小基数仍为 $frak(a)_T$。三个不变量满足
$ aleph_1 <= "cov"(cal(M)) <= frak(d) <= frak(a)_T <= frak(c). $
]
#proof[
同胚将紧集映为紧集，并保持分划及其中各部分的基数。对于一个紧分划，为每一部分选取逐点界便得到控制族，故 $frak(d) <= frak(a)_T$。另一方面，对每个 $g in bb(N)^bb(N)$ 定义
$ K_g = lr(\{ f in bb(N)^bb(N) | forall n in bb(N), floor(f(n)/2)=g(n) \}). $
这些 $K_g$ 是两两不交的非空紧 Cantor 集，并构成基数为 $frak(c)$ 的分划；结合基数的良序性即得其余结论。
]

#example[紧集、贫集与基本柱集][
对 $k in bb(N)$ 令
$ B_k = lr(\{ f in bb(N)^bb(N) | forall n in bb(N), f(n) <= k \}). $
则 $B_1$ 是不可数的紧 Cantor 立方体，也是闭且无处稠密的；每个 $B_(k+1)$ 均具有这些性质，但
$ union.big_(k in bb(N)) B_(k+1) != bb(N)^bb(N), $
因为恒等函数不属于其中任何一项。非空基本开闭柱集不是无处稠密集，也不是贫集；整个 Baire 空间既非紧集，也非贫集。
]

#example[控制族与分划的见证][
所有严格递增函数构成一个真控制族。事实上，给定 $g$，函数
$ h(n)=sum_(i=0)^n (g(i)+1) $
严格递增并逐点控制 $g$。相反，可数族 $f_k(n)=k n+k$ 不能最终控制函数 $n^2$；相应的紧集
$ lr(\{ f in bb(N)^bb(N) | forall n in bb(N), f(n) <= k n+k \})
$
的可数并也不覆盖 Baire 空间。另一方面，集合 $U_k=lr(\{f | f(0)=k\})$ 构成可数个非空开闭集的分划，但每一项均同胚于非紧的 Baire 空间，说明紧分划中的紧性不能削弱为闭性或开闭性。最后，$bb(N)^bb(Z)$ 与 $bb(N)^bb(N)$ 同胚，因而也具有基数为 $frak(a)_T$ 的紧分划。
]

== 决定性、构造宇宙与 Jensen 精细结构

设 $A$ 为非空离散字母表，$A^+$ 表示非空有限词全体。

#definition[Banach–Mazur 星游戏][两名局中人轮流选择 $A^+$ 中的词，并将所选词依次连接成序列 $x in A^(bb(N))$。在星游戏 $G^(\*\*)(A,B)$ 中，局中人 I 以 $x in B$ 获胜。对有限词 $u$，局部化游戏把结局集换成由 $u$ 前置所得到的集合，记为 $B_u$。]

#theorem[Banach–Mazur 定理与翻转障碍][局中人 II 在 $G^(\*\*)(A,B)$ 中有必胜策略，当且仅当 $B$ 是贫集；局中人 I 有必胜策略，当且仅当存在非空有限词 $u$，使词柱 $C_u$ 与 $B$ 的差为贫集。若对每个 $u$，游戏 $G^(\*\*)(A,B_u)$ 均决定，则 $B$ 具有 Baire 性质；开集和闭集的所有局部化游戏均在 ZFC 中决定。反之，若 $E subset.eq 2^(bb(N))$ 对每个坐标翻转都满足
$ z^((n)) in E arrow.l.r.double z in.not E, $
则 $E$ 不具有 Baire 性质，因而至少一个局部化星游戏不可决定。这样的 $E$ 在 ZFC 中存在。]

#proof[把必胜策略表示为修剪树，并将失败分支分解为可数个无处稠密集，可得到贫集与策略之间的对应；反向构造则逐段选择词使结局避开给定贫集。局部化后应用词柱的 Baire 范畴论证即得判别准则。对于翻转集，有限坐标翻转的轨道在 Cantor 空间中稠密，逐次翻转会迫使 $E$ 及其补集在同一词柱中同时余贫；再从每个有限翻转轨道选取代表即可构造所需集合。]

#definition[修剪树与覆盖][修剪树 $T$ 的每个节点都有合法延伸，其主体 $[T]$ 由所有无限分支组成；树内开、闭集分别由主体上的相对拓扑定义。$T_1$ 对 $T_0$ 的一个 $k$-覆盖是保持合法着法的逐字母投影，它在长度不超过 $2k$ 的节点上为双射，并带有相互一致的着法提升。恒等覆盖、覆盖对深度的单调性以及覆盖的复合均成立；一列 $(k+n)$-覆盖还可取修剪逆极限。]

覆盖将决定性向前推送。对解析集，可取树 $T$ 使其纤维树 $T_x$ 的良基性刻画其补集。

#theorem[Martin 决定性定理][每个修剪树上的树内开集均决定。任意树内闭集都可经某个 $k$-覆盖拉回为既开又闭集；更一般地，Baire 空间中任意 Borel 集沿树连续映射的逆像都具有这种解缠性质。因此每个 Borel 集在 ZFC 中决定。若存在可测基数，则每个解析集也决定。]

#proof[闭解缠树利用单调集合算子的最小不动点，把闭结局的成员关系转化为有限阶段可见的信息，从而得到闭集的开闭拉回。可数并由 $(k+n)$-覆盖的逆极限处理，再作 Borel 归纳即可覆盖全部 Borel 集；结合修剪树上的开集决定性及覆盖转移便得 Borel 决定性。解析情形先用 Kleene–Brouwer 顺序线性化纤维树，再把良基性展开成带序数见证的闭游戏；可测基数给出正规超滤子及 Rowbottom 不可辨元，使闭游戏中的策略能转移回原游戏。]

#definition[Jensen 层级与精细结构][令 $op("rud")$ 表示由十七个二元基运算生成的传递初等闭包，这些运算包括配对、并、差、笛卡尔积、定义域、值域、逆转、投影、关系复合与像。Jensen 层级由
$ J_0=emptyset, quad J_(alpha+1)=op("rud")(J_alpha union lr(\{J_alpha\})), quad J_lambda=union.big_(beta<lambda)J_beta $
递归定义。同步构造的 $S_nu$ 层级带有典范严格良序 $<_nu$，并满足 $S_(omega dot alpha)=J_alpha$。Lévy 层级以 $Delta_0$ 公式为底层，交替添加无界量词；带结构中参数的 $Sigma_n$、$Pi_n$ 可定义性给出 $Sigma_n$-投射 $rho_n(M)$，即最小的 $rho<=op("rank")(M)$，使某个 $Sigma_n(M)$ 可定义的 $A subset.eq rho$ 不属于 $M$；若不存在则取 $op("rank")(M)$。带谓词的严格 $Sigma_1(A)$-Skolem 闭包及其逐次约化塔构成后续精细结构分析的基本工具。]

这些基运算、一步闭包、典范顺序延拓、$S$ 序列以及公式和有限赋值的 Gödel 编码均可用 $Delta_0$ 公式组合，其真值在传递类中绝对。特别地，每个内模型都包含所有 Jensen 层 $J_alpha$。Gödel 层级则由 $L_(alpha+1)=op("Def")(L_alpha)$ 及极限处取并定义。

非平凡初等自嵌入 $L arrow.r L$ 的存在记作 $0^\#$ 存在；它等价于存在具有临界点的此类嵌入，也等价于临界点至少为 $omega_1^L$。另一方面，$op("Diamond")_kappa(S)$ 以一个在 $S$ 上平稳地猜中所有 $X subset.eq kappa$ 的序列为定义，并蕴含 $2^(<kappa)=kappa$；特别地，$op("Diamond")_(omega_1)(omega_1)$ 蕴含连续统假设。

对基数 $kappa$，$op("Box")_kappa$ 断言对每个极限序数 $alpha in (kappa,kappa^+)$，存在闭无界集 $C_alpha subset.eq alpha$，使 $op("otp")(C_alpha)<=kappa$，且若 $beta$ 是 $C_alpha$ 的极限点，则 $C_beta=C_alpha inter beta$。

#theorem[Jensen 精细结构与构造宇宙][各层 $J_alpha$ 传递、单调且在 $alpha>0$ 时对初等运算封闭；并且 $J_1=V_omega=L_omega$、$op("rank")(J_alpha)=omega dot alpha$，而 $abs(J_alpha)=op("max")(aleph_0,abs(alpha))$。有界公式的反射层构成闭无界类，$J$ 是 ZF 的内模型。若 $M$ 传递且 $pi:(M,in) arrow.r (J_alpha,in)$ 为 $Sigma_1$-初等嵌入，则存在唯一的 $beta<=alpha$ 使 $M=J_beta$；典范 Skolem 包的 Mostowski 坍缩也落在某个 Jensen 层中。对每个 $n>=1$，标准参数 $p_n(J_alpha)$ 是字典序最小的严格递减序数表，其 $Sigma_n$-Skolem 包覆盖 $J_alpha$。Gödel 与 Jensen 的构造宇宙满足 $L=J$；无参数 $Sigma_1$ 公式定义 $L$ 上的典范全局良序，故 $L$ 是 ZFC 的内模型并满足 GCH。若 $V=L$，则对每个基数 $kappa$ 均有 $op("Box")_kappa$。]

#proof[基运算的 $Delta_0$ 编码给出 $S$ 层级的递归证书，并证明其阶段、顺序及累积序列属于相应 Jensen 层；公式与真值的集合论编码则保证可定义幂集和所有构造层均包含于任意内模型，由此得到 $L=J$。以典范顺序选取最小见证可定义全局良序并验证选择公理；Skolem 包坍缩、凝聚以及 Cantor 对角论证共同给出 GCH。对于方块原理，先取奇异化层并沿约化塔确定 $Sigma_1(A)$-奇异化指标，再用严格 Skolem 包、向上延拓和凝聚按投射与极限性质分三种情形构造闭无界集。乘法不可分解序数及 Cantor 正规形保证所得序列最终相容且序型小于 $alpha$，纯序数约化遂将其组装为 $op("Box")_kappa$。]

== 投射决定性、构造宇宙与 Jensen 精细结构

设 $omega^omega$ 为 Baire 空间；对支付集 $A subset.eq omega^omega$，两位玩家轮流选取自然数，所得序列决定胜负，若某位玩家有必胜策略，则称 $A$ 是决定的。

#definition[投射集合与点类决定性][在拓扑空间 $X$ 中，若存在 $n >= 1$ 使 $A in bold(Sigma)^1_n(X)$，则称 $A$ 为投射集。点类 $Gamma$ 的决定性是指每个属于 $Gamma$ 的 Baire 支付集都是决定的；投射决定性要求所有投射支付集均被决定。]

#theorem[Suslin 定理与展开完美集定理][在波兰空间 $X$ 上，$A$ 为 Borel 集当且仅当 $A in bold(Delta)^1_1(X)$。对每个 $k$，$bold(Pi)^1_k$-决定性等价于 $bold(Sigma)^1_k$-决定性。若点类 $Gamma$ 对连续原像及与闭集的交封闭，且其中所有集合均被决定，则每个 $A in Gamma$ 至多可数，或存在嵌入 $2^omega arrow.r.hook A$；后一情形的基数等于连续统。特别地，投射决定性推出投射集的完美集二分，开集也满足该二分。]

#proof[Suslin 部分把 Borel 运算编码为解析集及其补集之间的运算。反向的完美集论证把分离问题写成闭解缠博弈，并把解缠树上的必胜策略经投影推送回原树。点类的封闭性随即给出投射情形，开集情形则由开 Boolean 组合的决定性得到。]

#definition[可测基数、Woodin 基数与构造层级][不可数基数 $kappa$ 称为可测的，如果其上存在 $kappa$-完备的非主超滤子。序数 $delta$ 称为 Woodin 的，如果对每个 $f:delta -> delta$，存在 $kappa < delta$ 使 $f$ 在 $kappa$ 下封闭，并存在临界点为 $kappa$ 的初等嵌入 $j:V -> M$ 及序数 $eta$，使 $j(f)(kappa)=eta$ 且 $V_eta subset M$。构造实数层级由 $L_0(bb(R))=omega union lr(\{c(x) | x in omega^omega\})$、$L_(alpha+1)(bb(R))="Def"(L_alpha(bb(R)))$ 及极限层取并定义，其并记为 $L(bb(R))$；相对构造层级满足 $L_0[A]=emptyset$、$L_(alpha+1)[A]="Def"_A(L_alpha[A])$，极限层取并，其中 $"Def"_A(x)$ 是由带一元谓词 $A$ 的公式在 $(x,in,A inter x)$ 中定义的子集所成集合。称 $x^\#$ 存在，如果存在非平凡的初等自嵌入 $j:(L[x],in,x) arrow.r.hook (L[x],in,x)$，其临界点 $kappa$ 固定所有 $xi<kappa$ 而 $kappa in j(kappa)$。]

记 $J_alpha$ 为 Jensen 精细结构层级。

#theorem[大基数、内模型与精细结构的主要性质][每个可测基数都是正则的强极限基数，因而强不可达，并且严格大于所有 $aleph_n$ 及 $aleph_omega$；每个 Woodin 基数都是正则的强极限基数和强不可达基数，其下方有共尾多个可测基数，并且它恰为这些可测基数的上确界，故 $aleph_omega$ 及后继基数既不可测，也不是 Woodin 基数。对任意类 $A$，$L[A]$ 是连续累积的层级，对基本集合运算封闭并满足相对化概括，因而是 ZF 的真类内模型，$L(bb(R))$ 亦然；实数 $x$ 的编码属于 $L[x]$，且已在第 $omega+1$ 层出现；$L(bb(R))$ 内的相对化决定性等价于所有编码属于 $L(bb(R))$ 的 Baire 支付集均被决定。若 $alpha>0$ 且 $n>=1$，则 $Sigma_n$-收集原则把逐点存在的见证收集为 $J_alpha$ 中的一个界集；若该原则失败，则存在固定有限参数，使 $J_alpha$ 上每个一阶公式都等价于一个 $Sigma_n$ 公式；两种情形均给出 $Sigma_n$ 均匀化，即 $J_alpha$ 上每个 $Sigma_n$ 二元关系都有 $Sigma_n$ 可定义的均匀化函数。]

#proof[正则性和强极限性由超滤子的完备性及其超滤幂得到；Woodin 情形则对每个函数选取相应的闭包序数和嵌入，再由这些嵌入的临界点构造其下方的可测基数。连续性、基本运算封闭及反射原理给出相对化概括，从而建立内模型性质；实数、支付集和策略的规范编码直接给出层级归属及相对化决定性的等价。收集原则失败时，失败集合提供共尾的阶段族，使所有公式坍缩到 $Sigma_n$；成立时前束化把见证压缩为单个存在量词，再按 Jensen 阶段取极小见证即得均匀化。]

== 迭代强迫、模型强迫与 $alpha$-适当性

#definition[塔、适当性与可数支撑迭代][
设 $lambda$ 为正则基数且 $aleph_1 <= lambda$，并令 $R$ 为 $H_lambda$ 上的良序。若 $alpha < omega_1$，则 $(H_lambda,in,R)$ 上的 $alpha$-塔是序列 $chevron.l N_xi : xi <= alpha chevron.r$，其中每层均为可数初等子模型，$alpha in N_0$，并且
$ N_xi in N_(xi+1), quad N_delta = union.big_(xi < delta) N_xi, quad chevron.l N_zeta : zeta <= xi chevron.r in N_(xi+1) $
分别对后继阶段、极限阶段 $delta <= alpha$ 及 $xi < alpha$ 成立。

再设 $P$ 为不要求最大元的强迫预序，$q <= p$ 表示 $q$ 加强 $p$。条件 $q$ 称为 $N$-泛的，若每个属于 $N$ 的稠密开集 $D$ 都满足 $D inter N$ 在 $q$ 下预稠密。适当性要求：对每个充分大的正则 $lambda$ 及 $H_lambda$ 上的良序，club 多个包含 $P$ 及其序关系的可数初等子模型 $N$ 中，每个 $p in P inter N$ 都有泛的加强。条件 $q$ 对塔是泛的，若它对每个 $N_xi$ 都是泛的；$P$ 称为 $alpha$-适当的，若 $alpha < omega_1$，且对每个包含 $P$ 及其序关系于 $N_0$ 的 $alpha$-塔，每个 $p in P inter N_0$ 都有塔泛加强。

设 $(alpha,<)$ 为线性序，$(Q_a,<=)$ 为带最大元 $1_a$ 的强迫预序族。迭代系统 $I$ 对每个坐标 $a$ 和 $a$ 以下的截断前缀 $r$ 指定阶段预序 $<=_(a,r)$，并要求前缀加强时阶段序相应增强。可数支撑迭代偏序 $"CS"(I)$ 的次序由
$ q <= p <=> forall a in alpha, q(a) <=_(a, q harpoon.rt a) p(a) $
给出，其中 $q harpoon.rt a$ 是开截断，闭截断保留至坐标 $a$ 的部分，有限支撑子偏序记为 $"FS"(I)$。阶段反链混合把不相容前缀上的坐标选择混合为一个共同坐标；阶段适当性要求每个坐标条件具有应对可数个稠密开集的策略。
]

#definition[模型强迫与内部公理][
设 $M$ 为传递的 ZF 模型类。若 $M$ 中存在 $x,y$ 间的双射，则称它们在 $M$ 中等势；内部幂集为 $cal(P)^M(x)=lr(\{y in M | y subset x\})$，由此定义内部基数、$(omega_1)^M$、$(omega_2)^M$、内部连续统 $(2^(aleph_0))^M$ 及弱幂等式。$M$ 中的强迫预序 $(P,<=,1)$ 的泛滤子是指与每个属于 $M$ 的稠密子集相交的滤子。Kunen 弱强迫关系按名字的秩对原子等式作良基递归、隶属直接递归，其余公式按逻辑结构递归，并满足单调性、稠密性与合同性。

内部 $kappa$-链条件要求每个属于 $M$ 的反链都能在 $M$ 中注入某个小于 $kappa$ 的序数；取 $kappa=(omega_1)^M$ 即得内部可数链条件，内部适当性与保持 $(omega_1)^M$ 的平稳子集性按内部 club 和可数模型定义。相对强迫公理 $"FA"_M(Gamma,kappa)$ 断言：属于 $M$ 且满足 $Gamma$ 的强迫偏序，对属于 $M$ 的至多 $kappa$ 个稠密子集具有属于 $M$ 的滤子；分别取内部可数链条件、适当性、平稳集保持性以及内部连续统以下的基数，便得到内部的 Martin 公理、适当强迫公理与 Martin 最大值。
]

#theorem[迭代的链条件][
设指标集良序，且每个阶段的有限支撑纤维都满足反链混合并强迫可数链条件，则有限支撑迭代 $"FS"(I)$ 满足可数链条件。设 $kappa >= aleph_2$ 为正则基数；若每个开初段都有基数小于 $kappa$ 的稠密子集，则可数支撑迭代 $"CS"(I)$ 满足 $kappa$-链条件。若每个阶段满足 $op("card")(Q_a)<kappa$，且对所有 $mu<kappa$ 均有 $mu^(aleph_0)<kappa$，则上述初段稠密性条件自动成立。特别地，在连续统假设下，长度为 $omega_2$、阶段满足反链混合与适当性且 $op("card")(Q_a)<aleph_2$ 的可数支撑迭代同时是适当的并满足 $aleph_2$-链条件。
]

#proof[
有限支撑情形将闭初段分解为二步迭代，由二步可数链条件、不可数向日葵引理及超限归纳得到结论；初段包含映射的完备性则由截断作为约化以及拼接的单调性验证。可数支撑情形为各初段选取稠密子集，再用可数支撑的 $Delta$-系统压缩将不可数反链压入某个初段。阶段基数界给出初段大小的可数幂估计，从而验证稠密性假设；连续统假设给出所需的幂运算界，而适当性由可数支撑适当迭代定理与阶段策略合并得到。
]

#theorem[模型强迫基本定理][
设 $M$ 为传递 ZF 模型类，$G$ 为 $M$-泛滤子。弱强迫关系在参数 $(P,<=,p,tau_1,dots,tau_n)$ 上于 $M$ 中一致一阶可定义，并且成立强迫真值引理
$ M[G] models phi(tau_1^G,dots,tau_n^G) <=> exists p in G, p tack.r phi(tau_1,dots,tau_n) $。
泛扩张 $M[G]$ 是传递 ZF 模型类；若 $M$ 是 ZFC 模型类，则 $M[G]$ 也是 ZFC 模型类。地面集合由典范检查名嵌入，$G$ 在扩张中由一个集合表示；落在地面集合 $X$ 内的名字都可在 $M$ 中换成纤维均为反链的精致名字。若强迫具有内部可数链条件，则扩张中的每个地面函数都被 $M$ 中一个具有可数垂直纤维的关系覆盖；扩张不改变序数、内部基数、内部正则基数及 $(omega_1)^M$。
]

#proof[
原子真值引理对名字对的秩作良基归纳，一般公式再按结构归纳；强迫关系的内部可定义性由传递集合上的递归见证和模型内的超限递归得到。分离、替换、幂集及选择公理分别借助真值引理、精致名字和地面见证在泛扩张中验证。可数链条件下的覆盖引理由极大反链和内部 $Delta$-系统引理推出，基数与正则性的保持随即由覆盖关系得到。
]

== 纤维强迫族与两步迭代

以下把较强条件写在预序的较小一侧。以 $r parallel p$ 表示相容，即二者有共同延拓；反链是不同元素两两不相容的集合。预序满足 $kappa$-链条件，是指其反链的大小均小于 $kappa$。

#definition[纤维强迫族、两步迭代与泛纤维][
设 $P$ 为预序。纤维强迫族 $F$ 给每个 $p in P$ 配备带最大元 $top_p$ 的预序 $Q_p$，并在 $p_1 <= p_0$ 时给出保序且保持最大元的限制
$ rho_(p_1,p_0):Q_(p_0) -> Q_(p_1) $，
满足恒等与复合。反链混合条件说：若 $A subset.eq lr(\{a in P | a <= p\})$ 为反链，$x in Q_p$，且对每个 $a in A$ 有 $y_a in Q_a$ 及 $y_a <= rho_(a,p)(x)$，则存在 $z <= x$，使 $rho_(a,p)(z)$ 与 $y_a$ 互相小于等于。强制 $kappa$-链条件是指，对任意 $p$ 和族 $z_xi in Q_p$，存在 $r <= p$ 及不同的 $xi,zeta$，使 $rho_(r,p)(z_xi)$ 与 $rho_(r,p)(z_zeta)$ 在 $Q_r$ 中相容。

纤维 $omega$-链下界性质是指：若 $p_n$ 递降，$q <= p_n$，且
$ x_(n+1) <= rho_(p_(n+1),p_n)(x_n) $，
则存在 $y in Q_q$，使 $y <= rho_(q,p_n)(x_n)$ 对所有 $n$ 成立。更一般地，$kappa$ 以下的链下界性质对每个势小于 $kappa$ 的非零序数长度提出同样要求。

两步迭代 $P * Q$ 由二元组 $(p,x)$ 组成，其中 $x in Q_p$；规定
$ (p_1,x_1) <= (p_0,x_0) quad "当且仅当" quad p_1 <= p_0 "且" x_1 <= rho_(p_1,p_0)(x_0) $。
若 $P$ 有最大元，则二步迭代也有最大元。基嵌入
$ iota:P arrow.r.hook P * Q $
由 $iota(p)=(p,top_p)$ 给出，它保持并反射次序与相容性。常纤维族对应的二步迭代与乘积预序 $P times R$ 典范保序同构。

给定 $P$ 上的序滤子 $G$，泛纤维 $Q/G$ 是所有 $(p,x)$（其中 $p in G$）按在 $G$ 上的最终一致所成的商；其预序由最终纤维不等式给出。任一 $(p,top_p)$ 表示其最大元。
]

#theorem[Solovay–Tennenbaum 链条件与闭性定理][
设 $kappa$ 为正则基数。若 $P$ 满足 $kappa$-链条件，而 $F$ 具有反链混合并满足强制 $kappa$-链条件，则 $P * Q$ 满足 $kappa$-链条件。特别地，若 $P$ 满足可数链条件，且 $F$ 具有反链混合与强制 $aleph_1$-链条件，则 $P * Q$ 满足可数链条件。

若 $P$ 是 $omega$-闭的，且 $F$ 具有纤维 $omega$-链下界性质，则 $P * Q$ 是 $omega$-闭的；一般地，若 $P$ 是 $kappa$-闭的，且 $F$ 具有 $kappa$ 以下的链下界性质，则 $P * Q$ 是 $kappa$-闭的。此外，可数链条件沿基嵌入下降。
]

#proof[
对链条件，先用基预序的 $kappa$-链条件和 $kappa$ 的正则性，将一个 $kappa$ 大小的二步条件族整理成可按反链混合的分支；在各分支上应用强制链条件，再由反链混合合并相容的纤维条件。闭性部分先把降链投影到 $P$，取基下界后将纤维限制成降链，再应用相应的纤维下界性质。基嵌入保持且反射相容性，由此得到可数链条件的下降。
]

#definition[最大反链名称][
设 $R$ 为预序，$p in P$。称部分函数 $f:P harpoon.rt R$ 为 $p$ 以下的局部名称，若它局部常值，即 $t <= s$ 且 $f(s)=c$ 时有 $f(t)=c$；并且它在 $p$ 以下稠密，即每个 $r <= p$ 都有 $s <= r$ 使 $f(s)$ 有定义。两个局部名称按稠密局部相等取商，所得商集记为 $cal(M)_p(R)$。其强迫次序定义为
$ lr([f]) <= lr([g]) quad "当且仅当" quad forall r <= p, exists s <= r, exists c_f in R, exists c_g in R, f(s)=c_f and g(s)=c_g and c_f <= c_g $。
若反链 $A$ 在 $p$ 以下预稠密，并给定赋值 $A -> R$，则可构造相应的最大反链名称；常值赋值给出常值名称。
]

#proposition[最大反链名称纤维族][
设 $R$ 有最大元。以 $cal(M)_p(R)$ 为纤维、以上下文限制为纤维限制，得到 $P$ 上的纤维强迫族。常值名称给出 $R$ 到各纤维的保序嵌入，常值 $top$ 名称是最大元；每个最大反链名称都在某个 $r <= p$ 以下限制为常值名称。

该纤维族无条件具有反链混合。若 $kappa$ 正则，$P$ 满足 $kappa$-链条件且 $abs(R) < kappa$，则它满足强制 $kappa$-链条件；若 $P$ 满足可数链条件且 $R$ 可数，则它满足强制 $aleph_1$-链条件。因此，可数链条件基预序与可数最大反链名称纤维的两步迭代仍满足可数链条件。
]

#proof[
反链混合通过在各相容锥上拼接局部常值代表，并在其余区域沿用原名称得到。对于强制链条件，每个名称可在某个基条件下化为常值名称；先按少于 $kappa$ 个可能取值分桶，再在大小为 $kappa$ 的同一取值桶中应用基预序的 $kappa$-链条件，即得到两个相容名称。可数情形取 $kappa=aleph_1$。
]

#definition[滤子运算与稠密切片][
对二步迭代上的序滤子 $H$，定义其基投影
$ G_H = lr(\{p in P | exists x in Q_p, (p,x) in H\}) = lr(\{p in P | iota(p) in H\}) $。
其纤维滤子 $H_(G_H)$ 由满足 $(p,x) in H$ 的类 $lr([(p,x)])_(G_H)$ 组成。反之，给定 $P$ 上的序滤子 $G$ 和 $Q/G$ 上的序滤子 $K$，定义复合滤子
$ G * K = lr(\{(p,x) in P * Q | p in G and lr([(p,x)])_G in K\}) $。

对 $D subset.eq P * Q$ 及 $q=(p,x)$，基判定集为
$ E_(D,q) = lr(\{r in P | (r <= p and exists y in Q_r, (r,y) <= q and (r,y) in D) or not (r parallel p)\}) $。
纤维切片定义为
$ D/G = lr(\{lr([(p,x)])_G | p in G, x in Q_p, (p,x) in D\}) $。
]

#theorem[滤子分解与稠密投影定理][
映射 $H -> (G_H,H_(G_H))$ 给出二步迭代上的序滤子与依赖对 $(G,K)$ 之间的典范双射，其中 $G$ 是 $P$ 上的序滤子，$K$ 是 $Q/G$ 上的序滤子；逆映射由 $(G,K) -> G * K$ 给出。

若 $D$ 为下集，则每个 $E_(D,q)$ 都是 $P$ 的下集；若 $D$ 稠密，则每个 $E_(D,q)$ 都稠密。若 $G$ 与所有 $E_(D,q)$ 相交，则 $D/G$ 在 $Q/G$ 中稠密。若 $K$ 与 $D/G$ 相交，则 $G * K$ 与 $D$ 相交；若 $D$ 还是下集，则 $D/G$ 也是下集。
]

#proof[
基投影与纤维滤子的滤子性质来自 $H$ 的定向性及最终纤维不等式；复合滤子则逐代表验证。反向复合先取基投影，再利用最终比较把纤维中的代表换成 $H$ 中的条件，故两个方向互逆。判定集的下闭性与稠密性分别由限制和 $D$ 中的共同延拓得到。对任意纤维条件取代表 $q$，其基部属于 $G$，故 $G$ 在 $E_(D,q)$ 中遇到的只能是不相容分支之外的情形，从而给出 $D/G$ 中的延拓；其余结论直接由复合滤子的定义和 $D$ 的下闭性得到。
]

#example[正例与反例][
以二叉树条件强迫为基，并以同一强迫中的最大反链名称为纤维，所得非乘积二步迭代非平凡且满足可数链条件。以自然数预序为基、以添入最大元的自然数预序为常纤维，所得二步迭代非平凡且 $omega$-闭。

令 $cal(A)$ 为由 $bb(N)$ 的子集组成的非空集合按包含构成的预序。以 $cal(A)$ 为基、二叉树条件强迫为常纤维时不满足可数链条件；以二叉树条件强迫为基、添入最大元的 $cal(A)$ 为常纤维时亦然。以二叉树条件强迫为基、添入最大元的自然数预序为常纤维时不满足 $omega$-闭性；以自然数预序为基、二叉树条件强迫为常纤维时同样不满足 $omega$-闭性。
]
#context metadata(counter(page).get().first()) <pages>
