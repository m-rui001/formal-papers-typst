#import "/paper/lib/preamble.typ": *
#let unit-label = "数理逻辑"
#set document(title: "数理逻辑——Logic", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数理逻辑]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Logic]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[24 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 308 个模块的内容，分为 24 节，涵盖 非经典逻辑、反向数学、Modal、证明论、Many Valued、Intuitionistic、量子代数、Temporal、命题逻辑、代数逻辑、Neighborhood Modal、算术、Matrix Logic、证明复杂性、双模拟、构造性，等 23 个方向。各节先给出定义，再给出主要结果。

#remark[规模][非经典逻辑 35 个模块；反向数学 34 个模块；Modal 33 个模块；证明论 31 个模块；Many Valued 26 个模块；Intuitionistic 23 个模块；量子代数 18 个模块；Temporal 15 个模块；命题逻辑 14 个模块；代数逻辑 13 个模块；Neighborhood Modal 11 个模块；算术 8 个模块；Matrix Logic 8 个模块；证明复杂性 7 个模块；双模拟 6 个模块；构造性 5 个模块。]
#pagebreak()
== 答案集语义、算术可证性与互模拟

设 $A$ 为命题原子集合。析取规则由有限头部 $H$、正体 $B^+$ 和默认否定体 $B^-$ 组成，解释 $M subset.eq A$ 满足它当且仅当 $B^+ subset.eq M and B^- inter M = emptyset arrow.r.double.long H inter M != emptyset$。程序 $P$ 是规则集合，满足其全部规则的解释称为经典模型。相对 $M$ 的 Gelfond–Lifschitz 约简为
$ P^M = lr(\{(H,B^+,emptyset) | (H,B^+,B^-) in P and B^- inter M = emptyset\}), $
而 $M$ 是答案集当且仅当它是 $P^M$ 的包含极小模型；约简是正程序且幂等，$M$ 是 $P$ 的模型当且仅当它是 $P^M$ 的模型。若规则以 $a$ 为头原子、$b$ 为正体原子，则在正依赖图中记边 $a arrow.r^+ b$；同一规则的两个头原子从不落在同一强连通分量时程序无头圈，该性质在约简下保持。

#definition[算术语言、编码与公式层级][
固定含零、后继、加法、乘法及次序的一阶算术语言，公式由等式、$x <= y$、假命题、蕴含及全称量词构成，语义取标准模型 $bb(N)$，并以显式配对函数为语法对象定义哥德尔码；量词均受某项约束的公式称为 $Delta_0$ 公式，$Sigma_1$ 公式由 $Delta_0$ 公式经合取、析取和存在量词生成。
]

记 $Q$ 为 Robinson 算术。$Sigma_1$ 公式强数字表示谓词，是指以标准数字项代入后其真值与该谓词一致，且理论证明其正实例及其否定；功能表示则要求公式定义函数图且理论证明输出唯一。记 $op("Pr")_T(phi)=op("pr")_T(op("code")(phi))$；称 $op("pr")_T$ 满足 Hilbert–Bernays–Löb 条件，如果 $T tack.r phi$ 蕴含 $T tack.r op("Pr")_T(phi)$，且 $T$ 可证 $op("Pr")_T(phi -> psi) -> (op("Pr")_T(phi) -> op("Pr")_T(psi))$ 与 $op("Pr")_T(phi) -> op("Pr")_T(op("Pr")_T(phi))$。

#theorem[可检验证明、可表示性与不完全性][
证明树检验原始递归，故存在原始递归检验器，使 $T tack.r phi$ 当且仅当某证明树代码通过检验、结论解码为 $phi$ 且所列公理属于 $T$；于是 $T$ 可递归枚举时 $lr(\{op("code")(phi) | T tack.r phi\})$ 也可递归枚举，公理全真时 $T$ 一致。$Q$ 的公理在 $bb(N)$ 中全真；对任意 $T supset.eq Q$，若 $phi$ 是 $Delta_0$ 公式并以标准数字项代入赋值 $a$，则 $bb(N) models phi[a] arrow.r.double.long T tack.r phi[a]$，为假时 $T$ 证明其否定，每个真的 $Sigma_1$ 公式也可由 $T$ 证明。结合通用部分递归求值关系的 $Delta_0$ 迹矩阵，可递归枚举谓词在 $T$ 中有正面的 $Sigma_1$ 表示，可计算谓词有强数字 $Sigma_1$ 表示，可计算函数可功能表示。

若 $T supset.eq Q$，则对每个一元公式 $psi$ 存在闭句 $gamma$ 使 $T tack.r gamma arrow.l.r.double psi(op("code")(gamma))$；不存在一元公式定义闭句哥德尔码上的真谓词，故算术真集不可递归枚举。对任意一致且可递归枚举的 $T$，存在闭句 $gamma$ 使 $bb(N) models gamma$ 而 $not(T tack.r gamma)$；若 $T$ 可靠且 $op("pr")_T$ 定义 $T$ 的可证性，则满足 $T tack.r gamma arrow.l.r.double op("neg")op("pr")_T(op("code")(gamma))$ 的对角句为真但不可由 $T$ 证明。若 $op("pr")_T$ 满足上述条件，则由 $T tack.r op("Pr")_T(phi) -> phi$ 可推出 $T tack.r phi$。
]
#proof[
原始递归性由结构递归得到；$Q$ 的可靠性及 $Delta_0$、$Sigma_1$ 完全性由项求值、量词归纳和数字界限上的归纳得到，再结合 Kleene 正规形与 Rosser 技巧即得表示定理。对角代入给出不动点句，由此得 Tarski 不可定义性与 Gödel 不完全性；Löb 定理对“可证 $phi$ 蕴含 $phi$”实施对角化。
]

#definition[标记转移系统、互模拟与可达博弈][
设 $T_alpha subset.eq X times X$ 为以 $alpha in A$ 标记的转移关系；每个状态在每个标记下只有有限多个后继时称系统像有限。固定静默标记 $tau$，其可达关系为转移的自反传递闭包，可选的 $alpha$ 步在 $alpha=tau$ 时允许原地不动。强互模拟是对称关系，要求每步转移都有保持该关系的匹配；分支互模拟允许匹配方先作若干 $tau$ 步再作一个可选的 $alpha$ 步；弱互模拟以“若干 $tau$ 步、一个可选动作、若干 $tau$ 步”组成的弱转移匹配；按有限动作词递归插入静默步得到词饱和转移。强、分支、弱分离关系对称并对相应的归纳分离规则封闭。转向可达博弈使用不交位置集 $S$ 与 $D$，由 Spoiler、Duplicator 交替行动；有限极大对局终止于 $D$ 时 Spoiler 胜，否则 Duplicator 胜。$op("Dia")_R W$ 表示存在 $R$ 后继落入 $W$ 的状态，$op("Box")_R W$ 表示所有 $R$ 后继均落入 $W$ 的状态。
]

#theorem[互模拟的对偶性、博弈刻画与有界性][
记强、分支、弱互模拟关系为 $B_s,B_b,B_w$，分离关系为 $A_s,A_b,A_w$。它们分别是相应的最大互模拟与最小分离关系，且
$ A_s=(X times X) without B_s, quad A_b=(X times X) without B_b, quad A_w=(X times X) without B_w; $
此外 $B_s subset.eq B_b subset.eq B_w$。在 Stirling 强互模拟博弈中双方轮流作匹配转移，双方的获胜区域分别恰为强分离关系与强互模拟关系，故该博弈有互补决定性。一般可达博弈的双方获胜区域由相应算子的最小与最大不动点刻画：若交替移动关系为 $R_S subset.eq S times D$ 与 $R_D subset.eq D times S$，则
$ W_S = mu W. op("Dia")_(R_S)(op("Box")_(R_D)W), quad W_D = nu W. op("Box")_(R_S)(op("Dia")_(R_D)W). $
像有限时 Spoiler 的获胜区域是各有限深度获胜区域之并，在有限状态空间上深度统一界为 $op("card")(X times X)$；弱互模拟、弱分离及其获胜区域等同于词饱和系统上的强互模拟、强分离及相应获胜区域。
]
#proof[
最大与最小关系及其互补性由闭包算子的不动点理论和分离关系的归纳刻画得到；策略与匹配条件可相互转换，给出获胜区域与两类关系的对应；像有限情形由 König 引理分层，有限状态情形利用获胜策略不重复 Spoiler 状态；饱和化后归约为强情形。
]

== 构造性类型、全知原则与程序精化

#definition[构造性类型与搜索对象][
设 $I$ 为指标类型，对每个 $i in I$ 给定节点类型 $A_i$；对 $a in A_i$ 给定分支类型 $B_(i,a)$，并为每个分支 $b$ 指定后继指标 $d(i,a,b) in I$。依赖 W 类型 $cal(W)_i$ 由节点 $(i,a,f)$ 归纳生成，$f$ 给每个 $b in B_(i,a)$ 指派一棵类型为 $cal(W)_(d(i,a,b))$ 的子树；由构造子可读出根标签和分支函数，依赖目标族及节点情形的递推规则给出消去算子，普通 W 类型是其 $I$ 为单点的特例。

余自然数是反单调二值序列 $p:bb(N)->"Bool"$，即 $m<n and p(n)="true" arrow.r.double.long p(m)="true"$；有限数 $iota(n)$ 的第 $m$ 项在 $m<n$ 时为真，$0$ 与 $omega$ 为常假、常真序列。给定 $Q:bb(N)_infinity->"Bool"$，选择序列 $epsilon(Q)$ 的第 $n$ 项为真当且仅当所有 $k<=n$ 都满足 $Q(iota(k))="true"$。选择泛函 $epsilon:(X->"Bool")->X$ 满足 $Q(epsilon(Q))="true" arrow.r.double.long Q$ 恒真；存在它的类型可搜索，全知类型则要求每个二值谓词有反例或恒真。
]

#theorem[构造性搜索、原则层级与实数刻画][
依赖消去算子在构造子上满足定义性计算规则；单一指标的依赖 W 类型与普通 W 类型典范等价；若每个分支类型在双重否定意义下非空，则普通 W 类型为空。每个余自然数由首项真假分为 $0$ 或某余自然数的后继；在 $omega$ 及所有 $iota(n)$ 上为真的二值谓词在所有余自然数上为真；上述 $epsilon$ 是余自然数的选择泛函，故余自然数可搜索且全知；两种性质都对满射像、有限类型、不交并及可选类型封闭。

把真、假记为 $1,0$。LPO 断言每个二值序列 $a$ 满足 $(forall n,a_n=0) or (exists n,a_n=1)$；LLPO 断言，若 $a$ 至多有一个真值，则 $(forall n,a_(2n)=0) or (forall n,a_(2n+1)=0)$；MP 断言 $not(forall n,a_n=0) arrow.r.double.long exists n,a_n=1$；EM 要求 $P or not P$。双重否定消去推出 EM，EM 推出 LPO，LPO 推出 LLPO 和 MP。

有理序列 $f:bb(N)->bb(Q)$ 称为 Bishop 正则的，若 $abs(f(m)-f(n)) <= frac(1,m+1)+frac(1,n+1)$；等价关系由 $abs(f(n)-g(n)) <= frac(2,n+1)$ 给出，其商称为 Bishop 实数。严格序由 $exists n,frac(2,n+1)<g(n)-f(n)$ 给出并提升到商上，分离关系 $x \# y$ 即 $x<y$ 或 $y<x$；严格序传递且余传递，分离关系余传递且紧。LPO 等价于任意两个实数相等或分离，MP 等价于分离关系的双重否定稳定性，LLPO 等价于 $not(x<y) or not(y<x)$ 对任意 $x,y$ 成立；单射—满射原则与 Cantor–Bernstein 定理的构造性逆转均推出 EM。
]

#proof[
树类型结论由结构递归得到，空性中节点的分支函数与各分支类型的双重否定非空产生矛盾；余自然数的分情况由首项真假给出，选择序列的反单调性给出搜索性质，满射推进、标签测试与嵌套搜索给出闭包性质。原则层级由命题逻辑和序列编码直接构造得到；二进编码把上述判定转移到 Bishop 实数，正则性不等式保证序与分离关系在商上良定义并给出其传递性，基数原则的逆转归约为 EM。
]

#definition[卫式命令与最弱前置条件][
固定状态空间 $Sigma$。命令包括抽象孔、空命令、赋值、顺序复合、有限分支的卫式选择、带不变式与整数变体的循环、具名规范块和方法调用；方法环境 $E$ 给出每个名字的前置条件、关系后置条件和操作转移，具体命令不含孔和未实例化块。相对于 $E$ 定义具体命令的终止大步语义，记 $P arrow.r.double.long chevron.l S chevron.r Q$ 表示每个满足 $P$ 的初态都有一条终止执行到达 $Q$。最弱前置条件 $w_S(Q,sigma)$ 表示从 $sigma$ 出发，$S$ 的每次执行都终止并满足 $Q$，循环项取单调步算子的归纳不动点；总正确性 Hoare 三元组 $lr(\{P\}) S lr(\{Q\})$ 即 $forall sigma,P(sigma) arrow.r.double.long w_S(Q,sigma)$。
]

#theorem[Hoare 逻辑与正确性构造精化][
$w_S$ 对后置条件单调并保持合取；具体命令的 Hoare 有效性推出动态逻辑有效性，对结构确定的具体命令二者等价。经典规则中，空命令规则当且仅当 $P$ 蕴含 $Q$；赋值规则要求每个 $sigma$ 满足 $P(sigma) arrow.r.double.long Q(f(sigma))$；复合规则当且仅当存在中间断言 $M$；选择规则要求 $P$ 蕴含至少一个守卫且每个 $P and G_i$ 分支均建立 $Q$；循环规则在 $P$ 蕴含 $I$、$I and not G$ 蕴含 $Q$、循环体保持 $I$，且对每个整数 $v$ 有 $lr(\{I and G and V=v\}) S lr(\{0<=V<v\})$ 时可靠，对结构确定的循环体，存在这样的不变式和变体也是必要的。块引入规则在 $P$ 蕴含块前置条件且关系合同蕴含目标后置条件时可靠；块实例化以逐初态满足该关系的命令替换该块，各实现满足其合同时递归展开所有块保持 Hoare 有效性。由这些规则生成的每棵推导树都产生具体命令，并同时保证总正确性与动态逻辑有效性。
]

#proof[
单调性和合取保持由命令结构归纳得到，循环情形使用不动点算子的单调性；操作语义与最弱前置条件的归纳定义给出 Hoare 逻辑的可靠性，结构确定性消去存在性与全称性之间的差距。各精化规则是相应最弱前置条件计算的展开，循环规则把不变式和下降变体封装为归纳不动点条件；块展开对出现位置作结构归纳，推导树的健全性由规则归纳得到。
]

== 直觉主义命题逻辑的演算、语义与扩张

#definition[公式、演算与语义][
设 $P$ 为命题变元集合，公式由原子变元、$bot$、合取、析取和蕴涵生成，并规定 $not phi := phi -> bot$。直觉主义 Hilbert 演算记为 $Gamma tack.r_"IPC" phi$；经典演算 $Gamma tack.r_"CPC" phi$ 是在其中加入全部双重否定消去公理；二者均对代入封闭，并具有演绎定理和语法紧致性。

海廷代数 $H$ 上的赋值 $v:P -> H$ 递归解释各联结词，若理论 $Gamma$ 中每个公式均取值 $top$，则称 $v$ 是 $Gamma$ 的模型；按可证双蕴涵作商得直觉主义 Lindenbaum–Tarski 代数，经典演算的相应商为布尔代数。Kripke 模型由预序 $(W,<=)$ 与使每个 $V(p)$ 为上集的持久赋值组成，强迫关系递归定义，原子情形为 $w in V(p)$，而
$ w tack.r_V (phi -> psi) <=> forall u >= w, u tack.r_V phi => u tack.r_V psi. $
局部 Kripke 推论要求每个满足 $Gamma$ 的世界均强迫 $phi$。
]

#definition[负翻译、模态与中间逻辑][
三种负翻译记为 $phi^"GG"$、$phi^"Kol"$ 与 $phi^"Kur"$：Gödel–Gentzen 翻译双重否定原子，保留假命题、合取和蕴涵，并令
$ T_"GG"(phi or psi)=not(not T_"GG"(phi) and not T_"GG"(psi)); $
Kolmogorov 翻译在每个语法节点外加双重否定，Kuroda 翻译只加一层外层双重否定。

内代数是正规模态代数，其必然算子满足 $□a<=a$ 与 $□a<=□□a$，$□$-开元构成
$ cal(O)(A)=lr(\{a in A | □a=a\}). $
Gödel–McKinsey–Tarski 翻译 $T$ 令 $T(p)=□p$，对假命题、合取和析取同态翻译，并令 $T(phi -> psi)=□(T(phi) -> T(psi))$。

中间逻辑是包含直觉主义逻辑、并对肯定前件规则和一致代入封闭的公式集，其代数语义是海廷代数簇。DNA 逻辑对负代入封闭，其代数语义只允许把原子赋为满足 $a=not not a$ 的正则元，相应簇还要求对正则核扩张封闭。
]

#theorem[完备性与有限模型][
对任意理论 $Gamma$ 和公式 $phi$，直觉主义可导性等价于在所有海廷代数模型中成立，也等价于在所有预序或偏序 Kripke 模型中的局部推论；经典可导性等价于在布尔代数中的有效性。空语境下，这些条件还等价于在所有有限海廷代数、有限偏序、有限根偏序以及有限森林偏序中的有效性。
]

#theorem[负翻译、模态嵌入与中间逻辑对偶][
映射 $a mapsto not not a$ 是从海廷代数到其正则元布尔代数的满同态，Glivenko 定理断言
$ Gamma tack.r_"CPC" phi <=> Gamma tack.r_"IPC" not not phi; $
三种负翻译在直觉主义逻辑中彼此双蕴涵，在经典逻辑中均与原公式等价，其中 Gödel–Gentzen 与 Kolmogorov 翻译还具有忠实性。

内代数的开元构成海廷代数，其蕴涵为 $□(not a or b)$，每个海廷代数都可嵌入某个内代数的开元代数。翻译 $T$ 在内代数中的模态值是开元，并等于以 $p mapsto □v(p)$ 为赋值所得的直觉主义值；在预序框架上，模态满足关系与相应的直觉主义强迫关系一致。因此任意理论上的直觉主义推论等价于在所有内代数、预序或偏序上的模态推论，空语境下还可限于有限内代数和有限偏序。

中间逻辑格与海廷代数簇格之间存在由“逻辑所验证的代数”和“代数所验证的逻辑”给出的序对偶同构，DNA 逻辑格与 DNA 簇格同样序对偶；每个 DNA 簇由其正则、次直不可约成员生成。
]

#proof[
Lindenbaum–Tarski 商代数及其泛性质给出代数完备性，素滤子谱上的典范赋值和真值引理给出 Kripke 完备性，有限海廷反模型由 Diego–McKay 构造得到，展开为严格递增有限路径便得到有限森林反模型。双重否定正则化与三种翻译的结论由海廷代数恒等式和公式结构归纳得到；开元上的海廷运算及模态翻译的恒等式同样由结构归纳证明，McKinsey–Tarski 表示由素滤子谱上的复形代数给出。逻辑与簇之间的两个映射由代数完备性和 Birkhoff 可定义性互为逆映射，DNA 情形再对正则核扩张取闭包。
]

#corollary[分离与典型例子][
在中间逻辑格中有严格包含链
$ "IPC" subset "ND" subset "KP" subset.eq "ML" subset "CPC" subset top, $
其中 $"ND"$、$"KP"$ 与 $"ML"$ 分别是负析取逻辑、Kreisel–Putnam 逻辑和 Medvedev 逻辑，除 $"KP" subset.eq "ML"$ 外均为严格包含。Dummett 预线性律对应向上线性，弱排中律对应向上有向性，全部排中律对应关系的对称性。Aczel 锥拼接保持各分支上的强迫关系，并使 Harrop 公式（对合取以及以 Harrop 公式为后件的蕴涵封闭的最小公式类）的有效性传递到新根，因此 Harrop 理论具有析取性质。
]

== 直觉主义模态逻辑与一阶逻辑

#definition[模态公式与双关系框架][
设 $P$ 为命题变元集。公式由原子变元、$bot$、二元联结词 $and$、$or$、$arrow.r$ 以及模态词 $◇$、$□$ 归纳生成；记 $◇^n phi$、$□^n phi$ 为 $n$ 次模态迭代。模态深度在原子公式上取 $0$，二元联结词处取子式深度的最大值，模态词处加 $1$；重命名、代入等结构运算均按语法树归纳定义。

Fischer–Servi 框架由非空偏序集 $W$、单调的非空集合族 $D_w subset.eq Delta$ 以及随 $w$ 单调的 $R_w subset.eq D_w times D_w$ 组成；若恒有 $R_w = D_w times D_w$ 则称其为 $"MIPC"$ 框架。持久赋值 $V$ 给出 $V(w,p) subset.eq D_w$ 并沿世界序保持包含关系。对 $x in D_w$，强迫关系递归定义如下：原子公式按 $V$ 解释，$bot$ 永不成立，合取与析取逐项解释；其余联结词满足
$ (w,x) tack.r (phi arrow.r psi) <=> forall v, w <= v => ((v,x) tack.r phi => (v,x) tack.r psi) $
$ (w,x) tack.r ◇phi <=> exists y, R_w(x,y) and (w,y) tack.r phi $
$ (w,x) tack.r □phi <=> forall v, w <= v => forall y, R_v(x,y) => (v,y) tack.r phi. $
所有 Fischer–Servi 框架上的有效公式构成 $cal(L)_"FS"$，所有 $"MIPC"$ 框架上的有效公式构成 $cal(L)_"MIPC"$。
]

#theorem[Fischer–Servi 语义与无菱形保守性][
强迫关系沿世界序持久，只依赖未来世界上的赋值及公式中出现的变元；重命名与代入由预复合赋值和代入拉回赋值解释，$n$ 次模态迭代恰对应 $R_w$ 的 $n$ 次复合。每个 Fischer–Servi 框架均验证
$ □(phi arrow.r psi) arrow.r (□phi arrow.r □psi), quad □(phi arrow.r psi) arrow.r (◇phi arrow.r ◇psi), $
$ ◇(phi arrow.r psi) arrow.r (□phi arrow.r ◇psi), quad (◇phi arrow.r □psi) arrow.r □(phi arrow.r psi), $
每个 $"MIPC"$ 框架还验证 $◇top$、$□phi arrow.r phi$、$phi arrow.r ◇phi$、$◇phi arrow.r □◇phi$ 与 $◇□phi arrow.r □phi$；严格包含 $cal(L)_"FS" subset cal(L)_"MIPC"$ 由 $◇top$ 见证，排中律 $p or not p$ 在 $"MIPC"$ 中失效。

构造性模态演算 $"CK"$ 以直觉主义命题公理、$□$ 的分配公理和 $◇$ 的单调性公理为基础，其无菱形对应物记为 $"CK"_square$。擦除映射 $E$ 把每个形如 $◇chi$ 的子公式整体替换为 $bot$，是典范嵌入 $I$ 的左逆，并把无附加公理的 $"CK"$ 证明翻译为 $"CK"_square$ 证明，因而 $"CK"$ 在无菱形片段上保守；保守性等价于其无菱形片段与 $"CK"_square$ 重合。若 $Gamma$ 与 $Delta$ 不可成对导出，则存在包含 $Gamma$ 且与 $Delta$ 不交的素理论。
]

#proof[持久性、赋值依赖性及代入规律由对公式结构的归纳得到，模态迭代的刻画由关系复合归纳得到，各项公理的有效性直接展开强迫条件即可。嵌入、擦除及证明翻译均对语法或推导作结构归纳；片段判据利用演绎—分离定理和证明的有限性；素理论扩张则把有限析取目标纳入 Lindenbaum 构造。]

设 $L$ 为一阶语言，$alpha$ 为自由变元集。具有 $n$ 个束缚变元槽的有界公式由 $bot$、关系原子、二元联结词及量词生成，束缚变元采用 de Bruijn 指标；$n=0$ 时称为公式，自由变元集为空时称为句子。结构运算包括重命名、束缚层提升、代入，以及最外层束缚变元的打开与自由变元的抽象；打开后抽象在新鲜变元条件下恢复原式，抽象后打开则恢复原式。对公理集 $cal(A)$，直觉主义一阶 Hilbert 可导性在每个束缚层上定义，满足切割、单调性、有限性、闭公式演绎定理以及全称闭包与原公式可导性等价。定义
$ D(phi,psi) := (phi arrow.r psi) or (psi arrow.r phi), $
$ C(phi,psi) := (forall x, phi or psi(x)) arrow.r (phi or forall x, psi(x)), $
$ N(phi) := not(not phi) arrow.r phi, $
其中不依赖 $x$ 的公式在进入量词时作必要的束缚层提升；对所有量词深度取全称闭包，分别得到线性、常量域与双重否定消去模式。记纯直觉主义演算、线性扩张、线性加常量域扩张及经典扩张为 $"INT"$、$"INT"+"LIN"$、$"INT"+"LIN"+"CD"$ 与 $"INT"+"DNE"$。

#definition[一阶 Kripke 模型][
一阶 Kripke 载体由预序集 $W$、各世界上的非空域 $D_w$、一阶结构 $M_w$ 以及对每个 $w <= u$ 给出的转移映射 $T_(w,u) : D_w -> D_u$ 组成；扩张域模型要求这些映射关于恒等与复合函子化并保持解释，常量域模型还要求每个转移映射满射。强迫关系在 $bot$ 上为假，在关系原子处按 $M_w$ 解释，合取与析取逐项定义；蕴涵要求对所有未来世界成立，并将赋值沿转移映射推送；全称量词量化未来世界域中的所有元素，存在量词量化当前世界域中的元素。公式在模型中全局有效，是指它对所有世界及所有赋值均成立。
]

#theorem[一阶 Kripke 可靠性与分离][
强迫关系具有持久性，并与束缚层提升、重命名、代入、打开和抽象交换。Hilbert 可导性对所有扩张域模型可靠；线性模式在向上线性的框架上有效，常量域模式在常量域模型中有效，因此 $"INT"+"LIN"$ 对向上线性模型可靠，$"INT"+"LIN"+"CD"$ 对向上线性的常量域模型可靠，而 $"INT"+"DNE"$ 对对称框架可靠。取仅含零元关系 $p$ 与一元关系 $Q$ 的最小语言，两世界线性扩张域模型反驳常量域公式，叉形常量域模型反驳线性公式，两世界线性常量域模型反驳双重否定消去。由此得到严格链
$ "INT" subset "INT"+"LIN" subset "INT"+"LIN"+"CD" subset "INT"+"DNE", $
且常量域公理不能推出线性原则。
]

#proof[持久性及代入规律由对项和公式的结构归纳得到，可靠性再对 Hilbert 推导归纳；各模式的有效性分别由向上线性、常量域和对称性直接验证。三个反例模型使相应模式失效，而对应扩张中又可导出该模式，故得到严格分离。]

== 线性逻辑的基扩张语义、相空间与图形证明

设 $A$ 为原子命题集合。
#definition[直觉主义乘法—加法线性逻辑与基扩张语义][
公式由原子 $p$、线性蕴含 $phi ⊸ psi$、乘法合取 $phi ⊗ psi$、加法析取 $phi ⊕ psi$、加法合取 $op("with")(phi,psi)$ 及常量 $1,0$ 生成；上下文是公式的有限多重集，判断 $Gamma tack.r phi$ 由恒等规则及各联结词与单位的引入、消去规则生成，切割规则可由推导归纳得到。原子规则采用分组自然演绎格式：一个规则给出结论原子及若干前提组，每组记录各前提原子及其被解除的资源多重集；线性原子基 $B$ 是这类规则的集合，$S tack.r_B p$ 表示从原子资源多重集 $S$ 线性推出原子 $p$。

支持关系 $B;S models phi$ 按公式递归定义：原子情形为 $S tack.r_B p$；张量情形要求把 $S$ 分成分别支持两个因子的资源；加法析取与合取分别取支持的析取与合取；乘法单位 $1$ 仅由空资源支持；线性蕴含与加法零分别满足
$ B;S models phi ⊸ psi <=> forall C, B subset.eq C => forall U, (C;U models phi => C;S+U models psi) $
与
$ B;S models 0 <=> forall C, B subset.eq C => forall U, forall p in A, (S+U) tack.r_C p $
上下文支持 $B;S models Gamma$ 是把 $S$ 分配给 $Gamma$ 中各公式所得的支持关系，语义推论定义为
$ Gamma models_B^S phi <=> forall C, B subset.eq C => forall U, (C;U models Gamma => C;S+U models phi) $
而 $Gamma models phi$ 表示对每个原子基 $B$ 都有 $Gamma models_B^0 phi$。原子可导性、公式支持与上下文支持均对基扩张单调。
]

#theorem[基扩张语义的可靠性与完备性][
对任意原子集合 $A$，若 $Gamma tack.r phi$，则 $Gamma models phi$；若 $A$ 为无限集，则逆命题也成立，因而此时自然演绎可导性与基扩张语义有效性等价。
]
#proof[
可靠性对推导树归纳：原子情形使用基扩张单调性，张量情形拆分资源，蕴含与加法零情形使用定义中的扩张量化与周围资源量化。完备性在原子集无限时，为非可导序列构造相应的原子基，再用切割规则逐层消去联结词。零子句中的周围资源量化是必要的：若省去它，可导的“加法零与原子 $0$ 推出原子 $1$”将在语义中失效。
]

#definition[直觉主义相空间][
设 $M$ 为交换幺半群。对 $X,Y subset M$，令 $X dot Y=lr(\{x dot y | x in X, y in Y\})$，$X ⊸ Y=lr(\{y in M | forall x in X, x dot y in Y\})$，则 $X dot Z subset.eq Y$ 当且仅当 $Z subset.eq X ⊸ Y$。直觉主义相空间由一族对任意交封闭、并且当 $Y in cal(D)$ 时对任意 $X subset M$ 都有 $X ⊸ Y in cal(D)$ 的子集 $cal(D)$ 给出，其闭包为
$ "cl"_P(X)=inter.big lr(\{Y in cal(D)_P | X subset.eq Y\}) $
]

#proposition[相位闭包][
闭包算子具有扩张性、单调性和幂等性，其像恰为闭集，闭集也恰为闭包的不动点；它与乘法相容：
$ "cl"_P(X) dot Y subset.eq "cl"_P(X dot Y), quad "cl"_P(X) dot "cl"_P(Y) subset.eq "cl"_P(X dot Y) $
并且 $"cl"_P("cl"_P(X) dot "cl"_P(Y))="cl"_P(X dot Y)$；若 $Y$ 闭，则 $"cl"_P(X) ⊸ Y=X ⊸ Y$。
]

#theorem[余图公式的 ACU 表示定理][
设 $L$ 为标签集合。有限顶点标记简单图在模组合下封闭：给定 $n$ 个顶点上的简单图 $Q$ 及图族 $G_1,dots,G_n$，取各因子的不交顶点集，并在不同因子之间按照 $Q$ 的边添加边；$Q$ 为无边图时得到 $n$ 元并 $op("par")$，为完全图时得到 $n$ 元张量 $op("tens")$，单点图记为 $op("sng")(l)$。给定标签映射 $iota:L -> L$，图对偶 $G^iota$ 同时对标签施行 $iota$ 并对边取补，线性蕴含定义为 $G ⊸ H=G^iota op("par") H$。余图公式由单位、标签原子、$op("par")$ 与 $op("tens")$ 生成，相对于 $iota$ 的 De Morgan 否定固定单位并交换并与张量；ACU 结构等价 $phi approx psi$ 由自反、对称、传递、同余以及并与张量的结合律、交换律、单位律生成。图解释 $op("Gr")(phi)$ 把单位解释为空图、原子解释为单点图，并分别以图的不交并和完全连接解释 $op("par")$ 与 $op("tens")$。则对任意余图公式 $phi,psi$，
$ phi approx psi <=> op("Gr")(phi) equiv op("Gr")(psi) $
其中 $equiv$ 表示保持标签的图同构；进一步，有限顶点标记图 $G$ 同构于某个 $op("Gr")(phi)$，当且仅当其底层简单图不含四点路径 $P_4$；若 $iota$ 为对合，则 De Morgan 否定与图对偶严格对应：
$ op("Gr")(op("Neg")_iota(phi)) equiv op("Gr")(phi)^iota $
]

在图层面，规则是图之间的二元关系，规则的对偶反转前提与结论并对二者取图对偶；开放演绎由恒等、标记图同构、规则实例、顺序复合与任意模组合生成，长度计算规则步数，规则可导指其每个实例都有开放演绎，规则可容许指它保持从空图出发的可证性。当 $iota$ 为对合时，$n$ 元并与 $n$ 元张量在图对偶下互换，线性蕴含的对偶为 $G op("tens") H^iota$，规则对偶也是对合；开放演绎的对偶反转方向并保持长度。

表示定理的正向对公式结构归纳，结合律、交换律与单位律分别对应不交并与完全连接的典范同构；反向先消去单位，再利用无 $P_4$ 图的递归分解构造公式，顶点标签只决定原子标签，不改变底层图是否可表示。

== 格值真值、模糊推理与多值逻辑

#definition[格值模糊集、截集与区间真值][
设 $L$ 为完备格，$X$ 为论域，$L$-模糊集由隶属函数 $mu:X->L$ 表示并逐点成完备格，其弱、严格截集分别为 $mu_l^w=lr(\{x in X | l<=mu(x)\})$ 与 $mu_l^s=lr(\{x in X | l<mu(x)\})$，水平模糊集为 $chi_(l,S)(x)=l$（$x in S$）或 $⊥$（$x in.not S$），沿 $f:X->Y$ 的推前为 $mu_f(y)=op("sup") lr(\{mu(x) | f(x)=y\})$。区间真值 $L^{[2]}=lr(\{(a,b) in L times L | a<=b\})$ 按端点逐分量排序，不同于按区间包含定义的精度序；反序映射 $N$ 诱导端点交换补 $lr([a,b]) -> lr([N(b),N(a)])$。

设 $X$ 为拓扑空间，实值 $mu$ 定义在清晰域 $Z subset.eq X$ 上，拓扑截集为 $C_a(mu,Z)=lr(\{z in Z | a<=mu(z)\})$（$0<a$）或 $op("cl")(lr(\{z in Z | 0<mu(z)\}))$（$a<=0$）。可容许模糊集要求 $Z$ 非空、闭、紧且凸，即 $min(mu(x),mu(y))<=mu(t x+(1-t)y)$，且 $mu$ 在 $Z$ 上连续、正层截集皆闭。沿 $g:X->Y$ 的 Fullér 扩展为 $mu_g(w)=op("sup") lr(\{mu(z) | z in Z, g(z)=w\})$，纤维为空时取 $0$；实函数 $u$ 在 $S$ 上的最坏情形区间记为 $I_u(S)=lr([op("inf")_(s in S) u(s),op("sup")_(s in S) u(s)])$。
]

#definition[聚合运算、模糊蕴涵与推理格式][
单位区间上的模糊否定是满足 $N(0)=1$、$N(1)=0$ 的反序映射，对合者称为强否定；二元聚合函数满足 $A(0,0)=0$、$A(1,1)=1$ 且对两个变量均单调。模糊蕴涵对第一变量反序、对第二变量单调，并满足 $I(0,0)=I(1,1)=1$、$I(1,0)=0$；三角范数是交换、结合且以 $1$ 为中性元的聚合函数。完备格上的重叠映射是交换、单调、无非平凡零因子并保持相应任意上确界与非空下确界的二元运算，分组映射由序对偶得到，二者的剩余与余剩余蕴涵分别为
$ cal(I)_theta(u,v)=op("sup") lr(\{w in L | theta(u,w)<=v\}), quad cal(I)_eta(u,v)=op("inf") lr(\{w in L | v<=eta(u,w)\}) $。

模糊关系 $theta:U times U->lr([0,1])$ 的 $T$-传递性要求 $T(theta(x,y),theta(y,z))<=theta(x,z)$。Radzikowska–Kerre 下、上近似为 $underline(theta)_J(f)(x)=op("inf")_(y in U)J(theta(x,y),f(y))$ 与 $overline(theta)_T(f)(x)=op("sup")_(y in U)T(theta(x,y),f(y))$。五重蕴涵的肯定前件目标为
$ cal(M)_I(D,B,D';B')(x,y)=I(I(D(x),B(y)),I(I(D'(x),D(x)),I(D'(x),B'(y)))) $，
其解定义为所有逐点极大元中的最小者。
]

#lemma[截集分解、扩展与区间表示][
完备格上 $mu=op("sup")_(l in L) chi_(l,mu_l^w)$；$L$ 为完备线性序时 $(mu_f)_l^s=op("im")(f,mu_l^s)$；$L$ 完备分配时 $L^{[2]}$ 仍完备分配，且在有界对合格上满足 Kleene 正则性当且仅当 $a union.sq N(a)=⊤$ 对所有 $a in L$ 成立。

若 $Z$ 闭、$C_0(mu,Z)$ 紧、$mu$ 的正层截集闭，且 $g$ 在 $Z$ 上连续并取值于豪斯多夫空间 $Y$，则对每个 $a>=0$ 有 $C_a(mu_g,Y)=op("im")(g,C_a(mu,Z))$。对可容许模糊集及在 $Z$ 上连续的 $u$，有 $op("im")(u,C_a(mu,Z))=I_u(C_a(mu,Z))$。
]

#theorem[剩余化、粗糙近似与相似推理][
强模糊否定必连续且严格递减。对第二变量单调的二元运算，第二变量左连续、逐截面序左连续以及保持非空上确界彼此等价，右连续则等价于保持非空下确界。三角范数可剩余化当且仅当它在第二变量左连续，此时
$ R_T(x,y)=op("sup") lr(\{z in lr([0,1]) | T(x,z)<=y\}) $
且 $T(x,z)<=y <=> z<=R_T(x,y)$。重叠映射的剩余与每个截面形成 Galois 伴随，分组映射的余剩余满足对偶伴随关系，二者在对合格否定下互为 De Morgan 对偶。

下近似保持交、上近似保持并，左连续时分别保持任意下确界与上确界。若 $(T,J)$ 的自然否定对合，或 $J$ 是与 $T$ 对偶的 $(S,N)$-蕴涵，则 $N(overline(theta)_T(f))=underline(theta)_J(N(f))$；在 $T$-拟序上，左连续性保证两种近似均幂等，因而分别形成闭包与内部算子。Chebyshev–Łukasiewicz 匹配函数与非空有限论域上的 Jaccard 相似度满足相容匹配公理。若蕴涵在第二变量单调且右连续，则五重蕴涵的肯定前件与否定后件问题均有唯一解；对可剩余三角范数，这两个解分别为
$ B'(y)=op("sup")_(x in U)T(D'(x),T(R_T(D'(x),D(x)),R_T(D(x),B(y)))) $
与
$ D'(x)=op("sup")_(y in V)T(D(x),T(R_T(D(x),B(y)),R_T(B(y),B'(y)))) $。
]

#theorem[多值逻辑的完备性与可判定性][
Chang 次协调逻辑 $cal(L)^*$ 的 Lindenbaum–Tarski 商是 Wajsberg 星代数，公式的等价类被指定当且仅当该公式可推导；由此得到可靠性、强完备性、等式完备性与语法紧致性。该逻辑一致但允许不相容前提：$lr(\{p,not p\}) tack.r not 1$ 不成立，经典演绎定理也不成立。

无限值 Łukasiewicz 逻辑以 MV-代数解释，其 McNaughton 语义为在单位立方体上连续、取值于单位区间且每点由整数系数仿射函数表示的分片线性函数；它满足局部演绎定理
$ Gamma union lr(\{phi\}) tack.r psi <=> exists n>=1, Gamma tack.r phi^(n)->psi $，
其空前提的 Lindenbaum 代数同构于自由 MV-代数，并对任意 MV-代数及标准单位区间完备；有限前提可推导性可由有理数上的 Fourier–Motzkin 消元判定，且该判定过程可靠且完备。McNaughton 函数对 Łukasiewicz 否定、截断加法及逐点交、并封闭，并可由有限个有理凸多面体覆盖。三值情形中强 Kleene 的 $"st"$-后承与经典后承一致，$"ss"$ 与 $"tt"$ 互不包含，而 $"ts"$ 及 $"ss" inter "tt"$ 均不具有推理经典性。
]

#proof[
固定一个变量后，单调截面的连续性由上、下确界保持刻画，完备线性序则使剩余关系成为 Galois 伴随；重叠映射与分组映射的伴随关系分别由其上确界和下确界定义直接得到，再经对合否定相互转换。近似算子的对偶性来自对合否定把上确界变为下确界，幂等性则由 $T$-传递性与剩余伴随反复应用而得；五重蕴涵问题逐点化后处于完备格中，右连续性保证极大元集合具有最小元。Lindenbaum–Tarski 构造把可证等价变成代数等式并使指定值对应于可推导性，给出可靠性与完备性；McNaughton 语义把局部仿射片化为整数线性不等式，有理多面体分解给出标准完备性与可判定过程，三值分离由有限真值表验证。
]

== 直觉模糊集、图像模糊集与弱 Kleene 逻辑

#definition[直觉模糊与图像模糊对象][
设 $U$ 为论域。直觉模糊集 $A$ 由隶属函数 $mu_A,nu_A:U->bb(R)$ 组成，满足
$ 0<=mu_A(u),quad 0<=nu_A(u),quad mu_A(u)+nu_A(u)<=1. $
其犹豫度为 $pi_A(u)=1-mu_A(u)-nu_A(u)$，补集交换两个函数；Atanassov 包含序定义为
$ A<=B arrow.l.r.double (forall u in U, mu_A(u)<=mu_B(u) and nu_B(u)<=nu_A(u)). $
直觉模糊值是
$ L^*=lr(\{ (mu,nu) in lr([0,1])^2 | mu+nu<=1 \}) $
中的元素，其得分与精度分别为
$ s(alpha)=mu_alpha-nu_alpha,quad h(alpha)=mu_alpha+nu_alpha. $
两个值的代数和、代数积依次具有坐标
$ lr((mu_alpha+mu_beta-mu_alpha mu_beta,nu_alpha nu_beta)),quad lr((mu_alpha mu_beta,nu_alpha+nu_beta-nu_alpha nu_beta)). $

图像模糊集 $Q$ 由正、中立、负隶属函数 $sigma_Q,tau_Q,gamma_Q$ 组成，三者非负且和不超过 $1$，其拒斥度为
$ rho_Q(u)=1-sigma_Q(u)-tau_Q(u)-gamma_Q(u). $
包含序要求正度、中立度不减而负度不增；二元并逐点取正度最大以及中立度、负度最小，二元交则反之。图像模糊数是相应的三元组，逐点取值给出图像模糊集与 $U->L^*$ 型函数之间的自然双射；补集交换正度与负度并保持中立度。Wu 评分定义为
$ S_W(alpha)=mu_alpha-nu_alpha,quad H_1(alpha)=mu_alpha+nu_alpha,quad H_2(alpha)=mu_alpha+eta_alpha+nu_alpha, $
Wu 序是三元组 $(S_W,H_1,H_2)$ 的字典序；分量偏序要求 $mu,eta$ 不减而 $nu$ 不增。$(r,s,t)$-截集定义为
$ Q_(r,s,t)=lr(\{ u in U | r<=sigma_Q(u) and s<=tau_Q(u) and gamma_Q(u)<=t \}). $
]

#theorem[模糊对象的结构][
在 Atanassov 序下，$op("AIFS")(U)$ 构成完备格，其最小元与最大元分别为 $(0,1)$ 与 $(1,0)$；并、交以及任意上、下确界均由坐标确界给出，补运算是对合且反向保序的。单位区间值函数 $f:U->lr([0,1])$ 通过 $f$ 与 $1-f$ 嵌入，其像恰好是犹豫度恒为零的集合；$L^*$ 本身也是完备格，且 $op("AIFS")(U)$ 与 $U->L^*$ 自然保序同构。得分在严格包含下严格递增，得分与精度共同决定一个值。$L^*$ 继承 $bb(R)^2$ 的子空间拓扑，因而是 Hausdorff 空间，各坐标、得分与精度均连续；代数和、代数积保持 $L^*$，分别以 $(0,1)$、$(1,0)$ 为单位元，并满足交换律及 De Morgan 对偶。

图像模糊集的并、交及非空族交保持三元和约束；截集随参数收紧而缩小，并与二元交及非空族交相容。直觉模糊集以零中立度嵌入图像模糊集，该嵌入保持补运算并把犹豫度映为拒斥度。Wu 序是有界线性序，$(0,0,1)$ 与 $(1,0,0)$ 分别为最小元和最大元，并细化分量偏序。
]

#proof[
格运算由坐标确界逐点给出，其余嵌入、对应与拓扑结论逐点验证或来自子空间拓扑，代数律由坐标计算得到；截集性质归结为逐点不等式，Wu 序的线性性来自三个评分对图像模糊数的决定性。
]

#definition[弱 Kleene 逻辑][
三值真值集为
$ K_3=lr(\{upright("t"),upright("u"),upright("f")\}), $
其中 $upright("u")$ 表示未定义。否定交换真、假并固定未定义元；弱 Kleene 合取与析取均以未定义元为吸收元，在经典真值上退化为布尔合取、析取。在四值空间 $bb(B)^2$ 中，以 $0,1$ 编码布尔值，并定义
$ op("neg")_4(a,b)=(1-a,b),quad op("and")_4((a,b),(a',b'))=(a a',b b'),quad op("or")_4((a,b),(a',b'))=(a+a'-a a',b b'). $
压缩映射为
$ kappa(a,b)=cases(upright("t") & "若" b=1 and a=1, upright("f") & "若" b=1 and a=0, upright("u") & "若" b=0). $

命题公式由原子变量及否定、合取、析取生成；赋值 $V$ 按结构递归给出真值 $op("val")_V(A)$，该值为真时记 $V models A$，语义推论 $Gamma models A$ 表示每个满足 $Gamma$ 的赋值也满足 $A$。对四值赋值，第一坐标按经典布尔运算递归，第二坐标在否定下不变，而合取、析取都取布尔合取。Petrukhin 自然演绎系统 $Gamma tack.r A$ 含假设、同时嫁接前提的结构切规则、爆炸原则、双重否定规则及各联结词的引入与消去规则，删去结构切规则即得无切系统。理论能推出每个公式则称为不一致，否则称为一致；极大一致集还要求对推导封闭，并满足
$ A or B in Delta => (A and B in Delta) or (A and not B in Delta) or (not A and B in Delta). $
公式集 $Delta$ 的典范赋值在原子 $p$ 属于 $Delta$ 而其否定不属于时取真，在相反情形取假，其余情形取未定义。
]

#theorem[弱 Kleene 逻辑的压缩与完备性][
压缩映射 $kappa$ 是从四值运算到弱 Kleene 运算的满同态；对任意四值赋值，公式的两个布尔坐标经 $kappa$ 压缩后，恰好等于该公式在逐点压缩所得三值赋值下的真值。特别地，常值未定义赋值使每个公式都取未定义值，故不存在由空前提语义推出的公式。该语义具有变量包含性：若 $Gamma$ 可满足且 $Gamma models A$，则 $A$ 中出现的每个变量都出现在 $Gamma$ 的某个公式中。结构切规则在无切系统中可容许，因而两种推导关系等价，推导具有语法紧致性；系统对三值语义可靠且强完备，即
$ Gamma tack.r A arrow.l.r.double Gamma models A. $
因此语义推论具有紧致性；当命题变量集非空时，理论一致当且仅当它可满足，并且三值赋值与极大一致集之间由取真集与取典范赋值给出双射。
]

#proof[
压缩同态与公式级恒等式由结构归纳得到，变量包含性通过改变未在前提中出现的变量赋值证明；结构切规则的可容许性对无切推导归纳证明，而有限推导只使用有限多个前提。对不可推导的结论应用 Zorn–Lindenbaum 扩张，再用极大一致集的典范赋值与真值引理，即得强完备性，其余结论随即成立。
]

== 模态逻辑的语义、对应与完备性

#definition[布尔基、公式与关系语义][
一个分级有限元布尔运算由元数 $k in bb(N)$ 和真值表 $f:lr(\{0,1\}^k)->lr(\{0,1\})$ 组成；否定、合取、析取、真、假组成 De Morgan 基，加入双条件得到扩展基。公式由变量和基运算归纳生成，模态公式再加入可能性算子；在无限变量类型上功能完备与表达完备等价，标准基和扩展基都完备。逐坐标单调性由沿坐标翻转时真值始终同向变化刻画，$bb(F)_2$-仿射性由每次翻转要么全不变、要么全翻转刻画。

关系 Kripke 模型由世界集 $W$、二元关系 $R$ 和原子赋值 $V$ 组成：必然算子解释为对所有 $R$-后继成立，可能性算子解释为存在一个后继成立，满足关系记为 $(R,V),w models phi$。有界态射保持并反射原子赋值并满足可达性的前向条件与后继提升的后向条件，互模拟要求原子一致并在两个方向匹配后继。时态逻辑用 $R$ 及其逆关系解释未来与过去，S5 结构为每个主体配备等价不可区分关系，Scott–Montague 语义把必然算子解释为真值集属于邻域，Veltman 模型含逆向良基主关系和按世界索引的预序，动态拓扑模型以内部、连续映射原像及迭代原像解释内部、下一步和永远算子，无意识框架以状态空间格、投射和向上闭事件解释知识、意识与无意识。路径词解释为关系复合，词的反向对应关系逆。
]

#lemma[不变性、对应与闭包][
有界态射、互模拟、模态子集上的群互模拟以及多模态互模拟保持并反射满足，$n$-互模拟只需模态深度不超过 $n$；图像有限结构模态饱和，饱和性对不相交并封闭，生成子框架和不相交并保持有效性。标准翻译在一阶对应结构上准确刻画满足，超滤扩张中的满足由原模型真值集是否属于超滤刻画；在 S5 框架类中，可能性前缀可约化到深度不超过 $3$。若 $S$ 子公式闭合，任何通过 $S$ 的滤子都保持其中公式的真值，$S$ 有限时商世界数不超过 $2^{abs(S)}$，从而得到最小正规逻辑的有限模型性质。模态原则 T、4、B、D、5 分别精确对应自反、传递、对称、串行和欧几里得关系；路径条件 $alpha$ 的满足等价于 $R^alpha subset.eq R$，文法闭包是扩张的、单调的，在对称文法下幂等，且是包含原关系的最小相应框架，而任何路径条件集合都不能刻画串行性。
]
#proof[
这些结论分别对公式结构归纳：原子情形使用赋值一致，模态情形使用前后条件或后继匹配。滤子结论由最小、最大滤子的构造得到，标准翻译和超滤真值引理分别处理量词和成员关系。词关系的连接、逆向和单调性把文法推导转为包含关系，故闭包的最小性和不动点性质成立；经典对应通过特殊赋值及反例构造完成。
]

证明论以变量、假、蕴含和可带指标的必然算子为原始符号，极大一致集、Lindenbaum 扩张和典范模型是共同工具。

#theorem[标准系统的完备性][
正规系统 $"K"$、$"K4"$、$"S4"$ 分别对有限 Kripke 模型、有限传递模型、有限传递自反模型完备；$"GL"$ 对有限反自反传递树模型完备，$"ILM"$ 对有限逆向良基 Veltman 模型完备，$"DTL"_0$ 对有限动态预序模型完备，而 $"DTL"_1$ 的拓扑可满足性等价于局部有限动态预序 Kripke 可满足性。交互无意识系统对无意识结构强完备，最小经典模态系统对 Scott–Montague 邻域语义典范完备，$"GLP"$ 还具有代入不变、局部演绎定理、有限紧致、各层必然化和语法一致性。
]
#proof[
先用 Lindenbaum 引理把一致集扩张为极大一致集，再定义典范关系和赋值，真值引理由结构归纳得到。有限性分别由子公式滤子、反自反商模型、有限链树展开或有限 Veltman 构造保证；动态情形把有限地平线模型拼成局部有限模型。邻域和无意识情形结合典范布尔代数、事件代数及投射结构，最后以典范模型或反例模型完成两个方向。
]

#corollary[时态逻辑的表性][
对一致正规时态逻辑 $L$，存在 $k in bb(N)$ 使表性公式 $T_k in L$，当且仅当 $L$ 是某个非空有限框架的逻辑。局部表性的正规扩张具有有限模型性质并 Kripke 完备；表性正规扩张可由一个附加公理有限公理化。
]

== 一阶条件逻辑与 σ-模态代数

#definition[条件公式、选择语义与演算 CQ][
设个体变量为 $bb(N)$，每个元数 $n$ 配有可数多个谓词符号 $P_n^i$。公式由原子公式以及否定、实质蕴含、条件联结词和全称量词归纳生成，真、假、析取、合取、双条件与存在量词按通常方式定义，并令
$ □phi := (not phi) > ⊥, quad ◇phi := not(phi > ⊥). $
记 $phi[x:=y]$ 为以 $y$ 同时替换 $x$ 的全部自由出现；称 $y$ 对 $x$ 在 $phi$ 中自由，是指 $x$ 的自由出现均不落在 $forall y$ 的作用域内。

选择框架由世界集 $W$、个体域 $D$、每个世界的局部论域 $D_w subset.eq D$ 以及选择函数 $f(A,w)$ 组成，选择结构再给出解释 $I_n^i(w) subset.eq D^n$。其余联结词按通常的 Tarski 递归解释，关键情形为
$ M,w,g tack.r phi > psi <=> f([phi]^g_M,w) subset.eq [psi]^g_M, $
$ M,w,g tack.r forall x phi <=> forall a in D_w, M,w,g_x^a tack.r phi. $
Stalnaker 框架满足成功性、弱居中性、极限假设、均匀性和唯一性，去掉极限假设所得的类称为弱 Stalnaker 框架。若公式在所有基于框架 $F$ 的选择结构、世界和赋值下均成立，记为 $F tack.r phi$；框架类 $cal(C)$ 的逻辑为
$ op("Log")(cal(C))=lr(\{phi | forall F in cal(C), F tack.r phi\}). $

演算 $"CQ"$ 的经典命题部分由
$phi -> (psi -> phi)$、
$(phi -> (psi -> chi)) -> ((phi -> psi) -> (phi -> chi))$、
$(not phi -> not psi) -> (psi -> phi)$
组成；量词部分由
$(forall x(phi -> psi)) -> ((forall x phi) -> (forall x psi))$、
$phi -> forall x phi$、
$forall y((forall x phi) -> phi[x:=y])$、
$(forall x forall y phi) -> (forall y forall x phi)$
组成，其中第三组要求 $x$ 不自由出现于 $phi$，第四组要求 $y$ 对 $x$ 在 $phi$ 中自由；条件部分为
$(phi > (psi -> chi)) -> ((phi > psi) -> (phi > chi))$、
$phi > phi$、
$(phi > psi) -> (phi -> psi)$、
$(phi and psi) -> (phi > psi)$、
$(phi > psi) or (phi > not psi)$、
$((phi > psi) and (psi > phi)) -> ((phi > chi) -> (psi > chi))$、
$((not phi) > phi) -> (psi > phi)$。
推导规则为肯定前件、全称概括、必然化、右条件单调性以及前件等价替换，所得定理集记为 $op("Thm")("CQ")$。

利用 Cantor 配对和构造子标签可定义公式的单射编码 $c(phi)$，其解码、语法运算与自由性判定均为原始递归的，且严格子公式的码小于母公式的码。因此对公式集 $L$，$L$ 递归可枚举当且仅当
$ C_L=lr(\{c(phi) | phi in L\}) $
作为自然数谓词递归可枚举。
]

#theorem[CQ 的框架对应、可枚举性与不完全性归约][
选择框架验证 $"CQ"$ 的全部定理，当且仅当它是弱 Stalnaker 框架：其中 $phi > phi$ 恰好对应成功性，$(phi > psi) -> (phi -> psi)$ 恰好对应弱居中性，双向条件化模式对应均匀性，条件排中律模式对应唯一性。此外公理识别和推导检验均为原始递归过程，故 $"CQ"$ 的定理码集递归可枚举。

设 $L$ 是递归可枚举的公式集，其有效框架恰为弱 Stalnaker 框架。若弱 Stalnaker 框架类的逻辑不是递归可枚举的，则 $L$ 框架不完全。
]
#proof[
将各条件公理在选择语义下展开即得相应的框架条件，量词公理由包含式局部论域保证，五个推导规则保持框架有效性，从而得到可靠性与精确的框架刻画；原始递归的证明检验器给出定理码的递归枚举。若 $L$ 是某个框架类 $cal(C)$ 的逻辑，则 $cal(C)$ 包含于弱 Stalnaker 框架类且两类框架给出同一逻辑，这会使后者的逻辑递归可枚举。
]

#definition[σ-模态代数、模态 σ-域与模态空间][
σ-模态代数是 σ-Boolean 代数上的正规模态代数，其可能算子对可数并分配：
$ ◇ op("sup")_(n in bb(N)) b_n = op("sup")_(n in bb(N)) ◇ b_n, $
于是必然算子对可数交分配。可测 σ-模态代数还满足无限降链条件：若
$ op("inf")_(n in bb(N)) ◇ op("inf")_(k <= n) b_k != ⊥, $
则 $op("inf")_(n in bb(N)) b_n != ⊥$。模态 σ-理想是封闭于 $◇$ 的 σ-理想；由
$ (◇a) Delta (◇b) <= ◇(a Delta b) $
可知按对称差模去这样的理想所得的商仍是 σ-模态代数。

在 Kripke 框架 $(W,R)$ 上令 $◇_R A = lr(\{w in W | exists v in A, R(w,v)\})$，并以对偶方式定义 $□_R$。模态 σ-域是对 $◇_R$ 封闭的集合 σ-代数，其集合运算给出复 σ-模态代数。模态空间是带有点闭可达关系的 Stone 空间，且 $◇_R$ 把闭开集映为闭开集；σ-模态空间进一步要求
$ ◇_R (overline(union.big_(n in bb(N)) a_n)) = overline(◇_R (union.big_(n in bb(N)) a_n)) $
对闭开集的可数族成立，可测 σ-模态空间还要求 $◇_R$ 把 Baire 零集映为 Baire 零集。
]

#theorem[受限 Jónsson–Tarski 对偶与模态 Loomis–Sikorski 表示][
任意模态代数的超滤子谱，配备通常的超滤子可达关系后，是模态空间。σ-模态代数的对偶空间是 σ-模态空间，反之亦然；可测 σ-模态代数与可测 σ-模态空间之间也有相同的对应。在可测 σ-模态空间中，模态 Baire 零集构成由闭开集生成的模态 Baire σ-域的模态 σ-理想，每个模态 Baire 集模去该理想后等价于唯一的闭开集，所得商 σ-模态代数同构于由闭开集及可达关系组成的复 σ-模态代数。
]
#proof[
一般情形由布尔代数的 Stone 表示及超滤子关系给出。σ-可数分配性在对偶中转化为可数并的闭包与可达算子之间的等式，可测性则对应于 Baire 零集理想对可达算子封闭；闭开代表的存在性来自紧 Hausdorff 分离性质，唯一性来自闭开集在零集理想中的交为空。
]

== 邻域模态逻辑的语义、完备性与积框架

#definition[多模态语法、邻域语义与局部核][
设 $I$ 为模态指标集，$P$ 为命题变元集。公式由 $⊥$、原子、否定、合取及 $□_i$ 归纳生成，其余联结词按通常方式定义。基本公理为 $K_i,T_i,D_i,4_i$，交互公理包括
$ op("sub")_(i_0,i_1,i_2)(phi):=□_(i_0)phi arrow.r (□_(i_1)phi and □_(i_2)phi), quad op("mix")_(i_0,i_1,i_2)(phi):=□_(i_0)phi arrow.r (□_(i_1)□_(i_2)phi and □_(i_2)□_(i_1)phi), $
以及交换公理与 Church–Rosser 公理。正规多模态逻辑包含全部经典重言式与各 $K_i$，并对分离规则、必然化及同时代入封闭；最小的正规闭包给出 $op("K")_I$、公理扩张与融合。

Scott–Montague 邻域框架是 $(W,□)$，其中 $□:cal(P)(W) arrow.r cal(P)(W)$，它等价于局部邻域函数 $N_F(w)=lr(\{X in cal(P)(W) | w in □X\})$。给定赋值 $V$，真集递归定义为 $norm(p)_(F,V)=V(p)$，$norm(⊥)=emptyset$，$norm(phi and psi)=norm(phi) inter norm(psi)$，$norm(not phi)=W without norm(phi)$，$norm(□phi)=□(norm(phi))$，$norm(◇phi)=(□(W without norm(phi)))^c$；点态满足、模型有效与框架有效分别由真集成员关系、全体世界及所有赋值定义。反身、正则、单调与传递分别由 $□X subset.eq X$、$□X inter □Y subset.eq □(X inter Y)$、$X subset.eq Y arrow.r.double.long □X subset.eq □Y$、$□X subset.eq □□X$ 刻画。局部核为 $c_F(w)=inter.big N_F(w)$；框架含核指 $c_F(w) in N_F(w)$，增广框架是单调且含核的框架。滤邻域框架令每个 $tau_i(w)$ 为 $W$ 上的滤子并以真集属于 $tau_i(w)$ 解释 $□_i$；Kripke 框架则以关系 $R_i$ 的全体后继解释 $□_i$。
]

#proposition[公理比较与框架对应][
在 $T_(i_1),T_(i_2)$ 下 $op("mix")_(i_0,i_1,i_2)$ 推出 $op("sub")_(i_0,i_1,i_2)$；在 $4_(i_0)$ 与 $op("sub")_(i_0,i_1,i_2)$ 下反向推出 $op("mix")_(i_0,i_1,i_2)$。对不同变元 $p,q$，一般邻域框架满足
$ F models □p arrow.r p <=> F "反身", quad F models (□p and □q) arrow.r □(p and q) <=> F "正则", $
$ F models □(p and q) arrow.r (□p and □q) <=> F "单调", quad F models □p arrow.r □□p <=> F "传递". $
滤邻域语义中 $T_i,D_i,4_i$ 分别对应每个邻域含其世界、空集不属于邻域族以及邻域的后继集仍为邻域；$op("sub")$ 对应 $tau_(i_0)(w) subset.eq tau_(i_1)(w) inter tau_(i_2)(w)$，$op("mix")$ 对应两个方向的复合邻域条件；Kripke 语义中它们分别对应反身、序列、传递、关系包含以及复合关系包含于 $R_(i_0)$。
]

#theorem[关系表示与有界态射][
把 Kripke 关系 $R_i$ 在世界 $w$ 的后继集换成其主滤子，得到滤邻域框架；该嵌入逐公式保持真集，因而保持框架逻辑，主滤子解释恰好把“对所有后继成立”改写为“后继集属于主滤子”。增广邻域框架与二元关系之间有典范双射，其关系由 $w R_F v <=> v in c_F(w)$ 给出，并在该关系上逐公式保持邻域真集与 Kripke 真集，这是由 $w in □X <=> c_F(w) subset.eq X$ 直接得到的。有限框架和增广框架均核心完备；框架含核时非单调核退化为只含局部核的单点集。Kripke 与滤邻域有界态射均保持满足关系，满射有界态射保持框架逻辑的包含关系，且 Kripke 嵌入把两种有界态射相互对应。
]

单模态经典模态逻辑包含经典重言式，并对分离规则、同时代入及等价置换封闭；局部语法后果 $Gamma tack.r_L phi$ 指存在来自 $Gamma$ 的有限公式表，其合取蕴含 $phi$ 属于 $L$。若 $W_L$ 为极大一致集族，则 $abs(phi)_L=lr(\{Gamma in W_L | phi in Gamma\})$，典范框架满足 $□abs(phi)_L=abs(□phi)_L$，而最小典范框架为
$ □^-_L X=cases(abs(□phi)_L & "若" exists phi, X=abs(phi)_L, emptyset & "否则"). $
对正规多模态逻辑 $Lambda$，典范关系定义为 $Gamma R_i^Lambda Delta <=> forall phi, □_i phi in Gamma arrow.r.double.long phi in Delta$。滤子先按有限公式集 $S$ 中的真值一致关系取商：邻域滤子要求商框架上的必然算子与原真集像相容，Kripke 滤子满足赋值、前向与回溯条件，有限 $S$ 的商至多有 $2^(abs(S))$ 个世界。

#theorem[典范完备性与有限模型性质][
每个一致的经典模态逻辑都可用 Lindenbaum 扩张得到极大一致集；典范模型满足真值引理，故每个一致的典范经典逻辑相对于验证其全部定理的邻域框架类强完备。最小典范框架在逻辑包含 $op("E4"),op("EC"),op("ET")$ 时分别为传递、正则、反身框架；包含 $op("EM")$ 时其补充闭包仍为典范框架；$op("EMC4")$ 证明 $K$，而 $op("EK4")$ 严格包含于 $op("EMC4")$。对一致的正规多模态逻辑，典范 Kripke 模型满足存在引理与真值引理并给出典范完备性；$T_i,D_i$ 与 $op("mix")$ 的全部实例分别保证典范关系反身、序列及满足相应复合包含。借助子公式闭包及 $op("mix")$ 闭包，单模态 $op("T"),op("D")$，以及三模态 $op("K")$、$op("D")⊗op("D")⊗op("D")$、$op("T")⊗op("T")⊗op("T")$ 各自加入 $op("mix")$ 后均具有有限反模型性质：Lindenbaum 引理与极大一致集的存在引理给出典范世界，真值引理由公式结构归纳证明，而滤子中公式真值只依赖有限集合，故商世界有限，滤子基本定理再把反模型压缩为有限反模型。
]

给定两个单模态框架，其双模态积含水平与垂直两个关系：水平只改变第一坐标，垂直只改变第二坐标；全积再加入两个坐标同步移动的乘积关系。邻域版本以相应滤子的直积定义，并得到乘积逻辑 $L_1 ×_n L_2$ 与全积逻辑 $L_1 ×_n^+ L_2$。

#proposition[积框架的逻辑][
邻域积与 Kripke 积同主滤子嵌入相容，积映射保持两类有界态射。两种邻域乘积逻辑均为正规逻辑，并包含相应单模态逻辑的融合。每个全邻域积都验证 $op("mix")$；因子验证 $T$ 或 $D$ 时全积分别保持这些公理，而两个 $T$-因子的全积还验证 $op("sub")$。特别地，
$ (op("T")⊗op("T")⊗op("T"))⊕op("mix") subset.eq op("T")×_n^+op("T"), quad (op("D")⊗op("D")⊗op("D"))⊕op("mix") subset.eq op("D")×_n^+op("D"). $
在 $bb(N)$ 上令每个 $n$ 的邻域为所有包含 $n$ 的余有限集，可得非 Kripke 的 $T$-框架，其自全积非平凡且仍非 Kripke。相反，两个二周期 Kripke 框架均验证 $D$，但其全积及诱导的全邻域积均反驳 $op("sub")$，故 $op("sub")$ 不属于 $op("D")×_n^+op("D")$。
]

== 非经典逻辑的代数、序与关系语义

#definition[模态代数、剩余格与关系代数][
正规模态代数在布尔代数 $B$ 上增加满足
$ □⊤=⊤, quad □(a⊓b)=□a⊓□b $
的必要性算子 $□$，并以 $◇a=(□a^c)^c$ 定义对偶可能性；Heyting 模态代数类似地定义，其 Dunn 扩张要求
$ □(a⊔b)<=□a⊔◇b, quad □a⊓◇b<=◇(a⊓b) $，
Fischer Servi 扩张要求
$ ◇(a⇨b)<=□a⇨◇b, quad (◇a⇨□b)<=□(a⇨b) $。
充足代数带满足
$ op("S")(⊥)=⊤, quad op("S")(a⊔b)=op("S")(a)⊓op("S")(b) $
的反调算子，diversity 代数进一步满足
$ op("S")(a)<=a^c, quad a<=op("S")(op("S")(a)), quad op("S")(a)<=op("S")((op("S")(a))^c) $。
关系框架 $(W,R)$ 在 $cal(P)(W)$ 上给出复代数
$ □_R(Y)=lr(\{w in W | forall v, R(w,v) => v in Y\}) $，
$ ◇_R(Y)=lr(\{w in W | exists v, v in Y and R(w,v)\}) $，
$ op("S")_R(Y)=lr(\{w in W | forall v, v in Y => R(w,v)\}) $，
一般框架是复代数的模态子代数，局部有限性、可调性与滤过如常定义。

交换剩余格是带交换幺半群乘法并满足
$ x*y<=z <=> y<=x⇨z $
的格，其正规演绎滤子是对乘法与交封闭并对截断共轭封闭的上闭集；Nelson 格是强否定 $n(a)=a⇨⊥$ 满足
$ ((a^2⇨b)⊓(n(b)^2⇨n(a)))⇨(a⇨b)=⊤ $
的有界整交换剩余格。

非结合关系代数是在布尔代数上加入关系复合、逆关系与恒等元；herd 是含恒等关系且对逆关系封闭的二元关系布尔子代数，其嵌入按复合满足等式、双条件
$ phi(a)∘phi(b) subset.eq phi(c) <=> a;b<=c $
或仅有单向包含，分别称为强、定性、弱表示。原子结构由原子集、逆运算、亚恒等原子及相容三元组组成。
]

#definition[形式背景、序对偶空间与量子结构][
形式背景由对象集 $A$、属性集 $X$ 及 $I subset.eq A times X$ 组成，对 $r subset.eq A times X$ 置
$ op("low")_r(Y)=lr(\{a in A | forall x, x in Y => r(a,x)\}) $，
$ op("up")_r(B)=lr(\{x in X | forall a, a in B => r(a,x)\}) $；
形式概念是满足 $B=op("low")_I(Y)$ 与 $Y=op("up")_I(B)$ 的二元组 $(B,Y)$，其全体按外延包含构成完备格。框关系 $R_g subset.eq A times X$ 称为相容的，如果其单点下极集均为外延、单点上极集均为内涵，菱形关系 $S_f subset.eq X times A$ 满足相应的交换条件；四个模态算子的外延或内涵分别为 $op("low")_(R_g)(Y)$、$op("up")_(R_g)(B)$、$op("low")_(S_f)(B)$ 与 $op("up")_(S_f)(Y)$。公式由命题变元、布尔运算与 $□_g$、$◇_f$ 生成，语义递归定义对象强迫与属性反驳。

有界分配格 $L$ 的素滤子谱 $op("Spec")(L)$ 以素滤子为点并按包含排序，由 $lr(\{P in op("Spec")(L) | a in P\})$ 及其补集生成拓扑；紧、豪斯多夫、全不连通且序分离的偏序空间称为 Priestley 空间，若每个既开又闭集的下闭包仍既开又闭则称为 Esakia 空间，其既开又闭上集构成 Heyting 代数。满足
$ (a⇨b)⊔(b⇨a)=⊤ $
的 Heyting 代数称为 Gödel 代数。

正交格是带反序对合补运算 $x^c$ 的有界格，满足 $x⊓x^c=⊥$ 与 $x⊔x^c=⊤$，若还满足 Husimi 律
$ x<=y => y=x⊔(y⊓x^c) $
则称为正交模格；相容性由 $x=(x⊓y)⊔(x⊓y^c)$ 定义，正交集的双正交闭集构成完备正交格。单子正交格另带量词 $∃$，满足
$ ∃⊥=⊥, quad x<=∃x, quad ∃(x⊔y)=∃x⊔∃y, quad ∃(∃x)=∃x, quad ∃(∃x)^c=(∃x)^c $，
并定义 $∀x=(∃(x^c))^c$；在完备格值函数空间 $T -> L$ 上，$R$ 诱导时态算子 $P,F,H,G$，分别沿前驱、后继取上确界与下确界。
]

#lemma[伴随、分配与正规性][
在丰富概念格上，$□_g$ 与 $◆_g$ 分别保持顶元交与底元并且 $◆_g tack.r □_g$，对偶地 $◇_f$ 与 $■_f$ 分别保持底元并与顶元交且 $◇_f tack.r ■_f$。充足算子与模态算子由 $□a=op("S")(a^c)$ 相互转换；正交模律、Sasaki 伴随与相容性对称性彼此等价，单子量词满足 $∃ tack.r ∀$，时态算子满足 $P tack.r G$ 与 $F tack.r H$。
]

#theorem[表示、对偶与可靠性][
（1）每个正规模态代数经 Stone 映射单射嵌入超滤子框架的复代数，并同构于其典范一般框架；充足代数与 diversity 代数有离散 Stone 表示。

（2）有界分配格与紧 Priestley 空间、Heyting 代数与紧 Esakia 空间分别对偶；有限 Heyting 代数与有限偏序、有限 Gödel 代数与有限森林偏序对偶。

（3）基本正规非分配模态逻辑的可导相继式，在任意丰富形式背景中均解释为概念格不等式，对象强迫与属性反驳即外延与内涵的成员关系。

（4）Kripke 真集与复代数求值一致，任意滤过保持真值；对偶模态代数局部有限当且仅当框架可调。公式
$ ◇^k□^l p -> □^m◇^n p $
有效当且仅当框架具有相应的 $(k,l,m,n)$-合流性；Löb 公式
$ □(□p -> p) -> □p $
有效当且仅当可达关系传递且逆关系良基。

（5）原子结构满足 Peirce 条件当且仅当其复代数满足非结合关系代数公理；有限定性可表示代数的表示基不超过 $3 abs(op("At")(A))^3$。

（6）交换剩余格的同余与正规演绎滤子同构，其 Dedekind–MacNeille 完备化为交换含幺 quantale；Nelson 格可由 Heyting 代数与布尔滤子的扭结构表示。

（7）单子正交框架的双正交闭集构成完备单子正交格，量子单子代数的闭元构成正交模格；双向序列时间框架诱导的四个时态算子组成动态代数。
]

#proof[
素滤子分离定理给出超滤子框架与素滤子谱，逐点计算给出相应表示；极集与相容性保证概念格上的模态算子良定义，伴随关系给出相继式可靠性；滤子扩张、关系复合与子公式归纳分别给出框架对应、滤过真值和有限商，原子分解与完备化给出关系代数和子结构逻辑的表示。
]

#corollary[分离与边界情形][
五元菱形背景 $M_3$ 给出非分配概念格并使分配律不可导，六元苯环 $O_6$ 不满足正交模律且相容性不对称。三元链是非布尔的 Gödel 代数；整数后继框架给出非平凡动态代数，删去双向序列性则可能破坏其条件。
]

== 非经典逻辑及其代数语义

固定命题变量集 $P$。公式由原子变量以及合取、析取、蕴涵、否定递归生成，不设原始假常量；复杂度、变量集、前导否定数及去否定核均按语法递归定义，每个公式至少含一个变量且变量集有限。变量重命名和一致代换逐连接词作用，代换的复合满足结合律。双蕴涵缩写为 $phi arrow.l.r.double psi := (phi -> psi) and (psi -> phi)$。

#definition[Fidel 结构与赋值][
设 $A$ 为广义 Heyting 代数，即带顶元并具有蕴涵运算 $⇨$ 的格，满足
$ c <= (a ⇨ b) arrow.l.r.double c ⊓ a <= b $。
$A$ 上的 Fidel 结构 $S$ 为每个 $a in A$ 指定非空集合 $N_S(a)$，使得 $y in N_S(a)$ 时有 $a ⊔ y=⊤$，并且存在 $z in N_S(y)$ 满足 $z<=a$。赋值 $v$ 递归保持 $⊓$、$⊔$ 与 $⇨$，且满足
$ v(not phi) in N_S(v(phi)), quad v(not not phi) <= v(phi) $。
称 $v$ 满足理论 $Gamma$，若对每个 $psi in Gamma$ 均有 $v(psi)=⊤$。
]

饱和结构取 $N(a)=lr(\{ b in A | a ⊔ b=⊤ \})$，布尔代数上的标准结构取 $N(a)=lr(\{a^c\})$，三值饱和结构记为 $cal(M)_3$；任意原子赋值均可递归延拓为 Fidel 赋值。称 $A$ 预线性，若对所有 $a,b$ 有 $(b ⇨ a) ⊔ (a ⇨ b)=⊤$；称 $A$ 为 $n$-链有界，若任意序列 $a_0,dots,a_n$ 都满足
$ (a_0 ⇨ a_1) ⊔ ⋯ ⊔ (a_(n-1) ⇨ a_n)=⊤ $。
线性有界 Heyting 格必为预线性的，$k+1$ 元链在 $k<n$ 时为 $n$-链有界。

由公理模式 (A1)–(A10) 及分离规则得到 $C_omega$；对 $n>=1$，令 $C_(omega,n)$ 添入所有
$ G_n(g)=(g_0 -> g_1) or ⋯ or (g_(n-1) -> g_n) $，
并令 $C_(omega,infinity)$ 添入所有 $(beta -> alpha) or (alpha -> beta)$，相应语义分别在任意 Fidel 结构、$n$-链有界结构及预线性结构中取值。记 $L$ 为上述三个系统之一，则三者均有推导的传递性、理论扩张的单调性以及一致代换和变量重命名不变性，并满足演绎定理
$ Gamma union lr(\{phi\}) tack.r_L psi arrow.l.r.double Gamma tack.r_L (phi -> psi) $，
且每个推导只使用理论中的有限多个假设。

#theorem[Fidel 语义的强完备性][
对三个系统及其相应语义均有
$ Gamma tack.r_L phi arrow.l.r.double Gamma models_L phi $。
因此 $C_omega$、$C_(omega,n)$ 与 $C_(omega,infinity)$ 分别相对任意 Fidel 结构、$n$-链有界 Fidel 结构和预线性 Fidel 结构强可靠且强完备。
]
#proof[
可靠性由对推导作归纳得到。完备性以可证双蕴涵为等价关系构造公式的 Lindenbaum 商，并按可证蕴涵排序而得到典范广义 Heyting 代数，其否定集由所有 $lr([not beta])_Gamma$ 组成，其中 $lr([beta])_Gamma=lr([phi])_Gamma$。典范赋值将 $phi$ 送到 $lr([phi])_Gamma$ 并满足 $Gamma$；加入 $G_n$ 或预线性模式分别使商代数成为 $n$-链有界或预线性的。商中顶元恰对应可证公式，故典范模型给出完备性。
]

三值饱和结构给出非爆炸性的具体见证：对不同变量 $p,q$，取 $v(p)=⊤$、$v(not p)=⊤$、$v(q)=⊥$ 即有 $lr(\{p,not p\}) not models q$；而取 $v(p)=1$、$v(not p)=2$、$v(q)=0$ 可反驳 $(not p and p) -> q$。由于 $cal(M)_3$ 在 $n>=3$ 时为 $n$-链有界且总是预线性的，这些反例适用于全部三个系统。

UP 代数是带二元运算 $·$ 和常元 $0$ 的代数，满足
$ (y · z) · ((x · y) · (x · z))=0, quad 0 · x=x, quad x · 0=0, quad (x · y=0 and y · x=0) => x=y $，
由此可得 $x · x=0$ 以及一系列吸收、插入和复合恒等式；关系 $x<=y$ 当且仅当 $x · y=0$ 给出以 $0$ 为最大元的偏序。子代数是含 $0$ 且对运算封闭的子集；理想 $B$ 含 $0$，并满足由 $x · (y · z) in B$ 与 $y in B$ 推出 $x · z in B$。

#theorem[UP 代数的理想、同态与商][
UP 理想按包含关系构成完备格，交由集合交给出；每个理想都是子代数，生成的理想是所有包含生成元的理想之交。对理想 $B$，关系
$ x tilde.eq_B y arrow.l.r.double x · y in B and y · x in B $
是同余，其零类恰为 $B$，故商代数 $A/tilde.eq_B$ 继承 UP 代数结构。保运算的同态自动保持 $0$ 和诱导偏序；子代数及理想在逆像下封闭，满同态下含核的理想之像仍为理想。同态为单射当且仅当其核为 $lr(\{0\})$，而典范商映射为满射且核为 $B$。
]
#proof[
由 $x · x=0$ 和理想条件可推出理想对运算封闭；理想的两侧吸收性质保证 $tilde.eq_B$ 对运算相容，零类刻画直接由关系定义给出。其余结论由逐点验证得到。
]

称公式集对一致代换封闭，若代换不改变其成员资格；称其具有变量共享性质，若 $phi -> psi$ 属于该集合时 $op("Var")(phi) inter op("Var")(psi)$ 非空。同时满足这两条者称为原始相关逻辑，再对分离规则和合取引入封闭者称为相关逻辑；至少含两个变量时经典重言式集合不具变量共享性质。令 $"BM"$ 由公理 (A1)–(A8) 和规则 (R1)–(R4) 生成，$"B"$ 再加入双重否定消去及反三段论规则；逻辑矩阵由载体上的合取、析取、否定、蕴涵运算及指定元集合组成，$"BM"$-矩阵和 $"B"$-矩阵分别验证相应公理与规则。

#theorem[相关逻辑的矩阵语义与严格层级][
$"BM"$ 与 $"B"$ 的定理分别在所有 $"BM"$-矩阵和 $"B"$-矩阵中有效，且均对经典二值语义可靠。对非平凡有界分配格上的序决定矩阵，$"BM"$-矩阵条件等价于否定同时反转二元交与二元并；$"B"$-矩阵条件等价于否定为保序反转的对合。有限的三链矩阵、四元 De Morgan 菱形矩阵和五链矩阵给出严格包含
$ "BM"(P) subset "B"(P) subset "CL"(P) $，
其中第一处严格性只要求 $P$ 非空，第二处要求 $P$ 至少含两个变量。特别地，$"BM"$ 不证明 $not not p -> p$，$"B"$ 不证明 $p or not p$。
]
#proof[
矩阵可靠性由对 Hilbert 推导归纳得到；对序决定矩阵逐项验证公理便得到否定运算的 De Morgan 条件及对合条件。三链矩阵分离双重否定消去，四元与五元矩阵反驳若干经典重言式，从而给出两处严格性。
]

== 模计数 Frege 系统与代数证明系统

#definition[模计数公式与有界深度 Frege 系统][
设 $p$ 为正整数，$sigma$ 为命题变量集。公式由常量、变量、否定、合取、析取及任意有限元连接词 $op("MOD")_(p,i)$ 生成；赋值使 $op("MOD")_(p,i)(phi_1,dots,phi_m)$ 为真，恰当且仅当其中为真的子公式个数模 $p$ 同余于 $i$。公式规模是常量、变量和连接词出现次数的总和；交替深度以常量和变量的深度为 $0$，否定与模计数连接词各增加一层，并将连续的同类合取或析取视为一个块。

Frege 演算由有限多个语义可靠的 De Morgan 模式规则组成；加入模计数公理
$ op("MOD")_(p,0)(emptyset) $、
$ not op("MOD")_(p,i)(emptyset) $（其中 $i != 0$），以及
$ op("MOD")_(p,i)(Gamma,psi) arrow.l.r.double ((op("MOD")_(p,i)(Gamma) and not psi) or (op("MOD")_(p,i-1)(Gamma) and psi)) $，
便得到 $F(op("MOD")_p)$；其深度 $ell$ 的片段 $F_ell(op("MOD")_p)$ 只允许每行公式的交替深度不超过 $ell$，推导规模为各行语法规模之和。

对系数在 $bb(Z)/p bb(Z)$ 中的多项式 $f$，将每个非零单项式译成变量合取并按其系数的标准代表值重复，再置于 $op("MOD")_(p,0)$ 下，记所得公式为 $Phi_p(f)$；其深度至多为 $2$，且在布尔赋值下为真恰当且仅当 $f$ 在相应的 $0$–$1$ 赋值处取值为零。

以 $x_(i,j)$ 表示第 $i$ 只鸽子进入第 $j$ 个洞，命题鸽巢公式为
$ op("PHP")_n = (or.big_(i=1)^(n+1) and.big_(j=1)^n not x_(i,j)) or (or.big_(i_1=1)^n or.big_(i_2=i_1+1)^(n+1) or.big_(j=1)^n (x_(i_1,j) and x_(i_2,j))) or (or.big_(i=1)^(n+1) or.big_(j_1=1)^n or.big_(j_2=j_1+1)^n (x_(i,j_1) and x_(i,j_2))) $；
它及其 De Morgan 否定的深度均至多为 $3$，前者是重言式，后者是其精确的布尔否定。
]

#definition[Nullstellensatz 反驳、设计与多项式鸽巢系统][
设 $R$ 为交换环，$cal(F)$ 为变量集 $sigma$ 上的有限多项式系统；赋值 $a:sigma -> R$ 是其解，若每个 $f in cal(F)$ 均满足 $f(a)=0$。布尔公理为 $X_x^2-X_x$，在素数域 $bb(F)_p$ 上还可使用域公理 $X_x^p-X_x$。Nullstellensatz 反驳由余因子 $h_f$ 组成，满足
$ sum_(f in cal(F)) h_f f = 1 $，
其次数为 $op("max")_(f in cal(F)) op("deg")(h_f f)$。

次数 $d$ 的设计是定义在次数不超过 $d$ 的多项式所成 $R$-模上的线性泛函 $omega$，满足 $omega(1)=1$，并且当 $f in cal(F)$、$op("deg")(f g)<=d$ 时有 $omega(f g)=0$。冲突对由 $g_1,g_2$ 组成，其中 $g_1,g_2,g_1g_2$ 的次数均不超过 $d$，但
$ omega(g_1)omega(g_2) != omega(g_1g_2) $。一个 $(d,e,gamma)$-伪解是非空有限设计集 $Omega$，使每个高度至多 $e$、输出多项式对的决策树都在至少 $gamma$ 比例的 $omega in Omega$ 上输出非冲突对。

再以 $x_(i,j)$（$1<=i<=n+1$、$1<=j<=n$）为变量。多项式鸽巢系统 $cal(P)_n$ 由碰撞式 $x_(i_1,j)x_(i_2,j)$、$x_(i,j_1)x_(i,j_2)$、总数式 $1-sum_j x_(i,j)$ 以及全部布尔公理组成；布尔公理可由其余条件表示，因为
$ x_(i,j)^2-x_(i,j) = -sum_(k != j) x_(i,j)x_(i,k)-x_(i,j)(1-sum_(k=1)^n x_(i,k)) $。
部分单射 $rho$ 将一部分鸽子单射地指定到洞；限制代入把指定变量置为 $1$，把涉及已指定鸽子或已占用洞的其余变量置为 $0$，所得限制系统记为 $(cal(P)_n)^rho$，并令 $n_rho$ 为未占用洞数。
]

#theorem[设计对偶与 Razborov–Buss 定理][
在非平凡交换环上，Nullstellensatz 反驳蕴含系统不可解，而次数 $d$ 的设计排除次数至多 $d$ 的 Nullstellensatz 反驳；若系统不可解、$d>=1$ 且其中每个多项式的次数至多为 $d$，则每个次数 $d$ 的设计都有冲突对。

系统 $cal(P)_n$ 的每个多项式次数至多为 $2$，且在非平凡交换环上不可解；限制系统的每个元素或为 $0$，或由剩余系统 $cal(P)_(n_rho)$ 中的多项式经自然变量嵌入得到。对任意交换环 $R$、任意 $n>=1$ 及满足 $2d<=n+1$ 的 $d$，系统 $cal(P)_n$ 存在次数 $d$ 的设计，特别地存在次数 $floor(n/2)$ 的设计；若 $n_rho>=1$ 且 $2d<=n_rho+1$，则限制系统 $(cal(P)_n)^rho$ 也存在次数 $d$ 的设计。因此在非平凡交换环上，$cal(P)_n$ 不存在次数至多 $floor(n/2)$ 的 Nullstellensatz 反驳。
]

#proof[
将 Nullstellensatz 恒等式作用于设计即可得到弱对偶。若设计没有冲突对，则它在相应次数范围内保持乘法；取 $a(x)=omega(x)$，便得到 $f(a)=omega(f)=0$，与不可解性矛盾。鸽巢设计定理利用上述布尔公理恒等式并对部分单射限制作归纳，剩余系统上的设计可通过自由变量嵌入转移。
]

#theorem[鸽巢原则的深度七互导与深度五下界][
设 $p$ 为素数，并令 $Phi_p(cal(P)_n)$ 为多项式鸽巢系统在 $bb(F)_p$ 上的全部深度至多 $2$ 的命题编码。在标准 De Morgan Frege 演算中，可以从 $Phi_p(cal(P)_n)$ 推出 $not op("PHP")_n$，深度至多为 $7$，推导规模至多
$ 100(p+2)^2(n+2)^6 $；
反之，可以从假设 $not op("PHP")_n$ 推出 $Phi_p(cal(P)_n)$ 中的每个公式，深度仍至多为 $7$，规模至多
$ 100(p+2)^2(n+2)^8 $。

另一方面，对任意由有限多个可靠 De Morgan 模式规则组成的 Frege 演算以及任意 $ell<=5$，都不存在从 $Phi_p(cal(P)_n)$ 到 $not op("PHP")_n$ 的 $F_ell(op("MOD")_p)$ 推导。
]

#proof[
两个方向分别使用多项式方程的深度二编码、有限合取与析取组合子、分情况规则及模计数公理，恢复总数条件和两类碰撞条件；规模界由各组合子的多项式预算相加得到。深度五下界由鸽巢系统的设计性质及相应伪解论证给出，该论证排除了低深度推导所需的模计数分离。
]

== 重写、反驳与有界深度证明系统

#definition[重写与反驳系统][设 $alpha$ 为集合，$r subset.eq alpha times alpha$ 为一步约化，$r^*$ 为其自反传递闭包；无 $r$-后继的元素称为正规形，有共同 $r^*$-后继的元素称为可汇合。半合流与合流分别处理一步—多步、多步—多步分支；由 $r$ 生成的等价关系称为转换关系，其元素均可汇合称为 Church–Rosser 性质，反向关系良基称为终止。又设 $J$ 为判断集合，有限规则由有限个前提和一个结论组成。对可证性谓词 $P$，若结论可证蕴含至少一个前提可证，则称规则析取可逆；若所有前提均不可证蕴含结论不可证，则称规则保持不可证性。由拒绝公理 $cal(A)$ 与规则 $cal(R)$ 归纳生成的闭包称为反驳闭包；卢卡西维茨正确性要求每个可反驳判断均不可证，完备性要求每个不可证判断均可反驳，二者同时成立称为适足。]

#theorem[重写判据][条带引理表明半合流推出合流，因而半合流、合流与 Church–Rosser 性质彼此等价。终止关系中每个元素均达到正规形，终止与局部合流由纽曼引理推出合流，故正规形唯一；菱形性质与确定性均推出合流。若 $q$ 合流，且 $phi:alpha -> beta$、$psi:beta -> alpha$ 满足
$ r(a,b) => q^*(phi(a),phi(b)), quad q^*(u,v) => r^*(psi(u),psi(v)), quad r^*(x,psi(phi(x))) $
则 $r$ 合流。]

#proof[条带引理由对多步约化长度归纳得到，终止部分使用反向良基归纳；菱形性质逐步封闭两个分支，确定性则使分支在第一步即重合；投影情形先在合流目标中汇合再用 $psi$ 回译。正确性由反驳树归纳得到，规则定位则沿反驳树追踪首次破坏不可证性的节点；紧致性来自有限推导只使用有限多个假设，极大一致扩张与典范赋值给出真值引理与强完备性；各演算间的等价由相互翻译得到，对 $"S5"$ 则取极大不可证超相继式以构造反模型；编码结论由对公式结构的归纳得到，最后将推导树按后序展平为行证明并控制整体长度。]

经典命题公式由原子、$bot$ 和蕴涵组成，Hilbert 演算由假设、组合子公理、经典双重否定公理及分离规则生成；一致理论不能推出 $bot$，极大一致理论则是一致的且不能再一致地加入任何公式。模态公式再加入 $square$ 与 $diamond$，在 $"S5"$ 普适模型中 $square phi$ 在所有世界为真、$diamond phi$ 在某个世界为真，超相继式有效是指对每个普适模型至少有一个分量在所有世界成立。

#theorem[反驳与完备性判据][析取可逆规则构造性地保持不可证性，在经典逻辑中二者等价。若 $cal(A)$ 中判断均不可由 $P$ 证明，且 $cal(R)$ 中规则保持不可证性，则该反驳系统对 $P$ 正确；适足性等价于反驳闭包与不可证判断的外延相同。若系统对 $P$ 正确而对扩张 $P_1$ 不正确，则存在 $P_1$ 可证而 $P$ 不可证的判断；若拒绝公理仍均不可由 $P_1$ 证明，则失败可定位到一条规则，其前提均可反驳且不可由 $P_1$ 证明，而结论可由 $P_1$ 证明。又每个一致理论可扩张为极大一致理论，后者诱导满足真值引理的典范赋值，故一致性等价于可满足性，且
$ Gamma tack.r_(frak(H)) phi arrow.l.r.double Gamma models phi $
成立；$"LK"$、无切 $"LK"$、$"G3"$、Hilbert 可证性与布尔语义有效性对单后件相继式五者等价。Restall 的 $"S5"$ 超相继式演算可靠且无切完备。]

德摩根公式由常量、变量、否定、合取和析取构成，深度 $3/2$ 公式是 $Sigma$ 深度一或 $Pi$ 深度一公式。公式采用四比特前缀波兰码：常量、否定、合取、析取和变量分别以 $"0000"$、$"0001"$、$"0010"$、$"0011"$、$"0100"$ 和 $"0101"$ 开头，变量标签后接自定界的规范二进制码。显式 $"LK"$ 推导树包含公理、结构规则、命题规则和切规则，$"LK"_(3/2)$ 只允许深度 $3/2$ 的切公式。行证明逐行记录相继式、规则码、辅助公式和先行行号，$V_(3/2)$ 检查每行规则及末行目标；证明检验器是多项式时间布尔函数，它接受的公式恰为重言式。

#theorem[编码正确性与二次模拟][公式解码是编码的左逆，编码单射且码长关于公式规模线性；良构性识别、深度分类、求值、变量提取、布尔列表相等检验及析取拆分均可在多项式时间内完成。显式无切 $"LK"$ 对全部德摩根公式语义可靠且完备；真值表检验器枚举全部赋值，因而是证明检验器。对每棵切公式属于深度 $3/2$ 的推导树及其前提证明，$V_(3/2)$ 可生成行证明；若 $S$ 是树中公式编码总长度与各前提证明长度之和，则所得证明长度不超过
$ 256 S^2 + 98 S $
故 $V_(3/2)$ 是 Cook–Reckhow 证明检验器；它接受 $x_0 or not x_0$ 的证明并拒绝 $x_0$。]

== 基础扩张、蕴涵代数、匹配逻辑与证明演算

#definition[原子基础与 Beth 语义][
设 $A$ 为基本命题集合。原子规则由有限个前提和一个结论组成，原子前提另含有限个被解除的假设。给定规则集 $S$，$Gamma tack.r_S p$ 表示从开放假设 $Gamma$ 仅用 $S$ 中规则得到 $p$ 的推导；若 $emptyset tack.r_S bot$ 不成立，则称 $S$ 相对 $bot$ 一致。对偏序 $W$，谓词 $P$ 的 Beth 闭包在 $w$ 成立，是指每条经过 $w$ 的极大链都与 $P$ 相交；赋值 $V$ 称为 Beth 赋值，若只要“$p$ 在 $V(u)$ 中”的闭包在 $w$ 成立就有 $p in V(w)$；若 $w <= w'$ 且 $p in V(w)$ 总推出 $p in V(w')$，则称为 Kripke 赋值。可导性对上下文和规则集单调、满足切规则并具有有限紧致性。
]

#theorem[极大一致扩张与 Beth–Kripke 比较][
包含链的并仍一致，故每个一致基础可扩张为极大一致基础 $M$；对每个 $p$，或者 $emptyset tack.r_M p$，或者 $lr(\{p\}) tack.r_M bot$。极大链的并一致，且其中任一有限规则集已包含于某个成员；凡包含于该并的一致基础均被链中某成员包含。若 $v <= w$，含 $w$ 的极大链可扩张为含 $v$ 的极大链，并在所有 $z >= w$ 处保持原链。若 $W$ 的主下集均为链，则 Beth 赋值必为 Kripke 赋值。
]
链并的一致性由推导的有限性得到，佐恩引理给出极大扩张；向下线性与链尾扩张保证 Beth 条件沿每条可能分支均被满足。

#definition[蕴涵结构、分离子与 Krivine 结构][
设 $A$ 为完备格，运算 $a -> b$ 对第一变元反变、第二变元协变，并在第二变元保持任意下确界；应用积为 $op("app")(a,b) := op("inf") lr(\{ c in A | a <= (b -> c) \})$。组合子 $K_A,S_A,C_A,I_A$ 由相应的下确界给出；分离子是含 $K_A,S_A$ 且对应用封闭的上闭集，含 $C_A$ 时称为经典分离子。抽象 Krivine 结构由项、栈、压栈、形式应用、组合子、延续项、拟证明及项—栈极集组成，其假值为按反包含排序的栈集，正交元由与其中每个栈成极对的项组成。
]

#theorem[蕴涵三价体与 Krivine 实现][
固定分离子 $S$，对 $a,b : X -> A$ 令 $a <=_S b <=> op("inf")_(x in X) (a(x) -> b(x)) in S$；其反对称化商是 Heyting 代数，$S$ 经典时是布尔代数。重指标化 $f^*$ 以 $exists_f$、$forall_f$ 为左、右伴随并满足 Beck–Chevalley 等式，恒等映射的等价类给出泛谓词，由此得到集合基三价体。每个抽象 Krivine 结构都产生经典蕴涵代数及相应的 Heyting 值、布尔值三价体；反之每个经典蕴涵代数可实现为抽象 Krivine 结构，其纤维商及三价体与原代数所诱导者自然同构。
]
分离子的上闭性与应用封闭性使运算下降到商；Krivine 实现取项和栈均为 $A$，压栈为蕴涵、形式应用为应用积。

#definition[匹配模式、替换与集合语义][
固定符号集 $Sigma$ 和变量集 $V$。模式由变量、符号、$bot$、否定、蕴涵、合取、析取、二元应用及两种量词生成；固定定义性符号 $d$，令 $phi arrow.l.r.double psi := (phi -> psi) and (psi -> phi)$，$ceil(phi) := op("app")(d,phi)$，$floor(phi) := not ceil(not phi)$，其中 $floor(phi arrow.l.r.double psi)$ 表示定义相等，$ceil(x and phi)$ 表示成员关系。解释 $cal(M)$ 由非空载体 $M$、符号解释和非确定性应用 $op("app")_cal(M)(a,b) subset.eq M$ 组成，并令 $op("setapp")_cal(M)(A,B) := union.big_(a in A) union.big_(b in B) op("app")_cal(M)(a,b)$；求值把变量解释为单点集、$bot$ 解释为空集，联结词取补、并、交，量词取所有单点更新下求值的交、并。
]

以 $v$ 为枢轴的预解式为 $R_v(C_1,C_2) = (C_1 without lr(\{(v,1)\})) union (C_2 without lr(\{(v,0)\}))$；子句集 $G$ 的边界 $op("bd")G$ 由恰在一个子句中出现的变量组成。

#theorem[匹配逻辑、命题分辨率与相继式演算][
任意模式合同在单孔上下文填入及子模式替换下保持，模式求值只依赖自由变量上的赋值；对定义性解释，定义性、全性、定义相等及成员模式取 $M$ 当且仅当相应条件成立，命题、一阶、传播、框架及定义性公理和规则均可靠。变量类型有限时，合取范式存在分辨率反驳当且仅当不可满足；若每个不可满足子句集至少含 $2m_0$ 个子句，且每个满足 $m_0 <= abs(G) < 2m_0$ 的子句集均有 $abs(op("bd")G) >= W$，则每个反驳的宽度至少为 $W$。结构自由的 $"G3"$ 中弱化、一般恒等规则、右蕴涵可逆性及切规则均可容许，且与 $"LK"$、$"LI"$、$"LM"$ 可证性相同；可证相继式有公共变量上的无切插值。乘法经典演算 $"CLp"$ 中切规则同样可容许，故加入切规则不增加可证相继式。
]
替换与自由变量重合性质由结构归纳得到，有限变量情形中的归纳给出分辨率完备性；相继式部分对切公式及两个前提推导作嵌套结构归纳，插值由相继式分割归纳得到。

== 项的复杂度与关系项逻辑的代数层级

#definition[元数分次的一阶项][
设 $F$ 为函数符号类型，$a:F -> bb(N)$ 给出各符号的元数。诱导的代数语言在每个 $n$ 处以 $lr(\{ f in F | a(f)=n \})$ 为 $n$ 元函数符号，且不含关系符号。固定变量类型 $V$，记开项类型为 $cal(T)(F,a,V)$，基项类型为 $cal(T)_g(F,a)=cal(T)(F,a,emptyset)$。

对项 $t$ 定义深度 $d(t)$、大小 $s(t)$ 和变量支撑 $v(t)$。变量及零元项的深度为 $0$，其余函数项的深度是其各直接子项深度加 $1$ 后的最大值；变量的大小为 $1$，函数项的大小为 $1$ 加上各直接子项大小之和；变量的支撑是其单点集，函数项的支撑是各直接子项支撑的并。子项关系定义为直接子项关系的自反传递闭包。
]

#lemma[项的结构不变量][
对任意项 $t$ 都有 $d(t)<s(t)$。变量重命名保持深度与大小，并把变量支撑映为其像。项 $t$ 为闭项，当且仅当 $v(t)=emptyset$，也当且仅当它由某个基项沿空变量类型的唯一映射重命名得到。若同时代入 $sigma$ 对 $v(t)$ 中每个变量所赋的项深度均不超过 $D$，则
$ d(sigma(t)) <= D+d(t) $。
当变量相等性可判定时，$v(t)$ 与项的有限变量支撑一致。
]

#theorem[有界基项的枚举与计数][
设 $F$ 有限，并令
$ A=op("max")_(f in F) a(f) $，
其中空集上的最大值取 $0$。递归定义 $cal(T)_0$ 为所有零元符号构成的基项集合；$cal(T)_(d+1)$ 由所有函数符号作用于 $cal(T)_d$ 中元素组成的元组所得的基项构成。再令
$ cal(U)_n=lr(\{ t in cal(T)_n | s(t)<=n \}) $。
则 $cal(T)_d$ 与 $cal(U)_n$ 均为有限集，且
$ t in cal(T)_d <=> d(t)<=d $，
$ t in cal(U)_n <=> s(t)<=n $。
此外有初等计数界
$ abs(cal(T)_d) <= (1+abs(F))^((2+A)^d) $。
]
#proof[
对深度作归纳，并利用函数项按根符号及参数元组的唯一分解，可得两个成员刻画；大小有界项的深度也由 $d(t)<s(t)$ 得到控制。计数时统一估计根符号和至多 $A$ 个子项的选择，并以 $1+abs(F)$ 覆盖零元分支，即得所述闭式上界。
]

#definition[关系型 Leibniz–Cayley 代数][
设载体 $A$ 带有乘法 $b · c$、补运算 $C$、空项 $0$ 及二元关系 $R$。称其为关系型 Leibniz–Cayley 代数，如果乘法交换且结合，并且对任意 $b,c$ 有
$ R(b · c,0) => R(c,0) $，
$ b · c=b <=> C(c) · C(b)=C(c) $，
$ b · C(c)=b <=> c · C(b)=c $。
这里 $R$ 解释项的居留；取 $R(x,y)$ 为 $x!=y$ 时，得到通常的 Leibniz–Cayley 代数。
]

关系型公理推出左因子居留 $R(b · c,0) => R(b,0)$ 以及乘积居留的对称性。肯定命题 $b · c=b$ 与否定命题 $b · C(c)=b$ 在主项居留时均满足差等律；肯定命题还满足
$ b · c=b and b · d=b => b · (c · d)=b $，
而居留关系沿包含单调。通常的 Leibniz–Cayley 代数中，空项吸收一切项，$C(0)$ 是单位元：
$ b · 0=0=0 · b $，
$ b · C(0)=b=C(0) · b $。
其三段论演算包括
$ b · c=b and c · d=c => b · d=b $，
$ b · c=b and c · C(d)=c => b · C(d)=b $，
$ a · b!=0 and b · c=b => a · c!=0 $，
$ a · b!=0 and b · C(c)=b => a · C(c)!=0 $。
在主项非空时，还可推出 Darapti 与 Felapton：
$ b · a=b and b · c=b and b!=0 => a · c!=0 $，
$ b · a=b and b · C(c)=b and b!=0 => a · C(c)!=0 $。

#definition[布尔二元关系与八种范畴关系][
设 $B$ 为布尔代数，$C$ 为补运算。称 $b,c$ 相交、穷尽或排斥，分别指
$ b and c!=⊥ $、
$ b or c=⊤ $、
$ b or c!=⊤ $。
四种经典范畴关系定义为
$ I(b,c)<=>b and c!=⊥ $，
$ E(b,c)<=>b and c=⊥ $，
$ O(b,c)<=>b and C(c)!=⊥ $，
$ A(b,c)<=>b and C(c)=⊥ $。
其四种倒置关系记为
$ O_1(b,c)<=>C(b) and c!=⊥ $，
$ A_1(b,c)<=>C(b) and c=⊥ $，
$ I_1(b,c)<=>C(b) and C(c)!=⊥ $，
$ E_1(b,c)<=>C(b) and C(c)=⊥ $。
]

#proposition[八关系的正规形与布尔桥接][
相交、穷尽和排斥均对称；取补把相交与排斥互换，并把不相交与穷尽互换。正规形给出
$ A(b,c)<=>b<=c $，
$ O(b,c)<=>not (b<=c) $，
$ A_1(b,c)<=>c<=b $，
$ O_1(b,c)<=>not (c<=b) $；
$I$ 与 $E$ 分别是相交与不相交，$I_1$ 与 $E_1$ 分别是排斥与穷尽。四个极小项
$ b and c,quad b and C(c),quad C(b) and c,quad C(b) and C(c) $
依次对应 $I,O,O_1,I_1$ 的非零情形，以及 $E,A,A_1,E_1$ 的为零情形。因此，两元素构成布尔独立族，当且仅当四个特殊关系 $I,O,O_1,I_1$ 同时成立。

矛盾对为 $O$ 与 $A$、$I$ 与 $E$、$O_1$ 与 $A_1$、$I_1$ 与 $E_1$。关系 $I,E,I_1,E_1$ 可简单换位，而
$ A(b,c)<=>A_1(c,b) $，
$ O(b,c)<=>O_1(c,b) $；
换位换质关系为
$ A(b,c)<=>A(C(c),C(b)) $，
$ E(b,c)<=>E_1(C(c),C(b)) $。
不含补运算的序刻画包括
$ I(b,c)<=>⊥<b and c $，
$ O(b,c)<=>b and c<b $，
$ O(b,c)<=>c<b or c $，
$ I_1(b,c)<=>b or c<⊤ $。
此外，
$ b=c <=> A(b,c) and A_1(b,c) $，
$ b=C(c) <=> E(b,c) and E_1(b,c) $。

任何布尔代数都给出 Leibniz–Cayley 代数，其乘法为交运算、空项为 $⊥$。在集合类型 $alpha$ 的幂集代数中，这对应于交、补和空集；此时 $I(s,t)$ 等价于 $s inter t$ 非空，$E(s,t)$ 等价于 $s inter t=emptyset$，$A(s,t)$ 等价于 $s subset.eq t$，而 $s · C(t)=s$ 等价于 $s inter t=emptyset$。
]

#definition[McColl–Ladd 代数][
McColl–Ladd 代数由补运算 $C$、普遍包含关系 $S$ 和特殊相交关系 $J$ 组成，并满足
$ J(b,c) => J(c,b) $，
$ S(b,c) <=> S(C(c),C(b)) $，
$ S(b,C(c)) <=> S(c,C(b)) $，
$ S(b,c) and S(c,d) => S(b,d) $，
$ J(b,c) and S(c,d) => J(b,d) $。
这些公理依次表达 $I$ 换位、$A$ 换位、$E$ 换位、Barbara 与 Darii。
]

由第一条公理可得 $J$ 的对称性，并推出 Disamis 型协变律：若 $J(c,b)$ 且 $S(c,d)$，则 $J(d,b)$。若 $J(a,b)$、$S(a,c)$ 且 $S(b,d)$，则 $J(c,d)$。在 $J(b,b)$ 成立的条件下，肯定与否定差等律分别给出 $J(b,c)$ 和 $J(b,C(c))$。结合换位、换质及上述单调性，可得到第一至第四格的其余经典有效式。

#theorem[代数桥接与严格表达力层级][
每个 Leibniz–Cayley 代数都诱导 McColl–Ladd 代数：
$ S(b,c)<=>b · c=b $，
$ J(b,c)<=>b · c!=0 $。
每个布尔代数也直接诱导 McColl–Ladd 代数，其中 $S$ 为布尔序，$J$ 为相交；该结构与先诱导 Leibniz–Cayley 代数再诱导所得的结构一致。在幂集代数中，$S$ 是集合包含，$J$ 是交集非空。

在由 Leibniz–Cayley 代数诱导的结构中，恒有
$ J(b,c) => exists d, not S(c,d) $；
而在布尔代数诱导的结构中，恒有
$ J(b,c) => J(c,c) $。
这两个规律给出严格层级
$ "ML" < "LC" < "BL" $。

事实上，在 $lr(\{0,1\})$ 上取通常次序、补运算互换两元素，并令
$ J(b,c)<=>b=1 or c=1 $，
所得 McColl–Ladd 代数满足全部公理，但 $J(1,0)$ 成立而 $0$ 是 $S$ 的最小元。因此它不能由任何 Leibniz–Cayley 代数诱导，甚至不能与任何此类诱导结构同构。另一方面，在 $lr(\{0,1,2,3\})$ 上令 $0$ 吸收、$3$ 为单位、$lr(\{1,2\})$ 中任意两个元素之积为 $0$，并令
$ C(0)=3,quad C(3)=0,quad C(1)=2,quad C(2)=2 $，
则得到 Leibniz–Cayley 代数，但
$ C(C(1))=2!=1 $，
$ 1 · 1=0!=1 $，
故它不可能来自布尔代数。
]
#proof[
两种桥接分别由 Leibniz–Cayley 的换位、传递与非空律，以及布尔代数的序、补和交运算性质直接验证。二元 McColl–Ladd 模型违反 Leibniz–Cayley 诱导结构必有的非底元律；四元 Leibniz–Cayley 模型又同时破坏布尔代数的双重取补与幂等律，因而两处包含均为严格包含。
]

关系型公理还容许更弱的模型：在二元集合上取乘法为析取、补运算互换两元素、空项为 $0$，并令 $R$ 恒假，则全部关系型公理成立，但 $1 · 0=1!=0$，说明空项吸收律不能从关系型公理推出。另一个三元素 Leibniz–Cayley 模型由链上的最小值运算、空项 $0$ 和补运算 $C(k)=2-k$ 给出，其中 $1 · C(1)=1!=0$，表明非矛盾律同样不是一般 Leibniz–Cayley 代数的定理。

== 经典命题逻辑、证明系统、布尔函数与基本逻辑代数

#definition[经典命题逻辑][设 $Phi$ 为命题变量族。公式由原子、$top$、$bot$、否定、合取和析取归纳生成，蕴含与双条件按通常方式定义。布尔赋值 $v:Phi -> bb(F)_2$ 递归给出真值，集合赋值 $V:Phi -> cal(P)(Omega)$ 给出真值集 $op("Tr")_V(phi)$，由此定义恒真、可满足、语义后承与语义等价；公式集一致当且仅当它有模型。若 $Phi$ 有限，完全原子 $alpha_X$ 是遍历全部变量的文字合取，令
$ cal(A)(phi)=lr(\{X subset.eq Phi | alpha_X models phi\}) $，
则 $phi equiv or.big_(X in cal(A)(phi)) alpha_X$。一致且对语义后承封闭的 $T$ 按“双条件公式属于 $T$”取商得到非平凡布尔代数，其中 $q_T(phi)=top$ 当且仅当 $phi in T$。]

固定 $k$ 个布尔变量，文字是带极性的变量，子句是文字的有限集，CNF 公式是子句列表。若把 $C$ 中各文字的反文字作为单元子句加入 $F$ 后能传播出 $emptyset$，则 $C$ 对 $F$ 具有 RUP 性质；若 $l in C$ 且对每个含 $l^*$ 的子句 $D in F$，$C union (D without lr(\{l^*\}))$ 都具有 RUP 性质，则 $C$ 是以 $l$ 为枢轴的 RAT 子句。证明步骤分为普通加入、删除和可信加入：标准 DRAT 禁止可信步骤，DRUP-T 与 DRAT-T 分别以 RUP 和 RAT 检验普通加入并允许可信加入。

#theorem[DRAT、DRUP-T 与 DRAT-T 的可靠性][有效 DRAT 证明保持可满足性；若最终活动子句表含空子句，则原公式不可满足。有效 DRUP-T 证明保持每个同时满足原公式及全部可信子句的赋值；若推出空子句，则原公式连同可信子句不可满足，并可穷尽枚举：若所有被可信阻塞子句排除的模型均属于目标集，则原公式的全部模型也属于该集合。可信子句先集中加入、其后为有效 DRAT 后缀时，DRAT-T 的反驳与穷尽枚举同样成立；但在可信步骤之前进行不受限制的 RAT 加入，可能产生伪反驳。]

单位消解可靠，故 RUP 子句是语义后承；RAT 加入保持可满足性，因为新子句在原模型中为假时只需按枢轴文字改变相应变量，归纳即得结论。

布尔运算为映射 $bb(F)_2^n -> bb(F)_2$。分次族 $G$ 生成的克隆是包含坐标投影、$G$ 中运算并对叠加封闭的最小分次族；若它包含每个正元数的全部布尔运算，则称 $G$ 函数完备。Post 的五个预完备类分别是保持零的 $T_0$、保持一的 $T_1$、满足 $f(x+1)=f(x)+1$ 的自偶类 $S$、逐坐标单调类 $M$，以及可写成 $f(x)=sum_(i=1)^n a_i x_i+b$ 的仿射类 $L$；五个类均包含投影并对叠加封闭，且各有不属于该类的布尔函数，故任一类中的生成族都不完备；反方向按元数归纳构造所需运算。

#theorem[Post 函数完备性定理][分次布尔运算族 $G$ 函数完备，当且仅当对 $T_0,T_1,S,M,L$ 中每一类，$G$ 都含有不属于该类的运算。特别地，一元否定与二元运算 $f$ 构成完备基，当且仅当 $f$ 非仿射；单个二元运算完备，当且仅当它是 NAND 或 NOR；等价与异或生成的克隆在每个正元数上恰为仿射类。]

#definition[BL 代数][BL 代数 $L$ 是有界格和交换幺半群，其乘法记为 $*$，零元为 $0=bot$，单位元为 $1=top$，并带剩余运算 $R$，满足
$ a*b <= c <=> a <= R(b,c), quad a and b=a*R(a,b), quad R(a,b) or R(b,a)=1 $。
剩余否定定义为 $n(a)=R(a,0)$。]

预线性 Heyting 代数和布尔代数自然成为 BL 代数。公式由原子、$bot$、强合取和蕴含生成，真、否定、双条件及格交、并均为派生联结词；原子赋值 $v$ 唯一扩张为代数求值 $E_v$，并与 BL 同态相容。Hilbert 演算具有切；按可证双条件取商得到 Lindenbaum BL 代数，其公式类等于 $1$ 当且仅当该公式可证。连续三角范数及其剩余使单位区间成为 BL 代数，Łukasiewicz、Gödel 和乘积三角范数均给出标准实例。关系 $R(a,b) in F and R(b,a) in F$ 给出滤子同余，相应商继承 BL 结构；素滤子扩张定理把不含指定元素的滤子扩张为素滤子，其商为非平凡 BL 链。剩余否定对合刻画 MV 代数，乘法幂等刻画 Gödel 代数，二者同时成立当且仅当排中律成立。对预序 $W$ 上的 BL 代数族，当 $W$ 向上线性且各纤维全序时，斜截截面构成的偏序积是 BL 代数，$W$ 线性时它是 BL 链。非平凡 MV 链 $M$ 序同构于其 Chang 群 $bb(Z) times lr(\{x in M | x<1\})$ 的单位区间，该群的任意有限子集可经加法同态严格嵌入 $bb(R)$。

#theorem[基本逻辑的代数、链与有限偏序积完备性][对任意公式集 $Gamma$ 和公式 $phi$，$Gamma tack.r phi$ 当且仅当在每个 BL 代数中，每个满足 $Gamma$ 的赋值都使 $E_v(phi)=1$；该条件又等价于只在所有非平凡 BL 链中检验。若 $Gamma$ 有限，则还可只在各纤维均为 Łukasiewicz 单位区间代数的非空有限线性偏序积上检验。此外，每个推导只使用有限多个假设。]

#proof[代数可靠性来自公式求值与同态的相容性。若公式在 Lindenbaum 代数中不等于 $1$，素滤子扩张定理给出将其分离的 BL 链商。对有限理论，语法紧致性、Wajsberg 分量分解和 Chang 有限嵌入共同把反模型压缩为有限线性偏序积。]

== 蕴含代数、正交模结构与量子逻辑

#definition[代数结构][
BE 代数由二元蕴含 $x -> y$ 与元素 $1$ 组成，其预序为 $x <= y <=> x -> y=1$，并满足
$ x -> x=1, quad x -> 1=1, quad 1 -> x=x, quad x -> (y -> z)=y -> (x -> z). $
有界 BE 代数另有最小元 $0$，补定义为 $x^(ast)=x -> 0$；若 $(x^(ast))^(ast)=x$，则称其为对合的。对合情形定义
$ x s q c u p y=(x -> y) -> y, quad x s q c a p y=((x^(ast) -> y^(ast)) -> y^(ast))^(ast), $
$ x dot.o y=(x -> y^(ast))^(ast), quad x plus.o y=x^(ast) -> y, quad x <=_Q y <=> x=x s q c a p y. $
BCK 代数是满足前缀律
$ (x -> y) -> ((y -> z) -> (x -> z))=1 $
且预序反对称的 BE 代数。BCH 代数满足
$ x ast x=0, quad x ast y=0 and y ast x=0 => x=y, quad (x ast y) ast z=(x ast z) ast y, $
其 BCK 正性条件为 $0 ast x=0$，BCI 恒等式为
$ ((x ast y) ast (x ast z)) ast (z ast y)=0. $
量子 B 代数是带两种剩余蕴含的偏序结构；整性要求顶元同时为二者的左单位，交换性要求二者逐点相同。

在对合 BE 代数中，量子 Wajsberg 恒等式为
$ x -> ((x s q c a p y) s q c a p (z s q c a p x))=(x -> y) s q c a p (x -> z). $
左 m-BE 代数 $(X,dot.o,^(ast),1)$ 具有交换结合乘法，并满足
$ 0=1^(ast), quad x dot.o 1=x, quad x dot.o 0=0, quad x dot.o x^(ast)=0, $
其导出析取为 $x plus.o y=(x^(ast) dot.o y^(ast))^(ast)$；左正交模代数还满足
$ (x dot.o y) plus.o ((x dot.o y)^(ast) dot.o x)=x. $
量子 MV 代数以 $(X,plus.o,^(ast),0,1)$ 为签名，由七条等式公理刻画，并定义
$ x dot.o y=(x^(ast) plus.o y^(ast))^(ast), quad x s q c a p y=(x plus.o y^(ast)) dot.o y. $

L 代数以 $x bullet y$ 为乘法，其偏序由 $x <= y <=> x bullet y=1$ 给出，并满足
$ 1 bullet x=x, quad x bullet 1=x bullet x=1, quad (x bullet y) bullet (x bullet z)=(y bullet x) bullet (y bullet z), $
$ x bullet y <= x bullet z <=> y <= z. $
KL、CKL 与 Hilbert 代数依次增加条件
$ x bullet (y bullet x)=1, quad x bullet (y bullet z)=y bullet (x bullet z), quad x bullet (y bullet z)=(x bullet y) bullet (x bullet z). $
L 代数 $Y$ 在 $X$ 上的作用由一族自同态 $rho_u$ 给出，满足
$ rho_1(x)=x, quad rho_(u bullet v)(rho_u(x))=rho_(v bullet u)(rho_v(x)); $
若每个左乘映射限制在相应下集上都是到整个载体的双射，则称该 L 代数为自相似的。

拟蕴含代数具有二元运算 $x star y$，满足
$ (x star y) star x=x, quad (x star y) star (x star z)=(y star x) star (y star z), $
$ ((x star y) star (y star x)) star x=((y star x) star (x star y)) star y, $
其内在序为 $x <= y <=> x star y=x star x$，有界情形要求 $x star x=1$ 与 $0 star x=1$。
]

#lemma[基本演算][
BE 代数满足 $x -> (y -> x)=1$ 与 $x <= x s q c u p y$；有界情形满足
$ x -> y^(ast)=y -> x^(ast), quad x <= (x^(ast))^(ast). $
BCK 代数中的蕴含对第一变量反序、对第二变量保序，并满足交换律。量子 Wajsberg 代数中的关系 $<=_Q$ 是偏序，且
$ x -> (y -> z)=(x dot.o y) -> z, quad (x -> y) dot.o x<=y, quad x <=_Q y => (y -> x) dot.o y=x. $
]

#proof[
前两组恒等式由 BE 公理及补的定义反复代入得到，BCK 的单调性则由前缀律和序的反对称性推出。量子 Wajsberg 恒等式给出量子序的传递性与剩余性质，代入特殊变量即可得到最后一组等式。
]

#theorem[代数谱系的结构对应][
在固定载体上，对合 BE 代数与对合左 m-BE 代数由
$ x dot.o y=(x -> y^(ast))^(ast), quad x -> y=(x dot.o y^(ast))^(ast) $
互逆转换；左右 m-BE 结构及左右正交模结构由 De Morgan 对偶互换。BCK 结构等价于满足前缀律和序反对称性的 BE 结构；并交换的 BE 代数必为 BCK 代数，有界时必为对合代数；BCK 代数又等价于交换整量子 B 代数，并等价于同时满足 BCI 恒等式与 BCK 正性条件的 BCH 代数，后一转换取
$ 1=0, quad x -> y=y ast x, quad x <= y <=> y ast x=0. $
量子 MV 代数与量子 Wajsberg 代数由
$ x -> y=x^(ast) plus.o y, quad x plus.o y=x^(ast) -> y $
互逆转换，左右量子 MV 代数由 De Morgan 对偶联系，并均等价于量子 Wajsberg 代数。

正交模格以格并、正交补、底元和顶元确定量子 MV 代数，其导出交为 Sasaki 投影；反之，若正交格上的量子 MV 加法与补正是格并与正交补，则该格必为正交模格，该 Sasaki 型交可交换当且仅当底层格满足分配律。有界拟蕴含代数与正交模格互为定义性等价：从正交模格到拟蕴含代数的运算是 Sasaki 钩
$ x ->_S y=x^c s q c u p (x s q c a p y), $
反向转换取
$ x^c=x star 0, quad x s q c u p y=((x star y) star (y star x)) star x, quad x s q c a p y=((x star y) star (x star 0)) star 0. $

L 代数的理想按包含关系形成完全格，其交为集合交、并为生成的理想；该理想格是分配格，并带有 Heyting 蕴含，从而成为 Hilbert 代数。理想合同
$ x tilde.eq_I y <=> x bullet y in I and y bullet x in I $
给出商 L 代数，满同态满足第一同构定理，商中的理想与原代数中包含该理想的理想保序对应。给定作用 $rho$，半直积 $X times_rho Y$ 的乘法为
$ (x,u) bullet (y,v)=(rho_(u bullet v)(x) bullet rho_(v bullet u)(y),u bullet v); $
该半直积是 KL 代数，当且仅当 $X$、$Y$ 均为 KL 代数且对所有 $x,u$ 有 $x <= rho_u(x)$。自相似 L 代数具有典范幺半群乘法：$a ast b$ 是满足 $w<=b$ 与 $b bullet w=a$ 的唯一元素；任意 L 代数 $X$ 的自相似闭包 $S(X)$ 是由非单位元生成的自由幺半群 $M(X)$ 对合同
$ a approx b <=> forall c,d in M(X), (c bullet a) bullet d=(c bullet b) bullet d $
所取的商，到任一自相似 L 代数的同态唯一延拓到 $S(X)$，且 KL 代数的闭包仍为 KL 代数。
]

#proof[
这些对应均由同一载体上的互逆项变换给出，代入定义即可验证结构公理；并交换性把相应的序或剩余性质化为已有公理，量子 Wajsberg 的分解则由对变量作特化得到。格型构造中，量子 MV 与拟蕴含之间的往返由格并、正交补和 Sasaki 钩的直接计算完成。理想格的结论来自生成理想的交、并构造，合同的对称性保证商映射良定义，其余结论由商的泛性质推出；半直积公理逐分量验证，自相似闭包中的合同恰好识别所有在左右作用下不可区分的字，故延拓由生成元的像唯一确定。
]

== 高阶逆向数学：量词泛函、模型与守恒性

设 $cal(B)=bb(N)^bb(N)$ 为 Baire 空间，赋予乘积拓扑。固定有限自然数序列的 Cantor 编码，记 $overline(g)n$ 为 $g$ 的长度 $n$ 前缀码；该编码可逆并保留长度。

#definition[高阶量词泛函][
若 $E:cal(B) -> bb(N)$ 满足 $E(f) <= 1$ 且
$ E(f)=0 <=> exists n in bb(N), f(n)=0 $，
则称 $E$ 实现 Kleene 二阶存在量词 $exists^2$。若 $S:cal(B) -> bb(N)$ 满足
$ S(f)=0 <=> exists g in cal(B), forall n, f(overline(g)n)=0 $，
则称 $S$ 实现 Suslin 泛函 $cal(S)^2$。三阶泛函 $E_3:(cal(B) -> bb(N)) -> bb(N)$ 实现 $exists^3$，若其取值为 $0$ 当且仅当存在 $f in cal(B)$ 使 $E_3$ 的输入在 $f$ 处取零。这些条件逐点强制取值为 $0$ 或 $1$，故实现唯一。分析层级从 $P_0(f) <=> forall n, f(n)=0$ 和上述 $P_1$ 开始；第 $k+2$ 层要求存在 $g$，使第 $k+1$ 层谓词在 $f(chevron.l overline(g)c, c chevron.r)$ 上失败。判定 $P_k$ 的泛函记为 $cal(S)^2_k$。
]

#theorem[Kohlenbach 不连续性归约][
任何实现 $exists^2$ 的泛函都在常值 $1$ 序列处不连续。反之，若 $F:bb(R) -> bb(R)$ 在 $x$ 处不连续，则存在 $u_k -> x$ 及 $epsilon>0$，使 $abs(F(u_k)-F(x)) >= epsilon$。若 $f$ 有零点，记最小零点为 $n_0$，并令
$ v_k=cases(u_(n_0) & "若" n_0 <= k, u_k & "否则") $；
若无零点，则令 $v_k=u_k$。记 $z_f=lim_(k -> infinity) v_k$，则
$ E_F(f)=cases(0 & "若" epsilon <= abs(F(z_f)-F(x)), 1 & "否则") $
实现 $exists^2$。右阶跃函数 $F(t)=cases(1 & "若" t>0, 0 & "否则"))$ 在 $x=0$、$u_k=frac(1,k+1)$、$epsilon=1$ 时给出具体实例。
]

#proof[
把常值 $1$ 序列的第 $m$ 位改为 $0$ 得到收敛于常值 $1$ 的序列，其 $exists^2$ 值却由 $1$ 变为 $0$。在归约中，冻结序列在有零点时最终恒等于相应的 $u_(n_0)$，否则收敛于 $x$；跳跃不等式遂恰好区分这两种情形。阶跃函数直接验证最后一个断言。
]

#definition[二阶模型][
指数算术载体是带有次序、截断减法及运算 $x mapsto 2^x$ 的离散全序交换半环。双排序结构 $(M,cal(S))$ 的数项由变量、$0$、$1$、加法、乘法及 $2^x$ 组成；公式由等式、次序、集合隶属、蕴含和数变量量词生成，完整公式再加入集合量词，并按 Tarski 语义解释。有界公式生成 $Sigma^0_0$，其量词闭包给出语法层级 $Sigma^0_n$ 与 $Pi^0_n$。相应归纳、收集和理解方案分别记为 $I Sigma^0_n$、$I Pi^0_n$、$B Sigma^0_n$、$S Pi^0_n$ 与 $Delta^0_1$ 理解；于是 $"RCA"_0^star=I Sigma^0_0+Delta^0_1$ 理解，$"RCA"_0$ 再加上 $I Sigma^0_1$，$"ACA"_0$ 再加上算术理解，而 $"Z"_2$ 使用完整二阶理解。函数以 Cantor 配对图编码；在 $"RCA"_0$ 中，编码函数具有唯一的最小位宽前缀码，且直接截断与重新编码相容。
]

#theorem[二阶模型的闭包与分离][
设 $cal(M) subset cal(P)(bb(N))$ 为 $"ACA"_0$ 的 $omega$ 模型。单神谕部分递归求值及其停机域可由算术公式定义，故 $cal(M)$ 含有所有相对停机域、Turing 跳跃和递归可枚举集，并对 Turing 可归约性向下封闭，因而是 Turing 理想。全体可计算集组成的 $"REC"$ 是最小 Turing 理想；因对角停机集 $K=emptyset'$ 属于每个 $"ACA"_0$ 模型而不属于 $"REC"$，故 $"REC"$ 不是 $"ACA"_0$ 模型，并被每个 $"ACA"_0$ 模型严格包含。在 $"RCA"_0$ 上，$"WKL"_0$ 等价于 $Sigma^0_1$ 分离。标准满模型满足这些系统，空族则不满足。超自然数幂超积中由非标准元生成的初等封闭真截段，连同其 $Delta^0_1$ 可定义集，构成满足 $"RCA"_0^star+B Sigma^0_1$ 而不满足 $I Sigma^0_1$、从而不满足 $"RCA"_0$ 的非标准模型。
]

#definition[有限类型结构][
指数算术载体 $M_0$ 上的外延有限类型结构为每个简单类型 $sigma$ 指定载体 $M_sigma$，并给出保持外延性的应用；类型 $1$ 对象的特征函数产生其二阶 $omega$ 模型投影。组合完全性、原始递归算术、无量词归纳及无量词选择构成高阶基础系统 $"RCA"_0^omega$。结构内部可实现 $exists^2$、弱搜索 $mu_0$ 和最小零搜索 $mu$。对类型 $2$ 泛函 $C:cal(B) -> cal(B)$，Baire 收敛要求每个有限前缀最终稳定；序列连续性保持这种收敛，邻域连续性则要求输出精度由输入的有限前缀控制。$"MUC"$ 表示 Cantor 空间上一致连续模的存在性，$C_("inj")$、$C_("bij")$、$C_("enum")$ 分别表示二进制序列的可数单射、双射和枚举原则。加入 $exists^2$ 与算术理解得到 $"ACA"_0^omega$；再加入完整二阶理解得到 $"Z"_2^omega$；带三阶量词及相应组合子闭包的系统记为 $"Z"_2^Omega$。这些原则也可在七类相对化 Henkin 层级中表述。
]

#theorem[搜索、连续性与模型分离][
在 $"RCA"_0^omega$ 上，$exists^2$、$mu_0$ 与 $mu$ 两两等价；类型 $2$ 泛函的序列连续性与邻域连续性等价，并且 $exists^2$ 等价于存在一个序列不连续或邻域不连续的类型 $2$ 泛函。标准满类型结构满足 $"Z"_2^omega$ 与 $"QF-AC"^(0,1)$，却否定 $"MUC"$ 及三个可数性原则。由闭算术组合子项按外延偏等价关系取商所得的模型满足 $"ACA"_0^omega+mu+"QF-AC"^(1,0)$；其每个二阶对象均 Turing 归约于某个有限跳跃 $emptyset^(d)$，故不含 $emptyset^(omega)$，并否定 $"MUC"$。Kleene–Kreisel 连续泛函模型满足 $"RCA"_0^omega+"MUC"$，其中所有类型 $2$ 泛函均连续，因而它否定 $exists^2$、两种搜索、$"ACA"_0^omega$ 及三个可数性原则。在 Henkin 层级中，$"ACA"_0^omega$ 推出左最分支形式的 $"WKL"_0$；$"Z"_2^Omega$ 推出全部 $cal(S)^2_k$，并具有各主要载体均可数的模型。
]

编码完备可分度量空间由可数稠密基、基点及二进距离近似组成；其点是快速 Cauchy 的基码序列，点相等由距离在所有二进精度下为零定义，完备性由对角极限算子实现，紧致性则由各精度下的有限网见证。标准例子是 $2^bb(N)$、$[0,1]$ 与 $bb(R)$。

#theorem[紧致性与连续模][
弱二进闭球对度量收敛封闭。在 $"RCA"_0^omega+exists^2$ 上，紧编码完备可分度量空间中的每个点列都有严格递增的收敛子列。在 $"RCA"_0^omega$ 上，$"MUC"$ 推出一致连续模原则：每个从紧空间到编码空间的连续映射都由统一算子给出连续模。反之，两个编码度量空间之间任何非序列连续映射都推出 $exists^2$。
]

#theorem[守恒性与一致性][
每个闭二阶句子若在所有满足 $"RCA"_0^omega+"MUC"$ 的外延有限类型结构中成立，便在每个 $"WKL"_0$ 双排序模型中成立。存在外延有限类型结构同时满足 $"Z"_2^omega+"QF-AC"^(0,1)+C_("inj")$，并可要求它否定 $C_("bij")$。此外，守恒性中的 $"WKL"_0$ 不能减弱为 $"RCA"_0^star$：存在满足 $"RCA"_0^star+B Sigma^0_1$ 的模型及一个在所有 $"RCA"_0^omega+"MUC"$ 模型中成立、但在该模型中失败的闭句子。
]

#proof[
对守恒性，在给定 $"WKL"_0$ 模型上构造连续关联模型 $"ECF"(cal(S))$，其对象由编码关联按外延偏等价关系取商。最小位宽前缀查询给出唯一正值，组合子、原始递归和有界搜索均被编码；$"WKL"_0$ 给出 $"MUC"$，而二阶投影恰为 $cal(S)$。对一致性，在阶段化 S1–S9 计算上构造 $"HEO"$，其基础神谕合并 $exists^2$ 与二阶 Skolem 选择。递归定理、阶段比较和 Gandy 选择给出 $"QF-AC"^(0,1)$，自洽单射神谕给出 $C_("inj")$，Tarski–Vaught 反射给出 $"Z"_2$；值域不可表示性排除 $C_("bij")$。锐性由超自然数幂超积的初等封闭截段给出：它满足 $"RCA"_0^star+B Sigma^0_1$，却不能证明超指数塔的全体性。
]

== 子结构、团队、时序与单子二阶逻辑

#definition[束、BI 公式与残差框架][
设 $alpha$ 为原子命题载体。束 $cal(B)(alpha)$ 由原子叶、加法单位 $0_a$、乘法单位 $1_m$ 以及加法组合 $Gamma +_a Delta$、乘法组合 $Gamma \*_m Delta$ 递归生成；相干等价 $Gamma equiv Delta$ 是使两种组合各自成为交换幺半群的最小同余，束扩张 $Gamma >=_b Delta$ 是对相干等价及单洞上下文中的加法弱化封闭的最小传递关系。BI 公式由原子、加法单位、合取、析取、蕴涵以及乘法单位、合取和蕴涵组成；原子基 $B$ 是带有限多个前提的原子规则 $P tack.r_B p$ 的集合。支持按结构递归定义：原子情形取基可导性，加法单位恒真，乘法单位由 $S >=_b 1_m$ 判定，加法束把资源分别扩张给两个子束，乘法束把资源扩张为两份子资源的乘法组合，公式蕴涵则对基扩张和单洞上下文量化。若对每个原子基及所有扩张，$Gamma$ 的支持均推出 $phi$ 的支持，则记 $Gamma models phi$。

带单位的三元残差框架由载体 $P$、单位子集 $I$ 和三元关系 $R$ 组成，其复代数是 $cal(P)(P)$ 上的关系乘积
$X \* Y = lr(\{ z | exists x in X, exists y in Y, R(x,y,z) \})$
及其左右残差。残差布尔代数 $B$ 的素滤子关系定义为
$R_B(F,G,H) <=> forall a in F, forall b in G, a \* b in H$；
残差理想是非空、下闭且对 $b(x,y)=n(x) -> n(n(y))$ 封闭的子集，其中 $n(x)=x -> bot$。
]

#theorem[BI 的完备性与残差表示][
若 $alpha$ 无限，则相继式演算可导性满足
$Gamma tack.r phi <=> Gamma models phi$。把两种合取均解释为 Heyting 代数中的交、两种单位均解释为顶，可得任意载体上的可靠性；空原子载体上却有 $0_a models bot$，说明无限性条件不可删去。

每个残差布尔代数通过 $a mapsto lr(\{ F | a in F \})$ 序同构地嵌入其素滤子框架的复代数；残差理想构成完备格并生成闭包算子，在 Boolean 代数和 MV 代数中即通常的序理想与 MV 理想。
]
#proof[
可靠性对推导规则、公式和束的结构归纳；完备性由原子可导性与支持之间的互模拟得到。表示定理利用素滤子扩张及乘法、左右残差的关系见证，理想结论则由生成的闭包性质直接推出。
]

#definition[团队、时序结构与单子二阶逻辑][
设 $M$ 为结构，团队 $X$ 是变量赋值 $s:V -> M$ 的集合。基本团队原子包括 $op("dep")(x,y)$、$op("inc")(x,y)$、$op("indep")(x,y)$ 与 $op("anon")(x,y)$：其语义依次要求 $x$ 相同的赋值在 $y$ 上也相同、每个 $x$-值被某个 $y$-值取到、任意两个赋值给出的 $x,y$ 值可由同一赋值同时取到、以及每个赋值可保持 $x$ 而改变 $y$；$k$-匿名要求每个 $x$-纤维中的不同 $y$-值至少有 $k$ 个。一阶团队公式还包含经典原子、两种析取、蕴涵及量词。

LTL 公式由 $top,bot$、原子、布尔联结词、$op("X")phi$ 和 $phi op("U") psi$ 生成；对无限迹 $u$，$u models phi op("U") psi$ 当且仅当存在 $i$ 使 $u_i models psi$ 且所有 $j<i$ 满足 $u_j models phi$。使所有延拓均属于语言的前缀称为好前缀，均不属于的称为坏前缀；三值监控器在好、坏前缀上分别给出真、假，否则给出未知。

$bb(Q)$ 上的关系称为时序关系，若它可在 $(bb(Q);<)$ 中无参数一阶定义；时序关系只依赖弱序型。$"MSO"_1$ 公式带自由顶点变量与自由顶点集变量，原子公式表示顶点相等、邻接关系和顶点属于集合，闭公式由假、蕴涵以及顶点和顶点集的存在量词生成。
]

#theorem[可定义性、自动机与结构分类][
若 $phi$ 是平坦公式，则 $X models phi -> psi$ 当且仅当每个满足 $phi$ 的单点赋值所组成的子团队均满足 $psi$；匿名原子可由包含逻辑公式
$exists u lr((u != y and op("inc")((x,u),(x,y))))$
定义，其中 $u$ 是与 $x,y$ 不交的新鲜元组。

以 $phi$ 的否定封闭子公式闭包上的极大一致 Hintikka 子集为状态、按一步时序展开关系转移，并用循环计数器保证每个 until 义务完成，可得语言恰为 $cal(L)(phi)$ 的有限状态非确定性 Büchi 自动机，状态数具有显式指数上界。安全性与共安全性均推出普遍 Pnueli–Zaks 可监控性；由 $phi$ 与 $not phi$ 的 Büchi 自动机构造的有限状态 Moore 监控器精确实现三值监控。

时序关系恰好是弱序型不变关系；任意关系原始正可定义当且仅当它被所有正元数多态保持。每个时序结构或者有常值自同态，或者原始正定义 $<,op("Cycl"),op("Betw"),op("Sep")$ 之一，或者由 $bb(Q)$ 的所有排列保持。

$"MSO"_1$ 公式及句子的真值在有向图同构下保持不变；存在句子恰好表达有向图具有正常 $k$-着色，其大小关于 $k$ 具有线性量级的显式上界。
]
#proof[
闭包上的 Hintikka 状态和计数器给出广义 Büchi 表，退化后即得精确自动机；监控结论由好、坏前缀的延拓性质及乘积自动机的接受状态判定。弱序型刻画把时序关系化为有限序型组合问题，结构分类则结合多态—原始正可定义对应、序反转对偶和破坏分离关系时产生的全部置换。同构不变性由原子与量词在同构下的保持性归纳得到。
]

== 弱算术编码与反向数学原理

设 $M$ 为指数算术结构的一阶论域，$cal(S) subset.eq cal(P)(M)$ 为二阶集族，$(M,cal(S))$ 是 $cal(L)_2^"exp"$ 的结构。记 $"I"Sigma^0_n$、$"B"Sigma^0_n$、$"S"Pi^0_n$ 分别为相应公式类的归纳、界限与强收集原理。

#definition[内部编码][
在 $M$ 的内部算术中，若 $a=b q+r$ 且 $0<=r<b$，则称 $q,r$ 为 $a$ 除以 $b$ 的商和余数；若不存在这样的分解，分别约定商为 $0$、余数为 $a$。康托尔配对定义为
$ chevron.l x,y chevron.r = floor(frac((x+y)(x+y+1),2))+y, $
其两个投影由配对等式确定。二进制位提取与以 $2^K$ 为底的序列编码分别定义为
$ "bit"(x,i)=op("mod")(floor(frac(x,2^i)),2), quad "seq"_K(c,i)=op("mod")(floor(frac(c,2^(K i))),2^K). $
数 $A<2^a$ 可视为 $a$ 位掩码，其第 $x$ 位表示 $x$ 是否属于所编码的集合；记 $"card"_a(A)$ 为其中等于 $1$ 的位数。全函数 $f:M -> M$ 称为在 $(M,cal(S))$ 中被编码，如果
$ lr(\{ chevron.l x,f(x) chevron.r | x in M \}) in cal(S). $
]

#lemma[内部编码与有限鸽巢][
在任何 $"I"Sigma^0_0$ 模型中，欧几里得除法成立，配对、位提取、序列项及掩码基数的图均可由 $Sigma^0_0$ 公式表达。若一个 $Sigma^0_0$ 可定义关系在每个 $i<n$ 处给出小于 $2^K$ 的值，则存在 $c<2^(K n)$ 编码这些值。空掩码的基数为 $0$，任意 $a$ 位掩码的基数不超过 $a$；把一个未置位的位置 $x_0<a$ 置为 $1$，即以 $A+2^(x_0)$ 替换 $A$，不会改变其他位，并使基数增加 $1$。因此，若 $Sigma^0_0$ 可定义关系在 $b+1$ 个指标上均给出小于 $b$ 的值，或序列码满足 $"seq"_K(c,i)<b$ 对所有 $i<b+1$ 成立，则必有两个不同指标取得同一值。在 $"RCA"_0^"∗"$ 中，图可由 $Delta^0_1$ 公式或 $Sigma^0_0$ 公式定义的全函数均被编码。
]

#proposition[弱算术层级][
在 $"I"Sigma^0_0$ 上，$Sigma^0_0$ 公式具有最小数原理及有界最大数原理。每个 $Sigma^0_1$ 公式可收缩为单个存在量词后接 $Sigma^0_0$ 矩阵，每个 $Pi^0_1$ 公式可收缩为单个全称量词后接 $Sigma^0_0$ 矩阵；每个 $Sigma^0_2$ 公式可写成 $exists p forall q theta$，其中 $theta$ 为 $Sigma^0_0$ 公式。同一底理论上成立
$ "I"Sigma^0_1 arrow.l.r.double "I"Pi^0_1, quad "I"Sigma^0_1 -> "B"Sigma^0_1, quad "B"Sigma^0_2 -> "I"Sigma^0_1, quad "I"Sigma^0_1 arrow.l.r.double "S"Pi^0_0. $
在 $"I"Sigma^0_0+"I"Sigma^0_1$ 上还有 $"I"Sigma^0_2 arrow.l.r.double "S"Pi^0_1$。此外，$"I"Sigma^0_0+"I"Sigma^0_2$ 推出有界 $Sigma^0_2$ 概括：对任意 $Sigma^0_2$ 公式 $phi(v,x)$ 和界 $a$，存在 $A<2^a$，使其第 $x$ 位恰表示 $phi(v,x)$ 是否成立。
]

#proof[
上述编码结论由欧几里得除法的有界搜索及配对编码得到；掩码每加入一个未置位的位置，其基数恰增一，由此得到有限鸽巢原理。最小、最大数原理来自有界搜索，量词收缩则通过配对多个有界见证完成。归纳与收集之间的等价利用区间上的次序反转及通常的收集论证，而有界概括把收集到的见证写成位掩码。
]

长度为 $t$ 的序列前缀由 $op("mod")(c,2^(K t))$ 给出，其图是 $Sigma^0_0$ 公式；逐次截断彼此相容，延长一个前缀则在相应数位附加下一项。图灵理想是非空、对图灵归约向下封闭且对有限并封闭的集族。

#theorem[递归闭包与标准模型][
若 $c,d<2^(K n)$ 且 $"seq"_K(c,i)="seq"_K(d,i)$ 对所有 $i<n$ 成立，则 $c=d$。在 $"I"Sigma^0_0$ 中，若 $Sigma^0_0$ 步进关系在长度 $N$ 的计算中始终给出小于 $2^K$ 的值，则存在 $c<2^(K(N+1))$，编码从给定初值出发并逐步实现该关系的全部中间值；$"RCA"_0^"∗"$ 对有界的编码步进函数给出同样的有限迹。在 $"I"Sigma^0_1$ 中，任意 $Sigma^0_0$ 全步进关系均具有某种位宽 $K$ 的有限迹，而在 $"RCA"_0$ 中，任意编码步进函数对每个 $N$ 都具有长度 $N+1$ 的有限迹。$Delta^0_1$ 概括还保证所有 $Sigma^0_0$ 可定义集属于 $cal(S)$，并使 $cal(S)$ 含有空集、全集且对补集、二元并、二元交及逐点蕴含封闭。在标准论域 $bb(N)$ 上，$Delta^0_1$ 概括、$"RCA"_0^"∗"$、$"RCA"_0$ 分别等价于 $cal(S)$ 为图灵理想；$"ACA"_0$ 则等价于 $cal(S)$ 为对图灵跳跃封闭的图灵理想。
]

#proof[
前缀运算和外延性来自二进制展开的唯一性。有界原始递归用归纳逐步确定各个数位；无界情形先由 $Sigma^0_1$ 归纳取得统一位宽，再进行编码。布尔封闭性及标准模型刻画分别来自 $Delta^0_1$ 概括、图灵归约的向下封闭性以及算术概括与图灵跳跃之间的对应。
]

#definition[反向数学原理][
无限鸽巢原理 $"RT"^1_(< infinity)$ 断言：若 $r>0$，且被编码的函数 $h:M -> M$ 满足 $h(x)<r$，则存在 $i<r$，使得对每个界 $b$ 都有 $x>=b$ 满足 $h(x)=i$。单射值域原理要求每个被编码的单射 $f:M -> M$ 的值域属于 $cal(S)$；$Sigma^0_1$ 概括则要求每个 $Sigma^0_1$ 公式所定义的集合属于 $cal(S)$。为编码有限 $r$ 叉序列，令 $p=chevron.l m,c chevron.r$，其中 $c<2^(K m)$ 且 $"seq"_K(c,i)<r$ 对所有 $i<m$ 成立；按坐标相等定义前缀关系。一个无限编码 $r$ 叉树是 $cal(S)$ 中的编码序列集合，它对前缀封闭，并且含有任意长的序列；其分支是值小于 $r$ 的编码函数 $g:M -> M$，且每个有限前缀都属于该树。
]

#theorem[核心反向数学等价][
在 $"RCA"_0^"∗"$ 上，Hirst–Yokoyama 定理断言 $"B"Sigma^0_2$ 与 $"RT"^1_(< infinity)$ 等价；后者还推出 $"I"Sigma^0_1$ 和 $"RCA"_0$。在 $"RCA"_0$ 上，算术概括公理 $"ACA"_0$、$Sigma^0_1$ 概括与单射值域原理彼此等价。任意 $"ACA"_0$ 模型满足每个标准层级上的 $"I"Sigma^0_n$。同一系统中，每个无限前缀封闭的编码有限分支树都有编码无限分支；更一般地，若 $cal(S)$ 中的有效有限序列集合含有任意长的序列，则存在编码函数，其每个有限前缀都是该集合中某个序列的前缀。
]

#proof[
Hirst–Yokoyama 等价把两种原理都化为对 $Sigma^0_0$ 关系的有界收集，并使用前述位掩码、有限鸽巢和量词收缩。单射的值域是 $Sigma^0_1$ 集，而 $Sigma^0_1$ 概括可通过把存在量词的有限见证编码为单射的值域来获得。在 $"ACA"_0$ 中，算术概括选出可无限延长的节点，再由原始递归逐层选取分支；极限分支形式由同一过程作用于所有有限前缀得到。
]

#example[分离与正性见证][
满标准模型 $(bb(N),cal(P)(bb(N)))$ 满足无限鸽巢原理和单射值域原理，其中全体编码二元序列构成无限二叉树。由可计算集组成的 $"REC"$ 是 $"RCA"_0$ 的 $omega$ 模型，却不满足 $"ACA"_0$。仅含函数 $x arrow.r x+1$ 的配对图作为唯一集合的集族不满足单射值域原理。取一个非标准模型的初等截段及其 $Delta^0_1$ 可定义集，所得结构满足 $"RCA"_0^"∗"+"B"Sigma^0_1$，但拒绝 $"RCA"_0$ 和无限鸽巢原理。
]

== 抽象代数逻辑的代数化、约化与桥接定理

设 $L$ 为一阶语言，$X$ 为变量集，$cal(T)_L(X)$ 为其项代数，公式即项。结构语句逻辑 $Lambda$ 是满足自反性、单调性、割以及一致代换封闭性的推演关系，集合结论按逐项推演理解；每个有效推演都有有限前提集见证时，称为有限型逻辑。逻辑矩阵由一个 $L$-结构及其指定子集组成，记作 $M=lr(chevron.l A,F chevron.r)$，矩阵推演 $Gamma models_M phi$ 表示每个使 $Gamma$ 中公式均取指定值的赋值也使 $phi$ 取指定值；验证 $Lambda$ 全部规则的矩阵称为模型，推演完全相同时称为特征矩阵。对结构类 $K$，等式推演 $Theta models_K (s approx t)$ 表示在每个 $A in K$ 中满足 $Theta$ 的赋值均满足 $s approx t$，它在代换、子结构嵌入和直积下保持不变；$A$ 的子集若是某个矩阵模型的指定集，便称为 $Lambda$-滤子。

#definition[代数化与等价公式][
设 $tau$ 为一元定义方程组，$rho$ 为二元公式组；$tau(phi)$ 是将 $phi$ 代入 $tau$ 所得的方程集，$rho(s,t)$ 是将 $s,t$ 代入 $rho$ 所得的公式集。称 $Lambda$ 相对于 $K$ 由 $(tau,rho)$ 代数化，若对任意 $Gamma,phi,psi$ 有
$ Gamma tack.r_Lambda phi <=> tau(Gamma) models_K tau(phi) $
以及
$ lr(\{phi approx psi\}) equiv_K tau(rho(phi,psi)), $
其中第二个关系表示两组方程可互相推出；若 $tau,rho$ 均可取为有限集，则称 $Lambda$ 有限代数化。代数化条件同时给出反方向的翻译：$E models_K e$ 当且仅当 $rho(E) tack.r_Lambda rho(e)$，且每个 $phi$ 与 $rho(tau(phi))$ 可互相推出。$rho$ 满足自反性与分离律时称为原代数公式；若还具有对称性、传递性并对所有函数符号满足替换规则，则称为同余公式，相应逻辑分别称为原代数逻辑与等价逻辑。
]

记 $K^*$ 为满足 $K$ 中全部等式 Horn 蕴含的结构类；$A$ 上的同余若使其商结构属于 $K^*$，便称为相对 $K^*$-同余。

#theorem[等价代数语义与 Blok–Pigozzi 同构][
若 $Lambda$ 相对于 $K$ 代数化，则 $K^*$ 对同构、子结构和任意直积封闭，且仍是 $Lambda$ 的代数化类；任意两个代数化类诱导相同的等式推演，因此代数化 $Lambda$ 的等式簇至多一个，等价公式组在逐点可互推的意义下唯一。对每个结构 $A$，$Lambda$-滤子格与相对 $K^*$-同余格保序同构：
$ op("Fi")_Lambda(A) arrow.l.r.double op("Con")_(K^*)(A). $
代数化还可内在刻画为存在同余公式 $rho$ 与定义方程 $tau$，使每个 $phi$ 与 $rho(tau(phi))$ 可互推；Rasiowa–Sikorski 蕴含逻辑即由 $tau(x)=lr(\{x approx (x -> x)\})$ 及 $rho(x,y)=lr(\{x -> y,y -> x\})$ 有限代数化。
]
#proof[
代数化翻译使推演与等式推演互相还原，故等式推演不依赖代数化类的选取；同构、子结构和直积保持 Horn 蕴含，给出 $K^*$ 的闭包性质。滤子 $F$ 对应于由 $rho^A(a,b) subset.eq F$ 定义的同余，反向对应由 $tau$ 在相对同余中的取值给出，往返条件保证二者互逆。
]

设 $F subset A$。同余 $theta$ 与 $F$ 相容，是指 $theta$ 等价的两个元素对 $F$ 具有相同的隶属关系。莱布尼茨同余 $Omega^A(F)$ 由参数一元多项式对 $F$ 的不可分辨性定义，是最大的相容同余；相对于 $Lambda$ 的 Suszko 同余 $tilde(Omega)^A_Lambda(F)$ 是所有包含 $F$ 的 $Lambda$-滤子 $G$ 的 $Omega^A(G)$ 的交。矩阵称为莱布尼茨约化的，若 $Omega^A(F)=bot$；模型称为约化模型，若它是 $Lambda$-模型且 $tilde(Omega)^A_Lambda(F)=bot$；$op("Alg")(Lambda)$ 表示所有约化模型载体结构组成的类。矩阵对相容同余取商不改变其矩阵推演，Suszko 商保持原模型的全部推演且是约化模型；若 $Lambda$ 可代数化，则在每个 $Lambda$-滤子上两种同余重合，两种约化模型概念一致，且每个代数化类都包含于 $op("Alg")(Lambda)$。在纯代数语言下，若 $M$ 是有限约化特征矩阵，则 $Lambda$ 相对于 $op("Alg")(Lambda)=op("ISP")(lr(\{A\}))$ 代数化；若 $Lambda$ 是 $n$-值逻辑，则每个有限特征矩阵的基数均不小于 $n$。

称二元公式集 $I$ 为演绎—分离集，若 $Gamma union lr(\{phi\}) tack.r_Lambda psi <=> Gamma tack.r_Lambda I(phi,psi)$。Craig 插值要求从 $Gamma tack.r phi$ 中析出只使用两侧公共变量的中间公式集，Maehara 插值还允许结论一侧带有附加前提；合并性质要求两个同态嵌入能够拼入同一扩张，相对同余延拓性质要求子结构上的相对同余能够延拓，相干簇是指有限呈现代数的有限生成子结构仍有限呈现。

#theorem[代数—语法桥接定理][
设 $Lambda$ 为有限型逻辑，并相对于等式簇 $V$ 有限代数化，则 $Lambda$ 具有演绎—分离定理当且仅当它具有有限演绎—分离集，也当且仅当 $V$ 具有方程可定义主同余。若 $K$ 是 $Lambda$ 的等价代数语义，则 $K$ 的合并性质推出 $Lambda$ 的 Craig 插值，而 Maehara 插值等价于合并性质与相对同余延拓性质同时成立；相应的有限型版本可选取有限插值集。若 $K$ 还是相干等式簇，且 $Lambda$ 有限型、有限代数化，则右演绎一致插值等价于 $K$ 的相干性与 Maehara 插值同时成立，并推出有限 Maehara 插值。
]
#proof[
Blok–Pigozzi 同构把演绎—分离中的前提消去翻译成主同余的方程定义，反向构造利用 Mal'cev 链和一元多项式表示。插值问题经相对同余对应为合并与同余延拓，一致插值则对应于有限呈现及相干性；有限型假设负责从所得公式族中抽取有限子集。
]

== 逻辑矩阵与 Hilbert 演算的完备性

#definition[逻辑矩阵、演算与解析性][
设 $L$ 为代数语言，$P$ 为命题变量集，公式即 $"Term"_L(P)$ 中的项。逻辑矩阵是 $cal(M)=lr((A,D))$，其中 $A$ 是非空 $L$-代数，$D subset.eq A$ 为指定真值集。若 $v:P->A$，记项 $t$ 的值为 $t^A(v)$，并定义
$ Gamma tack.r_(cal(M)) Delta <=> not exists v:P->A, (forall gamma in Gamma, gamma^A(v) in D) and (forall delta in Delta, delta^A(v) in.not D) $
集合—集合关系 $Q$ 的单公式伴随 $Q^c$ 由 $Gamma tack.r_(Q^c) phi <=> Gamma tack.r_Q lr(\{phi\})$ 确定。集合—公式逻辑为 Tarskian 的，集合—集合逻辑满足重叠、稀释、切、代换不变与有限性，后者要求关系可由有限子集见证。

演算是一族规则模式，单结论可证性由假设及规则代换归纳生成，多结论演算的推导则是分叉证明树：新引入的公式须属于给定公式集 $S$，空结论规则充当终止叶。对公式集 $Omega$，令 $op("Sub")(Omega)$ 为其中各项的全部子项；一元模式集 $Theta$ 的子公式闭包为
$ op("Sub")_Theta(Omega)=op("Sub")(Omega) union lr(\{theta(psi) | theta in Theta, psi in op("Sub")(Omega)\}) $
多变量闭包再加入 $theta[sigma]$，其中 $theta$ 中每个变量 $p$ 满足 $sigma(p) in op("Sub")(Omega)$，二元模式为其特例。若每个可证关系都有仅使用端点公式之 $Theta$-子公式闭包的有界推导，则称演算 $Theta$-解析。规则均有效时演算可靠，可证关系等于语义关系时称其公理化该矩阵。

$m$ 元运算 $f:A^m->A$ 称为项可定义的，若某个 $m$ 元项在所有赋值下均实现 $f$；所有正元数运算均可定义时，代数称为函数完备。二元运算若可写成 $f(x,y)=g(x)$ 或 $f(x,y)=g(y)$（$g$ 一元项可定义），则称其一元可约，否则称为本质二元。一元模式 $theta$ 分离真值 $x,y$，若 $theta(x)$ 与 $theta(y)$ 中恰有一个属于 $D$；一元模式集能分离矩阵中每对不同真值时，矩阵称为单子的。单结论关系等于某个函数完备矩阵的语义关系时称为定义完备的；加入任何非定理模式后空前提集均爆炸时称为 Post 完备的。
]

#theorem[析取提升定理][
设 $C$ 为二元模式，$R$ 为有限性多结论演算，其可证关系为集合—集合逻辑 $Q$，且 $Q^c$ 对 $C$ 具有析取性质：从 $Gamma,phi$ 与 $Gamma,psi$ 分别推出 $gamma$，当且仅当从 $Gamma,C(phi,psi)$ 推出 $gamma$。取对 $R$ 新鲜的 $p_0$ 及互异的 $p_1,p_2,p_3$，令 $R^C$ 由幂等、弱化、交换、结合四条结构模式以及 $R$ 中各规则的析取提升组成。则 $R^C$ 保持有限性及规则模式集的有限性，具有语法析取性质，且其单结论可证关系恰为 $Q^c$；同一有限非空公式集的不同多元析取表示彼此可证。
]
#proof[四条结构模式给出多元析取的重排、收缩及分情况证明规则；可靠性由 $Q$ 对规则的保持和析取性质得到，反向包含则把分叉推导中的有限多个结论编码为多元析取，再以结构模式消去编码。]

#theorem[函数完备、有限矩阵的公理化与演算变换][
设 $A$ 有限且 $op("card")(A)>=3$，则 $A$ 函数完备，当且仅当所有一元运算均项可定义，且存在一个项可定义、满射且本质二元的运算 $f:A^2->A$。若 $A$ 另有元素 $"top"$、$"bot"$ 及可定义运算 $and$、$or$，其中 $"top"$ 是 $and$ 的双边单位，$"bot"$ 是 $and$ 的双边零元及 $or$ 的双边单位，则函数完备等价于所有单点指标函数和常值函数均可定义。结构扩张 $R^s$ 是包含 $R$ 并验证 $s$ 的最小 Tarskian 逻辑；每个定义完备关系都是 Post 完备的。

设 $P$ 无限。每个载体有限、运算符号有限且单子的矩阵，都有有限分离集 $Theta$ 以及有限 $Theta$-解析集合—集合演算：其规则排除未实现的分离模式轮廓，并逐元模拟各运算符号；该演算可靠且公理化原矩阵。对 $"Fin"_3$ 上给定的 $L$-代数，典范三标号演算对有效相继式无切、子公式解析且完备，切规则可容许。

记 $M^"comp"$ 为把指定集换成补集所得矩阵，$R^"flip"$ 为把规则前提与结论互换所得演算；有限性条件下二者分别满足语义与证明的对偶
$ Gamma tack.r_(M^"comp") Delta <=> Delta tack.r_M Gamma, quad Gamma tack.r_(R^"flip") Delta <=> Delta tack.r_R Gamma $
并保持解析性。对三标号演算，删除无切可导规则、以同一结论且前提更少的可靠规则替换规则，或合并、拆分同结论规则，均保持可靠性、完备性及切消去。
]
#proof[本质二元运算先产生三值子结构并模拟布尔运算，再通过值域归纳得到全部运算；零一判据则把任意运算写成单点指标函数的析取范式，Post 完备性利用函数完备性构造由新增模式导致爆炸的项运算。分离性使分离模式轮廓单射，未实现轮廓规则排除伪赋值，运算规则保持真值表，有界 Zorn 扩张给出解析完备性；三标号规则逐项编码运算表，子公式内的无切完备性与三向切引理给出切消去。补集与规则倒置分别对语义和证明树作逐点反向，合并规则与其两个原规则无切互导，故流线化步骤均保持公理化性质。]

== 标记转移系统、模拟逻辑与正则安全验证

#definition[标记转移系统与模拟][设 $A$ 为动作字母表，$P$ 为状态集。标记转移系统是二元关系族 $T=(T_a)_(a in A)$，其中 $T_a subset.eq P times P$；$(p,p') in T_a$ 表示状态 $p$ 经动作 $a$ 到达 $p'$；若每个动作和状态的后继集都有限，则称 $T$ 像有限。关系 $S subset.eq P_1 times P_2$ 称为从 $T_1$ 到 $T_2$ 的模拟关系，如果 $(p_1,p_2) in S$ 且 $(p_1,p_1') in T_(1,a)$ 时，存在 $p_2' in P_2$ 使 $(p_2,p_2') in T_(2,a)$ 且 $(p_1',p_2') in S$；此时记作 $p_1 <=_S p_2$。]

#definition[有限迹、同步乘积与不变式检查][状态—动作标记转移系统 $M$ 由状态集 $S$、动作集 $E$、原子命题集 $B$、初态集 $S_0$、转移关系族 $R_a subset.eq S times S$ 以及状态标记 $l(s) subset.eq B$ 组成；有限路径的迹是依次出现的状态标记，所有从初态出发的有限路径之迹组成集合 $cal(W)_M$。非确定有限自动机由状态集 $Q$、以 $B$ 的子集为字母的转移函数 $D$、初态集 $Q_0$ 和接受集 $Q_f$ 组成；它与 $M$ 的同步乘积以 $S times Q$ 为状态集，乘积转移满足
$ ((s,q),(s',q')) in C_a arrow.l.r.double (s,s') in R_a and q' in D(q,l(s')), $
乘积初态 $(s,q)$ 满足 $s in S_0$ 且存在 $q_0 in Q_0$ 使 $q in D(q_0,l(s))$。给定状态标记上的不变式谓词 $J$，两状态自动机 $V_J$ 读到违反 $J$ 的标记时进入状态 $1$ 并保持于 $1$，$F_J$ 作相同转移但进入 $1$ 后不再有后继；前者接受所有含违例标记的有限词，后者恰好接受末标记首次违反 $J$ 的有限词。对状态公式 $f$，令 $J_f(L)$ 表示 $f$ 在恒定标记 $L$ 上成立。无限执行是满足 $r(0) in S_0$ 且每一步都有后继的序列，没有后继的状态称为终止状态。若 $S$ 有限，前向深度优先搜索从初态出发沿后继表展开，遇到满足给定布尔目标的状态时返回该状态及动作词，否则返回空值。]

#theorem[正则安全与不变式的可达性刻画][乘积路径与具有相同动作词的系统路径及读取其各步标记的自动机路径一一对应，因此从乘积初态到 $(t,q_f)$ 的路径对应于一条从 $S_0$ 到 $t$ 的系统路径及一条读取其完整迹、终于 $q_f$ 的自动机路径。于是
$ cal(W)_M inter cal(L)(cal(A))=emptyset $
当且仅当乘积系统中没有可达状态 $(t,q_f)$ 满足 $q_f in Q_f$。非空有限迹是状态公式 $f$ 的始终公式的坏前缀，当且仅当它被 $V_(J_f)$ 接受；在 $M$ 的有限迹中，$F_J$ 接受某条迹当且仅当 $V_J$ 接受某条迹。若不存在违反不变式的有限迹，则每条无限执行都始终满足该不变式；若系统没有可达终止状态，反向蕴含也成立。在有限状态空间上，深度优先搜索返回一条有效初态路径当且仅当目标状态可达。对可判定的不变式，可在状态中加入违例布尔标志；搜索标志为真的状态时，返回的路径给出违例状态的初态路径，其迹同时被 $V_J$ 与 $F_J$ 接受，返回空值则不存在有限违例。]

#definition[无穷模拟逻辑及其扩充][固定动作字母表 $A$。正无穷模拟逻辑 $cal(L)_S$ 的公式由真命题、任意指标族的合取以及模态构造 $lr(chevron.l a chevron.r)f$ 组成；扩充逻辑 $cal(E)_S$ 另含假命题和任意指标族的析取。满足关系按通常的塔斯基语义定义，而
$ T,p models lr(chevron.l a chevron.r)f arrow.l.r.double exists p' in P, (p,p') in T_a and T,p' models f. $
若 $cal(L)_S$ 中在 $(T_1,p_1)$ 成立的每个公式也在 $(T_2,p_2)$ 成立，记作 $p_1 <=_(cal(L)_S) p_2$；扩充逻辑的预序 $p_1 <=_(cal(E)_S) p_2$ 同理定义。]

#theorem[模拟的逻辑刻画][在扩充逻辑中，模态构造对任意析取满足分配律
$ lr(chevron.l a chevron.r) or.big_(i in I) f_i equiv or.big_(i in I) lr(chevron.l a chevron.r) f_i. $
在足以索引有关状态与公式的指标层级上，对任意两个标记转移系统及状态都有
$ p_1 <=_S p_2 arrow.l.r.double p_1 <=_(cal(L)_S) p_2 arrow.l.r.double p_1 <=_(cal(E)_S) p_2. $
两种逻辑诱导相同的预序，即模拟预序，且无需像有限假设。若目标系统 $T_2$ 像有限，则 $p_1 <=_S p_2$ 当且仅当每个只使用真命题、二元合取和模态构造的有限正模拟公式在 $(T_1,p_1)$ 成立时也在 $(T_2,p_2)$ 成立，因而二元合取足以替代任意合取。]

#proof[乘积路径与路径对的对应由对路径长度归纳得到：每个乘积转移同时给出系统转移和读取新标记的自动机转移，初态处理首标记。两状态自动机直接记录违例及首次违例；无限执行中若出现违例，截取到首个违例位置便得到有限坏前缀，而无可达终止状态保证有限路径能够延长为无限执行；有限状态空间中的可达目标总有不重复状态的路径，故深度优先搜索可靠且完备。模拟蕴含逻辑预序由结构归纳得到；反之，令 $R$ 由两个状态的理论包含关系组成，若 $(p,q) in R$ 且 $p$ 有动作 $a$ 的后继 $p'$，而 $q$ 没有能与 $p'$ 保持 $R$ 的后继，则对 $q$ 的每个 $a$-后继选取一个在 $p'$ 成立而在该后继不成立的公式并取其合取，于是 $p$ 满足相应的模态公式，故 $q$ 也必须满足，但所得后继又应满足为它选取的公式，产生矛盾；因此 $R$ 本身是模拟关系。结合正逻辑到扩充逻辑的自然嵌入，两种逻辑预序相等。]
#context metadata(counter(page).get().first()) <pages>
