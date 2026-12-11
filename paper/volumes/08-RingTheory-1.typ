#import "/paper/lib/preamble.typ": *
#let unit-label = "环论"
#set document(title: "环论（1/2）——Ring Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[环论（1/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Ring Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 1098 个模块的内容，分为 70 节，涵盖 Mv Polynomial、幂级数、Groebner、Graded Resolution、导子、Laurent Series、Ideal、导出 Morita 理论、Graded Algebra、Ore 局部化、Stanley Reisner、大Cohen-Macaulay、Gorenstein、阿廷、Localization、非交换，等 111 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Mv Polynomial 73 个模块；幂级数 47 个模块；Groebner 41 个模块；Graded Resolution 34 个模块；导子 28 个模块；Laurent Series 28 个模块；Ideal 27 个模块；导出 Morita 理论 26 个模块；Graded Algebra 23 个模块；Ore 局部化 23 个模块；Stanley Reisner 21 个模块；大Cohen-Macaulay 19 个模块；Gorenstein 17 个模块；阿廷 16 个模块；Localization 16 个模块；非交换 16 个模块。]
#pagebreak()
== 进拓扑完备化、添加根与阿廷环

#definition[进完备化与理想约化][
设 $R$ 为交换环，$I$ 为理想，$M$ 为 $R$-模。令
$ hat(M)_I = lim_(n -> infinity) M/I^n M, quad Gamma_I(M) = union.big_(n >= 1) lr(\{ m in M | I^n m = 0 \}) $，
前者是进完备化，后者是 $I$-幂挠子模。称 $M$ 为 $I$-约化的，若
$ lr(\{ m in M | I^2 m = 0 \}) = lr(\{ m in M | I m = 0 \}) $；
称其为 $I$-余约化的，若 $I M = I^2 M$。
]

#theorem[进完备化的结构与伴随][
设 $(I_i)_(i in F)$ 为有限两两互素理想族，令 $J = inter.big_(i in F) I_i$，则
$ hat(R)_J tilde.eq product_(i in F) hat(R)_(I_i) $，
模的相应分解也成立。有限自由模的完备化典范地同构于其与完备环的张量积，有限基仍为基。若 $R$ 为 Noetherian 环，则有限生成模的完备化有限表示且投射维数不增；极大理想收缩为含 $I$ 的极大理想，故
$ op("dim") hat(R)_I <= op("dim") R $，
而 $I subset.eq J(R)$ 时相等。局部极大理想完备化保持深度、Cohen–Macaulay 性及投射维数；在 $J(R)$ 条件下，平坦性可由完备化检测。若 $M$ 为 $I$-余约化模、$N$ 为 $I$-约化模，则有自然同构
$ op("Hom")_R(hat(M)_I, N) tilde.eq op("Hom")_R(M, Gamma_I(N)) $，
并得到 $I$-余约化且进完备的模与 $I$-约化且幂挠的模之间的等价。
]
#proof[逐层应用中国剩余定理、基的线性性与局部化可得结构结论；伴随的两个方向分别由第一层求值和幂挠截断给出。]

对 $f in R[X]$ 记 $A_f = R[X]/(f)$，并对理想 $I$ 与多项式 $g$ 记 $F(I,g) = I R[X] + (g)$。

#theorem[添加根的分解与极大理想][
扩张理想作商及局部化均与添加根相容。若有限多项式族 $(f_i)$ 两两互素，则
$ A_(product_i f_i) tilde.eq product_i A_(f_i) $；
若有限族 $(a_i)$ 的两两差均为单位，则
$ A_(product_i (X-a_i)) tilde.eq product_i R $。
对首一多项式 $g$，以 $g$ 作除法所得余式判定 $F(I,g)$ 及其平方中的成员，并且
$ F(I,g)^2 = F(I^2,g) inter F(I,g^2) $。
此外，$bb(Z)[X]$ 中含首一多项式的理想 $M$ 为极大理想，当且仅当存在素数 $p$ 及首一多项式 $g$，使 $M=(p,g)$ 且 $g$ 模 $p$ 的约化在 $(bb(Z)/p bb(Z))[X]$ 中不可约。
]
#proof[商与局部化的泛性质、中国剩余定理以及首一多项式除法分别给出这些结论。]

以下环均结合且有单位。称模有限余生成，若子模族的交为零时必有有限子族的交仍为零。对有限长度模及简单模族 $Omega$，记 $rho_Omega(M)$ 为同构于 $Omega$ 中某成员的组成因子数。半阿廷模指每个非零商均有非零基座；投射自由模指没有非零投射直和项。交换阿廷局部环称为 Gorenstein 环，若其极大理想基座由一个非零元生成；准 Frobenius 环指阿廷且自内射的交换环。左 CEP 环指每个循环左模均本质嵌入某个投射左模。

#theorem[交换阿廷环的局部结构][
交换阿廷环 $R$ 存在 $e >= 1$，使 $op("Nil")(R)^e=0$，并有典范分解
$ R tilde.eq product_(frak(m) in "Max"(R)) R/frak(m)^e $。
各因子为局部环，且 $R$ 为主理想环当且仅当各因子均为主理想环。局部主理想环的极大理想形如 $(pi)$，每个非零元可唯一写成 $u pi^k$，其理想均形如 $(pi^k)$。若 $(A,frak(m))$ 为阿廷局部环，则
$ Z(A[X]) = op("Nil")(A[X]) = frak(m) A[X] = J(A[X]) $；
当 $frak(m)=(t)$ 时，$Z(A[X])=(C(t))$。交换环为准 Frobenius 环当且仅当它阿廷且每个理想等于其双重零化子；局部情形下，这又等价于 Gorenstein 性。若基座由 $delta$ 生成，则有限生成模 $M$ 为自由模当且仅当
$ lr(\{ x in M | delta x = 0 \}) subset.eq frak(m) M $。
]
#proof[先按幂零根的幂分解，再用主理想链和零化子对合；自由性判别由基座归纳得到。]

#theorem[阿廷模、长度与 CEP][
每个阿廷模 $M$ 均同构于 $U_0 times P$，其中 $U_0$ 投射自由而 $P$ 投射；加入 Noetherian 条件后，投射部分在同构意义下唯一。有限余生成性对嵌入、扩张与有限直积封闭；阿廷模均为半阿廷模。函数 $rho_Omega$ 在短正合列上可加，并满足子模格上的模性恒等式。若非退化双模配对的值双模在两侧均使对偶保持简单性，则有限长度由一侧传到另一侧，子模格反序同构，组成长度相等，正交的 $Omega$-长度互为补数。在左阿廷 $k$-代数上，投射覆盖还给出 $op("Hom")$ 维数等于不可分解重数乘以 $op("End")$ 维数的公式。每个左 CEP 环均为左阿廷环，右 CEP 环的相应结论由对立环得到。
]
#proof[Krull–Schmidt 分解、Jordan–Hölder 定理与正交 Galois 联络给出模论结论；CEP 情形则由循环模的本质嵌入与降链条件推出。]

称环左强 $pi$-正则，若各次幂生成的主左理想链稳定；右侧及双侧条件同理。$pi$-正则指每个 $a$ 满足 $a^n b a^n=a^n$。周期环指每个 $a$ 有 $1<=n<m$ 使 $a^m=a^n$；$pi$-UU 环指每个单位的某个正幂与 $1$ 之差幂零。

#theorem[强 $pi$-正则性与周期性][
在任意环中，左、右及双侧强 $pi$-正则性等价；左阿廷环均强 $pi$-正则。交换环为 $pi$-正则环，当且仅当其 Krull 维数为零，也当且仅当其约化商为 von Neumann 正则环。环为周期环，当且仅当它同时强 $pi$-正则且为 $pi$-UU 环。交换强 $pi$-正则环上的矩阵环仍强 $pi$-正则。
]
#proof[幂链稳定产生交换幂等元与角逆元；素理想判别及单位幂分解给出其余等价。]

例如，$bb(Z)/4 bb(Z)$ 是非半单的阿廷局部 Gorenstein 环，也是 CEP 环，其多项式环的零因子恰为常数多项式 $2$ 生成的理想；$bb(Z)/12 bb(Z)$ 分解为对应于 $(2)$ 与 $(3)$ 的两个局部因子。在 $bb(Z)/2 bb(Z) times bb(Z)$ 中沿 $0 times bb(Z)$ 完备化得到 $bb(Z)/2 bb(Z)$，Krull 维数由 $1$ 降为 $0$。

== Bézout 环、Azumaya 代数与大 Cohen–Macaulay 模

设 $R$ 为交换环；每个有限生成理想均为主理想时，称 $R$ 为 Bézout 环。对 $a,b in R$ 定义整除冒号理想
$ (a:b)=lr(\{u in R | a divides u b\})=(a):(b) $。
它对第一变元反单调、对第二变元单调，且 $(a:b)=R$ 当且仅当 $a divides b$。理想成员与整除性均可由所有极大理想处的局部化检测；Jacobson 根是极大理想的交，有限素避免成立，有限组极大理想可由一个元素分离。局部化保持 Bézout 性，Bézout 整环在素理想处的局部化为赋值环。若极大谱有限，且各极大局部化中任意两元必有一个整除另一个，则对任意 $a,b$ 存在 $c$ 使 $(a,b)=(a+c b)$。

#theorem[Olberding 整体化定理][设 $D$ 为 Krull 维数至多为 $1$ 的整环，且 Jacobson 根非零。则 $D$ 为 Bézout 整环，当且仅当对每个极大理想 $M$，$D_M$ 为赋值环。]

#proof[必要性来自局部化。充分性中，维数至多一保证 $(cal(J)(D):(x))$ 与 $(x)$ 互素；将 $(b:a)$ 与 $(a:b)$ 模 $cal(J)(D)$ 细化为单位分解，再用各 $D_M$ 中的赋值比较，即得每个二元生成理想均为主理想。]

在 Bézout 整环中，不可约元皆为素元；原子性给出唯一分解整环和主理想整环，主理想升链条件也给出主理想整环。例如 $bb(Z)_((2))$ 满足上述准则，而 $bb(Z)[X]$ 不是 Bézout 环，因为 $(2,X)$ 非主理想。

有限生成、投射且为生成元的模称为投射生成元（progenerator）。其迹理想是自然配对 $P^* ⊗_R P -> R$ 的像。对交换环上的有限生成投射模，$P$ 为投射生成元、迹理想为 $R$、作用忠实、忠实平坦，以及各极大理想处的剩余纤维均非零，彼此等价；等价地，也可要求各素理想处的茎纤维非零。该性质对张量积、对偶与基变换封闭。

#definition[可分代数][设 $A$ 为结合 $R$-代数，令 $A^e=A ⊗_R A^"op"$，包络乘法为 $mu(a ⊗ b)=a b$。若存在 $e in A^e$，满足 $mu(e)=1$，且对所有 $a in A$ 均有 $(a ⊗ 1)e=(1 ⊗ a^"op")e$，则称 $A$ 在 $R$ 上可分。]

这等价于包络乘法具有 $A^e$-线性截面、$A$ 作为 $A^e$-模投射、相对一形式具有收缩，或所有双模导子均为内导子。矩阵代数可分，非平凡交换环上的多项式代数不可分；可分性对对立代数及标量塔传递封闭。

#theorem[自同态代数与 Morita 等价][若 $P$ 是交换环 $R$ 上的投射生成元，则 $op("End")_R(P)$ 是中心 Azumaya $R$-代数；函子 $P ⊗_R -$ 与 $op("Hom")_(op("End")_R(P))(P,-)$ 给出 $R$ 与 $op("End")_R(P)$ 的 Morita 等价。此外，每个 Azumaya $R$-代数作为 $R$-模都是投射生成元。]

#proof[有限投射性使包络乘法映射成为双射；迹配对与双中心化子性质给出中心性和 Azumaya 条件，生成元性质则使 Morita 的单位与余单位均为同构。]

设 $(R,frak(m))$ 为 Noetherian 局部环。有限列 $x_1,dots,x_d$ 称为参数系，若 $d=op("dim") R$ 且 $sqrt((x_1,dots,x_d))=frak(m)$。参数系总存在，而 Krull 高度定理表明任何根为 $frak(m)$ 的生成理想所需元素数不少于维数。

#definition[大 Cohen–Macaulay 模][设 $M$ 为 $R$-模。若参数系 $x$ 同时是 $M$-正则列，则称 $M$ 关于 $x$ 为大 Cohen–Macaulay 模；若 $frak(m)M != M$ 且每个参数系均为弱 $M$-正则列，则称 $M$ 为平衡大 Cohen–Macaulay 模；若 $op("depth")_R M=op("dim") R$，则称 $M$ 具有最大深度。]

对任意交换局部环和任意模，若 $x_1,dots,x_n$ 是弱正则列，则
$ op("depth")_R (M/(x_1,dots,x_n)M)+n=op("depth")_R M $。
因此大 Cohen–Macaulay 模及平衡大 Cohen–Macaulay 模均具有最大深度。对 Noetherian 局部环上的有限生成模，经典极大 Cohen–Macaulay 性、平衡大 Cohen–Macaulay 性、对某一参数系的大 Cohen–Macaulay 性以及最大深度彼此等价；正则局部环上的有限生成最大深度模是自由模。

代数修改对每个关系 $x_i b=sum_(j<i)x_j c_j$ 添入变量并迭代取余极限，使给定参数系弱正则。余极限中的有限关系可下降为有限修改见证，其分母指数与近似正则元无关。平衡大 Cohen–Macaulay 模还满足单项式冒号捕获：
$ (product_(i=1)^d x_i)^t m in (x_1^(t+1),dots,x_d^(t+1))M <=> m in (x_1,dots,x_d)M $，
从而给出 Cohen–Macaulay 局部环的单项式猜想基例。

称 $R$-代数 $S$ 线性分裂，若单位映射具有 $R$-线性左逆；等价地，存在 $R$-线性形式 $phi:S->R$ 使 $phi(1)=1$。若每个标量扩张 $M->S ⊗_R M$ 均单射，则称 $S$ 纯；若每个理想的扩张再收缩后仍为原理想，则称结构映射循环纯。

混合特征正则局部环可经保持极大理想与混合特征的忠实平坦完备正则扩张使剩余域完美。完美剩余域情形具有统一 Cohen 表示；由 $delta(X_n)=X_(n+1)$ 生成的棱镜方程逐级给出具有共同单项式基的自由阶段。其逆极限、完美化与完备化保持无挠性，并把模 $t$ 的忠实平坦性提升到模 $t^N$，由此得到 $p$-完全忠实平坦的完美oid塔，其中含有 $p$ 的单位倍数的相容 $p$ 次根。

#theorem[André 直接和因子定理][设 $R$ 为交换正则环，$S$ 为模有限交换 $R$-代数，且结构映射 $R->S$ 单射。则 $S$ 在 $R$ 上线性分裂。]

#proof[等特征零的正则整环和任意特征的离散赋值环可直接处理。一般情形经局部化、完备化及剩余域完善化归入上述混合特征构造。André 引理在完美oid扩张的倾斜中提升元素，$p$ 次分式塔与首一多项式分裂提供所需根，整闭包分母界最终给出线性收缩。]

线性分裂推出纯，纯推出循环纯，而忠实平坦扩张也是纯的；此时结构映射在局部上同调与 $"Ext"$ 上诱导单射，并有 $op("depth")_R S <= op("depth")_R R$。模有限的尖点扩张 $bb(Q)[X^2,X^3] arrow.r.hook bb(Q)[X]$ 因底环非正则而不分裂；$bb(Z) arrow.r.hook bb(Q)$ 与 $bb(Z)->bb(F)_2$ 分别说明模有限性和单射性不可省略。

== Cohen–Macaulay 模与环的判别和构造

设 $R$ 为交换环，$M,N$ 为 $R$-模，$phi : M -> R$ 为线性泛函。系数 Koszul 复形 $K(phi;N)$ 的第 $n$ 个链模是 $Lambda^n M$ 与 $N$ 的张量积，微分是 $d_n^phi$ 与 $"id"_N$ 的张量；相邻微分复合为零，构造对两个变量函子化。

#theorem[系数 Koszul 同调][有 $H_0(K(phi;N)) tilde.eq N/((op("im")phi)N)$。对每个 $m$，外乘 $m$ 是 $phi(m)"id"$ 的链零同伦，故 $op("im")phi$ 与 $op("Ann")_R N$ 消去各次同调；二者互素时同调全为零。若 $M$ 射影，系数模的短正合列诱导同调长正合列。]
#proof[零次边界在自然识别下就是 $phi$ 对零次外幂的作用。外乘同伦恒等式来自外代数的分级 Leibniz 法则；射影性使张量保持短正合列，再由蛇引理得到长正合列。]

单位系数约化为普通 Koszul 复形，二元系数直积对应复形直和，重新编号有限序列不改变同调。

设 $R$ 为诺特环，$M$ 为有限生成 $R$-模；若每个素理想 $p$ 处的 $M_p$ 都是 $R_p$ 上的 Cohen–Macaulay 模，则称 $M$ 全局 Cohen–Macaulay。在诺特环上，素理想、极大理想、支撑中的极大理想及所有 $n$ 的通常 Serre 条件给出同一刻画；此性质对线性等价、局部化、满射换环和弱正则序列取商保持。

称理想 $I$ 非混合，若 $op("Ass")_R(R/I)=op("Min")(I)$；若它非混合且伴随素理想高度均为 $k$，则称高度非混合。诺特环上，非混合等价于 $R/I$ 满足通常的 $(S_1)$。称有限非零且投射维数有限的模 $M$ 完美，若 $op("grade")_R(op("Ann")_R M,R)=op("pd")_R M$；理想 $I$ 完美是指 $R/I$ 完美。

#theorem[Macaulay 非混合性][若 $R$ 为 Cohen–Macaulay 环，则 $op("grade")_R(I,R)=op("ht")I$。若真理想 $I=(x_1,dots,x_r)$ 满足 $r<=op("ht")I$，则 $I$ 高度非混合且 $R/I$ 为 Cohen–Macaulay 环。若 $R$ 局部，则 $op("ht")I+op("dim")(R/I)=op("dim")R$。]
#proof[逐素理想局部化并应用高度—深度等式；Krull 高度定理及正则序列给出非混合性，维数公式随之成立。]

#theorem[完美模的判别][若 $R$ 诺特，$M$ 有限非零且投射维数有限，则 $op("grade")_R(op("Ann")_R M,R)<=op("pd")_R M$。在 Cohen–Macaulay 局部环上，有 $op("pd")_R M+op("depth")_R M=op("dim")R$，且 $M$ 为 Cohen–Macaulay 模、$M$ 完美以及 $op("ht")(op("Ann")_R M)=op("pd")_R M$ 三者等价。在 Cohen–Macaulay 环上，完美模全局 Cohen–Macaulay，其零化子高度非混合；完美理想非混合且其商环 Cohen–Macaulay。]
#proof[Rees 不等式给出 grade 界；局部情形结合 Auslander–Buchsbaum 公式及 grade—高度等式。逐素理想局部化得到全局结论。]

正则序列生成的理想均为完美理想。整同态以及模有限同态在局部环之间自动是局部同态。

#theorem[Hironaka 奇迹平坦性][设 $A->B$ 为诺特局部环的局部同态且 $A$ 正则。则 $B$ 为 Cohen–Macaulay 环且 $op("dim")B=op("dim")A+op("dim")(B/(frak(m)_A B))$，当且仅当 $B$ 在 $A$ 上平坦且闭纤维 Cohen–Macaulay。若 $B$ 是有限 $A$-模且同态单射，则 $B$ Cohen–Macaulay 当且仅当 $B$ 是自由 $A$-模。对正则环上的模有限代数，若每个极大理想与其收缩等高，则 Cohen–Macaulay、射影与平坦等价；正则整环上的模有限无挠代数自动满足此条件。]
#proof[正则局部环是 Cohen–Macaulay 环，平坦情形的深度与维数公式给出闭纤维判别；有限平坦模在局部环上自由。全局结论逐极大理想局部化，正规性与下降定理给出高度条件。]

#theorem[平坦基变换与下降][平坦局部同态满足标量扩张的深度公式、支撑维数加法及模的局部 Cohen–Macaulay 等价。沿具有相应 Serre 纤维的平坦诺特代数，$(S_n)$ 上升；沿具有 Cohen–Macaulay 素纤维者，全局 Cohen–Macaulay 性上升。忠实平坦下降 $(S_n)$、$(R_n)$、全局 Cohen–Macaulay 模及 Cohen–Macaulay 环。]
#proof[平坦深度公式在局部化后给出上升；忠实平坦性使局部性质可沿下降检验。]

对诺特局部环，$frak(m)$-进完备化不改变 Cohen–Macaulay 性；有限变量多项式环、Laurent 多项式环、有限变量形式幂级数环及有限直积均有双向保持性。模有限自由代数保持 Cohen–Macaulay 性，且 Cohen–Macaulay 环均为普遍悬链环。

称 $R$ 等维，若每个极小素理想 $p$ 均满足 $op("dim")(R/p)=op("dim")R$。连通的 Cohen–Macaulay 有限生成域代数等维且 $"Spec"R$ 纯维；任意 Cohen–Macaulay 有限生成域代数均分解为有限个非平凡、等维、连通的 Cohen–Macaulay 代数之积。

由 $p$ 条 $bb(Q)$-线性无关射线生成的单纯仿射半群环维数为 $p$。模有限自由的多项式代数扩张保持 Cohen–Macaulay 性；若半群环 Cohen–Macaulay，则满足 Goto–Suzuki–Watanabe 的 Grothendieck 群必要条件。二次 Veronese 半群环 Cohen–Macaulay，而四次曲线半群环不是。

在域上的有限变量多项式环中，正权齐次真理想包含于变量生成的无关理想，其极小素理想仍齐次。若满射特化 $phi:K[sigma]->K[tau]$ 的核包含于源环的无关理想，且目标环的无关理想包含于 $phi(I)$ 的根，则对正权齐次理想 $I$ 有 $abs(tau)<=op("ht")I$ 及 $abs(tau)<=op("grade")(I,K[sigma])$。变量特化的核由至多 $abs(sigma)-abs(tau)$ 个元素生成；满高度正权齐次序列全局正则。

若对每个素理想 $p$ 均有 $min(n,op("dim")R_p)<=op("depth")_(R_p)M_p$，则称 $M$ 满足环境环维数条件 $(S_n)$。

#theorem[环境 Serre 条件][环境条件蕴含支撑维数版条件；对正则模 $R$，二者相同。诺特环上，环境 $(S_1)$ 等价于 $op("Ass")_R M subset.eq op("Min")R$；有限模满足所有环境 $(S_n)$，当且仅当每个 $M_p$ 都是极大 Cohen–Macaulay 模。正则环满足所有环境条件，而 $bb(Z)/2bb(Z)$ 在 $bb(Z)$ 上满足通常的 $(S_1)$，却不满足环境 $(S_1)$。]
#proof[比较支撑维数与环境环维数并逐素理想局部化即可；关于 $(S_1)$ 的结论由伴随素理想的刻画得到。]

例如，在 $bb(Q)[x_0,x_1]$ 中，$(x_0,x_1)$ 与 $(x_0x_1)$ 分别以高度 $2$、$1$ 高度非混合；$J=(x_0^2,x_0x_1)$ 有嵌入素理想 $(x_0,x_1)$，故既非混合也不完美。序列 $x_0^2+x_1x_3,x_1^2,x_2^2$ 在 $bb(Q)[x_0,x_1,x_2,x_3]$ 中全局正则，而 $bb(Q)[x]times bb(Q)$ 虽 Cohen–Macaulay 却不等维。

== 相干环、完全交与带对合环中的核逆

设 $R$ 为环。模称为相干，是指它有限生成且每个有限生成子模均有限表示；左相干环则要求每个有限生成左理想有限表示。

#definition[基数生成与基数相干][设 $alpha$ 为基数，$M$ 为左 $R$-模。若 $M$ 由一个基数小于 $alpha$ 的集合生成，则称其为 $alpha$-生成；若存在 $abs(I)<alpha$、$abs(J)<alpha$ 及自由模表示
$ R^{(J)} arrow.r R^{(I)} arrow.r.twohead M arrow.r 0 $
则称其为 $alpha$-可表示。环 $R$ 称为 $alpha$-相干，如果每个 $alpha$-生成左模均 $alpha$-可表示；若只要求 $alpha$-可表示模的 $alpha$-生成子模或 $alpha$-生成左理想可表示，则分别称为子模 $alpha$-相干与理想 $alpha$-相干。当 $alpha=aleph_0$ 时，它们分别是有限生成与有限表示。]

#theorem[相干性的判别与下降][若 $alpha$ 为正则基数，则 $R$ 为 $alpha$-相干当且仅当每个左理想均 $alpha$-生成。特别地，$aleph_0$-相干等价于左诺特，理想 $aleph_0$-相干等价于左相干。交换环的 Chase 判别是：任意两个有限生成理想的交以及每个元素的零化子均有限生成，当且仅当环相干；有限直积环的左相干性逐因子成立。若 $S$ 为忠实平坦 $R$-代数，则有限表示在基变换下保持并下降，相干模与相干环亦下降。在交换情形，若 $s subset.eq R$ 生成单位理想，则模或环的相干性可由所有 $g in s$ 对应的局部化检验。]

#proof[正则情形由自由表示和 Schanuel 引理得到。下降先处理有限表示，再下降有限生成子模的关系；局部性则把生成元和关系在覆盖上粘合。Chase 判别与直积结论归结为理想上的直接计算。]

特别地，多项式环相干推出底环相干。相干环上，相干模的有限生成子模对单个元素的消去理想仍相干；交换情形可把该元素换成有限生成子模。

左遗传环要求射影模的每个子模射影，左半遗传环只要求有限生成子模射影。Kaplansky 定理把前者等价于所有左理想射影，把后者等价于所有有限生成左理想射影，故左遗传推出左半遗传，再推出左相干；在左诺特环上前两者等价。

#lemma[平坦基变换下的扩张群][设 $R$ 为诺特交换环，$A$ 为平坦 $R$-代数，$M$ 为有限生成 $R$-模，$N$ 为任意 $R$-模。则对每个 $i>=0$，典范 $A$-线性映射
$ A times.o_R op("Ext")_R^i(M,N) arrow.r op("Ext")_A^i(A times.o_R M,A times.o_R N) $
为满射，因而 $op("Ext")_R^i(M,N)=0$ 推出基变换后的扩张群消失。]

#proof[取由有限生成自由模组成的投射分解；平坦性保持张量后的正合性，再比较所得复形。]

#definition[带对合环中的广义逆][设 $R$ 为含幺环，并带反乘法的对合 $star$。若 $a y a=a$ 且 $(a y)^star=a y$，称 $y$ 为 $a$ 的 $lr(\{1,3\})$-逆；若改为 $(y a)^star=y a$，则称 $lr(\{1,4\})$-逆。Moore–Penrose 逆同时满足 $a y a=a$、$y a y=y$ 及两个乘积自伴。核逆 $x$ 满足
$ a x a=a, quad x a x=x, quad (a x)^star=a x, quad x a^2=a, quad a x^2=x. $
当 $m>=1$ 时，指数 $m$ 的伪核逆满足
$ x a^(m+1)=a^m, quad a x^2=x, quad (a x)^star=a x. $
对偶定义由星运算交换左右得到。星投影满足 $p^2=p=p^star$，部分等距元满足 $a a^star a=a$。群逆是指标为 $1$ 的 Drazin 逆，Drazin 逆记为 $a^D$；正 Drazin 指标是存在 Drazin 逆的最小正指数，伪核指标是可行的最小指数。EP 元是群逆与 Moore–Penrose 逆均存在且相同的元；若某个正幂为 EP 元，则称 $star$-DMP 元。强 EP 元还要求 $a^star$ 等于这个公共逆。]

#theorem[核逆、伪核逆与 EP 元素][Moore–Penrose 逆唯一，且其存在等价于同时存在 $lr(\{1,3\})$-逆与 $lr(\{1,4\})$-逆。核逆唯一；$x$ 为 $a$ 的核逆当且仅当
$ (a x)^star=a x, quad x a^2=a, quad a x^2=x. $
元素 $a$ 核可逆当且仅当它群可逆且 $lr(\{1,3\})$-可逆；若 $d$ 为群逆而 $y$ 为 $lr(\{1,3\})$-逆，则 $d a y$ 为核逆。对 $k>=m>=1$，伪核指标为 $m$ 当且仅当正 Drazin 指标为 $m$ 且 $a^k$ 为 $lr(\{1,3\})$-可逆；若 $d$ 为指标 $m$ 的 Drazin 逆而 $z$ 为 $a^k$ 的 $lr(\{1,3\})$-逆，则 $d a^k z$ 为指数 $m$ 的伪核逆。EP 元均核可逆，且群逆、Moore–Penrose 逆与核逆相同；强 EP 当且仅当 EP 且为部分等距元。在含幺环中，$lr(\{1,3\})$-可逆还等价于 $R a=R a^star a$；核可逆等价于存在星投影 $p$，使 $p a=0$ 且 $a+p$ 可逆。星运算保持 Moore–Penrose、Drazin 与 EP 性质，并互换核逆与对偶核逆。]

#proof[三式判别由定义直接约化，唯一性和分解公式来自群逆与星投影的唯一性。伪核情形反复使用幂吸收恒等式；EP 判别则比较谱投影与星投影。]

若 $a,b$ 均 Drazin 可逆且 $a b=b a=0$，则 $(a+b)^D=a^D+b^D$；对可交换的 Drazin 可逆元，$a+b$ 的 Drazin 可逆性等价于 $1+a^D b$ 的 Drazin 可逆性。$star$-DMP 性质对正幂、星运算、交换乘积及正交和稳定，并有相应的交换扰动判别。

设 $A$ 为交换环，$f$ 为非零因子，$B=A/(f)$，则 $B$-模 $M$（视为 $A$-模）的投射分解给出 Eisenbud 算子
$ eta in op("Ext")_B^2(M,M). $
对任意 $B$-模 $N$，当 $j>=2$ 且 $op("Ext")_A^(j+1)(M,N)=0$ 时，以 $eta$ 预复合在 $op("Ext")_B^j(M,N)$ 上单射；该构造自然，并可作 Yoneda 幂。

#theorem[完全交的自扩张消失][设 $S$ 为正则局部环，$f_1,dots,f_(n+1)$ 为正则序列，$R=S/(f_1,dots,f_(n+1))$。若 $M$ 为 $R$-模且 $op("Ext")_R^(2(n+1))(M,M)=0$，则 $op("pd")_R M < infinity$。]

#proof[逐次对正则序列应用上述算子，自然性给出次数为 $2(n+1)$ 的 Yoneda 幂。正则局部环的高次扩张群消失，故若 $M$ 的投射维数无限，该幂必非零，与假设矛盾。]

例如，整数环上的可数无穷变量多项式环相干而非诺特环；$bb(Z)/4bb(Z)$ 相干而非半遗传；可数个 $bb(Q)$ 的直积半遗传而非遗传。在二阶矩阵的转置对合下，有理数域上的 $op("diag")(2,0)$ 是 EP 元而非强 EP 元，整数环上的 $e_(1 2)$ 是部分等距元而非群可逆元。

== Dedekind 整环的局部结构、分解理论与次上同调

记 $"Max"(D)$ 为整环 $D$ 的非零极大理想集。对 $S subset "Max"(D)$，交环 $T_S=inter.big_(M in S)D_M$；Dedekind 整环的交环均整闭。

#definition[几乎 Dedekind 整环与局部赋值][若每个 $M in "Max"(D)$ 的 $D_M$ 均为离散赋值环，则称 $D$ 为几乎 Dedekind 整环。对理想 $I$ 令 $v_M(I)=op("sup") lr(\{ k in bb(N) | I subset M^k \})$；在 Dedekind 整环中，此值是 $M$ 在 $I$ 素分解中的重数。]

临界极大理想要求含于它的每个有限生成理想落在某个极大理想的平方中；根临界极大理想不含非零有限生成根理想。SP-整环的每个非零理想是根理想的有限乘积。临界谱及其高阶版本沿序数迭代，并在某个后继阶稳定；首次为空定义 SP-秩。非域的几乎 Dedekind SP-整环秩为 $1$；存在永不归空的临界序列，也有极大理想兼具根临界、全部 $n$-临界与 $omega$-临界性的非 Noetherian 赋值整环。

#theorem[结构刻画][对交换整环 $A$，下列条件等价：$A$ 为 Dedekind 整环；$A$ 为具有有限极大特征的几乎 Dedekind 整环；$op("gldim") A<=1$。有限极大特征是指每个非零元只属于有限多个非零极大理想。若 $A$ 不是域，则 $op("gldim") A=1$。]

#proof[有限极大特征使几乎 Dedekind 整环成为 Noetherian 整环，反向则由主理想的有限素分解得到。整体维数部分归结为射影理想的对偶基刻画和循环模的维数移位。]

此外，对 Dedekind 整环 $A$ 及非零极大理想 $m$，有 $abs(A)<=abs(A/m)^(aleph_0)$；若 $A/m$ 有限，则 $abs(A)<=2^(aleph_0)$。若 $D$ 有无穷多个极大理想，则剩余商有限且大小有界的高度一素理想只有有限多个；利用高次同余可将有限个首一多项式同时替换为同次数、在分式域上两两不相伴的不可约多项式，并保持截断赋值。

设 $R$ 为 Dedekind 整环，$W$ 为非零元乘法子幺半群，$B=W^(-1)R$。

#theorem[Nagata 局部化定理][理想扩张诱导满同态 $"Cl"(R) arrow.r.twohead "Cl"(B)$，其核由与 $W$ 相交的高度一素理想的类生成；故
$ "Cl"(B) tilde.eq frac("Cl"(R), chevron.l [p] | p inter W != emptyset chevron.r) $。]

#proof[非零理想从 $B$ 收缩后再扩张即可复原，而与 $W$ 相交的素理想在局部化中消失。]

若这些素理想均为主理想，则扩张为同构；若 $W$ 含于单位和素元生成的子幺半群，则主理想整环性与唯一分解性同时保持。在 $bb(Z)[sqrt(-5)]$ 中，倒置 $2$ 得到主理想整环，倒置素元 $11$ 则不能。

在交换幺半群中，成员皆不可约且乘积与 $x$ 相伴的多重集称为 $x$ 的不可约分解，长度集合记为 $cal(L)(x)$。对含零幺半群，原子性要求每个非零非单位可作不可约分解；半阶乘性要求等积分解等长。按置换与相伴关系得到分解类；绝对不可约原子是本身不可约且各幂均唯一分解者，在可消去情形中素元皆如此。元素弹性为 $rho(x)=op("sup")_(n,m in cal(L)(x))n/m$，幺半群弹性取所有非零非单位的上确界。零和序列的总和为零，不能分成两个非空不交零和子序列者称为极小；有限加法阿贝尔群的 $D(G)$ 是极小零和序列长度的上确界，一般情形允许取值无穷。前缀和给出 $D(G)<=abs(G)$，且长度至少为 $D(G)$ 的序列含非空零和子序列。Zaks 长度 $ell(x)=op("inf")cal(L)(x)$ 在半阶乘整环的分式域上诱导与表示无关的边界赋值 $w_R(a/b)=ell(a)-ell(b)$。

#theorem[类群与分解][设 $R$ 为有限类群 Dedekind 整环，并将类群视为加法群。则 $rho(R)<=op("max")lr(\{1,D("Cl"(R))/2\})$，且 $abs("Cl"(R))<=2$ 时 $R$ 半阶乘。若每个非零理想类均含高度一素理想，则上式取等号，且 $R$ 半阶乘当且仅当 $abs("Cl"(R))<=2$。]

#proof[主理想的素分解给出类群零和序列，不可约性与零和序列的不可分裂性对应。Davenport 常数控制长度，边界赋值给出类数至多为二时的充分性。]

特别地，唯一分解整环、主理想整环、平凡类群与 $D("Cl"(R))=1$ 等价；$bb(Z)$ 是弹性为 $1$ 的半阶乘整环。

对交换 $R$-代数 $S$，导子 $f=(R:S)=lr(\{x in S | forall y in S, y x in op("im")(R arrow.r S)\})$ 是包含于 $R$ 之像的最大理想。Coykendall 转移定理在 $R$ 半阶乘、$T$ 为嵌入其分式域的整 $R$-代数及有限类群 Dedekind 整环、$(T/f)^times$ 有限并满足相应边界赋值条件时，推出 $T$ 半阶乘。

设 $K$ 为 $R$ 的分式域。对 $K$-向量空间中的满 $R$-格 $Lambda$ 及 $K$-基 $b$，由格中元组行列式生成的分数理想记为 $op("det")_b(Lambda)$，其类为 Steinitz 类。满格自由当且仅当该类平凡，有限生成模的结构由伪基描述。

#proposition[Steinitz–Artin 公式][设 $A subset B$ 为 Dedekind 整环的有限可分扩张，分式域为 $K subset L$，并令 $Lambda=B$ 为 $L$ 中的 $A$-格。若 $b$ 为 $L$ 的 $K$-基，则
$ op("relDisc")(A,B)=op("disc")_K(b)A thin op("det")_b(Lambda)^2 $。]

#proof[伪基的迹矩阵行列式公式将相对判别式分解为基判别式与格行列式理想的平方；数域情形取整数环即可。]

设 $R$ 为交换半环，$A$ 为 $R$-半环，$B$ 为交换 $R$-代数，且 $epsilon:B arrow.r A$ 的像与 $A$ 逐元交换。代数三元组 $(R,A,B,epsilon)$ 的第 $n$ 个次张量含 $n+1$ 个 $A$ 因子和 $n(n+1)/2$ 个 $B$ 因子；以 $R$-模 $M$ 为系数的次上链是这些张量到 $M$ 的 $R$-线性映射，余面、循环旋转与额外退化给出相应复形。

#theorem[次上同调的基本性质][这些复形定义 $"HH"^n(A,B,epsilon;M)$ 与 $"HC"^n(A,B,epsilon;M)$，并给出 Connes 型次 SBI 长正合列及有理周期算子。]

#proof[余面和旋转满足单纯与循环恒等式，额外退化给出周期结构。]

取典范三元组 $(R,A,R,"id")$ 时，次张量退化为通常的张量，因而分别得到通常的 Hochschild 上同调与循环上同调。

== 深度不变量与 $delta$-环

设 $R$ 为交换环。对 $R$-模 $N,M$，令
$ op("depth")_R(N,M) = op("inf") lr(\{ i in bb(N) | op("Ext")_R^i(N,M) != 0 \}) $，
不存在这样的次数时取 $infinity$。对理想 $I$，定义
$ op("grade")_I(M) = op("depth")_R(R/I,M) $；在局部环 $(R,frak(m))$ 上，以剩余域 $k=R/frak(m)$ 代替 $R/I$，所得即局部深度。

固定素数 $p$。交换环 $A$ 上的 $delta$-结构是一个 $p$-导数 $delta:A->A$，满足 $delta(1)=0$、
$ delta(x+y) = delta(x)+delta(y)+frac(x^p+y^p-(x+y)^p,p) $
以及
$ delta(x y) = x^p delta(y)+y^p delta(x)+p delta(x) delta(y) $，
其中除以 $p$ 表示相应的整系数多项式。其相伴的 Frobenius 提升
$ phi(x)=x^p+p delta(x) $
是环自同态。满足 $delta(x)=0$ 的元素称为秩一元素或 $delta$-常值元素，它们构成乘法子幺半群。

#proposition[深度的精确公式][
设 $0 -> X_1 -> X_2 -> X_3 -> 0$ 为短正合列，并记
$d_i=op("depth")_R(N,X_i)$。若 $d_3<d_2$，则 $d_1=d_3+1$；若 $d_1 != d_3+1$，则
$d_2=op("min")(d_1,d_3)$。第一变元有相应的逆变结论。若 $r in I$ 对 $M$ 正则，则
$ op("grade")_I(M/r M)+1=op("grade")_I(M) $；对含于 $I$ 的弱 $M$-正则列逐项迭代，并得到 Northcott 不等式。任意交换环上，$op("grade")_I(M)=0$ 当且仅当存在非零映射 $R/I -> M$，也当且仅当 $I$-挠子模非零。若 $R$ 诺特且 $M$ 有限生成，则
$ op("grade")_I(M)=op("inf")_(frak(p) supset.eq I) op("depth")_(R_frak(p)) M_frak(p) $；
此外，级只依赖于理想的根，并对有限交取下确界。
]

#proof[
短正合列诱导的 Ext 长正合列迫使严格不等式处的相邻非零项对齐，并给出非消去情形下的下确界公式。乘以正则元的短正合列给出级的逐次下降。在 $1+I$ 处取值给出零级判据，而局部整体公式由有限第一变元的 Ext 与局部化交换得到。
]

具体地，若 $R$ 诺特且 $N$ 有限生成，则对任意乘法子幺半群 $S$ 有典范同构
$ S^(-1)op("Ext")_R^i(N,M) equiv op("Ext")_(S^(-1)R)^i(S^(-1)N,S^(-1)M) $，
从而相对深度等于各极大理想处局部相对深度的下确界。任意指标集 $J$ 上有
$ op("depth")_R(N,product_(j in J)M_j)=op("inf")_(j in J)op("depth")_R(N,M_j) $，
$ op("depth")_R(product.co_(j in J)N_j,M)=op("inf")_(j in J)op("depth")_R(N_j,M) $；
诺特环上有限生成的 $N$ 还允许在第二变元取任意直和。任意交换环上还有
$ op("min")(2,op("depth")_R(N,M)) <= op("depth")_R(N,op("Hom")_R(L,M)) $。
局部上同调满足 $H_I^0(M)$ 同构于 $I$-幂挠子模，各 $H_I^i(M)$ 均为 $I$-幂挠，且短正合列诱导协变长正合列。诺特情形下
$ op("grade")_I(M)=op("inf") lr(\{ i | H_I^i(M) != 0 \}) $。

#proposition[$delta$-环的局部化][
设 $B$ 是 $delta$-环 $A$ 关于乘法子幺半群 $S$ 的局部化。若每个 $phi(s)$ 在 $B$ 中的像均为单位，则 $B$ 上存在唯一使典范映射 $A -> B$ 成为 $delta$-同态的 $delta$-结构，并且
$ delta(a/s)=phi(s)^(-1)lr((delta(a)-(a/s)^p delta(s))) $，
$ phi(a/s)=phi(a)phi(s)^(-1) $。
从 $B$ 到任意 $delta$-环 $C$ 的 $delta$-同态，与把 $S$ 映入 $C$ 的单位的 $delta$-同态 $A -> C$ 一一对应。该条件在 $S$ 被 $phi$ 保持、$S$ 由秩一元素组成，或 $p$ 属于 $B$ 的 Jacobson 根时成立；特别地，它适用于素理想包含 $p$ 时的局部化。
]

#proof[
分式公式对局部化关系相容，因为 $phi(s)$ 均为单位；将其代回 $delta$ 的加法与乘法关系即可验证结构。唯一性由分式的唯一表示及典范映射与 $delta$ 交换得到，而提升的存在性给出泛性质。
]

对单位 $u$ 有
$ delta(u^(-1))=-phi(u)^(-1)(u^(-1))^p delta(u) $。
二截 Witt 向量 $W_2(B)$ 中的 $(x_0,x_1)$ 为单位，当且仅当 $x_0$ 与 $x_0^p+p x_1$ 均为单位。

在局部环上，令 $op("Soc")_R(M)$ 为被 $frak(m)$ 消去的元素组成的子模，则
$ op("Hom")_R(k,M) equiv op("Soc")_R(M) $，且深度为零当且仅当该子模非零。定义第 $i$ 个 Bass 数为
$ mu_i(frak(m),M)=op("dim")_k op("Ext")_R^i(k,M) $；
当深度有限时，模的型为该深度处的 Bass 数，否则取零。诺特环称为 Iwanaga–Gorenstein 环，当且仅当 $R$ 作为自身模的内射维数有限。

#theorem[Bass–Ischebeck–Gorenstein 刻画][
设 $R$ 为诺特局部环，$M,N$ 为有限生成模。若 $op("injdim")_R M=r<infinity$ 且 $op("depth")_R N=t<infinity$，则 $t<=r$，
$op("Ext")_R^i(N,M)=0$ 对 $i>r-t$ 成立，而 $op("Ext")_R^(r-t)(N,M) != 0$。非零有限生成模若内射维数有限，则
$op("injdim")_R M=op("depth")_R R$。
若 $x in frak(m)$ 对 $M$ 正则，则
$mu_i^R(M/x M)=mu_i^R(M)+mu_(i+1)^R(M)$，故型在正则商下不变。若 $x$ 同时对 $R$ 与 $M$ 正则，则 Rees 换环同构给出
$ op("Ext")_(R/(x))^i(X,M/x M) equiv op("Ext")_R^(i+1)(X,M) $，
并推出 $mu_i^(R/(x))(M/x M)=mu_(i+1)^R(M)$ 及
$op("injdim")_(R/(x))(M/x M)+1=op("injdim")_R M$。
若 $op("dim") R=d$，则 $R$ 为 Iwanaga–Gorenstein 环，当且仅当 $op("injdim")_R R=d$，也当且仅当 $R$ 为 Cohen–Macaulay 环且 $r(R)=1$。
]

#proof[
Rees 同构来自正则元短正合列，并在剩余域上取维数得到 Bass 数移位。正则商的长正合列给出 Bass 数加法公式。Ischebeck 定理与 Bass 公式由 Bass 数对内射维数的消失判据推出，Gorenstein 刻画再结合维数下界与型一条件。
]

同态模深度界是尖锐的：令
$R_3=K[X_0,X_1,X_2]_(X_0,X_1,X_2)$，并令 $C$ 为把 $1$ 送到 $(X_0,X_1,X_2)$ 的映射 $R_3 -> R_3^3$ 的余核，则 $op("depth")_(R_3)R_3=3$，而其对偶的深度为 $2$。若 $T$ 是 $R$ 对有限生成模 $M$ 的平凡平方零扩张，则有限生成 $T$-模限制到 $R$ 后深度不变，且
$op("depth")_T T=op("min")(op("depth")_R R,op("depth")_R M)$；$T$ 为 Cohen–Macaulay 环当且仅当 $R$ 如此且 $op("dim") R<=op("depth")_R M$。例如 $bb(Z)/4bb(Z)$ 是零维 Iwanaga–Gorenstein 环，而有理数域对二维向量空间的平凡平方零扩张是型为 $2$ 的 Cohen–Macaulay 局部环，却不是 Iwanaga–Gorenstein 环。

若 $p$ 属于 $A$ 的 Jacobson 根，则每个幂等元均满足 $delta(e)=0$。在 $bb(Q) times bb(Q)$ 上取交换坐标的 Frobenius 提升时，$e=(1,0)$ 满足 $delta(e)=(-p^(-1),p^(-1))$，说明该条件是尖锐的。对任意 $delta$-环 $R$，对偶数 $R[epsilon]/(epsilon^2)$ 有自然结构
$delta(a+b epsilon)=delta(a)-a^(p-1)b epsilon$，
其 Frobenius 提升为 $phi(a+b epsilon)=phi(a)$；标量嵌入、投影及无穷小缩放均提升为 $delta$-同态。若 $phi=op("id")_R$，则另有由 $c in R$ 参数化的结构，其提升为 $a+b epsilon arrow.r a+p c b epsilon$。整数环对 $bb(F)_p$ 的平凡平方零扩张具有由 $u in bb(F)_p$ 参数化的结构
$delta_u(a+b epsilon)=delta(a)+(u-a^(p-1))b epsilon$；
它们具有相同的 Frobenius 提升 $a+b epsilon arrow.r a$，说明在有 $p$-挠时，Frobenius 提升不能唯一决定 $delta$-结构。

== 微分理想、微分多项式与 Wronskian

设 $R$ 为交换环，$A$ 为交换 $R$-代数，$D$ 为 $R$-导子，即 $D(a b)=D(a)b+a D(b)$。理想 $I$ 若满足 $a in I => D(a) in I$，称为 $D$-微分理想。对子集 $s$，令
$ [s]_D=op("span")lr(\{D^n(x) | x in s,\ n in bb(N)\}) $；
对理想 $I$，令
$ I_D=lr(\{a in A | forall n in bb(N),\ D^n(a) in I\}) $。
前者是包含 $s$ 的最小微分理想，后者是包含于 $I$ 的最大微分理想。

#lemma[微分理想的稳定性][微分理想对任意交、积、自然幂以及交换环中的理想商封闭，并沿保持导子的环同态拉回。商代数上的诱导导子与局部化上的延拓均唯一；后一延拓满足
$ D_S(a/s)=frac(s D(a)-a D(s),s^2). $]
#proof[反复应用 Leibniz 法则即可得到各封闭性。商与局部化上的存在性分别由微分核的包含关系和局部化的泛性质给出，唯一性则由生成元上的取值决定。]

称既为素理想又为微分理想者为微分素理想；称对微分理想之积具有素性者为素微分理想。Keigher 闭包定义为微分核的根式。在交换 $bb(Q)$-代数上，微分理想的根式仍为微分理想，素理想的微分核为微分素理想，微分理想上的极小素理想均为微分素理想，而与乘法子幺半群不交的极大微分理想是通常的素理想；根式也等于包含它的所有微分素理想之交。若代数还是 Noetherian 的，则两种素性等价。

若非平凡微分环没有非零真微分理想，则称其为简单微分环。商环简单当且仅当所商理想是极大微分理想；简单微分环的常数子环 $A^D=lr(\{a in A | D(a)=0\})$ 是域，而简单微分 $bb(Q)$-代数必为整环。特征零域上的 $K[X]$ 对形式导数是简单微分环；特征 $p$ 时，$(X^p)$ 给出非平凡微分理想。

固定指标集 $iota$，微分多项式代数为 $R[Y_(i,n) | i in iota,\ n in bb(N)]$。若基环带导子 $d$，其典范导子对系数逐项作用，并满足 $D_d(Y_(i,n))=Y_(i,n+1)$；在 $d=0$ 时得到相对微分多项式代数。沿保持导子的同态赋值时，$Y_(i,n)$ 被送到 $delta^n(y_i)$，由此给出泛性质。

微分排序是 $iota times bb(N)$ 上的良基线性序，满足 $(i,n) prec (i,n+1)$，且对同时升高 Jet 阶数保持严格次序。多项式的首项变量即其最大变量；初始项是该变量的最高次切片系数，分离式是关于首项变量的偏导数。若集合中每个多项式都有首项变量，且彼此已约化，则称该集合为自约化集。

#theorem[Ritt–Kolchin 延拓与有限性][对任意理想 $I$ 与元素 $s$，有
$ sqrt(I)=sqrt((I:s^infinity)) inter sqrt(I+(s)), $
且微分理想对乘法子幺半群的饱和仍为微分理想。若 $P$ 的首项变量为 $(i,n)$，分离式 $S_P$ 非零，则
$ D_d(P)=S_P Y_(i,n+1)+T, $
其中 $T$ 的所有变量均严格低于 $(i,n+1)$，故新首项变量为 $(i,n+1)$，其次数、初始项与分离式均分别为一次和 $S_P$。当 $iota$ 有限时，每个自约化集有限，且
$ abs(cal(S))<=op("card")(iota). $]
#proof[按首项变量作有限切片分解，偏导数给出所求线性项，排序的平移不变性控制余项。自约化性迫使不同元素的首项变量具有不同主指标，从而得到有限性；饱和闭包则由 Leibniz 法则直接验证。]

Hasse–Schmidt 高阶导数是满足 $D_0=id$ 及
$ D_n(a b)=sum_(i=0)^n D_i(a)D_(n-i)(b) $
的线性映射族；其卷积构成幺半群，在有理代数上普通导子还可指数化为高阶导数。形式伪微分算子形如 $sum_(i<=N)p_i partial^i$，组成非交换结合 $bb(Q)$-代数；形式伴随是反乘法对合，而 $1+S_-$ 型 dressing 算子具有形式 Neumann 右逆。

局部有限导数要求每个元素的导数轨道张成有限模。任意导数集合的局部有限元素构成子代数；在特征零域上的有限元多元 Laurent 多项式代数中，局部有限导数恰为加权 Euler 导数。Noetherian 系数环上，Daigle 的线性基提升保持并反映局部有限性。

对多项式方程组 $P$ 定义 $J_P(x)=(partial_(X_j)P_i(x))_(i,j)$。多元链式法则给出导数在多项式取值上的展开；特征零域中，若公共零点的 Jacobi 行列式非零，则其生成的域扩张是代数的。对形式幂级数解，非零 Jacobi 行列式给出代数性，非零常数项行列式进一步给出 D-有限性及解域对形式导数的稳定性。

给定元素组 $f_1,dots,f_n$，其 Wronskian 是由 $D^i(f_j)$ 构成的行列式，记为 $W_D(f)$。

#theorem[Wronskian 与线性无关性][若 $f_0,dots,f_n$ 是首一齐次线性微分方程
$ D^(n+1)(f_j)+sum_(r=0)^n a_r D^r(f_j)=0 $
的解，则
$ D(W_D(f))=-a_n W_D(f). $
若整环 $A$ 的分式域为 $K$，$E$ 是 $D$ 的延拓，则 $W_D(f) != 0$ 当且仅当 $f$ 在 $K$ 中的像关于常数域 $K^E$ 线性无关。特别地，特征零域上多项式组关于形式导数的 Wronskian 非零，当且仅当该组线性无关。]
#proof[对 Wronskian 矩阵的最后一行作带边求导，可得 Abel–Liouville 恒等式。局部化保持非零性，并把常数域判别化为分式域上的线性代数问题；多项式情形再由下降阶乘 Vandermonde 行列式及特征零下有理函数域的常数刚性得到。]

Laurent 多项式情形具有相应的上、下次数界；指数互异时，Wronskian 的最高与最低次数可精确求出。非零常数 Wronskian 的多项式族和 Laurent 多项式族均由可逆线性变换及指数互异的单项式族刻画。

将系数替换为仅区分零与非零的布尔赋值，即得支撑热带化。特征零无零因子情形中，幂级数解的支撑必为相应热带微分多项式的解，这是 Kapranov 必要条件。Shamsuddin 扩张的简单性归结为仿射微分方程无多项式解；例如 $bb(Q)[X,Y]$ 上的 $partial_X+(X Y+1)partial_Y$ 是简单导子。Shukla 型导数 $(1+c x^p y^q)partial_x+x^m partial_y$ 在特征零、$c != 0$ 且 $p,q,m>=1$ 时同样给出简单微分环。

== 环导子、Jordan 导子与交换映射

设 $R$ 为不要求含幺与结合的半环。满足 $d(x y)=d(x)y+x d(y)$ 的加法自同态 $d:R->R$ 称为环导子。记 $[x,y]=x y-y x$；在结合环中，由 $x$ 映到 $[a,x]$ 的映射称为内导子。给定 $K subset R$ 和双边理想 $T$，若对每个 $x in K$，$[f(x),x]$ 分别为零、属于 $T$、属于乘法中心 $Z(R)$，则分别称 $f$ 在 $K$ 上交换、$T$-交换、中心化。

导子对加法封闭；在环上，导子的换位子使它们构成 Lie 环。含幺时 $d(1)=0$；在含幺结合环中，对双侧单位 $u$ 有
$ d(x^n)=sum_(i=0)^(n-1)x^i d(x)x^(n-1-i), quad d(u^(-1))=-u^(-1)d(u)u^(-1). $
结合环中的导子还满足 $d([x,y])=[d(x),y]+[x,d(y)]$。内导子同态的核为乘法中心，环导子保持乘法中心；取相反环则给出保持 Lie 括号的加法等价。

乘积环上的导子按分量作用，含幺时有
$ op("Der")(R times S) equiv op("Der")(R) times op("Der")(S), $
矩阵环上的逐项延拓保持换位子。若 $d(I) subset.eq I$，则称双边理想 $I$ 为 $d$-微分理想；这类理想对交、和、任意上下确界及理想乘积封闭，而任意理想均满足 $d(I^2) subset.eq I$。在结合环中，微分理想使导子唯一降到商环；反之，若存在映射满足 $g(pi(x))=pi(d(x))$，则 $I$ 必为微分理想。含幺结合环的环导子自然等同于 $bb(Z)$-线性双模导子，交换环上则等同于通常的 $bb(Z)$-线性导子。

例如 $op("Der")(bb(Q))=lr(\{0\})$；$M_2(bb(Q))$ 中由 $E_(0,1)$ 给出的内导子既不交换也不中心化，故从 $bb(Q)$ 到矩阵环的逐项延拓不是满射。形式求导是 $bb(Q)[X]$ 上的外导子，而理想 $(X)$ 对它不是微分理想。给定交换半环 $k$，系数导子可逐项延拓到多项式环；二元 Shukla 导子为
$ D_(c,p,q,m)=(1+c X_0^p X_1^q)partial_0+X_0^m partial_1. $
借助 $k[X_0,X_1] equiv (k[X])[X]$、变量交换以及 $(q,-p)$ 权齐次分解，可以逐项组织其作用。

对环上的加法映射，左、右中心化子分别满足 $G(x y)=G(x)y$ 与 $G(x y)=x G(y)$；满足 $G(x^2)=G(x)x$ 的映射称为 Jordan 左中心化子。满足 $J(x^2)=J(x)x+x J(x)$ 的映射称为 Jordan 导子。若 $d$ 为 Jordan 导子且 $D(x^2)=D(x)x+x d(x)$，则称 $D$ 为以 $d$ 相应的广义 Jordan 导子。序列 $(d_n)$ 称为 Jordan 高阶导子，若 $d_0$ 为恒等映射且
$ d_n(x^2)=sum_(k=0)^n d_(n-k)(x)d_k(x). $
归一化 Hasse–Schmidt 高阶导子的各分量给出交换 Jordan 高阶导子。

#theorem[广义 Jordan 导子的分解][设 $R$ 为含幺环，$D$ 是以 Jordan 导子 $d$ 相应的广义 Jordan 导子。则 $D(x)=D(1)x+d(x)$。若 $D$ 还是交换映射，则 $d$ 也是交换 Jordan 导子。]

#proof[将 $x+1$ 代入广义平方法则并消去 $D(x^2)$，即可得到分解，全程不需要除以 $2$。再把分解代入交换条件并作线性化，即得 $d$ 的交换性。]

在 $2$-挠自由的非含幺结合环中，Jordan 导子满足 Hosseini–Jing 三重积恒等式
$ d(x y x)=3 thin d(x)y x+d(y)x^2-d(x)x y $
及其右向变体。特征 $2$ 中该条件不能省略：在 $bb(F)_2[X]$ 上，取 $X^3$ 的系数并视为常数多项式所得的加法映射是交换 Jordan 导子，但在 $X^3$ 处其值为 $1$，而三重积公式给出 $0$。

素环的 McCoy 夹心判据指出，若 $a r b=0$ 对所有 $r$ 成立，则 $a=0$ 或 $b=0$。

#theorem[Zalar–Brešar–Zalar 定理][设 $R$ 为 $2$-挠自由的结合素环，不要求含幺。每个加法 Jordan 左中心化子 $G$ 都是左中心化子，即 $G(a b)=G(a)b$；若 $G$ 还是交换映射，则它也是右中心化子，即 $G(a b)=a G(b)$。]

#proof[先线性化平方恒等式得到三重积公式，再以 McCoy 判据消去夹心项。若 $G$ 交换，则在相反环中作对称论证，得到右中心化性质。]

素性不可删去：在 $M_4(bb(Q))$ 中由 $E_(0,1)+E_(2,3)$、$E_(1,3)-E_(0,2)$、$E_(0,3)$ 张成的三维非含幺子环上，到 $E_(0,3)$ 分量的投影是交换 Jordan 左中心化子，却不是左中心化子；该子环不是素环。

素双边理想 $P$ 满足相应的 McCoy 夹心消去，半素理想 $T$ 则由“对所有 $r$ 有 $a r a in T$ 推出 $a in T$”刻画。素理想还满足 $2R subset.eq P$ 或 $R/P$ 为 $2$-挠自由。

#theorem[交换导子的结构定理][设 $R$ 为不必含幺的结合环，$d$ 为环导子。若 $P$ 是素双边理想且 $d$ 在 $R$ 上 $P$-交换，则 $d(R) subset.eq P$ 或 $R/P$ 交换。特别地，若 $R$ 为素环且 $d$ 在 $R$ 上交换，则 $d=0$ 或 $R$ 交换。若 $R$ 为半素环且 $d$ 在双边理想 $I$ 上交换，则 $d(I) subset.eq Z(R)$；若 $d(I) != lr(\{0\})$，则 $R$ 含有非零中心双边理想。]

#proof[素理想情形对交换子作线性化并反复使用夹心消去；取 $P=0$ 即得 Posner 结论。半素情形利用理想限制的夹心消去和莱布尼茨法则，先得到 $d(I) subset.eq Z(R)$。若 $u_0 in I$ 且 $d(u_0) != 0$，则 $lr(\{x d(u_0) | x in I\})$ 是非零双边理想的载体，逐项验证即可得到其中心性。]

这些条件具有尖锐性：$M_2(bb(F)_2) times bb(Q)$ 是特征为零的半素环，却有非零 $2$-挠元；$bb(Q) times M_2(bb(Q))$ 表明在真理想上交换不能推出 $d(R) subset.eq Z(R)$；而 $M_2(bb(Q)) times M_2(bb(Q))$ 表明条件 $d(I) != lr(\{0\})$ 不能仅用 $I != lr(\{0\})$ 与 $d != 0$ 替代。

== 导出 Morita 等价与倾斜复形

在预三角范畴中，厚包络是包含给定对象并对同构、平移、区分三角及收缩封闭的最小子范畴。

#definition[完美复形、倾斜复形与导出 Morita 等价][设 $R$ 为交换环，$A,B$ 为 $R$-代数。对任一 $A$，记 $"proj"-A$ 为有限生成射影 $A$-模的范畴，$K^b("proj"-A)$ 为其有界同伦范畴，$D("Mod"-A)$ 为无界导出范畴。$"Perf"(A)$ 是 $A lr([0])$ 在 $D("Mod"-A)$ 中的厚包络。若 $T in K^b("proj"-A)$ 满足对所有 $n != 0$ 均有 $op("Hom")(T,T lr([n]))=0$，且其厚包络为整个范畴，则称 $T$ 为倾斜复形；仅满足消失条件者称预倾斜复形。若存在 $R$-线性三角等价 $K^b("proj"-A) tilde.eq K^b("proj"-B)$，则称 $A,B$ 导出 Morita 等价。]

Balmer–Schlichting 定理说明，区分三角的收缩仍为区分三角；在幂等完备且有二元双积的预三角范畴中，三角子范畴的收缩闭包仍为三角子范畴。存在可数余积时，Bökstedt–Neeman 定理保证预三角范畴幂等完备；相应结论传递到无界同伦范畴以及具有正合可数余积的阿贝尔范畴的无界导出范畴。对有有限双积的幂等完备预加范畴，射影化给出 $"add"(M) tilde.eq "proj"-(op("End")(M)^"op")$，并可逐项提升到有界同伦范畴。完美复形在无界导出范畴中对收缩封闭，因而 $"Perf"(A)$ 与 $K^b("proj"-A)$ 均幂等完备。线性结构还可沿加性局部化、平移与导出范畴下降，基环可取交换半环。

对与整数平移交换的加性函子 $F$，称 $(X,Y)$ 为移位 $F$-双射，若对每个 $n in bb(Z)$，映射 $op("Hom")(X,Y lr([n])) -> op("Hom")(F(X),F(Y) lr([n]))$ 均为双射。

#lemma[Beilinson 判别法][设 $F:cal(C) -> cal(D)$ 为与整数平移交换的加性函子，$cal(G)$ 为 $cal(C)$ 中的对象类。若对 $cal(G)$ 中任意 $X,Y$ 及每个整数 $n$，上述映射均为双射，则 $F$ 在 $cal(G)$ 的厚包络上全忠实。若 $cal(G)$ 生成 $cal(C)$，则 $F$ 全忠实；若此外 $cal(C)$ 幂等完备，则 $F$ 的本质像就是 $F(cal(G))$ 的厚包络；若后者生成 $cal(D)$，则 $F$ 为等价。]

#proof[左右移位双射轨迹对零对象、同构、平移、收缩、二元双积及区分三角封闭；对生成元类作两变量厚闭包归纳，再利用幂等完备性识别本质像即可。]

设 $Gamma$ 为 DG 代数，$K(Gamma)$ 为右 DG 模的同伦范畴。闭链均为边界的对象称无环；与每个无环对象的同态群为零的对象称 K-射影，其全子范畴记为 $K_p(Gamma)$。零次 Yoneda 识别给出 $op("Hom")_(K(Gamma))(Gamma,M) tilde.eq H^0(M)$，且自由右模 $Gamma$ 在 $K(Gamma)$ 中紧。Keller 胞腔分解定理说明，任何含 $Gamma$ 且对同构及相应余积封闭的三角子范畴都包含 $K_p(Gamma)$。在有有限双积的线性预加范畴上，扭曲复形的全化在同伦范畴上给出全忠实三角函子。把 $C^"op"$ 视为集中在零次且微分为零的 DG 代数，比较函子 $K_p(C^"op") -> D("Mod"-C)$ 把闭拟同构变为同构，且 $C lr([0])$ 局部化生成 $D("Mod"-C)$。

#theorem[Rickard–Keller 定理][设 $R$ 为交换环，$A,B$ 为 $R$-代数。若 $T in K^b("proj"-B)$ 为倾斜复形，且 $phi:A tilde.eq (op("End")(T))^"op"$ 为 $R$-代数同构，则存在 $R$-线性三角等价
$ K^b("proj"-A) tilde.eq K^b("proj"-B), quad "Perf"(A) tilde.eq "Perf"(B), $
$ D("Mod"-A) tilde.eq D("Mod"-B), quad D^b("Mod"-A) tilde.eq D^b("Mod"-B). $
若 $A,B$ 均为左诺特环，还得到
$ D^b_("fg")("Mod"-A) tilde.eq D^b_("fg")("Mod"-B). $
反之，无界、有界或左诺特情形下的有界有限生成导出等价均推出导出 Morita 等价，故这样的倾斜复形刻画导出 Morita 等价。]

#proof[取 $T$ 的有界射影代表 $P$，构造非正截断 DG 自同态代数 $Gamma=tau_(<= 0) op("DGEnd")_R(P)$；其零次上同调同构于 $op("End")(T)$。相应 DG 双模给出导出张量函子；倾斜条件验证 Keller 判别法的移位同态双射、完美像与厚生成三项假设，平凡 DG 代数的比较函子遂给出无界导出等价。完美对象的紧性、Milnor 分解以及由正则复形检测的有界性，将等价限制到完美复形、有界射影复形和有界导出范畴；左诺特性再给出有限生成情形。反向结论由完美复形的下降定理及 $A lr([0])$ 的输运得到。]

经典 Morita 等价总提升为导出 Morita 等价，特别包括 $A$ 与 $M_n(A)$（$n>=1$）。导出 Morita 等价保持分裂与正合两种射影 Grothendieck 群，并诱导中心的 $R$-代数同构；对倾斜复形，中心作用 $Z(A) -> Z(op("End")(T))$ 也是同构。因此，中心幂等元只有 $0,1$ 的性质构成障碍。对除环，导出 Morita 等价等价于 $R$-代数同构；交换 $R$-代数也具有同样的刚性。非平凡环不与零环导出 Morita 等价。

#example[上三角矩阵代数的分离][设 $K$ 为域，$T_2(K)$ 为二阶上三角矩阵代数，$e_1,e_2,e_(12)$ 为相应矩阵单位。左理想 $P_1=T_2(K)e_1$、$P_2=T_2(K)e_2$ 满足 $T_2(K) tilde.eq P_1 plus.o P_2$。右乘 $e_(12)$ 的嵌入 $u:P_1 arrow.r.hook P_2$ 给出 $op("Hom")(P_1,P_2)=K u$，而 $op("Hom")(P_2,P_1)=0$。两项 APR 复形 $T_("APR")=P_2 lr([0]) plus.o C(u)$ 是倾斜对象，且 $op("End")(T_("APR"))^"op" tilde.eq T_2(K)$。对象 $S=P_1 lr([-1]) plus.o P_2 lr([0])$ 是严格 silting 而非预倾斜，因为 $op("Hom")(S,S lr([-1])) tilde.eq K$；其对立端同态代数为 $op("End")(S)^"op" tilde.eq K times K$。此外，$P_1 lr([0])$ 是预倾斜但不生成的对象，且 $op("End")(P_1 lr([0]))^"op" tilde.eq K$。两者的分裂射影 Grothendieck 群均为 $bb(Z)^2$，但 $Z(T_2(K)) tilde.eq K$ 而 $Z(K times K)$ 有非平凡幂等元，故 $T_2(K)$ 与 $K times K$ 不导出 Morita 等价。]

== 差分与微分算子及其环论结构

设 $R$ 为结合含幺环，$sigma:R -> R$ 为环自同态。
#definition[差分结构][称理想 $I$ 为差分理想，若 $sigma(I) subset.eq I$；称其自反，若 $a in I <=> sigma(a) in I$；称其完美，若它差分稳定，且 $a$ 的任意有限个迭代像之积落入 $I$ 时必有 $a in I$。满足 $0 != 1$ 且仅有零理想与全理想为差分理想的环称为简单差分环。]
差分生成理想由全部迭代像生成；差分理想与差分乘法子幺半群分别使商环、局部化继承自同态。自反闭包为 $I^"ref" = lr(\{ a in R | exists n in bb(N), sigma^n(a) in I \})$，逆闭包中的扩张理想收缩回它。
#lemma[差分理想的结构][每个真差分理想包含于极大差分理想，且商环简单当且仅当该理想极大。自反素差分理想皆完美；交换简单差分环中，$sigma$ 为单射，环约化，差分理想均自反，常数子环为域。]

对 $k$-代数自同态 $sigma$，定义前向差分 $Delta_sigma = sigma - upright("id")_R$。若 $sigma$ 为自同构，形式 Taylor 伪差分算子由下有界级数 $sum_(n >= n_0) c_n cal(S)^n$ 组成，系数乘法按 $sigma$ 扭曲；Laurent 伪差分算子由上有界级数组成。设相容差分扩张 $F -> R$ 无新常数，即 $R$ 的固定元均来自 $F$ 的固定元，且可逆矩阵 $Z$ 满足 $sigma(Z)=A Z$；若 $R$ 简单，并由 $Z$ 的元素及 $op("det")(Z)^(-1)$ 在 $F$ 上生成，则称其为差分 Picard–Vessiot 环。
#theorem[差分算子与 Picard–Vessiot 理论][$Delta_sigma$ 是 $sigma$-导子，其核为固定元，并满足
$ sigma^n(a) = sum_(j=0)^n binom(n,j) Delta_sigma^j(a), quad Delta_sigma^n(a) = sum_(j=0)^n (-1)^(n-j) binom(n,j) sigma^j(a) $。
差分 Ore 扩张与纯移位 Ore 扩张自然同构。形式 Taylor 环同构于扭曲 Laurent 级数环，Laurent 环同构于反向自同构的 Taylor 环；一阶算子在相应首项可逆时有精确形式逆。共轭关系给出低阶系数可积恒等式，并在交换情形给出行列式与迹守恒律。对 Picard–Vessiot 环，$Z^(-1)tau(Z)$ 逐项固定，并给出单射的差分伽罗瓦表示；在 $C$ 为特征零代数闭域、$K=C(x)$ 且 $sigma(f(x))=f(x+1)$ 时，van der Put–Singer 判据对满足其假设的线性代数群数据给出存在性。序列左移在尾芽环上成为自同构，其不动芽恰为最终常数。]

设 $R$ 为离散赋值环，$frak(m)$ 为其极大理想，$K$ 为分式域；归一化赋值满足 $v(u pi^n)=n$。向量空间 $V$ 上的非阿基米德范数 $chi$ 满足超度量与齐次性，并给出滤过 $cal(F)_chi(l) = lr(\{ x in V | l <= chi(x) \})$。对 $R$-模 $M$，记其除幂代数为 $Gamma_R(M)$。
#theorem[赋值滤过与除幂代数][离散赋值环的每个非零理想唯一等于 $frak(m)^n$，故非零理想按包含关系同构于 $bb(N)$ 的反序，且理想格可数。范数与相容、左连续、穷尽且分离的递减滤过互为逆构造；平凡赋值域上的有限维范数可对角化，联合对角化范数的相对权多重集与基无关，总权与平均权满足上闭链恒等式。若 $M$ 自由，则除幂单项式构成 $Gamma_R(M)$ 的基；若 $M$ 投射，则各齐次分量为投射模；除幂代数与非空有向余极限交换。$M$ 平坦、各齐次分量平坦、$Gamma_R(M)$ 平坦及忠实平坦彼此等价。对有限生成投射模，有
$ "Sym"^d_R(M^*) arrow.l.r.double (Gamma_R^d(M))^*, quad Gamma_R^d(M^*) arrow.l.r.double ("Sym"^d_R(M))^* $。]

设 $A$ 为交换 $R$-代数，$M,N$ 为 $A$-模。对 $R$-线性映射 $D:M -> N$，令 $"ad"_a(D)(x)=a D(x)-D(a x)$；若所有长度为 $m+1$ 的迭代标量交换子均为零，则称 $D$ 的阶至多为 $m$。对交换 $R$-代数 $S$，若元素 $e$ 的乘法像为 $1$，且 $e$ 平衡两侧的 $S$ 作用，则称 $e$ 为分离幂等元。
#theorem[微分算子与平展代数][阶零微分算子恰为 $A$-线性映射；阶至多一当且仅当
$ D((a b)x)=a D(b x)+b D(a x)-(a b)D(x) $。
若 $P,Q$ 的阶分别至多为 $k,l$ 且 $k+l>=1$，则 $[P,Q]$ 的阶至多为 $k+l-1$。若 $B$ 在 $A$ 上形式非分歧，则所有相对微分算子坍缩为阶零，而一阶算子 $B -> Omega_(B/A)$ 的坍缩反过来刻画形式非分歧；若 $B$ 形式平展，则塔限制给出各阶微分算子的同构。形式平展代数对幂零理想、幂零核满射及进完备化具有唯一提升；局部幂零理想构成 Hensel 对，模去此类理想保持有限平展代数范畴，有限型、有限表示及各类平滑性质沿代数收缩下降。可分代数有唯一分离幂等元；有限投射可分代数自动有限生成。有限投射代数的平展、非分歧、形式非分歧、可分及迹型双射彼此等价，迹对偶基给出的 Casimir 元是分离幂等元。有限平展 $G$-torsor 由 $R arrow.r.hook S$、$S^G=R$ 及伽罗瓦映射双射刻画，并对子群与正规子群商具有保持性；半局部基环上存在正规基生成元，其 Mazur resolvent 为单位当且仅当该元素生成正规基。]

#proof[差分恒等式由归纳法得到，Ore 同构来自泛性质，形式逆由系数递推构造；伽罗瓦表示的忠实性来自生成性。赋值分类归结为主元指数；滤过与范数互逆，除幂结论由单项式基、余极限和平坦性判据得到。微分阶由交换子递推；Kähler 微分、唯一提升、分离幂等元与伽罗瓦映射分别给出其余结论。]

例如，特征零域上的 $K[X]$ 在 $X mapsto X+1$ 下是简单差分环，而特征 $p$ 时 $X^p-X$ 给出反例；$bb(Z)/(8bb(Z))$ 中 $(2)^3=0$ 而 $(2)^2 != 0$，展示高阶幂零提升。剩余域不可数的离散赋值环的平凡平方零扩张中，带非零零化子的非零真理想严格少于全部非零真理想；$Gamma_(bb(Z))(bb(Q))$ 忠实平坦却不自由。

== 局部 étale 序的 zeta 函数与 Motzkin 欧几里得函数

#definition[étale 序][设 $Z arrow.r K arrow.r A$ 为交换环的标量塔，且 $A$ 是 $K$ 上的 étale 代数。若 $Z$-子代数 $S subset A$ 是 $A$ 中的 $Z$-序，则称它为 étale $Z$-序；这等价于 $S$ 是通常的 $Z$-序且 $A$ 对 $K$ 为 étale。]

若 $cal(O)_A$ 是 $S$ 在 $A$ 中的整闭包，则满足 $S subset.eq R subset.eq cal(O)_A$ 的子代数 $R$ 称为上序。当 $Z$ 为诺特环时，两个 $Z$-序之间的上序仍是 $Z$-序。导子
$ frak(f)(S,cal(O))=lr(\{a in cal(O) | forall b in cal(O), a b in S\}) $
是 $cal(O)$ 中包含于 $S$ 的最大理想。若素理想 $frak(P)$ 不含导子且位于 $S$ 的素理想 $frak(p)$ 之上，则包含映射诱导环同构 $S_(frak(p)) tilde.eq cal(O)_(frak(P))$；若理想 $J$ 与导子互素，则 $S/(J inter S) tilde.eq cal(O)/J$。正则分式 $S$-理想是含有 $A$ 的单位且可由某个单位乘入 $S$ 的 $S$-子模；这类理想对乘法和子模商封闭。其左序的底层模是自商 $I/I$；若 $Z$ 是具有分式域 $K$ 的诺特环，则满 $Z$-格点的左序仍为 $Z$-序。

现设 $K$ 为非阿基米德局部域，$q=abs(kappa_K)$，并令 $(L_i)_(i in iota)$ 为有限族局部域扩张。记
$ cal(O)_L = product_(i in iota) cal(O)_(L_i) $，
它是 $cal(O)_K$ 在 $product_i L_i$ 中的整闭包。每个 $cal(O)_L$-稳定的满 $cal(O)_K$-格点均由一个可逆元生成。关于非退化双线性型，夹在两个满格点之间的格点商与其对偶商同构；相对指数满足 Chasles 加法与对偶公式。$Lambda$-格点的同伦类只有有限多个。在自对偶配对下，各同伦纤维的 zeta 函数由有理 Laurent 多项式给出。对有限指数子模定义
$ zeta_(Lambda,M)(s)=sum_(J subset.eq M, abs(M/J)<infinity) abs(M/J)^(-s) $，
理想情形取 $M=Lambda$。

对局部域扩张 $F/K$，记剩余次数为 $f$，$F$ 的剩余域基数为 $Q=q^f$。在 $cal(O)_F/frak(m)_F^D$ 上定义截断赋值 $v_(F,D)(z)=op("min")(v_F(a),D)$，其中 $a$ 是任意代表元；当 $m<D$ 时，赋值壳的基数为 $(Q-1)Q^(D-1-m)$。有限 Tate 核是相应的整系数多项式值函数 $K_(F/K,D)$，其次数不超过 $f D$，并满足
$ sum_(z in frak(m)_F^t/frak(m)_F^D) K_(F/K,D)(z)(X)=(Q-1)Q^(D-1)X^(f t) $。
在非零剩余类
$ cal(C)_(F,D)(z)=lr(\{w in cal(O)_F | w!=0, w+frak(m)_F^D=z\}) $
中，主单位群 $U_F^(D)=1+frak(m)_F^D$ 的轨道由同余 $w_2-w_1 in frak(m)_F^(D+v_F(w_1))$ 刻画，且当 $op("Re")(s)>0$ 时
$ (1-q^(-f s)) sum_(w in cal(C)_(F,D)(z)/U_F^(D)) Q^(-v_F(w)s)=K_(F/K,D)(z)(q^(-s)) $。
本原加性特征总是存在，并检测模 $frak(m)_F^D$ 的理想；其离散 Fourier 变换给出核多项式的对偶恒等式。这些公式由赋值壳计数、轨道上的几何级数及 Fourier 反演得到。

若 $Lambda=cal(O)_K[delta]$ 张成 $product_i L_i$，则顶幂坐标泛函给出的配对使 $Lambda$ 自对偶，并使 $cal(O)_L$ 的对偶等于导子 $frak(f)(Lambda,cal(O)_L)$。若 $abs(cal(O)_L/Lambda)=q^n$，则 $Lambda$ 与导子的指数等于 $cal(O)_L$ 与 $Lambda$ 的指数，而导子在 $cal(O)_L$ 中的指数为 $q^(2n)$。

#theorem[单生成序 zeta 函数的有理性与函数方程][在上述记号下，设 $Lambda=cal(O)_K[delta] subset cal(O)_L$ 张成 $product_i L_i$，且 $abs(cal(O)_L/Lambda)=q^n$。令
$ Delta_(L/K)(s)=product_(i in iota)(1-q^(-f_i s)) $。
则 $zeta_Lambda(s)$ 在 $op("Re")(s)>0$ 时绝对收敛，并存在唯一的 $P_Lambda in bb(Z)[X]$ 使
$ Delta_(L/K)(s)zeta_Lambda(s)=P_Lambda(q^(-s)) $。
此外 $P_Lambda(0)=1$，$op("deg")P_Lambda=2n$，其系数具有 $q$-幂倒数对称性；对任意域中的非零 $q,x$，有
$ (q x^2)^n P_Lambda((q x)^(-1))=P_Lambda(x) $。
令 $Xi_(Lambda,n)(s)=q^(n s)Delta_(L/K)(s)zeta_Lambda(s)$，则其亚纯延拓满足 $Xi_(Lambda,n)(s)=Xi_(Lambda,n)(1-s)$。]

#proof[乘积序的整闭包刻画和稳定格点的单位生成把局部计数化为有限个同伦纤维；相对指数的加法与对偶给出 Laurent 有理性。单生成序的顶坐标自对偶把最大序的对偶识别为导子，再由指数公式得到整数多项式及其倒数对称性。]

设 $R$ 为交换环。函数 $f:R->bb(N)$ 称为欧几里得函数，如果对任意非零 $a,b in R$，存在 $q,r in R$ 使 $a=q b+r$，且 $r=0$ 或 $f(r)<f(b)$。乘法归一化在无零因子环上仍为欧几里得函数。

#definition[Motzkin 滤过][令 $A_0=\{0\}$，并递归定义
$ A_(n+1)=lr(\{b in R | b=0 or forall a in R, exists q in R, exists r in A_n, a=q b+r\}) $。
若 $R$ 存在欧几里得函数，则令 $phi_R(x)$ 为所有欧几里得函数在 $x$ 处取值的下确界。]

该滤过单调，并在环同构、单位乘法与取负下保持；第一层恰由零元和单位组成。

#theorem[Motzkin 滤过与最小欧几里得函数][交换环 $R$ 存在欧几里得函数，当且仅当 $union.big_(n in bb(N))A_n=R$。此时 $phi_R$ 本身是欧几里得函数。对非零 $b$，$phi_R(b)=0$ 当且仅当 $b in R^times$；对每个 $n$，
$ lr(\{x in R | phi_R(x)<=n\})=A_(n+1) $，
从而 $phi_R(x)=op("inf")\{n in bb(N) | x in A_(n+1)\}$。其递推刻画是：$phi_R(b)<=n$ 当且仅当任意 $a$ 均可除以 $b$，余数为零或满足 $phi_R(r)<n$。若 $R$ 无零因子，则对非零 $a,b$ 及非单位 $b$，有 $phi_R(a)<phi_R(a b)$。]

#proof[由欧几里得函数的值作归纳可得 $x in A_(f(x)+1)$；反之，首次进入滤过的层数直接给出带余除法。极小性随后识别各子水平集，而零层由单位刻画；无零因子情形中的严格增长由除数下降得到。]

作为例子，取 $R=bb(Z)[i]$。令
$ B_n=lr(\{sum_(j=0)^n v_j(1+i)^j | v_j in \{0,1,-1,i,-i\}\}) $。
八边形半径满足 $w_(2k)=2^(k+1)+2^k$ 与 $w_(2k+1)=2^(k+2)$；由 $ell_infinity$、$ell_1$ 范数界定义相应的雪花层 $S_n$ 和 doily 层 $D_n$。Graves 分解给出
$ B_n without \{0\}=union.sq.big_(j=0)^floor(n/2)2^j S_(n-2j)=union.sq.big_(j=0)^n(1+i)^j D_(n-j) $。
余数包含与除数下降分别给出两个相反包含，故 Lenstra 滤过定理为 $A_(n+1)=B_n$。因此
$ phi_R(z)=op("inf")\{n in bb(N) | z in B_n\} $；
特别地，$phi_R(5)=3$，$phi_R(90+44i)=11$。

== 理想滤过、伴随分次与提升定理

#definition[滤过与伴随分次][设 $R$ 为交换环，$I$ 为理想，$M$ 为 $R$-模。递减 $I$-滤过是递减子模列 $(F_n M)$，满足 $I F_n M subset.eq F_(n+1)M$。若 $F_0M=M$，称其穷尽；若充分大 $n$ 时 $I F_n M=F_(n+1)M$，称其稳定；两者兼得称为好滤过。第 $n$ 个分次片为 $F_n M/F_(n+1)M$，其直和记作 $op("gr")_F M$。]

由各 $F_n M X^n$ 组成的 Rees 子模唯一决定滤过；若各层有限生成，则好滤过恰好对应于该子模在 $cal(R)(I)$ 上有限生成。乘法理想滤过是满足 $F_0=R$、$F_(n+1) subset.eq F_n$ 及 $F_n F_m subset.eq F_(n+m)$ 的理想列，其分次片直和构成伴随分次环。

若各余长度有限，且从某项起
$ op("length")_R(M/F_(n+1)M)=P_d(n), quad P_d(n)=sum_(i=0)^d (-1)^i e_i binom(n+d-i,d-i), $
则称 $e_0,dots,e_d$ 为该滤过的 Hilbert 系数；这些系数由长度函数唯一确定。

#theorem[渐近稳定性与 Hilbert–Samuel 定理][设 $R$ 为诺特环，$M$ 有限生成。若 $I$ 含有 $M$ 上的正则元，则充分大 $n$ 时，$I^(n+1)M$ 对 $I$ 的子模商等于 $I^n M$。对任意 $I$，集合 $op("Ass")_R(I^n M/I^(n+1)M)$ 与 $op("Ass")_R(M/I^n M)$ 均随 $n$ 最终恒定。另一方面，若 $S$ 是域上的 $r$ 元多项式环，$I$ 为齐次理想且 $S/I$ 为阿廷环，则 $I$-进滤过具有次数为 $r$ 的 Hilbert 系数；若 $I$ 为真理想，则 $e_0>=1$。]
#proof[对子模商作升链论证可得 Ratliff 引理；有限生成性与诺特条件将所有分次片的伴随素理想限制在有限集合内，从而得到最终稳定性。阿廷齐次商的分次片有限维，长度函数的有限差分遂给出二项式多项式。]

若 $J subset.eq I$ 且存在 $n$ 使 $J I^n M=I^(n+1)M$，则称 $J$ 为 $I$ 在 $M$ 上的约化；该等式一旦成立便对所有更大的 $n$ 成立。约化数是最小的这种 $n$，不含严格更小约化的约化称为最小约化。在诺特局部环中，每个约化都包含一个最小约化。

#proposition[Eakin–Sathaye 定理][设 $(A,frak(m))$ 为剩余域无限的诺特局部环，以 $mu$ 表示最少生成元数。若 $h>=1$ 且 $mu(I^h)<binom(h+d,d)$，则存在 $d$ 个元素 $a_i in I$，其生成的理想 $Q$ 满足 $I^h=Q I^(h-1)$。]
#proof[利用无限剩余域逐次选取一般元素，使生成元数严格下降，再应用局部环的生成元引理。]

理想 $I$ 的整闭包 $overline(I)$ 是 $cal(R)(I)$ 在 $R[X]$ 中的整闭包的一次分量。它对包含单调且幂等，而零理想的整闭包是幂零根。

#theorem[整闭滤过与法向切锥][设 $F$ 为 $I$-稳定的乘法理想滤过。若各 $F_n$ 有限生成，则由 $F_n X^n$ 组成的 Rees 子代数是 $cal(R)(I)$ 上的有限模，并且 $F_n subset.eq overline(I^n)$。若 $R$ 为诺特环，则后一包含无需有限生成假设。理想列 $overline(F)_n=overline(I^n)$ 是乘法滤过，其伴随分次环称为 $I$ 的法向切锥；若 $I$ 的各正幂均整闭，则该法向切锥典范同构于 $op("gr")_I R$。]
#proof[有限 Rees 模的齐次生成元均为整元，比较次数便得到幂包含；整闭包的单调性与幂等性给出乘法滤过。正规理想情形下 $overline(F)$ 与 $I$-进滤过逐项相同。]

对乘法滤过及 $x in F_1$，$x$ 的一次初始形在伴随分次环中正则，当且仅当对所有 $n$ 及 $y in F_n$，由 $x y in F_(n+2)$ 可推出 $y in F_(n+1)$。若 $x$ 在 $R$ 中正则，这又等价于恒等式 $F_(n+1) inter (x)=(x)F_n$。

称 $I$ 正规平坦，如果每个分次片 $I^n/I^(n+1)$ 作为 $R/I$-模均平坦。其分次片也可实现为 $I^n$ 在 $R/I^(n+1)$ 中的像。

#theorem[Hironaka 正规平坦性定理][若 $I$ 正规平坦，且 $tau$ 在 $R/I$ 上正则，则 $tau$ 在每个 $I^n/I^(n+1)$ 以及每个 $R/I^m$ 上均正则。极大理想以及由非零因子生成的主理想均正规平坦。]
#proof[利用分次片与相应张量片的自然同构，并按幂次归纳提升正则性。主理想情形由乘以 $d^n$ 所给出的线性同构得到。]

例如在 $R=bb(Q)[tau,x,y]$ 中，令 $I=(x^2,x y,y^2-tau x)$。虽然 $tau$ 在 $R/I$ 上正则，但 $x^3 in I without I^2$ 且 $tau x^3 in I^2$，故一次分次片上正则性失效，$I$ 不正规平坦；原点处局部化后该现象仍然存在。

设 $A$ 为 $R$-代数。递增环滤过是满足 $F_n A subset.eq F_(n+1)A$ 且 $F_n A F_m A subset.eq F_(n+m)A$ 的子模列；若其并为 $A$，则称穷尽。元素 $a$ 的滤过次数是使 $a in F_n A$ 的最小 $n$，相应分次片中的类称为其初始形。滤过同态严格保次数，是指对每个 $n$ 都有 $phi(a) in G_n B$ 当且仅当 $a in F_n A$。

#theorem[分次代数的提升][设 $F$ 穷尽。伴随分次代数 $op("gr")_F A$ 为整环，当且仅当 $A$ 非平凡且 $op("deg")_F(a b)=op("deg")_F(a)+op("deg")_F(b)$。若伴随分次代数左诺特，则 $A$ 左诺特；若它还是整环，则 $A$ 为左 Ore 整环。此时每个双边单位的次数均为 $0$。两个穷尽滤过之间的滤过同态诱导伴随分次同构，当且仅当原同态双射且严格保次数。]
#proof[次数不等式与初始形把零因子问题化为伴随分次代数中的零因子问题。齐次初始左理想将升链转交给分次代数，而严格保次数逐次控制核与像；Ore 条件则由分次整环中的公倍元构造得到。]

在非平凡环 $R$ 的双数代数 $R[epsilon]/(epsilon^2)$ 上取两步滤过，则 $epsilon$ 的初始形非零且平方为零，而 $1+epsilon$ 是次数为 $1$ 的单位，说明整环条件不可省略。

== 平坦模、Fitting 理想与同调维数

设 $R$ 为交换环。模 $M$ 的平坦维数是使 $op("Tor")_i^R(M,N)=0$ 对所有模 $N$ 及 $i>n$ 成立的最小 $n$，不存在时取无穷；弱整体维数是所有模平坦维数的上确界。平坦维数不超过投射维数，满足 Schanuel 型降维，对直积取最大值，并可逐极大理想局部化检测；平坦基变换与局部化不增其上界。

对有限生成模，取有限自由表示 $G -> F -> M -> 0$，其中 $F tilde.eq R^n$。第 $k$ 个 Fitting 理想 $op("Fitt")_k(M)$ 由关系子模的 $n-k$ 阶子式生成，并与表示的选取无关。记 $I_p(N)$ 为由 $N$ 中向量的全部 $p times p$ 坐标子式生成的理想；若 $N$ 可由少于 $p$ 个元素张成，则 $I_p(N)=(0)$。其零点轨迹由纤维维数刻画：
$ V(op("Fitt")_k(M)) = lr(\{ frak(p) in "Spec"(R) | op("dim")_(kappa(frak(p))) (kappa(frak(p)) ⊗_R M) > k \}) $
此外，
$ op("Fitt")_k(M times N) = sup_(i+j=k) op("Fitt")_i(M) dot.op op("Fitt")_j(N) $
且右正合列给出
$ op("Fitt")_i(M_1) dot.op op("Fitt")_j(M_3) subset.eq op("Fitt")_(i+j)(M_2) $
以及
$ op("Ann")_R(M) dot.op op("Fitt")_(k+1)(M) subset.eq op("Fitt")_k(M) $
若 $S$ 是平坦 $R$-代数，则理想扩张与有限交及对有限生成理想的理想商可交换。

#lemma[Kuratowski 自由集定理][设 $n in bb(N)$，集合 $I$ 的基数不小于第 $n+1$ 个无穷基数，且 $Phi$ 把每个 $n+1$ 元子集映到 $I$ 的有限子集。则存在 $A subset I$，使得 $abs(A)=n+2$，并且 $forall a in A,\ a in.not Phi(A without \{a\})$。]

#proof[对 $n$ 作归纳，并在选择过程中使用超限递归控制已选元素及 $Phi$ 的有限值；每一步只排除有限多个候选，最终得到所需的自由集。]

#theorem[Govorov–Lazard 定理][交换环 $R$ 上的模 $M$ 平坦，当且仅当它同构于有限生成自由模组成的小滤过余极限；等价地，$M$ 同构于非空有向预序集上有限自由模的有向极限。]

#proof[把 $M$ 的有限自由表示组织成范畴。平坦性等价于该范畴滤过，而其典范图以 $M$ 为余极限；反向构造由滤过性中的提升与余等化给出。]

称单射为纯单射，若它对有限表示模的交换图具有纯提升性质。纯内射模 $E$ 使每个纯单射 $K arrow.r.hook M$ 上从 $K$ 到 $E$ 的线性映射都能延拓；余挠模对余核平坦的单射要求同样的延拓性质。余核平坦的单射必为纯单射，纯内射模必为余挠模；相应包络若存在，则在同构下唯一。

对有向预序集上的逆变阿贝尔群图，条形上同调由单调链上的上链及删去顶点的面映射组成。若指标集基数至多第 $m$ 个无穷基数，Goblot 定理断言上同调在次数至少 $m+2$ 时消失；若转移映射均满射，则从次数 $m+1$ 起消失。Eklof 滤过引理进一步断言：沿连续良序子模滤过，若每个相邻商的高阶 Ext 消失，则整个模的相应 Ext 也消失。

#theorem[基数控制的维数界][设有向预序集 $I$ 的基数至多第 $m$ 个无穷基数。对非空有向系统 $(P_i)_(i in I)$，若每个 $P_i$ 投射，则 $op("pd")_R(op("colim")_i P_i) <= m+1$；若所有转移映射均有线性左逆，则上界可降为 $m$。若交换环 $R$ 的基数至多第 $m$ 个无穷基数，则任意平坦 $R$-模 $F$ 均满足 $op("pd")_R F <= m+1$。]

#proof[Kuratowski 自由集控制条形复形中的有限支撑，Goblot 消失定理由此给出所需投射分解，分裂转移再使分解缩短一次。Simson 情形则用 Eklof 引理沿连续子模滤过延拓 Ext 的消失。]

#theorem[Fitting 理想判别][设 $G$ 是秩 $r$ 的有限自由模，$P$ 是投射模，$phi:G -> P$ 为线性映射。则 $phi$ 单射当且仅当 $op("Ann")_R(I_r(phi(G)))=(0)$；矩阵形式即矩形矩阵映射单射当且仅当其最大方子式理想零化子为零。对有限生成模 $M$，$M$ 投射当且仅当每个 $op("Fitt")_k(M)$ 由幂等元生成；$M$ 投射且各茎秩恒为 $r$，当且仅当 $op("Fitt")_k(M)=(0)$ 对 $k<r$ 成立且 $op("Fitt")_r(M)=R$。在局部环上，同一条件刻画秩 $r$ 的自由模，而有限生成模自由、投射或平坦，当且仅当每个 Fitting 理想均为零理想或单位理想。]

#proof[复合矩阵把高阶子式化为矩阵元，McCoy 的零化子论证给出单射判别。投射情形在素理想处局部化；关系子模的局部化下降自动给出有限表示，幂等元则将局部自由性粘合起来。]

在短有限自由分解 $0 -> G -> F -> M -> 0$ 中，非零环上 $op("Fitt")_k(M)$ 消失当且仅当 $k<op("rank")_R F-op("rank")_R G$；首个非零 Fitting 理想的零化子为零，等秩时 $op("Fitt")_0(M)$ 由非零因子生成，而秩差在分解之间不变。

称 $M$ 为 Mittag–Leffler 模，若对任意模族 $(Q_i)$，典范映射
$ M ⊗_R product_i Q_i -> product_i (M ⊗_R Q_i) $
为单射。该性质对收缩、任意直和、有限直积及基变换封闭，并在忠实平坦下降中保持。Bass–Raynaud–Gruson 判别表明，可数生成的平坦 Mittag–Leffler 模必投射；若 $S$ 忠实平坦，则 $M$ 投射当且仅当 $S ⊗_R M$ 投射。证明以有限自由表示中的对偶像稳定化和可数来回选择的相容子模为核心；Noetherian 情形再辅以可数自由分解的 Eklof 逐层剥离。

若有限模代数的结构映射具有 $R$-线性收缩，则称其线性分裂。交换环称为 splinter，若每个单射的有限模交换代数均线性分裂。域以及带 $bb(Q)$-代数结构的整闭整环都是 splinter；反例是 $bb(Z)/4bb(Z) times bb(Z)/4bb(Z)$ 中满足 $2x=2y$ 的子环。

理想 $I$ 称为 T-幂零的，若其中任意序列 $(a_i)$ 均有某个初始乘积 $product_(i<N) a_i=0$。幂零理想都是 T-幂零的，而 T-幂零理想由幂零元组成、包含于 Jacobson 根，并对任意模满足 Nakayama 引理。

#theorem[Bass 完美环判别][交换环 $R$ 左完美，当且仅当每个平坦 $R$-模投射，也当且仅当每个有限投射维数的 $R$-模投射。极大理想 T-幂零的局部环是左完美环；完美性对有限直积、满射商环及幂零扩张封闭。]

#proof[T-幂零 Nakayama 引理给出无需有限生成假设的局部投射 Nakayama 引理。Bass 的约化随后把平坦模及有限投射维数模化为投射模，闭包性质则由商环与幂零扩张的相应 Nakayama 论证得到。]

弱整体维数为零当且仅当环是 von Neumann 正则环，非域 Bézout 整环的弱整体维数恰为一。特别地，$op("wdim")(bb(Z))=1$，而 $op("wdim")(bb(Z)/4bb(Z))=infinity$；模 $bb(Q)$ 在 $bb(Z)$ 上平坦却既非投射也非 Mittag–Leffler 模，$op("fd")_(bb(Z))(bb(Z)/2bb(Z))=1$。此外，$bb(Z)/4bb(Z)$ 是完美环，而 $bb(Z)$ 不是。

== Frobenius 理论：完美性、分裂与闭包

对有界集 $P subset.eq bb(R)^d$，记 $L_q(P)=lr(\{u in bb(Z)^d | u/q in P\})$。若 $P$ 的拓扑边界 Lebesgue 测度为零，则
$ lim_(q -> infinity) op("card")(L_q(P)) / q^d = op("vol")(P) $
以边长 $q^(-1)$ 的半开方块铺砌空间，指示函数上的支配收敛给出极限；仿射超平面均为零测集。该条件不可删：有理横坐标的单位方形体积为零，却恰含 $q^2$ 个尺度为 $q^(-1)$ 的格点。

#definition[完美环与完美核][设 $p$ 为素数，$R$ 为交换环且 $p$ 在其中为零。令 $F(x)=x^p$；若 $F$ 为双射，称 $R$ 为 $p$-完美环。完美核
$ R_"perf" = inter.big_(n >= 0) F^n(R) $
是所有迭代像的交；当 $R$ 约化时，它是 $R$ 的最大完美子环。]

#definition[Frobenius 分裂与闭包][Frobenius 分裂是满足
$ sigma(a^p b) = a sigma(b), quad sigma(1) = 1 $
的可加映射 $sigma:R->R$；若 $sigma(I) subset.eq I$，称理想 $I$ 与 $sigma$ 相容。理想 $I$ 的括号幂定义为
$ I^[q] = op("span") lr(\{x^q | x in I\}) $
特征 $p$ 中有 $I^[p^e]=F^e(I)$。再定义
$ I^(1/p^e) = lr(\{x in R | x^(p^e) in I^[p^e]\}), quad I^F = union.big_(e >= 0) I^(1/p^e) $
令 $R^∘$ 为不属于任何极小素理想的元素所成的乘法幺半群；$x in I^*$ 当且仅当存在 $c in R^∘$，使充分大的 $e$ 均满足 $c x^(p^e) in I^[p^e]$。等式 $I^F=I$ 与 $I^*=I$ 分别定义 Frobenius 闭理想与紧闭理想。]

#theorem[完美环的局部性与无穷小刚性][完美性对环同构、任意直积、滤过余极限和局部化稳定，并可在一族生成单位理想的主局部化上，或逐个素理想检验。沿 $F$ 反复取根所得余极限到 $R$ 的典范映射以幂零根基为核；它为同构当且仅当 $R$ 完美，$F$ 满射时 $R$ 模幂零根基同构于该余极限，约化时其像为完美核。若 $A$ 是完美 $R$-代数，则所有 $R$-导数消失，$Omega_(A/R)=0$，故 $A/R$ 形式非分歧；完美环之间的代数形式 étale。若 $f:R->S$ 是 $p$-根式同态，即每个 $b in S$ 的 $b^p$ 属于 $f(R)$，且 $f$ 也是 étale，则 $f$ 为同构。因此 étale 代数的相对 Frobenius 是同构，Frobenius 为 étale 当且仅当环完美，完美环上的 étale 代数仍完美。]

#proof[主开覆盖上的根可相容粘合，故局部性成立。若 $a=b^p$，则 $D(a)=p b^(p-1)D(b)=0$，从而所有导数及 Kähler 微分消失。完美环之间的幂零扩张提升由两侧 Frobenius 双射性得到；相对 Frobenius 在 étale 情形下既 étale 又为 $p$-根式，因而由同构判别为同构。]

括号幂含于普通幂，且正指数不改变根；若理想由 $n$ 个元素生成，则
$ (op("span") s)^(n(q-1)+1) subset.eq (op("span") s)^[q] $
特征 $p$ 中迭代括号幂服从指数加法律，平坦的 $F$ 还使其与交及有限生成商理想可交换。分裂的迭代满足
$ sigma^e(a^(p^e)b)=a sigma^e(b), quad sigma^e(a^(p^e))=a $
故 $F$ 单射且分裂环约化；完美环则有唯一的逆 Frobenius 分裂。分裂对同构、任意直积、局部化、线性可裂子代数及相容商稳定；相容理想构成完全子格，零化子、伴随素理想以及 Noetherian 情形下的极小素理想仍相容。分裂把 $I^[p^e]$ 送回 $I$，故分裂环中 $I^F=I$。一般总有 $I subset.eq I^F subset.eq I^*$；Frobenius 闭包幂等，而在 Noetherian 环中紧闭包幂等，素理想与根式理想紧闭。平坦 Frobenius 或正则性使所有理想紧闭，正规 Noetherian 整环的主理想亦紧闭。

#theorem[Cartier 迹与初始项判别][设 $k$ 为完美环，$Sigma$ 为有限变量集，$S$ 为 $k$ 上的多项式环。令 $Gamma$ 为坐标均属于 $0,dots,p-1$ 的多重指标集；逆 Cartier 算子 $C_gamma$ 由相应系数的唯一 $p$ 次根给出，并满足唯一的展开
$ f = sum_(gamma in Gamma) C_gamma(f)^p X^gamma $
令 $delta_i=p-1$，Frobenius 迹为 $op("Tr")=C_delta$。Kronecker 配对给出
$ S arrow.l.r.double op("End")_(p^(-1))(S) $
若 $op("Tr")(h)=1$，则 $sigma_h(f)=op("Tr")(h f)$ 是分裂，且所有分裂均由此唯一得到；Fedder 判别为
$ sigma_h "与" I "相容" <=> h in (I^[p] : I) $
若多项式 $G$ 关于某单项式序的首项指数为全变量指数，且首项系数的 $p-1$ 次幂为 $1$，则 $op("Tr")(G^(p-1))=1$；所得分裂与每个由 $G$ 的因子生成的理想相容。]

#proof[将单项式按指数模 $p$ 分组并逐系数取根，即得 Cartier 展开及其唯一性。Kronecker 配对给出迹对偶与迹分类，Fedder 判别随即由 $h I subset.eq I^[p]$ 的迹条件得到。初始项情形中只有全变量指数在迹中产生贡献，首项系数的归一化给出迹值 $1$。]

取 $G=product_(i in Sigma) X_i$ 得到标准仿射分裂，它与所有平方自由单项式理想相容；变量枢轴构造则同时相容于各子族生成的理想。若局部环 $R$ 作为标量作用经 $F$ 扭曲的基环上的模是投射的，则真理想 $J$ 的商环分裂可提升为 $J$-相容分裂。闭包链可严格：在 $bb(F)_p[X^2,X^3]$ 中，$X^3 in (X^2)^F$ 而 $X^3 in.not (X^2)$；在 Fermat 三次曲线
$ bb(F)_7[X_0,X_1,X_2]/(X_0^3+X_1^3-X_2^3) $
中，令 $J=(X_0,X_1)$，则 $X_2^2 in J^*$ 而 $X_2^2 in.not J^F$。此外，$bb(F)_p[X_0,X_1]$ 中 $m=(X_0,X_1)$ 满足严格包含 $m^[p] subset m^p$；非约化环中 Frobenius 满射也不必推出完美性。

== 广义逆与 Gorenstein 对偶

#definition[广义逆][
设 $M$ 为含幺半群。若 $a y a=a$，称 $y$ 为 $a$ 的内逆；若 $a x=x a$、$x a x=x$、$a^k x a=a^k$，称 $x$ 为 $a$ 的指数 $k$ 的 Drazin 逆，$k=1$ 时称群逆。左 Drazin 逆满足 $a x a=x a^2$、$x^2 a=x$、$x a^(j+1)=a^j$，右 Drazin 逆满足 $a y a=a^2 y$、$a y^2=y$、$a^(j+1)y=a^j$。若存在 $x,y,p,q$ 使 $x a^(p+1)=a^p$ 且 $a^(q+1)y=a^q$，称 $a$ 强 $pi$-正则。给定 $v,w,b,c$，若存在 $s,t$ 使 $y=b s w y$、$y=y v t c$、$y v a w b=b$、$c v a w y=c$，称 $y$ 为 $a$ 的 $(v,w)$-加权 $(b,c)$-逆。在含幺环 $R$ 中，若 $z$ 与所有和 $a$ 交换的元素交换，且 $z a z=z$、$a-a^2z in sqrt(J(R))$，称 $z$ 为伪 Drazin 逆。
]

内逆存在当且仅当 $a$ 为 von Neumann 正则元，也当且仅当它有半群逆；此时 $y a y$ 是半群逆，正则性也可由主左、右理想由幂等元生成或有补来刻画。加权逆若存在则唯一；在半环中，它由 $y v a w y=y$、$y v R=b R$ 与 $R w y=R c$ 刻画。取 $v=w=1$、$b=c=a^k$ 正好得到指数 $k$ 的 Drazin 逆，$k=1$ 时得到群逆；零化子型与混合型变体给出相应的放宽。Hartwig–Jiang 判据为 $a in a^2 R inter R a^2$。

#theorem[Drazin 逆与谱幂等元][
设 $R$ 为含幺环，$a in R$。以下等价：$a$ Drazin 可逆；$a$ 强 $pi$-正则；$a$ 同时左、右 Drazin 可逆；存在与 $a$ 交换的幂等元 $p$，使 $a p$ 幂零且 $a+p$ 为单位。Drazin 逆 $a^d$ 唯一；对 $k>=1$，$x$ 是指数 $k$ 的逆当且仅当 $a x=x a$、$x a x=x$ 且 $(a-a^2x)^k=0$。谱幂等元 $p_D(a)=1-a a^d$ 是上述唯一的 $p$，并且 $p_D(a)=0$ 当且仅当 $a$ 为单位；对 $l>=1$，$(a p_D(a))^l=0$ 当且仅当 $op("ind")(a)<=l$。
]

#proof[
左右幂吸收分别给出单侧逆的显式幂公式，双交换子性质则给出跨指标唯一性。缺陷 $a-a^2x$ 的幂零性刻画幂稳定；令 $p=1-a x$，在角环 $(1-p)R(1-p)$ 中压缩后的 $a$ 为单位，由此得到 $a+p$ 可逆。反向由幂零有限展开恢复 $x$。
]

在含零幺半群中，Cline 公式为 $(a b)^d=a((b a)^d)^2b$；若 $a b$ Drazin 可逆，则 $b a$ 也可逆，且 $abs(op("ind")(a b)-op("ind")(b a))<=1$。若 $X^k g(X)$ 零化 $a$ 且 $g(0)$ 为单位，写 $g(X)=g(0)+X h(X)$、$u=-g(0)^(-1)h(a)$，则 $op("ind")(a)<=k$ 且 $a^d=a^k u^(k+1)$。对域上的整元，Drazin 指标等于 $0$ 在 $op("minpoly")_K(a)$ 中的根重数；特别地，域上的方阵均 Drazin 可逆。若 $U$ 为单位矩阵且 $N^k=0$，则
$ mat(delim: "(", U, B; 0, N)^d = mat(delim: "(", U^(-1), sum_(j=0)^(k-1) (U^(-1))^(j+2) B N^j; 0, 0) $。
单位共轭保持指标与逆，置换相似保持可逆性和最小多项式。将幂零缺陷换成 $sqrt(J(R))$ 后，伪 Drazin 逆仍唯一；其存在等价于存在双交换子中的幂等元 $p$，使 $a+p$ 为单位且 $a p in sqrt(J(R))$。Drazin 可逆蕴含伪 Drazin 可逆，而交换局部环上的上三角矩阵环是伪极性环。

#definition[Gorenstein 对象][
设 $R$ 为交换环，$A$ 为含幺 $R$-代数。相对对偶双模为 $omega_(A/R)=op("Hom")_R(A,R)$，其左作用在 $x$ 处取 $f(x a)$，右作用取 $f(b x)$。若 $A$ 作为 $R$-模有限生成投射，并分别有左、右模同构 $A tilde.eq omega_(A/R)$，称 $A$ 为 Gorenstein $R$-代数。对局部环，有限生成模 $M$ 满足 $op("depth")_R M>=op("dim") R$ 时称为极大 Cohen–Macaulay 模。交换 Noetherian 环若具有有限自内射维数，则称为 Iwanaga–Gorenstein 环。对 Artin 局部环，令 $D_omega(M)=op("Hom")_R(M,omega)$；若 $D_omega$ 保持短正合列，且对有限生成模有 $M tilde.eq D_omega(D_omega(M))$，同态乘法给出 $R tilde.eq op("End")_R(omega)$，则称 $omega$ 为零维 canonical module。
]

有限生成投射时，对偶双模的标量扩张给出同构；投射代数上的余诱导保持内射维数上界。对理想记 $(G:J)=lr(\{r in R | r J subset.eq G\})$；若 $G subset.eq J$、$G subset.eq K$、$K=(G:J)$、$J=(G:K)$，称 $J,K$ 模 $G$ 链接。

#theorem[Gorenstein 对偶与同调刻画][
设 $(R,m)$ 为交换局部环，$k=R/m$。若 $R$ 为 Artin 环，则 $k$ 的任一内射包络 $E_0$ 是零维 canonical module；对任一 canonical module $omega$，有限生成模的 Matlis 双对偶及同态乘法同构均成立，且 canonical module 在线性同构意义下唯一。$R$ 为 Artin Gorenstein 环当且仅当极大理想的 socle 为单模，当且仅当 $R$ 自内射，当且仅当 $R$ 为 Iwanaga–Gorenstein 环；此时对任意理想 $I$ 有 $op("ann")(op("ann")(I))=I$ 及 $op("length")_R(op("ann")(I))=op("length")_R(R/I)$。若 $R/G$ 为 Artin Gorenstein 局部环且 $J,K$ 模 $G$ 链接，则 $op("length")_R(R/J)+op("length")_R(R/K)=op("length")_R(R/G)$。若 $R$ Noetherian、$E$ 有限生成，则 $op("injdim")_R E<=n$ 当且仅当对所有 $j>n$ 有 $op("Ext")_R^j(k,E)=0$；若 $op("injdim")_R E=n$、$op("depth")_R M=t$，则 $t<=n$，$op("Ext")_R^i(M,E)=0$ 对 $i>n-t$ 成立，而 $op("Ext")_R^(n-t)(M,E)$ 非零。若 $R$ 为 Iwanaga–Gorenstein 局部环，则 $op("injdim")_R R=op("depth")_R R=op("dim") R$；有限生成模 $M$ 为极大 Cohen–Macaulay 模，当且仅当对所有 $i>0$ 有 $op("Ext")_R^i(M,R)=0$，也当且仅当它 Gorenstein-投射或全自反。极大 Cohen–Macaulay 模对扩张封闭，并可嵌入有限自由模且余核仍为极大 Cohen–Macaulay；Gorenstein-投射模的稳定范畴与奇点范畴三角等价，正则局部超曲面上的矩阵分解范畴与商的奇点范畴三角等价。
]

#proof[
零维情形由 Baer 准则、长度归纳和 Matlis 双对偶得到，内射包络的本质 socle 给出 canonical 性质。Artin Gorenstein 商中的 colon 短正合列与双零化子给出长度恒等式和链接对偶。Bass 判据与 Ischebeck 公式由维数移位、正则元约化和剩余域检测推出。完全解消给出极大 Cohen–Macaulay 模的等价刻画，将有界导出范畴模去完美复形则给出奇点范畴的三角等价。
]

若交换有限生成投射代数上的线性泛函 $tau$ 使由 $(a,b)$ 取值 $tau(a b)$ 的乘法配对为双射，则 $tau$ 是 Gorenstein trace，并在有限维情形诱导子空间正交对偶。有限变量多项式环对分次 Macaulay socle 理想的商是 Gorenstein 代数；光滑三次型分解为线性式与二次式之积时，相应 socle 理想由这些因子生成，Gram 矩阵秩为 $2$。正则局部环对正则序列的 Artin 商是 Artin Gorenstein 环；Wiebe 判据进一步以行列式条件保证矩阵变换后的商为 Artin 完全交 Gorenstein 环。一维解析约化局部整环的 almost Gorenstein 性可由正规化中的 canonical 分式理想刻画。例如，$bb(Z)/4bb(Z)$ 与对偶数代数均为 Artin Gorenstein；$3 times 3$ Jordan 位移矩阵的 Drazin 指标为 $3$，而无限维单侧右移不是 Drazin 可逆。

== 分次代数与分次表示

#definition[内部分次与可分次模][
设 $R$ 为交换环，$A$ 为 $R$-代数。若 $A$ 的加法群是齐次分量 $cal(A)_i$ 的内直和，且
$ cal(A)_i cal(A)_j subset.eq cal(A)_(i+j) $，
则称 $A$ 为内部分次代数。齐次理想是稳定于所有齐次投影的理想；分次模与次数平移类似定义。记 $U$ 为忘掉分次的函子，有限生成模 $M$ 称为可分次的，若它同构于某个有限生成分次模在 $U$ 下的像。
]

保次数的环等价或代数等价的逆自动保次数，并逐分量诱导同构。齐次子幺半群给出分次局部化；第 $d$ 个 Veronese 子代数由次数被 $d$ 整除的分量张成，其 Reynolds 投影给出重新分次。群分次除法代数的支撑是子群，零次分量一维时它同构于扭群代数；矩阵代数可由入口次数诱导分次。有限维群分次代数的交换子理想、正则迹型核与 Jacobson 根均为齐次，在特征零或维数小于特征时，后两者相等。

#theorem[齐次理想与链条件][
若分次幺半群右可消去，则齐次理想的商理想与饱和仍为齐次。对 $bb(N)$-分次交换环，Noetherian 性等价于齐次理想满足升链条件，也等价于 $cal(A)_0$ Noetherian 且由正次数分量生成的无关理想有限生成。Artinian 性等价于 $cal(A)_0$ Artinian、各 $cal(A)_n$ 为有限 $cal(A)_0$-模且高次消失。若分次幺半群线性有序、可消去且环 Noetherian，则齐次理想有齐次极小准素分解，有限生成分次模有有限齐次素理想滤过，各分次分量的伴随素理想之并有限。
]

#theorem[分次 Artin 表示][
设 $R$ 为交换 Artin 环，$Lambda$ 为 $bb(Z)$-分次 Artin $R$-代数。有限分次模不可分解当且仅当其底层模不可分解，可分次模的直和项仍可分次；两个不可分解分次模若底层同构，则只相差一个次数平移。每个有限分次模均有分次投射盖和极小投射表示。以 Matlis 对偶与转置定义分次 Auslander–Reiten 平移，则每个有限不可分解非投射模均位于分次几乎分裂序列的右端，且 $U$ 保持并反射几乎分裂性。
]
#proof[取极小分次投射表示并对转置作 Matlis 对偶；次数正交性保证所得映射及短正合列仍具有分次结构。]

对 $k$ 的非零元 $s$，令 $alpha_s$ 在 $cal(A)_i$ 上乘以 $s^i$；沿 $alpha_s$ 限制标量得到自等价 $T_s$，它保持有限生成性、投射性与 Gorenstein 投射性。

#theorem[可分次性判别][
设 $k$ 为代数闭域，$Lambda$ 为有限维 $bb(Z)$-分次 $k$-代数，$M$ 为有限生成 $Lambda$-模。则 $M$ 可分次当且仅当存在无穷多个 $s$ 使 $T_s M$ 与 $M$ 同构；若对固定 $alpha$ 及无穷多个 $beta$ 有 $T_alpha M$ 同构于 $T_beta M$，结论仍成立。特别地，
$ op("Ext")^1_Lambda(M,M)=0 $
蕴含 $M$ 可分次。
]
#proof[刚性情形中，消失的扩张群使 Hochschild 上同调类均为内换位子。逐次解出差异方程得到形式幂级数解，再由平坦性与 Zariski 稠密性下降为多项式矩阵，从而产生无穷多个标量扭转。]

对各齐次分量有限维的多重分次 $k$-代数 $B$，定义
$ H_B=sum_alpha op("dim")_k(B_alpha)X^alpha $。
正前缀截断 $[P]_+$ 保留满足“所有更低多重次数的系数均为正”的项；逐项序逐系数比较，最小差异序则只在两级数于更低次数完全一致处比较。标准分次商称为 Koszul 代数，若其剩余域有线性分次自由分解。

#theorem[Fröberg–Koszul 定理][
设 $f_1,dots,f_r$ 为齐次元，次数分别为 $delta_1,dots,delta_r$，并令 $I=(f_1,dots,f_r)$。单个关系给出逐项下界
$ [(1-X^(delta_1))H_B]_+ <=_"term" H_(B/(f_1)) $；
一般情形中，$ [H_B product_(l=1)^r(1-X^(delta_l))]_+ $ 在最小差异序下不超过 $H_(B/I)$。若各 $f_l$ 构成弱正则序列，则 Hilbert 级数精确乘以该乘积。固定次数的多项式族只产生有限多个 Hilbert 级数，其泛型级数逐项最小；生成元不超过变量数时，泛型级数等于 Fröberg 预期。若 $I$ 有二次齐次 Gröbner 基，则 $B/I$ 为 Koszul 代数。
]
#proof[单关系下界来自逐次数的秩—零化度计算，正前缀吸收公式给出归纳。维数上半连续性与 Gröbner 基特殊化给出有限性及泛型性；二次 Gröbner 基产生的 Backelin 链构造线性自由分解。]

保次数平坦扩张的 Hilbert 级数相乘；标准分次 Cohen–Macaulay 代数的线性约化数等于相应 Artinian 商之 $h$-多项式次数。若 $f_1,dots,f_n$ 是 $k[x_1,dots,x_n]$ 中次数为 $d_j$ 的齐次正则序列且 $Q=(f_1,dots,f_n)$，则
$ op("dim")_k(k[x_1,dots,x_n]/Q^s)=product_(j=1)^n d_j binom(s+n-1,n) $。

设 $A$ 为最高次数 $m$ 的有限维 $bb(N)$-分次代数。若 $ell in cal(A)_1$ 且所有乘法映射
$ ell^d:cal(A)_j -> cal(A)_(j+d), quad j+d<=m $
均具有极大秩，则称 $ell$ 为强 Lefschetz 元。

#theorem[强 Lefschetz 性质][
在特征零域上，强 Lefschetz 元等价于相容的分次 $frak(s l)_2$-作用；此时 $A$ 分解为标准不可约 $frak(s l)_2$-模的直和。强 Lefschetz 性质对张量积封闭，其强 Lefschetz 元由两个因子的强 Lefschetz 元之和给出。
]
#proof[升降算子由齐次乘法构造；特征零下的半单性给出标准模分解，Clebsch–Gordan 分解则给出张量积稳定性。]

例如，$k[epsilon]/(epsilon^2)$ 具有强 Lefschetz 性质，而 $k[x,y]/(x,y)^2$ 没有；$bb(Q)[x,y]/(x y)$ 是 Koszul 代数，$bb(Q)[x]/(x^3)$ 则不是。

== 分次自由分解、Betti 数与正则性

设 $k$ 为域，$V$ 为有限变量集，$S=k[(x_v)_(v in V)]$ 取标准 $bb(Z)$-分次，并记 $frak(m)=(x_v)_(v in V)$。

#definition[分次 Betti 不变量][
对有限生成分次 $S$-模 $M$，令
$ beta_(i,j)(M)=op("dim")_k (op("Ext")_"gr"^i(M,k))_j, quad P_M(t,u)=sum_(i>=0)sum_(j in bb(Z)) beta_(i,j)(M)t^i u^j. $
再定义
$ op("reg")(M)=sup lr(\{j-i | beta_(i,j)(M) != 0\}), quad op("pd")(M)=sup lr(\{i | exists j, beta_(i,j)(M) != 0\}). $
若 $beta_(i,j)(M) != 0$ 蕴含 $j=d+i$，则称 $M$ 具有 $d$-线性分解。
]

每个有限生成分次 $S$-模都有极小分次自由分解，第 $i$ 项中次数为 $j$ 的基元数正是 $beta_(i,j)(M)$；分次与非分次总 Betti 数一致，变量重命名及保次数的代数同构也不改变这些数据。

#proposition[移位线性分解的判别][
设 $A$ 为非负分次代数。若分次投射分解的第 $n$ 项由内部次数 $d_0+n$ 的元素生成，则该分解极小。对于各项均有次数下界的极小分解，它是 $d_0$-线性的，当且仅当对每个 $n$、每个集中于次数 $p$ 的分次模 $N$，只要 $p != d_0+n$，便有
$ op("Ext")_"gr"^n(M,N)=0. $
]

在 Betti 表中，剪切 $(i,j) mapsto (i,j-i)$ 把 $d_0$-线移到第 $d_0$ 行，因此正则性就是表中非零行的最大指标。

#theorem[Koszul 分解与纯分解公式][
设 $A$ 为交换分次 $k$-代数，$x_1,dots,x_r$ 是次数分别为 $d_1,dots,d_r$ 的齐次弱正则序列。赋予外幂 $b i g w e d g e^p A^r$ 子集权分次后，Koszul 复形成为 $A/(x_1,dots,x_r)$ 的分次投射分解。若 $A=S$ 且 $I=(x_1,dots,x_r)$，则 $beta_(i,j)(S/I)$ 等于满足
$ op("card") T=i, quad sum_(ell in T)d_ell=j $
的 $r$ 元指标集 $T$ 的个数，并且
$ op("pd")(S/I)=r, quad op("reg")(S/I)=sum_(ell=1)^r d_ell-r. $
正次数生成元保证分解极小，而全部 $d_ell=1$ 时分解为 $0$-线性。

若双分次级数 $P$ 仅在 $(u,d_u)$ 处非零，其中 $d_0<dots<d_c$，且其 Euler 多项式满足
$ E_P(T)=sum_(i,j)(-1)^i P_(i,j)T^j=(1-T)^c Q(T), $
则
$ P_(u,d_u)=frac(c!Q(1),product_(ell=0, ell != u)^c abs(d_u-d_ell)). $
特别地，若 $d_u=d_0+u$，则 $P_(u,d_0+u)=binom(c,u)Q(1)$。
]

#proof[
外幂的基由子集给出，其权是所含生成元次数之和；齐次性使 Koszul 微分与增广保持内部次数，弱正则性则给出正合性。正次数使微分的像落在正次数部分中，故分解极小。对纯级数，对数 Euler 导子把 $T^n$ 的系数乘以 $n$，其各次迭代在 $T=1$ 处给出 Betti 矩。因子 $(1-T)^c$ 使前 $c$ 个矩消失，所得 Vandermonde 方程组给出所述闭式。
]

当 $P$ 非零时，上述公式还给出 $Q(1)>0$ 以及各纯 Betti 数的正性；相应差积的最小公倍数整除 $c!abs(Q(1))$。

短正合列给出中间项正则性与投射维数的最大值界；在端点正则性不相差 $1$ 时，Hoa–Tam 等式给出精确的最大值。对非零真齐次理想 $I$，有 $op("reg")(I)=op("reg")(S/I)+1$ 及 $op("pd")(I)=op("pd")(S/I)-1$。Graded Auslander–Buchsbaum 公式写成
$ op("pd")(M)+op("depth")_frak(m)(M)=op("card")V, $
而 Hilbert 合冲定理给出 $op("pd")(M)<=op("card")V$。

#proposition[分裂与张量积公式][
若 $I=J+K$ 是 Betti 分裂，则
$ op("reg")(I)=max(max(op("reg")(J),op("reg")(K)),op("reg")(J inter K)-1), $
$ op("pd")(I)=max(max(op("pd")(J),op("pd")(K)),op("pd")(J inter K)+1). $
若 $I_1,I_2$ 分别位于不相交变量集中，并扩张到同一多项式环，则
$ P_(S/(I_1+I_2))=P_(S_1/I_1)P_(S_2/I_2), $
且相应商模的正则性与投射维数分别相加。
]

单项式极化保持理想及其商的全部分次 Betti 数，因而保持正则性和投射维数。等次单项式理想若有线性商，便有线性分解，其 Betti 数由各线性商所含变量数的二项式系数给出；反之，线性分解迫使该理想是拟线性的。Taylor 复形给出任意有限生成单项式理想的投射分解；若理想有 $p$ 个极小生成元，则第 $s$ 个总 Betti 数不超过 $binom(p,s)$，而 $r$-cover-free 条件由直至 $r$ 次均达到该界来刻画。

深度由齐次素避免与 Mayer–Vietoris 序列控制。对平方自由子商，$I without J$ 中平方自由单项式的最小次数给出深度下界，包含极大的平方自由单项式给出上界，Hilbert 函数不等式进一步细化这些界。域扩张不降低单项式子商在齐次极大理想处的 grade。齐次理想的整闭包仍齐次；Küronya–Pintye 正则性不等式在整闭理想及变量数不超过一的情形成立。线性呈现的等次平方自由单项式理想还把生成元图的直径界归结为代数 Hirsch 猜想。

#corollary[幂与平方自由理想的闭式][
若 $I$ 由 $r$ 个正次数齐次弱正则序列生成，次数为 $d_1,dots,d_r$，并令 $w=max_i d_i$，则
$ op("reg")(I^t)=sum_(i=1)^r d_i-r+1+(t-1)w. $
若 $r=op("card")V>0$ 且 $d>=1$，则
$ beta_(i,d+i)(frak(m)^d)=binom(d+r-1,d+i)binom(d+i-1,i), $
并有 $op("reg")(frak(m)^d)=d$、$op("pd")(frak(m)^d)=r-1$。对平方自由单项式理想有 $op("reg")(S/I)<=op("dim")(S/I)$；对图边理想，这两个量均不超过图的独立数。路径 $P_3$ 给出严格不等式，而 $K_3$ 达到等号。
]

== Gröbner 基的判别、消元与退化

设 $R$ 为交换环，$sigma$ 为变量指标集，$m$ 为单项式序；对非零多项式 $f$，记其首项为 $op("LT")_m(f)$。

#definition[初始理想与标准单项式][
  $ op("in")_m(I)=lr(chevron.l op("LT")_m(f) | f in I chevron.r), quad op("Std")_m(I)=lr(\{ alpha | X^alpha in.not op("in")_m(I) \}). $
]

在域上，初始理想是单项式理想。序理想 $O$ 的边界为 $partial O=(O+Sigma_1) without O$，其中 $Sigma_1$ 是所有一次变量指数的集合；非空 $O$ 的迭代边界分割指数幺半群。有限变量时，Riquier–Janet–Thomas 钳制把非空上集分成互不相交的指数锥，且有唯一满维锥。

#lemma[链判据][设 $G$ 的非零元素均有单位首项系数。则 $G$ 是其生成理想的 Gröbner 基，当且仅当任意两个非零元素可由 $S$ 多项式链连接；链中各项的首指数均不超过两端首指数的最小公倍式，相邻 $S$ 多项式具有低于该公倍式的标准表示。]

#proof[充分性由链的拼接和标准表示归纳得到；必要性则将 $S$ 多项式除以 $G$，再连接所得表示。首项互素的情形即 Buchberger 第一判据。]

首项互素时判据自动成立。极小基的首指数集合与基数不变，约化首一基必为极小基；分次字典序的 $d$-截断保持次数不超过 $d$ 的成员判定。有限变量域上初始理想仅有有限多个，故存在有限泛 Gröbner 基，且可比较的初始理想必相等。

将变量分成不交的两块，块序先比较消元块，再以保留块决胜。

#theorem[分块消元定理][设 $I$ 为 $R[sigma,tau]$ 的理想，$G$ 是其块序 Gröbner 基。则 $G$ 中只含保留变量的成员构成 $I inter R[tau]$ 在限制序下的 Gröbner 基。单辅助变量形式还给出饱和理想，以及左正则除数对应的商理想。]

#proof[收缩理想中任一元素的首项只含保留变量，因而约化它的生成元也只含保留变量。所得余式仍属于收缩理想；若余式非零，其首项可由保留下来的首项约化，矛盾。]

在代数闭扩域上，若 $a$ 是消元理想的零点，且某个 $f in I$ 关于辅助变量的首项系数在 $a$ 处非零，则 $a$ 可延拓为 $I$ 的零点；双曲线说明此条件不可省。图理想与 Rabinowitsch 局部化分别给出多项式和有理参数化的隐式化及 Zariski 闭包。

#theorem[Macaulay 定理][设 $K$ 为域，$sigma$ 有限。单项式理想 $J$ 的 Krull 维数等于使 $J$ 中没有单项式的支集落在 $S$ 内的变量子集 $S$ 的最大基数。对任意 $m$ 有 $ op("dim")(K[sigma]/op("in")_m(I)) <= op("dim")(K[sigma]/I) $；若 $m$ 次数相容，则等号成立。若 $I$ 齐次，则对任意 $m$ 维数相等且 Hilbert 级数相同。对严格正权 $w$，$w$-齐次理想及其初始理想具有相同的加权 Hilbert 级数；若 $I$ 是次数为 $d_i$ 的 $w$-齐次完全交，则 $ H_I^w(t) product_(s in sigma)(1-t^(w_s))=product_(i=1)^k(1-t^(d_i)). $]

#proof[单项式维数公式由坐标素理想得到。一般序下的下界比较标准单项式增长与 Noether 规范化；次数相容时，次数不增的正规形给出反向不等式。齐次情形则逐次比较齐次分次，维数与 Hilbert 级数随之相同。]

根初始理想推出 $I$ 为根理想；在约化环上，平方自由首指数的 Gröbner 基已足够。三角序列本身是 Gröbner 基，其初始理想由主元变量生成，商环同构于余变量多项式环；在域上它是素理想，有限变量时为完全交。保序变量嵌入保持首项、余式和 Gröbner 基；字典序的变量型初始理想还给出相容几何顶点分解。

#theorem[零维判别][设 $K$ 为域，$sigma$ 有限，$G$ 为 $I$ 的 $m$-Gröbner 基。以下条件等价：$K[sigma]/I$ 有限维；$op("Std")_m(I)$ 有限；每个变量均有纯幂属于 $op("in")_m(I)$；$G$ 的首指数包含每个变量的纯幂。若 $L$ 是 $K$ 的代数闭扩域，则这些条件还等价于 $I$ 在 $L$ 中的零点集有限。若 $X_i^(d_i) in op("in")_m(I)$，则 $ op("finrank")_K(K[sigma]/I) <= product_(i in sigma)d_i $，且每个变量满足次数不超过该维数的非零首一单变量多项式。]

#proof[纯幂把标准单项式限制在有限指数盒中；反之，有限维商中各变量幂的线性相关性给出纯幂。零点与极大理想对应，代数闭性将有限维商分解为有限多个点。]

给定指数对 $P$，纯二项式理想由 $X^u-X^v$ 生成。以单项式倍数的对称步生成指数关系，则二项式成员判定恰为该关系；每个等价类有唯一极小指数，域上的约化首一基由纯二项式组成。

#theorem[Sturmfels–Sullivant 定理][设 $a$ 为有限单射格点构型，并位于超平面 $sum_j w_j a_(i j)=1$ 上。若复数域上环面理想的所有分次反字典序初始理想均为平方自由单项式理想，则该构型为二能级构型；等价地，中心化极多面体的每个极面泛函在构型上至多取两个值。]

#proof[平方自由初始理想给出 Stanley–Reisner 复形，反字典序的拉回约化把每个纤维送到极小代表。有限子空间回避引理提供严格正权，极点泛函的两个正值随即导出矛盾，故每个极面泛函只能取两个值。]

在 $bb(Q)$ 上，可计算的 Buchberger 完备化结合块消元与一次线性化，给出坐标限制子模的基；零余维环面纤维积继承因子的二次 Gröbner 基，$2 times 2$ Segre 二次曲面即为其例。

== Gröbner 插值、菱形引理与泛初始理想

设 $K$ 为域，$sigma$ 为变量指标集，$Xi subset.eq K^sigma$ 为有限点集。令
$ I(Xi) = lr(\{ f in K[x_i] | forall xi in Xi, f(xi)=0 \}) $
为消失理想。逐点求值以 $I(Xi)$ 为核且为满射：在各点取 Kronecker 值的 Lagrange 指示多项式给出右逆。故这些指示多项式的陪集构成商代数的正交幂等元基，并且 $K[x_i]/I(Xi) tilde.eq K^Xi$。

称 $K$-子空间 $P subset.eq K[x_i]$ 为 $Xi$ 的插值空间，若求值限制在 $P$ 上为双射；等价地，$Xi$ 上每个函数恰由 $P$ 中一个多项式插值。此时 $op("dim")_K P=|Xi|$，且 $K[x_i]$ 是 $P$ 与 $I(Xi)$ 的直和；反之，维数为 $|Xi|$ 且与 $I(Xi)$ 不相交时亦然。若按点 $xi_1,dots,xi_r$ 排列的 $q_1,dots,q_r$ 张成 $P$，并满足 $q_j(xi_i)=delta_(i j)$（$i<=j$），则称其为上单位三角 Newton 基。逐次 Newton 约化给出到 $P$ 的 Lagrange 投影。

指数向量上的单项式序是与加法相容的严格全序；零指数严格最小时称为全局序，有限变量时全局序良基。设 $M$ 为可逆 $n$ 阶实矩阵，并令 $a prec_M b$ 当且仅当 $M a$ 按字典序小于 $M b$。则 $prec_M$ 是单项式序；它是全局序当且仅当 $M$ 每列的首个非零元为正，是实加权次数序当且仅当首行全正，是整数加权次数序当且仅当首行为严格正整数权向量的正实数倍。有限指数集上的比较总可由严格正整数权实现。变量有限时，非负实权加细先比较权值，再以原序破平局；它恰在原序与该权相容时保持不变。

对理想 $I$，不属于初始理想的指数称为标准单项式，它们构成按整除向下封闭的阶梯。域上的 Macaulay 分解把多项式环分成标准单项式张成空间与 $I$ 的直和，正规形投影不增大首指数。有限阶梯的边界由乘一个变量后落在阶梯外的指数组成。若插值空间的 Lagrange 投影不增大首指数，则称其为降次空间。

#theorem[Buchberger–Möller 定理][设变量集有限。对任意有限 $Xi$，$N=N_prec(I(Xi))$ 是有限阶梯，且 $|N|=|Xi|$；其单项式张成空间是插值空间，相应 Lagrange 投影等于模 $I(Xi)$ 的正规形且不增大首指数。反之，任何由单项式张成的降次插值空间，其指数集必为 $N$。经典算法终止，并输出 $I(Xi)$ 的唯一约化首一 Gröbner 基、$N$ 以及按 $prec$ 单调的上单位三角 Newton 基；从非空子构型的相应降次空间与 Newton 基初始化时，结论亦然。]

#proof[每步取边界中的最小指数作 Newton 约化，按余项是否为零更新 Gröbner 基、阶梯、枢轴点与 Newton 多项式；终止量 $(|sigma|+1)(|Xi|-|N|)+|partial N|$ 严格下降。次数不增性使正规形与唯一插值多项式一致，边界耗尽即得所述输出。]

设 $R$ 为交换环，$X$ 为字母集，在自由结合代数 $R chevron.l X chevron.r$ 中考虑规则 $w_i arrow.r r_i$。词序与左右乘相容且良基，并假定 $r_i$ 只含更小的词；不可约词是不含任何 $w_i$ 的词，重叠与包含歧义来自两个规则首词的重叠或包含。

#theorem[菱形引理][以下条件等价：所有歧义可解；每个歧义的两种约化之差属于由首词更小的规则倍数张成的子模；每个元素有唯一不可约正规形；代数分解为不可约词张成空间与规则理想的直和。因此不可约词给出商代数的自由 $R$-基。对首一多项式集 $S$，以首词及交叠、包含组合表述即得 Bokut–Shirshov 组合菱形引理，并由此得到呈示幺半群的唯一正规词。]

#proof[对歧义词作良基归纳，可解性消去局部分叉并给出唯一正规形；反向则把两种约化应用于歧义本身。直和分解随即把正规形与商模基对应起来。]

若 $X$ 线性有序，把字母排成非降序便得到置换类中的规范代表；它在次数—字典序下不大于原词，并在到交换幺半群的同态下保持不变。

现设 $I$ 为 $n$ 元多项式环中的齐次理想。对每个次数 $q$，取其齐次分量的一组基，经泛可逆线性坐标变换后写出系数矩阵，并在有理函数域上按 $prec$ 从大到小选取贪心主元列。所有次数的泛主元列所对应的单项式生成的理想，称为 $I$ 关于 $prec$ 的泛初始理想，记作 $op("Gin")_prec(I)$。

#theorem[泛初始理想与 Galligo 定理][泛初始理想是齐次单项式理想，保持 $I$ 的 Hilbert 函数，其 $q$ 次首项恰为泛主元。对每个按 $prec$ 上闭的指数集合，它在各次数中的首项数在所有可逆坐标变换所得的初始理想中最大。它作为变换后理想的初始理想在一个非空 Zariski 开集上达到，无限域上这种初始理想唯一。若 $prec$ 为升序，即 $i<j$ 时 $x_i prec x_j$，则任意域上只考察泛上单位三角变换已经足够；若它还具有次数权且 $K$ 无限，则泛初始理想在把 $x_i$ 变为 $x_i+t x_j$ 的初等剪切下不变。任意特征下，把一个指数分量整体移到编号更大的变量仍留在该理想中；特征零时，移动一个单位亦然。]

#proof[贪心主元列给出列空间的一组基，且在所有线性无关列集中按 $prec$ 最大，故得到 Hilbert 函数及前缀极大性。泛最大子式的不消失给出实现泛初始理想的开集，下三角不变性与开集分解则把问题约化为上单位三角情形。再对初等剪切归纳，即得 Borel 不变性、拟稳定性以及特征零时的强稳定性。]

== 自由多项式模的 Gröbner 理论与 Pommaret 基

设 $R$ 为交换环，$sigma$ 与 $iota$ 分别是变量和自由基的指标集，记
$ F=plus.big_(u in iota) R[X_sigma]e_u $。每个元素具有有限模支集；对 $p=(alpha,u)$，相应模单项式为 $X^alpha e_u$。模单项式序由到线性序集的双射 $mu$ 给出，并满足
$ mu(alpha,u)<=mu(alpha+gamma,u) $
以及
$ mu(alpha,u)<=mu(beta,v) => mu(alpha+gamma,u)<=mu(beta+gamma,v) $。
由通常的单项式序和基指标次序可构造位置优先与项优先两种典范模序。非零向量的次数是其支集上序值的上确界，由此定义首单项式、首项系数和首项；零向量取约定值。若 $f,g$ 的首项位置相同，以首项指数的逐坐标最大值 $gamma$ 消去首项，得到
$ op("S")(f,g)=b X^(gamma-alpha)f-a X^(gamma-beta)g $，
其中 $a,b$ 为相应首项系数；位置不同则取零。此时
$ op("deg")_mu(op("S")(f,g))<mu(gamma,u) $。

#definition[模余式与模 Gröbner 基][模单项式 $X^alpha e_u$ 整除 $X^beta e_v$，是指 $u=v$ 且 $beta-alpha$ 的各坐标均非负。称 $r$ 是 $f$ 关于除数集 $B$ 的余式，若 $f-r$ 属于 $B$ 生成的子模，且 $r$ 的每个模单项式均不被任何 $b in B$ 的首单项式整除。称 $G$ 是子模 $M$ 的模 Gröbner 基，若 $G subset M$ 且
$ op("span")_R(op("LT")_mu(M))=op("span")_R(op("LT")_mu(G)) $。]

#theorem[模除法与 Buchberger 判据][设 $mu$ 为良基模单项式序，除数集有限且其首项系数均为单位。则模除法算法终止并给出余式。若 $G$ 是 $M$ 的模 Gröbner 基，则每个非零 $h in M$ 的首单项式被某个 $g in G$ 的首单项式整除；任意两向量的余式相同，当且仅当其差属于 $M$，特别地，余式为零当且仅当原向量属于 $M$。此外，$G$ 是其所生成子模的模 Gröbner 基，当且仅当由 $G$ 中元素两两形成的所有模 S-向量关于 $G$ 的余式均为零。]

#proof[每次用适当的倍数消去一个首项都会严格降低次数，良基性保证过程终止。对 Gröbner 基，首项子模的相等性给出上述整除性质，从而得到成员判别和余式唯一性。S-向量属于生成子模，故必要性成立；充分性则由对最小次数的反例作约化，并以其 S-向量消去剩余首项得到。]

以下单项式理想部分允许系数取自交换半环。固定变量 $X_0,dots,X_(n-1)$，升序分次反字典序先比较总次数；次数相同时，在最小相异指标处指数较小者较大，因而
$ X_0<X_1<dots<X_(n-1) $。
对非零指数 $alpha$，令 $op("cls")(alpha)$ 为其支集中的最小指标。对单项式理想 $I$，记
$ U(I)=lr(\{alpha | X^alpha in I\}) $。
称 $I$ 准稳定，若对每个非零 $alpha in U(I)$ 及 $i>op("cls")(alpha)$，存在 $s in bb(N)$ 使
$ X^(alpha-e_(op("cls")(alpha))+s e_i) in I $。
若在 $i<j$ 且 $alpha_i>0$ 时总有 $alpha-e_i+e_j in U(I)$，则称 $I$ 强稳定；强稳定单项式理想必为准稳定理想。

#definition[Pommaret 除法与 Pommaret 基][称 $alpha$ Pommaret 整除 $beta$，若
$ beta=alpha+gamma, quad op("supp")(gamma) subset.eq lr(\{0,dots,op("cls")(alpha)\}) $；
等价地，$alpha<=beta$，且二者在所有大于 $op("cls")(alpha)$ 的指标处相等。有限集 $H$ 称为指数集 $U$ 的单项式 Pommaret 基，若 $H subset U$，且每个 $beta in U$ 恰有一个来自 $H$ 的 Pommaret 约数。对多项式理想 $I$ 和单项式序 $m$，有限集 $H$ 称为 $I$ 的 Pommaret 基，若每个 $h in H$ 均非零且属于 $I$，其首项指数互不相同，并且这些指数构成 $I$ 的首项理想的单项式 Pommaret 基。]

#theorem[Pommaret 基的判据、存在性与维数][设 $I$ 为真单项式理想。Seiler 判据断言：$I$ 准稳定，当且仅当 $U(I)$ 具有有限单项式 Pommaret 基；这样的基若存在则唯一，并且 $alpha in H$ 当且仅当 $alpha in U(I)$、$alpha!=0$ 且
$ alpha-e_(op("cls")(alpha)) in.not U(I) $。
在域 $K$ 上，每个多项式 Pommaret 基都是 Gröbner 基；若齐次理想 $I$ 的首项理想准稳定，则 $I$ 具有齐次 Pommaret 基。若单项式 Pommaret 基 $H$ 含 $alpha$ 且 $op("cls")(alpha)<j$，则存在 $beta in H$ 使 $op("cls")(beta)=j$。最后，令 $D$ 为最小指标，使每个 $j>=D$ 均有 $a_j e_j in H$；则 $K[X_0,dots,X_(n-1)]/I$ 的 Krull 维数为 $D$。]

#proof[准稳定性保证 Pommaret 约化所需的指数替换留在 $U(I)$ 中，结合指数集的有限生成性质得到有限代表元；上述候选指数的刻画随即给出唯一性。齐次情形通过逐次提升首项并作 Pommaret 约化得到基，而首项指数的整除性质说明所得基也是 Gröbner 基。向上类性质与纯幂指数分别控制各类变量的出现范围，由此可读出商环中素理想链的最大长度。]

== 特征自由的 $q$-模拟、Habiro 多项式与 Hahn 级数

设 $A$ 为交换半环，$q in A$。为使 $q$-模拟在单位根及正特征下仍有意义，不能除以 $1-q$ 或 $q$-阶乘，而应采用无分母的递推定义。
#definition[特征自由的 $q$-模拟][
规定
$ [n]_q = sum_(i=0)^(n-1) q^i, quad [n]_q! = product_(i=1)^n [i]_q. $
并以 $binom(n,0)_q=1$、$binom(0,k+1)_q=0$ 为初值，递推定义
$ binom(n+1,k+1)_q = q^(k+1) binom(n,k+1)_q + binom(n,k)_q. $
有限 $q$-Pochhammer 符号为
$ (a;q)_n = product_(k=0)^(n-1)(1-a q^k). $
将 $q$ 换成 $X$ 即得到相应的普适多项式，其中 Habiro 多项式为
$ (X;X)_n = product_(k=0)^(n-1)(1-X^(k+1)). $
在环中且 $q$ 可逆时，负指标 $q$-整数由 $q^(-1)$ 的相应公式延拓；整数指标 $q$-二项式在 $0<=v<=u$ 之外补零。
]
高斯 $q$-多项式系数由上述二项式递推，满足清除分母的阶乘恒等式；在 $q=1$ 时回到普通多项式系数，其普适多项式首一，并在非平凡半环上具有精确次数。

再置
$ (x-y)_(q,d) = product_(i=0)^(d-1)(x-q^i y), $
令 $sigma_q(X)=q X$，并以 $partial_(q,X)(a X^n)=a[n]_q X^(n-1)$ 定义 Jackson 导数，其中 $n>=1$，常数映为零。
#lemma[Jackson 差分恒等式][
在交换环中，
$ (1-q)X partial_(q,X)(f) = f-sigma_q(f), quad partial_(q,X)(f g) = partial_(q,X)(f)g+sigma_q(f)partial_(q,X)(g). $
且
$ partial_(q,X)((X-y)_(q,d+1)) = [d+1]_q (X-y)_(q,d). $
]
#proof[逐项比较单项式系数即可；下降阶乘公式由乘积递推得到。]

多变量 Jackson 偏导数两两交换，故交错 $q$-微分的平方为零，从而得到坐标 $q$-de Rham 复形；相应的 $q$-Hodge 滤过在微分下稳定，并在 $q=1$ 时化为经典滤过。下降阶乘还满足 $q$-Newton 展开与扭曲 $q$-Vandermonde 公式，整数指标版本则给出 $q$-Chu–Vandermonde 恒等式及 Burge 二次求和。

#theorem[循环分解与共尾整除][
对任意交换环 $R$ 及 $m>=1$，
$ [m]_X = product_(d divides m, d != 1) Phi_d(X), $
而
$ (X;X)_n = (-1)^n product_(d=1)^n Phi_d(X)^floor(n/d). $
若 $0<m$ 且 $k m<=n$，则
$ (X^m-1)^k divides (X;X)_n, $
从而 $Phi_m(X)^k divides (X;X)_n$；反之，
$ (X;X)_n divides (X^(n!)-1)^n. $
因此由 Habiro 多项式与 $X^m-1$ 的幂生成的两族主理想在整除关系下共尾。
]
#proof[将 $X^m-1$ 的循环分解与各因子在 $(X;X)_n$ 中出现的重数相比较即可；两个整除方向分别由 $k m<=n$ 的计数和 $n!$ 的倍数性质给出。]

此外，特征自由的 $q$-Lucas 定理给出：当 $n>=1$、$a,c in bb(N)$ 且 $0<=b,d<n$ 时，
$ Phi_n(X) divides binom(a n+b,c n+d)_X-binom(a,c)binom(b,d)_X. $
在有序交换半环上，普适 $q$-二项式及 Berkovich–Warnaar 变换核具有非负系数，相应线性变换在给定展开下保持正性。Bressoud 广义 Borwein 正性猜想仍是一个开放命题，$K=2$ 的边界例表明其中的严格不等式不能放宽。

现设 $Gamma$ 为线性有序且可消去的交换加法幺半群，$R$ 为交换环。
#definition[Hahn 级数与非负阶数子环][
记 $cal(H)_Gamma(R)$ 为支集良序的 Hahn 级数环。对非零级数 $x$，令 $op("ord")(x)$ 为其最小支集指数，并令 $op("ord")(0)=infinity$。定义
$ V_(Gamma,R) = lr(\{ x in cal(H)_Gamma(R) | op("ord")(x)>=0 \}), $
$ frak(m)_(Gamma,R) = lr(\{ x in cal(H)_Gamma(R) | op("ord")(x)>0 \}). $
二者分别为子环与理想，常数项映射 $V_(Gamma,R) arrow.r R$ 是环同态。
]
若 $op("ord")(x)>0$，形式幂级数可以代入 $x$；内层常数项为零时，复合满足结合律。若 $D$ 为保持可和族的强可加导数，则
$ D(f(x))=f'(x)D(x). $
在交换 $bb(Q)$-代数上，形式指数与对数给出正阶数加法群和主单位群 $1+frak(m)_(Gamma,R)$ 之间的典范群同构。字典序乘积上的 Hahn 级数环典范同构于两层 Hahn 级数环，扭曲导数及兼容的各层导数也可提升到有向塔的余极限。

#theorem[Hahn 赋值环的结构][
常数项映射的核为 $frak(m)_(Gamma,R)$，并以常数级数为截面，故相应商环典范同构于 $R$。元素在 $V_(Gamma,R)$ 中可逆，当且仅当其常数项在 $R$ 中可逆；$V_(Gamma,R)$ 为局部环当且仅当 $R$ 为局部环，此时二者剩余域典范同构。

若 $P in V_(Gamma,R)[X]$、$P(a_0) in frak(m)_(Gamma,R)$，且 $P'(a_0)$ 的常数项可逆，则 $P$ 在 $a_0+frak(m)_(Gamma,R)$ 中有唯一根。因此 $(V_(Gamma,R),frak(m)_(Gamma,R))$ 为 Henselian 对，且 $V_(Gamma,R)$ 为 Henselian 局部环当且仅当 $R$ 为 Henselian 局部环。若系数为域 $K$，则 $V_(Gamma,K)$ 是赋值环，而 $cal(H)_Gamma(K)$ 球形完备。
]
#proof[导数的可逆性在正阶数扰动下保持不变，沿任意线性序索引的割反复作 Newton 单项式修正即可得到根的存在唯一性；球形完备性则由递降陪集链的交非空得到。]

取 $Gamma=bb(R)$、系数域为 $k$，并令 $V=V_(bb(R),k)$。由球形完备性可得形式幂级数环 $V[[X]]$ 是 coherent 环，有限表示模的投射维数至多为 $2$，自由模之间线性映射的核是平坦的，而无挠 $V$-模的投射维数至多为 $1$；当 $k=bb(Q)$ 时，$V$ 不是 Noether 环。

#theorem[Hahn 级数域的闭性][
设 $Gamma$ 为线性有序交换群。若 $K$ 是特征零的域，则
$ cal(H)_Gamma(K) upright("为代数闭域") <=> K upright("为代数闭域且") Gamma upright("可被所有正整数整除"). $
对任意域 $F$，
$ cal(H)_Gamma(F) upright("为实闭域") <=> F upright("为实闭域且") Gamma upright("可被所有正整数整除"). $
]
#proof[精确的 $n$ 次幂判据把幂的存在性归结为阶与首项系数；结合 Hensel 性、Newton 斜率正规化及二次标量扩张即可得到代数闭情形。实闭情形再使用 Artin–Schreier 判据。]

进一步，有限扩张具有赋值正交基且无亏格，其次数等于剩余次数与分歧指数之积；若 $K$ 为 $p$-闭域且 $Gamma$ 可被所有与 $p$ 互素的正整数整除，则 $cal(H)_Gamma(K)$ 仍为 $p$-闭域。有限维除代数 $D/K$ 的 Hahn 级数环仍为除环，而 Tignol 的对角 Hermite 型在指数位于模 $2Gamma$ 的两两不同陪集时各向异性。例如 $cal(H)_(bb(Q))(bb(C))$ 代数闭，$cal(H)_(bb(Q))(bb(R))$ 实闭，前者是后者的二次代数闭包，并严格包含相应的 Puiseux 级数域。

== Hensel 提升与高次型的 Harrison 中心

#definition[Henselian 对][设 $R$ 为交换环，$I$ 为理想。若任意首一多项式 $g in R[X]$ 及 $a_0 in R$ 满足 $g(a_0) in I$，且 $g'(a_0)$ 模 $I$ 为单位时，存在唯一的 $a in R$ 使 $g(a)=0$、$a-a_0 in I$，则称 $(R,I)$ 为 Henselian 对。局部环 $R$ 称为 Henselian 局部环，若其极大理想与 $R$ 构成 Henselian 对。]

#theorem[多元 Hensel 提升][设 $(R,I)$ 为 Henselian 对，$J subset.eq I$。对方阵系统 $f=(f_j)_(j in sigma)$，记 $op("Jac")_f(a)$ 为 Jacobian 矩阵。若各 $f_j(a_0) in J$，且 $op("det") op("Jac")_f(a_0)$ 模 $I$ 为单位，则存在唯一的 $a$ 使 $f(a)=0$ 且 $a_i-(a_0)_i in J$。在同样残差条件下，矩形系统只需一个列子方阵的行列式为模 $I$ 的单位；其余坐标预先给定为与 $a_0$ 模 $J$ 同余后，仍有唯一解。特别地，一元情形不要求多项式首一。若 $Delta=op("det") op("Jac")_f(a_0)$ 为非零因子且各残差属于 $(Delta^2)J$，则 Cramer–Bourbaki 定量版本给出模 $Delta J$ 的唯一提升。]

#proof[在 $a_0$ 处作 Taylor 展开，二次余项在以 $Delta$ 缩放变量后整体提出 $Delta^2$。单位子式使逐坐标的一元非首一提升得以施行；比较两个解的线性余项即可把模 $I$ 的同余加强为模 $J$。矩形情形先固定自由坐标，定量情形则用 Cramer 法则控制余项。]

称首一且正次数、且不能分解为两个正次数首一多项式之积的多项式为首一不可分解多项式。每个首一多项式都是有限个首一不可分解多项式之积；在整环上，这一概念与不可约性一致。局部环上，$R[X]/(f)$ 有非平凡幂等元，当且仅当 $f$ 有上述非平凡首一分解。

#corollary[Henselian 局部代数][设 $R$ 为 Henselian 局部环。每个整的局部 $R$-代数仍为 Henselian 局部环。对非平凡整 $R$-代数 $S$，以下等价：$S$ 局部；$op("Spec") S$ 连通；$S$ 只有 $0,1$ 两个幂等元；$S/frak(m)_R S$ 只有 $0,1$ 两个幂等元。若 $S$ 模有限，则 $op("Spec") S$ 有有限个离散连通分支，且若 $cal(C)$ 为其分支集，有
$ S arrow.l.r.double product_(C in cal(C)) S/frak(I)_C $，
各分支商均为 Henselian 局部环。反之，局部环 $R$ 为 Henselian 的，当且仅当每个模有限 $R$-代数都有这种有限局部乘积分解；局部整环时，还可要求每个模有限整环代数或每个首一不可约多项式给出的 $R[X]/(f)$ 为局部环。]

特别地，若 $R$ 为 Henselian 局部整环，$L$ 为其分式域的代数扩张，则 $R$ 在 $L$ 中的整闭包是以 $L$ 为分式域的 Henselian 局部整闭整环。

赋值方面，若 $O$ 是域 $K$ 的 Henselian 赋值子环而 $L/K$ 代数，则恰有一个 $L$ 的赋值子环收缩到 $O$；它作为子环等于 $O$ 在 $L$ 中的整闭包，且仍为 Henselian 局部环。有限扩张中，$x in O_L$ 当且仅当 $op("N")_(L/K)(x) in O$。有限扩张上延拓的唯一性反过来刻画 Henselian 性。任意秩的 Hensel–Rychlík 引理说，若 $v(f(a_0)) \< v(f'(a_0))^2$，则 $f$ 在赋值子环中由 $v(a-a_0) \< v(f'(a_0))$ 确定的开球内有唯一根，并满足 $v(a-a_0)=v(f(a_0))/v(f'(a_0))$ 及 $v(f'(a))=v(f'(a_0))$。

现在设 $R$ 为交换环，$sigma$ 有限，$f in R[X_sigma]$ 为 $d$ 次齐次型，$d>=3$，且 $d!$ 在 $R$ 中可逆。$f$ 的极化型 $Theta_f$ 由依次沿各向量作方向导数、在原点取值并除以 $d!$ 得到。对称 $d$ 重线性型 $Theta$ 的 Harrison 中心是 $op("End")_R(M)$ 中可在任意两个变量位置之间移动的自同态所成的子代数。令 $H_f$ 为 $f$ 的 Hessian，则
$ Z(f)=lr(\{ A in M_sigma(R) | H_f A=A^t H_f \}) $，
其中 $A$ 的元素视为常数多项式；极化给出 $Z(f)$ 与 $Theta_f$ 的多线性 Harrison 中心的规范同构。可逆线性换元使 Hessian 按合同变换，并使中心按共轭变换。非退化型是指不能经可逆线性换元消去任何变量的型；在域上，$d!$ 可逆等价于特征为零或特征大于 $d$，此时非退化性等价于各偏导数线性无关，也等价于 $Theta_f$ 逐槽非退化，而非零的 Hessian 行列式保证非退化。

若 $f=sum_(a in A)g_a$，且经同一可逆线性换元后，各非零 $d$ 次齐次 $g_a$ 只依赖两两不交的变量组，则称此为直和分解；不能分成两个非零分量直和的型称为不可分解型。若某次可逆线性换元把 $f$ 化为 $sum_(i in sigma)c_i X_i^d$，则称 $f$ 可对角化。

#theorem[Harrison 分解定理][设 $k$ 为域，$f in k[X_sigma]$ 为非退化 $d$ 次齐次型，$d>=3$，且 $k$ 的特征为零或大于 $d$。则 $Z(f)$ 是交换 $k$-代数；$Z(f)$ 中非零、两两正交且和为 $1$ 的有限幂等元族，与 $f$ 的直和分解规范对应。相应分量不可分解，当且仅当对应幂等元不能分裂为两个非零正交幂等元。因此 $f$ 存在不可分解直和分解，且任意两个此类分解仅差指标集之间的双射。对任一直和分解，$Z(f)$ 分解为各限制分量中心的乘积；并且 $f$ 可对角化，当且仅当 $Z(f) arrow.l.r.double product_(i in sigma) k$。]

#proof[极化与 Hessian 的合同公式把 $Z(f)$ 送到 $Theta_f$ 的多线性中心；非退化性使后者交换。中心幂等元给出 $Theta_f$-正交直和，选取适配基便得到坐标投影及两两不交的变量组；反向则由坐标投影落在中心中。将完备幂等元族分解为本原幂等元即得存在性与唯一性，而中心乘积分解给出最后的对角化判别。]

例如，$(bb(Z)/25bb(Z),(5))$ 是 Henselian 对；系统 $X_0^2+X_1-1, X_0+X_1^2-6$ 从 $(1,0)$ 唯一提升到 $(6,15)$。在 $bb(Z)/8bb(Z)$ 上，$2X_0=0$ 的两个根 $0,4$ 说明非零因子条件不可省。另一方面，$bb(Q)$ 上的三次型 $X_0^2X_1$ 非退化且不可分解，却不可对角化。

== Hochschild 上同调、Hilbert–Burch 定理与 Hensel 化

#definition[Hochschild 上链与上同调][
设 $R$ 为交换环，$A$ 为结合含幺 $R$-代数，$M$ 为 $A$-双模。$n$ 次 Hochschild 上链是 $R$-多线性映射 $A^n -> M$；上边缘算子给出上链复形，其上同调记作 $"HH"^n(A,M)$。当 $M=A$ 时，带符号杯积将 $f$ 在前 $m$ 个变元上的值与 $g$ 在后 $n$ 个变元上的值相乘，并带有因子 $(-1)^(m n)$；所得上同调代数记作 $"HH"^\*(A)$。
]

#theorem[低次项与可分性][
带符号杯积与 Koszul 符号化的上边缘使上链直和成为分次微分 $R$-代数。自然地，
$ "HH"^0(A,M) tilde.eq M^A, quad "HH"^1(A,M) tilde.eq op("Der")_R(A,M) "/" op("Inn")_R(A,M), $
其中 $M^A$ 是双模中心，$op("Inn")_R(A,M)$ 是内导子；对称双模的内导子为零。特别地，$"HH"^0(A)$ 是 $A$ 的中心，$"HH"^1(A)$ 是外导子；交换时后者就是全体导子，并且 $"HH"^\*(R) tilde.eq R$。若 $A$ 在 $R$ 上可分，则对每个 $R$-中心的双模及 $n>=1$ 均有 $"HH"^n(A,M)=0$；有限指标集的矩阵代数也具有这一性质。
]
#proof[低次同构由上边缘在零个和一个变元时的公式直接得到。符号选择给出分次 Leibniz 法则；分离幂等元则给出上链复形的收缩同伦，矩阵情形使用其标准分离元。]

给定特征 $epsilon:A -> R$，令 $R_epsilon$ 的左右作用均经 $epsilon$ 给出。保持特征的代数同态诱导上链拉回，并与上边缘交换。对规范化的 $2$-上闭链 $c$ 及线性映射 $s$，由它们在 $R times op("ker") epsilon times R$ 上构造的块上三角表示是含幺代数同态，当且仅当 $c=-delta^1 s$。

对内部分次 $R$-代数 $B$，令 $cal(N)(B)$ 为齐次幂零元生成的双边理想。商 $B "/" cal(N)(B)$ 继承分次，并具有到无非零齐次幂零元之分次代数的泛性质；约化代数的该理想为零。域 $K$ 上的 Snashall–Solberg 猜想断言，每个有限维 $K$-代数 $Lambda$ 的 $"HH"^\*(Lambda) "/" cal(N)$ 都是有限生成的 $K$-代数；自内射与对称情形是相应的两个特殊化。

令 $D(Lambda)=op("Hom")_R(Lambda,R)$，其双模作用由 $(a f)(x)=f(x a)$ 与 $(f b)(x)=f(b x)$ 给出，并记 $Lambda$ 对 $D(Lambda)$ 的平方零扩张为 $T(Lambda)$。

#theorem[平凡扩张与有限生成问题][
标准投影 $T(Lambda) -> Lambda$ 与嵌入 $Lambda -> T(Lambda)$ 组成分裂对。显式上链截面与上边缘交换，故诱导的分次同态 $"HH"^\*(T(Lambda)) -> "HH"^\*(Lambda)$ 满射，模去齐次幂零理想后仍满射。若 $K$ 为域且 $Lambda$ 有限维，则 $T(Lambda)$ 是对称 Frobenius 代数，因而是拟 Frobenius 且双边自内射。一般猜想推出自内射与对称两种特殊化；若某个有限维 $Lambda$ 的上同调模齐次幂零理想后不是有限生成的，则 $T(Lambda)$ 给出同时否定三种猜想的有限维对称反例。
]
#proof[截面由循环插入显式构造，并逐次核验其与上边缘交换。映射 $x=(a,f) |-> f(1)$ 给出对称 Frobenius 泛函；满射性则把目标上的非有限生成性传回平凡扩张。]

在上链上以圆插入定义 Gerstenhaber 括号，其 $(1,0)$ 型括号下降到上同调。

#example[分裂投影不保持 Gerstenhaber 括号][
对任意非平凡交换环 $R$，先取 $R$ 对 $R times R$ 的平方零扩张 $B$，再取 $B$ 对其线性对偶的平凡扩张 $E$。沿分裂投影 $E -> B$ 的上同调收缩 $r$ 存在上闭链 $g$ 与 $f$，使得 $r(lr([g,f])) != 0$，而 $lr([r(g),r(f)])=0$。因此分裂投影诱导的上同调映射一般不保持 Gerstenhaber 括号。
]

设 $R$ 为交换环，$A$ 为 $(n+1) times n$ 矩阵。删去第 $k$ 行所得方阵记为 $A_k$，并令
$ Delta_k=(-1)^k op("det")(A_k), quad phi_A(v)=sum_(k=0)^n Delta_k v_k. $

#theorem[Hilbert–Burch 定理][
若 $R$ 为唯一分解整环，且诸 $Delta_k$ 没有共同非单位因子，则由 $A$ 与 $phi_A$ 组成的序列
$ R^n -> R^(n+1) -> R -> 0 $
正合。任何满足 $psi A=0$ 的线性泛函 $psi$ 都满足 $psi=c phi_A$，从而 $op("im") psi=(c) I_n(A)$，其中 $I_n(A)$ 是诸最大子式生成的理想。
]
#proof[Laplace 展开给出重复列子式恒等式，故 $phi_A A=0$。伴随矩阵恒等式与唯一分解整环中的整除性分别给出核的包含关系及线性泛函的比例性。]

像的 $n$ 阶子式理想恰为 $I_n(A)$；若 $M$ 是 $A$ 的余核，则 $op("Fitt")_0(M)=0$，且 $op("ann") op("Fitt")_1(M)=0$ 当且仅当 $A$ 作为线性映射单射。若行、列次数分别为 $d_i,b_j$，且非零元 $A_(i j)$ 的次数为 $b_j-d_i$，则
$ op("deg") Delta_k=sum_(j=0)^(n-1)b_j-sum_(i=0)^n d_i+d_k. $
在次数平衡时，各最大子式具有次数 $d_k$，余维二重数为 $frac(1,2)(sum_(j=0)^(n-1)b_j^2-sum_(i=0)^n d_i^2)$，且该数为整数。Koszul 列给出正例，而公因子及零因子例子表明上述条件不可删去。

最后设 $K$ 为域，$A$ 为其赋值子环。取 $A$ 在可分闭包 $K^"sep"$ 上的赋值延拓 $B$，并令
$ D_B=lr(\{ sigma in op("Gal")(K^"sep"/K) | sigma(B)=B \}), quad K^h=(K^"sep")^(D_B), quad A^h=B inter K^h. $

#theorem[赋值域的 Hensel 化][
分解群 $D_B$ 在 Krull 拓扑中闭，$A^h$ 是 Henselian 局部环。标准同态 $A -> A^h$ 是局部同态，其收缩恰为 $A$；剩余域保持同构，赋值群也不扩张。 moreover，$K^h=K$ 当且仅当 $A$ 本身是 Henselian 赋值环。
]
#proof[有限 Galois 子扩张中的分解自同构可提升到可分闭包，由此得到闭性与 Hensel 提升。剩余域和赋值群的结论来自对有限子扩张的逼近论证。]

例如，$bb(Q)$ 中 $5$-进赋值子环 $bb(Z)_((5))$ 的 Hensel 化严格大于 $bb(Q)$；而 $bb(Q)((X))$ 的 $X$-进赋值子环已经 Henselian，故其 Hensel 化不扩张底域。

== 上同调、连续微分、Huber 环直积与 Hurwitz 级数

设 $R$ 为交换环，$A$ 为结合 $R$-代数，$M$ 为左右 $R$-作用一致的 $A$-双模。$n$ 次上链是 $R$-多线性映射 $A^n -> M$，以通常的双模 Hochschild 上边缘为微分构成上链复形。记上闭链为 $cal(Z)^n(A,M)$，上边缘为 $cal(B)^n(A,M)$，并令 $"HH"^n(A,M)=cal(Z)^n(A,M)/cal(B)^n(A,M)$，其中 $cal(B)^0=0$。以下以 $Z(A)$ 表示 $A$ 的中心，以 $op("Inn")_R(A)$ 表示内导数构成的子模。

#theorem[低次 Hochschild 上同调][
存在典范的 $R$-线性同构
$ "HH"^0(A,A) equiv Z(A), quad "HH"^1(A,A) equiv op("Der")_R(A)/op("Inn")_R(A). $
]
#proof[零次上闭链条件正是与所有元素交换；一次上闭链恰为导数，而一次上边缘恰为内导数。]

此外，每个 $R$-代数同构 $e:A arrow.l.r.double B$ 在所有次数诱导线性同构 $"HH"^n(A,A) equiv "HH"^n(B,B)$。

现设 $A -> B$ 为 adic 环同态，其中 $A$ 是交换拓扑环，$B$ 是完备 Hausdorff 非阿基米德交换环。记 $T_(B/A)$ 为 $B$ 与自身在 $A$ 上的完备张量积，$m:T_(B/A) -> B$ 为乘法映射，并置 $I_(B/A)=op("ker")(m)$。理想 $I_(B/A)$ 是闭的，$T_(B/A)/I_(B/A) equiv B$，且代数对角理想在 $I_(B/A)$ 中稠密。定义
$ Omega_(B/A)^c=I_(B/A)/I_(B/A)^2. $
这里不要求 $I_(B/A)^2$ 闭。对拓扑 $B$-模 $M$，以 $M$ 的对称双模结构构造平方零扩张，并赋予乘积拓扑。记 $j$ 为商映射，$D(b)$ 为 $iota_1(b)-iota_2(b)$ 在 $Omega_(B/A)^c$ 中的像。

#theorem[连续 Kähler 微分的泛性质][
对每个完备 Hausdorff 非阿基米德拓扑 $B$-模 $M$ 及连续 $A$-导数 $delta:B -> M$，存在唯一的 $B$-线性映射 $L:Omega_(B/A)^c -> M$，使 $L ∘ j$ 在 $I_(B/A)$ 上连续，且 $L(D(b))=delta(b)$ 对所有 $b in B$ 成立。
]
#proof[借助平方零扩张的乘积拓扑，连续导数给出对角理想上的半线性映射；该映射消去理想平方，因而下降至商。闭性与稠密性保证连续延拓及唯一性。稠密像或局部化情形下，完备张量积的典范同构保持乘法核及其平方，由此得到基环不变性。]

该构造对连续环同态具有函子性，并与代数 Kähler 微分沿标量塔相容。若 $A -> A'$ 的像稠密，或 $A'=S^(-1)A$ 为局部化，则完备张量积与连续微分均典范同构；稠密像情形包括满射及分离的一致完备化。相容的拓扑环同构则诱导连续微分的半线性同构。

对交换环直积 $A times B$ 及理想 $I$、$J$，理想乘积、幂与根理想均逐坐标计算，有限生成性也逐坐标判定，且
$ (A times B)/(I times J) equiv (A/I) times (B/J). $
乘积拓扑是 $I times J$-进拓扑，当且仅当两个坐标分别具有 $I$-进与 $J$-进拓扑。定义对中的定义环、定义理想和基本开子群均分解为坐标乘积，整元素环、幂有界子环、拓扑幂零理想及规范约化也逐坐标分解。因此 $A times B$ 是 Huber 环当且仅当两个因子都是 Huber 环，乘积同态的 adic 性亦可逐坐标判定。若 $U$、$S$、$T$ 为 Huber 对，则两个投影给出
$ op("Hom")(U,S times T) equiv op("Hom")(U,S) times op("Hom")(U,T). $
例如 $bb(Z)_2 times bb(Z)_3$ 是 Huber 环却不是 Tate 环，$bb(Q)_2 times bb(Z)_3$ 仍不是 Tate 环，而 $bb(Q)_2 times bb(Q)_3$ 是 Tate 环。

最后，设 $R$ 为交换半环。Hurwitz 级数是系数序列 $a=(a_n)_(n in bb(N))$，加法逐项进行，乘法由
$ (a ∗ b)_n=sum_(k=0)^n binom(n,k)a_k b_(n-k) $
给出，因而无需除以 $n!$。零次项为 $r$、其余项为零的序列给出嵌入 $C:R -> cal(H)(R)$；不定元 $X$ 的系数在次数 $1$ 处为 $1$，其余为零。在交换环上，级数为单位当且仅当其常数项为单位。单侧移位 $delta(a)_n=a_(n+1)$ 是 $R$-导数，且 $delta(X)=1$。指数序列 $E(a)=(a^n)_(n in bb(N))$ 满足 $delta E(a)=a E(a)$ 与 $E(a+b)=E(a)E(b)$。

#theorem[除幂同构][
若 $R$ 为交换 $bb(Q)$-代数，则
$ Phi:cal(H)(R) arrow.l.r.double R[[X]], quad Phi((a_n))=sum_(n=0)^infinity a_n X^n/n! $
是 $R$-代数同构，并将移位导数对应于形式幂级数的导数。
]
#proof[以 $n!$ 归一化后，二项式卷积化为通常的幂级数乘法，移位也随之化为求导。特征零时 $n!$ 在分式域中非零，因而相应的系数映射为单射。]

因此，若 $R$ 为特征零整环，则 $cal(H)(R)$ 到 $op("Frac")(R)[[X]]$ 的自然映射为单射，故 $cal(H)(R)$ 为整环。反之，在特征 $2$ 中有 $X^2=0$，所以 $cal(H)(bb(F)_2)$ 不是整环。

== 理想论中的覆盖、闭包与分解

除特别说明外，设 $R$ 为交换环；非交换情形中的理想均指左理想。

#definition[理想覆盖系][给定指标集 $iota$、元素 $a_i$ 及理想 $I_i$。若各 $I_i$ 均为非零真理想，且 $forall x in R, exists i in iota, x-a_i in I_i$，则称该族为 $R$ 的理想覆盖系；若模理想两两不同，则称严格覆盖系。]

元素 $x$ 属于 $a_i+I_i$ 当且仅当 $x-a_i in I_i$，也当且仅当 $x$ 与 $a_i$ 在 $R/I_i$ 中像相等。覆盖性在指标重排和环同构下不变。零环与域没有覆盖系，有限覆盖系至少含两个陪集。$bb(Z)$ 的 $0+(2)$、$1+(2)$ 给出覆盖系，而
$ 0+(2),quad 0+(3),quad 1+(4),quad 5+(6),quad 7+(12) $
给出严格覆盖系。奇覆盖问题可表述为：存在严格有限覆盖系，且每个模理想均不满足 $I_i subset.eq (2)$。

令 $cal(I)^*(R)$ 为非零真理想全体。交图以不同顶点满足 $I inter J != 0$ 为邻接条件；零化图则取具有非零零化子的非零真理想 $cal(A)^*(R)$，并以 $I J=0$ 为邻接条件。环同构保持两图及其顶点基数。

#proposition[交图的连通性][若 $R$ 有无穷多个非零真理想，则交图连通且直径至多 $2$；若 $R$ 为局部主理想环，则交图是完全图。]

#proof[前者可对任意两个不交顶点构造同时与它们相交的非零真理想；后者由局部主理想环的理想格全序得到。]

至少三个非平凡环的直积仍满足上述连通性，而两个域的直积给出不连通例子。非整环上的 Behboodi–Rakeei 性质是 $cal(A)^*(R)$ 与 $cal(I)^*(R)$ 等势，其猜想断言每个非整环均满足此性质。

记 $Sigma_2(R)$ 为有限平方和全体。理想 $I$ 的实根式为
$ "rRad"(I)=lr(\{x in R | exists k in bb(N), exists s in Sigma_2(R), x^(2k)+s in I\}) $。
它包含通常根式，单调且幂等。

#theorem[实零点定理][设 $K$ 为实闭有序域，$I$ 为 $K[X_1,dots,X_n]$ 的理想，则 $I(V_K(I))="rRad"(I)$。]

#proof[先由单变量 Sturm–Tarski 序列证明实闭域之间的符号条件转移，再用实素理想分离不属于实根式的元素。]

对理想 $I,J$，令 $(I:J)=lr(\{r in R | r J subset.eq I\})$。则 $H subset.eq (I:J) <=> H J subset.eq I$，且 $(I:J K)=((I:J):K)$；理想乘法对任意上确界分配。饱和理想
$ "Sat"_J(I)=union.big_(n>=0)(I:J^n) $
满足 $r in "Sat"_J(I) <=> exists n in bb(N), J^n r subset.eq I$。当 $J$ 有限生成时，此操作幂等并与局部化交换；取 $J=(a)$ 即得主元饱和。

令 $M_a$ 为含 $a$ 的全部极大理想之交。若 $a in Z$ 总推出 $M_a subset.eq Z$，则称 $Z$ 为 $z$-理想；其最小闭包记为 $"cl"_z$。正整数 $n$ 满足 $M_(a^n)=M_a$；闭包与二元交交换，乘积经闭包后稳定，且 $z$-理想对理想商封闭。基本 $z$-理想均幂等等价于 $z$-理想的乘积仍为 $z$-理想。真 $z$-理想若对 $z$-理想乘积满足素性条件便称为 $z$-素理想；$z$-根式是含给定理想的所有 $z$-素理想之交。

Gelfand 环中每个素理想只含于唯一极大理想，故其极大谱为 Hausdorff 空间。对未必有幺的环，双侧诺特性正是双侧理想升链稳定；交换时它与通常诺特性一致。有限个除半环的直积恰有 $2^(|iota|)$ 个理想。在约化环中，含 $a$ 的极小素理想之交为 $"Ann"("Ann"(a))$，故真 $z^circle$-理想的元素均为零因子；理想 $E$ 本质当且仅当 $(0:E)=0$。性质 A 使每个元素均为零因子的理想包含于真 $z^circle$-理想。以正则序列长度的上确界定义序列深度，则非零理想的深度为 $0$，当且仅当每个对该理想正则的元素 $a$ 都满足 $(a)I=I$。

非交换时，左理想 $P$ 完全素是指 $P != R$，且 $P b subset.eq P$、$a b in P$ 时有 $a in P$ 或 $b in P$。极大左理想均完全素；左根式是含 $I$ 的完全素左理想之交，在交换情形等于通常根式，在一般环中包含于 Jacobson 根式。

称 $Q$ 为 $P$-准素的，若 $Q$ 准素且 $sqrt(Q)=P$。对素理想定义
$ P^((n))=lr(\{r in R | exists s in R, s in.not P, s r in P^n\}) $；
对任意理想，再取其各极小素理想符号幂的交。

#theorem[极小准素分解][诺特交换环的每个理想均有极小准素分解；各分量的根式恰为伴随素理想，极小素理想上的分量唯一，并可由补集饱和或局部化收缩恢复。]

#proof[诺特性给出有限准素分解，删去冗余项并合并同根式项即得极小分解；理想商与饱和给出孤立分量的唯一性。]

#theorem[符号幂的刻画][若 $P$ 为素理想且 $n>0$，则 $P^((n))$ 是包含 $P^n$ 的最小 $P$-准素理想，也是 $P$ 处局部化后极大理想幂的收缩。若 $R$ 为交换 $A$-代数，则每个 $A$-导子都把 $P^((n+1))$ 送入 $P^((n))$。]

#proof[符号幂的刻画来自对补集饱和以及局部化收缩；导子情形由 Leibniz 法则归纳，极小素理想情形再取交。]

嵌入分量一般不唯一。二次锥 $bb(Z)[X_0,X_1,X_2]/(X_0X_1-X_2^2)$ 的素理想 $P=(x_0,x_2)$ 满足 $P^2 subset P^((2))$，且 $x_0 in P^((2)) without P^2$。

在 $bb(N)$-分次环中，$alpha(I)$ 是 $I$ 中非零齐次元素次数的下确界；齐次素理想的符号幂以及齐次理想的极小素理想符号幂仍为齐次理想。定义
$ hat(alpha)(I)=op("inf")_(m>=1) alpha(I^((m))_"min")/m $，
其中 $I^((m))_"min"$ 表示上述极小素理想符号幂的交。记 $f r(p)_v$ 为非零点 $v$ 的齐次求值理想。

#theorem[Waldschmidt 常数与 Bézout 整除性][对分次整环中的非零齐次理想 $I$，序列 $alpha(I^((m))_"min")/m$ 收敛到 $hat(alpha)(I)$。若 $K$ 为域，$L$ 为 $K[X_0,X_1,X_2]$ 中非零线性齐次式，齐次式 $F$ 在直线 $L=0$ 上的两两不成比例的非零点 $v_p$ 处分别属于 $f r(p)_(v_p)^((m_p))$，且 $op("deg") F<sum_p m_p$，则 $L divides F$。]

#proof[初次数对符号幂次可加，Fekete 引理给出极限。限制到直线后，非零 $d$ 次齐次式按重数至多有 $d$ 个零点，而符号幂条件给出的总消失重数超过 $d$。]

例如，$bb(Q)$ 上三个坐标点求值理想的交 $I$ 满足 $alpha(I)=2$、$alpha(I^((2))_"min")=3$ 及 $hat(alpha)(I)=3/2$。

== 理想同余、余集拓扑、分式理想、乘法模与半星运算

设 $R$ 为交换环，$S$ 为有限指标集。称 $L$ 为模数族 $(m_i)_(i in S)$ 的最小公倍元，若每个 $m_i$ 整除 $L$，且 $L$ 整除每个公倍元；在主理想环中，这等价于
$ (L) = inter.big_(i in S) (m_i). $
若 $i != j$ 时 $(m_i)+(m_j)=R$，称模数两两互素，并记
$ q_i = product_(j in S without {i}) m_j. $

#theorem[广义中国剩余定理][设 $R$ 为主理想整环。有限系统 $m_i divides x-a_i$（$i in S$）有解，当且仅当对所有指标 $i,j$，
$ a_i-a_j in (m_i)+(m_j). $
若 $d_(i j)$ 是 $m_i,m_j$ 的最大公因元，这等价于 $d_(i j) divides a_i-a_j$。若 $x_0$ 是一个解而 $L$ 是最小公倍元，则 $x$ 是解当且仅当 $L divides x-x_0$。两两互素时，取 $r_i$ 使 $m_i divides r_i q_i-1$，则
$ x = sum_(i in S) a_i q_i r_i $
是一个解。]
#proof[主理想整环中理想和与有限交满足分配律，故可归纳合并相邻系统；相容条件正是合并条件。互素公式逐项模 $m_i$ 检验即可，解集的描述则由最小公倍元的泛性质给出。]

对交换半环，令
$ sigma_r = lr(\{ s in R | (r)+(s)=R \}). $
恒有 $sigma_(r s)=sigma_r inter sigma_s$，且这些集合构成 Macías 拓扑的基；无零因子时，其非零部分也以 $sigma_r^0$ 为基。对交换环，非零理想 $I$ 与满足 $(x)+I=R$ 的 $x$ 给出余集 $x+I$；它们生成 Golomb 拓扑，在整环中构成基。

设 $R$ 为整环，$K$ 为分式域。对分式理想 $I,J$ 定义
$ I/J = lr(\{ x in K | x J subset.eq I \}), quad I^(-1)=R/I. $
恒有 $(I/J)J subset.eq I$ 及 $(I/J)/L=I/(J L)$；若 $J$ 可逆，则 $I/J=I J^(-1)$。定义 $v(I)=(I^(-1))^(-1)$，并称其不动点为除性理想。整闭整环上，非零有限生成分式理想满足 $I/I=R$；Dedekind 整环中所有分式理想均除性，而 $bb(Q)[X_0,X_1]$ 的原点理想 $(X_0,X_1)$ 的 $v$-闭包为整个环，故不是除性理想。

再设 $R arrow.r S$ 是 Dedekind 整环的模有限无挠扩张，分式域为 $K,L$。若 $d in S without {0}$ 且 $d I=frak(n) subset.eq S$，定义
$ N_(S/R)(I)=N_(S/R)(frak(n)) N_(S/R)(d S)^(-1). $
该定义与表示无关，给出保零乘法同态，并满足
$ N_(S/R)(I S)=I^(op("rk")_R(S)). $
在 $L/K$ 可分时，对高度一素理想 $v$ 及非零 $I$，有
$ op("ord")_v(N_(S/R)(I)) = sum_(w inter R=v) f(w/v) op("ord")_w(I), $
其中 $f(w/v)$ 是剩余惯性次数；范数还满足塔传递性。

设 $R$ 为交换半环。若对 $J subset.eq I$ 存在理想 $K$ 使 $J=K I$，称 $R$ 为乘法环；若 $M$ 的每个子模 $N$ 均可写成 $I M$，称 $M$ 为乘法模。伴随理想为
$ theta_R(M)=op("sup")_(x in M)(R x:M). $
乘法模满足 $theta_R(M)M=M$；若 $theta_R(M)$ 有限生成，则 $M$ 有限生成，因而 Noetherian 环上的乘法模均为 Noetherian 模。乘法性对满射像、商、局部化及有限直积封闭，循环模和 $R$ 自身是乘法模。

#theorem[乘法模的局部—整体结构][设 $A$ 为交换局部环。每个乘法 $A$-模均为循环模，故局部乘法环是主理想环。对交换环 $R$ 上有限生成模 $M$，$M$ 为乘法模当且仅当对每个极大理想 $frak(m)$，$M_(frak(m))$ 是 $R_(frak(m))$-乘法模。若 $M$ 忠实，则映射 $I arrow.r I M$ 与 $N arrow.r (N:M)$ 互逆，并给出理想格与子模格的序同构；对任意有限生成乘法模，
$ op("End")_R(M) tilde.eq R/op("Ann")_R(M). $]
#proof[非零局部乘法模满足 $frak(m)M != M$，由此取得循环生成元；有限生成模的子模与余理想均可局部化，故乘法性可逐极大理想检验。忠实性使余理想反映理想序，而乘法模的自同态保持每个子模，故由标量作用得到所列同构。]

若子模格满足 $N inter (P+Q)=(N inter P)+(N inter Q)$，称 $M$ 为分配模。若 $M$ 为 Noetherian 分配模，$N$ 在每个极大理想处局部非零，则存在唯一有限多重集 $cal(S)$，其元素均为极大理想，使得
$ N=(product_(P in cal(S)) P)M. $
局部乘法环的非零理想均为 $frak(m)^k$；$frak(m)$ 非幂零时环为 Dedekind 整环，幂零时为 Artinian 局部主理想环。具有有限多个极小素理想的交换环为乘法环，当且仅当它同构于有限个 Dedekind 整环与 Artinian 局部主理想环的直积；乘法环有有限多个极小素理想当且仅当它为 Noetherian 环。Dedekind 整环上的忠实乘法模同构于该整环或一个非零理想。

设 $R$ 为整环，$K$ 为分式域。半星运算是 $K$ 的 $R$-子模上的闭包算子，固定零并与 $K$ 中标量伸缩交换。令 $R^star=s(R)$；当 $s(R)=R$ 时称其为星运算。定义 $v(E)=(R:(R:E))$，有限型伴随 $s_f$ 由有限生成子模的闭包取上确界得到，并令 $t=v_f$。稳定是指
$ s(E inter F)=s(E) inter s(F). $
理想闭包为 $I^star=s(I K) inter R$，其不动点称拟星理想。含零因子时，以全商环代替分式域并使用广义伸缩公理，正则标量的伸缩仍可交换。

#theorem[拟星理想的极小素理想][设 $s$ 为有限型半星运算。若 $I$ 为拟星理想，则 $I$ 上每个极小素理想仍为拟星理想；包含 $I$ 的极小拟星素理想恰为 $I^star$ 的极小素理想。若 $s$ 稳定且 $Q subset.eq P$ 为素理想，则 $P$ 为拟星理想蕴含 $Q$ 为拟星理想。含零因子的广义运算也满足上述极小素理想保持结论。]
#proof[有限型使闭包可由有限生成子模逼近，故极小素理想构造中的有限性可逐项传递；稳定情形由交分配律沿素理想包含下降。嵌入与比较结论逐点考察闭包即可。]

整环上的半星运算可保序嵌入广义运算，嵌入与有限型伴随及理想闭包交换；$R$ 非域时，两种 $v$ 运算一致。在 $(bb(Z),bb(Q))$ 上有 $t<v$，且 $v$ 非有限型；在 $bb(Z)/4bb(Z)$ 与 $bb(Z) times bb(Z)$ 上，广义 $v$ 运算均严格大于平凡运算，后一环上还有 $t<v$。

最后，设 $R$ 为任意交换环，$Q$ 为其全商环。包含 $Q$ 中正则元的分式理想称正则分式理想；正则分式理想 $J$ 称为典范的，若对每个正则分式理想 $I$ 都有
$ (J:(J:I))=I. $
在一维 Noetherian Cohen–Macaulay 局部环 $(R,frak(m))$ 中，$J$ 为典范分式理想当且仅当
$ op("length")_R((J:frak(m))/J)=1. $
典范 $J$ 还满足长度对偶
$ op("length")_R((J:I)/(J:I'))=op("length")_R(I'/I) $
（$I subset.eq I'$ 均正则），任意两个典范分式理想相差一个单位，且单位理想 $R$ 为典范分式理想当且仅当 $R$ 为 Gorenstein 环。例如 $bb(Q)[[X]]$ 的单位理想是典范的，而 $bb(Q)[X_0,X_1]$ 的单位理想不是。

== 平凡平方零扩张与对偶数环

设 $R$ 为交换环，$M$ 为对称 $R$-双模；关于增广理想与对偶数的初等结论也适用于交换半环。

#definition[平凡平方零扩张][
令 $E$ 的底层加法模为 $R times M$，并规定
$ (r,m)(s,n)=(r s,r n+s m). $
其单位元为 $(1,0)$。增广映射 $pi:E -> R$ 定义为 $pi(r,m)=r$，其核记为
$ K=lr(\{ (0,m) | m in M \}). $
]

#lemma[增广理想的基本性质][
增广理想满足 $K^2=0$，从而 $K^n=0$ 对所有 $n>=2$ 成立，故其幂零指数至多为 $2$。第二坐标给出 $K$ 与 $M$ 的线性同构，而 $pi$ 诱导商代数 $E/K$ 与 $R$ 的典范同构。特别地，$K=0$ 当且仅当 $M=0$；包含于 $K$ 的理想与 $M$ 的子模按包含关系一一对应，包含 $K$ 的理想与 $R$ 的理想按包含关系一一对应。
]
#proof[
乘法公式直接给出 $(0,m)(0,n)=0$。商映射的逆由 $r$ 映到 $(r,0)$ 给出，两个区间对应分别由第二坐标和 $pi$ 的逆像实现。
]

若将 $M$ 换成另一个对称双模 $N$，则任意 $R$-线性映射 $f:M -> N$ 都诱导代数同态，把 $(r,m)$ 送到 $(r,f(m))$；它把相应的增广理想拉回为原增广理想，而线性等价诱导代数同构。

#theorem[理想的完整分类][
设 $J$ 为 $E$ 的理想，令
$ I=pi(J), quad N=lr(\{ m in M | (0,m) in J \}). $
则 $I$ 是 $R$ 的理想，$N$ 是 $M$ 的子模，并且对任意 $r in I$、$m in M$ 都有 $r m in N$。存在唯一的 $R$-线性映射
$ phi:I -> M/N $
使得
$ J=lr(\{ (r,m) in E | r in I and m+N=phi(r) \}). $
反之，每个满足上述相容条件的二元组 $(I,N)$ 及线性映射 $phi:I -> M/N$ 都按此式确定一个理想。因此，$E$ 的全部理想与三元组 $(I,N,phi)$ 一一对应。
]
#proof[
对每个 $r in I$ 选取 $m$ 使 $(r,m) in J$；不同选取之差属于 $N$，故得到良定义的 $phi$。相容条件来自用 $(0,m)$ 乘以理想中的元素，线性性则由理想的加法与数乘封闭性得到；反向构造可直接由乘法公式验证。
]

当 $phi=0$ 时，所得理想是分裂理想，其元素恰为第一坐标属于 $I$、第二坐标属于 $N$ 的元素。该分类还给出按相容二元组分层的理想基数上界。

#corollary[零化理想][
设 $R$ 为整环，$M$ 为无挠 $R$-模。若理想 $J$ 的投影 $pi(J)$ 非零，则 $op("Ann")(J)=0$。非零真理想具有非零零化子，当且仅当它形如
$ lr(\{ (0,m) | m in N \}) $
其中 $N$ 是 $M$ 的非零子模；此时其零化子就是 $K$。因而这类理想与 $M$ 的非零子模一一对应，特别地具有相同的基数。
]
#proof[
若 $d in pi(J)$ 非零，而 $(a,m)$ 零化 $J$，则乘积的第一坐标给出 $"ad"=0$，继而第二坐标给出 $d m=0$；整环性与无挠性迫使 $a=m=0$。投影为零的理想必包含于 $K$，其余结论由上述分类和 $K^2=0$ 得到。
]

若 $R$ 的幂等元只有 $0$ 与 $1$，则 $E$ 的幂等元也只有 $0$ 与 $1$。因此，当 $R$ 为整环或局部环时，$E$ 不存在非平凡的直积分解。

#theorem[对偶数环的截断表示][
取 $M=R$，记 $R[epsilon]=E$ 及 $epsilon=(0,1)$。则增广理想是主理想 $(epsilon)$，并且
$ x epsilon=0 arrow.l.r.double pi(x)=0, quad op("Ann")((epsilon))=(epsilon). $
若 $p_0,p_1$ 分别为多项式 $p$ 的常数项与一次项系数，则 $p(epsilon)=p_0+p_1 epsilon$。赋值同态 $R[X] -> R[epsilon]$ 是满射，其核为 $(X^2)$，故它诱导 $R$-代数同构
$ R[X]/(X^2) arrow.l.r.double R[epsilon]. $
]
#proof[
由乘法公式，$(a,b)epsilon=(0,a)$，从而得到零化子的刻画。多项式模去 $X^2$ 后只剩常数项与一次项，它们分别映到 $p_0$ 与 $p_1 epsilon$，由此得到满射、核及商同构。
]

#example[非分裂主理想][
取 $R=M=bb(Z)$。在 $bb(Z)[epsilon]$ 中，主理想
$ I=(2+epsilon)=lr(\{ 2a+(a+2b)epsilon | a,b in bb(Z) \}) $
的投影及其在增广理想中的核均为 $2bb(Z)$。由于生成元的标量坐标非零，$I$ 不包含于 $(epsilon)$；而 $epsilon$ 不属于 $I$，故二者不可比较。若 $I$ 为分裂理想，它应由两个坐标均属于 $2bb(Z)$ 的元素组成，但生成元 $2+epsilon$ 的第二坐标为 $1$，所以 $I$ 不分裂。
]

== 幂等元、Peirce 分解与清洁环

设 $R$ 为含幺结合环，记 $J(R)$ 为 Jacobson 根。满足 $e^2=e$ 的元素称为幂等元；对幂等元 $e,f$，$e R e$ 与 $e R f$ 分别称为角环与 Peirce 块。有限幂等元族 $(e_i)$ 两两正交且和为 $1$ 时称为完备正交族；对幂等元 $e,f,g$，块乘法把 $e R f$、$f R g$ 送入 $e R g$，不相邻的正交块乘积为零。中心幂等元按乘法构成布尔代数；非零且不能分解为两个非零正交中心幂等元之和者称为块幂等元。幂等元全在中心的环称为阿贝尔环。

#definition[等价与单位共轭][若存在 $a in e R f$、$b in f R e$ 使 $a b=e$、$b a=f$，称 $e,f$ Kaplansky–von Neumann 等价，记为 $e tilde.eq f$。若存在单位 $v$ 使 $v e v^(-1)=f$，称二者单位共轭。Kato–Koliha 交织元定义为 $u(e,f)=e f+(1-e)(1-f)$。]

#lemma[Kato 恒等式][对幂等元 $e,f$，有 $u(e,f)u(f,e)=1-(e-f)^2$。若右端为单位，则 $u(e,f)$ 为单位并实现 $e,f$ 的单位共轭。]

对幂等元 $e$，左、右 Peirce 剪切分别是在 $e$ 上加上 $e x(1-e)$ 与 $(1-e)x e$；它们由相应的单位共轭得到，并保持相应的主单侧理想。有限族 $E_(i j)$ 称为矩阵单位系，如果 $E_(i j)E_(j l)=E_(i l)$，当 $j != m$ 时 $E_(i j)E_(m l)=0$，且 $sum_i E_(i i)=1$。

#proposition[Peirce–Lam–Gabriel 分解][设 $A$ 为交换半环 $k$ 上的代数。有限完备正交族给出 $A$ 与诸 Peirce 块直和之间的 $k$-线性同构；幂等元 $e$ 位于中心当且仅当 $e A(1-e)$ 与 $(1-e)A e$ 均为零。若 $A$ 是除环 $K$ 上有限维空间，则 $op("dim")_K A=sum_i sum_j op("dim")_K(e_i A e_j)$。矩阵单位系把 $A$ 重构为以角环 $E_(i_0 i_0)A E_(i_0 i_0)$ 为系数的矩阵环。有限完备的块幂等元族使中心幂等元与指标子集保序对应，并给出 $A$ 到各角环的有限直积；每个左诺特环都有这样的族。]

左、右半中心幂等元分别满足 $R e subset.eq e R$ 与 $e R subset.eq R e$，同类乘积仍半中心。Baer 环要求每个非空子集的右零化子由幂等元生成；只对单点或主右理想作此要求，分别得到右 p.p. 环与右 p.q.-Baer 环，且 Baer 环左右对称。对模 $M$，Baer 模要求每个子模在 $op("End")_R(M)$ 中的左零化子由幂等元生成，Rickart 模要求每个自同态的核为直和项；半素模的自同态环是半素环。自反环满足 $a R b=0 => b R a=0$；幂等自反环对每个幂等元 $e$ 满足 $a R e=0 <=> e R a=0$。半素环自反，阿贝尔环幂等自反。

对合元满足 $v^2=1$；每个元素均可写成单位与对合元之和的环具有对合性质，特征不为 $2$ 的除环均如此。UU 环要求每个单位 $u$ 满足 $u-1$ 幂零，这等价于其单位群为 $1+op("nil")(R)$；该性质在模幂零元双边理想取商时不变。若素数 $p$ 在 $R$ 中生成的理想幂零，且 $G$ 为局部有限 $p$-群，则群环 $R G$ 的增广理想由幂零元组成。

清洁元是幂等元与单位之和，强清洁元还要求两项可交换；exchange 元要求存在幂等元 $e$，使 $e$ 与 $1-e$ 分别属于 $x$ 与 $1-x$ 生成的双边理想。唯一清洁性要求这样的 $e$ 唯一；nil-clean 元是幂等元与幂零元之和，强 nil-clean 元还要求两项可交换，唯一 nil-clean 性同样要求分解唯一。相应环性质是指每个元素均满足它。von Neumann 正则、强正则、单位正则与 $pi$-正则分别要求对每个 $a$ 存在 $x$ 使 $a x a=a$、$a=a^2x$、存在单位 $u$ 使 $a u a=a$，以及存在 $n>=1$、$x$ 使 $a^n x a^n=a^n$；半正则要求模 $J(R)$ 的商正则且幂等元可提升。

#theorem[等价、提升与正则判别][对幂等元 $e,f$，$e tilde.eq f$ 等价于存在 $x,y in R$ 满足 $x y=e$、$y x=f$，也等价于 $R e$ 与 $R f$ 作为左模同构，或 $e R$ 与 $f R$ 作为右模同构；单位共轭等价于 $e tilde.eq f$ 且 $1-e tilde.eq 1-f$。若 $e-f$ 幂零或属于 $J(R)$，则二者单位共轭；对 $I subset.eq J(R)$，这两种关系在 $R/I$ 中成立当且仅当在 $R$ 中成立。Dedekind 有限环中，$e tilde.eq 1$ 当且仅当 $e=1$。强清洁元是清洁元，清洁元是 exchange 元，阿贝尔环中三者等价。exchange 环沿任意满同态提升幂等元及有限正交族；若 $I subset.eq J(R)$，则 $R$ 为清洁环或 exchange 环，当且仅当 $R/I$ 具有相应性质且幂等元模 $I$ 可提升。唯一清洁环等价于阿贝尔且每个元素模 $J(R)$ 同余于某个幂等元；唯一 nil-clean 环等价于阿贝尔且强 nil-clean。强正则等价于正则且约化，也等价于正则且阿贝尔；单位正则等价于每个元素可分解为单位与幂等元之积；约化的 $pi$-正则环必强正则。]

#proof[相互见证直接给出角环及主理想模同构，Kato 恒等式给出共轭单位，而根中的理想使单位与等价见证可提升。清洁分解产生 exchange 见证，正交族可逐项修正后提升；唯一性和正则性判别分别由模根比较幂等元及构造广义逆得到。]

#example[分离例][$M_2(bb(Q))$ 单位正则而非强正则，且不是阿贝尔环；$bb(Z)/4bb(Z)$ 半正则、唯一清洁且唯一 nil-clean，却不是布尔环；$bb(Z)/3bb(Z)$ 强清洁而不唯一清洁；$T_2(bb(F)_2)$ 是 UU 环却不是阿贝尔环。三阶常数对角上三角整数矩阵环阿贝尔且幂等自反，但不自反；$bb(Z)$ 既不是 exchange 环，也不是 $pi$-正则环。]

== 整闭包、理想整闭包与多项式不变式

设 $A subset.eq B$ 为交换环扩张。满足首一方程 $x^n+a_(n-1)x^(n-1)+dots+a_0=0$ 且 $a_i in A$ 的元素称为对 $A$ 整；若 $x^n in A$ 总推出 $x in A$，则称 $A$ 在 $B$ 中根闭；若 $x^2$ 与 $x^3$ 均属于 $A$ 总推出 $x in A$，则称其半正规。相应的整闭包、根闭包与半正规化分别记为 $overline(A)^B$、$A_"rc"$ 与 $A_"sn"$。理想 $I$ 的整闭包 $overline(I)$ 由齐次首一方程
$ x^(n+1)+sum_(k=0)^n a_k x^(n-k)=0, quad a_k in I^(k+1) $
定义。若 $B$ 由齐次分支 $B_m$ 直和分解，则其子环称为齐次的；群 $G$ 的不动点环记为 $B^G$。

#theorem[闭包的结构][
设 $M$ 为可消去且无挠的交换幺半群，并设 $A arrow.r S$ 为交换环同态。对 $f=sum_(m in M)f_m t^m in S[M]$，$f$ 对 $A[M]$ 整当且仅当每个 $f_m$ 对 $A$ 整。若 $B$ 是 $M$-分次环且 $A$ 为齐次子环，则 $A$-整元素的每个齐次投影仍对 $A$ 整，故 $overline(A)^B$ 齐次。对于 $bb(N)$-分次环，逐步加根所得的可数并就是根闭包，且齐次子环的根闭包仍齐次。恒有
$ A_"sn" subset.eq A_"rc" subset.eq overline(A)^B $；
若 $A$ 在 $B$ 中半正规，则导体理想 $lr(\{b in B | b B subset.eq A\})$ 为根式理想。

理想整闭包包含于 $sqrt(I)$，且每个根式理想均整闭。若 $I$ 有限生成，则 $J subset.eq I$ 是 $I$ 的约化，即存在 $n$ 使 $J I^n=I^(n+1)$，当且仅当 $I subset.eq overline(J)$，也当且仅当 $overline(J)=overline(I)$。整环是 Prüfer 整环当且仅当其所有理想均整闭。若 $k$ 为域而 $I$ 为单项式理想，则 $overline(I)$ 仍为单项式理想，并由满足 $u^n in I^n$ 的单项式 $u$ 生成。
]

#proof[
单项式代数中的整方程经分次余作用展开，消去性与无挠性给出系数判据，齐次投影的整性再由单射余作用传回。根闭包由逐步加根的递增并得到，分次情形则对幂作齐次分解。理想整闭包可由齐次整方程处理；约化关系由有限生成性与行列式论证得到，单项式情形逐指数比较，赋值判据给出 Prüfer 情形。
]

无挠性不可删。令 $B=bb(F)_2[X,Y]/(X^2+Y^2)$，并取 $deg X=0$、$deg Y=1$。元素 $z=overline(X)+overline(Y)$ 满足 $z^2=0$，故对 $bb(F)_2$ 整，但其零次齐次投影 $overline(X)$ 不整；因此整闭包非齐次，常数子环也非根闭。另一方面，在 $bb(Q)[X_0,X_1]$ 中有
$ overline((X_0^2,X_1^2))=(X_0^2,X_0X_1,X_1^2) $；
而在 $(bb(Z)/4bb(Z))[X]$ 中，$2X$ 属于 $overline((X^2))$ 而 $X$ 不属于，故域条件不能省略。

#theorem[不变扩张的下降性质][
设幺半群 $M$ 相容地作用于单射扩张 $B arrow.r.hook C$。若 $B$ 在 $C$ 中整闭，则 $B^M$ 在 $C^M$ 中整闭；特别地，整闭整环在任意群作用下的不动点环仍整闭。

设有限群 $G$ 以 $A$-代数自同构作用于 $B$，且 $A arrow.r B$ 为整扩张。若其核含于 $A$ 的幂零根，则 $"Spec"(B) -> "Spec"(A)$ 满射，扩张满足下降，每个理想与其收缩等高，且两环的 Krull 维数相等；单射情形无须额外条件，因而 $B^G arrow.r.hook B$ 总满足下降。若 $abs(G)$ 在 $B$ 中可逆，则归一化平均给出到 $B^G$ 的线性收缩。故 $B$ 为诺特环时 $B^G$ 亦为诺特环；在保持次数的 $bb(N)$-分次作用下，不变子代数有限生成。若整扩张 $A arrow.r B$ 可由 $A$-线性收缩裂开并满足下降，则 $B$ 为 Cohen–Macaulay 诺特环时 $A$ 亦然；特别地，非模意义下的有限群不动点环保持 Cohen–Macaulay 性。
]

#proof[
相容作用将整方程送入不动点环，逐轨道比较即可得到相对整闭性。有限群轨道给出整性，局部化后对素理想链作下降，再比较收缩链便得到高度与维数结论。归一化平均给出线性收缩；循环纯性推出诺特性下降，齐次收缩给出有限生成，而高度与深度的不等式给出 Cohen–Macaulay 下降。
]

例如，尖点环 $A=bb(Q)[X^2,X^3]$ 非整闭，但多项式环 $A[T]$ 在 $T$ 取负的有限群作用下，其不动点扩张仍满足下降。

令 $F=bb(F)_q$ 为有限域，$q=abs(F)$。对 $x in F^n$，定义 Moore 矩阵
$ M_(q,n)(x)=(x_j^(q^i))_(0<=i,j<=n-1) $
及普适 Moore 行列式 $L_(F,n)=op("det")M_(q,n)(X)$。再令
$ Phi_(F,n)(T)=product_(v in F^n)(T-sum_(j=0)^(n-1)v_j X_j), $
并由展开式
$ Phi_(F,n)(T)=T^(q^n)+sum_(i=0)^(n-1)(-1)^(n-i)c_(F,n,i)T^(q^i) $
定义 Dickson 不变式。若不变多项式集合在两个点上取值相同便判定两点同轨道，则称其为分离集。矩阵 $A$ 称为伪反射，若 $op("rk")(A-I_n)=1$；由伪反射生成的群称为伪反射群。

#theorem[多项式不变式][
Moore 行列式具有分解
$ L_(F,n)=product_(k=0)^(n-1)product_(v in F^k)(X_k+sum_(j=0)^(k-1)v_j X_j) $，
故在 $"SL"_n(F)$ 下不变，而 $L_(F,n)^(q-1)$ 在 $"GL"_n(F)$ 下不变。Dickson 不变式 $c_(F,n,0),dots,c_(F,n,n-1)$ 代数独立，$c_(F,n,0)=L_(F,n)^(q-1)$，且
$ F[X_0,dots,X_(n-1)]^"GL"_n(F)=F[c_(F,n,0),dots,c_(F,n,n-1)], $
$ F[X_0,dots,X_(n-1)]^"SL"_n(F)=F[L_(F,n),c_(F,n,1),dots,c_(F,n,n-1)] $。

若有限群 $G$ 作用于有限集 $iota$ 标记的 $F$-值点上，则有限不变多项式分离集的最小基数等于满足 $q^r>=abs((iota -> F)/G)$ 的最小整数 $r$。在整环上，初等对称多项式以及廉价极化分别给出对称与多重对称分离集；在域上，互素指数的单项式初等对称多项式也给出多重对称分离集。若 $K$ 的特征为零且 $G$ 为 $"GL"_n(K)$ 的有限子群，则 $K[X_0,dots,X_(n-1)]^G$ 由 $n$ 个代数独立的正次数齐次多项式生成，当且仅当 $G$ 是伪反射群。
]

#proof[
Moore 行列式按所有线性形式分解，由此得到半不变性；子空间多项式是 $q$-线性化多项式，其系数经 Galois 下降生成一般线性群的不变式。分离集下界来自 $q^r$ 个可能的取值模式，上界由轨道指示多项式及群平均构造，极化则处理多重对称情形。特征零时，逆转置将矩阵作用化为对称代数作用，再应用抽象的 Chevalley–Shephard–Todd 判据。
]

最后，$bb(Q)$ 上的群 $lr(\{I_2,-I_2\})$ 不含伪反射，其不变环为 $bb(Q)[X_0^2,X_0X_1,X_1^2]$。该环是二维 Cohen–Macaulay 环，但顶点局部环非正则，因而不是二元多项式环。

== 岩泽不变量与雅可比判别

设 $O$ 为完备离散赋值环，$pi$ 为一致化元，$v$ 为归一化加法赋值，并令 $Lambda=O⟦X⟧$。在任意交换环上，$1+X$ 是形式幂级数环中的单位；故系数同态 $phi:R->O$ 诱导完备代换 $R[T,T^(-1)]->O⟦X⟧$，把 $T$ 送到 $1+X$，且在 $phi$ 单射时仍为单射。对非零 $f=sum_(n>=0) a_n X^n$，令 $mu(f)=op("inf")_n v(a_n)$，令 $lambda(f)$ 为商模 $Lambda/(f)$ 的模论不变量，并约定 $lambda(0)=infinity$。在 Noetherian 环上，模在所有高度一素理想处的局部化均为零时称为伪零；记 $M_"pn"$ 为全部伪零子模生成的子模，并以 $M_"pn"=0$ 定义伪零自由。对整环，一般无挠秩取分式域上的维数；将挠子模逐次模去 $frak(p)^k$ 后取特征除子，再作两级差分，即得初等重数。

#lemma[幂级数不变量的刚性][
在上述完备赋值环上，对非零幂级数，模论与系数定义的 $mu,lambda$ 一致，二者对非零乘积可加，扩展的 $lambda$ 对含零的乘积仍可加。$f$ 为单位当且仅当 $mu(f)=lambda(f)=0$；每个非零 $f$ 相伴于 $pi^(mu(f))F$，其中 $F$ 生成 $Lambda/(f)$ 的特征理想。若 $f divides g$、$g!=0$ 且两对不变量相等，则 $f$ 与 $g$ 相伴；若 $f!=0$、$f-g in (pi^m)$ 且 $mu(f)<m$，则 $g!=0$ 且两对不变量不变。
]

#theorem[伪零模、短分解与特征理想][
若 $M$ 是 Noetherian 环上的有限生成模，则 $M_"pn"$ 本身伪零，$M->M/M_"pn"$ 是伪同构，且商模伪零自由。设 $A$ 为 Noetherian 唯一分解整环，$M$ 为有限生成挠模，则初始 Fitting 理想与特征理想在高度一素理想处的局部化相同，且 $op("Fitt")_0^A(M) subset.eq op("char")_A(M)$。若 $A$ 是维数至多二的正则局部环，则 $M$ 伪零自由当且仅当每个有限自由表示的首个合冲模自由，也当且仅当存在 $0->A^s->A^t->M->0$；对挠模可取 $s=t$，并有 $op("Fitt")_0(M)=op("Fitt")_0(M_"pn")op("char")(M)$，故该 Fitting 理想等于特征理想或成为主理想，当且仅当 $M$ 伪零自由。对 $Lambda$ 结论同样成立；在 Noetherian 整闭环上，一般无挠秩与初等重数均为伪同构不变量，因而初等分解唯一。
]

#proof[
在高度一局部化处，初始 Fitting 理想与特征理想都化为同一初等因子的指数，而伪零部分消失。维数至多二的正则局部性结合正则序列论证表明，伪零自由模的首个合冲模自由；方形表示的行列式随即给出特征生成元与 Fitting 分解。$Lambda$ 是二维正则局部环，故结论相同。模去 $frak(p)^k$ 保持伪同构，因而截断长度及其差分不变，给出初等分解的唯一性。
]

设 $k$ 为除环，$ell$ 为 $k$-线性形式。切片 $H_ell=lr(\{x in V | ell(x)=1\})$ 是仿射超平面图册；以其中一点平移可参数化 $op("ker")ell$，而在核外，由 $ell(x)^(-1)x$ 给出的归一化是幂等的，并保持射影点不变。

#definition[雅可比数据][
设 $R$ 为交换环，$sigma,tau$ 为有限指标集，$g=(g_i)_(i in tau)$ 为多项式族。点 $x$ 处的雅可比矩阵为 $J_g(x)=(frac(partial g_i,partial X_j)(x))_(i,j)$，仿射 Zariski 切空间为 $T_x V(g)=op("ker")J_g(x)$。记 $m_x=lr(\{h | h(x)=0\})$；$R$-线性泛函 $D$ 若满足 $D(f h)=f(x)D(h)+h(x)D(f)$，则称为 $x$ 处的点导数。公共零点 $x$ 满足 $m_x subset.not (m_x^2+I)$ 时称为高重解；在域上，雅可比秩等于方程数时称为雅可比光滑。若变量分为竖直变量与底参数，竖直雅可比矩阵只记录对竖直变量的偏导。
]

#theorem[雅可比判别与多项式自同构][
在特征零整环上，非零形式雅可比行列式保证方形多项式族代数独立；任意交换环上，一点处有单位行列式方形子式即足够，整环中不相交变量块上的非常数多项式亦保持代数独立。在域上的公共零点处，高重解、雅可比秩亏与非零切向量等价；切向量同构于消去方程组的点导数，其维数由秩—零化度公式给出，单方程时得到通常的奇异点判据。特征零域上，多项式像的坐标环维数等于最大雅可比秩，且最大秩在非空主开集上达到；代数闭域上，商法则的分子雅可比满射保证有理映射命中非空主开集。对竖直加权齐次族，Euler 恒等式给出 $J_"vert"(x,u)x=(d_i F_i(x,u))_i$；在非零公共零点处，$op("rank")J_"vert"+1<op("card")(sigma)$ 当且仅当存在不与 $x$ 共线的核向量。方形多项式映射可逆当且仅当代换为代数自同构；Noetherian 环上的左逆自动成为双侧逆，可逆性迫使雅可比行列式为单位。特征零域上的 Formanek 定理给出有理函数域的生成，Keller 定理表明双有理且雅可比行列式为单位即可逆；代数闭特征零域上，点映射单射也足够。雅可比猜想断言单位行列式必推出可逆；它在零维、特征零一维及各坐标次数至多一的情形成立，按次数有界的版本对次数与维数具有稳定化性质。
]

#proof[
多元链式法则给出复合映射的雅可比公式，而一阶 Taylor 展开模 $m_x^2$ 将切向量与点导数联系起来。单位子式先给出满射，特征零下的形式雅可比判别再给出代数独立。最大秩由某个非零子式在主开集上达到，结合链式法则得到像的维数公式；Euler 恒等式则来自加权齐次性。Formanek 与 Keller 的定理处理双有理可逆性，Ax–Grothendieck 定理及代数独立性处理单射情形。
]

在 $Lambda=bb(Z)_p⟦X⟧$ 中，令 $M=Lambda/(X)times Lambda/(p,X)$，则 $op("Fitt")_0^Lambda(M_"pn")=(p,X)$，而 $op("Fitt")_0^Lambda(M)=(p X,X^2) subset (X)=op("char")_Lambda(M)$；相反，$Lambda/(X)$ 的两种理想均为 $(X)$。正特征中，$X_0-X_0^p$ 在 $bb(F)_p$ 上的雅可比行列式为 $1$ 却不可逆；$X^p$ 在代数闭包上单射而无多项式逆，实数域上的 $X^3$ 亦如此。严格下三角且对角为单位的多项式映射则可递归求逆。

== Jacobson 根、$Delta$-根与 Kähler 微分

设 $R$ 为含幺结合环，记 $J(R)$ 为 Jacobson 根。若双边理想 $I subset.eq J(R)$，则商映射为局部同态，故 $x$ 为单位当且仅当其像为单位；满射同态为局部同态当且仅当其核含于 $J(R)$。左 Artin 环中，模 $I$ 的正则性与非零因子性均被反射。若 $R/J(R)$ von Neumann 正则且幂等元可提升，称 $R$ 半正则；半准素环均半正则，且该性质沿幂零核分裂收缩保持。准双环的极大单侧理想均为双边理想，相应商为除环。

记 $U(R)$ 为单位群，定义
$ Delta(R)=lr(\{ r in R | forall u in U(R), r+u in U(R) \}) $
及
$ sqrt(J(R))=lr(\{ a in R | exists k in bb(N), k>=1 and a^k in J(R) \}) $.
对 $a in R$，令 $C(a)=lr(\{x in R | a x=x a\})$，并令 $C^2(a)=C(C(a))$。若对每个 $x in C(a)$ 均有 $1+a x in U(R)$，则称 $a$ 拟幂零。若 $a=e+j$，其中 $e$ 为幂等元而 $j in J(R)$，则称 $a$ 为 $J$-清洁元；以 $Delta(R)$ 代替 $J(R)$ 即得 $Delta$-清洁元。唯一清洁要求满足 $a-e in U(R)$ 的幂等元 $e$ 唯一。若幂等元 $p in C^2(a)$ 且 $a+p in J(R)$，则称 $p$ 为 $a$ 的 $J$-谱幂等元；将 $J(R)$ 换成 $Delta(R)$ 得到 $Delta$-谱幂等元。

#theorem[Jacobson 交换性定理][若每个 $x in R$ 均有某个整数 $n_x>1$ 使 $x^(n_x)=x$，则 $R$ 交换。更一般地，若 $I$ 为双边理想，且每个 $x in R$ 满足 $x^n-x in I$，其中 $n>1$ 可依赖于 $x$，则 $R/I$ 交换。]
#proof[幂等条件首先迫使 $R$ 约化，因而其中幂等元均为中心元。先证明除环情形，再据此处理一般环；商环结论直接应用于 $R/I$。]

统一指数情形是直接特例。在 $bb(Z)/6bb(Z)$ 中每个元素均满足 $x^3=x$；而 $M_2(bb(F)_2)$ 中的非零矩阵单位 $E_(0,1)$ 幂零，故该环不满足假设。若素数 $p$ 在交换环 $R$ 中为零，则其完美化可实现为以 Frobenius 映射为过渡的滤过余极限，并带典范的 $R$-代数结构。阶段像满足 $i_n(R) subset.eq i_(n+m)(R)$，每个有限子集及有限族均落入同一阶段，且完美化非平凡当且仅当 $R$ 非平凡；两种标准构造之间有典范的 $R$-代数同构。

#theorem[$Delta$-根的刚性][恒有 $J(R) subset.eq Delta(R)$，且 $Delta(R)$ 是对单位左、右乘封闭的最大右拟正则无幺子环，不含非零幂等元。它为左理想、为右理想或为双边理想，均等价于 $Delta(R)=J(R)$。同构与直积按坐标保持 $Delta$，模 $I subset.eq J(R)$ 的商映射反射它。对 $n>=2$，有 $Delta(M_n(R))=J(M_n(R))$，其元素恰为各条目均属于 $J(R)$ 的矩阵；上三角矩阵环中的成员资格则由对角元逐项判定。]
#proof[单位平移给出拟逆元，并由此得到极大性；理想判据由单位乘法封闭性及 Jacobson 根的刻画推出。矩阵情形利用初等换位矩阵的刚性，上三角情形归结为对角元的单位判据。]

设 $V$ 为相容的 $(R,R)$-双模非含幺环。Dorroh 扩张 $D(R,V)=R plus.o V$ 的乘法为
$ (r,v)(s,w)=(r s,r dot w+v dot s+v w) $.
若 $V$ 右拟正则，则 $D(R,V)$ 中元素为单位当且仅当其第一坐标为 $R$ 中单位，并且
$ Delta(D(R,V))=Delta(R) times V, quad J(D(R,V))=J(R) times V. $
此外，$sqrt(J(R))$ 包含于拟幂零元集合；局部环中 $sqrt(J(R))=J(R)$，上三角矩阵的情形仍由对角元判定，而域上的拟幂零矩阵恰为幂零矩阵。

在环层面，$Delta$-清洁等价于 $J$-清洁，相应的强版本彼此等价，$Delta$-拟极性等价于 $J$-拟极性，唯一 $Delta$-清洁等价于唯一清洁。幂等元全中心的环中，这些清洁、唯一清洁与拟极性条件全部重合。非平凡环的多项式环以及 $n>=2$ 的矩阵环均不是 $Delta$-清洁环；$T_2(bb(F)_2)$ 是 $J$-拟极性环但不是唯一清洁环。在 $bb(Z)_((2))[X]$ 中，常数 $2$ 属于 $Delta$ 根，却既不属于 Jacobson 根，也不是拟幂零元。

设 $S$ 为交换 $R$-代数。称 $R$-导子 $upright("d"):S -> Omega$ 为泛导子，如果它诱导的 $S$-线性映射 $Omega_(S/R) -> Omega$ 为同构。给定 $epsilon:B -> A$，令 $mu_epsilon:B times.o_R A -> A$ 满足 $mu_epsilon(b times.o a)=epsilon(b)a$。二次 Kähler 微分是由形式符号 $upright("d")(x)$ 生成的 $A$-模，模去 $R$-线性关系、乘法
$ upright("d")(x y)=mu_epsilon(x) upright("d")(y)+mu_epsilon(y) upright("d")(x) $
以及关系
$ upright("d")(b times.o 1)+upright("d")(b times.o 1)=upright("d")(1 times.o epsilon(b)) $。

#theorem[Kähler 微分与代数 de Rham 复形][每个 $R$-导子 $D:S -> M$ 都唯一地经 $upright("d")_(S/R):S -> Omega_(S/R)$ 分解为 $S$-线性映射；二次导子也唯一地经二次 Kähler 微分分解。任意两个泛导子由唯一的 $S$-线性同构相联系。在外代数 $Lambda_S Omega_(S/R)$ 上存在唯一的 $R$-线性微分 $upright("d")_"dR"$，它使次数增加一，并满足 $upright("d")_"dR"^2=0$ 及分级 Leibniz 法则；其闭形式模恰当形式给出代数 de Rham 上同调。]
#proof[两个分解性质由相应模的商表示直接得到，泛导子间的唯一同构则由相互提升得到。de Rham 微分由其在 $S$ 与 $Omega_(S/R)$ 上的指定值唯一延拓；平方为零在生成元上验证，函子性则由唯一性推出。]

任意特征下，二次外形式均位于外代数中心。代数同构诱导 Kähler 微分的半线性同构，并保持对数微分
$ upright("dlog")_(S/R)(u)=u^(-1) upright("d")_(S/R)(u) $.
当 $B=R$ 且 $epsilon$ 为标准映射时，二次 Kähler 微分典范同构于 $Omega_(A/R)$。在任意 $bb(Q)$-代数上，多项式环的一次 de Rham 上同调消失；在 $bb(F)_2[X]$ 中，$X thin upright("d")(X)$ 是闭形式而非恰当形式，因而给出非零的一次上同调类。

== Koszul 复形、深度与 Krull 维数

设 $R$ 为交换环，$x=(x_1,\ldots,x_r)$ 为有限序列，$N$ 为 $R$-模。

#definition[Koszul 复形][
令 $I=(x_1,\ldots,x_r)$。复形的第 $p$ 项为
$ K_p(x;N)=Lambda_R^p(R^r) ⊗_R N $，
微分由对 $x$ 的缩并给出，增广为 $K_0(x;N) -> N/I N$。基本一阶合冲为
$ s_(i j)=x_j e_i-x_i e_j $。
若每个 $x_i$ 在 $R/(x_1,\ldots,x_(i-1))$ 上为非零因子，则称 $x$ 为弱正则序列。
]

#theorem[Koszul 正合性与一阶合冲][
若 $x$ 弱正则，则 $K(x)$ 在所有正次数正合。关系
$ sum_(i=1)^r a_i x_i=0 $
当且仅当 $a$ 属于基本合冲生成的子模，也当且仅当它是这些生成元的上三角组合，并可表示为
$ a_i=sum_j M_(i j)x_j $，
其中 $M_(i j)=-M_(j i)$ 且 $M_(i i)=0$。若复形在次数一正合，同一合冲刻画仍然成立。若在每个含 $I$ 的极大理想处，$x$ 的局部化均为弱正则序列，则全局复形在所有正次数正合；若 $R$ 为 Cohen–Macaulay 环且 $I=R$ 或 $r<=op("ht") I$，结论亦成立。
]

#proof[正合性可在极大理想处局部化后检验；不含 $I$ 时 Koszul 复形含有由单位元给出的收缩，含 $I$ 时则应用弱正则性或 Cohen–Macaulay 环中的高度判别。次数一的边界恰好由基本合冲张成。将系数按指标三角化并反对称化即可得到所述矩阵。
]

对交换环 $T$ 的理想 $b subset.eq d subset.eq a$，设 $d$ 由弱正则序列生成。乘法映射
$ mu:(d/b) ⊗_(T/b) (a/b) -> d a/(a b) $
是满射，其核由 $[y] ⊗ [z]-[z] ⊗ [y]$ 生成，其中 $y,z in d$。因此，任何在 $d$ 的纯张量上对称的 $T/b$-线性映射都唯一地经由 $mu$ 分解；核的刻画直接来自一阶合冲定理。

固定秩 $r$ 自由模的有序基，互补次数的带符号楔积配对给出 Poincaré 对偶
$ H_p(phi;N) ≅ H^q(op("Hom")_R(K(phi),N)), quad p+q=r $。
特别地，
$ H_r(x;N) ≅ lr(\{n in N | I n=0\}) $，
而最高次上同调同构于 $N/I N$。若 $x$ 弱正则，则
$ "Ext"_R^q(R/I,N)=0 <=> H_(r-q)(x;N)=0 $；
对 $t<=r$，
$ op("depth")(I,N)>=t <=> H_p(x;N)=0 quad (p>r-t) $，
且深度等于 $t$ 当且仅当 $H_(r-t)(x;N)$ 非零而更高次同调消失。多项式环上的坐标 Koszul 复形还可按 $bb(Z)^n$ 多重次数分解，并逐次数检验正合性；由此得到平方自由单项式理想因子的深度下界。

#proposition[Krull 维数演算][
对任意交换环，
$ op("dim")(R times S)=op("max")(op("dim") R,op("dim") S) $，
$ op("dim") R/(I inter J)=op("max")(op("dim") R/I,op("dim") R/J) $，
且
$ op("dim") R/I=op("sup")_(p in op("Min") I) op("dim") R/p $。
环的维数等于其在各素理想或极大理想处局部化维数的上确界。若 $R$ 为 Noetherian 环且变量数 $s$ 有限，则常数项映射诱导极大谱的双射，并且
$ op("dim") R⟦X_1,\ldots,X_s⟧=op("dim") R+s, quad op("ht")(epsilon^(-1)(I))=op("ht") I+s $。
指标集任意时，维数按扩展自然数中的基数相加。若 $V$ 为赋值整环，则
$ op("dim") V[T]=op("dim") V+1 $。
]

具有全整除性的非平凡交换环的理想全序；此类环为悬链环当且仅当其 Krull 维数有限。模的支撑维数定义为
$ op("sdim")_R M=op("dim") op("Supp")_R M $，
其中
$ op("Supp")_R M=lr(\{p in "Spec" R | M_p != 0\}) $。
支撑是素谱中的上集；短正合列给出最大值公式，直和的支撑维数等于各因子的上确界。满支撑模的支撑维数等于环维数。有限生成模满足
$ op("sdim")_R M=op("sup")_(p in op("Min") op("Ann")_R M) op("dim") R/p $；
Noetherian 环上任意模的相应上确界可改取伴随素理想。张量积的支撑维数不超过两个因子的最小值，有限生成时则等于模去其零化子之和所得商环的维数。

设 $(R,frak(m))$ 为 Noetherian 局部环，$d=op("dim") R$。理想 $I$ 称为 $frak(m)$-进主理想，若 $sqrt(I)=frak(m)$。参数子系是位于 $frak(m)$ 中且满足
$ op("dim") R/(x_1,\ldots,x_k)+k=d $
的序列；长度为 $d$ 且商环维数为零的序列是参数系。完全交局部环是指其极大理想进完备化同构于正则局部环模去一个正则序列所得的商。

#theorem[参数系、维数下降与完全交][
对真理想 $I$，下列条件等价：$I$ 为 $frak(m)$-进主理想，$op("dim") R/I=0$，$R/I$ 为 Artinian 环，以及存在 $k$ 使 $frak(m)^k subset.eq I$；此外，$d$ 等于所有 $frak(m)$-进主理想所需生成元数的最小值。对每个 $k<=d$，存在长度为 $k$、商维数为 $d-k$ 的参数子系，且每个参数子系均可补成参数系。环为 Cohen–Macaulay 环，当且仅当每个参数系均正则，也当且仅当存在一个正则参数系；环正则当且仅当 $frak(m)$ 由一个参数系生成。若 $t in frak(m)$ 且 $C[1/t]$ 非零，则
$ op("dim") C<=op("dim") C/(t)+1, quad op("dim") C[1/t]+1<=op("dim") C $。
在悬链且等维的局部环中，若 $I$ 由 $o$ 个元素生成而 $p$ 是其极小素理想，则
$ op("dim") C<=op("dim") C/p+o $。
正则局部环是完全交环，完全交环必为 Cohen–Macaulay 环且等维。
]

#proof[主理想判别由局部维数定理给出，参数系的存在与延拓则对 $d$ 归纳。维数下降来自素理想链在商环与局部化之间的拉回和提升。Cohen–Macaulay 判别由 Koszul 分解及深度敏感性得到，完全交结论则由正则局部环的表示推出。
]

有限变量形式幂级数环保持极大理想进完备性，完备 Noetherian 局部环在适当条件下可表示为相对形式幂级数环的商。例如，代数闭域上 $m$ 个多项式的公共零点集包含于 $\{0\}$ 时，其理想为单位理想或高度为 $m$，故相应 Koszul 复形正合。Seidenberg 环
$ A_k=lr(\{f in k(X)⟦T⟧ | f(0) in k\}) $
满足 $op("dim") A_k=1$ 及 $op("dim") A_k[U]=3$；而各因子 $bb(Q)[X]/(X^(n+1))$ 均为零维，其可数直积却具有正维数。

== 模的交换分解与形式洛朗级数

设 $A$ 为环。模 $M$ 称为不可分解的，如果它不能写成两个非零子模的直和；称其自同态环为局部环，是指非单位自同态构成理想。

#definition[二交换性质][若 $M$ 是直和 $plus.o.big_(i in I) N_i$ 的直和项，则存在子模 $N_i' subset.eq N_i$，使
$ M plus.o.big_(i in I) N_i' = plus.o.big_(i in I) N_i, $
并且除至多两个指标外均有 $N_i'=N_i$。]

#lemma[诺特模的不可分解分解][每个诺特 $A$-模都能表示为有限个不可分解子模的内部直和。]

#proof[取不可分解直和项并对补模作良基归纳；未终止的分裂会产生严格递增的直和项链，与诺特性矛盾。]

#theorem[Warfield–Azumaya 分解定理][模 $M$ 的自同态环 $op("End")_A(M)$ 为局部环，当且仅当 $M$ 不可分解且具有二交换性质。进一步，若
$ plus.o.big_(i in I) G_i tilde.eq plus.o.big_(k in K) H_k, $
其中每个 $op("End")_A(G_i)$ 为局部环、每个 $H_k$ 不可分解，则存在双射 $sigma:I->K$，使 $G_i tilde.eq H_(sigma(i))$。]

#proof[局部性使相应直和分解中的某个投影可逆，从而可作交换；反向将二交换用于互补分解，证明非单位自同态对加法封闭。无限直和情形中，元素的有限支撑给出可逆的坐标投影，逐项交换并比较同构类的指标集即可得到匹配。]

有限长度模均具有二交换性质，其不可分解直和项的出现次数决定同构类型；这些次数之和不超过组成长度，取等当且仅当模半单。若各 $G_i$ 可数生成且自同态环局部，则任一直和项同构于由一个指标子集给出的子直和。有限交换环局部当且仅当不可分解；在幂等完备预加范畴中，自同态环可经幂零核映入有限环的对象具有唯一的有限不可分解分解。

若环中每个满足 $x a+b=1$ 的二元组都存在 $y$ 使 $a+y b$ 为单位，则称其具有 Bass 稳定范围一；稳定范围二相应地把幺模三元组缩短为二元组。

#theorem[稳定范围消去与幂消去][若 $op("End")_A(P)$ 具有稳定范围一，则
$ M times P tilde.eq N times P arrow.r.double.long M tilde.eq N. $
若 $M$ 为有限长度模且 $n>0$，则 $M^n tilde.eq N^n$ 推出 $M tilde.eq N$，其中不对 $N$ 施加有限性条件。]

#proof[对同构的分块矩阵作剪切，稳定范围一使右下块化为单位，消去该块即得同构。幂消去先取不可分解分解，再利用局部自同态环逐项交换。]

作为 $bb(Z)$-模有限生成的环具有稳定范围二；它保证秩至少为二的稳定自由模自由，交换环中的秩零、秩一情形也成立。局部环、左阿廷环及相应的亨泽尔情形中，稳定等价与同构一致。

#definition[形式洛朗级数的标准结构][设 $R$ 为交换环，$R((X))$ 为形式洛朗级数环。对
$ f=sum_(n=n_0)^infinity f_n X^n, $
以 $pi_(<a)$、$pi_(>=a)$ 分别表示保留指数小于及不小于 $a$ 的截断，并定义留数 $op("res")(f)=f_(-1)$。若 $D$ 是 $R$-导子，其逐系数延拓满足
$ (D_"coeff" f)_n=D(f_n). $
形式导数记为 $partial_X$；对单位 $u$ 定义 $op("dlog")(u)=partial_X(u)u^(-1)$。]

#theorem[洛朗单位的 Birkhoff 分解][设 $R$ 的素谱连通。每个单位 $u in R((X))^times$ 唯一分解为
$ u=u_- X^(nu(u)) c u_+, $
其中 $u_-=1+p$，$p$ 的非负次系数为零且负次系数均幂零；$c in R^times$；$u_+$ 是常数项为 $1$ 的幂级数单位；$nu$ 是取值于 $bb(Z)$ 的加法群同态。若 $R$ 约化，则 $u_-=1$。此外，在任意特征下都有
$ op("dlog")(u)_(-1)=nu(u) dot 1_R. $]

#proof[模每个素理想所得的最小指数构成素谱的闭开分层，连通性迫使其中仅一层非空。依次抽出单项式、常数单位、正幂级数单位及极部幂零单位，各投影由乘法唯一确定；留数公式逐因子验证。]

逐系数导子在 Hahn 级数、幂级数和洛朗级数上构成李代数同态。洛朗向量场的括号
$ lr([f,g])=f partial_X g-g partial_X f $
给出形式 Witt 代数；以三阶 Hasse 导数定义的 $omega(f,g)=(f H_3(g))_(-1)$ 是除零环外非上边缘的二上闭链，其中心扩张即 Virasoro 代数。极部投影是权 $-1$ 的 Rota–Baxter 算子，留数配对则把 $R[[X]]$ 识别为极部的线性对偶。

若 $F$ 的常数项为零且一次项为非零元，则形式 Lagrange 反演给出
$ n dot ((F^(-1))^k)_n=k dot (F^(-n))_(-k). $
在 $K((z^(-1)))$ 中，余项算法产生多项式部分商；展开无限当且仅当级数不是有理函数，Legendre 判别、纯周期连分数的二次方程以及 Hankel 行列式准则分别刻画其逼近与代数性质，Jacobi 连分数则由 Stieltjes–Heine 公式与同一类行列式相联系。

在域 $K$ 上，令 $U_a=X^a K[[X]]$。与 $U_0$ 可公度的子空间组成代数 Sato Grassmann 形，其指标满足 Chasles 关系、Maya 组合公式以及
$ op("ind")(f dot W)=op("ind")(W)-op("ord")(f). $
零荷 Maya 态与 Young 图对应；费米子产生、湮灭算子满足规范反对易关系，其流模给出 Murnaghan–Nakayama 作用和 Heisenberg 括号。

在完备超度量域上，Amice 环由有界且负向系数趋于零的双侧洛朗级数组成，并具有乘法 Gauss 范数及 Christol 单位判别。其有理函数闭包给出 Krasner 解析元；Weierstrass 除法、Cartier 算子和 Christol 转移刻画开圆盘上的微分方程。Nilsson 类及其指数扩张承载形式 Fuchsian 系统的分解，Dwork–Robba 理论则给出可逆开圆盘解的有效系数界。

例如，$bb(Q)^2$ 虽可分解仍具有二交换，而 $bb(Z)$ 虽不可分解却不具有二交换；在 $bb(F)_2((z^(-1)))$ 中，$[0;z,z,dots]$ 满足 $xi^2+z xi=1$，且其 Lagrange 常数为 $L_2(xi)=1/2$。

== 局部环的结构与局部上同调

设 $R$ 为交换局部环，记其极大理想、剩余域、余切空间与切空间分别为 $m_R$、$kappa(R)$、$c_R=m_R/m_R^2$ 与 $T_R=op("Hom")_(kappa(R))(c_R,kappa(R))$。局部同态函子地诱导余切映射；若有剩余域的截面，切空间同构于从 $R$ 到 $kappa(R)$ 的导子空间。

对结合含幺环，局部性等价于存在唯一极大左理想；此时 Jacobson 根为非单位元集，根商为除环，而局部环之间的同态为局部同态当且仅当它把根映入根。半局部性等价于根商半单，也等价于根商左或右阿廷；交换情形则等价于极大理想有限。有限链环是根为主左理想的有限局部环，其左右理想均为根的幂，并且是拟 Frobenius 环。简单环的左右奇异理想均为零；其左正则模含一致左理想时即为左 Goldie 环。半幂环要求每个不含于根的右理想含非零幂等元，有界幂零指数的简单半幂环必半单。漂白环要求对单位 $a$ 与根元 $b$，加法映射 $x arrow.r a x-x b$ 与 $x arrow.r b x-x a$ 均满射；剩余除环为 $bb(F)_2$ 的漂白局部环保证上三角矩阵有强 $J$-清洁分解。

#theorem[局部满射判别][设 $f:R arrow.r S$ 为交换局部环的局部同态，且 $S$ 为有限生成的 $R$-模。则 $f$ 满射当且仅当其剩余域映射与余切映射均满射。若 $m_S$ 有限生成，则 $m_R S=m_S$ 当且仅当余切空间沿剩余域扩张所得的映射满射。]
#proof[对相应余核应用不需 Noetherian 假设的 Nakayama 引理；极大理想有限生成时，再对 $m_S/(m_R S)$ 作同一论证。]

称局部代数 $R arrow.r S$ 支配 $R$，若结构映射单射且为局部同态；这等价于 $m_S inter R=m_R$。局部子环的有向并仍为局部子环，并给出支配偏序中的最小上界。若支配且 $R$ 的极大理想进拓扑由 $S$ 诱导，则称 $R$ 为 $S$ 的 Krull 子空间；等价地，对每个 $n$ 存在 $k$ 使 $m_S^k inter R subset.eq m_R^n$。

#theorem[Krull 子空间与完备化][设 $R arrow.r S$ 为 Noetherian 局部环之间的局部代数。则 $R$ 是 $S$ 的 Krull 子空间，当且仅当诱导的极大理想进完备化同态为单射。]
#proof[Chevalley 定理表明交为零的递降理想链在极大理想幂中余终；结合完备化的分离性即可得到两种条件等价。]

称局部环解析不可约或解析约化，若其极大理想进完备化分别为整环或约化环；解析不可约蕴含解析约化。等特征是指环与其剩余域特征相同。

#theorem[Cohen 结构定理][每个完备 Noetherian 等特征局部环均有剩余映射的截面，并作为剩余域代数同构于剩余域上 $e$ 个变量的形式幂级数环的商，其中 $e$ 为余切空间维数。若该环正则且维数为 $d$，则它同构于剩余域上 $d$ 个变量的形式幂级数环。]
#proof[先构造系数域，再提升余切空间的一组基；Noetherian 局部环中理想在进拓扑下闭，完备性遂给出所需商表示，正则情形再由维数比较得到。]

维数至多一的解析约化 Noetherian 局部环具有模有限整闭包；该整闭包为 Noetherian、约化、半局部环，在其极大理想处的局部化为离散赋值环，并存在含于整闭包的典范分式理想以及导子与典范理想的长度对偶。若 Noetherian 局部整环的支配扩张中，小环解析不可约、相对超越次数有限，且小环维数加相对超越次数等于大环维数加剩余超越次数，则小环是 Krull 子空间。

对理想 $I$ 与 $R$-模 $M$，令 $Gamma_I(M)=lr(\{ m in M | exists n, I^n m=0 \})$，并以右导函子定义 $H_I^i(M)$。其零次等于 $Gamma_I(M)$，正次数在内射模上消失；Noetherian 情形有 $H_I^(i+1)(M) tilde.eq H_I^(i+1)(M/Gamma_I(M))$。理想变换定义为 $D_I(M)=op("colim")_n op("Hom")_R(I^n,M)$。自然映射 $M arrow.r D_I(M)$ 的核为 $Gamma_I(M)$，且有正合列 $0 arrow.r Gamma_I(M) arrow.r M arrow.r D_I(M) arrow.r H_I^1(M) arrow.r 0$；对 $x in I$，局部化映射 $M_x arrow.r (D_I(M))_x$ 为同构。若 $x$ 为非零因子，则 $D_((x))(M)$ 同构于 $M_x$。这些结论由内射分解与直接极限得到。

称 $R$ 对 $f$ 有有界幂挠，若存在 $k_0$，使每个 $f^n$-挠子模均包含于 $f^(k_0)$-挠子模；Noetherian 环满足此条件。

#theorem[主理想局部上同调][对任意交换环，$H_((f))^0(M) tilde.eq op("ker")(M arrow.r M_f)$，且自然映射 $H_((f))^1(M) arrow.r.hook op("coker")(M arrow.r M_f)$ 为单射。若 $R$ 对 $f$ 有有界幂挠，则 $0 arrow.r H_((f))^0(M) arrow.r M arrow.r M_f arrow.r H_((f))^1(M) arrow.r 0$ 为正合列，并且 $H_((f))^(i+2)(M)=0$。]
#proof[对 $R/(f^n)$ 的显式投射分解作拼接；有界幂挠使局部化余核稳定，从而得到一次上同调的识别及高次消失。]

设 $J$ 为有限线性有序集，$f:J arrow.r R$。对 $p$ 元子集 $S$ 令 $f_S=product_(j in S) f_j$，$p$ 次链为 $cal(C)^p(f;M)=product_(S in cal(P)_p(J)) M_(f_S)$，边界由交替限制给出。它在零次等于 $Gamma_((f_j))(M)$，在 $abs(J)$ 次以上消失，并把短正合列变为长正合列。

#theorem[Grothendieck–Čech 比较][若 $R$ 为 Noetherian 环，且 $I$ 与 $(f_j)$ 有相同根，则有自然同构 $H_I^i(M) tilde.eq cal(H)^i(f;M)$；Noetherian 环上的内射模对 Čech 复形消没。]
#proof[按生成元个数归纳，使用短正合列 $0 arrow.r cal(C)^bullet(f';M_(f_r)) arrow.r cal(C)^bullet(f;M) arrow.r cal(C)^bullet(f';M) arrow.r 0$；局部化保持内射性，故 Čech 复形对内射模消没，再由泛 $delta$-函子性质得到比较。]

#theorem[平坦基变换][设 $R,S$ 为 Noetherian 交换环，$S$ 为平坦 $R$-代数。则有自然 $S$-线性同构 $S ⊗_R H_I^i(M) tilde.eq H_(I S)^i(S ⊗_R M)$。若 $S$ 忠实平坦，则基变换后的上同调非零当且仅当原上同调非零，且零化子可沿结构映射收缩。]
#proof[张量与局部化交换，平坦性保持核与余核；先对 Čech 复形比较，再用 Grothendieck–Čech 同构。]

例如 $H_((2))^1(bb(Z)) tilde.eq bb(Z)[1/2]/bb(Z)$ 非零，而 $bb(Q) ⊗_(bb(Z)) H_((2))^1(bb(Z))=0$，说明平坦性本身不能检测消失。

== 局部化、整闭包与极大商环

设 $A$ 为含幺环，$X$ 为指标集。自由扩张 $A lr(chevron.l X chevron.r)$ 由 $A$ 与 $X$ 自由生成，只保留 $A$ 自身的环关系。对 $S subset.eq A$，普遍逆元环 $A_S$ 是再商去关系 $s s^(-1)=s^(-1)s=1$（$s in S$）所得的环；典范映射把 $S$ 映为双侧单位，任何把 $S$ 映为单位的环同态都唯一延拓。交换环的乘法子幺半群情形与通常局部化典范同构。

#proposition[迭代局部分解][对环同态 $phi:A arrow.r B$，令 $A_0=A$，并把 $A_(n+1)$ 取为 $A_n$ 中所有在 $B$ 中像为单位的元素之普遍逆元环。滤过余极限 $A_phi$ 带有典范同态 $A arrow.r A_phi arrow.r B$；后一个同态是局部同态，即像为单位的元素本身为单位，其核包含于 Jacobson 根。若 $f:A arrow.r C$、$g:C arrow.r D$、$h:B arrow.r D$，其中 $g$ 为局部同态且 $g f=h phi$，则有唯一同态 $A_phi arrow.r C$ 延拓 $f$；若 $phi$ 本身为局部同态，则 $A tilde.eq A_phi$。]

#proof[每一阶段恰好逆转目标同态所允许的单位，余极限保持这一性质。提升由逐阶段延拓得到，唯一性则来自普遍逆元环的满同态性质。]

若乘法子幺半群 $S$ 包含于环中心，它自动满足左 Ore 条件；分母集的包含给出过渡同态，在较大分母集的元素均可左消去时为单射，多项式可同分母提升。交换环中，$1+I$ 的局部化使 $I$ 的扩张落入 Jacobson 根，并保持模 $I^l$ 的同余。对素理想 $p$ 与元素 $s$，$s$ 的幂集和 $1+(s)$ 至少有一个包含于 $p$ 的补集，故相应局部化映入 $R_p$。

#theorem[模局部化的精确性][设 $R$ 为交换环，$S$ 为乘法子幺半群，$M$ 为 $R$-模，$I$ 为理想，并记 $I_S$ 为其扩张。则
$ S^(-1)(M/(I M)) tilde.eq (S^(-1)M)/(I_S S^(-1)M), quad S^(-1)((R/I) times.o_R M) tilde.eq (S^(-1)R/I_S) times.o_(S^(-1)R) S^(-1)M. $
若 $I$ 有限生成，还有
$ S^(-1) op("Ann")_M(I) tilde.eq op("Ann")_(S^(-1)M)(I_S), quad S^(-1) op("Hom")_R(R/I,M) tilde.eq op("Hom")_(S^(-1)R)(S^(-1)R/I_S,S^(-1)M). $
]

#proof[局部化是平坦且正合的；有限生成使零化子的有限多个条件可同分母清除，因而反向构造也成立。]

有限生成不可省：取 $R=product_(n in bb(N)) bb(F)_2$，令 $I$ 为有限支撑序列构成的理想，$S$ 为最终等于 $1$ 的序列。则 $I_S=0$，上述两个有限生成公式的左边均为零而右边非零。

对 $R$-代数 $A$，若 $B$ 在 $R$ 上整，则每个 $R$-代数同态 $B arrow.r A$ 都唯一分解为 $B arrow.r overline(A) arrow.r A$，其中 $overline(A)$ 是相对整闭包。令 $tilde(A)$ 为 $A$ 在总分式环中的整闭包，则 $delta(A)=op("length")_A(tilde(A)/A)$，且 $delta(A)=0$ 当且仅当 $A$ 整闭；其导子理想在正规化中的扩张仍为理想。若 $R$ 约化且 Noetherian，则其总分式环为 Artin 环，Krull 维数至多零，每个素理想既极大又极小，有限族元素可同分母清除。此外，对 $l != 0$ 有 $op("dim")(R/I^l)=op("dim")(R/I)$。

对子模 $N subset.eq M$ 与模 $K$，称 $N$ 在 $M$ 中 $K$-稠密，若
$ forall m in M, forall x in K, x != 0 => exists a in A, a m in N and a x != 0. $
在内射包 $E(M)$ 中，被所有零化 $M$ 的自同态同时零化的元素组成有理包；每个本质子模均稠密的模称为多形模。单射 $R arrow.r H$ 的像若为 $H$ 的稠密右 $R$-子模，则 $H$ 是右商环，具有普遍性的最大者称为极大右商环。扩张模要求每个子模本质于某个直和项；再分别要求与直和项同构的子模仍为直和项，或两个不交直和项之和仍为直和项，便得到连续模与拟连续模。内射模连续，连续模拟连续；拟连续性也等价于内射包中的像对所有幂等自同态不变。

#theorem[极大商环与 Utumi 定理][把 $R$ 看作右 $R$-模，其有理包 $Q_("max")^r(R)$ 具有典范环结构，典范嵌入使它成为 $R$ 的极大右商环，并可与该有理包的右模自同态环典范同构。若 $R$ 右非奇异，则 $Q_("max")^r(R)$ 同构于右正则模内射包的自同态环，因而是 von Neumann 正则且右自内射的。非奇异模的有理包等于其内射包；若 $M$ 拟内射，则 $op("End")_A(M)$ 与其有理包的自同态环同构。特别地，多形拟内射模的自同态环是 von Neumann 正则且右自内射的。]

#proof[稠密性保证映射唯一延拓到有理包，因而给出极大商环的普遍性；非奇异性使有理包等于内射包，拟内射性使自同态嵌入成为同构。多形性把本质扩张转为稠密扩张，Utumi 的分解论证遂给出正则性与右自内射性。]

例如，$Q_("max")^r(bb(Z)) tilde.eq bb(Q)$；正则 $bb(Z)$-模拟连续而不连续，$bb(Z)/4bb(Z)$ 连续且拟内射，却既非内射也非多形。有限乘积上的非零线性形式在多项式环中定义素超平面理想；沿其补集局部化时，局部化为单射的多项式环模同态必为单射。对非零 $n$，有 $(n)=(p^(v_p(n)))$ 及 $bb(Z)_(p)/(n) tilde.eq bb(Z)/(p^(v_p(n)))$。对环同态 $f:A arrow.r B$ 与双侧理想 $J$，融合代数 $lr(\{(a,f(a)+j) | a in A, j in J\}) subset A times B$ 约化，当且仅当 $A$ 约化且 $J$ 不含非零幂零元。

== 局部有限导子的 Jordan–Chevalley 分解与 Matlis 对偶

设 $R$ 为交换环，$A$ 为交换 $R$-代数。对导子 $D$ 与 $a in A$，由 $lr(\{D^n a | n in bb(N)\})$ 生成的子模称为 $a$ 在 $D$ 下的轨道子模。若每个元素的轨道子模都有限生成，则称 $D$ 为局部有限的；这等价于每个 $a$ 被 $D$ 的某个首一多项式零化。局部幂零导子必局部有限，局部有限性对数乘、共轭以及 Noetherian 环上交换导子之和封闭。若 $A$ 由 $D$ 的特征子空间张成，则称 $D$ 为半单的；半单导子必局部有限，而在代数闭域上，$D$ 半单当且仅当它局部有限且在每个有限维稳定子空间上的限制半单。自同构 $phi$ 的相应概念同样定义，$phi - "id"$ 局部幂零时称 $phi$ 幺幂。$D$ 的各向同性子群是 $op("Aut")_R(A)$ 中与 $D$ 交换的自同构构成的子群。

#theorem[Jordan–Chevalley 分解][设 $K$ 为完全域。局部有限的 $K$-导子 $D$ 有唯一分解 $D = D_s + D_n$，其中 $D_s$ 局部半单，$D_n$ 局部幂零，二者交换；若 $K$ 代数闭，则 $D_s$ 半单。局部有限的 $K$-代数自同构 $phi$ 有唯一分解 $phi = phi_s phi_u$，其中 $phi_s$ 局部半单，$phi_u$ 幺幂，二者交换。]
#proof[每个元素都含于某个有限维的稳定子空间，在其上取有限维的 Jordan–Chevalley 分解；这些限制彼此相容，因而拼成 $A$ 上的导子或自同构，唯一性由有限维情形逐元素得到。]

在 $bb(C)$ 上可定义 $exp(D) = sum_(n >= 0) D^n / n!$，它是局部有限自同构，$exp(D_s)$ 与 $exp(D_n)$ 正是其半单部分与幺幂部分，局部幂零时退化为有限 Taylor 展开。若 $D'$ 与 $D$ 交换，则 $exp(D')$ 属于 $D$ 的各向同性子群。由此，特征零的代数闭域上仿射代数的每个非零局部有限导子都有非平凡的自同构与之交换。

#theorem[平面上的分类][设 $K$ 为特征零的代数闭域。在 $K[X_0, X_1]$ 上，每个非零局部有限 $K$-导子共轭于 $partial_1$ 或 $alpha X_0 partial_0 + partial_1$ 型，每个半单导子共轭于 $alpha X_0 partial_0 + beta X_1 partial_1$；每个半单 $K$-代数自同构共轭于对角线性自同构 $(mu_1 X_0, mu_2 X_1)$，每个局部有限自同构共轭于三角形平移 $(X_0, X_1 + p(X_0))$ 型。]
#proof[作 Jordan–Chevalley 分解并分析两部分在平面多项式代数中的形状，再用自同构共轭化简。]

现在转向 Matlis 对偶。设 $E$ 为内射 $R$-模，记 $M^* = op("Hom")_R(M, E)$。对 $N subset M$，令 $N^perp$ 为在 $N$ 上恒为零的线性映射构成的子模；与商投射复合给出 $op("Hom")_R(M / N, E) tilde.eq N^perp$，而内射性保证限制到 $N$ 是满射，故 $M^* / N^perp tilde.eq op("Hom")_R(N, E)$。若 $E$ 是余生成元，则一个序列正合当且仅当其对偶序列正合；局部环上只要剩余域嵌入 $E$，便有 $f$ 单射当且仅当 $f^*$ 满射。

#lemma[Schenzel–Simon 挠对偶公式][设 $I$ 为有限生成理想，$M[I]$ 为被 $I$ 零化的元素构成的子模。则限制 $M^* -> op("Hom")_R(M[I], E)$ 满射且核为 $I M^*$，从而 $(R/I) ⊗_R M^* tilde.eq M^* / I M^* tilde.eq op("Hom")_R(M[I], E) tilde.eq op("Hom")_R(op("Hom")_R(R/I, M), E)$。]
#proof[对 $I$ 的有限个生成元逐个扩张映射即得满射，核的计算同样依赖有限生成性；再与 $(R/I) ⊗_R M^* tilde.eq M^* / I M^*$ 拼接。]

设 $R$ 为交换局部环，$m$、$kappa$、$hat(R)$ 分别为其极大理想、剩余域与 $m$-进完备化，$E$ 为 $kappa$ 的内射包络。阿廷模的 $m$-挠子模在模中本质并在 $kappa$ 上有限维。Noetherian 情形下 $M$ 为阿廷模当且仅当 $M^*$ 在 $hat(R)$ 上有限生成，当且仅当 $M$ 嵌入 $E$ 的某个有限直幂；$hat(R)$ 与 $op("End")_R(E)$ 作为环同构，且 $E$ 沿完备化仍是剩余域的内射包络。对有限生成模 $N$，求值 $N -> op("Hom")_R(N^*, E)$ 为同构当且仅当 $N$ 是 $m$-进完备的；例如 $bb(Z)_((2))$ 不完备，其上的求值单射而不满射。

#theorem[完备局部环上的 Matlis 对偶][设 $R$ 为完备 Noetherian 局部环，$E$ 为剩余域的内射包络。若 $M$ 为有限生成模或阿廷模，则求值给出同构 $M tilde.eq op("Hom")_R(M^*, E)$，$M$ 的子模格与 $M^*$ 的子模格反同构，且 $M$ 不可分解当且仅当 $M^*$ 不可分解；对偶函子给出有限生成 $R$-模范畴之反范畴与阿廷 $R$-模范畴之间的等价。]
#proof[先对阿廷模证明完备化线性的求值为同构，再结合有限生成模的完备化双重对偶；格的反同构由取零化子与取公共核两个方向的互逆性得到，范畴等价由这两个同构拼成。]

称非零模为一致的，若其任意两个非零子模相交非零；一致性沿本质扩张不变，一致模不可分解。

#theorem[Matlis 内射模结构定理][设 $R$ 为交换 Noetherian 环，$E$ 为内射 $R$-模。则 $E$ 不可分解当且仅当 $E$ 一致，当且仅当 $op("End")_R(E)$ 为局部环，当且仅当 $E$ 是某个素理想商 $R / p$ 的内射包络；任意内射模都是若干形如 $E(R / p)$ 的不可分解内射子模的直和。]
#proof[不可分解内射模中任一非零子模的内射包络都是直和项，由此得到一致性与局部自同态环；一致内射模含形如 $R / p$ 的循环子模，取其内射包络即得所需形状。直和分解由对内射模的超限归纳得到。]

素理想商 $R / p$ 的内射包络上，乘以 $s$ 为双射当且仅当 $s in.not p$，其伴随素理想恰为 $lr(\{p\})$；Noetherian 环上伴随素理想沿本质扩张不变，去掉 Noetherian 假设则不然。环为左 Noetherian 环当且仅当任意可数多个内射左模的直和仍内射。例如 $bb(Q)$ 是 $bb(Z)$ 的内射包络，Prüfer $2$-群是 $bb(Z) / (2)$ 的内射包络。

== 矩阵分解、形式矩阵环与 Morita 理论

设 $S$ 为交换环，$w in S$。有限投射矩阵分解由有限生成投射模 $X_0,X_1$ 及微分 $d_0:X_0 -> X_1$、$d_1:X_1 -> X_0$ 组成，满足 $d_1 d_0=w op("id")_(X_0)$、$d_0 d_1=w op("id")_(X_1)$。态射为与微分交换的偶映射对，模去零同伦态射得到 $"HMF"(S,w)$。同伦零化理想 $op("Ann")_H(X)$ 由所有使 $r op("id")_X$ 零同伦的 $r$ 构成。它在同伦等价、奇偶移位、对偶和直和下稳定；直和取交，张量积包含两因子理想之和，且总含 $w$。

#theorem[秩一判据与消失][
若 $w=a b$，令 $X_(a,b)$ 的两个微分依次为乘 $a$ 与乘 $b$，则 $op("Ann")_H(X_(a,b))=(a,b)$。它可缩当且仅当 $(a,b)=S$，亦即 $a,b$ 互素。若 $w$ 为单位，或 $w$ 为非零因子且 $S/(w)$ 全局维数有限（特别地，$S/(w)$ 为正则局部环），则每个矩阵分解可缩，故 $"HMF"(S,w)$ 为零范畴。
]
#proof[秩一情形直接解同伦方程；消失情形由商环上的有界投射分解给出恒等映射的零同伦。]

对单位 $u$，把 $d_0$ 乘以 $u$ 得到 $"MF"(S,w) arrow.l.r.double "MF"(S,u w)$，并保持零化理想与可缩性。在 $bb(Z)_((2))$ 中，$w=2$ 时全部消失，而 $w=4$ 时 $X_(2,2)$ 不可缩。

#theorem[Eisenbud–Buchweitz–Orlov 等价][
设 $S$ 为交换诺特环且全局维数有限，$w$ 为非零因子，$R=S/(w)$。约化余核函子到有限生成 Gorenstein-投射 $R$-模本质满，并诱导三角等价 $"HMF"(S,w) arrow.l.r.double "Gproj"_s(R)$。若 $R$ 为 Iwanaga–Gorenstein 环，则 $"HMF"(S,w) arrow.l.r.double D_"sg"(R)$。若 $S$ 为正则局部环且 $w$ 为非单位非零因子，则 $R$-模为极大 Cohen–Macaulay 模当且仅当它同构于某个矩阵分解的约化余核。
]
#proof[有限投射分解产生矩阵分解，故约化余核本质满；稳定化后用 Chen–Buchweitz 定理过渡到奇点范畴。正则局部环的相应商是 Iwanaga–Gorenstein 环。]

群 $G$ 的半线性作用给出等变矩阵分解及其同伦范畴 $"HMF"^G(S,w)$，平凡作用恢复原范畴。对忠实对角作用 $G subset op("SL")_n(bb(C))$，射影无差异环面扇的图拉回给出轨道折叠 Landau–Ginzburg 等价；$A_1$ 情形有两个图。行列式为 $-1$ 的一维反射没有这种扇，且 $bb(C)[x]$ 中势 $x$ 与 $x^2$ 的同伦范畴之幂等完备化不等价。

#definition[Morita 配对与广义矩阵代数][
设 $R$ 为交换半环。一个 $R$-线性 Morita 配对 $C$ 由 $R$-代数 $A,B$、$R$-中心双模 $P,Q$ 及配对 $phi:P ⊗_B Q -> A$、$psi:Q ⊗_A P -> B$ 组成，满足平衡与结合条件。迹理想 $I_C,J_C$ 分别由 $phi(p ⊗ q)$、$psi(q ⊗ p)$ 生成；当 $1_A in I_C$ 且 $1_B in J_C$ 时称 $C$ 严格。广义矩阵代数 $Lambda(C)=mat(delim: "(", A, P; Q, B)$ 的乘法由 $phi,psi$ 给出，两个对角幂等元的角环分别同构于 $A,B$；它们均为满幂等元当且仅当 $C$ 严格。
]

对有限指标集 $I$，形式矩阵环由对角环 $R_i$、非对角双模 $M_(i j)$ 及相容配对 $M_(i j) ⊗_(R_j) M_(j k) -> M_(i k)$ 构成。常值情形给出普通矩阵环，维数剖面给出分块矩阵环；重编号给出同构，限制给出子配对，覆盖指标的两分块分解给出 $2 times 2$ 广义矩阵代数。三角环对应零配对，而结合的分块乘法反过来确定 Morita 配对。

#theorem[Morita 等价的基本刻画][
对交换半环 $R$ 上的幺结合代数 $A,B$，以下等价：它们的模范畴 $R$-线性等价；存在左 $B$-投射生成元 $P$ 使 $A arrow.l.r.double op("End")_B(P)^"op"$；存在 $n>0$ 及 $M_n(B)$ 中满幂等元 $E$ 使 $A arrow.l.r.double E M_n(B)E$。每个严格 Morita 配对均给出这种等价。
]
#proof[严格性使 $P,Q$ 成为投射生成元，张量积恢复 $A,B$ 并给出自同态代数同构；标准自同态配对与幂等角配对给出另外两种刻画。]

该关系可传递并关于对立代数对称，保持中心、Jacobson 根以及半单、诺特、阿廷、左本原等性质；交换 $R$-代数的 Morita 等价恰为 $R$-代数同构。模 $E$ 称为余生成元，当且仅当 $op("Hom")(-,E)$ 忠实，等价于它分离任意非零元素。每个环都有内射余生成元；交换环上，内射模 $E$ 为余生成元当且仅当对每个极大理想 $frak(m)$，映射 $R/frak(m) -> E$ 非零。

设 $cal(C)$ 为具有有限双积的幂等完备三角范畴；倾斜实现是三角函子 $Psi:K^b(op("add")(T)) -> cal(C)$，并把 $T[0]$ 送到 $T$。

#theorem[Rickard–Keller 倾斜实现][
令 $E=op("End")(T)^"op"$。若 $T$ 预倾斜，则 $Psi$ 全忠实，本质像为 $op("thick")_cal(C)(T)$，故 $K^b(op("proj")_E) arrow.l.r.double op("thick")_cal(C)(T) arrow.l.r.double "Perf"(E)$。若 $T$ 倾斜，则 $Psi$ 为等价，因而 $cal(C) arrow.l.r.double K^b(op("proj")_E) arrow.l.r.double "Perf"(E)$。
]
#proof[$T[0]$ 是经典三角生成元；生成元上的移位双射性给出全忠实性，取三角包络即得本质像。]

导出 Morita 等价是无界导出范畴 $D(A)$ 与 $D(B)$ 的 $R$-线性三角等价，并有有界 $D^b$ 及有界有限生成同调 $D^b_"fg"$ 两个层级。左诺特环上，$K^b(op("proj")_A)$ 嵌入 $D^b_"fg"(A)$，常值复形与可数生成自由模分离这些层级。若 $A,B$ 为 $R$-投射 $R$-代数，则导出等价给出 $"HH"^n(A,A) arrow.l.r.double "HH"^n(B,B)$；零次情形无需投射性，域上还可比较各次维数。

#theorem[Brešar–Šemrl 与 Jacobson–Rickart 定理][
任意域 $F$ 上，$A in M_n(F)$ 为幂等元当且仅当 $op("rank") A+op("rank")(1-A)=n$。若交换环 $F$ 中 $2$ 可逆，则保幂等元的幺正 $F$-线性映射 $M_n(F) -> B$ 是 Jordan 同态；特征不为 $2$ 的域上，保归一化秩的映射亦然。若 $A$ 含指标集大小至少为二的矩阵单位系且 $B$ 加法群无 $2$-挠，则任意 Jordan 同态 $A -> B$ 可沿与像交换的正交幂等元 $e_1,e_2$（满足 $e_1+e_2=1$）分裂为乘法与反乘法部分。
]
#proof[秩等式来自幂等元的像与核分解；矩阵单位间的幂等关系迫使 Jordan 恒等式，分裂幂等元再分离正、反乘法部分。]

特征 $2$ 时存在 $M_2(bb(F)_2) -> M_4(bb(F)_2)$ 的幺正线性映射使秩加倍并保持归一化秩，却不是 Jordan 同态，故上述条件是尖锐的。

== 内容理想、星运算与整环类

设 $R$ 为交换环。对 $f=sum_(i=0)^n a_i X^i in R[X]$，定义其内容理想为
$ c(f)=op("span")_R lr(\{a_i | 0 <= i <= n\}) $。
条件 $c(f) subset.eq I$ 当且仅当所有系数均属于 $I$。此外，
$ c(p+q) subset.eq c(p)+c(q) $，$ c(p-q) subset.eq c(p)+c(q) $，
且 $c(a f)=(a)c(f)$、$c(f X^n)=c(f)$、$c(a+b X)=(a,b)$。首一多项式及 $X^n$ 的内容理想为 $R$；相应计算在交换半环中同样成立。

以下设 $R$ 为整环，$K$ 为其分式域。对非零分式理想 $I$，令
$ I^(-1)=lr(\{x in K | x I subset.eq R\}), quad I_v=(I^(-1))^(-1) $，
其中 $I_v$ 称为 $v$ 闭包。

#definition[星运算][非零分式理想上的闭包算子 $s$ 称为星运算，若它固定 $R$，并对任意 $x in K$、$x != 0$ 及分式理想 $I$ 满足 $s((x)I)=(x)s(I)$。]

恒等运算与 $v$ 闭包是基本例子。$s$ 的有限型伴随 $s_f(I)$ 是所有有限生成子理想 $J subset.eq I$ 的 $s(J)$ 的上确界；$t=v_f$ 称为 $t$ 运算。若 $I_v=I$，则称 $I$ 为除法理想；若 $t(I)=I$，则称其为 $t$-闭理想。若 $s(I I^(-1))=R$，则称 $I$ 为 $s$-可逆的。

若每个非零分式理想均 $v$-闭，则称 $R$ 为除法整环。非零素理想 $Q subset R[X]$ 若满足 $Q != (0)$ 与 $Q inter R=(0)$，称为零上素理想；若每个零上素理想在真 $t$-闭理想中极大，则称 $R$ 为 UMt 整环。若每个非零有限生成理想均可逆，则称 $R$ 为 Prüfer 整环；若任意 $x,y in K$ 的 $R x inter R y$ 均有限生成，则称 $R$ 为有限导体整环。H 整环要求每个满足 $I^(-1)=R$ 的非零理想含有有限生成子理想 $L$ 且 $L^(-1)=R$；Mori 整环要求整除法理想上的严格反向包含关系良基；$v$-整环要求每个非零有限生成理想均 $v$-可逆；DW 整环要求每个非零理想均 $v$-闭。Mori 整环必为 H 整环。

#lemma[主理想上理想刻画][若 $I$ 非零，则 $x in I_v$ 当且仅当对每个非零 $c in K$，只要 $I subset.eq (c)$，便有 $x in (c)$。]
#proof[条件 $I subset.eq(c)$ 等价于 $c^(-1) in I^(-1)$；因此对所有此类 $c$ 有 $x c^(-1) in R$，恰与 $x in (I^(-1))^(-1)$ 相同。]

回到任意交换环。

#theorem[Dedekind–Mertens 定理][对任意 $f,g in R[X]$，若 $g$ 的次数为 $m$，则
$ c(f)^(m+1)c(g)=c(f)^m c(f g) $。
交换 $f$ 与 $g$ 得到对称形式。]
#proof[先利用二项式恒等式 $(a,b)(a^2,b^2)=(a,b)^3$ 及两个对称的幂上界证明有界次数情形，再作归纳；取 $m$ 为 $g$ 的次数即得结论。]

若 $c(f)$ 在 $R$ 的全商环中是可逆分式理想，则其乘法可消去，故 $c(f g)=c(f)c(g)$；右可逆版本同理。这给出了内容理想乘法性的理想化形式。

除法整环的刻画不依赖分式域，并可只检验非零整理想；UMt 性质的刻画同样不依赖分式域。若 $I$ 是除法理想，则其多项式扩张 $I[X]$ 仍是除法理想，因而也是 $t$-闭理想。每个 Dedekind 整环都是除法整环。

#theorem[Prüfer 整环的刻画][设 $R$ 为整环。下列条件等价：每个非零有限生成理想可逆；每个非零二生成理想可逆；每个素理想 $P$ 处的局部化 $R_P$ 为赋值整环；每个极大理想 $M$ 处的 $R_M$ 为赋值整环；$R$ 为半遗传环。]
#proof[二生成判据由有限生成情形归纳得到；可逆性在局部化后由赋值整环刻画。Cartan–Eilenberg 定理给出与半遗传性的等价。]

Prüfer 整环必相干，其上环与局部化仍为 Prüfer 整环，且上环整闭。Dedekind 整环恰为 Noetherian 的 Prüfer 整环，主理想整环恰为唯一分解的 Prüfer 整环，赋值整环恰为局部 Prüfer 整环。半局部整环中，Prüfer 性质与 Bézout 性质等价；一维且 Jacobson 根非零时亦然。

#proposition[有限导体整环][整环 $R$ 是有限导体整环，当且仅当任意两个主理想的交有限生成，也当且仅当每个形如 $((a):b)$ 的商理想有限生成。Prüfer、Noetherian 与 Bézout 整环均属此类，局部化保持该性质。]
#proof[通分将分式元素情形化为主理想交，商理想判据由同一换元得到；其余结论来自可逆性、Noetherian 性及有限生成性在局部化下的稳定性。]

#example[内容乘法的失效与指数尖锐性][令 $A=bb(Q)[X^2,X^3] subset bb(Q)[X]$，并取 $p=X^2+X^3T$、$q=X^2-X^3T in A[T]$。则
$ c(p q)=(X^4,X^6), quad c(p)c(q)=(X^4,X^5,X^6) $。
故内容乘法严格失效，其差别由 $X^5$ 见证。整环 $A$ 不是整闭的，因为 $X^3/X^2$ 不属于 $A$，但其平方为 $X^2 in A$。又因 $q$ 的次数为 $1$，有 $c(p)c(p q)=c(p)^2c(q)$，说明 Dedekind–Mertens 指数在此是尖锐的。]

此外，$bb(Z)$ 是非域的 Prüfer 整环及有限导体整环；$bb(Z)[X]$ 既非除法整环也非 Prüfer 整环，其中 $(2,X)$ 见证前者。有理 Hahn 级数的赋值整环是非 Noetherian 的 Prüfer 整环，因而不是 Dedekind 整环；而 $bb(Q)+X bb(Q)(T)[X]$ 不是有限导体整环，其主理想交 $(T X) inter (X)$ 不是有限生成模。

== 多元多项式环的若干结构定理

设 $R$ 为交换环，$sigma$ 为变量指标集，记 $R[sigma]$ 为相应多元多项式环。对有限多重集 $s$，以
$ sum_(n=0)^infinity h_n(s)T^n = product_(x in s) sum_(k=0)^infinity x^k T^k, quad sum_(n=0)^infinity e_n(s)T^n = product_(x in s)(1+x T) $
定义完全齐次对称函数与初等对称函数。带符号的初等生成函数与完全齐次生成函数互逆，由此得到递推、卷积、Gauss–Waring 公式和子环整性。称 $F$ 为复合多项式，若 $F=phi(psi)$ 且外层一元多项式次数至少为 $2$；整环上每个非常数 $F$ 都有非复合内多项式的规范分解。在 $bb(Q)$-代数上且变量集有限全序时，对称、平移不变的齐次式由无自环图差单项式的对称化张成。

#theorem[网格插值与组合零点定理][
设 $K$ 为域，$sigma$ 有限，每个 $S_i subset K$ 非空有限。置
$ L_(S_i,a)(T)=product_(c in S_i without lr(\{a\})) frac(T-c,a-c), quad cal(L)_u=product_(i in sigma)L_(S_i,u_i)(X_i). $
对网格函数 $f$，令 $cal(I)_S f=sum_(u in product_(i in sigma) S_i)f(u)cal(L)_u$。则它在网格上取值为 $f$，各坐标次数小于 $abs(S_i)$，在具有这些次数界的插值式中唯一，且总次数不超过任一插值式。若 $P$ 的总次数不超过 $sum_i d_i$ 且 $abs(S_i)=d_i+1$，则
$ [X^d]P=sum_(u in product_(i in sigma) S_i) frac(P(u),product_(i in sigma)product_(c in S_i without lr(\{u_i\}))(u_i-c)). $
因此该系数非零时，$P$ 在网格上不恒为零。
]
#proof[逐坐标约化后，Lagrange 矩恒等式给出系数公式；根数定理与首项比较给出唯一性和最小性。]

整环上，坐标次数低于节点数的网格消失式必为零；Alon 的非消失形式只需 $d_i<abs(S_i)$。复多项式在非退化开多圆盘上也由其值唯一确定。

在有限域 $bb(F)_q$ 上，$n$ 次非零齐次式至多有 $n(q^(abs(sigma)-1)-1)$ 个非零零点；处处消失迫使 $q<n$，正次数齐次式若无非零零点，则 $abs(sigma)<=n$，并在 $n<2 thin abs(sigma)$ 时不可约。不可约式的绝对分解由有限扩张上的 Frobenius 共轭因子给出。

对齐次 $g$，以 $D_g$ 表示形式微分算子，定义 $F^perp=lr(\{g | D_g F=0\})$；对 $v$ 令 $L_v=sum_i v_i X_i$。射影点集 $X$ 的齐次消失理想记为 $I(X)$。

#theorem[消去性引理][
设 $K$ 为特征零域，$sigma$ 有限，$F$ 为 $d$ 次齐次式，$X$ 为有限射影点集。则
$ I(X) subset.eq F^perp arrow.l.r.double F in op("span")_K lr(\{L_v^d | [v] in X\}). $
所以 $F$ 的 $d$ 次 Waring 秩等于其有限消去点集的最小基数。
]
#proof[齐次微分算子在各次数分量上给出非退化配对；对线性形式幂的作用化为点值，故双重消去性给出所述等价。]

二元时，消去理想由两个互素齐次式生成，次数和为 $d+2$；实二元式的 Waring 秩、边界秩分别由平方自由实根式、实根式刻画，且当 $d>=1$ 时均不超过 $d$。

设 $K$ 为非平凡交换 $bb(Q)$-代数，定义
$ op("Int")_sigma(K)=lr(\{f in K[sigma] | forall x in bb(Z)^sigma, f(x) in bb(Z)\}). $

#theorem[Pólya–Ostrowski 基][
对有限支撑多重指标 $n$，令 $B_n=product_(i in sigma)binom(X_i,n_i)$。则这些 $B_n$ 构成 $op("Int")_sigma(K)$ 的 $bb(Z)$-基；若 $sigma$ 有限，次数不超过 $d$ 的部分是秩为 $binom(d+abs(sigma),abs(sigma))$ 的自由 $bb(Z)$-模。
]
#proof[单位坐标前向差分与 $B_n$ 在原点双正交；截取总次数不超过 $d$ 的指标即得有限秩。]

特别地，$sigma$ 非空时 $op("Int")_sigma(bb(Q))$ 不是 Noetherian 环，其中 $2$ 不可约而非素元。平移上二项式乘积给出数值多项式的相应展开。

沿常数映射，理想扩张与交、并、积、幂及理想商相容，并满足 $sqrt(I R[sigma])=sqrt(I)R[sigma]$；当 $sigma$ 非空时还有 $op("Jac")(I R[sigma])=sqrt(I)R[sigma]$。素理想与准素理想的扩张保持相应性质。

对单项式理想 $I$，令 $cal(E)(I)$ 为极小指数集，$cal(N)(I)=op("conv")_bb(Q)(cal(E)(I))$ 为 Newton 多面体。

#theorem[单项式理想的整闭包][
设 $R$ 为整环，$sigma$ 有限，$I$ 为单项式理想，以 $op("cl")(I)$ 记其整闭包。则
$ op("cl")(I)=op("span")_R lr(\{X^a | exists q in cal(N)(I), forall i, a_i=ceil(q_i)\}), $
且
$ X^a in op("cl")(I) arrow.l.r.double exists k>=1, X^(k a) in I^k. $
]
#proof[整数与实数线性规划分别刻画普通幂与整闭包；凸包及逐坐标取上整把实规划化为多面体判据。]

有限变量时，Dickson 引理给出有限极小反链；域上伴随素理想均为坐标变量理想，并可由单项式商理想实现。坐标素理想的符号幂等于普通幂；极化把幂拆成平方自由副本，剥离变量之差为非零因子。以 $ell$ 记余长度，标准单项式基给出 $ell(H K)^(1/m)<=ell(H)^(1/m)+ell(K)^(1/m)$。变量平方法说明取根不减深度并保持 Cohen–Macaulay 性，齐次情形由深度等于维数刻画。无限变量环中，对严格递增换元封闭的 $S$-理想在 Noetherian 系数环上有限 $S$-生成，且升链稳定。

令 $B_(K,m)$ 为 $m$ 元多项式环模去全部关系 $X_i^2-X_i$ 所得的布尔多项式环。

#theorem[布尔多项式环的函数表示][
对任意交换环 $K$，在布尔立方体上逐点求值给出 $K$-代数同构
$ B_(K,m) tilde.eq product_(b in lr(\{0,1\})^m)K. $
若 $K$ 为整环，则
$ op("Aut")_K(B_(K,m)) tilde.eq op("Sym")(lr(\{0,1\})^m). $
]
#proof[各布尔点对应的文字积给出两两正交的幂等元并分解单位，多线性插值给出逆映射。]

若 $K$ 有限，则 $B_(K,m)$ 中的理想降链稳定。

对 $n$ 个变量上的 $n$ 个正次数泛齐次式，惯性式理想由可被某个变量幂消去的系数多项式组成，它是非零素理想且为主理想；其生成元在代数闭扩张上消失，当且仅当诸式有非零公共零点。仿射结式再计入无穷远点；Macaulay U-结式给出射影公共零点数不超过 $product_i d_i$ 的 Bézout 上界。射影齐次化给出有界次数多项式与齐次多项式间的线性同构；非零实齐次式的球面零点集均匀测度为零。

实 Laurent 多项式组称为正的，若各坐标系数非负且非零。对由有理系数多项式组生成的有限生成实 Laurent 子模 $M$，考虑盒正性条件
$ forall a in lr([p,q])^k, exists f in M, forall i, f_i(a)>0. $

#theorem[正 Laurent 组的可判定性][
若对所有满足 $0<p<=q$ 的有理数 $p,q$，上述盒正性条件均可判定，则 $M$ 是否含正 Laurent 组可判定。对多项式子模，此问题与相应 Laurent 子模的问题等价。
]
#proof[证明把存在性化为正有理箱上的逐点严格正性，并利用有理系数见证在实数与有理数之间转移。]

== 多元多项式环中的加权、单项式与环面结构

设 $R$ 为交换环，$sigma$ 为变量集，记 $S=R[X_sigma]$。给定实权 $w : sigma -> bb(R)$，对非零 $f=sum_u c_u X^u$ 定义
$ op("deg")_w(f)=op("max")_(u in op("supp")f) sum_(i) u_i w_i. $
约定 $op("deg")_w(0)=-1$，首型 $op("in")_w(f)$ 保留最大权项。非负整数权时它与通常的加权首型一致；在无零因子的半环上，首型保持乘法。由首型生成的子代数称初始代数；有限幂积称 $G$-单项式，初始代数元素可作加权等权提升。

再设 $M$ 为加法交换幺半群，$a : iota -> M$。对有限支撑指数定义
$ cal(F)_a(m)=lr(\{u | sum_(i) u_i a_i=m\}) . $
纤维复形 $Delta_a(m)$ 的面是存在一个公共坐标、使其中各指数在该坐标均取正值的非空有限子集；当 $m != 0$ 时它成为单纯复形。环面理想是将每个 $X_i$ 送到 $t^(a_i)$ 的同态的核。若 $X^u$ 出现在每个极小二项式生成集中，称 $u$ 不可缺。

#theorem[环面 Betti 次数与不可缺单项式][
设 $k$ 为域，$iota$ 有限，$M$ 可消去，且 $a$ 有正分级。则环面理想有有限极小二项式生成集，且任一此类生成集的次数集为
$ lr(\{m in M | m != 0, cal(F)_a(m) != emptyset, not op("Conn")(Delta_a(m)^(1))\}) . $
该集合与生成集和底域无关。若 $m=sum_(i)u_i a_i$，则 $u$ 不可缺当且仅当 $m$ 属于此集合且 $lr(\{u\})$ 是 $Delta_a(m)^(1)$ 的孤立连通分支。
]
#proof[
正分级使纤维有限；消去性把极小二项式关系对应到一骨架的连通分支，由此得到两种刻画。
]

对 $T subset V$ 令 $P_T=(X_v | v in T)$，并对有限支撑的 $alpha$ 令
$ Q_alpha=(X_v^(alpha(v)) | alpha(v)>0). $
若 $R$ 为非平凡 Cohen–Macaulay 环且 $V$ 有限，则 $op("ht")P_T=op("grade")_S(P_T)=op("card")T$。在整环上，$Q_alpha$ 在整个理想格中交不可约；有限变量时，真单项式理想交不可约当且仅当它是唯一的纯变量幂理想，而每个真单项式理想有唯一无冗余纯幂交分解。对有向图 $D$ 与权 $w$，加权边理想为
$ I(D,w)=lr((X_u X_v^(w(v)) | (u,v) in E(D))). $
它只依赖非源点的权；定向且正权时，弧单项式为极小生成元。单项式商理想满足
$ I inter (X^gamma)=(X^gamma)(I:(X^gamma)). $
平方自由 Borel 步把 $j in A$ 换为满足 $i<j$ 且 $i in.not A$ 的 $i$；在域上，间隙指标的尾区间给出主平方自由 Borel 理想的全部极小素理想，伴随素理想与极小素理想重合。

标量平移 $T_t$ 由 $T_t(X_i)=X_i+t$ 确定。在无限域或交换 $bb(Q)$-代数上，被所有 $T_t$ 固定等价于通常的平移不变性。以下设 $R$ 为交换 $bb(Q)$-代数，$sigma$ 有限非空，$n=op("card")(sigma)$，并令
$ mu=n^(-1)sum_(i in sigma)X_i. $
中心化映射 $c$ 由 $c(X_i)=X_i-mu$ 确定；它是保持对称性和齐次性的幂等投影，其像为平移不变子代数。

#theorem[中心化幂和基][
令
$ W_r=sum_(i in sigma)(X_i-mu)^r. $
则 $W_2,dots,W_n$ 在 $R$ 上代数无关，并生成对称且平移不变的多项式子代数；其次数为 $d$ 的齐次部分以
$ product_(i=2)^n W_i^(e_i), quad sum_(i=2)^n i e_i=d $
为基。
]
#proof[
按齐次次数归纳，以中心化幂和的主项消去最高次项；主项的线性无关性同时给出代数无关性。
]

三变量有序差积在特征零下满足
$ product_(i != j)(X_i-X_j)=-frac(1,2)W_2^3+3W_3^2. $

在域 $K$ 上，坐标极大理想对 $S/I$ 的 grade 为零当且仅当它属于 $op("Ass")(S/I)$。特别，在 $S_3=K[X_0,X_1,X_2]$ 中，非主单项式理想满足
$ op("depth")_(frak(m))(S_3/I)<=1, quad op("depth")_(frak(m))(S_3/I)=1 <=> frak(m) in.not op("Ass")(S_3/I), $
其正幂服从同一二分。局部 $v$-数 $v_P(I)$ 是满足 $I:f=P$ 的齐次多项式次数的下确界，全局 $v$-数再对伴随素理想取下确界。有限变量域上，齐次理想有齐次见证，单项式理想可取单项式见证；若 $alpha(I)$ 为初始次数，则
$ alpha(I)-1<=v_P(I), quad alpha(I)-1<=v(I). $
平方自由符号幂的单项式商理想可由坐标次数判别。

对有限变量域上的非零真平方自由单项式理想 $I$，令 $cal(M)(I)$ 为使 $P_C$ 成为 $I$ 的极小素理想的有限子集 $C$ 之族，则
$ I=inter.big_(C in cal(M)(I))P_C, quad I^((m))=inter.big_(C in cal(M)(I))P_C^m. $
其 Waldschmidt 常数为
$ hat(alpha)(I)=op("liminf")_(m -> infinity)frac(alpha(I^((m))),m). $

#theorem[Waldschmidt 线性规划对偶][
序列 $alpha(I^((m)))/m$ 收敛。原问题取遍满足 $y_v>=0$ 且 $sum_(v in C)y_v>=1$ 的 $y$；对偶问题取遍满足 $z_C>=0$ 且每个顶点上所有含 $v$ 的 $C$ 的 $z_C$ 之和不超过 $1$ 的 $z$。于是
$ hat(alpha)(I)=op("inf")_y sum_(v in V)y_v=op("sup")_z sum_(C in cal(M)(I))z_C, $
且两端均有有理最优解。
]
#proof[
平方自由分解把符号幂化为坐标素理想幂的交，初始次数遂成为有限覆盖问题；线性规划对偶给出收敛及有理达到。
]

例如三角形边理想 $(X_0X_1,X_1X_2,X_0X_2)$ 的 Waldschmidt 常数为 $3/2$。

设 $k$ 为域，$w : V -> bb(N)$ 正且局部有限。单项式理想按 $w$ 分次齐次，其加权 Hilbert 级数
$ op("Hilb")_w(I)=sum_(n>=0)op("dim")_k(k[X_V]/I)_n T^n $
的第 $n$ 项系数等于权为 $n$ 且不属于 $I$ 的单项式数。给定极小生成元指数的坐标界 $b$，极化把 $X_v^a$ 替换为前 $a$ 个同权副本之积。

#theorem[加权极化的 Hilbert 级数][
设变量集可以无限，则
$ op("Hilb")_(w,b)(I^"pol") product_(v in V)(1-T^(w(v)))^(b(v)-1)=op("Hilb")_w(I), $
其中无限乘积按形式幂级数解释。
]
#proof[
逐变量剥离新增副本；剪切等价保持各加权齐次分量，局部有限性保证乘积收敛。
]

在 $bb(N)$-分次环中，$I_(<=d)$ 由 $I$ 中次数至多 $d$ 的齐次元素生成。若环为 Noetherian，且两个齐次理想有相同的无关饱和，则 $op("Proj")(A/I)$ 与 $op("Proj")(A/J)$ 同构。对高度一配置，二项式 $X^u-X^v$ 属于环面理想的有界子理想，当且仅当两个指数可由次数至多 $d$ 的等次数子多重集逐步替换而互化。以匹配标签定义纤维积指标
$ lr(\{(i,j) in iota_1 times iota_2 | c_1(i)=c_2(j)\}), $
其配置送到 $(a_1(i),a_2(j))$。

#theorem[零余维环面纤维积][
设 $d>=2$。若两个高度一因子环面理想均由次数至多 $d$ 的二项式生成，则其纤维积理想亦然；有限指标时，相应的无关饱和结论也由两个因子传递。
]
#proof[
把关系投影到两个因子，再在匹配标签上交错实施有界替换。
]

两个因子理想均为零而纤维积给出 $2 times 2$ Segre 二次式
$ X_(0,0)X_(1,1)-X_(0,1)X_(1,0), $
这表明次数界 $d>=2$ 是尖锐的。

== Macaulay 结式、泛行列式与 Borel 理想

#definition[Macaulay 矩阵与多元结式][
设 $R$ 为交换环，$n>=1$，并令 $d_i>=1$。对次数为 $d_i$ 的齐次式 $F_i$，记
$ D=1+sum_(i=0)^(n-1)(d_i-1) $。
每个 $D$ 次指数 $alpha$ 至少满足一个 $alpha_i>=d_i$；取最小的这种 $i$，以 $X^(alpha-d_i e_i)F_i$ 的系数作第 $alpha$ 行，得到 Macaulay 矩阵 $M(F)$。以独立系数 $u_(i,beta)$ 构造泛齐次式
$ cal(F)_i=sum_(abs(beta)=d_i)u_(i,beta)X^beta $。
泛 Macaulay 行列式中经纯幂系统规范化为 $1$ 的因子称为泛结式；把 $u_(i,beta)$ 特化为 $F_i$ 的系数，即得 $op("Res")_d(F_0,dots,F_(n-1))$。
]

令 $Delta_m$ 为以独立变量为元素的 $m$ 阶泛行列式。其对角乘积单项式的系数为 $1$，故 $Delta_m$ 是本原多项式；在整环上它不可约，在唯一分解整环上它是素元。多元 Gauss 引理说明，本原多项式在最大公因数整环与其分式域之间保持整除与不可约性，变量集不相交的本原多项式互素。

对 $m+1$ 个 $k$ 次齐次式 $F_0,dots,F_m$，令 $f_i=x_i^k-t F_i$，并以 $f_i^0$ 表示限制 $x_m=0$ 所得的式子。在形式幂级数环 $R"[[t]]"$ 上，模去关系
$ z_i^k-t F_i(z,1) quad (0<=i<m) $
所得商代数以 $z^e$（$0<=e_i<k$）为自由基。记 $M_(1-t F_m(z,1))$ 为乘以 $1-t F_m(z,1)$ 的矩阵。

#theorem[Macaulay 结式的基本定理][
设 $K$ 为代数闭域，$F_i$ 为次数 $d_i$ 的齐次式，则
$ op("Res")_d(F_0,dots,F_(n-1))=0 arrow.l.r.double exists x in K^n without lr(\{0\}), forall i, F_i(x)=0. $
泛结式在 $bb(Z) lr([u_(i,beta)])$ 中不可约，并在特征零域上绝对不可约；整数系数关联图的核由它生成。

在任意交换环上，结式对同步置换方程与变量不变，并满足多重齐次律
$ op("Res")_d(c_0F_0,dots,c_(n-1)F_(n-1))=product_(i=0)^(n-1)c_i^(product_(j in lr(\{0,dots,n-1\}) without lr(\{i\}))d_j)op("Res")_d(F_0,dots,F_(n-1)). $
以矩阵 $M$ 作线性变量代换使结式乘以 $op("det")(M)^(product_j d_j)$，而等次数方程之间的倍加不改变结式。若 $F$ 与 $G$ 的次数分别为 $d_1$ 与 $d_2$，则复合公式为
$ op("Res")_(d_1d_2)(F_0(G),dots,F_(n-1)(G))=op("Res")_(d_1)(F)^(d_2^(n-1))op("Res")_(d_2)(G)^(d_1^(n-1)). $
对上述变形系统，还有 Poisson 乘积公式
$ op("Res")_(k,dots,k)(f_0,dots,f_m)=op("Res")_(k,dots,k)(f_0^0,dots,f_(m-1)^0)^k op("det")M_(1-t F_m(z,1)). $
]

#proof[鸽巢原理保证枢轴存在，而 Cramer 法则给出 $x^\mu op("det")M(F)=0$；在 $x_(n-1)=1$ 的泛关联图上，这迫使泛行列式消失。反向由关联图消元、特征零时函数域扩张的有限性及射影特化得到。不可约性所需的本原性与整除下降由泛行列式和多元 Gauss 引理给出。多重齐次性、线性代换律与非退化齐次映射的射影满射性给出复合公式。变形公式先在泛系数环上化为商代数的乘法行列式，再用边界特化及雅可比留数—迹公式识别其因子，最后下降到任意交换环。]

特别地，纯幂系统的结式为 $1$；所有次数均为 $1$ 时，结式就是线性系数行列式；二元齐次式的结式与经典结式一致。

#definition[下降强稳定理想与 Gotzmann 理想][
设 $S=R lr([X_0,dots,X_r])$。若单项式理想 $I$ 满足
$ X^alpha in I, i<j, alpha_j>0 arrow.r.double.long X^(alpha-e_j+e_i) in I, $
则称 $I$ 为下降强稳定理想。若 $I$ 在所有可逆上三角线性代换下不变，则称其为 Borel 不动理想；在变量置换下不变的单项式理想称为对称理想。

对指数 $alpha$ 定义前缀和
$ psi(alpha)_k=sum_(i<=k)alpha_i. $
有限次交换 $alpha-e_j+e_i$（$i<j$）称为 Borel 移动，包含给定指数集的最小下降强稳定理想称为其 Borel 闭包。齐次理想若在每个次数 $m$ 上，由其 $m$ 次齐次分量生成的理想在 $m+1$ 次达到 Macaulay 增长上界，则称为 Gotzmann 理想；主 Borel 闭包为 Gotzmann 理想的单项式称为 Gotzmann 单项式。
]

#theorem[Borel 理想的结构与 Gotzmann 判别][
下降强稳定理想在任意交换环上都是 Borel 不动的；在特征零域上，单项式理想为 Borel 不动当且仅当它下降强稳定。存在从 $alpha$ 到 $beta$ 的 Borel 移动，当且仅当二者总次数相同且 $psi(alpha)<=psi(beta)$。每个下降强稳定理想由唯一有限的极小 Borel 指数集作 Borel 闭包得到。

设 $S=K lr([X_0,dots,X_n])$，$B$ 为 $d$ 次下降强稳定指数集，$I$ 为其生成的单项式理想，并令 $lambda(v)$ 为 $v$ 的最大活跃指标。记 $cal(M)_(n,d)$ 为全部 $d$ 次指数，则
$ op("H")_(S/I)(d+t)=sum_(v in cal(M)_(n,d) without B)binom(n-lambda(v)+t,t). $
此外，$I$ 为 Gotzmann 理想，当且仅当 $B$ 的末位活跃指标分布与同余维字典序上段的相应分布相同。对主 Borel 闭包，这等价于最大生成指数与字典序区间的路径代价相同。
]

#proof[基本交换步骤可由上三角线性代换实现，特征零中的反向结论则由单项式理想的线性不变性恢复交换封闭性。前缀和及其差分给出 Borel 移动的偏序刻画，并由此得到极小 Borel 生成集。按末位活跃指标分解标准单项式即可计数；字典序区间的末位指标分布与 Macaulay 上界则给出 Gotzmann 判别。]

Macaulay 稳定化定理还指出：若序列 $h(m)$ 满足 $h(m)<=binom(n+m,m)$ 及 $h(m+1)<=op("M")_m(h(m))$，其中 $op("M")_m$ 为 Macaulay 上界算子，则从某项起必有等号。乘以最后一个变量足够多次会使任意主 Borel 闭包成为 Gotzmann 理想，其最小次数称为 Gotzmann 阈值。对称单项式理想的极小生成指数集则是单调反链的置换闭包。

== 齐次多元多项式的 Waring 秩

设 $R$ 为交换半环，$sigma$ 为变量指标集。线性型均指系数在 $R$ 中且齐次次数为 $1$ 的多项式。

#definition[Waring 分解与秩][
给定 $d,r in bb(N)$，称多项式 $F$ 的 $d$ 次 Waring 秩至多为 $r$，若存在系数 $c_1,dots,c_r in R$ 及齐次次数为 $1$ 的线性型 $l_1,dots,l_r$，使得
$ F = sum_(i=1)^r c_i l_i^d. $
其中 $r=0$ 时右端理解为空和。定义 $F$ 的 $d$ 次 Waring 秩为所有满足上述条件的 $r$ 所成集合在 $bb(N)$ 中的下确界，记作 $"wr"_d(F)$；若该集合为空，约定其下确界为 $0$。当集合非空时，这就是最小可行长度。
]

这一约定使秩在不存在有限分解时仍取值于自然数，但此时秩为零并不表示多项式为零；以下关于“最小长度”的结论均以存在有限分解为前提。

#proposition[基本性质][
秩至多为 $0$ 当且仅当 $F=0$，而零多项式在每个次数下的秩均为 $0$。若 $l$ 为线性型且 $c in R$，则 $c l^d$ 的秩至多为 $1$。若 $F$ 与 $G$ 的秩分别至多 $r_1$ 与 $r_2$，则 $F+G$ 的秩至多 $r_1+r_2$；有限和的秩界相应相加。秩至多这一关系对秩界单调；标量乘法、变量改名、齐次线性型代入以及将系数沿同态推送，都不会使秩界增大。双射改名和乘以单位数则保持原界。任何具有这种分解的多项式必为 $d$ 次齐次多项式。

若 $F$ 有有限分解，则 $"wr"_d(F)$ 就是最小分解长度，且 $"wr"_d(F)<=r$ 等价于 $F$ 的秩至多为 $r$。若 $F,G$ 均有有限分解，则
$ "wr"_d(F+G) <= "wr"_d(F)+"wr"_d(G). $
标量乘法、变量改名和线性代入也不增加已有有限分解的秩。双射改名与单位数缩放还无条件保持秩。
]

#proof[
空和给出零的情形；把两个分解的线性型与系数并列，便得到加法界，而标量、变量操作、线性代入和系数同态分别作用于分解中的系数或线性型。双射及单位缩放可逆，故保持原界；齐次性由各 $l_i^d$ 的次数直接得到。存在有限分解时，下确界就是最小值，其余关于秩的结论随即由相应的秩界推出。
]

#theorem[特征零域上的有限性][
设 $K$ 为特征零的域。对任意 $d in bb(N)$，每个 $d$ 次齐次多项式都存在有限的 $d$ 次 Waring 分解。因此，对 $d$ 次齐次多项式 $F,G$，有 $"wr"_d(F)<=r$ 当且仅当 $F$ 的秩至多为 $r$，并且 $"wr"_d(F)=0$ 当且仅当 $F=0$。此外，
$ "wr"_d(F+G) <= "wr"_d(F)+"wr"_d(G), $
而标量乘法、变量改名及齐次线性型代入均不增加秩。
]

#proof[
把每个单项式看成 $d$ 个变量槽位的对称乘积，极化恒等式便将它写成有限个线性型的 $d$ 次幂的线性组合；特征零保证其中出现的阶乘可逆。对所有单项式求和并合并，即得 $F$ 的有限分解，后半部分由基本性质推出。
]

#example[有理数域上的低秩二次型][
在 $bb(Q)[X_0,X_1]$ 中，
$ "wr"_2(X_0^2)=1, quad "wr"_2(X_0 X_1)=2. $
]

#proof[
$X_0^2$ 本身是线性型的平方，而特征零域上的非零齐次多项式秩不为零。另一方面，
$ X_0 X_1 = frac(1,4) lr(( (X_0+X_1)^2-(X_0-X_1)^2 )). $
若 $X_0X_1$ 的秩至多为 $1$，则有 $X_0X_1=c(a X_0+b X_1)^2$；比较系数得到 $c a^2=0$、$c b^2=0$ 与 $2c a b=1$，矛盾，故其秩恰为 $2$。
]

== 多元形式幂级数的演算与反演

设 $R$ 为交换环，$sigma$ 为指标集。记 $S=R[[X_sigma]]$；级数由有限支撑多重指标 $d:sigma -> bb(N)$ 上的系数 $[X^d]f$ 决定，乘法为
$ [X^d](f g)=sum_(e<=d)[X^e]f thin [X^(d-e)]g. $
其中 $e<=d$ 按坐标理解，总次数记为 $abs(d)=sum_i d_i$。记常数项为 $epsilon(f)$，变量生成的理想为 $frak(m)$。

#definition[基本运算][
若 $b:sigma -> R[[X_tau]]$ 的各常数项为零，则代入 $b^*:R[[X_sigma]] -> R[[X_tau]]$ 良定，形式复合逐分量由代入定义。系数取值于 $R$-模 $M$ 的级数构成 $S$-模；线性与双线性映射按系数提升，标量级数按反斜对角卷积作用。给定 $T:M -> N[[X_sigma]]$，其级数线性延拓由单项式作用唯一确定；二元坐标代入与变量重命名一致。称 $F$ 为有理级数，如果存在 $P,Q in R[X_sigma]$，使 $Q(0)$ 为单位且 $Q F=P$。
]

有理级数包含多项式，并对加法、数乘、自然幂、可逆元的逆、有限纤维的变量重命名及对角特化封闭；非零多重指标 $a$ 的射线几何级数 $sum_(n>=0)X^(n a)$ 也是有理的。

常数项映射还控制根理想：即使系数环不交换，Jacobson 根仍是其下 Jacobson 根的原像。有限生成理想 $I$ 的扩张满足 $S/(I S) tilde.eq (R/I)[[X_sigma]]$。在交换 Noetherian 环上，级数幂零当且仅当每个系数幂零，幂零根由系数环的幂零根扩张得到。坐标变量均为非零因子；有限变量且 $R$ 为 Noetherian 环时，$S$ 在多项式环上平坦，但在非平凡且变量非空时不忠实平坦。域扩张保持有限变量级数环的平坦性，域上级数环对其极大理想完备；在非平凡系数环且变量无限时，增广理想不有限生成，级数环也非 Noetherian。Noetherian 环上的任意直积平坦，且从直积与张量积到张量积直积的标准映射单射；逐次数有限支撑子模也具有相应的单射性。

#lemma[导数的坐标确定性][
设 $sigma$ 有限，$M$ 为 $frak(m)$-进 Hausdorff 的 $S$-模。则
$ f in frak(m)^n <=> [X^d]f=0 quad (abs(d)<n). $
每个 $R$-导数 $D:S -> M$ 都满足
$ D(f)=sum_i partial_i f thin D(X_i). $
特别地，偏导数 $partial_i$ 构成所有 $R$-导数组成的 $S$-模的一组基。
]
#proof[以总次数截断把级数逼近为多项式；余项属于 $frak(m)^n$，Leibniz 理想幂界给出相应差项属于 $frak(m)^n M$，Hausdorff 性使其消失。]

#theorem[形式 Poincaré 引理][
设 $R$ 为交换 $bb(Q)$-代数，$sigma$ 有限。形式 $1$-形式 $g=(g_i)$ 闭合，即 $partial_j g_i=partial_i g_j$，当且仅当它是形式梯度，也当且仅当它具有唯一无常数项势函数。该势函数为
$ Pi(g)=sum_(abs(d)>0)frac(1,abs(d))sum_(i in "supp"(d))[X^(d-e_i)]g_i thin X^d, $
并满足 $E(Pi(g))=sum_i X_i g_i$。
]
#proof[直接比较系数，并利用闭合条件交换两个偏导数。欧拉导数按总次数作用于各系数，故给出所列恒等式；无常数项条件保证唯一性。]

欧拉导数满足 $E=sum_i X_i partial_i$。在无加法挠的交换环上，$E(f)=p f$ 当且仅当 $f$ 是总次数为 $p$ 的齐次级数。

在交换 $bb(Q)$-代数 $A$ 上，对 $epsilon(f)=0$ 及 $epsilon(u)=1$ 分别有
$ "Exp"(f)=sum_(n>=0)frac(f^n,n!), quad "Log"(u)=sum_(n>=1)(-1)^(n+1)frac((u-1)^n,n). $
二者给出增广理想加法群与主单位群之间的互逆同构。若 $R$ 是交换二项环且 $A$ 为 $R$-代数，则在 $epsilon(f)$ 幂零时可定义
$ "Bin"(r,f)=sum_(n>=0)binom(r,n)f^n. $
它满足指数加法律、自然性及整数幂刻画，并在 $bb(Q)$-代数上与指数—对数定义一致。离散系数环上的可和性由逐系数有限支撑刻画，并由此得到重级数的 Fubini 交换准则。

#theorem[形式反函数与隐函数定理][
设 $sigma$ 有限，$f:sigma -> S$ 的各分量常数项为零，并令
$ J(f)_(i j)=epsilon(partial_j f_i). $
则 $op("det") J(f)$ 为单位、$f$ 有右复合逆、$f$ 有唯一双侧复合逆，以及代入 $f^*$ 为 $R$-代数自同构，这四条等价。若 $sigma,tau$ 有限，$F:tau -> R[[X_sigma,Y_tau]]$ 无常数项，且竖直 Jacobian $J_Y(F)$ 的行列式为单位，则存在唯一无常数项的 $g:tau -> R[[X_sigma]]$ 使 $F_k(X,g(X))=0$；其 Jacobian 为 $J(g)=-J_Y(F)^(-1)J_X(F)$。
]
#proof[以 $J(f)^(-1)$ 作线性预复合使一次项成为恒等，再按总次数逐阶解出高次项。隐函数情形对坐标族 $(X,F)$ 应用同一反演。]

#theorem[仿射线性 Lagrange 反演][
设 $U in M_m(S)$、$v in S^m$ 的所有常数项均为零，并令 $y=(I-U)^(-1)v$。在以 $z_1,dots,z_m$ 为 Laurent 变量的级数中置
$ rho_i(z)=z_i^(-1)(sum_j U_(i j)(z)z_j+v_i(z)). $
则对每个多重指标 $a$ 及每个 $i$，
$ [x^a]y_i=[z^0]z_i^(-1)z^a op("det")(I-U(z))product_(j=1)^m(1-rho_j(z))^(-1). $
]
#proof[各行对应的常系数微分算子彼此交换且保持多项式乘法。将其作用于普适仿射线性恒等式并取 Laurent 常数项，即得归一化行列式公式。]

#corollary[坐标自同构与射流群][
形式坐标自同构按复合构成群 $cal(A)_sigma(R)$，Jacobian 给出到 $"GL"_sigma(R)$ 的群同态并有线性截面。令 $K_k$ 为总次数不超过 $k$ 的截断等于恒等族的自同构，并置 $G_k=cal(A)_sigma(R)/K_k$。则 $G_1 tilde.eq "GL"_sigma(R)$，每个 $G_k$ 可由 Jacobian 可逆的次数不超过 $k$ 的多项式族唯一表示，且这些群的射影极限恢复 $cal(A)_sigma(R)$。此外
$ [K_a,K_b] subset K_(a+b). $
若 $1<=m<=k<=2m$，则 $G_(k,m)=K_m/K_k$ 交换，并同构于次数从 $m+1$ 到 $k$ 的齐次多项式组直和上的乘法群；当 $sigma$ 至少含两个元素且 $R$ 非平凡时，$G_(3,1)$ 不交换。
]
#proof[截断复合公式给出正规子群滤过及换位子估计。在 $2m$ 阶以内乘法线性化，从而得到相对核的直和分解；两个二次剪切在 $(3,1)$ 阶给出反例。]

例如，在 $bb(Q)[[X_0,X_1]]$ 中，$"Bin"(frac(1,2),X_0+X_1)$ 的平方为 $1+X_0+X_1$，但它不是多项式。又令
$ A=bb(Q)[t_n:n in bb(N)]/(t_n^2:n in bb(N)). $
则 $A[[X]]$ 中的级数 $sum_(n>=0)t_n X^(2^n)$ 的每个系数均平方为零，但该级数本身不幂零。

== 幂零性、幂零根与诺特性

设 $R$ 为含零幺半群；在环中再使用加法与理想。
#definition[幂零指数与幂零根][元素 $x$ 的幂零类 $c(x)$ 是使 $x^n=0$ 的最小正整数，非幂零时取 $0$；理想 $N$ 的幂零类以 $N^n=⊥$ 类似定义。幂零元理想的每个元素均幂零；局部幂零理想要求每个有限子集有统一的乘积消去长度。集合 $M$ 若满足 $a,b in M => exists c in M, a c b in M$，称为 $m$-系统；满足 $f_(n+1)=f_n y_n f_n$ 的序列称为 $m$-序列。从 $a$ 出发的每个 $m$-序列终将取零时，称 $a$ 强幂零。相对素根 $P(I)$ 是含 $I$ 的双边素理想之交，$P(R)=P(⊥)$；$L(R)$、$U(R)$ 分别为双边局部幂零理想与双边幂零元理想的上确界。]

对幂零元，$c(x)<=n arrow.l.r.double x^n=0$，且 $c(x^m)=ceil(c(x)/m)$。有限直积逐坐标取最大，交换幂零元满足 $c(x+y)<=c(x)+c(y)-1$；零保持同态不增类，单射保持类，循环移位及交换乘法的变体亦成立。令 $s(x)=sum_(i<c(x))x^i$，则 $(1-x)s(x)=s(x)(1-x)=1$，而 $1+x$ 的逆为 $s(-x)$。这些类在环同构及非零幂等元的角环中保持；例如素数 $p$ 在 $bb(Z)/p^m bb(Z)$ 中的剩余类具有幂零类 $m$。在交换幺半群中，平方根纤维 $S_a=lr(\{x in R | x^2=a\})$ 与单位且为平方的元素将单位群按平方分解，二者均对直积逐坐标分解。

设 $alpha$ 为预序集，$b:n -> alpha$；若 $not (b(i)<b(j))$ 时 $M_(i j)=0$，则称 $M$ 严格块三角，取 $b=id$ 即得严格上三角矩阵。
#proposition[严格块三角矩阵][若指标集 $n$ 有限，则 $M^(op("card")(n))=0$ 且 $c(M)<=op("card")(n)$。任意半环上的上三角矩阵 $U$ 幂零，当且仅当所有 $U_(i i)$ 均幂零；在环上，$U$ 有上三角双侧逆，当且仅当所有对角元均为单位。非平凡半环上的 $N$ 阶 Jordan 位移满足 $c(J_N)=N$，故上述界是锋利的。]

形式三角环 $T(A,B,M)=mat(delim: "(", A, M; 0, B)$ 的非对角理想平方为零，模去它同构于 $A times B$；整数上的形式三角环非交换且非约化。由第一行和最后一列支集的严格上三角矩阵组成的 Heisenberg 代数满足三乘积为零，其中心由右上角矩阵单位生成。

#theorem[非交换幂零根][Baer–McCoy 判别断言：$a in P(I)$ 当且仅当每个含 $a$ 的 $m$-系统都与 $I$ 相交；特别地，$a in P(R)$ 当且仅当 $a$ 强幂零。在含幺半环中有 $P(R)<=L(R)<=U(R)$，在环中还有 $U(R)<=J(R)$。交换情形下，$P(I)$ 是通常的根理想，$U(R)$ 是幂零根。左诺特环中 $U(R)$ 为幂零理想且 $P(R)=U(R)$；左 Artin 环中 $P(R)=J(R)$。]
#proof[素理想补集给出 $m$-系统判别；Köthe 的幂零和性质与 Levitzki 的和定理给出各根之间的包含。诺特条件把上幂零根压缩为幂零理想，Artin 条件再把它与 Jacobson 根合并。]

若 $a b c=0 => a c b=0$、$a b=0 => b a=0$，以及 $a b=0$ 蕴含对所有 $r$ 均有 $a r b=0$，分别称环为对称、零积可逆和半交换；再以所有幂零元分别属于 $P(R)$、$U(R)$ 定义 2-素环和 NI 环。约化环依次推出这些性质，且它们对同构与直积封闭。若 $N$ 为双边幂零元理想，则 $N subset.eq J(R)$，元素模 $N$ 可逆当且仅当其自身可逆，单位集合有自然双射 $R^times tilde.eq (R/N)^times times N$。

对理想定义相对幂零指数 $t(I,J)=min lr(\{t>=2 | I^t subset.eq J\})$ 与相对特征 $chi(I,J)=min lr(\{s>=1 | s I subset.eq J\})$，不存在时均取 $0$。以零理想结束的有限降链若逐对具有幂包含和整数消去，并满足相应素因子条件，则称为 CNC 链，其链特征积为 $product_i chi(N_i,N_(i+1))$。交换幺半群代数中的扩张理想 $N[G]=lr(\{x | forall g, x_g in N\})$ 满足 $(N[G])^t=(N^t)[G]$，商为 $(R/N)[G]$，并保持上述指数及 CNC 链。

模 $M$ 称为对偶细长，若每个映入直和的线性映射的像都落在有限多个坐标项中。有限生成模均对偶细长；环上由可数集张成的对偶细长模实际有限生成，而非平凡半环的可数直和并不对偶细长。若 $A$ 作用于 $R$-模 $V$，向量 $v$ 的轨道张成有限生成子模时称其为 $A$-有限；诺特模上的作用均局部有限。若每个 $M_n(A)$ 都代数于 $R$，称 $A$ 矩阵代数。环同态 $phi:R -> S$ 若有有限多个单位 $u_i$ 及自同构 $alpha_i$ 满足 $u_i phi(r)=phi(alpha_i(r))u_i$ 和 $S=sum_i phi(R)u_i$，则称有限单位正规化扩张。

#theorem[有限性与诺特性][Zariski 引理断言，域扩张 $K/k$ 为有限型代数当且仅当其对 $k$ 有限维。Artin–Tate 定理断言：若 $A$ 为诺特交换环，$B$ 为交换环，$B -> C$ 单射，$C$ 是有限型 $A$-代数且是有限 $B$-模，则 $B$ 是有限型 $A$-代数；其中心化版本给出相应中心有限型结论。对有限生成忠实模 $M$，所有非零 $a$ 的 $M/a M$ 皆诺特，当且仅当 $M$ 诺特，也当且仅当 $R$ 诺特。对模有限忠实代数 $S$，$R$ 诺特当且仅当 $S$ 左诺特或右诺特。沿有限单位正规化扩张，$S$-模诺特当且仅当其限制为 $R$-模后诺特。若 $R$ 左诺特且 $G$ 虚多循环，则 $R[G]$ 左诺特；对可解群，逆命题在非平凡 $R$ 上成立。矩阵代数的除环代数 $D$ 还满足：每个非零 $f in D[X]$ 都有非零 $p in K[X]$、$g in D[X]$，使 $f g=g f=p$，其中 $p$ 经标量嵌入视为 $D[X]$ 的元素。]
#proof[Zariski 与 Artin–Tate 定理归结为整性和行列式技巧；Formanek 定理取极大的忠实商模，并对零化子链应用升链条件。有限正规化扩张以有限滤链传递诺特性，群环情形由循环商扩张及斜多项式 Hilbert 基定理归纳；中心倍数结论则由矩阵代数性和伴随矩阵构造得到。]

群 $G$ 作用下，理想若在所有 $g$ 下稳定，便称为 $G$-稳定；每个 $G$-稳定理想升链稳定时，环称为 $G$-等变诺特，这等价于每个稳定理想由有限个轨道生成。非平凡交换环上的单位扭曲置换作用若使等变单项式可除关系不是良拟序，则相应多元多项式环不是等变诺特的；良序变量集上的余字典序由最大的差异变量比较。极小极大模是含有限生成子模且商为 Artin 模的模；有限生成、Artin、有限长度、极小极大、弱 Laskerian 及支撑维数有界的模均组成 Serre 子范畴，并服从有限反序滤链判别。

例如 $bb(Z)/4bb(Z)$ 的三种幂零根均为 $(2)$；在 $bb(Z)/27bb(Z)$ 中，$(3)$ 是幂零元理想但其平方非零。整数上的对偶数环对称而非约化，二阶上三角有理矩阵环是 2-素且 NI 但非半交换，而 $M_2(bb(Q))$ 不是 NI 环。

== 非幺子环与非交换结构

设 $R$ 为结合环，不要求有单位；基本格论构造对非结合环同样适用。非幺子环是对乘法封闭的加法子群，其全体构成完备格。环同态限制、反环、坐标积和有限支集直和均保持相应结构。

#definition[非幺理想结构][
若对任意 $r in R$、$a in A$ 有 $r a in A$，则称 $A$ 为左理想子环；右侧及双边情形同理。记
$ I_L(A)=lr(\{r in R | forall a in A, r a in A\}), quad I_R(A)=lr(\{r in R | forall a in A, a r in A\}), quad I(A)=I_L(A) inter I_R(A). $
对 $S subset R$，左右零化子分别为
$ op("ann")_L(S)=lr(\{r in R | forall s in S, r s=0\}), quad op("ann")_R(S)=lr(\{r in R | forall s in S, s r=0\}). $
令 $P_0(A)=A$、$P_(n+1)(A)=lr(\{a b | a in A, b in P_n(A)\})$，并令 $A_n$ 为 $P_n(A)$ 生成的加法子群。局部单位集是幂等元组成的集合，使每个有限子集都有共同的双侧单位。
]

#definition[交换与零因子不变量][
交换子与反交换子分别为 $lr([x,y])=x y-y x$ 与 $x y+y x$。对合称为第一类，若它逐点固定中心；第二类则指存在中心元 $z$ 使 $z^* != z$。对有限环定义
$ p_c(R)=op("card") lr(\{lr((x,y)) in R times R | lr([x,y])=0\}) / op("card")(R)^2, quad p_0(R)=op("card") lr(\{lr((x,y)) in R times R | x y=0\}) / op("card")(R)^2. $
零因子有向图以非零双侧零因子为顶点，以 $x y=0$ 且 $x != y$ 为有向边；其包容性底图构成相应的无向图。
]

左理想子环的格并具有载体 $A+B$，且 $A$ 在 $B$ 中为双边理想当且仅当 $B subset.eq I(A)$。零化子给出反序 Galois 连接，把集合换成其生成的非幺子环不改变左零化子。幂滤过满足 $A_m A_n subset.eq A_(m+n+1)$，并保持左理想性；幂零子环不含非零幂等元。在有单位环中，$A$ 生成的幺子环由 $n 1+a$ 组成，单位化映射为单射当且仅当 $A$ 不含非零整数倍单位元。局部单位在同构下不变，非幺 Noether 与 Artin 条件则由理想子环的严格包含链定义。

伴随映射 $op("ad")_x(y)=lr([x,y])$ 给出李环表示。商群同构 $L/C_L(a) equiv lr([L,a])$ 与 $R/op("ann")_R(lr(\{a\})) equiv a R$ 将中心化子或零化子的指数化为相应值域的基数。有限环上 $p_c(R)=1$ 当且仅当环交换，$p_0(R)=1$ 当且仅当乘法恒为零。约化环、幂环及非幺三角环中的 Jordan 理论分别给出中心幂等元、Buckley 型判据以及 Herstein 与 Fošner–Jing 型结果。

左 V 环的 Jacobson 根为零；左满线性环是正则且左自内射的。中心 $s$-幺理想具有有限子集公共局部单位，并由此刻画左 AIP 环与 quasi-Baer 环。对右 $H$-余模代数，总典范映射从 $A times.o_R A$ 映至 $A times.o_R H$，模去由余不变量产生的平衡子模后得到平衡 Hopf–Galois 扩张。交换导子给出的两参数指数双微分上链构成形式星积，并可由形式指数实现规范等价。零因子图理论包括 Koh 的有限性定理、Han 的完全性定理以及按双侧单位结合类得到的模分解。

以 $sigma_("ring")(R)$、$eta_l(R)$、$eta_r(R)$、$eta(R)$ 分别表示有限个真非幺子环、真左理想、真右理想和真双边理想覆盖 $R$ 的最小数目；不存在覆盖时取 $infinity$。

#theorem[非幺环的同构定理][
若 $f:A -> B$ 为非幺环同态，则 $A / op("ker") f equiv op("im") f$。对非幺子环 $S$ 与双边理想 $I$，有 $S/(S inter I) equiv (S+I)/I$；若 $I subset.eq J$，则 $(A/I)/(J/I) equiv A/J$。商映射还给出含 $I$ 的非幺子环及双边理想与 $A/I$ 中相应对象之间的保序对应。
]
#proof[这些同构均由商映射的泛性质下降得到；核的计算分别归结为 $S inter I$ 与 $J/I$，格对应则由沿满射取像与原像给出。]

#theorem[覆盖数与有限约化][
恒有 $sigma(R^+) <= sigma_("ring")(R) <= eta_l(R) <= eta(R)$，且 $eta_l(R^("op"))=eta_r(R)$、$eta(R^("op"))=eta(R)$；各环论覆盖数至少为 $3$。若 $R$ 有右单位元，则 $eta_l(R)=eta(R)=infinity$。有限指数核引理将覆盖问题约化到有限商，而有限环按其阶的素因子分解为素数幂分量的直积。
]
#proof[沿满同态拉回覆盖并应用有限指数核即可完成约化。不同素数幂分量彼此零化，再由有限直积分解得到相应公式。]

#theorem[Laffey 定理][
每个无限结合环都含有无限的乘法交换非幺子环；若原环有单位，则可取一个无限的乘法交换幺子环。
]
#proof[从环中选取单射序列，利用无限 Ramsey 抽取使非对角乘积取有限多个值或全部为零的子序列，再取其生成的加法子环。]

#theorem[素环的中心化与交换性][
设 $R$ 为素环。若对所有 $x$ 有 $lr([x,a]) in Z(R)$，则 $a in Z(R)$；若 $R$ 为 $2$-无挠且 $lr([lr([x,a]),a])=0$ 对所有 $x$ 成立，结论仍成立。若 $R$ 带第二类对合，则对所有 $x$，$lr([x,x^*])$、$x x^*$、$x^*x$ 分别中心等价于 $R$ 交换。若再有 $2$-无挠且 $lr([x y+y x,a])$ 对所有 $x,y$ 中心，则 $a$ 中心。非恒等环自同态 $g$ 若满足 $g(x)-x in Z(R)$，则 $R$ 交换。
]
#proof[将条件极化并使用素环的中心消去律；第二类对合提供非零中心斜自伴元，而 $2$-无挠性允许线性化。自同态情形则把 $g(x)-x$ 代入换位子恒等式。]

例如，严格上三角矩阵环 $N subset M_2(bb(Z))$ 满足 $N_2=bot$，其理想化子恰为上三角矩阵环。商环 $2bb(Z)/8bb(Z)$ 没有单位元，而 $M_2(bb(F)_2)$ 给出特征 $2$ 下若干判据的尖锐反例；实四元数则说明第二类对合假设不可删除。

== 非交换微分、射影范数、Novikov 级数与零点定理

设 $R$ 为交换环，$A$ 为结合含幺 $R$-代数。令 $A^e=A times.o_R A^"op"$，包络乘法 $mu:A^e arrow.r.twohead A$ 满足 $mu(x times.o a^"op")=x a$。相对一次形式为 $Omega^1_(A/R)=op("ker")mu$，普适导子为 $upright("d")(a)=1 times.o a^"op"-a times.o 1$。交换子理想 $I_"comm"(A)$ 由 $x y-y x$ 生成，$A^"ab"$ 为相应交换化。若自由表示 $pi:F_X arrow.r.twohead A$ 的核为 $J$，且 $F_X/J^2 arrow.r.twohead A$ 有截面，则称 $A$ 拟自由。对有限射影 $R$-代数 $S$，以左乘的射影行列式定义射影范数 $op("Nm")_(S/R)(s)=op("det")_"proj"(L_s)$。

#theorem[非交换结构与射影范数][
对任意 $A^e$-模 $M$，与 $upright("d")$ 预复合给出
$ op("Hom")_(A^e)(Omega^1_(A/R),M) arrow.l.r.double op("Der")_R(A,M) $。
自由结合代数的一次形式以生成元的微分为自由基。交换化满足 $A^"ab" arrow.l.r.double A/I_"comm"(A)$，自由结合代数的交换化是交换多项式代数；当 $n>=2$ 时，$M_n(R)$ 的交换子理想为整个环。拟自由性等价于沿核平方为零或核幂零的满射提升同态；非平凡交换环上的交换多项式代数拟自由，当且仅当变量集至多含一个元素。

射影范数可乘并限制为单位群同态，对有限直积和代数同构相容；若 $S$ 交换且 $C$ 为有限射影 $S$-代数，则
$ op("Nm")_(S/R)(op("Nm")_(C/S)(c))=op("Nm")_(C/R)(c) $。
它模扩张理想同余，交换时对商约化；若各茎秩均为 $1$，结构映射以范数为逆，而 $op("Nm")_(S/R)(0)$ 是逐素点检测零茎秩的幂等元。
]
#proof[
基本正合列由把 $a$ 送到 $a times.o 1$ 的截面分裂，泛性质随即得到。交换化与拟自由结论分别来自交换子关系和自由表示，多变量障碍由交换子给出。范数结论则由射影行列式的局部化、分块、复合及商模不变性得到。
]

设 $H$ 为交换加法幺半群，$N:H -> bb(R)$ 为周期同态。Novikov 级数的支集在每个实数上界之下有限。记非负周期子环为 $Lambda_0$，正周期理想为 $Lambda_+$，并令 $K=op("ker")N$、$pi_0:Lambda_0 -> R lr([ K ])$ 为周期零切片，$U_+=1+Lambda_+$ 为主单位群。若 $H$ 为交换群，以 $nu(a)$ 表示非零级数的最低周期；最小与最大实指数 Novikov 域分别记为 $Lambda_"min"$ 和 $Lambda_"max"$。

#theorem[Novikov 代数的局部、赋值与闭包性质][
周期零切片有截面且核为 $Lambda_+$，故
$ Lambda_0/Lambda_+ arrow.l.r.double R lr([ K ]) $。
它反映单位，且 $Lambda_+ subset.eq op("Jac")(Lambda_0)$；$Lambda_0$ 为局部环当且仅当 $R lr([ K ])$ 为局部环，当 $K=lr(\{0\})$ 时又等价于 $R$ 为局部环。交换情形下
$ Lambda_0^times arrow.l.r.double R lr([ K ])^times times U_+ $。
对交换 $R$，$Lambda_0$ 沿 $Lambda_+$ 无条件具有 Hensel 性质，Newton 迭代给出模该理想的单根唯一提升。幂等元由周期零部分唯一决定；若 $n$ 在 $R$ 中可逆，则主单位的 $n$ 次幂映射为自同构。

对域 $F$，$Lambda_0$ 为整环且整除关系全序，当且仅当 $N$ 单射；此时它是赋值整环、Bézout 整环且整闭，完整 Novikov 级数域是其分式域。若 $N$ 反映次序，则 Novikov 级数逐项嵌入 Hahn 级数域，且 $Lambda_"min"$ 嵌入 $Lambda_"max"$。完美系数域与可除指数群给出完美的 Hahn 域，单射周期下也给出完美的 Novikov 域。Hahn 域代数闭当且仅当系数域代数闭且指数群可除；特征零时，Novikov 域代数闭当且仅当系数域代数闭且 $H$ 可除，特别地 $Lambda_"max"$ 代数闭当且仅当 $F$ 代数闭。特征 $p$ 下，$Lambda_"min"$ 从不代数闭：对每个 $gamma<0$，$X^p-X-T^gamma$ 在其中无根，其代数闭包具有无限维数。对非零 $a$ 令 $abs(a)=op("exp")(-nu(a))$，并令 $abs(0)=0$；其代数闭包在由该完备超度量唯一延拓的度量下仍不完备。
]
#proof[
周期零截面给出商同构，单位判据由正周期误差的逐次校正得到。Hensel 提升中，每次误差落入严格正周期截断理想 $I_C$，且 $I_C^m subset.eq I_(m C)$，故 Newton 迭代收敛。赋值结论比较最低周期；完美性由 Frobenius 的系数公式得到。闭包结论则由有限即时扩张刚性、Artin–Schreier 障碍及特征零的降次化归得到。
]
周期稠密时仍可有 $Lambda_+^2=Lambda_+ != 0$，故 Hensel 性质不依赖进位分离性。当 $H=bb(Z)$ 且 $N=0$ 时，$Lambda_0$ 是 Laurent 多项式环；域系数下它是主理想整环而非局部环。

设 $K/k$ 为域扩张，$sigma$ 有限；记 $Z_K(I)$ 为理想 $I$ 的 $K$-值零点集，$I_k(Z)$ 为其消没理想。添入变量 $Y$，令 $I^"rab"(f)=(I,1-Y f)$。若齐次形式 $p$ 的零点总使末坐标为零，称其末变量拟各向异性；Laksov 的 $k$-根基由满足 $p(g_1,dots,g_m,f) in I$ 的这类形式见证。有限域 $k$ 上令 $J_q$ 由诸 $X_s^q-X_s$ 生成。再记 $cal(P)_sigma$ 为实四元数代数上有限个中心不定元的多项式代数；交换点指坐标两两可交换，左根基为包含 $I$ 的完全素左理想之交。

#theorem[零点定理][
任意交换环上，$I^"rab"(f)=(1)$ 当且仅当 $f in op("rad")(I)$。Zariski 引理断言，Jacobson 环上的极大理想收缩仍为极大理想，域上的相应剩余域为代数扩张。若 $K$ 代数闭且 $K/k$ 为扩张，则
$ Z_K(I)=emptyset <=> I=(1), quad I_k(Z_K(I))=op("rad")(I) $。
有限域上有
$ I_k(Z_k(I))=I+J_q, quad Z_k(I)=emptyset <=> I+J_q=(1) $。
对任意域，Laksov 定理给出 $I_k(Z_k(I))=op("rad")_k(I)$；它在代数闭域上等于普通根基，在实闭域上等于实根基。对四元数多项式代数中的任意左理想，
$ Z_"comm"(I)=emptyset <=> I=(1), quad op("lrad")(I)=I_"van"(Z_"comm"(I)) $，
且每个交换点的消没左理想均为极大左理想。
]
#proof[
Rabinowitsch 关系把根式成员问题化为单位理想问题，Zariski 引理给出弱形式，强形式再应用于该理想。有限域情形使用恒等式 $x^q=x$ 与点态指示多项式；Laksov 情形由齐次化及线性代入得到。主化由无根多项式的齐次化和迭代折叠得到，零维判据则由求值函数线性无关及标准单项式基得到。四元数情形中，复化同构于 $M_2(bb(C))$，真左理想湮灭某个非零向量；归一化并提升为 $"SU"(2)$ 中的交换点即可。
]
若 $k$ 非代数闭，首一、无根且次数为正的一元多项式经齐次化给出零点仅为原点的各向异性二元型，迭代折叠使有限个变量中的每个理想含有 $p in I$，满足 $Z_k(I)=Z_k((p))$；该主化性质与无根多项式及两种各向异性二元型表述彼此等价，并刻画非代数闭域。零维情形中，若每个变量均有一个可分一元多项式属于 $I$，则 Seidenberg 引理断言 $I$ 为根基理想。商空间有限维时，各点求值函数线性无关，故零点数不超过商维数；Hillar–Windfeldt 判据进一步表明，若零点集的有限子集 $T$ 的基数不小于该维数，则 $I$ 为根基理想、零点集恰为 $T$，且两者基数相等。标准单项式有限时，以其数目代替商维数即得 Gröbner 版本。

== 非交换 Ore 局部化与 Goldie 商环

设 $R$ 为结合幺环，$S$ 为其乘法子幺半群，并记 $R^0$ 为双边非零因子组成的子幺半群。
#definition[左分母集与 Ore 局部化][称 $S$ 正则，若 $S subset.eq R^0$；称其满足左 Ore 条件，若对任意 $a in R$、$s in S$，存在 $a' in R$、$s' in S$ 使 $s' a=a' s$。令 $T_l(S)=lr(\{r in R | exists s in S, s r=0\})$，$T_r(S)=lr(\{r in R | exists s in S, r s=0\})$。若 $0 in.not S$、$S$ 满足左 Ore 条件且 $T_r(S) subset.eq T_l(S)$，则称 $S$ 为左分母集；其左 Ore 局部化记为 $R[S^(-1)]$。]

典范同态 $iota:R -> R[S^(-1)]$ 的核恰为双边理想 $T_l(S)$，故它在 $T_l(S)=lr(\{0\})$ 时为单射；正则左 Ore 子幺半群总满足此条件。任何把 $S$ 映为可逆元的环同态均唯一延拓到局部化。有限分式族可清去公共左分母；正则左 Ore 局部化保持整环性和左 Noetherian 性，右 Ore 条件成立时亦为右局部化。

对左 $R$-模 $M$，若子模 $E$ 与每个非零子模都有非零交，则称 $E$ 本质。
#definition[Goldie 维数与 Goldie 环][模 $M$ 的 Goldie 一致维数 $op("udim")_R(M)$ 是使 $M$ 含有 $n$ 个上确界独立（每个成员与其余成员之和交为零）的非零子模的 $n$ 的上确界。非零模称为一致模，若其每个非零子模均本质；这等价于任意两个非零子模相交。没有无限独立子模族时称 $M$ 具有有限 Goldie 维数。环 $R$ 称为左 Goldie 环，若 $R$ 作为左模具有有限 Goldie 维数且左零化子理想满足升链条件。元素 $m$ 的左零化子若在左正则模中本质，则 $m$ 属于奇异子模 $Z(M)$；$Z(M)=bot$ 时称 $M$ 非奇异。]

一致维数等于一当且仅当模为一致模，有限直和与有限直积的维数可加，Noetherian 模具有有限 Goldie 维数。对整环，左 Ore 条件等价于左正则模一致；特别地，左 Noetherian 整环是左 Ore 整环。半素环若满足左零化子升链条件，则它左非奇异。

#lemma[正则元引理][半素左 Goldie 环的左理想是本质的，当且仅当它含有正则元。]
#proof[双重零化子的反序对应与半素性排除非零奇异理想。有限 Goldie 维数保证单射自同态的像本质；对乘法自同态应用此事实即得正则元。]

#theorem[Goldie 第一、第二定理][若 $R$ 为半素左 Goldie 环，则 $R^0$ 满足左 Ore 条件，经典左商环 $Q(R)=R[(R^0)^(-1)]$ 是半单阿廷环；反之，在 $R^0$ 处具有半单左 Ore 局部化的环必为半素左 Goldie 环。若 $R$ 为素左 Goldie 环，则 $Q(R)$ 是单阿廷环，且 $Q(R) tilde.eq M_n(D)$，其中 $n>=1$，$D$ 为除环；反之，在 $R^0$ 处具有单阿廷左 Ore 局部化的环是素左 Goldie 环。]
#proof[正则元定理给出 $R^0$ 的 Ore 性质；有限维数和零化子条件推出半单性。素情形再由 Wedderburn–Artin 分解；逆向由无挠局部化恢复半素性与 Goldie 条件。]

对任意子集 $T$，普遍局部化 $R chevron.l T^(-1) chevron.r$ 是自由环对双边逆关系取商所得的环，具有使 $T$ 中元素皆可逆的泛性质；记 $S_l(R)$ 为所有正则左 Ore 子幺半群的上确界，并令 $Q_l(R)=R[S_l(R)^(-1)]$。
#theorem[泛局部化与最大商环][若 $S$ 为左分母集，则 $R chevron.l S^(-1) chevron.r tilde.eq R[S^(-1)]$，且普遍局部化映射的核为 $T_l(S)$。若 $S$ 为不含零且同时满足左右 Ore 条件的子幺半群，令 $frak(a)_S=lr(\{r in R | exists s,t in S, s r t=0\})$，则 $S$ 在 $R/frak(a)_S$ 中的像为正则双侧分母集，且普遍局部化典范同构于该商环的 Ore 局部化，故 $S$ 可局部化。当 $R$ 非平凡时，$S_l(R)$ 是最大的正则左分母集；$Q_l(Q_l(R)) tilde.eq Q_l(R)$，且 $q in Q_l(R)$ 可逆当且仅当 $q=t/s$，其中 $s,t in S_l(R)$。此外，$Q_l(R)$ 半单当且仅当 $R^0$ 满足左 Ore 条件且 $Q(R)$ 半单；若 $R^0$ 满足左 Ore 条件，则 $Q_l(R) tilde.eq Q(R)$。]
#proof[自由环商给出泛性质，Ore 等价关系识别两类分式，核由挠理想计算。最大集的极大性来自乘积和 Ore 方程的封闭性，泛性质给出幂等性及单位刻画。]

局部化还与理想扩张和商相容：局部化中的左理想先收缩再扩张即复原。正规元 $z$ 满足 $z R=R z$；不含零的正规元子幺半群是双侧 Ore 集。素环中，高度一素双边理想是非零且其下仅有零素理想的素理想；若由一族正规元生成的左局部化为单环，则它们由该族中的元素生成。中心正则分母集下，分式位于中心当且仅当分子位于中心；$R[X]$ 对 $X$ 的幂局部化即得 Laurent 多项式环。中心变量多项式环保持左 Ore 整环性；自伴分母集延拓星运算，中心且 $H$-不变的分母集延拓 Hopf 模代数作用。在右 Noetherian 的 Ore 整环中，每个 $q in Q(R)$ 的导子右理想 $I_R(q)=lr(\{r in R | q iota(r) in iota(R)\})$ 非零；左右遗传且左右 Noetherian 的素整环中，非零右理想的商模为阿廷模。

若加法映射 $delta$ 满足 $delta(r s)=sigma(r)delta(s)+delta(r)s$，则称其为 $sigma$-导数。
#corollary[斜多项式与斜分式域][标准斜多项式扩张满足关系 $x iota(r)=iota(sigma(r))x+iota(delta(r))$，以单项式幂为自由左模基，并对满足同一换位关系的元素具有泛性质。若 $delta=0$、$sigma$ 满射且 $R$ 左 Noetherian，则 $R[X;sigma]$ 左 Noetherian。若 $R$ 为左右 Noetherian 整环且 $theta$ 为自同构，则 $R[X;theta]$ 为左右 Ore 整环，其左右斜分式域典范同构。对除环 $D$，$D[X;theta]$ 与 $D(X;theta)$ 嵌入斜 Laurent 级数环；负幂项消失且常数项非零的因果级数，其逆仍为因果级数。]
#proof[基与泛性质由单项式系数的唯一展开得到；Noetherian 性由斜次数滤过和 Hilbert 基论证推出。分式域结论结合斜 Hilbert 基定理与 Goldie 左右 Ore 定理，级数嵌入则由局部化的泛性质得到。]

== 整完美oid环、倾斜域与泊松代数

固定素数 $p$。对交换环 $A$，以 $bb(W)(A)$ 表示 Witt 向量环，以 $theta_A : bb(W)(A^♭) -> A$ 表示 Fontaine 映射；预倾斜 $A^♭$ 是 $A/(p)$ 的完美化，元素由各次坐标组成。模 $p$ 约化与完美化均沿环同态逐坐标作用，完美 $bb(F)_p$-代数上的特异 Witt 向量均为正则元。

若 $p$ 在交换环 $O$ 中不是单位，则 $O^♭$ 中的单位由零次坐标判定，零次坐标属于 Jacobson 根的元素仍属于该根。若 $t in O^♭$ 的零次坐标为零，或其某个正整数次幂为零，则 $O^♭$ 对 $(t)$-进拓扑自动完备且分离；模 $p$ 的 Frobenius 映射满射时，零次坐标映射也满射。

整完美oid环的 Fontaine 映射满射。若 $xi$ 生成其核，则 $xi$ 特异且正则，任意两个这样的生成元相差唯一单位。整完美oid性对环同构和二元直积封闭，完美oid Tate 环的幂有界子环仍为整完美oid环。

#theorem[特异 Witt 商的反倾斜][设 $S$ 为完美 $bb(F)_p$-代数，关于 $(pi.alt)$-进拓扑完备且分离，且 $xi in bb(W)(S)$ 为特异 Witt 向量，其零次系数满足 $xi_0 in sqrt((pi.alt))$。若 $p$ 在 $A=bb(W)(S)/(xi)$ 中不是单位，则 $A$ 是 $p$ 处的整完美oid环，并有典范同构 $tau_xi : S tilde.equiv A^♭$。对每个 $w in bb(W)(S)$，有 $theta_A(bb(W)(tau_xi)(w))=q_xi(w)$，且 $op("ker") theta_A=(bb(W)(tau_xi)(xi))$。反之，若 $B$ 是整完美oid环且 $p$ 不是单位，则 $B tilde.equiv bb(W)(B^♭)/op("ker")theta_B$。]

#proof[零次坐标约化给出 $(bb(W)(S)/(xi))/(p) tilde.equiv S/(xi_0)$；根理想中元素生成的进拓扑仍完备，而特征 $p$ 下的商与完美化相容。由此构造 $tau_xi$，再由 Witt 向量的泛性质验证反倾斜恒等式及核的识别。]

对超度量域 $K$，记其赋值环为 $cal(O)_K=lr(\{x in K | norm(x)<=1\})$。完备超度量非平凡赋范域的赋值环是 Henselian 局部环，其诱导赋值秩为一。

#theorem[完美oid域的倾斜对应][设 $K$ 为完备超度量完美oid域。其倾斜 $K^♭$ 是完备超度量非平凡赋范域，倾斜前后的乘法值群保序同构，剩余域也典范同构。存在 $cal(O)_(K^♭)$ 的极大理想中的非零元 $pi.alt$，使 $norm(p)<=norm(pi.alt^♯)$ 且 $cal(O)_K/(pi.alt^♯) tilde.equiv cal(O)_(K^♭)/(pi.alt)$；混合特征时还可取 $cal(O)_K/(p) tilde.equiv cal(O)_(K^♭)/(pi.alt)$。若 $K$ 的特征为 $p$，则 $K^♭ tilde.equiv K$。]

#proof[秩一赋值与倾斜的逐坐标构造给出 $K^♭$ 上的完备超度量范数；尖映射的乘法性给出值群对应，约化模极大理想给出剩余域对应。伪一致化子由值群的非离散性选取，特征 $p$ 时的同构则由 Frobenius 的完美性得到。]

例如，特征 $p$ 的秩一 Hahn 级数域 $k⟦Gamma⟧$ 在 $k$ 完美且 $Gamma$ 为 $p$-可除时是完美oid域，而取 $Gamma=bb(Z)$、$k=bb(F)_p$ 时不是。域 $bb(Q)_p(mu_infinity)$ 的完备化也是完美oid域，其剩余域代数封闭；对素数 $q != p$，值 $v_p(p)$ 在值群中为 $q$ 次幂当且仅当 $q divides p-1$。其代数部分可由两层有限分圆扩张穷尽。

现在设 $R$ 为交换环。泊松 $R$-代数是带有 $R$-双线性括号 $B$ 的交换 $R$-代数，括号满足反对称、两个 Leibniz 规则和 Jacobi 恒等式。泊松导子构成导子 Lie 代数的子代数，Hamilton 导子构成其 Lie 理想；映射 $f mapsto X_f$，其中 $X_f(g)=B(f,g)$，给出正合列
$ 0 -> Z_"Pois"(P) -> P -> op("Der")_"Pois"(P) -> H_"Pois"^1(P) -> 0 . $

对结合 $R$-代数 $A$ 的递增环滤过 $F$，记 $op("gr")_F A=plus.o.big_(i>=0) F_i A/F_(i-1) A$，并以 $sigma_i$ 表示主符号。若 $x in F_i A$、$y in F_j A$，换位子次数 $d$ 要求 $i+j<d$ 时 $[x,y]=0$，而 $i+j>=d$ 时 $[x,y] in F_(i+j-d)A$。

#theorem[半经典括号][设递增环滤过 $F$ 的换位子次数为 $d>=1$。则 $op("gr")_F A$ 为交换分次 $R$-代数，并存在唯一的次数 $-d$ 的分次泊松括号，使
$ lr(\{ sigma_i(x), sigma_j(y) \}) = cases(0 & "若" i+j<d, sigma_(i+j-d)([x,y]) & "若" i+j>=d) $
对相应滤过层中的 $x,y$ 成立。同一换位子次数的滤过代数同态在伴随分次上诱导泊松同态。]

#proof[换位子次数条件保证右端在相邻滤过层上良定义，括号再由双线性延拓唯一确定。Leibniz 规则来自乘积换位子公式，Jacobi 恒等式来自结合代数中换位子的 Jacobi 恒等式，分次性则由次数计算给出。]

Grothendieck 微分算子的阶滤过具有换位子次数 $1$，故其符号代数带次数 $-1$ 的泊松括号；有限阶算子子代数给出同一结构。例如在非平凡环上，若 $m_X$ 表示乘以 $X$，则 $lr(\{sigma_1(partial_X),sigma_0(m_X)\})=sigma_0(1) != 0$。

泊松理想对任意交、和、积、幂、理想除法及零化子封闭，泊松核是包含于给定理想的最大泊松理想。泊松括号可唯一延拓到局部化，直积与张量积也分别携带自然的泊松括号。Kähler 微分 $Omega_(P/R)$ 上的 Hamiltonian 锚与 Lie 导数给出余切 Lie–Rinehart 代数，其 Lie–Rinehart 模结构与泊松模结构典范等价。

多项式代数上，生成元之间的取值唯一确定双导子；它成为泊松括号当且仅当这些取值对角为零、反对称并满足 Schouten–Jacobi 恒等式。Darboux 括号满足 $lr(\{q_i,p_j\})=delta_(i j)$；若 $R$ 无加法挠，其泊松中心为标量，特征零域上代数泊松单，而特征 $p$ 时 $q_i^p$ 给出非零真泊松理想。自由泊松代数实现为自由 Lie 代数的对称代数并带 Lie–Poisson 括号，满足相应的泛性质；其阿贝尔化的核由长度至少为二的左结合迭代括号生成。泛包络代数由 $M_a,H_a$ 生成，满足
$ H_(B(a,b))=H_a H_b-H_b H_a, quad M_(B(a,b))=H_a M_b-M_b H_a, quad H_(a b)=M_a H_b+M_b H_a, $
并以兼容的代数同态与线性映射对为泛对象；其延拓标量作用的表示与泊松模联络等价。

== 多项式环的结构、整值理论与判别式

设交换环 $R$ 的理想 $I$ 扩张为 $I R[X]$，即系数全在 $I$ 中的多项式。若 $J$ 为 $R[X]$ 的理想，令 $L_n(J)$ 为其第 $n$ 次系数生成的理想。素理想 $P$ 满足 $P inter R=frak(p)$ 且真包含 $frak(p)R[X]$ 时，称为位于 $frak(p)$ 之上。

#theorem[扩张理想与素纤维][扩张保持交、任意下确界、乘积、幂和商理想，且 $(I R[X]) inter R=I$。若 $I subset J$ 且各 $L_n(I)=L_n(J)$，则 $I=J$；故 $J$ 为扩张理想当且仅当所有 $L_n(J)$ 均等于 $J inter R$。又有 $sqrt(I R[X])=sqrt(I)R[X]=op("Jac")(I R[X])$，且 $Q$ 准素当且仅当 $Q R[X]$ 准素。位于 $frak(p)$ 之上的素理想在同纤维中极大；严格素理想链 $P_1 subset P_2 subset P_3$ 满足 $P_1 inter R != P_3 inter R$。]

#proof[逐次比较系数并作次数归纳；根式和准素性归结为常数多项式的零因子判别，素纤维则化到分式域上的单变量多项式环。]

若 $D$ 为整环、$K$ 为其分式域，则扩张与收缩给出 $D[X]$ 中收缩为零的素理想与 $"Spec" K[X]$ 的保序同构；位于零之上的素理想对应 $K[X]$ 的高度一素理想，也就是极大理想，并可由首一不可约多项式标记。

对交换 $R$-代数 $S$，令 $op("Int")(R,S)$ 为 $S[X]$ 中满足 $f(iota(r)) in iota(R)$ 的 $R$-子代数。对整环 $D$ 及其分式域 $K$，$F in op("Int")(D,K)$ 的固定除子 $d(F)$ 是由全部 $F(a)$ 生成的理想，$d(F)=D$ 时称 $F$ 像本原。既约分式表示 $F=f/b$ 要求 $b!=0$，且 $b$ 的每个素因子均不整除 $f$ 的全部系数。若不可约元的各次幂均有唯一不可约分解，则称其绝对不可约。

#theorem[整值多项式与固定除子][若 $K$ 是非平凡交换 $bb(Q)$-代数，则 $binom(X,n)$ 构成 $op("Int")(bb(Z),K)$ 的 $bb(Z)$-基，次数至多 $d$ 的部分以前 $d+1$ 个为基。在主理想整环上，正次数不可约整值多项式像本原；像本原且在 $K[X]$ 中不可约者在整值环中仍不可约。若 $d!=0$，则标量 $d$ 整除 $F$ 当且仅当 $d(F) subset (d)$；唯一分解整环中的既约分式表示在相伴意义下唯一。若不可约元 $F$ 有平方自由分母且 $F^3$ 的不可约分解唯一，则 $F$ 绝对不可约；在固定除子为 $(p^e)$ 并满足相应赋值条件时，幂的二因子分解具有规定的指数形状。]

#proof[Newton 差分给出二项式基的双正交性；固定除子、既约分式和分解结论分别由内容理想、素赋值及分母赋值比较得到。]

特别，$op("Int")(bb(Z),bb(Q))$ 非诺特、非唯一分解且非 Bézout；Dedekind 整环情形则具有有界分解。

结式 $op("Res")(f,g)$ 取 Sylvester 行列式。

#theorem[零点、结式与重数插值][设 $F$ 为域，$f in F[X]$ 满足 $f(0)!=0$、$f'!=0$，且次数 $1$ 至 $m$ 的系数均为零；若 $f$ 在扩张域中完全分裂，则至少有 $m+1$ 个互异根。对不同时为零的 $f,g$，结式为零当且仅当二者在代数闭包中有公共根。若 $g$ 在 $bb(C)[X]$ 中首一，则 $abs(op("Res")(f,g))=product_alpha abs(f(alpha))$，其中根按重数计。对整系数多项式，模 $p$ 的约化有公共根推出 $p$ 整除结式；若 $p$ 不整除至少一个首项系数，逆命题亦成立。给定互异根 $r_k$ 及正重数 $m_k$，每个多项式都有唯一分解
$ c=sum_k A_k product_(j != k)(X-r_j)^(m_j)+h product_j (X-r_j)^(m_j) $
其中 $deg A_k<m_k$。]

#proof[低次系数消失使 $X^m$ 整除 $f'$，再按根重数计数；结式、Poisson 公式和模约化分别由 Sylvester 行列式、根分解及同态相容性得到，插值则用中国余式定理。]

若 $A_S$ 在 $S$ 中取 $A$ 的行、其余取 $B$ 的行，则 $op("det")(A+B)=sum_S op("det")(A_S)$；若 $Z$ 中各行在 $u_0$ 处全为零，则 $(X-u_0)^abs(Z)$ 整除其行列式。

令 $cal(A)_n(R)=R[epsilon]/(epsilon^(n+1))$，其中 $epsilon$ 是 $X$ 的剩余类。

#theorem[截断代数与级数][每个元素唯一写成 $sum_(i=0)^n a_i epsilon^i$，故坐标给出 $cal(A)_n(R) tilde.eq R^(n+1)$。元素可逆当且仅当 $a_0$ 在 $R$ 中可逆；若 $R$ 为局部环，则 $cal(A)_n(R)$ 也是局部环。截断同态 $R[[X]] arrow.r.twohead cal(A)_n(R)$ 的核为 $(X^(n+1))$，并与各阶截断相容；坐标还给出到 Hahn 级数环的单射线性嵌入。]

#proof[以首一多项式 $X^(n+1)$ 作除法得到唯一余式；Cauchy 系数递推给出逆元，幂级数核由阶判定。]

设 $D_q$ 为 Jackson $q$-导数，$op("disc")_q(f)$ 为 $f$ 与 $D_q f$ 的修正 Sylvester 行列式的带符号值；$q=1$ 时即通常判别式。次数 $d$ 的二元型 $F(u,v)=sum_k f_k u^(d-k)v^k$ 的判别式记为 $Delta(F)$。

#theorem[q-判别式与二元型判别式][对首一多项式有
$ op("disc")_q(product_i (X-r_i))=product_(i<j)(r_i-q r_j)(q r_i-r_j) $
且在域上，判别式为零当且仅当存在不同指标使 $r_i=q r_j$。二元型在线性代换 $M$ 下满足 $Delta(F_M)=op("det")(M)^(d(d-1))Delta(F)$，整体乘以 $a$ 则判别式乘以 $a^(2(d-1))$；在代数闭域上，$Delta(F)=0$ 当且仅当两个偏导数有公共射影零点。线性因子乘积的判别式由射影 Vandermonde 行列式的平方给出，而矩阵束判别式在同步合同下乘以 $op("det")(g)^(4(e-1))$。互素指数三项式另有无除法公式。]

#proof[根公式由行列式按线性因子分解得到；二元型结论用偏导结式与行、列变换，矩阵束结论随之由系数代换得到。]

称结合半环 $R$ 为 Armendariz，若 $f g=0$ 推出所有系数乘积 $f_i g_j=0$；若这些乘积均属于中心，则称中心 Armendariz。右 McCoy 性质要求两个非零多项式的乘积为零时，存在非零元 $r$ 使所有 $f_i r=0$；左右两侧均成立时称 McCoy，无单位情形以有限支撑序列表述。

#theorem[Armendariz 与 McCoy 性质][无非零幂零元的半环是 Armendariz 的，且 $R[X]$ 为 Armendariz 当且仅当 $R$ 为 Armendariz。交换半环以及满足 $a b=0=>b a=0$ 的半环均为 McCoy，Armendariz 半环亦为 McCoy；左、右 McCoy 性质和中心 Armendariz 性质均在多项式扩张下保持。中心 Armendariz 环的幂等元均属中心。整环的对偶数环是 Armendariz 的，但 $bb(Z)/4bb(Z)$ 的对偶数环不是；非平凡环上的二级矩阵环不是 Armendariz、右 McCoy 或中心 Armendariz。]

#proof[Kronecker 代换分离多项式系数以证明持久性；零化子比较给出 McCoy 结论，幂等元恒等式给出中心性及相应的 Peirce 直积分解。]

== 多项式律的齐次分解与基变换

设 $R$ 为交换半环，$M,N$ 为 $R$-模。从 $M$ 到 $N$ 的多项式律是对每个交换 $R$-代数 $S$ 给出的映射
$ f_S : S ⊗_R M -> S ⊗_R N $
并对每个 $R$-代数同态 $phi:S -> S'$ 满足
$ (phi ⊗ 1_N) ∘ f_S = f_(S') ∘ (phi ⊗ 1_M). $
记全体这样的律为 $cal(P)_R(M,N)$。取 $S=R$ 并作标准识别可得底层映射，复合的底层映射就是底层映射的复合。逐点加法与数乘使 $cal(P)_R(M,N)$ 成为 $R$-模。每个 $n in N$ 给出常量律 $c_n$，它在任意标量扩张上把 $x$ 送到 $1_S ⊗ n$，且 $n ↦ c_n$ 是单射线性映射。线性映射自然诱导多项式律，线性同构可通过共轭搬运它们，固定一个律作预复合也是线性映射。二元乘积逐坐标定义，并给出
$ cal(P)_R(M,N_1 times N_2) ≃_R cal(P)_R(M,N_1) times cal(P)_R(M,N_2) $
两个定义域上的笛卡尔积也逐坐标构造。

称 $f$ 为 $d$ 次齐次，若对所有交换 $R$-代数 $S$、$x in S ⊗_R M$ 及 $t in S$，均有
$ f_S(t x) = t^d f_S(x). $
对 $d in bb(N)$，由包含 $S arrow.r.hook S[X]$ 诱导的映射记为 $iota_S:S ⊗_R M -> S[X] ⊗_R M$，并令
$ p_d(f)_S(x) = [X^d] f_(S[X])(X · iota_S(x)). $
这给出线性自同态 $p_d$；记 $d$ 次齐次律构成的子模为 $cal(H)_d(M,N)$。系数公式表明，$p_d(f)$ 是 $d$ 次齐次律，其像为 $cal(H)_d(M,N)$，各个 $p_d$ 两两正交且幂等，而 $f$ 为 $d$ 次齐次当且仅当 $p_d(f)=f$。零次分量是以底层映射在 $0$ 处之值为值的常量律，故零次齐次律恰为常量律；同时齐次于两个不同次数的律只能为零。对每个 $x$，仅有有限多个 $p_d(f)_S(x)$ 非零，且
$ f_S(x) = sum_(d in bb(N)) p_d(f)_S(x), $
因而齐次分量完全决定原多项式律。若所有高于 $n$ 的分量均为零，则称次数不超过 $n$；次数不超过 $q$ 与次数不超过 $p$ 的两个律复合后，次数不超过 $p q$。

#theorem[齐次分解定理][若 $M$ 是有限生成 $R$-模，则每个多项式律只有有限多个非零齐次分量，因而具有有限次数上界，并且
$ ⨁_(d in bb(N)) cal(H)_d(M,N) ≃_R cal(P)_R(M,N). $
]

#proof[在 $S[X]$ 中比较系数即可得到正交幂等性及逐点分解。有限生成性将局部有限性提升为全局有限支撑，从而直和映射为双射。]

有限生成条件不能删去：在非平凡交换半环上，有限支撑序列模上的律
$ (s_n) ↦ sum_n s_n^(n+1) ⊗ 1 $
具有无穷多个非零齐次分量，因而没有有限次数上界。

若 $A$ 为含幺结合 $R$-代数，则各标量扩张 $S ⊗_R A$ 上的乘法逐点赋予 $cal(P)_R(M,A)$ 半环结构；常量律给出乘法单位，并通过 $R -> A$ 给出 $R$-代数结构。当 $A$ 交换时所得半环交换，当 $R$ 为交换环时得到环结构。底层取值与预复合都是 $R$-代数同态。两个次数分别为 $d_1,d_2$ 的齐次律之积是 $d_1+d_2$ 次齐次律，$d$ 次齐次律的 $k$ 次幂是 $d k$ 次齐次律，故各 $cal(H)_d(M,A)$ 组成一个 $bb(N)$-分次幺半群。

给定交换 $R$-代数 $A$，利用
$ S ⊗_A (A ⊗_R M) ≃ S ⊗_R M $
及其对 $N$ 的对应同构，可把 $f$ 沿 $R -> A$ 延拓为 $A$-多项式律
$ f_A : A ⊗_R M -> A ⊗_R N. $

#theorem[基变换与忠实平坦下降][映射 $f ↦ f_A$ 是 $R$-线性的，并与复合、常量律、齐次分量及次数上界相容；在代数值情形，它还是 $R$-代数同态并保持乘法律。若 $n ↦ 1 ⊗_R n$ 在 $N$ 上为单射，则基变换为单射；特别地，忠实平坦的交换 $R$-代数给出多项式律相等性的下降。]

#proof[在每个交换 $A$-代数 $S$ 上以张量取消同构共轭 $f_S$，各项相容性由自然性得到。注入性可通过比较通用系数证明，而忠实平坦性保证 $n ↦ 1 ⊗_R n$ 为单射。]

例如，沿 $bb(Z) -> bb(Q)$ 的基变换在整数值多项式律上是单射，尽管 $bb(Q)$ 并非忠实平坦；沿 $bb(Z) -> bb(Z)[X]$ 的基变换同样为单射。相反，沿 $bb(Z) -> bb(Z)/2bb(Z)$ 的基变换不是单射，因为恒等律的 $2$ 倍非零而模 $2$ 后为零。

设 $M$ 具有以有限指标集 $iota$ 标记的基 $(b_i)$。对每个交换 $R$-代数 $S$，标量扩张后的坐标形式 $u_i$ 是 $S$-线性的，并给出唯一分解
$ x = sum_(i in iota) u_i(x) ⊗_R b_i. $
有限支撑的多重指标系数表 $k ↦ c_k$ 合成多项式律
$ f_S(x) = sum_k (product_(i in iota) u_i(x)^(k_i)) ⊗_R c_k. $

#theorem[有限自由模上的 Roby 同构][取系数与上述合成互为逆运算，因而
$ cal(P)_R(M,N) ≃_R R[x_i | i in iota] ⊗_R N. $
标量值情形给出 $R$-代数同构
$ cal(P)_R(M,R) ≃_R R[x_i | i in iota], $
且 $cal(H)_d(M,R)$ 对应于 $d$ 次齐次多元多项式。]

#proof[标量扩张后的坐标分解使取系数与合成互为逆运算；再以单项式基识别多重指标表与多元多项式环张量 $N$，即得所述同构。]

若 $R$ 是无限整环，则有限自由模上标量值多项式律由其底层映射唯一确定。若 $K$ 是有限域且 $q=abs(K)$，则 $q$ 次幂律与恒等律在 $K$ 上具有相同的底层映射，但二者是不同的多项式律，故底层映射在有限域上并非单射。

== 形式幂级数的结构与变换

设 $R$ 为交换环，$f=sum_(n>=0)a_n X^n$，并以 $lr([X^n])f=a_n$ 记系数。系数提取、变量伸缩与逐项环同态给出基本运算。

#definition[系数变换][对 $f=sum a_n X^n$ 与 $g=sum b_n X^n$，定义 Hadamard 积 $f dot.o g=sum_(n>=0)a_n b_n X^n$；对 $m>=1$ 及 $0<=r<m$，定义 $m$-分截 $S_(m,r)f=sum_(n>=0)a_(m n+r)X^n$。]

对 $m>=1$，分截给出唯一分解 $f=sum_(r=0)^(m-1)X^r(S_(m,r)f)(X^m)$，收缩算子在展开级数上为逆。在域上，Hadamard 积保持有理性与常系数线性递推。奇偶投影给出 $f=f_e+f_o$；若 $f(0)$ 为单位，令 $Q(f)=f_o f_e^(-1)$，则有正切加法公式 $Q(f g)=(Q(f)+Q(g))(1+Q(f)Q(g))^(-1)$。零常数项的标量代入给出代数自同态，线性项为单位时给出自同构。以 $J$ 表示 Jacobson 根，常数项映射还刻画根、局部性与 clean 性；交换情形有 $J(R⟦X⟧)=J(R)+X R⟦X⟧$。

若 $phi(0)=u$ 为单位，Newton 步 $N_phi(g)=g+g(1-phi g)$ 满足 $1-phi N_phi(g)=(1-phi g)^2$。从常数级数 $u^(-1)$ 出发，第 $k$ 次迭代在次数小于 $2^k$ 的范围内给出逆级数；截断迭代由此给出形式除法。当 $k$ 在 $R$ 中可逆时，常数项为 $1$ 的级数具有唯一的、常数项为 $1$ 的形式 $k$ 次根。若 $H_n(f)$ 为由 $f$ 的系数组成的下 Hessenberg 矩阵，则对 $n>=1$ 有 $op("det")H_n(f)=(-1)^(n-1)n\,lr([X^n])op("log")f$。

广义连分数由有限尾递归定义。当各部分分母的常数项为单位、部分分子的常数项为零时，收敛子逐系数稳定，极限满足尾方程并由尾序列唯一确定。连续式 $N_m,D_m$ 满足 Euler–Wallis 恒等式 $N_(m+1)D_m-N_m D_(m+1)=(-1)^m product_(k=0)^m b_k$。偶收缩把 S-分式化为 J-分式，$xi$-二项变换平移其对角参数；普通 Hankel 行列式在正二项变换下不变，并可由 Han 公式计算。

$bb(N)$-有理级数由 $0$ 与 $X$ 经加法、乘法及星运算 $h arrow.r (1-h)^(-1)$ 生成，其中 $h(0)=0$。这类级数的系数均非负，具有常数项为 $1$ 的有理分母，并包含正权线性集合的生成函数。

在交换二项环中，以 $M(r,n)$ 表示多重二项系数，并以 $(1-X)^(-r)=sum_(n>=0)M(r,n)X^n$ 定义形式幂。

#theorem[欧拉乘积的唯一分解][对序列 $b:bb(N)->R$，$b_0=0$，令 $E_b(X)=product_(j>=1)(1-X^j)^(-b_j)$。则每个满足 $f(0)=1$ 的 $f in R⟦X⟧$ 都唯一地写成 $f=E_b$。]

#proof[第 $d$ 个系数只依赖 $j<=d$ 的有限截断，并按 $d$ 的分拆展开为多重二项系数之积；逐次比较最低未决系数即可唯一恢复 $b_d$。]

若 $F$ 是有限维子空间的递增过滤，则它与 $n$ 元多项式代数的张量过滤具有 Hilbert 级数 $H_(F,n)(X)=(1-X)^(-n)H_F(X)$。MacMahon 的非负指数消去算子逐系数保留非负指数，其系数计数相应的非负整数解；带 $psi$ 扭曲的 plethystic 指数与对数互逆，并把加法变为乘法。

设 $k subset K$ 为域扩张，记 $D$ 为形式导数。若各阶导数 $D^n f$ 在 $k(X)$ 上张成有限维空间，则称 $f$ 在 $k$ 上 D-有限；这等价于满足一个非平凡的多项式系数线性微分方程。

#theorem[代数级数的 D-有限性][在任意特征下，$K((X))$ 中每个在 $k(X)$ 上代数的元，以及 $K⟦X⟧$ 中每个在 $k[X]$ 上代数的元，均在 $k$ 上 D-有限。]

#proof[特征零时，代数元生成的有限扩张在形式求导下稳定，故其导数均落在有限维空间内。正特征 $p$ 时有 $D^p=0$，因而任意 Laurent 级数的各阶导数至多张成一个 $p$ 维空间。]

D-有限级数对加法与求导封闭；在特征零下，对代数零常数项级数的代入以及二幂步长的等差抽取仍保持 D-有限性。二元有理级数的 Borel–Laplace 像仍为 D-有限，而整数 D-有限级数的模 $2$ 子词复杂度为 $o(2^n)$。在 $bb(Q)$-代数上，形式多对数满足 $theta("Li"_s)="Li"_(s-1)$，Bernoulli 二阶差分则给出 $e^W-2+e^(-W)$ 的 Laurent 逆。

令 $p$ 为素数，$bb(Z)_(p)$ 为分母与 $p$ 互素的有理数环。Dieudonné–Dwork 判据断言，$op("exp")(sum_(n>=1)a_n X^n/n)$ 属于 $bb(Z)_(p)⟦X⟧$，当且仅当 $a_n in bb(Z)_(p)$ 且 $a_(n p)-a_n in p bb(Z)_(p)$。同一 Frobenius 同余刻画方程 $y'=f y$ 的零 $p$-曲率。指数特征 $p$ 的完美环上，每个级数具有唯一的 $p$ 分量 Frobenius 分解，相应基变换在加法群上同构于 $p$ 个副本。

复幂级数在收敛圆盘上的求值保持代数运算，逐项求导与形式导数一致；Taylor 提取及形式与解析线性微分方程之间也相互对应。有理复级数可在收敛圆上除有限多个点外解析延拓，因而没有自然边界。特征零时，若 $f$ 在 $K(X)$ 上代数且 $f(X^d)=a f+b$，其中 $d>=2$、$a,b in K(X)$、$a!=0$，则 $f$ 是有理函数。

#example[Mahler 级数][令 $M(X)=sum_(k>=0)X^(2^k)$。它在单位圆盘内满足 $M(z)=z+M(z^2)$，收敛半径为 $1$，且单位圆是自然边界；故它不是有理级数，并由 Nishioka 定理超越于 $bb(C)[X]$。]

== 形式幂级数的结构、展开与刚性

#definition[形式幂级数与有理性][
设 $R$ 为半环。$R⟦X⟧$ 的元素由系数序列 $(f_n)_(n>=0)$ 唯一确定。若 $f_0=0$，称 $f$ 为真级数，删去常数项所得为真部。对真级数定义拟逆 $Q(f)=sum_(k=0)^infinity f^k$；每个次数的系数只含有限项，且 $1+f Q(f)=Q(f)$。方程组的解均真时称为真解。若 $f$ 的真部是线性（或一般）真代数方程组真解的第一分量，则分别称 $f$ 为 $R$-有理级数（或 $R$-代数级数）。
]

#proposition[系数、商与基数][
系数对应 $R⟦X⟧ tilde.eq (bb(N)->R)$ 在交换情形下是线性同构。对交换环及 $s in bb(N)$，截断给出
$ R⟦X⟧/(X^s) tilde.eq R^s. $
而且
$ op("card")(R⟦X⟧)=op("card")(R)^(aleph_0), quad op("card")(R⟦X⟧/(X^s))=op("card")(R)^s. $
当 $s=0$ 时商只有一个元素；若 $R$ 无限且 $s>0$，则该商与 $R$ 等势，连续统基数也保持不变。
]
#proof[
截断的核为 $(X^s)$，任意长度 $s$ 的系数序列均由次数小于 $s$ 的多项式实现；基数结论随即由系数序列的双射得到。
]

#theorem[Salomaa–Soittola 刻画与有理性下降][
任意半环上，每个真代数方程组有唯一真解；$R$-有理级数构成包含 $R[X]$ 且对真级数的拟逆封闭的最小子半环。在域上，由有理函数展开所得的有理性沿域同态 $phi:K->L$ 不变。整数系数级数若在 $bb(Q)$ 上有理，则在 $bb(Z)$ 上已有理，且模任意素数 $p$ 的约化在 $bb(F)_p$ 上有理。
]
#proof[
Arden 恒等式给出拟逆闭包刻画；下降则比较移位 Hankel 型线性映射的稳定化与左可逆性，清分母后即得模约化。
]

给定含幺结合半环 $R$ 及其自同态 $sigma$，斜形式幂级数 $R⟦X;sigma⟧$ 以左系数序列表示，其乘法为
$ (f g)_n=sum_(i+j=n) f_i sigma^i(g_j), $
故 $X C(r)=C(sigma(r))X$。常系数嵌入记为 $C$；与 $sigma$ 相容的系数同态逐项诱导同态，恒等自同态时回到普通形式幂级数。

#theorem[斜形式幂级数的单位与根性][
设 $R$ 为结合幺环，$sigma$ 无需单射或满射。级数 $f$ 为双侧单位当且仅当 $f_0$ 为双侧单位；记 $J$ 为 Jacobson 根，则 $f in J(R⟦X;sigma⟧)$ 当且仅当 $f_0 in J(R)$，且 $R⟦X;sigma⟧$ 为局部环当且仅当 $R$ 为局部环。由 $X^n$ 生成的双边理想恰由低 $n$ 次系数全零的级数组成，并在 $n>=1$ 时包含于 Jacobson 根。若幂等元 $p$ 的常数项属于 $R$ 的中心且被 $sigma$ 固定，则 $p=C(p_0)$。
]
#proof[
常系数为单位时，扭曲的系数递推给出右逆；常系数为双侧单位时，同一递推也给出左逆。根性的反射由常数项同态及上述理想刻画得到，幂等情形逐次数比较系数即可。
]

在交换环中，若 $2$ 可逆且 $f_0=1$，则递推
$ c_0=1, quad c_(n+1)=2^(-1)lr((f_(n+1)-sum_(i=1)^n c_i c_(n+1-i))) $
给出唯一常数项为 $1$ 的平方根。一般地，常数项同为 $c$ 的两个平方根在 $2c$ 为单位时相等。以 $D$ 表示形式导数，由 $g^2=f$ 得 $2f D(g)=g D(f)$；若 $P H^2+Q H+T=0$，则
$ P(Q^2-4P T)D(H)+lr(((Q^2-2P T)D(P)-P Q D(Q)+2P^2D(T)))H=2P T D(Q)-Q D(P T). $
平方根还与系数同态、把 $X$ 换成 $a X$ 以及单位求逆相容。

对族 $(f_i)_(i in I)$，若对每个 $n$ 仅有有限多个因子在不超过 $n$ 次处有非零系数，则称其余有限高阶消失；此时第 $n$ 个系数由包含这些因子的任一有限子乘积稳定下来。在超度量赋范交换环中，若 $norm(1)=1$、各 $f_i$ 常数项为零且 $norm([X^k]f_i)<=c^k$，则
$ norm([X^k]product_(i in I)(1+f_i))<=c^k. $
在完备超度量赋范域上，相应多项式因子的形式乘积可在 $norm(z)c<1$ 处求值，并等于无条件收敛的解析乘积；一致界还给出有限子乘积的一致收敛。

系数移位诱导代数同态 $R⟦X⟧->op("End")_R(R[X])$，求值配对给出线性同构 $R⟦X⟧ tilde.eq op("Hom")_R(R[X],R)$，形式导数则对应与乘以 $X$ 的换位子。在交换 $bb(Q)$-代数上，可逆级数 $g$ 与 delta 级数 $f$ 决定 Sheffer 序列，其生成函数刻画为
$ g^(-1)(f^(-1)(t))op("exp")(y f^(-1)(t))=sum_(n=0)^infinity s_n(y)t^n/n!. $
由此得到唯一性、降阶公式、Roman 递推及传递公式。若 $f=X u$ 且 $u$ 为单位，则形式 Lagrange 反演给出
$ n[X^n](f^(-1))^k=k[X^(n-k)]u^(-n) quad (1<=k<=n). $

对交换环，单位型 Stieltjes 分数为
$ cal(U)(d)=frac(1,1-frac(d_0X,1-frac(d_1X,1-frac(d_2X,1-…)))), $
一般分数 $cal(S)(c)$ 以 $c_0$ 为分子、以 $c_1,c_2,…$ 为尾部系数。尾移递推唯一确定该级数；三项递推定义的分子、分母连续式满足
$ P_(m+1)Q_m-P_m Q_(m+1)=-product_(k=0)^m d_k X^(m+1), $
并给出阶为 $m+1$ 的 Padé 逼近。

#theorem[Stieltjes–Hankel 乘积公式与重建][
对 $G in R⟦X⟧$ 令 $h_(n,s)(G)=op("det")(([X^(s+i+j)]G)_(0<=i,j<n))$。若 $G=cal(S)(c)$，则
$ h_(n,0)(G)=c_0^n product_(j=1)^(n-1)(c_(2j-1)c_(2j))^(n-j). $
设 $F$ 为域，$H_n=h_(n,0)(G)$、$K_n=h_(n,1)(G)$，且 $H_0=K_0=1$、$H_n K_n!=0$。则系数由
$ c_k=cases(H_1 & "若" k=0, frac(H_n K_(n+1),H_(n+1)K_n) & "若" k=2n+1, frac(H_(n+1)K_(n-1),H_n K_n) & "若" k=2n>=2) $
恢复，并且 $G=cal(S)(c)$。在整环上，若两个级数的普通及一移位 Hankel 行列式处处相等且非零，则二者相等。
]
#proof[
连续式行列式恒等式给出 Padé 逼近，Hankel 行列式再由正交多项式前缀分解。相邻行列式之商恢复连续分数系数，矩泛函的唯一性给出级数相等。
]

#theorem[Szegő 自然边界定理][
设 $f in bb(C)⟦X⟧$ 的系数只取有限多个值。则要么单位圆周是自然边界，要么存在正整数 $m$ 与多项式 $P in bb(C)[X]$，使 $(1-X^m)f=P$；后一情形恰为系数最终周期。若 $f$ 不最终为零，则收敛半径为 $1$，且周期情形在 $norm(z)<1$ 内满足
$ f(z)=frac(P(z),1-z^m). $
特别，若单位圆周上某点允许解析延拓，则系数最终周期。
]
#proof[
有限值条件与单位圆周上的解析延拓迫使系数最终周期，而周期序列与 $(1-X^m)f=P$ 等价。不能周期化时，单位圆周上任何点均阻止延拓，故其为自然边界。
]

展开自同态把 $X$ 换成 $X^d$ 且 $d>=2$ 时，Laurent 级数或有理函数的不动点只有常数；Mahler 稀疏级数 $sum_(k=0)^infinity X^(2^k)$ 在 $bb(Q)$ 上非有理，其证明用到模 $2$ 约化与互素二次障碍。恒取 $c_k=1$ 的 Stieltjes 分数 $g$ 满足 $X g^2-g+1=0$，且其普通 Hankel 行列式全为 $1$。在 $bb(Z) times bb(Z)$ 上取坐标交换自同态时，$X C(1,0)!=C(1,0)X$，并出现非常数幂等元 $C(1,0)+C(1,0)X$。在交换 $bb(Q)$-代数上，形式多对数 $op("Li")_k(X)=sum_(n=1)^infinity n^(-k)X^n$ 满足 $X D(op("Li")_k)=op("Li")_(k-1)$，代入 $1-e^(-X)$ 后给出多 Bernoulli 数。

== Lauricella 超几何级数与斜广义幂级数

#definition[Lauricella D 型级数][设 $K$ 为域，$sigma$ 为有限指标集，$a,c in K$，$b:sigma -> K$。有限支撑映射 $n:sigma -> bb(N)_0$ 称为多重指标，其总次数为 $abs(n)=sum_(k in sigma)n_k$。对 $r in K$ 与 $m in bb(N)_0$，令 $(r)_m=product_(j=0)^(m-1)(r+j)$，并令 $x^n=product_(k in sigma)x_k^(n_k)$。定义
$ F_D(a;b;c;x)=sum_n frac((a)_(abs(n)) product_(k in sigma)(b_k)_(n_k), (c)_(abs(n)) product_(k in sigma)(1)_(n_k)) x^n. $
这给出以 $sigma$ 为指标的形式幂级数。]

#theorem[系数递推][设 $A_n$ 为第 $n$ 个系数，$l in sigma$，并以 $e_l$ 表示第 $l$ 个坐标单位。若 $n_l+1 != 0$、$c+abs(n) != 0$ 且 $(c)_(abs(n)) != 0$，则
$ (n_l+1)(c+abs(n))A_(n+e_l)=(b_l+n_l)(a+abs(n))A_n. $]

在特征零且 $-c$ 不是非负整数时，所有系数的分母均非零，故递推对任意多重指标和坐标无条件成立。常数项为 $1$。只有一个指标时，该级数与 Gauss 超几何级数一致；有两个指标时，其一次系数给出 Appell $F_1$ 的相应公式。

在预序集中，子集称为阿廷的，如果其中不存在无限严格下降链；称为窄的，如果其中每个反链都有限。部分良序恰好指同时具有这两种性质。在偏序集中，这又等价于每个非空子集都有极小元且极小元只有有限多个。

#definition[斜广义幂级数][设 $R$ 为含幺半环，$S$ 为偏序幺半群，且 $omega$ 是从 $S$ 到 $R$ 的含幺半环自同态所成幺半群的同态。系数映射 $f:S -> R$ 称为斜广义幂级数，如果其支集
$ lr(\{ s in S | f(s) != 0 \}) $
部分良序。所有这样的映射构成 $R[[S,omega,<=]]$。]

再假设 $S$ 的左、右乘法均严格单调。此时两个部分良序子集的集合乘积仍部分良序，而且每个乘法反斜对角线有限。因此可定义扭曲卷积
$ (f g)(s)=sum_((u,v) in "Ant"(s)) f(u)omega_u(g(v)), quad "Ant"(s)=lr(\{ (u,v) in S times S | u v=s \}). $
该乘法使 $R[[S,omega,<=]]$ 成为结合含幺半环；当 $R$ 为环时，它成为环。记 $C(r)$ 为常数级数，$X_s$ 为在 $s$ 处系数为 $1$ 的单项式级数，则基本换位律为
$ X_s C(r)=C(omega_s(r))X_s. $

称自同态 $phi$ 是相容的，如果对所有 $a,b$ 都有 $a b=0 <=> a phi(b)=0$。对含幺环，相容自同态必为单射并固定每个幂等元；若 Jacobson 根幂零，则它保持该根。相容自同构的逆及所有整数次幂仍相容。斜幺半群代数自然嵌入斜广义幂级数；在严格全序情形，斜广义幂级数与斜 Malcev–Neumann 级数典范同构。无扭曲时，相应的 Hahn 级数、Laurent 级数和通常幂级数分别给出经典特化。

对任意环自同构 $alpha$，以整数加法群为指数并令 $omega_n=alpha^n$，得到斜 Laurent 级数环 $R[[x,x^{-1};alpha]]$。其中 $X$ 是双侧单位，并满足
$ X C(r)=C(alpha(r))X. $
写 $f=sum_(n in bb(Z))a_n X^n$。其整数支撑有下界；定义最低阶 $nu(f)$ 为非零级数中最小非零次数，并约定 $nu(0)=0$。若 $nu(f)=m$、$nu(g)=n$，则乘积的 $m+n$ 次系数为 $a_m alpha^m(b_n)$。当 $R$ 无非零零因子时，最低阶可加。若 $h$ 的所有非正次数系数均为零，则形式几何级数满足
$ (1-h)sum_(k=0)^infinity h^k=sum_(k=0)^infinity h^k(1-h)=1. $
特别地，在整环上，非零斜 Laurent 级数是单位当且仅当其首项系数是双侧单位。

#theorem[斜 Laurent 级数的除环结构][设 $D$ 为除环，$alpha$ 为 $D$ 的环自同构，则 $D[[x,x^{-1};alpha]]$ 是除环。]

#proof[最低阶的可加性保证非零级数的首项乘积不为零。若 $m=nu(f)$，用 $X^{-m}$ 消去最低次项，再以首项系数的逆归一化，所得余项只有正次数。几何级数公式遂给出双侧逆，故每个非零元均可逆。]

#theorem[斜 Laurent 级数的中心][设 $R$ 为交换整环，$alpha$ 为其自同构，并写 $f=sum_(n in bb(Z))a_n X^n$。则 $f$ 属于 $R[[x,x^{-1};alpha]]$ 的中心，当且仅当对所有 $n$ 都有 $alpha(a_n)=a_n$，并且每当 $a_n != 0$ 时，$alpha^n$ 是恒等自同构。]

取 $R=bb(C)$，$alpha$ 为复共轭，所得环是非交换除环；其中心恰由系数均为实数且仅在偶数整数次数处有非零项的级数组成。

== Frobenius 型环、Rees 代数与实谱

设 $R$ 为结合环。对 $S subset.eq R$，令
$ "Ann"_l(S)=lr(\{x in R | forall s in S, x s=0\}), quad "Ann"_r(S)=lr(\{x in R | forall s in S, s x=0\}) $
二者构成子集与单侧理想之间的反调 Galois 联络，交换时二者重合。正则左模或右模为内射模的环分别称为左自内射环或右自内射环；左右自内射且左右 Artin 的环称为拟 Frobenius 环。

#theorem[自内射与拟 Frobenius 判别][
若 $R$ 为左 Noether 环，则 $R$ 左自内射当且仅当每个主右理想均满足
$ "Ann"_r("Ann"_l(a R))=a R $
且对任意左理想 $I_1,I_2$ 有
$ "Ann"_r(I_1 inter I_2)="Ann"_r(I_1)+"Ann"_r(I_2) $
若 $R$ 左 Artin 且左自内射，则 $R$ 为拟 Frobenius 环。拟 Frobenius 环的左右零化子给出左右理想格的反序同构，其左模投射当且仅当内射；有限长度模之间的非退化双线性配对也诱导子模格的反序同构。
]
#proof[
第一个等价由 Baer 判据及 Ikeda–Nakayama 的延拓论证得到。左 Artin 情形下，将单位分解为原始正交幂等元，并比较不可分解投射模的单模基座，再应用 Eilenberg–Nakayama 对称性。拟 Frobenius 环是 Noether 环，故 Bass–Papp 定理保证内射模直和仍内射；Zorn 引理进一步把内射模分解为投射—内射直和项。正交对偶则由有限长度归纳得到。
]

Bass–Papp 定理说明，任意内射左模的直和仍内射当且仅当 $R$ 为左 Noether 环。主左理想所成集合有限且按包含全序的环称为左链环；左右链条件同时成立时称为链环，而链环必为拟 Frobenius 环。

对有限环，圆值加性特征标 $chi$ 称为生成特征标，若映射 $a arrow.r (x arrow.r chi(a x))$ 是 $R$ 到全部圆值加性特征标的双射。具有生成特征标的有限环称为有限 Frobenius 环；这一概念不要求交换性。生成特征标满足正交关系
$ sum_(x in R) chi(a x)=cases(op("card")(R) & a=0, 0 & a != 0) $
非零剩余类环、有限域以及有限 Frobenius 环上的矩阵环均为其例。

以下设 $R$ 为交换环，$I$ 为理想。Rees 代数定义为
$ cal(R)(I)=lr(\{f in R lr([T]) | forall n in bb(N), "coeff"_n(f) in I^n\}) $
其 $n$ 次齐次部分由 $I^n T^n$ 组成。扩张 Rees 代数
$ cal(E)(I)=R lr([I T,T^{-1}]) subset.eq R lr([T,T^{-1}]) $
具有内部 $bb(Z)$ 分次，负次数部分为整个 $R$。对理想族 $(L_i)_i$，多分级 Rees 代数要求多重指数为 $nu$ 的系数属于 $product_i L_i^(nu_i)$。多中心扩张则由形如 $x/a^nu$ 的代表元构成，并使各中心元成为非零因子、相应理想包含于其生成的主理想。

模 $J$ 的纤维锥定义为 $cal(F)(I,J)=cal(R)(I)/(J cal(R)(I))$；局部环中取极大理想即得特殊纤维环，其 Krull 维数称为 $I$ 的解析展度。一次齐次映射 $I arrow.r cal(R)(I)$ 诱导满射
$ op("Sym")_R(I) arrow.r.twohead cal(R)(I) $
其核称为 Rees 挠理想；该映射为单射时，称 $I$ 为线性型理想。

#theorem[Rees 代数的退化、约化与稳定性][
记 $u=T^{-1}$，则有
$ cal(E)(I)/(u) tilde.eq op("gr")_I(R), quad cal(R)(I)/(I cal(R)(I)) tilde.eq op("gr")_I(R), quad cal(E)(I)/(u-1) tilde.eq R $
若 $I$ 有限生成且 $K subset.eq I$，则 $cal(R)(I)$ 是 $cal(R)(K)$ 上的有限模当且仅当 $K$ 是 $I$ 的约化；此时各纤维锥的 Krull 维数相同，特别地，局部环中 $K$ 与 $I$ 的解析展度相等。若 $R$ 为 Noether 环，则序列 $op("Ass")_R(R/I^t)$ 从某项起稳定。
]
#proof[
三个商环的同构由 Laurent 分次及常数项映射直接给出。约化与模有限性的等价来自有限生成和整依赖，并经纤维锥之间的有限同态推出维数不变。伴随素数的稳定性利用短正合列
$ 0 arrow.r I^n/I^(n+1) arrow.r R/I^(n+1) arrow.r R/I^n arrow.r 0 $
以及伴随分次环的 Noether 性和有限多个伴随素数。
]

线性型可由生成族的核是否由一次齐次线性关系生成来刻画，并在平坦扩张下上升、忠实平坦扩张下下降且可局部检验；零理想、正则主理想及长度至二的正则序列均为线性型。引入变形变量再消去可得到 Rees 定义理想及其 Gröbner 基。Jacobian 对偶模去基环极大理想后唯一，Taylor 矩阵给出单项式合冲；对图的边理想，Rees 定义理想的收缩为环面理想，偶闭道与相邻边分别给出二项式关系和线性关系。

#definition[实谱][
交换环 $R$ 的实谱 $op("Sper")(R)$ 是所有素锥 $alpha subset.eq R$ 的集合；这里 $alpha$ 是包含 $1$ 且对加法、乘法封闭的子集，满足 $alpha union (-alpha)=R$，并且 $alpha inter (-alpha)$ 为素理想。支撑映射
$ op("supp")(alpha)=alpha inter (-alpha) $
取值于 $op("Spec")(R)$。Harrison 拓扑由严格正性开集
$ cal(P)(f)=lr(\{alpha in op("Sper")(R) | -f in.not alpha\}) $
生成。
]

实谱非空当且仅当 $R$ 半实；所有支撑的交给出零理想的实根式，故 $R$ 形式实当且仅当该交为零。支撑映射连续，Harrison 拓扑中的特化关系恰为素锥包含关系，因此实谱是 $T_0$ 空间；环同态还以反变方式诱导实谱之间的连续映射。

== 正则序列与正则局部环

#definition[正则序列、拟正则序列与正则局部环][设 $R$ 为交换环，$M$ 为 $R$-模，$r=(r_1,dots,r_n)$，并令 $I=(r_1,dots,r_n)$。若每个 $r_i$ 在 $M/(r_1,dots,r_(i-1))M$ 上的乘法为单射，则称 $r$ 弱 $M$-正则；再要求 $I M != M$，称 $M$-正则。若每个次数 $d$ 的有限支集齐次关系 $sum_(abs(alpha)=d) r^alpha m_alpha=0$ 都推出所有 $m_alpha in I M$，则称弱 $M$-拟正则；再加 $I M != M$ 即为 $M$-拟正则，其中 $r^alpha=product_i r_i^(alpha_i)$。诺特局部环 $(R,frak(m))$ 称为正则局部环，若 $op("dim")_(R / frak(m))(frak(m)/frak(m)^2)=op("dim") R$。]

对 $I=(r)$，把 $T_i$ 送到 $[r_i]_1$ 的典范同态 $(R/I)[T_1,dots,T_n] -> op("gr")_I(R)$ 总为满射；它为同构当且仅当 $r$ 弱 $R$-拟正则。此时 $I/I^2$ 以各 $[r_i]_1$ 为基，且 $R$ 沿 $I$ 正规平坦。弱正则序列必弱拟正则；若 $r'$ 后接 $b$ 所得序列弱 $M$-正则，则对任意 $j,k$，$b^j$ 在 $M/(r')^k M$ 上的乘法为单射。非空弱拟正则序列还满足 $(I^(k+1):I)=I^k$，相应模形式为 $lr(\{m in M | I m subset.eq I^(k+1)M\})=I^k M$。

#lemma[约化与同调消灭][若 $0->A->B->C->0$ 短正合且 $r$ 弱 $C$-正则，则模 $I$ 后的列仍短正合；两端均弱正则时，中间项也弱正则。若链复形在所有正次数正合，且 $r$ 在每个链项及零次同调上弱正则，则约化复形仍在正次数正合。若 $F$ 平坦，且 $r$ 同时弱 $F$-正则和弱 $M$-正则，则对 $i>=1$ 有 $op("Tor")_i^R(F/I F,M)=0$。]
#proof[逐项约化短正合列并归纳；平坦性使乘法短正合列在张量 $M$ 后保持正合，连接同态遂给出所求消灭。]

乘积槽位引理断言，在序列的任一位置，$a b$ 弱 $M$-正则当且仅当分别换成 $a$、$b$ 的两个序列均弱 $M$-正则。逐项取正幂不改变弱正则性或正则性，单位对角下三角剪切不改变弱正则性。正次数齐次序列在有下界的分次模上可任意置换。一般次序仍重要：$bb(Z)[X_0,X_1,X_2]$ 中的 $(X_0-1,X_0X_1,X_0X_2)$ 正则，但有置换甚至不弱正则。

若正则局部环间的局部同态 $f:R->S$ 诱导的剩余域映射为满射，且 $frak(m)_R/frak(m)_R^2->frak(m)_S/frak(m)_S^2$ 为单射，则 $f$ 为单射；光滑代数在有理点处也有相应的单射判别。

#theorem[余切无关族与正则商][设 $(R,frak(m))$ 为正则局部环，$x_1,dots,x_r in frak(m)$ 在 $frak(m)/frak(m)^2$ 中的像对 $R/frak(m)$ 线性无关。则 $(x_1,dots,x_r)$ 为正则序列，$R/(x_1,dots,x_r)$ 为正则局部环，维数为 $op("dim")R-r$，且 $(x_1,dots,x_r)$ 为素理想。反之，$R/J$ 为正则局部环当且仅当 $J$ 由这样的有限余切无关族生成。]
#proof[先将族扩充为余切空间的一组基，再逐项取商并归纳；反向由正则商的极小表示给出。]

迭代可得：对正则局部环 $T$ 的任意真理想 $b$，存在由 $b$ 中余切无关元生成的理想 $I$，使 $T/I$ 正则且 $b$ 在商环中的像包含于极大理想平方。余长度至多二的理想则可由同时为参数系的正则序列生成。

#theorem[Cohen 结构定理][若局部环 $(R,frak(m))$ 对 $frak(m)$-进拓扑完备且 $frak(m)$ 有限生成，则存在正则局部环 $T$ 及满射局部同态 $pi:T->R$，使 $pi$ 的核包含于 $frak(m)_T^2$，且 $T$ 与 $R$ 的嵌入维数相同。特别地，每个阿廷局部环均为这种商。]
#proof[等特征情形构造系数域；混合特征情形沿平方零扩张提升 Cohen 子环，最后取极小正则表示。]

称有限生成模 $M$ 为有限 $k$ 次合冲，若它可出现在由有限生成射影模组成的 $k$ 步合冲列中。

#theorem[唯一分解与合冲判别][每个正则局部环都是唯一分解整环，故其高度一素理想均为主理想。若 $d=op("dim")R$，则每个 $R$-模有有限射影维数；有限生成模 $M$ 是有限 $k$ 次合冲当且仅当它满足环境 Serre 条件 $(S_k)$。特别地，有限 $d$ 次合冲模恰为自由模，极大 Cohen–Macaulay 模也恰为自由模。]
#proof[局部主理想的可逆性结合稳定自由基变换给出高度一素理想的主性。Auslander–Buchsbaum 公式再把深度、射影维数与 Serre 条件联系起来。]

#corollary[幂级数与 étale 局部化][若 $R$ 为正则局部环，则添加 $n$ 个形式变量所得幂级数环仍正则，维数为 $op("dim")R+n$，并且是唯一分解整环。若 $E$ 是诺特环 $R$ 上平坦、本质有限型且形式非分歧的代数，则对素理想 $M$ 有 $E_M$ 正则当且仅当 $R_(M inter R)$ 正则，且两者维数及 $M$ 与其收缩的高度相同；étale 代数是其特例。]
#proof[幂级数环的极大理想由原极大理想与各变量生成；形式非分歧控制极大理想的扩张，平坦性给出正则性的升降。]

若 $S$ 正则局部且 $f$ 非单位，则 $S/(f)$ 为 Cohen–Macaulay 局部环，其每个极小素理想商均为极大 Cohen–Macaulay 模。Cohen–Macaulay 诺特局部环的素理想 $p$ 满足 $op("ht")p+op("dim")(R/p)=op("dim")R$。若 $B$ 为维数至多一的正则局部环，$p,q$ 为素理想，$frak(r)$ 为 $p+q$ 上的极小素理想，则 $op("dim")(B/p)+op("dim")(B/q)<=op("dim")(B/frak(r))+op("dim")B$。素谱奇异轨迹沿特殊化向上稳定；诺特环正则当且仅当其素谱与极大谱奇异轨迹均空。诺特环的整体维数是各极大局部化整体维数的上确界；正则环的整体维数等于 Krull 维数，而整闭诺特整环的奇异素理想高度至少为二。例如 $bb(Q)[X]$ 的整体维数为一，$bb(Z)/4bb(Z)$ 则非正则且整体维数无穷。

== 单位根、消失和与 Rota–Baxter 型代数

设 $A$ 为整环。乘法阶为 $n$ 的元素称为 $n$ 次本原单位根；记 $"Prim"_n(A)$ 为其全体，$Phi_n$ 为第 $n$ 个分圆多项式。令 $cal(P)(n)$ 为 $n$ 的素因子集，并令 $W(n)=sum_(p in cal(P)(n)) p bb(N)$。由单位根和非零整数系数组成的非空关系，若不含真非空消失子关系，称为极小消失和。

#theorem[分圆单位的素数幂判别][
设 $zeta$ 为整环 $A$ 的 $n$ 次本原单位根。若 $n=p^(k+1)$，其中 $p$ 为素数且 $k in bb(N)$，则
$ product_(eta in "Prim"_n(A)) (1-eta)=p dot.c 1_A, quad (zeta-1)^phi(n)=u dot.c p dot.c 1_A $
其中 $u in A^times$。若 $n$ 不是素数幂，则
$ product_(eta in "Prim"_n(A)) (1-eta)=1, quad 1-zeta^j in A^times quad (op("gcd")(j,n)=1). $
]

#proof[将 $Phi_n(X)$ 在 $X=1$ 处取值。素数幂情形由分圆多项式的显式分解及赋值比较得到；非素数幂时，互素指数对应的差因子均为单位，故乘积为 $1$。]

对有界于 $1$ 的赋值，有 $v(p dot.c 1_A)=v((zeta-1)^phi(n))$；非素数幂且互素指数时，超度量赋范域中 $norm(zeta^j-1)=1$。四次分圆环中 $zeta_4-1$ 的共轭积为 $2$ 且不是单位，而六次分圆环中 $zeta_6-1$ 的逆为 $-zeta_6$。同一计算还给出特征无关的加权部分分式、双极点恒等式及 Eisenstein–余切平方和。

#theorem[消失和的结构定理][
设 $R$ 为特征零整环，$n>0$，且 $zeta$ 为 $n$ 次本原单位根。对 $s>0$，存在指数 $e_i in bb(N)$（$0<=i<s$）使
$ sum_(i=0)^(s-1) zeta^(e_i)=0 $
当且仅当 $s in W(n)$。若 $u_i^n=1$（$1<=i<=s$）且 $sum_(i=1)^s u_i=0$，则仍有 $s in W(n)$。当 $n>1$ 时，最短正消失长度等于 $n$ 的最小素因子。若 $sum_i a_i eta_i=0$ 是长度为 $r$ 的极小消失和，并记 $P_r$ 为不超过 $r$ 的素数之积，则在分式域中
$ (eta_i / eta_0)^(P_r)=1. $
]

#proof[把关系写成整系数多项式在 $zeta$ 处的取值，并用 $Phi_n$ 的整除判据。必要性按素因子分解长度，充分性拼接素数项等比和；一般单位根按其阶归约。Mann 的阶界由逐素数约化及极小性得到。]

令
$ D(a,b)=op("det") mat(delim: "(", 1, 1, 1; a_0, a_1, a_2; b_0, b_1, b_2). $
在特征零整环中，若 $q_0,q_1,q_2$ 两两互素且 $a_j^(q_j)=b_j^(q_j)=1$，则 $D(a,b)=0$ 当且仅当出现六种退化情形：$a$ 或 $b$ 全为 $1$、$a=b$，或某两列均为 $(1,1,1)$。展开行列式并按互素阶分组即可；非互素阶 $q=(2,4,6)$ 与特征 $31$ 的例子表明两项假设均不可删。

对交换群 $G$，称 $G/G^r$ 为 $r$ 次幂类群。若 $H$ 为子群，$x^r=1$、$x^Delta in H$ 且 $op("gcd")(r,abs(Delta))=1$，则 $x in H$。局部除子表示把单位族写成局部单位与参数的整数幂；整数权重隔离一个参数且所得指数与 $r$ 互素时，该参数的幂类来自整体单位。从局部环或半局部环出发的满射环同态在单位幂类群上仍为满射，非局部情形一般不成立。

设 $R$ 为交换半环，$A$ 为不必含幺的结合 $R$-代数。$R$-线性映射 $P:A -> A$ 称为权 $w$ 的 Rota–Baxter 算子，若
$ P(x) P(y)=P(P(x) y+x P(y)+w dot.c (x y)). $
在环情形，其共轭 $tilde(P)=-w dot.c upright("id")_A-P$ 仍为同权算子。若 $M$ 为结合 $A$-双模，左、右作用记为 $l,r$，则相对算子 $T:M -> A$ 满足
$ T(m_1) T(m_2)=T(l(T(m_1),m_2)+r(m_1,T(m_2))). $
树形代数由双线性运算 $prec,succ$ 组成，并满足
$ (x prec y) prec z=x prec (y prec z+y succ z), quad (x succ y) prec z=x succ (y prec z), quad x succ (y succ z)=(x prec y+x succ y) succ z. $
三树形代数再加入第三种运算及相应恒等式。树形总乘法结合；在环情形，$x succ y-y prec x$ 诱导左预李结构，而对称树形结构与 Zinbiel 代数规范等价。

#theorem[Rota–Baxter 分裂与分解][
设 $P$ 为权 $w$ 的 Rota–Baxter 算子，令
$ x prec_P y=x P(y), quad x succ_P y=P(x) y, quad x bullet_w y=w dot.c (x y). $
则三种运算构成三树形代数，其总乘法结合，$P$ 是从总乘法代数到 $A$ 的代数同态，并在该代数上仍为权 $w$ 的 Rota–Baxter 算子。若 $T$ 为相对算子，则
$ m_1 prec_T m_2=r(m_1,T(m_2)), quad m_1 succ_T m_2=l(T(m_1),m_2) $
使 $M$ 成为树形代数，且 $T$ 保持总乘法。像 $op("im") P$ 总是子代数；在环情形，若 $w$ 为单位，则 $op("ker") P$ 也是子代数，且
$ A=op("im") P+op("im") tilde(P). $
幂等线性算子是权 $-1$ 的 Rota–Baxter 算子，当且仅当其像与核均对乘法封闭。
]

#proof[将 Rota–Baxter 恒等式代入各运算即可验证树形及三树形恒等式，总乘法的结合性随即成立。相对情形由双模结合律得到；分解使用 $-w dot.c x=P(x)+tilde(P)(x)$，核的乘法封闭则依赖 $w$ 的可逆性。幂等判据由像与核上的乘法展开直接得到。]

若 $2$ 为单位，仿射变换 $K=2 dot.c P+w dot.c upright("id")_A$ 给出 Rota–Baxter 算子与修正结合 Yang–Baxter 方程解之间的双射；可逆线性等价为 Rota–Baxter 算子，当且仅当其逆为同权加权导子。非平凡含幺环上的权 $0$ 算子不可能满射。Reynolds、Nijenhuis 与平均算子的恒等式均可在基上验证，并保持在树形代数同构下；交换代数上的权 $0$ 情形给出 Zinbiel 代数。

置换代数的运算结合且满足 $x star (y star z)=x star (z star y)$。交换三重结合代数再加入一个交换结合运算及交叉吸收律。其正规单项式为 $(H,T)$，其中 $H$ 是非空有限多重集，乘法为
$ (H_1,T_1) star (H_2,T_2)=(H_1,T_1+H_2+T_2), quad (H_1,T_1) bullet (H_2,T_2)=(H_1+H_2,T_1+T_2). $
有限支撑线性组合构成自由代数，并具有从生成元集合到任意交换三重结合代数的泛同态。子集单项式在注入生成元组上分离不同基元，单个生成元的二进幂也足以分离所有非空子集。

对不必含幺的结合代数 $A$ 及双模 $M$，令 $C^n(A,M)$ 为 $n$ 重 $R$-线性映射。其 Hochschild 面映射满足余单纯形恒等式，故交替和上边缘满足 $delta^(n+1) delta^n=0$；闭上链模去上边缘即为 $"HH"^n(A,M)$。

== Segre 坐标代数、单模与半单环

#definition[Segre 坐标代数][设 $R$ 为交换半环，$sigma,tau$ 为指标集，$P$ 为以 $x_i,y_j$ 为变元的多项式环。单项式的左、右总次数分别是其在两组变量上的指数和；二者相等时称为平衡。令
$ S=R[x_i y_j | i in sigma, j in tau], quad Phi:R[u_(i j)] -> S, quad Phi(u_(i j))=x_i y_j. $
保留平衡单项式的 $R$-线性投影记为 $rho$，由 $x_i y_j$ 生成的 $S$-理想记为 $f r a k a$。]

#theorem[Segre 理想定理][若 $R$ 为交换环，则对任意指标集，
$ op("ker") Phi=I_2=(u_(i_1 j_1)u_(i_2 j_2)-u_(i_1 j_2)u_(i_2 j_1) | i_1 != i_2, j_1 != j_2), $
故 $R[u_(i j)]/I_2 tilde.eq S$。若 $R$ 为整环，则 $I_2$ 为素理想。对交换半环，$Phi$ 的核是 Segre 指数映射的环面理想；两个单项式的像相等，当且仅当相应列联表的行、列边际相同。]

#proof[单项式的像只由其行、列边际决定。有限支撑的等边际列联表可由二阶交换逐步化到同一标准形，从而把一切关系归结为上述二阶二项式。]

投影 $rho$ 是到 $S$ 的收缩：多项式属于 $S$，当且仅当它被 $rho$ 固定，也当且仅当所有不平衡单项式的系数均为零；此外有 Reynolds 恒等式。代数 $S$ 对总次数及左、右次数分级均为齐次，其第 $n$ 个对角分量由一次分量的 $n$ 次幂生成。常数项映射给出 $S/f r a k a tilde.eq R$，故 $f r a k a$ 在域上极大、在整环上为素理想。指标集有限时 $S$ 有限生成；若 $R$ 为诺特环，则 $S$ 亦为诺特环。

设 $A$ 为环。模的基座是其全部简单子模之和；模称为 duo 模，若每个子模都在其自同态作用下不变。环 $A$ 称为正合代数，若每个单模均有非零自同态分解为经过某个投射模的复合；称为左 GV-环，若每个单左模或投射或内射。环称为半单环，若每个左模均为半单模。

#theorem[Quillen–Dixmier–Schur 定理][设 $K$ 为代数闭域，$A$ 为 $K$-代数，$M$ 为单左 $A$-模。若 $op("dim")_K A<abs(K)$，则典范映射
$ K -> op("End")_A(M) $
为双射，因而每个 $A$-线性自同态均为标量乘法。特别地，当 $K$ 不可数且 $op("dim")_K A<=aleph_0$ 时结论成立。]

#proof[由 Schur 引理，$op("End")_A(M)$ 是除环；在非零元处取值又把它线性嵌入 $M$。若除环中 $x$ 不是标量，则多项式在 $x$ 处的取值映射为单射，故族 $(x-c)^(-1)$（$c in K$）线性无关。维数界遂迫使该除环恰为 $K$。]

自同态的迭代核序列递增、像序列递减，并在相邻两项相等后稳定。基座对线性映射、直和与直积相容且为幂等算子；本质子模包含基座，在原子子模格中反之亦然。duo 模中的幂等自同态与所有自同态交换，半单 duo 模的简单子模等于其同型分量，而非平凡模的平方直积不是 duo 模。左 GV-环中，若单模到正则模无非零同态，则该单模内射；若正则模的基座为零，则环为左 V-环。

#theorem[半单环的刻画][在所考察的模宇宙中，对任意环 $A$，下列条件等价：$A$ 半单；每个左模投射；每个循环左模投射；每个左模内射；每个左理想内射；每个单左模投射；$A$ 为正合代数。若 $A$ 为左阿廷环，则还可加入“没有非零幂零双边理想”以及“同构于有限个单环的直积”。]

#proof[投射与内射的刻画分别归结为循环模和 Osofsky 定理，正合性则由简单模的投射性刻画。阿廷情形再由幂零理想的消失及单环直积分解得到。]

若每个 $a in A$ 均满足 $a=a b a$，则称 $A$ 为冯·诺依曼正则环。半单性等价于正则性加上左诺特性，也等价于正则性加上不存在无限两两正交的非零幂等元列。交换环正则，当且仅当每个理想幂等，也当且仅当每个单模内射或该环为左 GV-环。半单环的中心幂等元组成布尔代数，并通过 $e arrow.r R e R$ 与双边理想序同构；每个理想有补，相应商给出环的直积分解。简单、素与不可分解在半单环中等价，交换半单或正合代数不可分解当且仅当它是单环。代数闭域上的有限维交换半单代数同构于 $K^n$；其子代数仍半单，特征的限制映射满射，原始幂等元可由 Lagrange 投影逐层恢复。

结合代数称为可分的，若其包络代数中存在乘积为 $1$ 的中心幂等元；它称为几何半单，若对每个域扩张 $L/K$，张量积 $L times.o_K A$ 均半单。

#theorem[可分性与几何半单性][设 $A$ 为域 $K$ 上的有限维结合代数。则 $A$ 可分，当且仅当它几何半单，当且仅当其与 $K$ 的代数闭包作张量积后半单；若 $K$ 完美，这些条件又等价于 $A$ 半单。相对 Maschke 定理断言，可分 $R$-代数与半单 $R$-代数的张量积仍半单。]

#proof[可分幂等元沿基变换保持，并可由包络代数的收缩映射下降。完美性保证有限维半单代数在域扩张后仍半单；纯不可分扩张则给出反例。]

#example[边界与反例][令 $K=bb(F)_2(T)$，$L=K[X]/(X^2-T)$。纯不可分扩张 $L/K$ 满足 $L times.o_K L$ 不半单，因为 $alpha times.o 1-1 times.o alpha$ 是非零平方零元。另一方面，$bb(Z)/6bb(Z)$ 正则，$bb(Z)/4bb(Z)$ 不是左 GV-环，而 $bb(Q)^bb(N)$ 正则却非半单。]

== 单环的结构定理

本节允许环非结合且无幺；单环是非零且没有非零真双边理想的环。记 $R^2$ 为所有乘积生成的加法子群；形心 $C(R)$ 是满足 $phi(x y)=phi(x)y=x phi(y)$ 的加法自同态所成的环。

#theorem[乘积二分与形心定理][若 $R$ 为单环，则 $R^2=0$ 或 $R^2=R$，且 $C(R)$ 为域。若 $R$ 结合且乘法非零，则 $R$ 为素环；若乘法恒为零，则其加法群是素数阶循环群。]
#proof[乘积理想是双边理想，故简单性迫使它为 $0$ 或 $R$。形心自同态的核与像也都是理想，所以非零形心自同态双射；$R^2=R$ 时任意两个形心自同态在所有乘积上交换，零乘积分支则化为素数阶循环群的自同态环。非零乘法分支中，双边理想乘积为零必迫使其中一个为零，故 $R$ 为素环。]

设 $R$ 含幺，$e$ 为幂等元。角环为 $e R e$；把理想 $I$ 压缩为 $I inter e R e$，并把角环中的理想扩张为由其在 $R$ 中生成的双边理想。当 $R e R=R$ 时，这两种操作给出理想格的保序同构，故 $R$ 与 $e R e$ 的简单性等价。含幺单环的每个非零幂等元均满足该条件，所以非零角环仍为单环并与原环 Morita 等价。模的 Birkhoff 类与双边理想反序对应，由此推出 Morita 等价保持理想格与简单性。沿单射转移映射的有向余极限仍为单环；有幺情形下转移映射自动单射，从而也得到单环有向并的相应结论。

对结合环，记 $[x,y]=x y-y x$，并以 $[R,R]$ 表示所有换位子生成的加法子群。加法子群 $L$ 称为 Lie 理想，若 $[r,u] in L$；加法子群 $U$ 称为 Jordan 理想，若 $u x+x u in U$。若 $R$ 有幺、单且 $2 != 0$，则每个 Lie 理想或含于中心，或包含 $[R,R]$，每个 Jordan 理想为 $0$ 或 $R$。在非交换情形，$[R,R]$ 不含于中心、完美，并由换位子生成 $R$。非交换的 $2$-无挠非幺单环也满足同一二分，且二重复合换位子生成 $R$。其论证以正规化子 $T(L)=lr(\{t in R | [t,R] subset.eq L\})$ 及理想包含引理为核心，Jordan 情形再用极化恒等式和单性。满射加法 Jordan 同态到 $2$-无挠素环时必为同态或反同态，其平方保持及线性形式亦然。若零乘积保持的双射线性映射映入素代数，且源代数含有由幂等元张成的非零双边理想，则它可分解为一个中心单位乘以代数同构。

左本原环是具有忠实单左模的含幺环，右本原性由对立环定义。左本原性等价于零理想为本原理想，也等价于存在不含非零双边理想的最大左理想。单环蕴含左本原，左本原蕴含素性及 Jacobson 根为零；交换环中左本原环恰为域，左阿廷环中左本原环恰为单环，矩阵环也保持这一性质。若 $V$ 是除环 $D$ 上的无限维向量空间，则 $op("End")_D(V)$ 左本原而非单，有限秩算子构成非零真理想；整数环则分离了素且根为零与本原性。

设 $F$ 为域。含幺 $F$-代数 $A$ 称为局部矩阵代数，如果每个有限子集都包含于某个同构于 $M_n(F)$ 的含幺子代数中，其中 $n>0$。任意两个矩阵子代数可嵌入一个共同的矩阵子代数。其 Steinitz 数定义为所有可嵌入矩阵次数在超自然数中的上确界。若 $B$ 同构于 $M_n(F)$，则相对该表示有 $A arrow.l.r.double M_n(C_A(B))$，中心化子仍为局部矩阵代数，相应 Steinitz 数满足乘法公式。矩阵秩除以阶数给出与表示无关的归一化秩；实或复数域上的归一化行列式同样与表示无关且具有乘法性。

#theorem[可数秩局部矩阵代数分类][在 $F$ 上维数至多可数的两个含幺局部矩阵 $F$-代数同构，当且仅当它们的 Steinitz 数相等。每个超自然数都由一个至多可数维的局部矩阵代数实现。]
#proof[将代数写成矩阵次数逐次整除的升链；Steinitz 数相等保证两端可作相容嵌入。矩阵嵌入的共轭唯一性与整除扩张把这些嵌入粘成同构；反向则由共同矩阵子代数保持矩阵次数集合。]

非幺版本把定义中的含幺子代数换成非幺子代数；非零幂等角仍为含幺局部矩阵代数，有限支撑矩阵代数也给出非幺局部矩阵代数的例子。

含幺环 $R$ 称为纯无限单环，如果 $R$ 非零、不是除环，且每个非零 $x$ 都有 $y,z$ 使 $y x z=1$；它由此是单环并含有非平凡幂等元。称 $R$ 为 GE-环，如果对每个 $n>=2$，$op("GL")_n(R)$ 由初等矩阵和可逆对角矩阵生成。

#theorem[纯无限单环的线性群与 $K_1$][每个纯无限单环都是 GE-环。稳定映射 $R^times -> K_1(R)$ 是满射，其核为换位子群 $[R^times,R^times]$，故 $R^times$ 的交换化群同构于 $K_1(R)$。]
#proof[非平凡幂等元及正交 Cuntz–Toeplitz 等距元允许反复作初等行列变换，把可逆矩阵化为一个单位的 $1 times 1$ 稳定化。核的计算沿用同一矩阵分解，并结合 $K_1(R)$ 的交换性。]

Leavitt 代数 $L_K(1,d)$ 在 $d>=2$ 时给出纯无限单环的例子。域 $bb(Q)$ 满足上述两项结论却不是纯无限单环，而 $M_2(bb(F)_2)$ 表明单性本身不足以推出 $K_1$ 结论。

== 平方零扩张、光滑性与可排序理想

#definition[平方零扩张与扩张类][设 $A$ 为交换环，$B$ 为交换 $A$-代数，$M$ 为 $B$-模。平方零扩张是交换 $A$-代数 $E$ 及其满射 $pi:E arrow.r.twohead B$，其核同构于 $M$ 且平方为零；记作 $0 arrow.r M arrow.r.hook E arrow.r.twohead B arrow.r 0$。$"Exal"_A(B,M)$ 是这些扩张按同构分类并赋予 Baer 和所得的群。]

推出与拉回保持 Baer 和及负元；推出对线性映射双加性，拉回半线性。与 $B$ 作用交换的标量使扩张群成为模。

#theorem[导子与分裂的挠子结构][对平方零扩张 $E$，公式 $alpha_d(e)=e+iota(d(pi(e)))$ 给出双射 $"Der"_A(B,M) arrow.l.r.double "End"_A(E)$；扩张的自同态均为自同构且彼此交换。若 $E$ 有分裂，则其分裂集合是 $"Der"_A(B,M)$ 下的加法挠子，两个分裂之差由 $iota((s_1-s_2)(b))=s_1(b)-s_2(b)$ 唯一确定。]

#proof[平方零性使 $alpha_d$ 保持乘法；逐项比较核与截面上的取值得到双射。分裂之差满足莱布尼茨法则，反向平移给出挠子结构。]

在相容的代数塔 $A arrow.r T arrow.r B$ 下，拉回扩张的分裂与 $T arrow.r B$ 的 $A$-代数提升一一对应；相应阻碍类在 $"Exal"_A(T,M)$ 中为零当且仅当提升存在，非空提升集合是 $"Der"_A(T,M)$ 下的挠子。

#theorem[Jacobi–Zariski 序列][对代数塔 $A arrow.r B arrow.r C$ 及 $C$-模 $M$，下列序列正合：
$ 0 -> "Der"_B(C,M) -> "Der"_A(C,M) -> "Der"_A(B,M) -> "Exal"_B(C,M) -> "Exal"_A(C,M) -> "Exal"_A(B,M). $
]

#proof[连接映射把导子送到由它扭转的平方零扩张类。其余各处的核分别由导子延拓、截面提升及拉回分裂刻画。]

若 $B$ 在 $A$ 上形式平展，则基环限制在导子与扩张群上均为同构；若 $C$ 在 $B$ 上形式光滑，则每个 $A$-导子 $B arrow.r M$ 均可延拓到 $C$，且拉回 $"Exal"_A(C,M) arrow.r "Exal"_A(B,M)$ 单射。微分形式版本中，形式光滑性使
$ 0 -> C times.o_B Omega_(B/A) -> Omega_(C/A) -> Omega_(C/B) -> 0 $
分裂；反之，若 $C$ 在 $A$ 上形式光滑且第一箭头有 $C$-线性左逆，则 $C$ 在 $B$ 上形式光滑。

#theorem[余切分类与形式光滑性][设 $P arrow.r.twohead B$ 为满的 $A$-代数表示，核为 $I$。一阶扩张 $P/I^2 arrow.r.twohead B$ 诱导线性映射 $Phi_P:"Hom"_B(I/I^2,M) arrow.r "Exal"_A(B,M)$。总有 $op("ker") Phi_P=op("im")(d_(P/A)^*)$，其中 $d_(P/A):I/I^2 arrow.r B times.o_P Omega_(P/A)$；若 $P$ 在 $A$ 上形式光滑，则 $Phi_P$ 满射，从而相应余核同构于 $"Exal"_A(B,M)$。此外，$B$ 在 $A$ 上形式光滑，当且仅当所有 $"Exal"_A(B,M)$ 均为零，也当且仅当每个平方零扩张均可分裂；形式非分歧则等价于所有 $"Der"_A(B,M)$ 均为零，此时分裂至多一个。]

#proof[将一阶扩张拉回到 $P$ 并比较核上的作用，其分裂障碍由微分映射的对偶控制。形式光滑性判据则把一般提升问题化为平方零扩张的分裂问题。]

若 $Omega_(B/A)$ 为射影模，则有泛系数同构 $"Exal"_A(B,M) arrow.l.r.double "Hom"_B(H_1(L_(B/A)),M)$。特别地，$"Exal"_A(A/J,M) arrow.l.r.double "Hom"_(A/J)(J/J^2,M)$；当 $J=(a)$ 由正则元生成时，该群同构于 $M$。

固定相对维数 $n$ 的光滑代数局部由 $n$ 维标准光滑代数的主局部化覆盖；等价地，它光滑且 $Omega_(B/A)$ 在每个素理想处的茎秩均为 $n$。相对维数零等价于平展性，维数对基变换与局部化稳定，并在代数塔中相加。若 $R$ 为整闭整环，则光滑的 $R$-整环仍整闭。对 Hensel 对，标准光滑代数同态可模理想提升；光滑代数到 Hensel 局部代数剩余域的同态可提升到该代数，极大理想完备的局部代数亦然。

对有序变量上的指数向量 $alpha$，令 $P_alpha(r)=sum_(i=0)^r alpha_i$。弱递增元组 $w_alpha$ 按重数列出 $alpha$ 中的变量，并由 $w_alpha(k)<=r <=> k<P_alpha(r)$ 唯一确定。

#definition[可排序指数集与可排序理想][排序算子 $op("sort")(alpha,beta)$ 将 $alpha+beta$ 的有序变量元组按偶数位与奇数位拆成两部分。若排序结果等于 $(alpha,beta)$ 或 $(beta,alpha)$，称该指数对已排序。次数均为 $d$ 且对排序算子封闭的有限指数集称为 $d$-可排序集；其排序图以指数为顶点，不同顶点相邻当且仅当对应指数对已排序。单项式理想称为可排序理想，若其极小指数集对某个 $d>=1$ 是 $d$-可排序集。]

记 $mu(I)$ 为极小单项式生成元数。若极小指数集 $B$ 的次数均为 $d$，则 $I^k$ 等生成于次数 $k d$，且 $mu(I^2)=abs(B+B)$；可排序理想必等生成。相邻指标差至少为 $t$ 的指标元组称为 $t$-扩张元组。主 $t$-扩张 Borel 理想是包含给定单项式的最小 $t$-扩张强稳定理想；对 $t$-扩张元组，其极小指数恰由逐坐标不超过它的 $t$-扩张元组给出，而该指数集是可排序的。

设 $K$ 为域。分次纤维锥是在齐次极大理想处取得的纤维锥，其 Krull 维数记为分次解析扩张度 $ell(I)$。对正次数的等生成理想，分次纤维锥是由 $x^alpha$ 生成的单项式子代数，并具有环面理想表示；$ell(I)$ 等于把 $B$ 视为有理向量所得张成空间的秩。对可排序理想，每个极大团张成同一有理子空间，故 $ell(I)$ 等于排序图的团数 $omega$。

Freiman 仿射不等式给出 $ell(I)mu(I)-binom(ell(I),2)<=mu(I^2)$；取等号的等生成单项式理想称为 Freiman 理想。

#theorem[可排序理想的 Freiman 判别][设 $I$ 为域 $K$ 上的可排序单项式理想，极小指数集为 $B$，排序图为 $G$，团数为 $omega$。则下列条件等价：$G$ 为弦图；
$ abs(E(G))+binom(omega,2)=(omega-1)abs(B); $
$ abs(B+B)=omega abs(B)-binom(omega,2); $
$ mu(I^2)=ell(I)mu(I)-binom(ell(I),2). $
]

#proof[下凸包上的壳化序给出最大团的交叠性质，并导出边数与和集判据。极大团基定理给出 $omega=ell(I)$，而 $I^2$ 的极小指数集为 $B+B$，故最后一式正是 Freiman 等式。]

因此，长度至少为四的诱导圈排除 Freiman 性。例如在 $bb(Q)[x_0,x_1,x_2,x_3]$ 中，$B_1(x_1x_3)$ 的排序图为弦图且对应 Freiman 理想，而 $B_1(x_2x_3)$ 含诱导四圈，故不是 Freiman 理想。

== 素谱、扎里斯基格与斯坦利深度

设 $R$ 为交换环。$"Spec" R$ 的可构造拓扑由基本开集 $D(f)$ 及其补集生成；有限布尔组合称为可构造集，可构造集的任意交称为 pro-可构造集。

#theorem[谱态射与可构造集][若 $f:R->S$ 为环同态，则素理想收缩给出谱映射 $"Spec" S->"Spec" R$；在可构造拓扑下它连续且为真映射，因而是闭映射。若 $Z$ 为 pro-可构造集，其像仍为 pro-可构造集且拟紧，作为子空间是谱空间，其 Zariski 闭包等于特化闭包。子集 $E subset "Spec" R$ 可构造，当且仅当存在有限呈现同态 $f:R->S$，使 $E$ 为 $"Spec" S->"Spec" R$ 的像。]

#proof[基本开集的原像仍为基本开集；可构造拓扑中紧空间到 Hausdorff 空间的连续映射为真。有限呈现代数实现有限布尔运算，反向则由可构造拓扑中的闭性得到。]

在 $"Spec" bb(Z)$ 中，$\{f r a k t u r(0)\}=inter.big_(n>=1)D(n)$ 是 pro-可构造而非可构造的；$D(2)$ 与闭点 $\{f r a k t u r(2)\}$ 则给出正面例子。

极大谱是素谱的拓扑子空间，基本开集成基且空间拟紧。Jacobson 环的两种谱具有相同的开、闭集格；零维时二者同胚，并等价于素谱具有 $T_1$、Hausdorff、全分离性以及可构造拓扑与 Zariski 拓扑相同。Boolean 环同构于其素谱开闭集所成的 Boolean 环。记 $J(R)$ 为 Jacobson 根，则 $R$ 半局部当且仅当 $R/J(R)$ 为 Artin 环；中国剩余定理给出
$ R/J(R) tilde.equiv product_(f r a k t u r(m) in "Max" R) R/f r a k t u r(m) $，
且该商为半单环。对子模类 $D$，以 $V_D(N)=lr(\{L in D | N subset.eq L\})$ 为闭子基的结构空间是 $T_0$ 空间，特化序为包含；有限生成模的真子模结构空间是谱空间，Noetherian 情形下谱性等价于不可约闭集有泛点。

#definition[Zariski 格与 Joyal 支撑][将 $R$ 放宽为交换半环。有限生成元列表按所生成理想的根相等取商，得到 Zariski 格 $cal(L)(R)$；映到根理想是序嵌入，单元素列表代表 $D(f)$。到有界分配格 $L$ 的 Joyal 支撑是满足
$ d(1)=top, quad d(0)=bot, quad d(f g)=d(f) and d(g), quad d(f+g)<=d(f) or d(g) $
的映射 $d:R->L$。每个格元素都是有限个基本支撑的并。]

#theorem[Joyal 泛性质与无点比较][任意 Joyal 支撑唯一延拓为有界格同态 $cal(L)(R)->L$，故支撑与有界格同态等价。半环同态诱导协变格同态；局部化给出
$ cal(L)(R_f) tilde.equiv lr(\{u in cal(L)(R) | u<=D(f)\}) $。
在经典情形下，$cal(L)(R)$ 与 $"Spec" R$ 的紧开集偏序同构。]

#proof[根理想的逐项幂判据使构造良定义，基本支撑生成整个格，故延拓唯一。局部化与紧开集的比较分别由下降集分解和基本开集基得到。]

现设 $K$ 为域，$S=K[x_i | i in sigma]$，并取 $bb(Z)^sigma$-分次 $S$-模 $M$。

#definition[Stanley 分解与深度][若 $m$ 齐次且乘法映射 $K[Z]->M$ 单射，则 $m K[Z]$ 称为 Stanley 空间。有限个 Stanley 空间的分次直和称为 Stanley 分解，其深度为各变量集大小的最小值；模的 Stanley 深度是所有分解深度的上确界：
$ "sdepth"(M)=op("sup")_(cal(D)) op("min")_i abs(Z_i) $。
标准 $bb(Z)$-分次由总次数给出，是多重分次的粗化。Hilbert 分解把分次向量空间写成有限个分次代数 retract 的移位直和；Hilbert 深度是各 retract 模分次深度最小值的上确界。普通分次深度取齐次极大理想对 $M$ 的 grade，Stanley 猜想断言其不超过 $"sdepth"(M)$。]

#lemma[短正合列与滤过][若 $0->U->M->N->0$ 是分次短正合列，则
$ op("min")("sdepth" U,"sdepth" N)<="sdepth" M $。
齐次升滤过给出相继商深度最小值对 $"sdepth" M$ 的下界；每个有限生成分次模均存在 Stanley 分解。]

#proof[沿满射提升 $N$ 的齐次生成元，并与 $U$ 的分解合并即可。滤过逐层应用该构造，有限生成模的情形由 Noetherian 归纳得到。]

零模的深度为 $infinity$；非零有限变量模满足 $"sdepth" M<=abs(sigma)$，取等号时 $M$ 自由。单项式子商的深度由指数锥分割刻画，平方自由情形则由 Boolean 区间分割刻画，并可转化为相邻次数层之间的包含匹配。有限生成 $bb(Z)$-分次模具有齐次素滤过，乘以不属于素理想的变量使相应素商的 Krull 维数下降一。有限变量时，多重分次 retract 与 $bb(Z)$-分次 retract 均可化为坐标情形，并有
$ "sdepth"_1(M)<="hdepth"_1(M), quad "sdepth"_n(M)<="hdepth"_n(M)<="hdepth"_1(M) $。

#theorem[Hilbert–Serre 分子与 Uliczka 正性定理][设 $sigma$ 有限，$M$ 为有限生成 $bb(Z)$-分次 $S$-模，并记
$ "HP"_M(X)=sum_(j in bb(Z)) op("dim")_K M_j X^j $。
若 $M$ 非零且非负分次，则存在唯一 $G in bb(Z)[X]$，使 $(1-X)^d"HP"_M(X)=G(X)$ 且 $G(1)>0$，其中 $d$ 为 $M$ 的 Krull 维数。对任意 $M$，$"hdepth"_1(M)$ 等于使 $(1-X)^e"HP"_M(X)$ 的 Laurent 系数全非负的 $e$ 的上确界；非负分次时可改用形式幂级数。若 $M$ 非零，该上确界是有限最大值，且不超过 $d$。]

#proof[Hilbert–Serre 定理给出有理展开及分子在 $1$ 处的正性。对正分子作 Uliczka 的非负有理分解即可得到充分性；系数最终严格为正及维数上界给出反向结论和有限性。]

取齐次极大理想 $f r a k t u r(m)=(x_i | i in sigma)$。当 $sigma$ 有限非空时，Boolean 区间分割的上下界与上述正性定理给出
$ "sdepth"(f r a k t u r(m))="sdepth"_1(f r a k t u r(m))="hdepth"_n(f r a k t u r(m))="hdepth"_1(f r a k t u r(m))=ceil(abs(sigma)/2) $。
例如在 $bb(Q)[X_0,X_1,X_2]$ 中，该值等于 $2$。
#context metadata(counter(page).get().first()) <pages>
