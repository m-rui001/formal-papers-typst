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
