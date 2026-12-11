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
