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
