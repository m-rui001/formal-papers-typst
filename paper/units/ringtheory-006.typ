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
