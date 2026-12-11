== 序理想、滤子与预序超滤子

#definition[幂集理想与集合滤子][
设 $alpha$ 为集合。幂集 $cal(P)(alpha)$ 上的序理想 $cal(I)$ 是包含空集、对包含关系向下封闭并对有限并封闭的集合族；称其为真理想，若 $alpha in.not cal(I)$。集合滤子 $cal(F)$ 是包含 $alpha$、向上封闭并对有限交封闭的集合族；称其为真滤子，若 $emptyset in.not cal(F)$。理想与滤子的补集对偶分别定义为
$ cal(F)_(cal(I)) = lr(\{ s subset.eq alpha | alpha without s in cal(I) \}) $
和
$ cal(I)_(cal(F)) = lr(\{ A subset.eq alpha | alpha without A in cal(F) \}) $。
理想称为非平凡的，是指它为真理想且至少包含一个非空集。
]

#theorem[补集对偶][
上述两种构造互为逆映射。滤子采用通常的反向包含次序时，它们反转次序，即
$ cal(I) subset.eq cal(J) arrow.l.r.double cal(F)_(cal(J)) <= cal(F)_(cal(I)) $。
因此，幂集理想的偏序集与集合滤子的相反偏序集典范同构。此外，$cal(I)$ 为真理想当且仅当 $cal(F)_(cal(I))$ 为真滤子；对偶地，$cal(F)$ 为真滤子当且仅当 $cal(I)_(cal(F))$ 为真理想。
]
#proof[
取补集把有限并变为有限交，并把包含关系反向；连续取两次补集便恢复原集合族。真性分别由 $alpha without emptyset = alpha$ 与 $alpha without alpha = emptyset$ 得出。
]

#definition[余终理想、容许性与迹][
设 $Gamma$ 为预序，并记终射线
$ T_n = lr(\{ k in Gamma | n <= k \}) $。
令 $cal(U)_Gamma$ 为由所有终射线生成的上端滤子，其对偶理想 $cal(C)_Gamma$ 称为 $Gamma$ 上的余终理想。理想 $cal(I)$ 称为 $D$-容许的，若对每个 $n in Gamma$ 都有 $T_n in cal(F)_(cal(I))$；等价地，$Gamma without T_n in cal(I)$。

若 $S subset.eq alpha$，以 $iota : S arrow.r.hook alpha$ 表示包含映射，则 $cal(I)$ 在 $S$ 上的迹定义为
$ op("tr")_S(cal(I)) = lr(\{ A subset.eq S | iota(A) in cal(I) \}) $。
当 $S$ 继承环境预序时，迹理想仍可讨论 $D$-容许性。
]

#proposition[余终理想与迹的性质][
余终理想 $cal(C)_Gamma$ 为真理想，当且仅当 $Gamma$ 非空且向上有向。若 $Gamma$ 非空且向上有向，则
$ A in cal(C)_Gamma arrow.l.r.double exists n in Gamma, forall k in Gamma, n <= k => k in.not A $。
理想 $cal(I)$ 为 $D$-容许的，当且仅当 $cal(C)_Gamma subset.eq cal(I)$，也当且仅当 $cal(F)_(cal(I)) <= cal(U)_Gamma$；余终理想自身总是 $D$-容许的。若非空预序没有顶元，则每个真 $D$-容许理想都非平凡。

迹理想的对偶滤子是 $cal(F)_(cal(I))$ 沿 $iota$ 的拉回，并且 $op("tr")_S(cal(I))$ 为真理想当且仅当 $S in.not cal(I)$。$D$-容许性对取迹封闭；若 $S$ 与每个终射线相交，则 $cal(C)_Gamma$ 在 $S$ 上的迹正是 $S$ 上的余终理想。在线性序 $L$ 上，$cal(I)$ 为 $D$-容许理想当且仅当对每个 $n in L$ 都有
$ lr(\{ x in L | x < n \}) in cal(I) $。
]

设 $Y$ 为拓扑空间，$f : alpha -> Y$ 为映射。称 $f$ 沿理想 $cal(I)$ 收敛于 $x$，若 $f$ 关于对偶滤子 $cal(F)_(cal(I))$ 收敛于 $x$。这一定义尤其适用于以有向预序为指标集的网。

#theorem[理想收敛的刻画][
映射 $f$ 沿 $cal(I)$ 收敛于 $x$，当且仅当对 $x$ 的每个邻域 $U$，例外集
$ lr(\{ a in alpha | f(a) in.not U \}) $
属于 $cal(I)$；这里邻域也可换成开邻域。若 $Y$ 为 Hausdorff 空间且 $cal(I)$ 为真理想，则理想极限唯一。若 $Y$ 为伪度量空间，则同一收敛性等价于对每个 $epsilon > 0$ 都有
$ lr(\{ a in alpha | epsilon <= op("dist")(f(a), x) \}) in cal(I) $。

对 $S subset.eq alpha$，限制映射沿 $op("tr")_S(cal(I))$ 收敛，当且仅当 $f$ 沿 $cal(F)_(cal(I))$ 与由 $S$ 生成的集合主滤子的交收敛；特别地，沿 $cal(I)$ 收敛的映射限制到任意子集后仍沿相应迹理想收敛。若 $cal(I)$ 在 $Gamma$ 上 $D$-容许，则沿 $cal(U)_Gamma$ 收敛的网也沿 $cal(I)$ 收敛；沿 $cal(C)_Gamma$ 的理想收敛则与通常的上端滤子收敛完全相同。
]
#proof[
邻域刻画只是滤子收敛定义的展开，伪度量情形则由球构成邻域基得到。若有两个不同极限，取不相交邻域后，相应的两个例外集均属于 $cal(I)$，而其并为 $alpha$，这与 $cal(I)$ 为真理想矛盾。迹与 $D$-容许性的结论分别由对偶滤子的拉回及次序比较得出。
]

在通常次序的 $bb(N)$ 上，$cal(C)_(bb(N))$ 恰为有限集理想，其对偶滤子为余有限滤子；一个理想为 $D$-容许的，当且仅当它包含每个单点集。令
$ E_0 = lr(\{ 2n | n in bb(N) \}) $，
并令 $cal(E)$ 由所有满足 $A without E_0$ 有限的集合 $A subset.eq bb(N)$ 组成。该理想非平凡且 $D$-容许，并严格包含有限集理想；偶数集 $E_0$ 属于 $cal(E)$，故 $cal(E)$ 在 $E_0$ 上的迹不是真理想。偶数集的特征函数 $chi_(E_0)$ 沿 $cal(E)$ 的对偶滤子收敛于 $0$，但沿通常的上端滤子不收敛。

#definition[预序上的序滤子与预序超滤子][
设 $P$ 为预序。其上的序滤子 $cal(F)$ 是非空、向上封闭且向下有向的子集：若 $x,y in cal(F)$，则存在 $z in cal(F)$ 使 $z <= x$ 且 $z <= y$。序滤子称为真的，若 $cal(F) != P$。按 Kunen–Jech 的定义，预序超滤子是极大的真序滤子，即不存在严格包含它的序滤子。以 $a in P$ 为主元的序滤子为
$ cal(F)_a = lr(\{ x in P | a <= x \}) $。
]

#theorem[预序超滤子的扩张与存在性][
预序 $P$ 上存在预序超滤子，当且仅当 $P$ 不是向下有向的；这里向下有向是指任意两个元素都有公共下界。更精确地，若序滤子 $cal(F)$ 中某个元素 $x_0$ 与 $b$ 没有公共下界，则存在预序超滤子 $cal(U)$，使 $cal(F) subset.eq cal(U)$ 且 $b in.not cal(U)$。特别地，若 $a,b$ 没有公共下界，则存在预序超滤子包含 $a$ 而不包含 $b$。

全集 $P$ 本身为序滤子，当且仅当 $P$ 非空且向下有向；此时不存在预序超滤子。因此，有底元的预序没有预序超滤子。若 $P$ 本身不是序滤子，则主滤子 $cal(F)_a$ 为预序超滤子，当且仅当 $a$ 是预序极小元，即
$ forall x in P, x <= a => a <= x $。
]
#proof[
序滤子的非空链并仍为序滤子。若 $x_0$ 与 $b$ 不相容，则 $cal(F)$ 必不含 $b$；对所有包含 $cal(F)$ 而不含 $b$ 的序滤子应用 Zorn 引理，即得所需扩张。若 $P$ 非空且向下有向，则 $P$ 本身是真序滤子的严格扩张；空预序则没有序滤子。反之，若 $P$ 不是向下有向的，取没有公共下界的 $a,b$，再对主滤子 $cal(F)_a$ 应用扩张结论。主滤子的刻画由极大性与预序极小性直接比较得到。
]

在幂集偏序中，经典超滤子与预序超滤子之间有两种典范对应。若 $alpha$ 至少有两个元素，则 $alpha$ 上的经典超滤子与“非空子集按包含关系构成的预序”上的预序超滤子一一对应；对任意 $alpha$，它们又与幂集 $cal(P)(alpha)$ 上的极大真序滤子一一对应。由于 $cal(P)(bb(N))$ 有最小元 $emptyset$，其上没有预序超滤子，但仍有极大真序滤子。由两个不可比元素 $p,q$ 及其公共上界 $r$ 构成的三点偏序则给出两个不同的主预序超滤子。自然数集取相反序后没有底元，每个主滤子都是真的，但因该预序向下有向而没有预序超滤子；空预序则说明，用“全集不是序滤子”刻画存在性时，非空条件不可缺少。
