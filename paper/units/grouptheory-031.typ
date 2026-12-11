== 限制型花环积与无限共轭类群

设 $A$ 为群，$I$ 为指标集。函数群 $A^I$ 中乘法支撑
$ op("supp")(f)=lr(\{ i in I | f(i)!=1 \}) $
有限的元素构成子群 $B_(A,I)$，称为限制基群。对 $i in I$，坐标嵌入 $iota_i:A -> B_(A,I)$ 把 $a$ 送到在 $i$ 处取 $a$、在其余各点取 $1$ 的函数。每个 $f in B_(A,I)$ 都等于它在 $op("supp")(f)$ 上各坐标分量的乘积，而且这种分解在不计次序的意义下唯一；特别地，$B_(A,I)$ 由诸 $iota_i(A)$ 生成，从它出发的同态由各坐标限制唯一确定。反过来，若对每个 $i$ 给定同态 $phi_i:A -> H$，且不同坐标的像两两交换，则它们唯一地拼接成同态 $B_(A,I) -> H$。

设 $Gamma$ 左作用于 $I$。公式 $sigma_gamma(f)(i)=f(gamma^(-1) dot i)$ 给出同态 $sigma:Gamma -> op("Aut")(B_(A,I))$，称为位移作用。它满足
$ op("supp")(sigma_gamma(f))=gamma dot op("supp")(f) $
与
$ sigma_gamma(iota_j(a))=iota_(gamma dot j)(a) $。

#definition[置换限制花环积][
设 $A$、$Gamma$ 为群，$Gamma$ 左作用于 $I$。$A$ 沿该作用的置换限制花环积是半直积
$ A "wr"_I Gamma = B_(A,I) times.o_(sigma) Gamma $。
当 $Gamma$ 以左平移作用于自身时，$A "wr" Gamma = A "wr"_Gamma Gamma$ 称为标准限制花环积。
]

记 $kappa_j:A -> A "wr"_I Gamma$ 为坐标嵌入与底群包含的复合，$s:Gamma -> A "wr"_I Gamma$ 为顶群嵌入。每个元素唯一写成底群元素与顶群元素之积。共轭关系为
$ s(gamma) kappa_j(a) s(gamma)^(-1)=kappa_(gamma dot j)(a) $；
更一般地，用元素 $(f,gamma)$ 共轭坐标元时，支撑点被移到 $gamma dot i$，而 $a$ 被 $f(gamma dot i)$ 共轭。由此得到泛性质：从 $A "wr"_I Gamma$ 到群 $H$ 的同态，一一对应于同态对 $phi:B_(A,I) -> H$ 与 $psi:Gamma -> H$，满足
$ psi(gamma) phi(f) psi(gamma)^(-1)=phi(sigma_gamma(f)) $；
等价地，可以把 $phi$ 换成两两交换的坐标同态族 $(phi_i)_(i in I)$，并要求 $psi(gamma) phi_i(a) psi(gamma)^(-1)=phi_(gamma dot i)(a)$。

若 $A$、$Gamma$、$I$ 均可数，则花环积可数。基群 $B_(A,I)$ 有限当且仅当 $A$ 平凡、$I$ 为空，或 $A$ 与 $I$ 都有限；当 $I$ 有限时 $B_(A,I) tilde.eq A^I$，从而
$ abs(A "wr"_I Gamma)=abs(A)^(abs(I)) abs(Gamma) $。
若 $A$ 平凡或 $I$ 为空，则花环积典范同构于 $Gamma$。

#definition[FC-中心与无限共轭类群][
群 $H$ 中共轭类有限的元素构成正规子群 $Delta(H)$，称为 FC-中心；元素 $x$ 属于 $Delta(H)$ 当且仅当其中心化子在 $H$ 中指数有限。非平凡群 $H$ 称为无限共轭类群（ICC 群），若每个非单位元的共轭类都无限；这等价于 $Delta(H)=1$。ICC 性质在群同构下保持不变。
]

记 $rho:Gamma -> op("Sym")(I)$ 为作用诱导的置换表示，并记
$ op("mov")(gamma)=lr(\{ i in I | gamma dot i != i \}) $。
若 $Gamma$ 在 $I$ 上的每个轨道都无限，则 $Delta(Gamma)$ 中不属于 $op("ker")(rho)$ 的元素移动无穷多个点；又若 $A$ 非平凡而 $gamma$ 移动无穷多个点，则 $(f,gamma)$ 在花环积中有无穷多个共轭元。

#theorem[限制花环积的 ICC 刻画][
设 $A$ 非平凡，$K$ 为 $Gamma$ 的子群。则 $A "wr"_(Gamma slash K) Gamma$ 是 ICC 群，当且仅当
$ op("core")(K) inter Delta(Gamma)=1 $
并且 $A$ 是 ICC 群或 $K$ 在 $Gamma$ 中的指数无限。特别地，标准限制花环积 $A "wr" Gamma$ 是 ICC 群当且仅当 $Gamma$ 无限或 $A$ 是 ICC 群。对一般的置换作用，相应刻画以 $op("ker")(rho) inter Delta(Gamma)$ 代替 $op("core")(K)$，并以各点稳定子的指数代替 $K$ 的指数。若 $A$ 平凡，则 $A "wr"_I Gamma$ 是 ICC 群当且仅当 $Gamma$ 是 ICC 群。
]

#proof[
底群元素的共轭只在被移动的坐标处改变分量，故移动无穷多个点的顶群分量给出无穷多个共轭元；轨道有限时，相应的共轭类由 $A$ 内部的共轭类控制。剩下的元素由 $op("core")(K) inter Delta(Gamma)=1$ 排除，于是得到两个方向的等价。
]

对有限集 $F subset I$，令 $B_(A,F)$ 为在 $F$ 外取 $1$ 的元素构成的子群。则族 $F mapsto B_(A,F)$ 向上有向，
$ B_(A,I)=union.big_F B_(A,F) $，
而限制到 $F$ 再在 $F$ 外延拓为 $1$ 给出同构 $B_(A,F) tilde.eq A^F$。

#theorem[可顺从性的刻画][
限制基群 $B_(A,I)$ 有计数 Følner 集当且仅当 $I$ 为空或 $A$ 有计数 Følner 集；它初等可顺从当且仅当 $I$ 为空或 $A$ 初等可顺从。花环积 $A "wr"_I Gamma$ 有计数 Følner 集当且仅当 $Gamma$ 有计数 Følner 集且 $I$ 为空或 $A$ 有计数 Følner 集；初等可顺从的判据只需把两处的计数 Følner 集换成初等可顺从。特别地，对任意子群 $K$，$A "wr"_(Gamma slash K) Gamma$ 有计数 Følner 集（初等可顺从）当且仅当 $A$ 与 $Gamma$ 都有计数 Følner 集（初等可顺从）。
]

#proof[
有限支撑穷竭把问题化为有限直积的 Følner 集与初等可顺从群的扩张，再用半直积的相应判据合并顶群的部分；反向则由子群与商群继承这两种性质得到。
]

#example[迭代花环积与点灯人群][
归纳定义 $A "wr"^{(0)} Gamma=A$ 与 $A "wr"^{(d+1)} Gamma=(A "wr"^{(d)} Gamma) "wr" Gamma$。当 $d>=1$ 且 $A$ 非平凡时，$A "wr"^{(d)} Gamma$ 是 ICC 群当且仅当 $Gamma$ 无限或 $A$ 是 ICC 群；它有计数 Følner 集（初等可顺从）当且仅当 $A$ 与 $Gamma$ 都有。因此 $bb(Z) "wr"^{(d)} bb(Z)$ 是可数无限的初等可顺从 ICC 群，点灯人群 $(bb(Z)/2bb(Z)) "wr" bb(Z)$ 同时可数无限、初等可顺从并具有计数 Følner 集。作为对照，$(bb(Z)/2bb(Z)) "wr" (bb(Z)/2bb(Z))$ 非平凡而不是 ICC 群，$bb(Z)$ 无限而不是 ICC 群，而 $F_2 "wr" bb(Z)$ 既没有计数 Følner 集也不初等可顺从。
]
