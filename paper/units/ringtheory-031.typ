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
