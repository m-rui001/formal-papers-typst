== 倾斜对象、挠类有限性与对称群上的单调游走

#definition[Ext-正交类、生成类与倾斜对象][
设 $cal(C)$ 为阿贝尔范畴，$cal(P)$ 为其对象性质，$n$ 为自然数。$cal(P)$ 的 $n$ 次右 $"Ext"$-正交类 $cal(P)^(perp_n)$ 由所有满足以下条件的对象 $Y$ 组成：对每个满足 $cal(P)$ 的对象 $X$ 都有 $"Ext"^n(X,Y)=0$。要求该式对一切正次数同时成立，得到正次数右正交类 $cal(P)^(perp_(>0))$。左正交类以及单对象类 $T^(perp_n)$、$T^(perp_(>0))$ 的定义对称。

对象 $T$ 称为自正交的，若对一切 $k>=1$ 有 $"Ext"^k(T,T)=0$。若 $T$ 的投射维数不超过 $d$ 且自正交，则称 $T$ 为部分 $d$-倾斜对象；若此外每个投射对象都属于 $T$ 的加法闭包的长度 $d$ 有限余解包络，则称 $T$ 为 $d$-倾斜对象。把投射换成单射、有限余解换成有限解，即得部分 $d$-余倾斜对象与 $d$-余倾斜对象。

称 $M$ 由 $T$ 生成，若对每个非零态射 $g:M->Y$ 都存在 $f:T->M$ 使 $f$ 与 $g$ 的复合非零；若 $M$ 是某个 $T^(plus.o m)$ 的满射像，则称 $M$ 有限 $T$-生成。
]

零次时 $"Ext"$-正交类与 $"Hom"$-正交类重合。右正交类在加法闭包下不变；若 $cal(P)$ 中对象的投射维数有统一上界 $d$，则 $cal(P)^(perp_k)$（$k>=d$）对商对象封闭，对偶的左正交类对子对象封闭，正次数右正交类沿短正合列还对余核封闭。有限余解包络具有长度单调性、与有限解的对偶性，并被保持零态射的正合函子保持；能由单射对象给出长度 $n$ 余解的对象，其单射维数不超过 $n$。自正交性、部分倾斜性与倾斜性对同构、收缩和直和封闭，并可由二元双积刻画；零次时部分倾斜对象恰为投射对象，零次倾斜对象恰为生成全部投射对象的投射对象。这些性质在范畴等价下保持并反射。$M$ 由 $T$ 生成当且仅当典范求值态射 $product.co_(f:T->M) T->M$ 为满态射。

在定向 $A_2$ 箭图的表示范畴中，$S_1 plus.o S_2$ 的投射维数不超过 $1$ 但不自正交，而 $P_1 plus.o S_1$ 给出正的见证；域 $k$ 上有限维 $k$-模范畴中，$k$ 是 $0$-倾斜对象，零对象则对任何 $d$ 都不是 $d$-倾斜对象。

#theorem[Virasoro 代数及其中心][
设 $K$ 为特征零的域。Virasoro 代数 $op("Vir")(K)$ 以 $c$ 与 $lr(\{ l_i | i in bb(Z) \})$ 为基，满足
$ [l_i,l_j]=(j-i)l_(i+j)+delta_(i,-j)frac(i^3-i,12)c. $
则 $c$ 是中心元，且 $op("Vir")(K)$ 的中心是由 $c$ 张成的一维子空间。
]
#proof[括号关系由 Jacobi 恒等式的模型拉回得到。设 $x=a c+sum_i b_i l_i$ 与所有 $l_j$ 交换，把 $[x,l_j]$ 按基展开并比较 $l_(i+j)$ 的系数，可得全部 $b_i=0$。]

以下设 $k$ 为域，$Lambda$ 为 $k$-代数。同构封闭的 $Lambda$-左模类称为 Dickson 挠类，若它对商、扩张与小余积封闭；这样的类自动对滤过余极限封闭。$op("mod")(Lambda)$ 中的挠对若两方都由有限维模组成，则称为有限维挠对。

#theorem[Crawley–Boevey 定理][
设 $Lambda$ 为有限维 $k$-代数，$(cal(U),cal(V))$ 为 $op("mod")(Lambda)$ 中的有限维挠对，$overline(cal(U))$、$overline(cal(V))$ 为其滤过余极限闭包。则 $overline(cal(U))$ 等于由 $cal(U)$ 生成的模类，也等于 $cal(U)$ 的双重 $"Hom"$-正交；$ (overline(cal(U)),overline(cal(V))) $ 是全部左 $Lambda$-模范畴中的 Dickson 挠对，且与有限维模取交后恢复 $(cal(U),cal(V))$。
]
#proof[有限维代数上每个模是其有限维子模的滤过余极限，从有限维模到滤过余极限的态射可分解到某个阶段；由此得到两个刻画，再由 $"Hom"$-零化验证挠对条件。]

有限维模 $M$ 称为 $tau$-刚性的，若 $"Hom"_Lambda(M,tau M)=0$。Auslander–Smalø 准则断言：$"Hom"_Lambda(N,tau M)=0$ 当且仅当每个短正合列 $0->Y->E->M->0$（$Y$ 是 $N$ 的商之商）都分裂；于是 $tau$-刚性模生成的 $op("Fac")(M)$ 是有限维挠类。

#theorem[Smalø 对偶与挠类有限性][
设 $Lambda$ 为有限维 $k$-代数，$cal(W)=op("Fac")(M)$ 为有限生成的有限维挠类。则 $cal(W)$ 的无挠类在 $k$-线性对偶下仍是由某个模生成的挠类；并且 $op("mod")(Lambda)$ 中有限维挠类只有有限多个，当且仅当每个有限维挠类都由某个有限维模生成。
]
#proof[对 $Lambda$ 的不可分解投射直和项逐一取极小左 $cal(W)$-逼近，其逼近与余核都是 $"Ext"$-投射的；对偶后取砖的根滤过，由根理想的幂零性得到有限性。]

设 $S_d$ 为对称群，$cal(T)_d$ 为全部换位组成的共轭类，$Gamma_d$ 为相应的 Cayley 图。对换位 $tau$，令 $eta(tau)$ 为被 $tau$ 移动的最大符号，由此得到边的标号 $eta(rho,sigma)=eta(rho^(-1)sigma)$。边标号弱递增的游走称为单调游走，记 $m^r(rho,sigma)$ 为从 $rho$ 到 $sigma$ 的 $r$ 步单调游走数，并令
$ M(sigma;x)=sum_(r>=0)m^r(1,sigma)x^r. $
图 $Gamma_d$ 是 $binom(d,2)$-正则且连通的，其距离为 $d-op("orb")(rho^(-1)sigma)$。

#theorem[Jucys–Murphy 展开与循环型不变性][
设 $R$ 为交换半环，$J_1,dots,J_d$ 为 $R[S_d]$ 中的 Jucys–Murphy 元。则完全齐次对称多项式 $h_r$ 在这些元上的取值是中心元，并且
$ op("ev")_J(h_r)=sum_(sigma in S_d)m^r(1,sigma)sigma. $
特别地，$m^r(1,sigma)$ 在共轭下不变，只依赖于 $sigma$ 的循环型，故对 $d$ 的分拆 $alpha$ 可记作 $m^r(alpha)$；又 $sum_(sigma in S_d)m^r(1,sigma)=h_r(0,1,dots,d-1)$。
]
#proof[由 $J_k$ 之间的交换关系与辫子关系 $s_k J_k=J_(k+1)s_k-1$ 作归纳，把 $h_r(J_1,dots,J_d)$ 展开成换位词，其系数正是边标号不减的词数。]

#theorem[Catalan 首项与 Matsumoto–Novak 公式][
设 $alpha$ 为 $d$ 的分拆，$ell(alpha)$ 为其部分数。则 $m^r(alpha)=0$，除非 $r>=d-ell(alpha)$ 且 $r-d+ell(alpha)$ 为偶数。令 $m_k(alpha)=m^(d-ell(alpha)+2k)(alpha)$，则
$ m_0(alpha)=product_(p in alpha)op("Cat")_(p-1). $
若 $abs(x)(d-1)<1$，则
$ M_alpha(x)=sum_(r>=0)m^r(alpha)x^r=sum_(lambda)frac(chi_alpha^lambda,product_(c in lambda)op("hook")(c)(1-op("cont")(c)x)), $
其中 $lambda$ 遍历 $d$ 的分拆，$chi_alpha^lambda$ 为相应的不可约特征标值，$op("hook")(c)$ 与 $op("cont")(c)$ 分别为杨图 $lambda$ 的格子 $c$ 的钩长与内容。
]

在 $abs(x)(d-1)<1$ 上，$M_alpha(x)$ 绝对收敛且连续，$x>0$ 时严格为正，且 $sum_(r>=0)m^r(alpha)abs(x)^r<=product_(k=0)^(d-1)(1-k abs(x))^(-1)$。
最后一步的连接—切割递推给出关于 $lr(\{M_alpha(x)\}_alpha)$ 的线性方程组，其系数矩阵严格对角占优，因而在 $ell^infinity$ 中有唯一解。
