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
