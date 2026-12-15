== 拓扑熵：覆盖、度量与群作用

本节从集合覆盖出发给出 Adler–Konheim–McAndrew 熵，并说明它与 Bowen–Dinaburg 熵、符号字复杂度及测度熵的联系。

#definition[覆盖熵][
设 $T:X->X$，$F subset.eq X$。对覆盖 $F$ 的集族 $cal(C),cal(D)$，令
$ cal(C) or cal(D) = lr(\{ A inter B | A in cal(C), B in cal(D) \}), $
并定义 $n$ 步动力覆盖
$ cal(C)_T^((n)) = lr(\{ inter.big_(k=0)^(n-1) T^(-k)(A_k) | A_k in cal(C) \}), $
其中 $n=0$ 时取 $\{X\}$。记 $N(F,cal(C))$ 为覆盖 $F$ 的有限子族的最小基数，无有限子覆盖时取 $infinity$。固定覆盖的上熵为
$ overline(H)_("AKM")(T,F,cal(C)) = limsup_(n->infinity) frac(1,n) log N(F,cal(C)_T^((n))), $
对所有开覆盖取上确界即得 $h_("AKM")(T,F)$。
]

#theorem[次乘性与 Fekete 收敛][
对任意覆盖有
$ N(F,cal(C) or cal(D)) <= N(F,cal(C)) N(F,cal(D)), $
故 $N(F,cal(C)_T^((m+n))) <= N(F,cal(C)_T^((m))) N(F,cal(C)_T^((n)))$。若 $F != emptyset$、$T(F) subset.eq F$ 且 $N(F,cal(C)) < infinity$，则对数序列 $a_n=log N(F,cal(C)_T^((n)))$ 次可加，从而
$ lim_(n->infinity) frac(a_n,n) = inf_(n>=1) frac(a_n,n), $
固定覆盖的下、上熵一致。
]
#proof[
把 $m+n$ 步覆盖拆成前 $m$ 步与后 $n$ 步，子覆盖的笛卡尔积给出乘积上界。前不变性使限制到 $F$ 的拉回覆盖保持次乘性，于是 $a_n$ 次可加；Fekete 引理给出极限并等于下确界。上下界由该极限夹逼即得。
]

在伪度量空间中，记第 $n$ 阶 Bowen 距离为 $d_n^T(x,y)=max_(0<=k<n) d(T^k x,T^k y)$，并以 Bowen 球的覆盖基数 $r_n(T,F,epsilon)$ 与分离基数 $s_n(T,F,epsilon)$ 分别取代子覆盖数。

#theorem[Bowen--Dinaburg 等式][
设 $X$ 为一致空间，$F subset.eq X$ 紧致且前不变，则
$ h_("AKM")(T,F)=h_("top")(T,F). $
在伪度量情形，
$ h_("top")(T,F)=lim_(epsilon->0^+) limsup_(n->infinity) frac(1,n) log r_n(T,F,epsilon), $
分离基数 $s_n$ 通过标准覆盖—分离比较给出等价表述。连续半共轭使熵单调不增，同胚共轭保持熵不变。
]
#proof[
给定开覆盖，取 Lebesgue 数意义下足够小的 $epsilon.alt$，使每个 $epsilon.alt$-球落在一个覆盖元中，故 $(n,epsilon.alt)$-覆盖给出原覆盖的 $n$ 步子覆盖；反向由紧致性从有限子覆盖提取一致正的分离尺度。令尺度趋零即得两种熵相等，半共轭的单调性来自覆盖的拉回。
]

紧致性还给出迭代幂公式与可逆映射的逆对称性；乘积熵满足上下不等式，当至少一个因子不变时精确可加。在紧致一致空间上，Bowen 非游荡集集中定理断言全空间熵等于非游荡集上的熵。此外，$L>=1$ 的 $L$-Lipschitz 映射在有限上盒维数子集上的熵不超过维数与 $log L$ 之积，在 $bb(R)^d$ 的有界集上化为 $d log L$。有限集和零次迭代的熵均为零。

对群作用 $G$ 在 $X$ 上，把 $T^{-k}$ 换成 $g^{-1}$ 即得作用动力覆盖 $cal(C)_G^((K))$。沿 Følner 序列 $F_n$，用以 $mu(F_n)$ 归一化的对数子覆盖数定义增长率，再对开覆盖取上确界得到覆盖熵，对分离基数按尺度取上确界得到度量熵；紧致伪度量空间上二者仍相等。独立性集是正熵的组合判据：非空有限独立性集 $I$ 使相应二点覆盖的动力覆盖至少需 $2^{|I|}$ 个子覆盖元。Shearer 不等式给出可和群作用的划分熵的有限块不变性与沿 Følner 序列的收敛；沿均匀格的作用则有熵下降与正性传递。

#theorem[变分原理][
设具有 Følner 集的可数群 $G$ 连续作用于紧致非空 Borel 度量空间 $X$，则对任一 Følner 序列，
$ h_("top")(G,X) = sup_mu h_mu(G,X), $
上确界取遍 $G$-不变 Borel 概率测度，且允许两端为 $infinity$。对单个连续自映射 $T$，同样有 $h_("top")(T,X)=sup_mu h_mu(T)$；开覆盖熵与一致覆盖熵给出相同的等式。
]
#proof[
上界由划分熵的次可加性：沿 Følner 集平均后的测度熵受相应覆盖熵控制。下界先选大尺度分离集，用紧致性取其经验测度的弱极限，再令尺度趋零；无限熵时先截断再令阈值上升。与 Bowen–Dinaburg 等式的合并给出两种覆盖熵的同一变分式。
]

有限离散字母表 $K$ 的广义 Bernoulli 移位 $K^G$ 满足 $h_("top") = log abs(K)$，生成元定理把不变测度熵归结为单坐标划分，且达到该值的唯一不变概率测度是均匀乘积测度。

#theorem[符号复杂度与 Markov 移位][
设 $Y subset.eq A^bb(N)$ 在单边移位下不变，$A$ 为有限字母表，$cal(W)_n(Y)$ 为长度 $n$ 的坐标块集合。则
$ abs(cal(W)_(m+n)(Y)) <= abs(cal(W)_m(Y)) abs(cal(W)_n(Y)), $
且
$ h_("top")(sigma,Y) = lim_(n->infinity) frac(1,n) log abs(cal(W)_n(Y)) = inf_(n>=1) frac(1,n) log abs(cal(W)_n(Y)) <= log abs(A). $
有限关系 $R subset A times A$ 的拓扑 Markov 移位 $Sigma_R^+$ 满足 $h_("top")(sigma,Sigma_R^+)=log lambda(M_R)$，其中 $M_R$ 为邻接矩阵；不可约时 $abs(cal(W)_(n+1)(Sigma_R^+))$ 等于 $M_R^n$ 的元素和。双边子移位在双不变情形下有相同公式。
]
#proof[
把长度为 $m+n$ 的允许块限制到两端，得到到 $cal(W)_m(Y) times cal(W)_n(Y)$ 的单射，从而得到次乘性；Fekete 引理给出极限公式。Markov 情形中，允许词对应邻接矩阵中的路径，计数即矩阵幂的元素和；不可约非负矩阵的 Perron–Frobenius 定理给出指数增长率。
]

禁止相邻 $1$ 的金均值移位满足 $abs(cal(W)_n(Sigma_("GM")^+))=F_(n+2)$，故熵为 $log((1+sqrt(5))/2)$，严格介于 $0$ 与 $log 2$ 之间。

对 Bowen 球的可数覆盖，定义 Carathéodory 预测度
$ m(Z,s,N,epsilon) = inf sum_(p in I) e^(-s n_p), $
其中 $n_p >= N$ 且覆盖 $Z$；再令 $m(Z,s,epsilon)=sup_(N in bb(N)) m(Z,s,N,epsilon)$，并以 $m(Z,s,epsilon)=0$ 的临界 $s$ 定义尺度熵 $h_("top")^B(f,Z,epsilon)$。用固定步数计数得容量预测度及上下容量熵。

#theorem[Pesin 重合定理][
设 $f:X->X$ 连续，$K subset.eq X$ 紧致、非空且 $f(K) subset.eq K$。对 $K$ 的任一开覆盖，由动力覆盖柱集定义的 Carathéodory 熵、下容量熵、上容量熵与 $h_("AKM")(f,K,cal(U))$ 全部相等。尺度熵的上确界给出 Bowen 维数拓扑熵，它具有可数并稳定性
$ h_("top")^B(f,union.big_(k in bb(N)) Z_k) = sup_(k in bb(N)) h_("top")^B(f,Z_k), $
且每个可数集的 Bowen 维数熵为零；在前不变情形下它也与 $h_("top")(f,K)$ 一致。
]
#proof[
开覆盖的 Lebesgue 数把球覆盖夹在覆盖元之间，直径估计给出反向夹逼；固定步数取上极限即得容量版本，从而得到四者相等。预测度的可数次可加性推出可数并稳定性，单点用任意小步长的熵估计直接归零。紧致前不变时再与 Bowen–Dinaburg 等式合并。
]

非紧致情形可出现 Bowen 维数熵为零而容量熵为正的严格分离。

在实区间上，Misiurewicz–Szlenk 定理断言连续分段单调映射满足
$ h_("top")(f,[a,b]) = lim_(n->infinity) frac(1,n) log ell(f^n;[a,b]), $
其中 $ell$ 表示单调段数；故非零常绝对斜率 $abs(s)$ 的分段仿射映射熵为 $max(0, log abs(s))$。以尺度熵除以 $-log epsilon$ 的上极限定义上度量平均维数：它在紧致前不变子集上使 Bowen 与上容量版本一致，对乘积次可加，并在双边全移位及其乘积上给出精确公式；有限字母双边全移位的值为零，而以适当紧致字母空间为字母表时可取正值并出现严格次可加。最后，平方自由数的密度为 $6 / pi^2$；Möbius 不交性沿时间序列定义并对因子与共轭保持不变，恒等映射的情形恰等价于 $ frac(1,N) sum_(n=1)^N mu(n) -> 0 $，正熵全移位则表明零熵假设不可去掉。
